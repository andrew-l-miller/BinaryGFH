"""Make CNAF/HTCondor input tables and execute one production job per row.

Generate on the shared filesystem at CNAF. No job is submitted by this module.
"""
import argparse
import json
import math
import os
import shutil
from pathlib import Path
import subprocess
import sys
import tempfile
from dataclasses import asdict
from .storage import DEFAULT_ROOT,DEFAULT_URL,make_storage,use_storage,list_files,loadmat,backend

# Same five configurations as pbh_get_search_configs.m, excluding TFFT=5.
from .configurations import CONFIGS
MASSES = (
    (.0102,.0108,.01211064,.0127), (.0145,.0160,.01710384),
    (.0210,.0250,.02782295), (.0360,.0470,.0550,.06392035),
    (.0750,.0840,.09221993,.098),
)
SELECTED = (.01211064,.01710384,.02782295,.06392035,.09221993)
# Radii in the checked-in O4a/b FU input tables (not the newer default function).
HISTORICAL_DMAX = (1100.,1600.,2100.,2800.,2400.)
# A/D pilot: absolute kpc edges, chosen to sample the transition and outer tail
# even if the new conditioning substantially increases the distance reach.
PAIRED_SHELL_EDGES = {
    4: (0.,500.,1000.,2000.,3000.,4000.,5000.,6000.,8000.),  # 1 s
    5: (0.,500.,1000.,1500.,2000.,3000.,4000.,5000.,6000.),  # 0.5 s
}
STAGES = ("coarse","coinc","select","followup","inject")
COLS = ("job_id","config","det","batch","nbatches","lag","mc","dmax","ninj","pn","q")


WORKER_SH = r'''#!/bin/bash
set -euo pipefail
python="$1"
archive="$2"
stage="$3"
obsrun="$4"
shift 4
# Generated queue rows contain only safe, whitespace-free scalar values.
# Record a failure before imports/unpacking so Condor has a result to return.
printf '{"status":"failed","returncode":1,"row":{"job_id":"%s","config":"%s","det":"%s","batch":"%s","nbatches":"%s","lag":"%s","mc":"%s","dmax":"%s","ninj":"%s","pn":"%s","q":"%s"}}\n' "$@" > job_status.json
if [ "$python" = packed ]; then
    mkdir -p worker_env
    tar -xzf "$archive" -C worker_env
    set +u
    source worker_env/bin/activate
    set -u
    python="$PWD/worker_env/bin/python"
    "$PWD/worker_env/bin/conda-unpack"
fi
export PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}"
exec "$python" -m binarygfh.cnaf_jobs worker "$stage" "$obsrun" "$@"
'''


def absolute(path):
    # Preserve the venv executable symlink; resolving it can select system Python.
    p=Path(os.path.abspath(Path(path).expanduser()))
    if any(c.isspace() or c in '\"$,;' for c in str(p)):
        raise ValueError(f"Unsupported whitespace or Condor metacharacter in path: {p}")
    return p


def _write(path,value):
    with Path(path).open("x") as f:
        f.write(value)


def _json(path,obj):
    _write(path,json.dumps(obj,indent=2,sort_keys=True)+"\n")


def _row(job_id,config,**kw):
    return dict(zip(COLS,[job_id,config]+[kw.get(k,"-") for k in COLS[2:]]))


def accounting_lines(site):
    group,user=site.get("accounting_group"),site.get("accounting_user")
    if not group and not user:
        return ""
    if not group or not user:
        raise ValueError("Supply both --accounting-group and --accounting-user")
    return f'+accounting_group = "{group}"\naccounting_group_user = {user}'


def _table(bundle,stage,rows,site):
    # Fixed whitespace-separated columns, no header for Condor's queue-from.
    if len({r["job_id"] for r in rows})!=len(rows):
        raise ValueError(f"Duplicate {stage} job ID")
    table=bundle/f"{stage}.txt"
    _write(table,"".join(" ".join(str(r[k]) for k in COLS)+"\n" for r in rows))
    sub=bundle/f"{stage}.sub"
    # The worker gets an immutable code/config snapshot and the original table.
    # Only the status result is transferred back; data products stay on GPFS.
    inputs=[str(bundle/"payload"/"binarygfh"),str(bundle/"site.json"),
            str(bundle/"configs"/"config_$(config).json"),str(table),
            f"{site['science_dir']}/ScienceL_$(obsrun).txt",
            f"{site['science_dir']}/ScienceH_$(obsrun).txt",
            "$ENV(HOME)/maiproxy.jwt","$ENV(HOME)/gfal_with_token.sh"]
    if stage in ("coinc","select","followup"):
        inputs.append(str(bundle/f"ready_{stage}.json"))
    if site.get("storage")=="gfal" and stage in ("coarse","followup","inject"):
        inputs.extend(str(bundle/"indices"/f"SFDB_index_{d}.npz") for d in ("H","L"))
    if site.get("python_env"):
        inputs.append(site["python_env"])
    python_arg="packed" if site.get("python_env") else site["python"]
    env_arg=Path(site["python_env"]).name if site.get("python_env") else "-"
    _write(sub,f"""# CNAF / Virgo HTCondor (one job per row)
universe = vanilla
executable = {bundle}/run_pbh_python.sh
initialdir = {bundle}

if defined obsrun
else
    obsrun = {site['run']}
endif

if defined jobfile
else
    jobfile = {table}
endif

arguments = "{python_arg} {env_arg} {stage} $(obsrun) {' '.join('$('+k+')' for k in COLS)}"
transfer_executable = True
transfer_input_files = {','.join(inputs)}
environment = "MAI_JOB_ID=$(Cluster).$(Process) BEARER_TOKEN_FILE=./maiproxy.jwt OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1"

request_cpus = 1
request_memory = {site['memory_mb']}
request_disk = {site['disk_mb']} MB
should_transfer_files = True
when_to_transfer_output = ON_EXIT
# Never transfer credentials or the entire sandbox back to the submit host.
transfer_output_files = job_status.json
transfer_output_remaps = "job_status.json={bundle}/status/{stage}_$(job_id).json"

log = logs/condor_job_$(Cluster)-$(Process).log
error = logs/condor_job_$(Cluster)-$(Process).err
output = logs/condor_job_$(Cluster)-$(Process).out
{accounting_lines(site)}

# Columns: {' '.join(COLS)}
queue 1 {','.join(COLS)} from $(jobfile)
""")
    print(f"{stage:8s}: {len(rows):6d} jobs -> {table}")


def _read(bundle,stage):
    p=bundle/f"{stage}.txt"
    if not p.exists():
        return []
    return [dict(zip(COLS,line.split())) for line in p.read_text().splitlines() if line.strip()]


def _site(bundle):
    return json.loads((bundle/"site.json").read_text())


def prepare(args):
    from .pbh_search_pm_gfh_v3 import SearchConfig
    from .injection_metadata import default_injection_dmax
    from pyhough.pbh_pn import validate_pn_options
    bundle=absolute(args.bundle)
    pilot_starts=sorted(set(getattr(args,"pilot_starts",None) or []))
    if pilot_starts:
        if any(not math.isfinite(t) or t<=0 or t!=int(t) for t in pilot_starts):
            raise ValueError("Pilot starts must be positive integer GPS seconds")
        args.coarse_batches=args.coarse_limit=len(pilot_starts)
        args.save_pm_hm=True
    cfgs=sorted(set(args.configs))
    if not cfgs or any(i not in range(1,6) for i in cfgs):
        raise ValueError("Configurations must be 1--5")
    if not 1<=args.coarse_limit<=args.coarse_batches or args.injection_batches<1 or args.ninj<1:
        raise ValueError("Invalid batch counts")
    injection_start=getattr(args,"injection_start_batch",1)
    if injection_start<1:
        raise ValueError("Injection start batch must be positive")
    if args.dmax is not None and not (math.isfinite(args.dmax) and args.dmax>0):
        raise ValueError("dmax must be positive (kpc)")
    if not all(math.isfinite(v) and v>0 for v in (args.cr_thr,args.coin_dist,args.tfft_up_factor)):
        raise ValueError("Threshold, coincidence radius and FFT factor must be positive")
    if args.memory_mb<1 or args.disk_mb<1 or args.cache_files<1 or args.sources_per_batch<1:
        raise ValueError("Invalid resources or source batch size")
    for pn in args.pn:
        for q in args.q:
            validate_pn_options(pn,q)
    if args.dmax is not None and args.historical_radii:
        raise ValueError("Choose --dmax or --historical-radii, not both")
    if args.m1 is not None and not (math.isfinite(args.m1) and args.m1>0):
        raise ValueError("m1 must be positive")
    lags=sorted(set(args.lags))
    if 0 not in lags:
        raise ValueError("Include lag 0 for candidate selection")
    site=dict(run=args.run,repo=str(absolute(args.repo)),python=str(absolute(args.python)),
              output=str(absolute(args.output)),science_dir=str(absolute(args.science_dir)),
              sfdb_dirs={"H":str(absolute(args.sfdb_h)),"L":str(absolute(args.sfdb_l))},
              memory_mb=args.memory_mb,disk_mb=args.disk_mb,configs=cfgs,CR_thr=args.cr_thr,
              storage=args.storage,storage_root=args.storage_root,storage_url=args.storage_url,
              cache_files=args.cache_files,
              sources_per_batch=args.sources_per_batch,pilot=bool(pilot_starts) or args.coarse_limit<args.coarse_batches)
    output=Path(site["output"])
    indices={}
    if args.storage=="gfal":
        if not args.sfdb_index_dir:
            raise ValueError("GFAL campaigns require --sfdb-index-dir (create exact header indices once)")
        for d in ("H","L"):
            p=absolute(Path(args.sfdb_index_dir)/f"SFDB_index_{d}.npz")
            if not p.is_file(): raise FileNotFoundError(p)
            indices[d]=str(p)
        with use_storage(make_storage(site)):
            if not all(backend(p) for p in [output,*site["sfdb_dirs"].values()]):
                raise ValueError("Output and SFDB paths must be below --storage-root in GFAL mode")
            nonempty=bool(list_files(output))
    else:
        nonempty=output.exists() and any(output.iterdir())
    if nonempty and not args.allow_existing_output:
        raise ValueError("Use a new output root for each bundle (or explicitly allow existing results)")
    source=Path(site["output"])/"sources"/f"{args.run}_SUMMARY_fu_cands_CRthr_{args.cr_thr:g}.mat"
    site["source_file"]=str(source)
    site["uncert_flag"]=not args.no_uncertainty
    site["tfft_up_factor"]=args.tfft_up_factor
    site["accounting_group"]=args.accounting_group
    site["accounting_user"]=args.accounting_user
    site["python_env"]=str(absolute(args.python_env)) if args.python_env else None
    accounting_lines(site)
    if any(not v or any(c not in "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789._-" for c in v)
           for v in (args.run,args.accounting_group,args.accounting_user) if v is not None):
        raise ValueError("Invalid run or accounting identifier")
    if site["python_env"]:
        archive=Path(site["python_env"])
        if not archive.is_file():
            raise FileNotFoundError(archive)
        if not archive.name.endswith(".tar.gz"):
            raise ValueError("Use a conda-pack .tar.gz archive")
    from .psd_options import psd_options
    methods=list(dict.fromkeys(getattr(args,"psd_methods",None) or ["standard"]))
    no_fu=getattr(args,"no_followup",False)
    paired=getattr(args,"paired",False)
    paired_seed=getattr(args,"paired_seed",0)
    absolute_shells=getattr(args,"distance_shells",None)
    fractions=getattr(args,"shell_fractions",None)
    if paired_seed<0:
        raise ValueError("paired seed must be nonnegative")
    if paired and (set(methods)!={"standard","long_hp"} or not no_fu):
        raise ValueError("Use --paired with --psd-methods standard long_hp --no-followup")
    if "long_hp" in methods and (not no_fu or any(i not in (4,5) for i in cfgs)):
        raise ValueError("Method D requires --no-followup and configurations 4 and/or 5")
    if absolute_shells is not None and (fractions is not None or args.dmax is not None or args.historical_radii):
        raise ValueError("Absolute shell edges cannot be combined with relative edges or radius overrides")
    # The revised paired study uses configuration-specific absolute shells by
    # default. Preserve explicitly requested radius-based comparisons.
    preset_shells=paired and absolute_shells is None and fractions is None and args.dmax is None and not args.historical_radii
    if paired and not preset_shells and absolute_shells is None and fractions is None:
        fractions=[0.,.25,.5,.75,1.,1.25,1.5]
    for edges in (absolute_shells,fractions):
        if edges is not None and (len(edges)<2 or not all(math.isfinite(v) and v>=0 for v in edges)
                                  or any(a>=b for a,b in zip(edges,edges[1:]))):
            raise ValueError("Shell edges must be finite, nonnegative and strictly increasing")
    settings_psd=psd_options(methods[0],getattr(args,"long_psd_duration",4.),
                             getattr(args,"long_psd_blocks",8),getattr(args,"long_psd_mode","raw"))
    method_options={m:psd_options(m,settings_psd["long_psd_duration"],settings_psd["long_psd_blocks"],settings_psd["long_psd_mode"]) for m in methods}
    chosen={}
    for value in getattr(args,"mass",[]) or []:
        try:
            idx,val=value.split(":")
            idx=int(idx); val=float(val)
        except ValueError as exc:
            raise ValueError("Use --mass CONFIG:MASS, e.g. --mass 4:0.047") from exc
        if idx not in cfgs or not math.isfinite(val) or not CONFIGS[idx-1][2]<=val<=CONFIGS[idx-1][3]:
            raise ValueError("Explicit injection mass outside selected configuration")
        chosen.setdefault(idx,[]).append(val)
    three=getattr(args,"masses_per_config",None)==3
    if (chosen or three) and args.all_masses or chosen and three:
        raise ValueError("Choose one of --all-masses, --masses-per-config 3, or --mass")
    if chosen and set(chosen)!=set(cfgs):
        raise ValueError("Supply at least one explicit mass per selected configuration")
    if three and any(i not in (4,5) for i in cfgs):
        raise ValueError("Three-mass pilot is predefined for configurations 4 and 5 only")
    pilot_masses={4:(.036,.047,.06392035),5:(.075,.084,.098)}
    inject_options={}
    new_options=bool(paired or no_fu or absolute_shells is not None or fractions is not None or methods!=["standard"])
    coarse=[]; coinc=[]; inject=[]; settings={}
    for i in cfgs:
        dur,tfft,lo,hi=CONFIGS[i-1]
        cfg=SearchConfig(71,169,tfft,dur,lo,hi,args.run,science_fraction=args.science_fraction)
        s=dict(config=asdict(cfg),sfdb_dirs=site["sfdb_dirs"],science_dir=site["science_dir"],
               output=site["output"],where_am_i="cnaf",starts=pilot_starts or "many",search_batches=args.coarse_batches,
               icwhite=0,save_pm_hm_flag=args.save_pm_hm,CR_thr=args.cr_thr,coin_dist=args.coin_dist,
               source_file=str(source),Nsours_per_batch=args.sources_per_batch,
               uncert_flag=site["uncert_flag"],tfft_up_factor=args.tfft_up_factor,
               followup_science_weights=True)
        s.update(storage=site["storage"],storage_root=site["storage_root"],storage_url=site["storage_url"],
                 cache_files=site["cache_files"])
        if indices:
            s["sfdb_indices"]={d:str(bundle/"indices"/f"SFDB_index_{d}.npz") for d in indices}
        settings[i]=s
        for det in ("H","L"):
            for b in range(1,args.coarse_limit+1):
                coarse.append(_row(f"c{i}_{det}_{b:04d}",i,det=det,batch=b,nbatches=args.coarse_batches))
        for lag in lags:
            coinc.append(_row(f"c{i}_lag{lag:+d}",i,lag=lag))
        masses=(tuple(dict.fromkeys(chosen[i])) if chosen else pilot_masses[i] if three
                else MASSES[i-1] if args.all_masses else (SELECTED[i-1],))
        if preset_shells:
            edges=PAIRED_SHELL_EDGES[i]
        elif absolute_shells is not None:
            edges=absolute_shells
        else:
            dmax=args.dmax if args.dmax is not None else (HISTORICAL_DMAX[i-1] if args.historical_radii else default_injection_dmax(cfg))
            edges=[v*dmax for v in fractions] if fractions is not None else [0.,dmax]
        for im,mc in enumerate(masses,1):
            qs=list(dict.fromkeys(args.q))
            if args.m1 is not None:
                from scipy.optimize import brentq
                if mc>args.m1/2**.2:
                    raise ValueError(f"m1 too small for Mc={mc}")
                q_fixed=brentq(lambda q:args.m1*q**.6/(1+q)**.2-mc,0,1,xtol=1e-15)
                if not any(math.isclose(q_fixed,q,rel_tol=1e-12) for q in qs):
                    qs.append(q_fixed)
            for pn in sorted(set(args.pn)):
                for iq,q in enumerate(qs,1):
                    validate_pn_options(pn,q)
                    for shell,(lo,hi) in enumerate(zip(edges,edges[1:]),1):
                        for method in methods:
                            for b in range(injection_start,injection_start+args.injection_batches):
                                job=f"c{i}_m{im}_pn{pn:g}_q{iq}_{b:04d}"
                                if new_options:
                                    job=f"c{i}_m{im}_pn{pn:g}_q{iq}_s{shell:02d}_{method}_{b:04d}"
                                    inject_options[job]=dict(method_options[method],dmin=lo,
                                        paired=paired or absolute_shells is not None or fractions is not None,paired_seed=paired_seed,
                                        followup_enabled=not no_fu)
                                inject.append(_row(job,i,batch=b,mc=mc,dmax=hi,ninj=args.ninj,pn=pn,q=q))
    if new_options:
        site["injection_options"]=inject_options
        site["injection_expected_batches"]=args.injection_batches
    if getattr(args,"injections_only",False) or paired:
        coarse=[]; coinc=[]; site["injections_only"]=True
    bundle.mkdir(parents=True,exist_ok=False)
    (bundle/"configs").mkdir(); (bundle/"logs").mkdir(); (bundle/"status").mkdir()
    shutil.copytree(Path(__file__).parent,bundle/"payload"/"binarygfh",
                    ignore=shutil.ignore_patterns("__pycache__","*.pyc"))
    wrapper=bundle/"run_pbh_python.sh"
    _write(wrapper,WORKER_SH)
    wrapper.chmod(0o755)
    if indices:
        (bundle/"indices").mkdir()
        for d,path in indices.items():
            shutil.copyfile(path,bundle/"indices"/f"SFDB_index_{d}.npz")
    _json(bundle/"site.json",site)
    for i,s in settings.items():
        _json(bundle/"configs"/f"config_{i}.json",s)
    if not site.get("injections_only"):
        _table(bundle,"coarse",coarse,site)
        _table(bundle,"coinc",coinc,site)
        _table(bundle,"select",[_row("zero_lag",cfgs[0],lag=0)],site)
    _table(bundle,"inject",inject,site)
    from .provenance import capture
    files = [bundle/"site.json", *sorted((bundle/"configs").glob("*.json")),
             *sorted(bundle.glob("*.txt"))]
    files += [p for p in (Path(site["science_dir"])/f"Science{d}_{args.run}.txt"
                           for d in ("H","L")) if p.is_file()]
    if indices:
        files += sorted((bundle/"indices").glob("*.npz"))
    manifest=capture(files,repo=site["repo"])
    manifest["missing_science_files"]=[str(Path(site["science_dir"])/f"Science{d}_{args.run}.txt")
        for d in ("H","L") if not (Path(site["science_dir"])/f"Science{d}_{args.run}.txt").is_file()]
    _json(bundle/"provenance.json",manifest)
    if pilot_starts:
        print(f"PILOT: {len(pilot_starts)} explicit GPS windows per detector/config; PM/HM saving enabled.")
    elif site["pilot"]:
        print("PILOT: only the first coarse batches are scheduled, not the full run.")
    if not site.get("injections_only"):
        print("Follow-up table is generated AFTER candidate selection.")
    print("Input path checks on submit host (not a worker mount check):")
    for p in [site["python_env"] or site["python"],site["repo"],*site["sfdb_dirs"].values(),
              str(Path.home()/"maiproxy.jwt"),str(Path.home()/"gfal_with_token.sh"),
              *[str(Path(site["science_dir"])/f"Science{d}_{args.run}.txt") for d in ("H","L")]]:
        print("  "+("OK      " if Path(p).exists() else "MISSING ")+p)
    return bundle


def _command(bundle,stage,row,*,settings_path=None):
    # Use the existing production CLI, not a separate numerical pipeline.
    cfg=str(settings_path if settings_path is not None else bundle/"configs"/f"config_{row['config']}.json")
    cmd=[sys.executable,"-m","binarygfh",stage,cfg]
    if stage=="coarse":
        cmd+=["--det",row["det"],"--sampling-domain","science",
              "--batch",str(row["batch"]),"--nbatches",str(row["nbatches"])]
    elif stage in ("coinc","select"):
        cmd+=["--lag",str(row["lag"])]
        if stage=="select": cmd+=["--allow-empty-coinc"]
    elif stage=="followup":
        cmd+=["--batch",str(row["batch"])]
    elif stage=="inject":
        for k,flag in (("batch","batch"),("mc","mc"),("dmax","dmax"),("ninj","ninj"),
                       ("pn","pn-order"),("q","q")):
            cmd+=["--"+flag,str(row[k])]
        cmd+=["--sampling-domain","science"]
        options=_site(bundle).get("injection_options",{}).get(row["job_id"])
        if options is not None:
            for k in ("dmin","psd_method","long_psd_duration","long_psd_blocks","long_psd_mode","paired_seed"):
                cmd+=["--"+k.replace("_","-"),str(options[k])]
            if options["paired"]: cmd+=["--paired"]
            if not options["followup_enabled"]: cmd+=["--no-followup"]
    return cmd


def _marker(bundle,stage,job):
    return bundle/"status"/f"{stage}_{job}.json"


def _status(bundle,stage,row):
    path=_marker(bundle,stage,row["job_id"])
    if not path.exists():
        return "pending"
    m=json.loads(path.read_text())
    return m["status"] if m["row"]==row else "stale"


def _require_complete(bundle,stage):
    rows=_read(bundle,stage)
    if not rows or any(_status(bundle,stage,r)!="done" for r in rows):
        raise RuntimeError(f"Complete all {stage} jobs in this bundle first")


def make_followup(bundle):
    from .data import as_list
    site=_site(bundle)
    _require_complete(bundle,"select")
    with use_storage(make_storage(site)):
        s=loadmat(site["source_file"],simplify_cells=True)
    n=len(as_list(s["sours_L"]))
    if n!=len(as_list(s["sours_H"])):
        raise ValueError("H/L source count mismatch")
    per=site["sources_per_batch"]
    rows=[_row(f"fu_{b:04d}",site["configs"][0],batch=b) for b in range(1,math.ceil(n/per)+1)]
    _table(bundle,"followup",rows,site)
    release(bundle,"followup")
    print(f"{n} sources; {per} per job.")
    if not rows:
        print("No follow-up jobs required.")


def run(bundle,stage,job):
    site=_site(bundle)
    rows=[r for r in _read(bundle,stage) if r["job_id"]==job]
    if len(rows)!=1:
        raise ValueError(f"Expected one job {job} in {stage}.txt")
    row=rows[0]
    if stage in ("coinc","select","followup"):
        _require_complete(bundle,{"coinc":"coarse","select":"coinc","followup":"select"}[stage])
    if _status(bundle,stage,row)=="done":
        print(f"Already completed: {stage}/{job}")
        return
    marker=_marker(bundle,stage,job)
    def mark(status,code):
        # Atomic result marker; pending/running/failed are never called done.
        with tempfile.NamedTemporaryFile(mode="w",dir=marker.parent,delete=False) as f:
            json.dump(dict(status=status,returncode=code,row=row),f)
            name=f.name
        os.replace(name,marker)
    lock=marker.with_suffix(".lock")
    # Prevent concurrent duplicate execution of the same job.
    with lock.open("x"):
        pass
    try:
        mark("running",None)
        cmd=_command(bundle,stage,row)
        print("Executing:", " ".join(cmd),flush=True)
        result=subprocess.run(cmd,cwd=site["repo"])
        mark("done" if result.returncode==0 else "failed",result.returncode)
        if result.returncode:
            raise SystemExit(result.returncode)
    except Exception:
        mark("failed",1)
        raise
    finally:
        lock.unlink()


def status(bundle,retry=False):
    for stage in STAGES:
        rows=_read(bundle,stage)
        if not (bundle/f"{stage}.txt").exists():
            print(f"{stage:8s}: not generated")
            continue
        groups={s:[r for r in rows if _status(bundle,stage,r)==s] for s in
                ("done","pending","failed","running","stale")}
        print(stage+": "+", ".join(f"{len(v)} {k}" for k,v in groups.items()))
        # Never automatically retry a running/stale row.
        if retry and (groups["pending"] or groups["failed"]):
            p=bundle/f"{stage}_retry.txt"
            _write(p,"".join(" ".join(r[k] for k in COLS)+"\n" for r in groups["pending"]+groups["failed"]))
            src=(bundle/f"{stage}.sub").read_text()
            _write(bundle/f"{stage}_retry.sub",src.replace(f"jobfile = {bundle}/{stage}.txt",f"jobfile = {p}"))
            print(f"  Retry table: {p}")


def release(bundle,stage):
    """Authorize submission after completion markers have returned to the UI."""
    prev={"coinc":"coarse","select":"coinc","followup":"select"}[stage]
    _require_complete(bundle,prev)
    path=bundle/f"ready_{stage}.json"
    if not path.exists():
        _json(path,dict(stage=stage,run=_site(bundle)["run"]))
    print(f"Ready to submit {stage}: {path}")


def worker(sandbox,stage,obsrun,row):
    """Run one transferred job without requiring access to the login-node bundle."""
    result=sandbox/"job_status.json"
    def mark(status,code):
        tmp=result.with_suffix(".tmp")
        tmp.write_text(json.dumps(dict(status=status,returncode=code,row=row)))
        os.replace(tmp,result)
    mark("running",None)
    try:
        site=_site(sandbox)
        if obsrun!=site["run"]:
            raise ValueError("obsrun does not match the generated campaign")
        # A jobfile override may select a subset, but cannot change parameters.
        if row not in _read(sandbox,stage):
            raise ValueError("Job row is absent from the original campaign table")
        if stage in ("coinc","select","followup"):
            ready=json.loads((sandbox/f"ready_{stage}.json").read_text())
            if ready!=dict(stage=stage,run=obsrun):
                raise ValueError("Invalid stage release marker")
        for det in ("H","L"):
            if not (sandbox/f"Science{det}_{obsrun}.txt").is_file():
                raise FileNotFoundError(f"Missing transferred Science{det}_{obsrun}.txt")
        config=json.loads((sandbox/f"config_{row['config']}.json").read_text())
        config["science_dir"]=str(sandbox)
        if site.get("storage")=="gfal":
            config["storage_cache"]=str(sandbox/"gfal_cache")
            config["gfal_wrapper"]=str(sandbox/"gfal_with_token.sh")
            if stage in ("coarse","followup","inject"):
                config["sfdb_indices"]={d:str(sandbox/f"SFDB_index_{d}.npz") for d in ("H","L")}
                if not all(Path(p).is_file() for p in config["sfdb_indices"].values()):
                    raise FileNotFoundError("Missing transferred SFDB index")
        elif stage in ("coarse","followup","inject"):
            detectors=(row["det"],) if stage=="coarse" else ("H","L")
            for det in detectors:
                d=Path(config["sfdb_dirs"][det])
                if not d.is_dir():
                    raise FileNotFoundError(f"SFDB directory not visible on worker: {d}. "
                                            "Python currently requires mounted SFDB storage.")
        out=Path(config["output"])
        # Avoid silently writing to a worker-local path that looks like GPFS.
        if site.get("storage")!="gfal":
            if not out.parent.is_dir():
                raise FileNotFoundError(f"Output parent not visible on worker: {out.parent}")
            out.mkdir(exist_ok=True)
        local_config=sandbox/"job_config.json"
        local_config.write_text(json.dumps(config))
        cmd=_command(sandbox,stage,row,settings_path=local_config)
        print("Executing:", " ".join(cmd),flush=True)
        p=subprocess.run(cmd,cwd=sandbox)
        mark("done" if p.returncode==0 else "failed",p.returncode)
        if p.returncode:
            raise SystemExit(p.returncode)
    except Exception:
        mark("failed",1)
        raise


def main():
    p=argparse.ArgumentParser(description=__doc__)
    sp=p.add_subparsers(dest="action",required=True)
    g=sp.add_parser("prepare")
    g.add_argument("bundle")
    for k in ("run","python","output","science-dir","sfdb-h","sfdb-l"):
        g.add_argument("--"+k,required=True)
    g.add_argument("--repo",default=str(Path.cwd()))
    g.add_argument("--configs",nargs="+",type=int,default=list(range(1,6)))
    g.add_argument("--coarse-batches",type=int,default=100)
    g.add_argument("--coarse-limit",type=int)
    g.add_argument("--pilot-starts",type=float,nargs="+",
                   help="Explicit matched GPS windows; overrides coarse batch counts and saves PM/HM")
    g.add_argument("--lags",nargs="+",type=int,default=[0])
    g.add_argument("--injection-batches",type=int,default=251)
    g.add_argument("--injection-start-batch",type=int,default=1,help="First injection batch ID; extend a shell without repeating previous draws")
    g.add_argument("--ninj",type=int,default=50)
    g.add_argument("--all-masses",action="store_true")
    g.add_argument("--masses-per-config",type=int,choices=[3],help="Three representative masses in configurations 4 and 5")
    g.add_argument("--mass",action="append",help="Explicit CONFIG:MASS; repeat for each mass")
    g.add_argument("--psd-methods",nargs="+",choices=("standard","long_hp"))
    g.add_argument("--long-psd-duration",type=float,default=4.)
    g.add_argument("--long-psd-blocks",type=int,default=8)
    g.add_argument("--long-psd-mode",choices=("median","ar","raw"),default="raw")
    g.add_argument("--no-followup",action="store_true",help="Skip FU inside injection jobs")
    g.add_argument("--injections-only",action="store_true")
    g.add_argument("--distance-shells",type=float,nargs="+",help="Absolute shell edges (kpc)")
    g.add_argument("--shell-fractions",type=float,nargs="+",help="Shell edges relative to each configuration's dmax")
    g.add_argument("--paired",action="store_true",help="Shared deterministic catalogues; paired 1/0.5 s shell presets unless explicitly overridden")
    g.add_argument("--paired-seed",type=int,default=0)
    g.add_argument("--dmax",type=float,help="Override all sampling radii (kpc)")
    g.add_argument("--historical-radii",action="store_true")
    g.add_argument("--allow-existing-output",action="store_true",help="Only for a verified compatible output root")
    g.add_argument("--pn",type=float,nargs="+",default=[0.,3.5])
    g.add_argument("--q",type=float,nargs="+",default=[1.])
    g.add_argument("--m1",type=float)
    g.add_argument("--cr-thr",type=float,default=5.)
    g.add_argument("--coin-dist",type=float,default=3.)
    g.add_argument("--science-fraction",type=float,default=1.)
    g.add_argument("--save-pm-hm",action="store_true")
    g.add_argument("--sources-per-batch",type=int,default=25)
    g.add_argument("--tfft-up-factor",type=float,default=2.)
    g.add_argument("--no-uncertainty",action="store_true")
    g.add_argument("--memory-mb",type=int,default=10000)
    g.add_argument("--disk-mb",type=int,default=20000)
    g.add_argument("--storage",choices=("gfal","filesystem"),default="gfal")
    g.add_argument("--storage-root",default=DEFAULT_ROOT)
    g.add_argument("--storage-url",default=DEFAULT_URL)
    g.add_argument("--sfdb-index-dir",help="Contains SFDB_index_H.npz and SFDB_index_L.npz")
    g.add_argument("--cache-files",type=int,default=2)
    g.add_argument("--accounting-group",help="Site accounting group (if required)")
    g.add_argument("--accounting-user",help="Site accounting user (if required)")
    g.add_argument("--python-env",help="Optional conda-pack tar.gz with installed dependencies, transferred per job")
    f=sp.add_parser("followup"); f.add_argument("bundle")
    s=sp.add_parser("status"); s.add_argument("bundle"); s.add_argument("--retry",action="store_true")
    rel=sp.add_parser("release"); rel.add_argument("bundle"); rel.add_argument("stage",choices=("coinc","select","followup"))
    w=sp.add_parser("worker"); w.add_argument("stage",choices=STAGES); w.add_argument("obsrun")
    w.add_argument("row",nargs=len(COLS))
    r=sp.add_parser("run"); r.add_argument("bundle"); r.add_argument("stage",choices=STAGES); r.add_argument("job")
    a=p.parse_args()
    if a.action=="prepare":
        if a.coarse_limit is None: a.coarse_limit=a.coarse_batches
        prepare(a)
    elif a.action=="followup": make_followup(absolute(a.bundle))
    elif a.action=="status": status(absolute(a.bundle),a.retry)
    elif a.action=="release": release(absolute(a.bundle),a.stage)
    elif a.action=="worker": worker(Path.cwd(),a.stage,a.obsrun,dict(zip(COLS,a.row)))
    else: run(absolute(a.bundle),a.stage,a.job)


if __name__=="__main__":
    main()
