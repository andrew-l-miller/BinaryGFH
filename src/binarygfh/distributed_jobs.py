"""HTCondor file-transfer jobs for an IGWN pool with worker-mounted SFDBs.

CNAF's shared-filesystem/GFAL backend remains in cnaf_jobs.py. This module
never transfers strain/SFDBs or credentials and never submits implicitly.
"""
import argparse
import hashlib
from importlib.util import find_spec
import json
import math
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import tempfile
from zipfile import ZipFile, ZIP_DEFLATED

IGWN_ENV = "igwn-py312-20261216"
CNAF_ROOT = Path("/storage/gpfs_virgo/virgo4/virgo/RomePSS")
CNAF_RUN_DIRS = {"O4a": "O4", "O4b": "O4b"}


def cnaf_sfdb_dirs(run, supplied=None):
    """Resolve verified O4a/b paths; never guess an O4c archive location."""
    supplied = supplied or {}
    resolved = {}
    for det in ("H", "L"):
        value = supplied.get(det)
        if value and Path(value).expanduser().is_absolute():
            resolved[det] = str(Path(value).expanduser())
        elif run in CNAF_RUN_DIRS:
            resolved[det] = str(CNAF_ROOT / det / "sfdb" /
                                CNAF_RUN_DIRS[run] / "C00/CLEAN_AR/2048")
        else:
            raise ValueError(f"No verified CNAF SFDB path for {run}/{det}; "
                             "provide an explicit absolute sfdb_dirs path")
    return resolved
STAGES = ("coarse", "followup", "inject")
WORKER = r"""#!/bin/bash
set -eo pipefail
job=$1
env_name=$2
cd "${_CONDOR_SCRATCH_DIR:-$PWD}"
echo "Worker: $(hostname) | BinaryGFH job: $job"
source /cvmfs/software.igwn.org/conda/etc/profile.d/conda.sh
conda activate "/cvmfs/software.igwn.org/conda/envs/$env_name"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
unset PYTHONPATH
python -m zipfile -e source.zip source
export PYTHONPATH="$PWD/source"
python -m binarygfh.distributed_jobs worker "$job"
"""


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1024*1024), b""):
            h.update(block)
    return h.hexdigest()


def write_json(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False)+"\n")


def read_json(path):
    return json.loads(Path(path).read_text())


def token(value):
    value = str(value)
    if not re.fullmatch(r"[A-Za-z0-9_./:@+=-]+", value):
        raise ValueError(f"Unsupported HTCondor argument/path: {value!r}")
    return value


def sites(value):
    if value is None or value == "":
        return []
    result = [s.strip().upper() for s in value.split(",")]
    if any(not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", s) for s in result):
        raise ValueError("Use comma-separated GLIDEIN_Site names")
    return sorted(set(result))


def resolve_sfdb_dirs(run, supplied, include_sites=None):
    """Only infer CNAF paths if the user explicitly selects CNAF site(s)."""
    include = sites(include_sites)
    if include and all(re.search(r"(?:^|[_.-])CNAF(?:$|[_.-])", site)
                       for site in include):
        return cnaf_sfdb_dirs(run, supplied)
    supplied = supplied or {}
    for det in ("H", "L"):
        if not supplied.get(det) or not Path(supplied[det]).expanduser().is_absolute():
            raise ValueError("Provide absolute sfdb_dirs paths visible on every selected worker "
                             "(CNAF defaults require an explicit CNAF-only site list)")
    return dict(supplied)


def requirements(include_sites=None, exclude_sites=None, require_attribute=None):
    include, exclude = sites(include_sites), sites(exclude_sites)
    if set(include) & set(exclude):
        raise ValueError("A site cannot be included and excluded")
    clauses = ["(TARGET.HAS_CVMFS_software_igwn_org =?= true)"]
    # No claim that public GWOSC CVMFS contains SFDBs. Optional site-specific
    # Boolean ClassAd can advertise the actual worker data mount.
    if require_attribute:
        if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", require_attribute):
            raise ValueError("Expected a Boolean worker ClassAd attribute name")
        clauses.append(f"(TARGET.{require_attribute} =?= true)")
    if include or exclude:
        clauses.extend(['isString(TARGET.GLIDEIN_Site)', '(TARGET.GLIDEIN_Site =!= "")'])
    if include:
        clauses.append(f'(stringListIMember(TARGET.GLIDEIN_Site, "{",".join(include)}", ",") =?= true)')
    if exclude:
        clauses.append(f'(stringListIMember(TARGET.GLIDEIN_Site, "{",".join(exclude)}", ",") =?= false)')
    return " && ".join(clauses)


def snapshot_source(path):
    """Snapshot installed pure-Python packages, not their environments/data."""
    with ZipFile(path, "w", compression=ZIP_DEFLATED) as z:
        for package in ("binarygfh", "pyhough", "gwosc_cw"):
            spec = find_spec(package)
            if spec is None or not spec.origin:
                raise RuntimeError(f"Install {package} in the planning environment")
            root = Path(spec.origin).parent
            for p in sorted(root.rglob("*.py")):
                relative = p.relative_to(root)
                if any(part.startswith(".") or part == "__pycache__" for part in relative.parts):
                    continue
                z.write(p, str(Path(package)/relative))
        # Older dependency versions sometimes import these compatibility packages.
        for package in ("create_sfdbs", "make_sfts"):
            spec = find_spec(package)
            if spec is not None and spec.origin:
                root = Path(spec.origin).parent
                for p in sorted(root.rglob("*.py")):
                    relative = p.relative_to(root)
                    if not any(part.startswith(".") or part == "__pycache__" for part in relative.parts):
                        z.write(p, str(Path(package)/relative))


def plan_jobs(settings, stage, batches=None, source_count=None):
    """Freeze the coarse GPS schedule once; preserve existing batch numbering."""
    if stage not in STAGES:
        raise ValueError("Unknown distributed stage")
    if stage == "coarse":
        from .pbh_search_pm_gfh_v3 import SearchConfig
        from .search_times import coarse_schedule, split_search_batch
        cfg = SearchConfig(**settings["config"])
        n = int(settings.get("search_batches", 1) if batches is None else batches)
        if n < 1:
            raise ValueError("Positive coarse batch count required")
        # Science-only scheduling uses the two masks, not access-point SFDBs.
        starts = coarse_schedule(cfg, settings, None, domain="science",
                                 science_dir=settings.get("science_dir"))
        if not len(starts):
            raise ValueError("No complete coarse search windows")
        n = min(n, len(starts))
        rows = []
        for i in range(1, n+1):
            block, _ = split_search_batch(starts, i, n)
            for det in ("H", "L"):
                rows.append(dict(job=f"coarse_{det}_{i:05d}", det=det, batch=i,
                                 starts=[float(t) for t in block]))
        return rows
    if stage == "followup":
        if source_count is None:
            raise ValueError("Follow-up requires a selected source summary")
        per = int(settings.get("Nsours_per_batch", 25))
        if per < 1:
            raise ValueError("Positive Nsours_per_batch required")
        n = math.ceil(source_count/per)
        if batches is not None:
            raise ValueError("Follow-up batch count is derived from the source summary")
    else:
        n = 1 if batches is None else batches
        if n < 1:
            raise ValueError("Positive injection batch count required")
    return [dict(job=f"{stage}_{i:05d}", batch=i) for i in range(1, n+1)]


def prepare(settings_path, job_dir, stage, *, batches=None, accounting_group,
            accounting_user, igwn_env=IGWN_ENV, request_cpus=1, request_memory=10000,
            request_disk=20000, include_sites=None, exclude_sites=None,
            require_attribute=None, max_retries=None, schedd=None,
            max_jobs=None, submit=False, check_queue=False):
    """Prepare an immutable campaign; workers never require the submit-side home."""
    from .pbh_search_pm_gfh_v3 import SearchConfig
    from .data import as_list, noise_output_path
    from scipy.io import loadmat
    if stage not in STAGES:
        raise ValueError("Invalid stage")
    if max_jobs is not None and max_jobs < 1:
        raise ValueError("max_jobs must be positive")
    if not re.fullmatch(r"igwn-py[0-9]+-[0-9]{8}", igwn_env):
        raise ValueError("Use a versioned IGWN Conda environment")
    if min(request_cpus, request_memory, request_disk) < 1:
        raise ValueError("Positive resource requests required")
    if max_retries is not None and max_retries < 0:
        raise ValueError("max_retries must be nonnegative")
    requirements(include_sites, exclude_sites, require_attribute)
    for v in (accounting_group, accounting_user, igwn_env):
        token(v)
    if schedd:
        token(schedd)
    settings = read_json(settings_path)
    cfg = SearchConfig(**settings["config"])
    if settings.get("storage", "filesystem") != "filesystem" or "masters" in settings:
        raise ValueError("Distributed jobs require synthetic noise or worker-mounted SFDBs, not GFAL/fixtures")
    output = Path(settings["output"]).expanduser().resolve()
    root = Path(job_dir).expanduser().resolve()
    for p in (output, root):
        token(p)
    if output == root or root in output.parents:
        raise ValueError("Output must not be inside the campaign directory")
    if root.exists():
        raise FileExistsError(f"{root}: use submit/collect to resume this campaign")
    synthetic = bool(settings.get("icwhite", 0))
    science, indices = {}, {}
    if not synthetic:
        settings["sfdb_dirs"] = resolve_sfdb_dirs(cfg.run, settings.get("sfdb_dirs"),
                                                 include_sites)
        for det in ("H", "L"):
            path = Path(settings["sfdb_dirs"][det]).expanduser()
            if not path.is_absolute() or ".." in path.parts:
                raise ValueError("Use absolute SFDB paths as seen on every worker")
            settings["sfdb_dirs"][det] = str(path)
            science[det] = Path(settings["science_dir"]).expanduser().resolve()/f"Science{det}_{cfg.run}.txt"
            if not science[det].is_file():
                raise FileNotFoundError(science[det])
            if det in settings.get("sfdb_indices", {}):
                indices[det] = Path(settings["sfdb_indices"][det]).expanduser().resolve()
                if not indices[det].is_file():
                    raise FileNotFoundError(indices[det])
        settings["science_dir"] = str(science["H"].parent)
    source = None
    source_count = None
    if stage == "followup":
        default = noise_output_path(output, settings)/"sources"/f"{cfg.run}_SUMMARY_fu_cands_CRthr_{settings.get('CR_thr',5.):g}.mat"
        source = Path(settings.get("source_file", default)).expanduser().resolve()
        result = loadmat(source, simplify_cells=True)
        source_count = len(as_list(result["sours_H"]))
        if source_count != len(as_list(result["sours_L"])):
            raise ValueError("H/L source counts differ")
    rows = plan_jobs(settings, stage, batches, source_count)
    catalogues = {}
    if stage == "inject" and settings.get("catalogue"):
        for row in rows:
            p = Path(str(settings["catalogue"]).format(batch=row["batch"])).expanduser().resolve()
            if not p.is_file():
                raise FileNotFoundError(p)
            name = f"catalogue_{row['batch']:05d}.mat"
            row["catalogue"] = name
            catalogues[name] = p
    if stage == "inject" and not catalogues and settings.get("mc") is None:
        raise ValueError("Set mc, Ninj, dmax, PN_order and q as appropriate in injection settings")
    root.mkdir(parents=True)
    inputs = root/"inputs"
    inputs.mkdir()
    (root/"returned").mkdir()
    (root/"logs").mkdir()
    (root/"submissions").mkdir()
    for det, path in science.items():
        shutil.copy2(path, inputs/path.name)
    for det, path in indices.items():
        shutil.copy2(path, inputs/f"SFDB_index_{det}.npz")
    if source:
        shutil.copy2(source, inputs/source.name)
        settings["source_file"] = source.name
    for name, path in catalogues.items():
        shutil.copy2(path, inputs/name)
    # Only these relative paths are meaningful on a remote worker.
    settings["science_dir"] = "inputs"
    settings["sfdb_indices"] = {d: f"inputs/SFDB_index_{d}.npz" for d in indices}
    settings["output"] = "products"
    settings["storage"] = "filesystem"
    settings.pop("Tobs", None)
    write_json(inputs/"settings.json", settings)
    write_json(inputs/"jobs.json", rows)
    snapshot_source(root/"source.zip")
    inputs_hashes = {p.name: digest(p) for p in sorted(inputs.iterdir())}
    identity = dict(stage=stage, work_key=str(cfg.tag) if stage != "followup" else source.name,
                    output=str(output), settings=inputs_hashes,
                    source=digest(root/"source.zip"))
    token(identity["work_key"])
    campaign_id = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
    plan = dict(identity, campaign_id=campaign_id, igwn_env=igwn_env,
                accounting_group=accounting_group, accounting_user=accounting_user,
                request_cpus=request_cpus, request_memory=request_memory,
                request_disk=request_disk, include_sites=include_sites,
                exclude_sites=exclude_sites, require_attribute=require_attribute,
                max_retries=max_retries, schedd=schedd)
    write_json(root/"campaign.json", plan)
    write_json(inputs/"identity.json", {"campaign_id": campaign_id, "stage": stage})
    wrapper = root/"run_binarygfh.sh"
    wrapper.write_text(WORKER)
    wrapper.chmod(0o755)
    print(f"Prepared {len(rows)} {stage} jobs in {root}", flush=True)
    schedule(root, max_jobs=max_jobs, submit=submit, check_queue=check_queue)
    return root


def campaign(root):
    root = Path(root).expanduser().resolve()
    plan = read_json(root/"campaign.json")
    rows = read_json(root/"inputs/jobs.json")
    return root, plan, rows


def verify_inputs(root, plan):
    for name, sha in plan["settings"].items():
        if digest(root/"inputs"/name) != sha:
            raise ValueError(f"Campaign input changed: {name}; prepare a new campaign")
    if digest(root/"source.zip") != plan["source"]:
        raise ValueError("Campaign source snapshot changed")
    if read_json(root/"inputs/identity.json") != {"campaign_id": plan["campaign_id"], "stage": plan["stage"]}:
        raise ValueError("Campaign identity changed")


def condor_command(command, schedd):
    return [command, "-name", token(schedd)] if schedd else [command]


def queued_jobs(root, plan):
    """Fail closed on queue errors; all outstanding statuses count, including hold."""
    cmd = condor_command("condor_q", plan.get("schedd")) + [
        "-json", "-attributes", "BinaryGFHCampaign,BinaryGFHOutput,BinaryGFHStage,BinaryGFHWorkKey,BinaryGFHJob,JobStatus"]
    try:
        result = subprocess.run(cmd, check=True, capture_output=True, text=True)
        ads = json.loads(result.stdout)
        if not isinstance(ads, list) or any(not isinstance(a, dict) for a in ads):
            raise ValueError("Expected a list of ClassAds")
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        raise RuntimeError("Cannot check the scheduler; refusing duplicate submissions") from exc
    active = set()
    for ad in ads:
        if ad.get("JobStatus") == 3:
            continue
        if ad.get("BinaryGFHCampaign") == str(root):
            job = ad.get("BinaryGFHJob")
            if not isinstance(job, str) or not re.fullmatch(r"(coarse_[HL]|inject|followup)_[0-9]+", job):
                raise RuntimeError("Cannot identify outstanding BinaryGFH job")
            active.add(job)
        elif (ad.get("BinaryGFHOutput") == plan["output"] and ad.get("BinaryGFHStage") == plan["stage"]
              and ad.get("BinaryGFHWorkKey") in (None, plan["work_key"])):
            raise RuntimeError("Another campaign for this output/stage is still queued")
    return active


def valid_result(root, plan, row):
    """Validate a complete returned directory and its per-file checksums."""
    directory = root/"returned"/row["job"]
    if not directory.exists():
        return None
    marker = read_json(directory/"manifest.json")
    if (marker.get("campaign_id") != plan["campaign_id"] or marker.get("row") != row
            or marker.get("status") != "done"):
        raise ValueError(f"Wrong or incomplete result: {directory}")
    products = marker["products"]
    if not (directory/"products").is_dir():
        raise ValueError(f"Missing products directory: {directory}")
    if not isinstance(products, dict):
        raise ValueError("Invalid product manifest")
    for name, sha in products.items():
        relative = PurePosixPath(name)
        if relative.is_absolute() or ".." in relative.parts or relative.suffix != ".mat":
            raise ValueError(f"Invalid product name {name}")
        p = directory/"products"/relative
        if not p.is_file() or p.is_symlink() or digest(p) != sha:
            raise ValueError(f"Invalid returned product: {p}")
    actual = {p.relative_to(directory/"products").as_posix()
              for p in (directory/"products").rglob("*") if p.is_file()}
    if actual != set(products):
        raise ValueError(f"Unlisted products in {directory}")
    if not products and (plan["stage"] != "coarse" or
                         marker.get("report", {}).get("aborted") != len(row["starts"])):
        raise ValueError(f"Empty result without an all-aborted coarse report: {directory}")
    return marker


def schedule(job_dir, *, max_jobs=None, submit=False, check_queue=False,
             include_sites=None, exclude_sites=None, max_retries=None):
    root, plan, rows = campaign(job_dir)
    verify_inputs(root, plan)
    if max_jobs is not None and max_jobs < 1:
        raise ValueError("max_jobs must be positive")
    if max_retries is None:
        max_retries = plan["max_retries"]
    if max_retries is not None and max_retries < 0:
        raise ValueError("max_retries must be nonnegative")
    req = requirements(plan["include_sites"] if include_sites is None else include_sites,
                       plan["exclude_sites"] if exclude_sites is None else exclude_sites,
                       plan["require_attribute"])
    active = queued_jobs(root, plan) if submit or check_queue else set()
    pending, done = [], 0
    for row in rows:
        if row["job"] in active:
            continue
        if valid_result(root, plan, row) is None:
            pending.append(row["job"])
        else:
            done += 1
    print(f"{done} verified returned, {len(active)} outstanding, {len(pending)} pending")
    pending = pending[:max_jobs]
    if not pending:
        return None
    subdir = Path(tempfile.mkdtemp(prefix="submit_", dir=root/"submissions"))
    table = subdir/"jobs.txt"
    table.write_text("".join(j+"\n" for j in pending))
    sub = subdir/"binarygfh.sub"
    retries = "" if max_retries is None else f"max_retries = {max_retries}\n"
    sub.write_text(f"""universe = vanilla
accounting_group = {plan['accounting_group']}
accounting_group_user = {plan['accounting_user']}
batch_name = BinaryGFH_{plan['stage']}
executable = {root}/run_binarygfh.sh
arguments = $(job) {plan['igwn_env']}
initialdir = {root}/returned

should_transfer_files = YES
when_to_transfer_output = ON_SUCCESS
success_exit_code = 0
{retries}transfer_input_files = {root}/source.zip,{root}/inputs
transfer_output_files = $(job)
requirements = {req}
request_cpus = {plan['request_cpus']}
request_memory = {plan['request_memory']}MB
request_disk = {plan['request_disk']}MB
+BinaryGFHCampaign = "{root}"
+BinaryGFHOutput = "{plan['output']}"
+BinaryGFHStage = "{plan['stage']}"
+BinaryGFHWorkKey = "{plan['work_key']}"
+BinaryGFHJob = "$(job)"
output = {root}/logs/$(job)_$(Cluster).$(Process).out
error = {root}/logs/$(job)_$(Cluster).$(Process).err
log = {root}/logs/$(job)_$(Cluster).$(Process).log
queue job from {table}
""")
    print(f"Prepared {len(pending)} jobs: {sub}", flush=True)
    if submit:
        subprocess.run(condor_command("condor_submit", plan.get("schedd"))+[str(sub)], check=True)
    return sub


def worker(job, scratch=None):
    """Run existing numerical drivers in a private scratch directory."""
    from .pbh_search_pm_gfh_v3 import SearchConfig, coarse_output_paths, existing_coarse_products
    from .data import SyntheticNoiseStore, SFDBStore, noise_output_path
    from .search_times import run_coarse_batch
    from .pbh_search_follow_up_v2 import pbh_search_follow_up_v2
    from .injection_campaign import run_injection_campaign
    from scipy.io import whosmat
    scratch = Path.cwd() if scratch is None else Path(scratch).resolve()
    inputs = scratch/"inputs"
    identity = read_json(inputs/"identity.json")
    rows = [r for r in read_json(inputs/"jobs.json") if r["job"] == job]
    if len(rows) != 1:
        raise ValueError("Unknown job")
    row = rows[0]
    stage = identity["stage"]
    settings = read_json(inputs/"settings.json")
    cfg = SearchConfig(**settings["config"])
    settings["science_dir"] = str(inputs)
    settings["sfdb_indices"] = {d: str(scratch/p) for d,p in settings["sfdb_indices"].items()}
    final_dir = scratch/job
    if final_dir.exists():
        raise FileExistsError(final_dir)
    result_dir = Path(tempfile.mkdtemp(prefix=f".{job}-", dir=scratch))
    output = result_dir/"products"
    output.mkdir()
    out = noise_output_path(output, settings)
    detectors = (row["det"],) if stage == "coarse" else ("H", "L")
    if settings.get("icwhite", 0):
        store = SyntheticNoiseStore.from_settings(settings)
    else:
        for d in detectors:
            path = Path(settings["sfdb_dirs"][d])
            print(f"{d}1 worker SFDB directory: {path}", flush=True)
            if not path.is_dir() or not os.access(path, os.R_OK | os.X_OK):
                raise FileNotFoundError(f"Worker cannot read SFDB mount: {path}. "
                                        "GFAL access on a login node does not establish a worker mount; "
                                        "stop and verify worker-side access.")
            if not any(p.is_file() and os.access(p, os.R_OK)
                       for p in path.glob("*.SFDB09")):
                raise FileNotFoundError(f"No readable SFDB09 files on worker: {path}")
        store = SFDBStore({d:settings["sfdb_dirs"][d] for d in detectors},
                          str(inputs), cfg.run, indices=settings["sfdb_indices"])
    report = {}
    if stage == "coarse":
        save = bool(settings.get("save_pm_hm_flag", False))
        result = run_coarse_batch(cfg, settings, store, row["det"], start=row["starts"],
                                  batch_ind=1, nbatches=1, outdir=out,
                                  save_pm_hm_flag=save, resume=False)
        report = {k: int(result[k]) for k in ("created", "skipped", "aborted")}
        if report["created"]+report["aborted"] != len(row["starts"]) or report["skipped"]:
            raise RuntimeError("Unexpected coarse batch counts")
        completed = 0
        for t in row["starts"]:
            paths = coarse_output_paths(cfg, t, row["det"], out, save)
            existing = existing_coarse_products(cfg, t, row["det"], paths)
            if existing:
                if len(existing) != len(paths):
                    raise RuntimeError(f"Incomplete coarse products at GPS {t}")
                completed += 1
        if completed != report["created"]:
            raise RuntimeError("Coarse product count differs from batch report")
    elif stage == "followup":
        pbh_search_follow_up_v2(inputs/settings["source_file"], out/"fu", store,
            batch_ind=row["batch"], Nsours_per_batch=settings.get("Nsours_per_batch",25),
            tfft_up_factor=settings.get("tfft_up_factor",2.),
            uncert_flag=settings.get("uncert_flag",True),
            science_weights=settings.get("followup_science_weights",True))
    elif stage == "inject":
        catalogue = str(inputs/row["catalogue"]) if "catalogue" in row else None
        settings.pop("catalogue", None)
        run_injection_campaign(cfg, settings, store, out, batch_ind=row["batch"],
            catalogue=catalogue, sampling_domain=None if catalogue else "science",
            CR_thr=settings.get("CR_thr",5.), coin_dist=settings.get("coin_dist",3.),
            uncert_flag=settings.get("uncert_flag",True), save_output=True)
    else:
        raise ValueError("Unknown stage")
    products = {}
    for p in sorted(output.rglob("*")):
        if p.is_file():
            if p.suffix != ".mat" or not whosmat(p):
                raise ValueError(f"Unexpected or unreadable search product: {p}")
            products[p.relative_to(output).as_posix()] = digest(p)
    if stage != "coarse" and not products:
        raise RuntimeError("Expected a saved follow-up/injection product")
    write_json(result_dir/"manifest.json", dict(identity, row=row, status="done",
                                                products=products, report=report))
    result_dir.rename(final_dir)
    print(f"Validated {len(products)} products for {job}", flush=True)


def collect(job_dir, *, partial=False, offline=False):
    """Validate returned batches, then publish without replacing science files."""
    root, plan, rows = campaign(job_dir)
    verify_inputs(root, plan)
    active = set() if offline else queued_jobs(root, plan)
    ready, missing = [], []
    for row in rows:
        marker = None if row["job"] in active else valid_result(root, plan, row)
        if marker is None:
            missing.append(row["job"])
        else:
            ready.append((row, marker))
    if missing and not partial:
        raise RuntimeError(f"{len(missing)} unfinished jobs; collect only when all return, or use --partial")
    output = Path(plan["output"])
    files = {}
    for row, marker in ready:
        for name, sha in marker["products"].items():
            source = root/"returned"/row["job"]/"products"/name
            if name in files and files[name][1] != sha:
                raise ValueError(f"Two jobs produced incompatible {name}")
            files[name] = source, sha
    # Preflight before copying any file.
    for name, (_, sha) in files.items():
        target = output/name
        if target.exists() and (not target.is_file() or digest(target) != sha):
            raise FileExistsError(f"Refusing to overwrite incompatible product: {target}")
    for name, (source, sha) in files.items():
        target = output/name
        if target.exists():
            continue
        target.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=target.parent, delete=False) as tmp:
            temp = Path(tmp.name)
        try:
            shutil.copyfile(source, temp)
            if digest(temp) != sha:
                raise ValueError("Copied product checksum mismatch")
            # Publish atomically without replacing an existing destination.
            try:
                os.link(temp, target)
            except FileExistsError:
                if digest(target) != sha:
                    raise
        finally:
            temp.unlink()
    print(f"Collected {len(files)} verified products from {len(ready)}/{len(rows)} jobs into {output}")
    if not missing:
        write_json(root/"collected.json", {"campaign_id":plan["campaign_id"], "jobs":len(rows), "products":len(files)})
    return len(files)


def status(job_dir, *, check_queue=False):
    root, plan, rows = campaign(job_dir)
    active = queued_jobs(root, plan) if check_queue else set()
    done = pending = invalid = 0
    for row in rows:
        if row["job"] in active:
            continue
        try:
            if valid_result(root, plan, row) is not None:
                done += 1
            else:
                pending += 1
        except (ValueError, OSError, KeyError) as exc:
            print(f"INVALID {row['job']}: {exc}")
            invalid += 1
    print(f"{done} verified, {len(active)} outstanding, {pending} pending, {invalid} invalid")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    commands = p.add_subparsers(dest="action", required=True)
    g = commands.add_parser("prepare", help="Freeze a campaign and prepare its first submit file")
    g.add_argument("settings")
    g.add_argument("job_dir")
    g.add_argument("--stage", choices=STAGES, default="coarse")
    g.add_argument("--batches", type=int, help="Coarse/injection batches (follow-up derives its own)")
    g.add_argument("--accounting-group", required=True)
    g.add_argument("--accounting-user", required=True)
    g.add_argument("--igwn-env",default=IGWN_ENV)
    g.add_argument("--request-cpus",type=int,default=1)
    g.add_argument("--request-memory",type=int,default=10000)
    g.add_argument("--request-disk",type=int,default=20000)
    g.add_argument("--require-attribute",help="Optional Boolean worker ClassAd advertising the SFDB mount")
    g.add_argument("--schedd")
    s = commands.add_parser("submit",help="Recheck outstanding and returned jobs; prepare or submit remaining")
    s.add_argument("job_dir")
    for parser in (g,s):
        parser.add_argument("--include-sites", help="Comma-separated allowed GLIDEIN_Site names; empty string clears filter")
        parser.add_argument("--exclude-sites", help="Comma-separated forbidden GLIDEIN_Site names; empty string clears filter")
        parser.add_argument("--max-retries",type=int)
        parser.add_argument("--max-jobs",type=int)
        parser.add_argument("--check-queue",action="store_true")
        parser.add_argument("--submit",action="store_true",help="Actually submit; otherwise prepare only")
    c = commands.add_parser("collect")
    c.add_argument("job_dir")
    c.add_argument("--partial",action="store_true")
    c.add_argument("--offline",action="store_true",help="Only if no jobs can be queued/transferring")
    t = commands.add_parser("status")
    t.add_argument("job_dir")
    t.add_argument("--check-queue",action="store_true")
    w = commands.add_parser("worker",help=argparse.SUPPRESS)
    w.add_argument("job")
    a = vars(p.parse_args(argv))
    action = a.pop("action")
    if action == "prepare":
        prepare(a.pop("settings"), **a)
    elif action == "submit":
        schedule(**a)
    elif action == "collect":
        collect(**a)
    elif action == "status":
        status(**a)
    else:
        worker(**a)


if __name__ == "__main__":
    main()
