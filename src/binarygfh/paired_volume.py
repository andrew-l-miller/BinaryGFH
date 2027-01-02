"""Strict paired, coarse-only shell analysis (distances Mpc, volumes Mpc^3)."""
import argparse
import csv
import json
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.special import betaincinv
from .psd_options import psd_options

METHODS=("standard","long_hp")


def _key(meta):
    return json.dumps({k:v for k,v in meta.items()
                       if k not in ("psd_method","dmin","dmax","highpass_stop_hz","highpass_pass_hz","highpass_kind")},sort_keys=True)


def load_pairs(root, expected_batches=None, bundles=()):
    """Require identical catalogues *in row order*, complete pairs and shells."""
    from .analyze_pbh_injection_V_fu import _load_batch
    from .storage import loadmat,backend,list_files
    groups=defaultdict(dict)
    seen=set()
    root=Path(root)
    paths=(sorted(p for folder in list_files(root,"config_FU_*")
                  for p in list_files(folder,"Vmc_FU_config_*_batch_*.mat"))
           if backend(root) else sorted(root.rglob("Vmc_FU_config_*_batch_*.mat")))
    for path in paths:
        meta,batch,fp,a=_load_batch(path)
        if meta.get("followup_enabled",True) or "paired_seed" not in meta:
            continue
        method=meta["psd_method"]
        if method not in METHODS:
            raise ValueError(f"Invalid PSD method in {path}")
        options=psd_options(method,meta["long_psd_duration"],meta["long_psd_blocks"],meta["long_psd_mode"])
        if any(meta.get(k)!=v for k,v in options.items()):
            raise ValueError(f"Incorrect A/D conditioning metadata: {path}")
        key=_key(meta)
        shell=(meta["dmin"]/1000,meta["dmax"]/1000)
        ident=(shell,batch,method)
        if ident in groups[key]:
            raise ValueError(f"Duplicate result {key} {ident}")
        raw=loadmat(path,simplify_cells=True)
        runtime=np.asarray(raw["runtime_coarse_s"],float).ravel()
        if len(runtime)!=len(a["valid"]) or not np.isfinite(runtime).all() or (runtime<0).any():
            raise ValueError(f"Invalid runtime in {path}")
        a["runtime"]=runtime
        groups[key][ident]=(fp,a)
        seen.add((meta["run"],meta["TFFT"],meta["Mc"],meta["PN_order"],meta["q"],
                  meta["dmin"],meta["dmax"],method,batch,meta["paired_seed"]))
    if not groups:
        raise ValueError("No paired coarse-only results")
    expected=defaultdict(set)
    if bundles:
        # The frozen CNAF job manifests additionally detect completely absent
        # shells and mass/waveform combinations, not just one-sided pairs.
        from .cnaf_jobs import _site,_read
        from .configurations import CONFIGS
        for bundle in map(Path,bundles):
            site=_site(bundle)
            for r in _read(bundle,"inject"):
                opts=site["injection_options"][r["job_id"]]
                ident=(site["run"],CONFIGS[int(r["config"])-1][1],float(r["mc"]),
                       float(r["pn"]),float(r["q"]),float(opts["dmin"]),float(r["dmax"]),
                       opts["psd_method"],int(r["batch"]),int(opts["paired_seed"]))
                expected[ident[:7]+(ident[9],)].add(ident[8])
                if ident not in seen:
                    raise ValueError(f"Missing planned job {bundle.name}/{r['job_id']}")
    if not bundles and (expected_batches is None or expected_batches<1):
        raise ValueError("Supply --bundle manifests or positive --expected-batches")
    result=[]
    for key,entries in groups.items():
        meta=json.loads(key)
        if bundles:
            identity=(meta["run"],meta["TFFT"],meta["Mc"],meta["PN_order"],meta["q"])
        expected_total=0
        shells=sorted({s for s,_,_ in entries})
        if bundles:
            planned={(k[5]/1000,k[6]/1000) for k in expected
                     if k[:5]==identity and k[-1]==meta["paired_seed"]}
            if set(shells)!=planned:
                raise ValueError("Results do not cover all planned shells with identical metadata")
        if shells[0][0]!=0 or any(not np.isclose(a[1],b[0],rtol=0,atol=1e-12)
                                 for a,b in zip(shells,shells[1:])):
            raise ValueError("Shells must tile continuously from zero without overlap")
        fingerprints=set()
        pairs=[]
        for shell in shells:
            batches=[]
            if bundles:
                # Compare shell edges using the exact serialized kpc values.
                known=[k for k in expected if k[:5]==identity and k[-1]==meta["paired_seed"]
                       and (k[5]/1000,k[6]/1000)==shell]
                if len(known)!=1:
                    raise ValueError(f"Shell not in supplied manifests: {shell}")
                ids=sorted(expected[known[0]])
                if ids!=list(range(1,max(ids)+1)):
                    raise ValueError(f"Missing planned batch IDs in shell {shell}")
            else:
                ids=list(range(1,expected_batches+1))
            expected_total+=2*len(ids)
            for b in ids:
                try:
                    sf,s=entries[(shell,b,"standard")]
                    lf,l=entries[(shell,b,"long_hp")]
                except KeyError as exc:
                    raise ValueError(f"Missing method/batch in shell {shell}, batch {b}") from exc
                if sf!=lf or any(not np.array_equal(s[k],l[k]) for k in ("d_all","h0_all","t00_all")):
                    raise ValueError(f"Unpaired catalogue or ordering in shell {shell}, batch {b}")
                if sf in fingerprints:
                    raise ValueError(f"Repeated catalogue in shell {shell}, batch {b}")
                fingerprints.add(sf)
                batches.append((s,l))
            pairs.append((shell,batches))
        if len(entries)!=expected_total:
            raise ValueError("Unexpected extra batch")
        result.append((meta,pairs))
    return result


def _interval(samples):
    samples=np.asarray(samples,float)
    samples=samples[np.isfinite(samples)]
    return np.quantile(samples,[.025,.975]).tolist() if len(samples) else [None,None]


def summarize(meta,pairs,*,bootstrap=2000,seed=12345,standard_cr=None,long_hp_cr=None):
    """Primary estimate counts aborted draws as misses; also report common-valid.

    Resample GPS-day clusters jointly across shells/methods, retaining matched
    outcomes and correlations from reuse of real-noise windows within each day.
    The intervals are empirical, not upper bounds on unsampled tails.
    """
    if bootstrap<0:
        raise ValueError("bootstrap must be nonnegative")
    thresholds=np.array([meta["CR_thr"] if x is None else x for x in (standard_cr,long_hp_cr)])
    if not np.isfinite(thresholds).all() or (thresholds<=0).any():
        raise ValueError("Positive finite CR thresholds required")
    rows=[]; draws=[]; blocks=[]
    for (lo,hi),batches in pairs:
        vol=4*np.pi/3*(hi**3-lo**3)
        s,l=({k:np.concatenate([b[i][k] for b in batches],axis=1 if k=="best_cands" else 0)
              for k in batches[0][i]} for i in (0,1))
        v=np.column_stack([s["valid"],l["valid"]])
        cr=np.column_stack([s["best_cands"][5],l["best_cands"][5]])
        found=np.column_stack([s["found"],l["found"]])
        rec=v&found&(cr>thresholds)
        common=v.all(axis=1)
        n=len(v)
        eff=rec.mean(axis=0)
        upper=[float(betaincinv(k+1,n-k,.95)) if k<n else 1. for k in rec.sum(axis=0)]
        row=dict(dmin_Mpc=lo,dmax_Mpc=hi,volume_Mpc3=vol,n=n,
                 standard_valid=int(v[:,0].sum()),long_hp_valid=int(v[:,1].sum()),
                 common_valid=int(common.sum()),both_aborted=int((~v.any(axis=1)).sum()),
                 mismatched_valid=int((v[:,0]!=v[:,1]).sum()),
                 standard_recovered=int(rec[:,0].sum()),long_hp_recovered=int(rec[:,1].sum()),
                 standard_only=int((rec[:,0]&~rec[:,1]).sum()),
                 long_hp_only=int((rec[:,1]&~rec[:,0]).sum()),
                 standard_eff=float(eff[0]),long_hp_eff=float(eff[1]),
                 V_standard=float(vol*eff[0]),V_long_hp=float(vol*eff[1]),
                 V_standard_common=float(vol*rec[common,0].mean()) if common.any() else None,
                 V_long_hp_common=float(vol*rec[common,1].mean()) if common.any() else None,
                 shell_upper_standard_iid=float(vol*upper[0]),shell_upper_long_hp_iid=float(vol*upper[1]),
                 runtime_standard_s=float(s["runtime"].mean()),runtime_long_hp_s=float(l["runtime"].mean()))
        rows.append(row)
        day=np.floor(s["t00_all"]/86400).astype(np.int64)
        blocks.append((vol,day,rec))
        for i in range(n):
            draws.append(dict(shell_min_Mpc=lo,shell_max_Mpc=hi,d_Mpc=float(s["d_all"][i]/1000),
                h0=float(s["h0_all"][i]),gps=float(s["t00_all"][i]),
                standard_valid=int(v[i,0]),long_hp_valid=int(v[i,1]),
                standard_found=int(found[i,0]),long_hp_found=int(found[i,1]),
                standard_recovered=int(rec[i,0]),long_hp_recovered=int(rec[i,1]),
                standard_cr=float(cr[i,0]),long_hp_cr=float(cr[i,1]),
                standard_runtime_s=float(s["runtime"][i]),long_hp_runtime_s=float(l["runtime"][i])))
    total=np.array([sum(r[k] for r in rows) for k in ("V_standard","V_long_hp")])
    ratio=float(total[1]/total[0]) if total[0]>0 else None
    days=np.unique(np.concatenate([b[1] for b in blocks]))
    rng=np.random.default_rng(seed)
    totals=[]
    # Compress each shell into cluster totals for cheap repeated bootstraps.
    counts=[]
    for vol,day,rec in blocks:
        idx=np.searchsorted(days,day)
        ns=np.bincount(idx,minlength=len(days))
        yes=np.column_stack([np.bincount(idx,weights=rec[:,i],minlength=len(days)) for i in (0,1)])
        counts.append((vol,ns,yes))
    if len(days)>1:
        for _ in range(bootstrap):
            weights=rng.multinomial(len(days),np.full(len(days),1/len(days)))
            denom=[weights@ns for _,ns,_ in counts]
            if min(denom)==0:
                continue
            totals.append(sum(vol*(weights@yes)/n for (vol,_,yes),n in zip(counts,denom)))
    bt=np.asarray(totals).reshape(-1,2)
    ratios=np.divide(bt[:,1],bt[:,0],out=np.full(len(bt),np.nan),where=bt[:,0]>0)
    combined=dict(meta=meta,methods={m:psd_options(m) for m in METHODS},standard_cr_threshold=float(thresholds[0]),long_hp_cr_threshold=float(thresholds[1]),
                  shells=rows,V_standard=float(total[0]),V_long_hp=float(total[1]),ratio=ratio,
                  distance_ratio=ratio**(1/3) if ratio is not None else None,
                  V_standard_ci95=_interval(bt[:,0]),V_long_hp_ci95=_interval(bt[:,1]),
                  difference_ci95=_interval(bt[:,1]-bt[:,0]),ratio_ci95=_interval(ratios),
                  distance_ratio_ci95=_interval(np.cbrt(ratios)),gps_day_clusters=len(days),
                  bootstrap_requested=bootstrap,bootstrap_retained=len(bt),
                  outer_shell_sampled_upper_iid_Mpc3=[rows[-1]["shell_upper_standard_iid"],rows[-1]["shell_upper_long_hp_iid"]],
                  note="Primary volumes count aborted draws as misses; common-valid volumes are conditional. "
                       "Outer-shell iid upper bounds do not constrain untested radii or correlated noise.")
    for method in METHODS:
        vals=[r[f"V_{method}_common"] for r in rows]
        combined[f"V_{method}_common"]=sum(vals) if all(v is not None for v in vals) else None
    return combined,draws


def _csv(path,rows):
    with path.open("w",newline="") as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)


def _plot(output,summary,draws):
    import matplotlib.pyplot as plt
    rows=summary["shells"]
    x=[(r["dmin_Mpc"]+r["dmax_Mpc"])/2 for r in rows]
    fig,ax=plt.subplots(2,2,figsize=(10,8))
    for method in METHODS:
        ax[0,0].plot(x,[r[f"{method}_eff"] for r in rows],"o-",label=method)
        ax[0,1].plot([r["dmax_Mpc"] for r in rows],np.cumsum([r["V_"+method] for r in rows]),"o-",label=method)
        h=np.array([d["h0"] for d in draws]); rec=np.array([d[method+"_recovered"] for d in draws])
        edges=np.geomspace(h.min(),h.max()*(1+1e-9),11)
        bins=np.digitize(h,edges)-1
        yy=[rec[bins==j].mean() if (bins==j).any() else np.nan for j in range(len(edges)-1)]
        ax[1,0].semilogx(np.sqrt(edges[:-1]*edges[1:]),yy,"o-",label=method)
    ax[0,0].set(xlabel="Shell midpoint (Mpc)",ylabel="Recovery fraction (all draws)",ylim=(0,1.05))
    ax[0,1].set(xlabel="Shell outer edge (Mpc)",ylabel="Cumulative sensitive volume (Mpc³)")
    ax[1,0].set(xlabel="Injected h0",ylabel="Recovery fraction (sampled mixture)",ylim=(0,1.05))
    matched=[d for d in draws if d["standard_found"] and d["long_hp_found"]]
    if matched:
        xx=[d["standard_cr"] for d in matched]; yy=[d["long_hp_cr"] for d in matched]
        ax[1,1].scatter(xx,yy,s=5,alpha=.5)
        lim=max(max(xx),max(yy)); ax[1,1].plot([0,lim],[0,lim],"k--")
    ax[1,1].set(xlabel="Method A CR",ylabel="Method D CR (both matched)")
    for a in ax.flat[:3]: a.legend()
    fig.tight_layout(); fig.savefig(output,dpi=150); plt.close(fig)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path,help="Locally visible or staged injection result tree")
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--expected-batches",type=int,help="Batches per shell if not supplying bundle manifests")
    p.add_argument("--bundle",type=Path,action="append",default=[])
    p.add_argument("--bootstrap",type=int,default=2000)
    p.add_argument("--seed",type=int,default=12345)
    p.add_argument("--standard-cr",type=float)
    p.add_argument("--long-hp-cr",type=float)
    p.add_argument("--plots",action="store_true")
    from .storage import DEFAULT_ROOT,DEFAULT_URL,make_storage,use_storage
    p.add_argument("--storage",choices=("filesystem","gfal"),default="filesystem")
    p.add_argument("--storage-root",default=DEFAULT_ROOT)
    p.add_argument("--storage-url",default=DEFAULT_URL)
    p.add_argument("--gfal-wrapper")
    a=p.parse_args()
    if a.expected_batches is not None and a.expected_batches<1: p.error("expected-batches must be positive")
    with use_storage(make_storage(vars(a))):
        groups=load_pairs(a.root,a.expected_batches,a.bundle)
    summaries=[]
    a.output.mkdir(parents=True,exist_ok=False)
    for i,(meta,pairs) in enumerate(groups,1):
        result,draws=summarize(meta,pairs,bootstrap=a.bootstrap,seed=a.seed,
                               standard_cr=a.standard_cr,long_hp_cr=a.long_hp_cr)
        summaries.append(result)
        prefix=a.output/f"comparison_{i:03d}"
        _csv(prefix.with_name(prefix.name+"_shells.csv"),result["shells"])
        _csv(prefix.with_name(prefix.name+"_injections.csv"),draws)
        if a.plots: _plot(prefix.with_suffix(".png"),result,draws)
    (a.output/"summary.json").write_text(json.dumps(summaries,indent=2,allow_nan=False)+"\n")
    for r in summaries:
        print(f"TFFT={r['meta']['TFFT']} Mc={r['meta']['Mc']}: "
              f"V standard={r['V_standard']:.6g}, D={r['V_long_hp']:.6g} Mpc^3; ratio={r['ratio']}")


if __name__=="__main__":
    main()
