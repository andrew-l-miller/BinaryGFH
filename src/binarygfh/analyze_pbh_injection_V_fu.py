"""Pool compatible injection batches; Python counterpart of the MATLAB analyzer.

Input: campaign MAT files (v7, not HDF5/v7.3). Output: summary struct array
and aligned per-injection cell arrays. Distances in Mpc and volumes in Mpc^3.
"""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import numpy as np
from .storage import loadmat, list_files
from scipy.special import betaincinv
from .data import save_mat, structs
from .injection_metadata import campaign_id


def _load_batch(path):
    s=loadmat(path,simplify_cells=True)
    meta=json.loads(s["campaign_metadata_json"])
    if not meta["homogeneous"] or campaign_id(meta)!=s["campaign_id"]:
        raise ValueError(f"Invalid campaign metadata: {path}")
    for k,v in meta.items():
        if k not in s or s[k]!=v:
            raise ValueError(f"Conflicting metadata {k}: {path}")
    n=int(meta["Ninj"])
    batch=int(s["batch_ind"])
    if batch<1 or n<1 or batch!=s["batch_ind"] or n!=meta["Ninj"]:
        raise ValueError(f"Invalid batch size or index: {path}")
    arrays={k:np.asarray(s[k]).ravel() for k in
            ("d_all","h0_all","t00_all","valid","found","recovered","passed_fu")}
    if any(len(v)!=n for v in arrays.values()):
        raise ValueError(f"Inconsistent array size: {path}")
    for k in ("valid","found","recovered","passed_fu"):
        if not np.isin(arrays[k],[0,1]).all():
            raise ValueError(f"Invalid {k} mask: {path}")
        arrays[k]=arrays[k].astype(bool)
    b=np.asarray(s["best_cands"]).reshape(17,-1)
    if b.shape!=(17,n):
        raise ValueError(f"Candidate array size mismatch: {path}")
    valid,found,recovered,passed=(arrays[k] for k in ("valid","found","recovered","passed_fu"))
    if (not np.array_equal(recovered,found&(b[5]>meta["CR_thr"]))
            or np.any(recovered&~valid) or np.any(passed&~recovered)
            or int(valid.sum())!=s["num_valid"] or int(recovered.sum())!=s["num_found"]
            or int(passed.sum())!=s["num_fu"]):
        raise ValueError(f"Recovery masks/counts disagree: {path}")
    if not (np.all(np.isfinite(arrays["d_all"])) and
            np.all((arrays["d_all"]>=meta["dmin"])&(arrays["d_all"]<=meta["dmax"]))
            and np.all(np.isfinite(arrays["h0_all"])) and
            np.all(np.isfinite(arrays["t00_all"]))):
        raise ValueError(f"Invalid distances, amplitudes or epochs: {path}")
    arrays["best_cands"]=b
    return meta,batch,str(s["catalogue_fingerprint"]),arrays


def _pool(meta,entries,expected_batches):
    entries=sorted(entries,key=lambda e:e[0])
    ids=[e[0] for e in entries]
    if len(set(ids))!=len(ids):
        raise ValueError(f"Duplicate batch indices in {campaign_id(meta)}")
    if len({e[1] for e in entries})!=len(entries):
        raise ValueError(f"Repeated injection catalogue in {campaign_id(meta)}")
    last=max(ids) if expected_batches is None else expected_batches
    if last<max(ids):
        raise ValueError("Batch index exceeds expected batch count")
    missing=np.setdiff1d(np.arange(1,last+1),ids)
    if len(missing):
        print(f"WARNING {campaign_id(meta)}: missing batches {missing.tolist()}")
    pooled={k:np.concatenate([e[2][k] for e in entries],axis=1 if k=="best_cands" else 0)
            for k in entries[0][2]}
    n=len(pooled["valid"])
    nv,nr,nf=(int(pooled[k].sum()) for k in ("valid","recovered","passed_fu"))
    lo,hi=meta["dmin"]/1000,meta["dmax"]/1000
    volume=4*np.pi/3*(hi**3-lo**3)
    p=nr/nv if nv else np.nan
    do_fu=meta.get("followup_enabled",True)
    pf=nf/nv if nv and do_fu else np.nan
    eta=nf/nr if nr and do_fu else np.nan
    eta_lo=(betaincinv(nf,nr-nf+1,.025) if nf else 0.) if nr and do_fu else np.nan
    eta_hi=(betaincinv(nf+1,nr-nf,.975) if nf<nr else 1.) if nr and do_fu else np.nan
    row=dict(Duration=meta["dur"],TFFT=meta["TFFT"],Mc=meta["Mc"],
             Mcmin=meta["Mcmin"],Mcmax=meta["Mcmax"],PN_order=meta["PN_order"],
             q_mass=meta["q"],bounded_injection=meta["pn_campaign"],Nbatch=len(ids),
             Nvalid=nv,Nfound=nr,pdet=p,dmin_Mpc=lo,dmax_Mpc=hi,Vinj_Mpc3=volume,
             V_Mpc3=volume*p,Verr_Mpc3=volume*np.sqrt(p*(1-p)/max(nv,1)),
             CRthr=meta["CR_thr"],Ntrial=n,Naborted=n-nv,Nfu=nf,pdet_fu=pf,
             V_fu_Mpc3=volume*pf,Verr_fu_Mpc3=volume*np.sqrt(pf*(1-pf)/max(nv,1)),
             eta_fu=eta,eta_lo95=eta_lo,eta_hi95=eta_hi,loss_fu=1-eta,
             campaign_id=campaign_id(meta),run=meta["run"],minf=meta["minf"],
             maxf=meta["maxf"],noise=meta["noise"],Nmissing=len(missing),
             campaign_metadata_json=json.dumps(meta,sort_keys=True))
    pooled["d_all"]=pooled["d_all"]/1000
    pooled["batch_inds"]=np.asarray(ids)
    pooled["missing_batch_inds"]=missing
    return row,pooled


def analyze_pbh_injection_V_fu(rootdir,savefile=None,*,expected_batches=None,save_output=True):
    """Aggregate by full campaign identity, not rounded filenames or batch means.

    A missing batch is not an aborted batch. An all-aborted group is reported
    with NaN efficiency and volume, rather than silently dropped.
    """
    root=Path(rootdir)
    from .storage import backend
    paths=(sorted(p for folder in list_files(root,"config_FU_*")
                  for p in list_files(folder,"Vmc_FU_config_*_batch_*.mat"))
           if backend(root) else sorted(root.rglob("Vmc_FU_config_*_batch_*.mat")))
    if not paths:
        raise FileNotFoundError(f"No campaign batch files under {root}")
    if expected_batches is not None and expected_batches<1:
        raise ValueError("expected_batches must be positive")
    groups=defaultdict(list)
    metas={}
    for path in paths:
        meta,batch,fingerprint,arrays=_load_batch(path)
        key=campaign_id(meta)
        if key in metas and metas[key]!=meta:
            raise ValueError("Campaign ID collision")
        metas[key]=meta
        groups[key].append((batch,fingerprint,arrays))
    results=[_pool(metas[k],v,expected_batches) for k,v in groups.items()]
    results.sort(key=lambda x:(-x[0]["Duration"],x[0]["Mc"],x[0]["PN_order"],x[0]["campaign_id"]))
    print("\nPBH injection campaign summary (volumes in Mpc^3)")
    print(" Mc [Msun]   PN      q  batches   valid  coarse  post-FU       V          V_FU       retention")
    for row,_ in results:
        print(f"{row['Mc']:10.5g} {row['PN_order']:4g} {row['q_mass']:7g} "
              f"{row['Nbatch']:8d} {row['Nvalid']:7d} {row['Nfound']:7d} {row['Nfu']:8d} "
              f"{row['V_Mpc3']:11.4e} {row['V_fu_Mpc3']:11.4e} {row['eta_fu']:10.3f}")
        print(f"  {row['campaign_id']} | {row['run']} | d={row['dmin_Mpc']:g}--{row['dmax_Mpc']:g} Mpc"
              f" | aborted={row['Naborted']} | missing={row['Nmissing']}")
    def cells(key):
        a=np.empty((len(results),1),dtype=object)
        for i,(_,pooled) in enumerate(results):
            v=pooled[key]
            a[i,0]=v if v.ndim==2 else v.reshape(-1,1)
        return a
    out=dict(summary=structs([r for r,_ in results]),rootdir=str(root))
    for key,name in (("d_all","d_all"),("h0_all","h0_all"),("t00_all","t00_all"),
                     ("recovered","recovered_all"),("best_cands","best_cands_all"),
                     ("passed_fu","passed_fu_all"),("valid","valid_all"),
                     ("batch_inds","batch_inds_all"),("missing_batch_inds","missing_batch_inds_all")):
        out[name]=cells(key)
    if save_output:
        target=Path(savefile) if savefile is not None else root/"V_FU_summary.mat"
        save_mat(target,out)
        print(f"Saved {target}")
    return out


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rootdir")
    parser.add_argument("--output")
    parser.add_argument("--expected-batches",type=int)
    parser.add_argument("--no-save",action="store_true")
    from .storage import DEFAULT_ROOT,DEFAULT_URL,make_storage,use_storage
    parser.add_argument("--storage",choices=("filesystem","gfal"),default="filesystem")
    parser.add_argument("--storage-root",default=DEFAULT_ROOT)
    parser.add_argument("--storage-url",default=DEFAULT_URL)
    parser.add_argument("--gfal-wrapper")
    a=parser.parse_args()
    with use_storage(make_storage(vars(a))):
        analyze_pbh_injection_V_fu(a.rootdir,a.output,expected_batches=a.expected_batches,
                                   save_output=not a.no_save)


if __name__=="__main__":
    main()
