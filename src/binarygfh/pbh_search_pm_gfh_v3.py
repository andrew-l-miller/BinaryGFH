"""Coarse BinaryGFH-v2 search and compatible MAT outputs."""
from dataclasses import dataclass, asdict
from pathlib import Path
from .storage import loadmat, file_exists, materialize
from time import perf_counter
from .progress import log, banner, section, field, path_text, noise_label, config_summary
import numpy as np
from pyhough import gfh, physics, pm, cand_sel, time_conversions as tc
from pyhough.pbh_pn import recovery_reference
from .data import build_peakmap, save_mat, NoUsableData

@dataclass(frozen=True)
class SearchConfig:
    minf: float
    maxf: float
    TFFT: float
    dur: float
    Mcmin: float
    Mcmax: float
    run: str
    fap: float=1e-3
    ref_perc_time: float=.5
    science_fraction: float=1.

    def __post_init__(self):
        if not (0<self.minf<self.maxf and 0<self.Mcmin<self.Mcmax
                and 0<self.TFFT<self.dur and 0<self.fap<1
                and 0<=self.ref_perc_time<=1 and 0<self.science_fraction<=1):
            raise ValueError("Invalid PBH configuration")

    @property
    def tag(self):
        def fmt(v,width):
            return f"{int(v):0{width}d}" if float(v).is_integer() else f"{v:.6e}"
        return "_".join(fmt(v,w) for v,w in zip(
            (self.minf,self.maxf,self.TFFT,self.Mcmin,self.Mcmax,self.dur),(4,4,6,4,4,6)))


def k_grid(c,truth=None):
    k,_=gfh.andrew_long_transient_grid_k(c.TFFT,[c.minf,c.maxf],
        [physics.calc_fdot_chirp(c.Mcmin,c.minf),physics.calc_fdot_chirp(c.Mcmax,c.maxf)],c.dur,11/3)
    k=np.asarray(k).ravel()
    mc=physics.calc_mc_with_k(k)
    k=k[(mc>c.Mcmin)&(mc<c.Mcmax)]
    if truth is not None and len(k)>200:
        lo=np.argmin(abs(k-abs(truth["kn"])/1.15))
        hi=np.argmin(abs(k-abs(truth["kn"])*1.15))
        k=k[lo:hi+1]
    if len(k)<2:
        raise ValueError("Need at least two k bins")
    return k


def injection_match(cand,truth,epoch,distance=3,*,duration=None):
    if not cand.size:
        return False,None,np.empty(0)
    n=truth["n"]
    if truth.get("PN_order",0)>0:
        if duration is None:
            raise ValueError("PN recovery requires search duration")
        ref=recovery_reference(truth,epoch,duration)
        x,k=ref["x0"],abs(ref["kn"])
    else:
        x=physics.shift_x0_by_time(truth["f0"]**(1-n),truth["kn"],(epoch-truth["t00"])*86400,n)
        k=abs(truth["kn"])
    d=np.sqrt(((cand[0]-x)/cand[12])**2+((abs(cand[3])-k)/cand[7])**2+(cand[6]-n)**2)
    close=np.flatnonzero(d<=distance)
    i=close[np.argmax(cand[5,close])] if len(close) else np.argmin(d)
    return bool(len(close)),int(i),d


def search_peakmap(c,start,det,peaks,basic,*,truth=None):
    """Numerical driver, also usable for isolated downstream regression."""
    section("Generalized Frequency Hough" if truth is not None else "2. Generalized Frequency Hough")
    log("  Computing peak probability and Hough grid...")
    p0=pm.calc_p0_empirical(peaks[3],np.asarray(basic["index"],int)-1,len(basic["freqs"]))
    k=k_grid(c,truth)
    epoch=float(tc.gps2mjd(start+c.dur*c.ref_perc_time))
    config=gfh.make_hm_job_struct(c.minf,c.maxf,c.TFFT,c.dur,11/3,c.ref_perc_time,k,epoch)
    mc=physics.calc_mc_with_k(k)
    field("Actual chirp mass grid",f"{mc.min():.6g} - {mc.max():.6g} Msun")
    log("  Computing generalized Hough number counts...")
    counts,info=gfh.LongT_GENERALIZED_fasthough_nonuni(peaks,config)
    field("Hough map (x, k)",f"{len(info['gridx'])} x {len(k)} ({counts.size:,} pixels)")
    log("  Computing noise background and critical ratio...")
    mu,st=gfh.vary_p0_hfdf_compute_mu_sigma_nonuni_grids(info["gridx"],k,11/3,c.TFFT,basic,epoch,p0)
    cr=cand_sel.critical_ratio(counts.T,mu,st)
    info.update(MU=mu,ST=st)
    quota=max(10,int(np.floor(counts.size*c.fap)))
    finite=cr[np.isfinite(cr)]
    field("Valid CR pixels",f"{finite.size:,} / {cr.size:,}")
    if finite.size:
        field("Critical ratio (CR)",f"mean {np.mean(finite):.3f}, std {np.std(finite):.3f}")
        field("Maximum CR",f"{np.max(finite):.3f}")
    else:
        field("Critical ratio (CR)","Undefined for every pixel; no candidates")
    section("Candidate selection and exposure" if truth is not None else "3. Candidate selection and science exposure")
    log("  Selecting Hough candidates...")
    cand,job=cand_sel.select_cands_transients_nonuni(cr,info,quota)
    # Keep MATLAB candidate padding in files; downstream normalizes it.
    asd=np.asarray(basic["allsps"])
    science=np.asarray(basic["is_science"],bool).ravel()
    valid=science & np.all(np.isfinite(asd)&(asd>0),axis=1)
    if not valid.any():
        raise NoUsableData("No valid science spectra")
    psd=asd[valid]**2
    live=valid.sum()*c.TFFT/2
    spec=dict(Sn_arth=np.median(psd,axis=0),Sn_avg=np.mean(psd,axis=0),
              fss=basic["freqs"],livetime=live)
    veto=1-science.mean()
    field("Search livetime",f"{live:.1f} s ({100*live/c.dur:.1f}% of nominal)")
    field("Science-vetoed spectra",f"{100*veto:.2f}%")
    field("Usable spectra",f"{int(valid.sum()):,} / {len(valid):,}")
    field("Selected candidates",f"{np.any(cand != 0,axis=0).sum()} / {quota} requested")
    field("Candidate matrix",f"{cand.shape[0]} x {cand.shape[1]} (incl. padding)")
    info.update(livetime=live,perc_veto_spec=veto)
    out=dict(asdict(c),t00=start,det=det,Tobs=c.dur,which_hough="gfh_nonuni",overlap=1,
        rootkcand=max(10,int(np.floor(np.sqrt(counts.size*c.fap)))),cand2=cand,
        job_info=job,hm_job=info,hfdf=dict(y=counts.T),CR=cr,pout=peaks,basic_info=basic,
        p0_emp=p0,Sn_fs=spec,livetime=live,perc_veto_spec=veto,found=False,
        best=np.zeros(17),h0emp=0.)
    if truth is not None:
        from pyhough.pbh_coincidences import candidate_matrix
        valid_cand=candidate_matrix(cand)
        found,i,d=injection_match(valid_cand,truth,epoch,duration=c.dur)
        status="FOUND" if found else "LOST"
        detail=f"; CR {valid_cand[5,i]:.3f}, distance {d[i]:.3f} bins" if i is not None else "; no candidates"
        field(f"{det}1 injection recovery",status+detail)
        out.update(sour=truth,found=found,best=valid_cand[:,i] if i is not None else np.zeros(17))
    return out


def coarse_output_paths(config,start,det,outdir,save_pm_hm_flag=False,truth=None):
    """Preserve integer GPS filenames; do not alias distinct fractional starts."""
    stamp=np.format_float_positional(float(start),trim="-")
    prefix=f"{config.tag}_{stamp}_"
    if truth is not None:
        prefix+=f"{np.log10(truth['h0']):.6f}_"
    kinds=("cand","pm","hm") if save_pm_hm_flag else ("cand",)
    return {k:Path(outdir)/k/f"config_{config.tag}"/f"{det}_{k}_{prefix}.mat" for k in kinds}


def existing_coarse_products(config,start,det,paths):
    """Check metadata before resuming; never mix different science thresholds."""
    expected=dict(asdict(config),t00=start,det=det,which_hough="gfh_nonuni")
    existing={}
    for kind,path in paths.items():
        if not file_exists(path):
            continue
        # Load only metadata for large PM/HM files; load candidate matrix as well.
        required={"cand":"cand2","pm":"pout","hm":"hfdf"}[kind]
        from scipy.io import whosmat
        if required not in {name for name,_,_ in whosmat(materialize(path))}:
            raise ValueError(f"Incomplete search product: {path}")
        r=loadmat(path,simplify_cells=True,variable_names=list(expected)+(["cand2"] if kind=="cand" else []))
        # Old Python products used .99 and did not save this field.
        r.setdefault("science_fraction",.99)
        for key,value in expected.items():
            if key not in r or not np.array_equal(r[key],value):
                raise ValueError(f"Cannot resume {path}: incompatible {key}; use a separate output directory")
        existing[kind]=r
    return existing


def pbh_search_pm_gfh_v3(config, start, det, store, *, truth=None, outdir=None, save_pm_hm_flag=False,
                          resume=False, psd=None):
    """One window. Batch drivers call this with each requested GPS start."""
    if psd and psd.get("psd_method")=="long_hp" and (truth is None or outdir is not None):
        raise ValueError("Long PSD is currently scoped to in-memory coarse injection recovery")
    tic=perf_counter()
    paths=coarse_output_paths(config,start,det,outdir,save_pm_hm_flag,truth) if outdir is not None else {}
    if resume and truth is not None and paths:
        raise ValueError("Injection products must not be resumed from search filenames")
    existing=existing_coarse_products(config,start,det,paths) if resume else {}
    if paths and len(existing)==len(paths):
        field("Window skipped","All requested products already exist")
        return loadmat(paths["cand"],simplify_cells=True)
    if not resume and any(file_exists(p) for p in paths.values()):
        raise FileExistsError(next(p for p in paths.values() if file_exists(p)))
    if truth is not None and outdir is None:
        section(f"{det}1 coarse injection search")
        field("Search band",f"{config.minf:g} - {config.maxf:g} Hz")
    else:
        banner(f"PBH COARSE SEARCH - {det}1")
        config_summary(config)
        field("Start GPS",f"{start:.6f}")
        field("Noise",noise_label(store))
        field("FFT overlap","50%")
        field("Output directory",path_text(outdir))
        if truth is not None:
            field("Injected frequency",f"{truth['f0']:.6f} Hz")
            field("Injected strain",f"{truth['h0']:.6e}")
            field("PN order",f"{truth.get('PN_order',0):g}")
    section("Peakmap construction" if truth is not None else "1. Peakmap construction")
    try:
        peaks,basic=build_peakmap(store,det,start,config.dur,config.TFFT,
                                  (config.minf,config.maxf),truth=truth,science_fraction=config.science_fraction,
                                  **(psd or {}))
    except NoUsableData as exc:
        log(f"  No usable peakmap -- {exc}")
        raise
    field("Peakmap elapsed time",f"{perf_counter()-tic:.2f} s")
    result=search_peakmap(config,start,det,peaks,basic,truth=truth)
    if basic.get("icwhite",0):
        result.update({k:basic[k] for k in ("icwhite","noise_seed","noise_amp","noise_sample_rate","noise_normw")})
    if outdir is not None:
        exclude={"pout","basic_info","p0_emp","hfdf"}
        section("4. Save search products")
        # Write candidate last so new interrupted searches have no completion marker.
        for kind in ("pm","hm","cand"):
            if kind not in paths:
                continue
            label={"cand":"Candidates","pm":"Peakmap","hm":"Hough map"}[kind]
            if kind in existing:
                field(label,"Already exists (retained)")
                continue
            if kind=="cand": data={k:v for k,v in result.items() if k not in exclude}
            elif kind=="hm": data={k:v for k,v in result.items() if k not in {"pout","basic_info","p0_emp"}}
            else: data={k:v for k,v in result.items() if k not in {"hfdf","CR","hm_job","cand2","job_info"}}
            save_mat(paths[kind],data)
            field(label,f"Saved to {kind}/")
    if outdir is None and truth is None:
        field("Output status","NO FILES SAVED")
    field("Window complete",f"{det}1; elapsed {perf_counter()-tic:.2f} s")
    return result
