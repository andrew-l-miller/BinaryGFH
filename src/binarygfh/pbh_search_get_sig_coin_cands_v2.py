"""Select significant pairs and produce source-file batches."""
from pathlib import Path
from .progress import log, banner, section, field, path_text
import numpy as np
from .storage import loadmat, list_files
from scipy.special import erfcinv
from pyhough import pbh_followup as fu
from pyhough.pbh_coincidences import candidate_matrix
from .data import as_list,structs,save_mat
from .pbh_search_pm_gfh_v3 import SearchConfig,k_grid


def pbh_search_get_sig_coin_cands_v2(coin_dir,fu_cand_outdir,*,fap=.01,
                                    CR_thr_imposed=5.,line_bands=None,lag=None,empty_run=None):
    L=[]; H=[]; tL=[]; tH=[]; sl=[]; sh=[]; masks=[]; progression=[]
    run=None
    files=list_files(coin_dir,"COIN_*.mat")
    if lag is not None:
        files=[p for p in files if p.name.endswith(f"_lag_{lag}_.mat")]
    banner("PBH SIGNIFICANT CANDIDATE SELECTION")
    field("Coincidence directory",path_text(coin_dir))
    field("Input files",len(files))
    field("Imposed CR threshold",CR_thr_imposed)
    field("False alarm probability",fap)
    field("Line veto", "Enabled" if line_bands is not None else "Disabled")
    for i,path in enumerate(files,1):
        section(f"Coincidence file {i}/{len(files)}")
        r=loadmat(path,simplify_cells=True)
        c=SearchConfig(**{k:r[k] for k in ("minf","maxf","TFFT","dur","Mcmin","Mcmax","run")})
        if run is not None and c.run!=run: raise ValueError("Mixed observing runs")
        run=c.run
        epochs=np.asarray(r["coin_t0s"]).reshape(-1,2)
        records=as_list(r["coins"])
        if len(records)!=len(epochs): raise ValueError("Coincidence epoch mismatch")
        npts=(int(np.floor((c.maxf-c.minf)*c.TFFT))+1)*len(k_grid(c))*int(r["num_coin_files"])
        thr=np.sqrt(2)*erfcinv(2*fap/npts)
        field("Search configuration",f"{c.run}, {c.minf:g}-{c.maxf:g} Hz, TFFT {c.TFFT:g} s")
        field("Chirp mass range",f"{c.Mcmin:.6g} - {c.Mcmax:.6g} Msun")
        field("Number of trials",f"{npts:,}")
        field("Trial-factor CR",f"{thr:.3f} (diagnostic only)")
        ncoin=nkeep=ntrial=nsub=0
        nveto=0
        for co,(tl,th) in zip(records,epochs):
            l,h=candidate_matrix(co["cand1"]),candidate_matrix(co["cand2"])
            if l.shape!=h.shape: raise ValueError("Unpaired coincidence records")
            a,b=l[5],h[5]; mean=(a+b)/2
            good=np.isfinite(a)&np.isfinite(b)&(a!=0)&(b!=0)&(abs(a)<100)&(abs(b)<100)
            keep=good&(mean>=CR_thr_imposed)
            ncoin+=len(a); nkeep+=keep.sum()
            ntrial+=np.sum(good&(mean>=thr)); nsub+=np.sum(keep&(mean<thr))
            l,h=l[:,keep],h[:,keep]
            pairs,mask=fu.prepare_followup_candidates(l,h,tl,th,[c.minf,c.maxf],
                               cr_threshold=CR_thr_imposed,line_bands=line_bands)
            L.append(l); H.append(h); tL.extend([tl]*l.shape[1]); tH.extend([th]*h.shape[1])
            nveto+=len(pairs)
            masks.extend(mask); sl.extend(a for a,b in pairs); sh.extend(b for a,b in pairs)
        field("Coincident pairs",ncoin)
        field("Above imposed CR",nkeep)
        field("Above trial-factor CR",ntrial)
        field("Below trial-factor only",nsub)
        field("After line/source veto",f"{nveto} / {nkeep}")
        progression.append(dict(tag=c.tag,Npts=npts,CRthr=thr,Coincident=ncoin,
               Imposed=nkeep,AfterCRThreshold=ntrial,SubThreshold=nsub))
    if run is None:
        log("No COIN files available; candidate selection cannot start.")
        if empty_run is None:
            raise FileNotFoundError("No COIN files")
        # Only a completed coincidence campaign may explicitly request an
        # empty source summary, for configurations with no coincident pairs.
        run=empty_run
        L=[np.empty((17,0))]; H=[np.empty((17,0))]
    data=dict(sours_L=structs(sl),sours_H=structs(sh),L_cand_to_fu=np.hstack(L),
             H_cand_to_fu=np.hstack(H),tL_to_fu=np.asarray(tL),tH_to_fu=np.asarray(tH),
             keep_veto=np.asarray(masks,bool),CR_thr_imposed=CR_thr_imposed,CR_abs_max=100,
             progression=structs(progression))
    path=(Path(fu_cand_outdir)/f"{run}_SUMMARY_fu_cands_CRthr_{CR_thr_imposed:g}.mat"
          if fu_cand_outdir is not None else None)
    section("Selection summary")
    field("Total coincident pairs",sum(p["Coincident"] for p in progression))
    field("Above imposed CR",sum(p["Imposed"] for p in progression))
    field("Sources for follow-up",len(sl))
    if not sl: field("Outcome","No significant candidates")
    if path is not None:
        save_mat(path,data)
        field("Saved source file",path_text(path))
    else:
        field("Output status","NO FILES SAVED")
    return path,data
