"""Real-search follow-up batch (distinct from injection-efficiency veto)."""
from pathlib import Path
from time import perf_counter
from .progress import log, banner, section, field, path_text, noise_label, trial_result, followup_map_summary
import numpy as np
from .storage import loadmat
from pyhough import pbh_followup as fu
from .data import as_list,build_peakmap,NoUsableData,save_mat


def followup_loader(store,truth=None):
    def load(det,s,cfg):
        return build_peakmap(store,det,s["tstart"],cfg["dur"],cfg["tfft"],
              (cfg["minf"],cfg["maxf"]),truth=truth,heterodyne=s)
    return load


def pbh_search_follow_up_v2(sour_dir_fname,outdir,store,*,tfft_up_factor=2,
                           uncert_flag=True,batch_ind=1,Nsours_per_batch=25,science_weights=True):
    tic=perf_counter()
    r=loadmat(sour_dir_fname,simplify_cells=True)
    l,h=map(as_list,(r["sours_L"],r["sours_H"]))
    if len(l)!=len(h) or batch_ind<1 or Nsours_per_batch<1: raise ValueError("Invalid source batch")
    start=(batch_ind-1)*Nsours_per_batch
    stop=min(start+Nsours_per_batch,len(l))
    banner("PBH FOLLOW-UP BATCH")
    field("Source file",path_text(sour_dir_fname))
    field("Output directory",path_text(outdir))
    field("Noise",noise_label(store))
    field("Total sources",len(l))
    field("Batch number",batch_ind)
    field("Sources in this batch",f"{start+1} - {stop}" if stop>start else "None")
    field("FFT duration factor",f"{tfft_up_factor:g}")
    field("Uncertainty grid","Enabled" if uncert_flag else "Disabled")
    field("Science-weighted FU counts","Enabled" if science_weights else "Legacy unweighted")
    if stop<=start: field("Outcome","Nothing to follow up")
    n=9 if uncert_flag else 1
    allvetos=np.ones((max(0,stop-start),n),bool)
    no_coins=np.zeros_like(allvetos)
    thresholds=np.zeros_like(allvetos,float)
    for i,k in enumerate(range(start,stop)):
        section(f"Source {i+1}/{stop-start} (global index {k+1})")
        field("Frequency (L1, H1)",f"{l[k]['f0']:.5f}, {h[k]['f0']:.5f} Hz")
        field("Coarse CR (L1, H1)",f"{l[k].get('cr',float('nan')):.3f}, {h[k].get('cr',float('nan')):.3f}")
        field("Coarse FFT duration",f"{l[k]['tfft']:g} s")
        field("Nominal duration",f"{l[k]['dur']:g} s")
        lt,ht=fu.uncertainty_trials(l[k],uncert_flag),fu.uncertainty_trials(h[k],uncert_flag)
        for j,(ls,hs) in enumerate(zip(lt,ht)):
            section(f"  Follow-up trial {j+1}/{len(lt)}")
            field("Template freq (L1, H1)",f"{ls['f0']:.5f}, {hs['f0']:.5f} Hz",indent=4)
            maps=[]
            try:
                for det,s in (("L",ls),("H",hs)):
                    log(f"    Preparing {det}1 heterodyne...")
                    cfg=fu.followup_config(s,tfft_up_factor)
                    p,b=followup_loader(store)(det,s,cfg)
                    log(f"    Computing {det}1 follow-up Hough map...")
                    maps.append(fu.followup_map(p,b,s,cfg,science_weights=science_weights))
                    followup_map_summary(det,maps[-1])
            except fu.HeterodyneWindowError as exc:
                field("Trial outcome",f"VETO - rejected heterodyne window: {exc}",indent=4)
                no_coins[i,j]=True
                continue
            except NoUsableData as exc:
                field("Trial outcome",f"VETO - no usable peakmap: {exc}",indent=4)
                no_coins[i,j]=True
                continue
            result=fu.evaluate_trial(*maps,ls,hs,len(lt),factor=tfft_up_factor)
            trial_result(result)
            allvetos[i,j]=result["veto"]; no_coins[i,j]=result["no_coin"]
            thresholds[i,j]=result["threshold"]
            if not result["veto"] and outdir is not None:
                path=Path(outdir)/f"FU_survivor_source_{k+1:05d}_fu_{j+1:02d}.mat"
                save_mat(path,
                     dict(ss=k+1,ib=i+1,fu=j+1,batch_ind=batch_ind,Lsour=ls,Hsour=hs,
                          peaksL=maps[0]["peaks"],peaksH=maps[1]["peaks"],
                           followup_science_weights=bool(science_weights),**result))
                field("Saved survivor",path.name,indent=4)
    out=dict(allvetos=allvetos,no_coins=no_coins,CR_thr_per_sour=thresholds,
             sources_surviving=np.any(~allvetos,axis=1),source_inds=np.arange(start+1,stop+1),
             first_ind=start+1,last_ind=stop,Nsours_tot=len(l),batch_ind=batch_ind,
             Nsours_per_batch=Nsours_per_batch,tfft_up_factor=tfft_up_factor,uncert_flag=uncert_flag,
              followup_science_weights=bool(science_weights))
    section("Follow-up summary")
    field("Sources processed",len(out["source_inds"]))
    field("Sources with survivors",out["sources_surviving"].sum())
    field("Surviving trials",(~allvetos).sum())
    field("Trials without coins",no_coins.sum())
    field("Elapsed time",f"{perf_counter()-tic:.2f} s")
    if stop>start and outdir is not None:
        path=Path(outdir)/f"FU_SUMMARY_{Path(sour_dir_fname).stem}_batch_{batch_ind:04d}_sources_{start+1:05d}_{stop:05d}.mat"
        save_mat(path,out)
        field("Saved summary",path.name)
    elif outdir is None:
        field("Output status","NO FILES SAVED")
    return out
