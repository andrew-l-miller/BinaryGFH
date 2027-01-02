"""Paired Newtonian/PN injection campaign through coarse and FU recovery.

Use an explicit catalogue (source_all, d_all, t00_all) for identical
MATLAB/Python physical sources, not different language RNG streams.
"""
from dataclasses import replace
from datetime import timedelta
from pathlib import Path
from time import perf_counter
from .progress import log, banner, section, field, path_text, noise_label, config_summary, trial_result, followup_map_summary
import numpy as np
from .storage import loadmat, file_exists, backend
from pyhough import pbh_followup as fu
from pyhough.pbh_pn import initialize_pn_source
from pyhough.pbh_coincidences import pbh_coincidences
from .data import as_list,NoUsableData,save_mat
from .injection_metadata import batch_metadata, catalogue_fingerprint, campaign_id, campaign_output_path
from .pbh_search_pm_gfh_v3 import pbh_search_pm_gfh_v3,injection_match
from .pbh_search_follow_up_v2 import followup_loader


def pbh_inject_v3_V_calc_fu(config,catalogue,store,*,dmin,dmax,output=None,
                           CR_thr=5.,coin_dist=3.,uncert_flag=True,PN_order=None,q=None,output_root=None,batch_ind=1,sampling_domain="catalogue",science_weights=True,
                           psd=None,followup_enabled=True,paired_seed=None):
    from .psd_options import psd_options
    psd=psd_options() if psd is None else psd_options(psd["psd_method"],psd["long_psd_duration"],psd["long_psd_blocks"],psd["long_psd_mode"])
    if psd["psd_method"]=="long_hp" and (followup_enabled or config.TFFT not in (.5,1.)):
        raise ValueError("Long PSD comparisons require coarse-only recovery at TFFT=0.5 or 1 s")
    search_options={"psd":psd} if psd["psd_method"]=="long_hp" else {}
    tic=perf_counter()
    r=loadmat(catalogue,simplify_cells=True) if not isinstance(catalogue,dict) else catalogue
    sources=as_list(r["source_all"])
    # Explicit PN_order=0 opts into the same full-band support as positive PN.
    # When no override is passed, honor the MATLAB catalogue's waveform model.
    if q is not None and PN_order is None:
        raise ValueError("Specify PN_order together with q")
    if PN_order is not None:
        sources=[initialize_pn_source(s,PN_order,1. if q is None else q,config.maxf)
                 for s in sources]
    else:
        sources=[initialize_pn_source(s,s["PN_order"],s["q"],config.maxf)
                 if "signal_duration" in s else s for s in sources]
    distances=np.asarray(r["d_all"],float).ravel()
    gps=np.asarray(r["t00_all"],float).ravel()
    n=len(sources)
    if not(n==len(distances)==len(gps) and n and 0<=dmin<dmax and
           np.all((distances>=dmin)&(distances<=dmax))):
        raise ValueError("Invalid injection catalogue or volume")
    if int(batch_ind)!=batch_ind or batch_ind<1:
        raise ValueError("Positive integer batch index required")
    if output is not None and output_root is not None:
        raise ValueError("Use output or output_root, not both")
    meta=batch_metadata(config,sources,store,dmin,dmax,CR_thr,coin_dist,uncert_flag,
                        science_weights=science_weights)
    meta["sampling_domain"]=str(sampling_domain)
    if paired_seed is not None or not followup_enabled or psd["psd_method"]!="standard":
        meta.update(psd,followup_enabled=bool(followup_enabled))
        if paired_seed is not None:
            meta["paired_seed"]=int(paired_seed)
            meta["paired_sampling_version"]=1
    fingerprint=catalogue_fingerprint(sources,distances,gps)
    if output_root is not None:
        output=campaign_output_path(output_root,config,meta,batch_ind)
    if output is not None and file_exists(output):
        if backend(output):
            # MATLAB skips existing nonempty batches. Check actual provenance
            # and saved recovery masks before declaring a remote batch complete.
            from .analyze_pbh_injection_V_fu import _load_batch
            saved_meta,saved_batch,saved_fp,_=_load_batch(output)
            if saved_meta!=meta or saved_batch!=batch_ind or saved_fp!=fingerprint:
                raise ValueError(f"Incompatible existing injection batch: {output}")
            field("Injection batch",f"Already complete; retaining {output}")
            return loadmat(output,simplify_cells=True)
        raise FileExistsError(output)
    banner("PBH INJECTIONS AND SENSITIVE VOLUME")
    config_summary(config)
    field("Detectors","H1 + L1")
    field("Noise",noise_label(store))
    field("Requested injections",n)
    field("Distance range",f"{dmin:g} - {dmax:g} kpc")
    field("CR threshold",f"{CR_thr:g}")
    field("Coincidence radius",f"{coin_dist:g} bins")
    field("PN order override",PN_order if PN_order is not None else "Catalogue")
    field("Mass ratio (q)",q if q is not None else "Catalogue")
    field("Uncertainty grid","Enabled" if uncert_flag else "Disabled")
    field("Science-weighted FU counts","Enabled" if science_weights else "Legacy unweighted")
    field("Output directory",path_text(Path(output).parent) if output is not None else "In memory")
    valid=np.zeros(n,bool); found=np.zeros(n,bool); passed=np.zeros(n,bool)
    best=np.zeros((17,n)); dists=np.full(n,np.inf)
    # Wall-clock seconds, in catalogue order (including aborted injections).
    # NaN for a follow-up that was never attempted, not a zero-cost follow-up.
    runtime_injection_s=np.zeros(n)
    runtime_coarse_s=np.zeros(n)
    runtime_followup_s=np.full(n,np.nan)
    def report_running(i):
        now=perf_counter()
        runtime_injection_s[i]=now-injection_tic
        if np.isnan(runtime_followup_s[i]):
            runtime_coarse_s[i]=runtime_injection_s[i]
        completed=i+1
        mean_runtime=runtime_injection_s[:completed].mean()
        eta=(now-tic)/completed*(n-completed)
        nvalid=int(valid[:i+1].sum())
        recovered=valid[:i+1]&found[:i+1]&(best[5,:i+1]>CR_thr)
        nr=int(recovered.sum())
        nfu=int((recovered&passed[:i+1]).sum())
        frac=f"{nr/nvalid:.2%}" if nvalid else "N/A"
        section(f"Running recovery after {i+1}/{n} injections")
        field("Valid injections",f"{nvalid} / {i+1}")
        field("Coarse recoveries",f"{nr} / {nvalid} ({frac})")
        field("Follow-up survivors","Disabled" if not followup_enabled else f"{nfu} / {nr}" if nr else "None (no coarse recovery)")
        field("Injection runtime",f"{runtime_injection_s[i]:.2f} s")
        field("Coarse runtime",f"{runtime_coarse_s[i]:.2f} s")
        field("Follow-up runtime",f"{runtime_followup_s[i]:.2f} s" if np.isfinite(runtime_followup_s[i]) else "Not attempted")
        field("Mean injection runtime",f"{mean_runtime:.2f} s")
        field("Elapsed campaign time",str(timedelta(seconds=round(now-tic))))
        field("Estimated remaining",str(timedelta(seconds=round(eta))))
    for i,(truth,t) in enumerate(zip(sources,gps)):
        injection_tic=perf_counter()
        section(f"Injection {i+1}/{n} - source parameters")
        field("Start GPS",f"{t:.6f}")
        field("Distance",f"{distances[i]:.6g} kpc")
        field("Strain amplitude (h0)",f"{truth['h0']:.6e}")
        field("Initial frequency",f"{truth['f0']:.6f} Hz")
        field("PN order / mass ratio",f"{truth.get('PN_order',0):g} / {truth.get('q','N/A')}")
        if "mc" in truth: field("Injected chirp mass",f"{truth['mc']:.6g} Msun")
        if "signal_duration" in truth: field("In-band signal duration",f"{truth['signal_duration']:.6g} s")
        if not np.isclose(truth["n"],11/3):
            raise NotImplementedError("PBH inspiral catalogue only")
        bounded="signal_duration" in truth
        if truth.get("PN_order",0) and not bounded:
            raise ValueError("Production PN injection must have a band-exit gate")
        if bounded:
            fmax=config.maxf
        else:
            try:
                f=float(fu.frequency_track(config.dur+config.TFFT,truth["f0"],truth["kn"],truth["n"]))
                fmax=min(config.maxf,np.ceil(f)+1)
            except ValueError:
                fmax=config.maxf
        c=replace(config,maxf=fmax)
        det="H"
        try:
            h=pbh_search_pm_gfh_v3(c,t,"H",store,truth=truth,**search_options)
            det="L"
            l=pbh_search_pm_gfh_v3(c,t,"L",store,truth=truth,**search_options)
        except NoUsableData as exc:
            field("Injection outcome",f"SKIPPED - no usable {det}1 peakmap: {exc}")
            report_running(i)
            continue
        valid[i]=True
        # MATLAB injection driver uses H as candidate 1, L as candidate 2.
        coin=pbh_coincidences(h["cand2"],l["cand2"],coin_dist,l["job_info"])
        section("Coarse recovery in H1 and L1")
        field("Coincident pairs",len(coin["d"]))
        if not len(coin["d"]):
            field("Coarse outcome","LOST - no H1/L1 coincidence")
            report_running(i)
            continue
        avg=(coin["cand1"]+coin["cand2"])/2
        found[i],j,d=injection_match(avg,truth,l["hm_job"]["epoch"],coin_dist,duration=c.dur)
        best[:,i]=avg[:,j]; dists[i]=d[j]
        status="FOUND" if found[i] else "LOST"
        field("Parameter match",status+f" ({dists[i]:.3f} bins from injection)")
        field("Critical ratio (H1, L1)",f"{coin['cand1'][5,j]:.3f}, {coin['cand2'][5,j]:.3f}")
        field("Mean critical ratio",f"{best[5,i]:.3f} (threshold {CR_thr:g})")
        if followup_enabled and found[i] and best[5,i]>CR_thr:
            followup_tic=perf_counter()
            runtime_coarse_s[i]=followup_tic-injection_tic
            h0=fu.source_from_candidate(coin["cand1"][:,j],t,[c.minf,c.maxf],"H")
            l0=fu.source_from_candidate(coin["cand2"][:,j],t,[c.minf,c.maxf],"L")
            # Use the same actual source for both detectors (zero lag).
            lt,ht=fu.injection_uncertainty_trials(l0,h0,uncert_flag,cr_threshold=CR_thr)
            lm,hm=[],[]
            loader=followup_loader(store,truth)
            # Match production early exit, cache failed trials for cross-grid rescue.
            for j,(ls,hs) in enumerate(zip(lt,ht),1):
                section(f"  Injection follow-up trial {j}/{len(lt)}")
                field("Template freq (L1, H1)",f"{ls['f0']:.5f}, {hs['f0']:.5f} Hz",indent=4)
                maps=[]
                for det,s in (("L",ls),("H",hs)):
                    try:
                        log(f"    Preparing {det}1 heterodyne...")
                        cfg=fu.followup_config(s,2.,ref_fraction=config.ref_perc_time,injection_source=truth)
                        p,b=loader(det,s,cfg)
                        log(f"    Computing {det}1 follow-up Hough map...")
                        maps.append(fu.followup_map(p,b,s,cfg,science_weights=science_weights))
                        followup_map_summary(det,maps[-1])
                    except fu.HeterodyneWindowError as exc:
                        field(f"{det}1 template",f"REJECTED - {exc}",indent=4)
                        maps.append(dict(cand2=np.empty((11,0))))
                    except NoUsableData as exc:
                        field(f"{det}1 peakmap",f"UNUSABLE - {exc}",indent=4)
                        maps.append(dict(cand2=np.empty((11,0))))
                lm.append(maps[0]); hm.append(maps[1])
                decision=fu.evaluate_injection_trial(*maps,ls,hs,cr_threshold=CR_thr)
                trial_result(decision)
                if not decision["veto"]:
                    passed[i]=True
                    break
            if not passed[i] and len(lt)>1:
                log("  Trying cross-grid follow-up rescue...")
                scores,no_pair=fu.injection_grid_scores(lm,hm,lt,ht)
                passed[i]=fu.replay_injection_grid(scores,no_pair,CR_thr)["passed"]
                field("Cross-grid rescue","SURVIVES" if passed[i] else "VETO")
            field("Follow-up outcome","SURVIVES" if passed[i] else "VETO")
            runtime_followup_s[i]=perf_counter()-followup_tic
        else:
            field("Follow-up outcome","Disabled" if not followup_enabled else "Not attempted - coarse match/CR requirement not met")
        report_running(i)
    recovered=valid&found&(best[5]>CR_thr)
    num_valid=int(valid.sum()); num_found=int(recovered.sum())
    if not num_valid:
        log(f"All {n} catalogue injections aborted; no sensitive volume calculated.")
        # Retain aborted batches for campaign accounting; volume is undefined.
    volume=4*np.pi/3*(dmax**3-dmin**3)
    pdet=num_found/num_valid if num_valid else np.nan
    pdet_fu=int((recovered&passed).sum())/num_valid if num_valid and followup_enabled else np.nan
    out=dict(V=volume*pdet,Verr=volume*np.sqrt(pdet*(1-pdet)/max(num_valid,1)),
             V_fu=volume*pdet_fu,Verr_fu=volume*np.sqrt(pdet_fu*(1-pdet_fu)/max(num_valid,1)),
             pdet=pdet,pdet_fu=pdet_fu,eta_fu=int((recovered&passed).sum())/num_found if num_found and followup_enabled else np.nan,
             num_found=num_found,num_valid=num_valid,found=found,valid=valid,passed_fu=passed,
             recovered=recovered,best_cands=best,dists_from_inj=dists,d_all=distances,
             h0_all=np.asarray([s["h0"] for s in sources]),t00_all=gps,
             source_all=np.asarray(sources,dtype=object))
    # Flat fields allow the existing MATLAB analysis to read these MAT files.
    import json
    out.update({k:v for k,v in meta.items() if v is not None})
    out.update(duration=config.dur,batch_ind=int(batch_ind),num_fu=int(passed.sum()),
               num_aborted_inj=n-num_valid,Vinj=volume,
               campaign_metadata_json=json.dumps(meta,sort_keys=True),
               campaign_id=campaign_id(meta),catalogue_fingerprint=fingerprint)
    section("Injection campaign summary")
    field("Requested injections",n)
    field("Valid injections",num_valid)
    field("Aborted injections",n-num_valid)
    field("Coarse recoveries",f"{num_found}/{num_valid} ({pdet:.2%})")
    field("Post-FU recoveries",f"{int((recovered&passed).sum())}/{num_valid} ({pdet_fu:.2%})" if followup_enabled else "Disabled")
    field("Follow-up retention",f"{out['eta_fu']:.2%}" if num_found else "N/A (no recoveries)")
    section("Sensitive volume")
    field("Injection volume",f"{volume:.6e} kpc^3")
    field("Coarse volume (V)",f"{out['V']:.6e} +/- {out['Verr']:.6e} kpc^3")
    field("Post-FU volume (V_fu)",f"{out['V_fu']:.6e} +/- {out['Verr_fu']:.6e} kpc^3")
    section("Runtime summary (wall clock)")
    attempted=np.isfinite(runtime_followup_s)
    campaign_runtime=perf_counter()-tic
    out.update(runtime_injection_s=runtime_injection_s,
               runtime_coarse_s=runtime_coarse_s,
               runtime_followup_s=runtime_followup_s,
               runtime_campaign_s=campaign_runtime,
               runtime_mean_injection_s=float(runtime_injection_s.mean()),
               runtime_mean_coarse_s=float(runtime_coarse_s.mean()),
               runtime_total_followup_s=float(np.nansum(runtime_followup_s)),
               runtime_mean_followup_s=float(runtime_followup_s[attempted].mean()) if attempted.any() else np.nan,
               runtime_num_followups=int(attempted.sum()))
    field("Elapsed time",f"{campaign_runtime:.2f} s")
    field("Mean injection runtime",f"{out['runtime_mean_injection_s']:.2f} s")
    field("Mean coarse runtime",f"{out['runtime_mean_coarse_s']:.2f} s")
    field("Follow-ups attempted",int(attempted.sum()))
    field("Total follow-up runtime",f"{out['runtime_total_followup_s']:.2f} s")
    field("Mean follow-up runtime",f"{out['runtime_mean_followup_s']:.2f} s" if attempted.any() else "N/A")
    if output is not None:
        save_mat(output,out)
        field("Saved result",Path(output).name)
    else:
        field("Output status","NO FILES SAVED")
    return out
