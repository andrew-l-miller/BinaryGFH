"""MATLAB-style coarse-search scheduling, batching and safe restart."""
from pathlib import Path
import numpy as np
from .data import NoUsableData, science_segments
from .injection_times import (merge_intervals, intersect_intervals, master_coverage,
                               get_independent_t0s, resolve_sampling_domain)
from .pbh_search_pm_gfh_v3 import (pbh_search_pm_gfh_v3, coarse_output_paths,
                                   existing_coarse_products)
from .progress import banner, section, field


def requested_starts(settings,start=None):
    """CLI start overrides the settings list or 'many'."""
    return settings.get("starts","many") if start is None else start


def coarse_domain(settings,domain=None):
    # Separate policy from injection sampling, but use the same site defaults.
    return resolve_sampling_domain(settings, domain if domain is not None else
                                   settings.get("search_sampling_domain","auto"))


def coarse_detectors(settings,det,start=None,domain=None):
    """Only index both detectors for laptop coverage-restricted scheduling."""
    requested=requested_starts(settings,start)
    many=isinstance(requested,str) and requested.lower()=="many"
    if many and settings.get("icwhite",0):
        raise ValueError("Synthetic noise requires explicit starts and optional Tobs")
    return ("H","L") if many and coarse_domain(settings,domain)=="sfdb" else (det,)


def matlab_coincident_segments(h,l,duration):
    """Match get_coincident_science_times: filter pair overlaps before merging."""
    h,l=np.asarray(h,float).reshape(-1,2),np.asarray(l,float).reshape(-1,2)
    rows=[]
    for lo,hi in h:
        a,b=np.maximum(lo,l[:,0]),np.minimum(hi,l[:,1])
        keep=b-a>=duration
        rows.extend(zip(a[keep],b[keep]))
    return merge_intervals(rows)


def coarse_schedule(config,settings,store,*,start=None,tobs=None,domain=None,
                    science_dir=None):
    """All nominally complete windows, before batch partitioning."""
    requested=requested_starts(settings,start)
    tobs=settings.get("Tobs") if tobs is None else tobs
    if isinstance(requested,str) and requested.lower()=="many":
        if tobs is not None:
            raise ValueError("Tobs applies only to an explicit GPS start")
        if settings.get("icwhite",0):
            raise ValueError("Synthetic noise requires explicit starts")
        mode=coarse_domain(settings,domain)
        # The MATLAB scheduler filters original H/L pair intersections by
        # duration before merging. Use the unmerged science files if supplied.
        # At CNAF this avoids indexing the other detector's SFDBs.
        raw={}
        for det in ("H","L"):
            if science_dir is not None:
                raw[det]=science_segments(Path(science_dir).expanduser()/f"Science{det}_{config.run}.txt",merge=False)
            elif det in store.segments:
                raw[det]=store.segments[det]
            else:
                raise ValueError("Provide both detectors' science segments")
        segments=matlab_coincident_segments(raw["H"],raw["L"],config.dur)
        if mode=="sfdb":
            for det in ("H","L"):
                segments=intersect_intervals(segments,master_coverage(store,det))
            segments=segments[segments[:,1]-segments[:,0]>=config.dur]
        gps=get_independent_t0s(segments,config.dur)
        section("Automatic coarse-search schedule")
        field("Sampling domain","H/L science + SFDB coverage" if mode=="sfdb" else "H/L science segments")
        field("Coincident segments",len(segments))
    else:
        gps=np.asarray(requested,float).ravel()
        if not len(gps) or not np.isfinite(gps).all():
            raise ValueError("Provide finite GPS starts or 'many'")
        if tobs is not None:
            if len(gps)!=1 or not np.isfinite(tobs) or tobs<config.dur:
                raise ValueError("Tobs requires one GPS start and at least one search duration")
            gps=gps[0]+np.arange(int(np.floor(tobs/config.dur)))*config.dur
    return np.unique(gps)


def split_search_batch(starts,batch_ind=1,nbatches=1):
    """Contiguous MATLAB floor partition, using effective batch count."""
    if int(batch_ind)!=batch_ind or int(nbatches)!=nbatches or not 1<=batch_ind<=nbatches:
        raise ValueError("Require 1 <= batch <= nbatches, both integers")
    starts=np.unique(np.asarray(starts,float))
    n=len(starts)
    effective=min(int(nbatches),n)
    if batch_ind>effective:
        return starts[:0],effective
    return starts[(batch_ind-1)*n//effective:batch_ind*n//effective],effective


def run_coarse_batch(config,settings,store,det,*,outdir=None,start=None,tobs=None,
                     domain=None,batch_ind=1,nbatches=None,science_dir=None,
                     save_pm_hm_flag=False,resume=True,runner=None):
    """Run only assigned starts; return counts and last result, not all maps."""
    if runner is None:
        runner=pbh_search_pm_gfh_v3
    nbatches=settings.get("search_batches",1) if nbatches is None else nbatches
    all_starts=coarse_schedule(config,settings,store,start=start,tobs=tobs,domain=domain,
                              science_dir=science_dir)
    starts,effective=split_search_batch(all_starts,batch_ind,nbatches)
    banner("PBH SEARCH BATCH")
    field("Batch number",f"{batch_ind} / {nbatches} ({effective} nonempty)")
    field("Detector",det+"1")
    field("Total scheduled peakmaps",len(all_starts))
    field("Requested peakmaps",len(starts))
    field("Resume completed windows","Enabled" if resume and outdir is not None else "Disabled")
    created=aborted=skipped=0
    last_result=None
    for i,t in enumerate(starts,1):
        section(f"Search window {i}/{len(starts)}")
        field("Start GPS",f"{t:.6f}")
        try:
            kwargs=dict(outdir=outdir,save_pm_hm_flag=save_pm_hm_flag)
            if resume and outdir is not None:
                paths=coarse_output_paths(config,t,det,outdir,save_pm_hm_flag)
                existing=existing_coarse_products(config,t,det,paths)
                if len(existing)==len(paths):
                    field("Window skipped","All requested products already exist")
                    skipped+=1
                    # For a one-window example preserve access to candidate data.
                    if len(starts)==1:
                        from .storage import loadmat
                        last_result=loadmat(paths["cand"],simplify_cells=True)
                    continue
                if existing:
                    field("Restart","Computing missing products; retaining compatible existing files")
                    kwargs["resume"]=True
            last_result=runner(config,t,det,store,**kwargs)
            created+=1
        except NoUsableData as exc:
            aborted+=1
            field("Window skipped",f"NO USABLE DATA: {exc}")
    section("Search batch summary")
    field("Requested",len(starts))
    field("Computed" if outdir is None else "Created",created)
    field("Already completed",skipped)
    field("No usable data / aborted",aborted)
    return dict(starts=starts,total_windows=len(all_starts),batch_ind=batch_ind,
                nbatches=nbatches,effective_batches=effective,created=created,
                skipped=skipped,aborted=aborted,last_result=last_result)
