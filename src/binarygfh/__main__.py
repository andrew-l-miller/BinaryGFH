"""Command line entry points for the five production drivers."""
import argparse,json
from dataclasses import replace
from pathlib import Path
from . import *
from .data import SFDBStore,FixtureStore,SyntheticNoiseStore,noise_output_path
from .search_times import coarse_detectors,run_coarse_batch

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",choices=["coarse","coinc","select","followup","inject"])
    p.add_argument("settings",help="JSON configuration; see README")
    p.add_argument("--det",choices=["H","L"])
    p.add_argument("--start",help="GPS start or 'many' (coarse)")
    p.add_argument("--many",action="store_const",const="many",dest="start")
    p.add_argument("--tobs",type=float)
    p.add_argument("--nbatches",type=int)
    p.add_argument("--sampling-domain",choices=("auto","science","sfdb"))
    p.add_argument("--science-fraction",type=float)
    p.add_argument("--no-resume",action="store_true")
    p.add_argument("--no-save-pm-hm",action="store_true")
    p.add_argument("--batch",type=int,default=1)
    p.add_argument("--lag",type=int,default=None)
    p.add_argument("--icwhite",type=int,choices=(0,1))
    p.add_argument("--no-save",action="store_true",help="Run without writing new output files")
    p.add_argument("--mc",type=float)
    p.add_argument("--ninj",type=int)
    p.add_argument("--dmin",type=float)
    p.add_argument("--dmax",type=float)
    p.add_argument("--pn-order",type=float)
    p.add_argument("--q",type=float)
    p.add_argument("--catalogue")
    p.add_argument("--psd-method",choices=("standard","long_hp"))
    p.add_argument("--long-psd-duration",type=float)
    p.add_argument("--long-psd-blocks",type=int)
    p.add_argument("--long-psd-mode",choices=("median","ar","raw"))
    p.add_argument("--no-followup",action="store_true")
    p.add_argument("--paired",action="store_true")
    p.add_argument("--paired-seed",type=int)
    p.add_argument("--starts",type=float,nargs="+")
    p.add_argument("--inject-before-psd",action="store_true",help="Add injections to the strain before the PSD estimate")
    p.add_argument("--no-uncertainty",action="store_true")
    p.add_argument("--allow-empty-coinc",action="store_true",help="Only after completed coincidence jobs")
    a=p.parse_args()
    s=json.loads(Path(a.settings).read_text())
    from .storage import make_storage,use_storage
    with use_storage(make_storage(s)):
        run_stage(a,s,p)


def run_stage(a,s,p):
    cfg=SearchConfig(**s["config"])
    if a.icwhite is not None: s["icwhite"]=a.icwhite
    if a.science_fraction is not None: cfg=replace(cfg,science_fraction=a.science_fraction)
    out=noise_output_path(Path(s["output"]).expanduser(),s)
    if a.stage=="coarse" and a.det is None:
        p.error("coarse requires --det")
    if a.stage in ("coarse","followup","inject"):
        detectors=(coarse_detectors(s,a.det,a.start,a.sampling_domain) if a.stage=="coarse" else ("H","L"))
        store=(SyntheticNoiseStore.from_settings(s) if s.get("icwhite",0) else
               FixtureStore({d:s["masters"][d] for d in detectors},s["science_dir"],cfg.run) if "masters" in s
               else SFDBStore({d:s["sfdb_dirs"][d] for d in detectors},s["science_dir"],cfg.run,indices=s.get("sfdb_indices")))
    if a.stage=="inject" and (a.inject_before_psd or s.get("inject_before_psd",False)):
        if s.get("icwhite",0): p.error("--inject-before-psd requires real data")
        store.inject_before_psd=True
    if a.stage=="coarse":
        run_coarse_batch(cfg,s,store,a.det,start=a.start,tobs=a.tobs,
                         domain=a.sampling_domain,batch_ind=a.batch,nbatches=a.nbatches,
                         science_dir=s.get("science_dir"),
                         outdir=out if not a.no_save else None,
                         save_pm_hm_flag=s.get("save_pm_hm_flag",False) and not a.no_save_pm_hm and not a.no_save,
                         resume=not a.no_resume)
    elif a.stage=="coinc":
        pbh_search_do_coincidences_v2(cfg,out/"cand",out/"coin" if not a.no_save else None,lag=0 if a.lag is None else a.lag,distance=s.get("coin_dist",3.))
    elif a.stage=="select":
        pbh_search_get_sig_coin_cands_v2(out/"coin",out/"sources" if not a.no_save else None,
                      CR_thr_imposed=s.get("CR_thr",5.),line_bands=s.get("line_bands"),lag=a.lag,
                      empty_run=cfg.run if a.allow_empty_coinc else None)
    elif a.stage=="followup":
        source=(out/"sources"/f"{cfg.run}_SUMMARY_fu_cands_CRthr_{s.get('CR_thr',5.):g}.mat"
                if s.get("icwhite",0) else s["source_file"])
        pbh_search_follow_up_v2(source,out/"fu" if not a.no_save else None,store,
                         batch_ind=a.batch,Nsours_per_batch=s.get("Nsours_per_batch",25),
                         tfft_up_factor=s.get("tfft_up_factor",2.),
                         uncert_flag=s.get("uncert_flag",True) and not a.no_uncertainty,
                         science_weights=s.get("followup_science_weights",True))
    elif a.stage=="inject":
        from .injection_campaign import run_injection_campaign
        for key in ("psd_method","long_psd_duration","long_psd_blocks","long_psd_mode","paired_seed"):
            if getattr(a,key) is not None:
                s[key]=getattr(a,key)
        if a.no_followup: s["followup_enabled"]=False
        if a.paired: s["paired"]=True
        run_injection_campaign(cfg,s,store,out,mc=a.mc,Ninj=a.ninj,
            dmin=a.dmin,dmax=a.dmax,PN_order=a.pn_order,q=a.q,catalogue=a.catalogue,
            starts=a.starts,batch_ind=a.batch,sampling_domain=a.sampling_domain,
            CR_thr=s.get("CR_thr",5.),coin_dist=s.get("coin_dist",3.),
            uncert_flag=s.get("uncert_flag",True) and not a.no_uncertainty,
            save_output=not a.no_save)

if __name__=="__main__":
    main()
