"""Python counterpart of ex_pbh_search_pm_gfh_v3.m: coarse-search schedule."""
if __package__:
    from ._pbh_example_common import (
        DEFAULT_SETTINGS, common_parser, make_store, repo_path,
        settings_for,
    )
else:
    from _pbh_example_common import (
        DEFAULT_SETTINGS, common_parser, make_store, repo_path,
        settings_for,
    )


def ex_pbh_search_pm_gfh_v3(config_ind=5, icwhite=None, *, settings=DEFAULT_SETTINGS,
                            det="H", start=None, output=None, save_pm_hm_flag=None, save_output=True,
                            tobs=None, batch_ind=1, nbatches=None, sampling_domain=None,
                            science_fraction=None, resume=True):
    from binarygfh import pbh_search_pm_gfh_v3
    s, cfg, out = settings_for(settings, config_ind, output, icwhite=icwhite)
    from dataclasses import replace
    from binarygfh.search_times import coarse_detectors, run_coarse_batch
    if science_fraction is not None:
        cfg=replace(cfg,science_fraction=science_fraction)
    detectors=coarse_detectors(s,det,start,sampling_domain)
    save = s.get("save_pm_hm_flag", True) if save_pm_hm_flag is None else save_pm_hm_flag
    result=run_coarse_batch(cfg,s,make_store(s,cfg.run,detectors),det,
                            start=start,tobs=tobs,batch_ind=batch_ind,nbatches=nbatches,
                            domain=sampling_domain,science_dir=repo_path(s["science_dir"]) if "science_dir" in s else None,
                            outdir=out if save_output else None,save_pm_hm_flag=save and save_output,
                            resume=resume,runner=pbh_search_pm_gfh_v3)
    # Preserve the original return type for a successful single explicit window.
    if len(result["starts"])==1 and result["last_result"] is not None and result["total_windows"]==1:
        return result["last_result"]
    return result


if __name__ == "__main__":
    p = common_parser(__doc__, config=True, positional_noise=True)
    p.add_argument("icwhite", nargs="?", type=int, choices=(0,1))
    p.add_argument("--det", choices=["H", "L"], default="H")
    p.add_argument("--start",help="GPS start or 'many'")
    p.add_argument("--many",action="store_const",const="many",dest="start")
    p.add_argument("--tobs",type=float,help="Total observation duration for one GPS start")
    p.add_argument("--batch",type=int,default=1)
    p.add_argument("--nbatches",type=int)
    p.add_argument("--sampling-domain",choices=("auto","science","sfdb"))
    p.add_argument("--science-fraction",type=float,help="Required coarse FFT science coverage (default 1)")
    p.add_argument("--no-resume",action="store_true",help="Fail rather than reuse existing products")
    p.add_argument("--no-save-pm-hm", action="store_true")
    a = p.parse_args()
    ex_pbh_search_pm_gfh_v3(a.config_ind, a.icwhite, settings=a.settings,
        det=a.det, start=a.start, output=a.output,
        save_pm_hm_flag=False if a.no_save_pm_hm else None, save_output=not a.no_save,
        tobs=a.tobs,batch_ind=a.batch,nbatches=a.nbatches,sampling_domain=a.sampling_domain,
        science_fraction=a.science_fraction,resume=not a.no_resume)
