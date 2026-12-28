"""Python counterpart of ex_pbh_inject_v3_V_calc_fu.m (real or synthetic H/L data, zero lag)."""
if __package__:
    from ._pbh_example_common import (
        DEFAULT_SETTINGS, INJECTED_MC, common_parser, make_store,
        repo_path, settings_for,
    )
else:
    from _pbh_example_common import (
        DEFAULT_SETTINGS, INJECTED_MC, common_parser, make_store,
        repo_path, settings_for,
    )


from binarygfh.injection_campaign import make_example_catalogue, run_injection_campaign


def ex_pbh_inject_v3_V_calc_fu(config_ind=1, dmax=None, Ninj=None,
        PN_order=None, q=None, *, settings=DEFAULT_SETTINGS, output=None,
        icwhite=None, catalogue=None, starts=None, dmin=None, batch_ind=1, mc=None,
        uncert_flag=True, CR_thr=5., coin_dist=3., save_output=True, sampling_domain=None):
    from binarygfh import pbh_inject_v3_V_calc_fu
    s,cfg,out=settings_for(settings,config_ind,output,icwhite=icwhite)
    store=make_store(s,cfg.run)
    # Keep the MATLAB example's small-distance, single-injection defaults.
    if catalogue is None and not s.get("catalogue"):
        if dmax is None: dmax=s.get("dmax",1.)
        if Ninj is None: Ninj=s.get("Ninj",1)
        if mc is None: mc=s.get("mc",INJECTED_MC[config_ind-1])
    return run_injection_campaign(cfg,s,store,out,dmax=dmax,Ninj=Ninj,PN_order=PN_order,q=q,
        catalogue=catalogue,starts=starts,dmin=dmin,batch_ind=batch_ind,mc=mc,
        uncert_flag=uncert_flag,CR_thr=CR_thr,coin_dist=coin_dist,save_output=save_output,
        sampling_domain=sampling_domain,path_resolver=repo_path,example_config=config_ind,
        runner=pbh_inject_v3_V_calc_fu)


if __name__ == "__main__":
    p=common_parser(__doc__,config=True,default_config=1)
    p.add_argument("dmax",nargs="?",type=float)
    p.add_argument("Ninj",nargs="?",type=int)
    p.add_argument("PN_order",nargs="?",type=float)
    p.add_argument("q",nargs="?",type=float)
    p.add_argument("--catalogue")
    p.add_argument("--starts",nargs="+",type=float,help="Override automatic injection GPS selection")
    p.add_argument("--sampling-domain",choices=("auto","science","sfdb"),
                   help="Auto: local coverage on laptop; full coincident science on CNAF")
    p.add_argument("--dmin",type=float)
    p.add_argument("--mc",type=float)
    p.add_argument("--batch",type=int,default=1)
    p.add_argument("--cr-thr",type=float,default=5.)
    p.add_argument("--coin-dist",type=float,default=3.)
    p.add_argument("--no-uncertainty",action="store_true")
    a=p.parse_args()
    ex_pbh_inject_v3_V_calc_fu(a.config_ind,a.dmax,a.Ninj,a.PN_order,a.q,
        settings=a.settings,output=a.output,icwhite=a.icwhite,catalogue=a.catalogue,starts=a.starts,
        dmin=a.dmin,batch_ind=a.batch,mc=a.mc,CR_thr=a.cr_thr,
        coin_dist=a.coin_dist,uncert_flag=not a.no_uncertainty,save_output=not a.no_save,
        sampling_domain=a.sampling_domain)
