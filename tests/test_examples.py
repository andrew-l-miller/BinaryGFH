"""Example wrapper wiring, using real configuration types but mocked data I/O."""
import importlib
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from scipy.io import savemat
from pyhough import physics, time_conversions as tc
from binarygfh.data import structs

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"examples"))


def test_example_coarse_and_coincidence():
    coarse=importlib.import_module("ex_pbh_search_pm_gfh_v3")
    coin=importlib.import_module("ex_pbh_search_do_coincidences_v2")
    with TemporaryDirectory() as d:
        out=Path(d)
        store=object()
        with patch.object(coarse,"make_store",return_value=store) as make, \
             patch("binarygfh.pbh_search_pm_gfh_v3",
                   return_value={"cand2":np.empty((17,10))}) as run:
            coarse.ex_pbh_search_pm_gfh_v3(5,0,det="L",start=1368983715,output=out)
            cfg,t,det,actual=run.call_args.args
            assert (cfg.dur,cfg.TFFT,cfg.fap)==(314,.5,.001)
            assert t==1368983715 and det=="L" and actual is store
            assert run.call_args.kwargs==dict(outdir=out,save_pm_hm_flag=True)
            assert make.call_args.args[2]==("L",)
        with patch("binarygfh.pbh_search_do_coincidences_v2",return_value=(None,[])) as run:
            coin.ex_pbh_search_do_coincidences_v2(5,output=out)
            assert run.call_args.args[0]==cfg
            assert run.call_args.args[1:]==(out/"cand",out/"coin")
            assert run.call_args.kwargs==dict(lag=0,distance=3.)


def test_example_select_and_followup():
    select=importlib.import_module("ex_pbh_search_get_sig_coin_cands_v2")
    follow=importlib.import_module("ex_pbh_search_follow_up_v2")
    with TemporaryDirectory() as d:
        out=Path(d)
        path=out/"sources"/"O4a_SUMMARY_fu_cands_CRthr_5.mat"
        path.parent.mkdir()
        path.touch()
        with patch("binarygfh.pbh_search_get_sig_coin_cands_v2",
                   return_value=(path,dict(sours_L=np.empty(0)))) as run:
            select.ex_pbh_search_get_sig_coin_cands_v2(output=out)
            assert run.call_args.args==(out/"coin",out/"sources")
            assert run.call_args.kwargs["CR_thr_imposed"]==5.
        with patch.object(follow,"make_store",return_value=None), \
             patch("binarygfh.pbh_search_follow_up_v2",
                   return_value=dict(sources_surviving=np.array([True]),source_inds=[1])) as run:
            follow.ex_pbh_search_follow_up_v2(output=out)
            assert run.call_args.args==(path,out/"fu",None)
            assert run.call_args.kwargs==dict(tfft_up_factor=2.,uncert_flag=True,
                                              batch_ind=1,Nsours_per_batch=1)


def test_example_injection_catalogue_and_dispatch():
    from _pbh_example_common import settings_for
    ex=importlib.import_module("ex_pbh_inject_v3_V_calc_fu")
    _,cfg,_=settings_for(config_ind=5)
    t=1368983715
    r=ex.make_example_catalogue(cfg,.098,1.,[t])
    s=r["source_all"][0]
    assert cfg.minf<=s["f0"]<=cfg.maxf/2 and 0<r["d_all"][0]<=1.
    assert s["kn"]==physics.calc_k(.098) and s["t00"]==tc.gps2mjd(t)
    assert s["h0"]>0 and s["h0"]==ex.make_example_catalogue(cfg,.098,1.,[t])["source_all"][0]["h0"]
    result=dict(num_found=1,num_valid=1,V=1.,V_fu=1.,eta_fu=1.)
    store=SimpleNamespace(segments={k:np.array([[t-1,t+400]]) for k in ("H","L")})
    with TemporaryDirectory() as d:
        out=Path(d)
        path=out/"mc.mat"
        savemat(path,dict(r,source_all=structs(r["source_all"])))
        with patch.object(ex,"make_store",return_value=store), \
             patch("binarygfh.pbh_inject_v3_V_calc_fu",return_value=result) as run:
            ex.ex_pbh_inject_v3_V_calc_fu(5,1.,1,3.5,1.,output=out,starts=[t])
            assert run.call_args.kwargs["PN_order"]==3.5
            assert run.call_args.kwargs["q"]==1.
            assert run.call_args.args[1]["source_all"][0]["h0"]==s["h0"]
            ex.ex_pbh_inject_v3_V_calc_fu(5,catalogue=path,output=out)
            assert run.call_args.kwargs["PN_order"] is None
            assert run.call_args.kwargs["dmax"]==1.
            assert run.call_args.args[1]["source_all"]["h0"]==s["h0"]
