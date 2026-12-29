"""Small production I/O + orchestration tests; no GW data downloads."""
import tempfile
from pathlib import Path
import numpy as np
import pytest
from scipy.io import loadmat
from pyhough import physics,time_conversions as tc
from binarygfh import SearchConfig,pbh_search_do_coincidences_v2,pbh_search_get_sig_coin_cands_v2
from binarygfh.data import save_mat,science_flags,as_list
from binarygfh.pbh_search_pm_gfh_v3 import injection_match
from binarygfh.compare_production import compare_files

T0=1368983715
CFG=SearchConfig(71,169,.5,314,.069312939695989,.1,"O4a")

def candidate():
    n=11/3; k=float(physics.calc_k(.09)); f=95.; x=f**(1-n)
    return np.array([x,0,0,k,30,8,n,k/100,float(tc.gps2mjd(T0+157)),
                     314,2,0,x/100,f,k*f**n,10,3.])


def test_coincidence_and_selection_files():
    with tempfile.TemporaryDirectory() as d:
        root=Path(d)
        c=candidate()
        meta=dict(minf=CFG.minf,maxf=CFG.maxf,TFFT=CFG.TFFT,dur=CFG.dur,
                  Mcmin=CFG.Mcmin,Mcmax=CFG.Mcmax,run=CFG.run,which_hough="gfh_nonuni",
                  rootkcand=10,fap=.001,t00=T0,job_info=dict(dx=c[12]),
                  Sn_fs=dict(Sn_arth=np.ones(50),fss=np.arange(50)*2+70.))
        for det in ("L","H"):
            save_mat(root/"cand"/f"config_{CFG.tag}"/f"{det}_cand_test.mat",
                     dict(meta,det=det,cand2=c[:,None]))
        path,coins=pbh_search_do_coincidences_v2(CFG,root/"cand",root/"coin")
        assert path.exists() and len(coins)==1
        assert len(coins[0]["d"])==1 and coins[0]["d"][0]==0
        source_file,r=pbh_search_get_sig_coin_cands_v2(root/"coin",root/"sources")
        assert source_file.exists()
        s=loadmat(source_file,simplify_cells=True)
        assert len(as_list(s["sours_L"]))==1
        assert s["sours_H"]["f0"]==c[13]
        assert s["sours_H"]["tstart"]==T0
        compare_files("coin",path,path)
        compare_files("select",source_file,source_file)
        no_path,empty=pbh_search_do_coincidences_v2(CFG,root/"cand",root/"coin",lag=1)
        assert no_path is None and not empty


def test_science_and_matching():
    flags=science_flags(np.array([T0,T0+1,T0+3]),.5,
                        np.array([[T0,T0+2]]),.99)
    np.testing.assert_array_equal(flags,[True,True,False])
    c=candidate()
    # Reference truth already at candidate epoch.
    truth=dict(f0=c[13],kn=c[3],n=c[6],t00=c[8])
    found,i,d=injection_match(c[:,None],truth,c[8])
    assert found and i==0 and d[0]==0


@pytest.mark.parametrize("science_weights", [None, False])
def test_followup_batch_and_injection_scheduler(science_weights):
    """Control the lower-level result here; the physics is tested separately."""
    from unittest.mock import patch
    import importlib
    from pyhough import pbh_followup as fu
    from binarygfh.data import structs
    follow=importlib.import_module("binarygfh.pbh_search_follow_up_v2")
    inject=importlib.import_module("binarygfh.pbh_inject_v3_V_calc_fu")
    mode={} if science_weights is None else dict(science_weights=science_weights)
    expected=True if science_weights is None else science_weights
    c=candidate()
    l=fu.source_from_candidate(c,T0,[71,169],"L")
    h=fu.source_from_candidate(c,T0,[71,169],"H")
    with tempfile.TemporaryDirectory() as d:
        root=Path(d)
        path=root/"sources.mat"
        save_mat(path,dict(sours_L=structs([l,l]),sours_H=structs([h,h])))
        result=dict(veto=False,no_coin=False,threshold=5.,coin=dict(cand1=[],cand2=[],d=[]),
                    Lcand=np.zeros(11),Hcand=np.zeros(11),nc_L_new=10.,nc_H_new=10.)
        with patch.object(follow,"followup_loader",return_value=lambda *a:(np.empty((5,0)),{})), \
             patch.object(fu,"followup_map",return_value=dict(peaks=np.empty((5,0)))) as maps, \
             patch.object(fu,"evaluate_trial",return_value=result):
            out=follow.pbh_search_follow_up_v2(path,root/"fu",None,uncert_flag=False,
                                                batch_ind=2,Nsours_per_batch=1,**mode)
        assert maps.call_count==2
        assert all(call.kwargs["science_weights"] is expected for call in maps.call_args_list)
        assert out["followup_science_weights"] is expected
        np.testing.assert_array_equal(out["source_inds"],[2])
        assert out["sources_surviving"].all()
        assert (root/"fu"/"FU_survivor_source_00002_fu_01.mat").exists()
        truth=dict(n=c[6],kn=c[3],f0=71.25,t00=float(tc.gps2mjd(T0)),h0=1e-22)
        c[0]=physics.shift_x0_by_time(truth["f0"]**(1-truth["n"]),truth["kn"],157,truth["n"])
        c[13]=c[0]**(-1/(truth["n"]-1)); c[14]=c[3]*c[13]**c[6]
        coarse=dict(cand2=c[:,None],hm_job=dict(epoch=c[8]),job_info=dict(dx=c[12]))
        cat=dict(source_all=[truth],d_all=[1.5],t00_all=[T0])
        with patch.object(inject,"pbh_search_pm_gfh_v3",return_value=coarse), \
             patch.object(inject,"followup_loader",return_value=lambda *a:(np.empty((5,0)),{})), \
             patch.object(fu,"followup_config",return_value={}), \
             patch.object(fu,"followup_map",return_value={}) as maps, \
             patch.object(fu,"evaluate_injection_trial",return_value=dict(veto=False)):
            out=inject.pbh_inject_v3_V_calc_fu(CFG,cat,None,dmin=1,dmax=2,uncert_flag=False,**mode)
        assert maps.call_count==2
        assert all(call.kwargs["science_weights"] is expected for call in maps.call_args_list)
        assert out["followup_science_weights"] is expected
        import json
        from binarygfh.injection_metadata import campaign_id
        meta=json.loads(out["campaign_metadata_json"])
        assert meta["followup_science_weights"] is expected
        assert campaign_id(dict(meta,followup_science_weights=not expected))!=out["campaign_id"]
        assert out["num_found"]==out["num_valid"]==1 and out["passed_fu"][0]
        np.testing.assert_allclose(out["V"],4*np.pi/3*7)
        assert out["eta_fu"]==1.


def test_matched_pn_campaign_full_band_and_candidate_matching():
    """Exercise the actual matched-driver dispatch, with inexpensive mock maps."""
    from unittest.mock import patch
    import importlib
    from pyhough import pbh_followup as fu
    from pyhough.pbh_pn import recovery_reference
    driver=importlib.import_module("binarygfh.pbh_inject_v3_V_calc_fu")
    base=dict(mc=.09,n=11/3,f0=77.,kn=physics.calc_k(.09),h0=2e-22,
              t00=float(tc.gps2mjd(T0)),ecl=[0.,0.])
    cat=dict(source_all=[base],d_all=[1.5],t00_all=[T0])
    epoch=float(tc.gps2mjd(T0+CFG.dur/2))

    def coarse(cfg,start,det,store,*,truth):
        assert cfg.maxf==CFG.maxf and cfg.dur==CFG.dur
        assert "signal_duration" in truth
        c=candidate()
        if truth["PN_order"]:
            fit=recovery_reference(truth,epoch,cfg.dur)
            x,k=fit["x0"],abs(fit["kn"])
        else:
            k=truth["kn"]
            x=physics.shift_x0_by_time(truth["f0"]**(-8/3),k,
                                      (epoch-truth["t00"])*86400,11/3)
        f=x**(-3/8)
        c[[0,3,8,13,14]]=[x,k,epoch,f,k*f**(11/3)]
        return dict(cand2=c[:,None],hm_job=dict(epoch=epoch),job_info=dict(dx=c[12]))

    for order in (0,3.5):
        with patch.object(driver,"pbh_search_pm_gfh_v3",side_effect=coarse), \
             patch.object(driver,"followup_loader",return_value=lambda *a:(np.empty((5,0)),{})), \
             patch.object(fu,"followup_config",return_value={}), \
             patch.object(fu,"followup_map",return_value={}), \
             patch.object(fu,"evaluate_injection_trial",return_value=dict(veto=False)):
            r=driver.pbh_inject_v3_V_calc_fu(CFG,cat,None,dmin=1,dmax=2,
                                            PN_order=order,q=1,uncert_flag=False)
        assert r["recovered"].all() and r["passed_fu"].all()
        assert r["source_all"][0]["PN_order"]==order


def test_full_sft_selection_at_band_exit():
    """Exercise production peakmap selection with synthetic resized FFTs."""
    from types import SimpleNamespace
    from unittest.mock import patch
    from binarygfh import data
    from pyhough import pbh_followup as fu

    n,f0=11/3,100.
    s=dict(f0=f0,n=n,kn=1/((n-1)*f0**(n-1)*100),maxf=169.,
           tstart=T0,pepoch=tc.gps2mjd(T0),minf=71.,dur=120.,tfft=.5,ecl=[0.,0.])
    tfft=1.
    times=T0+np.arange(0.,121.,.5)
    freqs=np.arange(71.,169.)
    z=np.ones((len(freqs),len(times)),complex)
    h=SimpleNamespace(tbase=512.,tsamplu=1/1024,normw=1.)
    store=SimpleNamespace(masters=lambda *a: [(h,np.ones(1))],
                          segments={"H": np.array([[T0,T0+150]])})
    def peakmap(gps,f,p,*a,**kw):
        return gps,np.full(len(gps),100.),np.full(len(gps),4.),np.arange(len(gps)+1)
    with patch.object(data.FFTing,"change_FFT_length",return_value=(times,freqs,z,abs(z),None)), \
         patch.object(data.FFTing,"get_sft_sps_and_f_inds",return_value=(0,len(freqs))), \
         patch.object(data.pm,"make_peakmap_from_spectrogram",side_effect=peakmap):
        p,b=data.build_peakmap(store,"H",T0,120.,tfft,(71.,169.),heterodyne=s)
        want=times[times-T0+tfft<=75.]
        np.testing.assert_allclose((p[0]-tc.gps2mjd(want))*86400,0,atol=2e-6)
        assert len(want)==149 and b["ntim"]==149
        assert b["index"][-1]==150
        cfg=fu.followup_config(s,injection_source=s)
        r=fu.followup_map(p,b,s,cfg)
        i=np.argmin(abs(r["freqs"]-100.))
        j=np.argmin(abs(r["sds"]))
        assert r["HM"][i,j]==149 and r["NVALID"][i,j]==149
        np.testing.assert_allclose(r["MU"][i,j],149/5)
        np.testing.assert_allclose(r["ST"][i,j],np.sqrt(149*.2*.8))
        np.testing.assert_allclose(r["CR"][i,j],(149-149/5)/np.sqrt(149*.2*.8))
        # Coarse data selection still includes the first SFT after the end.
        p,b=data.build_peakmap(store,"H",T0,60.25,tfft,(71.,169.))
        np.testing.assert_allclose(p[0,-1],tc.gps2mjd(T0+60.5),rtol=0,atol=1e-10)


def test_injection_runtime_reporting_and_saved_fields():
    """All exit paths retain timings; unattempted FU is distinct from a veto."""
    from itertools import count
    from unittest.mock import patch
    from contextlib import redirect_stdout
    from io import StringIO
    import importlib
    from pyhough import pbh_followup as fu
    from binarygfh.data import NoUsableData
    driver=importlib.import_module("binarygfh.pbh_inject_v3_V_calc_fu")
    c=candidate()
    low=c.copy(); low[5]=4.
    truth=dict(n=c[6],kn=c[3],f0=71.25,t00=float(tc.gps2mjd(T0)),h0=1e-22)
    cat=dict(source_all=[truth]*5,d_all=[1.5]*5,t00_all=T0+np.arange(5))
    coarse=dict(cand2=c[:,None],hm_job=dict(epoch=c[8]),job_info=dict(dx=c[12]))
    def search(cfg,start,det,store,*,truth):
        if start==T0:
            raise NoUsableData("test empty data")
        return coarse
    def pair(col):
        return dict(cand1=col[:,None],cand2=col[:,None],d=np.array([0.]))
    clock=count()
    with tempfile.TemporaryDirectory() as d:
        path=Path(d)/"runtime.mat"
        stream=StringIO()
        with redirect_stdout(stream), \
             patch.object(driver,"perf_counter",side_effect=lambda:float(next(clock))), \
             patch.object(driver,"pbh_search_pm_gfh_v3",side_effect=search), \
             patch.object(driver,"pbh_coincidences",side_effect=[dict(d=[]),pair(low),pair(c),pair(c)]), \
             patch.object(driver,"injection_match",return_value=(True,0,np.array([0.]))), \
             patch.object(driver,"followup_loader",return_value=lambda *a:(np.empty((5,0)),{})), \
             patch.object(fu,"followup_config",return_value={}), \
             patch.object(fu,"followup_map",return_value={}), \
             patch.object(fu,"evaluate_injection_trial",side_effect=[dict(veto=False),dict(veto=True)]):
            out=driver.pbh_inject_v3_V_calc_fu(CFG,cat,None,dmin=1,dmax=2,
                                               output=path,uncert_flag=False)
        saved=loadmat(path,simplify_cells=True)
        np.testing.assert_array_equal(out["valid"],[False,True,True,True,True])
        np.testing.assert_array_equal(out["recovered"],[False,False,False,True,True])
        np.testing.assert_array_equal(out["passed_fu"],[False,False,False,True,False])
        np.testing.assert_allclose(out["runtime_injection_s"],[1,1,1,3,3])
        np.testing.assert_allclose(out["runtime_coarse_s"],[1,1,1,1,1])
        np.testing.assert_allclose(out["runtime_followup_s"],[np.nan,np.nan,np.nan,1,1])
        assert out["runtime_campaign_s"]==15
        assert out["runtime_mean_injection_s"]==1.8
        assert out["runtime_mean_coarse_s"]==1
        assert out["runtime_num_followups"]==2
        assert out["runtime_total_followup_s"]==2
        assert out["runtime_mean_followup_s"]==1
        for k in (k for k in out if k.startswith("runtime_")):
            np.testing.assert_allclose(saved[k],out[k])
        log=stream.getvalue()
        assert log.count("Estimated remaining")==5
        assert "0:00:00" in log and "Follow-up runtime" in log
        assert "Not attempted" in log and "Runtime summary (wall clock)" in log
    # A campaign with valid data but no recovered coincidences has no FU mean.
    with redirect_stdout(StringIO()), \
         patch.object(driver,"pbh_search_pm_gfh_v3",return_value=coarse), \
         patch.object(driver,"pbh_coincidences",return_value=dict(d=[])):
        out=driver.pbh_inject_v3_V_calc_fu(CFG,cat,None,dmin=1,dmax=2,
                                           uncert_flag=False)
    assert out["runtime_num_followups"]==0
    assert out["runtime_total_followup_s"]==0
    assert np.isnan(out["runtime_mean_followup_s"])
    assert np.isnan(out["runtime_followup_s"]).all()
    np.testing.assert_array_equal(out["runtime_injection_s"],out["runtime_coarse_s"])
