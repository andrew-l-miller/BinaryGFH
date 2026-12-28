"""Campaign metadata, pooled sensitivity and failure-mode regressions."""
import importlib
from pathlib import Path
from unittest.mock import patch
import numpy as np
from scipy.io import loadmat
from binarygfh import SearchConfig
from binarygfh.data import SyntheticNoiseStore, NoUsableData
from binarygfh.injection_campaign import make_example_catalogue
from binarygfh.injection_metadata import default_injection_dmax, batch_metadata, campaign_output_path
from binarygfh.analyze_pbh_injection_V_fu import analyze_pbh_injection_V_fu

CFG=SearchConfig(71,169,.5,314,.069312939695989,.1,"O4a")
T0=1368983715.
DRIVER=importlib.import_module("binarygfh.pbh_inject_v3_V_calc_fu")


def test_campaign_names():
    assert np.isclose(default_injection_dmax(CFG),3712.8)
    store=SyntheticNoiseStore()
    r=make_example_catalogue(CFG,.098,1.,[T0])
    def name(dmax,mc=.098,pn=0.,q=1.):
        source=dict(r["source_all"][0],mc=mc,PN_order=pn,q=q)
        m=batch_metadata(CFG,[source],store,0,dmax,5,3,True)
        return campaign_output_path("inj",CFG,m,1)
    assert len({name(1),name(2),name(1,.09),name(1,pn=3.5),name(1,q=.1)})==5


def test_campaign_pooling(tmp_path):
    store=SyntheticNoiseStore()
    # Make deterministic batch records through the actual driver, but mock
    # the expensive numerical kernels. Existing physics tests cover these.
    for batch in (1,3):
        cat=make_example_catalogue(CFG,.098,1.,[T0,T0+400],batch_ind=batch)
        with patch.object(DRIVER,"pbh_search_pm_gfh_v3",return_value=dict(cand2=np.zeros((17,1)),job_info={})), \
             patch.object(DRIVER,"pbh_coincidences",return_value=dict(d=[])):
            DRIVER.pbh_inject_v3_V_calc_fu(CFG,cat,store,dmin=0,dmax=1,
                output_root=tmp_path,batch_ind=batch)
    paths=sorted(tmp_path.rglob("Vmc_FU_config_*.mat"))
    # Set known consistent recovery counts: 3 valid, 2 recovered, 1 survives.
    from scipy.io import savemat
    for path,v,r,f in zip(paths,([1,1],[1,0]),([1,0],[1,0]),([1,0],[0,0])):
        d=loadmat(path,simplify_cells=True)
        d.update(valid=v,found=r,recovered=r,passed_fu=f,num_valid=sum(v),num_found=sum(r),num_fu=sum(f))
        d["best_cands"][5]=np.asarray(r)*6
        savemat(path,{k:x for k,x in d.items() if not k.startswith("__")},long_field_names=True)
    out=analyze_pbh_injection_V_fu(tmp_path,expected_batches=4)
    row=loadmat(tmp_path/"V_FU_summary.mat",simplify_cells=True)["summary"]
    assert (row["Ntrial"],row["Nvalid"],row["Nfound"],row["Nfu"],row["Nmissing"])==(4,3,2,1,2)
    volume=4*np.pi/3*1e-9
    np.testing.assert_allclose([row["V_Mpc3"],row["V_fu_Mpc3"],row["eta_fu"]],
                               [volume*2/3,volume/3,.5])
    np.testing.assert_allclose([row["eta_lo95"],row["eta_hi95"]],
                               [1-np.sqrt(.975),np.sqrt(.975)])
    np.testing.assert_array_equal(out["missing_batch_inds_all"][0,0].ravel(),[2,4])
    # Duplicate catalogue in a different batch must be rejected.
    d=loadmat(paths[0],simplify_cells=True)
    d["batch_ind"]=5
    savemat(paths[0].with_name("Vmc_FU_config_duplicate_batch_0005.mat"),
            {k:x for k,x in d.items() if not k.startswith("__")},long_field_names=True)
    try:
        analyze_pbh_injection_V_fu(tmp_path,save_output=False)
    except ValueError as e:
        assert "Repeated injection catalogue" in str(e)
    else:
        raise AssertionError("Repeated catalogue accepted")


def test_aborted_batch_is_retained(tmp_path):
    store=SyntheticNoiseStore()
    cat=make_example_catalogue(CFG,.098,1.,[T0])
    with patch.object(DRIVER,"pbh_search_pm_gfh_v3",side_effect=NoUsableData("test")):
        out=DRIVER.pbh_inject_v3_V_calc_fu(CFG,cat,store,dmin=0,dmax=1,output_root=tmp_path)
    assert out["num_valid"]==0 and np.isnan(out["V"]) and out["num_aborted_inj"]==1
    analyze_pbh_injection_V_fu(tmp_path)
    r=loadmat(tmp_path/"V_FU_summary.mat",simplify_cells=True)["summary"]
    assert r["Naborted"]==1 and np.isnan(r["V_Mpc3"])


def test_production_defaults_and_dispatch(tmp_path):
    from binarygfh.injection_campaign import run_injection_campaign
    store=SyntheticNoiseStore()
    calls=[]
    def runner(cfg,r,store,**kw):
        calls.append((r,kw))
    settings=dict(icwhite=1,starts=[T0],mc=.098,Ninj=2)
    for batch in (1,2):
        run_injection_campaign(CFG,settings,store,tmp_path,batch_ind=batch,
                               runner=runner,save_output=False)
    for r,kw in calls:
        assert kw["dmax"]==default_injection_dmax(CFG)
        assert kw["output_root"] is None
        assert kw["PN_order"]==0
        assert kw["sampling_domain"]=="synthetic"
        assert len(r["source_all"])==2
    assert calls[0][1]["batch_ind"]==1 and calls[1][1]["batch_ind"]==2
    assert not np.array_equal(calls[0][0]["t00_all"],calls[1][0]["t00_all"])
    assert not np.array_equal(calls[0][0]["d_all"],calls[1][0]["d_all"])
