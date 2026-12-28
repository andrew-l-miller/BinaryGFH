"""Coarse scheduling and restart parity with MATLAB, without GW downloads."""
from dataclasses import asdict, replace
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch
import importlib
import numpy as np
from scipy.io import loadmat
from binarygfh import SearchConfig
from binarygfh.data import science_flags, save_mat, NoUsableData
from binarygfh.search_times import (coarse_schedule, split_search_batch,
    coarse_detectors, run_coarse_batch, matlab_coincident_segments)
from binarygfh.pbh_search_pm_gfh_v3 import coarse_output_paths
from pyhough import time_conversions as tc

CFG=SearchConfig(71,169,.5,100,.069312939695989,.1,"O4a")


def test_science_schedule_and_laptop_coverage():
    store=SimpleNamespace(segments={"H":np.array([[100,600],[800,1200]]),
                                   "L":np.array([[150,510],[850,1100]])},
                          index={d:[(200,400,None,None),(900,400,None,None)] for d in ("H","L")})
    with patch("binarygfh.injection_times.master_coverage",side_effect=AssertionError("CNAF must not inspect headers")):
        gps=coarse_schedule(CFG,{"starts":"many","where_am_i":"cnaf"},store)
    np.testing.assert_array_equal(gps,[150,250,350,850,950])
    np.testing.assert_array_equal(coarse_schedule(CFG,{"starts":"many","where_am_i":"laptop"},store),
                                  [200,300,900,1000])
    assert coarse_detectors({"starts":"many","where_am_i":"cnaf"},"H")==("H",)
    assert coarse_detectors({"starts":"many","where_am_i":"laptop"},"H")==("H","L")
    with TemporaryDirectory() as d:
        Path(d,"ScienceH_O4a.txt").write_text("INI FIN\n100 600\n800 1200\n")
        Path(d,"ScienceL_O4a.txt").write_text("INI FIN\n150 510\n850 1100\n")
        single=SimpleNamespace(segments={"H":store.segments["H"]})
        np.testing.assert_array_equal(coarse_schedule(CFG,{"starts":"many","where_am_i":"cnaf"},
                                                     single,science_dir=d),gps)


def test_matlab_filters_before_merging():
    # Adjacent records are filtered by full duration before union in MATLAB.
    np.testing.assert_array_equal(matlab_coincident_segments([[0,60],[60,120]],[[0,120]],100),
                                  np.empty((0,2)))
    np.testing.assert_array_equal(matlab_coincident_segments([[0,120],[120,240]],[[0,240]],100),
                                  [[0,240]])


def test_explicit_observation_and_batches():
    np.testing.assert_array_equal(coarse_schedule(CFG,{},None,start="1000",tobs=350),[1000,1100,1200])
    np.testing.assert_array_equal(coarse_schedule(CFG,{"starts":[200,100,200]},None),[100,200])
    starts=np.arange(11)
    batches=[split_search_batch(starts,k,3)[0] for k in (1,2,3)]
    np.testing.assert_array_equal(np.concatenate(batches),starts)
    assert [len(x) for x in batches]==[3,4,4]
    batches=[split_search_batch(starts[:2],k,5)[0] for k in range(1,6)]
    assert [len(x) for x in batches]==[1,1,0,0,0]
    assert split_search_batch([],1,5)[1]==0
    assert coarse_output_paths(CFG,1000.25,"H",".")["cand"]!=coarse_output_paths(CFG,1000.75,"H",".")["cand"]


def test_science_fraction_default_and_boundary():
    assert CFG.science_fraction==1.
    t=1368983715.
    # Use the same MATLAB-compatible midpoint conversion as science_flags.
    mid=float(tc.mjd2gps(tc.gps2mjd(t)+.5/86400))
    seg=np.array([[mid-.25,mid+.25-.0025]])  # 99.5% coverage
    assert science_flags(np.array([t]),.5,seg,.99)[0]
    assert not science_flags(np.array([t]),.5,seg,1.)[0]
    assert science_flags(np.array([t]),.5,np.array([[mid-.25,mid+.25]]),1.)[0]
    try:
        replace(CFG,science_fraction=1.01)
    except ValueError:
        pass
    else:
        raise AssertionError("Invalid science threshold accepted")


def test_resume_completed_partial_and_no_save():
    driver=importlib.import_module("binarygfh.pbh_search_pm_gfh_v3")
    t=1368983715.
    result=dict(asdict(CFG),det="H",t00=t,which_hough="gfh_nonuni",cand2=np.ones((17,10)),
                pout=np.empty((5,0)),hfdf=dict(y=np.zeros((2,2))),basic_info={})
    with TemporaryDirectory() as d:
        root=Path(d)
        paths=coarse_output_paths(CFG,t,"H",root,True)
        save_mat(paths["pm"],result)
        before=paths["pm"].read_bytes()
        with patch.object(driver,"build_peakmap",return_value=(None,{})), \
             patch.object(driver,"search_peakmap",return_value=result|{"basic_info":{}}):
            r=run_coarse_batch(CFG,{"starts":[t]},None,"H",outdir=root,save_pm_hm_flag=True)
        assert r["created"]==1 and all(p.exists() for p in paths.values())
        assert paths["pm"].read_bytes()==before
        assert loadmat(paths["cand"],simplify_cells=True)["science_fraction"]==1.
        with patch.object(driver,"build_peakmap",side_effect=AssertionError("Should skip")):
            r=run_coarse_batch(CFG,{"starts":[t]},None,"H",outdir=root,save_pm_hm_flag=True)
        assert r["skipped"]==1 and r["created"]==0
        np.testing.assert_array_equal(r["last_result"]["cand2"],result["cand2"])
        try:
            run_coarse_batch(replace(CFG,science_fraction=.99),{"starts":[t]},None,"H",outdir=root)
        except ValueError as exc:
            assert "science_fraction" in str(exc)
        else:
            raise AssertionError("Incompatible completed products accepted")
        with patch.object(driver,"build_peakmap",return_value=(None,{})), \
             patch.object(driver,"search_peakmap",return_value=result):
            r=run_coarse_batch(CFG,{"starts":[t]},None,"H",outdir=None)
        assert r["created"]==1 and r["skipped"]==0


def test_batch_aborts_only_unusable_data():
    def runner(cfg,t,det,store,**kw):
        if t==100:
            raise NoUsableData("empty data")
        return dict(t00=t)
    r=run_coarse_batch(CFG,{"starts":[100,200,300]},None,"L",runner=runner)
    assert r["created"]==2 and r["aborted"]==1
    assert r["last_result"]["t00"]==300


def test_module_cli_coarse_dispatch():
    import json,sys
    cli=importlib.import_module("binarygfh.__main__")
    with TemporaryDirectory() as d:
        path=Path(d)/"settings.json"
        path.write_text(json.dumps(dict(config=asdict(CFG),where_am_i="cnaf",
            sfdb_dirs={"H":"hdir","L":"ldir"},science_dir=d,output=d)))
        with patch.object(sys,"argv",["binarygfh","coarse",str(path),"--det","L",
                                      "--start","many","--batch","3","--nbatches","100",
                                      "--science-fraction",".99","--no-save"]), \
             patch.object(cli,"SFDBStore") as store, patch.object(cli,"run_coarse_batch") as run:
            cli.main()
        assert store.call_args.args[0]=={"L":"ldir"}
        assert run.call_args.args[0].science_fraction==.99
        kw=run.call_args.kwargs
        assert kw["start"]=="many" and kw["batch_ind"]==3 and kw["nbatches"]==100
        assert kw["outdir"] is None
