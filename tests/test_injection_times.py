"""Coincident-time sampling respects distinct intervals, site and batch seed."""
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from binarygfh.injection_times import (intersect_intervals,master_coverage,
    coincident_injection_intervals,get_pbh_injection_times,resolve_sampling_domain)

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"examples"))
import ex_pbh_inject_v3_V_calc_fu as ex


def test_interval_intersection_and_master_gaps():
    np.testing.assert_array_equal(intersect_intervals(
        [[100,300],[300,400],[500,700]],[[200,250],[350,600]]),
        [[200,250],[350,400],[500,600]])
    store=SimpleNamespace(index={"H":[(100,200,None,None),(200,200,None,None),
                                      (400,200,None,None)]})
    # Master labels span half tbase. Adjacent masters merge; gaps remain.
    np.testing.assert_array_equal(master_coverage(store,"H"),[[100,300],[400,500]])


def test_matlab_policy_distinct_then_independent():
    store=SimpleNamespace(segments={d:np.array([[100,500],[600,900],[1000,1100]])
                                    for d in ("H","L")})
    # Three eligible segments: choose distinct segment starts.
    a=get_pbh_injection_times(store,100,3,batch_ind=4)
    assert set(a)=={100,600,1000}
    np.testing.assert_array_equal(a,get_pbh_injection_times(store,100,3,batch_ind=4))
    # More injections than segments: tile intervals, no overlap or replacement.
    b=get_pbh_injection_times(store,100,6,batch_ind=4)
    assert len(set(b))==6 and np.all(np.diff(np.sort(b))>=100)
    assert set(b)<={100,200,300,400,600,700,800,1000}
    assert not np.array_equal(b,get_pbh_injection_times(store,100,6,batch_ind=5))
    try:
        get_pbh_injection_times(store,100,9)
    except ValueError as exc:
        assert "Only 8 independent" in str(exc)
    else:
        raise AssertionError("Must not silently reuse intervals")


def test_laptop_filter_and_cnaf_sampling():
    store=SimpleNamespace(segments={d:np.array([[0,10000]]) for d in ("H","L")},
                          index={"H":[(100,1200,None,None),(1000,800,None,None)],
                                 "L":[(200,1000,None,None),(1100,800,None,None)]})
    np.testing.assert_array_equal(coincident_injection_intervals(store,100,domain="sfdb"),
                                  [[200,700],[1100,1400]])
    a=get_pbh_injection_times(store,100,4,domain="sfdb")
    assert all((200<=x and x+100<=700) or (1100<=x and x+100<=1400) for x in a)
    assert resolve_sampling_domain({},platform="darwin")=="sfdb"
    assert resolve_sampling_domain({},platform="linux")=="science"
    assert resolve_sampling_domain({"where_am_i":"cnaf"},platform="darwin")=="science"
    assert resolve_sampling_domain({"where_am_i":"laptop"},"science",platform="darwin")=="science"
    assert resolve_sampling_domain({"where_am_i":"cnaf"},"sfdb")=="sfdb"
    assert resolve_sampling_domain({"injection_sampling_domain":"sfdb"},platform="linux")=="sfdb"
    # CNAF domain must not access indexed SFDB coverage.
    with patch("binarygfh.injection_times.master_coverage",side_effect=AssertionError("coverage accessed")):
        b=get_pbh_injection_times(store,100,2,domain="science")
    assert all(0<=x and x+100<=10000 for x in b)


def test_example_real_multiple_auto_and_explicit(tmp_path):
    t=1368983715
    # One science interval, one locally indexed span, enough for two injections.
    store=SimpleNamespace(segments={d:np.array([[t-5000,t+5000]]) for d in ("H","L")},
                          index={d:[(t,2048,None,None)] for d in ("H","L")})
    with patch.object(ex,"make_store",return_value=store), \
         patch("binarygfh.pbh_inject_v3_V_calc_fu",return_value={}) as driver:
        # Default settings has a single coarse start, which must not obstruct
        # automatic sampling or cause both injections to use the same GPS time.
        ex.ex_pbh_inject_v3_V_calc_fu(5,.01,2,3.5,1,icwhite=0,output=tmp_path,
                                     save_output=False,sampling_domain="sfdb")
        cat=driver.call_args.args[1]
        times=cat["t00_all"]
        assert len(set(times))==2
        assert np.diff(np.sort(times))[0]>=314
        assert np.all(times>=t) and np.all(times+314<=t+1024)
        assert driver.call_args.kwargs["output"] is None
        ex.ex_pbh_inject_v3_V_calc_fu(5,.01,2,3.5,1,icwhite=0,output=tmp_path,
                                     save_output=False,starts=[t])
        np.testing.assert_array_equal(driver.call_args.args[1]["t00_all"],[t,t])
    assert not list(tmp_path.iterdir())
