"""No-save mode uses the same calculations without touching existing MAT files."""
from pathlib import Path
import sys
from unittest.mock import patch
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"examples"))
from ex_pbh_search_pm_gfh_v3 import ex_pbh_search_pm_gfh_v3 as coarse
from ex_pbh_search_do_coincidences_v2 import ex_pbh_search_do_coincidences_v2 as coincide
from ex_pbh_search_get_sig_coin_cands_v2 import ex_pbh_search_get_sig_coin_cands_v2 as select
from ex_pbh_search_follow_up_v2 import ex_pbh_search_follow_up_v2 as follow
from ex_pbh_inject_v3_V_calc_fu import ex_pbh_inject_v3_V_calc_fu as inject


def _snapshot(root):
    # Include directories to catch accidental creation of empty output folders.
    return {p.relative_to(root): None if p.is_dir() else p.read_bytes()
            for p in root.rglob("*")}


def test_no_save_coarse_injection(tmp_path):
    root=tmp_path/"never_created"
    r=coarse(5,1,output=root,save_output=False)
    assert r["cand2"].shape==(17,10)
    assert not root.exists()
    r=inject(5,.0001,1,3.5,1,icwhite=1,output=root,
             uncert_flag=False,save_output=False)
    assert r["num_found"]==1 and r["passed_fu"][0]
    assert not root.exists()


def test_no_save_file_based_stages(tmp_path):
    # First run creates inputs for all three file-based stages.
    for det in ("H","L"):
        coarse(5,1,det=det,output=tmp_path)
    saved_path,saved_coins=coincide(5,icwhite=1,output=tmp_path)
    assert saved_path.exists()
    source,saved=select(icwhite=1,output=tmp_path,CR_thr=0.)
    assert source.exists() and len(saved["sours_L"].ravel())>0
    before=_snapshot(tmp_path)
    # In particular, existing target files must not cause FileExistsError.
    path,coins=coincide(5,icwhite=1,output=tmp_path,save_output=False)
    assert path is None and len(coins)==len(saved_coins)
    for x,y in zip(coins,saved_coins):
        np.testing.assert_array_equal(x["cand1"],y["cand1"])
        np.testing.assert_array_equal(x["cand2"],y["cand2"])
        np.testing.assert_array_equal(x["d"],y["d"])
    path,result=select(icwhite=1,output=tmp_path,CR_thr=0.,save_output=False)
    assert path is None
    np.testing.assert_array_equal(result["L_cand_to_fu"],saved["L_cand_to_fu"])
    np.testing.assert_array_equal(result["keep_veto"],saved["keep_veto"])
    # Force a surviving trial, with lightweight subroutines, to ensure
    # neither the individual survivor nor the batch summary gets written.
    from pyhough import pbh_followup as fu
    from importlib import import_module
    driver=import_module("binarygfh.pbh_search_follow_up_v2")
    result=dict(veto=False,no_coin=False,threshold=5.,reason="survives")
    with patch.object(driver,"followup_loader",return_value=lambda *a:(np.empty((5,0)),{})), \
         patch.object(fu,"followup_map",return_value=dict(peaks=np.empty((5,0)))), \
         patch.object(fu,"evaluate_trial",return_value=result):
        out=follow(icwhite=1,output=tmp_path,source_file=source,
                   uncert_flag=False,save_output=False)
    assert out["sources_surviving"].tolist()==[True]
    assert before==_snapshot(tmp_path)
