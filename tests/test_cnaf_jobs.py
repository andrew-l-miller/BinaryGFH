"""Input-table/CLI and dependency tests; no live scheduler or SFDB required."""
import json
import sys
from pathlib import Path
from unittest.mock import patch
import numpy as np
from scipy.io import savemat,loadmat
from binarygfh import cnaf_jobs as jobs
from binarygfh.data import structs
from binarygfh.pbh_search_get_sig_coin_cands_v2 import pbh_search_get_sig_coin_cands_v2


def make(tmp,extra=()):
    bundle=tmp/"jobs"
    argv=["cnaf_jobs","prepare",str(bundle),"--run","O4c","--python",sys.executable,
          "--output",str(tmp/"out"),"--science-dir",str(tmp/"segments"),
          "--sfdb-h",str(tmp/"H"),"--sfdb-l",str(tmp/"L"),
          "--storage","filesystem","--accounting-group","ligo.dev.o4.cw.explore.test","--accounting-user","test-user","--configs","4","5","--coarse-batches","100","--coarse-limit","2",
          "--injection-batches","3","--ninj","2","--lags","0","2","-2",*extra]
    with patch.object(sys,"argv",argv):
        jobs.main()
    return bundle


def test_queue_counts_and_parameters(tmp_path):
    b=make(tmp_path,["--pn","0","3.5","--q","1",".1","--historical-radii"])
    assert len(jobs._read(b,"coarse"))==8
    assert len(jobs._read(b,"coinc"))==6
    inj=jobs._read(b,"inject")
    assert len(inj)==24
    assert {float(r["dmax"]) for r in inj}=={2800.,2400.}
    assert {float(r["mc"]) for r in inj}=={.06392035,.09221993}
    assert {r["pn"] for r in inj}=={"0.0","3.5"}
    assert {r["nbatches"] for r in jobs._read(b,"coarse")}=={"100"}
    assert json.loads((b/"site.json").read_text())["pilot"]
    cmd=jobs._command(b,"inject",inj[0])
    assert "--sampling-domain" in cmd and "science" in cmd
    assert "--pn-order" in cmd and "--dmax" in cmd
    sub=(b/"inject.sub").read_text()
    assert "queue 1 job_id,config" in sub and "from $(jobfile)" in sub
    assert "should_transfer_files = True" in sub and "transfer_executable = True" in sub
    assert "request_memory = 10000" in sub
    assert 'MAI_JOB_ID=$(Cluster).$(Process) BEARER_TOKEN_FILE=./maiproxy.jwt' in sub
    assert "$ENV(HOME)/maiproxy.jwt,$ENV(HOME)/gfal_with_token.sh" in sub
    assert 'transfer_output_files = job_status.json' in sub
    assert 'transfer_output_remaps = "job_status.json=' in sub
    assert '+accounting_group = "ligo.dev.o4.cw.explore.test"' in sub
    assert "accounting_group_user = test-user" in sub
    assert (b/"payload"/"binarygfh"/"cnaf_jobs.py").exists()
    assert (b/"run_pbh_python.sh").stat().st_mode & 0o111


def done(b,stage):
    for r in jobs._read(b,stage):
        jobs._marker(b,stage,r["job_id"]).write_text(json.dumps(dict(row=r,status="done")))


def test_dependency_and_followup_table(tmp_path):
    b=make(tmp_path)
    try:
        jobs.make_followup(b)
    except RuntimeError:
        pass
    else:
        raise AssertionError("Follow-up before selection accepted")
    done(b,"select")
    site=jobs._site(b)
    p=Path(site["source_file"]); p.parent.mkdir(parents=True)
    savemat(p,dict(sours_L=structs([dict(x=1)]*26),sours_H=structs([dict(x=1)]*26)))
    jobs.make_followup(b)
    assert [r["batch"] for r in jobs._read(b,"followup")]==["1","2"]
    assert "--batch" in jobs._command(b,"followup",jobs._read(b,"followup")[0])


def test_run_status_and_retry(tmp_path):
    b=make(tmp_path)
    r=jobs._read(b,"coarse")[0]
    with patch.object(jobs.subprocess,"run",return_value=type("Result",(),{"returncode":0})()) as call:
        jobs.run(b,"coarse",r["job_id"])
        jobs.run(b,"coarse",r["job_id"])
    assert call.call_count==1 and jobs._status(b,"coarse",r)=="done"
    jobs.status(b,retry=True)
    assert len((b/"coarse_retry.txt").read_text().splitlines())==7
    assert f"jobfile = {b}/coarse_retry.txt" in (b/"coarse_retry.sub").read_text()
    assert str(b/"coarse.txt") in (b/"coarse_retry.sub").read_text()


def test_empty_zero_lag_does_not_read_slides(tmp_path):
    coin=tmp_path/"coin"; coin.mkdir()
    # Deliberately invalid content; must not read this lag-2 file.
    (coin/"COIN_test_lag_2_.mat").write_text("not a MAT file")
    path,data=pbh_search_get_sig_coin_cands_v2(coin,tmp_path/"sources",lag=0,empty_run="O4c")
    assert path.exists() and np.size(loadmat(path)["sours_L"])==0
    assert data["L_cand_to_fu"].shape==(17,0)


def test_cnaf_injection_many_settings(tmp_path):
    from types import SimpleNamespace
    from binarygfh import SearchConfig
    from binarygfh.injection_campaign import run_injection_campaign
    cfg=SearchConfig(71,169,.5,314,.069312939695989,.1,"O4c")
    t=1450000000.
    store=SimpleNamespace(segments={d:np.array([[t,t+10000.]]) for d in ("H","L")})
    s=dict(starts="many",where_am_i="cnaf",icwhite=0)
    with patch("binarygfh.injection_campaign.get_pbh_injection_times",
               return_value=np.array([t,t+400])) as times:
        from importlib import import_module
        module=import_module("binarygfh.pbh_inject_v3_V_calc_fu")
        with patch.object(module,"pbh_inject_v3_V_calc_fu") as driver:
            run_injection_campaign(cfg,s,store,tmp_path,mc=.09221993,Ninj=2,
                                   PN_order=3.5,q=1.,save_output=False)
    assert times.call_args.kwargs["domain"]=="science"
    assert driver.call_args.kwargs["PN_order"]==3.5
    np.testing.assert_array_equal(driver.call_args.args[1]["t00_all"],[t,t+400])



def transfer_fixture(tmp_path,stage="inject"):
    import shutil
    b=make(tmp_path)
    row=jobs._read(b,stage)[0]
    sd=tmp_path/"sandbox"; sd.mkdir()
    for p in (b/"site.json",b/f"{stage}.txt",b/"configs"/f"config_{row['config']}.json"):
        shutil.copy(p,sd)
    for d in ("H","L"):
        (sd/f"Science{d}_O4c.txt").write_text("INI FIN\n1 1000\n")
        (tmp_path/d).mkdir()
    return b,sd,row


def test_transferred_worker_uses_local_segments_and_returns_status(tmp_path):
    b,sd,row=transfer_fixture(tmp_path)
    with patch.object(jobs.subprocess,"run",return_value=type("Result",(),{"returncode":0})()) as call:
        jobs.worker(sd,"inject","O4c",row)
    assert call.call_count==1
    assert call.call_args.kwargs["cwd"]==sd
    cfg=json.loads((sd/"job_config.json").read_text())
    assert cfg["science_dir"]==str(sd)
    assert cfg["output"]==str(tmp_path/"out")
    assert json.loads((sd/"job_status.json").read_text())==dict(status="done",returncode=0,row=row)
    # Simulate Condor's output remap.
    jobs._marker(b,"inject",row["job_id"]).write_bytes((sd/"job_status.json").read_bytes())
    assert jobs._status(b,"inject",row)=="done"


def test_transferred_worker_refuses_missing_mount(tmp_path):
    b,sd,row=transfer_fixture(tmp_path)
    (tmp_path/"H").rmdir()
    with patch.object(jobs.subprocess,"run") as call:
        try:
            jobs.worker(sd,"inject","O4c",row)
        except FileNotFoundError as e:
            assert "not visible on worker" in str(e)
        else:
            raise AssertionError("Missing mounted data accepted")
    assert not call.called
    assert json.loads((sd/"job_status.json").read_text())["status"]=="failed"


def test_release_and_worker_row_validation(tmp_path):
    b,sd,row=transfer_fixture(tmp_path,"coinc")
    try:
        jobs.release(b,"coinc")
    except RuntimeError:
        pass
    else:
        raise AssertionError("Release accepted before coarse completion")
    done(b,"coarse")
    jobs.release(b,"coinc")
    (sd/"ready_coinc.json").write_bytes((b/"ready_coinc.json").read_bytes())
    with patch.object(jobs.subprocess,"run",return_value=type("Result",(),{"returncode":0})()) as call:
        jobs.worker(sd,"coinc","O4c",row)
        assert call.call_count==1
        try:
            jobs.worker(sd,"coinc","O4c",dict(row,lag="999"))
        except ValueError:
            pass
        else:
            raise AssertionError("Modified row accepted")
        assert call.call_count==1


def test_wrapper_failed_import_marker(tmp_path):
    import subprocess
    b=make(tmp_path)
    row=jobs._read(b,"inject")[0]
    sd=tmp_path/"sandbox"; sd.mkdir()
    result=subprocess.run([str(b/"run_pbh_python.sh"),"/nonexistent/python","-","inject","O4c",
                           *[row[k] for k in jobs.COLS]],cwd=sd)
    assert result.returncode!=0
    assert json.loads((sd/"job_status.json").read_text())["row"]==row
