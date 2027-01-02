"""GFAL behavior on a fake remote (no real credentials or network)."""
from pathlib import Path
from types import SimpleNamespace
from urllib.parse import unquote,urlparse
from unittest.mock import patch
import struct
import numpy as np
from binarygfh.storage import GFALStorage,use_storage,check_if_file_exists,list_files,loadmat
from binarygfh.data import save_mat
from binarygfh.sfdb_index import build_index,read_index


class FakeGFAL(GFALStorage):
    def __init__(self,tmp):
        super().__init__(tmp/"logical","https://fake.invalid/archive",cache_dir=tmp/"cache",cache_files=2)
        self.files={}
        self.calls=[]
        self.fail_stat=False
        self.fail_copy=0

    def _call(self,command,*args):
        self.calls.append((command,args))
        def result(code=0,stdout="",stderr=""):
            return SimpleNamespace(returncode=code,stdout=stdout,stderr=stderr)
        def key(url):
            return unquote(urlparse(url).path).removeprefix("/archive/")
        if command=="gfal-stat":
            if self.fail_stat: return result(1,stderr="HTTP 403 Permission denied")
            k=key(args[0])
            return result(stdout=f"Size: {len(self.files[k])}\n") if k in self.files else result(2,stderr="No such file or directory")
        if command=="gfal-ls":
            k=key(args[0]).rstrip("/")+"/"
            items=sorted({x[len(k):].split("/")[0] for x in self.files if x.startswith(k)})
            return result(stdout="\n".join(items)) if items else result(2,stderr="No such file or directory")
        if command=="gfal-copy":
            src,dst=args[-2:]
            if self.fail_copy:
                self.fail_copy-=1
                return result(1,stderr="Temporary transport failure")
            if src.startswith("file:"):
                k=key(dst)
                if k in self.files: return result(1,stderr="Destination exists")
                self.files[k]=Path(unquote(urlparse(src).path)).read_bytes()
            else:
                Path(unquote(urlparse(dst).path)).write_bytes(self.files[key(src)])
            return result()
        raise AssertionError(command)


def test_gfal_checks_copy_and_remote_mat(tmp_path):
    s=FakeGFAL(tmp_path)
    path=s.root/"out"/"test.mat"
    with use_storage(s):
        assert check_if_file_exists(path)==(False,False,0)
        s.fail_copy=1
        save_mat(path,{"x":np.arange(3)})
        assert check_if_file_exists(path)[0:2]==(True,True)
        np.testing.assert_array_equal(loadmat(path,simplify_cells=True)["x"],np.arange(3))
        assert list_files(path.parent,"*.mat")==[path]
        try: save_mat(path,{"x":0})
        except FileExistsError: pass
        else: raise AssertionError("Overwrote remote data")
        s.files["out/empty.mat"]=b""
        assert check_if_file_exists(path.parent/"empty.mat")== (True,False,0)
        s.fail_stat=True
        try: check_if_file_exists(path)
        except OSError: pass
        else: raise AssertionError("Permission failure mistaken for missing file")
    assert all("-f" not in args for command,args in s.calls if command=="gfal-copy")


def test_gfal_sfdb_exact_index_and_lazy_download(tmp_path):
    s=FakeGFAL(tmp_path)
    d=s.root/"H"
    s.files["H/a.SFDB09"]=struct.pack("<dd",100.,8.)+struct.pack("<dd",104.,8.)
    s.files["H/b.SFDB09"]=struct.pack("<dd",108.,8.)
    def reader(f,want_sft=True):
        b=f.read(16)
        if not b: return 0,None,None,None
        gps,tbase=struct.unpack("<dd",b)
        return SimpleNamespace(gps_sec=gps,tbase=tbase),None,None,np.array([gps])
    idx=tmp_path/"index.npz"
    with use_storage(s):
        build_index(d,idx,reader=reader)
        rows,sizes=read_index(d,idx)
        assert [r[0] for r in rows]==[100,104,108]
        assert [r[3] for r in rows]==[0,16,0]
        # New worker, empty cache; constructing the exact index downloads no SFDB.
        for p in s.cache.iterdir(): p.unlink()
        s.calls=[]
        records,sizes=read_index(d,idx)
        assert not any(c=="gfal-copy" for c,_ in s.calls)
        from binarygfh.data import SFDBStore
        store=SFDBStore.__new__(SFDBStore)
        store.index={"H":records};store.file_sizes=sizes;store.reader=reader
        assert list(store.masters("H",100,1,.5))==[]
        assert [h.gps_sec for h,_ in store.masters("H",102,1,.5)]==[100]
        copies=[args for c,args in s.calls if c=="gfal-copy"]
        assert len(copies)==1 and copies[0][0].endswith("a.SFDB09")
        s.files["H/c.SFDB09"]=b"new"
        try: read_index(d,idx)
        except ValueError as e: assert "inventory changed" in str(e)
        else: raise AssertionError("Stale SFDB inventory accepted")


def test_gfal_coincidence_stages_and_upload(tmp_path):
    from binarygfh import SearchConfig
    from binarygfh.pbh_search_do_coincidences_v2 import pbh_search_do_coincidences_v2
    s=FakeGFAL(tmp_path)
    cfg=SearchConfig(71,169,.5,314,.069312939695989,.1,"O4c")
    directory=s.root/"cand"/f"config_{cfg.tag}"
    for d in ("H","L"):
        s.files[str((directory/f"{d}_cand_test.mat").relative_to(s.root))]=b"fixture"
    def fake_match(directory,*a):
        assert len(list(directory.glob("*.mat")))==2
        return [(123.,123.,None,None)]
    def fake_run(directory,output,*a):
        output.parent.mkdir(exist_ok=True)
        output.write_bytes(b"coinc")
        return [dict(d=[1.])]
    from importlib import import_module
    module=import_module("binarygfh.pbh_search_do_coincidences_v2")
    with use_storage(s),patch.object(module,"match_candidate_files",side_effect=fake_match),patch.object(module,"run_directory",side_effect=fake_run):
        target,coins=pbh_search_do_coincidences_v2(cfg,s.root/"cand",s.root/"coin")
        assert coins and s.files[str(target.relative_to(s.root))]==b"coinc"


def test_remote_coarse_resume_does_not_overwrite(tmp_path):
    import importlib
    from dataclasses import asdict
    from binarygfh import SearchConfig
    from binarygfh.pbh_search_pm_gfh_v3 import coarse_output_paths
    from binarygfh.search_times import run_coarse_batch
    s=FakeGFAL(tmp_path)
    c=SearchConfig(71,169,.5,314,.069312939695989,.1,"O4c")
    t=1450000000.
    result=dict(asdict(c),det="H",t00=t,which_hough="gfh_nonuni",cand2=np.ones((17,10)),
                pout=np.empty((5,0)),hfdf=dict(y=np.zeros((2,2))),basic_info={})
    drv=importlib.import_module("binarygfh.pbh_search_pm_gfh_v3")
    out=s.root/"out"
    paths=coarse_output_paths(c,t,"H",out,True)
    with use_storage(s):
        save_mat(paths["pm"],result)
        key=str(paths["pm"].relative_to(s.root))
        before=s.files[key]
        with patch.object(drv,"build_peakmap",return_value=(None,{})),patch.object(drv,"search_peakmap",return_value=result):
            r=run_coarse_batch(c,{"starts":[t]},None,"H",outdir=out,save_pm_hm_flag=True)
        assert r["created"]==1 and s.files[key]==before
        with patch.object(drv,"build_peakmap",side_effect=AssertionError("Already completed")):
            r=run_coarse_batch(c,{"starts":[t]},None,"H",outdir=out,save_pm_hm_flag=True)
        assert r["skipped"]==1 and r["created"]==0


def test_gfal_job_bundle_and_worker_without_mount(tmp_path):
    import sys,json,shutil
    from binarygfh import cnaf_jobs as jobs
    s=FakeGFAL(tmp_path)
    idx=tmp_path/"indices";idx.mkdir()
    for d in ("H","L"):
        (idx/f"SFDB_index_{d}.npz").write_bytes(b"index fixture")
    b=tmp_path/"jobs"; out=s.root/"out"
    args=["cnaf_jobs","prepare",str(b),"--run","O4c","--python",sys.executable,
          "--output",str(out),"--science-dir",str(tmp_path/"segments"),
          "--sfdb-h",str(s.root/"H"),"--sfdb-l",str(s.root/"L"),
          "--storage-root",str(s.root),"--sfdb-index-dir",str(idx),
          "--configs","5","--coarse-batches","1","--injection-batches","1","--ninj","1"]
    with patch.object(sys,"argv",args),patch.object(jobs,"make_storage",return_value=s):
        jobs.main()
    sub=(b/"inject.sub").read_text()
    assert "SFDB_index_H.npz" in sub and "SFDB_index_L.npz" in sub
    row=jobs._read(b,"inject")[0]
    sd=tmp_path/"sandbox";sd.mkdir()
    for path in (b/"site.json",b/"inject.txt",b/"configs"/"config_5.json",
                 b/"indices"/"SFDB_index_H.npz",b/"indices"/"SFDB_index_L.npz"):
        shutil.copyfile(path,sd/path.name)
    for d in ("H","L"):
        (sd/f"Science{d}_O4c.txt").write_text("INI FIN\n1 2\n")
    assert not out.exists() and not (s.root/"H").exists()
    with patch.object(jobs.subprocess,"run",return_value=SimpleNamespace(returncode=0)) as run:
        jobs.worker(sd,"inject","O4c",row)
    assert run.call_count==1
    c=json.loads((sd/"job_config.json").read_text())
    assert c["storage"]=="gfal" and c["sfdb_indices"]["H"]==str(sd/"SFDB_index_H.npz")
    assert not out.exists()  # no accidental local output directory


def test_remote_injection_batch_skip(tmp_path):
    import importlib
    from binarygfh import SearchConfig
    from binarygfh.data import SyntheticNoiseStore,NoUsableData
    from binarygfh.injection_campaign import make_example_catalogue
    drv=importlib.import_module("binarygfh.pbh_inject_v3_V_calc_fu")
    cfg=SearchConfig(71,169,.5,314,.069312939695989,.1,"O4c")
    cat=make_example_catalogue(cfg,.09221993,1.,[1450000000.])
    s=FakeGFAL(tmp_path)
    with use_storage(s),patch.object(drv,"pbh_search_pm_gfh_v3",side_effect=NoUsableData("test")) as run:
        first=drv.pbh_inject_v3_V_calc_fu(cfg,cat,SyntheticNoiseStore(),dmin=0,dmax=1,output_root=s.root/"inj")
        second=drv.pbh_inject_v3_V_calc_fu(cfg,cat,SyntheticNoiseStore(),dmin=0,dmax=1,output_root=s.root/"inj")
        assert run.call_count==1
        assert second["campaign_id"]==first["campaign_id"] and second["num_valid"]==0
