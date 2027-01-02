"""Offline orchestration checks; never submit a real Condor job."""
import importlib.util
import json
from pathlib import Path
import subprocess
import shutil
import sys
from tempfile import TemporaryDirectory
from types import ModuleType, SimpleNamespace
import unittest
from unittest.mock import patch
from zipfile import ZipFile
from scipy.io import loadmat, savemat  # Preload before sys.modules mocks.

# The scheduler is stdlib-only until it plans/runs numerical work. Load it
# without importing the numerical package so these tests work off-cluster.
path = Path(__file__).resolve().parents[1]/"src/binarygfh/distributed_jobs.py"
spec = importlib.util.spec_from_file_location("binarygfh.distributed_jobs", path)
jobs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(jobs)


def mock_numerics():
    package = ModuleType("binarygfh")
    package.__path__ = []
    data = ModuleType("binarygfh.data")
    data.as_list = lambda x: x
    data.noise_output_path = lambda p, s: p
    search = ModuleType("binarygfh.pbh_search_pm_gfh_v3")
    search.SearchConfig = lambda **kw: SimpleNamespace(tag="test_config", **kw)
    times = ModuleType("binarygfh.search_times")
    times.coarse_schedule = lambda cfg, settings, *a, **kw: settings["starts"]
    times.split_search_batch = lambda starts, i, n: (starts[(i-1)*len(starts)//n:i*len(starts)//n], n)
    return {m.__name__:m for m in (package,data,search,times)}


class DistributedJobs(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory(prefix="binarygfh-test-")
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.output = self.root/"results"
        self.campaign = self.root/"campaign"
        self.settings = self.root/"settings.json"
        self.masks = self.root/"masks"
        self.masks.mkdir()
        for d in ("H","L"):
            (self.masks/f"Science{d}_O4a.txt").write_text("INI FIN\n100 200\n")
        jobs.write_json(self.settings, dict(config={"run":"O4a"}, starts=[100,110,120],
            output=str(self.output), science_dir=str(self.masks),
            sfdb_dirs={"H":"/worker-only/H","L":"/worker-only/L"}, search_batches=2))

    def prepare(self, **kwargs):
        # Mock only numerical scheduling/config parsing and the installed source
        # snapshot. Everything concerning job setup/transfer/queue is real.
        def snapshot(path):
            with ZipFile(path,"w") as z:
                z.writestr("binarygfh/__init__.py","")
        with patch.dict(sys.modules, mock_numerics()), patch.object(jobs,"snapshot_source",snapshot):
            jobs.prepare(self.settings, self.campaign, "coarse", accounting_group="ligo.test",
                         accounting_user="student", max_jobs=1, **kwargs)
        return jobs.campaign(self.campaign)

    def returned(self, root, plan, row, filename="cand/example.mat", contents=b"test"):
        r = root/"returned"/row["job"]
        p = r/"products"/filename
        p.parent.mkdir(parents=True)
        p.write_bytes(contents)
        jobs.write_json(r/"manifest.json",dict(campaign_id=plan["campaign_id"],row=row,status="done",
                    products={filename:jobs.digest(p)}, report={"created":len(row["starts"]),"skipped":0,"aborted":0}))
        return p

    def test_site_requirements(self):
        r = jobs.requirements("INFN-CNAF","IN2P3","HasSFDB")
        self.assertIn("HAS_CVMFS_software_igwn_org",r)
        self.assertNotIn("HAS_CVMFS_gwosc_osgstorage_org",r)
        self.assertIn("TARGET.HasSFDB =?= true",r)
        with self.assertRaises(ValueError):
            jobs.requirements("CNAF","cnaf")
        with self.assertRaises(ValueError):
            jobs.requirements(require_attribute="x || true")

        self.assertNotIn("GLIDEIN_Site", jobs.requirements())
        self.assertNotIn("GLIDEIN_Site", jobs.requirements("", ""))
        self.assertIn('stringListIMember(TARGET.GLIDEIN_Site, "CNAF,PIC", ",") =?= true',
                      jobs.requirements("PIC,cnaf"))
        excluded = jobs.requirements(exclude_sites="PIC,NIKHEF")
        self.assertIn('stringListIMember(TARGET.GLIDEIN_Site, "NIKHEF,PIC", ",") =?= false', excluded)
        self.assertNotIn("=?= true)", excluded.split("stringListIMember", 1)[1])
        with self.assertRaises(ValueError):
            jobs.requirements("CNAF,,PIC")

    def test_verified_cnaf_paths(self):
        for run, folder in (("O4a", "O4"), ("O4b", "O4b")):
            self.assertEqual(jobs.cnaf_sfdb_dirs(run), {
                d: f"/storage/gpfs_virgo/virgo4/virgo/RomePSS/{d}/sfdb/{folder}/C00/CLEAN_AR/2048"
                for d in ("H", "L")})
        self.assertEqual(jobs.cnaf_sfdb_dirs("O4a", {"H": "data/H"})["H"],
                         jobs.cnaf_sfdb_dirs("O4a")["H"])
        with self.assertRaises(ValueError):
            jobs.cnaf_sfdb_dirs("O4c")
        self.assertEqual(jobs.cnaf_sfdb_dirs("O4c", {"H": "/verified/H", "L": "/verified/L"}),
                         {"H": "/verified/H", "L": "/verified/L"})

    def test_site_aware_paths_and_resubmit_filters(self):
        self.assertEqual(jobs.resolve_sfdb_dirs("O4a", None, "INFN-CNAF"),
                         jobs.cnaf_sfdb_dirs("O4a"))
        for include in (None, "PIC", "CNAF,PIC"):
            with self.assertRaises(ValueError):
                jobs.resolve_sfdb_dirs("O4a", None, include)
        supplied = {"H": "/shared/H", "L": "/shared/L"}
        self.assertEqual(jobs.resolve_sfdb_dirs("O4a", supplied, "CNAF,PIC"), supplied)

        settings = jobs.read_json(self.settings)
        settings.pop("sfdb_dirs")
        jobs.write_json(self.settings, settings)
        root, plan, rows = self.prepare(include_sites="CNAF", exclude_sites="PIC")
        self.assertEqual(jobs.read_json(root/"inputs/settings.json")["sfdb_dirs"],
                         jobs.cnaf_sfdb_dirs("O4a"))
        first = next((root/"submissions").glob("*/binarygfh.sub")).read_text()
        self.assertIn('stringListIMember(TARGET.GLIDEIN_Site, "CNAF", ",") =?= true', first)
        self.assertIn('stringListIMember(TARGET.GLIDEIN_Site, "PIC", ",") =?= false', first)
        changed = jobs.schedule(root, include_sites="CNAF,NIKHEF", exclude_sites="").read_text()
        self.assertIn('stringListIMember(TARGET.GLIDEIN_Site, "CNAF,NIKHEF", ",") =?= true', changed)
        self.assertNotIn('stringListIMember(TARGET.GLIDEIN_Site, "PIC"', changed)
        cleared = jobs.schedule(root, include_sites="", exclude_sites="").read_text()
        self.assertNotIn("GLIDEIN_Site", cleared)

    def test_prepare_no_submission_and_mounted_data(self):
        root, plan, rows = self.prepare()
        self.assertEqual(len(rows),4)
        self.assertEqual(rows[0]["starts"],rows[1]["starts"])
        self.assertEqual(rows[2]["starts"],rows[3]["starts"])
        self.assertEqual(rows[0]["starts"]+rows[2]["starts"],[100.,110.,120.])
        self.assertTrue((root/"inputs/ScienceH_O4a.txt").is_file())
        self.assertEqual(jobs.read_json(root/"inputs/settings.json")["sfdb_dirs"]["H"],"/worker-only/H")
        sub = next((root/"submissions").glob("*/binarygfh.sub")).read_text()
        self.assertIn("when_to_transfer_output = ON_SUCCESS",sub)
        self.assertNotIn("GLIDEIN_Site", sub)
        self.assertIn("transfer_output_files = $(job)",sub)
        self.assertNotIn("/worker-only",sub)
        self.assertNotIn("getenv = True",sub)
        self.assertEqual(len(next((root/"submissions").glob("*/jobs.txt")).read_text().splitlines()),1)
        subprocess.run(["bash","-n",str(root/"run_binarygfh.sh")], check=True)

    def test_queue_and_resume(self):
        root, plan, rows = self.prepare()
        self.returned(root,plan,rows[0])
        ads=[dict(BinaryGFHCampaign=str(root),BinaryGFHJob=rows[1]["job"],JobStatus=5)]
        with patch.object(jobs.subprocess,"run",return_value=SimpleNamespace(stdout=json.dumps(ads))) as run:
            sub=jobs.schedule(root,check_queue=True)
            self.assertEqual(run.call_args.args[0][0],"condor_q")
        self.assertEqual((sub.parent/"jobs.txt").read_text().splitlines(),
                         [r["job"] for r in rows[2:]])
        with patch.object(jobs.subprocess,"run",side_effect=OSError("No schedd")):
            with self.assertRaises(RuntimeError):
                jobs.schedule(root,submit=True)
        with patch.object(jobs.subprocess,"run",return_value=SimpleNamespace(stdout="[]")) as run:
            jobs.schedule(root,submit=True,max_jobs=1)
            self.assertEqual(run.call_count,2)
            self.assertEqual(run.call_args.args[0][0],"condor_submit")

    def test_collect_idempotent_and_no_overwrite(self):
        root, plan, rows = self.prepare()
        for i,row in enumerate(rows):
            self.returned(root,plan,row,f"cand/file{i}.mat",bytes([i]))
        self.assertEqual(jobs.collect(root,offline=True),4)
        self.assertEqual(jobs.collect(root,offline=True),4)
        (self.output/"cand/file0.mat").write_bytes(b"changed")
        with self.assertRaises(FileExistsError):
            jobs.collect(root,offline=True)
        self.assertEqual((self.output/"cand/file0.mat").read_bytes(),b"changed")

    def test_corruption_and_missing_results(self):
        root, plan, rows = self.prepare()
        p = self.returned(root,plan,rows[0])
        with self.assertRaises(RuntimeError):
            jobs.collect(root,offline=True)
        self.assertEqual(jobs.collect(root,offline=True,partial=True),1)
        p.write_bytes(b"corrupt")
        with self.assertRaises(ValueError):
            jobs.schedule(root)
        with self.assertRaises(ValueError):
            jobs.collect(root,offline=True,partial=True)

    def test_worker_and_collect_with_mock_science_driver(self):
        # Simulate the mount on a worker. Run the real worker and transfer
        # manifest logic, mocking only the numerical science calculation.
        settings = jobs.read_json(self.settings)
        for det in ("H","L"):
            mount = self.root/f"mounted_{det}"
            mount.mkdir()
            (mount / "test.SFDB09").write_bytes(b"test")
            settings["sfdb_dirs"][det] = str(mount)
        jobs.write_json(self.settings, settings)
        root, plan, rows = self.prepare()
        scratch = self.root/"scratch"
        scratch.mkdir()
        shutil.copytree(root/"inputs", scratch/"inputs")
        mods = mock_numerics()
        data = mods["binarygfh.data"]
        data.SyntheticNoiseStore = SimpleNamespace()
        data.SFDBStore = lambda dirs, science, run, indices: dirs
        search = mods["binarygfh.pbh_search_pm_gfh_v3"]
        search.coarse_output_paths = lambda cfg,t,det,out,save: {"cand":out/"cand"/f"{det}_{t}.mat"}
        search.existing_coarse_products = lambda cfg,t,det,paths: {k:p for k,p in paths.items() if p.is_file()}
        times = mods["binarygfh.search_times"]
        def run_coarse(cfg,settings,store,det,*,start,outdir,**kw):
            for t in start:
                p = search.coarse_output_paths(cfg,t,det,outdir,False)["cand"]
                p.parent.mkdir(parents=True,exist_ok=True)
                savemat(p,{"cand2":[1.,2.,3.]})
            return {"created":len(start),"skipped":0,"aborted":0}
        times.run_coarse_batch = run_coarse
        fu = ModuleType("binarygfh.pbh_search_follow_up_v2")
        fu.pbh_search_follow_up_v2 = lambda *a,**kw: None
        inj = ModuleType("binarygfh.injection_campaign")
        inj.run_injection_campaign = lambda *a,**kw: None
        mods.update({fu.__name__:fu,inj.__name__:inj})
        with patch.dict(sys.modules,mods):
            jobs.worker(rows[0]["job"],scratch)
        shutil.copytree(scratch/rows[0]["job"],root/"returned"/rows[0]["job"])
        self.assertEqual(jobs.collect(root,offline=True,partial=True),len(rows[0]["starts"]))
        self.assertTrue(list(self.output.glob("cand/*.mat")))

    def test_other_stage_batch_numbers(self):
        self.assertEqual([r["batch"] for r in jobs.plan_jobs({}, "inject", 3)], [1,2,3])
        self.assertEqual(len(jobs.plan_jobs({"Nsours_per_batch":25}, "followup", source_count=51)),3)
        self.assertEqual(jobs.plan_jobs({}, "followup", source_count=0),[])

    def test_input_mutation_refuses_submission(self):
        root, plan, rows = self.prepare()
        (root/"inputs/ScienceH_O4a.txt").write_text("modified")
        with self.assertRaises(ValueError):
            jobs.schedule(root)


if __name__ == "__main__":
    unittest.main()
