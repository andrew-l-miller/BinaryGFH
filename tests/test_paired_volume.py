"""Paired campaign orchestration and shell analysis; no cluster required."""
import importlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import sys
import unittest
from unittest.mock import patch

import numpy as np
from scipy.io import loadmat, savemat
from binarygfh import SearchConfig, cnaf_jobs
from binarygfh.injection_campaign import run_injection_campaign,make_example_catalogue
from binarygfh.injection_metadata import catalogue_fingerprint
from binarygfh.paired_volume import load_pairs,summarize
from binarygfh.psd_options import psd_options, highpass_master

DRIVER=importlib.import_module("binarygfh.pbh_inject_v3_V_calc_fu")
CFG=SearchConfig(71,169,.5,314,.069312939695989,.1,"O4a")
T0=1368983715.


class PairedVolumeTests(unittest.TestCase):
    def test_cnaf_plan(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp); bundle=root/"jobs"
            argv=["cnaf_jobs","prepare",str(bundle),"--run","O4a",
                  "--python",sys.executable,"--output",str(root/"out"),
                  "--science-dir",str(root/"segments"),"--sfdb-h",str(root/"H"),
                  "--sfdb-l",str(root/"L"),"--storage","filesystem","--configs","4","5",
                  "--masses-per-config","3","--psd-methods","standard","long_hp","--paired",
                  "--no-followup","--pn","3.5","--q","1",
                  "--injection-batches","4","--ninj","50"]
            with patch.object(sys,"argv",argv):
                cnaf_jobs.main()
            rows=cnaf_jobs._read(bundle,"inject")
            self.assertEqual(len(rows),384)
            self.assertFalse((bundle/"coarse.sub").exists())
            self.assertFalse((bundle/"followup.sub").exists())
            self.assertEqual({float(r["mc"]) for r in rows},{.036,.047,.06392035,.075,.084,.098})
            site=cnaf_jobs._site(bundle)
            for r in rows:
                opts=site["injection_options"][r["job_id"]]
                self.assertLess(opts["dmin"],float(r["dmax"]))
                self.assertTrue(opts["paired"])
                self.assertEqual(opts["highpass_stop_hz"],40. if opts["psd_method"]=="long_hp" else 0.)
                self.assertEqual(opts["long_psd_mode"],"raw")
                self.assertFalse(opts["followup_enabled"])
                cmd=cnaf_jobs._command(bundle,"inject",r)
                self.assertIn("--no-followup",cmd)
                self.assertIn("--paired",cmd)
                self.assertEqual(cmd[cmd.index("--psd-method")+1],opts["psd_method"])
            for config,edges in [(4,[0,500,1000,2000,3000,4000,5000,6000,8000]),
                                 (5,[0,500,1000,1500,2000,3000,4000,5000,6000])]:
                actual={(site["injection_options"][r["job_id"]]["dmin"],float(r["dmax"]))
                        for r in rows if int(r["config"])==config}
                self.assertEqual(actual,set(zip(edges,edges[1:])))
                self.assertEqual(sum(int(r["config"])==config for r in rows),192)
            first=rows[0]; self.assertEqual(float(first["dmax"]),500.)
            self.assertEqual(len({r["job_id"] for r in rows}),384)

    def test_cnaf_shell_overrides(self):
        for flags,expected in [
            (["--distance-shells","8000","10000","12000"],{(8000,10000),(10000,12000)}),
            (["--historical-radii"],set(zip([0,700,1400,2100,2800,3500],[700,1400,2100,2800,3500,4200]))),
            (["--dmax","1000","--shell-fractions","0","1","2"],{(0,1000),(1000,2000)}),
        ]:
            with TemporaryDirectory() as tmp:
                root=Path(tmp); bundle=root/"jobs"
                argv=["cnaf_jobs","prepare",str(bundle),"--run","O4a",
                      "--python",sys.executable,"--output",str(root/"out"),
                      "--science-dir",str(root/"segments"),"--sfdb-h",str(root/"H"),
                      "--sfdb-l",str(root/"L"),"--storage","filesystem","--configs","4",
                      "--masses-per-config","3","--psd-methods","standard","long_hp","--paired",
                      "--no-followup","--pn","3.5","--q","1","--injection-batches","1","--ninj","2"]+flags
                with patch.object(sys,"argv",argv):
                    cnaf_jobs.main()
                site=cnaf_jobs._site(bundle)
                rows=cnaf_jobs._read(bundle,"inject")
                actual={(site["injection_options"][r["job_id"]]["dmin"],float(r["dmax"])) for r in rows}
                self.assertEqual(actual,expected)
                self.assertEqual(len(rows),len(expected)*3*2)

    def test_pair_draws_and_shell_seeds(self):
        store=SimpleNamespace(segments={d:np.array([[T0,T0+200000.]]) for d in ("H","L")})
        cats=[]
        def runner(cfg,r,store,**kw):
            cats.append((r,kw))
        for lo,hi,method in [(0,500,"standard"),(0,500,"long_hp"),(500,1000,"standard")]:
            run_injection_campaign(CFG,dict(where_am_i="cnaf",starts="many",paired=True,
                                           followup_enabled=False,psd_method=method),
                                   store,"unused",mc=.098,Ninj=10,dmin=lo,dmax=hi,
                                   PN_order=0,q=1.,runner=runner,save_output=False)
        a,b,c=[x[0] for x in cats]
        fp=lambda r:catalogue_fingerprint(r["source_all"],r["d_all"],r["t00_all"])
        self.assertEqual(fp(a),fp(b))
        np.testing.assert_array_equal(a["t00_all"],b["t00_all"])
        self.assertNotEqual(fp(a),fp(c))
        self.assertTrue(np.all((c["d_all"]>=500)&(c["d_all"]<=1000)))
        self.assertFalse(cats[1][1]["followup_enabled"])

    def make_records(self,root):
        store=SimpleNamespace()
        for j,(lo,hi) in enumerate([(0,500),(500,1000)]):
            cat=make_example_catalogue(CFG,.098,hi,[T0,T0+90000],dmin=lo,seed=j)
            for method in ("standard","long_hp"):
                cand=np.zeros((17,1)); cand[5]=6 if method=="long_hp" or j==0 else 4
                with patch.object(DRIVER,"pbh_search_pm_gfh_v3",
                        return_value=dict(cand2=cand,job_info={},hm_job={"epoch":0})) as search, \
                     patch.object(DRIVER,"pbh_coincidences",return_value=dict(d=[0],cand1=cand,cand2=cand)), \
                     patch.object(DRIVER,"injection_match",return_value=(True,0,np.array([0.]))), \
                     patch.object(DRIVER.fu,"frequency_track",return_value=100.), \
                     patch.object(DRIVER,"followup_loader",side_effect=AssertionError("FU called")):
                    out=DRIVER.pbh_inject_v3_V_calc_fu(CFG,cat,store,dmin=lo,dmax=hi,
                        output_root=root,psd=psd_options(method),followup_enabled=False,paired_seed=0)
                    self.assertTrue(np.isnan(out["V_fu"]))
                    # A passing coarse recovery must not cause FU execution.
                    self.assertEqual(out["runtime_num_followups"],0)
                    self.assertEqual(search.call_args.kwargs.get("psd",{}).get("psd_method","standard"),method)

    def test_results_pair_and_shell_sum(self):
        with TemporaryDirectory() as root:
            self.make_records(Path(root))
            [(meta,pairs)]=load_pairs(root,1)
            # Exercise the manifest-based completeness check without a real scheduler.
            bundle=Path(root)/"bundle";bundle.mkdir()
            rows=[]; options={}
            for j,(lo,hi) in enumerate([(0,500),(500,1000)]):
                for method in ("standard","long_hp"):
                    job=f"shell{j}_{method}"
                    rows.append(cnaf_jobs._row(job,5,batch=1,mc=.098,dmax=hi,ninj=2,pn=0,q=1))
                    options[job]=dict(dmin=lo,psd_method=method,paired_seed=0)
            (bundle/"site.json").write_text(json.dumps(dict(run="O4a",injection_options=options)))
            (bundle/"inject.txt").write_text("".join(" ".join(str(r[k]) for k in cnaf_jobs.COLS)+"\n" for r in rows))
            self.assertEqual(len(load_pairs(root,bundles=[bundle])),1)
            summary,draws=summarize(meta,pairs,bootstrap=30)
            self.assertEqual(len(draws),4)
            self.assertAlmostEqual(summary["V_standard"],4*np.pi/3*.5**3)
            self.assertAlmostEqual(summary["V_long_hp"],4*np.pi/3)
            self.assertAlmostEqual(summary["ratio"],8)
            self.assertAlmostEqual(summary["distance_ratio"],2)
            self.assertEqual(summary["gps_day_clusters"],2)
            self.assertEqual(summary["bootstrap_retained"],30)
            self.assertEqual(summary["shells"][1]["long_hp_only"],2)
            # Verify strict catalogue mismatch and missing-file rejection.
            path=next(p for p in Path(root).rglob("*.mat") if "long_hp"==json.loads(loadmat(p,simplify_cells=True)["campaign_metadata_json"])["psd_method"])
            raw=loadmat(path,simplify_cells=True)
            raw["catalogue_fingerprint"]="wrong"
            savemat(path,{k:v for k,v in raw.items() if not k.startswith("__")},long_field_names=True)
            with self.assertRaisesRegex(ValueError,"Unpaired"):
                load_pairs(root,1)
            path.unlink()
            with self.assertRaisesRegex(ValueError,"Missing"):
                load_pairs(root,1)

    def test_psd_dispatch_to_real_master(self):
        from binarygfh.data import build_peakmap
        from pyhough import FFTing
        master=np.ones(2048,complex)
        store=SimpleNamespace(masters=lambda *a: iter([(SimpleNamespace(tbase=16.),master)]))
        for method,target in (("standard","change_FFT_length"),("long_hp","change_fft_length_longpsd")):
            with patch.object(FFTing,target,create=True,side_effect=RuntimeError("PSD route")) as resize:
                with self.assertRaisesRegex(RuntimeError,"PSD route"):
                    build_peakmap(store,"H",T0,314,.5,(71,169),psd_method=method)
                if method=="long_hp":
                    np.testing.assert_array_equal(resize.call_args.args[0],highpass_master(master,16.))
                    self.assertEqual(resize.call_args.kwargs["L"],4.)
                    self.assertEqual(resize.call_args.kwargs["K"],8)
                    self.assertEqual(resize.call_args.kwargs["mode"],"raw")
                else:
                    np.testing.assert_array_equal(resize.call_args.args[0],master)
                self.assertEqual(resize.call_args.kwargs["psd_method"],"ar")

    def test_original_highpass_response(self):
        # DC, stopband, taper endpoints and in-band signal stay exact.
        tbase=2.
        z=np.full(256,1.+2j)
        original=z.copy()
        hp=highpass_master(z,tbase)
        np.testing.assert_array_equal(z,original)
        np.testing.assert_array_equal(hp[:81],0.)
        for f in (40.5,45.,50.,55.,59.5):
            self.assertAlmostEqual(hp[int(f*tbase)]/z[int(f*tbase)],
                                   .5*(1-np.cos(np.pi*(f-40)/20)))
        np.testing.assert_array_equal(hp[120:],z[120:])
        np.testing.assert_array_equal(highpass_master(np.zeros(256),tbase),0.)
        self.assertEqual(psd_options("standard")["highpass_kind"],"none")
        self.assertEqual(psd_options("long_hp")["highpass_pass_hz"],60.)

    def test_psd_option_validation(self):
        with self.assertRaises(ValueError):
            psd_options("long_hp",5,8,"median")
        with self.assertRaises(ValueError):
            psd_options("long_hp",4,0,"median")
        with self.assertRaises(ValueError):
            psd_options("long_hp",4,8,"median")


if __name__=="__main__":
    unittest.main()
