"""Independent PN physics and paired production comparisons."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.io import loadmat
from pyhough.pbh_pn import initialize_pn_source, pn_frequency_amplitude, recovery_reference
from . import SearchConfig, pbh_inject_v3_V_calc_fu
from .data import as_list, SFDBStore, FixtureStore
from .compare_production import compare_files, check


def compare_source(a,b):
    for k in ("PN_order","q","m1","m2","tau_PN","tau_band_end","signal_duration","signal_fmax"):
        np.testing.assert_allclose(a[k],b[k],rtol=1e-10,atol=1e-9,err_msg=k)


def physics_reference(path):
    refs=as_list(loadmat(path,simplify_cells=True)["refs"])
    for r in refs:
        s=r["source"]
        p=initialize_pn_source(r["base"],s["PN_order"],s["q"],s["signal_fmax"])
        compare_source(p,s)
        amp,f=pn_frequency_amplitude(r["times"],p)
        np.testing.assert_allclose(f,r["freqs"],rtol=1e-10,atol=1e-9)
        np.testing.assert_allclose(amp*1e20,r["amps"],rtol=1e-10,atol=1e-14)
        if s["PN_order"]>0:
            fit=recovery_reference(p,r["epoch"],r["duration"])
            for k in ("x0","f0","kn","mc","df0","tau","t00"):
                np.testing.assert_allclose(fit[k],r["fit"][k],rtol=1e-9,atol=0,err_msg=k)
    print(f"STRICT PN PHYSICS COMPARISON: PASS ({len(refs)} tracks)")


def paired_production(q,settings_path,reference_dir="validation/matlab/fixtures/production_equivalence",output_dir="results/validation/pn"):
    settings=json.loads(Path(settings_path).read_text())
    cfg=SearchConfig(**settings["config"])
    store=(FixtureStore(settings["masters"],settings["science_dir"],cfg.run)
           if "masters" in settings else
           SFDBStore(settings["sfdb_dirs"],settings["science_dir"],cfg.run))
    base=Path(reference_dir)/f"pn_q{q:.12g}"
    output=Path(output_dir)/f"pn_q{q:.12g}"
    results=[]
    for order in (0,3.5):
        folder=base/f"PN{order:g}"
        m=folder/"matlab"/"injection_reference.mat"
        r=loadmat(m,simplify_cells=True)
        out=output/f"PN{order:g}"/"injection_result.mat"
        a=pbh_inject_v3_V_calc_fu(cfg,m,store,dmin=r["dmin"],dmax=r["dmax"],
                                output=out,CR_thr=5.,coin_dist=3.,uncert_flag=True,
                                science_weights=settings.get("followup_science_weights",False))
        compare_files("inject",out,m)
        for key in ("d_all","h0_all","t00_all","pdet_fu","Verr_fu"):
            check(key,np.squeeze(a[key]),np.squeeze(r[key]))
        check("recovered flags",np.ravel(a["recovered"]),np.ravel(r["recovered"]),exact=True)
        for p,s in zip(as_list(a["source_all"]),as_list(r["source_all"])):
            compare_source(p,s)
            assert p["PN_order"]==order and p["q"]==q
        print(f"STRICT PRODUCTION INJECTIONS PN{order:g}: PASS")
        if not np.any(a["recovered"]):
            print("WARNING: no recovery; injection FU not exercised")
        results.append(a)
    a,b=results
    for k in ("d_all","h0_all","t00_all"):
        check("paired "+k,a[k],b[k],exact=True)
    for p,s in zip(as_list(a["source_all"]),as_list(b["source_all"])):
        for k in ("mc","f0","a","d","psi","cosiota","t00"):
            check("paired "+k,p[k],s[k],exact=True)
    common=a["valid"] & b["valid"]
    print(f"Common valid injections: {np.count_nonzero(common)}/{len(common)}")
    for label,key in (("coarse","recovered"),("post-FU","passed_fu")):
        n0=np.count_nonzero(a[key]&common&a["recovered"])
        n35=np.count_nonzero(b[key]&common&b["recovered"])
        print(f"{label}: 0PN={n0}, 3.5PN={n35}, ratio={n35/n0 if n0 else float('nan'):.6g}")
    print("PAIRED PN PRODUCTION COMPARISON: PASS (small regression, not sensitivity estimate)")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",choices=["physics","production"])
    p.add_argument("--reference",default="validation/matlab/fixtures/PBH_PN_physics_reference.mat")
    p.add_argument("--q",type=float,default=1.)
    p.add_argument("--settings",default="configs/O4a/coarse.json")
    p.add_argument("--reference-dir",default="validation/matlab/fixtures/production_equivalence")
    p.add_argument("--output-dir",default="results/validation/pn")
    a=p.parse_args()
    if a.stage=="physics":
        physics_reference(a.reference)
    else:
        paired_production(a.q,a.settings,a.reference_dir,a.output_dir)


if __name__=="__main__":
    main()
