"""Run actual Python production drivers, compare against independent MATLAB runs."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.io import loadmat
from . import (SearchConfig, pbh_search_do_coincidences_v2,
               pbh_search_get_sig_coin_cands_v2, pbh_search_follow_up_v2,
               pbh_inject_v3_V_calc_fu)
from .data import SFDBStore, FixtureStore
from .compare_production import compare_files, check


def only(directory, pattern):
    files = list(directory.glob(pattern))
    if len(files) != 1:
        raise AssertionError(f"Expected exactly one {pattern} in {directory}: {files}")
    return files[0]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["pairs", "followup", "inject"])
    p.add_argument("--settings", default="configs/O4a/coarse.json")
    p.add_argument("--reference-dir",type=Path,default=Path("validation/matlab/fixtures/production_equivalence"))
    p.add_argument("--output-dir",type=Path,default=Path("results/validation/production"))
    args = p.parse_args()
    settings = json.loads(Path(args.settings).read_text())
    cfg = SearchConfig(**settings["config"])
    base = args.reference_dir
    output = args.output_dir
    if args.stage == "pairs":
        for label in ("real", "injected"):
            folder = base / label
            m = only(folder / "matlab_coin", "COIN_*.mat")
            path, _ = pbh_search_do_coincidences_v2(
                cfg, folder / "cand", output / label / "python_coin", lag=0)
            assert path is not None, "Python produced no COIN file"
            compare_files("coin", path, m)
            print(f"STRICT PRODUCTION COINCIDENCE ({label}): PASS")
            # Isolate stage 3: both implementations read the same MATLAB file.
            path, _ = pbh_search_get_sig_coin_cands_v2(
                folder / "matlab_coin", output / label / "python_sources",
                fap=.01, CR_thr_imposed=5.)
            m = only(folder / "matlab_sources", "*SUMMARY*.mat")
            a, b = (loadmat(f, simplify_cells=True) for f in (path, m))
            if np.size(a["sours_L"]) == 0 and np.size(b["sours_L"]) == 0:
                for k in ("sours_L", "sours_H", "L_cand_to_fu", "H_cand_to_fu",
                          "keep_veto", "tL_to_fu", "tH_to_fu"):
                    check(k + " empty", np.size(a[k]), 0, exact=True)
                    check(k + " MATLAB empty", np.size(b[k]), 0, exact=True)
                assert label == "real", "Injected case must exercise nonempty selection"
            else:
                compare_files("select", path, m)
            print(f"STRICT PRODUCTION SELECTION ({label}): PASS")
        return
    store = (FixtureStore(settings["masters"], settings["science_dir"], cfg.run)
             if "masters" in settings else
             SFDBStore(settings["sfdb_dirs"], settings["science_dir"], cfg.run))
    if args.stage == "followup":
        source = only(base / "injected" / "matlab_sources", "*SUMMARY*.mat")
        m = only(base / "matlab_fu", "FU_SUMMARY_*.mat")
        out = output / "python_fu"
        pbh_search_follow_up_v2(source, out, store, tfft_up_factor=2,
                               uncert_flag=True, batch_ind=1, Nsours_per_batch=1,
                               science_weights=settings.get("followup_science_weights",False))
        compare_files("followup", only(out, "FU_SUMMARY_*.mat"), m)
        py_survivors = {f.name: f for f in out.glob("FU_survivor_*.mat")}
        mat_survivors = {f.name: f for f in m.parent.glob("FU_survivor_*.mat")}
        if py_survivors.keys() != mat_survivors.keys():
            raise AssertionError("Different saved survivor trials")
        for name in sorted(py_survivors):
            a, b = (loadmat(f, simplify_cells=True)
                    for f in (py_survivors[name], mat_survivors[name]))
            for key in ("Lcand", "Hcand", "nc_L_new", "nc_H_new"):
                check(f"{name} {key}", a[key], b[key], atol=1e-10)
            for key in ("cand1", "cand2", "d"):
                check(f"{name} coin {key}", a["coin"][key], b["coin"][key], atol=1e-10)
        print("STRICT PRODUCTION FOLLOW-UP: PASS")
    else:
        m = base / "matlab_inj" / "injection_reference.mat"
        r = loadmat(m, simplify_cells=True)
        out = output / "python_inj" / "injection_result.mat"
        pbh_inject_v3_V_calc_fu(cfg, m, store, dmin=r["dmin"], dmax=r["dmax"],
                               output=out, CR_thr=5., coin_dist=3., uncert_flag=True,
                               science_weights=settings.get("followup_science_weights",False))
        compare_files("inject", out, m)
        a = loadmat(out, simplify_cells=True)
        for key in ("d_all", "h0_all", "t00_all", "pdet_fu", "Verr_fu"):
            check(key, a[key], r[key])
        check("recovered flags", a["recovered"], r["recovered"], exact=True)
        print("STRICT PRODUCTION INJECTIONS: PASS")
        if not np.any(a["recovered"]):
            print("WARNING: No injections recovered; repeat with a smaller dmax to exercise injection FU.")


if __name__ == "__main__":
    main()
