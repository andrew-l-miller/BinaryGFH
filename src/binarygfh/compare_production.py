"""Compare results of the actual five drivers with MATLAB-produced MAT files.

For MATLAB -v7.3 outputs, resave the required fields with -v7 first.
No reimplementation of the actual numerical driver is used here.
"""
import argparse
import numpy as np
from scipy.io import loadmat
from pyhough.pbh_coincidences import candidate_matrix
from .data import FixtureStore,as_list
from .pbh_search_pm_gfh_v3 import SearchConfig,pbh_search_pm_gfh_v3


def check(name,a,b,*,exact=False,atol=0,rtol=1e-8):
    a,b=np.asarray(a),np.asarray(b)
    if a.shape!=b.shape: raise AssertionError(f"{name}: {a.shape} != {b.shape}")
    if exact: np.testing.assert_array_equal(a,b,err_msg=name)
    else: np.testing.assert_allclose(a,b,atol=atol,rtol=rtol,err_msg=name)
    print("PASS",name,a.size)


def compare_coarse(pmfile,hmfile,masters,science_dir):
    p,h=(loadmat(f,simplify_cells=True) for f in (pmfile,hmfile))
    cfg=SearchConfig(**{k:p[k] for k in ("minf","maxf","TFFT","dur","Mcmin","Mcmax","run")},
                     fap=h["fap"],ref_perc_time=h["hm_job"]["ref_perc_time"])
    r=pbh_search_pm_gfh_v3(cfg,p["t00"],p["det"],
        FixtureStore({p["det"]:masters},science_dir,p["run"]),truth=p.get("sour"))
    compare_coarse_arrays(r,r,p,h,metadata=False)


def compare_coarse_arrays(r,hm,p,h,*,metadata=True):
    """Compare production products without rebuilding the peakmap."""
    if metadata:
        for key in ("minf","maxf","TFFT","dur","Mcmin","Mcmax","run","det","t00","overlap"):
            check("PM "+key,r[key],p[key],exact=True)
            check("HM "+key,hm[key],h[key],exact=True)
            check("Python PM/HM "+key,r[key],hm[key],exact=True)
            check("MATLAB PM/HM "+key,p[key],h[key],exact=True)
        for key in ("fap","which_hough"):
            check(key,hm[key],h[key],exact=True)
        check("reference fraction",hm["hm_job"]["ref_perc_time"],h["hm_job"]["ref_perc_time"],exact=True)
        for key in ("gridx","gridk","dx"):
            check("Hough grid "+key,hm["hm_job"][key],h["hm_job"][key])
    # Fractional FFT bins can differ at machine precision between MATLAB and Python.
    check("freqs", r["basic_info"]["freqs"], p["basic_info"]["freqs"],
          atol=1e-12, rtol=0)
    for k in ("index","is_science"):
        check(k,r["basic_info"][k],p["basic_info"][k],exact=True)
    t0=p["basic_info"]["tim"][0]
    check("SFT epochs seconds",(r["basic_info"]["tim"]-t0)*86400,
          (p["basic_info"]["tim"]-t0)*86400,rtol=0,atol=2e-6)
    check("ASD",r["basic_info"]["allsps"],p["basic_info"]["allsps"])
    check("peak row 1", r["pout"][1], p["pout"][1], atol=1e-12, rtol=0)
    check("peak row 3", r["pout"][3], p["pout"][3], exact=True)
    check("peak time seconds",(r["pout"][0]-t0)*86400,(p["pout"][0]-t0)*86400,rtol=0,atol=2e-6)
    check("peak power",r["pout"][2],p["pout"][2],atol=1e-9)
    check("peak ASD",r["pout"][4],p["pout"][4])
    check("p0",r["p0_emp"],p["p0_emp"],exact=True)
    check("HM",hm["hfdf"]["y"],h["hfdf"]["y"],exact=True)
    for key in ("MU","ST"): check(key,hm["hm_job"][key],h["hm_job"][key],atol=1e-10)
    check("CR",hm["CR"],h["CR"],atol=1e-10)
    a,b=(candidate_matrix(x).copy() for x in (hm["cand2"],h["cand2"]))
    a[3]=abs(a[3]); b[3]=abs(b[3])
    check("candidate records",a,b)
    if metadata:
        a,b=(np.asarray(x["cand2"],float).copy() for x in (hm,h))
        a[3]=abs(a[3]); b[3]=abs(b[3])
        check("candidate matrix including padding",a,b)
    for k in ("Sn_arth","Sn_avg"):check(k,r["Sn_fs"][k],p["Sn_fs"][k])
    check("livetime",r["livetime"],p["livetime"])
    check("fraction vetoed",r["perc_veto_spec"],p["perc_veto_spec"])


def compare_files(stage,python_file,matlab_file):
    a,b=(loadmat(p,simplify_cells=True) for p in (python_file,matlab_file))
    if stage=="coin":
        for k in ("num_coin_files", "num_coincidence_times",
                  "num_no_coin", "coin_t0s"):
            check(k, a[k], b[k], exact=True)

        ca, cb = as_list(a["coins"]), as_list(b["coins"])
        check("times with coins", len(ca), len(cb), exact=True)

        for i, (x, y) in enumerate(zip(ca, cb)):
            for k in ("cand1", "cand2"):
                p = candidate_matrix(x[k]).copy()
                m = candidate_matrix(y[k]).copy()

                # Normalize the known k sign convention.
                p[3] = np.abs(p[3])
                m[3] = np.abs(m[3])

                check(f"{i} {k}", p, m)

            check(f"{i} distance",
                  np.ravel(x["d"]),
                  np.ravel(y["d"]), atol=1e-10)

    elif stage=="select":
        for k in ("L_cand_to_fu","H_cand_to_fu","keep_veto","tL_to_fu","tH_to_fu"):
            if k in ("L_cand_to_fu", "H_cand_to_fu"):
                pc = candidate_matrix(a[k]).copy()
                mc = candidate_matrix(b[k]).copy()
                pc[3] = np.abs(pc[3])
                mc[3] = np.abs(mc[3])
                check(k, pc, mc)
            else:
                check(k, a[k], b[k], exact=k=="keep_veto")
        sa,sb=as_list(a["sours_L"]),as_list(b["sours_L"])
        ha,hb=as_list(a["sours_H"]),as_list(b["sours_H"])
        for det,x,y in (("L",sa,sb),("H",ha,hb)):
            check(det+" source count",len(x),len(y),exact=True)
            for i,(s,t) in enumerate(zip(x,y)):
                for k in ("x0","f0","df0","kn","pepoch","fepoch","dur","tfft","ux","uk","minf","maxf","tstart"):
                    if k in ("pepoch","fepoch"):
                        check(f"{det} {i} {k} seconds",(s[k]-t[k])*86400,0.,rtol=0,atol=2e-6)
                    else:
                        check(f"{det} {i} {k}",abs(s[k]) if k=="kn" else s[k],abs(t[k]) if k=="kn" else t[k])
    elif stage=="followup":
        for k in ("allvetos","no_coins","sources_surviving","source_inds"):
            check(k,a[k],b[k],exact=True)
        check("CR thresholds",a["CR_thr_per_sour"],b["CR_thr_per_sour"],atol=1e-10)
    elif stage=="inject":
        for k in ("num_valid","num_found","valid","found","passed_fu"):
            check(k,a[k],b[k],exact=True)
        for k in ("V","Verr","V_fu","eta_fu","pdet"):
            check(k,a[k],b[k])
        # MATLAB may retain zero columns for missed trials. Compare recovered records.
        keep=np.asarray(a["recovered"],bool).ravel()
        if keep.any():
            x=np.asarray(a["best_cands"]).reshape(17,-1)[:,keep].copy()
            y=np.asarray(b["best_cands"]).reshape(17,-1)[:,keep].copy()
            x[3]=abs(x[3]); y[3]=abs(y[3])
            check("recovered candidates",x,y)
    else: raise ValueError(stage)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",choices=["coarse","coarse-products","coin","select","followup","inject"])
    p.add_argument("reference1")
    p.add_argument("reference2")
    p.add_argument("--matlab-pm")
    p.add_argument("--matlab-hm")
    p.add_argument("--master",action="append",default=[])
    p.add_argument("--science-dir",default="segments")
    a=p.parse_args()
    if a.stage=="coarse":
        if not a.master:p.error("coarse requires master FFT fixtures")
        compare_coarse(a.reference1,a.reference2,a.master,a.science_dir)
    elif a.stage=="coarse-products":
        if not a.matlab_pm or not a.matlab_hm:
            p.error("coarse-products requires Python PM/HM positional paths and --matlab-pm/--matlab-hm")
        compare_coarse_arrays(*(loadmat(f,simplify_cells=True)
                               for f in (a.reference1,a.reference2,a.matlab_pm,a.matlab_hm)))
    else: compare_files(a.stage,a.reference1,a.reference2)
    print("STRICT PRODUCTION COMPARISON: PASS")

if __name__=="__main__":
    main()
