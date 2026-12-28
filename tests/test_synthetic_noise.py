"""Independent white short FFTs, scaling, and actual production search."""
from pathlib import Path
import sys
import numpy as np

from binarygfh.data import SyntheticNoiseStore, build_peakmap
from binarygfh import pbh_search_pm_gfh_v3
from pyhough.pbh_injections import MatlabPBHInjection

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"examples"))
from _pbh_example_common import settings_for, make_store
from ex_pbh_inject_v3_V_calc_fu import make_example_catalogue

GPS=1368983715.
BAND=(71,169)


def test_noise_repeatability_and_normalization():
    store=SyntheticNoiseStore(seed=11)
    f,z,a,norm=store.short_sft("H",GPS,.5,BAND)
    np.testing.assert_array_equal(z,store.short_sft("H",GPS,.5,BAND)[1])
    assert not np.array_equal(z,store.short_sft("L",GPS,.5,BAND)[1])
    assert not np.array_equal(z,SyntheticNoiseStore(12).short_sft("H",GPS,.5,BAND)[1])
    f2,z2,*_=store.short_sft("H",GPS,.5,(81,149))
    np.testing.assert_array_equal(z[np.searchsorted(f,f2)],z2)
    rows,_=store.peakmap_rows("H",GPS,100,.5,BAND,None,None)
    _,asd,power=map(np.asarray,zip(*rows))
    # The finite-band sample median induces a small bias in equalized power.
    assert abs(np.mean(asd)/(np.sqrt(2)*store.ampnoise*1e20)-1)<.05
    assert abs(np.mean(power)-1)<.1


def test_synthetic_production_and_injection():
    s,c,out=settings_for(config_ind=5,icwhite=1)
    assert out.name=="white_noise_seed_0"
    store=make_store(s,c.run)
    r=pbh_search_pm_gfh_v3(c,GPS,"H",store)
    b=r["basic_info"]
    assert b["ntim"]==1258 and np.all(b["is_science"])
    assert r["cand2"].shape==(17,10) and r["icwhite"]==1
    assert r["perc_veto_spec"]==0
    truth=make_example_catalogue(c,.098,.01,[GPS])["source_all"][0]
    # First FFT: verify actual PBH injection adds directly to the raw FFT,
    # with the noise-only ASD retained and no extra sqrt(2) factor.
    f,z,asd,norm=store.short_sft("H",GPS,.5,BAND)
    sim=MatlabPBHInjection(truth,GPS,f,BAND,1/store.sample_rate,"H").samples(GPS)["sim"]
    rows,_=store.peakmap_rows("H",GPS,0,.5,BAND,truth,None)
    np.testing.assert_array_equal(rows[0][1],asd)
    np.testing.assert_allclose(rows[0][2],2*abs(z+sim)**2*norm**2/asd**2)


def test_synthetic_full_injection(tmp_path):
    from ex_pbh_inject_v3_V_calc_fu import ex_pbh_inject_v3_V_calc_fu
    # Strong, deterministic signal to exercise both detector maps and the
    # real heterodyne follow-up rather than estimate sensitivity.
    r=ex_pbh_inject_v3_V_calc_fu(5,.0001,1,3.5,1,icwhite=1,
                                output=tmp_path,uncert_flag=False)
    assert r["num_valid"]==r["num_found"]==1
    assert np.asarray(r["passed_fu"]).all()
