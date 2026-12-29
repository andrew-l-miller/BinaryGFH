"""Regression: science-rejected SFT peaks must not inflate follow-up CR."""
import numpy as np
from pyhough import pbh_followup as fu

def test_vetoed_peaks_do_not_inflate_followup_cr():
    epoch = 60000.
    s = dict(f0=100.)
    cfg = dict(minf=97.,maxf=104.,df=1.,tfft=1.,dur=314.,
               epoch=epoch,n=11/3,patch=[0,0],frenh=10,
               sd=np.array([-3/314,1/314,7]))
    times = cfg["epoch"] + np.arange(-30, 31)/86400
    freqs = np.arange(cfg["minf"], cfg["maxf"])
    science = np.arange(len(times)) % 2 == 0
    # Two peaks in each FFT. Put the same peaks in vetoed FFTs, too.
    p = np.vstack((np.repeat(times, 2), np.tile([100.,102.],len(times)),
                   np.full(len(times)*2,5.), np.repeat(np.where(science,1.,1e-20),2),
                   np.ones(len(times)*2)))
    basic = dict(tim=times+1/86400, freqs=freqs,
                 index=np.arange(len(times)+1)*2+1, is_science=science)
    legacy = fu.followup_map(p,basic,s,cfg,science_weights=False)
    weighted = fu.followup_map(p,basic,s,cfg,science_weights=True)
    # Independent comparison: simply remove non-science peaks from the
    # peakmap, retaining all SFT timestamps and zero-length index entries.
    clean = p[:,np.repeat(science,2)]
    empty_rows = dict(basic,index=np.r_[0,np.cumsum(2*science)]+1)
    reference = fu.followup_map(clean,empty_rows,s,cfg,science_weights=False)
    np.testing.assert_allclose(weighted["HM"],reference["HM"],atol=1e-15,rtol=0)
    np.testing.assert_allclose(weighted["P0"],reference["P0"],atol=1e-15,rtol=0)
    valid = np.isfinite(reference["ST"])
    np.testing.assert_allclose(weighted["MU"][valid],reference["MU"][valid],atol=1e-14,rtol=1e-12)
    np.testing.assert_allclose(weighted["ST"][valid],reference["ST"][valid],atol=1e-12,rtol=1e-12)
    # On an occupied residual-track pixel the corrected statistic must
    # reproduce the independently filtered result, not the inflated legacy CR.
    i = np.unravel_index(np.nanargmax(reference["CR"]),reference["CR"].shape)
    assert legacy["HM"][i] > weighted["HM"][i]
    assert legacy["CR"][i] > weighted["CR"][i]
    np.testing.assert_allclose(weighted["CR"][i],reference["CR"][i],atol=1e-12,rtol=0)

    # No change at all in an all-science peakmap.
    p[3] = 1.
    basic = dict(basic,is_science=np.ones(len(times),bool))
    a = fu.followup_map(p,basic,s,cfg,science_weights=False)
    b = fu.followup_map(p,basic,s,cfg,science_weights=True)
    for key in ("HM","P0","MU","ST","CR","cand2"):
        np.testing.assert_array_equal(a[key],b[key])
