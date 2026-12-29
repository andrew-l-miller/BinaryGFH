"""Exercise the actual coarse driver with a controlled analytic background."""
import importlib
import unittest
from unittest.mock import patch
import numpy as np

driver = importlib.import_module("binarygfh.pbh_search_pm_gfh_v3")


class TestInvalidCRProduction(unittest.TestCase):
    def test_saved_cr_and_candidates(self):
        c = driver.SearchConfig(71, 171, 1., 577., .03, .07, "O4a")
        edges = np.sort(np.arange(71., 172.) ** (1 - 11/3))
        k = np.array([1e-9, 2e-9, 3e-9])
        info = dict(n=11/3, minf=c.minf, maxf=c.maxf, gridk=k, dur=c.dur,
                    epoch=60000., df=1., gridx=edges[:-1], dx=np.diff(edges), frenh=1)
        basic = dict(index=np.array([1, 1]), freqs=np.arange(71., 171.),
                     allsps=np.ones((1, 100)), is_science=np.ones(1, bool))
        counts = np.full((100, 3), 3.)
        mu = np.full_like(counts, 2.)
        st = np.ones_like(counts)
        counts[1, 0] = 12.
        counts[1, 1] = 1000.
        st[1, 1] = 0.
        counts[8, 2] = 10.
        st[10:40, :] = 0.
        st[50, 0] = np.inf
        with patch.object(driver, "k_grid", return_value=k), \
             patch.object(driver.pm, "calc_p0_empirical", return_value=np.ones(1)*.1), \
             patch.object(driver.gfh, "LongT_GENERALIZED_fasthough_nonuni",
                          return_value=(counts.T, info)), \
             patch.object(driver.gfh, "vary_p0_hfdf_compute_mu_sigma_nonuni_grids",
                          return_value=(mu, st)):
            out = driver.search_peakmap(c, 1368983715, "H", np.empty((5, 0)), basic)
        valid = np.isfinite(st) & (st > 0)
        assert np.isnan(out["CR"][~valid]).all()
        np.testing.assert_array_equal(out["CR"][valid], ((counts-mu)[valid]/st[valid]))
        np.testing.assert_array_equal(out["hfdf"]["y"], counts)
        np.testing.assert_array_equal(out["hm_job"]["MU"], mu)
        np.testing.assert_array_equal(out["hm_job"]["ST"], st)
        assert out["job_info"]["ncand"] == 2
        np.testing.assert_array_equal(out["cand2"][5, :2], [10., 8.])
        assert not np.any(out["cand2"][:, 2:])
        assert out["livetime"] == .5
