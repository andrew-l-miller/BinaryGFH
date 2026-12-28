"""Check progress reporting on deterministic data and edge decisions."""
from contextlib import redirect_stdout
from io import StringIO
import numpy as np
from binarygfh import SearchConfig,pbh_search_pm_gfh_v3
from binarygfh.data import SyntheticNoiseStore
from binarygfh.progress import trial_result


def test_search_progress():
    cfg=SearchConfig(71,169,.5,314,.069312939695989,.1,"O4a")
    capture=StringIO()
    with redirect_stdout(capture):
        result=pbh_search_pm_gfh_v3(cfg,1368983715.,"H",SyntheticNoiseStore())
    log=capture.getvalue()
    for message in ("PBH COARSE SEARCH","1. Peakmap construction","Equalized power (R)",
                    "Hough map (x, k)","Computing noise background",
                    "Science-vetoed spectra","Selected candidates",
                    "Window complete"):
        assert message in log, message
    assert result["cand2"].shape==(17,10)
    assert all(len(line)<=76 for line in log.splitlines())


def test_veto_progress():
    capture=StringIO()
    with redirect_stdout(capture):
        trial_result(dict(veto=True,reason="no coincidence"))
        c=np.zeros(11); c[5]=4.5
        trial_result(dict(veto=True,reason="CR threshold",Lcand=c,Hcand=c,threshold=5.))
        trial_result(dict(veto=False,reason="survives",Lcand=c,Hcand=c,threshold=4.))
    log=capture.getvalue()
    assert "VETO (no coincidence)" in log
    assert "VETO (CR threshold)" in log
    assert "4.500 (threshold 5.000)" in log
    assert "SURVIVES" in log
