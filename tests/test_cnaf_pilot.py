"""Matched pilot scheduling and submit table tests (no scheduler required)."""
import json
from pathlib import Path
from unittest.mock import patch
import numpy as np
from binarygfh import cnaf_jobs as jobs
from binarygfh.cnaf_pilot import choose_starts, paired_rows, matlab_submit
from test_cnaf_jobs import make


def test_pilot_starts(tmp_path):
    for d in ("H", "L"):
        (tmp_path/f"Science{d}_O4c.txt").write_text("INI FIN\n100 2000\n")
        np.savez(tmp_path/f"SFDB_index_{d}.npz", gps=[100,1100], tbase=[2000,2000])
    assert choose_starts(tmp_path,tmp_path,"O4c",314,2)==[602,1544]


def test_matched_condor_tables(tmp_path):
    b=make(tmp_path,["--configs","5","--pilot-starts","1422120000","1422121000"])
    rows=list(paired_rows(b))
    assert len(rows)==4
    assert [t for _,_,t in rows]==[1422120000,1422121000]*2
    assert "--many" not in jobs._command(b,"coarse",rows[0][0])
    s=json.loads((b/"configs/config_5.json").read_text())
    assert s["save_pm_hm_flag"] and s["starts"]==[1422120000,1422121000]
    site=json.loads((b/"site.json").read_text())
    site.update(storage="gfal",storage_root=str(tmp_path))
    (b/"site.json").write_text(json.dumps(site))
    wrapper=tmp_path/"run_pbh_search_pm_gfh_v3.sh"; wrapper.touch()
    exe=tmp_path/"pbh_search_pm_gfh_v3"; exe.touch()
    with patch("binarygfh.cnaf_pilot.backend",return_value=True), \
         patch("binarygfh.cnaf_pilot.list_files",return_value=[]):
        matlab_submit(b,tmp_path/"matlab",wrapper,exe,"/mcr")
    lines=(b/"matlab_coarse.txt").read_text().splitlines()
    assert [int(line.split()[6]) for line in lines]==[t for _,_,t in rows]
    sub=(b/"matlab_coarse.sub").read_text()
    assert "matlab/ cnaf gfh_nonuni 0.5 0 gfh_nonuni 0.001 1 1 1 1 $(sfdbdir) ./" in sub
    assert 'transfer_output_files = ""' in sub
