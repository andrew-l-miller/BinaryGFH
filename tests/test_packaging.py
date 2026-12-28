import json
from pathlib import Path
from binarygfh.cnaf_jobs import accounting_lines
from binarygfh.provenance import capture,sha256_file

def test_provenance(tmp_path):
    path=tmp_path/"settings.json"
    path.write_text('{"run":"O4c"}')
    result=capture([path],repo=tmp_path)
    assert result["inputs_sha256"][str(path)]==sha256_file(path)
    assert "pbh_search_pm_gfh_v3.py" in result["binarygfh_source_sha256"]
    assert result["git_commit"] is None

def test_accounting():
    assert accounting_lines({})==""
    assert accounting_lines(dict(accounting_group="group",accounting_user="user"))=='+accounting_group = "group"\naccounting_group_user = user'
    try: accounting_lines(dict(accounting_group="group"))
    except ValueError: pass
    else: raise AssertionError("Incomplete accounting configuration accepted")
