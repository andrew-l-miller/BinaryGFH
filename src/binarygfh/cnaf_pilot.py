"""Prepare matched MATLAB coarse jobs and compare independently saved MAT products."""
import argparse
import json
from pathlib import Path

import numpy as np

from .cnaf_jobs import absolute, _site, _read, _write, accounting_lines
from .data import science_segments
from pyhough.FFTing import usable_interval
from .injection_times import intersect_intervals
from .pbh_search_pm_gfh_v3 import SearchConfig, coarse_output_paths
from .compare_production import compare_coarse_arrays, check
from .storage import make_storage, use_storage, list_files, loadmat, backend


def choose_starts(science_dir, index_dir, run, duration, count):
    """Choose integer GPS windows inside both science and indexed master coverage."""
    if count < 1 or duration <= 0:
        raise ValueError("Positive count and duration required")
    spans = None
    for det in ("H", "L"):
        science = science_segments(Path(science_dir)/f"Science{det}_{run}.txt")
        with np.load(Path(index_dir)/f"SFDB_index_{det}.npz", allow_pickle=False) as idx:
            coverage = np.column_stack(usable_interval(idx["gps"], idx["tbase"]))
        available = intersect_intervals(science, coverage)
        spans = available if spans is None else intersect_intervals(spans, available)
    # Leave two seconds at each boundary for the short FFT endpoint convention.
    eligible = []
    for lo, hi in spans:
        a, b = int(np.ceil(lo+2)), int(np.floor(hi-2-duration))
        if a <= b:
            eligible.extend(range(a, b+1, int(np.ceil(duration))))
    if len(eligible) < count:
        raise ValueError(f"Only {len(eligible)} eligible windows")
    indices = np.linspace(0, len(eligible)-1, count, dtype=int) if count > 1 else [0]
    return [eligible[i] for i in indices]


def paired_rows(bundle):
    for row in _read(bundle, "coarse"):
        settings = json.loads((bundle/"configs"/f"config_{row['config']}.json").read_text())
        starts = settings["starts"]
        if not isinstance(starts, list) or int(row["nbatches"]) != len(starts):
            raise ValueError("Prepare with --pilot-starts before running a paired pilot")
        yield row, SearchConfig(**settings["config"]), int(starts[int(row["batch"])-1])


def matlab_submit(bundle, output, wrapper, executable, mcr):
    bundle, output, wrapper, executable = map(absolute, (bundle, output, wrapper, executable))
    site = _site(bundle)
    if site["storage"] != "gfal":
        raise ValueError("This MATLAB submit generator targets CNAF GFAL mode")
    for p in (wrapper, executable):
        if not p.is_file():
            raise FileNotFoundError(p)
    if executable.name != "pbh_search_pm_gfh_v3":
        raise ValueError("Expected compiled pbh_search_pm_gfh_v3 executable")
    if output == Path(site["output"]):
        raise ValueError("Use separate MATLAB and Python output roots")
    with use_storage(make_storage(site)):
        if not backend(output) or list_files(output):
            raise ValueError("Use a new MATLAB output directory below the storage root")
    # MATLAB copy_file.m appends a RomePSS-relative path; Python accepts absolute GPFS paths.
    rel = output.relative_to(site["storage_root"]).as_posix()+"/"
    rows = []
    for row, cfg, gps in paired_rows(bundle):
        det = row["det"]
        sfdb = site["sfdb_dirs"][det].rstrip("/")+"/"
        rows.append(" ".join(map(str, (cfg.minf,cfg.maxf,cfg.dur,cfg.TFFT,
                    cfg.Mcmin,cfg.Mcmax,gps,det,sfdb)))+"\n")
    table = bundle/"matlab_coarse.txt"
    submit = bundle/"matlab_coarse.sub"
    _write(table, "".join(rows))
    _write(submit, f"""universe = vanilla
executable = {wrapper}
initialdir = {bundle}
if defined obsrun
else
    obsrun = {site['run']}
endif
if defined jobfile
else
    jobfile = {table}
endif
arguments = "{mcr} $(minf) $(maxf) $(dur) $(TFFT) $(Mcmin) $(Mcmax) $(t00) $(dur) $(det) $(obsrun) {rel} cnaf gfh_nonuni 0.5 0 gfh_nonuni 0.001 1 1 1 1 $(sfdbdir) ./"
transfer_executable = True
transfer_input_files = {executable},{site['science_dir']}/ScienceL_$(obsrun).txt,{site['science_dir']}/ScienceH_$(obsrun).txt,$ENV(HOME)/maiproxy.jwt,$ENV(HOME)/gfal_with_token.sh
environment = "MAI_JOB_ID=$(Cluster).$(Process) BEARER_TOKEN_FILE=./maiproxy.jwt OMP_NUM_THREADS=1 MKL_NUM_THREADS=1"
request_cpus = 1
request_memory = {site['memory_mb']}
request_disk = {site['disk_mb']} MB
should_transfer_files = True
when_to_transfer_output = ON_EXIT
transfer_output_files = ""
log = logs/matlab_$(Cluster)-$(Process).log
error = logs/matlab_$(Cluster)-$(Process).err
output = logs/matlab_$(Cluster)-$(Process).out
{accounting_lines(site)}
queue 1 minf,maxf,dur,TFFT,Mcmin,Mcmax,t00,det,sfdbdir from $(jobfile)
""")
    _write(bundle/"matlab_output.txt", str(output)+"\n")
    print(f"Matched MATLAB jobs: {len(rows)} -> {submit}")


def compare(bundle):
    bundle = absolute(bundle)
    site = _site(bundle)
    matlab_output = (bundle/"matlab_output.txt").read_text().strip()
    n = 0
    with use_storage(make_storage(site)):
        for row,cfg,gps in paired_rows(bundle):
            print(f"\n{row['det']}1 | GPS {gps} | config {row['config']}", flush=True)
            py,mat = (coarse_output_paths(cfg,gps,row["det"],root,True)
                      for root in (site["output"],matlab_output))
            p,h,c,m,q,d = (loadmat(path,simplify_cells=True)
                           for path in (py["pm"],py["hm"],py["cand"],mat["pm"],mat["hm"],mat["cand"]))
            compare_coarse_arrays(p,h,m,q)
            for label, cand, hm in (("Python",c,h),("MATLAB",d,q)):
                check(label+" saved cand/HM", cand["cand2"], hm["cand2"], exact=True)
            n += 1
    print(f"STRICT CNAF COARSE COMPARISON: PASS ({n} detector/windows)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action",required=True)
    s = sub.add_parser("starts")
    s.add_argument("--science-dir",required=True)
    s.add_argument("--index-dir",required=True)
    s.add_argument("--run",default="O4c")
    s.add_argument("--duration",type=float,default=314)
    s.add_argument("--count",type=int,default=1)
    m = sub.add_parser("matlab")
    m.add_argument("bundle",type=Path)
    for k in ("output","wrapper","executable"):
        m.add_argument("--"+k,required=True)
    m.add_argument("--mcr",default="/opt/exp_software/virgo/matlab_compiler_runtime/R2022b")
    c = sub.add_parser("compare"); c.add_argument("bundle",type=Path)
    a = parser.parse_args()
    if a.action=="starts":
        print(*choose_starts(a.science_dir,a.index_dir,a.run,a.duration,a.count))
    elif a.action=="matlab":
        matlab_submit(a.bundle,a.output,a.wrapper,a.executable,a.mcr)
    else:
        compare(a.bundle)


if __name__=="__main__":
    main()
