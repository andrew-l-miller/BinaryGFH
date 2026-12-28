# BinaryGFH production drivers

Five Python entry points mirror the responsibilities of the five MATLAB
drivers. They import the existing PyHough kernels, not copies of the algorithms.
All five are callable and have a CLI. Use separate output directories.
This is a scientific compatibility pilot; do not label the full workflow
validated until all actual MATLAB driver comparisons pass.

## Requirements

Install the package and the validated PyHough/GWOSC-CW dependencies:

    python -m pip install -e ".[test]"
    python -m pytest -q tests/test_production_drivers.py

Use pinned editable dependency checkouts if newer fixes have not yet
been published. No repository-specific PYTHONPATH is needed.

## First comparison (recommended)

Use your two original master reference files and latest corrected MATLAB PM
and HM files. This runs the actual coarse production driver independently
on master FFTs and reads the MATLAB files only for comparison. Science flags
are independently calculated from ScienceH_O4a.txt.

```bash
D="$HOME/Desktop/O4/o4-pbh-cw"
python -m binarygfh.compare_production coarse \
  "$D/H_pm_0071_0169_5.000000e-01_6.931294e-02_1.000000e-01_000314_1368983715_.mat" \
  "$D/H_hm_0071_0169_5.000000e-01_6.931294e-02_1.000000e-01_000314_1368983715_.mat" \
  --master "$D/SFDB_reference.mat" \
  --master "$D/SFDB_reference_2.mat" \
  --science-dir "$D/segments"
```

For injected PM/HM use corresponding injected filenames; the source struct
in the PM is the physical input, not a reconstructed waveform. No intermediate
MATLAB FFT/peak arrays are used for computing the Python result. The reference
must cover all requested SFTs; missing master data fails the shape comparisons.

## Run from SFDB09 files

Copy configs/O4a/coarse.json to a working settings.json and update paths. The SFDB
reader indexes headers once per process. One fixed time window is selected
by default; adjust starts or --start. Use --start many, --tobs, --batch and
--nbatches for automatic coincident-science scheduling (see examples/README.md).
The CLI does not download data. Coarse science coverage defaults to 100%;
set config.science_fraction or --science-fraction to change it.

```bash
python -m binarygfh coarse settings.json --det H
python -m binarygfh coarse settings.json --det L
python -m binarygfh coinc settings.json
python -m binarygfh select settings.json
```

The source filename printed by select goes in settings.json as "source_file".
Then:

```bash
python -m binarygfh followup settings.json --batch 1
```

Optional line veto: supply "line_bands": {"H": [[f_low,f_high], ...],
"L": [...]} to use the existing PyHough line-veto approximation. Default
matches veto_flag=0. Exact production line-list and boundary validation is
outstanding; do not assume an O4a line list is valid for O4c.

Use the actual injected/coincidence/summary files from MATLAB for additional
comparisons, in this order:

```bash
python -m binarygfh.compare_production coin PYTHON_COIN.mat MATLAB_COIN_v7.mat
python -m binarygfh.compare_production select PYTHON_SOURCES.mat MATLAB_SOURCES.mat
python -m binarygfh.compare_production followup PYTHON_FU_SUMMARY.mat MATLAB_FU_SUMMARY.mat
```

The MATLAB coincidence driver writes -v7.3. For the comparison, resave the
configuration COIN with only the necessary fields in MATLAB:

```matlab
S = load('original_COIN.mat', 'coins','coin_t0s','num_coin_files', ...
    'num_coincidence_times','num_no_coin','minf','maxf','TFFT','dur', ...
    'Mcmin','Mcmax','run');
save('MATLAB_COIN_v7.mat','-struct','S','-v7');
```

Very large COIN files need split exports or a v7.3 reader (not implemented
here). Start with the single-window pilot. Python outputs are simple MAT-v7
structs/matrices, not SNAG gd2 objects. Python source structs are for Python
follow-up; not guaranteed drop-in MATLAB source structs.

## Injection-volume pilot

For exactly paired physical injections use the actual MATLAB v3 V_calc_fu
batch output as catalogue (source_all, t00_all, d_all). No generated waveform
is borrowed. Run with the same distance range in kpc and the same nominal
configuration, fixed zero time lag and Newtonian source models.

The catalogue can be extracted from an existing result:

```matlab
S = load('MATLAB_injection_batch.mat','source_all','t00_all','d_all');
save('paired_catalogue.mat','-struct','S','-v7');
```

Set "catalogue", "dmin", "dmax" in settings.json. For the first small batch
use the same physical injected sources and amplitude, not MATLAB's RNG seed in
Python. Each sample's max frequency is calculated as in cbc_injection_fmax.

```bash
python -m binarygfh inject settings.json
python -m binarygfh.compare_production inject \
    python_pbh_O4a/inj/batch_0001.mat MATLAB_injection_batch.mat
```

The comparator checks individual injection decisions, candidate records for
recovered samples, counts, efficiency, and volume. If MATLAB output is too
large or -v7.3, export only valid, found, passed_fu, best_cands, num_valid,
num_found, V, Verr, V_fu, eta_fu, pdet as -v7.

## Scope and validation status

- Newtonian n=11/3, nonuniform GFH, method A (AR), real noise, zero-lag
  physical injections within band; no PN, gated, white-noise, or pm_offset
  injection modes in this port. The injector raises on unsupported band exit.
- Driver settings use explicit data directories, times and an injection
  catalogue, rather than MATLAB's location-dependent defaults and RNG.
  The catalogue must be provided; Python campaign sampling and HTCondor
  submission generation are not yet implemented.
- First/last SFT logic is independently reconstructed. Gaps and zero-master
  handling need parity tests with actual SFDB09 files (especially near file
  transitions). The current port does not reproduce MATLAB's initial zero
  master-induced shift of the requested time. Master lengths must exceed
  the requested short FFT. A failed I/O read is an error, not a veto.
- Coincidence and source selection preserve per-configuration band metadata.
  The MATLAB selection function uses the last loaded configuration's band
  for all source structs; compare per configuration to avoid that legacy bug.
- Production follow-up evaluates all real-search trials as MATLAB does.
  Injection follow-up stops on the first passing diagonal trial, then uses
  the cached cross-grid pairs only if needed.
- Local smoke tests use controlled candidate/driver fixtures, not new MATLAB
  campaign data. One supplied real H1 master was independently reconstructed
  and matched 1176 SFTs, 11195 peaks and their science flags/ASD. Saved full
  MATLAB peakmap gave exact Hough counts (686/686) and matching PSD summary.
  The available uploaded HM predates the actual-frequency background fix,
  so its CR differs; compare to the user's corrected local reference.
- All five production drivers require actual MATLAB file-level validation
  before an O4c scientific result is considered equivalent. In particular,
  the full injection catalogue comparison is not yet run.

### Production injection campaigns

Generate one uniform-in-volume catalogue per batch, automatically selecting GPS
times using the injection science-time policy. Set the injected **fixed chirp
mass** explicitly (separate campaigns for each mass), and keep the same Ninj and
all physics settings across batches. Distances passed to the driver are in kpc.

```bash
CFG=configs/O4a/coarse.json
python -m binarygfh inject "$CFG" --mc .098 --ninj 100 --batch 1 --pn-order 3.5 --q 1
python -m binarygfh inject "$CFG" --mc .098 --ninj 100 --batch 2 --pn-order 3.5 --q 1
python -m binarygfh.analyze_pbh_injection_V_fu python_pbh_O4a/inj --expected-batches 2
```

If omitted, `dmax` is taken from MATLAB's `get_pbh_V_mc_dmax.m` for the
five 71--169 Hz configurations (converted from Mpc to kpc). This is not a new
sensitivity calibration for O4c or other bands; override with `--dmax` as
necessary. `--dmin` defaults to zero; `--ninj` defaults to 100 in production.
Settings may also contain `mc`, `Ninj`, `dmin`, `dmax`, `PN_order`, `q`,
`coin_dist`, `CR_thr`, and `uncert_flag`. `--catalogue` loads a saved catalogue
for exact paired injections, optionally using a path template such as
`catalogue_{batch:04d}.mat`. Explicit catalogue files must contain the original
sampling shell or it must be supplied. Use the same Ninj, batch number, and GPS
sampling settings for paired generated PN0/PN3.5 draws. Source distributions retain
the historical MATLAB example (uniform declination, not isotropic sky).

Batch files are saved under `inj/config_FU_.../Vmc_FU_config_..._batch_....mat`.
The campaign identity includes the search configuration, mass, PN order, mass
ratio, sampling shell, batch size, recovery criteria, noise parameters and
sampling domain. Files never overwrite existing results. All-aborted batches
are saved with NaN efficiency and volume; their injections are not counted as
valid. A missing batch is reported separately.

The Python analyzer pools counts, not per-batch efficiency estimates, calculates
binomial volume errors and the exact 95% conditional follow-up retention
interval, and checks metadata, masks, saved counts, duplicate batch IDs and
repeated complete catalogues. It cannot certify statistical independence of
partially overlapping catalogues or reused real-noise windows. It does not
combine different configurations or distance shells into a single volume.
Use separate campaigns for changes in data products or waveform implementation.

The summary is saved as a MATLAB-readable struct array (use
`struct2table(S.summary)` in MATLAB), with aligned cell arrays, distances in
Mpc and volumes in Mpc³. The existing MATLAB `analyze_pbh_injection_V_fu.m`
can read the new homogeneous Python batch files directly and compute the
same summary statistics; the Python aggregator requires the new metadata
and does not read historical MATLAB v7.3 files. Older Python batch files
lack provenance and should not be silently mixed into this campaign.
Use `--no-save` to inspect the pooled result without writing a summary, or
`--output` to choose a new summary filename. Existing summaries are protected.

### CNAF batch submission

The equivalent of the MATLAB `make_sub_txt_files` generators is
`python -m binarygfh.cnaf_jobs prepare`. It creates a job bundle on shared
storage, including plain-text input tables, five configuration JSON files,
HTCondor submit files, a log directory and per-job completion markers.
It does not submit anything. Generate on CNAF from the repository with the
actual Python environment, SFDB paths and science-segment directory.
The submit templates follow the working CNAF/Virgo MATLAB submission
conventions: file transfer, token helper, MAI_JOB_ID, BEARER_TOKEN_FILE,
accounting group/user, one CPU and 10000 MB memory. The generator copies a
snapshot of the Python pipeline to the bundle's payload directory and creates
an executable shell wrapper. Each job receives its relevant JSON config,
original parameter table, both science segment files and the token/helper
from the submit user's home. The credential itself is never written into the
job table or returned as an output.

```bash
PY=$(command -v python)
BASE=/storage/gpfs_virgo/virgo4/virgo/RomePSS
# Set these to the actual O4c data products on CNAF:
H_SFDB=/path/to/H1/O4c/SFDBs
L_SFDB=/path/to/L1/O4c/SFDBs
SCI=/path/to/segments
JOBS="$PWD/sub_txt_files/python_O4c_pilot"
OUT="$BASE/andrew/PBH/O4c/python_pilot"
IDX="$PWD/sfdb_indices/O4c"

# Build the exact header indices once, on a host with mounted SFDB access.
python -m binarygfh.sfdb_index "$H_SFDB" "$IDX/SFDB_index_H.npz"
python -m binarygfh.sfdb_index "$L_SFDB" "$IDX/SFDB_index_L.npz"

python -m binarygfh.cnaf_jobs prepare "$JOBS" \
    --run O4c --python "$PY" --output "$OUT" \
    --science-dir "$SCI" --sfdb-h "$H_SFDB" --sfdb-l "$L_SFDB" \
    --storage gfal --sfdb-index-dir "$IDX" \
    --accounting-group YOUR_GROUP --accounting-user YOUR_USER \
    --configs 5 --coarse-batches 1000 --coarse-limit 1 \
    --injection-batches 2 --ninj 2 --dmax 0.01 --pn 3.5 --q 1
```

The pilot creates two coarse jobs (H/L, matching first batch), one zero-lag
coincidence job, one selection job and two strong-injection test jobs.
Use **a separate output root** for the full search later: the selection
scans the output root's coincidence files. The generator refuses a
nonempty output root unless explicitly overridden with
`--allow-existing-output`. Do not edit bundle settings after jobs start;
generate a fresh bundle for changed scientific settings.

Input paths are checked for existence, but the generator neither creates SFDBs
nor generates science segments. For O4c provide `ScienceH_O4c.txt` and
`ScienceL_O4c.txt` in the specified science directory. The data directories
must contain SFDB09 files readable by the installed gwosc/SFDB reader.

Inspect the input tables and configuration JSON. Each row of a `.txt` table is
one job, with columns

```
job_id config det batch nbatches lag mc dmax ninj pn q
```

A dash denotes an unused field. The config column refers to
`configs/config_<index>.json`, containing all search parameters and paths in
full precision. Distances in the input tables are kpc. The accompanying
`.sub` files use `should_transfer_files = True`, `transfer_executable = True`
and `when_to_transfer_output = ON_EXIT`. Only `job_status.json` is returned,
remapped to the bundle's status directory. Scientific outputs are written
via GFAL to the configured CNAF output directory (or directly in explicit
filesystem mode). Set both --accounting-group and --accounting-user where
required by the scheduler; no personal account is hardcoded.
`--memory-mb` sets memory (default 10000 MB).

**Worker data access (default GFAL):** logical SFDB and output paths
must be under `/storage/gpfs_virgo/virgo4/virgo/RomePSS`. The storage backend
maps that prefix to
`https://xfer-archive.cr.cnaf.infn.it:8443/virgo4/virgo/RomePSS`,
using the transferred `gfal_with_token.sh` and existing bearer token.
Change the mapping with `--storage-root` and `--storage-url` if needed.
No mount of the data directory or submit bundle is required on the worker.

The Python equivalents of MATLAB's `check_if_file_exists.m` and
`copy_file.m` are in `binarygfh/storage.py`. They use gfal-stat,
gfal-ls and gfal-copy, with bounded transfer retries, explicit checks for
nonempty files and byte-size verification. Only a genuine missing-file error
is treated as absence; permission and network failures fail the job.
Unlike the MATLAB force-copy option, Python never overwrites an existing
remote output. An incomplete/empty conflicting remote file must be inspected
and archived or removed by the operator. A failed transfer that left a
destination intentionally stops instead of replacing it. A completed
injection batch is skipped after verifying its metadata, actual catalogue
fingerprint and recovery masks; the coarse-search resume checks remain
unchanged apart from remote file access. Coincidence/follow-up outputs
retain their no-overwrite checks, so inspect any partial results before retry.

For scalable SFDB access, `sfdb_index` scans the actual master headers once,
recording GPS, TFFT, byte offset, source filename and file size. Build H/L
indices on a data-access node with the two commands above. If even the
submit/data-access node has no GPFS mount, add `--storage gfal` to each
index command: that performs a one-time sequential download/scan of the
archive files and can be expensive. A worker receives the compact indices,
lists the SFDB inventory, and downloads only the complete master SFDB files
needed by its windows. Selected master sizes and header values are checked.
Rebuild indices after any SFDB inventory or data-product changes; this is
not a byte-for-byte checksum of unchanged-size archival inputs. The cache
is bounded to two files by default; set `--cache-files` and
`--disk-mb` as needed (default request_disk 20000 MB). Coincidence jobs
stage the candidate files for their configuration locally before using
the existing PyHough coincidence code, so they may require more disk.
The aggregate GFAL transfers can be expensive for a full run; measure
pilot I/O before scaling.

For a machine with shared mounted data, use `--storage filesystem` instead
(no remote index required). Laptop and ordinary Python settings continue
to use the filesystem by default. The CNAF submit host needs GFAL and a valid
token to list the remote destination and to read the source summary at
follow-up-table generation. Workers need the site GFAL commands and
valid transferred token. No credentials are bundled into the Python package.

The configured Python executable must be available on the worker and have
NumPy/SciPy, PyHough, and the GWOSC SFDB reader installed. If that interpreter
is not shared, optionally pass `--python-env /path/to/pbh-linux.tar.gz`,
a relocatable Linux conda-pack archive with these dependencies already
installed. Each job will unpack it locally and run conda-unpack; this adds
transfer and disk overhead. Do not pack a macOS environment for Linux workers.
Without this option the interpreter path is used directly.

The jobfile macro is overridable, e.g.:
```bash
head -n 1 "$JOBS/inject.txt" > "$JOBS/inject_pilot.txt"
condor_submit "$JOBS/inject.sub" jobfile="$JOBS/inject_pilot.txt"
```
The override must be a subset of the original rows, not changed physical
parameters. The `obsrun` macro defaults to the prepared run; to use another
run generate another bundle. The original table is also transferred, and
the worker validates the chosen row.

```bash
# Check that HTCondor can parse the submission; does not launch jobs:
condor_submit -dry-run "$JOBS/coarse.dryrun" "$JOBS/coarse.sub"
# Submit only when ready:
condor_submit "$JOBS/coarse.sub"
python -m binarygfh.cnaf_jobs status "$JOBS"
# Once all coarse jobs finish and their markers have returned:
python -m binarygfh.cnaf_jobs release "$JOBS" coinc
condor_submit "$JOBS/coinc.sub"
# Once all coincidences finish:
python -m binarygfh.cnaf_jobs release "$JOBS" select
condor_submit "$JOBS/select.sub"
# Once selection finishes, generate actual follow-up batches:
python -m binarygfh.cnaf_jobs followup "$JOBS"
# If followup.txt contains jobs:
condor_submit "$JOBS/followup.sub"
# Injections are independent of coarse-search jobs:
condor_submit "$JOBS/inject.sub"
```

Jobs run the existing production CLI. In transfer mode the `release` command
checks completion markers on the submit host and writes the input needed for
the downstream stage. Follow-up table generation releases that stage
automatically. The submit host tracks process completion via the returned
status files. If all coincidence jobs finish
without coincidences, the selection stage writes an empty source list.
Selection explicitly uses lag zero; requested time slides use the same
coin directory but are not included in that selection.

For a full run omit the pilot config and coarse-limit options. Defaults:
100 coarse batches/config/detector, 251 injection batches, 50 injections/batch,
the five selected chirp masses from the existing MATLAB FU tables, and
paired bounded 0PN/3.5PN at q=1. `--all-masses` uses the 18-point mass grid
from the MATLAB volume job generator. `--historical-radii` reproduces the
checked-in O4a/b FU table distances (1100, 1600, 2100, 2800, 2400 kpc); otherwise
the newer calibrated defaults from get_pbh_V_mc_dmax are used.
Set `--dmax` to override them for a pilot or recalibration. `--pn 0 3.5
--q 1 --m1 2.5` adds the fixed-primary-mass asymmetric ratio for each chirp
mass, as in the existing PN campaign. Generated 0PN uses the bounded
waveform path intentionally, for paired PN comparison (not the legacy
unbounded 22-column injection mode).

Status tracks successful process exits, not an independent scientific audit of
every data product. `status --retry` writes separate pending/failed tables and
submit files once; review them before submission, and do not resubmit jobs
still queued or running. In transferred jobs, status markers only arrive
when the job exits: use condor_q to distinguish running/idle jobs from genuinely
missing jobs. Do not submit the same row twice concurrently. Local
`cnaf_jobs run` retains its shared lock, but distributed transferred workers
do not share that lock. After an uncatchable termination, check Condor and logs
before rerunning or removing stale local markers. Coarse jobs resume completed windows. Other
stages keep the existing no-overwrite behavior: inspect/archive incomplete
products before retrying a failed follow-up/coincidence/injection job; do not
blindly delete scientific outputs. A completed job with unusable data is
reported in its output log and not treated as a scheduler failure.

After injection jobs complete:

```bash
python -m binarygfh.analyze_pbh_injection_V_fu "$OUT/inj" \
    --expected-batches 251 --no-save --storage gfal
```

Set expected-batches to the actual campaign count. For a pilot this is 2.


#### Packaging the Python application for worker nodes

Python is not deployed using a MATLAB Compiler Runtime. The generator
transfers the pipeline source plus a small shell executable. Either use a
worker-visible Linux Python installation containing the dependencies, or
build a relocatable Linux environment on the submit host:

```bash
conda create -n pbh-cnaf python=3.11 pip conda-pack
conda activate pbh-cnaf
# Use the validated, checked-out revisions, with regular (not editable) installs:
python -m pip install /path/to/gwosc /path/to/pyhough
python -c 'import binarygfh, pyhough, gwosc_cw.sfdb, scipy, numba'
conda pack -n pbh-cnaf -o pbh-linux.tar.gz
```

Use `--python-env "$PWD/pbh-linux.tar.gz"` at bundle generation.
The wrapper extracts the archive and invokes conda-unpack before launching
the production CLI. This is an environment archive, not a compiled
executable. Use Linux architecture/ABI compatible with the workers.
GFAL remains the site's system tool, invoked with the token wrapper;
its system libraries are not supplied by this archive. Numba may JIT-compile
numerical kernels on the worker at runtime. Rebuild the archive when
PyHough, gwosc or dependencies change; regenerate the job bundle when
the production pipeline source changes.
