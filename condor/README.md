# CNAF job preparation

For the international IGWN pool with worker-mounted SFDBs, see the
[distributed HTCondor guide](distributed.md). The CNAF workflow below is unchanged.

The CNAF backend is optional. Use a Python environment accessible on the worker,
or pass a relocatable Linux conda-pack environment. Do not pack a macOS
environment. The wrapper transfers a snapshot of the renamed binarygfh package.

Specify the real paths and your authorized accounting policy:

```sh
BASE=/storage/gpfs_virgo/virgo4/virgo/RomePSS
H_SFDB="$BASE/H/sfdb/O4/C00/CLEAN_AR/2048"
L_SFDB="$BASE/L/sfdb/O4/C00/CLEAN_AR/2048"
SCI=/path/to/science-files
IDX=/path/to/verified-O4a-indices
JOBS="$PWD/work/O4a_pilot"
OUT="$BASE/your_writable_directory/O4a_pilot"
```

These are O4a examples, not verified O4c locations. Reuse existing matching
indices if available. The GFAL index builder still scans complete archive
files sequentially. Do not initiate an entire run's indexing for a one-window
pilot; restricted indexing or staged pilot data is future work.

```sh
GPS=$(binarygfh-pilot starts --science-dir "$SCI" --index-dir "$IDX" --run O4a --duration 314 --count 1)
binarygfh-cnaf prepare "$JOBS" --run O4a --python "$(command -v python)" \
  --output "$OUT/python" --science-dir "$SCI" --sfdb-h "$H_SFDB" --sfdb-l "$L_SFDB" \
  --storage gfal --sfdb-index-dir "$IDX" --configs 5 --pilot-starts "$GPS" \
  --accounting-group YOUR_GROUP --accounting-user YOUR_USER

binarygfh-pilot matlab "$JOBS" --output "$OUT/matlab" \
  --wrapper /path/to/run_pbh_search_pm_gfh_v3.sh \
  --executable /path/to/pbh_search_pm_gfh_v3
```

Replace the accounting identifiers with authorized values. GFAL depends on
the existing MAI token and helper script. The data roots remain separate.

```sh
condor_submit -dry-run "$JOBS/python.dryrun" "$JOBS/coarse.sub"
condor_submit -dry-run "$JOBS/matlab.dryrun" "$JOBS/matlab_coarse.sub"
condor_submit "$JOBS/coarse.sub"
condor_submit "$JOBS/matlab_coarse.sub"
# after all jobs finish:
binarygfh-pilot compare "$JOBS"
```

The compiled MATLAB function must accept explicit sfdbdir and scidir arguments.
Validate the pilot before submitting other stages.
See [full production guide](../docs/production.md).

For paired coarse-only PSD comparisons and adaptive volume shells, see
[paired CNAF injection campaigns](paired_injections.md).
