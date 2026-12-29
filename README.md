# BinaryGFH

Production workflow for long-duration compact-binary gravitational-wave searches
using BinaryGFH-v2. This initial package migrates the five PBH production
drivers from the historical MATLAB/Python O4 analysis. It is a PBH inspiral
pipeline, not yet a waveform bank for arbitrary compact binaries.

## Architecture

- **gwosc-cw**: SFDB creation/reading and science-segment acquisition.
- **pyhough**: FFT/PSD/peakmap processing, GFH, physical signal models,
  candidate selection, coincidence and follow-up kernels.
- **binarygfh**: orchestration of coarse searches, coincidences, selection,
  follow-up, injections and volume aggregation; local/GFAL I/O and HTCondor.

The five production function names, MAT schemas, search grids and physical
conventions are carried over. Production follow-up now uses the science weights
in the Hough votes, consistently with the local background estimation.

## Install

Python 3.9 or later. A separate environment is recommended.

```sh
python -m pip install -e ".[test]"
python -m pytest -q
binarygfh --help
```

The dependency minimums are PyHough 0.2.3 (including MATLAB-compatible
candidate growth and undefined-CR masking) and GWOSC-CW 0.0.3. For science runs use the exact tested releases/commits,
not unreviewed upgrades. Install editable dependency checkouts first if needed.

## Start with synthetic data

No real SFDBs, MATLAB or science files are needed.

```sh
binarygfh coarse configs/synthetic.json --det H --no-save
binarygfh coarse configs/synthetic.json --det L --no-save
binarygfh inject configs/synthetic.json --mc 0.098 --dmax 0.01 --ninj 2 --pn-order 3.5 --q 1 --no-save
```

White-noise tests exercise pipeline execution, not calibrated overlapping-FFT
false-alarm probability or survey sensitivity.

## Real SFDB data

Copy a template under configs/O4a, configs/O4b or configs/O4c to a local
settings.json and edit the paths, science directory, output and starts before
running. Relative paths in the production CLI are relative to your cwd.
The O4a template contains the validated single GPS start; O4b/O4c use
coincident-science scheduling. They are examples, not certified run settings.

Prepare the exact H1/L1 science files using gwosc-cw or authorized local
segments. The driver consumes ScienceH_<run>.txt and ScienceL_<run>.txt
(INI FIN header and GPS intervals). It does not silently fetch/replace the
files during a search. Record their provenance and hashes.

```sh
binarygfh coarse settings.json --det H --start GPS --tobs 314
binarygfh coarse settings.json --det L --start GPS --tobs 314
binarygfh coinc settings.json
binarygfh select settings.json
# Set source_file in settings.json to the returned source summary first.
binarygfh followup settings.json
binarygfh inject settings.json --mc 0.098 --dmax 100 --ninj 50 --pn-order 3.5 --q 1
```

Replace GPS with a real integer time. Commands assume configuration 5 (71–169 Hz,
314 s, TFFT=0.5 s); the injection radius is an example, not a sensitivity
recommendation. The five standard configurations remain in the example scripts
and batch generator. See [production guide](docs/production.md) and
[example scripts](examples/README.md).

### Follow-up science weights

Real-search and injection follow-up use science-weighted Hough counts by default
(`"followup_science_weights": true` in the top-level JSON settings). Vetoed FFT
peaks have weight `1e-20`, so they no longer contribute unit votes while the
background treats them as vetoed. The geometric in-band coverage rule, grids,
thresholds and other vetoes are unchanged. The follow-up summaries/survivors and
injection campaign metadata record the mode; injection campaign IDs differ by
mode. Use a new output root when changing the mode.

For reproducibility of pre-correction MATLAB results only, set
`"followup_science_weights": false`. The legacy comparison scripts explicitly
select this mode for their existing compiled MATLAB references. A new corrected
MATLAB reference must use the same science-weighted vote rule before comparing;
run the CNAF validation script with `FU_SCIENCE_WEIGHTS=1` only against those
recompiled executables and a fresh output directory.

## CNAF / HTCondor

Original GFAL listing, stat checks, authenticated transfers, exact header
indexing, safe-resume and explicit-GPS matched MATLAB/Python pilot are retained.
Job generation does not submit anything. See [CNAF guide](condor/README.md).

## Scientific validation

Independent MATLAB comparison, PN tests and paired campaign commands remain
available. Independent MATLAB reference generation and production source stay
in the original authorized repository; only a small validation wrapper is
included here. No MATLAB/SNAG production code, compiled executables, credentials,
archived SFDBs or historical outputs are redistributed here.

For the CNAF O4a 1-second configuration, use the existing compiled MATLAB
reference and run the complete five-stage regression from this checkout:

```sh
python -m pip install pyhough==0.2.3
python -m pip install -e ".[test]"
python -m pip check
bash scripts/validate_cnaf_binarygfh_1s.sh
```

See the MATLAB verification guide below for prerequisites, overrides and
resume instructions. A passing CI run alone does not establish CNAF equivalence.
See [MATLAB verification](validation/matlab/README.md) and
[PN validation](docs/PN_VALIDATION.md).

## Reproducibility

Use observing-run configuration files rather than permanently divergent code
branches. Freeze a Git tag and dependency versions for each production campaign.
The Condor generator writes provenance.json with local settings/job table/index
hashes, installed package versions, source hashes, and commit when available.
For local runs:

```sh
binarygfh-provenance results/O4c/provenance.json --input settings.json
python -m pip freeze > results/O4c/requirements-frozen.txt
```

The manifest does not certify the actual worker dependencies or immutable
remote SFDB contents: preserve the pinned worker environment and data-product
checksums where available.

## Migration and publication

See [migration notes](docs/MIGRATION.md). Keep the historical O4ab/PN commit
in the original GitLab archive. This package uses the staged Python port;
run tests against the latest dependency checkouts and redo the matched CNAF
pilot before claiming fresh equivalence. Keep GitHub private initially, pending
review of source redistribution/licensing. No license for migrated code is
asserted here.
