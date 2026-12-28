# Python equivalents of the current PBH production examples

These scripts mirror the historical MATLAB examples and call the migrated
production drivers in `src/binarygfh`. They do not reimplement FFT,
Hough, candidate selection, coincidence or follow-up algorithms.

Run from the repository root after installing the package as described in `../docs/production.md`.
All examples read `configs/O4a/coarse.json` by default. Use
`--settings PATH` to select another run and its SFDB/science paths.
Use `--output PATH` consistently across the stages to create a separate pilot
and avoid overwriting existing results. Candidate/peakmap/Hough outputs are
Python MAT files, not MATLAB SNAG objects. Functions return Python dictionaries
or the native driver results.

## Coarse -> coincidences -> selection -> follow-up

```bash
python examples/ex_pbh_search_pm_gfh_v3.py 5 0 --det H --output results/python_examples_O4a
python examples/ex_pbh_search_pm_gfh_v3.py 5 0 --det L --output results/python_examples_O4a
python examples/ex_pbh_search_do_coincidences_v2.py 5 --output results/python_examples_O4a
python examples/ex_pbh_search_get_sig_coin_cands_v2.py --output results/python_examples_O4a
python examples/ex_pbh_search_follow_up_v2.py --output results/python_examples_O4a
```

The first example uses the five configurations from MATLAB, 1-based indices,
and the configured GPS starts (or `--start GPS` for a single start).
The FAP comes from the settings JSON (1e-3 in the updated O4a example), with
overlap enabled. Method A is used for real noise; `icwhite=1` enables
synthetic noise (see below). Peakmaps/Hough files follow the settings flag. Selection uses zero lag by default; separate time-slide directories are not required.
Follow-up defaults to a factor of 2, nine uncertainty trials, batch 1 and one
source, as in the MATLAB example. No selected sources is a normal outcome.

## Injection examples

```bash
# config_ind=5, dmax=1 kpc, Ninj=1, PN_order=3.5, q=1
python examples/ex_pbh_inject_v3_V_calc_fu.py 5 1 1 3.5 1 --output results/python_examples_O4a
# Exactly the same physical parameters as an already saved MATLAB run
python examples/ex_pbh_inject_v3_V_calc_fu.py 5 \
  --catalogue validation/matlab/fixtures/production_equivalence/pn_q1/PN3.5/matlab/injection_reference.mat \
  --output results/python_examples_O4a
```

The second form preserves the catalogue's parameter draws, distance interval
and PN order. Supply positional PN order/q to deliberately re-evaluate it
with a different model; explicit PN0 and 3.5 both use the matched full-band
policy. The optional example sampler uses the MATLAB example's chirp masses
and legacy uniform parameter distributions (including uniform declination,
not isotropic sky), kpc volume and leading quadrupole h0. Its draws are
deterministic for an input seed/batch, but exact cross-language RNG
equivalence is not claimed. The saved output includes source_all, d_all
and t00_all and can be reused as a catalogue. For multiple injections
automatically sample coincident science intervals or override with explicit GPS starts;
the example does not sample unrestricted observing-run GPS times or fetch
SFDBs. Generated intervals must lie in both detectors' science time.

The separate older single-detector volume, fixed-amplitude injection and
plot-heavy diagnostic MATLAB examples rely on drivers outside the five
validated Python production functions. They are intentionally not given
misleading drop-in Python names here. The MATLAB reference generation
examples also remain MATLAB-side; existing Python validation commands read
their outputs for comparison.

## Synthetic white-noise examples

Use the same five drivers, without SFDB or science segment files:

```bash
python examples/ex_pbh_search_pm_gfh_v3.py 5 1 --det H
python examples/ex_pbh_search_pm_gfh_v3.py 5 1 --det L
python examples/ex_pbh_search_do_coincidences_v2.py 5 --icwhite 1
python examples/ex_pbh_search_get_sig_coin_cands_v2.py --icwhite 1
python examples/ex_pbh_search_follow_up_v2.py --icwhite 1
python examples/ex_pbh_inject_v3_V_calc_fu.py 5 0.01 2 3.5 1 --icwhite 1
```

Alternatively set top-level JSON `"icwhite": 1` (default 0); arguments
override it. Optional JSON keys are `noise_seed` (0), `noise_amp`
(7.94e-24 strain/sqrt(Hz), the MATLAB generator amplitude scale, not
the one-sided ASD), `noise_sample_rate` (4096 Hz) and `noise_normw` (1).
Expected one-sided ASD is sqrt(2)*noise_amp. The generator works in the
existing SFDB scaled-strain convention (strain times 1e20).
Results go in `<output>/white_noise_seed_<seed>/`; change the output root
when changing other noise parameters. As with real data, existing files
are never overwritten. No SFDB or science segments are accessed; all
simulated SFTs have science weight one.

Noise is reproducible per detector, GPS, TFFT, sample rate and seed; changing
the band or template does not change the underlying bins. Like the MATLAB
short-SFT white replacement, these are independent short spectra, not
overlapping FFTs of a common time series. This is suitable for algorithm
smoke tests and synthetic injection studies, not realistic overlapping-noise
false-alarm or sensitivity calibration. No exact MATLAB random-realization
equivalence is claimed. Empty selection is normal in white noise; the injection
example exercises the follow-up on sufficiently strong signals.

## Monitoring running jobs

The production drivers print MATLAB-style configuration, per-window/pair/trial
progress and job summaries. Messages are flushed as they are emitted, including
when stdout goes to an HTCondor log. For an interactive run and a saved log:

```bash
python -u examples/ex_pbh_search_pm_gfh_v3.py 5 1 --det H 2>&1 | tee coarse_H.log
```

Coarse logs include FFT coverage, equalized power, peak counts, Hough dimensions,
CR statistics, science livetime and output paths. Coincidence and selection logs
report pair counts and CR/veto progression. Follow-up and injection logs show
trial outcomes, rejection reasons, CR thresholds and recovery summaries. The
logged trial-factor threshold in candidate selection is diagnostic; the imposed
threshold remains the selection criterion. Printing does not change scientific
parameters or saved MAT fields.

Progress reports are grouped into labeled sections, with aligned quantities and
units. Each example delegates reporting to the driver instead of duplicating its
header or summary. Search-product paths are reported as the output root and
product subdirectories, rather than repeating the full configuration-dependent
MAT filename after every save. Candidate counts refer to nonzero columns; the
saved matrix can still contain MATLAB-compatible zero padding.

### Run without writing output files

All five example commands accept `--no-save` (or `save_output=False` when
calling the corresponding example function in Python):

```bash
python examples/ex_pbh_search_pm_gfh_v3.py 5 1 --det H --no-save
python examples/ex_pbh_inject_v3_V_calc_fu.py 5 0.01 2 3.5 1 --icwhite 1 --no-save
```

The calculations and progress messages are unchanged; no new output MAT files
or output directories are created and existing files are not overwritten.
Coincidences, selection and follow-up still need their existing saved inputs.
When calling the examples from Python, the existing return values are
available (file paths returned by coincidences/selection are `None`).
The follow-up return remains a batch summary, not the full survivor maps.
The `python -m binarygfh` commands also accept `--no-save`.

For coarse searches only, `--no-save-pm-hm` instead keeps saving the candidate
file while skipping the peakmap and Hough-map files. `--no-save` takes precedence.


### Automatic real-noise injection GPS times

With more than one real-data injection and no `--starts` or saved catalogue,
the example reproduces MATLAB's `t00='many'` policy: choose distinct coincident
H1/L1 science segment starts if possible, otherwise tile those intervals into
independent windows of the nominal search duration and sample without replacement.
The batch seed is `3000000 + batch_ind`; NumPy and MATLAB permutations need not
produce the same draw, so use the same saved catalogue for exact paired tests.

```bash
python examples/ex_pbh_inject_v3_V_calc_fu.py 5 0.01 2 3.5 1 --icwhite 0 --no-save
```

`--sampling-domain auto` (default) restricts laptop/macOS examples to science
intersected with indexed SFDB header coverage. CNAF/Linux defaults to the full
coincident science segments, without examining header coverage. A settings
file can use `"where_am_i": "cnaf"` or `"where_am_i": "laptop"` to state the site
explicitly, or set top-level `"injection_sampling_domain": "science"` or
`"sfdb"`. Command-line `--sampling-domain science` and `--sampling-domain sfdb`
override that policy. Header coverage is nominal and does not certify nonzero
data; the existing data validation still applies. Saved catalogues and explicit
`--starts` bypass automatic selection. Single configured GPS starts and synthetic
noise timing are unchanged.

### Injection timing and ETA

The injection driver prints the coarse-search and follow-up wall-clock times
for each injection, running mean time per injection, cumulative campaign time,
and estimated remaining time (hours:minutes:seconds). The ETA is based on
elapsed campaign time per processed injection and may fluctuate with the
number of follow-up trials.

The output MAT file (or the returned dictionary with `--no-save`) includes:

- `runtime_injection_s`, `runtime_coarse_s`, `runtime_followup_s`: one value per
  catalogue entry, in seconds; aborted entries retain their spent time, and
  unattempted follow-ups are NaN.
- `runtime_campaign_s`: entire injection driver wall time through the scientific
  summary, excluding example setup/SFDB indexing and final MAT writing.
- `runtime_mean_injection_s`, `runtime_mean_coarse_s`: averages over all
  processed entries, including aborted ones.
- `runtime_total_followup_s`, `runtime_mean_followup_s`,
  `runtime_num_followups`: sum, average and count of attempted follow-ups,
  including vetoed ones. If none were attempted, the mean is NaN.

Coarse timing includes both detectors, coincidences, and matching; follow-up
timing includes uncertainty trials and cross-grid rescue. Injection totals
measure the complete processing of an entry prior to its running report.
These diagnostics do not change the scientific results or reference comparisons.

### Automatic coarse-search scheduling and restart

The coarse example and `python -m binarygfh coarse` support the production
MATLAB modes: explicit GPS starts, one GPS start with `--tobs SECONDS`, and
`--start many` (alias `--many`) for all complete duration-long windows in
coincident H1/L1 science segments. Tobs is truncated to whole search windows.
The settings field "starts" can also be the string "many". Use `--batch`
and `--nbatches` (or "search_batches" in settings) for contiguous deterministic
partitions, identical for H1 and L1. If there are fewer starts than batches,
only the first effective batches are nonempty.

On a laptop, automatic scheduling defaults to the intersection with nominal
header coverage of both SFDB stores. On CNAF/Linux it defaults to full H/L
science segments and only indexes the searched detector's SFDBs. Override
with `--sampling-domain science` or `--sampling-domain sfdb`, or set
"search_sampling_domain" in the settings. No actual coincident strain is
guaranteed by header coverage. With real data, complete H/L science segments
are used for automatic scheduling, but the short-FFT science veto is still
applied independently. Synthetic runs require explicit GPS starts.

```bash
# One GPS start; two whole 314 s windows
python examples/ex_pbh_search_pm_gfh_v3.py 5 0 --det H --start 1368983715 --tobs 628 --no-save
# The same deterministic H/L schedule and partitions
python examples/ex_pbh_search_pm_gfh_v3.py 5 0 --det H --start many --batch 1 --nbatches 100 --no-save-pm-hm
python examples/ex_pbh_search_pm_gfh_v3.py 5 0 --det L --start many --batch 1 --nbatches 100 --no-save-pm-hm
```

The coarse science-coverage threshold now defaults to 1.0, matching the
actual MATLAB production call. Set `--science-fraction .99` or
"science_fraction": 0.99 inside the JSON "config" object for the previous
Python behavior. This does not alter the legacy MATLAB midpoint convention.
Follow-up retains its existing full-science requirement. The configured
threshold is written to new coarse products.

Saved batch searches resume by default: compatible complete windows are
skipped; if a requested product is missing, only missing files are written.
Existing products are checked for configuration, detector, GPS, FAP,
reference fraction and science threshold. Old Python files lacking the
science_fraction field are treated as 0.99. Use a separate output directory
when changing science coverage, dataset, noise or code; resume is not a
byte-level provenance check. Use `--no-resume` to fail on existing files.
`--no-save` ignores all existing outputs and never writes files. A successful
single-window example still returns its result dictionary; a multi-window
example returns a batch summary, with at most the last computed result.

Injection examples still default to one injection and a 1 kpc maximum distance
for quick tests. They dispatch the same production campaign code and save
the same configuration-specific batch format. For a production campaign use
`python -m binarygfh inject` (see `../docs/production.md`).
For example, two small synthetic batches and a pooled summary:

```bash
python examples/ex_pbh_inject_v3_V_calc_fu.py 5 .01 2 3.5 1 --icwhite 1 --batch 1 --output campaign_test
python examples/ex_pbh_inject_v3_V_calc_fu.py 5 .01 2 3.5 1 --icwhite 1 --batch 2 --output campaign_test
python -m binarygfh.analyze_pbh_injection_V_fu campaign_test/white_noise_seed_0/inj --expected-batches 2
```
