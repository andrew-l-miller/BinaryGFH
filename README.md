# BinaryGFH

**BinaryGFH** is a Python pipeline for searching for long-duration gravitational waves from inspiralling primordial-black-hole (PBH) binaries. It implements the *Binary Generalized Frequency Hough* (BinaryGFH-v2) search workflow. The current production implementation focuses on PBH inspirals rather than a general compact-binary waveform bank.

This README is a starting point for a student. It explains **what each stage does, exactly which command/function runs it, what inputs it needs, and what it writes**. For detailed options, see [the production guide](docs/production.md), [the example scripts](examples/README.md), and [the CNAF guide](condor/README.md).

## 1. The search in five steps

The search starts with detector data (or synthetic noise) and ends with a list of candidates surviving follow-up. Injection campaigns are a separate way of measuring efficiency and sensitive volume.

```text
SFDB data + H1/L1 science segments (or synthetic noise)
       |
       v
(1) COARSE: detector-by-detector peakmaps and Generalized Frequency Hough
    -> H1 candidate files and L1 candidate files             output/cand/
       |
       v
(2) COINC: identify candidates consistent between H1 and L1
    -> coincidence files                                   output/coin/
       |
       v
(3) SELECT: apply significance and candidate vetoes
    -> follow-up source summary                             output/sources/
       |
       v
(4) FOLLOWUP: revisit each source at longer FFT duration
    -> follow-up summaries and surviving candidates          output/fu/

(5) INJECT [independent sensitivity study]: inject modeled PBH signals,
    run recovery and follow-up, and pool the outcomes into a volume estimate
    -> per-batch injection products                          output/inj/
```

| Stage | CLI command | Python function that does the work | Input / output |
| --- | --- | --- | --- |
| 1. Coarse search | `binarygfh coarse` | `run_coarse_batch(...)` calls `pbh_search_pm_gfh_v3(...)` | Detector data -> per-detector candidate files in `cand/` (optional `pm/`, `hm/` products) |
| 2. H1–L1 coincidence | `binarygfh coinc` | `pbh_search_do_coincidences_v2(...)` | `cand/` -> `coin/` |
| 3. Selection | `binarygfh select` | `pbh_search_get_sig_coin_cands_v2(...)` | `coin/` -> `sources/<run>_SUMMARY_fu_cands_CRthr_<threshold>.mat` |
| 4. Follow-up | `binarygfh followup` | `pbh_search_follow_up_v2(...)` | Source summary + detector data -> `fu/` |
| 5. Efficiency | `binarygfh inject` | `run_injection_campaign(...)` calls injection/recovery drivers | Detector data + simulated signals -> `inj/` |

The orchestration functions are in [`src/binarygfh/`](src/binarygfh/). Numerical FFT/peakmap, Hough, candidate, coincidence and follow-up operations are provided principally by [PyHough](https://github.com/andrew-l-miller/pyhough); SFDB reading is provided by `gwosc-cw`. BinaryGFH coordinates those components and writes search products. Do **not** confuse a Hough candidate with a confirmed astrophysical detection.

## 2. Install and check the package

Use Python 3.9 or newer, preferably in a clean environment. From the repository root:

```bash
git clone https://github.com/andrew-l-miller/BinaryGFH.git
cd BinaryGFH
python -m pip install -e '.[test]'
binarygfh --help
```

`pyproject.toml` requires PyHough >= 0.2.3 and gwosc-cw >= 0.0.3. For a reproducible *science* run, pin the exact tested versions or commits rather than assuming every later release is compatible.

To run the test suite locally when **code changes** are made:

```bash
python -m pytest -q
```

## 3. Try the coarse search without real data

The checked-in `configs/synthetic.json` defines a synthetic-noise example: 71–169 Hz, `TFFT=0.5` seconds, `dur=314` seconds, and one GPS start. This exercises the pipeline but is **not** a calibrated search of observing data.

For a first look, run a single detector without writing files:

```bash
binarygfh coarse configs/synthetic.json --det H --no-save
```

Then run both detectors **with** saved outputs, so the next stage can read their candidates:

```bash
binarygfh coarse configs/synthetic.json --det H
binarygfh coarse configs/synthetic.json --det L
binarygfh coinc configs/synthetic.json
binarygfh select configs/synthetic.json --lag 0
binarygfh followup configs/synthetic.json
```

Run these in order from the repository root. The config's `output` is `results/synthetic`; synthetic products are placed beneath a noise-seed-specific subdirectory (for example `results/synthetic/white_noise_seed_0/`). If the coarse stage writes no usable candidates, coincidence or follow-up can legitimately have no sources to process; *no survivor is a valid scientific outcome*, not automatically a software failure. Selection requires coincidence inputs, so it may report that no `COIN` file exists in an empty realization.

`--no-save` computes results but **does not** make files for subsequent stages; don't use it for stages 1–3 if you intend to continue. Use a fresh output directory for a new independent run, because existing scientific products are protected against accidental overwrites.

### What exactly happens during the coarse search?

The entry point [`src/binarygfh/__main__.py`](src/binarygfh/__main__.py) constructs a `SearchConfig` and data store, then dispatches to `run_coarse_batch`. That scheduler selects GPS windows, separates H and L runs, and calls `pbh_search_pm_gfh_v3`. For each selected window:

1. `build_peakmap(...)` in [`data.py`](src/binarygfh/data.py) reads the relevant short FFT data and constructs a peakmap with data-quality/science information.
2. `search_peakmap(...)` in [`pbh_search_pm_gfh_v3.py`](src/binarygfh/pbh_search_pm_gfh_v3.py) builds a nonuniform chirp grid with `k_grid(...)` and `pyhough.gfh.andrew_long_transient_grid_k(...)`.
3. `pyhough.gfh.LongT_GENERALIZED_fasthough_nonuni(...)` accumulates generalized Hough number counts on the `(x,k)` grid.
4. `pyhough.gfh.vary_p0_hfdf_compute_mu_sigma_nonuni_grids(...)` computes the expected noise mean and standard deviation; `pyhough.cand_sel.critical_ratio(...)` calculates the critical ratio.
5. `pyhough.cand_sel.select_cands_transients_nonuni(...)` extracts the loudest candidates for that detector and window, which are written under `cand/`. Optional peakmaps/Hough maps can also be saved.

In this search, `k` is a chirp-evolution coordinate related to chirp mass, and `x` is the frequency-like Hough coordinate. The search uses a Newtonian inspiral track with power-law index `n = 11/3` for the coarse grid. The candidate **critical ratio (CR)** is a normalized departure of observed Hough counts from the expected noise counts. It is not itself an astrophysical significance or a detection claim.

## 4. Run on actual SFDB observing data

First copy a supplied run configuration to a **local** file and edit paths for your machine. Example for O4a:

```bash
cp configs/O4a/coarse.json settings.json
```

The important JSON fields are:

```json
{
  "config": {
    "minf": 71,
    "maxf": 169,
    "TFFT": 0.5,
    "dur": 314,
    "Mcmin": 0.069312939695989,
    "Mcmax": 0.1,
    "run": "O4a",
    "fap": 0.001
  },
  "sfdb_dirs": {"H": "data/sfdb/O4a/H", "L": "data/sfdb/O4a/L"},
  "science_dir": "data/segments",
  "output": "results/my_O4a_pilot",
  "starts": [1368983715],
  "CR_thr": 5,
  "Nsours_per_batch": 25,
  "followup_science_weights": true
}
```

These are **illustrative** configuration values from the O4a template, not a prescription for a new science run. Replace the SFDB directories with actual accessible data and supply `ScienceH_O4a.txt` and `ScienceL_O4a.txt` in `science_dir`. The pipeline does **not** silently download the SFDBs or the science intervals. Paths in CLI settings are resolved relative to your current working directory.

### Step 1: Search H1 and L1 separately

```bash
binarygfh coarse settings.json --det H --start 1368983715 --tobs 314
binarygfh coarse settings.json --det L --start 1368983715 --tobs 314
```

`--det H` means H1; `--det L` means L1. `--start` is a GPS time and `--tobs` is the total searched span (one full 314-second window here). Both detectors must use compatible settings, epochs and search grids. The `cand/` directory holds the candidate files for both detectors; later stages read the files rather than rerunning the coarse search.

To schedule *many* science windows rather than manually enumerate GPS starts, use `--start many` with the **same** batch index and total number of batches for both detectors:

```bash
binarygfh coarse settings.json --det H --start many --batch 1 --nbatches 100 --no-save-pm-hm
binarygfh coarse settings.json --det L --start many --batch 1 --nbatches 100 --no-save-pm-hm
```

These commands show only **batch 1** of 100, not a complete observing-run search. `--no-save-pm-hm` saves candidate files while omitting large optional peakmap/Hough-map products. It is different from `--no-save`. The automatic schedule is formed from coincident detector science segments, optionally intersected with nominal SFDB header coverage. See [scheduling and restart notes](examples/README.md#automatic-coarse-search-scheduling-and-restart).

### Step 2: Find H1–L1 coincidences

```bash
binarygfh coinc settings.json
```

This calls `pbh_search_do_coincidences_v2(config, cand_root, outdir, lag=0, distance=3)` to match detector candidate files and retain pairs consistent in search-parameter space. By default `lag=0` is the foreground search and `distance=3` is a coincidence radius **in bins**. The resulting `COIN_*.mat` products live in `output/coin/`. You can use nonzero time lags for background studies, but don't mix time slides into a foreground candidate list.

### Step 3: Select sources to follow up

```bash
binarygfh select settings.json --lag 0
```

This calls `pbh_search_get_sig_coin_cands_v2(...)`, reads the `COIN_*.mat` files, imposes a critical-ratio criterion (default `CR_thr=5` in settings) and applies the configured candidate/line vetoes. The selection stage saves a single summary, such as:

```text
results/my_O4a_pilot/sources/O4a_SUMMARY_fu_cands_CRthr_5.mat
```

**Important:** the trial-factor CR printed during selection is diagnostic; the *imposed* `CR_thr` is the actual selection cut. For the foreground search, **explicitly pass `--lag 0`**, particularly when time-slide coincidence files exist; otherwise the CLI can read all `COIN_*.mat` files in the directory.

### Step 4: Follow up surviving sources

Put the **actual path** printed by selection into your working `settings.json`:

```json
"source_file": "results/my_O4a_pilot/sources/O4a_SUMMARY_fu_cands_CRthr_5.mat"
```

Then run:

```bash
binarygfh followup settings.json --batch 1
```

This calls `pbh_search_follow_up_v2(...)`. It takes selected H1/L1 source pairs, prepares heterodyned data, increases the FFT duration by the default `tfft_up_factor=2`, evaluates the uncertainty-grid trials (nine when enabled), and applies the follow-up consistency/veto tests. It writes a summary and, when any trials survive, files in `output/fu/`. Follow-up **does not** rerun the full coarse search over all parameter space; it concentrates on selected source neighborhoods.

By default each follow-up batch contains up to `Nsours_per_batch=25` sources. Run additional batch indices as required. Follow-up Hough votes use science weights by default (`"followup_science_weights": true`), so vetoed FFTs do not contribute ordinary votes. Set that flag to `false` only for deliberate comparisons with legacy unweighted results; keep different conventions in separate output roots.

### Step 5: Measure efficiency with injections (separate campaign)

An injection is a simulated PBH inspiral inserted into the data; recovered/accepted injections are used to estimate efficiency and sensitive volume. Unlike the four stages above, this is **not** a mandatory next step to process the candidate list.

```bash
# Small demonstration, NOT calibrated sensitivity limits:
binarygfh inject configs/synthetic.json --mc 0.098 --dmax 0.01 --ninj 2 --pn-order 3.5 --q 1
```

Here `--mc` is chirp mass in solar masses, `--pn-order` selects waveform PN order, `--q` selects mass ratio and `--ninj` is the batch injection count. **Distances (`--dmin`, `--dmax`) are in kpc**, not Mpc. For production, choose injection distances based on the detector data, target mass and efficiency region, and use many independent injections/batches.

To aggregate compatible saved batches, use:

```bash
python -m binarygfh.analyze_pbh_injection_V_fu PATH_TO_INJ_DIRECTORY --expected-batches 2
```

Replace `PATH_TO_INJ_DIRECTORY` with the campaign-specific `inj/` directory printed or created by your run; the injection output can have additional configuration-specific subdirectories. Do not combine different masses, sampling shells, waveform choices or detector-data conditions indiscriminately. See [production injection campaigns](docs/production.md#production-injection-campaigns).

## Run distributed searches on the IGWN HTCondor pool

Use [the distributed Condor guide](condor/distributed.md) to generate jobs,
run coarse searches, follow up sources and perform injection campaigns on
remote workers with mounted SFDB storage and optional site allow/exclude lists. It snapshots the installed code
and science masks, checks queued jobs, supports site filters, and validates
and collects returned products. The existing CNAF backend is unchanged.

## 5. Call the production functions from Python

For learning and debugging, use the stage CLI above first: it wires together configuration, data stores, scheduling and output paths. The importable production functions are:

```python
from binarygfh import (
    SearchConfig,
    pbh_search_pm_gfh_v3,
    pbh_search_do_coincidences_v2,
    pbh_search_get_sig_coin_cands_v2,
    pbh_search_follow_up_v2,
    pbh_inject_v3_V_calc_fu,
)
from binarygfh.search_times import run_coarse_batch
from binarygfh.data import SyntheticNoiseStore
from pathlib import Path
import json

settings = json.loads(Path("configs/synthetic.json").read_text())
config = SearchConfig(**settings["config"])
store = SyntheticNoiseStore.from_settings(settings)
out = Path(settings["output"]) / "white_noise_seed_0"

# Stage 1: same scheduling layer used by the CLI
run_coarse_batch(config, settings, store, "H", outdir=out)
run_coarse_batch(config, settings, store, "L", outdir=out)

# Stage 2: detector coincidences
coin_file, pairs = pbh_search_do_coincidences_v2(
    config, out / "cand", out / "coin", lag=0, distance=3,
)

# Stage 3: significance and veto selection (requires COIN files)
if coin_file is not None:
    source_file, selected = pbh_search_get_sig_coin_cands_v2(
        out / "coin", out / "sources", CR_thr_imposed=5.0, lag=0,
    )

    # Stage 4: follow-up for the first 25 selected sources
    pbh_search_follow_up_v2(
        source_file, out / "fu", store,
        batch_ind=1, Nsours_per_batch=25, tfft_up_factor=2,
        science_weights=True,
    )
```

This example shows **real public function calls**, not independent reimplementations of Hough algorithms. It assumes a clean output directory and that the preceding stage produced its required files. For interactive inspection without saving, use `pbh_search_pm_gfh_v3(config, start, det, store, outdir=None)` directly, or see the [importable example functions](examples/README.md). Reuse the CLI for routine observing-run work because it handles more of the surrounding bookkeeping.

## 6. How to interpret outputs

- **Peakmap:** selected frequency peaks at successive short-FFT times; input to the Hough transform.
- **Hough map:** counts accumulated along inspiral tracks on the `(x,k)` grid; background and CR are estimated for map pixels.
- **Candidate:** a locally significant point in one detector's Hough map; many are caused by noise or instrumental lines.
- **Coincidence:** an H1 and L1 candidate pair sufficiently close under the implemented grid/bin metric.
- **Selected source:** a coincidence passing the imposed CR and other selection vetoes and eligible for follow-up.
- **Follow-up survivor:** a source/trial that passes the follow-up criteria; it still requires further investigation before claiming an astrophysical signal.
- **Injection efficiency / volume:** an estimate of pipeline recovery probability and sensitive volume under the *specified* injections, noise, sampling and threshold conventions.

## 7. Running at CNAF / HTCondor

A full observing-run analysis normally needs many jobs. Do not copy the five interactive commands blindly into thousands of job submissions. The repository includes a job generator and dependencies between stages. Start with the [CNAF instructions](condor/README.md) and [production batching instructions](docs/production.md#cnaf-batch-submission). The `binarygfh.cnaf_jobs prepare` command **generates** HTCondor job bundles but does **not** submit jobs; submit only after reviewing configuration, science files, credentials, data access and output paths. Candidate and injection runs can be distributed, while coincidence, selection and follow-up must consume completed preceding outputs.

## 8. Validation and reproducibility

Scientific equivalence is stronger than passing unit tests. Validate the data conventions, FFT/peakmaps, science segments, source selection, follow-up and injections with known reference products before using a new run or dependency revision for publication. See [MATLAB comparisons](validation/matlab/README.md), [PN validation](docs/PN_VALIDATION.md), and [validation status](docs/VALIDATION_STATUS.md).

Record the repository commit, configuration, dependency revisions, science-segment provenance and data-product hashes. To create a local provenance manifest:

```bash
binarygfh-provenance results/my_O4a_pilot/provenance.json --input settings.json
python -m pip freeze > results/my_O4a_pilot/requirements-frozen.txt
```

Make sure the output directory exists before redirecting `pip freeze`. Do not mistake the GitHub Actions test status for an end-to-end validation of a real search on CNAF.

### GitHub Actions and documentation-only commits

The test workflow runs on code, dependency, configuration, test or workflow changes, and can always be started manually via **Actions → Tests and package build → Run workflow**. Changes **only** to Markdown documentation, files in `docs/`, `tutorials/`, or `.ipynb` notebook tutorials do **not** automatically launch the full tests. A commit that touches both documentation and source code **does** trigger tests. Existing full regression commands remain available locally.

## 9. Where to go next

- [Example scripts and their exact CLI options](examples/README.md)
- [Full production reference, including many-window scheduling and injection campaigns](docs/production.md)
- [CNAF job generation and submission](condor/README.md)
- [PN validation](docs/PN_VALIDATION.md)
- [MATLAB verification](validation/matlab/README.md)

The historical MATLAB/Python reference is not redistributed here. The package is a Python port; for reproducible scientific results, verify the current environment against the original validated data and conventions.

For a CNAF-native coarse-only comparison of A (standard AR) and D (high-pass + long raw PSD), see
[paired PSD injection campaigns](condor/paired_injections.md).
