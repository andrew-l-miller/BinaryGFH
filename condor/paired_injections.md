# CNAF: paired coarse-only A/D PSD and shell injection campaigns

The existing native CNAF (not IGWN distributed) backend prepares one job per
method, shell, mass, waveform and batch. No job is submitted by preparation.
Use the exact SFDB and science-mask versions used in your search. Verify the
corrected September 2025 SFDB production before any scientific interpretation.

## 1. Prepare the O4a pilot

Activate your Linux environment and install the updated BinaryGFH package.
Verify that installed PyHough contains the long-PSD implementation:

~~~sh
python -c 'from pyhough.FFTing import change_fft_length_longpsd'
python -m pip install -e '.[test]'
python -m pytest -q tests/test_paired_volume.py
~~~

For O4a the known archive paths were accessible through GFAL. For O4b replace
the O4 directory in the following SFDB paths by O4b and set RUN=O4b. These
paths were previously verified via GFAL; direct mounts on CNAF workers are
not guaranteed. The GFAL wrapper and token are required by the CNAF workflow.
Use prebuilt exact SFDB header indices (matching the selected paths and data
revision); do not index the entire archive on every worker.

~~~sh
RUN=O4a
BASE=/storage/gpfs_virgo/virgo4/virgo/RomePSS
H_SFDB="$BASE/H/sfdb/O4/C00/CLEAN_AR/2048"
L_SFDB="$BASE/L/sfdb/O4/C00/CLEAN_AR/2048"
SCI=/path/to/science-files
IDX=/path/to/verified-O4a-indices
JOBS="$PWD/work/${RUN}_paired_psd"
OUT="$BASE/andrew/PBH/${RUN}_paired_psd"

binarygfh-cnaf prepare "$JOBS" \
  --run "$RUN" --python "$(command -v python)" \
  --output "$OUT" --science-dir "$SCI" \
  --sfdb-h "$H_SFDB" --sfdb-l "$L_SFDB" \
  --storage gfal --sfdb-index-dir "$IDX" \
  --accounting-group YOUR_GROUP --accounting-user YOUR_USER \
  --configs 4 5 --masses-per-config 3 \
  --psd-methods standard long_hp --paired --paired-seed 0 --no-followup \
  --long-psd-duration 4 --long-psd-blocks 8 --long-psd-mode raw \
  --pn 3.5 --q 1 --injection-batches 4 --ninj 50
~~~

Substitute your verified science/index paths and authorized accounting values.
Use a fresh output root. On a verified direct GPFS mount use
--storage filesystem instead of GFAL. Note that the existing CNAF submit
wrapper still transfers the MAI token/helper in either mode.

This prepares exactly 384 injection jobs (19,200 recovery trials; 9,600
unique physical draws). No real-search or follow-up-stage tables are generated.
The 1 s masses are 0.036, 0.047, 0.06392035, and the 0.5 s masses are 0.075,
0.084, 0.098 solar masses. To specify custom masses use repeatable
--mass 4:0.047 etc., supplying at least one mass for each selected configuration.
The default CNAF PN list is 0 and 3.5, so explicitly set --pn 3.5 for this pilot.

The default paired A/D campaign uses eight shells per mass, with
configuration-specific absolute edges. Each shell has 4 x 50 = 200 unique
volume-uniform draws shared between A and D.

| Configuration | TFFT (s) | Shell edges (Mpc) |
|---|---:|---|
| 4 | 1 | 0, 0.5, 1, 2, 3, 4, 5, 6, 8 |
| 5 | 0.5 | 0, 0.5, 1, 1.5, 2, 3, 4, 5, 6 |

The upper edges (8 and 6 Mpc) are initial sampling limits, not predicted
sensitivity distances. Check outer-shell contributions and their uncertainties
before deciding the range is sufficient. These defaults do not change older
nonpaired production settings. Override with absolute edges in **kpc**,
e.g. --configs 4 --distance-shells 0 500 1000 2000 3000 4000 5000 6000 8000.
To use relative edges explicitly, supply --shell-fractions; you may combine
that with --dmax (kpc) or --historical-radii. A radius override without explicit
edges uses the earlier six relative shells (0, .25, .5, .75, 1, 1.25, 1.5).
Absolute edges cannot be combined with radius or relative-edge overrides.

For a two-method pilot, select the first batch of each method for the same
configuration, mass and shell. The original rows and immutable options remain
in the bundle:

~~~sh
awk '$1 ~ /^c4_m1_pn3[.]5_q1_s01_(standard|long_hp)_0001$/' \
  "$JOBS/inject.txt" > "$JOBS/inject_pilot.txt"
wc -l "$JOBS/inject_pilot.txt"  # must be 2
condor_submit -dry-run "$JOBS/inject.dryrun" "$JOBS/inject.sub" jobfile="$JOBS/inject_pilot.txt"
condor_submit "$JOBS/inject.sub" jobfile="$JOBS/inject_pilot.txt"
~~~

Verify the two logs and stage status; confirm runtime_num_followups=0,
matching catalogue fingerprints, and appropriate data coverage. The pilot
uses 50 draws per method. To launch the rest, avoid resubmitting completed
or still-queued jobs; after pilot jobs return, use:

~~~sh
binarygfh-cnaf status "$JOBS" --retry
condor_submit "$JOBS/inject_retry.sub"
~~~

Check condor_q first: retry preparation sees returned status markers, not
all active scheduler jobs. Never run retry submission while pilot jobs are
still queued/running.

## 2. Analyze and extend

After all jobs have returned:

~~~sh
binarygfh-paired-volume "$OUT/inj" --bundle "$JOBS" \
  --expected-batches 4 --bootstrap 2000 --plots \
  --output "$PWD/${RUN}_paired_psd_analysis" \
  --storage gfal
~~~

For staged/local results use --storage filesystem (default). Plots require
matplotlib; omit --plots for CSV/JSON-only results. The analyzer refuses
missing planned rows, one-sided method pairs, overlapping/gapped shells,
repeated catalogues, and inconsistent physical draws or order. Supply each
bundle with repeatable --bundle when combining extensions. Without bundle
manifests, a completely absent outer shell or an absent mass cannot be
detected; do not interpret partial results as a completed campaign.

The output includes per-shell weighted volumes, cumulative volumes,
per-injection recovery/validity/CR/runtime CSVs, matched CR scatter,
efficiency vs distance and amplitude, and volume/equivalent-distance ratios
with paired GPS-day cluster bootstrap intervals. The primary shell efficiency
uses all planned physical draws, counting aborted draws as nonrecoveries;
common-valid results are reported separately. A PSD-specific validity failure
must not silently inflate its efficiency. The existing single-method
binarygfh-volume summary keeps its historical conditional-valid convention.

If the outermost shell contributes appreciably, create a new bundle with the
same physical parameters, seed and batch size, but explicit shell edges such as
--configs 4 --distance-shells 8000 10000 12000 or
--configs 5 --distance-shells 6000 8000 10000. Choose the same output
root only with --allow-existing-output after verifying its compatibility.
Analyze all the old and new shells together; the stable seed is derived from
configuration, run, mass, both absolute shell bounds, Ninj, batch and seed,
not PSD method or shell number. Separate streams draw source and GPS
parameters. Integer draws sample independent nominal-duration windows
uniformly without replacement within each batch, using coincident science
time. Different batches can still reuse GPS windows; the day bootstrap
preserves matched outcomes and correlations within each GPS day. The
legacy source angular distributions (including uniform declination, not
isotropic sky) are retained for comparison; do not interpret these as an
isotropic-population calibrated astrophysical limit.

The nominal one-sided 95% shell bounds use an iid binomial calculation, not
a correlated-noise or beyond-sampled-range bound. Use them as a guide to
whether to allocate more trials or add shells, not as proof of zero
sensitivity outside the last shell. In particular, a shell with no recoveries
has a nonzero upper bound. Increase the number of batches or use separate
nonoverlapping shells near the sensitivity transition as needed. To increase statistics only in one existing shell, create a bundle with exactly
that shell's original inner and outer edges, and set
--injection-start-batch 5 --injection-batches 4 (after the original batches
1–4). Keep Ninj, seed, conditioning and all other physical settings unchanged.
With all bundle manifests supplied the analyzer derives the expected batch IDs
per shell, so different shells may have different trial counts. Without
manifests it requires the common --expected-batches value.

The default comparison uses the same CR threshold and peak threshold for
both PSD methods. If separately measured background distributions justify
different CR thresholds, supply --standard-cr and --long-hp-cr to replay the
stored matched-candidate CRs; no false-alarm background campaign is generated
by this tool. Method A (`standard`) uses the original short-FFT AR PSD, with no additional
high-pass conditioning. Method D (`long_hp`) reproduces the laptop settings:
apply a master-bin raised-cosine high-pass (zero at and below 40 Hz, half
cosine from 40 to 60 Hz, unity at and above 60 Hz), then reconstruct strain,
use flat-cosine short FFTs at 50% overlap and estimate the reference noise
from up to eight nearest disjoint 4 s raw periodograms projected onto the
short FFT grid. Both short FFTs and reference PSD come from the same filtered
master. The 71–169 Hz search band is in the unity passband; the existing
in-band short-FFT injection is retained unchanged. B and C are not generated.
D rejects alternate L/K/mode settings. The applied filter type and edges
are recorded in the job and result metadata; analysis outputs distinguish
`V_standard` (A) and `V_long_hp` (D), with ratio D/A.
No silent fallback to A is allowed when the long PSD cannot be computed.
Investigate failed batches before claiming sensitivity.

No live CNAF/Condor or real-data numerical runs are performed by the tests.
