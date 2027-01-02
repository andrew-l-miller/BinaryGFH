# Distributed BinaryGFH jobs on the IGWN pool

This guide explains how to run the existing BinaryGFH search on remote
HTCondor workers, such as jobs submitted through the Caltech OSG access
point. It uses the same numerical drivers as the local and CNAF searches.

## 1. What is distributed?

| Stage | Where it runs in this workflow |
| --- | --- |
| Coarse search | Independent detector / GPS batches on remote workers |
| Coincidence | Access point, after all coarse products are collected |
| Candidate selection | Access point, after coincidence |
| Follow-up | Independent source batches on remote workers |
| Injections | Independent Monte Carlo batches on remote workers |

The existing binarygfh-cnaf command is unchanged. Coincidence and selection
are intentionally performed once the full candidate set is available on the
access point; they do not each transfer the entire candidate archive.

**Placement policy:** use --include-sites to allow only chosen sites or
--exclude-sites to prohibit chosen sites. Both are optional and can be
combined if disjoint. Without filters any otherwise eligible site can match.
OSDF/Pelican is not enabled while SFDB revision and O4c coverage are being verified.

**Data requirement:** the SFDB09 files must already exist on a filesystem
mounted at the same absolute paths on every selected worker. The planner
does not download frames or generate SFDBs; public GWOSC frame CVMFS is not
an SFDB archive. Only the small software archive, configuration, science
masks, optional index files and selected source/catalogue files are sent
to the worker. No credentials or Conda environment are transferred.

The worker activates a versioned IGWN Conda environment from
/cvmfs/software.igwn.org, using the transferred source for BinaryGFH,
PyHough and GWOSC-CW. The environment must supply compatible NumPy, SciPy,
Numba and the other runtime libraries used by these packages.

## 2. Install on the access point

Log in to your distributed access point. For example, use your own Caltech
OSG account and the site's instructions to activate an IGWN environment.

~~~bash
git clone https://github.com/andrew-l-miller/BinaryGFH.git
cd BinaryGFH
python -m pip install -e '.[test]'
binarygfh-condor --help
condor_version
~~~

The new tool prepares job descriptions by default. It does not submit
anything unless you supply --submit. You need an accounting group and user
authorized by your computing allocation.

Find sites advertising the software CVMFS repository:

~~~bash
condor_status -constraint 'HAS_CVMFS_software_igwn_org =?= true' -af GLIDEIN_Site | sort | uniq -c
~~~

This checks software only, not your SFDB mount. If your pool advertises a
Boolean ClassAd for the SFDB mount, specify --require-attribute NAME.
Use the exact advertised names from this listing. For example:
--include-sites CNAF (only CNAF), --include-sites CNAF,NIKHEF (either site),
or --exclude-sites PIC,IN2P3 (neither excluded site). Site names are matched
case-insensitively. These examples use illustrative names; confirm the pool's
actual spelling before submission. The worker checks for readable SFDB09 files
before reading.
Earlier CNAF paths were verified with GFAL; this does not prove that IGWN
workers have the GPFS mount. Run a real-data pilot before scaling. If the
mount is absent, stop: this distributed backend does not yet support GFAL
or delegated GFAL credentials.

## 3. Start with synthetic noise

Use the checked-in configs/synthetic.json. It needs no data mount or science
mask, and is a good way to test the distributed code and environment.

~~~bash
binarygfh-condor prepare configs/synthetic.json jobs/synthetic_coarse \
    --stage coarse --batches 1 \
    --accounting-group YOUR_APPROVED_GROUP \
    --accounting-user YOUR_USER \
    --igwn-env igwn-py312-20261216 \
    --request-cpus 1 --request-memory 10000 --request-disk 20000 \
    --max-jobs 1
~~~

Replace the accounting values with your authorized identifiers. This
creates a campaign and prints the path of its submit file. Inspect it.
You can check the description with condor_submit -dry-run using the
printed path. To submit the pilot safely, run:

~~~bash
binarygfh-condor submit jobs/synthetic_coarse --max-jobs 1 --submit
condor_q
~~~

Check the .out and .err logs in jobs/synthetic_coarse/logs. After it
finishes, submit the other remaining detector job with:

~~~bash
binarygfh-condor submit jobs/synthetic_coarse --submit
binarygfh-condor status jobs/synthetic_coarse --check-queue
~~~

When both jobs have returned, validate and collect their products:

~~~bash
binarygfh-condor collect jobs/synthetic_coarse
~~~

The synthetic data are collected into the configured output directory,
including the existing white_noise_seed_0 subdirectory. Inspect the
coarse products before continuing.

## 4. Search actual observing data

Start from a copy of your regular search configuration. The example below
illustrates the fields in that file. O4a and O4b default to the previously
verified CNAF directory layouts when the include list explicitly contains only CNAF sites and sfdb_dirs is missing or relative:

- O4a: /storage/gpfs_virgo/virgo4/virgo/RomePSS/{H,L}/sfdb/O4/C00/CLEAN_AR/2048
- O4b: /storage/gpfs_virgo/virgo4/virgo/RomePSS/{H,L}/sfdb/O4b/C00/CLEAN_AR/2048

Other site selections require explicit absolute paths visible on all selected workers.
An explicit absolute directory overrides a default. O4c requires two
explicit absolute paths; its corrected archive location has not been
verified. Use actual submit-side science masks.
Run commands from the directory that contains the configuration and its
relative input/output paths.

~~~json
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
  "sfdb_dirs": {
    "H": "/storage/gpfs_virgo/virgo4/virgo/RomePSS/H/sfdb/O4/C00/CLEAN_AR/2048",
    "L": "/storage/gpfs_virgo/virgo4/virgo/RomePSS/L/sfdb/O4/C00/CLEAN_AR/2048"
  },
  "science_dir": "/access-point/science-segments",
  "output": "results/O4a_distributed",
  "starts": "many",
  "search_batches": 100,
  "save_pm_hm_flag": false,
  "CR_thr": 5,
  "Nsours_per_batch": 25
}
~~~

For a real-data pilot, instead set starts to a short list of verified GPS
starts in both detectors' science time (for example a single start).
Use a separate output directory for the pilot. Do not mix pilot and
production campaign output.

The science directory must contain ScienceH_O4a.txt and ScienceL_O4a.txt
for this example. The planner snapshots both files and freezes the
coincident science schedule once, using exactly the existing scheduler.
The full schedule is partitioned into contiguous batches and each detector
processes the same GPS windows independently. Unlike coverage-restricted
local scheduling, this uses science intervals only; actual data availability
is checked by the worker. A window with no usable data is reported as
aborted, not a successful candidate recovery.

For production, build reusable SFDB header indices once on a host that
sees the exact worker paths and complete archive. Add the two absolute
index paths on the access point to your settings:

~~~json
"sfdb_indices": {
  "H": "/access-point/indices/SFDB_index_H.npz",
  "L": "/access-point/indices/SFDB_index_L.npz"
}
~~~

The index's directory field must match the worker SFDB directory exactly.
See the existing binarygfh-sfdb-index command. Without indices, each
worker indexes its detector's archive; this can be very slow.

Prepare and submit a small pilot job from the new settings:

~~~bash
binarygfh-condor prepare settings.json jobs/O4a_coarse \
    --stage coarse --batches 100 --include-sites CNAF \
    --accounting-group YOUR_APPROVED_GROUP \
    --accounting-user YOUR_USER \
    --igwn-env igwn-py312-20261216 \
    --request-cpus 1 --request-memory 10000 --request-disk 20000 \
    --max-jobs 1 --submit
~~~

The actual number of nonempty batches is capped at the number of windows.
Once the pilot is successful, submit the rest using the same campaign,
not a new job directory:

~~~bash
binarygfh-condor submit jobs/O4a_coarse --submit
binarygfh-condor status jobs/O4a_coarse --check-queue
binarygfh-condor collect jobs/O4a_coarse
~~~

Collect refuses to proceed by default until all expected batches have
returned and no job is outstanding. Read the coarse job manifests under
returned/ for created, skipped and aborted counts. Confirm the coverage
is appropriate before scientific interpretation.

## 5. Continue with coincidence and follow-up

After collecting all coarse campaigns for your search, run the usual
commands on the access point:

~~~bash
binarygfh coinc settings.json --lag 0
binarygfh select settings.json --lag 0
~~~

For multiple configurations, perform each coincidence search before
selection. Set source_file in your follow-up JSON to the actual summary
printed by the selection command. The follow-up planner reads that file,
snapshots it, and derives the number of jobs from Nsours_per_batch; no
manual batch count is needed.

~~~bash
binarygfh-condor prepare followup-settings.json jobs/O4a_followup \
    --stage followup --include-sites CNAF \
    --accounting-group YOUR_APPROVED_GROUP \
    --accounting-user YOUR_USER \
    --max-jobs 1 --submit

binarygfh-condor submit jobs/O4a_followup --submit
binarygfh-condor collect jobs/O4a_followup
~~~

A summary containing no sources produces zero follow-up jobs. It is not
an error and does not require submitting anything.

## 6. Distribute injections

Make a copy of the search settings for your injection campaign and add the
same physical parameters you would use with binarygfh inject. For example,
the following fragment is illustrative, not a calibrated sensitivity setup:

~~~json
"mc": 0.098,
"Ninj": 50,
"dmin": 0.0,
"dmax": 1000.0,
"PN_order": 3.5,
"q": 1.0
~~~

Distances are in kpc. Or supply a catalogue path (optionally using
{batch} in the name), as accepted by the existing injection driver.

~~~bash
binarygfh-condor prepare injection-settings.json jobs/O4a_injections \
    --stage inject --batches 251 --include-sites CNAF \
    --accounting-group YOUR_APPROVED_GROUP \
    --accounting-user YOUR_USER \
    --max-jobs 1 --submit

binarygfh-condor submit jobs/O4a_injections --submit
binarygfh-condor collect jobs/O4a_injections
~~~

Each batch retains its original 1-based batch number and therefore uses
the existing independent seeding and catalogue conventions. One campaign
uses one configuration and waveform/parameter setup. Separate campaigns
may share a root for different coarse configurations, but overlapping
campaigns with the same stage, configuration and output are blocked while
queued to prevent accidental duplication. For independent injection
campaigns running simultaneously, use distinct output roots.
After collection use the existing binarygfh-volume aggregation tool on
the compatible campaign product directory.

## 7. Monitoring, restarts, and site filters

The same user controls as the distributed GWOSC-CW workflow are available:

| Option | Meaning |
| --- | --- |
| --max-jobs N | Only prepare/submit the first N pending jobs |
| --include-sites CNAF,NIKHEF | Allow only these advertised sites |
| --exclude-sites PIC,IN2P3 | Prohibit these advertised sites |
| --max-retries 1 | At most one retry after a failed exit, subject to scheduler behavior |
| --require-attribute NAME | Match a Boolean ClassAd that advertises the mount |
| --request-memory / --request-disk | RAM / worker disk in MB |
| --schedd NAME | Use this scheduler for queue checks and submissions |
| --check-queue | Check queue even for a prepare-only action |
| --submit | Actually submit |

The submit subcommand can change site filters and retries for newly
prepared jobs. Omitting a filter on submit reuses the original campaign
filter; pass an empty string (e.g. --include-sites "") to clear it for that
submission. Overrides apply to that submission only and do not mutate the
original plan or the frozen SFDB paths. Before expanding a real-data campaign
to other sites, verify that they can read those same frozen paths. Already
queued jobs retain their original placement constraints. A queued, running, held or transferring job is not
resubmitted. Queue checks fail closed. The check covers a single scheduler;
do not run simultaneous submissions for the same campaign or manually
submit an old description without rechecking.

Workers transfer only their unique job directory on success. The job
manifest lists the original plan, checksums of every MATLAB product and
the coarse-window outcome counts. The collector validates these checksums
and never replaces incompatible existing products. It preserves the
standard BinaryGFH output hierarchy. A checksum mismatch, interrupted
transfer or incomplete directory is an error, not a completed job.
Inspect the logs and queue; only after a job is no longer queued, move
an invalid return directory aside before preparing a retry. Keep valid
returned directories until collection and scientific verification finish.

Use collect --partial if you deliberately want to collect verified
completed batches before the remainder. Do not start dependent stages
until the complete campaign has been collected. The --offline collector
option is for local recovery only when you know no jobs are queued or
transferring.

No live IGWN job is submitted by the test suite. Before production,
validate a real-data pilot against a local run with identical settings,
science intervals and source versions. Record the IGWN environment and
campaign.json (including the source and input hashes) with your results.
