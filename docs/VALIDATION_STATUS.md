# Migration validation status

- Built a binarygfh 0.1.0 wheel using the local setuptools backend, without
  downloading build dependencies.
- Installed the wheel into a separate temporary package directory and exercised
  all nine console entry points with --help, using local dependency sources.
- Ran all 50 migrated test functions directly with temporary-directory
  fixtures, using the assembled PyHough/GWOSC-CW source trees.
  Result: 50 passed, 0 failed. Pytest and Numba were not installed in the
  execution environment, so this was a substitute harness with a no-op JIT
  decorator, not a standard pytest run or JIT performance test.
- Checked the migration input manifest against its source snapshot: 40 source
  files, no differences. Check again against the latest actual GitLab checkout.

Still required: standard pytest with installed, validated package versions;
the independent MATLAB production references; a live CNAF GFAL/Condor pilot;
and review of any unrepresented local source edits. The migration does not
claim a new real-data scientific equivalence, sensitivity result, or O4c run.

## Python 3.12 validation — 2026-12-28

- GWOSC-CW: 21 tests passed.
- PyHough: 322 tests passed, 1 skipped.
- BinaryGFH: 50 tests passed.
- Total: 393 passed, 0 failed.
- Full SFDB-to-candidates MATLAB equivalence: PASS.
- All five MATLAB production driver comparisons: PASS.
- Zero-lag and time-shifted coincidences: PASS.
- PN physics comparison (60 tracks): PASS.
- Paired Newtonian and 3.5PN production injections: PASS.

Validated dependency commits:

- GWOSC-CW: bcbf168eaa21c60cf381dafa1ad1ac3dafc0d1cf
- PyHough: 8ce0a88617e6beff3840021f1f980c91f827351f

These results supersede the earlier preliminary migration validation.
Live CNAF production validation remains pending.
