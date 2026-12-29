# MATLAB equivalence

The corrected MATLAB implementation is the independent reference. Use a
separate reference checkout at the pre-migration GitLab tag, not the frozen
CNAF O4ab/PN checkout. Compile its own executable if needed. Keep MATLAB/SNAG
production source and reference generators in their original authorized
repository. The small validation wrapper below is not a production driver.

Use the same SFDBs, science files, GPS starts and configuration for both
implementations. Copy authorized small references under the ignored fixtures/
directory, or pass absolute paths. Do not write results in the historical
repository. MATLAB files should be v7 MAT files (convert v7.3 using MATLAB).
No .mat fixture is shipped in this migration.

## Coarse

Run independent Python production on saved master FFTs:

```sh
D=/path/to/reference-files
binarygfh-compare coarse "$D/H_pm_....mat" "$D/H_hm_....mat" \
  --master "$D/SFDB_H_coarse_1368983715_1.mat" \
  --master "$D/SFDB_H_coarse_1368983715_2.mat" \
  --science-dir "$D/segments"
```

Compare independently saved production files directly:

```sh
binarygfh-compare coarse-products PY_PM.mat PY_HM.mat \
  --matlab-pm MATLAB_PM.mat --matlab-hm MATLAB_HM.mat
```

The saved-product comparison checks configuration, grid, PM, background,
counts, CR, candidates and exposure using established numerical tolerances.
The CNAF pilot checks all expected H/L products and separately saved cand files.

## Other stages and physical injections

```sh
binarygfh-compare coin python_coin.mat matlab_coin.mat
binarygfh-compare select python_summary.mat matlab_summary.mat
binarygfh-compare followup python_fu.mat matlab_fu.mat
binarygfh-compare inject python_injection.mat matlab_injection.mat
binarygfh-validate-production pairs --settings settings.json --reference-dir "$D/production_equivalence"
binarygfh-validate-production followup --settings settings.json --reference-dir "$D/production_equivalence"
binarygfh-validate-production inject --settings settings.json --reference-dir "$D/production_equivalence"
binarygfh-validate-pn physics --reference "$D/PBH_PN_physics_reference.mat"
binarygfh-validate-pn production --q 1 --settings settings.json --reference-dir "$D/production_equivalence"
```

The original MATLAB exporters (ex_pbh_production_driver_references,
ex_pbh_pn_physics_reference and ex_pbh_pn_production_references) should be run
from the corrected old checkout if present there. Reference layout follows
old production-equivalence tests. Output defaults are under results/validation;
choose a fresh --output-dir for reruns. Unit tests are not a substitute
for actual independent data-product validation.

## Automated CNAF O4a validation (TFFT = 1 s)

From the BinaryGFH checkout in the Python 3.12 environment:

```sh
python -m pip install pyhough==0.2.3
python -m pip install -e ".[test]"
python -m pip check
python -m pytest -q
bash scripts/validate_cnaf_binarygfh_1s.sh
```

The script uses the existing, corrected MATLAB reference checkout
(default: a sibling directory named `o4-pbh-cw-reference`) and its compiled
coarse, coincidence, follow-up and injection executables. It also needs the
precompiled `pbh_validation_select` helper (source:
[pbh_validation_select.m](pbh_validation_select.m)). This helper calls the
actual MATLAB selector and creates v7 comparison copies; it does not implement
a new selector. If it is not already compiled, compile that wrapper with the
reference selector and its dependencies using the normal MATLAB Compiler
workflow. No compilation is performed by the shell script.

CNAF prerequisites are read access to the selected O4a SFDBs under RomePSS,
the matching H/L science files, MATLAB Runtime R2022b, and a working GFAL
wrapper and bearer token. Run on a node permitted to handle the workload.
The script uses SFDB symlinks instead of copying the files. Override
`REF`, `SCI`, `MCR`, `SELECT`, or `H_SFDB`/`L_SFDB` if needed.
The default remote output is the existing CNAF pilot namespace; set
`REMOTE` to another permitted subdirectory in that namespace if necessary.
Do not reuse the frozen O4ab production output.

Defaults: 71–169 Hz, TFFT=1 s, duration 577 s, 10 starts per detector, up to
two nonempty CR=1 follow-up sources, and two matched injections per PN order
(0 and 3.5, q=1). The script also compares CR=5 selection and requires
positive injection recovery through follow-up. The injection distance is a
regression setting, not a sensitivity measurement. Override `START`,
`NWINDOWS`, `FU_SOURCES`, `INJ_MC`, `INJ_DMAX`, or `NINJ` if needed.

A fresh run creates a unique ignored work directory with logs, a manifest,
checksums of the compiled MATLAB executables and a final
`VALIDATION_RESULT.txt`. To resume the *same* software/configuration and
data, set `OUT` to the directory printed by the script:

```sh
OUT=/absolute/path/to/work/O4a_TFFT1_validation_TIMESTAMP   bash scripts/validate_cnaf_binarygfh_1s.sh
```

For release validation, use a fresh directory. The script requires PyHough
0.2.3 by default (override `EXPECTED_PYHOUGH` for a future release) and checks
provenance on resume. The final PASS is written only after all stages pass.
The regression is limited to the specified windows and sources; it does not
certify O4c data or survey sensitivity.

The zero/nonfinite-background-variance correction intentionally differs from
legacy MATLAB when CR is undefined. Valid-pixel CR values and the nominal
trial count are unchanged. A legacy comparison that encounters undefined
pixels may fail; inspect the masks rather than relaxing the tolerance.
