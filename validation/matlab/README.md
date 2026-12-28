# MATLAB equivalence

The corrected MATLAB implementation is the independent reference. Use a
separate reference checkout at the pre-migration GitLab tag, not the frozen
CNAF O4ab/PN checkout. Compile its own executable if needed. Keep MATLAB/SNAG
source and reference generators in their original authorized repository.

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
