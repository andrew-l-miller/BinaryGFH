# Migration record

The source is the assembled production Python port in the shared workspace
(up to the CNAF explicit-GPS coarse pilot), not a newly retrieved checkout
of private GitLab. Local changes after the patch series must be checked against
the user's latest working copy. The original source archive and CNAF historical
source tag are not edited. Scientific dependencies remain separate projects.

| From | To |
|---|---|
| python/pbh_pipeline | src/binarygfh |
| python/tests | tests |
| examples/*.py | examples/*.py |
| python/pbh_pipeline/example_O4a.json | configs/O4a/coarse.json |
| ad hoc Python path | installable package and CLI |
| reference files in repository root | external authorized fixtures |
| personal Condor accounting defaults | explicit CLI options |
| legacy SFDB import alias | gwosc_cw.sfdb |

O4b and O4c configurations are templates, not certified production settings.
The original scientific parameters and five production functions are retained.
Tests were ported including Python 3.9-safe mock imports. The new manifest
records local inputs and source hashes. MATLAB generators, executables and
numerical fixtures are not included; they remain on the authorized reference side.

## Check latest local changes

From your Mac compare your latest checkout with the new package (module
rename and path/config changes are expected):

```sh
diff -ru -x __pycache__ -x '*.pyc' \
  ~/Desktop/O4/o4-pbh-cw/python/pbh_pipeline \
  src/binarygfh
```

Review additional scientific edits not present in the assembled patches and
port them before the first real run. Do not replace new source wholesale:
Condor worker imports and payload names must match the installed package name.

## Initial GitHub push

Create a new, initially private repository from this directory. Do not reuse
the old repository's Git directory or history. Review code ownership and any
collaboration-restricted material before public release.

```sh
git init -b main
git add .
git diff --cached --stat
git commit -m "Initial BinaryGFH production pipeline migration"
gh repo create andrew-l-miller/BinaryGFH --private --source=. --remote=origin --push
```

If a repository already exists, clone it or add its origin and push explicitly.
Test before creating the first scientific release tag. Freeze the exact environment
and data inventory. CI builds/tests but never publishes automatically.

For a compact inventory of any changed or additional files on your Mac:

    python scripts/check_legacy_source.py ~/Desktop/O4/o4-pbh-cw

The script hashes the legacy source paths against the exact staged inputs to
this migration. A nonzero exit indicates differences/missing/new files; it is
a review aid, not a failed scientific test. It reads, but never changes, the
historical checkout.
