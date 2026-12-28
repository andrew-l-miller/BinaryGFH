"""Compare the latest historical checkout with the source snapshot migrated here."""
import argparse
import hashlib
import json
from pathlib import Path

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("legacy_repo", type=Path)
    a=parser.parse_args()
    source=a.legacy_repo.expanduser()
    manifest=Path(__file__).resolve().parents[1]/"docs"/"legacy-source-sha256.json"
    expected=json.loads(manifest.read_text())
    changed=[]
    for filename, digest in sorted(expected.items()):
        path=source/filename
        if not path.is_file():
            changed.append(("MISSING",filename))
        elif hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
            changed.append(("DIFFERS",filename))
    actual={p.relative_to(source).as_posix() for pattern in
            ("python/pbh_pipeline/*.py","python/tests/*.py","examples/*.py")
            for p in source.glob(pattern)}
    changed += [("ADDITIONAL",filename) for filename in sorted(actual-set(expected))]
    for status,filename in changed:
        print(status,filename)
    print(f"Checked {len(expected)} source files; {len(changed)} differences/additions.")
    print("Review differences before production; this is a byte comparison, not a scientific test.")
    return int(bool(changed))

if __name__=="__main__":
    raise SystemExit(main())
