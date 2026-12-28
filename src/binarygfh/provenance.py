"""Record the driver version, dependencies, settings and exact input-file hashes."""
import argparse
import hashlib
from importlib import metadata
import json
from pathlib import Path
import platform
import subprocess


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def capture(files=(), *, repo=None):
    """Describe local inputs; does not access the network or record credentials."""
    packages = {}
    for name in ("binarygfh", "pyhough", "gwosc-cw", "numpy", "scipy", "numba", "matplotlib"):
        try:
            packages[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            packages[name] = None
    module_dir = Path(__file__).resolve().parent
    result = {
        "python": platform.python_version(),
        "platform": platform.platform(),
        "packages": packages,
        "binarygfh_source_sha256": {p.name: sha256_file(p) for p in sorted(module_dir.glob("*.py"))},
        "inputs_sha256": {str(Path(p)): sha256_file(p) for p in files},
    }
    if repo is not None:
        try:
            def git(*args):
                return subprocess.check_output(["git", "-C", str(repo), *args],
                                               text=True, stderr=subprocess.DEVNULL).strip()
            result["git_commit"] = git("rev-parse", "HEAD")
            result["git_tracked_changes"] = bool(git("status", "--porcelain", "--untracked-files=no"))
        except (OSError, subprocess.CalledProcessError):
            result["git_commit"] = None
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--input", action="append", default=[], help="Local configuration, science file or index (repeatable)")
    p.add_argument("--repo", default=".")
    a = p.parse_args()
    a.output.parent.mkdir(parents=True, exist_ok=True)
    with a.output.open("x") as f:
        json.dump(capture(a.input, repo=a.repo), f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"Saved {a.output}")


if __name__ == "__main__":
    main()
