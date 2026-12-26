"""Verify the included Darcy build and test sources, optionally against a local Git clone."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "vendor/darcy"


def snapshot():
    paths = sorted(p for p in SOURCE.rglob("*") if p.is_file() and not
                   {"target", "__pycache__"}.intersection(p.relative_to(SOURCE).parts))
    return {p.relative_to(SOURCE).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}


def verify(repository=None):
    pin = json.loads((ROOT / "darcy-pin.json").read_text())
    commit = pin["commit"]
    if not re.fullmatch("[0-9a-f]{40}", commit):
        raise ValueError("require a full Darcy commit ID")
    files = snapshot()
    if files != pin["sha256"] or "src/coupling.rs" not in files:
        raise ValueError("Darcy source differs from the reviewed pin")
    if repository:
        for name, digest in files.items():
            data = subprocess.check_output(["git", "-C", repository, "show", f"{commit}:{name}"])
            if hashlib.sha256(data).hexdigest() != digest:
                raise ValueError(f"{name} differs from upstream commit {commit}")
    print(f"Verified {len(files)} files from Darcy {commit}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path)
    verify(parser.parse_args().repository)
