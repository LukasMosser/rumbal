"""Package the standalone CLI and smoke-test the extracted Python interface."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
DIST = ROOT / "target/dist"
TARGETS = {
    "x86_64-unknown-linux-gnu": "tar.gz",
    "aarch64-apple-darwin": "tar.gz",
    "x86_64-pc-windows-msvc": "zip",
}


def output(*cmd):
    return subprocess.check_output(cmd, cwd=ROOT, text=True).strip()


def validate_tag(tag, version):
    if not re.fullmatch(r"v(0|[1-9][0-9]*)(\.(0|[1-9][0-9]*)){2}", tag) or tag != "v" + version:
        raise ValueError(f"expected a stable vX.Y.Z tag matching Cargo.toml (v{version})")


def release_tag():
    manifest = json.loads(output("cargo", "metadata", "--locked", "--no-deps", "--format-version=1"))
    version = next(p["version"] for p in manifest["packages"] if p["name"] == "rumbal")
    tag = os.environ.get("RELEASE_TAG", "v" + version)
    validate_tag(tag, version)
    return tag


def check_remote(repo, sha, tag):
    """Read-only release gate. A successful PR run on another commit is insufficient."""
    def api(path):
        return json.loads(output("gh", "api", f"repos/{repo}/{path}"))

    if api("git/ref/heads/main")["object"]["sha"] != sha:
        raise ValueError("main has advanced since dispatch")
    runs = api(f"actions/workflows/verify.yml/runs?branch=main&event=push&head_sha={sha}&per_page=1")
    latest = next(iter(runs["workflow_runs"]), {})
    if (latest.get("head_sha") != sha or latest.get("status") != "completed"
            or latest.get("conclusion") != "success"):
        raise ValueError("wait for a successful Verify push run on this commit")
    if any(ref["ref"] == "refs/tags/" + tag for ref in api("git/matching-refs/tags/" + tag)):
        raise ValueError("tag already exists, refusing to overwrite a release")
    print("Verified", sha, "for", tag)


def smoke_test(root, exe, tag):
    binary = root / "bin" / exe
    if output(binary, "--version") != "rumbal " + tag[1:]:
        raise ValueError("packaged binary version does not match the release tag")
    # Ignore site packages and inherited PYTHONPATH. Exercise the extracted files only.
    subprocess.run([sys.executable, "-I", "-S", "-c", """
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path("python").resolve()))
import rumbal
case = json.loads(Path("examples/black_oil.json").read_text(encoding="utf-8"))
report = rumbal.run(case, binary=sys.argv[1])
if not abs(report["states"][-1]["pressure_pa"] - 15e6) <= 1.:
    raise SystemExit("unexpected final black-oil pressure")
""", binary], cwd=root, check=True)


def package(tag):
    rustc = output("rustc", "-vV")
    target = next(line.split()[1] for line in rustc.splitlines() if line.startswith("host: "))
    fmt = TARGETS[target]
    exe = "rumbal.exe" if fmt == "zip" else "rumbal"
    name = f"rumbal-{tag}-{target}"
    DIST.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp) / name
        (root / "bin").mkdir(parents=True)
        shutil.copy2(ROOT / "target/release" / exe, root / "bin" / exe)
        for path in output("git", "ls-files", "--", "examples/*.json", "examples/sweep.py",
                           "python/rumbal/*.py", "CHANGELOG.md", "docs/*.md").splitlines():
            (root / path).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(ROOT / path, root / path)
        shutil.copyfile(ROOT / "docs/releases.md", root / "README.md")
        meta = dict(tag=tag, commit=output("git", "rev-parse", "HEAD"), target=target, rustc=rustc)
        (root / "build.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
        archive = shutil.make_archive(str(Path(temp) / name), "zip" if fmt == "zip" else "gztar",
                                      root_dir=temp, base_dir=name)
        extracted = Path(temp) / "check"
        shutil.unpack_archive(archive, extracted)
        smoke_test(extracted / name, exe, tag)
        result = DIST / Path(archive).name
        shutil.copyfile(archive, result)
        print(result)


def checksums(folder, tag):
    expected = sorted(f"rumbal-{tag}-{target}.{ext}" for target, ext in TARGETS.items())
    if sorted(p.name for p in folder.iterdir()) != expected:
        raise ValueError("expected exactly one archive for every supported target")
    lines = []
    for name in expected:
        path = folder / name
        if path.is_symlink() or not path.is_file() or not path.stat().st_size:
            raise ValueError(f"invalid release asset {name}")
        lines.append(hashlib.sha256(path.read_bytes()).hexdigest() + "  " + name + "\n")
    (folder / "SHA256SUMS").write_bytes("".join(lines).encode("ascii"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("check", "package", "checksums"))
    command = parser.parse_args().command
    tag = release_tag()
    if command == "check":
        check_remote(os.environ["GITHUB_REPOSITORY"], os.environ["GITHUB_SHA"], tag)
    elif command == "package":
        package(tag)
    else:
        checksums(DIST, tag)
