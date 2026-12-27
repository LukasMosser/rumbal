"""Package both CPU executables and replay the verification manifests after extraction."""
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
import zipfile

from check_packaged_examples import check_examples

ROOT = Path(__file__).resolve().parents[2]
DIST = ROOT / "target/dist"
TARGETS = {
    "x86_64-unknown-linux-gnu": "tar.gz",
    "aarch64-apple-darwin": "tar.gz",
    "x86_64-pc-windows-msvc": "zip",
}
GUIDE = "examples/usage/index.html"
NOTEBOOK = "examples/usage/Rumbal.ipynb"
BOOK_PDF = "book/book.pdf"
BOOK_HTML = "book/index.html"
BOOK_SOURCE = "book/source.zip"
BOOK_FILES = (BOOK_PDF, BOOK_HTML, BOOK_SOURCE)
BOOK_INPUTS = {
    "book.tex", "art/cover.pdf", "fonts/OFL.txt",
    "fonts/LinLibertine_R.otf", "fonts/LinLibertine_RI.otf", "fonts/LinLibertine_RB.otf",
    "fonts/LinBiolinum_R.otf", "fonts/LinBiolinum_RI.otf",
    "figures/gas.pdf", "figures/surveys.pdf", "figures/schedule.pdf", "figures/cumulative.pdf",
}
# Include the two Rust crates and the pinned Darcy source so that the Rust
# examples and optional replay adapters can be built outside a checkout.
SOURCE_PATHS = (
    *BOOK_FILES, "book/README.md",
    "examples/", "Cargo.toml", "Cargo.lock", "src/", "native/", "python/rumbal/*.py",
    "CHANGELOG.md", "docs/*.md", "bench/volve/", "bench/qualification/*.py", "bench/native/cases/",
    "bench/native/cases.py", "bench/native/compare.py", "bench/production/cases.py",
    "bench/production/cases/shared_manifold.*", "bench/connected/cases.py",
    "bench/connected/compare.py", "bench/tank/cases.py", "bench/tank/compare.py",
)


def output(*cmd):
    return subprocess.check_output(cmd, cwd=ROOT, text=True).strip()


def verify_book(root, tag):
    """Reject incomplete or stale editions before any platform packages are made."""
    pdf = (root / BOOK_PDF).read_bytes()
    if not pdf.startswith(b"%PDF-") or not pdf.rstrip().endswith(b"%%EOF"):
        raise ValueError(f"invalid {BOOK_PDF}")
    # Match the closing delimiter too, so rc.30 cannot satisfy a check for rc.3.
    link = f"/releases/tag/{tag}".encode()
    if link + b'"' not in (root / BOOK_HTML).read_bytes():
        raise ValueError(f"{BOOK_HTML} does not reference release {tag}")
    with zipfile.ZipFile(root / BOOK_SOURCE) as source:
        files = {item.filename for item in source.infolist() if item.file_size}
        missing = BOOK_INPUTS - files
        if missing or len(files) != len(source.infolist()) or source.testzip():
            raise ValueError(f"invalid {BOOK_SOURCE} or missing inputs: {sorted(missing)}")
        if link + b"}" not in source.read("book.tex"):
            raise ValueError(f"book.tex does not reference release {tag}")


def sources(tag):
    files = output("git", "ls-files", "--", *SOURCE_PATHS).splitlines()
    required = {*BOOK_FILES, GUIDE, NOTEBOOK, "examples/usage/examples.py", "examples/usage/main.rs",
                "examples/usage/README.md", "examples/sweep.py", "examples/native_optimizer.py"}
    if not required.issubset(files):
        raise ValueError(f"missing tracked release files: {sorted(required.difference(files))}")
    for name in files:
        path = ROOT / name
        if path.is_symlink() or not path.is_file() or not path.resolve().is_relative_to(ROOT):
            raise ValueError(f"invalid release source {name}")
    verify_book(ROOT, tag)
    return files


def verify_sources(root, files):
    for name in files:
        path = root / name
        if not path.is_file() or path.read_bytes() != (ROOT / name).read_bytes():
            raise ValueError(f"missing or changed file in extracted archive: {name}")


def companion_copies(tag):
    return {
        f"rumbal-{tag}-guide.html": GUIDE,
        f"rumbal-{tag}.ipynb": NOTEBOOK,
        f"rumbal-{tag}-book.pdf": BOOK_PDF,
        f"rumbal-{tag}-book.html": BOOK_HTML,
        f"rumbal-{tag}-book-source.zip": BOOK_SOURCE,
    }


def companion_names(tag):
    return (f"rumbal-{tag}-examples.zip", *companion_copies(tag))


def companions(folder, tag):
    """Build the same platform-independent downloads once per release."""
    folder.mkdir(parents=True, exist_ok=True)
    bundle = companion_names(tag)[0]
    copies = companion_copies(tag)
    files = sources(tag)
    prefix = Path(bundle).stem
    with zipfile.ZipFile(folder / bundle, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for name in files:
            archive.write(ROOT / name, f"{prefix}/{name}")
        archive.write(ROOT / "docs/releases.md", f"{prefix}/README.md")
    with tempfile.TemporaryDirectory() as tmp:
        shutil.unpack_archive(folder / bundle, tmp)
        verify_sources(Path(tmp) / prefix, files)
    for name, source in copies.items():
        shutil.copyfile(ROOT / source, folder / name)
    print("Verified", bundle, "and copied", *copies)


def validate_tag(tag, version):
    match = re.fullmatch(r"v(0|[1-9][0-9]*)(?:\.(?:0|[1-9][0-9]*)){2}(-rc\.[1-9][0-9]*)?", tag)
    if not match or tag != "v" + version:
        raise ValueError(f"expected a vX.Y.Z or vX.Y.Z-rc.N tag matching Cargo.toml (v{version})")
    if match[1] != "0" and not match[2]:
        raise ValueError("stable production releases are blocked pending independent qualification")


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


def audit(root, save):
    """Repeat the source-independent audit before and after archiving."""
    for script, name in (("audit.py", "qualification.json"), ("native.py", "native-verification.json")):
        command = [sys.executable, "-I", "-B", "-S", "-X", "utf8",
                   str(root / "bench/qualification" / script), "--root", str(root)]
        if script == "audit.py":
            command.append("--require-all")
        with tempfile.TemporaryDirectory() as temp:
            report = Path(temp) / name
            run = subprocess.run([*command, "--output", str(report)], cwd=root, check=False)
            if run.returncode:
                if report.exists():
                    data = json.loads(report.read_bytes())
                    print(data.get("error"), [c.get("file") for c in data.get("cases", [])
                                              if c["verification"] != "passed"])
                run.check_returncode()
            value = report.read_bytes()
            if save:
                (root / name).write_bytes(value)
            elif (root / name).read_bytes() != value:
                raise ValueError(f"archive replay differs from {name}")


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
        adapter = exe.replace("rumbal", "rumbal-darcy")
        shutil.copy2(ROOT / "target/release" / adapter, root / "bin" / adapter)
        files = sources(tag)
        for path in files:
            (root / path).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(ROOT / path, root / path)
        shutil.copyfile(ROOT / "docs/releases.md", root / "README.md")
        meta = dict(tag=tag, commit=output("git", "rev-parse", "HEAD"), target=target, rustc=rustc,
                    darcy_commit=json.loads((root / "native/darcy-pin.json").read_text())["commit"])
        (root / "build.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
        audit(root, save=True)
        archive = shutil.make_archive(str(Path(temp) / name), "zip" if fmt == "zip" else "gztar",
                                      root_dir=temp, base_dir=name)
        extracted = Path(temp) / "check"
        shutil.unpack_archive(archive, extracted)
        verify_sources(extracted / name, files)
        smoke_test(extracted / name, exe, tag)
        check_examples(extracted / name)
        audit(extracted / name, save=False)
        result = DIST / Path(archive).name
        shutil.copyfile(archive, result)
        print(result)


def checksums(folder, tag):
    archives = [f"rumbal-{tag}-{target}.{ext}" for target, ext in TARGETS.items()]
    expected = sorted([*archives, *companion_names(tag)])
    if sorted(p.name for p in folder.iterdir()) != expected:
        raise ValueError("expected three platform archives, examples ZIP, guide, notebook "
                         "and all three book downloads")
    copies = companion_copies(tag)
    lines = []
    for name in expected:
        path = folder / name
        if path.is_symlink() or not path.is_file() or not path.stat().st_size:
            raise ValueError(f"invalid release asset {name}")
        data = path.read_bytes()
        if name in copies and data != (ROOT / copies[name]).read_bytes():
            raise ValueError(f"release asset differs from tested file: {name}")
        lines.append(hashlib.sha256(data).hexdigest() + "  " + name + "\n")
    (folder / "SHA256SUMS").write_bytes("".join(lines).encode("ascii"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("check", "package", "companions", "checksums"))
    command = parser.parse_args().command
    tag = release_tag()
    if command == "check":
        check_remote(os.environ["GITHUB_REPOSITORY"], os.environ["GITHUB_SHA"], tag)
    elif command == "package":
        package(tag)
    elif command == "companions":
        companions(DIST, tag)
    else:
        checksums(DIST, tag)
