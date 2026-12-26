# Rumbal releases

Each release contains the standalone CLI, its Python interface and runnable examples. Choose the archive for your operating system and CPU. Starting with v1.0.0-rc.1 archives also include the native Darcy CPU executable and an integrated example. CUDA requires a source build with the feature enabled. The simulator is experimental and field qualification remains open.

| Archive suffix | Platform |
|---|---|
| `x86_64-unknown-linux-gnu.tar.gz` | Linux x86-64, built on Ubuntu 24.04 |
| `aarch64-apple-darwin.tar.gz` | macOS on Apple silicon |
| `x86_64-pc-windows-msvc.zip` | Windows x86-64 |

Download your chosen files and `SHA256SUMS` from the same private GitHub Release. Compare each matching line with the digest from `sha256sum FILE` on Linux, `shasum -a 256 FILE` on macOS or `Get-FileHash FILE -Algorithm SHA256` in PowerShell. This checks file integrity. No third-party signing or notarization is configured.

## Choose a walkthrough download

Starting with v1.0.0-rc.2, **each platform archive contains everything needed to run the 17 Python examples** with Python 3.10 or later. Extract the archive and open `examples/usage/index.html` in a browser or `examples/usage/Rumbal.ipynb` in Jupyter. Run the setup cell before any individual case. The walkthrough README describes the optional Rust examples, the Darcy replay adapters and their build requirements.

Starting with v1.0.0-rc.3, all three editions of *The Little Book of Multiphase Flow* are also in the `book/` directory of each platform archive and the examples ZIP.

| Separate download | How to use it |
| --- | --- |
| `-book.pdf` | Read the pocket edition. Tap the page number to return to the contents. |
| `-book.html` | Download and open locally for both interactive experiments. |
| `-book-source.zip` | Extract the full LaTeX project, fonts and figures. Follow `README.txt` to compile it. |
| `-guide.html` | Open locally to explore the inputs, full CPU reports, code and production chart offline. |
| `.ipynb` | Set `RUMBAL_ROOT` to the absolute path of the matching extracted platform archive or built checkout before starting Jupyter. |
| `-examples.zip` | Extract the examples, inputs and solver sources. Follow `examples/usage/README.md` to build the two executables with Cargo. This ZIP contains no prebuilt binaries. |

## Run an extracted archive

Extract the archive and enter its top-level directory. Check `build.json` for the source commit, version, target and compiler. The Python wrapper needs Python 3.10 or newer and uses the bundled CLI for all calculations.

On Linux or macOS, run

```sh
bin/rumbal --version
python3 examples/usage/examples.py production vertical_flood
python3 examples/usage/examples.py
bin/rumbal run examples/black_oil.json
PYTHONPATH=python RUMBAL_BIN="$PWD/bin/rumbal" python3 examples/sweep.py
```

In Windows PowerShell, run

```powershell
.\bin\rumbal.exe --version
python examples\usage\examples.py production vertical_flood
python examples\usage\examples.py
.\bin\rumbal.exe run examples\black_oil.json
$env:PYTHONPATH = "$PWD\python"
$env:RUMBAL_BIN = "$PWD\bin\rumbal.exe"
python examples\sweep.py
```

## Review a release candidate

The candidate ships both CPU executables, `build.json`, `qualification.json` and
`native-verification.json`. The review guide in `docs/qualification.md` describes
the numerical checks, their limitations and independent evidence still needed.
When reading this file under `docs/`, use the sibling `qualification.md`.
From the extracted directory run

```sh
bin/rumbal-darcy --version
bin/rumbal-darcy run bench/native/cases/vertical_flood.json bench/native/cases/vertical_flood.DATA --backend cpu
python3 bench/qualification/audit.py --require-all --output replay.json
python3 bench/qualification/native.py --root . --output native-replay.json
```

Use `python` and `.\bin\rumbal-darcy.exe` in Windows PowerShell.
The package carries the Darcy license in `native/vendor/darcy/LICENSE` and
the source pin in `native/darcy-pin.json`. Links to full test suites,
other benchmarks and build scripts refer to the matching source checkout.
The numerical manifests stay separate from any independent sign-off.

## Prepare a release from a checkout

1. Update the standalone package version in `Cargo.toml` and refresh its `Cargo.lock` with `cargo build --release`. Update the version in `native/Cargo.toml` too and refresh its lockfile with `cargo check --manifest-path native/Cargo.toml`. Build both release binaries, regenerate the versioned walkthrough with `python3 examples/usage/build.py`, regenerate [the book](../book/README.md) with `python3 book/build.py --update`, review the changes and merge them into `main`.
2. Wait for the **Verify** push run on that exact commit to succeed. The release workflow checks the latest matching run before building and again before handing off the archives. Pushes and pull requests never publish releases.
3. As the private repository owner, open **Actions → Release → Run workflow** on `main`. Set `tag` to the exact version, for example `v1.0.0-rc.3`. The workflow publishes candidates as prereleases. Stable major versions from 1 onward are blocked pending an independently reviewed change with qualification evidence. Leave `publish` off for a rehearsal. Download the resulting `release-<attempt>` artifact within 14 days to inspect the three builds, companion downloads and their checksums.
4. To publish, first confirm that `main` still points at the reviewed commit. Start a new run with the same tag and **publish** selected. This builds and tests fresh archives and creates a private GitHub Release with automatically grouped notes. Nothing goes to crates.io or PyPI.

For example, this command runs a rehearsal using the GitHub CLI. Replace the example version with the current package version.

```sh
gh workflow run release.yml --ref main -f tag=v1.0.0-rc.3 -f publish=false
```

To test locally on a supported host, run both release builds, `python3 book/build.py --check`, `python3 .github/scripts/check_book.py target/book/index.html`, `python3 examples/usage/build.py --check`, `python3 .github/scripts/release.py package` and `python3 .github/scripts/release.py companions`. The packager extracts each archive and compares its sources with the checkout. For the platform packages it also verifies the binary version, runs both audits, compares the 17 Python results with the notebook and exercises the separator sweep and CPU optimizer. The black-oil final pressure must be within one pascal of 15 MPa. Release assembly requires all nine downloads before generating checksums.

## Recovery

If verification or packaging fails before tagging, fix the cause and rerun **all jobs**. Artifacts are scoped to the run attempt to prevent mixing builds. If publication fails after GitHub creates the tag, inspect its commit, any draft release and the original run’s verified files. Finish publication manually only after confirming the commit and all checksums. The workflow refuses to reuse or move a tag. Correct a published defect with a new patch version.
