# Rumbal releases

Each release contains the standalone CLI, its Python interface and runnable examples. Choose the archive for your operating system and CPU. Starting with v1.0.0-rc.1 archives also include the native Darcy CPU executable and an integrated example. CUDA requires a source build with the feature enabled. The simulator is experimental and field qualification remains open.

| Archive suffix | Platform |
|---|---|
| `x86_64-unknown-linux-gnu.tar.gz` | Linux x86-64, built on Ubuntu 24.04 |
| `aarch64-apple-darwin.tar.gz` | macOS on Apple silicon |
| `x86_64-pc-windows-msvc.zip` | Windows x86-64 |

Download the archive and `SHA256SUMS` from the same private GitHub Release. Compare the matching line with the digest from `sha256sum FILE` on Linux, `shasum -a 256 FILE` on macOS or `Get-FileHash FILE -Algorithm SHA256` in PowerShell. This checks file integrity. No third-party signing or notarization is configured.

## Run an extracted archive

Extract the archive and enter its top-level directory. Check `build.json` for the source commit, version, target and compiler. The Python wrapper needs Python 3.10 or newer and uses the bundled CLI for all calculations.

On Linux or macOS, run

```sh
bin/rumbal --version
bin/rumbal run examples/black_oil.json
PYTHONPATH=python RUMBAL_BIN="$PWD/bin/rumbal" python3 examples/sweep.py
```

In Windows PowerShell, run

```powershell
.\bin\rumbal.exe --version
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

1. Update the standalone package version in `Cargo.toml` and refresh its `Cargo.lock` with `cargo build --release`. Update the version in `native/Cargo.toml` too and refresh its lockfile with `cargo check --manifest-path native/Cargo.toml`. Review the changes and merge them into `main`.
2. Wait for the **Verify** push run on that exact commit to succeed. The release workflow checks the latest matching run before building and again before handing off the archives. Pushes and pull requests never publish releases.
3. As the private repository owner, open **Actions → Release → Run workflow** on `main`. Set `tag` to the exact version, for example `v1.0.0-rc.1`. The workflow publishes candidates as prereleases. Stable major versions from 1 onward are blocked pending an independently reviewed change with qualification evidence. Leave `publish` off for a rehearsal. Download the resulting `release-<attempt>` artifact within 14 days to inspect the three builds and their checksums.
4. To publish, first confirm that `main` still points at the reviewed commit. Start a new run with the same tag and **publish** selected. This builds and tests fresh archives and creates a private GitHub Release with automatically grouped notes. Nothing goes to crates.io or PyPI.

For example, this command runs a rehearsal using the GitHub CLI. Replace the example version with the current package version.

```sh
gh workflow run release.yml --ref main -f tag=v1.0.0-rc.1 -f publish=false
```

To test locally on a supported host, run `cargo build --locked --release` and `cargo build --release --locked --manifest-path native/Cargo.toml --target-dir target` followed by `python3 .github/scripts/release.py package`. The packager extracts the archive in a temporary directory, verifies the binary version and runs the supplied black-oil case through Python. Its final pressure must be within one pascal of 15 MPa.

## Recovery

If verification or packaging fails before tagging, fix the cause and rerun **all jobs**. Artifacts are scoped to the run attempt to prevent mixing builds. If publication fails after GitHub creates the tag, inspect its commit, any draft release and the original run’s verified files. Finish publication manually only after confirming the commit and all checksums. The workflow refuses to reuse or move a tag. Correct a published defect with a new patch version.
