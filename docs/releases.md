# Rumbal releases

Each release contains the standalone CLI, its Python interface and runnable examples. Choose the archive for your operating system and CPU. The optional native Darcy executable and CUDA solver require a separate build. The simulator is experimental and field qualification remains open.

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

## Prepare a release from a checkout

1. Update the standalone package version in `Cargo.toml` and refresh its `Cargo.lock` with `cargo build --release`. When the adjacent Darcy checkout is available, also refresh the dependent lockfile with `cargo check --manifest-path native/Cargo.toml`. Review the changes and merge them into `main`.
2. Wait for the **Verify** push run on that exact commit to succeed. The release workflow checks the latest matching run before building and again before handing off the archives. Pushes and pull requests never publish releases.
3. As the private repository owner, open **Actions → Release → Run workflow** on `main`. Set `tag` to the exact stable version, for example `v0.1.0`. Leave `publish` off for a rehearsal. Download the resulting `release-<attempt>` artifact within 14 days to inspect the three builds and their checksums.
4. To publish, first confirm that `main` still points at the reviewed commit. Start a new run with the same tag and **publish** selected. This builds and tests fresh archives and creates a private GitHub Release with automatically grouped notes. Nothing goes to crates.io or PyPI.

For example, this command runs a rehearsal using the GitHub CLI. Replace the example version with the current package version.

```sh
gh workflow run release.yml --ref main -f tag=v0.1.0 -f publish=false
```

To test locally on a supported host, run `cargo build --locked --release` followed by `python3 .github/scripts/release.py package`. The packager extracts the archive in a temporary directory, verifies the binary version and runs the supplied black-oil case through Python. Its final pressure must be within one pascal of 15 MPa.

## Recovery

If verification or packaging fails before tagging, fix the cause and rerun **all jobs**. Artifacts are scoped to the run attempt to prevent mixing builds. If publication fails after GitHub creates the tag, inspect its commit, any draft release and the original run’s verified files. Finish publication manually only after confirming the commit and all checksums. The workflow refuses to reuse or move a tag. Correct a published defect with a new patch version.
