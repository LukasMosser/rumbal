# Rumbal worked examples

[Interactive guide](index.html) · [Jupyter notebook](Rumbal.ipynb) · [Python runner](examples.py) · [Rust example](main.rs)

Starting with v1.0.0-rc.2, each [platform archive](https://github.com/LukasMosser/rumbal/releases) includes this walkthrough and both CPU executables. Extract the archive and open `examples/usage/index.html` in a browser. The guide works offline. Expand each case to inspect the original input and the full CPU report. Model notes link to the matching release tag.

Starting with v1.0.0-rc.3, the same archive includes [The Little Book of Multiphase Flow](../../book/book.pdf), its [interactive edition](../../book/index.html) and the [LaTeX source](../../book/source.zip). Section 7.2 compares the two separator pressure schedules in `production`.

## Choose a starting point

| Question | Examples |
| --- | --- |
| How much gas is in place and how does pressure change? | `gas`, `gas_history` |
| How do withdrawals, injection, tank communication and water influx affect the balance? | `oil_balance`, `black_oil`, `connected_black_oil` |
| How do phase behavior, heat transfer and backpressure affect a well? | `lift`, `well`, `multiphase_lift`, `thermal_lift`, `completion_rates` |
| How do wells share a manifold, separator and surface equipment? | `network`, `gathering`, `surface`, `production` |
| How is injected water divided between completions? | `vertical_flood` |
| How do data and uncertainty change a forecast or schedule? | `history_match`, `optimize` |

In `production`, the scheduled separator pressure rises from 3 to 5 MPa on days 4–6. Holding it at 3 MPa increases cumulative oil export from 557.34 to 586.82 Sm³ in eight days. These are synthetic examples. Independent field qualification remains open.

## Run from an extracted platform archive

Use Python 3.10 or newer. From the directory containing `build.json`, list the examples, run two cases or run the full suite. On Windows use `python` in place of `python3`.

```sh
python3 examples/usage/examples.py --list
python3 examples/usage/examples.py production vertical_flood
python3 examples/usage/examples.py
```

The runner uses the standard library and the bundled Python package. To explore interactively, open `examples/usage/Rumbal.ipynb` in Jupyter with a Python kernel. Run the setup cell first, then choose any example or run all cells.

If you downloaded the notebook or script separately, set `RUMBAL_ROOT` to the absolute path of the extracted archive or matching checkout before launching Jupyter or Python. This also works for the standalone walkthrough from a [Verify run](https://github.com/LukasMosser/rumbal/actions/workflows/verify.yml), which contains no solver binaries and expires after seven days.

## Run from the examples ZIP or a source checkout

The release asset ending in `-examples.zip` contains source code and inputs without prebuilt executables. Build both executables from the extracted folder or repository root using stable Rust. Then use the Python commands above. Only `vertical_flood` among the 17 cases requires the native CPU binary.

```sh
cargo build --release --locked
cargo build --release --locked --manifest-path native/Cargo.toml --target-dir target
```

## Explore additional examples

With Rust installed, run `cargo run --release --locked --example usage` from either archive or a checkout. The separator sweep and waterflood optimizer work with the two CPU binaries. The replay adapters require a separate build of standalone Darcy. CUDA requires the toolkit and a compatible NVIDIA host. See the guide’s **Rust, replay and CUDA** section for commands.

The three drivers under `native/examples` need separate benchmark inputs. The [SPE1](../../docs/spe1-native.md) and [SPE9](../../docs/spe9-native.md) chapters describe the decks, reference data and timestep schedules.

## Reproduce the CI checks

Edit [examples.py](examples.py) to change a demonstration, [main.rs](main.rs) to change the Rust example, or [guide.html.in](guide.html.in) to change the page. From the checkout root, with both binaries built, run `python3 examples/usage/build.py` to regenerate the notebook and HTML. Review any changed results before committing them.

```sh
python3 examples/usage/build.py --check
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r .github/scripts/requirements.txt
python .github/scripts/check_notebook.py
python .github/scripts/check_guide.py
```

The last command uses a local Google Chrome installation. On Windows, use `.venv\Scripts\Activate.ps1` to activate the environment in PowerShell.

- Linux, macOS and Windows run every example, compare both CLI operations with their Python equivalents, check Rust cumulative oil against the CLI at every step, and check the saved notebook and HTML. Summaries and snippets must match exactly. Full JSON reports allow floating-point differences of 1e-9 relative or 1e-7 absolute in the reported units. The separate numerical qualification checks retain their own limits.
- Linux executes the saved notebook in a fresh kernel and compares every cell’s output. Headless Chrome tests the offline guide at desktop and mobile widths, including the chart, navigation, reports and copy controls.
- The native job runs the waterflood optimizer and both replay adapters with the pinned CPU solver. The CUDA commands are for a compatible NVIDIA host. Hosted CI uses CPU for these examples.
