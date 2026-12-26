# Rumbal worked examples

[Interactive guide](index.html) · [Jupyter notebook](Rumbal.ipynb) · [Python runner](examples.py) · [Rust example](main.rs)

Download `index.html` from GitHub and open it in a browser. The guide works offline without installing Rumbal. Expand each case to inspect the original input and the full CPU report. The model notes link to the repository. You can also download the `worked-examples` artifact from a successful [Verify run](https://github.com/LukasMosser/rumbal/actions/workflows/verify.yml) for seven days.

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

## Run the examples

Use stable Rust and Python 3.10 or newer. Run these commands from the repository root. Only `vertical_flood` requires the native CPU binary.

```sh
cargo build --release --locked
cargo build --release --locked --manifest-path native/Cargo.toml --target-dir target
python3 examples/usage/examples.py --list
python3 examples/usage/examples.py production vertical_flood
python3 examples/usage/examples.py
cargo run --release --locked --example usage
```

The Python runner uses only the standard library and the local Rumbal package. Open `Rumbal.ipynb` in a Jupyter environment with a Python kernel. Run the setup cell first, then choose any example or run all cells.

With a downloaded walkthrough, set `RUMBAL_ROOT` to the absolute path of a matching checkout or extracted CPU release that contains both executables. Then run `python3 examples.py` in the download directory or open the notebook there. The Rust, replay and CUDA instructions require the source checkout. The download contains no solver binaries.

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
