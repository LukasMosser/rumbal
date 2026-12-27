# Rumbal

**Production systems as code.** Describe a reservoir, wells, gathering lines and operating schedule in a versioned JSON file. Run it through a Rust library, a command line or a Python script. The same numerical code serves all three.

**v1.0.0-rc.3 is a release candidate for independent review.** It is experimental. [Reproduce the verification manifests](docs/qualification.md) before evaluating a use case. Stable v1.0 publication is blocked pending independent review and field evidence. The main package includes fifteen runnable models. The [native Darcy adapter](docs/native.md) adds CPU and CUDA forecasts with multi-completion wells and injectors. The [laboratory checks](docs/validation-data.md) are preliminary. Field validation and production qualification remain open.

[Open a request](https://github.com/LukasMosser/rumbal/issues/new/choose) · [Triage and Codex](docs/automation.md) · [Contribute](CONTRIBUTING.md) · [CI runs](https://github.com/LukasMosser/rumbal/actions/workflows/verify.yml) · [Releases](docs/releases.md)

## The Little Book of Multiphase Flow

[Read the pocket PDF](book/book.pdf) · [Download the interactive book](book/index.html) · [Download the LaTeX source and figures](book/source.zip)

Follow the equations from material balance to a coupled forecast. In Section 7.2, change the day in the offline reader to see how raising separator pressure affects both wells. The [book build guide](book/README.md) covers editing the manuscript, rebuilding the figures and testing the reader.

## Explore 17 worked examples

The [rc.3 downloads](https://github.com/LukasMosser/rumbal/releases/tag/v1.0.0-rc.3) include the full walkthrough in every platform archive. Extract one and run `python3 examples/usage/examples.py` from its root. The guide, notebook and examples ZIP are also available separately.

Open the [Jupyter notebook](examples/usage/Rumbal.ipynb) on GitHub or download the [interactive guide](examples/usage/index.html) and open it locally. The guide works offline and includes the input files, commands, Python code and full CPU reports. Start with `production` to see how separator pressure affects oil export, then run `vertical_flood` to inspect individual Darcy completions.

The [walkthrough](examples/usage/README.md) covers setup, the [Python runner](examples/usage/examples.py), the [Rust example](examples/usage/main.rs) and the CI checks. From the repository root, run

```sh
cargo build --release --locked
cargo build --release --locked --manifest-path native/Cargo.toml --target-dir target
python3 examples/usage/examples.py production vertical_flood
cargo run --release --locked --example usage
```

## Run a native Darcy forecast

Build with the pinned Darcy solver included in the source tree and run

```sh
cargo build --release --locked --manifest-path native/Cargo.toml --target-dir target
export RUMBAL_DARCY_BIN="$PWD/target/release/rumbal-darcy"
base=bench/native/cases/vertical_flood
"$RUMBAL_DARCY_BIN" run "$base.json" "$base.DATA" --backend cpu > target/vertical_flood.json
python3 bench/native/report.py
python3 bench/spe9/report.py
```

This [two-layer example](bench/native/cases/vertical_flood.json) switches a water injector from a rate target to fixed pressure and then to a pressure-limited rate. Darcy returns oil, water and gas rates and volumes for each well and completion. Rumbal matches producer bottomhole pressures to the surface network before accepting each step. On a CUDA host, append `--features cuda` to the build and use `--backend cuda` to run. See the [Rust and Python interfaces](docs/native.md).

Open `target/native-comparison.html` for the recorded [17 integrated cases](docs/native-verification.md) and [H100 comparison](bench/native/results/cuda.json). The report works offline without either simulator. The [SPE1](docs/spe1-native.md) comparison uses saved OPM Flow histories.

Open `target/spe9.html` to inspect [SPE9 on CPU, CUDA and OPM Flow](docs/spe9-native.md). The 900-day run compares all 93 accepted intervals and 80 completions. With matched timesteps and corrected water-zone pressures and wellbore heads, day-10 injection agrees within 0.001 STB/day. The report also shows where producers differ during the rate cutback.

## Calculate a thermal traverse

Run `rumbal run examples/thermal_lift.json` to calculate a [temperature and pressure profile](docs/traverse.md) with heat exchange and gas slip. The [measurement comparisons](docs/validation-data.md) show why the flow pattern has to be chosen with care. The [Volve field study](bench/volve/README.md) uses daily production, injection and flowing pressures to test a one-tank approximation and compare pressure predictions on five wells.

[Volve in four compartments](bench/volve/connected.md) adds the completion maps, communication between tanks and two surveyed well profiles. Run `python3 -m bench.volve.study --download` after the release build to produce an offline interactive analysis and a timestep comparison with the pinned Darcy CPU solver. The [full-grid study](bench/volve/local.md) adds grid-based upscaling and a joint liquid-rate fit. The [oil entry report](bench/volve/oil-entry.md) compares Darcy CPU, Apple Metal and OPM Flow on 20 matched timesteps and documents the remaining saturation discrepancy.

## Forecast multiphase production

```sh
cargo build --locked --release
target/release/rumbal validate examples/production.json
target/release/rumbal run examples/production.json > target/production.json
python3 bench/production/compare.py --saved
python3 bench/production/report.py --results target/production-results
```

The [eight-day example](examples/production.json) connects three black-oil tanks to two wells, a common manifold and a separator. Raising separator pressure from 3 to 5 MPa on day four raises P1 bottomhole pressure from 4.76 to 6.68 MPa. Field oil production falls from 74.61 to 63.46 standard m³/day. The [integrated solver](docs/production.md) recomputes reservoir inflow, phase behavior and lift together at each step.

Open `target/production-comparison.html` to compare pressure, saturations, component rates and balances at any endpoint. The [integrated verification suite](docs/production-verification.md) covers ten cases and 51 timesteps. Use `--saved` to replay the recorded Darcy observations, or set `DARCY_BIN` and omit that flag to solve both sides afresh.

## Simulate communicating tanks and aquifers

```sh
cargo build --locked --release
target/release/rumbal run examples/connected_black_oil.json
target/release/rumbal run bench/connected/cases/aquifer_support.json
python3 bench/connected/report.py
```

The [first example](examples/connected_black_oil.json) produces from the west tank for five days, then shuts the well. A finite aquifer recharges the east tank. The second example uses an explicit water-filled cell connected to two three-phase tanks. Read the [derivation and interface](docs/connected.md) to define a new graph.

Open `target/connected-comparison.html` to compare either solver at any step, tank or connection. All **93 timesteps across 11 paired Darcy grids** passed, with 268 cell and 185 connection observations. The [reproduction notes](docs/connected-verification.md) explain how to repeat the live runs and distinguish reconstructed cell balances from native field diagnostics.

## Simulate a black-oil tank

```sh
cargo build --locked --release
target/release/rumbal run examples/black_oil.json
target/release/rumbal run bench/tank/cases/redissolution.json
python3 bench/tank/report.py
```

The [black-oil solver](docs/tank.md) computes pressure, phase saturations and component inventories together. The first example predicts a pressure of **15 MPa** after ten days of prescribed transfers. The second solves an oil-rate-controlled producer with water injection. Free gas appears on day 3 and dissolves again on day 7.

Open `target/tank-comparison.html` to inspect the [saved single-cell results](bench/tank/results/timesteps.csv). Select a case, quantity and timestep to compare Rumbal and Darcy side by side. All **93 steps in 13 pairs** passed the [verification limits](docs/tank-verification.md). The maximum pressure difference was 0.00104 Pa. The maximum absolute saturation difference was 5.12 × 10⁻¹¹. Rebuild the comparison from native Darcy decks with the commands in the verification notes.

## Run a single-liquid field example

With stable Rust and Cargo, run these commands from the repository root.

```sh
cargo build --locked --release
target/release/rumbal validate examples/network.json
target/release/rumbal run examples/network.json
```

The [seven-day case](examples/network.json) has two tanks communicating across a fault. Each produces through a well into one manifold. The field raises separator pressure for two days, then restores it and injects liquid into the east tank.

```text
  West tank  <-- fault -->  East tank
      |                         |
      W1                        E1
      |                         |
      +------> Manifold <-------+
                   |
                Trunk
                   |
               Separator
```

At day seven the two tanks have released about **6,997.901 m³**. Another **864 m³** entered through injection. The separator received **7,861.901 m³**. Each report includes pressures, rates, cumulative volumes and the closure error. The [verification guide](docs/verification.md) shows why a small error in this sum cannot tell you whether daily timesteps are fine enough.

For a local guide with typeset equations, run `python3 docs/build_guide.py` with Pandoc installed. The generated `target/guide.html` uses native MathML and needs no network connection to read.

## Choose a calculation

| Case `kind` | Given | Calculated | Derivation |
|---|---|---|---|
| [`gas`](examples/gas.json) | Initial dry gas volume and pressure, withdrawals, ideal or tabulated Z | Equilibrium pressure, remaining gas and closure | [Gas conservation](docs/gas.md) |
| [`gas_history`](examples/gas_history.json) | Pressure and cumulative volume history | Original gas in place from a p/Z fit, RMSE and residuals | [Regression](docs/gas.md#inventory-from-surveys) |
| [`oil_balance`](examples/oil_balance.json) | Oil, water and gas histories, pore volume, survey PVT and influx | Volume discrepancy by two calculations, drive contributions | [Oil audit](docs/oil-balance.md) |
| [`black_oil`](examples/black_oil.json) | Rock and fluid tables, initial state, transfer or producer schedule | Pressure, saturations, Rs, Rv, BHP, inventories, step and cumulative balances | [Black-oil tank](docs/tank.md) |
| [`connected_black_oil`](examples/connected_black_oil.json) | Tank graph, depths, fluid tables, well schedule and optional aquifers | Tank states, signed component transfers, aquifer histories and field closure | [Connected tanks](docs/connected.md) |
| [`lift`](examples/lift.json) | Liquid properties, tubing geometry, signed rate, outlet pressure | Inlet pressure, friction, head and derivative | [Momentum balance](docs/liquid.md) |
| [`well`](examples/well.json) | Reservoir and outlet pressures, productivity, liquid and tubing | Flowing rate, BHP or shut-in state | [Nodal analysis](docs/liquid.md#3-nodal-analysis) |
| [`network`](examples/network.json) | Liquid, tank storage, connections, wells, pipes and optional schedule | Steady state or implicit forecast with shared backpressure | [Network equations](docs/network.md) |
| [`multiphase_lift`](examples/multiphase_lift.json) | Standard component rates, PVT, pipe, outlet pressure | Required inlet pressure, losses, phase split and holdup along the pipe | [Momentum and flash](docs/traverse.md) |
| [`gathering`](examples/gathering.json) | Well streams, gathering tree, separator pressure | Node pressures, link profiles, three separator outlets and conservation checks | [Gathering](docs/gathering.md) |
| [`completion_rates`](examples/completion_rates.json) | Completion states, BHPs, connection factors, PVT and relative permeability | Standard component rates per producer | [Completion allocation](docs/darcy-production.md) |
| [`surface`](examples/surface.json) | Streams, directed network, equipment and separator | Node pressures, flows, valve drops, lift and power | [Surface network](docs/surface.md) |
| [`history_match`](examples/history_match.json) | Model, parameter bounds, priors and observations | Fit, residuals, rank, covariance and forecast errors | [History matching](docs/history.md) |
| [`optimize`](examples/optimize.json) | Production schedule choices, ensemble, constraints and values | Feasible schedules, discounted objective and scenario outcomes | [Optimization](docs/integration.md) |
| [`production`](examples/production.json) | Black-oil graph, completions, gathering tree and separator schedule | Coupled tank, aquifer, well and facility trajectories with component balances | [Integrated production](docs/production.md) |

Use `oil_balance` to audit a supplied survey and `black_oil` to predict tank states from tables and controls. Use `network` for a constant-density liquid, or `production` for pressure-dependent black-oil flow through wells and a shared gathering system.

## Script a model

Each case has `schema_version` equal to 1 and a `kind`. Use SI and absolute Pa. Fields ending in `_sm3` are standard component volumes under the same reference conditions for each component, while `_m3` denotes local or equivalent liquid volume. Each model page specifies the basis. No unit inference takes place.

### Command line

```sh
echo '{"schema_version":1,"kind":"gas","initial_pressure_pa":20000000,"initial_gas_sm3":100000000,"z":{"model":"ideal"},"cumulative_production_sm3":[25000000]}' | target/release/rumbal run -
```

This gives 15 MPa. Both `run` and `validate` accept a filename, `-` or omitted input for stdin. Success writes one JSON document to stdout, including schema and engine versions. A rejected input or failed solve returns exit code 2 and a JSON error on stderr. No partial forecast is emitted. Unknown fields are rejected. Validation checks declarations, units as encoded by field names, ranges and topology. The direct inventory and regression models also check feasibility. Validation cannot guarantee that an implicit solve will converge or that the input data are representative.

### Python 3.10+

```sh
export PYTHONPATH=python
export RUMBAL_BIN=target/release/rumbal
python3 examples/sweep.py
```

The [sweep](examples/sweep.py) compares five separator settings at four timestep sizes. The [Python API](python/rumbal/__init__.py) uses only the standard library. It invokes the binary once per call, accepts a dictionary and returns a dictionary. Choose an executable with the `binary=` keyword, `RUMBAL_BIN` or a `rumbal` on PATH, in that order. Model errors raise `RumbalError`.

```python
import json
from pathlib import Path
import rumbal

case = json.loads(Path("examples/well.json").read_text())
rumbal.validate(case)
for mpa in (2, 5, 9):
    result = rumbal.run({**case, "outlet_pressure_pa": mpa * 1e6})
    print(mpa, result["flowing"], result["rate_m3_s"] * 86400)
```

### Rust

Depend on this crate by path. Construct a model directly or deserialize a `rumbal::Case` with `serde_json`. Each model has `validate()` and `run()`. The [library](src/lib.rs) returns typed results and does no file I/O. The following example runs a sensitivity calculation in memory.

```rust
let rumbal::Case::Well(mut well) = model else { unreachable!() };
well.outlet_pressure_pa = 5e6;
let daily_m3 = well.run()?.rate_m3_s * 86400.0;
```

Here `model` is a decoded case. The crate documentation includes a complete tested example. Run `cargo doc --no-deps --locked` to build the API reference.

## Couple to Darcy

The [native driver](docs/native.md) keeps one reservoir session for the forecast. The two command-line replay experiments below remain available for regression tests with a standalone Darcy executable.

The [multiphase driver](docs/darcy-production.md) runs Darcy for the reservoir and Rumbal for the same wells, flowlines and separator as in the tank forecast. With the Python environment above and a compatible Darcy CPU executable, run

```sh
cargo build --release --locked --manifest-path native/vendor/darcy/Cargo.toml --bin darcy --target-dir target/darcy
export DARCY_BIN=target/darcy/release/darcy
base=bench/production/cases/shared_manifold
python3 -m rumbal.production "$base.json" "$base.DATA.in" > target/darcy-production.json
python3 bench/production/compare.py
python3 bench/production/report.py --results target/production-results
```

Darcy supplies field totals. For multiple producers the driver reconstructs per-well rates from the reported block states, then checks their sum against the native rates. This requires a single open completion per producer at the block datum. The driver replays accepted controls for every trial, so its cost grows quadratically with the number of timesteps.

[The single-liquid benchmark](docs/darcy.md) solves a one-day, one-cell dead-oil case by iterating on bottomhole pressure. Darcy owns the completion and reservoir. Rumbal supplies the hydraulic pressure required at that same depth. With the pinned Darcy CPU build, use the Python environment above and run

```sh
cargo build --release --locked --manifest-path native/vendor/darcy/Cargo.toml --bin darcy --target-dir target/darcy
export DARCY_BIN=target/darcy/release/darcy
python3 -m rumbal.darcy examples/darcy/dead_oil.DATA.in
```

The driver starts a fresh Darcy trial for every pressure. This tests two-way feedback without modifying Darcy or counting rejected trials as production.

## Verify and extend

```sh
cargo fmt --check
cargo clippy --all-targets --locked -- -D warnings
cargo test --locked
cargo build --release --locked
PYTHONPATH=python RUMBAL_BIN=target/release/rumbal python3 -m unittest discover -s tests -v
```

With `RUMBAL_BIN` set, the tests compare fresh simulations to saved Darcy histories. Set `DARCY_BIN` for live CLI replay and `RUMBAL_DARCY_BIN` for live native forecasts. Run `python3 bench/native/compare.py` to regenerate the paired tables. Check the generated inputs with `python3 bench/tank/cases.py --check`, `python3 bench/connected/cases.py --check`, `python3 bench/production/cases.py --check` and `python3 bench/native/cases.py --check`.

1. [Verification and validation](docs/verification.md) explains the analytical tests, tolerances, timestep study and remaining evidence needed for field use.
2. [Black-oil tanks and aquifers](docs/black-oil.md) derives component storage, phase switching, inter-tank flux, the classical oil equation and aquifer response.
3. [Multiphase wells and facilities](docs/multiphase.md) derives inflow, momentum and energy equations and specifies closures, controls and test cases.
4. [Integrated modeling and optimization](docs/integration.md) specifies how to exchange trial states with Darcy, check sensitivities, calibrate inputs and optimize controls.

The last three documents include proposed models. The calculation table and the Darcy experiments describe the current executable scope.
