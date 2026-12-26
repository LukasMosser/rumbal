# Native production with Darcy on CPU and CUDA

Use the [native Rust driver](../native/src/lib.rs) for feedback between a gridded black-oil reservoir, multi-completion wells and a steady surface network. Darcy owns the grid, perforations and controls on the injectors. Rumbal computes the pressure required at each producer datum by the [gathering system](gathering.md). Every pressure trial sees the last accepted reservoir state. Both solvers run inside one process for the whole forecast.

## Run a two-layer waterflood

The source tree includes a [pinned Darcy revision](../native/darcy-pin.json). Run `python3 native/verify_pin.py` to verify its files. The [adapter crate](../native/Cargo.toml) depends on both libraries by path. The main Rumbal package still builds alone. From Rumbal, use

```sh
cargo build --locked --release --manifest-path native/Cargo.toml --target-dir target
export RUMBAL_DARCY_BIN="$PWD/target/release/rumbal-darcy"
base=bench/native/cases/vertical_flood
"$RUMBAL_DARCY_BIN" validate "$base.json" "$base.DATA"
"$RUMBAL_DARCY_BIN" run "$base.json" "$base.DATA" --backend cpu > target/vertical_flood.json
```

The [FIELD deck](../bench/native/cases/vertical_flood.DATA) sets up the reservoir, two layers and well geometry. The [JSON schedule](../bench/native/cases/vertical_flood.json) specifies the surface physics and controls. In the first half day the injector delivers 510 STB/day, split 233.30 and 276.70 between its layers. In the final interval it delivers about 269.07 STB/day against a request of 1,700 because its bottomhole pressure (BHP) reaches 3,500 psia. The balance includes actual delivered volumes.

Use trusted deck paths. Darcy resolves deck includes on disk. Pass `-` for JSON on stdin. The default backend is `cpu`. `validate` reads the deck, checks the mapping and initializes the selected solver. `run` writes one JSON forecast on success. Failures return a nonzero status and a JSON error on stderr. An unsuccessful run does not print a partial forecast.

On a CUDA host with Darcy's CUDA prerequisites, build with the feature and select the GPU explicitly. The CUDA build also supports `--backend cpu`. A missing CUDA build, device or failed device solve returns an error. There is no silent CPU fallback.

```sh
cargo build --locked --release --manifest-path native/Cargo.toml --target-dir target --features cuda
target/release/rumbal-darcy run "$base.json" "$base.DATA" --backend cuda > target/flood-cuda.json
```

## Script the same calculation

Set `PYTHONPATH=python` and `RUMBAL_DARCY_BIN` as above. The [Python interface](../python/rumbal/native.py) launches the executable once per forecast. Change `backend` to `"cuda"` for GPU execution.

```python
import json
from pathlib import Path
from rumbal import native

base = Path("bench/native/cases/vertical_flood")
case = json.loads(base.with_suffix(".json").read_text())
result = native.run(case, base.with_suffix(".DATA"), backend="cpu")
for s in result["states"]:
    w = s["wells"]["IW"]
    rates = [p["rate_sm3_s"]["water"] * 86400 for p in w["completions"]]
    print(s["time_s"] / 86400, w["bhp_pa"] / 1e6, rates, s["step_error_sm3"])
```

For a Rust controller, `case.run(&deck, Backend::Cpu)` runs the whole schedule. Use `start` to choose each next interval in code. One call to `advance` integrates `duration_s / steps` seconds. On failure the controller can revise the interval and retry from the same state.

```rust
use rumbal_darcy::{Backend, Case};

fn forecast(case: &Case, deck: &darcy::deck::Deck) -> Result<(), String> {
    let mut sim = case.start(deck, Backend::Cpu)?;
    for period in &case.schedule {
        for _ in 0..period.steps {
            let s = sim.advance(period)?;
            println!("{} {:?}", s.time_s, s.exported_sm3);
        }
    }
    Ok(())
}
```

The lower-level `sim.current()` is a Darcy step in FIELD units. `advance` and `exported_sm3()` use SI. For a different control algorithm, call `darcy::coupling::Session` directly as in the [SPE1](spe1-native.md) and [SPE9](spe9-native.md) examples. Darcy's `docs/coupling.md` describes the raw FIELD API.

## Model contract

Use `kind: "native_production"` and `schema_version: 1`. The [input types](../native/src/lib.rs) reject unknown fields. Time is in seconds, pressure in absolute Pa, density in kg/m³ and elevation differences in metres. Standard quantities are component volumes at common reference conditions. The [unit conversions](../native/src/units.rs) use 0.158987294928 m³ per STB and 28.316846592 m³ per Mscf.

- Supply `fluid` and `network` as in the [production model](production.md). Align the deck and surface fluid definitions. Standard densities are checked to one part per million. The adapter cannot prove equivalent PVT tables, gas reference conditions or phase behavior.
- The deck defines a fixed initial set of Cartesian FIELD wells, each with one column of completions. Put all control changes in the JSON. Later deck control changes are rejected. The deck timetable is unused. Request one-based active block indices in `blocks`. The inventory always covers the full active grid.
- In `wells` supply every producer once, with `id`, `initial_bhp_pa` and optional `min_bhp_pa`. Its path's total rise to the separator must equal the deck datum depth minus `separator_depth_m` (default zero) to within one micrometre. The datum can differ from the depth of a particular perforation.
- In every `schedule` period give `duration_s`, `steps`, `separator_pressure_pa` and optional `shut_wells` for producers. Specify every injector in `injectors` using its `id` and `control`. Choose `rate` with positive `rate_sm3_s` and `max_bhp_pa`, `bhp` with `pressure_pa`, or `shut`. Injector phase comes from Darcy. Rates are standard water or gas rates. Injection supply and pressure constraints are prescribed at the well, with no upstream injection hydraulics.

## Coupled equations and acceptance

At candidate datum pressures $b$, Darcy solves one fully implicit reservoir step, including injector interference. At perforation $j$ local well pressure is $b+h_j$, using the last accepted column for hydrostatic head. Each segment uses the mean of its two endpoint pressures. A new flowing injector first predicts its column from initial mobilities and the active control as described in the [well tests](native-verification.md). For production the principal phase rates are $q_{\alpha j}=I_j k_{r\alpha,j}[p_j-b-h_j]_+/(\mu_{\alpha,j}B_{\alpha,j})$, with $[x]_+=\max(x,0)$. Convert to standard component streams before mixing,

$$
Q_i=\sum_{j\in i}(q_{oj}+R_{v,j}q_{gj},\ q_{wj},\ q_{gj}+R_{s,j}q_{oj}).
$$

The [injection and column equations](native-verification.md) describe the reverse pressure difference, displacement mobility, rate cap and lagged density. Connections with reversed drawdown close individually. This excludes crossflow. The adapter reads each converged connection directly. Only producer components enter the gathering tree.

The [shared pressure solver](../src/production/matching.rs) recomputes every well and pipe for each finite-difference perturbation and line search. For open producer $i$ with pressure floor $l_i$ the residual is

$$
r_i=b_i-\max\{l_i,P_i(Q(b),p_s)\}.
$$

Here $P_i$ is the pressure required by the network at separator setting $p_s$. A binding floor introduces a pressure restriction. The maximum absolute residual must be at most $10^{-4}$ Pa and link errors at most $10^{-3}$ Pa. Darcy uses cell convergence and material balance tolerances of $10^{-11}$ and linear tolerance $10^{-10}$. These stringent settings target the small verification grids.

A trial is a candidate state plus a read-only step. `evaluate` leaves the accepted clock, state and transfers unchanged. Drop a trial to reject it. `accept` consumes one candidate and invalidates all other trials from that state. CPU trials retain phase state, dissolved gas history and well columns. CUDA runs the three-phase reservoir assembly, well calculation, Newton updates and linear solver on device. Mesh and tables persist. Each checkpoint uses 64 bytes per active cell and 8 per completion on device. The surface solve and pressure iteration stay on the host. Keep few live trials. Neither backend hides intermediate substeps.

The result identifies the backend, `initial` inventory and probes, and one `states` entry per accepted interval. Read `wells[id]` for reservoir BHP, target phase, injector flag, `rate_sm3_s` and interval `volume_sm3`, with block, head, connection factor and transfers for every completion. Rates are positive in each well's declared direction. Producer maps `bhp_pa`, `modes`, `restriction_pa` and `pressure_residual_pa` describe the surface match. A shut producer can have a different isolated reservoir pressure and a static tubing pressure.

For component inventory $U$, cumulative separator exports $E$ and delivered injections $A$, the driver checks $U-U^0+E-A$ and its interval increment before accepting. The limit per component is $10^{-8}$ times initial inventory plus injection, with a one FIELD unit floor. It separately checks exports against Darcy production at $10^{-10}$ relative tolerance with the same unit floor. Read `balance_error_sm3`, `step_error_sm3` and `transfer_error_sm3` for signed dimensional discrepancies. `trials` counts candidate solves. Iteration counts describe the accepted candidate.

## Verification on NVIDIA hardware

The [SPE9 hardware run](spe9-native.md) and [integrated H100 run](../bench/native/results/cuda.json) use the same [Darcy revision](https://github.com/LukasMosser/darcy/commit/90038fff4ef269a93cde05b50c878cf07d82b566) and include the water-zone and injector startup corrections. SPE9 opts into signed producer returns. The integrated adapter retains the one-way policy. The integrated run compared both backends of one CUDA-enabled binary on an NVIDIA H100 80 GB HBM3 with CUDA 12.8.1 and Rust 1.88.0. All 17 systems and 95 accepted intervals passed. The [paired tank comparisons](native-verification.md) test a separate reservoir implementation. CPU versus CUDA instead tests consistency of the two Darcy implementations. The recorded maxima include every requested block, well and completion.

| CPU versus CUDA quantity | Maximum absolute difference | Limit |
|---|---:|---:|
| Block pressure | $2.39\times10^{-7}$ Pa | 0.1 Pa |
| Producer or injector BHP | $1.94\times10^{-7}$ Pa | 0.1 Pa |
| Phase saturation | $9.16\times10^{-16}$ | $10^{-8}$ |
| Scaled component rate | $7.62\times10^{-14}$ | $10^{-6}$ |
| Scaled component volume | $7.62\times10^{-14}$ | $10^{-6}$ |

The [hardware check](../bench/native/modal_cuda.py) ran Darcy's coupling tests first, including failed-trial recovery. The 13 checks include signed producer returns, trial recovery and injector columns on CPU and CUDA. The recorded `input_sha256` identifies the exact v0.2.0 build and fixtures. Separate METRIC history and specialized waterflood drivers are outside this interface.

```sh
python3 bench/native/report.py
# On a CUDA host, after building both release binaries
python3 bench/native/compare.py --backend cuda --output target/native-gpu-results
# Optional paid H100 run with a configured Modal account
modal run bench/native/modal_cuda.py --integrated
python3 bench/native/report.py --cuda target/native-cuda.json
```

The first command builds `target/native-comparison.html` offline. It plots tank and CPU observations and shows the recorded GPU error limits and maxima per case. The optional Modal command uploads an explicit list of sources, manifests, lockfiles and synthetic fixtures and writes `target/native-cuda.json`. Review the input list before a remote run. The [laboratory and field evidence](validation-data.md) describes separate physical checks and known discrepancies.
