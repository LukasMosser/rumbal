# Comparing Rumbal with Darcy on small grids

All **93 timesteps in 11 cases** passed. Each endpoint includes every active block, every connected pair and the field totals. The comparison covers 268 block observations and 185 face observations. There were no rejected steps or hidden subdivisions.

The [connected solver](connected.md) solves for pressure and three total component inventories. Darcy solves for pressure, water saturation and a phase-dependent third variable. The two programs read independently generated inputs from the same synthetic definitions. No pressure, rate or saturation from one simulation becomes an input to the other.

## Reproduction

To explore the reference simulations, run `python3 bench/connected/report.py` from the project root and open `target/connected-comparison.html`. Choose a case, tank, connection or field total, then a quantity. The chart can show both solvers or the signed difference. Select a timestep to compare every location at that instant.

- [Cell histories](../bench/connected/results/timesteps.csv) contain pressures, saturations, ratios, inventories, well totals, net inflows and component errors.
- [Connection histories](../bench/connected/results/connections.csv) give signed standard rates and cumulative transfers by component.
- [Field histories](../bench/connected/results/field.csv) contain total storage, well transfers and component errors.
- [Summary](../bench/connected/results/summary.json) lists per-case maxima, thresholds, diagnostic options and counts. Empty `failures` columns indicate passing records.

To run the actual Darcy decks, use Python 3.10+ and the pinned Darcy source. These commands leave the saved references untouched.

```sh
cargo build --release --locked
cargo build --release --locked --manifest-path native/vendor/darcy/Cargo.toml --bin darcy --target-dir target/darcy
export RUMBAL_BIN=target/release/rumbal
export DARCY_BIN=target/darcy/release/darcy
python3 bench/connected/cases.py --check
python3 bench/connected/compare.py --output target/connected-results
python3 bench/connected/report.py --results target/connected-results
```

The saved run used Rust 1.92.0 release binaries and Darcy CPU revision `49caa9b828cca2fbd3dd5793fbaf23a71fe7c42c`. To build that revision independently, use the following in place of the Darcy build and assignment above. The earlier [single-cell suite](tank-verification.md) also reproduced its saved results with this build.

```sh
mkdir -p target/darcy-49caa9b
git -C ../darcy archive 49caa9b828cca2fbd3dd5793fbaf23a71fe7c42c Cargo.lock Cargo.toml src build.rs | tar -xf - -C target/darcy-49caa9b
cargo build --release --locked --manifest-path target/darcy-49caa9b/Cargo.toml --bin darcy
export DARCY_BIN=target/darcy-49caa9b/target/release/darcy
```

Without a Darcy checkout, set `RUMBAL_BIN` and run `python3 bench/connected/compare.py --saved`. This runs fresh Rumbal simulations and rebuilds the Darcy ledgers from retained observations. The [regression tests](../tests/test_connected_compare.py) exercise both modes when both binaries are available. The comparator exits 1 for exceeded limits, retaining rows for inspection, and 2 for inconsistent data or failed runs.

## Paired grids

The [generator](../bench/connected/cases.py) writes matching SI JSON and FIELD decks. Run without `--check` after editing its physical definitions. For example, inspect the [three-cell deck](../bench/connected/cases/aquifer_support.DATA) and its [tank graph](../bench/connected/cases/aquifer_support.json).

Each block measures 1000 × 500 × 50 ft. The first layer is centered at 5000 ft. Each connection uses the two half-cell resistances from the [flux derivation](connected.md#2-what-crosses-a-connection). To match Darcy's FIELD convention use its coefficient 0.001127116 times the harmonic geometry in mD ft. Multiply by $0.158987294928\times10^{-3}/(86400\times6894.757293168)$ to convert reservoir bbl cP/(day psi) to m³. Standard densities of 50, 64 and 0.055 lb/ft³ correspond to oil, water and gas. The [property and unit rules](tank-pvt.md) match the single-cell suite, including wet-gas EQUIL initialization.

Each step is one day. T1 is the producer block when present. Injection, when present, is at the last block. Darcy's public CSV reports field production and injection, so each stream type has a single fixed location. Rumbal itself supports a separate control on each tank.

| Case | Grid | Steps | Specific test |
|---|---|---:|---|
| equilibration | 2 horizontal | 8 | Shut-in communication from 3300 and 2900 psia toward equilibrium |
| bubblepoint | 2 horizontal | 10 | T1 liberates gas on day 3 while T2 remains undersaturated |
| flow_reversal | 2 horizontal | 9 | Water injection starts on day 4 and reverses oil and water flow on day 5 |
| countercurrent | 2 vertical | 6 | Upward free gas and downward liquids due to gravity |
| finite_aquifer | 1 reservoir + 1 water | 10 | Reduce oil target from 450 to 120 STB/day after five days |
| aquifer_support | 2 reservoirs + 1 water | 7 | Water supports the producing block through a second three-phase tank |
| aquifer_chain | 1 reservoir + 3 water | 10 | Change BHP on day 6, monitor delayed drawdown along the aquifer |
| three_phase | 3 in line | 8 | Switch oil to gas control during gas injection |
| rate_limit | 5 in line | 9 | Variable rock properties and a 2725 psia pressure floor binding on day 3 |
| waterflood | 2 × 2 | 10 | Two flow paths, water injection and an oil-rate to BHP change |
| wet_gas | 2 horizontal | 6 | Condensation and transport of vaporized oil in both blocks |

The numerical aquifer comparisons use real water-filled Darcy cells. Pressure drives water toward the reservoir throughout these cases. Rumbal blocks hydrocarbon entry to marked water cells. Darcy leaves all phase connections open. The audit evaluates the full unmasked law on the Darcy side. These boundary conditions are equivalent while hydrocarbons do not enter the aquifer. The finite analytical storage law has its own [exact and coupled tests](../tests/connected.rs). This Darcy revision does not expose an equivalent analytical aquifer keyword.

## How to read the balances

The [comparator](../bench/connected/compare.py) requests all one-based blocks using `--blocks` with `--cnv 1e-11 --balance 1e-11 --linear-tol 1e-10`. The number of blocks, report times, actual accepted steps and rejections are all checked. Darcy exposes the native field inventory error only at the end of a run. The [prefix replay method](tank-verification.md#comparing-every-accepted-step) requires every truncated deck to reproduce the corresponding full-run CSV rows. Thus each of the 93 field endpoints has a native diagnostic.

Darcy prints cell pressures, saturations and composition ratios to ten decimal places. Its CSV lacks per-face fluxes and per-cell inventory diagnostics. Independently interpolate the PVT and relative permeability tables in Python at those printed states, reconstruct component storage and apply the three upwind potentials. Accumulate signed transfers once for each face. The net amount received by cell $i$ up to time $n$ is $N_i^n=-\sum_{k=1}^n\Delta t_k\sum_e D_{ie} F_e^k$. The cell ledger for each component is

$$
E_i^n=U_i^n-U_i^0+P_i^n-I_i^n-N_i^n,\qquad
E_{i,\mathrm{step}}^n=E_i^n-E_i^{n-1}.
$$

For field totals, recover the dimensional cumulative residual from the native normalized diagnostic before differencing successive endpoints. Compare storage obtained that way with the sum reconstructed from all printed blocks. This also quantifies output-rounding effects.

For each component independently, let $f$ be one STB for oil or water and one Mscf for gas, converted to standard m³. For the cell comparison, $A_i^n$ is the **gross** incoming amount over all faces, counting only transfers into the cell. Use the common Darcy-based scales

$$
L_i^n=\max(U_i^0+I_i^n+A_i^n,P_i^n,f),\qquad
L_F^n=\max(U_F^0+I_F^n,P_F^n,f).
$$

Divide both individual balance residuals and inter-solver inventory and well-total differences by the respective scale. The step balance is relative to the amount available to date. The face rate scale is $\max(|F_e^n|,f/\Delta t_n)$ and the cumulative scale is $\max(\sum_k |F_e^k|\Delta t_k,f)$. These floors make zero flow and reversal well defined.

## Observed errors

All entries below are maximum absolute values across applicable endpoints and components. The limits are engineering regression criteria for these matched discrete experiments. Larger local Darcy errors partly reflect rounded output. The native field residual has a different precision and scope.

| Metric | Maximum | Limit |
|---|---:|---:|
| Cell pressure difference (Pa) | 7.5063e−4 | 0.1 |
| BHP difference (Pa) | 4.1386e−4 | 0.1 |
| Saturation difference | 5.1524e−11 | 1e−8 |
| Dissolved gas ratio difference (SI) | 1.1699e−8 | 1e−6 |
| Vaporized oil ratio difference (SI) | 2.5042e−13 | 1e−10 |
| Relative inventory difference | 1.4767e−9 | 1e−8 |
| Relative face rate difference | 3.5782e−8 | 1e−6 |
| Relative cumulative face transfer difference | 6.9939e−8 | 1e−6 |
| Rumbal relative cell step error | 1.0941e−13 | 1e−8 |
| Darcy relative cell step error, reconstructed | 2.3400e−9 | 1e−8 |
| Rumbal relative cell cumulative error | 1.3822e−13 | 1e−8 |
| Darcy relative cell cumulative error, reconstructed | 1.4753e−9 | 1e−8 |
| Rumbal relative field step error | 1.4326e−14 | 1e−8 |
| Darcy relative field step error | 2.2354e−11 | 1e−8 |
| Rumbal relative field cumulative error | 3.1016e−14 | 1e−8 |
| Darcy relative field cumulative error | 8.6966e−11 | 1e−8 |

In the finite-aquifer case the pressure response depends on production history. By day 10 the water cell has delivered 244.48548 standard m³. The reported T1 → T2 transfer is negative because T2 is the donor. Removing the water cell and its face while retaining the same controls lowers final reservoir pressure by 0.73609 MPa. This sensitivity is specific to the synthetic geometry and PVT.

[Physical event tests](../tests/connected_cases.rs) check flow directions, phase transitions and control changes separately. An intentional 10% transmissibility error in a hand-balanced two-cell test fails the cell and connection checks even as the field balance closes. [Independent analytical tests](../tests/connected.rs) also verify pressure decay, timestep refinement, gravity equilibrium, rollback, and the limit of an isolated tank. Agreement here establishes numerical consistency at the tested resolution. It does not establish a field forecast's accuracy.
