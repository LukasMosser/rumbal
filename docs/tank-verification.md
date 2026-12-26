# Darcy single-cell verification

A single closed grid block removes intercell flux from Darcy's fully implicit equations. This leaves three component balances, the phase constraints and the wells. Darcy solves its reservoir and well equations with Newton iterations. [Rumbal](tank.md) eliminates phase amounts and well rates to solve a scalar volume equation. Agreement tests the two implementations of the same discrete model.

## Reproduce the comparison

Run from the Rumbal root with Python 3.10+ and Cargo. The [case generator](../bench/tank/cases.py) creates both inputs from the same synthetic definitions. For example, compare the [redissolution deck](../bench/tank/cases/redissolution.DATA) with its [SI input](../bench/tank/cases/redissolution.json). Each program runs independently. Neither uses the other program's outputs as boundary conditions.

```sh
cargo build --release --locked
cargo build --release --locked --manifest-path native/vendor/darcy/Cargo.toml --bin darcy --target-dir target/darcy
export RUMBAL_BIN=target/release/rumbal
export DARCY_BIN=target/darcy/release/darcy
python3 bench/tank/cases.py --check
python3 bench/tank/compare.py --output target/tank-results
python3 bench/tank/report.py --results target/tank-results
```

Open `target/tank-comparison.html` locally. The [report generator](../bench/tank/report.py) embeds the selected results in a standalone file. Without Darcy, run `python3 bench/tank/report.py` to inspect the saved [timestep data](../bench/tank/results/timesteps.csv) and [summary](../bench/tank/results/summary.json). With only `RUMBAL_BIN` set, the [regression test](../tests/test_tank_compare.py) reruns Rumbal against the saved Darcy columns. With both variables set, it also runs the live comparison.

The saved results used release builds with Rust 1.92.0 and Darcy CPU commit `3f0e16a4e3908952d5140748d32792eb13ccb6c3`. To reproduce that build from a sibling repository containing the commit without changing its checked-out files, run the following before the comparison.

```sh
mkdir -p target/darcy-3f0e16a
git -C ../darcy archive 3f0e16a4e3908952d5140748d32792eb13ccb6c3 Cargo.lock Cargo.toml src build.rs | tar -xf - -C target/darcy-3f0e16a
cargo build --release --locked --manifest-path target/darcy-3f0e16a/Cargo.toml --bin darcy
export DARCY_BIN=target/darcy-3f0e16a/target/release/darcy
```

Edit the definitions in `cases.py` and run it without `--check` to regenerate fixtures. The comparator writes new results under `target/` by default. Review every change before deliberately replacing reference results. A tolerance failure returns exit code 1 and identifies failed checks in the CSV. Invalid runs or mismatched histories return 2.

## Matched experiments

The cell measures 1000 × 500 × 50 ft with porosity 0.20, permeability 100 mD and center depth 5000 ft. A prescribed completion factor of 4 reservoir bbl cP/(day psi) removes well-index geometry as a variable. Multiply this number by $0.158987294928(0.001)/(86400\times 6894.757293168)$ to obtain the SI connection factor in m³. See the [table conventions and conversions](tank-pvt.md). Injectors have a nonbinding pressure ceiling in Darcy. Rumbal takes their prescribed rates directly.

For wet gas, Darcy initializes with EQUIL at 3650 psia at the gas-oil contact at 5025 ft. The generator independently computes the center pressure with one midpoint hydrostatic step up 25 ft. Its gas density includes vaporized oil. Other cases specify the center state directly.

Oil and water rates below are in STB/day, gas rates in Mscf/day and absolute pressures in psia. Each step is one day. All 13 pairs completed with no rejected steps.

| Case | Steps | What changes |
|---|---:|---|
| closed | 4 | Three phases at rest with no wells |
| dead_oil | 6 | Oil production at 500 with immobile water |
| rate_limit | 8 | Target 500 oil, minimum BHP 2725 binds on day 3 |
| dry_gas | 6 | Gas production at 5500 with water present |
| undersaturated | 6 | Oil production at 450 with dissolved gas and mobile water |
| bubblepoint | 9 | Oil production at 500, free gas appears on day 4 |
| redissolution | 10 | Oil at 500 then 150 with 1250 water injection. Gas appears on day 3 and dissolves on day 7 |
| three_phase | 8 | Cross the 2600 pressure knot, change from oil to gas control and from water to gas injection |
| bhp | 8 | Switch BHP from 3250 to 3100 and begin water injection at 600 |
| water_injection | 6 | Inject 700 water with no producer |
| gas_injection | 6 | Inject 1100 gas into undersaturated live oil |
| wet_gas | 8 | Produce 6000 gas, condensate appears on day 1 |
| wet_revap | 8 | Produce 6000 gas then 1000 with 9000 gas injection. Liquid oil disappears on day 5 |

## Comparing every accepted step

The [comparator](../bench/tank/compare.py) requests `--blocks 1 --cnv 1e-11 --balance 1e-11 --linear-tol 1e-10`. It requires exactly one active cell, one accepted step per report, no retries and coincident endpoint times. It reads cell pressure, three saturations, solution ratios, producer BHP where present and cumulative component transfers from Darcy's CSV. Rumbal also reports the initial state. Its initial inventory is checked separately against the common inputs.

Darcy reports its signed normalized cumulative component errors only at the end of a run. To obtain one diagnostic per timestep, the comparator runs each complete deck and each shorter schedule prefix from the same initial state. The prefix output must match the corresponding rows of the full run exactly. This requires 93 Darcy invocations for the 93 endpoints.

For component $c$, use standard m³ and let $I_c^n$ and $P_c^n$ be Darcy's cumulative injection and production. Compute $U_c^0$ from the initial state and tables. The native normalization uses a floor $f_c$ of one STB for oil or water and one Mscf for gas, converted to standard m³. Given the signed Darcy diagnostic $e_c^n$,

$$
A_c^n=\max(U_c^0+I_c^n,P_c^n,f_c),\qquad
E_c^n=e_c^n A_c^n,\qquad
U_c^n=U_c^0+I_c^n-P_c^n+E_c^n.
$$

The interval residual is $E_c^n-E_c^{n-1}$ with $E_c^0=0$. Subtract dimensional errors before dividing by $A_c^n$ because injection can change the denominator. The CSV includes both signed residuals for each solver. The comparator checks Rumbal's own ledger against its reported states, and reconstructs Darcy storage a second way, from its printed pressures, saturations and ratios using separate Python interpolation. Darcy's CSV rounds the state to ten decimal places, which limits this second check.

## Recorded maxima and acceptance limits

The maxima cover every endpoint and applicable component. Pressure, saturation and ratio differences are absolute. Inventory and transfer differences, reconstruction errors and individual balance errors use the component scale $A_c^n$ above. In particular, a transfer discrepancy is measured relative to the amount available, even for a small transfer.

| Quantity | Maximum absolute error | Limit |
|---|---:|---:|
| Cell pressure (Pa) | 0.001037 | 0.1 |
| Producer BHP (Pa) | 0.001037 | 0.1 |
| Phase saturation | 5.1131e−11 | 1e−8 |
| Solution gas ratio (SI) | 1.0884e−8 | 1e−6 |
| Vaporized oil ratio (SI) | 2.8061e−13 | 1e−10 |
| Inventory difference | 1.7741e−11 | 1e−8 |
| Production difference | 6.6732e−13 | 1e−8 |
| Injection difference | 1.2829e−16 | 1e−8 |
| Rumbal interval balance | 8.8509e−16 | 1e−8 |
| Darcy interval balance | 1.4936e−11 | 1e−8 |
| Rumbal cumulative balance | 4.5136e−16 | 1e−8 |
| Darcy cumulative balance | 1.7074e−11 | 1e−8 |
| Darcy storage from rounded states versus component ledger | 1.3548e−9 | 1e−8 |

All 93 steps passed. Tests also perturb results, remove steps and simulate rejected timesteps to check the comparison itself. The solvers enforce conservation differently, so a smaller residual alone does not establish greater physical accuracy. This experiment checks synthetic, isothermal, zero-capillary cases at a common timestep size. It cannot establish timestep adequacy, fluid-data quality, spatial accuracy or [field validity](verification.md).
