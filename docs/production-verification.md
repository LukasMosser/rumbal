# Integrated verification from reservoir to separator

The [production model](production.md) has three distinct checks. Closed-form limits test the coupled equations independently. Refinement estimates the numerical effect of timestep and pipe discretization. Paired runs replace the tank solver with Darcy while retaining the same surface model. None establishes field accuracy.

## 1. Run and inspect

From the repository root with Python 3.10+ and Rust, run

```sh
cargo test --locked --test multiphase --test gathering --test integrated
cargo build --locked --release
export PYTHONPATH=python RUMBAL_BIN=target/release/rumbal
python3 bench/production/cases.py --check
python3 bench/production/compare.py --saved
python3 bench/production/report.py --results target/production-results
```

Open `target/production-comparison.html` in a browser. Select a case, subject and quantity to see the two values or their signed difference at each step. Inspect the tolerance table and jump to the largest difference. Without `--results` the report uses the [saved live run](../bench/production/results/summary.json).

For a fresh comparison, build a compatible CPU Darcy binary as described in [Darcy coupling](darcy-production.md), then run

```sh
cargo build --release --locked --manifest-path native/vendor/darcy/Cargo.toml --bin darcy --target-dir target/darcy
export DARCY_BIN=target/darcy/release/darcy
python3 bench/production/compare.py
python3 bench/production/report.py --results target/production-results
python3 -m unittest discover -s tests -v
```

The [comparator](../bench/production/compare.py) exits unsuccessfully on a failed check. It writes under `target/production-results` by default. The optional `--output` directory receives the tables, a summary and, for passing live runs, a compact `reference.json` of Darcy observations. Saved replay runs the current Rust production solver anew against the recorded Darcy side. It does not exercise the Darcy executable. Regenerate published inputs with `python3 bench/production/cases.py` and refresh references only after reviewing a live rerun.

The recorded runs used the CPU executable built from Darcy commit `49caa9b828cca2fbd3dd5793fbaf23a71fe7c42c`. Rebuilding from `a9b504a024d7a4326134e7075b7dbb71160305a5` reproduced the same five CSVs, reference and summary byte for byte. The paired suite took 334 Rust reservoir trial evaluations and 332 Darcy CLI calls, including accepted trials. Only 51 endpoints per reservoir contributed production.

## 2. Independent physical limits

The [traverse tests](../tests/multiphase.rs) integrate an ideal-gas expansion case and a frictionless gas and liquid column including acceleration. They test both directions of elevation change, laminar and turbulent liquid limits, prescribed gas slip, dissolution, condensation and pressure-domain safeguards. The [network tests](../tests/gathering.rs) cover nested mixing, an independent laminar tree with fittings, segmentation, component redistribution between separator ports, static paths and invalid topologies. See [pressure integration](traverse.md) and [separator balances](gathering.md).

### A two-well solution with shared backpressure

Two identical, disconnected tanks contain incompressible oil with $B_o=1$, $k_{ro}=1$ and viscosity $\mu=0.1$ Pa s. Each drives one well of geometric connection $I=1.8\times10^{-11}$ m³. The horizontal branch length is 500 m and the common trunk length is 700 m, all of diameter 0.05 m. No fittings are present. Pressure at the separator is 8 MPa. Symmetry makes each branch carry $q$ and the trunk $2q$. The test verifies laminar flow at every endpoint.

For a fully developed Newtonian liquid, integrating axial momentum with no slip at the pipe wall gives the Poiseuille resistance $R(L)=128\mu L/(\pi D^4)$. Sum the pressures along either path,

$$
R_s=R(500)+2R(700),\qquad R=\mu/I+R_s,\qquad
q=(p-p_s)/R,\qquad b=p_s+R_s q.
$$

Each tank has $V_0=1000$ m³ at $p_0=20$ MPa and $c_r=10^{-8}$ Pa$^{-1}$. With $x=c_r(p-p_0)$ its component inventory is $U(p)=V_0(1+x+x^2/2)$. Write $d=p_n-p_{n+1}$. Substituting in $U(p_{n+1})-U(p_n)+\Delta t\,q=0$ yields $a d^2-b' d+c=0$ with

$$
a=\frac{1}{2} V_0 c_r^2,\quad
b'= V_0 c_r[1+c_r(p_n-p_0)]+\Delta t/R,\quad
c=\Delta t(p_n-p_s)/R.
$$

The pressure-continuous root is $d=2c/(b'+\sqrt{b'^2-4ac})$. For six 5,000 s steps the [Rust test](../tests/integrated.rs) compares both tank pressures and both BHPs within 0.001 Pa, rates within $2\times10^{-13}$ standard m³/s and cumulative export within $2\times10^{-8}$ standard m³. This solution uses no network iteration.

The same configuration tests opening a second producer. With no subsurface connection, interference can arise only through the trunk. Opening P2 increases field production and reduces P1 production. Additional tests exercise a BHP floor, imposed shut-in and reopening, high backpressure, wet gas, separator feedback and invalid mappings. A finite analytical aquifer with external injection tests full-state rollback. A deliberately impossible tubing pressure is followed by a valid retry and compared with a branch that never attempted the failed interval.

## 3. Discretization study

The first three days of [shared manifold](../examples/production.json) have a fixed 3 MPa separator. Refine one discretization at a time. The reference segmentation uses 12 segments per tubing string, three per lateral and six on the trunk.

| Refinement factor | Oil export with smaller timesteps, standard m³ | P1 BHP with more segments, Pa |
|---:|---:|---:|
| 1 | 226.758125 | 4,759,870.861 |
| 2 | 227.456535 | 4,759,858.827 |
| 4 | 227.811356 | 4,759,855.819 |
| 8 | 227.990270 | 4,759,855.067 |

Define $r=(y_1-y_2)/(y_2-y_4)$. The export ratio is about 1.97, as expected for backward Euler. The BHP ratio is about 4.00 for the midpoint pipe discretization. Automated limits are $2\pm0.10$ and $4\pm0.05$ respectively. These checks apply to this smooth interval. Abrupt changes of phase, friction regime or control can change observed order. Resolving an operating decision requires a refinement check for the actual quantity and case of interest.

## 4. Paired reservoir solves

The [case generator](../bench/production/cases.py) derives SI tank graphs and FIELD deck prefixes from common rock, geometry, PVT and schedule data. Each producer has one open completion at the block datum. Darcy and the tank solver **each solve their own BHPs** under the specified separator schedule. Neither reads the other's solution. The [driver](darcy-production.md) requires a single accepted Darcy step per report, unchanged accepted prefixes and consistent production increments. For multiple producers it checks reconstructed allocations against native field totals. These are small Cartesian tests with no external injection. Water cells model finite aquifers on both sides.

| Case | Cells | Producers | Steps × days | Main check |
|---|---:|---:|---:|---|
| `single_oil` | 1 | 1 | 5 × 1 | Dead oil and mobile water, separator change |
| `live_lift` | 2 | 1 | 6 × 1 | Live oil and gas release through lift |
| `finite_support` | 2 | 1 | 6 × 1 | Withdrawal supported by a finite water cell |
| `gas_condensate` | 2 | 1 | 5 × 0.5 | Vaporized oil, condensate and dissolved gas |
| `shared_manifold` | 3 | 2 | 8 × 1 | Communicating three-phase tanks, 3 to 5 to 3 MPa |
| `drift_lift` | 3 | 1 | 5 × 1 | Prescribed gas slip in the well |
| `dual_aquifer` | 3 | 2 | 5 × 1 | Two producers sharing one finite water support cell |
| `three_wells` | 4 | 3 | 6 × 0.5 | Heterogeneous 2 by 2 grid and full well interference |
| `restart` | 2 | 1 | 3 × 0.5 | Static wet-gas column, separator falls from 14 to 12 MPa |
| `closed` | 1 | 1 | 2 × 1 | Static head closes the producer, zero delivery |

In `restart`, the first BHP is $14\times10^6+800g(1524)=25{,}956{,}267.68$ Pa. It exceeds cell pressure. When the separator falls to 12 MPa the static column can no longer hold the producer closed. Both solvers find a flowing BHP of 13.834 MPa and gas component rate of 0.9508 standard m³/s. A separate test intentionally starts on a different branch at 14 MPa. Matching a root alone cannot show that it is unique or dynamically stable.

### Results and scales

All ten pairs passed. The [summary](../bench/production/results/summary.json) includes tolerances and exact maxima per case. Pressure checks use absolute Pa. Saturations and holdup use absolute fractions. Ratios are standard m³ per standard m³. The relative measures below use component-specific floors to avoid dividing by zero.

| Quantity | Maximum absolute or scaled error | Limit |
|---|---:|---:|
| Tank pressure, pipe pressures and pressure contributions | 0.00530 Pa | 0.1 Pa |
| Well BHP | 0.00473 Pa | 0.1 Pa |
| Oil, water or gas saturation | $4.99\times10^{-11}$ | $10^{-8}$ |
| $R_s$, $R_v$ | $1.12\times10^{-8}$, $2.66\times10^{-13}$ | $10^{-6}$, $10^{-10}$ |
| End gas holdup | $5.56\times10^{-10}$ | $10^{-7}$ |
| Cell component inventory | $1.70\times10^{-9}$ | $10^{-8}$ |
| Component rate, including reconstructed intercell flows | $5.41\times10^{-9}$ | $10^{-6}$ |
| Cumulative production or export | $2.88\times10^{-10}$ | $10^{-6}$ |
| Component transfer | $2.83\times10^{-10}$ | $10^{-6}$ |
| Pressure coupling residual, either solver | 0.000994 Pa | 0.001 Pa |
| Pipe equation residual | $1.78\times10^{-7}$ Pa | 0.001 Pa |
| Cell balance, step or cumulative, Rumbal / Darcy | $5.63\times10^{-14}$ / $1.91\times10^{-9}$ | $10^{-8}$ |
| Reservoir through separator balance, step or cumulative, Rumbal / Darcy | $3.86\times10^{-14}$ / $1.94\times10^{-11}$ | $10^{-8}$ |

Each component uses one FIELD volume unit as its floor, one STB for oil and water or one Mscf for gas converted to SI. Rates divide by the larger of the absolute reference rate and one such unit/day. Cumulative production, exports and separator transfer use the larger of native production and the volume floor. A face transfer uses the larger initial adjacent cell inventory or the floor. Cell inventory and cell residuals use initial inventory plus cumulative incoming transfers, bounded below by the floor.

For each cell, reconstruct Darcy inventory from block pressure, saturations, ratios, PVT and rock. Rebuild each face flow from both block states with the [upstream transport law](connected.md). Subtract the assigned producer's integrated rate from net inflow. The residual is final inventory minus initial inventory minus cumulative net input. Its successive **dimensional** differences give interval residuals. Rounded FIELD block output limits the precision. These reconstructed cell residuals differ from Darcy's native field diagnostic.

For the field, let $S_c$ be the largest of initial component inventory, cumulative production and the volume floor. Convert Darcy's signed native discrepancy $\epsilon_c$ to a reservoir-through-separator error by forming $\epsilon_c S_c+E_c-W_c$. Difference these dimensional errors for interval checks, then divide by $S_c$. The Rust path also verifies aggregate inventory against the sum of cells. On each side independently sum the port rates, integrate them over each interval, verify the well and separator totals and reconstruct the BHP and pipe pressure equations from endpoint data.

The saved [field](../bench/production/results/field.csv), [tank](../bench/production/results/tanks.csv), [well](../bench/production/results/wells.csv), [link](../bench/production/results/links.csv) and [port](../bench/production/results/ports.csv) tables contain 608 paired records. Static paths have blank holdup because no flowing composition is defined. [Comparator tests](../tests/test_integrated_compare.py) deliberately corrupt clocks, IDs, rates, pressure terms, separator streams, component inventories and residuals to check that errors are detected.

Both paths share Rumbal's surface hydraulics and black-oil equilibrium code on the surface. Multiwell allocation also uses the same completion formula. The comparison therefore checks reservoir integration, unit conversions, allocation consistency, feedback and conservation. The independent limits above test parts of the common code. Neither the paired runs nor the analytical cases validate an empirical holdup or friction closure against field measurements.
