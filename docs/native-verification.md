# Verification of native Darcy coupling

The [native driver](native.md) reads well and completion rates directly from the reservoir solution. The [verification suite](../bench/native/compare.py) changes the reservoir and solves the operating conditions again. It compares both solutions at every endpoint. No trial or accepted pressure, rate or state computed by one reservoir is an input to the other.

The suite covers **17 synthetic systems over 95 intervals**, with 329 block states including 48 at time zero, 146 producer and 42 injector observations and 218 completion observations. The [generator](../bench/native/cases.py) derives each FIELD deck, SI surface case and equivalent tank inputs from the same data. The placeholder controls and timestep in each deck define the initial well set. The external schedule owns the forecast.

## Run the suite

From Rumbal with a sibling Darcy checkout containing the native interface, run

```sh
cargo build --release --locked
cargo build --release --locked --manifest-path native/Cargo.toml --target-dir target
export PYTHONPATH=python
export RUMBAL_BIN=target/release/rumbal
export RUMBAL_DARCY_BIN=target/release/rumbal-darcy
python3 bench/native/cases.py --check
python3 bench/native/compare.py --backend cpu
python3 -m unittest discover -s tests -p test_native.py -v
```

The comparison exits unsuccessfully if any tolerance fails. Use `--output` for a different destination. The default is `target/native-results`. The [saved summary](../bench/native/results/summary.json) includes the limits, case maxima and trial counts. The paired tables show [step balances](../bench/native/results/steps.csv), [block states](../bench/native/results/blocks.csv), [well controls and flows](../bench/native/results/wells.csv) and [completion heads and flows](../bench/native/results/completions.csv). A passing live run also writes `reference.json` with native observations sufficient to replay the checks.

Where only Rumbal is available, build its release executable and run `python3 bench/native/compare.py --saved`. This reruns the tank solutions against recorded CPU observations. It does not execute Darcy. For an independent GPU run, use a CUDA-enabled native driver with `--backend cuda` on a supported host. The [native driver guide](native.md) describes backend availability. Set `RUMBAL_BACKEND` to select the backend for live Python tests. The recorded CPU observations cannot substitute for a GPU run.

## What changes across cases

The [ten original production systems](production-verification.md) cover dead oil, live oil, wet gas, finite water support, drift, shared backpressure, up to three producers, static closure and restart. The native versions use the reservoir's own component rates at each completion, even for multiple producers.

| Additional case | Intervals | Verification target |
|---|---:|---|
| `producer_controls` | 8 | A 5.8 MPa producer floor, shut-in of one well, all wells shut and reopening |
| `waterflood` | 6 | Two producers and one water injector switching between three rate targets |
| `dual_injection` | 6 | Simultaneous water and gas injection in separate cells while two producers flow |
| `alternating` | 6 | Water and gas injectors alternately shut and reopened |
| `vertical_lift` | 6 | Two gas-bearing layers flowing into one tubing string at a common pressure datum |
| `vertical_flood` | 6 | Two producing and two injecting completions, fixed rate, fixed BHP and capped rate |
| `selective_entry` | 6 | Reversed drawdown isolates individual perforations while the other perforations continue flowing |

In the last three cases each well spans two 50 ft layers. The reference pressure is at the upper block center. The independent tank path computes the lower connection pressure from the preceding accepted column. The reservoirs share the Rumbal surface solver. Use the [independent pipe tests](traverse.md) and the [analytical two-well limit](production-verification.md) to test common equations. This comparison exercises numerical implementation and bookkeeping. Field accuracy requires independent measurements.

## Pressure and completion equations

For single-completion cases the reference uses the ordinary `production` tank forecast. Single-zone injector rate targets are imposed as component sources. The independent pressure calculation below verifies that each delivered rate is achievable within its BHP limit. For vertical wells, the comparison script instead calls `connected_black_oil` with separate controls in each completed tank, sums the component rates and calls `gathering`. At each trial it replays only previously accepted tank controls and the proposed interval. The native Darcy side uses in-memory transactions. Both paths converge the producer datum pressure against tubing demand.

Let depth increase downwards. With datum BHP $b$ at the upper perforation, the lower perforation sees $b+h$, where $h=\rho g\Delta d$. A stagnant segment and an initial producer column use the local density of the designated phase. At injector startup, first use local density, solve the initial rate and pressure problem below, then recompute the flowing column once at the provisional midpoint pressure. This prediction consumes no fluid. On subsequent flowing steps use the lower stream's **previous accepted** component rates $\mathbf Q$ and BHP plus half the previous head. The vertical fixtures have no vaporized oil. In the live-oil case set $R_s$ to the smaller of saturated $R_s$ and the available gas to oil ratio. With no oil, set $R_s=0$. Then

$$
\rho=\frac{\sum_c \rho_c^* Q_c}
 {B_o Q_o+B_w Q_w+B_g(Q_g-R_s Q_o)}.
$$

This is a lagged hydrostatic model within the reservoir well. The surface pressure traverse starts at the upper datum. In `vertical_lift` the lower head falls from about 113 kPa at startup to about 8.36 kPa in the second interval as gas-rich flow replaces the initial oil column.

For injected phase $\beta$ and connection $j$, the mobility for local displacement is the sum over reservoir phases. Convert to the standard injection rate with the injected phase formation volume factor,

$$
K_j=\frac{I_j}{B_{\beta,j}}\sum_\alpha\frac{k_{r\alpha,j}}{\mu_{\alpha,j}},
\qquad q_j=K_j\max(b+h_j-p_j,0).
$$

All rates here are positive magnitudes in the well's declared direction. A shut injector delivers zero. Under fixed BHP the rates follow directly. For a target $q^*$ and ceiling $b_{\max}$ solve $\sum_j q_j=q^*$ by bisection on $[0,b_{\max}]$, returning the ceiling if the target is infeasible. This independent inversion also gives the rate split at unequal pressures. In the vertical waterfloods each $q_j$ changes the end state and the mobilities. A finite-difference Newton iteration closes the injector allocations and the producer's BHP simultaneously. The auxiliary coordinates $p_{\min}+q_j/(10^{-9}\ \mathrm{m^3/(s\,Pa)})$ scale allocation errors to pressure units. They have no physical pressure interpretation.

The [vertical flood deck](../bench/native/cases/vertical_flood.DATA) and [schedule](../bench/native/cases/vertical_flood.json) give an example. The first 510 STB/day water target splits approximately 233.30 and 276.70 STB/day between the two layers. The next period holds the injector at 3,700 psia. The final target of 1,700 STB/day hits the 3,500 psia ceiling and delivers about 274.54 STB/day in the first constrained interval. The component balance must use actual delivery. In `selective_entry` the lower producer and upper injector perforations close in the first and last periods and flow in the middle period. Neither well as a whole is shut.

## Conservation checks

At each endpoint compare pressures, saturations, solution ratios and component inventories. Rebuild block inventories from the SI tables and face fluxes from the block states with the [upstream transport law](connected.md). For each block $j$ and component, check

$$
U_j^{n+1}-U_j^n - \Delta t\sum_k F_{k\to j}^{n+1}
 - \sum_{i\in j} V_{i,\mathrm{inj}} + \sum_{i\in j} V_{i,\mathrm{prod}}=0.
$$

Each $V_i$ is a reported **completion** volume. Verify it independently against $\Delta t q_i$, the corresponding tank's transfer and the sum to the well. Check well totals against field totals, field rates against cumulative increments, and producer rates against the separator feed and all outlet component vectors. Independently integrate those outlets for field closure,

$$
U^{n+1}-U^0 + E^{n+1}-A^{n+1}=0,
$$

where $E$ is cumulative export and $A$ is cumulative injection. Test the interval equation as well. A field-only test can miss equal and opposite allocation errors. The [negative tests](../tests/test_native.py) swap two completion streams while preserving total production or injection and require the local checks to fail.

Use one FIELD unit per component as a denominator floor, converted to SI. This is one STB for water or oil and one Mscf for gas. For rates use the larger of the absolute reference rate and one such unit/day. Interval transfers use this rate scale times the interval. For cumulative quantities use the larger of reference volume and the floor. Block inventory and closure use the larger of initial and current component inventories or the floor. Field closure uses initial inventory plus cumulative injection or the floor. BHP, head and pressure differences are absolute Pa. Saturations and solution ratios are absolute differences in SI. For a scheduled shut producer compare the network-side pressure and zero flow. The isolated well's reservoir BHP can differ from the static tubing pressure.

## Recorded CPU results

All 17 pairs passed. Darcy evaluated 651 candidate intervals, including pressure perturbations and line searches. Exactly 95 intervals contributed to the ledgers. The following maxima cover all fixtures and all reported times. The metrics include absolute differences between simulators, and separate residual checks within each solution.

| Metric | Maximum | Limit |
|---|---:|---:|
| Block pressure | 0.0008293 Pa | 0.1 Pa |
| Well BHP | 0.0006189 Pa | 0.1 Pa |
| Completion hydrostatic head | $9.10\times10^{-8}$ Pa | 0.1 Pa |
| Phase saturation | $9.26\times10^{-12}$ | $10^{-8}$ |
| $R_s$, $R_v$ | $7.15\times10^{-9}$, $4.23\times10^{-17}$ | $10^{-6}$, $10^{-10}$ |
| Scaled inventory | $3.74\times10^{-11}$ | $10^{-8}$ |
| Scaled component rate or volume | $1.28\times10^{-9}$ | $10^{-6}$ |
| Scaled transfer mismatch | $4.15\times10^{-16}$ | $10^{-10}$ |
| Block balance | $1.47\times10^{-11}$ | $10^{-8}$ |
| Field balance, cumulative / interval | $1.51\times10^{-11}$ / $6.74\times10^{-12}$ | $10^{-8}$ |
| Coupling or pipe equation residual | $8.64\times10^{-5}$ Pa | 0.001 Pa |
| Darcy cell convergence / material balance | $6.20\times10^{-12}$ / $3.70\times10^{-12}$ | $10^{-11}$ |

The ten systems shared with the [earlier CLI replay](darcy-production.md) also have a regression check on producer BHP and component rates against its archived block-derived allocations. This checks compatibility across the adapter change. Both Darcy paths use the same reservoir equations.
