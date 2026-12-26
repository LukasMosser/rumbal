# Integrating reservoirs, wells and networks

**Current implementation and extensions.** The [integrated black-oil solver](production.md) connects one or more [reservoir tanks](connected.md) to a [multiphase gathering tree](gathering.md). The [native driver](native.md) uses Darcy's CPU or CUDA reservoir solver with the same surface model. The [earlier CLI driver](darcy-production.md) supplies a regression comparison. The finite control search below runs the integrated tank solver. The continuous optimization and adjoint sensitivity methods remain proposals.

## What a case owns

“Petroleum Infrastructure as Code” (PIaC) is a useful description of the workflow. A case should specify physical connections, reference conditions, model choices, input provenance, controls and time intervals. A script can generate many such cases. The solver must never infer production from a display setting or a step taken in a GUI.

Keep these roles separate as the schema grows.

| Role | Responsibility |
|---|---|
| Reservoir | Component inventory, pressure, phase state, flux into each completion and component transfers integrated over the step |
| Well | Propagate pressure from the agreed BHP datum through tubing and lift equipment for the delivered fluid |
| Network | Junction balances, flowline pressure and heat losses, separator boundaries and facility limits |
| Driver | Common clock, control changes, trial evaluation, convergence, step acceptance and failure recovery |
| Study | Generate cases, select observations or objectives, retain original cases and reports, compare uncertainty |

A tank and a gridded Darcy region can occupy different parts of a field. Each physical pore volume, completion, pressure drop and injected component must have exactly one owner. Use one reference definition for every standard component, including the gas reference state. At an interface record the pressure datum, sign, units, integrated amount and the interval it covers. Inside the current single-fluid implementation the bidirectional connections transmit liquid at fixed density. The integrated black-oil solver transfers [component rates](black-oil.md), even when phases appear or disappear.

## Coupled equations

Let $x$ include all reservoir states at the end of a step, $z$ include BHPs, network pressures, rates and other algebraic unknowns, and $u$ denote the chosen operating controls. An integrated implicit step solves

$$
\begin{aligned}
R(x,z)&=U(x)-U(x_n)+\Delta t\,F(x,z,u)=0,\\
G(x,z)&=0.
\end{aligned}
$$

Here $F$ is net outward component flow. For a reservoir taking internal substeps, replace $\Delta t\,F$ by the sum of its accepted substep transfers for the trial. $G$ includes [well and facility laws](multiphase.md), node balances and the active constraints at the common report time. Specify the pressure trajectory the reservoir sees during each interval. A constant trial BHP over the step is one first-order choice.

A small tank model can assemble the entire Jacobian. If Darcy provides the reservoir solution internally, eliminate the reservoir correction from the block Newton system. At a nonsingular reservoir linearization, solve

$$
(G_z-G_x R_x^{-1}R_z)\delta z
=-G+G_x R_x^{-1}R,\qquad
R_x\delta x=-R-R_z\delta z.
$$

Apply $R_x^{-1}$ by solving a linear system. For a reservoir already converged at the trial boundary, the $R$ term on the right vanishes. The remaining matrix includes interference between wells, even when no surface pipes connect them.

For a simpler interface, let $b$ be the vector of trial BHPs and $Q(b)$ the vector of component rates returned by a reservoir trial. Let $P(Q)$ be BHP required by the surface solution at those rates. On a fixed smooth branch,

$$
r(b)=b-P(Q(b)),\qquad r_b=I-P_Q Q_b .
$$

If the network also depends explicitly on $b$, include the partial derivative $-P_b$. Pressure residuals and rate residuals need separate scales. Closed valves and switching targets require branch-aware equations. A fixed point under relaxation can still diverge. Evaluate the residual after every trial.

**Hand calculation.** For one liquid well let $Q=J(p_r-b)$ and $P=p_s+RQ$. Substitution gives $Q=J(p_r-p_s)/(1+JR)$ and $dr/db=1+JR$. With $J=10^{-8}$, $p_r=2.5$ MPa, $p_s=1$ MPa and $R=5\times10^7$ Pa s/m³, the answer is 0.01 m³/s, 1.5 MPa BHP and a residual derivative of 1.5. The [hydraulics test](../tests/hydraulics.rs) constructs this resistance from a laminar pipe. Parallel identical wells into the same linear trunk should give $Q_i=J(p_r-p_s)/(1+nJR)$ per well for $n$ active wells.

## Darcy transaction

The [native adapter](../native/src/lib.rs) supplies one control per well for a single backward Euler interval. The public Darcy calls for a reservoir-only controller are

```rust
let mut reservoir = darcy::coupling::Session::new(&deck, &options)?;
let trial = reservoir.evaluate(dt_days, &controls)?;
let wells = &trial.step().wells;
// Check surface pressure and transfers here. Drop the trial to reject it.
let end = reservoir.accept(trial)?;
```

Each trial identifies the accepted state it started from. A stale trial cannot be accepted. A failed solve leaves the clock unchanged so a controller can retry at a shorter step. A successful match advances the schedule and component ledgers once. Keep the same session across trials. Darcy preserves the reservoir state, phase history and lagged column corrections. Analytic well sensitivities and disk restarts of coupled sessions are future work.

A Darcy step uses FIELD units. The adapter converts each well's component rates to standard m³/s and integrated amounts to standard m³. Production and injection are both positive magnitudes in their own direction. To obtain net outward flux subtract injector rates from producer rates. The [verification cases](native-verification.md) check each allocation because equal and opposite errors can cancel in a field total. A [rollback test](../native/tests/forecast.rs) forces an unsuccessful surface solve and compares the next accepted response against an uninterrupted run.

## Calibration and controls

The existing [dry gas fit](gas.md) is the simplest inverse problem. For a general case let $y$ be measured observations and $H(x,z,\theta)$ model predictions at the same dates and datums. Positive parameters such as pore volume and conductivity can be expressed as logs relative to reference values. With observation covariance $C_y$ and optional prior covariance $C_0$ around $\theta_0$, define

$$
L(\theta)=\tfrac12(H-y)^T C_y^{-1}(H-y)
+\tfrac12(\theta-\theta_0)^T C_0^{-1}(\theta-\theta_0).
$$

Use a factorization to whiten residuals. Report observation error separately from the prior penalty. Test whether the scaled observation sensitivities can distinguish parameters. For example, at early time a large connected volume and strong water support may fit the same decline. A small training residual alone cannot resolve that ambiguity.

For a forecast objective, let $q_o$ be export oil, $q_w$ handled water, $P$ power and $c_o,c_w,c_E$ consistent prices per volume and energy. Discount continuously at $r$ per second. A simple policy objective is

$$
\max_u \sum_k e^{-rt_k}\Delta t_k
(c_o q_{o,k}-c_w q_{w,k}-c_E P_k)
$$

subject to the step equations, minimum BHP, rate and processing limits, and bounds on control movements. A production target is achievable only if well deliverability and downstream capacity permit it. Report active limits, unmet targets and cumulative volumes. Screen controls against a range of plausible models.

To check derivatives, stack all timestep equations in $A(w,u)=0$, where $w$ includes all accepted states and algebraic variables. On a differentiable branch $A_w\,dw/du=-A_u$. For a scalar objective $f$, solve $A_w^T\lambda=\nabla_w f$ and use

$$
\nabla_u f_{reduced}=\nabla_u f-A_u^T\lambda.
$$

This requires derivatives of inter-step state transitions as well as local physics. Check centered differences on a fixed schedule away from switches. At a switch, report one-sided sensitivities, event timing and the controlling branch. Failed physical solves must be classified as infeasible or unresolved.

**Allocation test.** With a shared resource $u_1+u_2\le 4$, $u_i\ge0$ and concave responses $q_1=8u_1-u_1^2$, $q_2=6u_2-u_2^2$, marginal returns are equal at the interior optimum with binding capacity. The solution is $(2.5,1.5)$, objective 20.5, and marginal capacity value 3. Cap $u_1$ at 2 and the optimum moves to $(2,2)$ with objective 20. Use this to check units, limit activity, objective and multipliers before introducing hydraulic nonlinearities.

## Finite production schedule optimization

The [optimizer](../src/optimizer.rs) compares a finite set of common operating
schedules across specified scenarios. Run the [synthetic case](../examples/optimize.json)
with the same executable used for individual production forecasts.

```sh
cargo build --release --locked
target/release/rumbal validate examples/optimize.json
target/release/rumbal run examples/optimize.json > target/optimization.json
export PYTHONPATH=python RUMBAL_BIN=target/release/rumbal
```

```python
import json
from pathlib import Path
import rumbal

study = json.loads(Path("examples/optimize.json").read_text())
report = rumbal.run(study)
if report["outcome"] != "optimal":
    raise RuntimeError(report["outcome"])
winner = report["candidates"][report["best_index"]]
print(winner["choices"], winner["score"])
# Reproduce the base scenario with complete pressures and component histories.
model = dict(study["production"], kind="production", schedule=report["best_schedule"])
forecast = rumbal.run(model)
```

### Decisions and uncertainty

Use `kind: optimize` and `schema_version: 1`. Include the complete [production
input](production.md) as `production` with its own schema version and no nested
`kind`. Supply at least one decision and scenario. Each decision has a unique
`id`, a list of **one-based** schedule `periods` and named `choices`.
One alternative applies to every period on that list. A choice can replace
`separator_pressure_pa`, the complete `shut_wells` list or the complete
`controls` injection list, in any combination. Omitted fields retain their
baseline settings. Empty lists explicitly clear settings. Two decisions may
share a period if they control separate fields. Duration and step count are
fixed. Invalid alternatives fail input validation.

Scenarios use unique IDs and positive weights normalized by their sum.
`well_connection_factors` multiplies geometrical connection factors by well
ID. Omitted wells keep their original values. `netback_per_sm3` optionally
replaces all three economic coefficients in one scenario. The same controls
apply to every scenario, with no foresight of which materializes. Each trial
starts from the original reservoir state and repeats all pressure matches,
aquifer updates, separator calculations and conservation checks. For a full
replay of a non-base scenario apply the connection factors to the original
wells before running its schedule.

### Cash flow and limits

Use one consistent currency. Let $q_k$ be the sum of all separator outlet
component vectors, including gas in liquid and oil in gas. Let $J_k$ be
the field sum of prescribed injection, excluding internal aquifer transfers.
Both use positive standard m³/s in their respective directions. Apply signed
`netback_per_sm3` $c$ to exports, for example a negative water value for
disposal, and nonnegative `injection_cost_per_sm3` $a$ to injections. The
scenario value at time zero uses end-of-step cash flows and continuous annual
discounting with `discount_rate_year_inv` $r\ge0$ and $Y=31557600$ s.

$$
V_s = \sum_k \exp(-r t_k/Y)\Delta t_k(c_s \cdot q_k - a \cdot J_k).
$$

Maximize either the probability-weighted `expected_npv` or the minimum
`worst_npv` across scenarios. Both objectives require **every** scenario
to satisfy all supplied `limits` at every accepted step. Bounds are inclusive.

| Optional limit | Quantity checked |
|---|---|
| `min_oil_sm3_s`, `max_water_sm3_s`, `max_gas_sm3_s` | Field standard component exports |
| `max_liquid_sm3_s`, `max_water_cut` | Standard oil plus water, and water fraction when liquid is flowing |
| `max_separator_gas_m3_s` | Free gas phase at local separator conditions |
| `max_injection_sm3_s` | Separate field limits on oil, water and gas injection |
| `min_flowing_bhp_pa` | Each flowing or BHP-limited well, excluding shut or closed wells |
| `min_tank_pressure_pa`, `max_tank_pressure_pa` | Each non-aquifer tank at step end |
| `max_separator_change_pa` | Absolute change since the preceding step, beginning at the second step |

### Evidence and limits of the search

For the example, pressure choices of 3, 5 and 7 MPa apply to periods 1
and 3. In period 2 the well can continue producing or shut and inject 8.64
standard m³ water into its tank. The weights are 3 for the original connection
and 1 for a 30% larger connection. Under the larger connection the first
3 MPa step delivers 0.00126093 standard m³/s of liquid against a limit of
0.00123. Later steps fall below that cap. Both 3 MPa policies are infeasible.
Of the four remaining choices, **5 MPa with continuous production** maximizes
expected value at 87,636.02 currency units, with worst-case value 82,145.63.

The [independent enumeration](../tests/test_optimize.py) uses 12 ordinary
production runs and differences cumulative ledgers to check each policy's
discounted value to $10^{-6}$ currency units. The [Rust tests](../tests/optimize.rs)
cover gas partition, binding limits, negative scores, ties, invalid inputs,
discount underflow and a failing hydraulic branch. The optimizer uses
Neumaier compensated summation for signed component cash, discounted
interval cash and probability-weighted scenario values. A regression
checks that equal-weight oil values of $10^{18}$, $1$ and $-10^{18}$
preserve the deciding term in three different scenario orders. Finite
precision still applies to each product and the final result.

The last decision varies fastest. Exact ties select the first candidate,
and `best_index` is zero-based. Each scenario lists accepted cash flows
and all limit violations. `infeasible` means completed solves violated
constraints. A failed simulation retains its completed prefix, an error and
no NPV. If any branch fails, `outcome` is `incomplete` and any returned
schedule is provisional. With no feasible policy the index and schedule are
null. The search caps inputs at 64 decision groups, 4,096 combinations,
8,192 scenario runs and 100,000 total simulated steps. An optimum applies
only to the enumerated alternatives and assumptions. This implementation
uses the tank and gathering-tree solver. It excludes native gridded forecasts,
power costs, continuous control optimization and feedback policies.

### Independent Darcy replay of selected schedules

The [source-tree example](../examples/native_optimizer.py) uses the
[matched synthetic fixtures](../bench/native/cases.py) and a local
[Darcy CPU build](native.md). Set both executables to run the
[full replay test](../tests/test_native_optimizer.py).

```sh
cargo build --release --locked
cargo build --release --locked --manifest-path native/Cargo.toml --target-dir target
export RUMBAL_BIN="$PWD/target/release/rumbal"
export RUMBAL_DARCY_BIN="$PWD/target/release/rumbal-darcy"
python3 examples/native_optimizer.py > target/native-optimizer.json
PYTHONPATH=python python3 -m unittest discover -s tests -p test_native_optimizer.py -v
```

For each matched single-completion fixture the optimizer evaluates three
alternatives at all periods sharing the initial separator setting. Retain
the fixture, lower the separator by 0.25 MPa, or set the shut list to P1.
The single base scenario uses the synthetic example's component netbacks,
injection costs and annual discount. It caps liquid at 0.02 standard m³/s,
free separator gas at 0.1 actual m³/s, water cut at 0.98 and adjacent
separator changes at 2 MPa.

Only the selected pressure and producer shut lists transfer to the native
driver. It retains the original deck, time grid, well conditions and
injector rate requests with BHP limits. The audit values actual native
export and injection increments from cumulative ledgers. A rate shortfall
or constraint breach produces a mismatch. Changed tank injections and
unsupported injector controls are rejected. Each period reports issues,
the controls used, cumulative component volumes and both cumulative NPVs.
The independent [physics comparison](../bench/native/compare.py) also checks
pressures, saturations, wells, connections and balances. Each cash-flow
error budget sums the absolute price times the permitted volume discrepancy
for each stream and component. Use the native rate tolerance of $10^{-6}$
times the larger of the predicted component rate and one FIELD unit per
day, then multiply by the accepted interval length.

The test covers 14 matched systems, 35 periods and 77 accepted steps.
The three multi-completion fixtures `vertical_lift`, `vertical_flood` and
`selective_entry` are reported as unsupported. The tank optimizer cannot
represent their common well pressures and vertical allocation. The replay
checks the chosen controls on an independent solver. It does not establish
the optimality of that schedule under Darcy or use any GPU execution.

## A staged route to larger models

1. The [single-cell comparisons](tank-verification.md) now cover the equilibrium black-oil tank. Retain these cases and the independent survey check as regression tests.
2. The [multi-cell comparisons](connected-verification.md) cover the graph, phase transitions and numerical aquifers. Extend to capillary pressure and compare displacement profiles under spatial refinement.
3. The [pipe solver](traverse.md) handles gas expansion and optional slip with independent spatial refinement. Test slip and heat-transfer closures against measured traverses before selecting a production default.
4. Extend the [native well comparisons](native-verification.md) to measured layer allocations and injection pressure histories. Use the [matched SPE9 intervals](spe9-native.md) to evaluate producer startup and crossflow during rate changes.
5. Verify derivatives and compare small constrained optimizations with exhaustive enumeration before scaling to larger studies.
