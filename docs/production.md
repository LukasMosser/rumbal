# Integrated black-oil production

The `production` case predicts how a separator setting changes well rates and reservoir depletion during the **same** timestep. The [Rust implementation](../src/production/integrated.rs) uses a graph of [communicating tanks and aquifers](connected.md), [multiphase tubing and flowlines](traverse.md), a [gathering tree and equilibrium separator](gathering.md). The [native Darcy adapter](native.md) shares the [pressure solve](../src/production/matching.rs) and gathering equations while Darcy supplies gridded reservoir and well responses.

## Run a forecast

```sh
cargo build --release --locked
target/release/rumbal validate examples/production.json
target/release/rumbal run examples/production.json > target/production.json
export PYTHONPATH=python RUMBAL_BIN=target/release/rumbal
```

Read the [input](../examples/production.json) or run a sensitivity study from Python. Each evaluation starts at the same initial state.

```python
import json
from pathlib import Path
import rumbal

case = json.loads(Path("examples/production.json").read_text())
for mpa in (3, 4, 5):
    case["schedule"][1]["separator_pressure_pa"] = mpa * 1e6
    result = rumbal.run(case)
    day4 = result["states"][3]
    q = day4["gathering"]["separator"]["feed_sm3_s"]
    print(mpa, day4["bhp_pa"]["P1"] / 1e6, q["oil"] * 86400,
          result["states"][-1]["exported_sm3"]["oil"])
```

The supplied forecast connects producers P1 and P2 in the outer cells of a three-tank system to two wellheads, a manifold and a common trunk. Each tubing string rises 1,524 m in 1,600 m measured length. The trunk is 1,600 m long with an 85 mm inside diameter. All pressures are absolute.

| Day | Separator MPa | Field oil, standard m³/day |
|---:|---:|---:|
| 1 | 3 | 76.576 |
| 3 | 3 | 74.612 |
| 4 | 5 | 63.456 |
| 6 | 5 | 62.058 |
| 7 | 3 | 71.551 |
| 8 | 3 | 70.773 |

Across the eight days the three separator ports deliver 557.341 standard m³ oil component, 238.300 water and 1,047,840.943 gas. The difference between days 3 and 4 includes depletion. To isolate the pressure effect, compare the day-four results of the Python runs above.

## 1. Couple pressure and flux at one datum

Use a common isothermal PVT description, standard densities and reference conditions. The state of reservoir cell $j$ determines phase pressures, saturations, formation volume factors $B_\alpha$, viscosities $\mu_\alpha$, relative permeabilities $k_{r\alpha}$ and solution ratios $R_s,R_v$. With negligible capillary pressure all phases share $p_j$.

Integrating radial Darcy flow to a completion gives a geometrical connection factor $I$ in m³. For a centered completion in a uniform layer with a prescribed outer boundary it is $2\pi kh/(\ln(r_e/r_w)+s_k)$, with permeability $k$, thickness $h$ and dimensionless skin $s_k$. The effective radius depends on how the reservoir pressure is defined. Supply the appropriate `connection_m3` for the tank or grid. The driver does not infer it from pipe diameter.

Let $b_i$ be the trial bottomhole pressure (BHP) at the depth of well $i$'s block. For phase $\alpha$, convert the local Darcy volumetric rate to standard principal-component rate by dividing by $B_\alpha$. With a non-return valve this gives

$$
u_{i\alpha}= I_i \frac{k_{r\alpha}}{\mu_\alpha B_\alpha} \max(p_j-b_i,0),
\qquad
\mathbf Q_i=(u_{io}+R_v u_{ig},\ u_{iw},\ u_{ig}+R_s u_{io}).
$$

Positive $\mathbf Q_i$ leaves the reservoir. Evaluate every factor at the **end** state returned for this trial. The reservoir owns the completion pressure loss. The tubing begins at $b_i$. Applying another inflow law here would duplicate the drawdown.

For component $c$ in cell $j$, integrate conservation over an interval of length $\Delta t$. Backward Euler gives

$$
U_{jc}^{n+1}-U_{jc}^{n}
=\Delta t\left(F_{jc}^{n+1}+J_{jc}^{n+1}
              -\sum_{i\in j}Q_{ic}^{n+1}\right).
$$

$U$ is component inventory, $F$ net intercell and aquifer inflow and $J$ prescribed injection. The [connected solver](connected.md) solves these equations with pore filling, pressure-dependent equilibrium and dynamic aquifer storage. For an integrated aquifer influx, $F$ includes the interval amount divided by $\Delta t$.

## 2. Return a pressure from the surface

On the surface, conservation at a mixer adds incoming component vectors. Recompute local phase volumes and mass flux from the sum. The [pipe equation](traverse.md) follows from steady axial momentum conservation with depth positive downwards. Between inlet and outlet,

$$
p_{\mathrm{in}}-p_{\mathrm{out}}
=\int_0^L\left(-\rho_h g\,\frac{dd}{ds}+G_f\right)ds
 + M_{\mathrm{out}}-M_{\mathrm{in}}.
$$

Here $s$ is measured distance, $d$ is depth, $\rho_h$ is the in-situ holdup-weighted density, $G_f$ is the wall-friction gradient and $M$ is the sum of phase momentum fluxes per unit area. Add the specified local fitting loss downstream of each pipe. Working upstream from separator pressure $p_s$ gives an inlet pressure $P_i(\mathbf Q,p_s)$ at every completion, including all shared pressure losses. Segment profiles show where gas evolves or condenses. Stagnant pipes use prescribed static density.

For each open well, the pressure equality with an optional minimum BHP $b_i^{\min}$ is

$$
r_i(\mathbf b)= b_i -
\max\left(P_i(\mathbf Q(\mathbf b),p_s), b_i^{\min}\right)=0.
$$

With no minimum the second argument is zero. The nonnegative difference between this target and $P_i$ is the pressure held by an ideal adjustable restriction at the completion. It has no storage or energy equation. Under flowing conditions it dissipates that excess pressure. At zero flow it can sustain a static pressure difference.

## 3. Solve and commit one interval

1. Start with the previous accepted BHPs, using `initial_bhp_pa` on the first step or after a scheduled shut-in. For a failed initial evaluation, the Rust solver tries up to ten successive midpoints toward the upper pressure bound.
2. For **every** candidate vector, clone the last accepted reservoir state. Advance the entire reservoir one step with these BHPs. Pass the end rates to the gathering calculation and form the residuals.
3. Perturb one BHP at a time by $\max(0.1\ {\mathrm{Pa}},10^{-5}b_i)$ within the fluid range. Try the other sign if needed. Every column of the Jacobian includes both subsurface interference and the shared surface response.
4. Solve $D r\,\delta b=-r$ with partial pivoting. Project to the pressure interval, then halve the correction as needed for a decrease in the maximum residual. A previously static well can switch to a much lighter flowing column. Permit one such transition per well per interval without a decrease. This changes the iteration path only. The same acceptance tests apply to all roots.
5. Require every pressure mismatch to be at most $10^{-4}$ Pa within the 32-iteration loop. The accepted separator exports must pass the component checks below. Only then commit the reservoir, aquifer state, BHP guesses and exports together. Failure leaves the state available for retry.

This method targets small production systems. It uses a dense pressure Jacobian and requires at least one additional reservoir evaluation per perturbed well. The Darcy CLI variant has [separate stopping and replay rules](darcy-production.md).

## 4. Close the component ledger

For each component $c$, integrate the three outlet streams over the accepted interval,

$$
\Delta E_c = \Delta t\sum_{\alpha} Q_{\alpha,c}^{\mathrm{port}},
\qquad E_c^{n+1}=E_c^n+\Delta E_c.
$$

Both gas in the liquid port and oil in the gas port count. These are component exports at a common standard basis. They are different from separator-condition phase volumes or final saleable products after further processing.

Let $U$ include all cells and stored analytical aquifer water, $W$ be cumulative reservoir production and $A$ be cumulative injection. Internal transfers cancel. Check $\Delta E-\Delta W$, $E-W$, $\Delta U+\Delta E-\Delta A$ and $U-U^0+E-A$ separately. For each component the absolute tolerance in standard m³ is $10^{-10}\max(1,U^0+A)$. The connected solver and separator also check their own local balances.

## 5. Inputs and state API

- Use `kind: "production"` and `schema_version: 1`. The `reservoir` object follows [connected black oil](connected.md) with its own version, no nested `kind` and an empty `schedule`. A single tank uses one entry and an empty `connections` array. The reservoir PVT interval must span all surface, tubing and reservoir pressures.
- `network` defines the source IDs, pipe links and a single separator. `separator_depth_m` defaults to zero. For every well the separator depth plus the sum of link rises must match the tank depth within $10^{-6}$ m. The graph permits merges and successive pipe sections. It excludes splits and loops.
- Each `wells` record maps `id` to a distinct producing `tank` and supplies `connection_m3`, `initial_bhp_pa` and optionally `min_bhp_pa`. Numerical aquifers cannot host producers.
- Each `schedule` period gives `duration_s`, `steps` and `separator_pressure_pa`. The period uses equal intervals. Optional `shut_wells` lists producer IDs. The optional `controls` list takes one `tank` and `injection_sm3_s` vector per injector. Prescribed withdrawals and additional producers would bypass the separator and are rejected.
- `initial` contains the starting reservoir. Each `states` entry is one endpoint with `time_s`, `dt_s`, `reservoir`, `gathering`, `trials`, per-well `bhp_pa`, `rates_sm3_s`, `restriction_pa`, `pressure_residual_pa` and `modes`. The cumulative and interval ledger appears in `exported_sm3`, `transfer_error_sm3`, `balance_error_sm3` and `step_error_sm3`.
- `flowing` denotes positive delivery, `bhp_limit` a flowing well held at its floor, `closed` zero flow under the available drawdown and `shut` a prescribed zero-flow branch. For `shut`, the well control is removed from the reservoir. The reported network-side static BHP gives the tubing pressure, with no implication that the isolated reservoir has the same pressure.

In Rust, `Production::start()` returns a cloneable simulator. `advance(&period)` takes **one** interval of `duration_s / steps` and returns a `Step`. Inspect `state()` and `exported_sm3()` or branch the accepted state with `clone()`. `Production::run()` applies the entire schedule. The [integration tests](../tests/integrated.rs) give runnable examples of branching, shut-in, restart, injection, pressure restrictions and retry.

## Limits of interpretation

There can be more than one feasible operating point. In the [restart case](../bench/production/cases/restart.json), a 14 MPa separator and 30 MPa initial BHP guess lead to a closed column. Starting at 6 MPa gives a flowing root at 16.055 MPa BHP. The same equations permit both. Initial guesses, prior operating state and stagnant column density matter. The steady model does not predict startup dynamics or stability.

The [verification suite](production-verification.md) measures numerical disagreement and resolution effects on specified problems. Field decisions also require validation of completion productivity, fluid properties, pressure and holdup against independent observations. Thermal effects, transient wellbore and pipeline storage, slugging, critical flow and artificial lift remain outside this implementation.
