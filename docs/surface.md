# Surface networks and artificial lift

The `surface` case solves steady, isothermal black-oil flow from rate-controlled
wells to one fixed-pressure separator. Use the [worked case](../examples/surface.json)
to run an electrical submersible pump (ESP), gas lift, two risers and parallel
flowlines. An inlet regulator limits the short line to 2 kg/s. All pressures are
absolute Pa. The three standard volume rates are oil, water and **total** gas in
standard m³/s, on the same basis as the [PVT tables](tank-pvt.md).

```sh
cargo build --locked
target/debug/rumbal validate examples/surface.json
target/debug/rumbal run examples/surface.json
```

With `PYTHONPATH=python` and `RUMBAL_BIN=target/debug/rumbal`, vary a pump
setting while leaving well production and the separator boundary fixed.

```python
import json
from pathlib import Path
import rumbal

case = json.loads(Path("examples/surface.json").read_text())
pump = next(e for e in case["network"]["links"] if e["id"] == "pump")
for speed in (0.85, 1.0):
    pump["machine"]["speed_ratio"] = speed
    result = rumbal.run(case)
    print(speed, result["pressures_pa"]["W1"], result["shaft_power_w"])
```

## Flow and pressure equations

Each link has a unique `id`, `from` and `to` node names and a
[pipe](traverse.md). Internal nodes are inferred. Multiple links can share both
endpoints. A branch may split, cross to another branch and rejoin. Orient each
link in its expected flow direction. Every route must lead to the separator.
A directed recycle, an unreachable source or a loop with inconsistent net rise
is rejected. For a flowing junction every outgoing fraction must be positive.
Omit closed links. A zero-feed junction uses each pipe's specified static
column and requires equal pressure heads across competing routes.

Let `q` be the standard component vector at a node, summed over incoming links,
well production and metered lift gas. A perfectly mixed splitter sends
`q_i = x_i q` into each outlet with `sum(x_i) = 1`. The standard component
densities give `m_i = dot(rho_std, q_i)` in kg/s. Local phase volumes and
slip can change along a pipe. Standard component rates are conserved. An
ideal [separator flash](gathering.md) partitions the terminal stream.
`well_feed_sm3_s` excludes lift gas. `separator.feed_sm3_s` includes it.
The net produced gas equals total separator gas component in **all** outlets
minus `lift_gas_sm3_s`.

In flow order the equipment on each link is an optional inlet flow regulator,
an optional machine, the pipe and an optional outlet choke. The pressure
residual in Pa is

```text
R = p_from - p_to + machine_gain - regulator_drop
    - gravity - friction - acceleration - choke_drop.
```

Given the split fractions, a forward pass computes all component rates.
A reverse pass reconstructs each required inlet pressure from the receiving
pressure. For `k` unrestricted outlets the last fraction closes the sum.
The `k-1` independent residuals are differences between each required inlet
pressure and the final outlet's requirement. The solver iterates all these
equations together with a finite-difference Newton method, partial pivoting
and backtracking inside the positive flow and PVT domain. Positive
`initial_weight` values on outgoing links are normalized as a starting guess.
The default is equal weighting. If a starting point exceeds the PVT range
or an equipment operating limit, supply a feasible initial split. Even
when route pressures already agree, the solver checks the local split
Jacobian for singularity. For example, two identical lossless horizontal
pipes cannot determine how to divide positive flow. A failed solve emits
no partial result.

### Capacity constraints

`max_mass_rate_kg_s` models an ideal inlet valve on an outgoing splitter
branch. The allowed operating conditions satisfy

```text
capacity - m_i >= 0,  regulator_drop >= 0,
(capacity - m_i) regulator_drop = 0.
```

The solver begins with open valves. At a violation it fixes that branch's
fraction to `capacity / m_node` and resolves the remaining flow. A strong
pump may prevent positive flow through both routes while all valves are
open. If the open solve stalls, the solver can try a regulator on a route
requiring less upstream pressure. The constrained solution must satisfy
the full pressure and flow balances. A valve requiring a negative pressure
loss reopens. A branch reaching its limit
without additional pressure loss can remain open. If all available outlets
are full, excessive demand fails. The implementation can redistribute flow
at the regulator's own splitter. To control a parallel path, put the limit
at the start of that path. A limit on a single outlet is a feasibility
check. `max_separator_mass_kg_s` and `max_shaft_power_w` similarly reject
infeasible requests without changing well rates. Shaft power includes both
link machines and lift-gas compressors.

## Equipment equations

All devices are lumped. The pipe computes the machine discharge pressure after
the outlet choke has been accounted for. The equipment models neglect port
kinetic energy changes except in the orifice calculation. The network assumes
thermal equilibration before the next pipe. It does not predict temperatures,
heat duties or unstable operating regions.

### Liquid pump

Use `machine.kind = "esp"`, reference `shutoff_head_m = H0` and
`runout_m3_s = Q0`, speed relative to reference `speed_ratio = s`, and
shaft-to-hydraulic `efficiency = eta`. Assume a quadratic reference curve
through the shutoff and runout points. At equal geometry scale flow with
speed and head with speed squared. [US DOE variable speed pumping guide](https://www.energy.gov/sites/prod/files/2014/05/f16/variable_speed_pumping.pdf#page=6)

```text
H(Q,s) = s² H_ref(Q/s) = H0 [s² - (Q/Q0)²]
p_discharge - p_suction = (m/Q) g H
shaft_power = Q (p_discharge - p_suction) / eta
```

The suction pressure is a bracketed root with liquid rate `Q` from suction
PVT and `g = 9.80665 m/s²`. Free gas, zero flow, negative head and an
unbracketed suction pressure fail. The curve describes a specified pump.
It provides no cavitation, gas handling or motor limit prediction.

### Compression and gas lift

Use `machine.kind = "compressor"` on a positive dry-gas stream. Specify
`pressure_ratio = r >= 1`, `heat_capacity_ratio = k > 1` and isentropic
`efficiency = eta`. Take suction density from PVT. Approximate the compression
path by `p v^k = constant` with specific volume `v`. Integrating `v dp` from
suction to discharge and multiplying by mass flow gives

```text
p_discharge = r p_suction
shaft_power = p_suction Q_suction [r^a - 1] / (a eta),  a = (k-1)/k.
```

The path approximates a constant heat capacity ratio gas.
[NASA compressor thermodynamics](https://www.grc.nasa.gov/www/k-12/airplane/compth.html)
Real-gas departure enthalpy, compressor maps and surge are outside this model.

Each `network.gas_lift` entry adds a specified positive `gas_sm3_s` to one
`node`. Split the well column there to choose injection depth. Supply
`supply_pressure_pa` at the valve or at the inlet of its optional
`compressor`, which uses the three parameters above. The metering valve
requires `p_injection - p_node >= min_valve_drop_pa`, with default minimum
zero. The supplied pressure excludes any upstream transport losses. The
additional gas changes the flash, hydrostatic head, friction and acceleration
in every downstream segment. Injection rates and valve settings are inputs.
The model excludes annulus dynamics, unloading and automatic valve selection.

### Chokes

The effective area `A` equals `area_m2` times `opening_fraction` times
`discharge_coefficient`. For liquid, omit `heat_capacity_ratio`. Assume
a nonflashing liquid and use the receiving pressure's local volume rate.
Equating kinetic energy per volume to the loss gives
`drop = rho (Q/A)² / 2 = m Q / (2 A²)`. A free gas phase is rejected.

For dry gas specify `heat_capacity_ratio = k`. With negligible approach
velocity, upstream stagnation pressure `p0` and density `rho0` from PVT,
combine isentropic expansion energy with continuity at the throat.
The maximum mass flux occurs at Mach one.
[NASA choking derivation](https://www.grc.nasa.gov/www/k-12/airplane/mflchk.html)

```text
b = max(p_downstream/p0, [2/(k+1)]^[k/(k-1)])
m² = A² 2 k/(k-1) p0 rho0 [b^(2/k) - b^((k+1)/k)].
```

Solve for `p0` within the PVT interval. `sonic` marks the critical regime.
Both choke laws are single-phase approximations. Multiphase critical flow,
flashing and cavitation require additional closures.

## Coupling and verification

Rust `SurfaceNetwork::solve` accepts a fluid, standard component rate map and
separator pressure. `surface::match_surface_pressures` uses the same reduced
BHP iteration and reservoir trial callback as `production::match_pressures`.
Return a trial and produced component map from an unchanged accepted reservoir
state for each evaluation. Commit only the matched reservoir trial. The
returned `PressureTrial.gathering` holds the `SurfaceReport`. Existing
`production` JSON cases use their original gathering tree. The surface callback
is a Rust integration point for tank or Darcy adapters.

`cargo test --locked --test surface` checks a manufactured two-loop bridge,
parallel branches with and without capacity, static columns, ESP head and
power, compressor work, liquid losses and gas choking against an independent
Mach-number calculation. A linear inflow callback exercises BHP matching with
and without a pressure floor. `tests/test_surface.py` checks scripting, CLI
parity, controls and rejection paths. The analytical checks use synthetic data.
They do not establish field accuracy or hardware operating limits.

In the worked case the 6.52 kg/s separator feed includes 0.18 standard m³/s of
lift gas. The 2 kg/s short branch dissipates approximately 44.885 kPa in its
regulator. Total shaft power is about 18.250 kW. The reference run yielded
a maximum absolute pressure residual of `9.94e-8` Pa and zero reported net
component and mass residuals at the network boundary. The loop target is
`1e-7` Pa. The report includes pipe integration residuals. Net component and
mass closure are checked to `1e-11` of the respective inlet rates. Inspect
`balance_error_sm3_s`, `mass_error_kg_s`, `max_abs_pressure_error_pa` and
the individual link reports for each operating point.

## Frozen-mixture chokes

Use the `multiphase_surface` case with the same fields as `surface` plus a
`gas_exponent` in (1, 2]. For example, change the case kind in the worked
surface input, set the exponent to 1.27 and add this restriction to the
tubing link.

```json
{"choke":{"area_m2":0.0006,"opening_fraction":0.5,"discharge_coefficient":0.8}}
```

The Rust entry points are `SurfaceNetwork::solve_multiphase` and
`Choke::mixture_upstream`. Explicit dry-gas restrictions and the original
`surface` case retain their phase checks. At a trial upstream pressure p,
use the equilibrium inlet split. Let L and G be inlet liquid and gas volume
rates divided by total mass rate in m³/kg. Freeze composition, assume no
slip, incompressible liquid and polytropic gas expansion with exponent k.
With throat ratio r and a = (k − 1)/k the specific work and mass flux are

```text
w = p [L (1 − r) + G (1 − r^a) / a]
J = sqrt(2 w) / (L + G r^(−1/k))
```

Maximize J over receiver pressure divided by p through 1, then solve for
the upstream pressure at which effective area times peak flux delivers
the requested mass rate. The sonic flag indicates a critical restriction.
Pipe stations and the separator re-equilibrate the conserved components.
The throat model neglects inlet velocity, phase transfer during expansion
and cavitation. See [the frozen-flow derivation](https://www.sciencedirect.com/science/article/pii/S0967066121002513).

Run `cargo test --locked --test mixture` to check the incompressible limit,
the dry-gas sonic limit, mixed critical flow against a direct pressure scan
and component closure in a network with parallel links.
