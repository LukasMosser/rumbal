# Multiphase production with Darcy CLI replay

This earlier CPU comparison uses the standalone Darcy executable. For direct rates, multi-completion wells, water and gas injection or GPU solves use the [native interface](native.md).

The [Python driver](../python/rumbal/production.py) replaces the tank solve with Darcy's CPU reservoir simulation. At each timestep it solves for all producer bottomhole pressures (BHPs) simultaneously. Darcy supplies cell states, production rates and cumulative withdrawals. Rumbal supplies the common fluid description, tubing and flowline pressure requirements and separator flash. The control crossing this boundary is the separator pressure.

## Run a paired case

Use Python 3.10 or later and a separate Darcy checkout that reports all block variables with `--blocks`. The [example pair](../bench/production/cases/shared_manifold.json) uses [a three-cell FIELD deck](../bench/production/cases/shared_manifold.DATA.in) and two producers feeding a common manifold.

```sh
cargo build --release --locked
cargo build --release --locked --manifest-path ../darcy/Cargo.toml --bin darcy
export PYTHONPATH=python
export RUMBAL_BIN=target/release/rumbal
export DARCY_BIN=../darcy/target/release/darcy
case_path=bench/production/cases/shared_manifold
python3 -m rumbal.production "$case_path.json" "$case_path.DATA.in" > target/shared.json
python3 -m unittest discover -s tests -p test_production.py -v
```

The CLI also takes `--rumbal` and `--darcy` executable paths. It prints one JSON report on success. On failure it exits with status 2 and explains the error on stderr. The corresponding Python function accepts `binary=` and `darcy=` overrides.

```python
import json
from pathlib import Path
from rumbal.production import solve

base = Path("bench/production/cases/shared_manifold")
case = json.loads(base.with_suffix(".json").read_text())
report = solve(case, base.with_suffix(".DATA.in"))
for s in report["states"]:
    print(s["time_s"] / 86400, s["bhp_pa"]["P1"] / 1e6,
          86400 * s["production_sm3_s"]["oil"])
```

On day 3, the separator is at 3 MPa, P1 requires about 4.760 MPa and the field produces 74.61 standard m³/day of oil. On day 4, the separator rises to 5 MPa, P1 requires about 6.684 MPa and field oil production falls to 63.46 standard m³/day. Day 7 restores the original separator setting with the depletion history intact.

Run `python3 bench/production/compare.py` for the [full paired comparison](../bench/production/compare.py) against live Darcy. To check a new Rumbal build against the recorded Darcy observations, use `python3 bench/production/compare.py --saved`. Both produce timestep tables and a summary under `target/production-results`.

## Reservoir and network boundary

Give the driver a trusted Darcy template through the terminating slash of `COMPDAT`. The driver appends BHP controls, timestep records and `END` in a temporary file. Use the [case generator](../bench/production/cases.py) to keep the reservoir deck and JSON description consistent.

* Use an all-active Cartesian grid in FIELD units. Supply uppercase keywords, grid dimensions in `DIMENS` and values of `TOPS` and `DZ` for every block, with explicit values or numeric repeats. The JSON tank order is global block order, I fastest, then J, then K.
* Put only `WELSPECS` and `COMPDAT` after `SCHEDULE`. Use the explicit columns in the example, uppercase producer names, OIL or GAS, a single open completion per producer and a positive specified connection factor. The reference depth must coincide with the completed block centre and the tubing inlet. The network's total rise to the separator uses the same datum.
* Use open producers with BHP solved from the network. A well can reach zero flow against backpressure. Separate controls, prescribed shut-ins, minimum BHP restrictions, injectors, well multipliers and an embedded reservoir schedule are unsupported. Represent aquifer support by connected water cells.
* The bridge checks the well map, depth, grid size and connection factors. Darcy uses its deck for the initial state, rock, fluid, relative permeability and grid communication. Ensure these match the JSON reservoir when comparing models. The bridge does not translate or prove equivalence of general decks.

Let $u_o=u_w=0.158987294928$ m³/STB, $u_g=28.316846592$ m³/Mscf, $D=86400$ seconds/day and $C=6894.757293168$ Pa/psi. Rates in FIELD units are multiplied by $u_c/D$, volumes by $u_c$, solution gas ratio by $u_g/u_o$ and vaporized oil ratio by $u_o/u_g$. The explicit connection factor converts as $W=W_{FIELD}u_o 10^{-3}/(D C)$ in m³. The factor $10^{-3}$ converts cP to Pa s.

For one producer the field rates are its component rates. For multiple producers Darcy's CSV gives only field totals, so recover each allocation from the printed end state in the completed block. The standard phase rate is Darcy's drawdown law with phase mobility $k_{r\alpha}/\mu_\alpha$ divided by the formation volume factor $B_\alpha$,

$$
q_\alpha = W\max(p_{cell}-b,0)\frac{k_{r\alpha}}{\mu_\alpha B_\alpha},
\qquad
Q=(q_o+R_v q_g,\ q_w,\ q_g+R_s q_o).
$$

The [completion calculation](../src/production/completion.rs) uses the supplied PVT and relative permeability tables. Pressure and ratios must agree with the phase state within the precision of the printed data. For gas-bearing blocks with water plus gas saturation within $1.1\times10^{-10}$ of unity, the allocation treats oil as absent to allow for rounding of both printed saturations. The sum of the computed rates is checked component by component against Darcy. These allocations are passed directly to the gathering network without rescaling. The completion pressure drop is already handled inside Darcy.

## Implicit pressure feedback

For accepted history $H_n$ and trial BHP vector $b$, run Darcy on $H_n$ followed by one backward Euler step with BHPs $b$. Let $Q(b)$ denote the resulting producer rates. The steady network maps these rates and the scheduled separator pressure $p_s$ back to required inlet pressures $P_i$. Solve

$$
r_i(b) = b_i - P_i(Q(b),p_s) = 0.
$$

Start with `initial_bhp_pa` or the previous accepted BHPs. Perturb one pressure at a time by $\max(10\ \mathrm{Pa},10^{-5} b_j)$, reversing direction near the upper fluid pressure bound. Every perturbation recomputes the entire reservoir and gathering network. This retains the effects of communication between cells and of a shared trunk line. Solve the full system $J\Delta b=-r$ by partial pivoting. Limit trial pressures to the fluid range and halve the update until the maximum absolute residual falls. When a previously static well begins flowing, its column density can jump. Allow one such switch per producer per timestep without a residual decrease. The [restart case](production-verification.md) exhibits both static and flowing roots. Accept at most 20 Newton updates and require every BHP mismatch and the maximum link pressure mismatch to be at most 0.001 Pa. A singular Jacobian, stalled iteration or out-of-domain solution can prevent convergence.

Only the converged BHP vector and its report extend the accepted history. Every subsequent trial must reproduce every previously accepted CSV row exactly. Prefix replay avoids modifying Darcy or depending on checkpoint state. For $N$ steps with $m$ trials per step it costs $mN(N+1)/2$ reservoir timesteps. Use it for small verification and scripting cases.

## What an accepted report establishes

The `darcy_production` schema version 1 report contains one entry in `states` for each accepted endpoint, beginning with the first nonzero time. `time_s` and `dt_s` are elapsed time and interval duration. `tanks` contains `id`, `pressure_pa`, `so`, `sw`, `sg`, `rs` and `rv` from Darcy for every block. `bhp_pa`, `rates_sm3_s` and `pressure_residual_pa` are indexed by well. `gathering` contains the full network and separator report. `trials` counts evaluations for this endpoint, including pressure perturbations and line searches. Only accepted intervals contribute transfers.

The driver requires all block pressures within the supplied fluid interval, matching times and BHPs, exactly one accepted reservoir step per output row and zero internal retries. Darcy's maximum cell convergence and material balance metrics must each be at most $10^{-11}$. Component quantities use keys `oil`, `water`, `gas`.

| Report fields | Check |
|---|---|
| `production_sm3_s`, `produced_sm3`, `injected_sm3` | Darcy field end rates times the interval must equal native cumulative increments within CSV rounding and floating-point tolerance. Injection is zero. |
| `inventory_error` | Darcy's signed component discrepancy, final inventory minus initial inventory plus production, divided by the largest of initial inventory, production and one FIELD unit. Absolute limit $10^{-8}$. |
| `allocation_error_sm3_s` | Sum of well rates minus field rate. Absolute limit $2\times10^{-7}$ times the larger of the field rate and one FIELD volume unit/day. |
| `exported_sm3`, `transfer_error_sm3` | Integrate all three separator outlets on a component basis. Compare the result with native cumulative production using the same relative limit, with the one-unit/day floor integrated over elapsed time. |

Each separator feed must also match the allocated rates and the sum of the three outlet streams to $10^{-11}$ with the same rate floor. Small nonzero cumulative transfer differences can arise from the ten-decimal FIELD samples used to reconstruct individual well rates. Agreement tests the reservoir coupling and transfer accounting. Both reservoir paths share the same network solver, so these comparisons alone cannot establish the accuracy of the physical lift model.
