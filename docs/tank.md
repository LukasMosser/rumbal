# Solving a black-oil tank

A tank represents a single, uniformly mixed rock volume with one pressure. The [Rust implementation](../src/tank/mod.rs) conserves three standard components. Water occupies the water phase. Standard oil and gas can move between the oil and gas phases as pressure and composition change.

Run the [ten-day depletion case](../examples/black_oil.json) with `cargo run --locked --release -- run examples/black_oil.json`. For a rate-controlled producer use [the redissolution case](../bench/tank/cases/redissolution.json). The [Darcy comparison](tank-verification.md) checks each accepted step against a separate one-cell simulator.

## 1. Count components

Take a closed, isothermal tank with no capillary pressure difference. Let $V(p)$ be its pore volume, $S_\alpha$ the phase saturations, and $b_\alpha=1/B_\alpha$ the reciprocal formation volume factors. For every local m³ of oil phase, $b_o$ standard m³ of oil and $R_s b_o$ standard m³ of gas are present. The gas phase similarly carries vaporized oil. Component storage is

$$
U=V(p)\begin{pmatrix}
S_o b_o+R_v S_g b_g\\
S_w b_w\\
S_g b_g+R_s S_o b_o
\end{pmatrix},
\qquad S_o+S_w+S_g=1.
$$

The [property tables](tank-pvt.md) define both $b$ and $b/\mu$ as functions of pressure and composition. Define $I$ and $P$ as cumulative standard volumes injected and produced. For step length $\Delta t$, subtract prescribed withdrawals $q_f$ and add injections $q_i$. Before any end-of-step producer, the available amounts are

$$
M=U^0+I^n-P^n+\Delta t(q_i-q_f)=(O,W,G)^T.
$$

Use either a prescribed withdrawal or one well with a rate or BHP control. If $q$ is the component production rate of this well, backward Euler requires $M=U^{n+1}+\Delta t\,q^{n+1}$. An injection-only or prescribed transfer step sets $q=0$. Only accepted transfers enter subsequent balances.

## 2. Split once at a trial pressure

The well produces the phases present at the end of the step. Each phase has the same composition at the completion as in storage. Consequently **the sum of stored and produced fluid** can be split at the trial end pressure before calculating the rate. This eliminates the discrete phase choice from the outer nonlinear solve. It relies on instantaneous equilibrium, one common pressure and backward Euler evaluation of the producer.

Let $X$ denote the standard oil in the oil phase of this sum and $Y$ the standard gas in the gas phase. For the saturated ratios $R_s^*(p),R_v^*(p)$, the following cases cover all nonnegative inventories.

| Condition in priority order | $X,Y$ | Composition |
|---|---|---|
| No hydrocarbons | $0,0$ | Set both ratios to zero |
| $G\le R_s^* O$ with oil present | $O,0$ | $R_s=G/O$, $R_v=0$ |
| $O\le R_v^* G$ with gas present | $0,G$ | $R_v=O/G$, use $R_s^*$ for the absent oil phase, as in Darcy |
| Both phases present | Invert the system below | Both ratios saturated |

At a bubble or dew point the code allows a relative excess of 32 floating-point epsilons in the ratio comparison and caps that ratio at saturation. This keeps unit conversion and table interpolation roundoff from introducing a spurious phase in a shut-in tank. With a zero saturation ratio the excess allowed is zero.

For the last case, solve $O=X+R_vY$ and $G=Y+R_s X$ to obtain

$$
X=\frac{O-R_vG}{1-R_sR_v},\qquad
Y=\frac{G-R_sO}{1-R_sR_v}.
$$

Reject a near-singular split during table validation. Define $T=(X/b_o,W/b_w,Y/b_g)/V(p)$. These are volumes before implicit production, divided by pore volume, so their sum can exceed one. A prescribed-only step reduces to finding $p$ where they sum to one.

## 3. Eliminate the well rates

Let $J$ be a connection factor in m³ and $d=\max(p-p_{bh},0)$ the drawdown at the same datum. Darcy flow gives a local phase volume rate $Jd k_{r\alpha}/\mu_\alpha$. The standard principal rate in that phase is $u_\alpha=Jd k_{r\alpha} b_\alpha/\mu_\alpha$. Add dissolved and vaporized components to get

$$
q=(u_o+R_v u_g,\ u_w,\ u_g+R_s u_o)^T.
$$

Divide the three principal-volume balances by $V b_\alpha$. At fixed $p$ and $d$,

$$
S_\alpha+\lambda_\alpha k_{r\alpha}=T_\alpha,\qquad
\lambda_\alpha=\frac{\Delta t\,Jd}{V}\frac{b_\alpha/\mu_\alpha}{b_\alpha}.
$$

For water and gas the relative permeabilities are piecewise linear, nondecreasing functions of their own saturation. At tabulated pairs $(s_j,k_j)$ form the transformed coordinates $s_j+\lambda k_j$. Inverting by linear interpolation on this increasing axis gives $S$ and $k_r$ directly. Outside the table the permeability stays at the endpoint value, so $S=T-\lambda k_{end}$. This step is exact for the tabulated law.

For oil, take connate water $S_{wc}$ from the first water row. Set $a=\max(S_w-S_{wc},0)$ and $h=a+S_g$. The comparison uses Darcy's three-phase interpolation

$$
k_{ro}=\frac{a\, k_{row}(S_{wc}+h)+S_g\, k_{rog}(h)}{h}.
$$

Use the arithmetic mean of the two oil curves at $h<10^{-10}$ and zero oil-phase flow when oil is absent. This is an empirical saturation function. Measured relative permeability is needed to apply it to an actual formation. Compute $S_o=T_o-\lambda_o k_{ro}$. With those three trial occupancies the remaining residual in reservoir m³ is

$$
H(p)=V(p)\,[S_o+S_w+S_g-1].
$$

At fixed BHP use the supplied pressure. Under oil, gas or liquid rate control test the minimum BHP first. If deliverability is insufficient, the pressure bound controls, and all mobile components can flow. Otherwise bisect on drawdown from zero to $p-p_{min}$ to match the selected standard rate within $2\times10^{-14}$ relative error. For a liquid target the measured rate is $q_o+q_w=u_o+R_v u_g+u_w$ at standard conditions. This includes vaporized oil recovered at surface. The oil and water shares both respond to mobility and pressure. A zero target closes the well. Reversed drawdown gives zero production. The inversion assumes ordinary single-valued deliverability. Strongly nonmonotone empirical responses require a separate branch policy.

## 4. Solve and verify

[The pressure solver](../src/tank/solve.rs) evaluates the residual on a 32-interval mesh, the previous pressure and the primary pressure table knots inside the declared domain. A stable root has positive residual below it and negative above. The solver rejects missing brackets, sampled sign reversals inconsistent with stable storage and multiple sampled roots. This screen cannot rule out unsampled roots for pathological tables. A rigid tank containing only incompressible liquid with no pressure-dependent transfer gives no pressure information and fails as ambiguous.

A sample within four floating-point epsilons of unit filling is an exact candidate. For a bracket, bisect until the residual vanishes or the endpoints are adjacent floating-point pressures. Fail after 80 bisections or 90 drawdown iterations. Require $|H|/V\le 2\times10^{-13}$ and physical saturations. Normalize the three volumes together to remove residual roundoff without creating missing phases. The reported `volume_residual_m3` is the signed error before normalization.

Recompute $U$ from the final pressure, saturations and compositions. The step and cumulative residuals are

$$
e_{step}=U^{n+1}-U^n+\Delta P-\Delta I,\qquad
e_{cum}=U^{n+1}-U^0+P^{n+1}-I^{n+1}.
$$

Both must be below $10^{-10}\max(U_c^0+I_c,1\ \mathrm{standard\ m^3})$ in absolute value per component. A failed trial leaves the prior clock, inventories and transfers untouched. No timestep subdivision occurs inside this model.

## 5. Input, output and scripting

- Use `kind` equal to `black_oil`, `schema_version` equal to 1 and absolute `min_pressure_pa` and `max_pressure_pa` within the [PVT domain](tank-pvt.md). Supply `rock` and `pvt` in SI.
- Set `initial` with `pressure_pa`, `sw`, `sg`, `rs` and `rv`. Initial oil saturation is the remainder. For coexisting hydrocarbons supply the saturated ratios. In oil alone supply the actual Rs and zero Rv. In gas alone supply the actual Rv and saturated Rs or zero. In pure water set both to zero. Phase labels describe hydrocarbon presence, with `water` denoting no hydrocarbons.
- Each entry in `schedule` has `duration_s` and `steps`. Optional `injection_sm3_s` and `withdrawal_sm3_s` specify nonnegative component rates, each with `oil`, `water` and **total** `gas` in standard m³/s. Omitted streams are zero. Include any known water influx in injection. No dynamic aquifer or injection-well pressure model is implied.
- A `producer` has `connection_m3` and `control`. Use `type` equal to `bhp` with `pressure_pa`, or choose `oil_rate`, `gas_rate` or `liquid_rate` with `rate_sm3_s` and `min_bhp_pa`. The limits and rates apply to that period only. Provide `relperm.water_oil` and `relperm.gas_oil` with rows of `s`, `kr` and `kro`. See [a complete example](../bench/tank/cases/three_phase.json).
- The result `states` includes time zero and every accepted endpoint. All inventories, step errors and cumulative totals use the same standard volume basis. Rates are in standard m³/s. The `active_control` identifies a pressure-limited step. With no producer `bhp_pa` is null. Use a one-node reservoir in the [production solver](production.md) to couple a tank to a multiphase surface network.

With the Python environment from the [README](../README.md), inspect a trajectory directly.

```python
import json
from pathlib import Path
from rumbal import run

model = json.loads(Path("bench/tank/cases/redissolution.json").read_text())
for s in run(model)["states"]:
    print(s["time_s"] / 86400, s["pressure_pa"] / 1e6, s["sg"], s["balance_error_sm3"])
```

In Rust, call `BlackOil::run()` for the full schedule. For external control use `let mut sim = tank.start()?`, read `sim.state()`, then call `sim.advance(&period)?` once per subinterval. Clone the simulator to branch from an accepted state. The [rollback test](../tests/tank.rs) exercises this interface.

## 6. Independent hand check

The [standalone example](../examples/black_oil.json) starts with 2000 m³ pore volume at 20 MPa. Initial phase volumes of 1200, 500 and 300 m³ contain 1000 standard m³ oil, 500 water and 130000 gas including solution gas. Ten daily steps remove 200 standard m³ oil and 29500 gas and add 100 water. This combines the 10 injected and 90 influx terms of the [oil survey audit](oil-balance.md).

At 15 MPa the table gives $R_s=80$. The remaining 800 standard m³ oil contains 64000 standard m³ dissolved gas, leaving 36500 free. The three occupied volumes are $800(1.17)=936$, $600(1.01)=606$ and $36500(0.012)=438$ m³. They sum to 1980 m³, exactly the prescribed rock curve at that pressure. Rumbal recovers this pressure from the transfers. The survey audit takes it as given. Dividing the volumes by 1980 gives the saturation test targets.

Independent tests also check the ideal-gas limit, a pure-water quadratic rock solution, a manufactured wet-gas inventory, a closed tank, a linear BHP-controlled analytical recurrence and rejected-step rollback.

## 7. Checking the timestep size

Two implementations can agree closely on a daily solution while both miss a faster pressure response. In the [linear storage test](../tests/tank.rs), take pure dead oil with $U_o=U_{ref}+C(p-p_{ref})$, constant mobility, constant BHP and standard rate $q_o=K(p-p_{bh})$. Conservation gives $C\dot{p}=-K(p-p_{bh})$. For $\lambda=K/C$ the continuous and backward Euler drawdowns at time $t$ are

$$
d(t)=d_0\exp(-\lambda t),\qquad d_n=d_0(1+\lambda t/n)^{-n}.
$$

Start at 20 MPa with 12 MPa BHP, $C=2.5\times10^{-5}$ standard m³/Pa and $K=10^{-10}$ standard m³/(s Pa). After six days the continuous pressure is 13.005859 MPa. The discrete prediction exceeds it by 66.93, 33.63 and 16.85 kPa with 32, 64 and 128 equal steps. The test checks a coarse-to-fine error ratio between 1.95 and 2.05 on both refinements. This is the expected first-order behavior for smooth flow. Repeat a refinement study for the quantities of interest when controls or phases change.
