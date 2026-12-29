# Multiphase well and pipe pressure traverse

Given an outlet pressure and standard oil, water and gas component rates,
`multiphase_lift` computes the inlet pressure required to deliver that stream.
For a tubing string the inlet is the completion and the outlet is the wellhead.
The same [Rust implementation](../src/multiphase.rs) handles a flowline via
`Pipe::traverse(&fluid, rate_sm3_s, outlet_pressure_pa)`. It has no persistent
state. A failed solve returns an error without committing a partial path.

Run the [live-oil example](../examples/multiphase_lift.json) and the
[verification cases](../tests/multiphase.rs) from the repository root.

```sh
cargo run --locked -- run examples/multiphase_lift.json
cargo test --locked --test multiphase
```

The example delivers 0.003, 0.001 and 0.24 standard m³/s of oil, water and
gas through 2,200 m of tubing, rising 2,100 m. The mass rate is 3.664 kg/s.
The 32-segment calculation requires **18.06905 MPa** at the completion to
deliver at **5 MPa**. About 12.788 MPa goes to elevation, 0.281 MPa to wall
friction and 834 Pa to acceleration. Gas starts to come out of solution below
15 MPa. Its outlet holdup reaches 0.585. These are numerical results for the
supplied isothermal tables and closures.

## Component conservation and local equilibrium

Use absolute Pa, m, s and kg. Each `rate_sm3_s` entry must be nonnegative in
the inlet-to-outlet direction. The steady balance over a slice with no side
streams gives $dQ_c/ds=0$ for each standard component $c$. At pressure $p$
the [tank PVT model](tank-pvt.md) partitions the stream with the same
equilibrium rules as the reservoir. Let $X$ be standard oil in the oil phase
and $Y$ standard gas in the gas phase, both per second. Then

$$
Q_o=X+R_vY,\qquad Q_g=R_sX+Y,\qquad
(q_o,q_w,q_g)=(B_oX,B_wQ_w,B_gY).
$$

With both hydrocarbon phases present, use saturated $R_s,R_v$ and solve the
two linear equations with determinant $1-R_sR_v>0$. With oil alone, $X=Q_o$
and $R_s=Q_g/Q_o$. With gas alone, $Y=Q_g$ and $R_v=Q_o/Q_g$. Water can
flow alone or with either branch. The standard component densities
`fluid.density_kg_m3` give the local phase densities

$$
\rho_o=\frac{\rho_o^*+R_s\rho_g^*}{B_o},\qquad
\rho_w=\frac{\rho_w^*}{B_w},\qquad
\rho_g=\frac{\rho_g^*+R_v\rho_o^*}{B_g}.
$$

Multiplying by local phase rates and adding recovers
$\sum_\alpha \rho_\alpha q_\alpha=\sum_c\rho_c^*Q_c=\dot m$.
Check that identity at every station even when gas evolves or oil condenses.

## Closures for holdup and friction

Write $a=\pi D^2/4$ for pipe area, $j_\alpha=q_\alpha/a$ for superficial
velocity and $j=\sum_\alpha j_\alpha$. Holdup $H_\alpha$ is the fraction
of area occupied by a phase. It obeys $j_\alpha=H_\alpha u_\alpha$ and
$\sum_\alpha H_\alpha=1$.

By default all present phases travel together at $j$. To prescribe gas
slip in a mixed stream add, for example,
`"drift": {"distribution": 1.1, "velocity_m_s": 0.15}` to `pipe`.
In the [drift-flux closure](multiphase.md) these parameters are
$C_0\ge 1$ and $V_{gj}\ge 0$. Oil and water share the liquid velocity.

$$
u_g=C_0 j+V_{gj},\qquad H_g=j_g/u_g,\qquad
u_l=(j_o+j_w)/(1-H_g).
$$

Single-phase flow uses $u=j$. With nonzero slip a fixed drift law can leave
a finite liquid holdup as the liquid flux tends to zero. The solver rejects
a detected transition to or from a pure gas stream under that law.
At exactly zero total rate the stream supplies no composition. Specify
`static_density_kg_m3` on each pipe. The solver returns a static head
$\rho_{static}g\,\text{rise}$ and an empty profile.

For wall friction use the homogeneous mixture approximation, including
when slip changes the holdups. With $q=\sum_\alpha q_\alpha$, set
$\rho_b=\dot m/q$, $\mu_b=\sum_\alpha q_\alpha\mu_\alpha/q$ and
$Re=\rho_b jD/\mu_b$. Use the [liquid friction law](liquid.md) at these
conditions. Equivalently the wall stress is $\tau_w=f_D\rho_b j^2/8$.
The optional nonnegative `darcy_friction_factor` overrides the correlation.
A value of zero gives a frictionless reference.

## Inclination and sensible heat

Choose one `pipe.inclined_drift` model or the earlier `pipe.drift` law.
The caller selects the flow pattern and supplies $C_0$ as `distribution`.
The inclination above horizontal obeys $\sin\theta=\mathrm{rise}/L$.
Both models require horizontal or rising flow and $\rho_l>\rho_g$ when
gas and liquid coexist. Weight liquid densities by local liquid volume rates.

* For `"model": "bubbly"` supply positive `surface_tension_n_m`, $\sigma$.
  Balance capillarity and buoyancy to estimate a bubble length
  $\ell\sim\sqrt{\sigma/[g(\rho_l-\rho_g)]}$. Equating dynamic pressure
  to buoyancy over that length gives the fourth-root scale. Project the
  [Harmathy rise velocity, Alkaya equation 10](https://pangea.stanford.edu/ERE/pdf/pereports/MS/Alkaya02.pdf#page=16)
  on the pipe axis. Our closure is
  $V_{gj}=1.53[g\sigma(\rho_l-\rho_g)/\rho_l^2]^{1/4}\sin\theta$.
  This approximation is intended for dilute bubbles. It ignores
  stratification and bubble crowding.
* For `"model": "taylor_bubble"` take the tube diameter as the length
  scale for an elongated gas bubble in a much denser liquid. Use
  $V_{gj}=\sqrt{gD}(0.542\cos\theta+0.345\sin\theta)$ from
  [Ando et al., equation 1](https://www.sistema.abcm.org.br/articleFiles/download/32212).
  Reject $j/\sqrt{gD}>3.5$, a low-density-ratio approximation to the
  [low-speed regime limit discussed by Ibarra and Nossen](https://ife.brage.unit.no/ife-xmlui/bitstream/handle/11250/2559493/Ibarra_and_Nossen_CES-D-18-00984-Postprint.pdf?isAllowed=y&sequence=1#page=4).
  This law overpredicts one [measured drift speed](validation-data.md) by
  32%. It omits viscosity and film dynamics and cannot model slug transients.

For the [thermal example](../examples/thermal_lift.json), specify inlet
temperature in kelvin and overall heat transfer coefficient $U$ based on
inside wall area. A flowing stream of fixed heat capacity rate
$C=\dot m c_p$ loses heat at $\pi D U (T-T_a)$ per metre to uniform
surroundings at $T_a$. Integrating $C\,dT/ds=-\pi D U(T-T_a)$ gives

$$
T(s)=T_a+(T_i-T_a)\exp(-\pi D U s/C).
$$

The solver evaluates this at each face and midpoint, marching pressure
from the outlet with the temperature fixed at each axial location.
For $\Delta T=T-T_{ref}$ multiply oil and water $B$ by
$\exp(\alpha_\alpha\Delta T)$ and gas $B$ by $T/T_{ref}$ at fixed pressure.
Multiply each phase viscosity by $\exp(b_\alpha\Delta T)$, where the
signed slopes `viscosity_slope_k_inv` are $d\ln\mu/dT$. Liquid expansion
coefficients and slopes default to zero. The pressure-only equilibrium
tables still determine $R_s$ and $R_v$. This one-way approximation excludes
latent heat, pressure work, Joule–Thomson effects and conversion of
mechanical energy to heat. It requires independent thermal calibration.

```sh
cargo run --locked -- run examples/thermal_lift.json
cargo test --locked --test thermal
```

```python
import json
from pathlib import Path
import rumbal

case = json.loads(Path("examples/thermal_lift.json").read_text())
report = rumbal.run(case, binary="target/debug/rumbal")
print(report["inlet_pressure_pa"], report["heat_balance"])
```

The 64-segment example cools from 345 to 315.696 K at 3.662 kg/s,
loses 343.401 kW to the surroundings and requires 6.16339 MPa inlet pressure.
`heat_balance.residual_w` compares $C(T_i-T_o)$ with the integrated wall
heat loss. A positive loss means cooling. The [tests](../tests/thermal.rs)
verify the frictionless gas limit where $p+KT/p$ stays constant, even as
cooling reverses the pressure gradient. Omit `thermal` to use the original
isothermal JSON report. For Rust code `Pipe::traverse_thermal` takes
`Thermal` as the final argument. Existing Rust struct literals require
`inclined_drift: None` for `Pipe` and `thermal: None` for `MultiphaseLift`.

## Pressure balance and numerical checks

Gravity acts on the in-place density $\rho_h=\sum_\alpha H_\alpha\rho_\alpha$.
The momentum flux per area is $M=\sum_\alpha\rho_\alpha j_\alpha u_\alpha$.
Summing axial forces on a slice cancels interfacial forces. Its wall
perimeter divided by area is $4/D$. With elevation $z$ increasing upwards,

$$
\frac{d(p+M)}{ds}=-\rho_h g\frac{dz}{ds}-\frac{4\tau_w}{D}.
$$

Divide the pipe into 1 to 4,096 equal `segments` with uniform slope.
`rise_m` is outlet elevation minus inlet elevation. It can be negative.
March from the known outlet $o$ to the upstream face $i$. Evaluate weight
and friction at $p_m=(p_i+p_o)/2$ and solve one equation per segment,

$$
R=(p_i-p_o)-(M_o-M_i)-\rho_{h,m}g\Delta z
-\frac{f_{D,m}\rho_{b,m}j_m^2\Delta s}{2D}=0.
$$

The safeguarded secant iteration uses the local pressure gradient for its
initial guess. All pressure evaluations must stay inside the fluid's
declared pressure range. Accept $|R|$ up to $10^{-9}$ Pa plus
$16\epsilon\max(p_i,p_o)$ for floating-point precision $\epsilon$.
Adjacent faces share the same momentum flux, so acceleration sums to
$M_{out}-M_{in}$ over the whole pipe.

At fixed rates the differential equation becomes singular at
$d(p+M)/dp=0$. At each face and arithmetic midpoint, estimate this
derivative using the smaller available one-sided slope over a relative
pressure step of $10^{-6}$ truncated at the PVT bounds. Reject unresolved
slopes or a margin at or below $10^{-5}$. This is a local subcritical
check. Refine the discretization near phase changes and pressure extrema
to check for behavior between samples.

The report exposes `gravity_pa`, `friction_pa`, `acceleration_pa`,
`residual_pa` for the overall pressure balance and
`max_segment_residual_pa` for the largest absolute segment imbalance.
For a flowing pipe, `profile` lists the inlet first, then each successive
face. It includes phase state, local rates, velocities, holdups, densities,
momentum, friction gradient, Reynolds number and subcritical margin.
A small residual measures convergence of the discrete equations.
Estimate spatial error separately by repeating with more segments.

## Verification and limits

For ideal gas in a horizontal pipe with fixed $f_D$, $M=K/p$ where
$K=(\dot m/a)^2 RT$ for specific gas constant $R$ and temperature $T$.
Substitute in momentum conservation and integrate to obtain

$$
p_i^2-p_o^2-2K\ln(p_i/p_o)=f_D LK/D.
$$

With $K=10^{10}$ Pa², $D=0.1$ m, $f_D=0.02$, $L=5(12-2\ln 2)$ m
and $p_o=200000$ Pa, the subcritical solution is $p_i=400000$ Pa.
Solving for the inlet gives second-order convergence.

| Segments | Absolute inlet error (Pa) |
|---:|---:|
| 10 | 26.669 |
| 20 | 6.771 |
| 40 | 1.700 |
| 80 | 0.425 |

An independent two-phase test removes friction and includes elevation.
Combine an incompressible liquid with ideal gas in homogeneous flow.
Write $j=A+B/p$, $F=\dot m/a$ and $K=FB$. Then $\rho_h=F/j$ and
$M=Fj$. Integrating the weight and acceleration terms gives

$$
Fg\Delta z=\int_{p_o}^{p_i} j(1-K/p^2)\,dp
=A(p_i-p_o)+B\ln(p_i/p_o)+AK(1/p_i-1/p_o)
+\frac{BK}{2}(1/p_i^2-1/p_o^2).
$$

For $A=0.5$ m/s, $B=3\times10^6$ Pa m/s and $F=455$ kg/(m² s),
the same pair of pressures requires a rise of 479.456 m. Acceleration
accounts for 3,412.5 Pa. Swapping the pressures and negating the rise
tests downhill compression. In both directions the 160-segment inlet
pressure error is below 0.4 Pa.

The tests also cover the constant-liquid limit in all three friction
regimes, downhill pressure recovery, the drift momentum example, wet-gas
condensation, live-oil gas release, static head, invalid inputs and
critical-flow rejection.

The model assumes steady cocurrent flow, common pressure, instantaneous
equilibrium and optional sensible heat transfer. It excludes wellbore storage,
transient slugging and countercurrent flow. Field use needs
independent pressure and holdup measurements to validate the chosen PVT,
friction and drift parameters across the operating range.

## Beggs–Brill flow patterns

For a nonzero gas and liquid stream, select the following option on a pipe.
Omit both the constant drift and any prescribed friction factor.

```json
{"inclined_drift":{"model":"beggs_brill","surface_tension_n_m":0.035}}
```

The model uses the revised four-region flow map and unadjusted inclination
correction from [Beggs and Brill](https://doi.org/10.2118/4007-PA).
See also [the BSEE report, equations 2-13 to 2-26](https://www.bsee.gov/sites/bsee.gov/files/tap-technical-assessment-program/300ae.pdf#page=20).
It does not apply the optional Palmer multipliers. Local liquid volume
fraction at equal velocities, mixture Froude number and liquid velocity
number determine the pattern and holdup. Oil and water share one liquid
velocity. The pressure march retains the existing momentum term. The
two-phase friction multiplier is applied to the local no-slip Darcy factor.

Each mixed station reports its pattern. This is an empirical classification,
not a prediction of individual slugs. The correlation can jump at flow-map
boundaries. A holdup outside the mixed-flow interval or a failed pressure
march returns an error. Use a step-refinement study and independent data
for the intended fluid and geometry.

Run `cargo test --locked --test pattern` for the four flow regions, the
horizontal intermittent formula at liquid fraction 0.2 and Froude number
2, inclination direction and the single-liquid limit.
