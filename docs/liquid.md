# Single-liquid well and pipe

The [lift calculation](../examples/lift.json) takes a signed rate and an outlet pressure. The [well calculation](../examples/well.json) determines a producer's operating rate from reservoir and outlet pressures. Both call the same friction law as the [network](network.md). All equations here are implemented in [liquid.rs](../src/liquid.rs).

## 1. Momentum balance

Consider a straight circular tube of internal diameter $D$, centerline length $L$ and area $A=\pi D^2/4$. Elevation $z$ increases upward. The coordinates “in” and “out” label the two ends even in reverse flow. By steady mass conservation a constant-density liquid of density $\rho$ has constant signed mean velocity $u=q/A$ along the tube. At constant area and a fully developed velocity profile, axial momentum flux at the two ends cancels.

Pressure force acts on area $A$, wall shear on wetted area $\pi D L$ and gravity on mass $\rho A L$. Projecting along the pipe and dividing by area gives

$$
p_{in}-p_{out}=\rho g(z_{out}-z_{in})+\underbrace{4L\tau_w/D}_{h(q)}.
$$

Wall stress $\tau_w$ here has the sign of $q$, so friction opposes motion. Reversing $q$ reverses $h$ and leaves the static term unchanged. A stationary vertical column has $p_{in}=p_{out}+\rho g L$ when the outlet is above the inlet. Use $g=9.80665$ m/s² throughout.

Define the Darcy friction factor by $\tau_w=f_D\rho u|u|/8$. For nonzero rate,

$$
h(q)=f_D\frac{L}{D}\frac{\rho q|q|}{2A^2},
\qquad Re=\frac{\rho D|q|}{\mu A}.
$$

The input viscosity $\mu$ is dynamic viscosity. The factor multiplying the velocity term uses the Darcy convention. The Fanning factor would be four times smaller.

## 2. Laminar solution and turbulent closure

In fully developed laminar flow, pressure and gravity on each concentric cylinder balance shear. With signed friction gradient $G=h/L$ and radius $r$,

$$
-\mu\frac{du_z}{dr}=Gr/2,\qquad
u_z(r)=\frac{G}{4\mu}[(D/2)^2-r^2].
$$

The integration constant follows from no slip at the wall. Integrate this velocity over circular rings to get $q=\pi D^4G/(128\mu)$. Therefore

$$
h_{lam}=\frac{128\mu L}{\pi D^4}q,\qquad f_D=64/Re.
$$

Rumbal evaluates the linear pressure law directly for $Re\le2000$. At zero rate $h=0$, the pressure derivative stays finite, and the undefined friction factor is reported as JSON `null`.

Turbulent stress requires a closure. For $Re\ge4000$ use [Colebrook's empirical relation](https://doi.org/10.1680/ijoti.1939.13150) with equivalent sand roughness $\epsilon$. Set $y=1/\sqrt{f_D}$, $a=\epsilon/(3.7D)$ and $b=2.51/Re$. Solve

$$
F(y)=y+2\log_{10}(a+by)=0,\qquad
F_y=1+k,\quad k=\frac{2b}{\ln(10)(a+by)}.
$$

Newton starts at $y=6$ and requires $|F|\le10^{-13}$ within 24 evaluations. For $q>0$, implicit differentiation gives $q\,dy/dq=ky/(1+k)$ and $h'_{turb}=2h_{turb}/[q(1+k)]$. The pressure derivative is even in $q$.

Between 2000 and 4000, use $t=(Re-2000)/2000$, $w=t^2(3-2t)$ and

$$
h=(1-w)h_{lam}+wh_{turb},\qquad
h'=(1-w)h'_{lam}+wh'_{turb}+w'(h_{turb}-h_{lam}).
$$

This is a modeling choice that makes the value and slope continuous at the joins. It evaluates the two limiting laws inside the transition. A real transition can depend on disturbances and history. The interpolation has no claim to predict those effects. The operating envelope limits relative roughness to 0 through 0.05.

## 3. Nodal analysis

Take reservoir pressure $p_r$ at the completion datum. A linear productivity $J$ gives $q=J(p_r-p_{bh})$. The [radial derivation and pressure conventions](multiphase.md#2-inflow-at-the-completion) explain when a calculated $J$ is appropriate. For this model, all liquid volumes share one density and volume basis. In a tank forecast $J$ should relate the well rate to that tank's average pressure.

Subtract the wellbore equation from the inflow relation. With $\Delta=p_r-p_{out}-\rho g\,\mathrm{rise}$, a flowing producer must satisfy

$$
q/J+h(q)=\Delta,\qquad p_{bh}=p_r-q/J.
$$

For $\Delta\le0$ a non-return valve closes. The reported BHP is on the reservoir side of the valve. The required lift pressure can then exceed BHP. For positive $\Delta$, the left side increases from zero and has strictly positive derivative. A unique root lies between zero and $\Delta/(1/J+h'_{lam})$. The laminar pressure line bounds the rate because the turbulent and interpolated losses in their active ranges are at least the laminar loss.

Starting at the upper bound, take Newton steps inside the bracket and bisect when a proposal falls outside. Stop at absolute pressure mismatch $\le 2\times10^{-14}\max(1\ \mathrm{Pa},|\Delta|)$, or fail after 100 evaluations. The inverse slope is $1/(1/J+h')$. A bidirectional network pipe uses zero linear resistance in the same calculation, restoring the sign after inversion.

## Inputs and limits

| Input | Definition |
|---|---|
| `liquid.density_kg_m3`, `liquid.viscosity_pa_s` | Positive constant properties |
| `pipe.length_m`, `pipe.diameter_m`, `pipe.roughness_m` | Measured length, internal diameter and equivalent roughness in metres |
| `pipe.rise_m` | Outlet elevation minus inlet elevation. Its magnitude cannot exceed measured length |
| `outlet_pressure_pa` | Absolute pressure at the delivery point |
| `rate_m3_s` | Signed volumetric rate in a lift calculation |
| `reservoir_pressure_pa`, `productivity_m3_s_pa` | Absolute pressure and positive liquid rate per Pa of drawdown for a well |

The [example lift](../examples/lift.json) at 0.01 m³/s needs 12.503479 MPa of static head and 0.651357 MPa of friction above 2 MPa outlet pressure. The [example well](../examples/well.json) supplies 0.011350986 m³/s with BHP 15.324507 MPa. The difference in rates is intentional. One run prescribes the rate, the other solves for it.

The model omits acceleration from phase or diameter changes, local fitting losses, heat transfer, dissolved gas release, compressibility in transit, cavitation and transient storage. Positive endpoint pressures do not establish single-phase validity. Verify the liquid assumption across the entire trajectory. A changing composition or a pressure below bubble point requires additional physics.

Run `cargo test --locked --test hydraulics` for static, laminar, turbulent, transition, derivative and nodal checks.

## Water injection pump duty

`liquid::WaterPump::duty` sizes speed at prescribed water flow and injection
pressure. Supply an incompressible liquid, the discharge line, rate in m³/s,
suction pressure and bottomhole pressure in absolute Pa. A descending line
has negative rise. The liquid traverse supplies the required discharge
pressure including friction and gravity.

For rated shutoff head H₀ in metres, runout Q₀ in m³/s and speed ratio s,
the head curve is H = H₀ (s² − (Q/Q₀)²). Required shaft power is Q Δp / η.
A bypass supplies gravity-assisted flow and a regulator dissipates excess
head. A closed line uses zero power. The calculation rejects reverse flow,
overspeed, exceeded discharge or bottomhole limits and invalid pressures.
This is a duty calculation at a specified rate. It does not model cavitation,
minimum stable flow or motor transients.

`cargo test --locked --test pump` checks a laminar pressure balance against
Poiseuille flow in an 800 m line descending 700 m, speed, shaft power,
zero flow, bypass operation and limit violations.
