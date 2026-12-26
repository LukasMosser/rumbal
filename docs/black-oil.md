# From component balances to connected black-oil tanks

**Design and verification cases.** The [oil survey audit](oil-balance.md) implements the single-tank reduction in §4. The [single-tank simulator](tank.md) implements equilibrium phase switching, wet gas and an implicit well. The [connected solver](connected.md) adds multiphase transport with gravity, numerical water cells and finite-storage analytical aquifers. Capillary pressure and the semi-infinite analytical aquifer below remain extensions. See the [project status](../README.md) for runnable models.

The central question is how much **of each component** is left after a timestep. Oil can appear in the gas phase, gas can dissolve in oil, and both can change phase between a tank and a separator. A separate balance for each *phase* would need explicit exchange terms. Balancing components makes the internal exchange cancel.

## 1. Common quantities and reference conditions

Use absolute pressure in Pa, time in s, depth $d$ positive downward in m, dynamic viscosity in Pa s, density in kg/m³ and permeability in m². Define $g=9.80665$ m/s². Positive production removes material from a tank. Quote every pressure at a named datum.

Distinguish local phase volume (m³ at local pressure and temperature) from standard component volume (m³ at a declared reference pressure, temperature and separation convention). Store the three reference densities $\rho_c^*$ and the convention with the model. A standard volume represents a mass divided by a fixed reference density. Streams with different component definitions need an explicit conversion before mixing.

For the isothermal tank, let $V_p(p_o)$ be connected pore volume. Saturations $S_o,S_w,S_g$ are nonnegative fractions of that volume and sum to one. Define $B_\alpha$ as local phase volume per standard volume of its **principal** component in that phase, and $b_\alpha=1/B_\alpha$. The ratios $R_s$ and $R_v$ respectively measure standard gas per standard oil in the oil phase and standard oil per standard gas in the gas phase. Water contains only water.

For example, a cubic metre of oil phase contains $b_o$ standard m³ of oil and $R_s b_o$ standard m³ of gas. Applying the same reasoning to the remaining phases gives the conversion matrix $A$, component inventory $U$ and phase densities

$$
A=
\begin{pmatrix}
 b_o & 0 & R_v b_g \\
 0 & b_w & 0 \\
 R_s b_o & 0 & b_g
\end{pmatrix},
\qquad
U=V_p A
\begin{pmatrix}S_o\\S_w\\S_g\end{pmatrix},
\qquad
\boldsymbol{\rho}=A^{\mathsf{T}}\boldsymbol{\rho}^*.
$$

Rows are oil, water and gas **components**. Columns are oil, water and gas **phases**. This order matches Darcy's component arrays. Its FIELD inputs use STB for oil and water, Mscf for gas and reservoir barrels for local volumes. Convert both numerator and denominator of every ratio, including $B_g$, before applying $A$. The formulation follows [Rasmussen et al., §§2.1–2.2](https://arxiv.org/pdf/1910.06059).

## 2. How to recover pressure and phases

In the simplest equilibrium tank all phases share pressure $p$. At a trial $p$ and prescribed component inventory $(O,W,G)$, first look up the saturated ratios $R_s^*(p)$ and $R_v^*(p)$. Let $X$ be the standard oil carried by oil phase and $Y$ the standard gas carried by gas phase. If both phases exist, the two equations $O=X+R_vY$ and $G=R_sX+Y$ give

$$
D=1-R_sR_v,\qquad X=\frac{O-R_vG}{D},\qquad Y=\frac{G-R_sO}{D}.
$$

Use the following equilibrium branches, with a deterministic convention at equality.

| Condition | Phase calculation |
|---|---|
| $O=G=0$ | Only water. Set $X=Y=0$ and skip hydrocarbon lookups. |
| $O>0$ and $G\le R_s^*O$ | Oil only among hydrocarbons. $X=O$, $Y=0$, $R_s=G/O$. Use undersaturated oil properties. |
| $G>0$ and $O\le R_v^*G$ | Gas only among hydrocarbons. $X=0$, $Y=G$, $R_v=O/G$. Use undersaturated gas properties. |
| Otherwise | Set both ratios to their saturated values and use the inverse above. |

Require nonnegative inventories, positive $B$ and $\mu$, nonnegative ratios and $1-R_s^*R_v^*>0$. Near singularity, report conditioning and reject states whose uncertainty precludes a reliable split. Clipping a negative phase amount changes the inventory.

For known cumulative transfers the scalar volume equation is

$$
H(p)=B_oX+B_wW+B_gY-V_p(p)=0.
$$

Omit absent phases. A solution gives $S_\alpha$ by dividing each occupied volume by $V_p$. Bracket the root within the validated PVT domain. Flag ambiguous or unbracketed roots. A rigid tank filled with incompressible liquid supplies no pressure information through this equation. It needs an independent pressure constraint.

For a monolithic well and tank solver, one alternative to the implemented scalar reduction is to use the component residuals in §3 with primary variables $(p_o,S_w,\xi)$. Use $\xi=R_s$ in oil alone, $S_g$ with both hydrocarbons and $R_v$ in gas alone. Eliminate absent phases in a water-only system. Optional capillary laws give $p_w=p_o-p_{cow}$ and $p_g=p_o+p_{cgo}$. With capillarity, solve the split and saturations together using phase pressures. The one-pressure formula above assumes negligible capillary differences.

**Constitutive data.** Record the PVT table source, temperature, units, valid domain and interpolation rules. Require consistent saturated and undersaturated values at each branch boundary. A comparison to Darcy should interpolate $b$ and $b/\mu$ on the same pressure and composition coordinates and adopt the same rock law. For a standalone analytic test, constant pore compressibility $c_f=d\ln V_p/dp$ gives $V_p=V_{pi}\exp[c_f(p-p_i)]$. This differs at finite pressure changes from a truncated expansion. Relative permeability, capillary pressure, hysteresis and any rate limit on dissolution require separate closures. Specify their data and state history explicitly.

## 3. Conservation and inter-tank flow

Integrate mass conservation over a fixed rock volume, divide each component by its reference density, then integrate in time. For a first-order backward Euler step of length $\Delta t$, form one residual per tank $i$ and component $c$ in standard m³

$$
R_{ic}=U_{ic}^{n+1}-U_{ic}^{n}
+\Delta t\left(\sum_j F_{ij,c}+q_{ic}^{prod}-q_{ic}^{inj}-q_{ic}^{aq}\right)^{n+1}=0.
$$

Here $F_{ij,c}$ is the signed outward component flow, production and injection rates are nonnegative magnitudes, and aquifer influx is positive into the tank. Where a model integrates a transfer exactly, use that step volume in place of its endpoint rate times $\Delta t$. Use the identical transfer in both connected balances. Summation over tanks must cancel every internal transfer, including any transfer between aquifer and tank when both are in scope.

Integrating Darcy's law over two uniform half-connections in series gives a geometric transmissibility $T_{ij}=[\ell_i/(k_i a_i)+\ell_j/(k_j a_j)]^{-1}$ in m³. Here $a$ is flow area, $\ell$ is length and $k$ is permeability along the flow direction. A calibrated fault transmissibility may replace this ideal geometry. For each phase compute

$$
\Phi_{ij,\alpha}=p_{i\alpha}-p_{j\alpha}
-\bar\rho_\alpha g(d_i-d_j),\qquad
v_{ij,\alpha}=T_{ij}\left(\frac{k_{r\alpha}}{\mu_\alpha}\right)_{up}\Phi_{ij,\alpha},
\qquad
F_{ij,c}=\sum_\alpha A_{c\alpha,up}v_{ij,\alpha}.
$$

The potential difference uses a common face density, for example the arithmetic mean for a Darcy comparison. Use the upstream state for **each phase** based on the sign of $\Phi$, allowing different phases to move in opposite directions. Compute a face once and add it to the other tank with reversed sign. Use a deterministic branch at zero potential. A constant-density hydrostatic profile $p=p_0+\rho g(d-d_0)$ must yield zero flow.

A tank average generally does not describe the saturation at a contact or completion. A perfectly mixed tank may use bulk values. Predicting breakthrough requires extra information, such as layers or a displacement model. Report which choice generated each well rate. The [well and surface model](multiphase.md) consumes the same component rates.

### A displacement test for water breakthrough

For a horizontal layer containing incompressible oil and water, neglect gravity, capillary pressure and sources within the layer. Both phases see the same pressure gradient. Divide water flux by total flux to get the fractional flow $f_w=\lambda_w/(\lambda_w+\lambda_o)$ with $\lambda_\alpha=k_{r\alpha}/\mu_\alpha$. At constant total Darcy speed $u>0$, the [Buckley–Leverett equation](https://doi.org/10.2118/942107-G) follows from water conservation

$$
\phi\,\partial_t S_w+u\,\partial_x f_w(S_w)=0.
$$

Here $\phi$ is porosity and $x$ increases from injector to producer. Integrating across a discontinuity gives a front speed $(u/\phi)\Delta f_w/\Delta S_w$. In a smooth region the characteristic speed is $(u/\phi)f_w'(S_w)$. Their equality at the leading edge of a spreading wave selects the shock saturation $S_f$ for the following case.

Take equal viscosities, $k_{rw}=S_w^2$, $k_{ro}=(1-S_w)^2$, initial $S_w=0$ and pure water injection at $x=0$. Solving $f_w'(S_f)=f_w(S_f)/S_f$ gives $S_f=1/\sqrt{2}$. For a layer of length $L$, breakthrough at $x=L$ occurs after $ut/(\phi L)=2/(1+\sqrt{2})$ injected pore volumes. The ideal water fraction jumps from zero to $(2+\sqrt{2})/4$. Compare integrated water production and front position under mesh refinement. Pointwise values at the jump are unsuitable error measures. A perfectly mixed tank has no spatial front and should be tested separately.

## 4. Recovering the classical oil material balance

This reduction is a cross-check for a single tank with no vaporized oil ($R_v=0$), a common pressure and a gas cap initially containing $G_{fi}$ standard m³ of free gas. Let $N$ be original standard oil, $W_i$ original standard water and $N_p,G_p,W_p$ **net** cumulative production (subtract injected components). $G_p$ includes all gas, including gas originally dissolved in produced oil. Let $W_e$ be standard water received from the aquifer. Then

$$
O=N-N_p,\quad G=NR_{si}+G_{fi}-G_p,\quad W=W_i-W_p+W_e.
$$

The occupied volume is $OB_o+(G-R_sO)B_g+WB_w$. Subtract the initial volume $V_{pi}=NB_{oi}+G_{fi}B_{gi}+W_i B_{wi}$ and gather production on the left. For $N>0$, define $m=G_{fi} B_{gi}/(NB_{oi})$. The result is the [Havlena–Odeh material balance](https://doi.org/10.2118/559-PA) written in reservoir m³

$$
\begin{aligned}
F&=N_p B_o+(G_p-N_pR_s)B_g+W_p B_w,\\
E_o&=B_o-B_{oi}+(R_{si}-R_s)B_g,\\
E_g&=B_{oi}(B_g/B_{gi}-1),\\
NE_{fw}&=(V_{pi}-V_p)+W_i(B_w-B_{wi}),\\
F&=N(E_o+mE_g+E_{fw})+W_eB_w.
\end{aligned}
$$

All current formation volume factors refer to the same tank state. If water influx is already expressed at current reservoir conditions, omit its second conversion. For small depletion $\Delta p=p_i-p$ and $c_w=-d\ln B_w/dp$,

$$
E_{fw}\simeq \frac{(1+m)B_{oi}}{1-S_{wi}}(c_f+S_{wi}c_w)\Delta p,
\qquad S_{wi}=W_iB_{wi}/V_{pi}.
$$

Use the exact volume differences in the reference calculation. With prescribed $R_s$, negligible gas cap, negligible rock and water expansion, and no influx, $F=NE_o$. A straight-line fit can help diagnose these assumptions. Unknown aquifer strength and initial volumes may explain the same pressure history. Inspect the scaled sensitivity matrix for rank deficiency and hold out pressure observations before forecasting.

## 5. Pressure support from water

A finite, well-mixed aquifer can be represented by the same water balance. Define its effective standard-volume storage $C_a=dU_a/dp_a>0$ in m³/Pa and connection productivity $J_a$ in standard m³/(Pa s). For constant coefficients and pressures at a common water datum, $q_a=J_a(p_a-p_b)$ and $C_a\dot p_a=-q_a$, with $p_b$ the reservoir boundary water pressure. This is a [Fetkovich-type finite aquifer](https://doi.org/10.2118/2603-PA). At fixed $p_b$, direct integration gives

$$
\Delta W_e=C_a(p_a^n-p_b)(1-e^{-x}),\quad
x=J_a\Delta t/C_a,\quad p_a^{n+1}=p_a^n-\Delta W_e/C_a.
$$

Evaluate the exponential factor with `-expm1(-x)`. If the boundary is held at the trial end pressure, the derivative with respect to that pressure is $-C_a(1-e^{-x})$. For fully backward Euler transfer, replace $1-e^{-x}$ by $x/(1+x)$. These have different finite-step answers. At $J_a=0$ influx vanishes. For $C_a\to\infty$ the volume tends to $J_a(p_a^n-p_b)\Delta t$. Allow backflow only when specified. A one-way connection must shut consistently in both balances.

A spatial aquifer has memory beyond its average pressure. For a homogeneous semi-infinite water layer with constant coefficients, coordinate $x\ge 0$ into the aquifer, and negligible gravity, linear storage and Darcy flow give $\partial_t p=\eta\partial_{xx}p$, $\eta=k/(\phi\mu c_t)$, with $\phi$ porosity and $c_t$ total pore and fluid compressibility. For a boundary pressure decrease $\delta p$ at $t=0$, the solution is $p_i-\delta p\,\mathrm{erfc}(x/(2\sqrt{\eta t}))$. Integrating the boundary gradient gives

$$
W_e(t)=\frac{2ak\,\delta p}{\mu B_w}\sqrt{\frac{t}{\pi\eta}}.
$$

This is an independent transient test with constant reference $B_w$ in the flux conversion. Sum shifted responses to successive pressure changes for a piecewise constant boundary. A radial or bounded aquifer requires its own geometry and boundary conditions. Store pressure history only after a timestep is accepted.

## 6. Derivatives and acceptance cases

At fixed history, differentiate on each active branch. The storage differential is $dU=(dV_p)AS+V_p(dA)S+V_pA\,dS$. The flow differential contains contributions from pressure, density, mobility and composition. For the split, solve $M\,d(X,Y)^{\mathsf{T}}=d(O,G)^{\mathsf{T}}-(dM)(X,Y)^{\mathsf{T}}$ where $M$ has rows $(1,R_v)$ and $(R_s,1)$. For a simple pressure root use $dp/d\theta=-H_\theta/H_p$. Compare directional derivatives with centered differences inside each smooth interval and one-sided differences at table knots, flow reversals and phase transitions. Report any active set change. Restore phase flags, cumulative transfers and kinetic limits from the last accepted state on retry.

The following numbers use the SI conventions above. Test algebraic identities near floating-point precision before introducing nonlinear solver tolerances.

1. **Wet gas round trip.** With $V_p=1000$, $(S_o,S_w,S_g)=(0.5,0.2,0.3)$, $(B_o,B_w,B_g)=(1.25,1,0.01)$ and $(R_s,R_v)=(100,0.002)$, recover $(O,W,G)=(460,200,70000)$. Inverting gives $X=400$, $Y=30000$. A split with $R_sR_v=1$ must fail.
2. **Bubble and dew points.** At the same saturated ratios, fix $O=1$ and vary $G$ across 100. Then fix $G=100$ and vary $O$ across 0.2. The emerging phase starts at zero, component totals stay continuous and the one-sided slopes may differ.
3. **Independent oil balance.** Run the [oil audit example](../examples/oil_balance.json). Set $N=1000$, $m=0.25$, $W_i=500$, $R_{si}=100$, initial $(B_o,B_w,B_g)=(1.2,1,0.01)$. Then $V_{pi}=2000$ and $G_{fi}=30000$. At $V_p=1980$, use $(1.17,1.01,0.012)$, $R_s=80$, $(N_p,G_p,W_p)=(200,29500,-10)$ and $W_e=90$. Phase volumes $(936,606,438)$ sum to 1980. Both sides of the classical balance equal $385.9$ m³.
4. **Aquifer time integration.** With $C_a=10^{-3}$, $J_a=10^{-8}$, $\Delta t=10^5$ and $p_a^n-p_b=10^6$, the exact influx is $1000(1-e^{-1})$ m³. Backward Euler gives 500 m³. Halve the step repeatedly to recover first-order convergence at fixed final time. For the semi-infinite layer, quadrupling elapsed time doubles influx.
5. **Two communicating liquid tanks.** With constant storage $C_1,C_2$ and conductance $J$ at equal depth, $C_1p_1+C_2p_2$ is invariant and $p_1-p_2$ decays by $\exp[-J(1/C_1+1/C_2)t]$. Setting $J=0$, reversing the edge and swapping labels test isolation, sign and ordering.
