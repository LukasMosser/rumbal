# From a completion to a separator

**Implemented scope and possible extensions.** The [pressure traverse](traverse.md), [gathering tree](gathering.md), [integrated forecast](production.md) and [Darcy coupling](darcy-production.md) implement steady, isothermal production with equilibrium black-oil fluids. The [liquid model](liquid.md) gives an independent limiting case. The broader equations below also discuss reverse flow, energy, pumps and other equipment that remain outside the multiphase implementation. See the [verification cases](production-verification.md) for the evidence and limits of the current models.

## 1. Define a common interface

Use absolute pressures in Pa, depth $d$ increasing downwards in m, temperature in K and time in s. Set $g=9.80665$ m/s². A producer delivers positive standard component rates $\mathbf Q=(Q_o,Q_w,Q_g)$ in m³/s to the well at its bottom-hole pressure (BHP) $p_{bh}$ and datum $d_{bh}$. Use the same standard densities and separation convention as the [tank model](black-oil.md). For a steady stream,

$$
\dot m=\sum_c \rho_c^* Q_c=\sum_\alpha \rho_\alpha q_\alpha,
\qquad
\mathbf Q=A(p,T)\mathbf q,
$$

where $q_\alpha$ are phase rates in local m³/s and $A$ is the component conversion matrix defined in the tank model, evaluated on the active composition branch. Fix the direction of an edge for data exchange. Reverse flow must reverse the signed rates and select the actual incoming stream for the phase calculation.

The following derivation uses steady, cocurrent flow from inlet to outlet on each open edge. Take distance $s$ along that direction. A rising pipe has $d'(s)<0$ and the liquid model's `rise_m` equals $d_{in}-d_{out}$. Steady flow neglects line packing and wellbore storage. Startup, severe slugging and countercurrent loading require other models.

## 2. Inflow at the completion

For radial flow into a centered vertical well of radius $r_w$ through a horizontal, homogeneous layer of thickness $h$, the inward local rate is $q=2\pi r h(k/\mu)\,dp/dr$. For one constant-property liquid and fixed pressure $p_e$ at radius $r_e$, integration from the well to the boundary gives a logarithmic resistance. Define dimensionless skin $s_k$ as an added resistance in those same units. Then

$$
Q=J(p_e-p_{bh}),\qquad
J=\frac{2\pi k h}{\mu B[\ln(r_e/r_w)+s_k]}.
$$

Here $Q$ is a standard rate and $J$ is in standard m³/(Pa s). Require a positive denominator. This particular $J$ assumes boundary pressure at $r_e$. A spatially averaged pressure in a depleting tank needs its own inflow solution or a measured productivity. A gridded simulator can instead use its own connection model based on a [Peaceman equivalent radius](https://doi.org/10.2118/6893-PA). When Darcy supplies the completion rates at a given BHP, begin the tubing model at that datum. Adding another drawdown to Darcy's inflow would count the same resistance twice.

For dry, isothermal gas the conserved standard rate is $2\pi r h k[b_g(p)/\mu_g(p)]\,dp/dr$. With zero skin,

$$
Q_g=\frac{2\pi k h}{\ln(r_e/r_w)}
\int_{p_{bh}}^{p_e}\frac{b_g(p)}{\mu_g(p)}\,dp,
\qquad b_g(p)=\frac{p Z_* T_*}{p_* Z(p)T}.
$$

The starred quantities denote the gas reference state. Constant $Z$ and $\mu_g$ make $Q_g$ proportional to $p_e^2-p_{bh}^2$. For tabular gas properties, integrate the interpolated mobility and differentiate using the integrand at the endpoints. The well inflow law needs permeability, viscosity and geometry in addition to the gas tank's inventory equation.

For a local multiphase connection $l$ with geometric well index $I_l$ in m³, take the mobility of each producing phase at the completion and define

$$
q_{l\alpha}=I_l\frac{k_{r\alpha}}{\mu_\alpha}
(p_{l\alpha}-p_{well,l}),\qquad
\mathbf Q_l=A_l\mathbf q_l .
$$

The pressure $p_{well,l}$ is the well pressure at the completion depth. For a static column of constant density, it equals $p_{bh}+\rho g(d_l-d_{bh})$. A flowing multisegment model instead propagates the pressure between connections. Apply an explicit no-crossflow policy for unidirectional producers. Injection requires the injected stream composition and an injectivity model. Add $\mathbf Q_l$ at each mixing point and subtract the identical amount from its reservoir inventory.

A measured oil inflow curve can replace the radial model. For example, [Vogel's solution-gas-drive correlation](https://doi.org/10.2118/1476-PA) is $Q_o=Q_{max}(1-0.2x-0.8x^2)$ for $x=p_{bh}/p_r\in[0,1]$. Here $p_r$ is average reservoir pressure. This fit provides an oil rate only. Gas and water rates still require closures. For a composite curve with bubble pressure $p_b<p_r$, the linear segment above $p_b$ gives $Q_b=J(p_r-p_b)$. Below it use $Q_b+(Jp_b/1.8)(1-0.2y-0.8y^2)$, $y=p_{bh}/p_b$. The factor 1.8 makes both slopes equal to $-J$ at the join.

## 3. From component fluxes to holdup

On a pipe segment with no side streams, integrate steady component conservation to get $dQ_c/ds=0$. At each evaluation point, use the hydrocarbon split in [§2 of the tank model](black-oil.md#2-how-to-recover-pressure-and-phases) on incoming component **rates**. The resulting $X$ and $Y$ are rates. Then

$$
q_o=B_o X,\qquad q_w=B_wQ_w,\qquad q_g=B_gY.
$$

This assumes rapid local equilibrium. The split can change along a constant-component-rate stream. A common equilibrium pressure is appropriate only when interfacial pressure differences are negligible. A nonisothermal run needs PVT data across the temperature range of the run.

Define pipe diameter $D$, area $a=\pi D^2/4$, superficial velocities $j_\alpha=q_\alpha/a$, occupied area fractions $H_\alpha$ (holdups) and phase velocities $u_\alpha=j_\alpha/H_\alpha$ for present phases. Holdups sum to one. A phase's share of volumetric flux equals its holdup only in the no-slip limit. Consider two possible closures.

- **Homogeneous flow.** All phases travel at $j=\sum j_\alpha$, so $H_\alpha=j_\alpha/j$. This supplies a controlled reference solution.
- **Drift flux.** Treat oil and water as one no-slip liquid and allow gas to slip. The [Zuber–Findlay form](https://doi.org/10.1115/1.3689137) is $j_g=H_g(C_0 j+V_{gj})$. The dimensionless distribution parameter $C_0$ and drift speed $V_{gj}$ in m/s need calibration for geometry, inclination and fluids. Split liquid holdup in proportion to liquid phase rates. If coefficients depend on holdup, solve this relation implicitly and verify admissibility.

Handle absent phases explicitly. A two-phase closure returning a nonphysical holdup or velocity must report its failure. At zero flow the velocity ratio is undefined. Static pressure then requires a specified fluid column or an equilibrium model for the interfaces. A pressure boundary alone cannot determine a stratified shut-in inventory.

## 4. Pressure, temperature and derivatives

For a constant-area segment and one velocity per phase, define the in-place density $\rho_h=\sum H_\alpha\rho_\alpha$ and the axial momentum flux per area $M=\sum \rho_\alpha j_\alpha^2/H_\alpha$ over present phases. The forces on a slice of length $ds$ are the end pressure difference, weight projected along the pipe and wall shear $\tau_w$ opposing forward flow. Interfacial forces cancel on summing phase momenta. Dividing by area and length gives

$$
\frac{d(p+M)}{ds}=\rho_h g\frac{dd}{ds}-\frac{4\tau_w}{D}.
$$

Thus a constant-density liquid moving up a uniform pipe needs a pressure drop $\rho g(d_{in}-d_{out})+4\tau_w L/D$. In the homogeneous approximation a Darcy friction factor $f_D$ gives $\tau_w=f_D\rho_h j^2/8$. Choosing a mixture viscosity and applying a single-phase friction correlation is an approximation. A slip model needs a compatible wall law. Represent diameter changes and fittings by explicit momentum balances or tested local loss coefficients.

A convenient discretization integrates over a segment of length $L$ and evaluates wall and gravity terms at the midpoint

$$
R_p=p_{in}-p_{out}-(M_{out}-M_{in})
-\rho_{h,mid}g(d_{in}-d_{out})-4L\tau_{w,mid}/D=0.
$$

Use the same momentum flux at a shared face. Split segments at changes in hardware and locate phase appearance events during refinement. Pressure matching at a node requires the same datum and the same definition of static pressure.

Temperature may be prescribed for an isothermal run. For thermal flow assume common phase temperature and negligible axial conduction. Let $h_\alpha$ be phase specific enthalpy in J/kg, $\dot m_\alpha=\rho_\alpha q_\alpha$, $U_t$ the wall heat transfer coefficient and $T_a$ ambient temperature. With no shaft work inside the segment, total energy conservation gives

$$
\frac{d}{ds}\sum_\alpha\dot m_\alpha
\left(h_\alpha+\frac{u_\alpha^2}{2}-gd\right)
=U_t\pi D(T_a-T).
$$

Use enthalpies consistent across phase changes. Ordinary isothermal black-oil tables alone do not supply heat capacities or latent heat. A prescribed temperature calculation must state that energy is unconstrained.

**Linearization.** At fixed component rates and pipe geometry, the momentum equation has the form $(1+M_p)p'+M_T T'=\rho_h g d'-4\tau_w/D$. If $1+M_p$ approaches zero in an isothermal solve, the ordinary marching equation becomes singular. In thermal flow check conditioning of the coupled momentum and energy derivative matrix. Report the loss of validity of the subcritical solution. Do not continue by flooring the denominator. For an implicit closure $f(H_g,x)=0$, use $dH_g/dx=-f_x/f_{H_g}$ on a regular branch. Include composition and rate derivatives in the assembled network Jacobian. Compare with directional perturbations inside smooth branches and one-sided limits at switches.

## 5. Facilities and network controls

Every junction conserves each standard component. A perfect mixer has a common outlet composition distributed in proportion to outlet mass rates. Sum incoming energy fluxes in a thermal calculation. Specifying component balances alone leaves the composition of multiple outgoing streams undetermined.

**Separator.** At specified pressure and temperature, split the feed as in §3. An ideal three-way separator directs component vectors $(X,0,R_s X)$, $(0,Q_w,0)$ and $(R_v Y,0,Y)$ to the oil, water and gas ports. These sum to the feed. Flash each downstream stream again at its own conditions. Specify either the temperature and the required heat duty as an output or the duty and a thermal model that solves for temperature. Use a calibrated compositional flash if changing separation conditions invalidates the reference black-oil representation.

**Choke.** For a single nonflashing liquid, Bernoulli acceleration from a large upstream volume gives $q=C_d a_t\sqrt{2(p_u-p_d)/\rho}$ with effective throat area $a_t$, discharge coefficient $C_d$ and $p_u\ge p_d$. Cavitation and flashing are outside that assumption. For a calorically perfect gas with ratio of heat capacities $\gamma>1$ and gas constant $R$ in J/(kg K), combine isentropic expansion from stagnation state $(p_0,T_0)$ with energy conservation and $\dot m=C_d a_t\rho u$. Maximizing mass flux gives the limiting pressure ratio

$$
r_c=\left(\frac{2}{\gamma+1}\right)^{\gamma/(\gamma-1)},\qquad
r=\max(p_d/p_0,r_c),\qquad
\dot m=C_d a_t p_0\sqrt{\frac{2\gamma}{(\gamma-1)RT_0}
\left(r^{2/\gamma}-r^{(\gamma+1)/\gamma}\right)} .
$$

Here $0<p_d\le p_0$. Below $r_c$ the mass flow has zero downstream pressure sensitivity. This is the [ideal isentropic nozzle limit](https://www.grc.nasa.gov/www/k-12/VirtualAero/BottleRocket/airplane/isentrop508.html). A flashing multiphase restriction needs an independent critical-flow closure.

**Artificial lift and compression.** For an incompressible liquid pump with head curve $H(q,n)$ in metres at speed $n$, negligible changes in velocity and elevation give $p_{out}-p_{in}=\rho gH$ and shaft power $q\rho gH/\eta$ for efficiency $\eta$. Gas lift adds a separate conserved gas stream at the injection depth, with its supply pressure and valve equation. Track reinjected or recycled gas separately from net export. For an adiabatic compressor, compute the isentropic outlet enthalpy $h_{2s}$ at discharge pressure and inlet entropy. Actual power is $\dot m(h_{2s}-h_1)/\eta_s$ for isentropic efficiency $\eta_s$. Check the operating point against measured speed, throughput and power limits.

**Well controls.** Let $p_{inflow}(Q)$ be the BHP available from a producing reservoir and $p_{lift}(Q)$ the BHP required by the downstream system. For a specified composition law and a one-way producer, use the complementarity condition

$$
0\le Q\quad\perp\quad p_{lift}(Q)-p_{inflow}(Q)\ge 0.
$$

The product of the two sides is zero. With positive rate, the pressures coincide. With zero rate, backpressure may exceed reservoir deliverability. Do not assume a unique flowing intersection for multiphase lift. Locate candidate intersections, including tangencies, and document the branch selection. A steady intersection alone cannot establish dynamic stability. For a producer with an adjustable restriction, a rate target and a minimum BHP can be represented by complementary nonnegative slacks $Q_{target}-Q$ and $p_{bh}-p_{min}$ when one is guaranteed active. Include a fully open branch if both targets are unreachable and report the binding constraint.

For coupling to a reservoir, use an outer timestep only after the well and surface residuals converge. Accumulate the component transfers actually integrated by the reservoir. Report-end rates generally differ from interval averages when the reservoir substeps. If a trial fails, both models must restore their accepted histories.

## 6. Verification cases to implement

These tests separate errors in the equations from uncertainties in the empirical closures.

| Test | Independent target |
|---|---|
| Liquid operating point | With $p_r=2.5\times10^6$, $J=10^{-8}$ and $p_{lift}=10^6+5\times10^7Q$, the intersection is $Q=0.01$ m³/s and $p_{bh}=1.5\times10^6$ Pa. Raise the static lift above $p_r$ and verify closure. |
| Gas inflow | Hold $Z,\mu_g,T$ constant. Divide the integrated rate by $p_e^2-p_{bh}^2$ for several pairs. The ratio must equal $\pi k h Z_*T_*/[\ln(r_e/r_w)p_*Z T\mu_g]$. |
| Drift and momentum | Set $j_l=0.6$, $j_g=0.4$, $C_0=1.1$, $V_{gj}=0.15$, $\rho_l=850$, $\rho_g=30$. Expect $H_g=0.32$, $\rho_h=587.6$ kg/m³ and $M=465$ Pa. Setting $C_0=1,V_{gj}=0$ must reproduce homogeneous flow. |
| Separator | For feed $(0.0046,0.002,0.7)$ standard m³/s and saturated $(R_s,R_v)=(100,0.002)$, the oil and gas outlets carry $(0.004,0,0.4)$ and $(0.0006,0,0.3)$ respectively. All water exits the water port. |
| Gas choking | For $\gamma=1.4$, $R=287$, $T_0=300$, $p_0=10^6$ and $C_d a_t=10^{-4}$ m², $r_c\approx0.528281788$. Both $p_d=5\times10^5$ Pa and $2\times10^5$ Pa give $\dot m\approx0.233355856$ kg/s. |
| Adiabatic mixer | With the same constant heat capacity, pressure and negligible kinetic and potential terms, mix 1 kg/s at 300 K and 2 kg/s at 330 K. The outlet is 3 kg/s at 320 K. |

For an independent **spatial convergence** test, use an isothermal horizontal ideal-gas pipe with constant Darcy friction factor. Write $K=(\dot m/a)^2RT$. Then $M=K/p$ and direct integration of §4 yields

$$
p_{in}^2-p_{out}^2-2K\ln(p_{in}/p_{out})=f_D LK/D .
$$

Choose a subcritical branch with $p_{in}>p_{out}>\sqrt K$. For example, choose $K=10^{10}$ Pa², $p_{in}=4\times10^5$ Pa, $p_{out}=2\times10^5$ Pa, $D=0.1$ m, $f_D=0.02$ and $L=5(12-2\ln 2)$ m. With exact mass flux and inlet pressure, halving the segment length should reduce the outlet pressure error by a factor approaching four for midpoint integration. For arithmetic midpoint pressures, 10, 20, 40 and 80 equal segments give absolute errors of about 66.804, 16.937, 4.250 and 1.064 Pa, respectively. Omitting acceleration would remove the logarithm and fail this test.

Finally compare measured pressure traverses, phase rates and holdup with blind data covering the intended diameter, inclination, fluid properties and flow regimes. Publish measurement uncertainty and residuals by regime. An exact match to manufactured cases verifies a mathematical implementation but cannot establish the field accuracy of a closure.
