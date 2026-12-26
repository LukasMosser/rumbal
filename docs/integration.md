# Integrating reservoirs, wells and networks

**Current implementation and extensions.** The [integrated black-oil solver](production.md) connects one or more [reservoir tanks](connected.md) to a [multiphase gathering tree](gathering.md). The [native driver](native.md) uses Darcy's CPU or CUDA reservoir solver with the same surface model. The [earlier CLI driver](darcy-production.md) supplies a regression comparison. Sensitivities and optimization methods below remain proposals.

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

## A staged route to larger models

1. The [single-cell comparisons](tank-verification.md) now cover the equilibrium black-oil tank. Retain these cases and the independent survey check as regression tests.
2. The [multi-cell comparisons](connected-verification.md) cover the graph, phase transitions and numerical aquifers. Extend to capillary pressure and compare displacement profiles under spatial refinement.
3. The [pipe solver](traverse.md) handles gas expansion and optional slip with independent spatial refinement. Test slip and heat-transfer closures against measured traverses before selecting a production default.
4. Extend the [native well comparisons](native-verification.md) to measured layer allocations and injection pressure histories. Use the [matched SPE9 intervals](spe9-native.md) to evaluate producer startup and crossflow during rate changes.
5. Verify derivatives and compare small constrained optimizations with exhaustive enumeration before scaling to larger studies.
