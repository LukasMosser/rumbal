# Multiphase gathering and separation

A `gathering` case answers a pressure question. Given a nonnegative oil, water and gas component stream from each producer and a fixed separator pressure, what bottom-hole pressures (BHPs) will deliver those rates? Run the [two-well example](../examples/gathering.json).

```sh
cargo run --locked -- run examples/gathering.json
cargo test --locked --test gathering
```

The [network solver](../src/gathering.rs) also works as a Rust function. Call `Network::solve(&fluid, &rates, separator_pressure_pa)` for a trial set of rates from a reservoir model. Compare `pressures_pa` at each flowing well with the BHP used to compute the trial rates. A fixed-rate calculation by itself says nothing about whether a reservoir can supply those rates.

## 1. Input and topology

Use absolute pressure in Pa and component rates in standard m³/s. Every link shares the same [black-oil tables](tank-pvt.md), temperature assumption and standard densities. The model is steady and isothermal. It omits pipe storage, heat exchange calculations, critical flow, reverse flow and phase-selective withdrawal at junctions.

- `network.wells` gives unique source IDs. Supply exactly one `rates_sm3_s` vector per source, including a zero vector for a shut well.
- `network.separator` names the sole sink. Supply `separator_pressure_pa` within the fluid's pressure interval.
- Each element of `network.links` has `from`, `to` and `pipe` fields. Every node except the separator has exactly one outgoing pipe. Intermediate nodes are inferred from the link ends. A node can join several streams or simply connect successive tubing sections. Link order is arbitrary. Every path must terminate at the separator.
- The pipe's signed `rise_m` equals inlet depth minus outlet depth. To represent a wellhead, end the tubing there and add an outgoing flowline. Optional `loss_coefficient` on the tubing link applies a local pressure loss just before the wellhead. The default is zero.

Depth increases downwards. Given separator depth $d_s$, the depth of any node $i$ is fixed by the unique path to the sink,

$$
d_i=d_s+\sum_{e\in\mathrm{path}(i,s)}\mathrm{rise}_e.
$$

`Network::rises_m()` returns $d_i-d_s$. The example places W1 and W2 at 1210 and 910 m below the separator, with the manifold 10 m below it.

## 2. Conserve each component downstream

Let $\mathbf Q_i=(Q_{o,i},Q_{w,i},Q_{g,i})$ denote the components transported out of node $i$, or the feed at the sink. At zero storage, inflow plus source equals outflow for each component. With $\mathbf S_i$ the specified well stream at a source and zero elsewhere,

$$
\mathbf Q_i=\mathbf S_i+\sum_{j\to i}\mathbf Q_j,\qquad
\dot m_i = \sum_{c\in\{o,w,g\}}\rho_c^* Q_{c,i}.
$$

Here $\rho_c^*$ is the mass of a standard cubic metre of component $c$. Traverse from the leaves toward the separator to obtain every link stream. The solver constructs this order iteratively from the validated tree, sorting sibling nodes by ID to make accumulation independent of input order.

A mixer has one pressure. Its outgoing stream reaches local equilibrium at that pressure. An incoming gas phase can disappear if its gas dissolves into oil from another branch. Adding local phase volumes across the mixer would miss this change. The same three component rates remain constant along a pipe, while equilibrium phase volumes vary with pressure.

## 3. Propagate pressure upstream

Start at the separator. For a link $u\to v$, the receiving pressure $p_v$ is now known. If a fitting is present, evaluate the incoming link stream alone at $p_v$ before mixing. Let $q$ be its total actual volume rate there, $A=\pi D^2/4$ the link area, $j=q/A$ the superficial velocity and $\rho_m=\dot m/q$ the homogeneous density. Model dissipated mechanical energy per unit mass as $Kj^2/2$. The corresponding pressure requirement is

$$
\Delta p_K=K\rho_m j^2/2
          =\frac{K\dot m q}{2A^2},\qquad
p_{\mathrm{out}}=p_v+\Delta p_K .
$$

$K$ is dimensionless, finite and nonnegative. Its value requires calibration. This local loss uses the homogeneous convention even if the pipe uses drift. Restrict its use to subcritical fittings with modest changes in density. A flashing choke requires a separate model.

Solve the [pipe momentum equation](traverse.md) upstream from $p_{\mathrm{out}}$, recomputing fluid properties at local pressures. The upstream node receives the inlet pressure

$$
p_u=p_v+\Delta p_K+\Delta p_{\mathrm{gravity}}
    +\Delta p_{\mathrm{friction}}+\Delta p_{\mathrm{acceleration}} .
$$

Each branch entering $u$ sees this same receiving pressure. Increased flow through a common export line can therefore raise the required BHP at another well even when that well's own rate stays fixed. The model assumes ideal junctions with no additional mixing or area-change losses.

At zero flow the rate vector cannot identify the fluid standing in the pipe. Supply `static_density_kg_m3` on every pipe. A shut branch uses $p_u=p_v+\rho_{\mathrm{static}} g\,\mathrm{rise}$ with $g=9.80665$ m/s², zero friction, acceleration and fitting loss, and an empty station profile. The prescribed static column can differ from the limiting flowing density. Check this assumption against shut-in pressure data.

## 4. Flash the separator

Let $X$ be the standard oil carried by the oil phase and $Y$ the standard gas carried by the gas phase. Dissolved gas contributes $R_s X$ to total gas and vaporized oil contributes $R_vY$ to total oil. At the separator pressure, conservation requires

$$
Q_o=X+R_vY,\qquad Q_g=R_sX+Y.
$$

When both hydrocarbon phases coexist, use the saturated ratios and solve

$$
X=\frac{Q_o-R_vQ_g}{1-R_sR_v},\qquad
Y=\frac{Q_g-R_sQ_o}{1-R_sR_v}.
$$

For oil with no free gas, $X=Q_o$, $Y=0$ and $R_s=Q_g/Q_o$. For gas with no oil phase, $X=0$, $Y=Q_g$ and $R_v=Q_o/Q_g$. Both principal amounts vanish for a water-only or empty feed. The [tank partition](../src/tank/solve.rs) selects the admissible branch. Only a ratio associated with a present phase describes its composition.

The separator is a single equilibrium stage. Each outlet reports its complete standard component vector. Actual phase rates at separator conditions use the formation volume factors $B_\alpha$.

| Outlet | Standard component vector in `separator` | Actual phase rate |
|---|---|---|
| `oil_sm3_s` | $(X,0,R_sX)$ | $B_o X$ |
| `water_sm3_s` | $(0,Q_w,0)$ | $B_w Q_w$ |
| `gas_sm3_s` | $(R_vY,0,Y)$ | $B_g Y$ |

The last column is reported in `local_phase_rates_m3_s`. The oil and gas ports may each carry two components. Downstream processing to stock-tank conditions would require further separation.

## 5. Reproduce the balances

The example combines $(0.0034,0.001,0.2)$ and $(0.0012,0.001,0.5)$ standard m³/s. At 5 MPa, $R_s=100$, $R_v=0.002$, $B_o=1.2$, $B_w=1$ and $B_g=0.01$. Thus $X=0.004$ and $Y=0.3$ standard m³/s. The oil port carries 0.4 standard m³/s dissolved gas. The gas port carries 0.0006 standard m³/s vaporized oil. Actual oil, water and gas rates are 0.0048, 0.002 and 0.003 m³/s. The total mass flow is

$$
820(0.0046)+1000(0.002)+0.85(0.7)=6.367\ \mathrm{kg/s}.
$$

The example's predicted pressures are approximately 5.08477 MPa at the manifold, 14.87678 MPa at W1 and 9.19202 MPa at W2. These values depend on the chosen hydraulic closures and spatial resolution.

- `rates_sm3_s` and `pressures_pa` in the report include all nodes. `links` preserves input order. Each `traverse` ends just upstream of its outlet fitting.
- `balance_error_sm3_s` and `mass_error_kg_s` measure products minus inputs. The separator checks against its incoming stream. The full network checks against the original well streams. Relative discrepancies above $10^{-11}$ fail the calculation, with exact closure required for an absent component.
- `max_abs_pressure_error_pa` covers the largest segment residual and the absolute error of each complete link equation, including the fitting. A small equation residual gives no bound on spatial discretization error. Refine `segments` and compare pressures before using a result.

The [verification cases](../tests/gathering.rs) also check independent laminar-flow pressures, shared backpressure, nested mixers, re-dissolution, wet gas, static columns, equivalent pipe subdivision and invalid inputs. Field use requires independent validation of fluid tables, phase holdup, friction, fitting losses and measured pressure profiles over the intended operating range.
