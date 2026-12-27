# Communicating tanks and dynamic aquifers

In the [worked example](../examples/connected_black_oil.json), a producer draws from the west tank for five days. The east tank communicates with the west across a fault and receives support from an aquifer. After shut-in, the west tank recovers pressure while the aquifer keeps losing water. All three start at 20 MPa.

| Day | West pressure (MPa) | East pressure (MPa) | Aquifer pressure (MPa) | Cumulative influx (standard m³) |
|---:|---:|---:|---:|---:|
| 0 | 20.0000 | 20.0000 | 20.0000 | 0 |
| 5 | 18.1677 | 18.9907 | 19.7894 | 42.1156 |
| 6 | 18.4799 | 18.9541 | 19.7230 | 55.4012 |
| 10 | 18.9929 | 19.1236 | 19.5353 | 92.9470 |

The aquifer pressure declines in response to its water loss. A prescribed influx would require supplying that history as input. Two representations let you choose between water-filled grid cells and a finite store with known pressure response. The [Darcy comparisons](connected-verification.md) use the water cells.

## 1. From mass conservation to a tank equation

Integrate component mass conservation over a fixed rock volume. Surface fluxes across the boundary and wells account for the change in mass. Divide by the fixed standard density of each component to obtain balances in standard m³. Internal dissolution and vaporization cancel, since a changing phase partition leaves the component mass unchanged.

Use a common temperature and pressure per tank with zero capillary pressure. For each tank solve simultaneously for $x_i=(p_i,O_i,W_i,G_i)$, where the three amounts are **total** oil, water and gas component inventories. At trial pressure, the [equilibrium split](tank.md#2-split-once-at-a-trial-pressure) gives standard oil $X$ carried by liquid oil, standard gas $Y$ carried by gas, and ratios $R_s,R_v$. When both hydrocarbons are present, $O=X+R_vY$ and $G=Y+R_s X$. If a phase disappears the same four unknowns remain valid.

For the [tabulated fluid and rock laws](tank-pvt.md), write $b_\alpha=1/B_\alpha$. Divide phase volumes by the pore volume $V_i(p_i)$ to get trial occupancies

$$
(S_o,S_w,S_g)_i = \frac{1}{V_i}\left(\frac{X_i}{b_{oi}},\frac{W_i}{b_{wi}},\frac{Y_i}{b_{gi}}\right),
\qquad H_i=\sum_\alpha S_{\alpha i}-1.
$$

The first equation is $H_i=0$. The other three equate the change in inventory $U_i=(O_i,W_i,G_i)$ to net transfers. Give each edge one arbitrary orientation. Let $D_{ie}$ be $+1$ at its tail, $-1$ at its head and zero elsewhere. For step length $\Delta t$, the [assembled balance](../src/tank/connected/flow.rs) is

$$
R_i=U_i^{n+1}-U_i^n+
\Delta t\left(q_i^{prod}-q_i^{inj}+\sum_e D_{ie}F_e\right)^{n+1}
-(0,\Delta W_{a,i},0)^{\mathsf T}=0.
$$

Here $\Delta W_{a,i}$ is the sum of analytical aquifer transfers into $i$. Numerical water cells are already in the edge sum. Summing these equations cancels every edge exactly in real arithmetic because the columns of $D$ sum to zero. Adding each analytical aquifer balance also cancels $\Delta W_a$. The remaining terms are the field inventory change and external well transfers.

## 2. What crosses a connection

For each side of a face, integrate the one-dimensional Darcy law over length $\ell$, normal permeability $k$ and area $A$. The same local volume rate must cross both half connections. Adding the two pressure losses gives the series transmissibility

$$
T_{ij}=\left(\frac{\ell_i}{k_i A_i}+\frac{\ell_j}{k_j A_j}\right)^{-1}.
$$

It has units of m³. The mobility is applied once, separately. A calibrated fault can supply $T$ directly. Let $\rho^*$ denote standard component densities. By dividing each phase mass by its local volume,

$$
\rho_o=b_o(\rho_o^*+R_s\rho_g^*),\qquad
\rho_w=b_w\rho_w^*,\qquad
\rho_g=b_g(\rho_g^*+R_v\rho_o^*).
$$

With depth $d$ positive down, $g=9.80665$ m/s² and arithmetic face density, the potential drop and principal component rates are

$$
\Phi_\alpha=p_i-p_j-\tfrac12(\rho_{\alpha i}+\rho_{\alpha j})g(d_i-d_j),\qquad
u_\alpha=T_{ij}\Phi_\alpha\left(\frac{k_{r\alpha}}{\mu_\alpha B_\alpha}\right)_{\mathrm{up},\alpha}.
$$

Use the tail for $\Phi_\alpha\ge0$ and the head otherwise, independently for each phase. The [relative permeability rule](tank.md#3-eliminate-the-well-rates) uses the trial end saturations. Only the upstream composition of the **host phase** enters each cross term. The oriented standard component rate is

$$
F_e=(u_o+R_{v,\mathrm{up},g}u_g,\quad u_w,\quad u_g+R_{s,\mathrm{up},o}u_o)^{\mathsf T}.
$$

In the [vertical case](../bench/connected/cases/countercurrent.json), the top is at lower pressure. On day one, about 0.301 standard m³ of oil and 0.341 of water move down while the net gas component moves up by 686.78 standard m³. Choosing one upstream side from pressure alone would get the liquid directions wrong.

At a completion there is one state and no datum offset. Replace $T$ by the connection factor and $\Phi_\alpha$ by the common positive drawdown. At fixed trial state the resulting vector of component rates has the form $q=Ld$. For component target $q_c^*$ use $d=\min(q_c^*/L_c,\max(p-p_{\min},0))$ when $L_c>0$. If the target is positive but its slope is zero, use the pressure bound so other mobile components can still flow. A zero target closes the well. For `liquid_rate`, replace the component slope by $L_o+L_w$ to control the total standard volume of oil and water. In this mode both phase rates and the water cut can respond. Prescribed BHP uses only the nonnegative pressure difference. The solver recalculates rates and active controls during each residual evaluation.

## 3. Two ways to represent an aquifer

### Numerical water cells

Set `aquifer` to `true` for a fully water-saturated tank. Its water storage is $U_w=V(p)b_w(p)$ and its local storage derivative is $V'b_w+Vb'_w$. Water influx changes both the pressure and the amount remaining. A chain of these cells models finite pressure propagation through a spatial aquifer. Water can flow in either direction according to its potential. Hydrocarbon transfer across faces touching a marked cell is disabled. To study hydrocarbon invasion leave the cell unmarked and initialize it with water. Use a single representation for each physical water volume.

### Finite analytical storage

An [analytical aquifer](../src/tank/connected/aquifer.rs) has one attachment at the tank's water pressure datum. Let $C_a>0$ be its constant storage in standard m³/Pa and $J_a\ge0$ its productivity in standard m³/(s Pa). The law follows by differentiating $W_a=W_a^0+C_a(p_a-p_a^0)$ and using the pressure-driven rate $q_a=J_a(p_a-p_b)$.

$$
C_a\dot p_a=-J_a(p_a-p_b),\qquad z=J_a\Delta t/C_a.
$$

Hold the boundary at the trial end pressure $p_b=p_i^{n+1}$. Substituting $p_a^{n+1}=p_a^n-\Delta W_a/C_a$ into the backward Euler flow equation gives the first formula below. Direct integration of the linear pressure equation gives the second.

$$
\Delta W_a=C_a(p_a^n-p_b)
\begin{cases}
 z/(1+z) & \text{backward Euler},\\
 1-\exp(-z) & \text{exponential}.
\end{cases}
$$

The exponential integral is exact for that held boundary. The reservoir and the moving boundary still incur time discretization error. Use `-expm1(-z)` for short intervals. When `allow_backflow` is false and $p_a^n\le p_b$, set the transfer to zero in both equations. The cumulative signed influx determines the next aquifer pressure. Reconstruct the remaining water from pressure and check its balance. Reject a nonpositive pressure or exhausted water store.

**Hand check.** At a fixed 20 MPa boundary with $p_a^0=21$ MPa, $C_a=10^{-3}$, $J_a=10^{-8}$ and $\Delta t=10^5$ s, backward Euler gives 500 standard m³ and the exponential gives 632.121. A [second test](../tests/connected.rs) couples the boundary pressure to a 1000 m³ water cell. Starting at 10 MPa with $c_f=10^{-7}$ Pa⁻¹ and constant $B_w=1$, the quadratic rock law gives 1105 m³ at 11 MPa. An aquifer at 13 MPa with $C_a=1.05\times10^{-4}$ and $z=1$ supplies exactly 105 m³ by backward Euler, finishing at 12 MPa. The simultaneous solution recovers both pressures.

## 4. Numerical method and reporting

The [dense Newton solver](../src/tank/connected/newton.rs) uses four equations per cell and eliminates the wells and analytical aquifers. The previous accepted pressure and the greater of the previous component inventory and a full pore volume of its principal phase set the column scales. Divide component residuals by the same volume scales. Differentiate the whole residual with two-sided secants shortened at bounds. The scaled perturbation is 1% of the current maximum scaled residual, bounded between $2\times10^{-8}$ and $10^{-6}$.

Solve the nonsymmetric system by elimination with partial pivoting. Backtrack by halving the update until the infinity norm decreases sufficiently. Restrict trials to the pressure domain and nonnegative amounts. Even a trial on a bound must satisfy all original equations. Require maximum scaled residual at most $3\times10^{-14}$ and scaled Newton correction at most $2\times10^{-11}$. Singular pivots, failed line search or iteration exhaustion return an error.

Normalize phase volumes together only after the filling error is within $2\times10^{-13}$. Reconstruct each component inventory from the normalized phases and check step and cumulative errors both locally and over the entire system. Internal acceptance is $10^{-10}$ times the greatest of initial plus injected amount, ending inventory, cumulative production and one standard m³ per component. These checks are separate from the [cross-simulator limits](connected-verification.md). No hidden timestep subdivision occurs.

Near first oil entry into a water-filled region, a small residual relative to pore volume can still be large relative to the oil present. The solver checks the full balance before committing each converged trial. If this check fails it continues Newton updates on the same interval, requiring a decreasing residual and all the original tolerances. The [trace-oil regression](../tests/liquid_rate.rs) exercises this case. The [Volve joint study](../bench/volve/joint.md) tests liquid and oil control on identical calendars.

Use `ConnectedBlackOil::run()` in Rust or call `start()`, `state()` and `advance(&period)` for one interval at a time. Clone a simulator to branch from the accepted state. Trial pressures, phase changes, face volumes and aquifer transfers are committed together. A failed step leaves them untouched.

## 5. Input and output contract

Use `kind` equal to `connected_black_oil` and `schema_version` equal to 1. The [example](../examples/connected_black_oil.json) is a complete SI case.

| Input | Meaning |
|---|---|
| `pvt`, `relperm`, `min_pressure_pa`, `max_pressure_pa` | Shared isothermal fluid, saturation functions and absolute pressure bounds from the [single tank](tank.md) |
| `density_kg_m3` | Positive oil, water and gas densities at the same standard conditions used for component volumes |
| `tanks` | Unique `id`, `depth_m`, `rock`, `initial` and optional `aquifer` flag. The dense reference implementation supports 1–128 cells |
| `connections` | One `from`, `to` and nonnegative `transmissibility_m3` per unordered pair. Zero isolates that connection. Loops through multiple nodes are allowed |
| `aquifers` | Optional list with `id`, attached `tank`, `initial_pressure_pa`, `initial_water_sm3`, `storage_sm3_pa` and `productivity_sm3_s_pa`. Optional `integration` is `backward_euler` by default or `exponential`. Backflow defaults to off |
| `schedule` | Periods of `duration_s` split into `steps` equal intervals. Unlisted tanks have no external transfers during that period |
| `controls` | At most one record per `tank` in a period. Supply `injection_sm3_s` and either `withdrawal_sm3_s` or a `producer` as in the [single-tank interface](tank.md#5-input-output-and-scripting). Numerical aquifer cells accept prescribed water rates only |

Each `states` entry includes field totals and component errors. The initial state has zero transfers. Tank reports add `net_inflow_sm3` to the single-tank outputs. It accumulates signed intercell and analytical aquifer flow, excluding wells. A connection reports the endpoint `rate_sm3_s` and cumulative `transfer_sm3` in its declared orientation. Analytical aquifers report pressure, water remaining, interval and cumulative influx, and both water balance errors.

With the [Python environment](../README.md#python-310) configured, the following script prints the pressure recovery and water support.

```python
import json
from pathlib import Path
import rumbal

case = json.loads(Path("examples/connected_black_oil.json").read_text())
for row in rumbal.run(case)["states"]:
    p = {t["id"]: t["pressure_pa"] / 1e6 for t in row["tanks"]}
    print(row["time_s"] / 86400, p, row["aquifers"][0]["influx_sm3"])
```

## 6. Does a daily step resolve the recovery?

Keep the same ten-day example and change the number of equal steps in **both** five-day periods. Every run lands on the shut-in time. Results from the backward Euler model were

| Step | West pressure at shut-in (MPa) | West pressure at day 10 (MPa) | Water influx by day 10 (standard m³) |
|---:|---:|---:|---:|
| 24 h | 18.16775 | 18.99286 | 92.9470 |
| 12 h | 18.14261 | 19.00217 | 93.5589 |
| 6 h | 18.12990 | 19.00707 | 93.9174 |
| 3 h | 18.12351 | 19.00957 | 94.1115 |
| 1.5 h | 18.12030 | 19.01084 | 94.2125 |

The daily run predicts about 47 kPa more pressure at shut-in and 1.27 standard m³ less influx than the finest run. The finest run is a comparison point. Choose a timestep by refining until the quantity that matters to the decision is insensitive within a stated tolerance.

This model uses well-mixed tank saturations at each completion. It omits capillary pressure, thermal changes, hysteresis and subcell displacement fronts. The [production solver](production.md) couples this graph to wells and a shared gathering network.
