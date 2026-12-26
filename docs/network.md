# A coupled tank, well and surface solve

Run `cargo run --locked -- run examples/network.json`. This example connects two communicating tanks and two producers to a common manifold. A trunk line delivers liquid to a fixed-pressure separator. The separator represents a pressure boundary only. It performs no phase split.

## 1. What is stored

Integrate conservation of mass over tank $i$ and divide by the fixed reference density. Let $U_i(p)$ be the resulting equivalent liquid volume. For a single phase occupying pore volume $V_p$, $U=V_p\rho/\rho_*$, which gives

$$
\frac{dU}{dp}=U\left(\frac{1}{V_p}\frac{dV_p}{dp}
+\frac{1}{\rho}\frac{d\rho}{dp}\right)=U(c_f+c_l).
$$

For small changes, keep the storage $C_i=dU_i/dp$ constant, so $U_i(p)-U_i(p^0)=C_i(p-p^0)$. It can represent a compliant pore volume filled with a constant-density fluid. Using a total compressibility that includes liquid expansion while holding transport density fixed is a first-order approximation. Only storage changes are identified. The case supplies neither original inventory nor a pressure range for the linear approximation. Check both against independent reservoir data.

A junction has zero storage. A boundary has prescribed pressure and exchanges liquid with the exterior. Positive source $s_i$ injects liquid at a tank or junction. Production through an explicit well is already represented by that link.

## 2. What flows

Assign each node a depth $d_i$ measured positive downward from a common datum. Give each link $e$ a fixed orientation $u\to v$. Incidence matrix $B$ has $+1$ at $u$ and $-1$ at $v$ in column $e$. Thus $Bq$ is signed net outflow. For constant density,

$$
\phi_i=p_i-\rho gd_i,\qquad \Delta_e=(B^T\phi)_e=p_u-p_v-\rho g(d_u-d_v).
$$

A uniform shift of all depths changes no link drop. Hydrostatic equilibrium has uniform $\phi$. Use the following laws, with the [pipe friction function](liquid.md) $h$.

| Link model | Flow law | Slope $w_e=dq_e/d\Delta_e$ |
|---|---|---|
| `connection` | $q_e=J_e\Delta_e$ for flow either way | $J_e$ |
| `pipe` | $h(q_e)=\Delta_e$ for flow either way | $1/h'(q_e)$ |
| `producer` | $q_e/J_e+h(q_e)=\Delta_e$ for positive driving pressure | $1/(1/J_e+h'(q_e))$ |
| Closed producer | $q_e=0$ at zero or negative driving pressure | 0 on this branch |

No additional reservoir drawdown belongs in a pipe downstream of a completion that already includes inflow. Pressure changes across the manifold alter both well rates in the same solve.

## 3. The implicit equations

Integrating the tank balance $\dot U=s-Bq$ from time $t_n$ to $t_{n+1}$ and approximating the interval flux by its endpoint gives the backward Euler residual in m³/s

$$
R_i=C_i\frac{p_i^{n+1}-p_i^n}{\Delta t}+(Bq(p^{n+1}))_i-s_i=0.
$$

At a junction the first term vanishes. At time zero all tank pressures are held fixed and only junctions are solved. No volume is transferred during initialization. In subsequent steps the unknowns are tank and junction pressures together. A closed group of tanks needs no fixed-pressure boundary.

Let $F$ index the free nodes. At each Newton iteration solve

$$
J_{FF}\delta p_F=-R_F,\qquad
J_{FF}=\operatorname{diag}(C_F/\Delta t)+B_F\operatorname{diag}(w)B_F^T.
$$

At initialization only the graph term remains. The quadratic form is a sum of storage-weighted squared pressure increments plus slope-weighted squared differences across links, extending fixed-node increments by zero. The matrix is positive definite when every free component reaches a fixed pressure or a positive storage term along links with positive slope. Validation requires a bidirectional path from each junction to a boundary or tank, so the guarantee survives closure of every producer. This conservative rule can exclude networks with a unique solution only while some wells flow.

The [Rust solver](../src/network.rs) uses a dense Cholesky factorization of the free principal submatrix. It reuses the previous pressures as the next initial guess, updates active branches during trial evaluations and halves the update fraction $\alpha$ until

$$
\lVert R_{trial}\rVert_\infty < (1-10^{-4}\alpha)\lVert R\rVert_\infty .
$$

No trial advances the ledger. A nonpositive pivot, failed link inversion, step fraction below $10^{-10}$, more than 60 Newton updates or nonpositive final absolute pressure fails the run. There is no automatic timestep reduction. For background on related hydraulic gradient methods see [EPA's EPANET manual, chapter 13](https://nepis.epa.gov/Exe/ZyPURL.cgi?Dockey=P10113EM.txt).

**Stopping rule.** For each free row, the absolute rate error must be at most $10^{-12}$ m³/s plus $10^{-10}$ times the sum of absolute accumulation, incident rates and imposed source. The magnitude of the remaining undamped correction must also be at most $10^{-7}$ Pa plus $10^{-12}|p_i|$. An exactly zero residual needs no correction. Each threshold addresses a different failure. A small rate can still imply a large pressure change when $C/\Delta t$ is small.

## 4. Case and results

Start from the [complete JSON case](../examples/network.json). Use unique node names, unique link names and consistent pressure datums.

| Field | Contract |
|---|---|
| `liquid` | Constant properties as in [lift](liquid.md) |
| `nodes[]` | `id`, `depth_m` and `model`. A `boundary` takes `pressure_pa`. A `tank` takes initial `pressure_pa` and positive `storage_m3_pa`. A `junction` takes no further data |
| `links[]` | `id`, `from`, `to`, `model`. A `connection` takes `conductance_m3_s_pa`. A `pipe` takes `length_m`, `diameter_m`, `roughness_m`. A `producer` takes `productivity_m3_s_pa` and the same geometric fields inside `tubing`. The two depths determine rise |
| `schedule[]` | Optional. Each period has positive `duration_s` and positive integer `steps`. Its equal steps end at the event boundary |
| `boundary_pressure_pa`, `source_m3_s` | Optional maps from node ID to an absolute boundary pressure or a signed tank or junction source. Overrides apply to **one period**. Omitted settings revert to base pressures and zero sources |

Omit the schedule for a steady solve. The dense reference implementation handles at most 512 nodes and stores up to one million combined node and link records across report times. It targets small systems and verification. Larger systems will need sparse solution and streamed reports.

Each entry in `states` contains elapsed time, node pressures, signed link rates, producer BHP, solver diagnostics and an independent volume ledger. Rates are instantaneous endpoint values. Every internal transfer enters two residuals with opposite signs, so summing over the non-boundary nodes gives the check

$$
E^n=\sum_{i\in tanks} C_i(p_i^n-p_i^0)
+\underbrace{\sum_k\Delta t_k\sum_{i\in boundaries}-(Bq^k)_i}_{\text{cumulative export}}
-\underbrace{\sum_k\Delta t_k\sum_i s_i^k}_{\text{cumulative source}}.
$$

The code reports $E^n$ as `balance_error_m3`. Positive export is delivery to boundaries. Positive source is an addition. A pressure boundary can supply liquid through bidirectional links, in which case its export is negative.

In the example the first three daily steps use 2 MPa at the separator. For two days pressure rises to 4 MPa. The last two days return to 2 MPa with 0.005 m³/s added to the east tank. Net injection is 864 m³. Export is about 7,861.901 m³. Tank inventory falls by about 6,997.901 m³. This is the seven-step answer. See [verification](verification.md) for the effect of timestep size.
