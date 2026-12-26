# Fluid and rock properties for a black-oil tank

The [property module](../src/tank/pvt.rs) maps pressure and composition to the storage and flow coefficients in the [component balances](black-oil.md). It assumes a uniform temperature and a common phase pressure. Use the same standard state for component volumes in the PVT data, production, injection and initial inventories.

## Quantities and interpolation

For a phase $\alpha$ at reservoir conditions, define the formation volume factor $B_\alpha$ as the local phase volume divided by the standard volume of its principal component. Thus a local volume $V$ carries $V/B_\alpha$ of that component. Darcy flow supplies a local volumetric flux proportional to $k_{r\alpha}/\mu_\alpha$, so the corresponding standard flux is proportional to $k_{r\alpha}/(B_\alpha\mu_\alpha)$. Dissolved gas and vaporized oil accompany their host phases at ratios $R_s$ and $R_v$.

The input field `b` means $B$, in local m³ per standard m³. Input viscosity is dynamic viscosity in Pa s. The two ordinates that the code interpolates are

$$
Y=\left(\frac{1}{B},\frac{1}{B\mu}\right).
$$

For a coordinate $x$ between adjacent knots $x_0$ and $x_1$, define $t=(x-x_0)/(x_1-x_0)$ and $Y(x)=(1-t)Y_0+tY_1$. The choice to interpolate these two quantities matters. For instance, if $B$ goes from 2 to 1 and $\mu$ from 0.001 to 0.004, the midpoint ordinates are $(0.75,375)$. Interpolating the raw inputs first would instead give $(2/3,266.67)$.

These conventions match the CPU property model in the companion Darcy project's `src/fluid.rs`. Use strictly ordered, fully populated tables. Rumbal requires coverage of its declared pressure range and all equilibrium compositions within that range. Supply at least two points per curve. Darcy can extend short branches and extrapolate some data. For a direct comparison, supply identical complete curves to both solvers.

## Oil and gas models

| Input | Equivalent Darcy data | Coordinates |
|---|---|---|
| `oil.model = dead` | PVDO | `points` in increasing `pressure_pa`, each with `b` and `viscosity_pa_s`. $R_s=0$ |
| `oil.model = live` | PVTO | `branches` in increasing `rs` from zero. Each has pressure `points` starting at its bubble pressure. Bubble pressures must increase |
| `gas.model = dry` | PVDG | Same pressure point format as dead oil. $R_v=0$ |
| `gas.model = wet` | PVTG | `branches` in increasing `pressure_pa`. Each has `points` with `rv`, `b`, `viscosity_pa_s`, ordered from positive saturated `rv` down to zero |

Use absolute pressure in Pa. Ratios `rs` and `rv` are standard gas per standard oil and standard oil per standard gas, respectively, with both volumes in m³. Each ratio refers to the component dissolved or vaporized in a particular phase. The ratios are generally different from field gas and oil production ratios.

### Live oil

The initial pressure on each fixed-$R_s$ branch gives the bubble curve $p_b(R_s)$. Linearly invert that curve at the requested pressure to get saturated $R_s^*(p)$. For oil containing $R_s\le R_s^*(p)$, interpolate $p_b$ at that ratio. The overpressure is $\Delta p=p-p_b(R_s)$. Evaluate each neighboring branch at its own bubble pressure plus the **same** $\Delta p$. Use the $R_s$ interpolation weight to blend the two resulting pairs of ordinates.

For example, let the bubble points at $R_s=0,80$ be 1 and 5 MPa. At 5 MPa and $R_s=40$ the overpressure is 2 MPa. Read the first branch at 3 MPa and the second at 7 MPa, then average. This explains why an upper branch may need data above the maximum tank pressure. For each adjacent pair with lower bubble pressure $p_{b,0}$, both branches must cover at least $\max(0,p_{max}-p_{b,0})$ above their own bubble pressures. At saturation the overpressure vanishes.

### Wet gas

Each fixed-pressure branch starts at its saturated ratio. Interpolate those first values across pressure to get $R_v^*(p)$. For gas containing $R_v\le R_v^*(p)$, let $f=R_v/R_v^*(p)$. In each neighboring isobar $i$, evaluate the gas ordinates at $f R_{v,i}^*$. Blend those pairs using the pressure interpolation weight.

For example, let the isobars at 1 and 5 MPa have saturated ratios 0.002 and 0.006. At 3 MPa and $R_v=0.002$, $f=0.5$. Read the two isobars at 0.001 and 0.003, respectively. This choice preserves both the dry and saturated limits.

### Invertibility

The hydrocarbon inventory equations have determinant $1-R_sR_v$ when written in principal-component volumes. The code requires $1-R_s^*R_v^*>10^{-8}$ throughout the specified interval. This numerical margin guards against a near-singular phase split. It cannot ensure that the data represent a physically stable fluid.

Testing only table knots could miss a singularity. Between consecutive points in the union of the two saturation grids, $R_s^*=a+bt$ and $R_v^*=c+dt$ for $0\le t\le1$. Their product is quadratic. In addition to the endpoints, test $t=-(ad+bc)/(2bd)$ whenever $bd<0$ and this vertex lies inside the segment. One regression case has endpoint products 0 and 0.4 but reaches 1.1 at the midpoint.

## Water and rock

Use `reference_pressure_pa` for each independent reference pressure. Water has `b`, `viscosity_pa_s`, `compressibility_pa_inv` and `viscosibility_pa_inv`. Rock has `pore_volume_m3` at its reference pressure and `compressibility_pa_inv`.

Let $c_f=d\ln V_p/dp$, $c_w=d\ln(1/B_w)/dp$, $c_v=d\ln\mu_w/dp$. Integrating with constant coefficients gives exponential factors. To reproduce Darcy's ROCK and PVTW approximations, truncate each exponential at second order with $Q(x)=1+x+x^2/2$. For respective reference pressures $p_f$ and $p_w$,

$$
V_p=V_{p,0}Q(c_f(p-p_f)),\qquad
\frac{1}{B_w}=\frac{Q(c_w(p-p_w))}{B_{w,0}},\qquad
\frac{1}{B_w\mu_w}=\frac{Q((c_w-c_v)(p-p_w))}{B_{w,0}\mu_{w,0}}.
$$

The last term uses a direct quadratic for the combined coefficient. Rock and water compressibilities must be nonnegative and keep $c\Delta p>-1$ so the storage polynomial remains on its increasing branch for positive compressibility. The approximation needs small pressure corrections for physical accuracy.

## Converting a FIELD deck

Let $L=0.158987294928$ m³ per STB or reservoir barrel, $G=28.316846592$ m³ per Mscf and $P=6894.757293168$ Pa per psi. Convert absolute pressures by multiplying by $P$, compressibilities and viscosibility by dividing by $P$, and viscosities in cP by multiplying by 0.001. Water and oil formation volume factors carry identical volume conversion factors in their numerators and denominators. For gas and phase ratios use

$$
B_{g,SI}=B_{g,FIELD}\,L/G,\qquad
R_{s,SI}=R_{s,FIELD}\,G/L,\qquad
R_{v,SI}=R_{v,FIELD}\,L/G.
$$

These conversions preserve $R_sR_v$. Using a gas quantity in scf instead of Mscf changes the volume by a factor of one thousand. The [Darcy coupling notes](darcy.md) give the pressure and liquid-volume definitions.

Run `cargo test --locked --lib tank::pvt` for interpolation, unit, domain, monotonicity and phase-split checks.
