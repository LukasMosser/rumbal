# Dry gas material balance

The [forecast](../examples/gas.json) computes average reservoir pressure at specified cumulative gas production. The [history fit](../examples/gas_history.json) estimates original gas in place (OGIP) from pressure surveys. Both use the same pressure-dependent gas compressibility factor $Z$.

```sh
cargo run --locked -- run examples/gas.json
cargo run --locked -- run examples/gas_history.json
cargo test --locked --lib gas::tests
```

## Conservation

Assume one connected isothermal tank, constant gas-filled pore volume $V$, fixed gas composition and a single gas phase. Production is the only transfer. For a representative equilibrium pressure $p$ and amount $n$ in moles, define $Z$ through $pV=ZnRT$. At a fixed standard pressure and temperature a standard cubic metre represents a constant number of moles. Let $G$ denote the initial standard volume and $G_p$ the standard volume produced. Dividing the current equation of state by its initial value gives

$$
\frac{n}{n_i}=\frac{G-G_p}{G}
=\frac{p/Z(p)}{p_i/Z(p_i)},\qquad
y=\frac{p}{Z(p)}=y_i(1-G_p/G).
$$

Use Pa absolute for every pressure. Every `_sm3` field must share the same standard conditions. The conversion to moles cancels, so record those conditions with the source data. Use equilibrated average reservoir pressures at a common datum. Flowing well pressures include drawdown.

Water influx and changing pore volume break the constant-volume assumption. In such cases even an apparently straight short history can give misleading OGIP estimates. See the discussion of pressure support in [this study of gas material balance](https://doi.org/10.1016/S1018-3639(18)31049-3). The [black-oil equations](black-oil.md) retain component inventories and pore volume explicitly.

## Forecast and inversion

For `kind="gas"`, give positive `initial_pressure_pa` and `initial_gas_sm3` and a nonempty, nondecreasing `cumulative_production_sm3` array with $0\le G_p<G$. Each sample is independent of the sample spacing. This determines pressure versus withdrawal. A time forecast also requires rates or a deliverability model.

With `{"model":"ideal"}`, $Z=1$. With `{"model":"table"}`, supply at least two positive `pressure_pa` and `z` pairs in `points`. Pressure and $p/Z$ must both strictly increase. $Z$ may turn. Within a segment $Z=a+bp$, so $d(p/Z)/dp=a/Z^2$. Increasing endpoint values of $p/Z$ therefore guarantee a unique inverse throughout that segment.

For target $y$ between knots 0 and 1, let $t$ be the interpolation weight on pressure. Solve $p_0(1-t)+p_1t=y[Z_0(1-t)+Z_1t]$ to get

$$
r=\frac{y-y_0}{y_1-y_0},\qquad
t=\frac{rZ_0}{rZ_0+(1-r)Z_1},\qquad
p=p_0+t(p_1-p_0).
$$

The model never extrapolates. Inversion tolerates roundoff of eight machine epsilons relative to a table endpoint. A second evaluation of $Z$ at the recovered pressure gives `balance_error_sm3` equal to $G[y(p)/y_i-(G-G_p)/G]$. A positive error means excess reconstructed gas. The code rejects an absolute error above $10^{-11}G$. This checks numerical closure under the supplied model.

**Hand check.** The example starts at 20 MPa and $Z_i=1$. Producing a quarter of the gas gives $y=15$ MPa. On the upper segment, with pressure in MPa, $Z=0.6+0.02p$. Solving $p=15(0.6+0.02p)$ gives 12.857142857 MPa. The next withdrawal hits the 10 MPa knot. Tests check the analytical solutions on both segments and 301 inverse evaluations including the endpoints.

## Inventory from surveys

For `kind="gas_history"`, supply `z` as above and at least two `observations` with nonnegative nondecreasing `cumulative_production_sm3` and corresponding `pressure_pa`. Repeated measurements are permitted. Production must span at least two numerically distinct values. The initial pressure may be unknown.

Set $x_j=G_{p,j}$ and $y_j=p_j/Z(p_j)$. Minimizing $\sum_j(y_j-a-bx_j)^2$ by setting both partial derivatives to zero gives

$$
b=\frac{\sum (x_j-\bar{x})(y_j-\bar{y})}{\sum (x_j-\bar{x})^2},
\qquad a=\bar{y}-b\bar{x},
\qquad \hat{G}=-a/b.
$$

The fit centers and scales the data. It requires a resolvable negative slope and an inventory above all reported withdrawals. Both `validate` and `run` check these conditions. Row residuals are observed minus fitted $p/Z$. For $n$ observations and residual sum of squares $S$, `rmse_pa` is $\sqrt{S/n}$ and `r_squared` is $1-S/\sum(y_j-\bar y)^2$.

The example perturbs a straight line by $(+0.1,-0.1,-0.1,+0.1)$ MPa. The errors sum to zero and their dot product with cumulative production is zero, preserving the fitted line. The tests expect $a=20$ MPa, $b=-0.2$ Pa per standard m³, $\hat G=100$ million standard m³ and RMSE of 0.1 MPa.

This unweighted fit treats cumulative production as exact and gives equal weight to each $p/Z$ observation. Two points leave no residual degrees of freedom. A small production span can make the extrapolated intercept highly uncertain. Check residual trends, independent volumetrics and withheld surveys before using the estimate.
