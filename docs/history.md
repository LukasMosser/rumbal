# History matching and uncertainty

Start with the [synthetic gas history](../examples/history_match.json). From the source root run
`rumbal run examples/history_match.json` or pass the same object to the Python API.
The model inside `model` is a complete forward case. A history match or optimization
cannot be nested there. All parameter paths are JSON Pointers into this case.
Observation and forecast paths point into the corresponding Rust report.
Use the report's native SI units for values, bounds and standard deviations.

```python
import json
from pathlib import Path
import rumbal

job = json.loads(Path("examples/history_match.json").read_text())
fit = rumbal.run(job)
if not fit["converged"]:
    raise RuntimeError("The history match did not converge")
print(fit["data_rank"], fit["forecasts"])
forecast = rumbal.run(fit["fitted_model"])
```

## From balance to a measured prediction

For dry ideal gas in a rigid tank at constant temperature, remaining moles
are proportional to pressure. A withdrawal of standard volume $G_p$ from an
initial $G$ leaves $p=p_i(1-G_p/G)$. Three synthetic pressures of 20, 18 and
15 MPa at withdrawals of 0, 10 and 25 million standard m³ give $p_i=20$ MPa
and $G=100$ million standard m³. The same line predicts 10 MPa at 50 million.
The measured 9.8 MPa is held out, so the residual is two standard deviations
and contributes four to the reported holdout statistic. Withdrawal of 70
million gives a pressure forecast of 6 MPa.

In a general model let $f_i(\theta)$ be a pressure, rate or other scalar from
a full forward simulation, with measurement $y_i$ and known uncertainty
$\sigma_i>0$. Assuming independent normal errors and optional independent
normal priors gives the negative log likelihood plus prior penalty, up to a
constant and a factor of two,

$$
\chi^2=\sum_{i\in fit}\left(\frac{f_i-y_i}{\sigma_i}\right)^2
+\sum_{j\in prior}\left(\frac{\theta_j-\mu_j}{s_j}\right)^2 .
$$

Use one term per independent observation. Repeated observations at a
single output are permitted. Reserve separate, genuinely unseen measurements
with `holdout: true`. They do not enter calibration or the covariance calculation.

## Bounded solve

Set $x_j=(\theta_j-l_j)/(u_j-l_j)$ so all bounds are zero and one. The
[input model](../src/history.rs) supplies the initial values. Choose only
continuous parameters. At each iteration compute derivatives of the
standardized residuals $r$ by perturbing the normalized coordinates by
$10^{-5}$. Use one-sided differences near a bound or an invalid trial. If
both perturbations fail, reduce the increment by a factor of ten, twice at
most. Each evaluation restarts the forward case. Invalid steps never
replace the best accepted model. Count them in `invalid_evaluations`.

For a local approximation $r(x+d)\simeq r(x)+Jd$, differentiating its
squared length with a quadratic damping term gives

$$
(J^T J + \lambda D)d=-J^Tr,\qquad D_{jj}=\max(1,(J^TJ)_{jj}).
$$

Freeze active variables whose descent direction points out of bounds.
Equilibrate the diagonal before pivoted elimination. Project the trial into
the box, accept only a lower objective, reduce damping by three on success
and increase it tenfold on rejection. The projected gradient is divided by
the larger of one and the corresponding Jacobian column norm. Convergence
requires the largest absolute scaled entry to be at most
$10^{-7}(1+\|r\|_2)$. Failure to improve after 18 attempts or reaching the
iteration cap returns the best iterate with `converged: false`. Inspect that
flag even after a successful process exit. The search is local.

## Interpreting uncertainty

The unregularized `data_rank` uses the data rows alone. Information pivots
below or equal to $10^{-12}$ times the largest equilibrated diagonal are
treated as singular. A prior can supply missing information. In that case the
reported precision depends on the assumed prior, even if historical data
alone leave a parameter unconstrained.

For full rank including priors and an interior converged solution,
$C_x=(J^TJ)^{-1}$ and $C_\theta=S C_x S$ with
$S_{jj}=u_j-l_j$. The rows and columns of `covariance` follow the reported
parameter path order. A scalar forecast $g$ has approximate standard error
$\sqrt{(\nabla_x g)^T C_x\nabla_x g}$. This is uncertainty in the fitted
mean. Future measurement scatter, structural errors, correlated errors and
scenario uncertainty require separate treatment. Covariance and propagated
errors are null for nonconvergence, active bounds or unresolved singularity.
A phase or control switch can invalidate a linear approximation even at
full numerical rank.

The [analytic tests](../tests/history.rs) compare the 6 MPa forecast error
against the independent straight-line formula
$\sigma\sqrt{1/n+(G_p-\bar G_p)^2/\sum_i(G_{p,i}-\bar G_p)^2}$,
about 0.333 MPa. The [Python test](../tests/test_history.py) also recovers
a synthetic black-oil pore volume from early pressure and saturation, then
checks a later gas saturation and reruns the fitted model. These are
verification problems with known generating models. No field qualification
is implied.
