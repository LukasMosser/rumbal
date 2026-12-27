# Volve joint history match

Can a model fit to the first part of the history describe the rest? We fit the same four communicating compartments twice. In one experiment we specify total liquid production and let the model determine how much is oil and how much is water. In the other we specify oil production and allow the water rate to respond. In both, gas production, pressure and water cut are outputs. We compare the results to the archived 2016 ECLIPSE pressure history and to the allocations and flowing pressures in the production workbook.

The oil target gives the smaller joint objective during calibration. It also leads to a severe overprediction of water production once additional wells come on stream. The difference is visible in the generated `joint.png`. Field pressure ends at 153.74 bara with the oil target and 398.68 bara with the liquid target. The archived simulation ends at 341.68 bara. Even the better fit has a substantial late bias.

## Reproduction

Follow the [upscaling procedure](upscale.md) through the NOGAP static reconstruction and effective connections. Use the release build containing the `liquid_rate` control. The study uses Python 3.12.13, NumPy 2.5.2, SciPy 1.18.0 and Matplotlib 3.11.1 for plotting. With these packages available, run from the Rumbal checkout

```sh
cargo build --release --locked
cargo test --locked --test liquid_rate
python3 -m bench.volve.joint
python3 -m bench.volve.joint_plot output/volve-joint
PYTHONPATH=python RUMBAL_BIN=target/release/rumbal \
  VOLVE_XLSX=target/volve/production.xlsx VOLVE_UPSCALED=output/volve-upscale \
  VOLVE_CONNECTED=output/volve-connected VOLVE_JOINT=output/volve-joint \
  python3 -m unittest discover -s tests -p 'test_volve_joint.py' -v
```

Use `--study`, `--upscaled`, `--xlsx`, `--binary` and `--output` for other paths. Only the fit and plot need the external numerical packages. From the checkout one can replay the fitted cases without SciPy or the field files.

```sh
target/release/rumbal run output/volve-joint/fitted.json > target/volve/liquid-history.json
target/release/rumbal run output/volve-joint/oil/fitted.json > target/volve/oil-history.json
```

## Controls and observations

We use the [well assignments](completions.md), four conductive contacts and [isolated pore volumes](upscale.md). The latter retain their initial component amounts. The pressure comparison includes the isolated volumes using the same initial offsets and pressure weighting as the upscaling study. Only the connected share of each group supplies the wells. All dynamic solves here use Rumbal's connected black-oil model on CPU.

1. Group well records by role, completion region and half-open calendar interval. Apply WEFAC to each daily water injection before aggregation as in the [earlier study](README.md). Negative water allocations enter the reported group totals once. Calendar production rates use the interval length in days.
2. Represent the producers of a group with one aggregate completion. Its effective connection factor is the nominal well factor times the sum of producing hours divided by 24 times the number of calendar days, \(J_\mathrm{eff}=J\sum_w h_w/(24\Delta t_d)\). Several wells can give an exposure greater than one. Each later well in a group shares the effective per-well factor. Northwest has no production before 2013, so we keep its nominal factor fixed.
3. At a trial end state, [the connected solver](../../docs/connected.md) computes a standard component rate vector \(q=Ld\) from its mobility and the nonnegative drawdown \(d\). For the liquid control the target is \(Q_L=q_o+q_w\) at standard conditions, including any vaporized oil recovered at surface. With positive slope and target,

\[
d=\min\left(\frac{Q_L}{L_o+L_w},\ \max(p-150\ {\rm bar},0)\right).
\]

   The oil control instead uses \(Q_o/L_o\). The 150 bara floor at 3,060 m is an assumed operating limit. It is common to both fits. A zero target closes the well. Oil and water production under the same liquid target are complementary. Matching the total gives no independent evidence of a correct split.

4. For F-12 and F-14, average the [screened gauge readings](wells.py) within each interval. At the [gauge depths](geometry.md) we estimate pressure as \(p_\mathrm{bh}-\rho g(3060-z_\mathrm{gauge})\) in Pa. We assume a column density of 780 kg/m³ and a rig datum 54 m above sea level. We compare the interval-end model value with the mean of the qualifying daily readings. The workbook pressure basis is assumed absolute. We have 862 F-12 and 1,321 F-14 well days in the calibration period. All 1,190 later well days come from F-14. The common drawdown of several producers is an approximation to the F-14 pressure after the other group wells start producing.

The reported liquid productivity is \((q_o+q_w)/(\mathrm{exposure}\ d)\) expressed in Sm³/day/bar. Its variation follows the fluid and relative mobilities. With the liquid target it falls from 185 to 116 for F-12 and from 184 to 95 for the F-14 group between their first and last active intervals. We cannot identify independent productivity histories for the later wells from this fit.

## Inversion

We use the 191 intervals ending before 1 January 2013, omitting initialization, and freeze the parameters before replaying all 339 intervals. We pass only the early schedule to the optimizer. The later 148 intervals still use the prescribed production target, exposure and injection. This retrospective test does not predict future well operations.

Each family contributes an equally weighted mean squared scaled error. The families include field and group pressure (15 bar), flowing gauge pressure (20 bar), water cut (0.15), water rate (1,200 Sm³/d) and gas rate (80,000 Sm³/d). We score production only in active producer groups. The reference water cut is water divided by the sum of oil and water volumes in each interval. Neither the controlled target nor injection is scored. We retain both water rate and fraction to see errors at different flow levels. These observations are correlated, as are the simulated field and regional pressures. The scales are engineering weights. They do not represent independent measurement uncertainties.

For eight positive dimensionless multipliers or exponents \(m_j\), we minimize

\[
 \sum_f\frac{1}{n_f}\sum_{i\in f}
 \left(\frac{y_i(m)-y_i^{\rm ref}}{s_f}\right)^2
 +0.01\sum_j \log^2 m_j .
\]

The permeability modification replaces each oil-water curve ordinate \(k\) by \(k_{\max}(k/k_{\max})^m\), preserving endpoints, monotonicity and the gas-oil table. The water-bearing volume has its own state. We vary its two communication factors separately while keeping the grid-derived storage fixed.

| Parameter | Bounds | Liquid target | Oil target |
|---|---:|---:|---:|
| F-12 to F-14 conductance multiplier | 0.1–10 | 2.388 | 3.660 |
| F-14 to Northwest | 0.1–10 | 0.405 | 0.676 |
| F-14 to Water | 0.1–10 | 10.000 | 10.000 |
| Northwest to Water | 0.1–10 | 0.992 | 1.077 |
| Water exponent | 0.55–2.2 | 1.181 | 1.394 |
| Oil exponent | 0.35–1.8 | 0.545 | 0.921 |
| F-12 well factor relative to 3 × 10⁻¹¹ m³ | 0.2–6 | 0.713 | 4.456 |
| F-14 well factor relative to 3 × 10⁻¹¹ m³ | 0.2–6 | 0.691 | 1.253 |

SciPy bounded least squares in log coordinates starts from unit parameters and from a second point with water and oil exponents 1.25 and 0.8. Both starts converge for each control. We select the smaller early objective independently for each control. The best values are 4.71617 for liquid and 3.87970 for oil. The F-14 water contact reaches its upper bound in both cases. We multiply and divide each fitted value by 1.1 within its bounds, then form secants of the scaled data residuals, excluding the penalty. The singular values span 11.12 to 0.00167 for liquid and 36.03 to 0.00170 for oil. These finite perturbations reveal weakly constrained directions. A unique estimate of the underlying fault transmissibility is not supported.

## Mean absolute errors

| Observation | Early liquid | Later liquid | Early oil | Later oil |
|---|---:|---:|---:|---:|
| Simulated field pressure, bar | 8.65 | 15.66 | 9.96 | 123.52 |
| Simulated field and four group pressures pooled, bar | 9.80 | 18.73 | 9.82 | 118.27 |
| Flowing gauge pressure, bar | 12.22 | 37.09 | 15.14 | 113.57 |
| Water cut, percentage points | 11.46 | 18.20 | 10.64 | 20.91 |
| Produced water, Sm³/d | 531 | 388 | 944 | 2,357 |
| Produced gas, Sm³/d | 66,615 | 61,080 | 18,213 | 90,274 |

Before fitting, field pressure errors over the same early interval were 71.13 bar for liquid and 72.78 bar for oil. The unfitted liquid case stalls on interval 228 ending 30 December 2013 near the 500 bar property bound. No failed interval is filled. Over the first 36 later reports available in both liquid runs, the field pressure errors are 135.24 bar before fitting and 3.96 bar after fitting. The 15.66 bar error in the table includes all later dates. The final liquid fit still overpredicts by 57.00 bar, and its worst pressure error is +59.20 bar on 20 September 2016.

Both fitted cases reach the end. All 691 active group intervals meet the liquid target. The oil model meets 541 oil targets and reaches the assumed pressure limit 150 times. The first limit occurs in the F-14 group on 16 September 2014. It produces about 12,725 Sm³/d of water while delivering only 1,688 of 1,754 Sm³/d of requested oil. The excess water withdrawal depletes the model. The fitted liquid model also misses the abrupt F-12 water-cut decrease near the end of 2014. The liquid target provides extra information on total withdrawal, so comparing these cases tests conditioning as well as the inferred parameters.

## Conservation and records

The largest absolute field balance residuals across the two final runs were 3.88 × 10⁻⁷ Sm³ oil, 2.08 × 10⁻⁶ Sm³ water and 6.20 × 10⁻⁵ Sm³ gas. These are reconstructed from initial inventories, final storage at each report, interval duration and the returned production and injection rates.

During development some early trial points passed the pore-volume-scaled Newton check while failing the oil ledger on the first trace entering a large water-filled cell. The [new regression](../../tests/liquid_rate.rs) reproduces this on two synthetic tanks. Rumbal now checks the complete candidate before committing and continues residual-decreasing updates when the audit fails. All original tolerances and timesteps are retained. The six earlier prescribed-control Volve histories were identical before and after this change.

The saved development audit under `before-refinement` contains both earlier search traces and parameter sets. Before refinement the liquid and oil searches rejected 33 and 30 trial points respectively. Their best objectives were 4.71887 and 3.87970, and the later field errors were 15.70 and 123.54 bar. The final searches had no rejected trials among 180 liquid and 189 oil evaluations. This comparison does not remove the unfitted liquid failure at interval 228.

The default output is `output/volve-joint`. Its root holds the liquid case. The `oil` folder holds the oil case. In each, `summary.json` contains scores, counts, extreme residuals and sensitivities. `series.csv` pairs simulated pressures, rates and fractions or measured observations with both runs. A blank baseline indicates no accepted state. `controls.csv` contains achieved rates, targets, pressure limit switches, gauge counts and productivity. `baseline.json` preserves the full original schedule and `baseline-prefix.json` is provided where a full baseline fails. `search.json` contains all optimizer trials. `inputs.json` records numerical versions and SHA-256 digests for both fits. The historical development audit is kept separately and is not regenerated by the final solver.

Data adapted from [Equinor's Volve release](https://www.equinor.com/energy/volve-data-sharing), credited to Equinor, ExxonMobil Exploration & Production Norway AS, Bayerngas Norge AS and the Norwegian Petroleum Directorate under the [Equinor Open Data Licence](https://cdn.equinor.com/files/h61q9gi9/global/de6532f6134b9a953f6c41bac47a0c055a3712d3.pdf). See [well geometry sources](geometry.md) for drilling reports and [upscaling sources](upscale.md) for the adapted [Volve2OPM grid](https://github.com/dabiged/Volve2OPM) under [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/).
