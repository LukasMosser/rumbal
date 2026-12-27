# Volve field study

Start with the [corrected 20-step comparison](oil-entry.md) of Darcy CPU,
Apple Metal and OPM Flow through day 131. It includes an offline interactive
report and a component balance at the moving oil front. The earlier
[full-grid study](local.md) provides context for the original discrepancy. [Grid-based upscaling](upscale.md) and a
[joint liquid-rate fit](joint.md) cover the full 339-interval history
using reduced models. The [comparison method](flow_compare.md) separates
the effects of connectivity, pressure barriers, crossflow and timestepping.

Volve is a waterflood in the North Sea. How much of its pressure history can we explain with the production and injection volumes alone? We represent the reservoir by one well-mixed black-oil tank. We also estimate flowing downhole pressure on five producers. The distinction matters. A flowing gauge includes drawdown and the effect of its elevation. The field-average pressure available here comes from a simulation.

The companion study [Volve in four compartments](connected.md) tests what changes when we resolve the well locations, let fluids move between groups of regions and use pressure gauge depths inferred from drilling records. It includes a static grid reconstruction and a fresh four-cell comparison with Darcy CPU. It produces a separate interactive report with maps, rates and pressure histories.

## Run the study

With a generated study folder, open `index.html` offline. Select a producer and a date to compare pressures and rates. Run any of the five case files with the Rumbal CLI. For example, from that folder with Rumbal on the path, run

```sh
rumbal run tank-workbook.json > result.json
rumbal run lift-F-14-2015-01-01.json > traverse.json
```

To reproduce everything from the Rumbal checkout, use Python 3.10+ and Rust 1.88+ from the repository root. The initial download is about 25 MB. Both files are verified by SHA-256 before parsing. Omit `--download` to use the local cache without network access. No third-party Python packages are needed.

```sh
cargo build --locked --release
python3 -m bench.volve --download
target/release/rumbal run target/volve/results/tank-matched.json > target/volve/matched-output.json
```

Use `--xlsx` and `--archive` to supply the pinned inputs yourself, `--output` for the results directory and `--binary` for a different local Rumbal executable. The default cache is under `target/volve/`. A different workbook revision or simulation report needs a new audit.

| File | Interpretation |
|---|---|
| `tank-workbook.json` | Daily tank model driven by reported volumes |
| `tank-adjusted.json` | Daily sensitivity using the simulator’s water injection factors |
| `tank-matched.json` | Same tank driven by the net withdrawals in the simulator report |
| `lift-*.json` | F-12 and F-14 multiphase lift cases for the first successful held-out day |
| `allocations.csv` | All 15,634 daily records, onstream hours, standard volumes, gauge values and reasons for exclusion from pressure fitting. Blanks preserve missing values |
| `days.csv` | Opening pressure and saturation, cumulative component residuals, and standard volumes for the day beginning on each date. The last row is the closing state. Only `adjusted_bar` uses the injection sensitivity |
| `field.csv` | Pressures at report dates. Oil, gas, produced water and injected water are interval averages in Sm³/calendar day. Net differences are cumulative workbook outflow minus ECLIPSE outflow in Sm³ |
| `pressure.csv` | Selected flowing observations, onstream rates in Sm³/d and pressure estimates in bar. `tank_bar` here is the daily midpoint of the injection sensitivity |
| `summary.json` | Data fingerprints, reconciliation, balance checks, observation counts, fitted coefficients, errors and failed traverses |

## Field balance

We adopt the initial hydrocarbon-pore-volume-weighted mean pressure of 329.61 bar absolute and the initial oil, water and dissolved gas inventories in the 2016 ECLIPSE report. These are simulator inputs to the reduction. The deck’s equilibrium datum pressure is 337 bar at 3,060 m. Assigning this value to the entire tank would start the comparison 7.39 bar too high.

| Quantity | Value |
|---|---:|
| Initial standard oil, water, gas (Sm³) | 21,967,455 · 81,270,001 · 3,036,404,371 |
| Initial solution gas ratio (Sm³/Sm³) | 138.223 |
| Initial water saturation including water-bearing rock | 0.725345 |
| Initial free gas saturation | 0 |
| Rock compressibility (bar⁻¹) | 0.000020 |
| Reduced reference pore volume at 329 bar (m³) | 115,609,877 |
| Original model reference pore volume (m³) | 115,853,949 |

For each component, let \(U\) denote its volume at standard conditions. In a reporting interval with injection \(I\) and production \(P\), conservation requires

\[
U_{n+1}=U_n+I_n-P_n .
\]

At equilibrium, the occupied reservoir volumes sum to the pressure-dependent pore volume. With all gas initially in solution, \(R_s=G/O\). We evaluate oil and water storage in one unit of reference pore volume using the actual Rust property interpolation. Scaling the two occupied fractions to recover the initial oil and water inventories gives the reference pore volume and water saturation. This preserves the three initial component amounts when we replace the gridded model by a single fluid region. The reference pore volume changes by about 0.21%.

We use region 1 at 110 °C for the whole tank. Table pressures are multiplied by 100,000, viscosities by 0.001 and compressibilities by 0.00001 for SI. The six reported saturated oil branches cover solution ratios from 27.4 to 156.9. Rumbal requires a zero-ratio branch and coverage at the upper pressure bound. We add endpoints at 1 and 500 bar using adjacent secants for oil formation volume factor, zero and extrapolated solution ratios, and the nearest branch’s fractional variation with overpressure. High-end saturated viscosity is extrapolated in log space. For dry gas we hold \(pB_g\) and viscosity at endpoint values outside 50–350 bar. The tank uses 50–500 bar bounds. The lift application extends the lower bound to 1 bar. These extensions are assumptions.

Daily volumes are summed by calendar date independently of operating hours. We count only reported transfers. This convention assigns no transfer to a missing entry. The separate monthly sheet provides a cross-check for all 526 well-month keys. The largest paired component mismatch is below 0.000000001 Sm³. F-4 in March 2008 has no daily injection entries and a monthly zero. We retain 34 nonzero volume rows without positive hours in the field balance. Four negative water allocations sum to −532.17 Sm³. The tank interface accepts nonnegative transfers, so those amounts are credits on the inflow side. They enter the net balance once and are excluded from reported physical injection.

Each day runs from one reporting midnight to the next using 86,400 model seconds. The field runs from 31 December 2007 to 1 October 2016. The workbook contains 10,037,080.61 Sm³ oil, 15,318,578.35 Sm³ produced water, 1,475,370,435.94 Sm³ gas and 30,330,133.53 Sm³ injected water. These are allocated well volumes. No sales or reserves adjustment was made.

### Why the choice of controls matters

The first run uses the workbook as reported. The second multiplies water injection by the active WEFAC values for F-4 and F-5. In order from initialization, 7 September 2010, 25 April 2011, 29 February 2012, 17 August 2012 and 13 June 2013 they are 0.96, 1.01, 0.99, 0.98, 0.99 and 1.01. This sensitivity reduces cumulative injection by 344,936 Sm³. The historical simulator adjustments give no independent evidence of a meter error.

The third run differences consecutive cumulative net component outflows printed in the simulator’s FIELD TOTALS. We apply each increment over the exact interval and compare only at its endpoint. This matches printed net transfers to their reporting precision. It cannot recover the individual wells or the internal timesteps. Equal weight is given to each of the 339 reports after initialization.

| Tank input | Bias (bar) | Mean absolute difference (bar) | Worst signed difference (bar) | Final pressure (bara) |
|---|---:|---:|---:|---:|
| Workbook | +55.24 | 55.24 | +83.07 on 2016-09-20 | 422.83 |
| Workbook with WEFAC | +14.22 | 14.64 | +36.65 on 2016-09-20 | 376.41 |
| Simulator net withdrawals | +11.43 | 11.58 | +21.04 on 2016-02-18 | 360.26 |

The first pressure difference occurs before production. On 21 January 2008 the simulated average rises to 329.62 bara. A closed uniform tank remains at 329.61 bara. The first difference in cumulative well outflow appears on 20 February 2008. The workbook exceeds the report by 682.86 Sm³ of oil and 408.22 Sm³ of water and falls short by 153,790.62 Sm³ of gas.

ECLIPSE ends at 341.68 bara. By this date the workbook has 611,176 Sm³ more net water inflow, 56,262 Sm³ more oil production and 31,391,386 Sm³ more gas production than the report. Control differences explain much of the discrepancy. A residual remains even with matched outflows. The reduced model has no explicit fault blocks, spatial saturation fronts or exchange with a separate aquifer. Its pressure is uniform, whereas ECLIPSE reweights local pressures as the hydrocarbon distribution evolves.

For the unadjusted daily run the worst signed residuals reconstructed from storage and source transfers are −1.46×10⁻⁸ Sm³ oil on 2008-07-03, +6.15×10⁻⁸ Sm³ water on 2014-11-06 and −2.68×10⁻⁶ Sm³ gas on 2008-10-03. These quantify numerical closure. They say little about the accuracy of pressure.

## Flowing pressures

We use FLOW_KIND for well role. It differs from WELL_TYPE on 18 rows. Six wells have production records. F-5 has no valid downhole series. We require 20–25 onstream hours, nonnegative reported production of all three components, positive total liquid and positive wellhead and downhole pressure. This retains long clock-change days and screens partial days. Pressure readings are interpreted as bar absolute. The workbook does not settle gauge elevation, absolute versus gauge reference, instrument uncertainty or time averaging. Zero pressure readings are excluded. The differential tubing pressure column would reveal the target and is never a predictor.

For standard volume \(V_c\) and onstream time \(h\) in hours the flowing rate is \(q_c=24V_c/h\) in Sm³/d. Set \(x=(q_o+q_w)/1000\) and \(f_w=q_w/(q_o+q_w)\). We fit two separate empirical equations by least squares per producer with nonnegative slopes and free intercepts.

\[
\widehat p_{dh}=p_{wh}+a+b f_w+c x^2,\qquad
\widehat p_{dh}=\overline p_{tank}-d-e x .
\]

The first expression approximates a column whose density changes with water fraction and whose frictional losses increase with rate. The second uses the mean of opening and closing pressures of the WEFAC run. The offset absorbs elevation and local pressure effects. A zero slope, as fitted for F-1 C and F-15 D in the drawdown model, leaves productivity unresolved. The coefficients are effective parameters.

We fit on 3,501 eligible well-days and withhold 2,043. The test starts in January 2015 except on F-12, where positive flowing downhole readings end in October 2010 and the test starts in January 2010. The test withholds gauge targets. Actual rates, wellhead readings and historically adjusted controls remain available. This is a conditional reconstruction. The historical simulation itself may incorporate information from later field operations.

| Well | Held-out days | Tubing MAE (bar) | Drawdown MAE (bar) | Rumbal lift MAE (bar) |
|---|---:|---:|---:|---:|
| F-1 C | 205 | 9.57 | 15.13 | — |
| F-11 | 598 | 12.03 | 47.15 | — |
| F-12 | 254 | 24.94 | 8.05 | 10.31 |
| F-14 | 546 | 14.22 | 6.54 | 12.12 |
| F-15 D | 440 | 8.46 | 9.84 | — |

Across all five wells, the tubing equation has bias −7.87 bar and mean absolute error 13.20 bar. The largest held-out error is −43.26 bar on F-12 on 18 September 2010. Holding the training-period pressure drop constant gives 29.49 bar MAE. Repeating the training mean downhole pressure gives 17.22 bar MAE. The drawdown model gives 20.19 bar MAE and misses F-11 by −113.59 bar on 3 August 2016. A single field pressure and constant productivity describe some wells poorly.

We also run Rumbal’s isothermal homogeneous multiphase traverse for F-12 and F-14. We assume a vertical tube with 150 mm internal diameter, 45 µm roughness and 32 segments. WELSPECS reference depths of 2,705.0 and 2,476.1 m serve as approximate rises. Actual tubing dimensions and gauge locations remain unverified. The model uses standard densities of 882, 1101.3 and 1.09956 kg/m³ for oil, water and gas, respectively. Of 3,373 calculations, 3,372 solved. The maximum absolute segment residual was 9.11×10⁻⁸ Pa or less. On 4 June 2008, F-12 reports a wellhead pressure of 1.03 bar with a liquid rate of 5,077 Sm³/d. The solver could not resolve a subcritical solution. This training-period observation remains in the empirical study. The 800 held-out lift results alone give 11.54 bar MAE and +11.36 bar bias.

Inspect suspicious readings before engineering use. F-14 on 23 February 2010 reports 71.15 bar downhole and 63.94 bar at the wellhead. This point passes the basic screening and remains in the study. No field acceptance limit was established. Neither the pressure comparisons nor the material balance qualify this model for operations.

## Reproduce the checks

```sh
PYTHONPATH=python RUMBAL_BIN=target/release/rumbal \
VOLVE_XLSX=target/volve/production.xlsx VOLVE_PRT_ZIP=target/volve/2016.zip \
python3 -m unittest discover -s tests -p 'test_volve*.py' -v
```

The default suite uses small synthetic inputs. The two data paths enable the original file checks. Supplying both paths and RUMBAL_BIN also enables the complete field replay. The checks cover unit conversion, timestamps, signed transfers, calibration isolation, data fingerprints, numerical reproduction and the unresolved traverse.

## Data sources and attribution

Adapted from [Equinor’s Volve data](https://www.equinor.com/energy/volve-data-sharing). Credit to Equinor, ExxonMobil Exploration & Production Norway AS, Bayerngas Norge AS and the Norwegian Petroleum Directorate. See the [Equinor Open Data Licence](https://cdn.equinor.com/files/h61q9gi9/global/de6532f6134b9a953f6c41bac47a0c055a3712d3.pdf). The licensed data may not be sold. No endorsement is implied.

The [pinned public mirror](https://github.com/f0nzie/volve_eclipse_reservoir/tree/0d34eaf1be7003a6c251dea938de3e3738501d71/inst/rawdata) contains the original-format workbook and the 2016 print report. We extract both workbook sheets and the region 1 PVT, ROCK, WELSPECS, WEFAC and FIELD TOTALS information from the echoed model and reports. WELSPECS, ROCK and the six WEFAC settings are transcribed constants. The input hashes identify the copies used. These calculations replay Rumbal locally. The single-tank comparison uses the historical ECLIPSE reference. The [fine-grid study](oil-entry.md) uses a separate Flow reference.
