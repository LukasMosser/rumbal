# Volve in four compartments

Can communication between regions explain the field pressure that a single tank misses? We recover the completion locations, group eleven reporting regions into four communicating volumes and replay the production history. We use Darcy twice. Its grid reader checks the detailed geometry and a separate four-cell calculation checks the reduced model against Rumbal. We compare the resulting pressures and fluid exchange to the archived 2016 ECLIPSE report. We also test a pressure traverse against flowing gauges on two producers.

**The single tank still gives the smaller field pressure error.** Across 339 intervals the mean absolute difference from ECLIPSE is 11.58 bar for one tank and 14.00 bar for four with the respective simulated outflows. The extra compartments let us ask where water moved. For example, on 8 August 2010 the F-12 group had exported 689,498 Sm³ in ECLIPSE. Our model had received 113,290 Sm³. By October 2016 the two cumulative exports were within 34,000 Sm³. Checking only the last report would conceal the earlier reversal.

## Run the study

Open `index.html` in a generated study directory. Its plots work offline. Change the compartment, the source of the well controls and the map layer. Move across the plots or use the date slider to read simultaneous pressure, rates and exchange. The daily gauge plot has its own clock.

From a Rumbal checkout with Python 3.10+ and stable Rust 1.88+, run

```sh
cargo build --locked --release
python3 native/verify_pin.py
python3 -m bench.volve.study --download
target/release/rumbal run target/volve/connected/matched/rumbal.json > target/volve/replay.json
```

Omit `--download` to use cached inputs. The workbook and the print archive are pinned by SHA-256. `--xlsx`, `--archive`, `--output` and `--binary` accept local paths. The transcribed drilling observations are in the source. The dynamic comparison needs only the checked-in Darcy sources, rustc and the Python standard library. The [Darcy instructions](darcy.md) describe how to run the exported `Volve.DATA` for each case. **Use the supplied driver** to read its graph and signed control records. A simulator that skips the comments would solve a different problem.

For the optional top-depth map and a check of all five grouped contacts, use the [static grid procedure](grid.md) with a separate Darcy checkout. We used `darcy-init` at `23c14f5b50567a8b507c4ccfa1f610c250269ae9`. With that binary built in the sibling checkout, run

```sh
python3 -m bench.volve.grid --download
python3 -m bench.volve.study --download --grid-results target/volve/grid
PYTHONPATH=python RUMBAL_BIN=target/release/rumbal \
  VOLVE_XLSX=target/volve/production.xlsx VOLVE_PRT_ZIP=target/volve/2016.zip \
  VOLVE_GRDECL=target/volve/reg/grid.grdecl DARCY_INIT=../darcy/target/release/darcy-init \
  python3 -m unittest discover -s tests -p 'test_volve*.py' -v
```

For offline browser checks with optional Python Playwright and Chrome installed, run `python3 -m bench.volve.check_atlas target/volve/connected --channel chrome --figures`. Omit `--channel chrome` for Playwright Chromium. Rebuild figures after changing the results.

## From well completions to a graph

The [completion records](completions.md) give grid indices and the regions penetrated by each well. We grouped regions to keep each production or injection stream in one tank. The grouping is a modelling decision. The eleven FIPNUM regions are simulator reporting volumes. The dashed multipliers on the map only show selected restrictions in the geological model.

| Tank | FIPNUM | Workbook wells |
|---|---|---|
| F-12 | 1, 3, 8, 11 | F-12 and injector F-4 |
| F-14 | 2, 4 | F-14, F-11, F-15 D and both roles of F-5 |
| Northwest | 6, 10 | F-1 C |
| Water | 5, 7, 9 | Initially water-filled, no prescribed well |

We mapped P-F-11B to F-11. The workbook does not establish that alias independently. We use the completion cells to assign total streams, without imposing synthetic rates on individual completions. The initial water volume is finite and can receive oil and its dissolved gas.

The static reconstruction recovers 183,545 active cells with 508,139 positive links. The edited reference pore volume agrees with the print file to within 0.48 m³ and all 719 distinct completion cell depths agree to within 0.05 m. The 17 connected region pairs reduce to five cross-group contacts, including the contact between regions 8 and 9. Darcy's GAP approximation yields 146 vertical bridges. The original NOGAP report lists 72 pinch connections. We lack a face-by-face reference. Only the four-cell case advances in time here.

## Conservation and pressure

Write \(U_{ic}\) for the standard volume of component \(c\) in compartment \(i\). Let \(D_{ic}\) denote the net volume removed through its wells during an interval. With \(q_{ijc}\) positive out of \(i\), the implicit balance is

\[
 U_{ic}^{n+1}-U_{ic}^{n}+D_{ic}
 +\Delta t\sum_j q_{ijc}^{n+1}=0 .
\]

The phase flux is \(T_{ij}(k_{r\alpha}/\mu_\alpha)_{\rm up}(p_i-p_j)\) at common depth. Dividing the oil and water fluxes by their upstream formation volume factors gives the corresponding standard rates. Gas moves both as free gas and in solution with the oil. The paired internal terms cancel in the field balance. A positive `water_export` is the cumulative net volume sent to neighbouring tanks, excluding the well terms.

We use the first echoed SOF3, SWFN and SGFN tables. The two oil curves are evaluated at \(1-S_w\) and \(1-0.157-S_g\) respectively, retaining the knots of both interpolants. The region 1 live-oil fluid and extensions are those in the [single-tank study](README.md). We use a common rock compressibility of \(2\times10^{-5}\) per bar at 329 bar, no capillary pressure and no threshold pressure. These choices discard spatial variability, including saturation fronts and depth-dependent mobility.

For each group we sum the printed initial component volumes. All initial gas is dissolved. At the 3,060 m datum we set \(p_0=337\) bar absolute, solve for the unit-volume storage coefficients and scale the reference pore volume and \(S_w\) to preserve the oil and water amounts. The initial solution ratio is gas divided by oil where oil exists. Each summed regional component differs from its printed field total by 1 Sm³. We retain the regional amounts.

For comparison with the simulation we add the computed pressure **change** to each group's initial reported average. This fixes its hydrostatic offset throughout. We weight the producing region pressures by current hydrocarbon pore volume and use pore volume for the initially water-filled group. A trace of oil would make its hydrocarbon weighting unstable. The field mean uses each model's own current hydrocarbon pore volumes. The calculated starting mean is 329.60645 bara, compared with 329.61 bara printed. The first difference visible at two decimals occurs on 21 January 2008, before well flows start. ECLIPSE rises to 329.62 bara while the tanks remain at 329.61 bara. All pressure statistics exclude initialization and weight report endpoints equally.

## What was fitted

For the matched schedule we difference consecutive cumulative well outflows in the regional report. Over the entire history the largest discrepancies between the summed regional and field outflows are 2 Sm³ oil, 2 Sm³ water and 32 Sm³ gas. The largest residuals after cancelling reported inter-region exchanges are 3, 2 and 2 Sm³ respectively. We leave these print discrepancies in place. A report interval in this study can contain many internal ECLIPSE steps.

The archived simulation also reports its own material balance error for each region. Its sign is initial inventory minus current inventory minus cumulative well and inter-region outflows. The largest printed errors by magnitude were −726 Sm³ oil and −110,379 Sm³ gas in region 2 on 17 October 2008 and +4,539 Sm³ water in region 5 on 29 March 2016. We reconstruct each of these balances at all 3,740 region snapshots. The maximum difference from the printed error is 2 Sm³, consistent with rounding. These errors remain in the reference and enter neither model as a compensating source.

The search evaluates 27 combinations using the first 191 intervals ending before 2013. The loss is the mean of the three producing groups' pressure mean absolute errors. We fit no water pressure or saturation data. All five contacts share three effective geometric transmissibility parameters in m³.

| Contacts | Candidates (m³) | Selected (m³) |
|---|---|---:|
| F-12 to F-14 | 2e−11, 5e−11, 1e−10 | 1e−10 |
| F-14 to Northwest | 5e−13, 2e−12, 1e−11 | 5e−13 |
| Each producing group to Water | 1e−12, 5e−12, 2.5e−11 | 2.5e−11 |

All three values lie at search boundaries. We cannot identify unique fault properties from this experiment. The 148 later pressures were excluded from the objective. Rates throughout remain prescribed, and the study used the historical record during model development. The split is retrospective.

## Pressure response

The other two schedules aggregate the workbook's daily allocations over the same half-open date intervals. Each day contributes once. The adjusted schedule applies the historical injection factors before aggregation. Negative water allocations contribute a credit. The model uses signed net volumes even when a producer and injector share a tank.

| Prescribed volumes | Field mean absolute error (bar) | 2013–16 error (bar) | Last pressure (bara) |
|---|---:|---:|---:|
| Workbook | 58.39 | 76.48 | 426.99 |
| Workbook with injection factors | 17.16 | 23.71 | 380.21 |
| Simulated regional outflows | 14.00 | 18.30 | 363.21 |
| Single tank, simulated field outflows | 11.58 | 15.03 | 360.26 |

The ECLIPSE mean ends at 341.68 bara. Even after matching the reported component withdrawals the four-tank pressure is biased high by 13.95 bar over all reports. Its largest error is +24.55 bar on 18 February 2016. Halving each step changes the matched compartment pressures by at most 0.5584 bar, in the Northwest on 16 March 2009. This sensitivity is small compared with the discrepancy. It does not establish timestep convergence. Differences in controlled volumes account for much of the raw pressure gap, without establishing that the field meters were wrong.

| Matched history | Pressure mean absolute error (bar) | Water saturation mean absolute error (percentage points) |
|---|---:|---:|
| F-12 | 11.27 | 3.15 |
| F-14 | 13.81 | 1.22 |
| Northwest | 18.42 | 1.48 |
| Water | 15.21 | 0.47 |

## Gauge pressure and rate

The [survey and well test notes](geometry.md) identify the March 2009 pressure stations and the interpolation of true vertical depth. The traverse uses recorded wellhead pressure and onstream component rates. We keep the two well calculations separate from reservoir pressure. We assume one equivalent pipe of nominal 157.07 mm internal diameter and a pressure port 20 m below the rig datum. The gauge locations are inferred from correlation stations. The F-12 tubing weight remains unverified.

| Producer | Later paired days | Original mean absolute error (bar) | Survey mean absolute error (bar) | Middle rate test error (bar) |
|---|---:|---:|---:|---:|
| F-12 | 254 | 10.31 | 7.95 | −0.30 |
| F-14 | 546 | 12.12 | 14.58 | +1.81 |

Across 800 paired later observations the error increases from 11.54 to 12.47 bar. Both traverses fail on one earlier F-12 day, 4 June 2008, at a reported wellhead pressure near 1.03 bar. The log retains both failures. The independent three-rate check fits the low and high rates and withholds the middle rate. The reported phase and pressure basis are uncertain. Flowing downhole measurements cannot establish field-average pressure.

## Audit files

- `field-history.csv` contains field pressure in bara, reported standard volumes per calendar day over the preceding interval and cumulative net water in Sm³. `reference.csv` holds 3,740 region snapshots. `reservoir.json` records all search scores, errors, input hashes and timestep sensitivity.
- `completions.csv` and `grid-logical.json` hold the completion snapshots and the logical projection. The optional `columns.csv`, `region_pairs.csv` and `grid-summary.json` describe the separately reconstructed grid.
- Each of `matched`, `adjusted` and `raw` has a Rumbal JSON case, a Darcy carrier deck, `regions.csv` with a pressure comparison in bar, phase fractions and cumulative component amounts in Sm³, and the complete Darcy audit. Solver pressures in the cell audit are at the common datum in Pa.
- `gauge-comparison.csv`, `rate-tests.csv`, `wells.json` and two example lift cases cover flowing pressures.

All 1,017 intervals passed the [Darcy CPU checks](darcy.md) against pinned revision `90038fff4ef269a93cde05b50c878cf07d82b566`. The largest absolute pressure discrepancy was 0.0000579 Pa. The largest saturation discrepancy was 1.13 × 10⁻¹³. The largest absolute cumulative field residuals across both codes were 1.25 × 10⁻⁶ Sm³ oil, 3.49 × 10⁻⁶ Sm³ water and 1.66 × 10⁻⁴ Sm³ gas. Agreement shows numerical consistency for this reduction. This reduced case uses a CPU reference. The separate [fine-grid study](oil-entry.md) compares Darcy CPU, Metal and Flow. Independent qualification for production use remains open.

## Data credits

Adapted from [Equinor’s Volve data](https://www.equinor.com/energy/volve-data-sharing) with credit to Equinor, ExxonMobil Exploration & Production Norway AS, Bayerngas Norge AS and the Norwegian Petroleum Directorate. See the [Equinor Open Data Licence](https://cdn.equinor.com/files/h61q9gi9/global/de6532f6134b9a953f6c41bac47a0c055a3712d3.pdf). The licensed data may not be sold. No endorsement is implied. The [pinned workbook and archived print file](https://github.com/f0nzie/volve_eclipse_reservoir/tree/0d34eaf1be7003a6c251dea938de3e3738501d71/inst/rawdata) and the [drilling report conversion](https://huggingface.co/datasets/bengsoon/volve_daily_drilling_report/tree/f0cbe11bfebb23f007b57a52cb903d9075db777c) supply the history. The optional grid geometry and derived depth map adapt [dabiged’s Volve2OPM](https://github.com/dabiged/Volve2OPM/tree/8c724cfca4ec44c0a95ed880d7473eefae0a531a) under [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). Keep the input datasets and generated data separate from the software.
