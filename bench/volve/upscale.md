# Volve communication from the fine grid

On 8 August 2010 the archived ECLIPSE simulation showed a cumulative water export of 689,498 Sm³ from the F-12 group. The earlier five-contact tank model predicted a net receipt of 113,290 Sm³. Which cells allowed exchange between F-12 and the water-bearing region?

The Darcy NOGAP graph puts **all 26 direct faces** between these two groups on a 4,100-cell island without a completion. The faces join FIPNUM 8 and 9 at I = 14–15 and J = 34–35. Collapsing all of region 8 into F-12 and all of region 9 into the water tank had connected volumes between which pressure cannot propagate in this graph. F-12 still has an indirect path to water support through F-14.

As an independent check we read both directions of the archived FIPNUM 8 to 9 export. Oil, water and gas all round to zero Sm³ at all 339 post-initialization reports. The zero alone cannot establish that an island is isolated. The connected-component calculation supplies that evidence. The file `island.csv` retains the printed exports.

Of the 183,545 active cells, 142,937 share one connected component containing all 719 distinct completion cells. Its edited pore volume is 98.345 million m³ out of 115.854 million m³. A positive-transmissibility path is necessary for pressure communication. Thresholds, low mobility and the time available can still restrict flow.

| Compartment | Fraction of edited PV in the well domain |
|---|---:|
| F-12 | 99.9607% |
| F-14 | 100.0000% |
| Northwest | 99.9900% |
| Water | 77.1202% |

## Unit-flow calculations

Consider two compartments A and B. Keep their cells in the well domain and seal every face to the remaining compartments. This excludes a path through a third tank which would otherwise contribute twice. For each remaining connected component spanning both sides, distribute a source of one reservoir m³/day over A and an equal sink over B in proportion to the edited pore volumes \(V_i\) on each side of that component. Write \(b_i = V_i/\sum_A V_j\) in A and \(b_i = -V_i/\sum_B V_j\) in B.

With one fluid of viscosity 1 cP and no gravity, solve the conservative steady flow equations

\[
 \sum_j t_{ij}(p_i-p_j)=b_i,\qquad
 \Delta p = b^\top p=\bar p_A-\bar p_B,\qquad
 T_{\mathrm{eff}}=\frac{1}{\Delta p}.
\]

Here we use numerical values in m³, cP, bar and days. The face conductance is the numerical value of the transmissibility \(t_{ij}\) at 1 cP. The resulting geometric coefficient \(T_{\mathrm{eff}}\) has units m³ cP/(bar day). Set one pressure to zero to remove the arbitrary datum. The linear system is solved by sparse LU with one residual correction. If several components span both sides, their conductances add in parallel for the same imposed mean pressure drop. Components touching only one side carry no exchange in this experiment.

The code independently assembles the face flows for every cell, including the grounded cell. Summing over A must recover one m³/day. Multiplication by pressure gives the dissipation check \(b^\top p = \sum_{i<j}t_{ij}(p_i-p_j)^2\). A uniform unit jump across the cut is an admissible pressure field, so the sum of face transmissibilities on that cut bounds the effective coefficient from above. Over all four tests, the largest sum of absolute local residuals was below \(9\times10^{-10}\) m³/day. The largest relative dissipation defect was below \(4\times10^{-15}\).

| Contact | Faces anywhere | Faces in well domain | Raw sum over all faces | Effective coefficient |
|---|---:|---:|---:|---:|
| F-12 to F-14 | 1,816 | 1,816 | 36,204.676 | 483.10181 |
| F-14 to Northwest | 2,525 | 2,525 | 1,202.776 | 32.31914 |
| F-12 to Water | 26 | 0 | 3,648.775 | 0 |
| F-14 to Water | 1,170 | 1,170 | 31.114 | 11.86067 |
| Northwest to Water | 18 | 18 | 2,028.700 | 0.80324 |

Multiply both coefficient columns by \(10^{-3}/(10^5\times86400)\) to obtain m³. Rumbal then applies the upstream relative permeability and fluid viscosity for each phase. The large reduction between the face sum and the effective value reflects the additional pressure gradient inside the groups. The result depends on the selected source distribution, boundary conditions and compartment grouping. We do not assume that each pressure mode equilibrates in one report interval.

## Replay with identical controls

Starting from the saved five-contact cases, we change one assumption at a time. The first calculation repeats the previous pressure fit. The second removes the contact on the island. The third replaces the remaining four coefficients by the grid estimates. Finally we divide each tank's initial pore volume between its connected and isolated shares, keeping its initial pressure, fluid ratios, saturations and rock law. This preserves the initial components. There are four communicating cells and three additional cells with no transfer. The latter retain their original inventories. The split assumes that the initial saturations and fluid properties are uniform within each group. It suppresses internal redistribution within isolated islands.

The controls are the net regional component outflows reported by ECLIPSE. We retain the fixed 3,060 m datum and initial regional pressure offsets from the four-compartment study. For each reporting group, pressures are weighted by current hydrocarbon pore volume except for the water group, where the weights are pore volumes. For the field we weight each individual cell by hydrocarbon pore volume. Each of the 339 endpoints after initialization contributes equally. The grid coefficients and storage fractions use no pressure history in their estimation.

| Assumptions | Field pressure MAE, bar | 2013–16 pressure MAE, bar | F-12 water saturation MAE, percentage points | F-12 cumulative water export MAE, Sm³ |
|---|---:|---:|---:|---:|
| Previous five-contact fit | 14.00 | 18.30 | 3.15 | 417,293 |
| Island contact removed | 14.59 | 19.61 | 2.16 | 287,990 |
| Grid coefficients | 19.42 | 23.30 | 2.16 | 288,799 |
| Grid coefficients and connected storage | 19.94 | 25.95 | 2.17 | 289,184 |

Removing the island contact alone changes the F-12 prediction on 8 August 2010 to 78,444 Sm³ exported. The final model gives 64,151 Sm³ exported. This gets the sign right and still misses most of the reference transfer. By 1 October 2016 the final model gives 2.839 million Sm³ and the archive gives 2.599 million Sm³. Positive values denote cumulative net water leaving the compartment across internal faces, excluding wells.

Water-region pressure MAE decreases from 15.21 to 7.56 bar. The field mean moves farther from the reference. The first pressure difference at two decimals appears on 21 January 2008 before production. The largest signed difference of the final model is +33.70 bar on 9 March 2016. The alternative schedules give field MAE of 24.38 bar using historical water injection factors and 74.58 bar using the unadjusted workbook. Saturation fronts, well placement inside each volume, multiple fluid regions, gravity and time-dependent phase mobility remain unresolved by the upscaling.

The earlier GAP grid with external pore-volume edits and the native NOGAP grid give the same connected fractions. The largest coefficient change is 0.00094% or less. For the final tank model on all three schedules the largest change in field pressure was −0.00002854 bar on 6 August 2016. Cumulative F-12 export changed by at most 0.338 Sm³. This tests the sensitivity of the reduction. Local pressure differences on the fine grid may be larger.

## Numerical verification

We independently solved all three final seven-cell cases using the unchanged pinned Darcy CPU driver and compared every endpoint and face with Rumbal. Over 1,017 intervals the maximum absolute pressure difference was 0.0001471 Pa in Northwest on 6 August 2016 with the adjusted schedule. The maximum absolute phase saturation difference was below \(8.58\times10^{-14}\) and the maximum scaled cumulative balance residual was below \(4.07\times10^{-11}\). The signed field residuals at maximum magnitude across both codes were −3.00 × 10⁻⁶ Sm³ oil, −3.48 × 10⁻⁶ Sm³ water and −4.05 × 10⁻⁴ Sm³ gas. These checks exercise the reduced cases. They are distinct from fine-grid dynamics, CUDA and OPM Flow verification.

## Reproduce

Use a Rumbal checkout with Python, NumPy and SciPy, the release binary, the pinned CPU dependency and the Volve inputs described in `bench/volve/connected.md` and `bench/volve/grid.md`. The reference run used NumPy 2.5.2 and SciPy 1.18.0. Set `DARCY_INIT` to the path of a `darcy-init` build supporting native PORV, NOGAP and the TRANZ cap. The earlier GAP reconstruction uses the default binary in the sibling Darcy checkout.

```sh
cargo build --release --locked
python3 -m bench.volve.grid --output target/volve/grid
python3 -m bench.volve.study --output output/volve-connected --grid-results target/volve/grid
python3 -m bench.volve.grid --native-pinch --binary "$DARCY_INIT" --output target/volve/fullgrid
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -m bench.volve.upscale --grid target/volve/grid --output target/volve/upscale/gap
python3 -m bench.volve.upscale --other target/volve/upscale/gap --archive target/volve/2016.zip
VOLVE_FULLGRID=target/volve/fullgrid VOLVE_CONNECTED=output/volve-connected \
  python3 -m unittest discover -s tests -p 'test_volve_upscale.py' -v
```

The default output is `output/volve-upscale`. Open `connectivity.svg` and `pressure.svg` offline. The files `connections.json` and `connected_fraction.json` are inputs for calibration. The file `summary.json` records source hashes, graph tests, errors and CPU comparisons. The optional `sensitivity.json` contains signed NOGAP minus GAP changes. The files `field.csv` and `regions.csv` contain paired histories for all variants. Pressures are in bar absolute, saturation is a fraction and export volumes are in standard m³. The `hc` column gives hydrocarbon pore volume in reservoir m³. The `matched`, `adjusted` and `raw` folders hold replayable final models and timestep audits. Use the supplied driver as documented in `bench/volve/darcy.md` for the carrier decks.

Adapted from [Equinor's Volve release](https://www.equinor.com/energy/volve-data-sharing), credited to Equinor, ExxonMobil Exploration & Production Norway AS, Bayerngas Norge AS and the Norwegian Petroleum Directorate under the [Equinor Open Data Licence](https://cdn.equinor.com/files/h61q9gi9/global/de6532f6134b9a953f6c41bac47a0c055a3712d3.pdf). The map and derived grid data adapt [dabiged's Volve2OPM grid](https://github.com/dabiged/Volve2OPM/tree/8c724cfca4ec44c0a95ed880d7473eefae0a531a) under [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). The input data and generated results remain separate from the code.
