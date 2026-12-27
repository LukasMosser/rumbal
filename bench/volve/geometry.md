# Gauge depths and three-rate tests at Volve

The production logging crews compared their tools with the permanent downhole pressure gauges. We use the measured depth of each comparison station to estimate where the daily pressure was observed. The station locations are proxies. The exact instrument positions and the correspondence to the daily workbook channels remain uncertain.

## From a survey to a pressure traverse

Measured depth (MD) follows the borehole. True vertical depth (TVD) determines the gravitational head. Both are positive down from the rig datum. We interpolate TVD linearly in MD between the two neighbouring survey stations. The other survey points in [geometry.py](geometry.py) are a sparse selection for plotting. They do not constitute a reconciled directional survey. The reports contain repeated and sometimes conflicting shallow stations.

| Well | Survey stations (MD, TVD), m | Gauge MD, m | Gauge TVD, m | Flow length, m | Vertical rise, m |
|---|---|---:|---:|---:|---:|
| 15/9-F-12 | (2900.5, 2739.1), (2939.7, 2762.8) | 2929.0 | 2756.33 | 2909.0 | 2736.33 |
| 15/9-F-14 | (2545.5, 2533.9), (2586.0, 2569.9) | 2547.5 | 2535.68 | 2527.5 | 2515.68 |

The bracketing surveys are in reports `15_9_F_12_2007_08_15` and `15_9_F_14_2008_05_23`. The gauge comparisons started at 09:00 on 15 March 2009 for F-12 and 10:00 on 11 March 2009 for F-14. The dates in the report names normally refer to the following midnight. The text retains the half metre in F-14's depth that the activity's numeric MD field omits.

We assume a surface pressure port 20 m below the rig datum in the vertical section. The F-12 casing hanger was at 20.8 m on 13 January 2008 and the F-14 back-pressure valve was at 20.4 m on 27 June 2008. Neither locates the pressure tap exactly. Subtract the port depth once from MD for flow length and once from TVD for rise. To test the sensitivity, set `wellhead_md_m=0` in `geometry.lift_case`. Each traverse uses one uniform pipe of equivalent inclination. Rates, fluid model, pressure control, roughness and segment count are held fixed relative to the original lift case.

For comparison, the Norwegian Offshore Directorate reports a Kelly bushing elevation of 54 m for [F-12](https://factpages.sodir.no/en/wellbore/pageview/development/all/5599) and [F-14](https://factpages.sodir.no/en/wellbore/pageview/development/all/5351). This places the gauges roughly 2702.33 m and 2481.68 m below mean sea level. The [F-14 final well report, §2.2](https://developer.cognite.com/assets/files/well_report-085e775f1c7a400ec1557322eee5201e.pdf#page=5) gives 54.9 m, shifting the latter estimate to 2480.78 m. The ECLIPSE `WELSPECS` pressure references of 2705 m and 2476.1 m describe the simulation. No sea-level conversion enters the height difference between pressure ports. We have not shifted measured pressures to the simulation datum.

## Tubing

The F-12 completion activity on 24 January 2008 at 21:00 identifies 7 in tubing. The F-14 entry on 23 June 2008 at 04:00 specifies 7 in and 29 lb/ft. We assume the same nominal weight for F-12. The [Tenaris pipe dimensions](https://www.tenaris.com/media/eb0hlvn1/tenarishydril-premium-connections-catalog.pdf#page=28) give a 0.408 in wall. This gives a nominal internal diameter of (7 − 2 × 0.408) × 0.0254 = 0.1570736 m. Actual restrictions, wall tolerances and the installed supplier are unresolved.

The F-12 tubing landing on 29 January 2008 at 20:30 records an activity MD of 3028.4 m. The F-14 hanger test on 27 June 2008 at 02:30 gives 2620 m after landing. These operating depths indicate the extent of the strings. We lack joint-by-joint tallies. The pressure traverse stops at the gauge above each of these depths. F-14 installation records include a gas-lift mandrel. We have no separately verified injection history at the mandrel for this calculation.

## An independent check on local drawdown

During the March 2009 production logging operations the crews varied the flow rate and recorded a stabilized flowing bottomhole pressure at each gauge. Times below are local activity starts (UTC+1). Pressure readings can occur later in each activity. F-14 values are explicitly approximate.

| Well | Start in March 2009 | Reported rate, Sm³/d | Gauge pressure, bar | Use |
|---|---|---:|---:|---|
| F-12 | 15 Mar 16:30 | 4500 | 276.6 | Endpoint |
| F-12 | 16 Mar 02:15 | 3000 | 283.7 | Withheld |
| F-12 | 16 Mar 06:00 | 1500 | 290.2 | Endpoint |
| F-14 | 10 Mar 00:45 | 1600 | ≈283 | Endpoint |
| F-14 | 10 Mar 10:00 | 3000 | ≈273 | Withheld |
| F-14 | 11 Mar 01:45 | 4250 | ≈267.5 | Endpoint |

A straight line through the low and high rates gives an apparent productivity index
\(J=(q_H-q_L)/(p_L-p_H)\) and a prediction \(\hat p(q)=p_L-(q-q_L)/J\).
For F-12 we obtain 220.59 Sm³/d/bar and predict 283.40 bar at 3000 Sm³/d, an error of −0.30 bar. For F-14 the corresponding values are 170.97 Sm³/d/bar, 274.81 bar and +1.81 bar. The first test stepped down and the second stepped up. With a single middle point per well these data cannot identify the cause of the deviation from linearity.

The reports describe hourly pressure stability thresholds of 0.1 bar for F-12 and 0.1–0.2 bar for F-14. They provide no instrument uncertainty, rate phase split or explicit absolute/gauge convention for these steps. A constant pressure offset cancels in the differences. The intercept is an extrapolation to zero rate at gauge depth. We keep these short tests separate from daily allocations and from estimates of reservoir pressure.

## Sources and reproduction

Adapted from [Equinor’s Volve data](https://www.equinor.com/energy/volve-data-sharing). Credit to Equinor, ExxonMobil Exploration & Production Norway AS, Bayerngas Norge AS and the Norwegian Petroleum Directorate. The [Equinor Open Data Licence](https://cdn.equinor.com/files/h61q9gi9/global/de6532f6134b9a953f6c41bac47a0c055a3712d3.pdf) applies. The licensed data may not be sold. No endorsement is implied.

We used [bengsoon's conversion of 1,759 daily drilling reports](https://huggingface.co/datasets/bengsoon/volve_daily_drilling_report/tree/f0cbe11bfebb23f007b57a52cb903d9075db777c). The [Encyrex study](https://encyrex.com/prototypes/fbhp-simulator.html) helped locate the production logging activities. We obtained survey and test values from the report records. The [field study](README.md) describes the separate sources for the daily volumes and historical simulation.

The study uses the small transcription directly. For an optional source audit from the repository root, fetch the pinned conversion and run the verifier with DuckDB. It checks the SHA-256 before reading Parquet, then checks each selected survey pair, gauge station, tubing description and rate step against the corresponding well.

```sh
mkdir -p target/volve
curl -fL "$(python3 -c 'from bench.volve.geometry import DDR_URL; print(DDR_URL)')" -o target/volve/drill.parquet
uv run --no-project --with duckdb==1.4.4 python -m bench.volve.geometry target/volve/drill.parquet
PYTHONPATH=python python3 -m unittest discover -s tests -p 'test_volve_geometry.py' -v
```
