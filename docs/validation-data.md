# External measurements and simulator benchmarks

An integrated calculation can conserve every component yet predict the wrong well pressure or send the right total flow into the wrong layer. These tests separate the evidence for hydraulics, completion allocation and reservoir response. Both laboratory screens below run locally.

## Volve field history

The [fine-grid replay](../bench/volve/oil-entry.md) compares the two Darcy
backends with OPM Flow at every one of 20 accepted steps. A water saturation
gap of 0.900 percentage points remains on day 41. All three solutions
in this comparison are simulations.

The [Volve study](../bench/volve/README.md) replays 3,197 days of reported production and injection in a black-oil tank. A second experiment applies the historical injection factors. A third supplies the net component outflows printed by ECLIPSE. These runs compare to a simulated pressure history. A separate comparison holds back 2,043 flowing downhole pressure observations across five wells. The workbook lacks an established downhole gauge datum and an independent series of field-average pressures.

The [four-compartment study](../bench/volve/connected.md) follows the same dates. Matching the regional net outflows gives a field pressure mean absolute difference of 14.00 bar against the archived simulation. The single tank gives 11.58 bar. The independently solved four-cell Darcy CPU case agrees with Rumbal to within 0.000058 Pa across all three schedules. These values measure different things. [Drilling reports](../bench/volve/geometry.md) give station depths for two producers and six pressure and rate observations. The revised geometry improves F-12's daily pressure estimate and increases F-14's error.

## Vertical pressure gradients measured in air and water

Ohnuki and Akimoto measured upward flow in a 0.200 m bore, 12.3 m high pipe. They referenced superficial gas velocity to the top of the section and measured differential pressure along the column. [Original experiment, International Journal of Multiphase Flow, 2000](https://www.sciencedirect.com/science/article/abs/pii/S0301932299000245).

The [screening script](../bench/validation/vertical.py) takes the four air velocities, water velocities and **experimental** pressure gradients from Table 4.4, page 43, of the [University of Oklahoma report for BOEM, March 2018](https://www.boem.gov/sites/default/files/oil-and-gas-energy-program/Resource-Evaluation/Worst-Case-Discharge/University-of-Oklahoma-CFD-Modeling-Report-03-24-18.pdf#page=43). The CFD and correlation columns are excluded. The table labels the pipe nominally as eight inches. Use the experimental bore reported by the authors.

```sh
cargo build --release --locked
python3 bench/validation/vertical.py
python3 bench/validation/vertical.py --check
```

The first run writes `target/vertical.csv`. Override the executable with `--rumbal` or `RUMBAL_BIN`. The second run checks numerical reproducibility against the [recorded predictions and errors](../bench/validation/vertical.csv). A match only establishes that the predictions have stayed the same.

We use the report's 2 m vertical computational length for a constant-property gradient estimate. Set the reference state at the assumed 101,325 Pa absolute outlet so that each input volume rate is $Q_i=j_i\pi D^2/4$. With unit formation volume factors, no mass transfer and constant diameter, the pressure profile is linear. The predicted gradient is $(p_{in}-p_{out})/(1000 L)$ in kPa/m. Assume a smooth wall and nominal 30 °C properties. Water and air densities are 995.7 and 1.165 kg/m³. Their viscosities are 0.798 and 0.0186 mPa s. A dummy oil table has zero flow. The second closure uses the existing [drift example](../bench/production/cases/drift_lift.json) with $C_0=1.1$ and $V_d=0.18$ m/s. No parameter was fitted to these four observations.

| Air, m/s | Water, m/s | Measured, kPa/m | Homogeneous, kPa/m | Drift, kPa/m |
|---:|---:|---:|---:|---:|
| 0.03 | 0.18 | 9.05 | 8.373 | 9.055 |
| 0.03 | 1.06 | 9.70 | 9.538 | 9.595 |
| 0.26 | 0.18 | 7.00 | 4.005 | 5.949 |
| 0.26 | 1.06 | 8.50 | 7.893 | 8.260 |

**Mean absolute errors were 1.110 and 0.350 kPa/m**, respectively. The third point exposes a material discrepancy. At the higher air rate and lower water rate the homogeneous model underpredicts by 42.8% and the drift model by 15.0%. Slip reduces gas holdup at a given gas flux, increasing the weight of the column. This improves all four predictions here. Four points from one rig are insufficient to choose a field correlation.

The table does not identify a unique pressure-tap interval for these numbers. Atmospheric outlet pressure, fluid properties and wall finish are assumptions. The CSV's `ideal_full_kpa_m` is a sensitivity calculation over the full 12.3 m with 128 segments and $B_g=p_{out}/p$. At the third point this gives 6.606 kPa/m with drift. It changes both gas compressibility and averaging length, so exclude it from the primary score. Establish tap elevations and local gas conditions before using the experiment to tune a closure.

## Inclined bubble drift and vertical pressure gradients

Run the [inclination screen](../bench/validation/inclined.py) after building
the release binary. The [recorded errors](../bench/validation/inclined.csv)
use prediction minus observation and divide by the observation for percent error.

```sh
python3 bench/validation/inclined.py --check
```

For air bubbles rising in stagnant water in a 25.4 mm bore, compare the
dimensionless intercept $Fr=V_{gj}/\sqrt{gD}$ at angles above horizontal.
[Ando, Muzzo and Lima (2021)](https://www.sistema.abcm.org.br/articleFiles/download/32212)
report ten video measurements at each of two angles in Tables 3–4.
The measured mean velocities at 90° and 45° were 0.172 and 0.245 m/s
with sample spreads reported as 0.001 and 0.002 m/s. Use their tabulated
$Fr$ values directly, avoiding extra rounding. Table 1 of the same paper
reports the seven Gómez-Bueno (2010) observations. Use the experimental
column before corrections. No uncertainty is given there.

For each angle evaluate the [Taylor bubble closure](traverse.md) at
two numerical probe speeds $j=0.1,0.2$ m/s with 10% gas by volume rate
and $C_0=1.2$. Extract $2u_g(0.1)-u_g(0.2)=V_{gj}$ and check the slope.
This isolates the stagnant-limit intercept of the linear law. It supplies
no evidence for the choice of $C_0$, pressure losses or thermal behavior.
The bubbly screen independently repeats the four vertical gradient
calculations above with $C_0=1.2$ and assumed $\sigma=0.071$ N/m.
No parameter was fitted to these measurements.

| Observation | Count | Bias | Mean absolute error | Largest absolute error |
|---|---:|---:|---:|---:|
| Ando, $Fr$ | 2 | +0.0686 | 0.0686 | 0.1362 at 45° |
| Gómez-Bueno, $Fr$ | 7 | +0.1037 | 0.1069 | 0.1489 at 30° |
| Ohnuki, kPa/m | 4 | −0.1288 | 0.1949 | 0.4967 at 0.26 m/s air and 0.18 m/s water |

At 45° the prediction of 0.627 exceeds Ando's 0.491 by 27.7%,
well outside the repeatability suggested by the video data. The largest
relative error in the second series is +32.1% at 15°. In the third series
the worst result underpredicts pressure gradient by 7.1% where the
dilute-bubble assumption is questionable. These discrepancies limit the
use of both models for design. The test checks numerical reproducibility
and leaves the physical errors visible.

## Field and laboratory tests to pursue

| Test | Data and comparison | Critical qualification |
|---|---|---|
| Layer allocation at a producer | Compare completion fractions at three flowing rates with the spinner survey for Well X, using one rate for calibration and the other two for prediction. [Multi-rate two-layer study, Tables 3 and 4](https://vibgyorpublishers.org/content/ijesg/ijesg-8-062.php). | Check zone labels and whether rates refer to downhole or surface conditions. Spinner-derived splits share errors with the well total. |
| Water injection into multiple layers | Compare grouped injection fractions during matrix injection in well B-3. Later surveys include fracturing and shut-in crossflow. [North Sea injection logs, Tables 4 and 5](https://www.sciencedirect.com/science/article/pii/S2405656116300013). | The first survey's printed total disagrees with its layer sum. Resolve the source discrepancy before scoring absolute rates. Separate fracture injection and exclude shut-in crossflow from models that close reversed connections. |
| Flowing bottomhole pressure | Drive a vertical traverse with the reported tubing geometry, oil, gas and water rates and wellhead pressure, then predict the measured pressure above the perforations. [Vertical oil wells, Table 1](https://www.sciencedirect.com/science/article/pii/S2096249521000296). | The table is a sample. Obtain matched PVT and temperature data and quantify the isothermal approximation. Keep whole wells out of calibration. |
| Three-phase holdup and pressure loss | Use the NAP-EM-USP workbook's 153 viscous oil, water and air runs to compare all three holdups and loss across the actual tap spacing. [Experiment and data dictionary](https://www.2phaseflow.org/pds%3Anapem%3Aexp%3A3phdatabank2018?do=export_pdf). | Confirm air volume reference pressure. Retain the supplied uncertainty columns and stratify by viscosity and continuous phase. Reserve a complete acquisition campaign for testing. |
| Field history | Align daily well volumes with completions and operating changes. Use early dates for calibration, freeze the model, then predict withheld rates or pressures over a later period. [Equinor Volve access](https://www.equinor.com/energy/volve-data-sharing) and [data inventory](https://www.equinor.com/content/dam/statoil/documents/what-we-do/Equinor-HRS-Terms-and-conditions-for-licence-to-data-Volve.pdf#page=7). | Distinguish measured and allocated quantities from model outputs. Check onstream hours, datum, reference conditions, instrument gaps, lift equipment and licence terms. Score only quantities that were free to respond. |

For nonzero flow, report each interval's signed error in completion fraction, $q_i/\sum_j q_j$, in percentage points. Always check the unnormalized sum too. For each independent instrument report the sample count, signed bias, mean absolute error, worst error and measurement uncertainty. Predeclare acceptable errors from instrument uncertainty and the decision being supported. Keep failed solves and unsupported regimes visible.

## Independent reservoir verification

The [SPE1 CPU check](spe1-native.md) passed its 87 regression limits. The [SPE9 comparison](spe9-native.md) uses Flow 2024.10 restart data for 93 matched intervals. The maximum injection difference on either Darcy backend is 0.00879 STB/day for the well and 0.00386 STB/day for any connection. The solvers match 81 signed returns. Individual layer allocations still differ, especially on day 400.

The [SPE1 Case 2 deck](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/spe1/SPE1CASE2.DATA) tests gas injection, oil production and BHP limits. Compare both well pressures, gas injection, gas and oil production and cumulative transfers at common report dates. The [OPM Flow tutorial](https://opm-project.org/?page=5&page_id=197) identifies the well summary variables.

The [SPE9 deck](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/spe9/SPE9.DATA) includes a water injector completed across layers 11–15 and producers with multiple connections. Compare per-well responses and separately audit that connection rates sum to well rates. To test individual connection allocations against another simulator, request connection-level output from that simulator. Matching only field and well totals cannot detect compensating layer errors.

Keep the published controls unchanged when comparing with stored simulator histories. Replacing those controls with surface pressure feedback creates a new benchmark requiring an equivalent coupled reference. Simulator comparisons test numerical agreement. The physical observations above address the adequacy of the chosen equations.
