# Checking the Volve reduction with Darcy

We give Rumbal and the [pinned Darcy CPU solver](../../native/darcy-pin.json)
the same four pore volumes, initial conditions, rock and fluid properties,
connections and net withdrawals. Each code solves for its own pressure,
phase state and flows. Agreement tests the numerical solution of the reduced
problem. Both codes share the same geological and control assumptions. The
comparison with ECLIPSE and the downhole observations addresses different
questions about those assumptions.

## Reproduce one run

The [study](study.py) writes a directory for each of `matched`, `adjusted`
and `raw`. From the repository root we can replay a saved case independently
of Python's model construction, the data archives and Rumbal's output.

```sh
python3 native/verify_pin.py
rustc --edition=2021 -O bench/volve/darcy_driver.rs -o target/volve-darcy
target/volve-darcy target/volve/connected/matched/Volve.DATA > target/volve-darcy.out
```

The text output starts with step zero. Each `STEP` gives the index, elapsed
days, Newton count and coordinate restart flag. Each `CELL` gives pressure
(psia), water and gas saturations, solution ratio (Mscf/STB) and oil, water
and gas inventories (STB, STB, Mscf). At every subsequent date `FACE` gives
the three signed surface component rates per day in the same order. `END`
records the accepted count and the largest local and global convergence
measures.

**Use the supplied driver for Volve.DATA.** The standard Darcy deck reader
handles the FIELD arrays, fluid tables, initial state and schedule durations.
Two extra types of comment record carry the data required to describe this
problem. An ordinary simulator ignoring comments would run a different case.

* `-- VOLVE_FACE i j T` connects two one-based cell indices in tank order.
  In the study, cells 1 through 4 correspond to F12, F14, NW and Water.
  Positive flow goes from \(i\) to \(j\). For \(T\) in m³, the multiplier
  converting to reservoir bbl cP/(psi day) is
  \(6894.757293168 \times 1000 \times 86400 / 0.158987294928\).
* `-- VOLVE_NET` supplies one oil, water and gas triplet per cell for the
  corresponding `TSTEP`. These are **volumes over the interval**. Withdrawal
  is positive, injection negative. One STB is 0.158987294928 m³ and one
  Mscf is 28.316846592 m³ at the stipulated surface conditions.

The Cartesian dimensions reproduce the reference pore volumes at 20%
porosity. The driver replaces all Cartesian faces before advancing the model.
Only the five listed connections contribute flux. Permeabilities in the
carrier grid have no effect on this calculation. Depth is common, capillary
pressures are zero, and a single live-oil, dry-gas region and rock law apply.
The water-filled volume can receive oil and dissolved gas.

## Prescribed transfers

The public well interface determines phase flows from well conditions. Here
we already know the net volume \(D_{ic}\) of each component \(c\) removed
from cell \(i\) during a step. With \(U\) the stored surface volume and
\(q\) an outward surface rate, backward Euler gives

\[
U_{ic}^{n+1} - U_{ic}^{n} + D_{ic}
+ \Delta t\sum_j q_{ijc}^{n+1} = 0.
\]

The [driver](darcy_driver.rs) compiles the unchanged vendored model in the
same Rust module to access its storage array and face assembly. For this
step only we pass \((U^n-D)/PV_{\rm ref}\) as old storage per unit reference
pore volume. Since \(D\) is prescribed, the Jacobian is unchanged. Darcy
evaluates accumulation, phase switching and upwind fluxes. We query each face
again at the accepted state to reconstruct the local balance.

At \(S_w=1\) the solution ratio is undetermined. We use Darcy's gas saturation
coordinate with \(S_g=0\). If a Newton trial lands on this boundary in the
oil-only coordinate and the solve fails, the driver allows one retry from
that trial with the gas saturation coordinate. The timestep, old storage
and tolerances stay fixed. Failure after that retry aborts the run. The
minimum of eight Newton updates helps resolve the small hydrocarbon amounts
entering the water-filled cell. Each attempt allows 15 updates, 100 linear
iterations per update and a linear tolerance of \(10^{-11}\). Local and
global convergence thresholds are \(10^{-15}\).

## Reading the audit

[The comparison](darcy.py) checks the clock and ordering at every accepted
step. The initial state and 339 intervals give 1,360 rows in `darcy-cells.csv`
and 340 in `darcy-field.csv` per case. There are 1,695 rows in `darcy-faces.csv`.
The CSV files use SI units with rates in Sm³/day. A blank solution ratio
indicates zero oil saturation. The file `darcy-summary.json` records maxima,
signed discrepancies, their locations,
coordinate retries and the tested source revision. Differences are Rumbal
minus Darcy. Each solver's balance has its own sign.

| Quantity | Maximum allowed magnitude |
|---|---:|
| Pressure | 0.1 Pa |
| Oil, water and gas saturation | \(10^{-8}\) |
| Solution ratio | \(10^{-6}\) Sm³/Sm³ |
| Scaled inventory difference, step and cumulative residuals | \(10^{-8}\) |
| Scaled component rate and cumulative face transfer differences | \(10^{-6}\) |

For each cell we sum storage change, net external withdrawals and integrated
outward flows. Internal fluxes cancel in the field total. The scale for each
component is its initial inventory plus cumulative incoming volume, counting
net external additions by cell and inward face transfers for local balances.
The minimum scale is one STB or one Mscf. For each face we scale the rate
difference by the absolute Darcy rate and cumulative transfer difference by
cumulative absolute Darcy throughput. The corresponding floors are one unit
per interval and one unit. These floors keep the checks defined as flow
reverses and when the first trace of oil reaches a water-filled volume.
