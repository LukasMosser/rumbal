# Historical Volve comparison at 18 Flow endpoints

This first run predates the I-F-4 crossflow and TOLCRIT fixes. See the
[corrected 20-step replay](oil-entry.md) for current results. The two
reference runs also have different time grids and convergence settings.

The reconstructed full grid contains 183,545 active cells. Over the first
131 days the largest field pressure differences from Flow were 0.112 bar
for Darcy CPU and 0.126 bar for Darcy Metal. A cell at I = 72, J = 25 and
K = 62 had a water saturation difference of about 40 percentage points.
The two observations are compatible. An average over the field can conceal
large differences close to a well.

## Scope

These are local runs of OPM Flow 2024.10 and the Volve build of Darcy.
[The reconstructed inputs](full_deck.md) and [grid](grid.md) describe the
source material, conversion assumptions, omitted keywords and licenses.
The runs stop well before the end of the 3,197-day schedule. The comparisons
are between simulators. Agreement would still leave validation against
measured data open.

The first set of runs ends on day 57. Checkpoints from each backend extend
the comparison to day 131, 10 May 2008. The Flow steps end on days 1, 4, 7.5,
11, 21, 31, 41, 51, 57, 61, 71, 81, 91, 101, 111, 121, 125 and 131. Darcy
reaches all 18 times on both backends. Each run supplies a further initial
state. The two runs include 3,487,355 cell comparisons each for every state
variable defined throughout the active domain.

| Through day 131 | CPU | Metal |
|---|---:|---:|
| Accepted Darcy steps | 40 | 39 |
| Rejected Darcy attempts | 40 | 49 |
| Additional accepted times without a Flow state | 22 | 21 |
| Paired completion records | 3,636 | 3,636 |
| Unmatched Flow records, all zero-rate at a shut well | 198 | 198 |
| Peak cell pressure difference, bar | +2.306 | +2.317 |
| Peak water saturation difference, percentage points | −39.914 | −40.723 |
| Peak gas saturation difference, percentage points | −0.917 | −1.142 |
| Peak field pressure difference, bar | +0.1116 | +0.1262 |
| Final cumulative oil difference, Sm³ | −68.147 | −54.409 |
| Final cumulative water injection difference, Sm³ | −0.000937 | −0.000937 |

Each peak retains the sign of Darcy minus Flow at the largest absolute
difference for the indicated quantity. Pressure reaches its largest
difference on day 131 at (61,53,45). The water saturation peaks occur on
day 111 for CPU and day 81 for Metal. At day 131 the largest gas saturation
difference is at (59,26,20) for both backends.

The local Metal path recorded 18,481 GPU matrix products and zero Metal
retries over the two segments. Matrix assembly and state updates ran on
the CPU. There is no CUDA run in this comparison. The first three Darcy
steps end at identical times. Over those three steps Metal and CPU differ
by at most 0.00655 bar and 0.00818 percentage points of water saturation.
CPU then takes two intermediate steps to reach day 11. Metal takes a single
step. Through day 131 the direct Metal minus CPU peaks are −0.474 bar
on day 61 and +4.431 percentage points on day 101. These differences
include the response to different time grids. A comparison of the arithmetic
alone would require forcing the same sequence of accepted steps.

## Pinch-out check

We read ACTNUM and one-based NNC endpoints from EGRID. The INIT arrays
TRANX and TRANY link adjacent cells. Positive TRANZ points to the next
active cell at larger K in the same column. We use TRANNNC for the separately
listed connections. We reject wraparound, missing endpoints, parallel edges
and invalid coefficients. Unordered global address pairs identify links.

The Flow print file reports two generated pinch-out connections. The exported
graph has **153** vertical connections crossing inactive layers in 138
columns. These two counts have different definitions. The exported graph
determines which cells actually communicate. There are also 29,301 lateral
links between layers. The NOGAP grid and Flow have identical endpoints for
all 508,146 positive connections and every transmissibility agrees after
rounding to the binary32 precision of the INIT arrays. The worst relative
difference before rounding is 5.953 × 10⁻⁸. Depth agrees at this precision.
One edited pore volume differs by one binary32 increment.

The first small pressure difference is already present at initialization.
It reaches 9.564 × 10⁻⁵ bar at (62,57,9). The initial Sw, Sg and Rs agree
at restart precision. Reconstructing So from single-precision inputs can
introduce a rounding difference.

## Local divergence and rate conventions

By day 1, the CPU water saturation difference reaches +3.474 percentage
points at (60,29,56). Well I-F-4 is open at a zero oil-rate target. It
already moves 30.99 Sm³/day of water between completions in Darcy. Flow
reports no positive water withdrawal there. A small surface rate cannot
exclude internal circulation.

For a given component and well, let q be the signed rate from a cell into
the well. Summing positive q gives total inflow. Summing the magnitudes of
negative q gives return to the formation. We report the smaller sum as
crossflow and the difference as net production. On day 4, oil movement
through I-F-4 is 1,667.512 Sm³/day in Darcy CPU and 1.735 Sm³/day in
the nominal Flow output. Both net rates are within 0.00002 Sm³/day of
zero. The individual rates can therefore differ greatly even when the
field component ledgers close.

The Darcy deck includes efficiency f in the effective injector connection
factors and rate controls. Flow reports nominal well and completion rates.
We retain the exported numbers and separately multiply Flow well and
completion rates by the WEFAC in effect *during* the interval. The field
rates already include this factor. The adjusted day-4 Flow exchange is
1.665 Sm³/day at f = 0.96. On day 125 I-F-4 has nominal injection of
7,020.3 Sm³/day. The corresponding effective rate is 6,739.488 Sm³/day.
The largest well injection difference falls from 280.812 to less than
0.000188 Sm³/day on the same basis. The remaining largest effective
completion differences through day 131 are as follows.

| Component | CPU − Flow, Sm³/day | Metal − Flow, Sm³/day | Day | Well |
|---|---:|---:|---:|---|
| Oil | +618.901 | +618.901 | 4 | I-F-4 |
| Water | +160.011 | +156.131 | 125 | I-F4G |
| Gas | +78,063.93 | +78,063.93 | 4 | I-F-4 |

A separate [threshold replay](full_deck.md#optional-threshold-replay)
prescribes Flow's day-zero THRESHPR matrix to Darcy CPU. Cell pressure
mean absolute error on day 1 falls from 0.017606 to 0.000463 bar. On day 4
it falls from 0.027335 to 0.003487 bar. These first two steps use the same
time grid. The largest effective oil completion error on day 4 only falls
from 618.901 to 613.984 Sm³/day. By day 11, maximum absolute water saturation
error remains 16.68 percentage points. The two runs subdivide the later
steps differently. The threshold choice explains part of the pressure
discrepancy. Wellbore crossflow and mobility differences remain unresolved.

## Comparison method

- Flow must write all accepted solutions. We read big-endian unformatted
  EGRID, INIT, SMSPEC, UNSMRY and UNRST files. A complete solution ends at
  ENDSOL. The reader stops at a requested endpoint, allowing a later record
  to be incomplete. A truncated record before the endpoint raises an error.
- We match double-precision DOUBHEAD elapsed days to Darcy reports and
  snapshots within 10⁻⁸ day. Summary TIME uses binary32 precision. Only a
  unique match after rounding is accepted. We retain unmatched times in
  `coverage.csv`. There is no interpolation. Extra Darcy substeps have no
  independent reference state. Checkpoint segments retain cumulative totals.
- `cells.csv` contains unweighted bias, mean absolute error, RMS, maximum
  absolute error, signed error, values and location of the largest difference
  per variable and time. We match global zero-based cell addresses and report
  one-based IJK. Oil pressure is in bar absolute. Saturations are fractions,
  with So = 1 − Sw − Sg. Dissolved gas ratio Rs is in Sm³/Sm³. The
  `rs_in_oil` subset requires So > 10⁻⁵ in both runs, as Rs becomes poorly
  constrained when little oil remains.
- `completions.csv` preserves the union of Darcy records and open ICON
  records. Within each well we use the IWEL count and NCWMAX stride and
  join by well and one-based IJK. Duplicate identities fail. The first
  three XCON values are signed oil, water and gas rates in Sm³/day, positive
  for production. XCON index 34 is pressure in bar absolute. Missing sides
  stay blank. All 198 unpaired Flow entries here belong to shut P-F-11B.
- `exchange.csv`, `field.csv` and `wells.csv` retain raw values. Supplying
  `--schedule` adds `effective-completions.csv`, `effective-wells.csv`,
  `effective-exchange.csv` and adjusted statistics. Use the effective series
  for rate comparisons. The SVG figures identify the raw series.
- `balance.csv` evaluates in-place inventory plus cumulative production
  minus cumulative injection separately for each component. Only water is
  injected in this deck. The day-zero summary contains placeholders. Each
  solver's ledger starts at the first paired positive inventory on day 1.
  Scaled errors divide by that initial ledger. Through day 131 peak signed
  changes for oil, water and gas in Sm³ are (+1.05, +5.95, +131.91) for
  CPU, (−1.20, +8.46, −186.02) for Metal and (+6.74, −15.90, −2,886) for
  Flow. Binary32 summary precision limits the comparison. At three billion
  Sm³ of gas a single binary32 increment is 256 Sm³.
- `summary.json` stores maxima and coverage. A successful invocation means
  the requested exports could be compared. It makes no accuracy assertion.

## Reproduce

After reconstructing the [decks](full_deck.md), use Flow's
`--enable-write-all-solutions=true` and Darcy's `--completion-history` and
`--endpoint-snapshots` alongside `--endpoints`. The local Volve build adds
these endpoint snapshots. The comparison needs NumPy. Run from the Rumbal
root, with the case basename for `--flow` and a fresh output directory.

~~~sh
python3 -m unittest discover -s tests -p 'test_volve_flow_compare.py' -v
runs=target/volve/runs
out=output/volve-full
for backend in cpu metal
do
    python3 -m bench.volve.flow_compare \
        --flow target/volve/flow/VOLVE --grid target/volve/fullgrid \
        --initial target/volve/deck/initial.csv --schedule target/volve/deck/schedule.inc \
        --history "$runs/$backend.json" --snapshots "$runs/$backend-states" \
        --extend 131 --label "Darcy $backend" --output "$out/through131/$backend"
done
python3 -m bench.volve.flow_compare --parity "$runs" --extend 131 \
    --output "$out/through131/parity"
~~~

The first segment is `cpu.json` or `metal.json` with a sibling
`<backend>-states/day-<time>.csv` for each saved time. The continuation uses
`<backend>-131.json` and `<backend>-131-states`. A checkpoint must retain
the original inventory, backend and global active count. The continuation
must start after the last emitted time and end on its named day. Drop
`--extend 131` for the opening 57 days. The independent explicit-threshold
diagnostic uses `explicit.json` and `explicit-states` through day 11. The
parity mode compares raw Metal and CPU fields directly on the Flow calendar.
The common starting file is excluded from this direct backend comparison.

The visual outputs are `grid.svg`, `comparison.svg` and `crossflow.svg`.
For PNG versions use `rsvg-convert comparison.svg -o comparison.png` and
likewise for the other figures. The grid and figures use material from
Equinor and the Volve partners and the [Volve2OPM grid](https://github.com/dabiged/Volve2OPM)
under [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/).
See the input documentation for provenance and redistribution conditions.
