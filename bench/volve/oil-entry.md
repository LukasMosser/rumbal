# When does oil enter a water-filled cell?

The corrected I-F-4 injection replay leaves two distinct differences.
One is between Darcy CPU and Metal. The larger one is between both
Darcy solutions and OPM Flow. Reproduce the interactive comparison
from the Rumbal root with standard Python, without a field download.

```sh
python3 -m bench.volve.oil_entry --output target/volve/oil-entry.html
```

![Grid water saturation differences and oil arrival at the Flow hotspot](results/oil-entry/front.svg)

The left panel shows the largest CPU–Metal water saturation difference
at each step. The right panel follows oil saturation at (59, 27, 43).
The green curve there is a local component balance with the Flow
pressure field and upstream conditions held fixed.

## Which differences remain?

The original [18-endpoint study](flow_compare.md) allowed additional
accepted Darcy steps. In the later replay all three solvers accept the
same 20 intervals. Darcy now retains the zero-rate I-F-4 crossflow
constraint. The converter applies TOLCRIT at the original family-II
knots before merging saturation curves. Applying it again to the merged
table moves the immobile oil endpoint. The corrected deck sets TOLCRIT
to zero after the conversion. At I-F-4 the revised peak water saturation
difference from Flow is 0.00205 percentage points (pp). The largest
water allocation difference is 0.00228 Sm³/day per completion.

| Experiment | CPU–Metal water, pp | CPU–Metal pressure, bar | Water vs Flow, pp | I-F-4 water vs Flow, Sm³/day |
|---|---:|---:|---:|---:|
| Original corrected run | 0.261912 | 0.044651 | 0.899670 | 0.002277 |
| Tighter linear solve | 0.260476 | 0.007230 | 0.899695 | 0.002082 |
| Predictor at every endpoint | 0.041929 | 0.010708 | 0.929487 | 0.002123 |
| Predictor and tighter solve | 0.052126 | 0.001070 | 0.929451 | 0.002076 |
| Predictor only on continuation retries | 0.095241 | 0.043536 | 0.899670 | 0.002375 |

Each number is a peak absolute difference. Flow columns take the larger
value from CPU and Metal. At (53, 28, 38), CPU admits oil on day 51
while Metal takes a continuation retry and stays water-filled. Tightening
the linear tolerance reverses which backend admits oil. A trial initial
guess based on incoming oil composition reduces the peak backend gap by
64% when restricted to retries. The maximum moves to (52, 28, 43) on
day 57. Probing every endpoint gives earlier oil entry at a different
cell and widens the disagreement with Flow. The predictor remains an
[isolated Darcy experiment](https://github.com/LukasMosser/darcy/blob/27dae146dd4d715a450fa9a6be78b65b9a152e2e/results/volve/oil-entry.md).
Rumbal's native Darcy pin and the production solver defaults are unchanged.

## Local conservation at (59, 27, 43)

On day 21, Flow exports a gas saturation of −5.09 × 10⁻⁸ and a solution
gas ratio of 167.06 Sm³/Sm³. Darcy gives zero free gas and a ratio of
128.81. The inferred oil densities are 681 and 714 kg/m³. Although oil is
immobile in the receiving cell, its assigned density enters the arithmetic
mean used for the gravitational head. Small changes can reverse the
potential difference driving the incoming oil.

For a water-filled receiver starting on day 11, let q be each inward oil
rate, O and G the oil and dissolved gas inventories at surface conditions,
and V the pressure-corrected pore volume. Retain the incoming composition
of each donor. At every endpoint the [local replay](oil_front.py) iterates

$$
O=O_{old}+\Delta t\sum_j q_j(R_s),\qquad
G=G_{old}+\Delta t\sum_j R_{s,j}q_j(R_s),\qquad
R_s=G/O,\qquad S_w=1-O B_o/V.
$$

The oil-bearing branch with Flow pressures gives 98.9544% water on day 41.
The original CPU result is 99.0214% and Flow exports 99.9210%. The
reconstructed Flow oil inventory change minus net inflow is −0.06710 Sm³.
Rounding the pressure differences alone allows ±0.04266 Sm³ with
mobilities and densities fixed. Perturbing each pressure drop by the same
±2⁻¹⁵ bar gives 98.9503–98.9585% water on the oil-bearing branch.
These tests leave the pressure field fixed. They cannot close the coupled
water equation, rule out other export errors or prove a unique solution.

The original Flow reference remains the only completed 20-step reference.
Zero switching threshold stopped after day 31. Requiring 11 Newton iterations
gave 99.9113% water on day 41, then failed. Combining tighter CNV, SOR and
zero threshold failed during day 1. No failed trajectory enters the table.

## Reproduction and evidence

The [300 comparison rows](results/oil-entry/steps.csv) cover five configurations,
three comparisons and 20 elapsed days. CPU and Metal rows are relative to
Flow. Parity is direct between backends. Pressure uses bar, saturation
errors use pp and the solution ratio uses Sm³/Sm³. Rates are in Sm³/day.
Ledger columns give absolute scaled drift from day 1 and are blank for
direct parity. Each comparison spans 183,545 active cells and 4,040 common
completion records, including 860 at I-F-4 with efficiency 0.96. The
[local results](results/oil-entry/closure.csv) use saturation fractions,
component volumes in Sm³ and signed residuals. Each configuration ran once,
without warm-up, locally on an Apple M1 Pro. See Darcy's
[work counts](https://github.com/LukasMosser/darcy/blob/27dae146dd4d715a450fa9a6be78b65b9a152e2e/results/volve/work.csv).
The 131-day window leaves 3,066 days untested. These measurements do not
establish field accuracy, production qualification or CUDA hardware parity.

1. Follow the [merged solver build](local.md) and [input reconstruction](full_deck.md)
   using the Darcy revision linked above. The recorded baseline used Darcy
   2fd4414 and Rumbal e95e0b7. Keep decks, logs, restarts and full snapshots
   local. Use a fresh working directory for each run.
2. Prepare the fixed Flow deck. The script verifies both the original
   339-interval file and the truncated deck against their recorded SHA-256
   digests. It divides the intervals ending on days 11, 71 and 131 into
   four, three and two parts respectively. Keep the other controls intact.

```sh
v=target/volve
python3 -m bench.volve.matched_deck "$v/deck/VOLVE.DATA" "$v/replay20/VOLVE.DATA"
flow "$v/replay20/VOLVE.DATA" --output-dir="$v/matched20" \
  --enable-adaptive-time-stepping=false --tolerance-cnv=0.001 \
  --tolerance-cnv-relaxed=0.001 --relaxed-max-pv-fraction=0 \
  --tolerance-mb=1e-7 --tolerance-mb-relaxed=1e-7 --max-single-precision-days=0 \
  --newton-max-iterations=45 --linear-solver-reduction=0.001 --newton-max-relax=0.2 \
  --enable-write-all-solutions=true --output-extra-convergence-info=steps
```

3. Use the original ARM64 Flow 2024.10 package (2024.10+ds-6) for the
   closest reproduction. The archived UNRST digest was
   `b5ff510753935fbd5e70e463c97562b279c12acd35f4fded5e4ac266702904b2`.
   Darcy and Flow normalize their convergence checks differently.
   Use Python 3.12 and NumPy for these local comparisons. Put darcy-init
   and darcy-history on PATH. The baseline commands below use the
   corrected Darcy deck with SHA-256
   `ed047c3e762d67146b5bcda82e008bf819fd52ad95779778d50a08af8bd2aa19`.

```sh
export DARCY_AMG_THREADS=3
out="$v/comparisons/base"
mkdir -p "$out"
cp "$v/fullgrid/VOLVE.DATA" "$out/VOLVE.DATA"
darcy-init "$out/VOLVE.DATA" --cells "$out/initial.csv" > "$out/init.json"
for backend in cpu metal; do
  flag=
  if [ "$backend" = metal ]; then flag=--metal; fi
  darcy-history "$out/VOLVE.DATA" --intervals 14 --endpoint-continuation \
    --endpoints bench/volve/results/oil-entry/days.txt --completion-history \
    --endpoint-snapshots "$out/$backend-states" $flag > "$out/$backend.json" || exit 1
  python3 -m bench.volve.flow_compare --flow "$v/matched20/VOLVE" \
    --grid "$v/fullgrid" --initial "$out/initial.csv" --schedule "$v/deck/schedule.inc" \
    --history "$out/$backend.json" --snapshots "$out/$backend-states" \
    --label "Darcy $backend" --output "$out/$backend" || exit 1
done
python3 -m bench.volve.flow_compare --flow "$v/matched20/VOLVE" --parity "$out" --output "$out/parity"
python3 -m bench.volve.oil_front --grid "$v/fullgrid" --case "$out" \
  --flow "$v/matched20/VOLVE.UNRST" --output "$v/closure.csv"
```

4. Repeat in sibling folders linear, seeded, confirm and retry with the
   variants described in the Darcy study. All use CNV 1e−4 and material
   balance 1e−7. For the original exports, add
   `--verify-exports target/volve/comparisons` to the report command to
   check the summary against every saved value. It is an exact archival
   check. Numerical results from new solver runs can differ.

Derived from Equinor and the Volve partners, including ExxonMobil Exploration
& Production Norway AS, Bayerngas Norge AS and the Norwegian Petroleum
Directorate, using the Volve2OPM grid. See [source and license notes](full_deck.md)
for attribution and CC BY-NC-SA 4.0 terms.
