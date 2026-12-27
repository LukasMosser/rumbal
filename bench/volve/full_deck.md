# Reconstructing the Volve history

The public print archive contains the controls, fluid properties, grid edits
and results of an ECLIPSE run. Its keyword echo omits some of the original
input. We combine the echo with an earlier corner-point grid and reconstruct
two METRIC decks. Both describe 108 × 100 × 63 logical cells, 183,545 active
cells and 339 report intervals from 31 December 2007 to 1 October 2016.
The report calendar spans 3,197 days. Each solver may accept many steps
between consecutive reports.

## Build

Run these commands from the Rumbal root. _DARCY_ must point to the Volve
build of Darcy with native NOGAP, edited PORV, TRANZ, PVDG, horizontal
EQUIL, THPRES, COMPORD and METRIC TOLCRIT support. The standalone Rumbal binary does not
read this input.

~~~sh
DARCY=target/volve/darcy-src/target/release
python3 -m bench.volve.full_deck --download
python3 -m bench.volve.grid --native-pinch --binary "$DARCY/darcy-init" \
    --output target/volve/fullgrid
python3 -m bench.volve.schedule
python3 -m bench.volve.dynamic
VOLVE_PRT_ZIP=target/volve/2016.zip VOLVE_GRDECL=target/volve/reg/grid.grdecl \
    python3 -m unittest discover -s tests -p 'test_volve_full_deck.py' -v
~~~

Omit the download flag when the two pinned files are cached. The converter
verifies both SHA-256 digests. The Flow deck, calendar, source hashes and
flattened schedule are in _target/volve/deck_. The Darcy deck and translated
schedule are in _target/volve/fullgrid_. Both decks use the name VOLVE.DATA.
If DARCY.SCH is absent, the Darcy conversion emits an initialization-only
deck and prints that status. Keep generated files in the local cache.

For a local check, initialize the Darcy model and ask Flow to parse and
initialize its model. The Flow command assumes the 2024.10 executable is
on PATH. Use a separate output directory for each run.

~~~sh
"$DARCY/darcy-init" target/volve/fullgrid/VOLVE.DATA
flow target/volve/deck/VOLVE.DATA --output-dir=target/volve/check-flow \
    --enable-dry-run=true
~~~

## Inputs and reductions

We recover the [printed 2016 inputs](https://github.com/f0nzie/volve_eclipse_reservoir/blob/0d34eaf1be7003a6c251dea938de3e3738501d71/inst/rawdata/VOLVE_2016.zip)
from the two echo levels, omit diagnostics and comments and stop at the first
END. We supply the missing RUNSPEC settings and SCALECRS YES using the
[Volve2OPM example](https://github.com/dabiged/Volve2OPM/blob/8c724cfca4ec44c0a95ed880d7473eefae0a531a/VOLVE_2020.DATA)
as a guide. We use the [November 2013 geometry](grid.md) with the echoed
2016 corner shifts, ACTNUM, fault edits, pore volumes, minimum pore volume
and 0.3 m NOGAP pinch setting. The Flow deck retains the original property
edits. The Darcy input resolves them into arrays and face multipliers before
the dynamic calculation.

The model has 12 sets of fluid and equilibrium data. Eleven regions contain
active cells. A redundant thirteenth ROCK and RSVD record is omitted.
The reconstructed inputs retain live oil, dry gas, compressible water,
rock compressibility, depth-dependent solution gas and regional contact
depths. PVTNUM, EQLNUM and FIPNUM coincide in active cells after corrections.
Layers 36 through 45 use saturation table 2. Other layers use table 1.

We retain the original rate history and replace output requests with a
smaller set of field, well and restart vectors. We omit passive tracers,
lift optimization, priority and RFT/PLT requests. The TUNING payload is
absent from the echo, so solver timestep choices are independent. In the
print archive, lines 2355593–2355599 identify five orphan producer rows
after 1 January 2015 as spurious. We omit those rows and keep both adjacent
report dates. The previous valid controls persist until the next change.

## Equilibrium and flow functions

For a phase of density ρ in kg/m³, pressure in bar and depth in metres,
the hydrostatic gradient is 9.80665 × 10⁻⁵ ρ bar/m. We integrate the datum
phase to the water–oil contact and continue with the other phase. Several
regions have a pressure datum below this contact. The contact pressure
difference is zero. The oil–gas contact is above the active reservoir.

[Flow 2024.10](https://github.com/OPM/opm-simulators/blob/release%2F2024.10%2Ffinal/opm/simulators/flow/equil/InitStateEquil_impl.hpp#L1848-L1882)
rejects positive item 9 of EQUIL. We replace +20 with −20 in both inputs,
giving 40 horizontal midpoint samples between the mean face depths.
Darcy uses 2,000 integration steps on each side of the datum. It averages
pressure and saturation over these samples and evaluates Rs at cell centre,
limited by the local saturated value. The original ECLIPSE subdivision
geometry differs. Agreement with its inventories is consequently approximate.

For Darcy we merge SOF3 with SWFN and SGFN. First apply Flow 2024.10's
default TOLCRIT of 1e−6 to the relative permeability columns at the
original knots. Treat values at or below that limit as zero. Keep the
saturation and capillary pressure columns intact. For this source the last
immobile oil saturations in SOF3 are 0.201975 against water and 0.176
against gas. The corresponding unscaled water and gas coordinates are
0.798025 and 0.824. These control both endpoint mapping and the vertical
scaling below. The previous converter used 0.824 and 0.85.

The merged Darcy input declares `TOLCRIT 0 /`. At Sw = 0.791, for example,
the merged curve contains an interpolated oil permeability near 4.66e−7.
Applying the cutoff again would move the endpoint to this synthetic knot.
Regenerate earlier converted decks from the original tables. Setting the
keyword on a previously merged deck cannot recover the source knots.
The converter expects the original Volve deck with default TOLCRIT.

On the unscaled curves the
connate water saturation is zero. Each paired curve uses the union of the
original water or gas knots and the reflected oil knots 1 − So. Linear
interpolation therefore preserves the breakpoints. The capillary pressure
tables are zero. We retain the local SWL, SWCR = SWL, SGU = 1 − SWL,
SOWCR and its four overrides, SGCR = 0.07 and SOGCR = 0.10.

The final grid-wide KRWR and KRGR edits set relative permeability at
residual oil to 0.6 and 0.7. We apply the
[two-segment vertical scaling](https://github.com/OPM/opm-common/blob/master/opm/material/fluidmatrixinteractions/EclEpsTwoPhaseLaw.hpp#L585-L616)
to the displacement curves. Let k be an unscaled value, kᵣ its value at
residual oil, kₘ its maximum and e the edited value. Up to kᵣ the scaled
value is e k / kᵣ. Above it the value is e + (k − kᵣ)(kₘ − e)/(kₘ − kᵣ).
Darcy then applies its three-point saturation mapping in each cell.

## Well history

The Darcy converter applies changes at the start of each interval. It
resolves COMPORD patterns to the names of wells already declared, uses the
[dated ECLIPSE connection snapshots](completions.md) and retains the explicit
well reference depths. The 2,214 printed connection records already include
WPIMULT. For example, P-F-1C's first printed factor rises from 10.950 to
109.503 after its factor of ten. Rounding limits agreement with recomputed
well indices. A shut connection printed twice with a zero factor is omitted
until a positive value is available. Its closed state carries no flux.

WHISTCTL RESV overrides subsequent producer controls. Oil, water and gas
rates determine the reservoir voidage target. The historical BHP is an
observation. Injectors use water surface rates. To represent a well
efficiency f we multiply both the injector connection factors and its
requested rate by f, including changes that occur while the previous rate
persists. This preserves the flowing pressure relation in a rate-controlled
single-phase injection calculation. For example, I-F-4's first rate of
2,322.3 Sm³/d becomes 2,229.408 Sm³/d at f = 0.96. No active THP constraint
selects the vertical flow tables. The last FIELD injection ceiling is
17,000 Sm³/d.

## Optional threshold replay

The independent input leaves the 13 unordered THPRES pairs at their
defaults. A phase must be mobile upstream for its initial potential drop
to contribute to a default threshold. At SWCR even a small difference
in the averaged water saturation can change this selection. To separate
the threshold choice from subsequent transport, run a second experiment
using the threshold matrix saved by Flow at day zero.

~~~sh
python3 -m bench.volve.threshold_replay --restart target/volve/flow/VOLVE.UNRST
"$DARCY/darcy-history" target/volve/fullgrid/VOLVE-THPRES.DATA \
    --intervals 1 --verbose --completion-history
~~~

This creates VOLVE-THPRES.DATA beside the independent deck. It checks the
METRIC grid dimensions, active count, initial time and symmetry of the
12 × 12 THRESHPR matrix, then fills only the listed region pairs. It uses
a copy-on-write clone where available. Report this as a replay with prescribed
barriers. It cannot verify the default threshold calculation independently.
For an accepted-step comparison, supply the Flow endpoints and check that
Darcy actually reached each endpoint. Equal DATES alone establish only a
common report calendar.

## Attribution

Adapted from [Equinor's Volve release](https://www.equinor.com/energy/volve-data-sharing).
Credit to Equinor, ExxonMobil Exploration & Production Norway AS, Bayerngas
Norge AS and the Norwegian Petroleum Directorate. See the
[Equinor Open Data Licence](https://cdn.equinor.com/files/h61q9gi9/global/de6532f6134b9a953f6c41bac47a0c055a3712d3.pdf)
and [study provenance](README.md). The supplementary grid from
[Dinneen's Volve2OPM repository](https://github.com/dabiged/Volve2OPM/blob/8c724cfca4ec44c0a95ed880d7473eefae0a531a/Includes/GRID_postF1B_Nov2013_locupd_12112013.grdecl)
is adapted under [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/).
The conversion scripts are distributed separately from the reservoir data.
