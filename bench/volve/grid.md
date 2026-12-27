# Reconstructing the Volve corner-point grid

How closely can we recover the geometry from the public files? The 2016
print report echoes the property inputs and edits. It omits the original
pillar and corner coordinates. We take those from the November 2013 grid
export and compare the resulting geometry to the 2016 simulator's printed
volumes and well depths.

## Native reconstruction and independent check

For the history comparison, use the [native Volve build](full_deck.md)
of Darcy and run the grid conversion with `--native-pinch`. This path
carries edited reservoir pore volumes into PORV, retains the original
ACTNUM and delegates MINPV, NOGAP and the adjacent TRANZ cap to Darcy.
It excludes 19,977 previously active cells with positive pore volume below
the 50 m³ cutoff. The low-level initializer's removal count also includes
zero-volume cells. Its cap is already present in the exported graph.

The [direct comparison with Flow](flow_compare.md) gives 153 vertical
layer skips and 29,301 off-layer lateral links. All 508,146 pairs and
transmissibilities agree at Flow export precision. ECLIPSE's printed
count of 72 generated connections cannot establish pairwise equivalence
with the historical run. The following procedure preserves the earlier
approximation as a sensitivity case.

## Reproduce the earlier static check

Use a local Darcy checkout with the METRIC corner-point `darcy-init` binary.
From the Rumbal root, run

```sh
(cd ../darcy && cargo build --locked --release --bin darcy-init)
python3 -m bench.volve.grid --download
VOLVE_PRT_ZIP=target/volve/2016.zip VOLVE_GRDECL=target/volve/reg/grid.grdecl \
  DARCY_INIT=../darcy/target/release/darcy-init \
  python3 -m unittest discover -s tests -p 'test_volve_grid.py' -v
```

Omit `--download` for offline use. Supply `--binary`, `--archive`, `--grdecl`
or `--output` for other paths. Both source hashes are checked. Only the
pinned files and their specific echo format are supported. The script runs
Darcy twice with `--grid-only`. It does not equilibrate fluids, move a
timestep or compare a full-field simulation history.

## From corners to cells

The 108 × 100 × 63 grid has 680,400 logical addresses. We retain the original
COORD, MAPAXES and FAULTS, apply the echoed ADDZCORN offsets to each specified
corner through all layers and use the later ACTNUM. We replay COPY, EQUALS,
MULTIPLY and MAXVALUE in order for the rock properties, retain the extra
northwest faults, MULTFLT and MULTZ, and convert the final MULTX/Y assignments
into individual positive-face multipliers. Overlapping assignments use their
last value. The FIPNUM and EQLNUM arrays agree after 13 corrections each.

The first Darcy pass computes the bulk volume and unedited pore volume for
203,522 positive cells. For each cell we multiply the pore volume by 0.91
in FLUXNUM 6 and 10 and by all applicable PORV box factors. We apply the
50 m³ minimum **after** these edits. This removes 19,977 cells. The second
pass uses the resulting active mask to rebuild the transmissibility graph.
The exported graph caps ordinary K-face TRANZ at 2,000 m³ cP/(bar day),
leaving pinch bridges separate. This cap affects 71,323 links.

| Quantity | Local reconstruction | 2016 ECLIPSE print |
|---|---:|---:|
| Active cells | 183,545 | 183,545 |
| Field reference pore volume (m³) | 115,853,949.478 | 115,853,949 |
| Worst absolute error across 11 regional volumes (m³) | 0.437 | Printed to 1 m³ |
| Worst depth error across 719 distinct completion cells (m) | 0.050 | Printed to 0.1 m |

All 2,214 [connection records](completions.md) are checked against active
cell centers. The comparison allows half a printed unit. The volume is
at reference conditions, before pressure-dependent rock expansion.

**Connectivity remains approximate.** Darcy returns 508,139 positive links.
Its 29,301 lateral links between different layers equal the report's count
of non-neighbour connections. The print file provides no edge-by-edge
comparison. The deck specifies PINCH 0.3 NOGAP. We use Darcy's supported
GAP method with a 0.3 m thickness and gap limit and TOPBOT TOP. Darcy
counts 146 vertical bridges, while the report lists 72 generated pinch-out
connections. These classifications may differ. This check establishes neither
link equivalence nor dynamic communication between compartments.

## Files in target/volve/grid

- `static.DATA`, `darcy-cells.csv` and `darcy-connections.csv` contain the
  second-pass input and native outputs. The active mask already includes
  the edited pore-volume cutoff. The native `pv` field still omits the
  external PORV multipliers.
- `cells.csv` adds FIPNUM and `edited_pv` in reservoir m³. `columns.csv`
  gives one-based I,J, local X,Y in metres, first active layer center depth,
  shallowest and deepest center, active count and modal FIPNUM. Depth is
  positive down. No map transform is applied.
- `connections.csv` contains the capped graph. Cell identifiers are zero-based
  with I fastest. Axis 0, 1 and 2 indicate I, J and K. `region_pairs.csv`
  sums the link counts and transmissibilities in m³ cP/(bar day) between
  17 unordered region pairs. A sum omits mobilities, threshold pressures
  and intraregion gradients. It cannot directly predict a tank transfer rate.
- `summary.json` separates adjusted results from the raw `darcy_grid_only`
  report. A zero native removal count reflects the second pass.

## Sources and use

Credit to Equinor, ExxonMobil Exploration & Production Norway AS, Bayerngas
Norge AS and the Norwegian Petroleum Directorate for the
[Volve data](https://www.equinor.com/energy/volve-data-sharing). The
[study](README.md) identifies the 2016 report and its licence.
The supplementary [grid export](https://github.com/dabiged/Volve2OPM/blob/8c724cfca4ec44c0a95ed880d7473eefae0a531a/Includes/GRID_postF1B_Nov2013_locupd_12112013.grdecl)
comes from Dinneen's Volve2OPM repository under
[CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/).
The reconstruction changes the inputs as described above. Keep the grid
and resulting data in the local cache. This repository distributes the
conversion code separately.
