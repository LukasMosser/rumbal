# Volve wells and completion cells

The 2016 model prints the grid indices, depths and status of individual
connections. We recover the echoed `WELSPECS` and `COMPDAT` addresses,
including layer ranges. We then check every resolved well and connection
against these declarations. Reading the resolved tables retains the
simulator's defaulted datum and its choice of active cells. This also avoids
counting a repeated completion as another perforation.

```python
from pathlib import Path
from bench.volve.completions import load

model = load(Path("target/volve/2016.zip"))  # pass download=True on first use
print(model["wells"]["P-F-12"])
print([c for c in model["connections"] if c["well"] == "P-F-12"
       and c["date"] == "2007-12-31" and c["status"] == "OPEN"])
```

The report gives 2,214 connection rows on 13 dates across 13 model wells.
They identify 796 distinct well-cell pairs, including shut connections,
in 719 cells. Each row includes its report date, well, connection number,
I, J, K, FIPNUM, status, center depth and diameter in metres, permeability
times thickness in mD m and the simulator connection factor in m³ cP/(bar day).
A table records the wells listed at that time. Absence from the next table
does not imply a shut-in. `path` contains the ordered, distinct I,J positions in
the last table for that well, including shut intervals. It is a projection of
completion cells. The model supplies no continuous survey in these tables.

## Mapping to the production workbook

We use each well's role and name. The link from P-F-11B to F-11 is an
assumption. F-5 has separate producer and injector entries. We leave
I-F4G, I-F-1B, P-F-15C, PIL-N and PIL-NW without a workbook match.

| Model | Workbook suffix after 15/9- | FIPNUM | K range | Distinct cells ever open |
|---|---|---|---|---:|
| P-F-12 | F-12 | 1 | 6–61 | 27 |
| P-F-14 | F-14 | 2 | 1–63 | 20 |
| I-F-4 | F-4 | 3 | 20–63 | 43 |
| I-F-5 | F-5 | 4 | 20–61 | 38 |
| P-F-5 | F-5 | 4 | 1–14 | 6 |
| P-F-11B | F-11 | 2, 4 | 2–15 | 12 |
| P-F-15D | F-15 D | 2, 4 | 1–11 | 13 |
| P-F-1C | F-1 C | 6 | 10–62 | 26 |

The K ranges can contain gaps. For a schedule, use dated open intervals.
Both F-11 and F-15 D cross regions 2 and 4. Grouping those regions conserves
each measured well total without assuming a split. Neither cell counts nor
connection factors alone determine individual phase rates.

The `map` array projects FIPNUM to `map[j-1][i-1]` using the most frequent
region among ACTNUM cells with positive edited porosity. Ties use the first
K. Zero denotes an empty column. This quick projection precedes the pore
volume cutoff. `barriers` contains the 53 MULTX/Y edit boxes and their layer
ranges. The [Darcy grid](grid.md) adds geometry, named faults, the pore
volume cutoff and checks on completion depths.

Data adapted from [Equinor's Volve release](https://www.equinor.com/energy/volve-data-sharing),
credited to Equinor, ExxonMobil Exploration & Production Norway AS,
Bayerngas Norge AS and the Norwegian Petroleum Directorate. See the
[study](README.md) for the print archive, licence and provenance.

```sh
VOLVE_PRT_ZIP=target/volve/2016.zip python3 -m unittest discover -s tests -p 'test_volve_completions.py' -v
```
