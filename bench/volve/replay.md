# Continue a local Volve comparison

`python3 -m bench.volve.replay` consumes existing OPM Flow output and runs one
local `darcy-history` backend at a time. It needs Python 3.10+, NumPy and POSIX
file locking. The Metal backend needs a compatible Apple GPU and a Metal build.
There is no download, Docker invocation or remote execution.

The default inputs under `target/volve` are the prepared `fullgrid/VOLVE.DATA`
Darcy deck, its report calendar `deck/deck.json`, the local
`darcy-src/target/release/darcy-history` executable and Flow's `flow/VOLVE`
files (`.EGRID`, `.SMSPEC`, `.UNSMRY` and `.UNRST`). The Flow run must store
cell and connection restarts at **every accepted step**, including the
initial cell state. Check the static grid and initial state separately with
[flow_compare.py](flow_compare.py).

## Run or resume

`--through` is the absolute report number in the deck. Report 6 is day 57.
Report 14 is day 131. The full calendar has 339 reports. Before committing
compute time, use `--plan` to check the selected reference prefix and storage.

```sh
python3 -m bench.volve.replay --backend cpu --through 14 --plan
python3 -m bench.volve.replay --backend cpu --through 14
python3 -m bench.volve.replay --backend metal --through 14
```

The same command resumes after the latest committed report. Increase
`--through` only after the corresponding Flow records are complete. A truncated
record beyond the chosen endpoint is harmless. Missing, duplicate, incomplete
or ambiguous data within the prefix stop the comparison. The driver reads the
selected restart prefix twice, first to check all endpoints and then to
compare one state at a time. It retains scalar summary values and fingerprints
across dates.

The optional `--seed` mode imports existing results **without starting Darcy**.
For example, an initial CPU run consists of `cpu.chk`, `cpu.json` and all
`cpu-states/day-*.csv`. A continuation from that checkpoint through day 131
uses `cpu-131.chk`, `cpu-131.json` and `cpu-131-states/day-*.csv`. Each JSON
must contain all accepted steps for that batch, including completion history.
The equivalent Metal files use `metal` in place of `cpu`.

```sh
python3 -m bench.volve.replay --backend cpu --seed target/volve/runs --through 6
python3 -m bench.volve.replay --backend cpu --seed target/volve/runs --through 14
```

Once imported, omit `--seed` to solve additional intervals. Import copies
the checkpoint and leaves the original files intact. Use only runs produced
by the selected executable and deck, with matching solver settings. The JSON
identifies Metal products and accepted reports but cannot prove the generating
binary, thread count or restart lineage. The operator supplies that provenance.

## What is compared

Each fresh batch uses `--intervals N`, the complete list of positive
double-precision Flow restart days through report N as `--endpoints`,
`--endpoint-snapshots`, `--completion-history` and `--checkpoint`. From the
second batch onward `--restart` points to the previous native checkpoint.
`--threads` sets `DARCY_AMG_THREADS` (default 3). No numerical tolerances
are overridden.

All comparisons use [flow_compare.py](flow_compare.py). Flow summary times
are rounded to the stored single precision for matching. Darcy must land on
each prescribed double-precision endpoint. Darcy may accept extra substeps
after a cutback. These remain in `coverage.csv` with `paired=False`. No
reference is interpolated at those times.

Each committed `target/volve/replay/BACKEND/report-NNNN/` contains the
following files for that batch. Read the folders in numeric order.

* `batch.json` records the report range, endpoint days, input fingerprints,
  solver diagnostics, checksums and common balance origin.
* `cells.csv` reports cell counts, signed bias, MAE, RMS, maximum error and
  worst cell location for pressure in bar, phase saturations and solution
  gas ratio. `rs_in_oil` excludes cells with negligible oil.
* `field.csv`, `wells.csv` and `completions.csv` retain paired values and
  signed Darcy minus Flow differences. Rates use standard m³/day, pressures
  use bar absolute. Positive completion rates mean production. Unpaired
  completions and missing vectors remain explicit. An interval with no
  connections has no completion table.
* `balance.csv` measures changes in oil, water and gas inventory plus cumulative
  production minus cumulative injection in standard m³. Only water is injected
  in this case. The common origin is the first positive matched day because
  Flow's time-zero summary contains placeholder inventories. Each solver is
  scaled by its own starting inventory ledger. Restarting never resets that
  origin.
* `coverage.csv` lists all accepted Darcy times, deck report flags and pairing.
  Day zero remains part of the separate initialization comparison.

## Storage and integrity

A single deck interval is the smallest restartable unit. Darcy holds only its
endpoint snapshots for that interval, capped by `--max-endpoints` (default 16).
Before launching an interval, the driver requires 1 GiB of free space in
reserve plus 128 MiB, 256 bytes per active cell and 320 bytes per active cell
per snapshot. This is an estimate. New output from concurrent jobs can still
exhaust a volume. Plan storage for the accumulating metric CSVs and the
external reference separately.

The driver checks the DRCMET03 report number, day and cumulative volumes,
then atomically publishes the batch directory with its checkpoint and metrics.
Only after publication does it remove the previous **managed copy** of the
checkpoint. Raw cell CSVs and solver JSON for a fresh solve live in a temporary
directory. A failed solve or comparison retains the last committed result.
On resume the driver rechecks SHA-256 fingerprints of the solver, calendar,
deck, active addresses, selected Flow values, CSVs and latest checkpoint.
Darcy itself checks the native checksum and schedule compatibility on restart.
Use a separate `--work` directory for a changed experiment.

## Verification

For the 14-report study, both backends were imported in two batches ending
on days 57 and 131. At the 18 positive Flow times, concatenating each pair of
batches reproduced the [continuous comparison](flow_compare.py) exactly
after reading elapsed days as numbers. Per backend the comparison covered
108 cell statistics, 216 field vectors, 1,170 well vectors, 3,834 completion
rows and 54 balance rows. The coverage tables also contain 22 additional
accepted CPU times and 21 additional Metal times. This checks the batching
and ledger arithmetic. Verification of the solver-launch path uses synthetic
fixtures. The day 141 reference was incomplete when checked.

```sh
python3 -m unittest discover -s tests -p 'test_volve_replay.py' -v
```
