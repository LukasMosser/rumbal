# Volve from the grid to a history match

For the current solver results, see the [20-step oil entry study](oil-entry.md).
This page records the earlier 18-endpoint run before the I-F-4 crossflow
and saturation table corrections.

The [full-grid comparison](flow_compare.md) covers 131 days of a
3,197-day reconstruction. It includes initialization, the onset of
production and the start of water injection. The independent reference
ends at the last intact restart. The [upscaled model](upscale.md) and
[joint fit](joint.md) use the full calendar with 339 intervals.

## Which solver?

The original study used a local build at 5aaff84. For new runs, use
the merged [Metal](https://github.com/LukasMosser/darcy/pull/7),
[METRIC deck](https://github.com/LukasMosser/darcy/pull/8) and
[crossflow](https://github.com/LukasMosser/darcy/pull/9) contributions.
The following checkout contains all three. New runs with these changes
will differ from historical figures on this page. Only the fine-grid
analysis uses the separate history executable. The native adapter and
the reduced comparisons retain Rumbal's pinned Darcy revision.

Build the merged solver in a separate checkout. Run the following
from the Rumbal root. Skip the worktree command when the directory already
contains the study checkout. Use a separate build directory for a new
binary when resuming an existing [journal](replay.md).

~~~sh
git -C ../darcy worktree add --detach "$PWD/target/volve/darcy-src" 27dae146dd4d715a450fa9a6be78b65b9a152e2e
(cd target/volve/darcy-src && cargo +1.92.0 build --release --locked \
  --features metal --bin darcy-init --bin darcy-history)
~~~

Follow the [input reconstruction](full_deck.md). With the cache populated,
the following steps use local data only. Run in a fresh results directory
to preserve earlier runs. Rebuilding the historical experiment requires
the deck digests below.

| Input | SHA-256 |
|---|---|
| Flow VOLVE.DATA | `87969e82dd315d769b1ac70cd0b83abc83c7f06de1bd42c0fa7be3282dcc94a7` |
| Darcy VOLVE.DATA | `baf8a5ba2afb416ee044e4613dd1d1a2f70078e94057d13279d5d9da0b3fa3bc` |
| Explicit pressure sensitivity | `644f98e3d96d105818b5601153e1fae4a8e631d60fd6ff53d22506a961b02e91` |

## Reference run

We used the local ARM64 Debian package of OPM Flow 2024.10. The
[container recipe](Dockerfile.flow) records the installation method.
A fresh image build needs network access to package repositories.
Package versions can change. Check the Flow version in the log before
using a reference. Keep individual Flow results in separate directories.

~~~sh
docker build -t darcy-volve-opm:local - < bench/volve/Dockerfile.flow
mkdir -p target/volve/flow
docker run --rm --network none \
  --mount type=bind,src="$PWD/target/volve/deck/VOLVE.DATA",dst=/input/VOLVE.DATA,readonly \
  --mount type=bind,src="$PWD/target/volve/flow",dst=/results \
  -w /results darcy-volve-opm:local /input/VOLVE.DATA --output-dir=/results \
  --threads-per-process=3 --enable-write-all-solutions=true \
  --output-extra-convergence-info=steps --enable-terminal-output=true
~~~

The local reference container was stopped during severe memory pressure
with roughly 8 GB in swap and 4 GB of disk free. The summary reached day
141. Its restart lacks a complete solution at that date. We used only
the 18 positive elapsed times through day 131. Each restart in this
window takes roughly 5 MB. A full run needs space for all accepted steps,
including cutbacks, as well as both solvers' temporary files and swap.
Reserve storage before starting a new run. The checker rejects the
incomplete reference when asked for report 15.

## Local replay and evidence

Use the [checkpoint driver](replay.md) to process a long timeline with
bounded snapshot storage. The study used a first batch ending at report 6
and a continuation ending at report 14. Both use the default Newton CNV
limit of 10⁻⁴, balance limit of 10⁻⁷ and relative linear tolerance of
10⁻², with `DARCY_AMG_THREADS=3`. Neither run enables endpoint continuation.
To reproduce these two specific batches with the complete raw snapshots
in a fresh directory, run the following after preparing the reference.

~~~sh
DARCY=target/volve/darcy-src/target/release
mkdir -p target/volve/runs
"$DARCY/darcy-init" target/volve/fullgrid/VOLVE.DATA --cells target/volve/deck/initial.csv
python3 -m bench.volve.flow_compare --days 131 --initial target/volve/deck/initial.csv \
  --output output/volve-full
(
  cd target/volve/runs || exit
  set -e
  export DARCY_AMG_THREADS=3
  binary=../darcy-src/target/release/darcy-history
  deck=../fullgrid/VOLVE.DATA
  cp ../../../output/volve-full/endpoints.txt days131.txt
  head -9 days131.txt > endpoints.txt
  for mode in cpu metal
  do
    set --
    if [ "$mode" = metal ]; then set -- --metal; fi
    "$binary" "$deck" "$@" --intervals 6 --endpoints endpoints.txt \
      --checkpoint "$mode.chk" --checkpoint-every 1 --completion-history \
      --endpoint-snapshots "$mode-states" --verbose > "$mode.json" 2> "$mode.log"
    "$binary" "$deck" "$@" --intervals 14 --endpoints days131.txt \
      --restart "$mode.chk" --checkpoint "$mode-131.chk" --checkpoint-every 1 \
      --completion-history --endpoint-snapshots "$mode-131-states" \
      --verbose > "$mode-131.json" 2> "$mode-131.log"
  done
)
~~~

Check the [comparison commands and units](flow_compare.md). Run the
[explicit threshold replay](full_deck.md) separately using the first four
times, `--intervals 1` and `--endpoint-snapshots explicit-states`.
Compare its results using the same script without `--extend`, writing
`output/volve-full/explicit`. Generate the [upscaling](upscale.md) and
[fit](joint.md) outputs, then run `python3 -m bench.volve.analysis` to
create `output/volve-full/index.html`. All its figures and interactive
data are embedded in the page.

The simulation timers for the two segments sum to 563.86 s for CPU and
589.50 s for Metal on an Apple M1 Pro. This was one run per backend with
overlapping jobs, different nonlinear work and no controlled warm-up.
Metal used 1,189 Newton updates and CPU used 1,017. These wall times
do not establish a speedup. The 18,481 Metal dispatches required zero
CPU precision retries. A separate `--all --checkpoint-at 1` smoke test
read all 339 reports and advanced through the first one. The reference
comparison and validation stop at the stated horizon.

The historical executable SHA-256 was
`e33969e2d88b7da2ab10e69775015e6bc96382f8c967c0180a398cbf514c3177`.
The study source subsequently received build, device and finite-residual
guards and additional tests. The recorded run used the earlier binary.
Use a new journal for a rebuild. The [input attribution](full_deck.md#attribution)
applies to the model and derived outputs.
