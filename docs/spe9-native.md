# SPE9 on Darcy CPU, CUDA and OPM Flow

At day 10, **INJE1 delivered 620.979704 STB/day in Flow and 620.979191 on both Darcy backends**. The original Darcy estimate was 667.795 STB/day. Two effects dominated the discrepancy. The simulators took different steps to day 10, and Darcy initialized water-zone pressures too low. Smaller errors came from the pressure used for segment density and the initial injector column.

Run `python3 bench/spe9/report.py` and open `target/spe9.html` to inspect the recorded trajectories offline. The [intervals](../bench/spe9/results/steps.csv), [wells](../bench/spe9/results/wells.csv), [completions](../bench/spe9/results/completions.csv) and [component ledgers](../bench/spe9/results/balances.csv) include every accepted interval. The [summary](../bench/spe9/results/summary.json) gives the initial state differences, maxima, locations and regression limits.

## A common time grid

The [public SPE9 deck](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/spe9/SPE9.DATA) has 9,000 active cells, 25 three-layer producers and one water injector completed across layers 11–15. Producer oil targets fall from 1,500 to 100 STB/day after day 300 and return to 1,500 after day 360. The floor is 1,000 psia. INJE1 targets 5,000 STB/day with a ceiling of 4,000 psia. It reaches that ceiling on every step. All wells use the deck controls without surface feedback.

A report date alone does not define an implicit timestep. For the [adaptive run](../bench/spe9/results/flow-baseline.json), we retained every `PARAMS` time in Flow's unified summary. Flow 2024.10 defaults to `--enable-tuning=false`. Its accepted durations were 1, 3 and 6 days to day 10, 36 ten-day steps to day 370, two five-day steps to day 380 and 52 ten-day steps to day 900. The earlier Darcy run used the four-day initial `TUNING` value.

We split `TSTEP` at the accepted times, preserving control events, and [replayed Flow](../bench/spe9/results/flow-matched.json) with adaptive stepping disabled and double precision restart output at every endpoint. [Replay checks](../bench/spe9/flow.py) found identical values in all 278 summary columns over all 93 steps. At the 91 shared restart dates including day zero, pressure, water and gas saturations and solution gas ratio matched at the adaptive run's stored single precision. Well and connection arrays matched exactly in double precision. The original simulation supplies the clock and the replay supplies the full observations.

Each Darcy solver accepted exactly one step per [duration](../bench/spe9/dt.txt) without retry, interpolation or subdivision. The [driver](../native/examples/spe9_steps.rs) enforces a cell tolerance of $10^{-9}$, material tolerance of $10^{-11}$ and relative linear tolerance of $10^{-4}$. It rejects intervals crossing a control boundary. The two backends ran from the same CUDA-enabled executable on an NVIDIA H100 80 GB HBM3. A separate local CPU replay reproduced the remote CPU trajectory byte for byte. The [hardware manifest](../bench/spe9/results/hardware.json) identifies the deck, includes, sources, clock and outputs by SHA-256.

## Why the rate changed

With depth $z$ increasing downward, integrate $dp_\alpha/dz=\rho_\alpha/144$ in FIELD units from the pressure datum and from the specified water contact. In the transition zone invert the capillary pressure curve $P_{cow}(S_w)=p_o-p_w$. At the upper saturation limit, continuing the oil gradient while clipping saturation gives the wrong mobile-water pressure. The consistent primary pressure is

$$
p_o(z)=p_w(z)+P_{cow}(S_{w,\max}).
$$

Darcy now applies that relation in its Cartesian oil-water EQUIL path and evaluates dissolved gas at the corrected pressure. Explicit pressure input bypasses equilibration. SPE9's endpoint is $S_{w,\max}=0.88149$ with $P_{cow}=-2.75$ psi. The correction affected 2,550 cells. Initial pressures at blocks 6600, 7200, 7800, 8400 and 9000 rose by 15.835, 16.629, 17.445, 18.945 and 22.153 psi. The maximum initial pressure difference from Flow across the grid fell below 0.000026 psi. See [Flow's equilibrium endpoint treatment](https://github.com/OPM/opm-simulators/blob/release%2F2024.10%2Ffinal/opm/simulators/flow/equil/InitStateEquil_impl.hpp#L796-L815).

Let $b$ be the common BHP, $h_0=0$ the datum correction and $h_j$ the correction to completion $j$. Integrating the weight of the column over a segment requires its two bounding pressures. Darcy now evaluates flowing density at the previous segment midpoint pressure, using the stream accumulated from below,

$$
\bar p_j=b+\tfrac12(h_{j-1}+h_j),\qquad
h_j^{new}=h_{j-1}^{new}+\rho_j(\bar p_j)\frac{z_j-z_{j-1}}{144}.
$$

Using $b+h_j/2$ works for the top segment only. Compare [Flow's connection calculation](https://github.com/OPM/opm-simulators/blob/release%2F2024.10%2Ffinal/opm/simulators/wells/StandardWellConnections.cpp#L496-L527). A stagnant segment uses local phase density. A new injector has known composition. Starting from local densities, Darcy predicts its BHP and allocation from initial mobilities and the active control, then refreshes the flowing column once before Newton. The prediction transfers no fluid. Subsequent accepted states supply lagged pressures and rates. CPU and CUDA use the same rule.

At fixed BHP the injected surface water rate is

$$
q_w=\sum_j \frac{I_j}{B_{w,j}}\left(\sum_\alpha\frac{k_{r\alpha,j}}{\mu_{\alpha,j}}\right)
\max(b+h_j-p_j,0).
$$

An underestimated cell pressure increases the pressure available for injection. The following runs isolate the changes in order. Rates are end-of-step STB/day.

| Run | Day 1 | Day 10 |
|---|---:|---:|
| Original CPU with 4 and 6 day steps | — | 667.795 |
| [Original CPU on the Flow clock](../bench/spe9/before.csv) | 1829.759762 | 645.935009 |
| Correct water-zone pressure | 1746.397725 | 620.955716 |
| Also correct segment midpoints | 1746.397725 | 621.010218 |
| Also predict the startup column, CPU | 1747.542454 | 620.979047 |
| Same corrections, CUDA | 1747.542454 | 620.979047 |
| Predict producer columns and enable signed returns, both backends | 1747.542454 | 620.979191 |
| Flow 2024.10 | 1747.542589 | 620.979704 |

The [short CPU example](../native/examples/spe9.rs) now defaults to the matched first 30 days. It still reads the less precise three-report CSV in the sibling Darcy project. Its `--coarse` and `--half-steps` options reproduce the earlier schedules with corrected physics. They give 641.619 and 590.632 STB/day at day 10. The standalone adaptive solver remains free to choose its own clock.

## Full 900-day results

The [comparison](../bench/spe9/compare.py) checks 846,000 paired block states including initialization, 2,418 well records, 7,440 completion records and 837 component balance rows. These maxima are absolute differences over the entire history. Saturations are fractions. Gas rates use Mscf/day and liquid rates use STB/day.

| Quantity | CPU vs Flow | CUDA vs Flow | CPU vs CUDA |
|---|---:|---:|---:|
| INJE1 rate | 0.00878928 | 0.00878951 | 4.23084e-07 |
| Any INJE1 completion | 0.00385741 | 0.00385751 | 1.84485e-07 |
| Cell pressure, psi | 12.0596 | 12.0596 | 2.3916e-06 |
| Water saturation | 0.000384788 | 0.000384788 | 2.43121e-10 |
| Gas saturation | 0.00271047 | 0.00271047 | 1.3445e-10 |
| Oil saturation | 0.00232568 | 0.00232568 | 2.1279e-10 |
| Well BHP, psi | 2.38654 | 2.38654 | 1.462e-06 |
| Any oil completion rate | 23.8534 | 23.8534 | 5.99767e-07 |
| Any water completion rate | 0.582853 | 0.582853 | 1.84485e-07 |
| Any gas completion rate | 26.3852 | 26.3852 | 3.01026e-06 |

**Signed producer returns.** Both solvers use the [mixed-well equations](../native/vendor/darcy/docs/crossflow.md) and the flowing startup predictor. Both match every active control mode and all 81 reversed connections by time, producer and block over days 310–360. On day 310 the maximum pressure gap fell from 35.18 to 0.133 psi. The maximum oil completion gap fell from 90.51 to 0.312 STB/day. Day-one maximum head error fell from 127.12 to 1.72 psi. The [one-way baseline](https://github.com/LukasMosser/rumbal/tree/v0.1.0/bench/spe9/results) is preserved in v0.1.0.

**Residual discrepancy.** The largest pressure gap now occurs on day 400 at block 3374. On that day PRODU17 meets nearly the same total oil rate in both simulators, yet its completion in block 975 differs by about 23.85 STB/day. Agreement on the net rate can hide materially different layer allocations. The [alternative Flow run](../bench/spe9/results/crossflow.json) disabled producer crossflow, changed the convergence path and violated PRODU14's pressure floor on day 890. It is diagnostic only. All primary results use original controls and default Flow tolerances.

## Conservation and acceptance

Rates are positive along each well's declared direction. Negative rates retain producer returns in all three runs. The reader maps `ICON` coordinates to one-based global blocks and takes signed component rates directly from `XCON`. The head is connection pressure minus BHP. We retain small negative Flow gas saturations and differences between summed connection rates and `XWEL` rates. The latter reach 11.09 STB/day oil, 0.3502 STB/day water and 15.66 Mscf/day gas. Rescaling allocations would hide these differences.

For each component, sum the field inventory $U$ from restart `FIPOIL`, `FIPWAT` or `FIPGAS` in Flow, or use Darcy's reservoir inventory. Take well production $q_p$, injection $q_i$ and cumulative amounts $P,A$ independently. The signed residuals are

$$
r_n=U_n-U_{n-1}+\Delta t_n(q_{p,n}-q_{i,n}),\qquad R_n=U_n-U_0+P_n-A_n.
$$

Divide both by $\max(U_0+A_n,P_n,1)$ in the component's FIELD units. The separate increment checks compare cumulative changes with rate times duration.

| Maximum absolute fraction | Flow | CPU | CUDA |
|---|---:|---:|---:|
| Interval | 4.23043e-07 | 5.79469e-12 | 5.58986e-12 |
| Cumulative | 1.8224e-06 | 1.16666e-11 | 1.00763e-11 |

The numerical regression requires injector and individual injector connection errors below 0.05 STB/day against Flow. CPU–CUDA limits are 0.0001 psi for pressures and heads, 0.0001 FIELD rate units for each component, $10^{-7}$ for saturation and solution ratio and $10^{-8}$ for relative volumes. Each Darcy balance must close within $10^{-8}$. Passing these limits leaves the producer and grid deviations above visible as diagnostics. This synthetic comparison cannot establish field accuracy.

## Reproduce the checks

Run from Rumbal. The recorded results and [offline tests](../tests/test_spe9.py) require Python 3.10 or newer.

```sh
python3 -m unittest discover -s tests -p 'test_spe9*.py' -v
python3 bench/spe9/report.py
```

For a new trajectory, use the included Darcy solver and a sibling Darcy checkout for synthetic inputs. Its `bench/fetch.py` supplies the pinned deck and includes. Build with `--features cuda` on a CUDA host and choose `--backend cuda` for the device solver. The command below runs the CPU solver.

```sh
mkdir -p target/spe9
cargo build --locked --release --manifest-path native/Cargo.toml --target-dir target --example spe9_steps
target/release/examples/spe9_steps --backend cpu --steps bench/spe9/dt.txt \
  ../darcy/.data/spe9/SPE9.DATA --producer-crossflow > target/spe9/live-cpu.jsonl
```

The output is JSON Lines, one initial state and one record per accepted interval. Each block tuple contains global ID, pressure, water saturation, gas saturation, solution gas ratio and vaporized oil ratio. Oil saturation is the remainder. Component vectors are oil, water and gas. Only use complete runs with a successful exit.

The following optional commands incur Modal charges. They regenerate the [Flow inputs and runs](../bench/spe9/modal_flow.py) and [paired CPU and GPU trajectories](../bench/spe9/modal_darcy.py). The comparison validates the source deck and output hashes before processing. Keep the baseline before running the matched replay.

```sh
uv run --no-project --with modal modal run bench/spe9/modal_flow.py
uv run --no-project --with modal modal run bench/spe9/modal_flow.py --label matched
uv run --no-project --with modal modal run bench/spe9/modal_darcy.py --producer-crossflow
cp -R target/spe9/baseline target/spe9/matched target/spe9-crossflow/
python3 bench/spe9/compare.py --inputs target/spe9-crossflow --output target/spe9-crossflow/results --cells target/spe9-crossflow/cells.csv.gz
python3 bench/spe9/report.py --results target/spe9-crossflow/results
```

The optional `--label closed` Flow run and `python3 bench/spe9/sensitivity.py --cpu target/spe9-crossflow/cpu.jsonl` regenerate the producer diagnostic. The `tight` label is an experimental setting that failed to complete this clock. Neither variant enters the primary comparison.

## Check a candidate CPU build against the archived GPU run

When the original v0.2.0 trajectories and hardware manifest are available,
place them in `target/spe9-crossflow` alongside the `baseline` and `matched`
Flow directories. The compact CSVs alone cannot reproduce the all-cell
audit. The following command verifies the original input and trajectory
digests. It runs the local CPU driver and compares its trajectory with the
recorded CUDA and Flow results at every accepted step. It records the new
binary and trajectory digests under `trajectory_sources` and writes separate
reports. No CUDA hardware or remote compute is used by this command.

```sh
cargo build --locked --release --manifest-path native/Cargo.toml --target-dir target --example spe9_steps
python3 bench/spe9/compare.py --inputs target/spe9-crossflow \
  --live-cpu target/release/examples/spe9_steps --output target/spe9-local
```

This checks whether a new CPU implementation remains consistent with the
recorded run. It cannot establish GPU parity for a newly built executable.

The [v1.0.0-rc.1 local CPU replay](../bench/spe9/results/rc1-cpu.json)
passed the same regression limits across all 93 intervals. Against the
recorded v0.2.0 H100 trajectory, the largest pressure difference was
$2.39\times10^{-6}$ psi and the largest saturation difference was
$2.44\times10^{-10}$ or less. The replay reproduced all 81 producer
returns. The day-400 difference from Flow remains 12.06 psi.
