# Rumbal releases

## v1.0.0-rc.3

- Publish [The Little Book of Multiphase Flow](book/README.md) as a phone-sized PDF, an offline interactive edition and a complete LaTeX project. Each platform archive and the examples ZIP also include all three files.
- Build both editions from one manuscript. Recompute the four figures and six schedule comparisons with the release binary, recompile the extracted LaTeX project, and check both interactive experiments in desktop and phone layouts.
- Require the book checks in CI and include all nine release downloads in `SHA256SUMS`. Solver equations, numerical tolerances and the Darcy source pin are unchanged. GPU and OPM Flow results are archived. Independent review and field qualification remain open.

## v1.0.0-rc.2

- Ship the [17 worked examples](examples/usage/README.md), interactive HTML guide, executable notebook, Rust and Python examples and supporting cases in every platform archive. The guide, notebook and a source examples ZIP are also individual release assets covered by `SHA256SUMS`.
- After extraction, compare the files with the tested sources, replay all 17 cases against the notebook, run 20 separator sweep combinations and check 14 supported CPU optimization replays over 77 steps. Three multi-completion cases remain outside the optimizer's allocation model.
- This candidate changes distribution and verification only. The equations, numerical limits, Darcy pin and recorded CPU, CUDA and Flow evidence are unchanged. Independent review and field qualification remain open.

## v1.0.0-rc.1

- This candidate is for independent review. Publication of a stable v1.0 release remains blocked pending independent review and field qualification.
- Package both the standalone and native CPU executables, the Python interface, sixteen model examples and the six-interval native waterflood. Include the Darcy source revision and license. CUDA remains a separate source build.
- Generate verification manifests and repeat both audits after archive extraction. See [the review protocol](docs/qualification.md). Replay all 93 SPE9 intervals on the candidate CPU build against the recorded v0.2.0 H100 and Flow data. The H100 comparison does not qualify a new CUDA build.

## v0.6.0

- Enumerate [production schedules](examples/optimize.json) on an ensemble of tank and gathering models. Enforce operational limits on every accepted step and report numerical failures separately from infeasibility.
- Replay optimized separator and shut-in choices on 14 equivalent native Darcy CPU fixtures over 77 steps. Three multi-completion cases have no equivalent allocation in this search. Run [the audit](examples/native_optimizer.py) from the source checkout.
- The result covers the supplied finite choices and scenarios. Continuous controls, the surface graph and native Darcy optimization are outside [this solver](docs/integration.md).

## v0.5.0

- Fit bounded parameters against multiple observations with optional independent priors and held-out measurements. The [example](examples/history_match.json) estimates initial pressure and gas volume and propagates parameter uncertainty to a forecast.
- Reject repeated JSON members in both CLI inputs, including nested maps and escaped aliases.
- Report convergence, numerical rank and active bounds. [Linearized uncertainty](docs/history.md) assumes known errors. Unresolved or constrained estimates do not receive covariance estimates.

## v0.4.0

- Solve split and recombining flows with a common downstream pressure, active capacity constraints, artificial lift, chokes and compression. The [surface example](examples/surface.json) reports equipment power and component closure.
- Add a Rust pressure callback for coupling to a reservoir. The [model limits](docs/surface.md) include prescribed directions, single-phase choke and ESP restrictions and idealized compressor work.

## v0.3.0

- Add optional inclined bubbly and Taylor-bubble slip models, a sensible-heat balance, local profiles and an [executable traverse](examples/thermal_lift.json). Existing isothermal JSON cases remain valid. New Rust struct fields are documented in [the traverse chapter](docs/traverse.md).
- Compare with nine measured Taylor-bubble drift values and four air–water pressure gradients. Worst drift overprediction is 32.1%. Thermal behavior has analytical tests only. See [laboratory evidence](docs/validation-data.md) before choosing a closure.

## v0.2.0

- Bundle [Darcy 90038ff](https://github.com/LukasMosser/darcy/commit/90038fff4ef269a93cde05b50c878cf07d82b566) for repeatable builds and verify its source hashes. Required CI runs live CPU comparisons for single tanks, connected systems, production and the native adapter.
- Add opt-in signed producer connections and a flowing startup predictor to Darcy's CPU and CUDA sessions. The adapter retains one-way flow by default.
- Repeat the 17 integrated CPU/H100 comparisons and all 93 SPE9 intervals on both backends. The new implementation matches all 81 producer returns. The largest remaining grid pressure difference against archived Flow 2024.10 is 12.06 psi on day 400. See [SPE9](docs/spe9-native.md) for remaining allocation errors.

## v0.1.0

- Establish the experimental JSON CLI, Rust and Python APIs, tank and network models, native coupling, reference histories and cross-platform packaging.
