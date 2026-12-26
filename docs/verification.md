# How to evaluate a result

Three questions need separate evidence.

1. **Did the implementation solve its stated equations?** Check independent answers, residuals, signs and units.
2. **Did the numerical approximation resolve the quantity of interest?** Check error against exact solutions and refine the discretization.
3. **Are the equations adequate for the field decision?** Compare against independent observations at the target conditions, with measurement uncertainty.

The current suite addresses the first two questions for restricted physics. It contains no blind field validation. The thresholds below are project tests chosen for these examples. They are not operating limits.

## Reproduce the checks

Use the [commands in the README](../README.md#verify-and-extend). The [CI workflow](../.github/workflows/verify.yml) exercises independent builds on macOS and Linux. Fresh Darcy comparisons need a separate Darcy build. CI replays saved block observations without it. Record the case file, executable revision, lockfile, any local changes, compiler version and command with a comparison. The CLI's package version alone cannot identify local edits.

| Test family | Independent or limiting result | What can fail |
|---|---|---|
| [Gas](../src/gas.rs) | Constant-volume ideal gas decline, exact inversion of two linear Z segments and 301 round trips | Interpolation of the wrong variable, extrapolation, depletion beyond inventory |
| [Gas history](../src/gas.rs) | Known slope, intercept and orthogonal measurement perturbations, a fit without an initial sample | Ill-conditioned depletion spans and unphysical positive slopes |
| [Oil](../src/oil.rs) | Hand inventory totals 1980 m³. Classical support and withdrawal each equal 385.9 m³. An added 1000 standard m³ gas withdrawal leaves 12 m³ unfilled | Inconsistent signs, solution gas counted twice, incorrect gas-cap or influx units |
| [Black-oil tank](../tests/tank.rs) | Independent gas, water and BHP limits, the classical oil survey, wet-gas round trip and rollback | Incorrect phase split, control switching, pressure ambiguity and state corruption |
| [Darcy single cell](tank-verification.md) | 13 paired cases, 93 accepted steps with independent component diagnostics | Phase transitions, mismatched PVT and mobilities, unreported substeps, component drift |
| [Communicating tanks](../tests/connected.rs) | Analytical two-tank decline, manufactured aquifer transfers, single-tank reduction and static water column | Wrong gravity or flux direction, stale aquifer pressure, failed retry |
| [Darcy grids](connected-verification.md) | 11 cases, 268 cell and 185 face observations at 93 endpoints | Hidden cancellation between tanks, incorrect upstream composition, incorrect aquifer support |
| [Hydraulics](../tests/hydraulics.rs) | Static head 980665 Pa, laminar loss 12.8 Pa, independent Colebrook roots, analytic inflow intersection | Gravity direction, factor-of-four friction error, valve behavior, derivative near transition |
| [Network](../tests/network.rs) | Exact tank decay, finite aquifer step, a loop with known current split, node reordering, reversed pipe and shifted datum | Wrong flux assembly, singular topology, stale controls, incorrect pressure update |
| [Multiphase traverse](traverse.md) | Integrated two-phase vertical column, gas expansion, single-phase limits, drift and equilibrium switches | Wrong acceleration, phase mass, head or branch |
| [Gathering](gathering.md) | Laminar tree, nested mixers, local losses and wet-gas port totals | Missing components or duplicated pressure drops |
| [Integrated production](production-verification.md) | Two-well quadratic storage solution, temporal and spatial convergence, rollback, ten paired Darcy cases over 51 steps | Lagged pressure response, startup discontinuity, silent allocation or transfer errors |
| [Native coupling](native-verification.md) | Independent tank response and [Darcy CPU versus CUDA](native.md) over 95 steps, 188 well and 218 completion observations | Rejected state leaking into the next trial, incorrect perforation splits, pressure limits, injection or separator bookkeeping |
| [SPE1](spe1-native.md) and [SPE9](spe9-native.md) | 87 SPE1 checks and 93 matched SPE9 intervals on CPU and CUDA against OPM Flow | Different control branches, gas liberation or timestep-dependent water injection |
| [Measured vertical gradients](validation-data.md) | Four air–water operating points with two slip assumptions | Pressure loss underprediction despite converged momentum equations |
| [Coupled forecast](../tests/network.rs) | Separate tank ledgers, integrated source and export, shut-in and restart from accepted tank pressures | Hidden drift, double-counted production, pressure coupling errors |
| [Interfaces](../tests/test_interface.py) | Identical reports from files and Python over stdin, standalone well and network agree, failures yield no partial output | Silent changes of model, units, schema or failure behavior |
| [Darcy](../tests/test_darcy.py) | Independent elimination of reservoir pressure and solution in rate, exact limiting shut-in, pressure too high to flow | FIELD conversion errors, wrong BHP datum, counting endpoint rate as more than one substep |

The two oil routes share the same observations and thermodynamic assumptions. They check bookkeeping and cannot independently validate those properties. The network and well share the pipe kernel. Their agreement checks composition of models. The separate static, laminar and turbulent checks exercise the kernel itself.

### Numerical criteria

- Compare simple gas and oil identities at roughly $10^{-12}$ relative to a characteristic value. Use an absolute scale near zero. Check the sign and magnitude of a deliberate imbalance.
- At $Re=10^5$, use $f_D=0.017989773084274$ for a smooth pipe and $0.022174535944515$ for relative roughness 0.001. These come from iterating the Colebrook right-hand side in $1/\sqrt{f_D}$, independent of the implementation's Newton iteration. Require absolute error below $10^{-14}$. Compare the local pressure derivative with centered perturbations to relative error below $10^{-8}$ at selected rates.
- The seven-step network test checks each tank interval and the global ledger to $10^{-6}$ m³. It checks manifold closure to $10^{-11}$ m³/s. The solver's [local stopping rules](network.md#3-the-implicit-equations) are separate. Global cancellation alone can hide two opposite node errors.
- Test pressure accuracy even at very small rates. Consider an isolated tank at $10^6$ Pa with storage $10^{-12}$ m³/Pa. Withdrawal at $9\times10^{-14}$ m³/s over $10^7$ s reduces pressure to $10^5$ Pa. The initial rate residual is below a typical absolute tolerance. A solver checking only that residual would miss 900000 Pa of depletion. A tenfold increase must fail because the implied absolute pressure is negative.
- The [Darcy comparison](darcy.md#independent-check-of-the-discrete-equations) accepts a pressure residual up to 1 Pa and a rate error up to $1.2\times10^{-9}$ m³/s. Its independent reference uses the same rock and pipe laws with a different solution method.

## A time-refinement experiment with an analytic answer

Let two isolated tanks have equal depth, storage $C_1,C_2$ and one bidirectional connection of conductance $J$. Adding the balances conserves $C_1p_1+C_2p_2$. Subtracting the pressure equations gives

$$
\dot d=-\lambda d,\qquad d=p_1-p_2,\qquad
\lambda=J(1/C_1+1/C_2).
$$

An exact solution at time $T$ and the result of $n$ equal backward Euler steps are

$$
d(T)=d_0 e^{-\lambda T},\qquad d_n=d_0(1+\lambda T/n)^{-n}.
$$

The tests choose $C_1=0.001$, $C_2=0.002$, $J=10^{-8}$ in SI, $d_0=2$ MPa and $T=10^5$ s. Thus $\lambda T=1.5$. Check every step against the discrete solution to $10^{-6}$ Pa. Separately, at 20, 40, 80 and 160 steps the ratio of consecutive final errors relative to the continuous solution must lie between 1.95 and 2.05. A factor of two is expected from first-order integration. This detects a regression even if every run conserves total volume exactly.

## A field-shaped example without an analytic answer

Run the [pressure sweep](../examples/sweep.py) with the environment in the README. It replaces the example schedule with **seven days of constant separator pressure and no injection**. This isolates backpressure and temporal resolution. Locally computed exports in m³ were

| Separator pressure | Initially flowing wells | 24 h | 12 h | 6 h | 3 h |
|---:|---:|---:|---:|---:|---:|
| 2 MPa | 2 | 8538.348 | 8669.806 | 8737.640 | 8772.104 |
| 4 MPa | 2 | 5640.303 | 5729.070 | 5774.907 | 5798.203 |
| 6 MPa | 2 | 2582.415 | 2622.598 | 2643.363 | 2653.922 |
| 8 MPa | 1 | 304.049 | 313.113 | 317.850 | 320.273 |
| 9 MPa | 0 | 0 | 0 | 0 | 0 |

At 2 MPa the successive increments are 131.458, 67.834 and 34.464 m³. The daily forecast is about 2.7% below the three-hour forecast. The global volume discrepancy in each is below $10^{-6}$ m³. Rate and inventory conservation are necessary even on a coarse grid, while the integrated forecast still changes with step size. The finest run is a comparison point, not ground truth. Refine again until the decision is insensitive within a declared error budget. Repeat around control changes and shut-in times.

## Evidence needed before production use

| Stage | Proposed evidence and acceptance decision |
|---|---|
| Model scope | Specify fluids, pressure and temperature ranges, geometry, flow regimes and excluded physics. Reject an unsupported case or flag model inadequacy |
| Property data | Check standard conditions, dimensional conversions, monotonicity where required, interpolation derivatives, phase boundaries and lab repeatability |
| Independent numerical references | Publish reference inputs, raw outputs and versions. Compare every pressure, phase rate, cumulative transfer and switch time. Include both typical and worst errors |
| Robustness | Exercise randomized topologies and unit conversions, extremes of storage and transmissibility, failed-step rollback, reproducible restarts, unreachable controls and event subdivision |
| Empirical validation | Calibrate on one set of PVT, well tests and traverses. Withhold entire wells or time periods. Stratify errors by regime, pressure, inclination, water cut and gas fraction |
| Decision uncertainty | Propagate uncertain volume, productivity, PVT and aquifer data. Document identifiability, bias, prediction coverage and the cost of the modeled decision being wrong |
| Release review | Set tolerances before inspecting holdout results. Require an independent engineering review, versioned numerical evidence and explicit review of changes to baselines |

After the single-cell checks, evaluate a two-compartment model with a known transmissibility. Only then compare a reduced tank to a heterogeneous grid. The last comparison contains model-reduction error as well as numerical error. Benchmarking a tank against a gridded SPE case without matching storage, datum, inflow and controls would confound these effects.
