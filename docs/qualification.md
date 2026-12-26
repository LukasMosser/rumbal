# Independent release review

The [offline audit](../bench/qualification/audit.py) produces a JSON evidence
manifest for the standalone CLI, its Python wrapper and the cases in
`examples/*.json`. A successful replay establishes agreement on these synthetic
inputs and the numerical checks listed below. Both interfaces execute the
same solver. The audit cannot approve its own implementation or establish
field performance.

## Reproduce a candidate

Use Python 3.10 or newer. In a source checkout, build the locked executable
and require the full release suite.

```sh
cargo build --locked --release
python3 bench/qualification/audit.py --require-all --output target/qualification.json
```

For an archive, first verify its checksum and provenance following
[the release guide](releases.md). From the reviewed source checkout, point
`--root` at the extracted folder containing `build.json`, `bin`, `python`
and `examples`. Only run a trusted package because the audit executes its
binary and imports its Python wrapper.

```sh
python3 bench/qualification/audit.py --root /path/to/extracted-folder \
    --require-all --output archive-qualification.json
```

If the archive includes this script at the same relative path, it can also
run directly there. Omit `--output` for stdout. An explicit `--binary`
selects a particular build. Otherwise the extracted binary takes precedence,
followed by `RUMBAL_BIN` and the checkout's release build. On Windows the
default executable includes `.exe`. The command uses no cloud service or
live reference simulator.

A zero exit status requires `verification = passed`. A failed result, missing
required file, unknown example, inconsistent package version, duplicate JSON
key, non-finite number, interface discrepancy or threshold violation fails
the invocation. Retain failed manifests. Without `--require-all` the script
also supports earlier source trees that contain only the twelve core cases.
It still checks every discovered example and lists omitted extensions in
`absent_extensions`. Require the full suite when reviewing a release candidate.

### Reading the evidence

- `sha256` covers the executable, audit script, Python entry point and either
  package metadata or the source manifest and lockfile. Archive evidence
  records the declared source commit, target and tag. Independently verify
  that provenance against the reviewed tag and build run.
- `input_sha256` hashes the exact case bytes. `report_sha256` hashes the
  complete parsed CLI report, including its engine version, re-encoded by
  Python with sorted keys, compact separators, ASCII escaping, finite numbers
  and no trailing newline. Both interfaces must agree on this representation
  for validation and execution.
- The manifest contains no timestamp. Repeating the same build and inputs
  should reproduce its hashes. A compiler, target, line ending or version
  change can alter hashes. Investigate differences at the first diverging
  state and compare physical quantities against declared tolerances.
- Each numerical check records `count`, `max_abs`, `limit`, `worst_at` and
  `passed`. A structural failure can end that case before metrics exist.
  Inspect `error` and `failed_checks`. A component discrepancy can cancel
  between tanks, so review both local and global metrics.
- `independent_qualification` remains `pending` and `field_validation` remains
  `not_established` on every output. Neither a version number nor a successful
  CI run changes those fields. Record any independent decision separately.

## Numerical criteria for the shipped cases

The thresholds apply to the supplied examples. They have no standing as
operating limits. The manifest gives all individual tolerances and the
maximum absolute discrepancy for each check.

| Cases | Reconstructed quantity and selected acceptance criteria |
| --- | --- |
| `gas` and `gas_history` | Depletion from pressure divided by Z within 1e-12 relative. The ideal synthetic fit recovers 100 million standard m³ within 1e-5 standard m³ and a 20 MPa intercept with slope −0.2 Pa per standard m³. |
| `oil_balance` | Phase volumes close pore volume and withdrawal matches support within 1e-9 m³. |
| `black_oil` and `connected_black_oil` | At every scheduled time, initial inventory plus injection and net inflow minus production matches final inventory within 1e-6 standard m³ per component. Check each compartment, the field, aquifer inventory, saturation sum within 1e-10 and volume residual within 1e-7 m³. |
| `lift`, `well` and `network` | Reconstruct hydrostatic head, nodal pressure and productivity. Check the network clock, storage, source and export within 1e-6 m³, and rate residual within 1e-11 m³/s. |
| `multiphase_lift` and `thermal_lift` | Reconstruct pressure loss from gravity, friction and acceleration within 1e-5 Pa. Require the complete station count. Check the thermal case's mass rate times heat capacity times temperature drop against wall heat loss within 1e-6 W. |
| `completion_rates` | At fixed fluid state and drawdown, halving all connection factors must halve every component rate within 1e-12 standard m³/s. |
| `gathering` and `surface` | Sum well inputs and external lift gas, then compare to all separator products within 1e-11 standard m³/s. Check all link pressure residuals within 1e-5 Pa, mass within 1e-10 kg/s, branch capacity, valve complementarity and total shaft power. |
| `production` | Recheck reservoir and gathering balances every step. Include the BHP restriction and require agreement within 1e-4 Pa. Compare cumulative produced components to exports within 1e-6 standard m³. |
| `history_match` | Rerun the fitted model. Recompute fit and holdout squared standardized residuals separately. The ideal synthetic case has data rank two, an expected holdout chi-square of four and a 6 MPa forecast within 1 Pa. |
| `optimize` | Check enumeration and feasible statuses, recalculate scenario probabilities, liquid capacity classification, rate integrals, net and discounted cash flows, objective and winning index. Cash and score errors must stay within 1e-6 in the fixture's currency. |

## Protocol for an independent reviewer

1. **Define the decision before seeing results.** Identify the reviewer,
   candidate commit, scope, fluid and geometry ranges, excluded physics and
   acceptable uncertainty. Freeze reference datasets, tolerances, holdout
   split and case hashes before examining comparison outputs. Keep confidential
   observations in the authorized review environment.
2. **Verify provenance.** Record archive checksum, build identity, compiler,
   operating system, Python version, commands and any local changes. Rebuild
   from the reviewed revision with its lockfile. Retain separate source and
   extracted-archive manifests for each supported platform.
3. **Challenge the equations.** Independently derive at least one reference
   per in-scope physical model. Include sign, unit and datum conversions, PVT
   and phase limits, controls, conservation and resolution studies. Inject
   a known perturbation and confirm the corresponding test fails. See the
   [verification guide](verification.md) for reference families.
4. **Establish external agreement.** For in-scope reservoir coupling, repeat
   matched accepted steps with independently identified Darcy CPU, CUDA or
   OPM Flow builds where applicable. Compare pressures, saturations,
   completions, well rates and component ledgers at each step. Identify the
   first divergence before aggregating errors. Label archived comparisons
   separately from fresh runs. This audit performs neither of those reruns.
5. **Assess model adequacy.** Compare withheld well or time histories against
   measurement uncertainty and the predeclared decision budget. Report bias
   by regime, coverage, outliers and calibration leakage. Synthetic calibration
   holdouts and consensus between codes cannot supply blind field evidence.
6. **Record the disposition.** Preserve immutable references to the manifests,
   raw comparison outputs and deviations. Record the reviewer, date, scope,
   pass or reject decision and outstanding limitations. Treat missing evidence
   as unresolved. Repeat affected checks after any code, fixture, tolerance
   or packaging change. Keep sign-off independent of the artifact generator.

## Native CPU archive audit

Each candidate archive contains a second manifest, `native-verification.json`.
The [native audit](../bench/qualification/native.py) checks the two-layer
vertical waterflood at six accepted 12-hour intervals. It checks the build
and Darcy revision, validates the CPU identity, compares CLI and Python
results, reconstructs block inventories and individual completion rates, and
audits the signed cumulative component ledgers and injector controls.
The history includes rate, fixed-pressure and pressure-limited injection.
From the extracted archive run

```sh
python3 bench/qualification/native.py --root . --output native-replay.json
```

Compare `native-replay.json` with `native-verification.json`. The release
builder requires exact replay on the packaging host before publishing.
On a different host investigate any discrepancy, starting with the binary,
input and report hashes. This audit covers one synthetic CPU case. The
[H100 comparisons](native.md) belong to v0.2.0.

## Open items for independent review

| Area | Current evidence | Evidence still needed |
|---|---|---|
| Reservoir and wells | [Matched SPE9](spe9-native.md) with 81 returning connections | Explain the day-400 pressure and layer allocation differences, repeat against the exact candidate build and independently check pressures and rates against blind measurements |
| Hydraulics | [Published air and water screens](validation-data.md), up to 32.1% drift overprediction | Define operating regimes and error budgets, check measured pressure and temperature profiles outside the calibration set |
| Artificial lift and facilities | [Manufactured network solutions](surface.md) | Independent pump and compressor maps, choke tests and network operating points including constraint switches |
| Calibration | [Known gas volume and oil pore volume](history.md) | Blinded holdouts, residual correlation checks and predictive coverage |
| Optimization | [Finite enumeration and CPU replay](integration.md) | Review economic inputs and constraints, verify the selected controls on the intended reservoir and surface system |

Record a disposition for each intended application. Include the candidate
commit and archive digest, reviewer and independence statement, intended
operating envelope, evidence identifiers, predeclared tolerances, measured
bias and uncertainty, failed cases, exclusions, approval or rejection, and
date. Retain confidential field inputs in the approved data system.
The release workflow blocks a stable major version until a reviewed change
addresses the qualification gate. No passing CI run confers that approval.
