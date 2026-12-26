# Native black-oil coupling

The [coupling module](../src/coupling.rs) exposes a persistent FIELD reservoir to external well, surface or control solvers. It supports the Cartesian CPU and three-phase CUDA engines. The standalone deck scheduler, specialized CUDA waterflood and METRIC history drivers retain their own interfaces.

## Evaluate, inspect, accept

```rust
use darcy::{coupling::{Control, Session}, deck::read_deck, Options};

fn forecast() -> Result<(), String> {
    let deck = read_deck("tests/small.DATA")?;
    let opts = Options { blocks: vec![1, 3], ..Options::default() };
    let mut sim = Session::new(&deck, &opts)?;
    let controls = |p| [
        ("P1", Control::Bhp(p)),
        ("I1", Control::Rate { rate: 800., bhp_limit: 4000. }),
    ];
    let first = sim.evaluate(0.5, &controls(2450.))?;
    let other = sim.evaluate(0.5, &controls(2500.))?;
    assert_eq!(sim.current().report.day, 0.);
    for w in &first.step().wells {
        println!("{} {:?} {:?}", w.name, w.rate, w.volume);
    }
    let end = sim.accept(first)?;
    assert_eq!(end.report.day, 0.5);
    assert!(sim.accept(other).is_err());
    Ok(())
}
```

The coupling driver supplies all time intervals and controls. The deck's initial well set supplies names, geometry, flow direction, target phase and connection factors. Later scheduled changes are not applied. Use a deck produced by `read_deck`. An evaluation is one backward Euler step. It rejects invalid controls, an interval above the configured maximum or a failed nonlinear solve. The caller may shorten an interval and retry. Preserve scheduled boundary changes when doing so.

The accepted state is immutable during evaluation. `current()` returns a time-zero report with inventory and selected blocks before the first accept. A `Trial` exposes a read-only step. Drop it to reject. A session can accept any successful candidate from its present state, including an earlier candidate after another evaluation. An identity token prevents acceptance across sessions or after an intervening commit. Keep few simultaneous candidates on large grids.

## Controls and data

- Controls must cover every well exactly once. `Bhp` imposes absolute pressure in psia at the deck datum. `Rate` sets a positive standard phase-target component rate subject to minimum producing BHP or maximum injection BHP. This control overrides any deck RESV setting. `Shut` imposes zero component transfer and reports the well model's shut-in estimate.
- Oil or gas producers deliver all mobile components. A water or gas injector adds only the specified component. The returned magnitudes are positive in each well's own direction, with `injector` identifying the direction. Components are oil, water, gas in that order. Rates are STB/day, STB/day, Mscf/day. Integrated amounts are STB, STB, Mscf. Times are days, pressures psia and depths feet increasing downwards.
- `Step.wells` follows the initial deck order. Each well's `completions` contains one-based global block, connection factor, hydrostatic pressure correction in psi, interval volume and end rate. The pressure at that perforation is `bhp + head`. The rates come from the converged well assembly. Each segment uses the total accepted flow from below and the mean of its two endpoint pressures, including the datum above the first connection. Stagnant segments use the local designated phase density. An injector starting without an accepted BHP uses initial mobilities and its control to predict BHP and refresh the flowing column once before Newton. This prediction adds no fluid to the balance. Reversed drawdown closes the affected connection.
- `Step.report` contains field end rates, cumulative produced and injected components, BHPs and requested `Options.blocks`. `Step.inventory` includes all active cells. `step_error` and `balance_error` are dimensional discrepancies for the last interval and the full history. The sign is inventory change plus production minus injection. `stats` describes one candidate, including its nonlinear and linear work. Its normalized `inventory_error` covers the full history. Apply application-specific balance checks before accepting.

## CUDA

Enable `cuda` and substitute `Session::new_cuda(&deck, &opts, darcy::blackoil::Preconditioner::Auto)?`. Construction uploads the mesh and PVT tables once. Each [device checkpoint](../cuda/coupling.cuh) stores 64 bytes per active cell and eight bytes per connection for the next trial. The solver recomputes work arrays and returns requested probes, global diagnostics and well and perforation results to the host. At convergence it prepares the next interval's storage, dissolved-gas cap and lagged heads, then snapshots these on the device. Rejected trials cannot change accepted hydrostatics. Keep the session on its creating thread. There is no automatic CPU fallback.

```sh
cargo test --locked --test coupling
cargo test --locked --release --features cuda --test coupling
```

The [two-layer tests](../tests/coupling.rs) use a four-well [synthetic deck](../tests/coupling.DATA). They check control switching, completion allocation and head, full-step inventory, stale and rejected candidates, pressure limits and CPU/CUDA agreement. The comparison to the ordinary scheduler uses matching timesteps. Neither agreement with another solver nor small material residuals establish field accuracy.

Select [producer crossflow](crossflow.md) explicitly for signed connection transfers and a flowing startup column. The one-way default above remains available.
