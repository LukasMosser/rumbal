//! Metric corner-point reservoir initialization with optional cell and edge exports.
use darcy::corner::{Inventory, Reservoir, State};
use std::{
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
};

const USAGE: &str = "darcy-init DECK.DATA [--grid-only] [--cells FILE] [--connections FILE]";

fn write_cells(
    path: &Path,
    model: &Reservoir,
    state: Option<&[State]>,
) -> Result<(), Box<dyn std::error::Error>> {
    let regions = model.input.field("EQLNUM")?;
    let mut w = BufWriter::new(File::create(path)?);
    write!(w, "global,depth,bulk,pv,eqlnum,x,y")?;
    if state.is_some() {
        write!(w,",pressure,sw,sg,rs,rv,oil,vaporized_oil,water,free_gas,dissolved_gas,water_pressure,pcow_scale,pore_volume,pcow_max")?;
    }
    writeln!(w)?;
    for (i, c) in model.grid.cells.iter().enumerate() {
        write!(
            w,
            "{},{},{},{},{},{},{}",
            c.global, c.depth, c.bulk, c.pv, regions[c.global], c.center[0], c.center[1]
        )?;
        if let Some(a) = state {
            let s = &a[i];
            for value in [
                s.pressure,
                s.sw,
                s.sg,
                s.rs,
                s.rv,
                s.oil,
                s.vaporized_oil,
                s.water,
                s.free_gas,
                s.dissolved_gas,
                s.water_pressure,
                s.pcow_scale,
                s.pore_volume,
                s.pcow_max,
            ] {
                write!(w, ",{value}")?;
            }
        }
        writeln!(w)?;
    }
    w.flush()?;
    Ok(())
}

fn write_graph(path: &Path, model: &Reservoir) -> io::Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(w, "a,b,axis,trans")?;
    for e in &model.connections {
        writeln!(w, "{},{},{},{}", e.a, e.b, e.axis, e.trans)?;
    }
    w.flush()
}

fn summary(model: &Reservoir, state: Option<&[State]>) -> io::Result<()> {
    let mut w = io::stdout().lock();
    let grid = &model.grid;
    let [nx, ny, nz] = grid.dims;
    let mut count = [0usize; 4];
    let mut bridges = 0;
    for e in &model.connections {
        let direct = e.b == e.a + [1, nx, nx * ny][e.axis];
        if e.axis == 2 && !direct {
            bridges += 1;
        }
        count[if e.axis == 2 || direct { e.axis } else { 3 }] += 1;
    }
    let pv = grid.cells.iter().map(|c| c.pv).sum::<f64>();
    write!(
        w,
        r#"{{"dims":[{nx},{ny},{nz}],"active_cells":{},"reference_pore_volume_rm3":{pv},"minpv_removed_cells":{},"minpv_removed_rm3":{},"connections":{},"positive_transmissibility_counts":{{"TRANX":{},"TRANY":{},"TRANZ":{},"TRANNNC":{}}},"vertical_bridges":{bridges}"#,
        grid.cells.len(),
        grid.removed,
        grid.removed_pv,
        model.connections.len(),
        count[0],
        count[1],
        count[2],
        count[3]
    )?;
    if let Some(states) = state {
        let a = Inventory::sum(states);
        let pressure = a.pressure.map_or_else(|| "null".into(), |p| p.to_string());
        write!(
            w,
            r#","initial_field":{{"hydrocarbon_pore_volume_weighted_pressure_bara":{pressure},"pore_volume_rm3":{},"oil_sm3":{},"liquid_oil_sm3":{},"vaporized_oil_sm3":{},"water_sm3":{},"gas_sm3":{},"free_gas_sm3":{},"dissolved_gas_sm3":{}}}"#,
            a.pore_volume,
            a.liquid_oil + a.vaporized_oil,
            a.liquid_oil,
            a.vaporized_oil,
            a.water,
            a.free_gas + a.dissolved_gas,
            a.free_gas,
            a.dissolved_gas
        )?;
    }
    writeln!(w, "}}")
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let path = args.next().ok_or(USAGE)?;
    if matches!(path.as_str(), "--help" | "-h") {
        println!("{USAGE}");
        return Ok(());
    }
    let mut cells = None;
    let mut graph = None;
    let mut grid_only = false;
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--cells" => cells = Some(args.next().ok_or("missing --cells filename")?),
            "--connections" => graph = Some(args.next().ok_or("missing --connections filename")?),
            "--grid-only" => grid_only = true,
            _ => return Err(format!("unknown option {arg}").into()),
        }
    }
    if (cells.is_some() && cells == graph)
        || cells.as_ref() == Some(&path)
        || graph.as_ref() == Some(&path)
    {
        return Err("use distinct input and output paths".into());
    }
    let model = Reservoir::read(path)?;
    let states = if grid_only {
        None
    } else {
        Some(model.initialize()?)
    };
    if let Some(name) = cells {
        write_cells(Path::new(&name), &model, states.as_deref())?;
    }
    if let Some(name) = graph {
        write_graph(Path::new(&name), &model)?;
    }
    summary(&model, states.as_deref())?;
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("darcy-init: {e}");
        std::process::exit(1);
    }
}
