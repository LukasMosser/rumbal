//! Static metric model. No network, CUDA or external simulation files needed.
use darcy::corner::{Grid, Input, Inventory, Reservoir};
use std::process::Command;

const DECK: &str = "tests/corner.DATA";

fn close(value: f64, expected: f64) {
    assert!((value - expected).abs() < 1e-9, "{value} vs {expected}");
}

#[test]
fn tilted_faulted_grid_and_three_phase_inventory() {
    let model = Reservoir::read(DECK).unwrap();
    assert_eq!(model.grid.dims, [2, 1, 3]);
    assert_eq!(model.grid.local, [0, 1, 2, 3, 4, 5]);
    assert_eq!(
        model.input.field("PERMZ").unwrap(),
        [100., 100., 10., 10., 10., 10.]
    );
    assert_eq!(model.grid.cells[0].center, [14.5, 5., 95.]);
    assert_eq!(model.grid.cells[1].depth, 98.);
    for c in &model.grid.cells {
        close(c.bulk, 1000.);
        close(c.pv, 160.);
    }
    // The high-I face of block 2 overlaps 3 m of block 1 and 7 m
    // of block 3. The half-cell distances and permeabilities are equal.
    let faces: Vec<_> = model
        .connections
        .iter()
        .filter(|e| e.a == 2 && e.axis == 0)
        .collect();
    assert_eq!(faces.len(), 2);
    let trans = |b| faces.iter().find(|e| e.b == b).unwrap().trans;
    close(trans(1) / trans(3), 3. / 7.);
    let state = model.initialize().unwrap();
    close(state[0].sg, 0.8);
    close(state[2].rs, 10.);
    close(state[5].sw, 1.);
    let total = Inventory::sum(&state);
    close(total.pore_volume, 960.);
    close(total.liquid_oil, 256.);
    close(total.dissolved_gas, 2560.);
    close(total.free_gas, 25600.);
    close(total.vaporized_oil, 25.6);
    close(total.water, 448.);
    assert!(Inventory::sum(&state[4..]).pressure.is_none());
}

#[test]
fn volume_of_a_tapered_cell_and_minpv_filter() {
    let mut input = Input::read(DECK).unwrap();
    // A 10x10 top expands to a 20x20 bottom at z=100. The integrated
    // volume is h/3 * (A_top + A_bottom + sqrt(A_top * A_bottom)).
    let coord = input.arrays.get_mut("COORD").unwrap();
    for (i, line) in coord.chunks_exact_mut(6).enumerate() {
        let (x, y) = ((i % 3) as f64 * 10., (i / 3) as f64 * 10.);
        line.copy_from_slice(&[x, y, 90., 2. * x, 2. * y, 100.]);
    }
    input.arrays.get_mut("PORO").unwrap()[0] = 0.001;
    input.arrays.get_mut("ACTNUM").unwrap()[1] = 0.;
    let grid = Grid::build(&input).unwrap();
    assert_eq!(grid.removed, 1);
    close(grid.removed_pv, 10. / 3. * 700. * 0.001 * 0.8);
    assert_eq!(&grid.local[..3], &[usize::MAX, usize::MAX, 0]);
    assert_eq!(grid.cells[0].global, 2);
}

#[test]
fn logical_array_lengths_and_property_ranges_are_checked() {
    for (name, x) in [("NTG", 1.01), ("ACTNUM", -1.), ("PORO", f64::NAN)] {
        let mut input = Input::read(DECK).unwrap();
        input.arrays.get_mut(name).unwrap()[2] = x;
        assert!(Grid::build(&input).is_err());
    }
    let mut input = Input::read(DECK).unwrap();
    input.arrays.get_mut("ZCORN").unwrap().pop();
    assert!(Grid::build(&input).unwrap_err().contains("ZCORN"));
}

#[test]
fn cli_distinguishes_cross_layer_contacts_from_direct_neighbors() {
    let result = Command::new(env!("CARGO_BIN_EXE_darcy-init"))
        .args([DECK, "--grid-only"])
        .output()
        .unwrap();
    assert!(result.status.success());
    let text = String::from_utf8(result.stdout).unwrap();
    assert!(text.contains(r#""TRANX":3,"TRANY":0,"TRANZ":4,"TRANNNC":2"#));
    assert!(!text.contains("initial_field"));
}

#[test]
fn schedule_is_out_of_scope_and_unsupported_static_physics_is_rejected() {
    let path = std::env::temp_dir().join(format!("darcy-corner-{}.DATA", std::process::id()));
    let text = std::fs::read_to_string(DECK).unwrap();
    std::fs::write(
        &path,
        text.replace("SCHEDULE", "SCHEDULE\nINCLUDE\n 'does-not-exist' /"),
    )
    .unwrap();
    let model = Reservoir::read(&path).unwrap();
    assert_eq!(model.initialize().unwrap().len(), 6);
    for (from, to, expected) in [
        ("METRIC", "FIELD", "FIELD"),
        ("GRID\nSPECGRID", "GRID\nRADIAL\nSPECGRID", "RADIAL"),
        ("2 1 3 1 F", "2 1 4 1 F", "disagree"),
        ("4* 2 3", "4* 2 4", "bounds"),
        ("6*100 /", "5*100 /", "expected 6"),
    ] {
        std::fs::write(&path, text.replace(from, to)).unwrap();
        assert!(Input::read(&path).unwrap_err().contains(expected));
    }
    std::fs::remove_file(&path).unwrap();
}
