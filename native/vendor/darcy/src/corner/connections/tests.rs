use super::*;

fn near(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-12, "{a} vs {b}");
}

#[test]
fn crossed_strips_on_sloping_pillars() {
    // No overlap on either pillar. The center has a diamond-shaped
    // intersection with projected width 1/2 and height 1, on x=z/2.
    let sloping = |depths: [f64; 4]| -> Face {
        std::array::from_fn(|i| [depths[i] / 2., (i % 2) as f64, depths[i]])
    };
    let a = sloping([0., 2., 1., 3.]);
    let b = sloping([2., 0., 3., 1.]);
    for v in [contact(&a, &b), contact(&b, &a)] {
        near(v[0].abs(), 0.25);
        near(v[1], 0.);
        near(v[0] / 2. + v[2], 0.);
    }
    let c = sloping([1., 3., 1., 4.]);
    assert_eq!(contact(&a, &c), [0.; 3]);
}

#[test]
fn clipped_face_partitions_area() {
    let flat = |d: [f64; 4]| -> Face { std::array::from_fn(|i| [0., (i % 2) as f64, d[i]]) };
    let a = flat([1., 1., 3., 3.]);
    let layers = [
        flat([0., 0., 0.5, 1.5]),
        flat([0.5, 1.5, 2.5, 3.5]),
        flat([2.5, 3.5, 4., 4.]),
    ];
    for (b, area) in layers.iter().zip([0.125, 1.75, 0.125]) {
        near(contact(&a, b)[0].abs(), area);
    }
}

// Unit Cartesian layers with a prescribed vertical throw per column.
fn deck(throws: &[f64], nz: usize) -> Input {
    let nx = throws.len();
    let n = nx * nz;
    let mut d = Input {
        dims: [nx, 1, nz],
        ..Default::default()
    };
    let mut coord = Vec::new();
    for j in [0., 1.] {
        for i in 0..=nx {
            coord.extend([i as f64, j, 0., i as f64, j, nz as f64 + 1.]);
        }
    }
    let mut zcorn = Vec::new();
    for k in 0..nz {
        for depth in [k, k + 1] {
            for _ in 0..2 {
                for z in throws {
                    zcorn.extend([*z + depth as f64; 2]);
                }
            }
        }
    }
    d.arrays.insert("COORD".into(), coord);
    d.arrays.insert("ZCORN".into(), zcorn);
    for name in [
        "ACTNUM", "FLUXNUM", "MULTZ", "NTG", "PERMX", "PERMY", "PERMZ",
    ] {
        d.arrays.insert(name.into(), vec![1.; n]);
    }
    d.arrays.insert("PORO".into(), vec![0.25; n]);
    d
}

fn records(d: &mut Input, name: &str, rows: &[&str]) {
    d.keywords.insert(
        name.into(),
        rows.iter()
            .map(|s| s.split_whitespace().map(String::from).collect())
            .collect(),
    );
}

fn graph(d: &Input) -> Result<Vec<Connection>, String> {
    build(d, &Grid::build(d)?)
}

#[test]
fn fault_and_region_multipliers_follow_the_physical_faces() {
    let mut d = deck(&[0., 0.5], 2);
    d.arrays.insert("PERMX".into(), vec![8., 4., 8., 4.]);
    d.arrays.insert("NTG".into(), vec![0.25, 0.5, 0.25, 0.5]);
    d.arrays.insert("FLUXNUM".into(), vec![2., 1., 2., 1.]);
    d.arrays.insert("MULTZ".into(), vec![0.1, 0.2, 1., 1.]);
    records(&mut d, "FAULTS", &["a 1 1 1 1 2 2 X", "b 2 2 1 1 1 1 X-"]);
    records(&mut d, "MULTFLT", &["a 0.25", "b 0.2"]);
    records(&mut d, "MULTREGT", &["1 2 0.5 * * F"]);
    let edges = graph(&d).unwrap();
    assert_eq!(edges.len(), 5);
    for e in edges {
        // Each half-height lateral contact has k*NTG=2 on both sides.
        // Vertical conductances use the full face, without NTG scaling.
        let t = match (e.a, e.b, e.axis) {
            (0, 1, 0) => 0.5 * 0.2,
            (2, 1, 0) => 0.5 * 0.25 * 0.2,
            (2, 3, 0) => 0.5 * 0.25,
            (0, 2, 2) => 0.1,
            (1, 3, 2) => 0.2,
            _ => panic!("unexpected connection {e:?}"),
        };
        near(e.trans, t * METRIC);
    }
    records(&mut d, "MULTREGT", &["1 2 0 * * F"]);
    assert_eq!(graph(&d).unwrap().len(), 2);
}

#[test]
fn minpv_bridge_obeys_pinch_and_gap_limit() {
    let mut d = deck(&[0.], 3);
    d.arrays.insert("PORO".into(), vec![0.25, 0.01, 0.25]);
    d.arrays.insert("MULTZ".into(), vec![0.25, 0., 1.]);
    records(&mut d, "MINPV", &["0.1"]);
    assert!(graph(&d).unwrap().is_empty());
    records(&mut d, "PINCH", &["0.001 GAP * TOPBOT TOP"]);
    let edges = graph(&d).unwrap();
    assert_eq!(edges.len(), 1);
    assert_eq!((edges[0].a, edges[0].b, edges[0].axis), (0, 2, 2));
    near(edges[0].trans, 0.25 * METRIC);
    records(&mut d, "PINCH", &["0.001 GAP 0.9"]);
    assert!(graph(&d).unwrap().is_empty());
    // Explicitly inactive cells must also pass the thickness test.
    d.arrays.insert("ACTNUM".into(), vec![1., 0., 1.]);
    records(&mut d, "PINCH", &["0.001"]);
    assert!(graph(&d).unwrap().is_empty());
    records(&mut d, "PINCH", &["1.1"]);
    assert_eq!(graph(&d).unwrap().len(), 1);
}

#[test]
fn refuses_bad_multipliers_and_unsupported_modes() {
    for (name, row) in [
        ("FAULTS", "a 1 2 1 1 1 1 X"),
        ("MULTFLT", "unknown 0.2"),
        ("MULTREGT", "1 2 -1 * * F"),
        ("MULTREGT", "1 2 1 * * M"),
        ("PINCH", "0.001 GAP * ALL TOP"),
    ] {
        let mut d = deck(&[0.], 2);
        records(&mut d, name, &[row]);
        assert!(graph(&d).unwrap_err().contains(name));
    }
}
