//! The interstellar medium through its query interface: golden values, scale consistency (ADR 0004)
//! and line-query consistency.

use gx_galaxy::medium::{Medium, Phase};

const PC_CM: f64 = gx_core::units::PC * 100.0;

fn relative(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-300)
}

/// Composite Simpson's rule over point queries, independent of the line query's own quadrature.
fn simpson_column(medium: &Medium, from: [f64; 3], to: [f64; 3], steps: usize) -> [f64; 2] {
    let d = [to[0] - from[0], to[1] - from[1], to[2] - from[2]];
    let length = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    let mut sums = [0.0; 2];
    for k in 0..=steps {
        let t = k as f64 / steps as f64;
        let weight = if k == 0 || k == steps { 1.0 } else if k % 2 == 1 { 4.0 } else { 2.0 };
        let sample = medium.sample([from[0] + t * d[0], from[1] + t * d[1], from[2] + t * d[2]], 0.0);
        for (i, phase) in Phase::ALL.iter().enumerate() {
            sums[i] += weight * sample.density[*phase];
        }
    }
    sums.map(|s| s * length / (3.0 * steps as f64) * PC_CM)
}

const SUN: [f64; 3] = gx_galaxy::model::SUN;

#[test]
fn a_line_column_is_the_integral_of_point_densities_along_it() {
    let medium = Medium::new(42);
    let lines = [
        (SUN, [0.0, 0.0, 0.0]),                    // towards the Galactic centre, in the plane
        (SUN, [SUN[0], 0.0, 5000.0]),              // north Galactic pole, 5 kpc up
        ([20000.0, -3000.0, -4000.0], [17000.0, 6000.0, 3500.0]), // obliquely through the flared outer disc
        ([-12000.0, 14000.0, 30.0], [25000.0, 1000.0, -60.0]),     // grazing the plane across the outer disc
    ];
    for (from, to) in lines {
        let column = medium.column(from, to);
        let reference = simpson_column(&medium, from, to, 400_000);
        for (i, phase) in Phase::ALL.iter().enumerate() {
            let error = relative(column.phase[*phase], reference[i]);
            assert!(error < 1e-7, "{phase:?} {from:?}→{to:?}: line {:e} vs points {:e}", column.phase[*phase], reference[i]);
        }
        assert!(relative(column.hydrogen, reference.iter().sum()) < 1e-7, "hydrogen {from:?}→{to:?}");
    }
}

#[test]
fn a_coarse_sample_is_the_mean_of_its_eight_finer_samples() {
    let medium = Medium::new(42);
    let centres = [
        SUN,
        [0.0, 0.0, 0.0],                // the axis
        [3000.0, 2200.0, -40.0],        // the inner rise to the plateau
        [8700.0, -8700.0, 150.0],       // the plateau's outer edge (12.3 kpc), off the plane
        [-21000.0, 4000.0, 900.0],      // the flared outer disc
        [5000.0, 1000.0, 2500.0],       // the extraplanar layer
    ];
    let scales = [0.02, 1.0, 37.0, 160.0, 800.0, 3200.0, 25600.0];
    for centre in centres {
        for scale in scales {
            let coarse = medium.sample(centre, scale).density;
            let mut fine = [0.0; 2];
            for corner in 0..8 {
                let offset = [0, 1, 2].map(|axis| if corner >> axis & 1 == 1 { 0.25 * scale } else { -0.25 * scale });
                let sub = medium.sample([centre[0] + offset[0], centre[1] + offset[1], centre[2] + offset[2]], 0.5 * scale).density;
                for (i, phase) in Phase::ALL.iter().enumerate() {
                    fine[i] += sub[*phase] / 8.0;
                }
            }
            for (i, phase) in Phase::ALL.iter().enumerate() {
                let error = relative(coarse[*phase], fine[i]);
                assert!(error < 1e-9, "{phase:?} at {centre:?}, scale {scale} pc: coarse {:e} vs fine {:e} ({error:e})", coarse[*phase], fine[i]);
            }
        }
    }
}

/// Point, scale and line queries at fixed positions and seeds.
fn golden_values() -> serde_json::Value {
    use serde_json::json;
    let points: [[f64; 3]; 6] = [
        SUN,
        [0.0, 0.0, 0.0],
        [4000.0, -1500.0, 60.0],
        [-11000.0, 7000.0, -350.0],
        [18000.0, 9000.0, 1200.0],
        [-30000.0, -5000.0, 4000.0],
    ];
    let lines: [([f64; 3], [f64; 3]); 4] = [
        (SUN, [0.0, 0.0, 0.0]),
        (SUN, [SUN[0], 0.0, 100_000.0]),
        (SUN, [-25000.0, 3000.0, -800.0]),
        ([60000.0, 0.0, 30000.0], [-60000.0, 0.0, -30000.0]),
    ];
    let mut out = serde_json::Map::new();
    for seed in [42u64, 7_000_001] {
        let medium = Medium::new(seed);
        let samples: Vec<_> = points
            .iter()
            .flat_map(|&p| [0.0, 0.1, 50.0, 2000.0].map(|scale| {
                let d = medium.sample(p, scale).density;
                json!({"position": p, "scale": scale, "density": Phase::ALL.map(|phase| d[phase])})
            }))
            .collect();
        let columns: Vec<_> = lines
            .iter()
            .map(|&(from, to)| {
                let c = medium.column(from, to);
                json!({"from": from, "to": to, "column": Phase::ALL.map(|phase| c.phase[phase]), "hydrogen": c.hydrogen})
            })
            .collect();
        out.insert(seed.to_string(), json!({"samples": samples, "columns": columns}));
    }
    serde_json::Value::Object(out)
}

#[test]
fn queries_match_the_golden_fixture() {
    let path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/golden_medium.json");
    let now = golden_values();
    if std::env::var("GX_BLESS").is_ok() {
        std::fs::write(&path, serde_json::to_string_pretty(&now).unwrap() + "\n").unwrap();
        return;
    }
    let stored: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&path).expect("golden_medium.json; bless with GX_BLESS=1")).unwrap();
    assert_eq!(stored, now, "medium goldens changed; re-bless deliberately with GX_BLESS=1");
}
