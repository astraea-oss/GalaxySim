//! The interstellar medium through its query interface: golden values, scale consistency (ADR 0004)
//! and line-query consistency, for the gas phases and the interstellar dust they carry.

use gx_galaxy::extinction::Band;
use gx_galaxy::medium::{Medium, PerPhase, Phase};

const PC_CM: f64 = gx_core::units::PC * 100.0;

fn relative(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-300)
}

/// Composite Simpson's rule over point queries, independent of the line query's own quadrature.
/// Returns the column of each phase's gas and of the dust it carries.
fn simpson_column(medium: &Medium, from: [f64; 3], to: [f64; 3], steps: usize) -> (PerPhase, PerPhase) {
    let d = [to[0] - from[0], to[1] - from[1], to[2] - from[2]];
    let length = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    let (mut gas, mut dust) = (PerPhase::default(), PerPhase::default());
    for k in 0..=steps {
        let t = k as f64 / steps as f64;
        let weight = if k == 0 || k == steps { 1.0 } else if k % 2 == 1 { 4.0 } else { 2.0 };
        let sample = medium.sample([from[0] + t * d[0], from[1] + t * d[1], from[2] + t * d[2]], 0.0);
        gas = gas + sample.density * weight;
        dust = dust + sample.dust * weight;
    }
    let scale = length / (3.0 * steps as f64) * PC_CM;
    (gas * scale, dust * scale)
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
        ([4000.0, -9000.0, 10.0], [9000.0, 2000.0, -10.0]),        // across the arms and their dust lanes
        ([0.0, 25000.0, -2000.0], [0.0, 25000.0, 10000.0]),        // vertically through the warped outer north disc
    ];
    for (from, to) in lines {
        let column = medium.column(from, to);
        let (gas, dust) = simpson_column(&medium, from, to, 400_000);
        for (phase, expected) in gas.iter() {
            let error = relative(column.phase[phase], expected);
            assert!(error < 1e-7, "{phase:?} {from:?}→{to:?}: line {:e} vs points {expected:e}", column.phase[phase]);
        }
        for (phase, expected) in dust.iter() {
            let error = relative(column.dust[phase], expected);
            assert!(error < 1e-7, "{phase:?} dust {from:?}→{to:?}: line {:e} vs points {expected:e}", column.dust[phase]);
        }
        assert!(relative(column.hydrogen, gas.total()) < 1e-7, "hydrogen {from:?}→{to:?}");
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
        [4442.0, -5410.0, 30.0],        // on a dust lane, 7 kpc out
    ];
    // Up to 409.6 kpc: well past the disc, the extraplanar layer's flared reach and the old 25.6 kpc cap.
    let scales = [0.02, 1.0, 37.0, 160.0, 800.0, 3200.0, 25600.0, 102_400.0, 409_600.0];
    for centre in centres {
        for scale in scales {
            let coarse = medium.sample(centre, scale);
            let (mut gas, mut dust) = (PerPhase::default(), PerPhase::default());
            for corner in 0..8 {
                let offset = [0, 1, 2].map(|axis| if corner >> axis & 1 == 1 { 0.25 * scale } else { -0.25 * scale });
                let sub = medium.sample([centre[0] + offset[0], centre[1] + offset[1], centre[2] + offset[2]], 0.5 * scale);
                gas = gas + sub.density * 0.125;
                dust = dust + sub.dust * 0.125;
            }
            for (what, coarse, fine) in [("gas", coarse.density, gas), ("dust", coarse.dust, dust)] {
                for (phase, expected) in fine.iter() {
                    let error = relative(coarse[phase], expected);
                    assert!(error < 1e-9, "{phase:?} {what} at {centre:?}, scale {scale} pc: coarse {:e} vs fine {expected:e} ({error:e})", coarse[phase]);
                }
            }
        }
    }
}

const POINTS: [[f64; 3]; 8] = [
    SUN,
    [0.0, 0.0, 0.0],
    [4000.0, -1500.0, 60.0],
    [-11000.0, 7000.0, -350.0],
    [18000.0, 9000.0, 1200.0],
    [-30000.0, -5000.0, 4000.0],
    [0.0, 25000.0, 3600.0],   // outer warped north disc
    [0.0, -25000.0, -1000.0], // outer warped south disc
];
const SCALES: [f64; 4] = [0.0, 0.1, 50.0, 2000.0];
const LINES: [([f64; 3], [f64; 3]); 6] = [
    (SUN, [0.0, 0.0, 0.0]),
    (SUN, [SUN[0], 0.0, 100_000.0]),
    (SUN, [-25000.0, 3000.0, -800.0]),
    ([60000.0, 0.0, 30000.0], [-60000.0, 0.0, -30000.0]),
    ([4000.0, -9000.0, 10.0], [9000.0, 2000.0, -10.0]),
    ([0.0, 25000.0, -4000.0], [0.0, 25000.0, 12000.0]),
];

/// Point, scale, mid-plane and line queries at fixed positions, for one galaxy seed.
fn golden_values(medium: &Medium) -> serde_json::Value {
    use serde_json::json;
    let midplane: Vec<_> = POINTS
        .iter()
        .map(|&p| json!({"xy": [p[0], p[1]], "midplane_pc": medium.midplane_pc(p[0], p[1])}))
        .collect();
    let samples: Vec<_> = POINTS
        .iter()
        .flat_map(|&p| SCALES.map(|scale| {
            let s = medium.sample(p, scale);
            json!({"position": p, "scale": scale, "density": Phase::ALL.map(|phase| s.density[phase]), "dust": Phase::ALL.map(|phase| s.dust[phase])})
        }))
        .collect();
    let columns: Vec<_> = LINES
        .iter()
        .map(|&(from, to)| {
            let c = medium.column(from, to);
            json!({
                "from": from, "to": to, "column": Phase::ALL.map(|phase| c.phase[phase]), "hydrogen": c.hydrogen,
                "dust": Phase::ALL.map(|phase| c.dust[phase]), "reddening": c.reddening,
                "extinction": Band::ALL.map(|band| c.extinction(band)),
            })
        })
        .collect();
    json!({"seed": GOLDEN_SEED, "midplane": midplane, "samples": samples, "columns": columns})
}

const GOLDEN_SEED: u64 = 42;

/// Every number in `now` within `tolerance` (relative) of the same number in `stored`; every other
/// value equal. Relative, like tests/golden.rs, so other platforms' libm can match (#62).
fn assert_close(stored: &serde_json::Value, now: &serde_json::Value, tolerance: f64, at: &str) {
    use serde_json::Value;
    match (stored, now) {
        (Value::Number(a), Value::Number(b)) => {
            let (a, b) = (a.as_f64().unwrap(), b.as_f64().unwrap());
            assert!((a - b).abs() <= tolerance * a.abs().max(b.abs()), "{at}: stored {a:e}, now {b:e}");
        }
        (Value::Array(a), Value::Array(b)) => {
            assert_eq!(a.len(), b.len(), "{at}: length");
            for (i, (x, y)) in a.iter().zip(b).enumerate() {
                assert_close(x, y, tolerance, &format!("{at}[{i}]"));
            }
        }
        (Value::Object(a), Value::Object(b)) => {
            assert_eq!(a.keys().collect::<Vec<_>>(), b.keys().collect::<Vec<_>>(), "{at}: keys");
            for (key, x) in a {
                assert_close(x, &b[key], tolerance, &format!("{at}.{key}"));
            }
        }
        _ => assert_eq!(stored, now, "{at}"),
    }
}

#[test]
fn queries_match_the_golden_fixture() {
    let path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/golden_medium.json");
    let now = golden_values(&Medium::new(GOLDEN_SEED));
    if std::env::var("GX_BLESS").is_ok() {
        std::fs::write(&path, serde_json::to_string_pretty(&now).unwrap() + "\n").unwrap();
        return;
    }
    let stored: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&path).expect("golden_medium.json; bless with GX_BLESS=1")).unwrap();
    assert_close(&stored, &now, 1e-9, "medium goldens (re-bless deliberately with GX_BLESS=1)");
}

#[test]
fn the_medium_depends_on_the_seed_and_is_deterministic() {
    let (a, a_again, b) = (Medium::new(GOLDEN_SEED), Medium::new(GOLDEN_SEED), Medium::new(7_000_001));
    // Determinism and call-order independence for the same seed.
    for p in POINTS.iter().rev() {
        assert_eq!(a.midplane_pc(p[0], p[1]), a_again.midplane_pc(p[0], p[1]), "midplane at {p:?}");
        assert_eq!(a.sample(*p, 50.0), a_again.sample(*p, 50.0), "sample at {p:?}");
    }
    for (from, to) in LINES.iter().rev() {
        assert_eq!(a.column(*from, *to), a_again.column(*from, *to), "column {from:?}→{to:?}");
    }
    // Different seeds produce different mid-plane ripples (corrugations and scalloping) and queries.
    for p in [[4000.0, -1500.0, 60.0], [0.0, 25000.0, 3600.0]] {
        assert_ne!(a.midplane_pc(p[0], p[1]), b.midplane_pc(p[0], p[1]), "midplane seed dependence at {p:?}");
        assert_ne!(a.sample(p, 50.0), b.sample(p, 50.0), "sample seed dependence at {p:?}");
    }
    assert_ne!(a.column(SUN, [0.0, 0.0, 0.0]), b.column(SUN, [0.0, 0.0, 0.0]));
}
