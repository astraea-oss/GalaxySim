//! Python (`flight_export.positions`) and Rust (`System::snapshot`) agree on every body's position for
//! the generated corpus written by `python3 -m prototype.galaxy_lab.flight_export agreement`.

use gx_core::Vec3;
use gx_field::{System, SystemRecord};
use serde_json::Value;

#[test]
fn python_and_rust_positions_agree() {
    let corpus: Value = serde_json::from_str(include_str!("agreement.json")).unwrap();
    let mut worst: (f64, String) = (0.0, String::new());
    for case in corpus["cases"].as_array().unwrap() {
        let record: SystemRecord = serde_json::from_value(case["system"].clone()).unwrap();
        let system = System::load(record).unwrap();
        for (t, expected) in case["positions"].as_object().unwrap() {
            let snap = system.snapshot(t.parse().unwrap());
            for (k, row) in expected.as_array().unwrap().iter().enumerate() {
                let p = Vec3::new(row[0].as_f64().unwrap(), row[1].as_f64().unwrap(), row[2].as_f64().unwrap());
                let error = (snap.positions[k] - p).length();
                // Absolute 1 m, or a scale-aware bound for distant bodies (ulps of a large coordinate).
                let tolerance = 1.0f64.max(1e-12 * p.length());
                assert!(error <= tolerance, "{} body {k} at t={t}: off by {error} m", case["case"]);
                if error > worst.0 {
                    worst = (error, format!("{} body {k} t={t}", case["case"]));
                }
            }
        }
    }
    println!("largest Python/Rust difference: {:.3e} m ({})", worst.0, worst.1);
}
