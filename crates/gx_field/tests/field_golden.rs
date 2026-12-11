//! Field goldens: g, T and the dominant body at fixed points of the generated corpus. A change here
//! means the field or the exported systems changed; re-bless deliberately with GX_BLESS=1.

use gx_core::Vec3;
use gx_core::units::AU;
use gx_field::{System, SystemRecord};
use serde_json::{Value, json};
use std::path::PathBuf;

fn values() -> Value {
    let corpus: Value = serde_json::from_str(include_str!("agreement.json")).unwrap();
    let mut out = serde_json::Map::new();
    for case in corpus["cases"].as_array().unwrap() {
        let record: SystemRecord = serde_json::from_value(case["system"].clone()).unwrap();
        let system = System::load(record).unwrap();
        let snap = system.snapshot(12_345.0);
        let rows: Vec<Value> = [Vec3::new(0.3 * AU, 0.1 * AU, 0.0), Vec3::new(-2.0 * AU, 1.0 * AU, 0.2 * AU),
                                Vec3::new(40.0 * AU, -30.0 * AU, 5.0 * AU)].iter().map(|&p| {
            let f = system.field(&snap, p);
            json!([f.g, f.tidal, f.dominant])
        }).collect();
        out.insert(case["case"].as_str().unwrap().to_owned(), Value::Array(rows));
    }
    Value::Object(out)
}

#[test]
fn field_goldens() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/field_golden.json");
    let now = values();
    if std::env::var("GX_BLESS").is_ok() || !path.exists() {
        std::fs::write(&path, serde_json::to_string_pretty(&now).unwrap()).unwrap();
        return;
    }
    let stored: Value = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    assert_eq!(stored, now, "field goldens changed; re-bless with GX_BLESS=1 if intended");
}
