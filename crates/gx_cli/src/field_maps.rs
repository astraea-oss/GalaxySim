//! Maps of where each ship can use the grav engine, where jumps are blocked and where bodies are
//! (Phase 6.3), written to `reports/field-maps.html`.

use gx_sim::Pilot;
use serde_json::{Value, json};
use std::path::{Path, PathBuf};

const AU: f64 = 149_597_870_700.0;
const R_EARTH: f64 = 6.3781e6;
const SHIPS: [&str; 3] = ["scout", "reference", "capital"];
const TEMPLATE: &str = include_str!("field_maps.html");

/// (title, load fields, centre body, half extent in m, extent label)
fn cases(root: &Path) -> Vec<(&'static str, Value, &'static str, f64, &'static str)> {
    let pack = |name: &str| root.join("crates/gx_sim/fixtures/generated").join(name).to_string_lossy().into_owned();
    vec![
        ("Close to the Earth-like planet", json!({"scenario": "earth-departure"}), "Earth-like planet", 8.0 * R_EARTH, "8 Earth radii"),
        ("Earth-like planet and its Moon", json!({"scenario": "earth-departure"}), "Earth-like planet", 60.0 * R_EARTH, "60 Earth radii"),
        ("Sun-like star", json!({"scenario": "inner-system"}), "Sun-like star", 1.5 * AU, "1.5 au"),
        ("Two Suns 1 au apart", json!({"scenario": "binary-midpoint"}), "Star A", 1.5 * AU, "1.5 au"),
        (
            "Red dwarf C of a triple, with close planets",
            json!({"scenario": "orbit", "pack_path": pack("triple.json")}),
            "M dwarf C",
            0.3 * AU,
            "0.3 au",
        ),
        ("Giant star", json!({"scenario": "orbit", "pack_path": pack("giant_star.json")}), "A", 2.0 * AU, "2 au"),
    ]
}

pub fn maps(root: &Path, size: usize) -> Result<Vec<Value>, String> {
    let mut out = Vec::new();
    for (title, load, centre, half, label) in cases(root) {
        for ship in SHIPS {
            let mut pilot = Pilot::default();
            let mut request = load.clone();
            request["cmd"] = json!("load");
            request["ship"] = json!(ship);
            let loaded = pilot.handle(&request);
            if loaded["ok"] != json!(true) {
                return Err(format!("{title} ({ship}): {}", loaded["error"]));
            }
            let reply = pilot.handle(&json!({"cmd": "field_map", "half_extent_m": half, "size": size, "centre": centre}));
            if reply["ok"] != json!(true) {
                return Err(format!("{title} ({ship}): {}", reply["error"]));
            }
            let mut map = json!({"title": title, "extent": label});
            for (k, v) in reply["data"].as_object().expect("field map object") {
                map[k] = v.clone();
            }
            out.push(map);
        }
    }
    Ok(out)
}

pub fn page(data: &[Value]) -> String {
    TEMPLATE.replace("<!-- FIELD_DATA -->", &serde_json::to_string(data).expect("json"))
}

pub fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..").canonicalize().expect("repo root")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_case_maps_for_every_ship() {
        let data = maps(&repo_root(), 9).unwrap();
        assert_eq!(data.len(), 18);
        for map in &data {
            assert_eq!(map["cap"].as_array().unwrap().len(), 81, "{}", map["title"]);
        }
        assert!(page(&data).contains("\"Giant star\""));
    }
}
