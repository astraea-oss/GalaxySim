//! Generated systems for flight (Python `flight_export.py`, schema "orbits v1"): the system record's
//! elements in SI units, plus what each body looks like and why the system is notable. `gx_field`
//! owns positions at ticks.

use crate::interest::Table;
use crate::record::system_record;
use gx_galaxy::model::SUN;
use gx_galaxy::stellar::StellarGrid;
use gx_galaxy::{group_systems, neighbourhood};
use serde_json::{Map, Value, json};

pub const SCHEMA: &str = "orbits v1";
pub const PACK_SCHEMA: &str = "flight pack v1";
const G: f64 = 6.67430e-11;
const C: f64 = 299_792_458.0;
const GM_SUN: f64 = 1.3271244e20;
const R_SUN: f64 = 6.957e8;
const R_EARTH: f64 = 6.371e6;
const AU: f64 = 149_597_870_700.0;
const DAY: f64 = 86_400.0;
const ROMAN: [&str; 8] = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII"];

fn m_sun() -> f64 {
    GM_SUN / G
}

fn m_earth() -> f64 {
    3.986004e14 / G
}

/// Metres per light year and per parsec.
pub const LY_M: f64 = C * 365.25 * DAY;
pub const PC_M: f64 = AU * 648_000.0 / std::f64::consts::PI;

/// Real Sol (J2000 elements, with looks), the hand-made home system.
pub const SOL_RECORD: &str = include_str!("../../../data/sol_orbits_v1.json");

fn star_radius_m(star: &Value) -> f64 {
    if let Some(r) = star["radius_rsun"].as_f64().filter(|r| *r != 0.0) {
        return r * R_SUN;
    }
    match star["kind"].as_str().unwrap_or("") {
        "Black hole" => 2.0 * G * star["mass"].as_f64().unwrap() * m_sun() / (C * C),
        "White dwarf" => 0.0126 * R_SUN,
        "Neutron star" => 12e3,
        _ => 0.1 * R_SUN,
    }
}

pub fn system_name(record: &Value) -> String {
    let summary = record["summary"].as_str().unwrap_or("");
    format!("{} ({})", summary.split(" with ").next().unwrap_or(summary), record["id"].as_str().unwrap_or(""))
}

fn moon_id(designation: &str, index: usize) -> String {
    format!("{designation} {}", if index < ROMAN.len() { ROMAN[index].to_string() } else { (index + 1).to_string() })
}

fn elements(base: &Value, a_m: f64, e: &Value, period_s: f64) -> Value {
    let mut out = Map::new();
    out.insert("a_m".into(), json!(a_m));
    out.insert("e".into(), e.clone());
    for (k, v) in base.as_object().unwrap() {
        out.insert(k.clone(), v.clone());
    }
    out.insert("period_s".into(), json!(period_s));
    Value::Object(out)
}

/// A system record as an orbits v1 flight system, with "look" fields for rendering.
pub fn flight_record(record: &Value) -> Value {
    let multiple = record["stars"].as_array().unwrap().len() > 1;
    let mut stars = Vec::new();
    for star in record["stars"].as_array().unwrap() {
        let name = star["name"].as_str().unwrap();
        let letter = star["letter"].as_str().unwrap();
        let mut entry = json!({"id": letter, "name": if multiple { format!("{name} {letter}") } else { name.to_string() },
                               "mass_kg": star["mass"].as_f64().unwrap() * m_sun(), "radius_m": star_radius_m(star),
                               "look": {"kind": star["kind"], "temperature_k": star["temperature"], "luminosity_lsun": star["luminosity"]}});
        if let Some(orbit) = star["orbit"].as_object() {
            entry["elements"] = elements(&orbit["elements"], orbit["semimajor_au"].as_f64().unwrap() * AU, &orbit["eccentricity"], orbit["period_days"].as_f64().unwrap() * DAY);
            // Only systems beyond the binary/triple convention need the host spelled out.
            let host: Vec<usize> = orbit["host"].as_array().unwrap().iter().map(|c| c.as_u64().unwrap() as usize).collect();
            if host != (0..stars.len()).collect::<Vec<_>>() {
                entry["host"] = json!(host);
            }
        }
        stars.push(entry);
    }
    let (mut planets, mut moons) = (Vec::new(), Vec::new());
    for planet in record["planets"].as_array().unwrap() {
        let designation = planet["designation"].as_str().unwrap();
        let radius = planet["radius_earth"].as_f64().unwrap() * R_EARTH;
        let surface_k = if planet["surface_k"].is_null() { planet["equilibrium_k"].clone() } else { planet["surface_k"].clone() };
        planets.push(json!({
            "id": designation, "name": designation, "host": planet["host"],
            "mass_kg": planet["mass_earth"].as_f64().unwrap() * m_earth(), "radius_m": radius,
            "elements": elements(&planet["orbit"], planet["semimajor_au"].as_f64().unwrap() * AU, &planet["eccentricity"], planet["period_days"].as_f64().unwrap() * DAY),
            "look": {"class": planet["description"], "surface": planet["surface"], "climate": planet["climate"], "temperature_k": surface_k,
                     "atmosphere": planet["atmosphere"], "water": planet["water"], "rings": planet["rings"], "ring_outer_rp": planet["ring_outer_rp"]},
        }));
        for moon in planet["moons"].as_array().unwrap() {
            let id = moon_id(designation, moon["index"].as_u64().unwrap() as usize);
            moons.push(json!({
                "id": id, "name": id, "planet": designation,
                "mass_kg": moon["mass_earth"].as_f64().unwrap() * m_earth(), "radius_m": moon["radius_earth"].as_f64().unwrap() * R_EARTH,
                "elements": elements(&moon["orbit"], moon["distance_rp"].as_f64().unwrap() * radius, &moon["eccentricity"], moon["period_hours"].as_f64().unwrap() * 3600.0),
                "look": {"composition": moon["composition"], "volcanic": moon["volcanic"]},
            }));
        }
    }
    json!({"schema": SCHEMA, "id": record["id"], "name": system_name(record), "position_pc": record["pc"],
           "stars": stars, "planets": planets, "moons": moons, "stability": "stable"})
}

/// What a navigation screen shows: the summary and why the system is notable.
pub fn about(record: &Value, table: Result<&Table, &str>) -> Value {
    let summary = &record["summary"];
    let table = match table {
        Ok(table) => table,
        Err(problem) => return json!({"summary": summary, "interest": null, "rarity": problem, "reasons": []}),
    };
    let result = table.score(record);
    let reasons: Vec<String> = result["reasons"]
        .as_array()
        .unwrap()
        .iter()
        .map(|r| {
            let where_: Vec<&str> = r["where"].as_array().unwrap().iter().take(2).map(|w| w.as_str().unwrap()).collect();
            let place = if where_.is_empty() { String::new() } else { format!("; {}", where_.join(", ")) };
            format!("{} ({}{place})", r["label"].as_str().unwrap(), r["frequency"].as_str().unwrap())
        })
        .collect();
    json!({"summary": summary, "interest": result["interest"], "rarity": result["rarity"], "reasons": reasons})
}

/// A generated system ready for the game: flight record, looks and "about".
pub fn game_system(seed: u64, members: &[gx_galaxy::Birth], grid: &StellarGrid) -> Value {
    let record = system_record(seed, members, grid);
    let mut flight = flight_record(&record);
    flight["about"] = about(&record, Table::bundled());
    flight
}

/// Every generated system within `radius_ly` of `centre_pc` that `known` does not already have, as
/// game systems sorted by ID (the order is part of the seed's contract: replays rebuild it).
pub fn generate_region(seed: u64, centre_pc: [f64; 3], radius_ly: f64, known: impl Fn(&str) -> bool) -> Vec<Value> {
    let grid = StellarGrid::get();
    let mut grouped: Vec<Vec<gx_galaxy::Birth>> = group_systems(neighbourhood(seed, radius_ly * LY_M / PC_M, centre_pc))
        .into_iter()
        .filter(|members| !known(&crate::record::id_text(&members[0].system_id())))
        .collect();
    grouped.sort_by(|a, b| a[0].system_id().cmp(&b[0].system_id()));
    grouped.iter().map(|members| game_system(seed, members, grid)).collect()
}

/// Real Sol plus every generated system within `radius_ly` of it: a game region.
pub fn region_pack(seed: u64, radius_ly: f64) -> Value {
    let mut sol: Value = serde_json::from_str(SOL_RECORD).expect("Sol record");
    sol["about"] = json!({"summary": "The Sun with eight planets", "interest": null, "rarity": "home", "reasons": []});
    let mut systems = vec![sol];
    systems.extend(generate_region(seed, SUN, radius_ly, |_| false));
    json!({"schema": PACK_SCHEMA, "seed": seed, "start": "sol", "radius_ly": radius_ly, "systems": systems})
}

/// Where a generated system's ID says it is, roughly: the centre of its 16 pc cell (field stars).
/// None for Sol, young-group members (their tile is too large to search) and malformed IDs.
pub fn approximate_position_pc(record_id: &str) -> Option<[f64; 3]> {
    let parts: Vec<i64> = record_id.split(':').map(str::parse).collect::<Result<_, _>>().ok()?;
    if parts.len() != 5 || parts[4] < 0 {
        return None;
    }
    let cell = gx_galaxy::model::CELL_PC;
    Some([0, 1, 2].map(|i| (parts[i] as f64 + 0.5) * cell))
}
