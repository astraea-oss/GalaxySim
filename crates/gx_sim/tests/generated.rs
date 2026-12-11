//! Milestone 6.2: departures from generated systems (exported by `flight_export corpus-packs`) with every
//! ship preset: climb out on conventional thrust, engage the grav engine, clear the jump block, charge
//! for the nearest reachable system and jump.

use gx_sim::Pilot;
use serde_json::{Value, json};
use std::path::PathBuf;

const CASES: [&str; 8] = ["M_dwarf", "eccentric_binary", "triple", "circumbinary", "white_dwarf", "busy",
                          "retrograde_moon", "giant_star"];

fn send(pilot: &mut Pilot, command: Value) -> Value {
    pilot.handle(&command)
}

fn elapsed(reply: &Value) -> f64 {
    reply["data"]["elapsed_ticks"].as_u64().unwrap_or(0) as f64 / 60.0
}

/// Fly one departure; returns (climb s, clear s, charge s, jumped, note).
fn depart(case: &str, ship: &str) -> (f64, f64, f64, bool, String) {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("fixtures/generated").join(format!("{case}.json"));
    let mut pilot = Pilot::default();
    let loaded = send(&mut pilot, json!({"cmd": "load", "scenario": "orbit", "pack_path": path, "ship": ship}));
    assert_eq!(loaded["ok"], true, "{case}: {loaded}");
    let targets = send(&mut pilot, json!({"cmd": "targets"}));
    let nearest = targets["data"]["systems"].as_array().unwrap().iter()
        .filter(|s| s["in_range"] == true)
        .min_by(|a, b| a["distance_ly"].as_f64().partial_cmp(&b["distance_ly"].as_f64()).unwrap())
        .cloned();
    let Some(destination) = nearest else { return (0.0, 0.0, 0.0, false, "no system in range".into()) };
    send(&mut pilot, json!({"cmd": "select", "target": destination["id"]}));
    let near = send(&mut pilot, json!({"cmd": "cockpit"}))["data"]["near"].as_str().unwrap().to_owned();
    send(&mut pilot, json!({"cmd": "point_away", "target": near}));
    send(&mut pilot, json!({"cmd": "throttle", "value": 1}));
    let mut climb = send(&mut pilot, json!({"cmd": "advance", "until": "grav_available", "limit_ticks": 216_000}));
    let mut note = String::new();
    if climb["data"]["stop"] != "event" && climb["data"]["stop"] != "already" {
        // Still in a star's tidal zone: turn away from whatever dominates now and keep climbing.
        let near = send(&mut pilot, json!({"cmd": "cockpit"}))["data"]["near"].as_str().unwrap().to_owned();
        send(&mut pilot, json!({"cmd": "point_away", "target": near.clone()}));
        let more = send(&mut pilot, json!({"cmd": "advance", "until": "grav_available", "limit_ticks": 216_000}));
        note = format!("turned away from {near}");
        climb["data"]["elapsed_ticks"] = json!(climb["data"]["elapsed_ticks"].as_u64().unwrap() + more["data"]["elapsed_ticks"].as_u64().unwrap());
        climb["data"]["stop"] = more["data"]["stop"].clone();
    }
    assert!(climb["data"]["stop"] == "event" || climb["data"]["stop"] == "already", "{case} {ship}: {climb}");
    send(&mut pilot, json!({"cmd": "drive", "mode": "grav"}));
    // Clear the planet first, then head away from whatever still blocks the jump.
    send(&mut pilot, json!({"cmd": "advance", "seconds": 5}));
    let cockpit = send(&mut pilot, json!({"cmd": "cockpit"}));
    if let Some(body) = cockpit["data"]["jump"]["block_body"].as_str() {
        send(&mut pilot, json!({"cmd": "point_away", "target": body}));
    }
    let clear = send(&mut pilot, json!({"cmd": "advance", "until": "jump_permitted", "limit_ticks": 36_000}));
    let charge = send(&mut pilot, json!({"cmd": "advance", "until": "spool_ready", "limit_ticks": 216_000}));
    let jumped = send(&mut pilot, json!({"cmd": "jump"}));
    let cockpit = send(&mut pilot, json!({"cmd": "cockpit"}));
    assert!(cockpit["data"]["crashed"].is_null(), "{case} {ship} crashed: {cockpit}");
    (elapsed(&climb), elapsed(&clear), elapsed(&charge), jumped["ok"] == true,
     if jumped["ok"] == true { note } else { jumped["error"]["message"].as_str().unwrap_or("").to_owned() })
}

#[test]
fn generated_departures() {
    let mut failures = Vec::new();
    println!("{:<18} {:<10} {:>8} {:>8} {:>8}  result", "system", "ship", "climb s", "clear s", "charge s");
    for case in CASES {
        for ship in ["scout", "reference", "capital"] {
            let (climb, clear, charge, jumped, note) = depart(case, ship);
            println!("{case:<18} {ship:<10} {climb:>8.0} {clear:>8.1} {charge:>8.0}  {} {note}", if jumped { "jumped" } else { "NO JUMP" });
            if !jumped {
                failures.push(format!("{case}/{ship}: {note}"));
            }
        }
    }
    assert!(failures.is_empty(), "{failures:?}");
}
