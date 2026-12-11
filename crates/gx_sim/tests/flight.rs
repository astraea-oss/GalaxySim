//! Milestone 6.1 gate: fixture flights through the same JSON interface the terminal pilot uses.

use gx_core::units::AU;
use gx_sim::Pilot;
use serde_json::{Value, json};

fn send(pilot: &mut Pilot, command: Value) -> Value {
    pilot.handle(&command)
}

fn ok(pilot: &mut Pilot, command: Value) -> Value {
    let reply = send(pilot, command.clone());
    assert_eq!(reply["ok"], true, "{command} → {reply}");
    reply
}

fn hash(pilot: &mut Pilot) -> String {
    ok(pilot, json!({"cmd": "state_hash"}))["data"]["hash"].as_str().unwrap().to_owned()
}

fn seconds(reply: &Value) -> f64 {
    reply["data"]["elapsed_ticks"].as_u64().unwrap() as f64 / 60.0
}

/// The Phase 0a departure: explain the blocked jump, climb, engage the grav engine, charge, jump.
fn departure(pilot: &mut Pilot, ship: &str) -> (f64, f64, Value) {
    ok(pilot, json!({"cmd": "load", "scenario": "earth-departure", "ship": ship}));
    ok(pilot, json!({"cmd": "select", "target": "Red dwarf"}));
    let refused = send(pilot, json!({"cmd": "jump"}));
    assert_eq!(refused["ok"], false);
    assert_eq!(refused["error"]["code"], "jump_blocked");
    assert!(refused["error"]["message"].as_str().unwrap().contains("climb about"), "{refused}");
    ok(pilot, json!({"cmd": "point_away", "target": "Earth-like planet"}));
    ok(pilot, json!({"cmd": "throttle", "value": 1}));
    let climb = ok(pilot, json!({"cmd": "advance", "until": "grav_available", "limit_ticks": 200_000}));
    assert_eq!(climb["data"]["stop"], "event");
    ok(pilot, json!({"cmd": "drive", "mode": "grav"}));
    ok(pilot, json!({"cmd": "advance", "until": "jump_permitted", "limit_ticks": 36_000}));
    let charge = ok(pilot, json!({"cmd": "advance", "until": "spool_ready", "limit_ticks": 200_000}));
    assert_eq!(charge["data"]["stop"], "event", "{charge}");
    (seconds(&climb), seconds(&charge), charge)
}

#[test]
fn earth_departure_reference_ship() {
    let mut pilot = Pilot::default();
    let (climb, charge, _) = departure(&mut pilot, "reference");
    assert!((120.0..=300.0).contains(&climb), "climb to the grav engine took {climb} s");
    assert!(charge < 120.0, "charging took {charge} s");
    let jumped = ok(&mut pilot, json!({"cmd": "jump"}));
    assert_eq!(jumped["data"]["arrived"], "Red dwarf");
    assert!(jumped["events"].as_array().unwrap().iter().any(|e| e["kind"] == "jumped"));
    let cockpit = ok(&mut pilot, json!({"cmd": "cockpit"}));
    assert_eq!(cockpit["data"]["system"], "Red dwarf");
    assert_eq!(cockpit["data"]["jump"]["blocked"], false);
}

#[test]
fn rejected_jump_leaves_the_ship_unchanged() {
    let mut pilot = Pilot::default();
    ok(&mut pilot, json!({"cmd": "load", "scenario": "earth-departure"}));
    ok(&mut pilot, json!({"cmd": "select", "target": "fixture:red-dwarf"}));
    let before = hash(&mut pilot);
    assert_eq!(send(&mut pilot, json!({"cmd": "jump"}))["ok"], false);
    assert_eq!(before, hash(&mut pilot));
}

#[test]
fn batch_ticks_equal_single_ticks_and_replay_matches() {
    let script = |pilot: &mut Pilot, batched: bool| {
        ok(pilot, json!({"cmd": "load", "scenario": "earth-departure"}));
        ok(pilot, json!({"cmd": "point_away", "target": "Earth-like planet"}));
        ok(pilot, json!({"cmd": "throttle", "value": 1}));
        if batched {
            ok(pilot, json!({"cmd": "advance", "ticks": 600}));
        } else {
            for _ in 0..600 {
                ok(pilot, json!({"cmd": "advance", "ticks": 1}));
            }
        }
        ok(pilot, json!({"cmd": "throttle", "value": 0.5}));
        ok(pilot, json!({"cmd": "advance", "seconds": 3.5}));
    };
    let (mut a, mut b) = (Pilot::default(), Pilot::default());
    script(&mut a, true);
    script(&mut b, false);
    let final_hash = hash(&mut a);
    assert_eq!(final_hash, hash(&mut b));
    let recording = ok(&mut a, json!({"cmd": "record"}))["data"].clone();
    assert_eq!(recording["final_hash"], final_hash);
    let mut c = Pilot::default();
    let replayed = ok(&mut c, json!({"cmd": "replay", "recording": recording}));
    assert_eq!(replayed["data"]["hash"], final_hash);
    // Replaying to an earlier tick and taking over gives the same result as the original.
    let mut d = Pilot::default();
    ok(&mut d, json!({"cmd": "replay", "recording": recording, "to_tick": 300}));
    ok(&mut d, json!({"cmd": "advance", "ticks": 300}));
    ok(&mut d, json!({"cmd": "throttle", "value": 0.5}));
    ok(&mut d, json!({"cmd": "advance", "seconds": 3.5}));
    assert_eq!(hash(&mut d), final_hash);
}

#[test]
fn one_to_five_au_pacing() {
    let mut pilot = Pilot::default();
    ok(&mut pilot, json!({"cmd": "load", "scenario": "inner-system"}));
    ok(&mut pilot, json!({"cmd": "select", "target": "Jupiter-like planet"}));
    ok(&mut pilot, json!({"cmd": "point_at"}));
    ok(&mut pilot, json!({"cmd": "drive", "mode": "grav"}));
    ok(&mut pilot, json!({"cmd": "throttle", "value": 1}));
    let cruise = ok(&mut pilot, json!({"cmd": "advance", "until": "within", "distance_m": 0.1 * AU, "limit_ticks": 36_000}));
    let travel = seconds(&cruise);
    assert!((60.0..=180.0).contains(&travel), "1 → 5 au took {travel} s");
    ok(&mut pilot, json!({"cmd": "throttle", "value": 0}));
    ok(&mut pilot, json!({"cmd": "advance", "seconds": 90}));
    let cockpit = ok(&mut pilot, json!({"cmd": "cockpit"}));
    let target = &cockpit["data"]["target"];
    assert!(target["distance_m"].as_f64().unwrap() < 0.5 * AU, "{target}");
    assert!(cockpit["data"]["speed_m_s"].as_f64().unwrap() < 1_000.0, "{cockpit}");
}

#[test]
fn binary_midpoint() {
    let mut pilot = Pilot::default();
    ok(&mut pilot, json!({"cmd": "load", "scenario": "binary-midpoint", "position_m": [0.0, 0.0, 0.0]}));
    let debug = ok(&mut pilot, json!({"cmd": "debug"}))["data"].clone();
    assert!((debug["g_m_s2"].as_f64().unwrap() - 0.047_44).abs() < 1e-5, "{debug}");
    assert!(debug["S"].as_f64().unwrap() == 1.0 && debug["C"].as_f64().unwrap() > 0.9999);
    let cockpit = ok(&mut pilot, json!({"cmd": "cockpit"}))["data"].clone();
    assert_eq!(cockpit["jump"]["blocked"], false);
    // Fly the perpendicular route through the gap between the stars.
    ok(&mut pilot, json!({"cmd": "load", "scenario": "binary-midpoint"}));
    ok(&mut pilot, json!({"cmd": "drive", "mode": "grav"}));
    ok(&mut pilot, json!({"cmd": "throttle", "value": 1}));
    ok(&mut pilot, json!({"cmd": "advance", "seconds": 120}));
    let cockpit = ok(&mut pilot, json!({"cmd": "cockpit"}))["data"].clone();
    assert!(cockpit["crashed"].is_null());
    assert!(cockpit["position_m"][1].as_f64().unwrap() > 1.0 * AU, "{cockpit}");
}

#[test]
fn collision_and_malformed_input() {
    let mut pilot = Pilot::default();
    let bad: Value = serde_json::from_str(&pilot.handle_line("not json")).unwrap();
    assert_eq!(bad["error"]["code"], "bad_json");
    assert_eq!(send(&mut pilot, json!({"cmd": "cockpit"}))["error"]["code"], "no_session");
    ok(&mut pilot, json!({"cmd": "load", "scenario": "earth-departure"}));
    assert_eq!(send(&mut pilot, json!({"cmd": "warp"}))["error"]["code"], "bad_command");
    assert_eq!(send(&mut pilot, json!({"cmd": "throttle", "value": 2}))["error"]["code"], "bad_value");
    ok(&mut pilot, json!({"cmd": "point_at", "target": "Earth-like planet"}));
    ok(&mut pilot, json!({"cmd": "throttle", "value": 1}));
    let crash = ok(&mut pilot, json!({"cmd": "advance", "until": "collision", "limit_ticks": 36_000}));
    assert_eq!(crash["data"]["stop"], "event");
    assert!(crash["events"].as_array().unwrap().iter().any(|e| e["kind"] == "collision"));
    assert_eq!(send(&mut pilot, json!({"cmd": "jump"}))["error"]["code"], "crashed");
}

#[test]
fn already_satisfied_waits_and_deep_space() {
    let mut pilot = Pilot::default();
    ok(&mut pilot, json!({"cmd": "load", "scenario": "deep-space"}));
    let cockpit = ok(&mut pilot, json!({"cmd": "cockpit"}))["data"].clone();
    assert_eq!(cockpit["grav_cap_m_s"], 0.0);
    assert_eq!(cockpit["jump"]["blocked"], false);
    let wait = ok(&mut pilot, json!({"cmd": "advance", "until": "jump_permitted", "limit_ticks": 10}));
    assert_eq!(wait["data"]["stop"], "already");
    // Only the conventional drive moves the ship here.
    ok(&mut pilot, json!({"cmd": "drive", "mode": "grav"}));
    ok(&mut pilot, json!({"cmd": "throttle", "value": 1}));
    ok(&mut pilot, json!({"cmd": "advance", "seconds": 5}));
    assert!(ok(&mut pilot, json!({"cmd": "cockpit"}))["data"]["speed_m_s"].as_f64().unwrap() < 1.0);
    ok(&mut pilot, json!({"cmd": "drive", "mode": "conventional"}));
    ok(&mut pilot, json!({"cmd": "advance", "seconds": 5}));
    let speed = ok(&mut pilot, json!({"cmd": "cockpit"}))["data"]["speed_m_s"].as_f64().unwrap();
    assert!((speed - 5.0 * 25.0 * 9.806_65).abs() < 5.0, "{speed}");
}

#[test]
fn field_speed_falls_to_a_lower_cap() {
    // Leaving the inner system at full throttle, speed follows the falling cap instead of exceeding it.
    let mut pilot = Pilot::default();
    ok(&mut pilot, json!({"cmd": "load", "scenario": "inner-system", "heading": [1.0, 0.0, 0.0]}));
    ok(&mut pilot, json!({"cmd": "point_away", "target": "Sun-like star"}));
    ok(&mut pilot, json!({"cmd": "drive", "mode": "grav"}));
    ok(&mut pilot, json!({"cmd": "throttle", "value": 1}));
    ok(&mut pilot, json!({"cmd": "advance", "seconds": 600}));
    let cockpit = ok(&mut pilot, json!({"cmd": "cockpit"}))["data"].clone();
    let (speed, cap) = (cockpit["speed_m_s"].as_f64().unwrap(), cockpit["grav_cap_m_s"].as_f64().unwrap());
    assert!(speed <= cap * 1.1 + 1.0, "speed {speed} cap {cap}");
    assert!(speed > 0.5 * cap, "speed {speed} cap {cap}");
}

#[test]
fn ship_presets_depart() {
    for ship in ["scout", "capital"] {
        let mut pilot = Pilot::default();
        let (climb, charge, _) = departure(&mut pilot, ship);
        assert!(climb > 0.0 && charge >= 0.0, "{ship}");
        let jumped = send(&mut pilot, json!({"cmd": "jump"}));
        assert_eq!(jumped["ok"], true, "{ship}: {jumped}");
    }
}

#[test]
fn diving_at_a_planet_drops_out_at_its_tidal_limit() {
    // Exploratory finding E3: at 20 c a ship moves 100,000 km per tick and used to plough into the planet.
    let mut pilot = Pilot::default();
    ok(&mut pilot, json!({"cmd": "load", "scenario": "inner-system"}));
    ok(&mut pilot, json!({"cmd": "select", "target": "Earth-like planet"}));
    ok(&mut pilot, json!({"cmd": "point_at"}));
    ok(&mut pilot, json!({"cmd": "drive", "mode": "grav"}));
    ok(&mut pilot, json!({"cmd": "throttle", "value": 1}));
    let dive = ok(&mut pilot, json!({"cmd": "advance", "until": "grav_dropout", "limit_ticks": 36_000}));
    assert_eq!(dive["data"]["stop"], "event");
    let cockpit = ok(&mut pilot, json!({"cmd": "cockpit"}))["data"].clone();
    assert!(cockpit["crashed"].is_null());
    let distance = cockpit["target"]["distance_m"].as_f64().unwrap();
    assert!((distance / 6.3781e6 - 2.5).abs() < 0.05, "stopped {distance} m from the centre");
    assert!(cockpit["speed_m_s"].as_f64().unwrap() < 1.0);
}

#[test]
fn block_messages_name_the_star_that_blocks() {
    // Exploratory finding E1: near a close-in planet the star, not the planet, blocks the jump.
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/fixtures/generated/triple.json");
    let mut pilot = Pilot::default();
    ok(&mut pilot, json!({"cmd": "load", "scenario": "orbit", "pack_path": path, "ship": "capital"}));
    let jump = ok(&mut pilot, json!({"cmd": "cockpit"}))["data"]["jump"].clone();
    assert_eq!(jump["block_body"], "M dwarf C");
    assert!(jump["block_reason"].as_str().unwrap().contains("au farther out from it"), "{jump}");
}

#[test]
fn finding_recordings_replay_exactly() {
    // Exploratory findings from milestone 6.3 (prototype/flight/recordings/findings) replay to their hashes.
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/../../prototype/flight/recordings/findings");
    for name in ["e1_block_names_star", "e3_dive_drops_out", "e4_braking", "e7_triple_frame"] {
        let text = std::fs::read_to_string(format!("{dir}/{name}.json")).unwrap();
        let recording: Value = serde_json::from_str(&text).unwrap();
        let mut pilot = Pilot::default();
        let replayed = ok(&mut pilot, json!({"cmd": "replay", "recording": recording}));
        assert_eq!(replayed["data"]["hash"], recording["final_hash"], "{name}");
    }
}
