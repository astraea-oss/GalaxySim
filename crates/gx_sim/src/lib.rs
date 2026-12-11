//! Galaxy Sim flight simulation (Phase 6). `Pilot` is the JSON command interface shared by the
//! terminal pilot and the Godot extension: one request in, one reply out, time paused in between.

pub mod constants;
pub mod session;
pub mod ship;

use constants::CONSTANTS_VERSION;
use gx_core::Vec3;
use gx_core::units::{AU, R_EARTH};
use serde_json::{Value, json};
pub use session::{Pack, Rejection, Session};
pub use ship::ShipConfig;

pub const SOL_PACK: &str = include_str!("../fixtures/sol_pack.json");
pub const BINARY_PACK: &str = include_str!("../fixtures/binary_pack.json");
pub const SCENARIOS: [(&str, &str); 6] = [
    ("orbit", "Generated pack (pack_path): a circular orbit around 'body' (default: the first planet; with no planets, the jump arrival point) at 'altitude_m' (default: one body radius)"),
    ("arrival", "Generated pack (pack_path): where a jump into the pack's start system would arrive"),
    ("earth-departure", "400 km above an Earth-like planet, in orbit; a red dwarf 4.24 ly away is the outbound destination"),
    ("inner-system", "1 au from a Sun-like star, 90° from the Earth-like planet, at rest; the Jupiter-like planet is at 5.2 au"),
    ("binary-midpoint", "1 au from the centre of an equal binary (two Suns 1 au apart), on the perpendicular through the midpoint"),
    ("deep-space", "Far outside the Sun-like system (2,000 au), at rest: only the conventional drive and the jump work here"),
];

fn reject(code: &'static str, message: impl Into<String>) -> Rejection {
    Rejection { code, message: message.into() }
}

fn read_vec(value: Option<&Value>) -> Result<Option<Vec3>, Rejection> {
    let Some(value) = value else { return Ok(None) };
    let items = value.as_array().filter(|a| a.len() == 3)
        .ok_or_else(|| reject("bad_value", "vectors are three numbers"))?;
    let v: Option<Vec<f64>> = items.iter().map(Value::as_f64).collect();
    let v = v.ok_or_else(|| reject("bad_value", "vectors are three numbers"))?;
    let v = Vec3::new(v[0], v[1], v[2]);
    if !v.is_finite() {
        return Err(reject("bad_value", "vectors must be finite"));
    }
    Ok(Some(v))
}

fn pack_for(scenario: &str) -> Result<Pack, Rejection> {
    let text = match scenario {
        "earth-departure" | "inner-system" | "deep-space" => SOL_PACK,
        "orbit" | "arrival" => return Err(reject("bad_value", "this scenario needs 'pack_path'")),
        "binary-midpoint" => BINARY_PACK,
        _ => return Err(reject("unknown_scenario", format!("Unknown scenario '{scenario}'; see help"))),
    };
    serde_json::from_str(text).map_err(|e| reject("bad_pack", e.to_string()))
}

fn ship_from(value: Option<&Value>) -> Result<ShipConfig, Rejection> {
    match value {
        None => Ok(ShipConfig::preset("reference").unwrap()),
        Some(Value::String(name)) => ShipConfig::preset(name)
            .ok_or_else(|| reject("unknown_ship", format!("Unknown ship preset '{name}' (scout, reference, capital)"))),
        Some(object) => serde_json::from_value(object.clone()).map_err(|e| reject("bad_ship", e.to_string())),
    }
}

/// Build a session for a load command (also used to replay recordings).
pub fn load_session(command: &Value, pack: Option<Pack>) -> Result<Session, Rejection> {
    let scenario = command.get("scenario").and_then(Value::as_str).unwrap_or("earth-departure");
    let pack = match (pack, command.get("pack_path").and_then(Value::as_str)) {
        (Some(pack), _) => pack,
        (None, Some(path)) => {
            let text = std::fs::read_to_string(path).map_err(|e| reject("io", format!("{path}: {e}")))?;
            serde_json::from_str(&text).map_err(|e| reject("bad_pack", e.to_string()))?
        }
        (None, None) => pack_for(scenario)?,
    };
    let ship = ship_from(command.get("ship"))?;
    let mut session = Session::new(pack, ship, command.clone())?;
    if let Some(tick) = command.get("tick") {
        session.tick = tick.as_u64().ok_or_else(|| reject("bad_value", "'tick' must be a whole number"))?;
    }
    session.set_recording(false);
    let time = session.time();
    let snap = session.system().snapshot(time);
    let (mut position, mut velocity, mut heading) = (Vec3::ZERO, Vec3::ZERO, Vec3::new(1.0, 0.0, 0.0));
    match scenario {
        "earth-departure" => {
            let earth = session.body_index("b").unwrap();
            let r = R_EARTH + 400e3;
            let gm = session.system().bodies[earth].gm;
            position = snap.positions[earth] + Vec3::new(r, 0.0, 0.0);
            velocity = snap.velocities[earth] + Vec3::new(0.0, (gm / r).sqrt(), 0.0);
        }
        "inner-system" => {
            let earth = snap.positions[session.body_index("b").unwrap()] - snap.positions[0];
            let side = Vec3::new(-earth.y, earth.x, 0.0).normalized();
            position = snap.positions[0] + side * AU;
            velocity = snap.velocities[0];
            heading = (snap.positions[session.body_index("c").unwrap()] - position).normalized();
        }
        "binary-midpoint" => {
            position = Vec3::new(0.0, -AU, 0.0);
            heading = Vec3::new(0.0, 1.0, 0.0);
        }
        "deep-space" => {
            position = snap.positions[0] + Vec3::new(2_000.0 * AU, 0.0, 0.0);
            velocity = snap.velocities[0];
        }
        "orbit" if command.get("body").is_none() && session.system().record.planets.is_empty() => {
            // No planets: start where a jump would arrive rather than skimming a star.
            (position, velocity) = session.arrival(session.current)
                .ok_or_else(|| reject("jump_no_arrival", "No safe arrival point in this system"))?;
        }
        "orbit" => {
            let body = match command.get("body").and_then(Value::as_str) {
                Some(id) => session.body_index(id).ok_or_else(|| reject("unknown_target", format!("No body '{id}'")))?,
                None => session.system().star_count(),
            };
            let radius = session.system().bodies[body].radius_m;
            let altitude = match command.get("altitude_m") {
                Some(v) => v.as_f64().filter(|a| a.is_finite() && *a > 0.0)
                    .ok_or_else(|| reject("bad_value", "'altitude_m' must be positive"))?,
                None => radius,
            };
            let r = radius + altitude;
            let gm = session.system().bodies[body].gm;
            position = snap.positions[body] + Vec3::new(r, 0.0, 0.0);
            velocity = snap.velocities[body] + Vec3::new(0.0, (gm / r).sqrt(), 0.0);
        }
        "arrival" => {
            (position, velocity) = session.arrival(session.current)
                .ok_or_else(|| reject("jump_no_arrival", "No safe arrival point in this system"))?;
        }
        _ => {}
    }
    position = read_vec(command.get("position_m"))?.unwrap_or(position);
    velocity = read_vec(command.get("velocity_m_s"))?.unwrap_or(velocity);
    heading = read_vec(command.get("heading"))?.filter(|h| h.length() > 0.0).unwrap_or(heading);
    session.refresh_snapshot();
    session.place(position, velocity, heading);
    session.set_recording(true);
    Ok(session)
}

/// Rebuild a session from a recording, replaying its inputs up to `to_tick` (default: the end).
pub fn replay(recording: &Value, to_tick: Option<u64>) -> Result<Session, Rejection> {
    if recording.get("schema").and_then(Value::as_str) != Some(session::RECORDING_SCHEMA) {
        return Err(reject("bad_recording", "not a flight recording"));
    }
    if recording.get("constants_version").and_then(Value::as_u64) != Some(CONSTANTS_VERSION as u64) {
        return Err(reject("bad_recording", "the recording used other drive constants"));
    }
    let pack: Pack = serde_json::from_value(recording["pack"].clone()).map_err(|e| reject("bad_recording", e.to_string()))?;
    let mut scenario = recording["scenario"].clone();
    scenario["ship"] = recording["ship"].clone();
    let mut session = load_session(&scenario, Some(pack))?;
    let end = to_tick.or_else(|| recording.get("final_tick").and_then(Value::as_u64)).unwrap_or(session.tick);
    for item in recording["inputs"].as_array().into_iter().flatten() {
        let tick = item[0].as_u64().ok_or_else(|| reject("bad_recording", "input without a tick"))?;
        if tick > end {
            break;
        }
        while session.tick < tick {
            session.step();
        }
        session.apply(&item[1]).map_err(|e| reject("bad_recording", format!("input at tick {tick} failed: {}", e.message)))?;
    }
    while session.tick < end {
        session.step();
    }
    session.take_events();
    Ok(session)
}

pub fn help() -> Value {
    json!({
        "about": "Galaxy Sim headless pilot: one JSON request per line, one reply per line. Time is paused between requests.",
        "units": "SI: metres, seconds, m/s, MJ and MW. Distances between systems in light years (ly).",
        "tick": "60 ticks per simulated second",
        "scenarios": SCENARIOS.iter().map(|(name, about)| json!({"name": name, "about": about})).collect::<Vec<_>>(),
        "ships": ["scout", "reference", "capital"],
        "commands": {
            "load": "{scenario, ship (preset or object), position_m?, velocity_m_s?, heading?, tick?}",
            "reset": "reload the current scenario",
            "targets": "bodies here and reachable systems",
            "select": "{target}: a body or system id or name",
            "point_at / point_away": "{target?} (default: the selected target)",
            "heading": "{vector}",
            "throttle": "{value 0..1}",
            "drive": "{mode: conventional | grav}",
            "charge_rate": "{value 0..1}: share of the jump drive's charging power",
            "jump": "jump to the selected system when charged",
            "cockpit": "what the pilot sees",
            "debug": "g, T, S, C, W and thresholds",
            "advance": "{ticks} | {seconds} | {until: event, limit_ticks, distance_m?}",
            "events": "collision, grav_available, grav_lost, grav_dropout, jump_blocked, jump_permitted, spool_ready, systems_offline, systems_restored, closest_approach, jumped, within (needs distance_m)",
            "record": "{path?}: the recording so far (written to path if given)",
            "replay": "{path | recording, to_tick?}: rebuild a session from a recording",
            "state_hash": "hash of the state that determines the next tick",
            "field_map": "{half_extent_m, size?, centre? (body)}: grav-engine fraction, jump block and bodies on a grid",
        },
        "example": [
            {"cmd": "load", "scenario": "earth-departure", "ship": "reference"},
            {"cmd": "select", "target": "Red dwarf"},
            {"cmd": "jump"},
            {"cmd": "point_away", "target": "Earth-like planet"},
            {"cmd": "throttle", "value": 1},
            {"cmd": "advance", "until": "grav_available", "limit_ticks": 36000},
            {"cmd": "drive", "mode": "grav"},
            {"cmd": "advance", "until": "spool_ready", "limit_ticks": 36000},
            {"cmd": "jump"},
        ],
    })
}

/// The command interpreter.
#[derive(Default)]
pub struct Pilot {
    pub session: Option<Session>,
}

impl Pilot {
    pub fn handle_line(&mut self, line: &str) -> String {
        let reply = match serde_json::from_str::<Value>(line) {
            Ok(command) => self.handle(&command),
            Err(e) => json!({"ok": false, "error": {"code": "bad_json", "message": e.to_string()}}),
        };
        serde_json::to_string(&reply).unwrap()
    }

    pub fn handle(&mut self, command: &Value) -> Value {
        let mut reply = match self.dispatch(command) {
            Ok(data) => json!({"ok": true, "data": data}),
            Err(e) => json!({"ok": false, "error": {"code": e.code, "message": e.message}}),
        };
        if let Some(session) = self.session.as_mut() {
            reply["tick"] = json!(session.tick);
            reply["time_s"] = json!(session.time());
            reply["events"] = json!(session.take_events());
        }
        reply
    }

    fn session(&mut self) -> Result<&mut Session, Rejection> {
        self.session.as_mut().ok_or_else(|| reject("no_session", "Load a scenario first (see help)"))
    }

    fn dispatch(&mut self, command: &Value) -> Result<Value, Rejection> {
        let name = command.get("cmd").and_then(Value::as_str).ok_or_else(|| reject("bad_command", "requests need a 'cmd'"))?;
        match name {
            "help" => Ok(help()),
            "load" => {
                self.session = Some(load_session(command, None)?);
                Ok(self.session.as_ref().unwrap().cockpit())
            }
            "reset" => {
                let scenario = self.session()?.scenario.clone();
                self.session = Some(load_session(&scenario, None)?);
                Ok(self.session.as_ref().unwrap().cockpit())
            }
            "cockpit" => Ok(self.session()?.cockpit()),
            "debug" => Ok(self.session()?.debug()),
            "targets" => Ok(self.session()?.targets()),
            "state_hash" => Ok(json!({"hash": self.session()?.state_hash()})),
            "field_map" => {
                let session = self.session()?;
                let centre = match command.get("centre").and_then(Value::as_str) {
                    Some(id) => {
                        let k = session.body_index(id).ok_or_else(|| reject("unknown_target", format!("No body '{id}'")))?;
                        session.snapshot().positions[k]
                    }
                    None => session.state.position,
                };
                let half = command.get("half_extent_m").and_then(Value::as_f64).filter(|h| *h > 0.0 && h.is_finite())
                    .ok_or_else(|| reject("bad_value", "'half_extent_m' must be positive"))?;
                let size = command.get("size").and_then(Value::as_u64).unwrap_or(101).clamp(8, 400) as usize;
                Ok(session.field_map(centre, half, size))
            }
            "advance" => self.session()?.advance(command),
            "record" => {
                let recording = self.session()?.recording();
                if let Some(path) = command.get("path").and_then(Value::as_str) {
                    std::fs::write(path, serde_json::to_string_pretty(&recording).unwrap())
                        .map_err(|e| reject("io", e.to_string()))?;
                    Ok(json!({"path": path, "final_hash": recording["final_hash"]}))
                } else {
                    Ok(recording)
                }
            }
            "replay" => {
                let recording = match (command.get("recording"), command.get("path").and_then(Value::as_str)) {
                    (Some(r), _) => r.clone(),
                    (None, Some(path)) => serde_json::from_str(&std::fs::read_to_string(path).map_err(|e| reject("io", e.to_string()))?)
                        .map_err(|e| reject("bad_recording", e.to_string()))?,
                    _ => return Err(reject("bad_value", "replay needs 'path' or 'recording'")),
                };
                let session = replay(&recording, command.get("to_tick").and_then(Value::as_u64))?;
                let hash = session.state_hash();
                self.session = Some(session);
                Ok(json!({"hash": hash}))
            }
            _ => self.session()?.apply(command),
        }
    }
}
