//! One pilot's flight: a pack of systems, a ship, fixed ticks and the JSON command interface shared
//! by the terminal pilot (`gx_cli`) and Godot (`gx_gd`).

use crate::constants::*;
use crate::ship::{ShipConfig, exclusion_radius, grav_cap, well_penalty};
use gx_core::hash::blake2b_16;
use gx_core::units::{AU, LY, PC};
use gx_core::{PyValue, Stream, Vec3, stream_key};
use gx_field::{Field, Kind, Snapshot, System, SystemRecord};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

pub const PACK_SCHEMA: &str = "flight pack v1";
pub const RECORDING_SCHEMA: &str = "flight recording v1";
pub const SIM_VERSION: &str = env!("CARGO_PKG_VERSION");

#[derive(Clone, Debug, Deserialize, Serialize)]
pub struct Pack {
    pub schema: String,
    #[serde(default = "default_seed")]
    pub seed: u64,
    pub start: String,
    pub systems: Vec<SystemRecord>,
}

fn default_seed() -> u64 {
    42
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Drive {
    Conventional,
    Grav,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Target {
    Body(usize),
    System(usize),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Pointing {
    Fixed,
    At(Target),
    Away(Target),
}

/// Everything that affects the next tick (hashed for replays).
#[derive(Clone, Debug)]
pub struct ShipState {
    pub position: Vec3,
    /// Newtonian velocity (thrust and gravity), barycentric.
    pub v_normal: Vec3,
    /// Inertialess grav-engine velocity (the ship rides its local frame body while engaged).
    pub v_field: Vec3,
    pub heading: Vec3,
    pub pointing: Pointing,
    pub throttle: f64,
    pub drive: Drive,
    pub charge_rate: f64,
    pub stored_mj: f64,
    pub target: Option<Target>,
    pub crashed: Option<String>,
    // Event latches (part of the state so replays reproduce events).
    pub grav_available: bool,
    pub blocked: bool,
    pub spool_ready: bool,
    pub systems_offline: bool,
    pub previous_distance: Option<f64>,
    pub approaching: bool,
}

#[derive(Clone, Debug, Serialize)]
pub struct Event {
    pub tick: u64,
    pub kind: String,
    pub message: String,
}

pub struct Session {
    pub pack: Pack,
    pub systems: Vec<System>,
    pub current: usize,
    pub ship: ShipConfig,
    pub state: ShipState,
    pub tick: u64,
    pub scenario: Value,
    inputs: Vec<(u64, Value)>,
    pending: Vec<Event>,
    snapshot: Snapshot,
    recording_active: bool,
}

#[derive(Debug)]
pub struct Rejection {
    pub code: &'static str,
    pub message: String,
}

fn reject(code: &'static str, message: impl Into<String>) -> Rejection {
    Rejection { code, message: message.into() }
}

fn vec_json(v: Vec3) -> Value {
    json!([v.x, v.y, v.z])
}

fn read_vec(value: &Value) -> Option<Vec3> {
    let items = value.as_array()?;
    if items.len() != 3 {
        return None;
    }
    let v = Vec3::new(items[0].as_f64()?, items[1].as_f64()?, items[2].as_f64()?);
    v.is_finite().then_some(v)
}

fn distance_label(m: f64) -> String {
    if m >= 0.01 * AU {
        format!("{:.3} au", m / AU)
    } else if m >= 1e4 {
        format!("{:.0} km", m / 1e3)
    } else {
        format!("{m:.0} m")
    }
}

/// Rotate `from` toward `to` by at most `max_angle` radians.
fn turn_toward(from: Vec3, to: Vec3, max_angle: f64) -> Vec3 {
    let to = to.normalized();
    if to == Vec3::ZERO {
        return from;
    }
    let cos = from.dot(to).clamp(-1.0, 1.0);
    let angle = libm::acos(cos);
    if angle <= max_angle {
        return to;
    }
    let mut axis = from.cross(to).normalized();
    if axis == Vec3::ZERO {
        axis = if libm::fabs(from.z) < 0.9 { from.cross(Vec3::new(0.0, 0.0, 1.0)).normalized() }
               else { from.cross(Vec3::new(1.0, 0.0, 0.0)).normalized() };
    }
    let (s, c) = (libm::sin(max_angle), libm::cos(max_angle));
    (from * c + axis.cross(from) * s + axis * (axis.dot(from) * (1.0 - c))).normalized()
}

/// Fraction along a segment (relative to a sphere centre) where it first enters the sphere.
fn segment_entry(start: Vec3, end: Vec3, radius: f64) -> Option<f64> {
    let d = end - start;
    let a = d.length_squared();
    let b = 2.0 * start.dot(d);
    let c = start.length_squared() - radius * radius;
    if c <= 0.0 {
        return Some(0.0);
    }
    if a == 0.0 {
        return None;
    }
    let disc = b * b - 4.0 * a * c;
    if disc < 0.0 {
        return None;
    }
    let s = (-b - libm::sqrt(disc)) / (2.0 * a);
    (0.0..=1.0).contains(&s).then_some(s)
}

impl Session {
    pub fn new(pack: Pack, ship: ShipConfig, scenario: Value) -> Result<Session, Rejection> {
        if pack.schema != PACK_SCHEMA {
            return Err(reject("bad_pack", format!("unsupported pack schema '{}'", pack.schema)));
        }
        ship.validate().map_err(|e| reject("bad_ship", e))?;
        let mut systems = Vec::new();
        for record in &pack.systems {
            systems.push(System::load(record.clone()).map_err(|e| reject("bad_system", e.to_string()))?);
        }
        let current = pack.systems.iter().position(|s| s.id == pack.start)
            .ok_or_else(|| reject("bad_pack", "the pack's start system is missing"))?;
        let state = ShipState {
            position: Vec3::ZERO, v_normal: Vec3::ZERO, v_field: Vec3::ZERO, heading: Vec3::new(1.0, 0.0, 0.0),
            pointing: Pointing::Fixed, throttle: 0.0, drive: Drive::Conventional, charge_rate: 1.0, stored_mj: 0.0,
            target: None, crashed: None, grav_available: false, blocked: false, spool_ready: false,
            systems_offline: false, previous_distance: None, approaching: false,
        };
        let snapshot = systems[current].snapshot(0.0);
        Ok(Session { pack, systems, current, ship, state, tick: 0, scenario, inputs: Vec::new(), pending: Vec::new(),
                     snapshot, recording_active: true })
    }

    pub fn time(&self) -> f64 {
        self.tick as f64 * DT
    }

    /// Add a jump destination to the pack (a galaxy that grows as the ship explores). Existing
    /// systems keep their indices, so targets and replays are unaffected. Returns the new index.
    pub fn add_system(&mut self, record: SystemRecord) -> Result<usize, Rejection> {
        if self.pack.systems.iter().any(|s| s.id == record.id) {
            return Err(reject("bad_pack", format!("system {} is already in the pack", record.id)));
        }
        self.systems.push(System::load(record.clone()).map_err(|e| reject("bad_system", e.to_string()))?);
        self.pack.systems.push(record);
        Ok(self.systems.len() - 1)
    }

    pub fn system(&self) -> &System {
        &self.systems[self.current]
    }

    pub fn snapshot(&self) -> &Snapshot {
        &self.snapshot
    }

    /// Recompute the body positions for the current tick (after changing the tick directly).
    pub fn refresh_snapshot(&mut self) {
        self.snapshot = self.system().snapshot(self.time());
    }

    pub fn field_here(&self) -> Field {
        self.system().field(&self.snapshot, self.state.position)
    }

    fn event(&mut self, kind: &str, message: String) {
        self.pending.push(Event { tick: self.tick, kind: kind.into(), message });
    }

    pub fn take_events(&mut self) -> Vec<Event> {
        std::mem::take(&mut self.pending)
    }

    /// Place the ship (scenario setup) and refresh the event latches without emitting events.
    pub fn place(&mut self, position: Vec3, velocity: Vec3, heading: Vec3) {
        self.state.position = position;
        self.state.v_normal = velocity;
        self.state.v_field = Vec3::ZERO;
        self.state.heading = heading.normalized();
        let field = self.field_here();
        self.state.grav_available = grav_cap(&self.ship, field.g, field.tidal).0 > 0.0;
        self.state.blocked = field.g >= self.ship.g_block();
    }

    pub fn body_index(&self, id: &str) -> Option<usize> {
        self.system().bodies.iter().position(|b| b.id == id || b.name == id)
    }

    pub fn system_index(&self, id: &str) -> Option<usize> {
        self.pack.systems.iter().position(|s| s.id == id || s.name == id)
    }

    /// Distance to another system in light years.
    pub fn system_distance_ly(&self, index: usize) -> f64 {
        let a = Vec3::from_array(self.pack.systems[self.current].position_pc);
        let b = Vec3::from_array(self.pack.systems[index].position_pc);
        (b - a).length() * PC / LY
    }

    fn target_direction(&self, target: Target) -> Vec3 {
        match target {
            Target::Body(k) => (self.snapshot.positions[k] - self.state.position).normalized(),
            Target::System(j) => {
                let a = Vec3::from_array(self.pack.systems[self.current].position_pc);
                (Vec3::from_array(self.pack.systems[j].position_pc) - a).normalized()
            }
        }
    }

    // --- Tick ------------------------------------------------------------------------------

    pub fn step(&mut self) {
        if self.state.crashed.is_some() {
            self.tick += 1;
            self.snapshot = self.system().snapshot(self.time());
            return;
        }
        let snap0 = self.snapshot.clone();
        let snap1 = self.system().snapshot((self.tick + 1) as f64 * DT);
        let field = self.system().field(&snap0, self.state.position);

        // Heading follows the pilot's pointing at a limited turn rate.
        let desired = match self.state.pointing {
            Pointing::Fixed => self.state.heading,
            Pointing::At(t) => self.target_direction(t),
            Pointing::Away(t) => -self.target_direction(t),
        };
        self.state.heading = turn_toward(self.state.heading, desired, TURN_RATE_DEG_S.to_radians() * DT);

        // Drives.
        let (cap, _, _) = grav_cap(&self.ship, field.g, field.tidal);
        let engaged = self.state.drive == Drive::Grav && cap > 0.0;
        if engaged {
            // The field holds the ship in its local frame (Hill sphere body): no Newtonian drift.
            self.state.v_normal = snap0.velocities[self.system().frame_body(&snap0, self.state.position)];
        } else {
            self.state.v_normal += field.acceleration * DT;
            if self.state.drive == Drive::Conventional {
                self.state.v_normal += self.state.heading * (self.ship.thrust_acceleration() * self.state.throttle * DT);
            }
        }
        let wanted = if engaged { self.state.heading * (cap * self.state.throttle) } else { Vec3::ZERO };
        let slowing = wanted.length() < self.state.v_field.length();
        let response = 1.0 - libm::exp(-DT / if slowing { FIELD_BRAKE_S } else { FIELD_RESPONSE_S });
        self.state.v_field += (wanted - self.state.v_field) * response;

        // Move, sweeping against every body and the jump-blocked spheres.
        let start = self.state.position;
        let end = start + (self.state.v_normal + self.state.v_field) * DT;
        let g_block = self.ship.g_block();
        let mut hit: Option<(f64, usize)> = None;
        let mut crossed_block = false;
        // Grav flight drops out at the edge of a body's tidal exclusion instead of crossing it.
        let mut dropout: Option<(f64, usize)> = None;
        if self.state.v_field.length() > 0.0 {
            for (k, body) in self.system().bodies.iter().enumerate() {
                let rel0 = start - snap0.positions[k];
                let rel1 = end - snap1.positions[k];
                let limit = exclusion_radius(&self.ship, body.gm).max(body.radius_m);
                if let Some(s) = segment_entry(rel0, rel1, limit) {
                    if s > 0.0 && dropout.is_none_or(|(best, _)| s < best) {
                        dropout = Some((s, k));
                    }
                }
            }
        }
        let end = match dropout {
            Some((s, _)) => start + (end - start) * s,
            None => end,
        };
        for (k, body) in self.system().bodies.iter().enumerate() {
            let rel0 = start - snap0.positions[k];
            let rel1 = end - snap1.positions[k];
            if let Some(s) = segment_entry(rel0, rel1, body.radius_m) {
                if hit.is_none_or(|(best, _)| s < best) {
                    hit = Some((s, k));
                }
            }
            let block_radius = libm::sqrt(body.gm / g_block);
            if segment_entry(rel0, rel1, block_radius).is_some() {
                crossed_block = true;
            }
        }
        self.tick += 1;
        self.snapshot = snap1;
        if let Some((s, k)) = hit {
            let rel0 = start - snap0.positions[k];
            let rel1 = end - self.snapshot.positions[k];
            let rel = rel0 + (rel1 - rel0) * s;
            let name = self.system().bodies[k].name.clone();
            self.state.position = self.snapshot.positions[k] + rel;
            self.state.v_normal = self.snapshot.velocities[k];
            self.state.v_field = Vec3::ZERO;
            self.state.throttle = 0.0;
            self.state.crashed = Some(name.clone());
            self.event("collision", format!("Collided with {name}"));
            return;
        }
        self.state.position = end;
        if let Some((_, k)) = dropout {
            let body = &self.system().bodies[k];
            let (name, limit) = (body.name.clone(), exclusion_radius(&self.ship, body.gm).max(body.radius_m));
            self.state.v_field = Vec3::ZERO;
            self.state.v_normal = self.snapshot.velocities[k];
            self.event("grav_dropout", format!("Dropped out of grav flight at {name}'s tidal limit ({} from its centre): \
                                                switch to conventional thrust or turn away to re-engage", distance_label(limit)));
        }
        self.after_move(crossed_block);
    }

    fn after_move(&mut self, crossed_block: bool) {
        let field = self.field_here();
        let (cap, _, _) = grav_cap(&self.ship, field.g, field.tidal);
        let available = cap > 0.0;
        if available != self.state.grav_available {
            self.state.grav_available = available;
            if available {
                self.event("grav_available", "The grav engine can engage here".into());
            } else {
                self.event("grav_lost", "The grav engine has nothing to push on here".into());
            }
        }
        let blocked = field.g >= self.ship.g_block() || crossed_block;
        if blocked && !self.state.blocked {
            let lost = self.state.stored_mj > 0.0;
            self.event("jump_blocked", format!("Too close to {}'s gravity to jump{}", self.system().bodies[field.dominant].name,
                                               if lost { "; the stored jump charge collapsed" } else { "" }));
        } else if !blocked && self.state.blocked {
            self.event("jump_permitted", "Clear of the gravity well: the jump drive can charge".into());
        }
        self.state.blocked = blocked;
        if blocked {
            self.state.stored_mj = 0.0;
            self.state.spool_ready = false;
        }

        // Jump charging toward the selected system.
        let mut draw = 0.0;
        if let Some(Target::System(j)) = self.state.target {
            if !blocked && self.state.charge_rate > 0.0 {
                draw = self.state.charge_rate * self.ship.max_charge_mw();
                let stored = self.state.stored_mj + draw * DT / well_penalty(field.g);
                self.state.stored_mj = stored.min(self.ship.jump_capacity_mj());
                if self.state.stored_mj >= self.ship.jump_capacity_mj() {
                    draw = 0.0; // full: nothing left to charge
                }
            }
            let need = self.ship.jump_energy_mj(self.system_distance_ly(j));
            let ready = !blocked && need <= self.state.stored_mj;
            if ready && !self.state.spool_ready {
                let name = self.pack.systems[j].name.clone();
                self.event("spool_ready", format!("Jump drive charged for {name}"));
            }
            self.state.spool_ready = ready;
        }
        let spare = self.ship.reactor_mw - draw;
        let offline = spare + 1e-9 < self.ship.systems_mw;
        if offline != self.state.systems_offline {
            self.state.systems_offline = offline;
            if offline {
                self.event("systems_offline", "Jump charging is drawing power from other systems".into());
            } else {
                self.event("systems_restored", "Other systems have full power again".into());
            }
        }

        // Closest approach to a selected body.
        if let Some(Target::Body(k)) = self.state.target {
            let distance = (self.snapshot.positions[k] - self.state.position).length();
            if let Some(previous) = self.state.previous_distance {
                let approaching = distance < previous;
                if self.state.approaching && !approaching {
                    let name = self.system().bodies[k].name.clone();
                    self.event("closest_approach", format!("Closest approach to {name}: {}", distance_label(previous)));
                }
                self.state.approaching = approaching;
            }
            self.state.previous_distance = Some(distance);
        }
    }

    // --- Jump ---------------------------------------------------------------------------------

    /// The body that blocks the jump and how far to climb from it: of the bodies whose own block sphere
    /// (G·M/r² ≥ the ship's threshold) contains the ship, the one that needs the longest climb.
    fn block_info(&self, field: &Field) -> (usize, String) {
        let g_block = self.ship.g_block();
        let mut best: Option<(f64, usize)> = None;
        for (k, body) in self.system().bodies.iter().enumerate() {
            let here = (self.snapshot.positions[k] - self.state.position).length();
            let climb = libm::sqrt(body.gm / g_block) - here;
            if climb > 0.0 && best.is_none_or(|(b, _)| climb > b) {
                best = Some((climb, k));
            }
        }
        match best {
            Some((climb, k)) => (k, format!("Too close to {}'s gravity: climb about {} farther out from it",
                                            self.system().bodies[k].name, distance_label(climb))),
            None => (field.dominant, format!("Too deep in this system's combined gravity to jump (near {})",
                                             self.system().bodies[field.dominant].name)),
        }
    }

    fn block_reason(&self, field: &Field) -> String {
        self.block_info(field).1
    }

    pub fn arrival(&self, destination: usize) -> Option<(Vec3, Vec3)> {
        let system = &self.systems[destination];
        let snap = system.snapshot(self.time());
        let stars: Vec<usize> = (0..system.star_count()).collect();
        let (centre, _) = system.host_state(&snap, &stars);
        let gm_stars: f64 = stars.iter().map(|&k| system.bodies[k].gm).sum();
        let g_block = self.ship.g_block();
        let key = stream_key(self.pack.seed,
                             &PyValue::Tuple(vec![PyValue::Str(system.record.id.clone()), PyValue::Int(self.tick as i64)]),
                             b"jump arrival");
        let offset = Stream::new(key).next_f64() * 2.0 * core::f64::consts::PI;
        let mut radius = ARRIVAL_FIRST_RING * libm::sqrt(gm_stars / g_block);
        for _ in 0..ARRIVAL_RINGS {
            for k in 0..ARRIVAL_DIRECTIONS {
                let angle = offset + 2.0 * core::f64::consts::PI * k as f64 / ARRIVAL_DIRECTIONS as f64;
                let point = centre + Vec3::new(libm::cos(angle), libm::sin(angle), 0.0) * radius;
                let field = system.field(&snap, point);
                let clear = system.bodies.iter().enumerate()
                    .all(|(b, body)| (snap.positions[b] - point).length() > 1.1 * body.radius_m);
                if clear && field.g < g_block {
                    return Some((point, snap.velocities[system.frame_body(&snap, point)]));
                }
            }
            radius *= ARRIVAL_RING_GROWTH;
        }
        None
    }

    fn jump(&mut self) -> Result<Value, Rejection> {
        if self.state.crashed.is_some() {
            return Err(reject("crashed", "The ship has crashed"));
        }
        let Some(Target::System(j)) = self.state.target else {
            return Err(reject("jump_no_target", "Select a destination system first"));
        };
        let distance = self.system_distance_ly(j);
        let name = self.pack.systems[j].name.clone();
        if distance > self.ship.jump_range_ly() {
            return Err(reject("jump_out_of_range", format!("{name} is {distance:.1} ly away; this ship reaches {:.1} ly",
                                                           self.ship.jump_range_ly())));
        }
        let field = self.field_here();
        if field.g >= self.ship.g_block() {
            return Err(reject("jump_blocked", self.block_reason(&field)));
        }
        let need = self.ship.jump_energy_mj(distance);
        if self.state.stored_mj < need {
            return Err(reject("jump_not_charged", format!("Jump charge {:.0}% for {name}; {}", 100.0 * self.state.stored_mj / need,
                                                          self.spool_eta_text(need, &field))));
        }
        let (position, velocity) = self.arrival(j)
            .ok_or_else(|| reject("jump_no_arrival", format!("No safe arrival point found at {name}")))?;
        self.state.stored_mj -= need;
        self.current = j;
        self.snapshot = self.system().snapshot(self.time());
        self.state.position = position;
        self.state.v_normal = velocity;
        self.state.v_field = Vec3::ZERO;
        self.state.target = None;
        self.state.pointing = Pointing::Fixed;
        self.state.spool_ready = false;
        self.state.previous_distance = None;
        self.state.approaching = false;
        let field = self.field_here();
        self.state.blocked = field.g >= self.ship.g_block();
        self.state.grav_available = grav_cap(&self.ship, field.g, field.tidal).0 > 0.0;
        self.event("jumped", format!("Jumped {distance:.2} ly to {name}"));
        Ok(json!({"arrived": name, "distance_ly": distance}))
    }

    fn spool_eta_seconds(&self, need: f64, field: &Field) -> Option<f64> {
        let rate = self.state.charge_rate * self.ship.max_charge_mw() / well_penalty(field.g);
        if need <= self.state.stored_mj {
            Some(0.0)
        } else if rate > 0.0 && need <= self.ship.jump_capacity_mj() {
            Some((need - self.state.stored_mj) / rate)
        } else {
            None
        }
    }

    fn spool_eta_text(&self, need: f64, field: &Field) -> String {
        match self.spool_eta_seconds(need, field) {
            Some(s) => format!("about {s:.0} s more at the current charge rate"),
            None => "it cannot charge at the current rate".into(),
        }
    }

    // --- Readouts -----------------------------------------------------------------------------

    pub fn cockpit(&self) -> Value {
        let field = self.field_here();
        let (cap, _, _) = grav_cap(&self.ship, field.g, field.tidal);
        let dominant = &self.system().bodies[field.dominant];
        let frame_velocity = self.snapshot.velocities[self.system().frame_body(&self.snapshot, self.state.position)];
        let velocity = self.state.v_normal + self.state.v_field;
        let mut out = json!({
            "system": self.pack.systems[self.current].name,
            "position_m": vec_json(self.state.position),
            "near": dominant.name,
            "distance_to_near_m": (self.snapshot.positions[field.dominant] - self.state.position).length(),
            "speed_m_s": (velocity - frame_velocity).length(),
            "speed_c": (velocity - frame_velocity).length() / gx_core::units::C,
            "drive": match self.state.drive { Drive::Conventional => "conventional", Drive::Grav => "grav" },
            "throttle": self.state.throttle,
            "grav_cap_m_s": cap,
            "heading": vec_json(self.state.heading),
            "crashed": self.state.crashed,
            "jump": {
                "range_ly": self.ship.jump_range_ly(),
                "stored_mj": self.state.stored_mj,
                "capacity_mj": self.ship.jump_capacity_mj(),
                "charge_rate": self.state.charge_rate,
                "blocked": self.state.blocked,
                "block_reason": if self.state.blocked { Value::from(self.block_reason(&field)) } else { Value::Null },
                "block_body": if self.state.blocked { Value::from(self.system().bodies[self.block_info(&field).0].name.clone()) } else { Value::Null },
                "ready": self.state.spool_ready,
            },
            "power": {
                "reactor_mw": self.ship.reactor_mw,
                "jump_draw_mw": self.jump_draw(),
                "systems_mw": self.ship.systems_mw,
                "systems_offline": self.state.systems_offline,
            },
        });
        if let Some(target) = self.state.target {
            out["target"] = self.target_json(target, &field);
        }
        out
    }

    fn jump_draw(&self) -> f64 {
        match self.state.target {
            Some(Target::System(_)) if !self.state.blocked && self.state.stored_mj < self.ship.jump_capacity_mj() =>
                self.state.charge_rate * self.ship.max_charge_mw(),
            _ => 0.0,
        }
    }

    fn target_json(&self, target: Target, field: &Field) -> Value {
        match target {
            Target::Body(k) => {
                let offset = self.snapshot.positions[k] - self.state.position;
                let relative = (self.state.v_normal + self.state.v_field) - self.snapshot.velocities[k];
                json!({"kind": "body", "name": self.system().bodies[k].name, "distance_m": offset.length(),
                       "closing_speed_m_s": relative.dot(offset.normalized())})
            }
            Target::System(j) => {
                let distance = self.system_distance_ly(j);
                let need = self.ship.jump_energy_mj(distance);
                json!({"kind": "system", "name": self.pack.systems[j].name, "distance_ly": distance,
                       "in_range": distance <= self.ship.jump_range_ly(), "energy_needed_mj": need,
                       "spool_eta_s": if self.state.blocked { None } else { self.spool_eta_seconds(need, field) }})
            }
        }
    }

    pub fn debug(&self) -> Value {
        let field = self.field_here();
        let (cap, s, c) = grav_cap(&self.ship, field.g, field.tidal);
        json!({"g_m_s2": field.g, "tidal_s2": field.tidal, "gravity_m_s2": vec_json(field.acceleration),
               "S": s, "C": c, "cap_m_s": cap, "W": well_penalty(field.g), "g_block": self.ship.g_block(),
               "g_min": G_MIN, "g_full": G_FULL, "tau": tau(), "field_length_m": self.ship.field_length_m(),
               "v_normal": vec_json(self.state.v_normal), "v_field": vec_json(self.state.v_field),
               "constants_version": CONSTANTS_VERSION})
    }

    /// A square grid in the stellar plane around `centre` for this ship: grav-engine fraction S·C,
    /// jump blocked, and inside a body. Row-major from the top-left (−x, +y) corner.
    pub fn field_map(&self, centre: Vec3, half_extent: f64, size: usize) -> Value {
        let g_block = self.ship.g_block();
        let (mut cap, mut blocked, mut inside) = (Vec::new(), Vec::new(), Vec::new());
        for row in 0..size {
            for col in 0..size {
                let u = -1.0 + 2.0 * (col as f64 + 0.5) / size as f64;
                let v = 1.0 - 2.0 * (row as f64 + 0.5) / size as f64;
                let point = centre + Vec3::new(u * half_extent, v * half_extent, 0.0);
                let field = self.system().field(&self.snapshot, point);
                let (c, _, _) = grav_cap(&self.ship, field.g, field.tidal);
                cap.push((c / E_MAX * 1000.0).round() / 1000.0);
                blocked.push((field.g >= g_block) as u8);
                inside.push(self.system().bodies.iter().enumerate()
                    .any(|(k, b)| (self.snapshot.positions[k] - point).length() < b.radius_m) as u8);
            }
        }
        let bodies: Vec<Value> = self.system().bodies.iter().enumerate().map(|(k, b)| {
            let offset = self.snapshot.positions[k] - centre;
            json!({"name": b.name, "x": offset.x / half_extent, "y": offset.y / half_extent})
        }).collect();
        json!({"system": self.pack.systems[self.current].name, "ship": self.ship.name, "half_extent_m": half_extent,
               "size": size, "cap": cap, "blocked": blocked, "inside": inside, "bodies": bodies})
    }

    pub fn targets(&self) -> Value {
        let bodies: Vec<Value> = self.system().bodies.iter().enumerate().map(|(k, b)| {
            let d = (self.snapshot.positions[k] - self.state.position).length();
            json!({"id": b.id, "name": b.name, "kind": match b.kind { Kind::Star => "star", Kind::Planet => "planet", Kind::Moon => "moon" },
                   "distance_m": d, "distance_au": d / AU})
        }).collect();
        let systems: Vec<Value> = (0..self.pack.systems.len()).filter(|&j| j != self.current).map(|j| {
            let d = self.system_distance_ly(j);
            json!({"id": self.pack.systems[j].id, "name": self.pack.systems[j].name, "distance_ly": d,
                   "in_range": d <= self.ship.jump_range_ly(), "energy_needed_mj": self.ship.jump_energy_mj(d)})
        }).collect();
        json!({"bodies": bodies, "systems": systems})
    }

    /// Canonical hash of everything that affects the next tick.
    pub fn state_hash(&self) -> String {
        let mut bytes = Vec::new();
        let mut put = |x: f64| {
            let x = if x == 0.0 { 0.0 } else { x };
            assert!(x.is_finite(), "non-finite state");
            bytes.extend_from_slice(&x.to_bits().to_be_bytes());
        };
        let s = &self.state;
        for v in [s.position, s.v_normal, s.v_field, s.heading] {
            put(v.x);
            put(v.y);
            put(v.z);
        }
        put(s.throttle);
        put(s.charge_rate);
        put(s.stored_mj);
        put(s.previous_distance.unwrap_or(-1.0));
        let mut tail = Vec::new();
        tail.extend_from_slice(&self.tick.to_be_bytes());
        tail.extend_from_slice(&(self.current as u64).to_be_bytes());
        let code = |t: Option<Target>| match t { None => 0u64, Some(Target::Body(k)) => 1 + 2 * k as u64,
                                                 Some(Target::System(j)) => 2 + 2 * j as u64 };
        tail.extend_from_slice(&code(s.target).to_be_bytes());
        let pointing = match s.pointing { Pointing::Fixed => 0, Pointing::At(t) => 1 + 4 * code(Some(t)),
                                          Pointing::Away(t) => 2 + 4 * code(Some(t)) };
        tail.extend_from_slice(&pointing.to_be_bytes());
        tail.push(matches!(s.drive, Drive::Grav) as u8);
        for flag in [s.crashed.is_some(), s.grav_available, s.blocked, s.spool_ready, s.systems_offline, s.approaching] {
            tail.push(flag as u8);
        }
        bytes.extend_from_slice(&tail);
        blake2b_16(&bytes, b"gx flight state").iter().map(|b| format!("{b:02x}")).collect()
    }

    // --- Commands -----------------------------------------------------------------------------

    fn resolve_target(&self, value: Option<&Value>) -> Result<Target, Rejection> {
        let Some(id) = value.and_then(Value::as_str) else {
            return self.state.target.ok_or_else(|| reject("no_target", "Select a target first"));
        };
        if let Some(k) = self.body_index(id) {
            return Ok(Target::Body(k));
        }
        match self.system_index(id) {
            Some(j) if j != self.current => Ok(Target::System(j)),
            _ => Err(reject("unknown_target", format!("No body or system called '{id}' here"))),
        }
    }

    fn number(command: &Value, key: &str, low: f64, high: f64) -> Result<f64, Rejection> {
        let value = command.get(key).and_then(Value::as_f64)
            .ok_or_else(|| reject("bad_value", format!("'{key}' must be a number")))?;
        if !(low..=high).contains(&value) {
            return Err(reject("bad_value", format!("'{key}' must be between {low} and {high}")));
        }
        Ok(value)
    }

    /// Apply a state-changing pilot command (recorded for replays).
    pub fn apply(&mut self, command: &Value) -> Result<Value, Rejection> {
        let name = command.get("cmd").and_then(Value::as_str).unwrap_or("");
        let result = match name {
            "select" => {
                let target = self.resolve_target(command.get("target"))?;
                if self.state.target != Some(target) {
                    self.state.previous_distance = None;
                    self.state.approaching = false;
                    self.state.spool_ready = false;
                }
                self.state.target = Some(target);
                Ok(json!({"selected": match target { Target::Body(k) => self.system().bodies[k].name.clone(),
                                                     Target::System(j) => self.pack.systems[j].name.clone() }}))
            }
            "point_at" | "point_away" => {
                let target = self.resolve_target(command.get("target"))?;
                self.state.pointing = if name == "point_at" { Pointing::At(target) } else { Pointing::Away(target) };
                Ok(json!({}))
            }
            "heading" => {
                let v = command.get("vector").and_then(read_vec).filter(|v| v.length() > 0.0)
                    .ok_or_else(|| reject("bad_value", "'vector' must be three finite numbers, not all zero"))?;
                self.state.pointing = Pointing::Fixed;
                self.state.heading = v.normalized();
                Ok(json!({}))
            }
            "throttle" => {
                self.state.throttle = Self::number(command, "value", 0.0, 1.0)?;
                Ok(json!({}))
            }
            "charge_rate" => {
                self.state.charge_rate = Self::number(command, "value", 0.0, 1.0)?;
                Ok(json!({}))
            }
            "drive" => {
                self.state.drive = match command.get("mode").and_then(Value::as_str) {
                    Some("conventional") => Drive::Conventional,
                    Some("grav") => Drive::Grav,
                    _ => return Err(reject("bad_value", "'mode' must be 'conventional' or 'grav'")),
                };
                Ok(json!({}))
            }
            "jump" => self.jump(),
            _ => Err(reject("bad_command", format!("Unknown command '{name}'"))),
        };
        if result.is_ok() && self.recording_active {
            self.inputs.push((self.tick, command.clone()));
        }
        result
    }

    /// Advance ticks, a duration, or until an event (with a tick limit).
    pub fn advance(&mut self, command: &Value) -> Result<Value, Rejection> {
        let until = command.get("until").and_then(Value::as_str);
        let limit = if let Some(ticks) = command.get("ticks") {
            ticks.as_u64().ok_or_else(|| reject("bad_value", "'ticks' must be a whole number"))?
        } else if command.get("seconds").is_some() {
            let s = Self::number(command, "seconds", 0.0, 1e9)?;
            libm::round(s * TICK_HZ as f64) as u64
        } else if until.is_some() {
            command.get("limit_ticks").and_then(Value::as_u64)
                .ok_or_else(|| reject("bad_value", "waiting for an event needs 'limit_ticks'"))?
        } else {
            return Err(reject("bad_value", "give 'ticks', 'seconds' or 'until' with 'limit_ticks'"));
        };
        let within = command.get("distance_m").and_then(Value::as_f64);
        if until == Some("within") && (within.is_none() || !matches!(self.state.target, Some(Target::Body(_)))) {
            return Err(reject("bad_value", "'within' needs 'distance_m' and a selected body"));
        }
        let satisfied = |s: &Session, events: &[Event]| -> bool {
            match until {
                None => false,
                Some("within") => {
                    let Some(Target::Body(k)) = s.state.target else { return false };
                    (s.snapshot.positions[k] - s.state.position).length() <= within.unwrap()
                }
                Some("spool_ready") if s.state.spool_ready => true,
                Some("grav_available") if s.state.grav_available => true,
                Some("jump_permitted") if !s.state.blocked => true,
                Some(kind) => events.iter().any(|e| e.kind == kind),
            }
        };
        let start = self.tick;
        if satisfied(self, &[]) {
            return Ok(json!({"stop": "already", "elapsed_ticks": 0}));
        }
        let mut stop = if until.is_some() { "limit" } else { "done" };
        for _ in 0..limit {
            let before = self.pending.len();
            self.step();
            if until.is_some() && satisfied(self, &self.pending[before..]) {
                stop = "event";
                break;
            }
            if self.state.crashed.is_some() && until != Some("collision") {
                stop = "crashed";
                break;
            }
        }
        Ok(json!({"stop": stop, "elapsed_ticks": self.tick - start}))
    }

    pub fn recording(&self) -> Value {
        json!({"schema": RECORDING_SCHEMA, "sim_version": SIM_VERSION, "constants_version": CONSTANTS_VERSION,
               "scenario": self.scenario, "pack": self.pack, "ship": self.ship,
               "inputs": self.inputs.iter().map(|(t, c)| json!([t, c])).collect::<Vec<_>>(),
               "final_tick": self.tick, "final_hash": self.state_hash()})
    }

    pub fn inputs(&self) -> &[(u64, Value)] {
        &self.inputs
    }

    pub fn set_recording(&mut self, active: bool) {
        self.recording_active = active;
    }
}
