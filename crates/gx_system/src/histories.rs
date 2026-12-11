//! Phase 4d: dynamical histories — giant-planet instabilities, belt depletion and a history log
//! (Python `histories.py`; specs/phase-4d-histories.md). Present-day planets and belt dust come from
//! surveys that already include past history, so nothing here moves a planet or changes belt dust.

use crate::outer::SystemBodies;
use crate::planets::{Population, sample_giant_mass};
use gx_core::Rng;
use gx_core::rng::key;
use gx_galaxy::Birth;
use libm::{log10, pow};

pub const HISTORY_MODEL_VERSION: u32 = 1;
const GIANT_EARTH: f64 = 30.0;
const ECCENTRIC_GIANT: f64 = 0.2;
const MULTI_GIANT_INSTABILITY: f64 = 0.5;
const INSTABILITY_MYR: (f64, f64) = (10.0, 1000.0);
const DEPLETION: (f64, f64) = (10.0, 1000.0);
const EJECTION_SHARE: f64 = 0.5;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Trigger {
    EccentricGiant,
    SeveralOuterGiants,
}

impl Trigger {
    pub fn name(self) -> &'static str {
        match self {
            Trigger::EccentricGiant => "eccentric giant",
            Trigger::SeveralOuterGiants => "several outer giants",
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Instability {
    pub host: Vec<u8>,
    pub time_myr: f64,
    pub trigger: Trigger,
    pub depletion: f64,
    pub ejected_mass_earth: Option<f64>,
    /// Belts with inner edge beyond this lost large bodies (current orbit of the innermost outer giant).
    pub edge_au: f64,
}

pub fn history_key(seed: u64, system_id: &[i64], stream: &[u8]) -> [u8; 16] {
    key(seed, stream, system_id)
}

/// Hosts whose giants have already gone through an instability (sorted by host). A giant with
/// e > 0.2 always counts; two or more giants beyond the snow line get one with probability 0.5;
/// the time is log-uniform in 10 Myr – 1 Gyr and must be within the system's age.
pub fn instabilities(seed: u64, members: &[Birth], bodies: &SystemBodies) -> Vec<Instability> {
    let mut result = Vec::new();
    let age_myr = members[0].age_gyr * 1000.0;
    for entry in bodies.sorted() {
        let giants: Vec<_> = entry.planets.iter().filter(|p| p.population == Population::Giant && p.mass_earth >= GIANT_EARTH).collect();
        if giants.is_empty() {
            continue;
        }
        let mut id = members[0].system_id().to_vec();
        id.extend(entry.host.iter().map(|&c| c as i64));
        let mut rng = Rng::from_key(history_key(seed, &id, b"instability"));
        let snow = 2.7 * entry.host.iter().map(|&c| members[c as usize].initial_mass).sum::<f64>();
        let eccentric = giants.iter().any(|p| p.eccentricity > ECCENTRIC_GIANT);
        let outer: Vec<_> = giants.iter().filter(|p| p.semimajor_au > snow).collect();
        let draw = rng.random();
        let trigger = if eccentric {
            Trigger::EccentricGiant
        } else if outer.len() >= 2 && draw < MULTI_GIANT_INSTABILITY {
            Trigger::SeveralOuterGiants
        } else {
            continue;
        };
        let (lo, hi) = INSTABILITY_MYR;
        let time = pow(10.0, log10(lo) + rng.random() * (log10(hi) - log10(lo)));
        let (d_lo, d_hi) = DEPLETION;
        let depletion = pow(10.0, log10(d_lo) + rng.random() * (log10(d_hi) - log10(d_lo)));
        let mut ejected = None;
        if rng.random() < EJECTION_SHARE {
            ejected = Some(if rng.random() < 0.5 { sample_giant_mass(rng.random()) } else { pow(10.0, rng.random() * log10(30.0)) });
        }
        if time > age_myr {
            continue;
        }
        let edge_from = if outer.is_empty() { giants.iter().map(|p| p.semimajor_au).collect::<Vec<_>>() } else { outer.iter().map(|p| p.semimajor_au).collect() };
        let edge = edge_from.into_iter().fold(f64::INFINITY, f64::min);
        result.push(Instability { host: entry.host.clone(), time_myr: time, trigger, depletion, ejected_mass_earth: ejected, edge_au: edge });
    }
    result
}

/// Rough main-sequence lifetime (10 Gyr M^−2.5), for log text only.
fn main_sequence_myr(mass: f64) -> f64 {
    1e4 * pow(mass, -2.5)
}

fn around(members: usize, components: &[u8]) -> String {
    if members == 1 {
        return String::new();
    }
    let stars: Vec<String> = components.iter().map(|c| (c + 1).to_string()).collect();
    format!(" around star{} {}", if components.len() > 1 { "s" } else { "" }, stars.join(" and "))
}

/// How the system got its present form: [(time in Myr, text)], oldest first.
pub fn system_log(seed: u64, members: &[Birth], stars: &[gx_galaxy::stellar::Star], bodies: &SystemBodies, worlds: &[(Vec<u8>, Vec<crate::moons::WorldRow>)]) -> Vec<(f64, String)> {
    use gx_galaxy::stellar::Kind;
    let mut events: Vec<(f64, String)> = Vec::new();
    let age_myr = members[0].age_gyr * 1000.0;
    let mut rng = Rng::from_key(history_key(seed, &members[0].system_id(), b"history log"));
    if members.len() > 1 {
        events.push((0.0, format!("Formed as a {} star system", if members.len() == 2 { "binary" } else { "triple" })));
    }
    for entry in bodies.sorted() {
        let where_ = around(members.len(), &entry.host);
        let hot: Vec<usize> = (0..entry.planets.len()).filter(|&i| entry.planets[i].population == Population::Giant && entry.planets[i].period_days < 10.0).collect();
        if !hot.is_empty() {
            let lonely = !(0..entry.planets.len()).any(|i| entry.planets[i].period_days < 50.0 && !hot.contains(&i));
            let time = pow(10.0, rng.uniform(1.0, 3.0));
            let text = if lonely {
                "A giant planet migrated inward on a stretched orbit, scattering its inner neighbours, and settled as a hot Jupiter"
            } else {
                "A giant planet migrated inward through the disc and settled as a hot Jupiter alongside its neighbours"
            };
            events.push((time.min(age_myr), format!("{text}{where_}")));
        }
    }
    for event in instabilities(seed, members, bodies) {
        let where_ = around(members.len(), &event.host);
        let mut text = format!("The giant planets{where_} became unstable");
        if let Some(mass) = event.ejected_mass_earth {
            let size = if mass > 95.0 {
                "a Jupiter-mass"
            } else if mass > 10.0 {
                "a Neptune-mass"
            } else {
                "a small"
            };
            text += &format!(" and threw {size} planet out of the system");
        }
        text += &format!("; the outer belt lost about {:.1}% of its large bodies", 100.0 * (1.0 - 1.0 / event.depletion));
        let host = bodies.get(&event.host).unwrap();
        if host.planets.iter().any(|p| p.population != Population::Giant && p.semimajor_au < event.edge_au) {
            text += ", and the inner planets suffered a heavy bombardment";
        }
        events.push((event.time_myr, text));
    }
    for (_, rows) in worlds {
        for row in rows {
            if row.moons.moons.iter().any(|m| m.origin == "impact") {
                events.push((pow(10.0, rng.uniform(1.3, 2.0)), format!("A giant impact gave a {} its large moon", row.world.label())));
            }
        }
    }
    for (birth, star) in members.iter().zip(stars) {
        if !matches!(star.kind, Kind::Evolved | Kind::WhiteDwarf) {
            continue;
        }
        let name = if members.len() == 1 { "The star".to_string() } else { format!("Star {}", birth.component + 1) };
        let end = age_myr.min(main_sequence_myr(birth.initial_mass));
        if star.kind == Kind::Evolved {
            events.push((end, format!("{name} left the main sequence and began swelling into a giant, swallowing any planets that orbited too close")));
        } else {
            events.push((end, format!("{name} swelled into a giant, shed much of its mass and swallowed its closest planets; the survivors' orbits widened")));
            let mut text = format!("{name} became a white dwarf");
            if bodies.get(&[birth.component]).is_some_and(|b| !b.belts.is_empty()) {
                text += "; rubble from its surviving belt could still fall onto it";
            }
            events.push((end * 1.02, text));
        }
    }
    events.sort_by(|a, b| a.0.total_cmp(&b.0));
    events
}
