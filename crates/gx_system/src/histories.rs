//! Phase 4d: dynamical histories — giant-planet instabilities, belt depletion and a history log
//! (Python `histories.py`; specs/phase-4d-histories.md). Present-day planets and belt dust come from
//! surveys that already include past history, so nothing here moves a planet or changes belt dust.

use crate::outer::SystemBodies;
use crate::planets::Population;
use crate::record::{barium_dex, is_blue_straggler};
use gx_core::Rng;
use gx_core::rng::key;
use gx_galaxy::Birth;
use gx_galaxy::binary::Outcome;
use gx_galaxy::stellar::StellarGrid;
use libm::{log10, pow};

pub const HISTORY_MODEL_VERSION: u32 = 3;
const GIANT_EARTH: f64 = 30.0;
const DEPLETION: (f64, f64) = (10.0, 1000.0);

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Trigger {
    /// Giants scattered off each other (Phase 5c.6: from their spacing, Petrovich 2015 and Obertas
    /// et al. 2017), throwing one out or merging.
    Scattering,
}

impl Trigger {
    pub fn name(self) -> &'static str {
        match self {
            Trigger::Scattering => "giant scattering",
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

/// Hosts whose giants went through an instability (sorted by host), from the scattering worked out
/// with their planets. Belt depletion is still drawn log-uniform in 10–1000 (provisional).
pub fn instabilities(seed: u64, members: &[Birth], bodies: &SystemBodies) -> Vec<Instability> {
    let mut result = Vec::new();
    for entry in bodies.sorted() {
        let Some(first) = entry.scatters.first() else { continue };
        let mut id = members[0].system_id().to_vec();
        id.extend(entry.host.iter().map(|&c| c as i64));
        let mut rng = Rng::from_key(history_key(seed, &id, b"instability"));
        let (d_lo, d_hi) = DEPLETION;
        let depletion = pow(10.0, log10(d_lo) + rng.random() * (log10(d_hi) - log10(d_lo)));
        let snow = 2.7 * entry.host.iter().map(|&c| members[c as usize].initial_mass).sum::<f64>();
        let giants: Vec<f64> = entry.planets.iter().filter(|p| p.population == Population::Giant && p.mass_earth >= GIANT_EARTH).map(|p| p.semimajor_au).collect();
        let outer: Vec<f64> = giants.iter().copied().filter(|&a| a > snow).collect();
        let edge = if outer.is_empty() { giants.iter().copied().fold(f64::INFINITY, f64::min) } else { outer.iter().copied().fold(f64::INFINITY, f64::min) };
        let ejected = entry.scatters.iter().find_map(|s| s.ejected_mass_earth);
        result.push(Instability { host: entry.host.clone(), time_myr: first.time_myr, trigger: Trigger::Scattering, depletion, ejected_mass_earth: ejected, edge_au: edge });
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
        events.push((0.0, format!("Formed as a {} star system", crate::record::size_name(members.len()))));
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
    let grid = StellarGrid::get();
    let star_label = |component: u8| {
        if members.len() == 1 {
            "The star".to_string()
        } else {
            let letter = (b'A' + component) as char;
            format!("Star {letter}")
        }
    };
    let mut logged_pair_outcomes: Vec<Outcome> = Vec::new();
    for (birth, star) in members.iter().zip(stars) {
        let name = star_label(birth.component);
        let ev = birth.evolution;
        if let Some(outcome) = ev.last_outcome {
            match outcome {
                Outcome::Merger => {
                    if let Some(r) = ev.rejuvenated.filter(|r| birth.age_gyr >= r.from_gyr) {
                        let extra = if is_blue_straggler(birth, star, grid) { ", rejuvenating into a blue straggler" } else { "" };
                        events.push((r.from_gyr * 1000.0, format!("{name} absorbed its close companion in a main-sequence merger{extra}")));
                    }
                }
                Outcome::ContactMerger => {
                    if let Some(r) = ev.rejuvenated.filter(|r| birth.age_gyr >= r.from_gyr) {
                        let extra = if is_blue_straggler(birth, star, grid) { ", rejuvenating into a blue straggler" } else { "" };
                        events.push((r.from_gyr * 1000.0, format!("{name} spiralled into contact with its companion and merged at the Darwin instability{extra}")));
                    }
                }
                Outcome::EnvelopeMerger => {
                    if let Some(s) = ev.stripped.filter(|s| birth.age_gyr >= s.from_gyr) {
                        events.push((s.from_gyr * 1000.0, format!("{name} swelled into a giant and swallowed its companion inside a common envelope")));
                    }
                }
                Outcome::CommonEnvelope => {
                    if let Some(s) = ev.stripped.filter(|s| birth.age_gyr >= s.from_gyr) {
                        events.push((s.from_gyr * 1000.0, format!("{name} engulfed its companion in a common envelope, stripping to its core on a tight orbit")));
                    }
                }
                Outcome::StableTransfer => {
                    if let Some(s) = ev.stripped.filter(|s| birth.age_gyr >= s.from_gyr) {
                        events.push((s.from_gyr * 1000.0, format!("{name} transferred its envelope to its companion and was stripped to its core")));
                    } else if let Some(r) = ev.rejuvenated.filter(|r| birth.age_gyr >= r.from_gyr)
                        && is_blue_straggler(birth, star, grid)
                    {
                        events.push((r.from_gyr * 1000.0, format!("{name} gained mass from its companion and was rejuvenated into a blue straggler")));
                    }
                }
                Outcome::Transferring => {
                    if !logged_pair_outcomes.contains(&outcome) {
                        logged_pair_outcomes.push(outcome);
                        events.push((age_myr, "A close pair in the system is undergoing active mass transfer (an Algol-type semi-detached binary)".into()));
                    }
                }
                Outcome::Contact => {
                    if !logged_pair_outcomes.contains(&outcome) {
                        logged_pair_outcomes.push(outcome);
                        let t = ev.rejuvenated.map_or(age_myr, |r| r.from_gyr * 1000.0);
                        events.push((t.min(age_myr), "Orbital decay brought a close pair into contact (a W UMa contact binary)".into()));
                    }
                }
                Outcome::Cataclysmic => {
                    if !logged_pair_outcomes.contains(&outcome) {
                        logged_pair_outcomes.push(outcome);
                        let t = ev.rejuvenated.map_or(age_myr, |r| r.from_gyr * 1000.0);
                        events.push((t.min(age_myr), "Orbital decay brought a star into contact with its white-dwarf companion, forming a cataclysmic variable".into()));
                    }
                }
                Outcome::SupernovaBound => {
                    if !logged_pair_outcomes.contains(&outcome) {
                        logged_pair_outcomes.push(outcome);
                        let t = grid.collapse(birth).map_or(age_myr, |(c, _)| c * 1000.0);
                        events.push((t.min(age_myr), "A massive member collapsed in a supernova; the pair survived bound on a kicked orbit".into()));
                    }
                }
                Outcome::SupernovaDisrupted => {}
                Outcome::XrayBinary => {
                    if !logged_pair_outcomes.contains(&outcome) {
                        logged_pair_outcomes.push(outcome);
                        events.push((age_myr, "A compact remnant in the system is accreting from its close companion as an X-ray binary".into()));
                    }
                }
            }
        }
        if let Some(runaway) = ev.runaway.filter(|r| birth.age_gyr >= r.from_gyr) {
            let remnant = if runaway.black_hole { "black hole" } else { "neutron star" };
            events.push((
                runaway.from_gyr * 1000.0,
                format!(
                    "{name}'s companion collapsed into a {remnant} in a supernova and left the system, launching {name} as a runaway at {:.0} km/s",
                    runaway.speed_km_s
                ),
            ));
        }
        if let Some(dex) = barium_dex(birth, star).filter(|&d| d >= 0.25)
            && let Some(acc) = ev.accreted
        {
            events.push((
                acc.from_gyr * 1000.0,
                format!("{name} caught s-process material from its companion's AGB wind, becoming a barium star ([Ba/Fe] = +{dex:.2})"),
            ));
        }
    }
    for (birth, star) in members.iter().zip(stars) {
        if !matches!(star.kind, Kind::Evolved | Kind::WhiteDwarf) {
            continue;
        }
        if birth.evolution.stripped.is_some() {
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
