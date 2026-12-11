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
