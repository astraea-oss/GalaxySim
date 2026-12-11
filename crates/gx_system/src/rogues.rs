//! Phase 4d: rogue (free-floating) planets between the stars (Python `rogues.py`).
//!
//! Sumi et al. (2023): dN/d log M = 2.18 (M/8 M⊕)^−0.96 per dex per reference object (birth mass
//! 0.01–8 M☉), 99% taken as unbound (provisional), 0.33 M⊕ to 0.01 M☉. Each reference object seeds its
//! own rogues, scattered through its 16 pc cell, so rogues follow the stars without moving any.
//! Members of young groups seed none.

use crate::planets::{EARTH_PER_JUPITER, giant_radius, mean_radius};
use gx_core::Rng;
use gx_core::rng::key;
use gx_galaxy::model::CELL_PC;
use gx_galaxy::sampler::{Birth, cell_births, distance};
use libm::{floor, log, pow, sqrt};

pub const ROGUE_MODEL_VERSION: u32 = 1;
const SUMI: (f64, f64, f64) = (2.18, 8.0, 0.96);
const ROGUE_MASS_EARTH: (f64, f64) = (0.33, 3330.0);
const STEFAN_BOLTZMANN: f64 = 5.670374e-8;
const EARTH_INTERNAL_FLUX: f64 = 0.09;
const JUPITER_INTERNAL_K: f64 = 107.0;
const ROGUE_UNBOUND_SHARE: f64 = 0.99;
pub const REFERENCE_MASS: (f64, f64) = (0.01, 8.0);
const AGE_RANGE_GYR: (f64, f64) = (0.1, 13.8);

#[derive(Clone, Debug, PartialEq)]
pub struct Rogue {
    /// The seeding star's ID plus the rogue's index.
    pub id: Vec<i64>,
    pub position_pc: [f64; 3],
    pub mass_earth: f64,
    pub radius_earth: f64,
    /// Intrinsic effective temperature from internal heat (no star).
    pub temperature_k: f64,
    pub age_gyr: f64,
    pub feh: f64,
}

impl Rogue {
    pub fn label(&self) -> &'static str {
        if self.mass_earth >= 95.0 {
            "rogue gas giant"
        } else if self.mass_earth >= 10.0 {
            "rogue ice giant"
        } else {
            "frozen rogue world"
        }
    }
}

/// Expected unbound rogues per reference object over the generated mass range.
pub fn rogues_per_star() -> f64 {
    let (a, m0, k) = SUMI;
    let (low, high) = ROGUE_MASS_EARTH;
    a * pow(m0, k) * (pow(low, -k) - pow(high, -k)) / (k * log(10.0)) * ROGUE_UNBOUND_SHARE
}

fn sample_mass(u: f64) -> f64 {
    let k = SUMI.2;
    let (low, high) = ROGUE_MASS_EARTH;
    pow(pow(low, -k) - u * (pow(low, -k) - pow(high, -k)), -1.0 / k)
}

/// Intrinsic effective temperature from internal heat alone (provisional scalings).
pub fn internal_temperature(mass_earth: f64, age_gyr: f64) -> f64 {
    let age = age_gyr.clamp(AGE_RANGE_GYR.0, AGE_RANGE_GYR.1);
    if mass_earth >= 30.0 {
        return JUPITER_INTERNAL_K * pow(mass_earth / EARTH_PER_JUPITER, 0.4) * pow(age / 4.5, -0.3);
    }
    let flux = EARTH_INTERNAL_FLUX * sqrt(mass_earth) * pow(age / 4.5, -0.5);
    pow(flux / STEFAN_BOLTZMANN, 0.25)
}

/// The rogues seeded by one star, scattered through its cell.
pub fn rogues_of(seed: u64, birth: &Birth) -> Vec<Rogue> {
    if !(REFERENCE_MASS.0..=REFERENCE_MASS.1).contains(&birth.initial_mass) {
        return vec![];
    }
    let id = birth.id();
    let mut rng = Rng::from_key(key(seed, b"rogues", &id));
    let cell = birth.position_pc.map(|axis| floor(axis / CELL_PC));
    (0..rng.poisson(rogues_per_star()))
        .map(|index| {
            let mass = sample_mass(rng.random());
            let position = [0, 1, 2].map(|i| cell[i] * CELL_PC + rng.random() * CELL_PC);
            let radius = if mass >= 2.0 { giant_radius(mass, &mut rng) } else { mean_radius(mass) };
            let mut rogue_id = id.clone();
            rogue_id.push(-1 - index as i64);
            Rogue { id: rogue_id, position_pc: position, mass_earth: mass, radius_earth: radius, temperature_k: internal_temperature(mass, birth.age_gyr), age_gyr: birth.age_gyr, feh: birth.feh }
        })
        .collect()
}

/// Rogues within `radius_pc` of `center`: every field star in each overlapping cell seeds its own.
pub fn neighbourhood_rogues(seed: u64, radius_pc: f64, center: [f64; 3]) -> Vec<Rogue> {
    let mut out = Vec::new();
    let range = |axis: f64| floor((axis - radius_pc) / CELL_PC) as i64..=floor((axis + radius_pc) / CELL_PC) as i64;
    for cx in range(center[0]) {
        for cy in range(center[1]) {
            for cz in range(center[2]) {
                let cell = [cx, cy, cz];
                let nearest: Vec<f64> = (0..3).map(|i| {
                    let lo = cell[i] as f64 * CELL_PC;
                    center[i].max(lo).min(lo + CELL_PC) - center[i]
                }).collect();
                if sqrt(nearest.iter().map(|v| v * v).sum()) > radius_pc {
                    continue;
                }
                let mut births = Vec::new();
                cell_births(seed, cell, None, true, &mut births);
                for birth in &births {
                    out.extend(rogues_of(seed, birth).into_iter().filter(|r| distance(r.position_pc, center) <= radius_pc));
                }
            }
        }
    }
    out
}
