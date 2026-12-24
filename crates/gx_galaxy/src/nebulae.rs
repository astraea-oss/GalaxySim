//! Procedural H II regions around massive young stars (Python `nebulae.py`).

use crate::clusters::{YoungGroup, member_births};
use crate::sampler::Birth;
use crate::stellar::{Star, StellarGrid};
use gx_core::Rng;
use gx_core::rng::key;
use libm::{cbrt, exp, pow};
use serde_json::{Value, json};
use std::f64::consts::PI;

pub const MAX_NEBULA_RADIUS_PC: f64 = 30.0;
const MAX_IONIZING_AGE_GYR: f64 = 0.008;
const NEBULA_MIN_GROUP_MASS: f64 = 350.0;
pub const MASSIVE_BIRTH_MASS: f64 = 8.0;
const PARSEC_CM: f64 = 3.085677581e18;
const SOLAR_LUMINOSITY_ERG_S: f64 = 3.828e33;
const BOLTZMANN_ERG_K: f64 = 1.380649e-16;
const HYDROGEN_IONIZATION_ERG: f64 = 13.6 * 1.602176634e-12;
const CASE_B_RECOMBINATION_CM3_S: f64 = 2.6e-13;

/// Members of at least 8 M☉ at birth, with what they are today.
pub fn massive_members(group: &YoungGroup, grid: &StellarGrid) -> Vec<(Birth, Star)> {
    member_births(group, MASSIVE_BIRTH_MASS).into_iter().map(|b| {
        let star = grid.evolve(&b);
        (b, star)
    }).collect()
}

pub fn can_host_nebula(group: &YoungGroup) -> bool {
    group.age_gyr < MAX_IONIZING_AGE_GYR && group.target_mass >= NEBULA_MIN_GROUP_MASS
}

/// Hydrogen-ionising photons per second of a hot star (blackbody).
pub fn ionizing_photons(star: &Star) -> f64 {
    let (Some(l), Some(t)) = (star.luminosity, star.temperature) else {
        return 0.0;
    };
    if l == 0.0 || t < 30000.0 {
        return 0.0;
    }
    let thermal = BOLTZMANN_ERG_K * t;
    let x = HYDROGEN_IONIZATION_ERG / thermal;
    let integral: f64 = (1..9).map(|n| {
        let n = n as f64;
        exp(-n * x) * (x * x / n + 2.0 * x / (n * n) + 2.0 / (n * n * n))
    }).sum();
    15.0 / pow(PI, 4.0) * l * SOLAR_LUMINOSITY_ERG_S / thermal * integral
}

fn round(x: f64, digits: i32) -> f64 {
    (x * 10f64.powi(digits)).round() / 10f64.powi(digits)
}

/// Hydrogen density (cm⁻³) of the clump an H II region is blown into, drawn per group.
pub fn parent_cloud_density(group: &YoungGroup) -> f64 {
    let mut rng = Rng::from_key(key(group.member_seed, b"nebula density", &[]));
    rng.lognormvariate(5.7, 0.75).clamp(30.0, 900.0)
}

/// A finite H II region centred on the ionising stars' photon centroid, or None.
pub fn emission_nebula(group: &YoungGroup, members: &[(Birth, Star)]) -> Option<Value> {
    if !can_host_nebula(group) {
        return None;
    }
    let sources: Vec<(&Birth, f64)> = members.iter().map(|(b, s)| (b, ionizing_photons(s))).filter(|(_, p)| *p > 0.0).collect();
    if sources.is_empty() {
        return None;
    }
    let total: f64 = sources.iter().map(|s| s.1).sum();
    let point: Vec<f64> = (0..3).map(|axis| round(sources.iter().map(|(b, p)| b.position_pc[axis] * p).sum::<f64>() / total, 5)).collect();
    let density = parent_cloud_density(group);
    let initial_radius = cbrt(3.0 * total / (4.0 * PI * CASE_B_RECOMBINATION_CM3_S * density * density)) / PARSEC_CM;
    let age_myr = group.age_gyr * 1000.0;
    let radius = initial_radius * pow(1.0 + 7.0 * 10.2 * age_myr / (4.0 * initial_radius), 4.0 / 7.0);
    let source_id = group.id.iter().map(i64::to_string).collect::<Vec<_>>().join(":");
    Some(json!({"id": format!("hii:{source_id}"), "kind": "Emission nebula", "pc": point, "group_id": source_id,
                "radius_pc": round(radius.min(MAX_NEBULA_RADIUS_PC), 3), "age_gyr": group.age_gyr,
                "ionizing_stars": sources.len(), "ionizing_photons_per_s": total}))
}

/// A group as a map marker (Python `inspection.group_record`).
pub fn group_record(group: &YoungGroup) -> Value {
    json!({"id": group.id.iter().map(i64::to_string).collect::<Vec<_>>().join(":"),
           "kind": if group.association { "Association" } else { "Compact cluster" },
           "pc": group.center_pc.map(|v| round(v, 5)), "target_mass": round(group.target_mass, 3),
           "age_gyr": round(group.age_gyr, 6), "feh": round(group.feh, 3), "radius_pc": round(group.radius_pc, 3)})
}
