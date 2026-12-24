//! Young clusters and associations in independent 192 pc planar tiles (Python `clusters.py`).

use crate::model::{CELL_PC, IMF_EDGES, POPULATIONS, SUN, YOUNG_GROUP_AGE_GYR, disk_flare_factors, initial_mass, min_abs, thin_disc_iron_offset};
use crate::morphology::{ARM_TILE_PC, GROUP_ARM_SHARE, GROUP_ARM_WIDTH, MIN_ARM_RING_MEAN, arm_excess, arm_tile_exists, disc_structure, smoothstep};
use crate::sampler::{Birth, distance, system_members};
use gx_core::Rng;
use gx_core::rng::key;
use libm::{cos, erf, exp, expm1, floor, hypot, log, log1p, pow, sin, sqrt};
use std::f64::consts::{PI, TAU};

pub const GROUP_TILE_PC: f64 = 192.0;
const GROUP_MIN_MASS: f64 = 50.0;
const GROUP_MAX_MASS: f64 = 20000.0;
const MIN_GROUP_AGE_GYR: f64 = 0.001;
const ASSOCIATION_EXPANSION_PC_PER_MYR: f64 = 1.0;
const CMZ_RADIUS_KPC: f64 = 0.18;
const CMZ_WIDTH_KPC: f64 = 0.07;
const CMZ_SFR: f64 = 0.09;

fn group_mean_mass() -> f64 {
    log(GROUP_MAX_MASS / GROUP_MIN_MASS) / (1.0 / GROUP_MIN_MASS - 1.0 / GROUP_MAX_MASS)
}

pub fn formation_window_myr() -> f64 {
    (YOUNG_GROUP_AGE_GYR - MIN_GROUP_AGE_GYR) * 1000.0
}

pub fn group_max_radius_pc() -> f64 {
    18.0 * pow(GROUP_MAX_MASS / 300.0, 0.15) + 4.0 * ASSOCIATION_EXPANSION_PC_PER_MYR * formation_window_myr()
}

fn cmz_area() -> f64 {
    TAU * (CMZ_WIDTH_KPC * CMZ_WIDTH_KPC * exp(-0.5 * (CMZ_RADIUS_KPC / CMZ_WIDTH_KPC) * (CMZ_RADIUS_KPC / CMZ_WIDTH_KPC))
        + CMZ_RADIUS_KPC * CMZ_WIDTH_KPC * sqrt(PI / 2.0) * (1.0 + erf(CMZ_RADIUS_KPC / (std::f64::consts::SQRT_2 * CMZ_WIDTH_KPC))))
}

#[derive(Clone, Debug)]
pub struct YoungGroup {
    /// (tile x, tile y, index in tile)
    pub id: [i64; 3],
    pub member_seed: u64,
    pub center_pc: [f64; 3],
    pub target_mass: f64,
    pub age_gyr: f64,
    pub feh: f64,
    pub radius_pc: f64,
    pub association: bool,
}

/// Elia et al. Fig. 6, in solar masses per year per square kpc.
pub fn disc_formation_rate(radius: f64) -> f64 {
    let kpc = radius / 1000.0;
    let inner_dip = 0.12 + 0.88 * smoothstep((kpc - 1.0) / 4.0);
    inner_dip * pow(10.0, -0.30 - 0.28 * kpc.max(5.0))
}

pub fn central_formation_rate(radius: f64) -> f64 {
    let t = (radius / 1000.0 - CMZ_RADIUS_KPC) / CMZ_WIDTH_KPC;
    CMZ_SFR / cmz_area() * exp(-0.5 * t * t)
}

pub fn group_surface_density(x: f64, y: f64) -> f64 {
    let radius = hypot(x, y);
    let arm_boost = 1.0 + GROUP_ARM_SHARE * arm_excess(x, y, GROUP_ARM_WIDTH);
    (disc_formation_rate(radius) * arm_boost + central_formation_rate(radius)) * formation_window_myr() / group_mean_mass()
}

fn group_density_bound(x: f64, y: f64) -> f64 {
    let (u, v) = (x + GROUP_TILE_PC, y + GROUP_TILE_PC);
    let low = hypot(min_abs(x, u), min_abs(y, v));
    let high = hypot(x.abs().max(u.abs()), y.abs().max(v.abs()));
    let tile = |a: f64| floor(a / ARM_TILE_PC) as i64;
    let overlaps_arm = (tile(x)..=tile(u)).any(|ix| (tile(y)..=tile(v)).any(|iy| arm_tile_exists(ix, iy)));
    let boost = if overlaps_arm { 1.0 + GROUP_ARM_SHARE / MIN_ARM_RING_MEAN } else { 1.0 };
    let disc = disc_formation_rate(high.min(low.max(5000.0)));
    let centre = central_formation_rate(high.min(low.max(1000.0 * CMZ_RADIUS_KPC)));
    (disc * boost + centre) * formation_window_myr() / group_mean_mass()
}

pub fn groups_in_tile(seed: u64, tile: [i64; 2]) -> Vec<YoungGroup> {
    let mut rng = Rng::from_key(key(seed, b"young groups", &tile));
    let (x0, y0) = (tile[0] as f64 * GROUP_TILE_PC, tile[1] as f64 * GROUP_TILE_PC);
    let bound = group_density_bound(x0, y0);
    let count = rng.poisson(bound * GROUP_TILE_PC * GROUP_TILE_PC);
    let mut out = Vec::new();
    for index in 0..count {
        let (x, y) = (x0 + rng.random() * GROUP_TILE_PC, y0 + rng.random() * GROUP_TILE_PC);
        if rng.random() * bound >= group_surface_density(x, y) {
            continue;
        }
        let radius = hypot(x, y);
        let (_, warp) = disc_structure(floor(x / CELL_PC) as i64, floor(y / CELL_PC) as i64, CELL_PC, SUN[0]);
        let height_scale = 70.0 * disk_flare_factors(radius).0;
        let height = -height_scale * log1p(rng.random() * expm1(-450.0 / height_scale));
        let z = warp + if rng.random() < 0.5 { -height } else { height };
        let target_mass = 1.0 / (1.0 / GROUP_MIN_MASS - rng.random() * (1.0 / GROUP_MIN_MASS - 1.0 / GROUP_MAX_MASS));
        let age = MIN_GROUP_AGE_GYR + rng.random() * (YOUNG_GROUP_AGE_GYR - MIN_GROUP_AGE_GYR);
        let chemistry = POPULATIONS[0];
        let feh = rng.gauss(chemistry.mean_feh + thin_disc_iron_offset(radius), chemistry.sigma_feh);
        let association = age >= 0.010 || rng.random() < 0.65;
        let mut extent = (if association { 18.0 } else { 4.0 }) * pow(target_mass / 300.0, 0.15);
        if association {
            // Truncation at four Plummer scale radii, growing at about 1 km/s (Wright et al. 2024).
            extent += 4.0 * ASSOCIATION_EXPANSION_PC_PER_MYR * (age - MIN_GROUP_AGE_GYR) * 1000.0;
        }
        out.push(YoungGroup {
            id: [tile[0], tile[1], index as i64],
            member_seed: rng.next_u64(),
            center_pc: [x, y, z],
            target_mass,
            age_gyr: age,
            feh,
            radius_pc: extent,
            association,
        });
    }
    out
}

pub fn groups_in_sphere(seed: u64, center: [f64; 3], radius: f64) -> Vec<YoungGroup> {
    let margin = radius + group_max_radius_pc();
    let range = |axis: f64| floor((axis - margin) / GROUP_TILE_PC) as i64..=floor((axis + margin) / GROUP_TILE_PC) as i64;
    let mut out = Vec::new();
    for tx in range(center[0]) {
        for ty in range(center[1]) {
            for group in groups_in_tile(seed, [tx, ty]) {
                if distance(group.center_pc, center) <= radius + group.radius_pc {
                    out.push(group);
                }
            }
        }
    }
    out
}

/// The group's members (Plummer sphere truncated at four scale radii), down to `minimum_mass`.
pub fn member_births(group: &YoungGroup, minimum_mass: f64) -> Vec<Birth> {
    let mut rng = Rng::from_key(key(group.member_seed, b"group members", &[]));
    let member_key = key(group.member_seed, b"group systems", &[]);
    let mut remaining = group.target_mass;
    let mut index: i64 = 0;
    let mut out = Vec::new();
    let radial_limit = pow(16.0 / 17.0, 1.5);
    loop {
        let mass = initial_mass(rng.random());
        if mass > remaining && (index == 0 || mass / 2.0 > remaining) {
            if index == 0 {
                continue;
            }
            return out;
        }
        let radial_draw = rng.random() * radial_limit;
        let cosine = rng.uniform(-1.0, 1.0);
        let angle = rng.random() * TAU;
        if mass >= minimum_mass {
            let r23 = pow(radial_draw, 2.0 / 3.0);
            let distance = group.radius_pc * sqrt(r23 / (1.0 - r23)) / 4.0;
            let planar = distance * sqrt(1.0 - cosine * cosine);
            let offset = [planar * cos(angle), planar * sin(angle), distance * cosine];
            let position = [0, 1, 2].map(|i| group.center_pc[i] + offset[i]);
            let cell = position.map(|axis| floor(axis / CELL_PC) as i64);
            let birth = Birth {
                cell,
                population: 0,
                index,
                position_pc: position,
                initial_mass: mass,
                age_gyr: group.age_gyr,
                feh: group.feh,
                group_id: Some(group.id),
                component: 0,
                system_size: 1,
                orbit: None,
                evolution: Default::default(),
            };
            out.extend(system_members(birth, &member_key, index as u64).into_iter().filter(|m| m.initial_mass >= minimum_mass));
        }
        remaining -= mass;
        index += 1;
        if remaining < IMF_EDGES[0] {
            return out;
        }
    }
}
