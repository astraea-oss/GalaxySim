//! Octree of estimated bolometric light and generated bright-star candidates for the galaxy map
//! (Python `sectors.py`).

use crate::model::{BAR_HEIGHT_PC, BULGE_SCALES_PC, CELL_PC, POPULATIONS, YOUNG_GROUP_AGE_GYR, initial_mass, sample_age, thin_disc_age_tilt, thin_disc_iron_offset};
use crate::nebulae::MASSIVE_BIRTH_MASS;
use crate::sampler::{Birth, cell_births};
use crate::stellar::{Star, StellarGrid};
use gx_core::Rng;
use gx_core::rng::{draw, key};
use libm::{atan, cos, erf, exp, floor, hypot, pow};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};

pub const LEAF_PC: f64 = 2000.0;
const ROOT_PC: f64 = 64000.0;
const ROOT_MIN: f64 = -32000.0;
const DEPTH: usize = 5;
pub const HIGHEST_PER_SECTOR: usize = 8;
pub const BRIGHT_LIMIT_LSUN: f64 = 100.0;
pub const MIN_BRIGHT_GROUP_MASS: f64 = 1300.0;

pub type SectorKey = [i64; 3];

pub fn sector_key(point: [f64; 3]) -> SectorKey {
    point.map(|axis| floor(axis / LEAF_PC) as i64)
}

/// The brightest records of a sector: kept sorted brightest first (luminosity, then ID), at most `limit`.
pub fn retain_bright(list: &mut Vec<Value>, record: Value, limit: usize) {
    let rank = |r: &Value| (r["luminosity"].as_f64().unwrap_or(0.0), r["id"].as_str().unwrap_or("").to_string());
    let new = rank(&record);
    let position = list.iter().position(|r| {
        let old = rank(r);
        old.0 < new.0 || (old.0 == new.0 && old.1 < new.1)
    });
    match position {
        Some(i) => list.insert(i, record),
        None => list.push(record),
    }
    list.truncate(limit);
}

fn exponential_cdf(height: f64, scale: f64) -> f64 {
    if height <= 0.0 { 0.5 * exp(height / scale) } else { 1.0 - 0.5 * exp(-height / scale) }
}

fn halo_integral(lower: f64, upper: f64, scale: f64) -> f64 {
    let (lower, upper) = (lower.max(-15000.0), upper.min(15000.0));
    if lower >= upper {
        return 0.0;
    }
    let (start, finish) = (atan(lower / scale), atan(upper / scale));
    let step = (finish - start) / 8.0;
    let values: Vec<f64> = (0..9).map(|i| pow(cos(start + i as f64 * step), 0.8)).collect();
    let odd: f64 = values[1..8].iter().step_by(2).sum();
    let even: f64 = values[2..7].iter().step_by(2).sum();
    scale * step / 3.0 * (values[0] + values[8] + 4.0 * odd + 2.0 * even)
}

/// A map column: (component weights, thin scale, thick scale, halo scale, warp).
pub type Column = ([f64; 5], f64, f64, f64, f64);

fn light_in_column(column: &Column, luminosity: &[f64; 5], z0: f64, z1: f64) -> f64 {
    let (weights, thin, thick, halo, warp) = *column;
    let s2 = std::f64::consts::SQRT_2 * BULGE_SCALES_PC.2;
    let fractions = [
        exponential_cdf(z1 - warp, thin) - exponential_cdf(z0 - warp, thin),
        exponential_cdf(z1, thick) - exponential_cdf(z0, thick),
        halo_integral(z0, z1, halo) / halo_integral(-15000.0, 15000.0, halo),
        0.5 * (erf(z1 / s2) - erf(z0 / s2)),
        exponential_cdf(z1, BAR_HEIGHT_PC) - exponential_cdf(z0, BAR_HEIGHT_PC),
    ];
    (0..5).map(|i| weights[i] * fractions[i] * luminosity[i]).sum()
}

/// Population-synthesis estimate of light per object in the diffuse density law.
fn mean_luminosity(grid: &StellarGrid, population: usize, radius: f64) -> f64 {
    let samples = 8192;
    let mut rng = Rng::keyed(721, b"sector light", &[population as i64, radius as i64]);
    let age_key = key(0, b"sector light ages", &[population as i64, radius as i64]);
    let profile = POPULATIONS[population];
    let thin = population == 0;
    let tilt = if thin { thin_disc_age_tilt(radius) } else { 0.0 };
    let iron = if thin { thin_disc_iron_offset(radius) } else { 0.0 };
    let mut total = 0.0;
    for index in 0..samples {
        let height = if thin { rng.expovariate(1.0 / 300.0) } else { 0.0 };
        let age = sample_age(population, height, tilt, |stage, attempt| draw(&age_key, &[stage, &attempt.to_be_bytes()].concat(), index as u64));
        if age >= YOUNG_GROUP_AGE_GYR {
            let mass = initial_mass((index as f64 + rng.random()) / samples as f64);
            let birth = Birth {
                cell: [0, 0, 0],
                population: population as u8,
                index,
                position_pc: [radius, 0.0, height],
                initial_mass: mass,
                age_gyr: age,
                feh: rng.gauss(profile.mean_feh + iron, profile.sigma_feh),
                group_id: None,
                component: 0,
                system_size: 1,
                orbit: None,
                evolution: Default::default(),
            };
            total += grid.evolve(&birth).luminosity.unwrap_or(0.0);
        }
    }
    total / samples as f64
}

/// All-star and low-mass light per unit initial mass, by age (1, 3, … 31 Myr).
pub fn young_light_per_mass(grid: &StellarGrid) -> Vec<(f64, f64)> {
    let masses: Vec<f64> = (0..4096).map(|i| initial_mass((i as f64 + 0.5) / 4096.0)).collect();
    let mass_sum: f64 = masses.iter().sum();
    (1..32)
        .step_by(2)
        .map(|myr| {
            let (mut all, mut faint) = (0.0, 0.0);
            for (index, &mass) in masses.iter().enumerate() {
                let birth = Birth {
                    cell: [0, 0, 0],
                    population: 0,
                    index: index as i64,
                    position_pc: [0.0; 3],
                    initial_mass: mass,
                    age_gyr: myr as f64 / 1000.0,
                    feh: -0.05,
                    group_id: None,
                    component: 0,
                    system_size: 1,
                    orbit: None,
                    evolution: Default::default(),
                };
                let light = grid.evolve(&birth).luminosity.unwrap_or(0.0);
                all += light;
                if mass < MASSIVE_BIRTH_MASS {
                    faint += light;
                }
            }
            (all / mass_sum, faint / mass_sum)
        })
        .collect()
}

/// Estimated diffuse light per 2 kpc sector inside `radius`.
pub fn diffuse_sector_light(grid: &StellarGrid, column_at: &dyn Fn(f64, f64) -> Column, radius: f64) -> BTreeMap<SectorKey, f64> {
    let fixed: Vec<f64> = (1..4).map(|p| mean_luminosity(grid, p, 0.0)).collect();
    let thin: Vec<f64> = (0..23).step_by(2).map(|kpc| mean_luminosity(grid, 0, kpc as f64 * 1000.0)).collect();
    let limit = (radius / LEAF_PC).round() as i64;
    let mut result = BTreeMap::new();
    for ix in -limit..limit {
        for iy in -limit..limit {
            let mut columns = Vec::new();
            for (xo, yo) in [(0.25, 0.25), (0.25, 0.75), (0.75, 0.25), (0.75, 0.75)] {
                let (x, y) = ((ix as f64 + xo) * LEAF_PC, (iy as f64 + yo) * LEAF_PC);
                let radial = hypot(x, y);
                if radial < radius {
                    let index = ((radial / 2000.0).floor() as usize).min(thin.len() - 2);
                    let t = radial / 2000.0 - index as f64;
                    let luminosity = [thin[index] * (1.0 - t) + thin[index + 1] * t, fixed[0], fixed[1], fixed[2], fixed[2]];
                    columns.push((column_at(x, y), luminosity));
                }
            }
            for iz in -10..10 {
                let lum: f64 = columns.iter().map(|(c, l)| light_in_column(c, l, iz as f64 * LEAF_PC, (iz + 1) as f64 * LEAF_PC)).sum::<f64>() * LEAF_PC * LEAF_PC / 4.0;
                if lum > 0.0 {
                    result.insert([ix, iy, iz], lum);
                }
            }
        }
    }
    result
}

/// Bright stars from real generated cells sampled in the disc and across the indexed volume.
pub fn diffuse_bright_candidates(seed: u64, grid: &StellarGrid, column_at: &dyn Fn(f64, f64) -> Column, radius: f64, sectors: &BTreeSet<SectorKey>) -> Vec<(Birth, Star)> {
    let limit = (radius / LEAF_PC).round() as i64;
    let mut rng = Rng::keyed(seed, b"luminous cells", &[]);
    let mut cells: BTreeSet<[i64; 3]> = BTreeSet::new();
    let cell = |v: f64| floor(v / CELL_PC) as i64;
    for ix in -limit..limit {
        for iy in -limit..limit {
            for height_offset in [0.0, -500.0, 500.0] {
                let x = (ix as f64 + rng.uniform(0.14, 0.86)) * LEAF_PC;
                let y = (iy as f64 + rng.uniform(0.14, 0.86)) * LEAF_PC;
                if hypot(x, y) >= radius {
                    continue;
                }
                let warp = column_at(x, y).4;
                cells.insert([cell(x), cell(y), cell(warp + height_offset)]);
            }
        }
    }
    for sector in sectors {
        for _ in 0..2 {
            let point = sector.map(|axis| (axis as f64 + rng.random()) * LEAF_PC);
            if hypot(point[0], point[1]) < radius {
                cells.insert(point.map(cell));
            }
        }
    }
    let mut out = Vec::new();
    for c in cells {
        let mut births = Vec::new();
        cell_births(seed, c, None, true, &mut births);
        for birth in births.into_iter().filter(|b| b.initial_mass >= 0.8) {
            let star = grid.evolve(&birth);
            if star.luminosity.unwrap_or(0.0) >= BRIGHT_LIMIT_LSUN {
                out.push((birth, star));
            }
        }
    }
    out
}

fn round3(x: f64) -> f64 {
    (x * 1000.0).round() / 1000.0
}

/// [light, children] at branches and [light, star records] at leaves.
pub fn build_octree(light: &BTreeMap<SectorKey, f64>, candidates: &BTreeMap<SectorKey, Vec<Value>>) -> Value {
    let keys: BTreeSet<SectorKey> = light.keys().chain(candidates.keys()).copied().collect();
    let mut indexed: BTreeMap<SectorKey, Value> = keys
        .into_iter()
        .map(|k| (k, json!([round3(light.get(&k).copied().unwrap_or(0.0)), candidates.get(&k).cloned().unwrap_or_default()])))
        .collect();
    for _ in 0..DEPTH - 1 {
        let mut parents: BTreeMap<SectorKey, Vec<Value>> = BTreeMap::new();
        for (key, node) in indexed {
            let parent = key.map(|a| a.div_euclid(2));
            let children = parents.entry(parent).or_insert_with(|| vec![Value::Null; 8]);
            let slot = (key[0].rem_euclid(2) | key[1].rem_euclid(2) << 1 | key[2].rem_euclid(2) << 2) as usize;
            children[slot] = node;
        }
        indexed = parents
            .into_iter()
            .map(|(k, children)| {
                let total: f64 = children.iter().filter(|c| !c.is_null()).map(|c| c[0].as_f64().unwrap()).sum();
                (k, json!([round3(total), children]))
            })
            .collect();
    }
    let mut octants = vec![Value::Null; 8];
    for (key, node) in indexed {
        assert!(key.iter().all(|a| (-1..=0).contains(a)), "occupied sectors exceed the octree bounds");
        octants[((key[0] + 1) | (key[1] + 1) << 1 | (key[2] + 1) << 2) as usize] = node;
    }
    let total: f64 = octants.iter().filter(|c| !c.is_null()).map(|c| c[0].as_f64().unwrap()).sum();
    json!({"root_min_pc": ROOT_MIN, "root_size_pc": ROOT_PC, "leaf_size_pc": LEAF_PC, "root": [round3(total), octants]})
}

