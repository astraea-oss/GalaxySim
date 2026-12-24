//! Seeded **complexes** of the diffuse phases (#46): the share of cold atomic, warm atomic and warm
//! ionised gas that carries those phases' turbulent structure, as discrete spheres that split into
//! sub-clumps exactly as molecular clouds do ([`super::hierarchy`]). The rest of each phase stays in
//! its smooth layer, which `medium.rs` lowers by the same share, so the phase's mass is kept on
//! average and every query stays an exact integral (ADR 0004).
//!
//! Complexes are seeded per 500 pc tile like molecular clouds, each population under its own stage
//! name, so retuning one never moves another or the molecular clouds.

use super::{CLOUD_TILE_PC, CloudIndex, CloudRecord, GRID_HALF_TILES, GRID_SIDE, MolecularCloudId, TileCell, tile_slot};
use super::super::catalogue::{Catalogue, heliocentric};
use crate::medium::Phase;
use gx_core::Rng;
use libm::exp;

/// One population of complexes.
pub(in crate::medium) struct Population {
    pub phase: Phase,
    pub stage: &'static [u8],
    /// Identity kind tag of its complexes (internal: complexes are not molecular clouds).
    pub kind: u64,
    pub radius_pc: f64,
    /// Mean hydrogen mass (M☉) of one complex; masses scatter lognormally by [`MASS_SCATTER`].
    pub mean_mass_solar: f64,
    /// Hydrogen surface density (M☉ pc⁻²) the population carries at galactocentric (x, y).
    pub surface_density: fn(f64, f64) -> f64,
    /// Height (pc) of a complex above the gas mid-plane at (x, y), from two uniforms.
    pub height: fn(f64, f64, f64, f64) -> f64,
    /// Whether a complex a catalogue would have found near Sol is left to the catalogue (ADR 0002).
    pub catalogued_near_sol: bool,
}

/// Lognormal scatter (natural log) of complex masses about their mean.
const MASS_SCATTER: f64 = 0.5;
/// The thinning bound is this many times the largest surface density sampled on a 5×5 grid over a tile.
const BOUND_MARGIN: f64 = 1.5;

impl MolecularCloudId {
    fn complex(kind: u64, tx: i32, ty: i32, index: u32) -> MolecularCloudId {
        let ux = (tx + Self::TILE_BIAS) as u64;
        let uy = (ty + Self::TILE_BIAS) as u64;
        MolecularCloudId((kind << 60) | (ux << 46) | (uy << 32) | (index as u64))
    }
}

impl CloudIndex {
    /// Every complex of one population, for one galaxy seed.
    pub(in crate::medium) fn complexes(seed: u64, population: &Population, midplane_pc: impl Fn(f64, f64) -> f64) -> CloudIndex {
        let catalogue = Catalogue::get();
        let mut clouds = Vec::new();
        let mut tiles = vec![TileCell::default(); GRID_SIDE * GRID_SIDE];
        let (mut global_min_z, mut global_max_z) = (f64::INFINITY, f64::NEG_INFINITY);
        let radius_pc = population.radius_pc;
        for tx in -GRID_HALF_TILES..GRID_HALF_TILES {
            let x0 = tx as f64 * CLOUD_TILE_PC;
            for ty in -GRID_HALF_TILES..GRID_HALF_TILES {
                let y0 = ty as f64 * CLOUD_TILE_PC;
                let mut sigma_max = 0.0_f64;
                for i in 0..5 {
                    for j in 0..5 {
                        let (x, y) = (x0 + CLOUD_TILE_PC * i as f64 / 4.0, y0 + CLOUD_TILE_PC * j as f64 / 4.0);
                        sigma_max = sigma_max.max((population.surface_density)(x, y));
                    }
                }
                let bound = BOUND_MARGIN * sigma_max / population.mean_mass_solar;
                if bound <= 0.0 {
                    continue;
                }
                let mut rng = Rng::keyed(seed, population.stage, &[tx as i64, ty as i64]);
                let candidates = rng.poisson(bound * CLOUD_TILE_PC * CLOUD_TILE_PC);
                let start = clouds.len() as u32;
                let (mut min_z, mut max_z) = (f64::INFINITY, f64::NEG_INFINITY);
                for index in 0..candidates {
                    let x = x0 + rng.random() * CLOUD_TILE_PC;
                    let y = y0 + rng.random() * CLOUD_TILE_PC;
                    let rate = (population.surface_density)(x, y) / population.mean_mass_solar;
                    if rng.random() * bound >= rate {
                        continue;
                    }
                    let mass_solar = population.mean_mass_solar * exp(rng.gauss(0.0, MASS_SCATTER) - 0.5 * MASS_SCATTER * MASS_SCATTER);
                    let (u, v) = (rng.random(), rng.random());
                    let z = midplane_pc(x, y) + (population.height)(x, y, u, v);
                    if population.catalogued_near_sol && mass_solar >= catalogue.completeness_mass(heliocentric([x, y, z])) {
                        continue;
                    }
                    min_z = min_z.min(z - radius_pc);
                    max_z = max_z.max(z + radius_pc);
                    let id = MolecularCloudId::complex(population.kind, tx, ty, index as u32);
                    clouds.push(CloudRecord::new(id, population.phase, [x, y, z], radius_pc, mass_solar));
                }
                let len = clouds.len() as u32 - start;
                if len > 0 {
                    global_min_z = global_min_z.min(min_z);
                    global_max_z = global_max_z.max(max_z);
                    tiles[tile_slot(tx, ty)] = TileCell { start, len, max_radius: radius_pc, min_z, max_z };
                }
            }
        }
        CloudIndex {
            seed,
            clouds,
            summaries: Vec::new(),
            catalogued: Vec::new(),
            tiles,
            global_max_radius: radius_pc,
            global_min_z,
            global_max_z,
        }
    }
}
