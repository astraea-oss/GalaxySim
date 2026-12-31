//! Seeded spatial sampling of individual objects in fixed 16 pc cells (Python `model.cell_births`
//! and `neighbourhood`).
//!
//! Each cell draws a Poisson number of candidates per population at a conservative density bound
//! and accepts each with probability (actual density ÷ bound). A sphere query crops the same cells,
//! so an object's ID and properties never depend on the query.

use crate::clusters::{groups_in_sphere, member_births};
use crate::model::{
    CELL_PC, POPULATIONS, SUN, YOUNG_GROUP_AGE_GYR, cell_density_bounds, densities, disk_flare_factors, initial_mass,
    min_abs, sample_age, thin_disc_age_tilt, thin_disc_iron_offset,
};
use crate::morphology::disc_structure;
use crate::multiplicity::{Orbit, system_plan};
use gx_core::Rng;
use gx_core::rng::{draw, key};
use libm::{cos, floor, hypot, log, sqrt};
use std::f64::consts::TAU;

/// One star, brown dwarf or remnant progenitor at birth.
#[derive(Clone, Debug)]
pub struct Birth {
    pub cell: [i64; 3],
    pub population: u8,
    pub index: i64,
    pub position_pc: [f64; 3],
    pub initial_mass: f64,
    pub age_gyr: f64,
    pub feh: f64,
    /// Young group (tile x, tile y, group index), for group members.
    pub group_id: Option<[i64; 3]>,
    pub component: u8,
    pub system_size: u8,
    /// Orbit about its host (companions only).
    pub orbit: Option<Orbit>,
    /// What its companions did to it (Phase 5b binary evolution); default: evolves alone.
    pub evolution: crate::stellar::Evolution,
}

/// A system ID: (cell x, y, z, population, index) or, for young-group members,
/// (tile x, tile y, group, population, −1 − index).
pub type SystemId = [i64; 5];

impl Birth {
    /// A single star that no cell drew, for asking how a star of this mass (M☉), age (Gyr) and [Fe/H]
    /// evolves.
    pub fn single(initial_mass: f64, age_gyr: f64, feh: f64) -> Birth {
        Birth {
            cell: [0; 3],
            population: 0,
            index: 0,
            position_pc: [0.0; 3],
            initial_mass,
            age_gyr,
            feh,
            group_id: None,
            component: 0,
            system_size: 1,
            orbit: None,
            evolution: Default::default(),
        }
    }

    pub fn system_id(&self) -> SystemId {
        match self.group_id {
            Some([a, b, c]) => [a, b, c, self.population as i64, -1 - self.index],
            None => [self.cell[0], self.cell[1], self.cell[2], self.population as i64, self.index],
        }
    }

    /// The object's ID parts: the system ID, plus the component number for companions.
    pub fn id(&self) -> Vec<i64> {
        let mut id = self.system_id().to_vec();
        if self.component != 0 {
            id.push(self.component as i64);
        }
        id
    }

    /// "x:y:z:population:index[:component]", as Python's catalogue and map IDs.
    pub fn id_text(&self) -> String {
        self.id().iter().map(i64::to_string).collect::<Vec<_>>().join(":")
    }

    pub fn distance_to(&self, point: [f64; 3]) -> f64 {
        distance(self.position_pc, point)
    }
}

pub fn system_id_text(id: &SystemId) -> String {
    id.iter().map(i64::to_string).collect::<Vec<_>>().join(":")
}

pub fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    let (dx, dy, dz) = (a[0] - b[0], a[1] - b[1], a[2] - b[2]);
    sqrt(dx * dx + dy * dy + dz * dz)
}

/// Expand a sampled object into its coeval system (nothing if it is a companion slot).
pub fn system_members(birth: Birth, key: &[u8; 16], index: u64) -> Vec<Birth> {
    let Some(mut plan) = system_plan(birth.initial_mass, key, index) else {
        return vec![];
    };
    if plan.masses.len() == 1 {
        return vec![birth];
    }
    // Phase 5b.2–5b.5: pairs interact between birth and today.
    let evolutions = if crate::binary::PAIR_EVOLUTION.load(std::sync::atomic::Ordering::Relaxed) {
        crate::binary::evolve_system(&mut plan.masses, &mut plan.orbits, birth.age_gyr, birth.feh, key, index).0
    } else {
        vec![Default::default(); plan.masses.len()]
    };
    let size = plan.masses.len() as u8;
    let mut members = vec![Birth { initial_mass: plan.masses[0], system_size: size, evolution: evolutions[0], ..birth.clone() }];
    for (component, (mass, orbit)) in plan.masses[1..].iter().zip(plan.orbits).enumerate() {
        members.push(Birth {
            initial_mass: *mass,
            component: component as u8 + 1,
            system_size: size,
            orbit: Some(orbit),
            evolution: evolutions[component + 1],
            ..birth.clone()
        });
    }
    members
}

fn cell_key(seed: u64, cell: [i64; 3], population: usize) -> [u8; 16] {
    key(seed, b"gx cell v1", &[cell[0], cell[1], cell[2], population as i64])
}

/// Every object born in one cell, optionally cropped to a sphere (IDs never depend on the crop).
pub fn cell_births(seed: u64, cell: [i64; 3], sphere: Option<([f64; 3], f64)>, structured: bool, out: &mut Vec<Birth>) {
    let lower = cell.map(|axis| axis as f64 * CELL_PC);
    let upper = lower.map(|axis| axis + CELL_PC);
    let warp = if structured { disc_structure(cell[0], cell[1], CELL_PC, SUN[0]).1 } else { 0.0 };
    let bounds = cell_density_bounds(lower, upper, structured);
    for (population, &bound) in bounds.iter().enumerate() {
        let key = cell_key(seed, cell, population);
        let mut rng = Rng::from_key(key);
        let count = rng.poisson(bound * CELL_PC * CELL_PC * CELL_PC);
        let profile = POPULATIONS[population];
        for index in 0..count {
            let position = [
                lower[0] + rng.random() * CELL_PC,
                lower[1] + rng.random() * CELL_PC,
                lower[2] + rng.random() * CELL_PC,
            ];
            let threshold = bound * rng.random();
            if let Some((center, radius)) = sphere
                && distance(position, center) > radius
            {
                continue;
            }
            if threshold >= densities(position, structured)[population] {
                continue;
            }
            let (mut age_tilt, mut iron_offset) = (0.0, 0.0);
            let mut height = position[2].abs();
            if population == 0 {
                let radius = hypot(position[0], position[1]);
                height = (position[2] - warp).abs() / disk_flare_factors(radius).0;
                age_tilt = thin_disc_age_tilt(radius);
                iron_offset = thin_disc_iron_offset(radius);
            }
            let age = sample_age(population, height, age_tilt, |stage, attempt| {
                draw(&key, &[stage, &attempt.to_be_bytes()].concat(), index)
            });
            let mass = initial_mass(draw(&key, b"mass", index));
            // The youngest thin-disc stars belong to young groups instead.
            if structured && age < YOUNG_GROUP_AGE_GYR {
                continue;
            }
            let metal_u = 1.0 - draw(&key, b"metallicity", index);
            let metal_v = draw(&key, b"metallicity-angle", index);
            let normal = sqrt(-2.0 * log(metal_u)) * cos(TAU * metal_v);
            let feh = profile.mean_feh + profile.sigma_feh * normal + iron_offset;
            let birth = Birth {
                cell,
                population: population as u8,
                index: index as i64,
                position_pc: position,
                initial_mass: mass,
                age_gyr: age,
                feh,
                group_id: None,
                component: 0,
                system_size: 1,
                orbit: None,
                evolution: Default::default(),
            };
            out.extend(system_members(birth, &key, index));
        }
    }
}

/// Group objects into systems, each sorted by component, in first-seen order.
pub fn group_systems(births: Vec<Birth>) -> Vec<Vec<Birth>> {
    let mut index: std::collections::HashMap<SystemId, usize> = std::collections::HashMap::new();
    let mut systems: Vec<Vec<Birth>> = Vec::new();
    for birth in births {
        let id = birth.system_id();
        match index.get(&id) {
            Some(&i) => systems[i].push(birth),
            None => {
                index.insert(id, systems.len());
                systems.push(vec![birth]);
            }
        }
    }
    for members in &mut systems {
        members.sort_by_key(|birth| birth.component);
    }
    systems
}

/// Every object within `radius_pc` of `center` (field stars, then young-group members).
pub fn neighbourhood(seed: u64, radius_pc: f64, center: [f64; 3]) -> Vec<Birth> {
    neighbourhood_with(seed, radius_pc, center, true)
}

/// As `neighbourhood`; `structured` false gives the smooth model (no arms, warp or young groups).
pub fn neighbourhood_with(seed: u64, radius_pc: f64, center: [f64; 3], structured: bool) -> Vec<Birth> {
    assert!(radius_pc > 0.0 && radius_pc <= 1000.0, "radius must be in (0, 1000] pc");
    let mut out = Vec::new();
    let range = |axis: f64| floor((axis - radius_pc) / CELL_PC) as i64..=floor((axis + radius_pc) / CELL_PC) as i64;
    for cx in range(center[0]) {
        for cy in range(center[1]) {
            for cz in range(center[2]) {
                let cell = [cx, cy, cz];
                let minimum: Vec<f64> = (0..3)
                    .map(|i| {
                        let lo = cell[i] as f64 * CELL_PC;
                        min_abs(lo - center[i], lo + CELL_PC - center[i])
                    })
                    .collect();
                if sqrt(minimum[0] * minimum[0] + minimum[1] * minimum[1] + minimum[2] * minimum[2]) <= radius_pc {
                    cell_births(seed, cell, Some((center, radius_pc)), structured, &mut out);
                }
            }
        }
    }
    if !structured {
        return out;
    }
    for group in groups_in_sphere(seed, center, radius_pc) {
        out.extend(member_births(&group, 0.0).into_iter().filter(|birth| birth.distance_to(center) <= radius_pc));
    }
    out
}
