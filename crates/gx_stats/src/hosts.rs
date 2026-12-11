//! Generated hosts around the Sun, as the Python benchmarks iterate them.

use gx_galaxy::model::SUN;
use gx_galaxy::stellar::{Star, StellarGrid};
use gx_galaxy::{Birth, group_systems, neighbourhood};

pub struct System {
    pub members: Vec<Birth>,
    pub stars: Vec<Star>,
}

/// Every system within `radius_pc` of the Sun for one seed, members sorted by component.
pub fn systems(seed: u64, radius_pc: f64) -> Vec<System> {
    let grid = StellarGrid::get();
    group_systems(neighbourhood(seed, radius_pc, SUN))
        .into_iter()
        .map(|members| {
            let stars = members.iter().map(|b| grid.evolve(b)).collect();
            System { members, stars }
        })
        .collect()
}
