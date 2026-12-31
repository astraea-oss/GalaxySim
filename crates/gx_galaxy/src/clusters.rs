//! **Young groups**: the clusters and associations born over the last 30 Myr from the galaxy's
//! **molecular clouds** (#64, ADR 0006 and 0008).
//!
//! - **How many.** A cloud makes stars at its gas mass over the **depletion time** ([`depletion_time_yr`]),
//!   which rises outward as the Milky Way's does. Its groups younger than 3 Myr follow its star formation
//!   rate today, and older ones its average. Group masses follow dN/dM ∝ M⁻² over 50–20 000 M☉, up to a
//!   tenth of the cloud's gas (star-formation efficiency per cloud: a few per cent, Evans et al. 2009;
//!   Chevance et al. 2020), and star masses the sampler's IMF.
//! - **Where.** Each is born at a **prestellar core** of one of the cloud's **filaments**, so young groups
//!   lie on the gas's layer, warp, spiral arms, bar ends and central ring with no rule of their own.
//! - **Then** it stays with its cloud for 3 Myr, and drifts off at a speed drawn from the cloud's
//!   velocity dispersion, held near its birthplace by the galaxy's tide: each axis swings by
//!   v sin(ωt)/ω, at the epicyclic frequency in the plane and the vertical one across it. Clouds' own
//!   motions are not added: they keep the clouds' layer as thick as it is.
//!
//! Groups of one 500 pc tile of clouds need nothing outside it, so any query order gives the same ones.

use crate::medium::formation::{self, CloudMasses, EMBEDDED_MYR, ParentCloud};
use crate::medium::{KM_S_PC_MYR, MolecularCloudId};
use crate::model::{CELL_PC, IMF_EDGES, POPULATIONS, YOUNG_GROUP_AGE_GYR, initial_mass, thin_disc_iron_offset};
use crate::morphology::{SOLAR_RADIUS_PC, smoothstep};
use crate::sampler::{Birth, distance, system_members};
use gx_core::rng::key;
use gx_core::{PerSeed, Rng};
use libm::{cos, exp, floor, hypot, log, pow, sin, sqrt};
use std::f64::consts::TAU;
use std::sync::{Arc, OnceLock};

pub use crate::medium::formation::{CENTRAL_DEPLETION_TIME_YR, depletion_time_yr};

/// Side (pc) of the tiles groups are enumerated by: a group belongs to the tile its cloud was seeded
/// in, which it may have drifted out of by up to [`group_max_drift_pc`].
pub const GROUP_TILE_PC: f64 = formation::TILE_PC;
const GROUP_MIN_MASS: f64 = 50.0;
const GROUP_MAX_MASS: f64 = 20000.0;
/// The most of a cloud's gas that one group takes: its **H II region**'s parent clump is 3.3 to 10 times
/// the group's mass, and has to fit in the cloud.
const GROUP_CLOUD_SHARE: f64 = 0.1;
const MIN_GROUP_AGE_GYR: f64 = 0.001;
const ASSOCIATION_EXPANSION_PC_PER_MYR: f64 = 1.0;
/// Drift speeds are drawn within this many velocity dispersions.
const DRIFT_SIGMAS: f64 = 3.0;
/// The largest velocity dispersion (km/s) of a cloud outside the central molecular zone, and in it
/// (3 (R/10 pc)^0.5 and 12 (R/10 pc)^0.7 at the largest radii seeded).
const MAX_DISPERSION_KM_S: f64 = 16.0;
/// The largest distance (pc) of a cloud's filaments from its tile.
const MAX_CLOUD_RADIUS_PC: f64 = 250.0;
/// Circular speed (km/s), flat (Eilers et al. 2019) and softened to solid rotation inside 0.5 kpc.
const ROTATION_KM_S: f64 = 229.0;
const ROTATION_CORE_PC: f64 = 500.0;
/// Total density in the mid-plane at the Sun (M☉ pc⁻³; McKee, Parravano & Hollenbach 2015), which sets
/// the vertical frequency √(4πGρ), and the scale length it falls with: the thin disc's.
const MIDPLANE_DENSITY_SOLAR_PC3: f64 = 0.097;
const MIDPLANE_DENSITY_SCALE_PC: f64 = 2600.0;
/// Radius (pc) inside which that density stops rising: the exponential disc ends at the bar.
const MIDPLANE_DENSITY_INNER_PC: f64 = 4000.0;
const G_PC3_PER_SOLAR_MYR2: f64 = 4.498_5e-3;

/// Mean mass (M☉) of the groups a cloud of `gas_solar` forms, and the largest: none if the cloud is too
/// small for one.
fn group_masses(gas_solar: f64) -> Option<(f64, f64)> {
    let max = GROUP_MAX_MASS.min(GROUP_CLOUD_SHARE * gas_solar);
    (max > 1.02 * GROUP_MIN_MASS).then(|| (log(max / GROUP_MIN_MASS) / (1.0 / GROUP_MIN_MASS - 1.0 / max), max))
}

pub fn formation_window_myr() -> f64 {
    (YOUNG_GROUP_AGE_GYR - MIN_GROUP_AGE_GYR) * 1000.0
}

pub fn group_max_radius_pc() -> f64 {
    18.0 * pow(GROUP_MAX_MASS / 300.0, 0.15) + 4.0 * ASSOCIATION_EXPANSION_PC_PER_MYR * formation_window_myr()
}

/// How far (pc) from the tile of its cloud a group's centre can be along one axis.
pub fn group_max_drift_pc() -> f64 {
    let drifting = 1000.0 * YOUNG_GROUP_AGE_GYR - EMBEDDED_MYR;
    MAX_CLOUD_RADIUS_PC + DRIFT_SIGMAS * MAX_DISPERSION_KM_S * KM_S_PC_MYR * drifting
}

#[derive(Clone, Debug)]
pub struct YoungGroup {
    /// (tile x, tile y, number of its cloud and of the group in it)
    pub id: [i64; 3],
    /// The **molecular cloud** it was born in.
    pub cloud: MolecularCloudId,
    pub member_seed: u64,
    /// Where it was born.
    pub birthplace_pc: [f64; 3],
    pub center_pc: [f64; 3],
    pub target_mass: f64,
    pub age_gyr: f64,
    pub feh: f64,
    pub radius_pc: f64,
    pub association: bool,
}

/// Star formation rate (M☉ yr⁻¹ kpc⁻²) at (x, y): the molecular gas there, as clouds are seeded, over its
/// **depletion time**.
pub fn formation_rate(x: f64, y: f64) -> f64 {
    let mut sum = 0.0;
    formation::expected_rates(x, y, |rate, _| sum += rate);
    1e6 * sum
}

/// Ring means of the disc's and the **central molecular zone**'s star formation rates (M☉ yr⁻¹ kpc⁻²).
fn ring_rates(radius: f64) -> [f64; 2] {
    // The gas arms' map averages to 1 over 512 azimuths, as many as its table has; the bar's lanes and ring
    // are a few hundred pc wide.
    let azimuths = if radius > formation::INNER_ZONES_PC { 512 } else { ((TAU * radius / 40.0) as usize).clamp(64, 720) };
    let mut sums = [0.0; 2];
    for k in 0..azimuths {
        let angle = TAU * (k as f64 + 0.5) / azimuths as f64;
        formation::expected_rates(radius * cos(angle), radius * sin(angle), |rate, masses| sums[(masses == CloudMasses::Central) as usize] += rate);
    }
    sums.map(|sum| 1e6 * sum / azimuths as f64)
}

/// Mean star formation rate (M☉ yr⁻¹ kpc⁻²) of the ring at `radius` pc, without the **central molecular
/// zone**.
pub fn disc_formation_rate(radius: f64) -> f64 {
    ring_rates(radius)[0]
}

/// The same of the **central molecular zone** alone.
pub fn central_formation_rate(radius: f64) -> f64 {
    ring_rates(radius)[1]
}

/// The Milky Way's *measured* star formation rate (M☉ yr⁻¹ kpc⁻²) at `radius` pc: Elia et al. 2022 Fig. 6
/// from 5 kpc out, with the inner disc's dip inside it. A check on [`disc_formation_rate`], which the
/// gas sets; nothing is formed by it.
pub fn measured_formation_rate(radius: f64) -> f64 {
    let kpc = radius / 1000.0;
    let inner_dip = 0.12 + 0.88 * smoothstep((kpc - 1.0) / 4.0);
    inner_dip * pow(10.0, -0.30 - 0.28 * kpc.max(5.0))
}

/// Expected number of young groups born per pc² at (x, y).
pub fn group_surface_density(x: f64, y: f64) -> f64 {
    static PER_MASS: OnceLock<[f64; 3]> = OnceLock::new();
    let per_mass = PER_MASS.get_or_init(|| CloudMasses::ALL.map(|law| law.mean(|gas| group_masses(gas).map_or(0.0, |(mean, _)| 1.0 / mean))));
    let mut sum = 0.0;
    formation::expected_rates(x, y, |rate, masses| sum += rate * per_mass[masses as usize]);
    sum * formation_window_myr() * 1e6
}

/// How far (pc) a group that left its cloud `myr` ago has moved along the plane and across it, per km/s.
fn drift_per_km_s(radius: f64, myr: f64) -> [f64; 2] {
    let circular = ROTATION_KM_S * KM_S_PC_MYR / hypot(radius, ROTATION_CORE_PC);
    let epicyclic = std::f64::consts::SQRT_2 * circular;
    let density = MIDPLANE_DENSITY_SOLAR_PC3 * exp((SOLAR_RADIUS_PC - radius.max(MIDPLANE_DENSITY_INNER_PC)) / MIDPLANE_DENSITY_SCALE_PC);
    // In a round potential, as at the centre, stars cross the plane as often as they go round it.
    let vertical = sqrt(2.0 * TAU * G_PC3_PER_SOLAR_MYR2 * density).max(circular);
    [epicyclic, vertical].map(|frequency| KM_S_PC_MYR * sin(frequency * myr) / frequency)
}

/// Bits of a group's index that count the groups of one cloud.
const CLOUD_GROUP_BITS: u32 = 14;

fn groups_of_cloud(seed: u64, tile: [i64; 2], cloud: &ParentCloud, out: &mut Vec<YoungGroup>) {
    let Some((mean_mass, max_mass)) = group_masses(cloud.gas_solar()) else { return };
    let mut rng = Rng::from_key(key(seed, b"young groups", &[cloud.id().as_u64() as i64]));
    let oldest = 1000.0 * YOUNG_GROUP_AGE_GYR;
    let spans = [(1000.0 * MIN_GROUP_AGE_GYR, EMBEDDED_MYR, cloud.rate_today()), (EMBEDDED_MYR, oldest, cloud.average_rate())];
    let mut number = 0;
    for (youngest, oldest, rate) in spans {
        for _ in 0..rng.poisson(rate * 1e6 * (oldest - youngest) / mean_mass) {
            let birthplace = cloud.birthplace(&mut rng);
            let target_mass = 1.0 / (1.0 / GROUP_MIN_MASS - rng.random() * (1.0 / GROUP_MIN_MASS - 1.0 / max_mass));
            let age_myr = youngest + rng.random() * (oldest - youngest);
            let radius = hypot(birthplace[0], birthplace[1]);
            let speed = [0; 3].map(|_| cloud.velocity_dispersion_km_s() * rng.gauss(0.0, 1.0).clamp(-DRIFT_SIGMAS, DRIFT_SIGMAS));
            let [planar, vertical] = drift_per_km_s(radius, (age_myr - EMBEDDED_MYR).max(0.0));
            let center = [birthplace[0] + planar * speed[0], birthplace[1] + planar * speed[1], birthplace[2] + vertical * speed[2]];
            let chemistry = POPULATIONS[0];
            let feh = rng.gauss(chemistry.mean_feh + thin_disc_iron_offset(radius), chemistry.sigma_feh);
            let association = age_myr >= 10.0 || rng.random() < 0.65;
            let mut extent = (if association { 18.0 } else { 4.0 }) * pow(target_mass / 300.0, 0.15);
            if association {
                // Truncation at four Plummer scale radii, growing at about 1 km/s (Wright et al. 2024).
                extent += 4.0 * ASSOCIATION_EXPANSION_PC_PER_MYR * (age_myr - 1000.0 * MIN_GROUP_AGE_GYR);
            }
            assert!(number < 1 << CLOUD_GROUP_BITS, "cloud {} forms too many groups to number", cloud.id());
            debug_assert!(
                (0..2).all(|i| { let to = center[i] - tile[i] as f64 * GROUP_TILE_PC; (-group_max_drift_pc()..GROUP_TILE_PC + group_max_drift_pc()).contains(&to) }),
                "a group drifted past the search margin"
            );
            out.push(YoungGroup {
                id: [tile[0], tile[1], cloud.number << CLOUD_GROUP_BITS | number],
                cloud: cloud.id(),
                member_seed: rng.next_u64(),
                birthplace_pc: birthplace,
                center_pc: center,
                target_mass,
                age_gyr: age_myr / 1000.0,
                feh,
                radius_pc: extent,
                association,
            });
            number += 1;
        }
    }
}

/// How many galaxy seeds' groups stay in memory: as many as media.
const SEEDS_KEPT: usize = 4;

/// One galaxy's groups, drawn a tile at a time as they are asked for.
struct Tiles(Vec<OnceLock<Vec<YoungGroup>>>);

impl Tiles {
    const SIDE: i64 = 2 * formation::GRID_HALF_TILES;

    fn of(seed: u64) -> Arc<Tiles> {
        static CACHE: PerSeed<Tiles> = PerSeed::new(SEEDS_KEPT);
        CACHE.get(seed, || Tiles((0..Self::SIDE * Self::SIDE).map(|_| OnceLock::new()).collect()))
    }

    fn get(&self, seed: u64, tile: [i64; 2]) -> &[YoungGroup] {
        let [i, j] = tile.map(|t| t + formation::GRID_HALF_TILES);
        if !(0..Self::SIDE).contains(&i) || !(0..Self::SIDE).contains(&j) {
            return &[];
        }
        self.0[(i * Self::SIDE + j) as usize].get_or_init(|| {
            let mut out = Vec::new();
            for cloud in formation::parent_clouds(seed, tile) {
                groups_of_cloud(seed, tile, &cloud, &mut out);
            }
            out
        })
    }
}

/// The groups born in the clouds of one tile, in the order of their ids.
pub fn groups_in_tile(seed: u64, tile: [i64; 2]) -> Vec<YoungGroup> {
    Tiles::of(seed).get(seed, tile).to_vec()
}

/// The groups that reach into a sphere.
pub fn groups_in_sphere(seed: u64, center: [f64; 3], radius: f64) -> Vec<YoungGroup> {
    let margin = radius + group_max_radius_pc() + group_max_drift_pc();
    let range = |axis: f64| floor((axis - margin) / GROUP_TILE_PC) as i64..=floor((axis + margin) / GROUP_TILE_PC) as i64;
    let tiles = Tiles::of(seed);
    let mut out = Vec::new();
    for tx in range(center[0]) {
        for ty in range(center[1]) {
            out.extend(tiles.get(seed, [tx, ty]).iter().filter(|group| distance(group.center_pc, center) <= radius + group.radius_pc).cloned());
        }
    }
    out
}

/// The group's members (Plummer sphere truncated at four scale radii), down to `minimum_mass`.
pub fn member_births(group: &YoungGroup, minimum_mass: f64) -> Vec<Birth> {
    member_births_filtered(group, minimum_mass, false)
}

/// As [`member_births`], also retaining low-mass runaway survivors whose massive (`≥ minimum_mass`)
/// companion exploded and left the system (Phase 5b.5), so supernova-remnant seeding never drops
/// disrupted massive binaries with low-mass companions.
pub fn massive_system_births(group: &YoungGroup, minimum_mass: f64) -> Vec<Birth> {
    member_births_filtered(group, minimum_mass, true)
}

fn member_births_filtered(group: &YoungGroup, minimum_mass: f64, keep_runaways: bool) -> Vec<Birth> {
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
            out.extend(
                system_members(birth, &member_key, index as u64)
                    .into_iter()
                    .filter(|m| m.initial_mass >= minimum_mass || (keep_runaways && m.evolution.runaway.is_some())),
            );
        }
        remaining -= mass;
        index += 1;
        if remaining < IMF_EDGES[0] {
            return out;
        }
    }
}
