//! Star formation in **molecular clouds** (#64, ADR 0006): how fast each turns its gas into stars, and
//! where in it the **young groups** ([`crate::clusters`]) are born.
//!
//! This is the one door between the medium and the young lineage, and it opens one way (ADR 0008):
//! clouds and their filaments are drawn from the galaxy seed alone, young groups from the clouds, and
//! **H II regions**, **superbubbles**, **supernova remnants** and **pillars** from the groups. Nothing
//! here may read a group or anything made of one.
//!
//! A cloud's groups younger than [`EMBEDDED_MYR`] formed at its rate today ([`rate`]), which follows
//! its dense gas. Older ones formed when its activity was another, so they follow its average
//! ([`ParentCloud::average_rate`]): both average to gas over **depletion time**.
//!
//! Near Sol the clouds are the catalogued ones, and every group there is born in one of them (ADR 0002):
//! embedded groups at the published rate where one is known, older ones at the cloud's average.
//! No cloud of today says what stood there 30 Myr ago, but the average is the measured one: Quintana,
//! Wright & Martínez García 2025 (MNRAS 538, 1367) count 2900 M☉ Myr⁻¹ within 1 kpc from its OB stars,
//! 0.9×10⁻³ M☉ yr⁻¹ kpc⁻², under half the solar circle's mean.

use super::filaments::DENSE_SHARE_MEAN;
use super::inner::{self, Zone};
use super::{CLOUD_TILE_PC, CloudRecord, MassLaw, MolecularCloudId, Phase, SOLAR_RADIUS_PC, SeedingLaws, Sites, catalogued_core, hierarchy, in_grid, molecular_arm_contrast, molecular_surface_density_radial, named_cloud, seeded_clouds, tile_slot};
use crate::medium::{MidplaneRipples, midplane_height};
use gx_core::Rng;
use gx_core::units::GAS_PER_HYDROGEN;
use libm::{atan2, exp, hypot, pow};

/// Side (pc) of the tiles clouds are seeded by.
pub(crate) const TILE_PC: f64 = CLOUD_TILE_PC;
/// Tiles from the galactic centre to the edge of the clouds' grid.
pub(crate) const GRID_HALF_TILES: i64 = super::GRID_HALF_TILES as i64;

/// Radius (pc) beyond which only the disc has molecular gas, no inner-galaxy zone.
pub(crate) const INNER_ZONES_PC: f64 = 5500.0;

/// How long (Myr) a young group stays where it formed: 2–3 Myr embedded in its cloud (Lada & Lada
/// 2003, ARA&A 41, 57), and 1–5 Myr from the first massive stars to the gas's dispersal (Chevance et
/// al. 2020). Published rates of nearby clouds count stars about this young (2 Myr).
pub(crate) const EMBEDDED_MYR: f64 = 3.0;

/// **Depletion time** (yr) of molecular gas, helium included: 0.46 Gyr at 5 kpc rising as e^{R/6.9 kpc}
/// to 0.77 at 8.5, 1.3 at 12 and 2.0 at 15 kpc. It is the Milky Way's own: Miville-Deschênes, Murray &
/// Lee 2017's 83 e^{−R/2.0 kpc} M☉ pc⁻² of H₂ (×1.36), fitted over 4–17 kpc, over Elia et al. 2022's
/// star formation rate 10^{−0.30 − 0.28 R} M☉ yr⁻¹ kpc⁻², fitted from 5 kpc out. Nearby galaxies' ~2 Gyr
/// (Leroy et al. 2013) would halve the Milky Way's rate or worse. It is held at its ends beyond those
/// radii: neither fit reaches there.
const DEPLETION_TIME_YR: f64 = 0.46e9;
const DEPLETION_RADIUS_PC: f64 = 5000.0;
const DEPLETION_SCALE_PC: f64 = 6900.0;
const DEPLETION_OUTER_PC: f64 = 17_000.0;

/// Depletion time (yr) of the **central molecular zone**, a special case: its gas is nearly all dense, and
/// forms stars at a tenth or less of the rate dense gas does elsewhere (Longmore et al. 2013, MNRAS 429,
/// 987). 4.8×10⁷ M☉ of gas (H₂ mass within the published 2–6×10⁷ M☉, helium added) over 0.09 M☉ yr⁻¹
/// (0.04–0.12 by box and tracer: Longmore et al. 2013; Elia et al. 2022).
pub const CENTRAL_DEPLETION_TIME_YR: f64 = 5.3e8;

/// Time (yr) the molecular gas at galactocentric `radius_pc` would take to turn into stars at the rate
/// it forms them, outside the **central molecular zone**.
pub fn depletion_time_yr(radius_pc: f64) -> f64 {
    DEPLETION_TIME_YR * exp((radius_pc.clamp(DEPLETION_RADIUS_PC, DEPLETION_OUTER_PC) - DEPLETION_RADIUS_PC) / DEPLETION_SCALE_PC)
}

fn average_rate(cloud: &CloudRecord) -> f64 {
    let c = cloud.centre_pc;
    let time = if cloud.id.is_central() { CENTRAL_DEPLETION_TIME_YR } else { depletion_time_yr(hypot(c[0], c[1])) };
    cloud.mass_solar * GAS_PER_HYDROGEN / time
}

/// A cloud's star formation rate today (M☉ yr⁻¹): the published one, or its average rate times its dense
/// share over the average cloud's. Stars form in dense gas (Lada, Lombardi & Alves 2010), so clouds of a
/// region differ as their dense shares do. How fast dense gas forms stars then falls outward with the
/// depletion time: 1.5 times Lada et al.'s 4.6×10⁻⁸ yr⁻¹ at 5 kpc, 1.05 at the Sun and 0.4 at 15 kpc,
/// against their factor of 1.8 of scatter.
pub(super) fn rate(cloud: &CloudRecord) -> f64 {
    cloud.stars.published_rate().unwrap_or_else(|| average_rate(cloud) * cloud.stars.dense_share / DENSE_SHARE_MEAN)
}

/// A molecular cloud as the birthplace of young groups.
pub(crate) struct ParentCloud {
    seed: u64,
    record: CloudRecord,
    /// Its number in its tile: distinct, and in the clouds' canonical order.
    pub number: i64,
}

/// Bits of a parent cloud's number that count clouds of one source, below those that tell the source.
const NUMBER_BITS: u32 = 14;

impl ParentCloud {
    fn new(seed: u64, record: CloudRecord) -> ParentCloud {
        let id = record.id;
        let (source, index) = match (id.catalogued_index(), id.named_index(), id.seeded_parts()) {
            (Some(index), _, _) => (Zone::ALL.len() + 1, index),
            (_, Some(index), _) => (Zone::ALL.len() + 2, index),
            (_, _, Some((_, _, index))) => ((index >> MolecularCloudId::ZONE_SHIFT) as usize, index as usize & ((1 << MolecularCloudId::ZONE_SHIFT) - 1)),
            _ => unreachable!("a molecular cloud is catalogued, named or seeded"),
        };
        assert!(index < 1 << NUMBER_BITS, "cloud {id} is number {index} of its tile");
        ParentCloud { seed, record, number: ((source << NUMBER_BITS) | index) as i64 }
    }

    pub fn id(&self) -> MolecularCloudId {
        self.record.id
    }

    /// Gas (M☉), helium included.
    pub fn gas_solar(&self) -> f64 {
        self.record.mass_solar * GAS_PER_HYDROGEN
    }

    /// Star formation rate (M☉ yr⁻¹) of the groups embedded in it.
    pub fn rate_today(&self) -> f64 {
        rate(&self.record)
    }

    /// Star formation rate (M☉ yr⁻¹) of the groups that have left it: its gas over the depletion time.
    pub fn average_rate(&self) -> f64 {
        average_rate(&self.record)
    }

    /// One-dimensional velocity dispersion (km/s) of its gas, and so of the groups born in it.
    pub fn velocity_dispersion_km_s(&self) -> f64 {
        inner::velocity_dispersion(self.record.radius_pc, self.record.id.is_central())
    }

    /// Where a group is born (galactocentric pc): at a **prestellar core** of a **filament** that forms
    /// them, filaments and cores drawn by mass.
    pub fn birthplace(&self, rng: &mut Rng) -> [f64; 3] {
        hierarchy::birthplace(self.seed, &self.record, || rng.random())
    }
}

/// Every cloud of one tile that young groups are born in, in the clouds' canonical order. Needs
/// nothing but the seed and the tile.
pub(crate) fn parent_clouds(seed: u64, [tx, ty]: [i64; 2]) -> Vec<ParentCloud> {
    let (Ok(tx), Ok(ty)) = (i32::try_from(tx), i32::try_from(ty)) else { return Vec::new() };
    if !in_grid(tx, ty) {
        return Vec::new();
    }
    let ripples = MidplaneRipples::new(seed);
    let seeded = seeded_clouds(seed, tx, ty, &|x, y| midplane_height(&ripples, x, y));
    let slot = tile_slot(tx, ty);
    let catalogued = Sites::get().catalogued[slot].iter().map(|&index| catalogued_core(seed, index));
    let named = Sites::get().named[slot].iter().map(|&index| named_cloud(seed, index));
    seeded
        .into_iter()
        .chain(catalogued.chain(named))
        .filter(|record| record.phase == Phase::Molecular && record.mass_solar > 0.0)
        .map(|record| ParentCloud::new(seed, record))
        .collect()
}

/// Expected star formation at (x, y) from the surface densities clouds are seeded by, before any is
/// drawn: calls `add` with the rate (M☉ yr⁻¹ pc⁻²) in clouds of each mass law.
pub(crate) fn expected_rates(x: f64, y: f64, mut add: impl FnMut(f64, CloudMasses)) {
    let radius = hypot(x, y);
    let laws = SeedingLaws::get();
    let time = depletion_time_yr(radius) / GAS_PER_HYDROGEN;
    let disc = molecular_surface_density_radial(radius) * molecular_arm_contrast(radius, atan2(y, x)) * laws.clouds_share;
    add(disc / time, if radius < SOLAR_RADIUS_PC { CloudMasses::Inner } else { CloudMasses::Outer });
    for zone in Zone::ALL {
        let [x0, x1, y0, y1] = zone.bounds();
        if !(x0..=x1).contains(&x) || !(y0..=y1).contains(&y) {
            continue;
        }
        if zone.central() {
            add(inner::cmz_surface_density(x, y) * GAS_PER_HYDROGEN / CENTRAL_DEPLETION_TIME_YR, CloudMasses::Central);
        } else {
            add(zone.surface_density(x, y) / time, CloudMasses::Inner);
        }
    }
}

/// The mass laws clouds are drawn from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum CloudMasses {
    Inner,
    Outer,
    Central,
}

impl CloudMasses {
    pub const ALL: [CloudMasses; 3] = [CloudMasses::Inner, CloudMasses::Outer, CloudMasses::Central];

    /// The mass-weighted mean over the law's clouds of `f`, given a cloud's gas (M☉, helium included).
    pub fn mean(self, f: impl Fn(f64) -> f64) -> f64 {
        let laws = SeedingLaws::get();
        let law: &MassLaw = match self {
            CloudMasses::Inner => &laws.inner,
            CloudMasses::Outer => &laws.outer,
            CloudMasses::Central => &laws.zones.central,
        };
        let (mut sum, mut mass) = (0.0, 0.0);
        const STEPS: usize = 4096;
        // Even steps in ln M: a law's share of clouds per step is its sampling function's inverse, so step
        // through its density instead.
        let step = libm::log(law.m_max / super::MASS_MIN_SOLAR) / STEPS as f64;
        for k in 0..STEPS {
            let m = super::MASS_MIN_SOLAR * exp(step * (k as f64 + 0.5));
            let slope = if m < super::MASS_TURNOVER_SOLAR { super::MASS_LOW_SLOPE } else { law.high_slope };
            let weight = m * m * pow(m / super::MASS_TURNOVER_SOLAR, slope);
            sum += weight * f(m * GAS_PER_HYDROGEN);
            mass += weight;
        }
        sum / mass
    }
}

/// How the arms crowd the clouds at (x, y), and so the star formation they carry: 1 on average around
/// each ring.
pub(crate) fn arm_contrast(x: f64, y: f64) -> f64 {
    molecular_arm_contrast(hypot(x, y), atan2(y, x))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_depletion_time_is_the_milky_way_s_measured_gas_over_its_measured_star_formation() {
        for (kpc, published) in [(5.0, 0.46), (8.5, 0.77), (12.0, 1.3), (15.0, 2.0)] {
            let time = depletion_time_yr(1000.0 * kpc) / 1e9;
            assert!((time / published - 1.0).abs() < 0.03, "{kpc} kpc: {time} Gyr");
            let gas = 83.0 * exp(-kpc / 2.0) * GAS_PER_HYDROGEN * 1e6;
            let stars = pow(10.0, -0.30 - 0.28 * kpc);
            assert!((time * 1e9 * stars / gas - 1.0).abs() < 0.03, "{kpc} kpc: {} Gyr measured", gas / stars / 1e9);
        }
        assert_eq!(depletion_time_yr(2000.0), depletion_time_yr(5000.0));
    }

    #[test]
    fn the_arm_half_of_the_rings_holds_one_and_a_half_times_the_gas_of_the_other_half() {
        let halves = |excess: f64| {
            let (mut arms, mut between) = (0.0, 0.0);
            for k in 0..140 {
                let radius = 5025.0 + 50.0 * k as f64;
                let ring = crate::morphology::GasArmRing::new(radius);
                let mut around: Vec<f64> = (0..1024).map(|k| ring.contrast(k as f64 * std::f64::consts::TAU / 1024.0, excess)).collect();
                around.sort_by(f64::total_cmp);
                let weight = radius * molecular_surface_density_radial(radius);
                between += weight * around[..512].iter().sum::<f64>();
                arms += weight * around[512..].iter().sum::<f64>();
            }
            arms / between
        };
        let ratio = halves(crate::medium::clouds::MOLECULAR_ARM_EXCESS);
        assert!((ratio - 1.5).abs() < 0.005, "{ratio}");
    }

    #[test]
    fn parent_clouds_are_the_medium_s_clouds() {
        let medium = crate::medium::Medium::new(42);
        let tile = |c: [f64; 3]| [(c[0] / TILE_PC).floor() as i64, (c[1] / TILE_PC).floor() as i64];
        for place in [[4500.0, 2300.0, 0.0], [0.0, 130.0, 0.0], [8000.0, 200.0, 0.0], [-9000.0, 400.0, 0.0]] {
            let parent_clouds = parent_clouds(42, tile(place));
            let today: Vec<_> = parent_clouds.iter().map(|n| (n.id(), n.record.centre_pc, n.record.mass_solar)).collect();
            let clouds: Vec<_> = medium.molecular_clouds().filter(|c| tile(c.centre_pc) == tile(place) && c.mass_solar > 0.0).map(|c| (c.id, c.centre_pc, c.mass_solar)).collect();
            assert_eq!(today, clouds);
            assert!(parent_clouds.windows(2).all(|w| w[0].number < w[1].number), "numbers follow the canonical order");
        }
    }
}
