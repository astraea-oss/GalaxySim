//! **Molecular clouds** (ADR 0001): discrete spheres of **molecular gas** and the **interstellar
//! dust** they carry, seeded per planar tile from the molecular surface density, plus the
//! **catalogued** clouds near Sol (ADR 0002, [`super::catalogue`]), each a molecular core inside an
//! atomic envelope. Seeded candidates at least as massive as the catalogues' completeness limit at
//! their position are dropped after their draws, so the rest of the galaxy keeps its clouds. Inside a
//! footprint the seeding budget above the limit is thereby handed to the catalogue, which holds the
//! real clouds there.
//!
//! In the bar region each zone of [`super::inner`] (the **central molecular zone**, the x₁ disc, the
//! **bar lanes** and the 3-kpc arms) seeds its own clouds from its own surface density, and the
//! named clouds of the central molecular zone are catalogued from published numbers (ADR 0002).
//!
//! Callers never see tiles or seeding; this module is private to `medium`. Every canonical value
//! uses only basic `f64` arithmetic and `libm` (ADR 0005).

mod complexes;
mod filaments;
mod hierarchy;
mod pillars;

pub(super) use complexes::Population;
pub(super) use pillars::{ShadowBody, ShadowIndex};
pub use pillars::{Pillar, PillarId};
pub use filaments::{CRITICAL_LINE_MASS, Filament, FilamentId, PrestellarCore, PrestellarCoreId};
pub(super) use filaments::TOTAL_PER_HYDROGEN;
use filaments::{DenseHit, StarFormation};

use super::catalogue::{Catalogue, heliocentric};
use super::inner::{self, NAMED_CLOUDS, Zone};
use super::{DUST_PER_HYDROGEN, Phase, dust_metallicity_scale, soft_min_with_power};
use crate::model::min_abs;
use crate::morphology::{self, SOLAR_RADIUS_PC};
use gx_core::Rng;
use gx_core::quadrature::GAUSS_LEGENDRE_8;
use gx_core::units::{HYDROGEN_CM2_PER_SOLAR_MASS_PC2, PC_CM};
use libm::{asin, atan2, cos, exp, floor, hypot, pow, sqrt};
use std::f64::consts::PI;

/// Opaque canonical identity of a discrete **molecular cloud**.
///
/// Packs a source-kind tag and canonical coordinates into 64 bits so **seeded** and future
/// **catalogued** molecular clouds (ADR 0002) share one ordered handle without exposing internal
/// storage or seeding details.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct MolecularCloudId(u64);

impl MolecularCloudId {
    const KIND_SEEDED: u64 = 1;
    const KIND_CATALOGUED: u64 = 2;
    /// A named cloud of the central molecular zone (ADR 0002 amendment).
    const KIND_NAMED: u64 = 3;
    /// Seeded clouds of a bar-region zone carry the zone in the top byte of their index.
    const ZONE_SHIFT: u32 = 24;
    const TILE_BITS: u32 = 14;
    const TILE_MASK: u64 = (1 << Self::TILE_BITS) - 1;
    const TILE_BIAS: i32 = 1 << (Self::TILE_BITS - 1);

    fn seeded(tx: i32, ty: i32, index: u32) -> MolecularCloudId {
        let ux = (tx + Self::TILE_BIAS) as u64;
        let uy = (ty + Self::TILE_BIAS) as u64;
        debug_assert!(ux <= Self::TILE_MASK && uy <= Self::TILE_MASK, "tile ({tx}, {ty}) out of id range");
        MolecularCloudId((Self::KIND_SEEDED << 60) | (ux << 46) | (uy << 32) | (index as u64))
    }

    fn catalogued(index: usize) -> MolecularCloudId {
        MolecularCloudId((Self::KIND_CATALOGUED << 60) | index as u64)
    }

    fn zone_seeded(tx: i32, ty: i32, zone: Zone, index: u32) -> MolecularCloudId {
        debug_assert!(index < 1 << Self::ZONE_SHIFT, "zone cloud index {index} out of range");
        Self::seeded(tx, ty, ((zone as u32) << Self::ZONE_SHIFT) | index)
    }

    fn named(index: usize) -> MolecularCloudId {
        MolecularCloudId((Self::KIND_NAMED << 60) | index as u64)
    }

    fn named_index(self) -> Option<usize> {
        ((self.0 >> 60) == Self::KIND_NAMED).then_some((self.0 & ((1 << 60) - 1)) as usize)
    }

    /// The bar-region zone of the cloud: named clouds belong to the central molecular zone.
    fn zone(self) -> Option<Zone> {
        if self.named_index().is_some() {
            return Some(Zone::CentralMolecularZone);
        }
        let (_, _, index) = self.seeded_parts()?;
        let tag = index >> Self::ZONE_SHIFT;
        Zone::ALL.into_iter().find(|&zone| zone as u32 == tag)
    }

    /// Whether the cloud belongs to the **central molecular zone**: one of its named clouds, or one
    /// seeded there.
    pub fn is_central(self) -> bool {
        self.zone() == Some(Zone::CentralMolecularZone)
    }

    fn catalogued_index(self) -> Option<usize> {
        ((self.0 >> 60) == Self::KIND_CATALOGUED).then_some((self.0 & ((1 << 60) - 1)) as usize)
    }

    fn seeded_parts(self) -> Option<(i32, i32, u32)> {
        if (self.0 >> 60) != Self::KIND_SEEDED {
            return None;
        }
        let tx = ((self.0 >> 46) & Self::TILE_MASK) as i32 - Self::TILE_BIAS;
        let ty = ((self.0 >> 32) & Self::TILE_MASK) as i32 - Self::TILE_BIAS;
        let index = self.0 as u32;
        Some((tx, ty, index))
    }

    /// Canonical 64-bit representation for logging and serialisation.
    pub fn as_u64(self) -> u64 {
        self.0
    }
}

impl std::fmt::Display for MolecularCloudId {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{:016x}", self.0)
    }
}

/// Public summary of one **molecular cloud**.
///
/// A **catalogued** cloud (ADR 0002) also has an atomic envelope of cold atomic gas around its
/// molecular core; a seeded one has none. A catalogued cloud whose whole column is too thin to
/// shield molecular gas has no core (zero molecular mass) but keeps its identity.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct MolecularCloud {
    pub id: MolecularCloudId,
    pub centre_pc: [f64; 3],
    /// Radius of the molecular gas (pc).
    pub radius_pc: f64,
    /// Molecular hydrogen mass (M☉, hydrogen only).
    pub mass_solar: f64,
    /// Radius (pc) and atomic hydrogen mass (M☉) of the atomic envelope: zero when seeded, the
    /// molecular radius and zero mass for a named cloud of the **central molecular zone**.
    pub envelope_radius_pc: f64,
    pub envelope_mass_solar: f64,
    /// Whether the cloud is **catalogued** (near Sol, or a named cloud of the **central molecular
    /// zone**) rather than **seeded**.
    pub catalogued: bool,
    /// One-dimensional velocity dispersion of its molecular gas (km/s), from the size–linewidth
    /// relation of its zone: about 4× larger at 10 pc in the **central molecular zone**.
    pub velocity_dispersion_km_s: f64,
    /// Star formation rate (M☉ yr⁻¹): published, for the catalogued clouds whose young stars have been
    /// counted; otherwise what its dense gas sustains (Lada, Lombardi & Alves 2010; a tenth of that in
    /// the **central molecular zone**). Its **filaments** follow from it: quiescent clouds
    /// have few and light ones, active clouds many supercritical ones with **prestellar cores**.
    pub star_formation_rate: f64,
    /// Share of its mass in supercritical filaments, the dense gas that forms its stars, on average
    /// over clouds with its star formation; at most 0.09.
    pub dense_share: f64,
    /// The published name of a named cloud: the **central molecular zone**'s (e.g. "Sgr B2") or a
    /// known **Bok globule** (e.g. "CB 68").
    pub name: Option<&'static str>,
    /// The bar-region zone the cloud belongs to, if any (named clouds belong to the **central
    /// molecular zone**).
    pub zone: Option<Zone>,
}

/// Molecular hydrogen and interstellar dust equivalent (depleted H at R₀) returned by internal
/// molecular cloud queries.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct GasDust {
    pub gas: f64,
    pub dust: f64,
}

impl GasDust {
    #[inline]
    pub(super) fn add_scaled(&mut self, hydrogen: f64, dust_per_h: f64) {
        self.gas += hydrogen;
        self.dust += hydrogen * dust_per_h;
    }

    #[inline]
    pub(super) fn scaled(self, factor: f64) -> GasDust {
        GasDust {
            gas: self.gas * factor,
            dust: self.dust * factor,
        }
    }
}

/// The gas of clouds and complexes, phase by phase: molecular hydrogen, the cold atomic gas of
/// catalogued clouds' envelopes, and the seeded complexes of the diffuse phases (#46), each with
/// the interstellar dust it carries.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct CloudGas {
    pub phase: [GasDust; super::PHASES],
}

impl CloudGas {
    #[inline]
    fn add_scaled(&mut self, phase: Phase, hydrogen: f64, dust_per_h: f64) {
        self.phase[phase as usize].add_scaled(hydrogen, dust_per_h);
    }

    pub(super) fn scaled(self, factor: f64) -> CloudGas {
        CloudGas { phase: self.phase.map(|p| p.scaled(factor)) }
    }

    pub(super) fn add(mut self, other: CloudGas) -> CloudGas {
        for (a, b) in self.phase.iter_mut().zip(other.phase) {
            a.gas += b.gas;
            a.dust += b.dust;
        }
        self
    }
}

/// Cloud gas and the containing molecular cloud identity at a point.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct PointMolecular {
    pub total: CloudGas,
    pub molecular_cloud: Option<MolecularCloudId>,
    pub filament: Option<FilamentId>,
    /// Hydrogen density (cm⁻³) of that filament's gas, its cores included.
    pub filament_density: f64,
    pub prestellar_core: Option<PrestellarCoreId>,
}

/// Axis-aligned 3D integration bounds in galactocentric parsecs.
#[derive(Clone, Copy)]
struct Bounds3 {
    x: [f64; 2],
    y: [f64; 2],
    z: [f64; 2],
}

/// Planar tile size (pc) for independent seeded molecular cloud generation.
const CLOUD_TILE_PC: f64 = 500.0;
/// Outer cutoff radius (pc) for disc molecular cloud seeding (beyond 25 kpc, Σ < 3×10⁻⁴ M☉ pc⁻²).
pub(super) const CLOUD_DISC_RADIUS_PC: f64 = 25_000.0;
/// Number of tiles from the origin along each axis (`-50..50` covers `[-25_000, +25_000] pc`).
const GRID_HALF_TILES: i32 = (CLOUD_DISC_RADIUS_PC / CLOUD_TILE_PC) as i32;
const GRID_SIDE: usize = (2 * GRID_HALF_TILES) as usize;

/// Molecular surface-density profile of the axisymmetric disc (seeding rate only, ADR 0001):
/// exponential outer falloff joined smoothly to the 1.3–3 kpc depression, which rises to the
/// **molecular ring** (`4.6–4.7 M☉ pc⁻²` near `4.5–5.5 kpc`, Nakanishi & Sofue 2006) and falls with
/// effective scale length `~2.0 kpc` across `3–17 kpc` (Miville-Deschênes, Murray & Lee 2017). The
/// depression holds Σ ≈ 3.5 M☉ pc⁻² in all (Nakanishi & Sofue 2006 Table 1: 3.5 ± 1.8 at 2–3 kpc and
/// 3.5 ± 1.6 at 3–4 kpc), of which the disc carries `MOLECULAR_INNER_BASE` and the 3-kpc arms and
/// **bar lanes** the rest; inside it the disc is cleared ([`inner::clearing`]) for the x₁ disc and the
/// **central molecular zone**, which seed their own clouds.
const MOLECULAR_EXP_NORM: f64 = 100.0;
const MOLECULAR_SCALE_LENGTH_PC: f64 = 1900.0;
const MOLECULAR_INNER_BASE: f64 = 2.0;
const MOLECULAR_RING_PLATEAU: f64 = 4.7;
const MOLECULAR_RING_RISE_PC: f64 = 3100.0;
const MOLECULAR_RING_SOFT_MIN_POWER: f64 = 10.0;
/// Radius (pc) near the peak of `molecular_surface_density_radial`, used only for Poisson thinning bounds.
const MOLECULAR_RING_PEAK_APPROX_PC: f64 = 4900.0;

/// Broad two-armed log-spiral modulation of molecular cloud seeding (Colombo et al. 2022:
/// arm-to-inter-arm mass ratio ≈ 1.5). `1 + A cos(2 Δφ)` gives arm-half/inter-arm-half mean ratio
/// `(1 + 2A/π) / (1 − 2A/π) = 1.49` at `A = 0.31`, with exact unit ring mean.
const MOLECULAR_ARM_AMPLITUDE: f64 = 0.31;
const MOLECULAR_ARM_START_PC: f64 = 3500.0;
const MOLECULAR_ARM_FULL_LOW_PC: f64 = 5000.0;
const MOLECULAR_ARM_FULL_HIGH_PC: f64 = 12_000.0;
const MOLECULAR_ARM_END_PC: f64 = 18_500.0;

/// Continuous broken power-law mass distribution `dN/dM`:
/// - Below `MASS_TURNOVER_SOLAR`: flattened low-mass tail (`γ_low = −0.35`) down to masses typical
///   of a **Bok globule** (`1 M☉`, diameter ~0.4 pc), putting the total seeded molecular cloud count
///   near Miville-Deschênes, Murray & Lee 2017's 8,107 without a mass-floor cutoff.
/// - Above `MASS_TURNOVER_SOLAR`: Rice et al. 2016 slopes (`−1.6` inner truncated at `10⁷ M☉`,
///   `−2.2` outer truncated at `1.5 × 10⁶ M☉`).
const MASS_MIN_SOLAR: f64 = 1.0;
const MASS_TURNOVER_SOLAR: f64 = 23_000.0;
const MASS_LOW_SLOPE: f64 = -0.35;
const MASS_INNER_SLOPE: f64 = -1.6;
const MASS_INNER_MAX_SOLAR: f64 = 1.0e7;
const MASS_OUTER_SLOPE: f64 = -2.2;
const MASS_OUTER_MAX_SOLAR: f64 = 1.5e6;

/// Size–mass relation `M = 36.7 R^2.2` (Miville-Deschênes, Murray & Lee 2017), with modest
/// zero-mean lognormal radius scatter clamped to `±0.30` so every molecular cloud radius stays
/// under one tile.
const SIZE_MASS_NORM: f64 = 36.7;
const SIZE_MASS_EXPONENT: f64 = 2.2;
/// That fit treats size and mass alike, over the whole catalogue; it makes the giants too large, since
/// their size at a given mass rises more slowly. Our own least-squares fit of log R on log M to the
/// catalogue's 2234 clouds above 10⁵ M☉ (3 < R_gal < 20 kpc; its Table 1) gives
/// `R = 31.3 (M / 10⁵ M☉)^0.368` pc (± 0.6 pc, ± 0.011, 0.20 dex about it), and clouds follow whichever
/// relation is smaller: the two meet at 1.8×10⁴ M☉. Smaller clouds' sizes are at the survey's beam.
///
/// Clouds are round: the same catalogue's height over length along the plane, beam removed, is
/// 1.02 ± 0.01 at 20–60 pc, 1.04 ± 0.02 at 60–100 pc and 1.00 ± 0.03 at 100–130 pc, and 0.87 ± 0.05
/// only for its 78 clouds beyond.
const GIANT_RADIUS_PC: f64 = 31.3;
const GIANT_RADIUS_EXPONENT: f64 = 0.368;
const RADIUS_LOG_SCATTER: f64 = 0.10;
const RADIUS_LOG_SCATTER_CLAMP: f64 = 0.30;

/// Vertical dispersion (pc) of the molecular layer, `A + B (R/R₀)⁴`: 51 pc at `R₀` (full width at
/// half maximum 120 pc, Bronfman et al. 1988) and 76 pc over 12–15 kpc (180 pc, Nakanishi & Sofue
/// 2006). A cloud's own gas fills part of the layer, so its centre strays only as far as makes up the
/// rest and giants keep closest to the mid-plane, as they do in Miville-Deschênes et al. 2017's
/// catalogue: at 7–8 kpc, 38–41 pc above 10⁵ M☉ and 50–52 pc at 10⁴–10⁵ M☉.
const LAYER_SIGMA_Z_BASE_PC: f64 = 46.8;
const LAYER_SIGMA_Z_FLARE_PC: f64 = 4.2;
/// Dispersion of a molecular cloud's gas along one axis over its radius, `√(⟨r²⟩/3)`, with its first
/// clumps spread as [`hierarchy`] lays them out.
const CLOUD_SIGMA: f64 = 0.37;
const CENTRE_SIGMA_Z_CAP_RADIUS_PC: f64 = 15_000.0;
const CENTRE_SIGMA_Z_MAX_SIGMAS: f64 = 5.0;

/// Hydrogen nuclei in `1 M☉` divided by `1 pc³` (units: `cm⁻³ pc³` per `M☉`).
pub(super) const HYDROGEN_CM3_PC3_PER_SOLAR_MASS: f64 = HYDROGEN_CM2_PER_SOLAR_MASS_PC2 / PC_CM;

/// Axisymmetric molecular hydrogen surface density (M☉ pc⁻², hydrogen only) used solely as the
/// molecular cloud seeding rate (ADR 0001).
pub(super) fn molecular_surface_density_radial(radius: f64) -> f64 {
    if radius >= CLOUD_DISC_RADIUS_PC {
        return 0.0;
    }
    let outer = MOLECULAR_EXP_NORM * exp(-radius / MOLECULAR_SCALE_LENGTH_PC);
    let x = radius / MOLECULAR_RING_RISE_PC;
    let x2 = x * x;
    let inner = MOLECULAR_INNER_BASE + (MOLECULAR_RING_PLATEAU - MOLECULAR_INNER_BASE) * (1.0 - exp(-x2 * x2 * x2));
    soft_min_with_power(inner, outer, MOLECULAR_RING_SOFT_MIN_POWER) * inner::clearing(radius)
}

/// Broad two-armed log-spiral contrast for molecular cloud seeding, with exact unit ring mean.
fn molecular_arm_contrast(radius: f64, azimuth: f64) -> f64 {
    if radius <= MOLECULAR_ARM_START_PC || radius >= MOLECULAR_ARM_END_PC {
        return 1.0;
    }
    let mut strength = MOLECULAR_ARM_AMPLITUDE
        * morphology::smooth_transition((radius - MOLECULAR_ARM_START_PC) / (MOLECULAR_ARM_FULL_LOW_PC - MOLECULAR_ARM_START_PC));
    strength *= morphology::smooth_transition((MOLECULAR_ARM_END_PC - radius) / (MOLECULAR_ARM_END_PC - MOLECULAR_ARM_FULL_HIGH_PC));
    let phase = morphology::stellar_arm_phase(radius);
    1.0 + strength * cos(2.0 * (azimuth - phase))
}

/// Molecular surface density (M☉ pc⁻²) of the disc that seeds clouds and **Bok globules** at (x, y).
pub(super) fn seeding_surface_density(x: f64, y: f64) -> f64 {
    let radius = hypot(x, y);
    molecular_surface_density_radial(radius) * molecular_arm_contrast(radius, atan2(y, x))
}

/// An upper bound of [`seeding_surface_density`] over the tile of this corner and side (pc).
pub(super) fn seeding_bound([x0, y0]: [f64; 2], side: f64) -> f64 {
    let r_min = hypot(min_abs(x0, x0 + side), min_abs(y0, y0 + side));
    if r_min >= CLOUD_DISC_RADIUS_PC {
        return 0.0;
    }
    let r_max = hypot(x0.abs().max((x0 + side).abs()), y0.abs().max((y0 + side).abs()));
    let sigma = [r_min, r_max, MOLECULAR_RING_PEAK_APPROX_PC.clamp(r_min, r_max)].map(molecular_surface_density_radial).into_iter().fold(0.0, f64::max);
    let arms = if r_max <= MOLECULAR_ARM_START_PC || r_min >= MOLECULAR_ARM_END_PC { 1.0 } else { 1.0 + MOLECULAR_ARM_AMPLITUDE };
    1.02 * sigma * arms
}

/// Height (pc) about the gas mid-plane of the centre of a cloud far smaller than the molecular layer is
/// thick, drawn at (x, y).
pub(super) fn centre_offset(rng: &mut Rng, x: f64, y: f64) -> f64 {
    let sigma_z = cloud_centre_sigma_z(hypot(x, y), 0.0);
    rng.gauss(0.0, sigma_z).clamp(-CENTRE_SIGMA_Z_MAX_SIGMAS * sigma_z, CENTRE_SIGMA_Z_MAX_SIGMAS * sigma_z)
}

/// Whether a cloud of hydrogen mass `mass_solar` at `p` is left to the catalogues near Sol: one they
/// would have found, or one inside the Local Bubble's cavity or Loop I's interior.
pub(super) fn unseeded_near_sol(p: [f64; 3], mass_solar: f64) -> bool {
    mass_solar >= Catalogue::get().completeness_mass(heliocentric(p)) || super::local::bubble_at(p).is_some()
}

/// ∫ n_H dV (cm⁻³ pc³) over a box of a `(1 − r²/R²)²` sphere holding `total`.
pub(super) fn sphere_in_box(centre_pc: [f64; 3], radius_pc: f64, total: f64, lo: [f64; 3], hi: [f64; 3]) -> f64 {
    let sphere = CloudRecord::new(MolecularCloudId(0), Phase::Molecular, centre_pc, radius_pc, total / HYDROGEN_CM3_PC3_PER_SOLAR_MASS);
    hierarchy::sphere_box(&sphere, Bounds3 { x: [lo[0], hi[0]], y: [lo[1], hi[1]], z: [lo[2], hi[2]] })
}

/// Parameters of one broken power-law mass distribution on `[MASS_MIN_SOLAR, m_max]`.
#[derive(Clone, Copy)]
struct MassLaw {
    high_slope: f64,
    m_max: f64,
    low_weight: f64,
    total_weight: f64,
    mean_mass: f64,
}

impl MassLaw {
    fn new(high_slope: f64, m_max: f64) -> MassLaw {
        let low_weight = power_integral(MASS_MIN_SOLAR, MASS_TURNOVER_SOLAR, MASS_LOW_SLOPE);
        let high_weight = power_integral(MASS_TURNOVER_SOLAR, m_max, high_slope);
        let low_mass = power_integral(MASS_MIN_SOLAR, MASS_TURNOVER_SOLAR, MASS_LOW_SLOPE + 1.0) * MASS_TURNOVER_SOLAR;
        let high_mass = power_integral(MASS_TURNOVER_SOLAR, m_max, high_slope + 1.0) * MASS_TURNOVER_SOLAR;
        let total_weight = low_weight + high_weight;
        MassLaw {
            high_slope,
            m_max,
            low_weight,
            total_weight,
            mean_mass: (low_mass + high_mass) / total_weight,
        }
    }

    fn sample(&self, unit_sample: f64) -> f64 {
        let u = unit_sample * self.total_weight;
        if u < self.low_weight {
            let p = MASS_LOW_SLOPE + 1.0;
            let a = pow(MASS_MIN_SOLAR / MASS_TURNOVER_SOLAR, p);
            let b = a + u * p / MASS_TURNOVER_SOLAR;
            (MASS_TURNOVER_SOLAR * pow(b.max(0.0), 1.0 / p)).clamp(MASS_MIN_SOLAR, MASS_TURNOVER_SOLAR)
        } else {
            let u2 = u - self.low_weight;
            let p = self.high_slope + 1.0;
            let b = 1.0 + u2 * p / MASS_TURNOVER_SOLAR;
            (MASS_TURNOVER_SOLAR * pow(b.max(0.0), 1.0 / p)).clamp(MASS_TURNOVER_SOLAR, self.m_max)
        }
    }
}

/// `∫_a^b (M / M_turn)^g dM` for `g ≠ −1`.
fn power_integral(a: f64, b: f64, g: f64) -> f64 {
    let p = g + 1.0;
    MASS_TURNOVER_SOLAR / p * (pow(b / MASS_TURNOVER_SOLAR, p) - pow(a / MASS_TURNOVER_SOLAR, p))
}

/// Median radius (pc) of a disc molecular cloud of this mass.
fn cloud_radius(mass_solar: f64) -> f64 {
    pow(mass_solar / SIZE_MASS_NORM, 1.0 / SIZE_MASS_EXPONENT).min(GIANT_RADIUS_PC * pow(mass_solar / 1.0e5, GIANT_RADIUS_EXPONENT))
}

/// Vertical dispersion (pc) of the centres of molecular clouds of radius `cloud_radius_pc` at
/// galactocentric `radius`.
fn cloud_centre_sigma_z(radius: f64, cloud_radius_pc: f64) -> f64 {
    let r = radius.min(CENTRE_SIGMA_Z_CAP_RADIUS_PC) / SOLAR_RADIUS_PC;
    let r2 = r * r;
    let layer = LAYER_SIGMA_Z_BASE_PC + LAYER_SIGMA_Z_FLARE_PC * r2 * r2;
    let own = CLOUD_SIGMA * cloud_radius_pc;
    sqrt((layer * layer - own * own).max(0.0))
}

/// Internal representation of one sphere of cloud gas: a seeded molecular cloud, or a catalogued
/// cloud's molecular core or atomic envelope (which share the cloud's id).
///
/// Density profile: `ρ(r) = central_n_h · (1 − r²/R²)²` for `r < R`, `0` for `r ≥ R`, where
/// `∫ ρ dV = (32/105) π R³ central_n_h = total_h_vol`.
#[derive(Clone, Copy, Debug)]
struct CloudRecord {
    id: MolecularCloudId,
    /// [`Phase::Molecular`], or [`Phase::ColdAtomic`] for a catalogued envelope.
    phase: Phase,
    centre_pc: [f64; 3],
    radius_pc: f64,
    inv_r2: f64,
    mass_solar: f64,
    /// Central hydrogen nuclei density (cm⁻³).
    central_n_h: f64,
    /// Volume integral `∫ n_H dV` (cm⁻³ pc³).
    total_h_vol: f64,
    /// Interstellar dust per H relative to fully depleted gas at R₀ (already includes radial metallicity scale).
    dust_per_h: f64,
    /// The state of a molecular cloud's star formation, which sets its filaments; none in other gas.
    stars: StarFormation,
}

impl CloudRecord {
    fn new(id: MolecularCloudId, phase: Phase, centre_pc: [f64; 3], radius_pc: f64, mass_solar: f64) -> CloudRecord {
        let total_h_vol = mass_solar * HYDROGEN_CM3_PC3_PER_SOLAR_MASS;
        let r3 = radius_pc * radius_pc * radius_pc;
        CloudRecord {
            id,
            phase,
            centre_pc,
            radius_pc,
            inv_r2: 1.0 / (radius_pc * radius_pc),
            mass_solar,
            central_n_h: total_h_vol * (105.0 / (32.0 * PI * r3)),
            total_h_vol,
            dust_per_h: DUST_PER_HYDROGEN[phase as usize] * dust_metallicity_scale(hypot(centre_pc[0], centre_pc[1])),
            stars: StarFormation::default(),
        }
    }

    /// The molecular gas of a cloud, with the filaments its star formation gives it.
    fn molecular(seed: u64, id: MolecularCloudId, centre_pc: [f64; 3], radius_pc: f64, mass_solar: f64) -> CloudRecord {
        CloudRecord { stars: StarFormation::of(seed, id, radius_pc), ..CloudRecord::new(id, Phase::Molecular, centre_pc, radius_pc, mass_solar) }
    }

    fn seeded_summary(&self) -> MolecularCloud {
        MolecularCloud {
            id: self.id,
            centre_pc: self.centre_pc,
            radius_pc: self.radius_pc,
            mass_solar: self.mass_solar,
            // A named cloud's published mass and radius are its whole cloud: no separate envelope.
            envelope_radius_pc: if self.id.named_index().is_some() { self.radius_pc } else { 0.0 },
            envelope_mass_solar: 0.0,
            catalogued: self.id.named_index().is_some(),
            velocity_dispersion_km_s: inner::velocity_dispersion(self.radius_pc, self.id.is_central()),
            star_formation_rate: self.stars.rate(self.mass_solar, self.id.is_central()),
            dense_share: self.stars.dense_share,
            name: self.id.named_index().map(|index| NAMED_CLOUDS[index].name),
            zone: self.id.zone(),
        }
    }

    /// Local molecular hydrogen density (cm⁻³) at `p`, or `0.0` outside the molecular cloud.
    #[inline]
    fn density_at(&self, p: [f64; 3]) -> f64 {
        let dx = p[0] - self.centre_pc[0];
        let dy = p[1] - self.centre_pc[1];
        let dz = p[2] - self.centre_pc[2];
        let u2 = (dx * dx + dy * dy + dz * dz) * self.inv_r2;
        if u2 >= 1.0 {
            return 0.0;
        }
        let w = 1.0 - u2;
        self.central_n_h * w * w
    }

    /// Exact closed-form chord integral `∫ n_H ds` (cm⁻³ pc) along the line segment
    /// `from + s * dir` for `s ∈ [0, length]` (`dir` unit length).
    #[inline]
    fn chord_integral(&self, from: [f64; 3], dir: [f64; 3], length: f64) -> f64 {
        let ocx = self.centre_pc[0] - from[0];
        let ocy = self.centre_pc[1] - from[1];
        let ocz = self.centre_pc[2] - from[2];
        let s_mid = ocx * dir[0] + ocy * dir[1] + ocz * dir[2];
        if s_mid + self.radius_pc <= 0.0 || s_mid - self.radius_pc >= length {
            return 0.0;
        }
        // Perpendicular offset computed from closest point to avoid cancellation on long rays.
        let px = from[0] + s_mid * dir[0] - self.centre_pc[0];
        let py = from[1] + s_mid * dir[1] - self.centre_pc[1];
        let pz = from[2] + s_mid * dir[2] - self.centre_pc[2];
        let b2 = px * px + py * py + pz * pz;
        let r2 = self.radius_pc * self.radius_pc;
        if b2 >= r2 {
            return 0.0;
        }
        let half_chord = sqrt(r2 - b2);
        let q_lo = (-s_mid).max(-half_chord);
        let q_hi = (length - s_mid).min(half_chord);
        if q_lo >= q_hi {
            return 0.0;
        }
        let a = 1.0 - b2 * self.inv_r2;
        self.central_n_h * (chord_antideriv(q_hi, a, self.inv_r2) - chord_antideriv(q_lo, a, self.inv_r2))
    }

    /// Volume integral `∫ n_H dV` (cm⁻³ pc³) over the axis-aligned box `bounds`.
    ///
    /// Exact `O(1)` total mass when the molecular cloud is fully contained; analytic `z`-antiderivative
    /// plus exact-breakpoint adaptive 8-point Gauss–Legendre in `x` and `y` when partially overlapping.
    fn box_integral(&self, bounds: Bounds3) -> f64 {
        let r = self.radius_pc;
        let ax = (bounds.x[0] - self.centre_pc[0]).max(-r);
        let bx = (bounds.x[1] - self.centre_pc[0]).min(r);
        let ay = (bounds.y[0] - self.centre_pc[1]).max(-r);
        let by = (bounds.y[1] - self.centre_pc[1]).min(r);
        let az = (bounds.z[0] - self.centre_pc[2]).max(-r);
        let bz = (bounds.z[1] - self.centre_pc[2]).min(r);
        if ax >= bx || ay >= by || az >= bz {
            return 0.0;
        }
        if ax <= -r && bx >= r && ay <= -r && by >= r && az <= -r && bz >= r {
            return self.total_h_vol;
        }

        let r2 = r * r;
        let inv_r2 = self.inv_r2;
        let eps = 1e-15 * r;

        let mut xbreaks = [0.0_f64; 18];
        let mut nx = 2usize;
        xbreaks[0] = ax;
        xbreaks[1] = bx;
        let mut push_x = |v: f64| {
            if v > ax + eps && v < bx - eps {
                xbreaks[nx] = v;
                nx += 1;
            }
        };
        for v in [ay, by, az, bz] {
            let rem = r2 - v * v;
            if rem > 0.0 {
                let xk = sqrt(rem);
                push_x(-xk);
                push_x(xk);
            }
        }
        for y in [ay, by] {
            for z in [az, bz] {
                let rem = r2 - y * y - z * z;
                if rem > 0.0 {
                    let xk = sqrt(rem);
                    push_x(-xk);
                    push_x(xk);
                }
            }
        }
        xbreaks[..nx].sort_by(f64::total_cmp);

        let sphere_scale = (8.0 / 15.0) * inv_r2 * inv_r2;

        let y_int = |dx: f64| -> f64 {
            let rem_x = r2 - dx * dx;
            if rem_x <= 0.0 {
                return 0.0;
            }
            let c = sqrt(rem_x);
            let a0 = rem_x * inv_r2;
            let ylo = ay.max(-c);
            let yhi = by.min(c);
            if ylo >= yhi {
                return 0.0;
            }
            let mut ybreaks = [0.0_f64; 6];
            let mut ny = 2usize;
            ybreaks[0] = ylo;
            ybreaks[1] = yhi;
            for z in [az, bz] {
                let rem_z = rem_x - z * z;
                if rem_z > 0.0 {
                    let yk = sqrt(rem_z);
                    if -yk > ylo + eps && -yk < yhi - eps {
                        ybreaks[ny] = -yk;
                        ny += 1;
                    }
                    if yk > ylo + eps && yk < yhi - eps {
                        ybreaks[ny] = yk;
                        ny += 1;
                    }
                }
            }
            ybreaks[..ny].sort_by(f64::total_cmp);

            let mut total_y = 0.0;
            for pair in ybreaks[..ny].windows(2) {
                let (ya, yb) = (pair[0], pair[1]);
                if yb <= ya + eps {
                    continue;
                }
                let ym = 0.5 * (ya + yb);
                let s_max = sqrt((rem_x - ym * ym).max(0.0));
                if az >= s_max || bz <= -s_max {
                    continue;
                }
                let hi = if bz < s_max {
                    int_const_z(yb, bz, a0, inv_r2) - int_const_z(ya, bz, a0, inv_r2)
                } else {
                    sphere_scale * (integral_pow_five_halves(yb, c) - integral_pow_five_halves(ya, c))
                };
                let lo = if az > -s_max {
                    int_const_z(yb, az, a0, inv_r2) - int_const_z(ya, az, a0, inv_r2)
                } else {
                    -sphere_scale * (integral_pow_five_halves(yb, c) - integral_pow_five_halves(ya, c))
                };
                total_y += hi - lo;
            }
            total_y
        };

        let mut total_x = 0.0;
        for pair in xbreaks[..nx].windows(2) {
            let (xa, xb) = (pair[0], pair[1]);
            if xb - xa <= eps {
                continue;
            }
            total_x += integrate_gl8(&y_int, xa, xb, 1e-11);
        }
        self.central_n_h * total_x
    }
}

/// Exact antiderivative `∫ (c² − y²)^(5/2) dy` via the substitution `y = c sin θ`.
#[inline]
fn integral_pow_five_halves(y: f64, c: f64) -> f64 {
    let s = (y / c).clamp(-1.0, 1.0);
    let t2 = (1.0 - s * s).max(0.0);
    let t = sqrt(t2);
    let h = (5.0 / 16.0) * asin(s) + s * t * (5.0 / 16.0 + t2 * (5.0 / 24.0 + t2 * (1.0 / 6.0)));
    let c2 = c * c;
    c2 * c2 * c2 * h
}

/// Exact antiderivative `∫ chord_antideriv(z, a0 − y²/R², 1/R²) dy` for constant `z`.
#[inline]
fn int_const_z(y: f64, z: f64, a0: f64, inv_r2: f64) -> f64 {
    let u2 = z * z * inv_r2;
    let c0 = a0 * a0 - (2.0 / 3.0) * a0 * u2 + 0.2 * u2 * u2;
    let c2 = (-2.0 * a0 + (2.0 / 3.0) * u2) * inv_r2;
    let c4 = inv_r2 * inv_r2;
    let y2 = y * y;
    z * y * (c0 + y2 * (c2 / 3.0 + y2 * (c4 * 0.2)))
}

fn gl8_1d(f: &impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let mid = 0.5 * (a + b);
    let half = 0.5 * (b - a);
    let mut sum = 0.0;
    for (u, w) in GAUSS_LEGENDRE_8 {
        sum += w * f(mid + half * u);
    }
    half * sum
}

fn integrate_gl8(f: &impl Fn(f64) -> f64, a: f64, b: f64, tol: f64) -> f64 {
    let whole = gl8_1d(f, a, b);
    let abs_floor = (tol * whole.abs()).max(1e-300);
    adaptive_gl8(f, a, b, whole, tol, abs_floor, 0)
}

fn adaptive_gl8(f: &impl Fn(f64) -> f64, a: f64, b: f64, whole: f64, tol: f64, abs_floor: f64, depth: u32) -> f64 {
    let mid = 0.5 * (a + b);
    let left = gl8_1d(f, a, mid);
    let right = gl8_1d(f, mid, b);
    let halves = left + right;
    if depth >= 8 || (halves - whole).abs() <= (tol * halves.abs()).max(abs_floor) {
        return halves;
    }
    adaptive_gl8(f, a, mid, left, tol, 0.5 * abs_floor, depth + 1)
        + adaptive_gl8(f, mid, b, right, tol, 0.5 * abs_floor, depth + 1)
}

/// Antiderivative `∫ (a − q²/R²)² dq = q (a² − (2/3) a q²/R² + (1/5) q⁴/R⁴)`.
#[inline]
pub(super) fn chord_antideriv(q: f64, a: f64, inv_r2: f64) -> f64 {
    let u2 = q * q * inv_r2;
    q * (a * a - (2.0 / 3.0) * a * u2 + 0.2 * u2 * u2)
}

#[derive(Clone, Copy, Debug, Default)]
struct TileCell {
    start: u32,
    len: u32,
    max_radius: f64,
    min_z: f64,
    max_z: f64,
}

impl TileCell {
    #[inline]
    fn slice<'a>(&self, clouds: &'a [CloudRecord]) -> &'a [CloudRecord] {
        &clouds[self.start as usize..(self.start + self.len) as usize]
    }
}

/// Dense spatial index over every molecular cloud, seeded and catalogued, for one galaxy seed.
#[derive(Debug)]
pub(super) struct CloudIndex {
    /// Galaxy seed, keying every cloud's sub-clumps.
    seed: u64,
    clouds: Vec<CloudRecord>,
    /// Every cloud's summary in canonical order: tile by tile, seeded then catalogued.
    summaries: Vec<MolecularCloud>,
    /// Catalogued clouds' summaries by catalogue index.
    catalogued: Vec<MolecularCloud>,
    /// Named central molecular zone clouds' summaries by index.
    named: Vec<MolecularCloud>,
    tiles: Vec<TileCell>,
    global_max_radius: f64,
    global_min_z: f64,
    global_max_z: f64,
}

/// One cloud or complex, to be drawn piece by piece (see [`super::pieces`]).
#[derive(Clone, Copy)]
pub(super) struct CloudBody<'a> {
    seed: u64,
    record: &'a CloudRecord,
}

impl CloudBody<'_> {
    pub fn bound(&self) -> ([f64; 3], f64) {
        (self.record.centre_pc, self.record.radius_pc)
    }

    /// Hands `visit` each sphere's centre, radius (pc), dust-equivalent hydrogen (cm⁻³ pc³) and
    /// whether it is molecular; see [`super::pieces::DustBody::draw`].
    pub fn draw(&self, view: &impl Fn([f64; 3], f64) -> Option<f64>, visit: &mut impl FnMut([f64; 3], f64, f64, bool)) {
        let (dust, molecular) = (self.record.dust_per_h, self.record.phase == Phase::Molecular);
        hierarchy::draw(self.seed, self.record, view, &mut |centre, radius, total| visit(centre, radius, total * dust, molecular));
    }
}

impl CloudIndex {
    pub fn bodies(&self) -> impl Iterator<Item = CloudBody<'_>> {
        self.clouds.iter().map(|record| CloudBody { seed: self.seed, record })
    }

    pub fn build(seed: u64, midplane_pc: impl Fn(f64, f64) -> f64) -> CloudIndex {
        let catalogue = Catalogue::get();
        // Catalogued clouds by tile; their records follow the tile's seeded clouds.
        let mut catalogued_by_tile: Vec<Vec<usize>> = vec![Vec::new(); GRID_SIDE * GRID_SIDE];
        let mut catalogued = Vec::with_capacity(catalogue.clouds.len());
        for (index, c) in catalogue.clouds.iter().enumerate() {
            let stars = StarFormation::catalogued(seed, MolecularCloudId::catalogued(index), c.molecular_radius_pc, c.molecular_mass_solar, c.star_formation_rate);
            let (tx, ty) = (floor(c.centre_pc[0] / CLOUD_TILE_PC) as i32, floor(c.centre_pc[1] / CLOUD_TILE_PC) as i32);
            assert!(in_grid(tx, ty), "catalogued cloud {index} outside the cloud grid");
            catalogued_by_tile[tile_slot(tx, ty)].push(index);
            catalogued.push(MolecularCloud {
                id: MolecularCloudId::catalogued(index),
                centre_pc: c.centre_pc,
                radius_pc: c.molecular_radius_pc,
                mass_solar: c.molecular_mass_solar,
                envelope_radius_pc: c.radius_pc,
                envelope_mass_solar: c.mass_solar - c.molecular_mass_solar,
                catalogued: true,
                velocity_dispersion_km_s: inner::velocity_dispersion(c.molecular_radius_pc, false),
                star_formation_rate: stars.rate(c.molecular_mass_solar, false),
                dense_share: stars.dense_share,
                name: c.name.as_deref(),
                zone: None,
            });
        }
        let mut named_by_tile: Vec<Vec<usize>> = vec![Vec::new(); GRID_SIDE * GRID_SIDE];
        let mut named = Vec::with_capacity(NAMED_CLOUDS.len());
        for (index, c) in NAMED_CLOUDS.iter().enumerate() {
            let centre = c.centre_pc();
            let (tx, ty) = (floor(centre[0] / CLOUD_TILE_PC) as i32, floor(centre[1] / CLOUD_TILE_PC) as i32);
            named_by_tile[tile_slot(tx, ty)].push(index);
            named.push(CloudRecord::molecular(seed, MolecularCloudId::named(index), centre, c.radius_pc, c.hydrogen_mass()));
        }
        let inner_law = MassLaw::new(MASS_INNER_SLOPE, MASS_INNER_MAX_SOLAR);
        let outer_law = MassLaw::new(MASS_OUTER_SLOPE, MASS_OUTER_MAX_SOLAR);
        let zones = ZoneLaws { disc: inner_law, central: MassLaw::new(MASS_INNER_SLOPE, inner::CMZ_CLOUD_MAX_MASS), central_norm: inner::cmz_size_mass_norm() };
        // The share of the seeding budget that **Bok globules** hold.
        let clouds_share = 1.0 - super::globules::mass_share();
        let min_mean_mass = inner_law.mean_mass.min(outer_law.mean_mass);

        let mut clouds = Vec::with_capacity(10_000);
        let mut summaries = Vec::with_capacity(10_000);
        let mut tiles = vec![TileCell::default(); GRID_SIDE * GRID_SIDE];
        let mut global_max_radius = 0.0_f64;
        let mut global_min_z = f64::INFINITY;
        let mut global_max_z = f64::NEG_INFINITY;

        for tx in -GRID_HALF_TILES..GRID_HALF_TILES {
            let x0 = tx as f64 * CLOUD_TILE_PC;
            for ty in -GRID_HALF_TILES..GRID_HALF_TILES {
                let y0 = ty as f64 * CLOUD_TILE_PC;
                let r_min = hypot(min_abs(x0, x0 + CLOUD_TILE_PC), min_abs(y0, y0 + CLOUD_TILE_PC));
                if r_min >= CLOUD_DISC_RADIUS_PC {
                    continue;
                }
                let r_max = hypot(x0.abs().max((x0 + CLOUD_TILE_PC).abs()), y0.abs().max((y0 + CLOUD_TILE_PC).abs()));

                let r_peak = MOLECULAR_RING_PEAK_APPROX_PC.clamp(r_min, r_max);
                let sigma_max = molecular_surface_density_radial(r_min)
                    .max(molecular_surface_density_radial(r_max))
                    .max(molecular_surface_density_radial(r_peak));
                let slot = tile_slot(tx, ty);
                let in_bar_region = Zone::ALL.iter().any(|zone| tile_overlaps(zone.bounds(), x0, y0)) || !named_by_tile[slot].is_empty();
                if sigma_max <= 0.0 && catalogued_by_tile[slot].is_empty() && !in_bar_region {
                    continue;
                }
                let arm_max = if r_max <= MOLECULAR_ARM_START_PC || r_min >= MOLECULAR_ARM_END_PC {
                    1.0
                } else {
                    1.0 + MOLECULAR_ARM_AMPLITUDE
                };
                let mean_mass_min = if r_max < SOLAR_RADIUS_PC {
                    inner_law.mean_mass
                } else if r_min >= SOLAR_RADIUS_PC {
                    outer_law.mean_mass
                } else {
                    min_mean_mass
                };
                let bound = 1.02 * sigma_max * arm_max / mean_mass_min;

                let mut rng = Rng::keyed(seed, b"molecular clouds", &[tx as i64, ty as i64]);
                let candidates = rng.poisson(bound * CLOUD_TILE_PC * CLOUD_TILE_PC);
                let start = clouds.len() as u32;
                let mut tile_max_radius = 0.0_f64;
                let mut tile_min_z = f64::INFINITY;
                let mut tile_max_z = f64::NEG_INFINITY;

                for index in 0..candidates {
                    let x = x0 + rng.random() * CLOUD_TILE_PC;
                    let y = y0 + rng.random() * CLOUD_TILE_PC;
                    let radius = hypot(x, y);
                    let law = if radius < SOLAR_RADIUS_PC { &inner_law } else { &outer_law };
                    let rate = molecular_surface_density_radial(radius)
                        * molecular_arm_contrast(radius, atan2(y, x))
                        * clouds_share
                        / law.mean_mass;
                    debug_assert!(rate <= bound, "thinning bound exceeded at ({x}, {y}): {rate} > {bound}");
                    if rng.random() * bound >= rate {
                        continue;
                    }

                    let mass_solar = law.sample(rng.random());
                    let scatter = rng
                        .gauss(0.0, RADIUS_LOG_SCATTER)
                        .clamp(-RADIUS_LOG_SCATTER_CLAMP, RADIUS_LOG_SCATTER_CLAMP);
                    let radius_pc = cloud_radius(mass_solar) * exp(scatter);
                    let sigma_z = cloud_centre_sigma_z(radius, radius_pc);
                    let dz = rng
                        .gauss(0.0, sigma_z)
                        .clamp(-CENTRE_SIGMA_Z_MAX_SIGMAS * sigma_z, CENTRE_SIGMA_Z_MAX_SIGMAS * sigma_z);
                    let z = midplane_pc(x, y) + dz;
                    // Near Sol, clouds a catalogue would have found are catalogued, not seeded, and
                    // none is seeded inside the Local Bubble's cavity or Loop I's interior.
                    if mass_solar >= catalogue.completeness_mass(heliocentric([x, y, z])) || super::local::bubble_at([x, y, z]).is_some() {
                        continue;
                    }

                    tile_max_radius = tile_max_radius.max(radius_pc);
                    tile_min_z = tile_min_z.min(z - radius_pc);
                    tile_max_z = tile_max_z.max(z + radius_pc);

                    let record = CloudRecord::molecular(seed, MolecularCloudId::seeded(tx, ty, index as u32), [x, y, z], radius_pc, mass_solar);
                    summaries.push(record.seeded_summary());
                    clouds.push(record);
                }

                if in_bar_region {
                    for record in seed_zones(seed, tx, ty, &zones, &midplane_pc) {
                        tile_max_radius = tile_max_radius.max(record.radius_pc);
                        tile_min_z = tile_min_z.min(record.centre_pc[2] - record.radius_pc);
                        tile_max_z = tile_max_z.max(record.centre_pc[2] + record.radius_pc);
                        summaries.push(record.seeded_summary());
                        clouds.push(record);
                    }
                }

                for &index in &catalogued_by_tile[tile_slot(tx, ty)] {
                    let c = &catalogue.clouds[index];
                    let id = MolecularCloudId::catalogued(index);
                    let core = c.molecular_mass_solar;
                    let parts = [(Phase::Molecular, c.molecular_radius_pc, core), (Phase::ColdAtomic, c.radius_pc, c.mass_solar - core)];
                    for (phase, radius_pc, mass_solar) in parts {
                        if mass_solar <= 0.0 || radius_pc <= 0.0 {
                            continue;
                        }
                        tile_max_radius = tile_max_radius.max(radius_pc);
                        tile_min_z = tile_min_z.min(c.centre_pc[2] - radius_pc);
                        tile_max_z = tile_max_z.max(c.centre_pc[2] + radius_pc);
                        clouds.push(match phase {
                            Phase::Molecular => {
                                let stars = StarFormation::catalogued(seed, id, radius_pc, mass_solar, c.star_formation_rate);
                                CloudRecord { stars, ..CloudRecord::new(id, phase, c.centre_pc, radius_pc, mass_solar) }
                            }
                            _ => CloudRecord::new(id, phase, c.centre_pc, radius_pc, mass_solar),
                        });
                    }
                    summaries.push(catalogued[index]);
                }

                for &index in &named_by_tile[slot] {
                    let record = named[index];
                    tile_max_radius = tile_max_radius.max(record.radius_pc);
                    tile_min_z = tile_min_z.min(record.centre_pc[2] - record.radius_pc);
                    tile_max_z = tile_max_z.max(record.centre_pc[2] + record.radius_pc);
                    summaries.push(record.seeded_summary());
                    clouds.push(record);
                }

                let len = clouds.len() as u32 - start;
                if len > 0 {
                    global_max_radius = global_max_radius.max(tile_max_radius);
                    global_min_z = global_min_z.min(tile_min_z);
                    global_max_z = global_max_z.max(tile_max_z);
                    tiles[tile_slot(tx, ty)] = TileCell {
                        start,
                        len,
                        max_radius: tile_max_radius,
                        min_z: tile_min_z,
                        max_z: tile_max_z,
                    };
                }
            }
        }

        let named = named.iter().map(CloudRecord::seeded_summary).collect();
        CloudIndex {
            seed,
            clouds,
            summaries,
            catalogued,
            named,
            tiles,
            global_max_radius,
            global_min_z,
            global_max_z,
        }
    }

    /// Look up one **molecular cloud** by its [`MolecularCloudId`].
    pub fn molecular_cloud(&self, id: MolecularCloudId) -> Option<MolecularCloud> {
        if let Some(index) = id.catalogued_index() {
            return self.catalogued.get(index).copied();
        }
        if let Some(index) = id.named_index() {
            return self.named.get(index).copied();
        }
        let (tx, ty, _) = id.seeded_parts()?;
        if !in_grid(tx, ty) {
            return None;
        }
        let slice = self.tiles[tile_slot(tx, ty)].slice(&self.clouds);
        slice
            .binary_search_by_key(&id, |c| c.id)
            .ok()
            .map(|pos| slice[pos].seeded_summary())
    }

    /// The molecular gas of one cloud, or none if it has no core.
    fn molecular_record(&self, id: MolecularCloudId) -> Option<&CloudRecord> {
        let centre = self.molecular_cloud(id)?.centre_pc;
        let (tx, ty) = (floor(centre[0] / CLOUD_TILE_PC) as i32, floor(centre[1] / CLOUD_TILE_PC) as i32);
        self.tiles[tile_slot(tx, ty)].slice(&self.clouds).iter().find(|c| c.id == id && c.phase == Phase::Molecular)
    }

    /// Every **filament** of one molecular cloud, in canonical order.
    pub fn filaments(&self, id: MolecularCloudId) -> Vec<Filament> {
        let mut found = Vec::new();
        if let Some(record) = self.molecular_record(id) {
            hierarchy::filaments(self.seed, record, &|_, _, _| true, &mut |f| found.push(f.describe()));
        }
        found
    }

    /// One **filament** by its id.
    pub fn filament(&self, id: FilamentId) -> Option<Filament> {
        let record = self.molecular_record(id.cloud)?;
        // A clump on the way to the filament has the leading digits of its path.
        let length = |path: u32| u32::BITS - path.leading_zeros();
        let leads = |_, _, path: u32| path != 0 && length(path) <= length(id.path) && id.path >> (length(id.path) - length(path)) == path;
        let mut found = None;
        hierarchy::filaments(self.seed, record, &leads, &mut |f| found = Some(f.describe()));
        found.filter(|f| f.id == id)
    }

    /// Every **filament** passing within `radius_pc` of `centre_pc`, in canonical order.
    pub fn filaments_within(&self, centre_pc: [f64; 3], radius_pc: f64) -> Vec<Filament> {
        let mut found = Vec::new();
        self.threads_within(centre_pc, radius_pc, &mut |_, thread| {
            let f = thread.describe();
            if f.distance_pc(centre_pc) <= radius_pc {
                found.push(f);
            }
        });
        found
    }

    /// Calls `visit` with every filament, and its cloud, whose clump comes within `radius_pc` of `centre_pc`, in
    /// canonical order.
    fn threads_within(&self, centre_pc: [f64; 3], radius_pc: f64, visit: &mut impl FnMut(&CloudRecord, filaments::Thread)) {
        let near = |c: [f64; 3], r: f64| {
            let d = [c[0] - centre_pc[0], c[1] - centre_pc[1], c[2] - centre_pc[2]];
            d[0] * d[0] + d[1] * d[1] + d[2] * d[2] <= (r + radius_pc) * (r + radius_pc)
        };
        for tx in self.tile_span(centre_pc[0] - radius_pc, centre_pc[0] + radius_pc) {
            for ty in self.tile_span(centre_pc[1] - radius_pc, centre_pc[1] + radius_pc) {
                for cloud in self.tiles[tile_slot(tx, ty)].slice(&self.clouds) {
                    if cloud.phase == Phase::Molecular && near(cloud.centre_pc, cloud.radius_pc) {
                        hierarchy::filaments(self.seed, cloud, &|c, r, _| near(c, r), &mut |thread| visit(cloud, thread));
                    }
                }
            }
        }
    }

    /// The known **Bok globules** near Sol.
    pub fn known_globules(&self) -> impl Iterator<Item = &MolecularCloud> {
        self.catalogued.iter().filter(|c| c.name.is_some())
    }

    /// The **molecular clouds** whose gas reaches within `radius_pc` of `centre_pc`, in canonical order.
    pub fn clouds_within(&self, centre_pc: [f64; 3], radius_pc: f64) -> Vec<MolecularCloud> {
        let mut found = Vec::new();
        for tx in self.tile_span(centre_pc[0] - radius_pc, centre_pc[0] + radius_pc) {
            for ty in self.tile_span(centre_pc[1] - radius_pc, centre_pc[1] + radius_pc) {
                for cloud in self.tiles[tile_slot(tx, ty)].slice(&self.clouds).iter().filter(|c| c.phase == Phase::Molecular) {
                    let d: [f64; 3] = std::array::from_fn(|i| cloud.centre_pc[i] - centre_pc[i]);
                    let reach = radius_pc + cloud.radius_pc;
                    if d[0] * d[0] + d[1] * d[1] + d[2] * d[2] < reach * reach {
                        found.push(cloud.seeded_summary());
                    }
                }
            }
        }
        found
    }

    /// Every seeded **molecular cloud** in canonical order.
    pub fn molecular_clouds(&self) -> impl Iterator<Item = MolecularCloud> + '_ {
        self.summaries.iter().copied()
    }

    /// Tile indices overlapping `[lo - global_max_radius, hi + global_max_radius]`, clamped to the grid.
    #[inline]
    fn tile_span(&self, lo: f64, hi: f64) -> std::ops::RangeInclusive<i32> {
        let margin = self.global_max_radius;
        let t_lo = (floor((lo - margin) / CLOUD_TILE_PC) as i32).max(-GRID_HALF_TILES);
        let t_hi = (floor((hi + margin) / CLOUD_TILE_PC) as i32).min(GRID_HALF_TILES - 1);
        t_lo..=t_hi
    }

    /// Molecular hydrogen density (cm⁻³), interstellar dust equivalent (depleted H cm⁻³ at R₀), and
    /// containing molecular cloud identity at a point. When molecular clouds overlap, reports the
    /// molecular cloud with the highest local density at `p`, breaking ties by smallest
    /// [`MolecularCloudId`].
    pub fn point(&self, p: [f64; 3]) -> PointMolecular {
        if self.clouds.is_empty() || p[2] < self.global_min_z || p[2] > self.global_max_z {
            return PointMolecular::default();
        }
        let tx_span = self.tile_span(p[0], p[0]);
        let ty_span = self.tile_span(p[1], p[1]);
        if tx_span.is_empty() || ty_span.is_empty() {
            return PointMolecular::default();
        }

        let mut total = CloudGas::default();
        let mut best: Option<(f64, MolecularCloudId)> = None;
        let mut hit = DenseHit::default();

        for tx in tx_span {
            let x0 = tx as f64 * CLOUD_TILE_PC;
            let dx_tile = point_interval_distance(p[0], x0, x0 + CLOUD_TILE_PC);
            for ty in ty_span.clone() {
                let tile = self.tiles[tile_slot(tx, ty)];
                if tile.len == 0 || p[2] < tile.min_z || p[2] > tile.max_z {
                    continue;
                }
                let y0 = ty as f64 * CLOUD_TILE_PC;
                let dy_tile = point_interval_distance(p[1], y0, y0 + CLOUD_TILE_PC);
                let r_tile = tile.max_radius;
                if dx_tile * dx_tile + dy_tile * dy_tile > r_tile * r_tile {
                    continue;
                }
                for cloud in tile.slice(&self.clouds) {
                    let n_h = hierarchy::density(self.seed, cloud, p, &mut hit);
                    if n_h > 0.0 {
                        total.add_scaled(cloud.phase, n_h, cloud.dust_per_h);
                        let better = match best {
                            None => true,
                            Some((best_n, best_id)) => n_h > best_n || (n_h == best_n && cloud.id < best_id),
                        };
                        if better {
                            best = Some((n_h, cloud.id));
                        }
                    }
                }
            }
        }
        PointMolecular {
            total,
            molecular_cloud: best.map(|(_, id)| id),
            filament: hit.filament.map(|(_, id)| id),
            filament_density: hit.filament.map_or(0.0, |(density, _)| density),
            prestellar_core: hit.core.map(|(_, id)| id),
        }
    }

    /// Molecular hydrogen and interstellar dust equivalent line integral (cm⁻³ pc) along `from → to`,
    /// summed in canonical order.
    pub fn column(&self, from: [f64; 3], to: [f64; 3], length: f64) -> CloudGas {
        self.columns(from, to, length).0
    }

    /// [`CloudIndex::column`], and the part of its molecular hydrogen in filaments.
    pub fn columns(&self, from: [f64; 3], to: [f64; 3], length: f64) -> (CloudGas, f64) {
        if self.clouds.is_empty() || length <= 0.0 {
            return Default::default();
        }
        let z_min = from[2].min(to[2]);
        let z_max = from[2].max(to[2]);
        if z_min > self.global_max_z || z_max < self.global_min_z {
            return Default::default();
        }

        let (x0, y0, z0) = (from[0], from[1], from[2]);
        let (dx, dy, dz) = (to[0] - x0, to[1] - y0, to[2] - z0);
        let dir = [dx / length, dy / length, dz / length];
        let margin = self.global_max_radius;

        let tx_span = self.tile_span(x0.min(to[0]), x0.max(to[0]));
        if tx_span.is_empty() {
            return Default::default();
        }

        let mut total = CloudGas::default();
        let mut in_filaments = 0.0;

        for tx in tx_span {
            let col_x0 = tx as f64 * CLOUD_TILE_PC;
            let col_x1 = col_x0 + CLOUD_TILE_PC;
            let Some((t_col_lo, t_col_hi)) = slab_interval(x0, dx, col_x0 - margin, col_x1 + margin, 0.0, 1.0) else {
                continue;
            };
            let ya = y0 + t_col_lo * dy;
            let yb = y0 + t_col_hi * dy;
            for ty in self.tile_span(ya.min(yb), ya.max(yb)) {
                let tile = self.tiles[tile_slot(tx, ty)];
                if tile.len == 0 {
                    continue;
                }
                let r_tile = tile.max_radius;
                let Some((t0, t1)) = slab_interval(x0, dx, col_x0 - r_tile, col_x1 + r_tile, t_col_lo, t_col_hi) else {
                    continue;
                };
                let row_y0 = ty as f64 * CLOUD_TILE_PC;
                let row_y1 = row_y0 + CLOUD_TILE_PC;
                let Some((t0, t1)) = slab_interval(y0, dy, row_y0 - r_tile, row_y1 + r_tile, t0, t1) else {
                    continue;
                };
                let za = z0 + t0 * dz;
                let zb = z0 + t1 * dz;
                if za.min(zb) > tile.max_z || za.max(zb) < tile.min_z {
                    continue;
                }
                for cloud in tile.slice(&self.clouds) {
                    let chord_column = hierarchy::chord(self.seed, cloud, from, dir, length, &mut in_filaments);
                    if chord_column > 0.0 {
                        total.add_scaled(cloud.phase, chord_column, cloud.dust_per_h);
                    }
                }
            }
        }
        (total, in_filaments)
    }

    /// Mean molecular hydrogen density (cm⁻³) and interstellar dust equivalent (depleted H cm⁻³ at R₀)
    /// over the axis-aligned cube of side `scale_pc` centred on `centre_pc`, summed in canonical order.
    pub fn cube_mean(&self, centre_pc: [f64; 3], scale_pc: f64) -> CloudGas {
        if self.clouds.is_empty() || scale_pc <= 0.0 {
            return CloudGas::default();
        }
        let half = 0.5 * scale_pc;
        let bounds = Bounds3 {
            x: [centre_pc[0] - half, centre_pc[0] + half],
            y: [centre_pc[1] - half, centre_pc[1] + half],
            z: [centre_pc[2] - half, centre_pc[2] + half],
        };
        if bounds.z[1] <= self.global_min_z || bounds.z[0] >= self.global_max_z {
            return CloudGas::default();
        }

        let tx_span = self.tile_span(bounds.x[0], bounds.x[1]);
        let ty_span = self.tile_span(bounds.y[0], bounds.y[1]);
        if tx_span.is_empty() || ty_span.is_empty() {
            return CloudGas::default();
        }

        let mut total_vol = CloudGas::default();
        for tx in tx_span {
            let col_x0 = tx as f64 * CLOUD_TILE_PC;
            let col_x1 = col_x0 + CLOUD_TILE_PC;
            for ty in ty_span.clone() {
                let tile = self.tiles[tile_slot(tx, ty)];
                if tile.len == 0 || bounds.z[1] <= tile.min_z || bounds.z[0] >= tile.max_z {
                    continue;
                }
                let r_tile = tile.max_radius;
                if bounds.x[1] <= col_x0 - r_tile || bounds.x[0] >= col_x1 + r_tile {
                    continue;
                }
                let row_y0 = ty as f64 * CLOUD_TILE_PC;
                let row_y1 = row_y0 + CLOUD_TILE_PC;
                if bounds.y[1] <= row_y0 - r_tile || bounds.y[0] >= row_y1 + r_tile {
                    continue;
                }
                for cloud in tile.slice(&self.clouds) {
                    let r = cloud.radius_pc;
                    if bounds.x[1] <= cloud.centre_pc[0] - r
                        || bounds.x[0] >= cloud.centre_pc[0] + r
                        || bounds.y[1] <= cloud.centre_pc[1] - r
                        || bounds.y[0] >= cloud.centre_pc[1] + r
                        || bounds.z[1] <= cloud.centre_pc[2] - r
                        || bounds.z[0] >= cloud.centre_pc[2] + r
                    {
                        continue;
                    }
                    let cloud_integral = hierarchy::box_integral(self.seed, cloud, bounds);
                    if cloud_integral > 0.0 {
                        total_vol.add_scaled(cloud.phase, cloud_integral, cloud.dust_per_h);
                    }
                }
            }
        }
        total_vol.scaled(1.0 / (scale_pc * scale_pc * scale_pc))
    }
}

/// Mass laws and the size–mass normalisation of the bar region's seeded clouds.
struct ZoneLaws {
    /// Clouds of the x₁ disc, the bar lanes and the 3-kpc arms follow the inner disc's laws.
    disc: MassLaw,
    /// Clouds of the central molecular zone stay below Sgr B2 and follow its own size–mass relation.
    central: MassLaw,
    central_norm: f64,
}

/// Whether the face-on box `[x_min, x_max, y_min, y_max]` overlaps the tile with corner (x0, y0).
fn tile_overlaps(b: [f64; 4], x0: f64, y0: f64) -> bool {
    b[0] < x0 + CLOUD_TILE_PC && b[1] > x0 && b[2] < y0 + CLOUD_TILE_PC && b[3] > y0
}

/// Every bar-region zone's seeded clouds in tile (tx, ty), zone by zone in [`Zone::ALL`] order: a
/// Poisson draw at each zone's bound thinned to its surface density, each zone from its own seed
/// (per-zone seeding), so retuning one zone never moves another.
fn seed_zones(seed: u64, tx: i32, ty: i32, laws: &ZoneLaws, midplane_pc: &impl Fn(f64, f64) -> f64) -> Vec<CloudRecord> {
    let (x0, y0) = (tx as f64 * CLOUD_TILE_PC, ty as f64 * CLOUD_TILE_PC);
    let mut records = Vec::new();
    for zone in Zone::ALL {
        if !tile_overlaps(zone.bounds(), x0, y0) {
            continue;
        }
        let law = if zone.central() { &laws.central } else { &laws.disc };
        let bound = zone.surface_density_bound() / law.mean_mass;
        let mut rng = Rng::keyed(seed, b"bar region molecular clouds", &[zone as i64, tx as i64, ty as i64]);
        let candidates = rng.poisson(bound * CLOUD_TILE_PC * CLOUD_TILE_PC);
        for index in 0..candidates {
            let x = x0 + rng.random() * CLOUD_TILE_PC;
            let y = y0 + rng.random() * CLOUD_TILE_PC;
            let rate = zone.surface_density(x, y) / law.mean_mass;
            debug_assert!(rate <= bound, "{zone:?} thinning bound exceeded at ({x}, {y})");
            if rng.random() * bound >= rate {
                continue;
            }
            let mass_solar = law.sample(rng.random());
            let scatter = rng.gauss(0.0, RADIUS_LOG_SCATTER).clamp(-RADIUS_LOG_SCATTER_CLAMP, RADIUS_LOG_SCATTER_CLAMP);
            let median = if zone.central() { pow(mass_solar / laws.central_norm, 1.0 / SIZE_MASS_EXPONENT) } else { cloud_radius(mass_solar) };
            let radius_pc = median * exp(scatter);
            let (height, sigma_z) = zone.centre_height(x, y, midplane_pc(x, y));
            let dz = rng.gauss(0.0, sigma_z).clamp(-CENTRE_SIGMA_Z_MAX_SIGMAS * sigma_z, CENTRE_SIGMA_Z_MAX_SIGMAS * sigma_z);
            let id = MolecularCloudId::zone_seeded(tx, ty, zone, index as u32);
            records.push(CloudRecord::molecular(seed, id, [x, y, height + dz], radius_pc, mass_solar));
        }
    }
    records
}

#[inline]
fn in_grid(tx: i32, ty: i32) -> bool {
    (-GRID_HALF_TILES..GRID_HALF_TILES).contains(&tx) && (-GRID_HALF_TILES..GRID_HALF_TILES).contains(&ty)
}

#[inline]
fn tile_slot(tx: i32, ty: i32) -> usize {
    ((tx + GRID_HALF_TILES) as usize) * GRID_SIDE + (ty + GRID_HALF_TILES) as usize
}

#[inline]
fn point_interval_distance(x: f64, lo: f64, hi: f64) -> f64 {
    if x < lo {
        lo - x
    } else if x > hi {
        x - hi
    } else {
        0.0
    }
}

/// Intersect `t ∈ [t_lo, t_hi]` with the slab `p0 + t * dp ∈ [lo, hi]`.
#[inline]
fn slab_interval(p0: f64, dp: f64, lo: f64, hi: f64, t_lo: f64, t_hi: f64) -> Option<(f64, f64)> {
    if dp == 0.0 {
        return if p0 >= lo && p0 <= hi { Some((t_lo, t_hi)) } else { None };
    }
    let inv = 1.0 / dp;
    let a = (lo - p0) * inv;
    let b = (hi - p0) * inv;
    let lo_t = a.min(b).max(t_lo);
    let hi_t = a.max(b).min(t_hi);
    if lo_t <= hi_t { Some((lo_t, hi_t)) } else { None }
}
