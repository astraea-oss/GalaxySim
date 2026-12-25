//! **Filaments** and **prestellar cores** (#47): the dense gas of a **molecular cloud**.
//!
//! A cloud hands a share of its mass to filaments, down the same hierarchy of clumps as its
//! turbulent gas (see [`super::hierarchy`]), so its densest clumps hold its heaviest filaments. The
//! first clump on each branch smaller than [`HOST_RADIUS_PC`] holds one filament, wholly inside it.
//!
//! A filament is a gently curved crest strung with overlapping `(1 − r²/R²)²` beads of three radii,
//! whose sum is a cylinder with the radial profile of Herschel's filaments. A core is one more such
//! sphere on the crest. Every integral of a filament is then the exact integral of a few spheres, as
//! for clumps, and a box holding the whole filament holds its mass without opening it (ADR 0004).
//!
//! How much of a cloud is in filaments, and how unevenly it is shared among them, follow the cloud's
//! own star formation ([`StarFormation`]). Everything is drawn from the host clump's key alone.

use super::hierarchy::{mix, next_state, sphere_box, uniform_of};
use super::{Bounds3, CloudRecord, MolecularCloudId};
use libm::{ceil, cos, exp, log, pow, sqrt};
use std::f64::consts::{PI, TAU};

/// Total mass per hydrogen mass: helium's share (μ = 1.37 per hydrogen nucleus). Filaments' line
/// masses and cores' masses include helium, as their observers report them.
pub(in crate::medium) const TOTAL_PER_HYDROGEN: f64 = 1.37;

/// A clump smaller than this (pc) and larger than half of it holds one filament; so does a whole
/// cloud between this and [`HOST_RADIUS_MIN_PC`]. Filaments are then 1.5–3 pc long in all but the
/// smallest clouds, inside the 0.5–10 pc of Herschel's (Arzoumanian et al. 2019, A&A 621, A42).
pub(super) const HOST_RADIUS_PC: f64 = 1.8;
/// Clouds smaller than this (pc) hold no filament: it could not be longer than wide.
const HOST_RADIUS_MIN_PC: f64 = 0.4;
/// Half the end-to-end length of a filament, as a share of its host clump's radius.
const HALF_LENGTH: f64 = 0.85;
/// Largest sideways excursions of the crest (its bow and its S-bend), as shares of the half length.
const BEND: f64 = 0.35;

/// Median full width at half maximum of the column across a filament (pc), and its lognormal scatter
/// (natural log): median 0.10 pc, interquartile range 0.07 pc (Arzoumanian et al. 2019).
const WIDTH_PC: f64 = 0.10;
const WIDTH_SCATTER: f64 = 0.5;
const WIDTH_RANGE_PC: (f64, f64) = (0.04, 0.25);
/// The beads: radius in units of the filament's width, and share of its smooth mass. Fitted to the
/// column (1 + b²/R_f²)^(−(p−1)/2) of a Plummer cylinder with p = 2.2 (Arzoumanian et al. 2019) and
/// R_f = 0.38 widths, less its value 3.5 widths out, where the filament merges into the cloud: within
/// 2.2% of the crest's column everywhere.
const BEADS: [(f64, f64); 3] = [(0.7, 0.179), (1.5, 0.312), (3.5, 0.509)];
/// No bead is larger than this share of the half length, so short filaments stay longer than wide.
const BEAD_MAX: f64 = 0.45;

/// Line mass (M☉ pc⁻¹) above which an isothermal cylinder collapses, 2 c_s²/G at 10 K (Ostriker
/// 1964), above which Herschel finds prestellar cores (André et al. 2010; Könyves et al. 2015).
pub const CRITICAL_LINE_MASS: f64 = 16.0;
/// Share of a supercritical filament's mass in prestellar cores (Könyves et al. 2015, A&A 584, A91:
/// 15% above the threshold). It rises from none at half the critical line mass, since filaments
/// within a factor of two of critical already fragment (Arzoumanian et al. 2019).
const CORE_SHARE: f64 = 0.15;
/// No core holds more of its filament than this, nor do all its cores together hold more than half.
const CORE_MAX_SHARE: f64 = 0.3;
const CORES_MAX_SHARE: f64 = 0.5;
/// Cores lie within this share of the crest's half length, and not past its ends.
const CORE_REACH: f64 = 0.9;

/// Core mass function (Könyves et al. 2015): a lognormal in dN/dlog M peaking at 0.62 M☉ with
/// σ = 0.47 dex, continued above 1 M☉ as M^−1.33.
const CORE_PEAK_SOLAR: f64 = 0.62;
const CORE_SIGMA_DEX: f64 = 0.47;
const CORE_TAIL_SLOPE: f64 = 1.33;
const CORE_MIN_SOLAR: f64 = 0.02;
/// Number of cores above 1 M☉ per core below it, were there no upper limit: the lognormal's
/// dN/dlog M at 1 M☉ over 1.33 ln 10, against its integral up to 1 M☉.
const CORE_TAIL_PER_BODY: f64 = 0.375;
/// Mean mass (M☉) of the cores below 1 M☉.
const CORE_BODY_MEAN_SOLAR: f64 = 0.433;
/// Full width at half maximum (pc) of a 1 M☉ core; it grows as √M (constant column density), inside
/// the 0.01–0.1 pc of Könyves et al. 2015, but not below the 0.02 pc floor (ADR 0004).
const CORE_WIDTH_PC: f64 = 0.05;
const CORE_WIDTH_RANGE_PC: (f64, f64) = (0.02, 0.2);
/// Full width at half maximum of a `(1 − r²/R²)²` sphere in units of R.
const SPHERE_WIDTH: f64 = 1.082_392_200_292_394;

/// The state of a cloud's star formation, and the filament settings that follow from it.
///
/// Clouds convert gas into stars through their dense gas at a fixed rate (Lada, Lombardi & Alves
/// 2010), so a cloud's star formation *is* its dense share. It is drawn lognormally with the spread
/// of star-formation efficiency from cloud to cloud, 0.79 dex (Lee, Miville-Deschênes & Murray 2016),
/// up to the most active clouds' share. The median makes the galaxy's clouds together hold the ~3%
/// dense gas that forms the Milky Way's 1.65–2 M☉ yr⁻¹ (Licquia & Newman 2015; Elia et al. 2022);
/// one cloud in seven then forms stars at the full rate, as the 10–25% of a cloud's life spent with young
/// massive stars implies (Chevance et al. 2020).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(super) struct StarFormation {
    /// Share of the cloud's mass in supercritical filaments, the gas that forms stars.
    pub dense_share: f64,
    /// Share of the cloud's mass in filaments of any line mass.
    pub filament_share: f64,
    /// Lognormal scatter (natural log) of filaments' masses per level of the hierarchy above them.
    pub filament_spread: f64,
    /// The cloud's published star formation rate (M☉ yr⁻¹), if it has one.
    published_rate: Option<f64>,
}

const DENSE_SHARE_MEDIAN: f64 = 0.013;
const DENSE_SHARE_SCATTER_DEX: f64 = 0.79;
const DENSE_SHARE_MAX: f64 = 0.09;
/// Filament share, and total scatter of filaments' masses, of a cloud forming no stars and of the
/// most active one. Quiescent clouds have some 5–10% of their mass in filaments, nearly all
/// subcritical; active clouds gather 30% into filaments, most of it in a few supercritical ones. The
/// column-density tail steepens from about −2 to −3.6 between them, as from Orion to Polaris (Lombardi,
/// Alves & Lada 2015).
const FILAMENT_SHARE: (f64, f64) = (0.04, 0.3);
const FILAMENT_SCATTER: (f64, f64) = (0.9, 1.6);
/// The dense share a cloud's settings give grows as this power of the way from one to the other.
const DENSE_SHARE_POWER: f64 = 2.5;

/// Star formation rate per unit of dense gas (yr⁻¹; Lada, Lombardi & Alves 2010, ApJ 724, 687), and
/// its suppression in the **central molecular zone** (an order of magnitude: Longmore et al. 2013).
const DENSE_GAS_RATE_PER_YR: f64 = 4.6e-8;
const CENTRAL_SUPPRESSION: f64 = 0.1;

impl StarFormation {
    /// The state of the molecular cloud with this id and radius (pc).
    pub fn of(seed: u64, id: MolecularCloudId, radius_pc: f64) -> StarFormation {
        let mut state = mix(mix(seed, id.as_u64()), STAR_FORMATION_STREAM);
        StarFormation::with_dense_share(DENSE_SHARE_MEDIAN * exp(DENSE_SHARE_SCATTER_DEX * std::f64::consts::LN_10 * gaussian(&mut state)), radius_pc)
    }

    /// The state of a **catalogued** cloud: that of its published star formation rate, or
    /// [`StarFormation::of`] where there is none. The rate may exceed what the cloud's dense gas could
    /// sustain at the largest dense share, since the dust map's smoothed columns miss much of the mass
    /// of the clouds forming most stars; it is kept as published.
    pub fn catalogued(seed: u64, id: MolecularCloudId, radius_pc: f64, mass_solar: f64, published_rate: Option<f64>) -> StarFormation {
        match published_rate {
            Some(rate) => {
                let dense_share = rate / (DENSE_GAS_RATE_PER_YR * mass_solar * TOTAL_PER_HYDROGEN);
                StarFormation { published_rate, ..StarFormation::with_dense_share(dense_share, radius_pc) }
            }
            None => StarFormation::of(seed, id, radius_pc),
        }
    }

    /// The filament settings of a cloud with this share of dense gas, at most [`DENSE_SHARE_MAX`].
    fn with_dense_share(dense_share: f64, radius_pc: f64) -> StarFormation {
        if radius_pc < HOST_RADIUS_MIN_PC {
            return StarFormation::default();
        }
        let dense_share = dense_share.min(DENSE_SHARE_MAX);
        let levels = levels_above_filaments(radius_pc);
        let activity = pow(dense_share / DENSE_SHARE_MAX, 1.0 / DENSE_SHARE_POWER);
        let between = |(quiescent, active): (f64, f64)| quiescent + (active - quiescent) * activity;
        StarFormation {
            dense_share,
            filament_share: between(FILAMENT_SHARE),
            filament_spread: between(FILAMENT_SCATTER) / sqrt(levels.max(1) as f64),
            published_rate: None,
        }
    }

    /// Star formation rate (M☉ yr⁻¹) of a cloud of hydrogen mass `mass_solar`.
    pub fn rate(&self, mass_solar: f64, central: bool) -> f64 {
        if let Some(rate) = self.published_rate {
            return rate;
        }
        DENSE_GAS_RATE_PER_YR * self.dense_share * mass_solar * TOTAL_PER_HYDROGEN * if central { CENTRAL_SUPPRESSION } else { 1.0 }
    }
}

const STAR_FORMATION_STREAM: u64 = 0x7374_6172;
const FILAMENT_STREAM: u64 = 0x6669_6c61;

/// How many times a cloud of this radius splits before its clumps are small enough to hold filaments.
fn levels_above_filaments(radius_pc: f64) -> u32 {
    let (mut radius, mut levels) = (radius_pc, 0);
    while radius >= HOST_RADIUS_PC {
        radius *= super::hierarchy::child_ratio(levels);
        levels += 1;
    }
    levels
}

/// Opaque canonical identity of a **filament** in a **molecular cloud**.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct FilamentId {
    pub(super) cloud: MolecularCloudId,
    /// The path of children from the cloud to the clump holding the filament.
    pub(super) path: u32,
}

impl FilamentId {
    /// The molecular cloud holding the filament.
    pub fn molecular_cloud(self) -> MolecularCloudId {
        self.cloud
    }
}

impl std::fmt::Display for FilamentId {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}-{:x}", self.cloud, self.path)
    }
}

/// Opaque canonical identity of a **prestellar core** on a **filament**.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct PrestellarCoreId {
    pub(super) filament: FilamentId,
    index: u32,
}

impl PrestellarCoreId {
    /// The filament holding the core.
    pub fn filament(self) -> FilamentId {
        self.filament
    }
}

impl std::fmt::Display for PrestellarCoreId {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}-{}", self.filament, self.index)
    }
}

/// One **prestellar core**: a sphere of density ∝ (1 − r²/R²)² centred on its filament's crest.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct PrestellarCore {
    pub id: PrestellarCoreId,
    pub centre_pc: [f64; 3],
    /// Radius (pc) at which the core's density reaches zero; its full width at half maximum is 1.08×
    /// this.
    pub radius_pc: f64,
    /// Mass (M☉), helium included.
    pub mass_solar: f64,
}

/// One **filament** of a **molecular cloud**, with its **prestellar cores**.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Filament {
    pub id: FilamentId,
    /// Full width at half maximum (pc) of the column density across it.
    pub width_pc: f64,
    /// Radius (pc) at which its density reaches zero.
    pub outer_radius_pc: f64,
    /// Length (pc) along its crest.
    pub length_pc: f64,
    /// Mass per unit length (M☉ pc⁻¹), helium and cores included. Above [`CRITICAL_LINE_MASS`] (in
    /// the warmer **central molecular zone**, five times that) it is supercritical.
    pub line_mass_solar_per_pc: f64,
    /// Whether it is supercritical: unstable to collapse, the gas that forms stars.
    pub supercritical: bool,
    /// Its prestellar cores, in canonical order.
    pub cores: Vec<PrestellarCore>,
    crest: Crest,
}

impl Filament {
    /// The point (galactocentric pc) on its crest at `t`, from −1 at one end to 1 at the other.
    pub fn crest_pc(&self, t: f64) -> [f64; 3] {
        self.crest.at(t.clamp(-1.0, 1.0))
    }

    /// Distance (pc) of its gas from `p`, taking its crest as 32 straight pieces; zero inside it.
    pub(super) fn distance_pc(&self, p: [f64; 3]) -> f64 {
        const PIECES: i32 = 32;
        let point = |k: i32| self.crest.at(2.0 * k as f64 / PIECES as f64 - 1.0);
        let nearest = (0..PIECES)
            .map(|k| {
                let (a, b) = (point(k), point(k + 1));
                let (ab, ap): ([f64; 3], [f64; 3]) = (std::array::from_fn(|i| b[i] - a[i]), std::array::from_fn(|i| p[i] - a[i]));
                let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
                let t = (dot(ap, ab) / dot(ab, ab)).clamp(0.0, 1.0);
                let off: [f64; 3] = std::array::from_fn(|i| ap[i] - t * ab[i]);
                dot(off, off)
            })
            .fold(f64::INFINITY, f64::min);
        (sqrt(nearest) - self.outer_radius_pc).max(0.0)
    }

    /// Mass (M☉), helium and cores included.
    pub fn mass_solar(&self) -> f64 {
        self.line_mass_solar_per_pc * self.length_pc
    }
}

/// Where the filament runs: `centre + H (t d + a (1 − t²) e₁ + b t (1 − t²) e₂)` for t ∈ [−1, 1]. Its
/// bends are square to `d`, so t is the position along `d` and any query finds the beads it meets
/// directly.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Crest {
    centre: [f64; 3],
    pub(super) half_length: f64,
    /// d, e₁ and e₂.
    axes: [[f64; 3]; 3],
    bow: f64,
    bend: f64,
}

impl Crest {
    #[inline]
    pub(super) fn at(&self, t: f64) -> [f64; 3] {
        let side = 1.0 - t * t;
        let along = [t * self.half_length, self.bow * side * self.half_length, self.bend * t * side * self.half_length];
        std::array::from_fn(|i| self.centre[i] + along[0] * self.axes[0][i] + along[1] * self.axes[1][i] + along[2] * self.axes[2][i])
    }

    /// The position along `d` of a displacement from the centre.
    #[inline]
    fn along(&self, d: [f64; 3]) -> f64 {
        (d[0] * self.axes[0][0] + d[1] * self.axes[0][1] + d[2] * self.axes[0][2]) / self.half_length
    }

    /// The position along the crest nearest `p`, a point on it.
    pub(super) fn position(&self, p: [f64; 3]) -> f64 {
        self.along(std::array::from_fn(|i| p[i] - self.centre[i]))
    }

    /// Arc length, to second order in the bends (0.5% at the largest).
    fn length(&self) -> f64 {
        2.0 * self.half_length * (1.0 + (2.0 / 3.0) * self.bow * self.bow + 0.4 * self.bend * self.bend)
    }
}

/// Equally spaced spheres of one radius along the crest.
#[derive(Clone, Copy, Debug)]
struct Layer {
    radius: f64,
    /// Beads lie at |t| < `reach`, so that none passes the crest's ends.
    reach: f64,
    count: u32,
    /// ∫ n_H dV of one bead (cm⁻³ pc³).
    bead: f64,
}

impl Layer {
    /// The beads whose spheres may touch gas between `low` and `high` along the crest.
    #[inline]
    fn beads(&self, half_length: f64, low: f64, high: f64) -> impl Iterator<Item = f64> + use<> {
        let margin = self.radius / half_length;
        let (reach, step) = (self.reach, 2.0 * self.reach / self.count as f64);
        let index = |t: f64| ((t + reach) / step).clamp(0.0, self.count as f64) as u32;
        (index(low - margin)..(index(high + margin) + 1).min(self.count)).map(move |i| (i as f64 + 0.5) * step - reach)
    }
}

/// A filament ready to be integrated. `gas` is the template of its spheres' records.
#[derive(Debug)]
pub(super) struct Thread {
    pub(super) id: FilamentId,
    pub(super) gas: CloudRecord,
    pub(super) crest: Crest,
    layers: [Layer; 3],
    pub(super) width: f64,
    pub(super) line_mass: f64,
    critical: f64,
    pub(super) cores: Vec<PrestellarCore>,
}

/// The densest filament and core found at a point, with their hydrogen densities (cm⁻³).
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct DenseHit {
    pub filament: Option<(f64, FilamentId)>,
    pub core: Option<(f64, PrestellarCoreId)>,
}

fn standard_uniform(state: &mut u64) -> f64 {
    *state = next_state(*state);
    uniform_of(*state)
}

/// A standard normal deviate (Box–Muller).
fn gaussian(state: &mut u64) -> f64 {
    let (u, v) = (1.0 - standard_uniform(state), standard_uniform(state));
    sqrt(-2.0 * log(u)) * cos(TAU * v)
}

/// Three orthonormal axes in a random orientation: the rotation of a random unit quaternion
/// (Marsaglia 1972).
pub(super) fn random_axes(state: &mut u64) -> [[f64; 3]; 3] {
    let mut pair = || loop {
        let (x, y) = (2.0 * standard_uniform(state) - 1.0, 2.0 * standard_uniform(state) - 1.0);
        let s = x * x + y * y;
        if s < 1.0 && s > 0.0 {
            break (x, y, s);
        }
    };
    let ((x, y, s), (z, w, t)) = (pair(), pair());
    let scale = sqrt((1.0 - s) / t);
    let (z, w) = (z * scale, w * scale);
    [
        [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y + z * w), 2.0 * (x * z - y * w)],
        [2.0 * (x * y - z * w), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z + x * w)],
        [2.0 * (x * z + y * w), 2.0 * (y * z - x * w), 1.0 - 2.0 * (x * x + y * y)],
    ]
}

/// One core's mass (M☉), at most `max` (above 1 M☉).
fn core_mass(state: &mut u64, max: f64) -> f64 {
    let tail = 1.0 - pow(max, -CORE_TAIL_SLOPE);
    if standard_uniform(state) * (1.0 + CORE_TAIL_PER_BODY * tail) >= 1.0 {
        return pow(1.0 - standard_uniform(state) * tail, -1.0 / CORE_TAIL_SLOPE);
    }
    loop {
        let mass = CORE_PEAK_SOLAR * exp(CORE_SIGMA_DEX * std::f64::consts::LN_10 * gaussian(state));
        if (CORE_MIN_SOLAR..=1.0).contains(&mass) {
            return mass;
        }
    }
}

/// Mean of [`core_mass`].
fn core_mean_mass(max: f64) -> f64 {
    let numbers = CORE_TAIL_PER_BODY * (1.0 - pow(max, -CORE_TAIL_SLOPE));
    let masses = CORE_TAIL_PER_BODY * CORE_TAIL_SLOPE / (CORE_TAIL_SLOPE - 1.0) * (1.0 - pow(max, 1.0 - CORE_TAIL_SLOPE));
    (CORE_BODY_MEAN_SOLAR + masses) / (1.0 + numbers)
}

/// A Poisson deviate of mean below ~700, by inversion.
fn poisson(state: &mut u64, mean: f64) -> u32 {
    let u = standard_uniform(state);
    let (mut count, mut term) = (0, exp(-mean));
    let mut sum = term;
    while u > sum && count < 4096 {
        count += 1;
        term *= mean / count as f64;
        sum += term;
    }
    count
}

impl Thread {
    /// The filament of the clump at `centre` with this key and radius, holding `total` (∫ n_H dV,
    /// cm⁻³ pc³), or none if `reached`, told its crest and outer radius, says no query needs it.
    pub fn new(id: FilamentId, key: u64, gas: &CloudRecord, total: f64, reached: impl Fn([f64; 3], f64, [f64; 3], f64) -> bool) -> Option<Thread> {
        let mut state = mix(key, FILAMENT_STREAM);
        let axes = random_axes(&mut state);
        let half_length = HALF_LENGTH * gas.radius_pc;
        let sideways = |state: &mut u64| BEND * (2.0 * standard_uniform(state) - 1.0);
        let crest = Crest { centre: gas.centre_pc, half_length, axes, bow: sideways(&mut state), bend: sideways(&mut state) };
        let width = (WIDTH_PC * exp(WIDTH_SCATTER * gaussian(&mut state))).clamp(WIDTH_RANGE_PC.0, WIDTH_RANGE_PC.1);
        let radius = |k: usize| (BEADS[k].0 * width).min(BEAD_MAX * half_length);
        // The crest strays from its axis by less than its bends together.
        let stray = half_length * sqrt(crest.bow * crest.bow + 0.15 * crest.bend * crest.bend);
        if !reached(gas.centre_pc, half_length, axes[0], stray + radius(2)) {
            return None;
        }
        let critical = CRITICAL_LINE_MASS * if gas.id.is_central() { super::inner::CMZ_MOLECULAR_TEMPERATURE / crate::medium::MOLECULAR_TEMPERATURE } else { 1.0 };
        let mass = total / super::HYDROGEN_CM3_PC3_PER_SOLAR_MASS * TOTAL_PER_HYDROGEN;
        let line_mass = mass / crest.length();
        let cores = draw_cores(id, &crest, mass, line_mass / critical, &mut state);
        let smooth = total - cores.iter().map(|core| core.mass_solar).sum::<f64>() * super::HYDROGEN_CM3_PC3_PER_SOLAR_MASS / TOTAL_PER_HYDROGEN;
        let layers = std::array::from_fn(|k| {
            let radius = radius(k);
            let reach = 1.0 - radius / half_length;
            let count = ceil(4.0 * reach * half_length / radius).max(1.0) as u32;
            Layer { radius, reach, count, bead: smooth * BEADS[k].1 / count as f64 }
        });
        Some(Thread { id, gas: *gas, crest, layers, width, line_mass, critical, cores })
    }

    /// One sphere of the filament's gas.
    #[inline]
    fn sphere(&self, centre_pc: [f64; 3], radius_pc: f64, total: f64) -> CloudRecord {
        CloudRecord {
            centre_pc,
            radius_pc,
            inv_r2: 1.0 / (radius_pc * radius_pc),
            total_h_vol: total,
            central_n_h: total * (105.0 / (32.0 * PI * radius_pc * radius_pc * radius_pc)),
            ..self.gas
        }
    }

    fn core_sphere(&self, core: &PrestellarCore) -> CloudRecord {
        self.sphere(core.centre_pc, core.radius_pc, core.mass_solar / TOTAL_PER_HYDROGEN * super::HYDROGEN_CM3_PC3_PER_SOLAR_MASS)
    }

    /// Sum of `integral` over the filament's spheres that may touch gas between `low` and `high`
    /// along the crest.
    fn sum(&self, low: f64, high: f64, integral: impl Fn(&CloudRecord) -> f64) -> f64 {
        let mut sum = 0.0;
        for layer in &self.layers {
            for t in layer.beads(self.crest.half_length, low, high) {
                sum += integral(&self.sphere(self.crest.at(t), layer.radius, layer.bead));
            }
        }
        for core in &self.cores {
            sum += integral(&self.core_sphere(core));
        }
        sum
    }

    /// Hydrogen density (cm⁻³) at `p`, noting the filament and core there in `hit` if denser than
    /// those already found.
    pub fn density(&self, p: [f64; 3], hit: &mut DenseHit) -> f64 {
        let t = self.crest.along(std::array::from_fn(|i| p[i] - self.crest.centre[i]));
        let density = self.sum(t, t, |sphere| sphere.density_at(p));
        if density > 0.0 && hit.filament.is_none_or(|(n, id)| density > n || (density == n && self.id < id)) {
            hit.filament = Some((density, self.id));
        }
        for core in &self.cores {
            let n = self.core_sphere(core).density_at(p);
            if n > 0.0 && hit.core.is_none_or(|(best, id)| n > best || (n == best && core.id < id)) {
                hit.core = Some((n, core.id));
            }
        }
        density
    }

    /// ∫ n_H ds (cm⁻³ pc) along `from + s·dir`, s ∈ [0, length].
    pub fn chord(&self, from: [f64; 3], dir: [f64; 3], length: f64) -> f64 {
        // The stretch of the line inside the clump holding the filament.
        let to_centre: [f64; 3] = std::array::from_fn(|i| self.gas.centre_pc[i] - from[i]);
        let middle = to_centre[0] * dir[0] + to_centre[1] * dir[1] + to_centre[2] * dir[2];
        let end = |s: f64| self.crest.along(std::array::from_fn(|i| s * dir[i] - to_centre[i]));
        let (a, b) = (end((middle - self.gas.radius_pc).max(0.0)), end((middle + self.gas.radius_pc).min(length)));
        self.sum(a.min(b), a.max(b), |sphere| sphere.chord_integral(from, dir, length))
    }

    /// Hands `visit` the centre, radius (pc) and gas (cm⁻³ pc³) of its spheres. Beads thinner than
    /// `finest` are gathered into fewer, still four to the length `finest`.
    pub fn draw(&self, finest: f64, visit: &mut impl FnMut([f64; 3], f64, f64)) {
        for layer in &self.layers {
            let count = layer.count.min(ceil(4.0 * layer.reach * self.crest.half_length / finest.max(1e-9)).max(1.0) as u32);
            let step = 2.0 * layer.reach / count as f64;
            let bead = layer.bead * layer.count as f64 / count as f64;
            for i in 0..count {
                visit(self.crest.at((i as f64 + 0.5) * step - layer.reach), layer.radius, bead);
            }
        }
        for core in &self.cores {
            let core = self.core_sphere(core);
            visit(core.centre_pc, core.radius_pc, core.total_h_vol);
        }
    }

    /// ∫ n_H dV (cm⁻³ pc³) over `bounds`.
    pub fn box_integral(&self, bounds: Bounds3) -> f64 {
        let axes = [bounds.x, bounds.y, bounds.z];
        let centre: [f64; 3] = std::array::from_fn(|i| 0.5 * (axes[i][0] + axes[i][1]) - self.crest.centre[i]);
        let half = (0..3).map(|i| 0.5 * (axes[i][1] - axes[i][0]) * self.crest.axes[0][i].abs()).sum::<f64>() / self.crest.half_length;
        let t = self.crest.along(centre);
        self.sum(t - half, t + half, |sphere| sphere_box(sphere, bounds))
    }

    /// The filament without its cores.
    pub fn smooth_copy(&self) -> Thread {
        Thread { cores: Vec::new(), ..*self }
    }

    /// Radius (pc) at which the smooth filament's density reaches zero.
    pub fn outer_radius(&self) -> f64 {
        self.layers[2].radius
    }

    /// The spheres of its smooth gas whose centres lie at `low ≤ t < high` along the crest.
    pub fn stretch(&self, low: f64, high: f64) -> impl Iterator<Item = CloudRecord> + '_ {
        self.layers.iter().flat_map(move |layer| {
            layer.beads(self.crest.half_length, low, high).filter(move |t| (low..high).contains(t)).map(|t| self.sphere(self.crest.at(t), layer.radius, layer.bead))
        })
    }

    /// The part of [`Thread::stretch`] that may touch gas between `near` and `far` along the crest.
    fn stretch_near(&self, low: f64, high: f64, near: f64, far: f64) -> impl Iterator<Item = CloudRecord> + '_ {
        self.layers.iter().flat_map(move |layer| {
            layer.beads(self.crest.half_length, near, far).filter(move |t| (low..high).contains(t)).map(|t| self.sphere(self.crest.at(t), layer.radius, layer.bead))
        })
    }

    /// Hydrogen density (cm⁻³) at `p` of a stretch of its smooth gas.
    pub fn stretch_density(&self, low: f64, high: f64, p: [f64; 3]) -> f64 {
        let t = self.crest.along(std::array::from_fn(|i| p[i] - self.crest.centre[i]));
        self.stretch_near(low, high, t, t).map(|sphere| sphere.density_at(p)).sum()
    }

    pub fn describe(self) -> Filament {
        Filament {
            id: self.id,
            width_pc: self.width,
            outer_radius_pc: self.layers[2].radius,
            length_pc: self.crest.length(),
            line_mass_solar_per_pc: self.line_mass,
            supercritical: self.line_mass >= self.critical,
            cores: self.cores,
            crest: self.crest,
        }
    }
}

/// The cores of a filament of `mass` (M☉, helium included) at `ratio` times the critical line mass.
fn draw_cores(id: FilamentId, crest: &Crest, mass: f64, ratio: f64, state: &mut u64) -> Vec<PrestellarCore> {
    let max = CORE_MAX_SHARE * mass;
    if ratio <= 0.5 || max <= 1.0 {
        return Vec::new();
    }
    let budget = CORE_SHARE * (2.0 * ratio - 1.0).min(1.0) * mass;
    let count = poisson(state, (budget / core_mean_mass(max)).min(500.0));
    let mut cores = Vec::with_capacity(count as usize);
    let mut held = 0.0;
    for index in 0..count {
        let mass_solar = core_mass(state, max);
        let radius_pc = (CORE_WIDTH_PC * sqrt(mass_solar)).clamp(CORE_WIDTH_RANGE_PC.0, CORE_WIDTH_RANGE_PC.1) / SPHERE_WIDTH;
        let t = CORE_REACH.min(1.0 - radius_pc / crest.half_length) * (2.0 * standard_uniform(state) - 1.0);
        if held + mass_solar > CORES_MAX_SHARE * mass {
            break;
        }
        held += mass_solar;
        cores.push(PrestellarCore { id: PrestellarCoreId { filament: id, index }, centre_pc: crest.at(t), radius_pc, mass_solar });
    }
    cores
}
