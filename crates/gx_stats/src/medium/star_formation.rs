//! Star formation rows (#65): the **young groups** the gas gives birth to (ADR 0006), measured the way
//! the Milky Way's young stars are. Nothing here is an input: the rate, its radial profile, the arms'
//! contrast, the bar ends and the warp are all what the **molecular clouds** hand down.
//!
//! The Milky Way is one galaxy and a few giant clouds hold much of its gas, so each row pools
//! [`SEEDS`] galaxies and its error says how far they scatter; `gx_stats star-formation` prints each.

use super::par_map;
use crate::score::{Estimate, Row, jackknife, median};
use gx_core::Rng;
use gx_galaxy::clusters::{GROUP_TILE_PC, formation_rate, formation_window_myr, groups_in_tile};
use gx_galaxy::medium::Medium;
use gx_galaxy::model::SUN;
use gx_galaxy::morphology::{ARMS, SOLAR_RADIUS_PC, continuations, paired_arm_paths};
use libm::{asin, atan2, cos, hypot, log10, pow, sin, sqrt};
use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};
use std::ops::Range;
use std::sync::OnceLock;

#[cfg(test)]
pub const KEYS: [&str; 17] = [
    "star_formation_rate",
    "star_formation_profile_slope",
    "star_formation_profile_intercept",
    "star_formation_inside_solar_circle",
    "molecular_arm_mask_contrast",
    "young_star_arm_contrast",
    "young_star_ridge_contrast",
    "bar_end_formation_near",
    "bar_end_formation_far",
    "bar_end_complex_formation_rate",
    "cepheid_warp_15kpc",
    "arm_tangent_scutum",
    "arm_tangent_sagittarius",
    "arm_tangent_carina",
    "arm_tangent_centaurus_306",
    "arm_tangent_centaurus_311",
    "arm_tangent_norma",
];

/// Galaxy seeds pooled: those #64 measured the total rate over.
const SEEDS: Range<u64> = 42..62;

/// Groups younger than this (Myr) are still embedded, as the protostellar clumps behind Elia et al.
/// 2022's and Veneziani et al. 2017's rates are; the youngest group is [`YOUNGEST_MYR`] old.
const EMBEDDED_MYR: f64 = 3.0;
const YOUNGEST_MYR: f64 = 1.0;
/// Ages (Myr) that Hα light counts, behind Querejeta et al. 2024's rates (Kennicutt & Evans 2012,
/// Table 1: 0–10 Myr).
const H_ALPHA_MYR: f64 = 10.0;

/// One young group: place (galactocentric pc), mass (M☉) and age (Myr).
#[derive(Clone, Copy)]
struct Group {
    place: [f64; 3],
    mass: f64,
    age: f64,
}

impl Group {
    fn radius(&self) -> f64 {
        hypot(self.place[0], self.place[1])
    }
}

/// Rings of Elia et al. 2022's profile (0.5 kpc wide), out to the edge of theirs.
const RING_PC: f64 = 500.0;
const RINGS: usize = 32;
/// Their fit starts here (ring index): R ≥ 5 kpc.
const FIT_FROM_RING: usize = 10;

/// What one galaxy gives to the rows.
struct Galaxy {
    /// Star formation rate (M☉/yr) over the last 30 Myr.
    rate: f64,
    /// Star formation rate (M☉/yr) of the embedded groups in each ring, and inside the solar circle over
    /// that everywhere.
    rings: [f64; RINGS],
    inside_solar: [f64; 2],
    /// Mass (M☉) formed between the gas arms and on them, by [`Mask::gas`], and the arms measured.
    arms: ArmMasses,
    ridges: ArmMasses,
    /// Molecular hydrogen (M☉) as stars are sorted, on the same two.
    gas_arms: ArmMasses,
    gas_ridges: ArmMasses,
    /// The stars' two with every group turned to a random azimuth: a galaxy without arms.
    armless: (ArmMasses, ArmMasses),
    /// Molecular emission near the terminal velocity by longitude, and with each cloud spread around its
    /// ring.
    terminal: [Terminal; 2],
    bar_ends: [[f64; 2]; 2],
    complex: f64,
    /// Sums of the warp's least-squares fit at 15 kpc.
    warp: [f64; 5],
}

fn embedded_rate(groups: &[Group], within: impl Fn(&Group) -> bool) -> f64 {
    let mass: f64 = groups.iter().filter(|g| g.age < EMBEDDED_MYR && within(g)).map(|g| g.mass).sum();
    mass / (1e6 * (EMBEDDED_MYR - YOUNGEST_MYR))
}

/// log₁₀ Σ_SFR (M☉ yr⁻¹ kpc⁻²) = a R/kpc + b fitted to the rings from 5 kpc out: (a, b).
fn profile_fit(rings: &[f64; RINGS]) -> Option<(f64, f64)> {
    let points: Vec<(f64, f64)> = (FIT_FROM_RING..RINGS)
        .filter(|&k| rings[k] > 0.0)
        .map(|k| {
            let (inner, outer) = (k as f64 * RING_PC / 1000.0, (k + 1) as f64 * RING_PC / 1000.0);
            (0.5 * (inner + outer), log10(rings[k] / (PI * (outer * outer - inner * inner))))
        })
        .collect();
    let slope = super::least_squares_slope(&points);
    let n = points.len() as f64;
    (points.len() > 2).then(|| (slope, points.iter().map(|p| p.1 - slope * p.0).sum::<f64>() / n))
}

/// Querejeta et al. 2024's masks: bands along the arms, 1–2 kpc wide.
const ARM_MASK_WIDTH_PC: f64 = 1500.0;
/// Radii (pc) where the gas arms are at full strength.
const ARM_RADII_PC: (f64, f64) = (5000.0, 12_000.0);

/// 500 pc rings the arms' contrast is measured in.
const ARM_RINGS: usize = ((ARM_RADII_PC.1 - ARM_RADII_PC.0) / RING_PC) as usize;
/// Mass (M☉) between the arms and on them, in each ring.
type ArmMasses = [[f64; 2]; ARM_RINGS];

/// Bands along spiral arms.
struct Mask {
    /// Points on the arms' ridges, 0.5° of azimuth apart.
    ridges: Vec<(f64, f64)>,
    /// The band covers this far (radians) in azimuth either side of the Sun's.
    azimuth: f64,
    /// Share of each ring's area, inside that, on the arms.
    cover: Vec<f64>,
}

impl Mask {
    /// The arms *measured* in the Milky Way (Lin et al. 2026's fits to young Cepheids), on the Sun's side
    /// of the centre: beyond, few have distances.
    fn measured() -> &'static Mask {
        static MASK: OnceLock<Mask> = OnceLock::new();
        MASK.get_or_init(|| Mask::new(Mask::fitted(), 0.5 * PI))
    }

    /// The gas arms the model's clouds are seeded on, all around the disc: the measured ones and the
    /// *inferred* ones between them, where they are at half strength or more.
    fn gas() -> &'static Mask {
        static MASK: OnceLock<Mask> = OnceLock::new();
        MASK.get_or_init(|| {
            let mut ridges = Mask::fitted();
            let inferred = continuations().iter().map(|arm| arm.path()).chain(paired_arm_paths().iter().map(|(_, _, path)| path.clone()));
            ridges.extend(inferred.flat_map(|path| path.into_iter().step_by(2)).filter(|&(_, _, weight)| weight >= 0.5).map(|(x, y, _)| (x, y)));
            Mask::new(ridges, PI)
        })
    }

    fn fitted() -> Vec<(f64, f64)> {
        ARMS.iter().flat_map(|arm| arm.path().into_iter().step_by(2)).collect()
    }

    fn new(ridges: Vec<(f64, f64)>, azimuth: f64) -> Mask {
        let mut mask = Mask { ridges, azimuth, cover: Vec::new() };
        let (radii, azimuths) = (10, 720);
        let on = |ring: usize, i: usize, j: usize| {
            let radius = ARM_RADII_PC.0 + RING_PC * (ring as f64 + (i as f64 + 0.5) / radii as f64);
            let azimuth = azimuth * (2.0 * (j as f64 + 0.5) / azimuths as f64 - 1.0);
            mask.on(radius * cos(azimuth), radius * sin(azimuth))
        };
        mask.cover = (0..ARM_RINGS).map(|ring| (0..radii * azimuths).filter(|k| on(ring, k / azimuths, k % azimuths)).count() as f64 / (radii * azimuths) as f64).collect();
        mask
    }

    fn on(&self, x: f64, y: f64) -> bool {
        let reach = 0.5 * ARM_MASK_WIDTH_PC;
        self.ridges.iter().any(|(u, v)| (x - u) * (x - u) + (y - v) * (y - v) < reach * reach)
    }

    /// Mass formed between the arms and on them in each ring, of the groups Hα counts.
    fn masses(&self, groups: &[Group]) -> ArmMasses {
        let mut mass = [[0.0; 2]; ARM_RINGS];
        let (from, to) = ARM_RADII_PC;
        for g in groups.iter().filter(|g| g.age < H_ALPHA_MYR && (from..to).contains(&g.radius())) {
            let [x, y, _] = g.place;
            if atan2(y, x).abs() <= self.azimuth {
                mass[((g.radius() - from) / RING_PC) as usize][self.on(x, y) as usize] += g.mass;
            }
        }
        mass
    }

    /// Querejeta et al. 2024's nominal contrast: in each 500 pc ring, the mean surface density of star
    /// formation inside the arms' mask over that of the ring outside it; the median over rings.
    fn contrast(&self, mass: &ArmMasses) -> f64 {
        median(mass.iter().zip(&self.cover).map(|([between, on], cover)| on / cover / (between / (1.0 - cover))).collect())
    }
}

/// Longitude (degrees) of the bins of a [`Terminal`] profile: 0.25° wide, l = −90° to 90°.
const LONGITUDE_BINS: usize = 720;
type Terminal = [f64; LONGITUDE_BINS];

/// Hou & Han 2015's selection: within 15 km/s of the terminal velocity and 2° of the plane. On a flat
/// rotation curve of 236 km/s (Reid et al. 2019) the first is every place within 1/(1 − 15/236) of the
/// line of sight's smallest radius.
const TERMINAL_REACH: f64 = 236.0 / (236.0 - 15.0);
const TERMINAL_LATITUDE_DEG: f64 = 2.0;

/// Molecular emission by longitude near the terminal velocity: mass over distance squared, of masses at
/// places.
fn terminal(gas: impl Iterator<Item = ([f64; 3], f64)>) -> Terminal {
    let mut profile = [0.0; LONGITUDE_BINS];
    for ([x, y, z], mass) in gas {
        let (dx, dz) = (SUN[0] - x, z - SUN[2]);
        let l = atan2(y, dx);
        let near = hypot(x, y) < TERMINAL_REACH * SOLAR_RADIUS_PC * sin(l).abs();
        if dx > 0.0 && near && atan2(dz, hypot(dx, y)).to_degrees().abs() < TERMINAL_LATITUDE_DEG {
            profile[((l.to_degrees() + 90.0) / 180.0 * LONGITUDE_BINS as f64) as usize % LONGITUDE_BINS] += mass / (dx * dx + y * y + dz * dz);
        }
    }
    profile
}

/// Spiral-arm tangents: key, name, published longitude (degrees; Hou & Han 2015, Table 1, medians for
/// gas; they list two for Centaurus) and why the row misses. "The gas" there is the same measurement
/// before any cloud is drawn.
const TANGENTS: [(&str, &str, f64, &str); 6] = [
    ("arm_tangent_scutum", "Scutum arm's tangent", 30.7, "the arm map: its Norma line, which is seen end on here, has its tangent at 32.2°, 1.4° outside the gas tracers'; the gas gives 32.4°"),
    ("arm_tangent_sagittarius", "Sagittarius arm's tangent", 49.4, "too few giant clouds: 20 galaxies leave ±10°. The gas gives 49.6°, inside the range"),
    (
        "arm_tangent_carina",
        "Carina arm's tangent",
        283.8 - 360.0,
        "gas within 1.5 kpc of Sol, which the cut in velocity lets in below 291°: it sets the gas's peak, 276.9° in Model 34 too. Without it the gas gives 286° to 289°, from the Carina line, whose tangent is at 285.3°, still outside",
    ),
    (
        "arm_tangent_centaurus_306",
        "Centaurus arm's tangent near 306°",
        305.5 - 360.0,
        "the map's Norma line, not Centaurus, is seen end on here, at 305.0°, inside; but the gas already peaks at 306.4°, 0.6° outside, for a reason not isolated",
    ),
    (
        "arm_tangent_centaurus_311",
        "Centaurus arm's tangent near 311°",
        311.2 - 360.0,
        "the arm map: its Centaurus line has its tangent at 317.1°, 5° outside the gas tracers'. Lin et al. 2026 discuss 316° for this arm. The gas has no peak of its own here",
    ),
    ("arm_tangent_norma", "Norma arm's tangent", 328.1 - 360.0, "too few giant clouds: 20 galaxies leave ±11°. The gas gives 329.4°, 0.1° outside, from the Perseus line, whose tangent is at 329.5°"),
];
/// Their tangents of the 3-kpc arms, the innermost neighbours.
const TANGENTS_3KPC: [f64; 2] = [24.4, 337.0 - 360.0];

/// The longitudes (degrees) a tangent is looked for between: halfway to the published ones either side,
/// and beyond the outermost, as far as its other edge.
fn tangent_window(published: f64) -> (f64, f64) {
    let others = || TANGENTS.iter().map(|t| t.2).chain(TANGENTS_3KPC).filter(|l| l * published > 0.0);
    let half_gap = |side: f64| others().map(|l| 0.5 * side * (l - published)).filter(|&gap| gap > 0.0).min_by(f64::total_cmp);
    let (below, above) = (half_gap(-1.0), half_gap(1.0));
    (published - below.or(above).unwrap(), published + above.or(below).unwrap())
}

/// Gaussian (degrees) the profile is smoothed by: about the median published bump in CO, 2.2° full width
/// at half maximum.
const TANGENT_SMOOTHING_DEG: f64 = 0.93;

/// Longitude (degrees, 0 to 360) of the highest peak of the emission between two longitudes, against the
/// emission of the same clouds without arms; none if it is highest at an end.
fn tangent([with, without]: [&Terminal; 2], (low, high): (f64, f64)) -> Option<f64> {
    let step = 180.0 / LONGITUDE_BINS as f64;
    let at = |k: usize| (k as f64 + 0.5) * step - 90.0;
    let smooth = |profile: &Terminal, l: f64| -> f64 { profile.iter().enumerate().map(|(k, p)| p * libm::exp(-0.5 * pow((at(k) - l) / TANGENT_SMOOTHING_DEG, 2.0))).sum() };
    let ratios: Vec<(f64, f64)> = (0..LONGITUDE_BINS).map(at).filter(|l| (low..=high).contains(l)).map(|l| (l, smooth(with, l) / smooth(without, l))).collect();
    let peak = (0..ratios.len()).max_by(|&a, &b| ratios[a].1.total_cmp(&ratios[b].1))?;
    (peak > 0 && peak + 1 < ratios.len()).then(|| ratios[peak].0.rem_euclid(360.0))
}

/// The groups at their own radii but random azimuths.
fn turned(groups: &[Group]) -> Vec<Group> {
    let mut rng = Rng::keyed(SEEDS.start, b"armless", &[groups.len() as i64]);
    let mut turned = groups.to_vec();
    for g in &mut turned {
        let (radius, azimuth) = (g.radius(), TAU * rng.random());
        (g.place[0], g.place[1]) = (radius * cos(azimuth), radius * sin(azimuth));
    }
    turned
}

/// The clouds' profile, and what it would be without arms: each spread evenly around its ring, in 3600
/// places (clouds within 10 pc of each other in radius and height share theirs).
fn terminals(clouds: &[Group]) -> [Terminal; 2] {
    const STEP: f64 = 10.0;
    const PLACES: usize = 3600;
    let mut rings: BTreeMap<(i64, i64), f64> = BTreeMap::new();
    for cloud in clouds {
        *rings.entry(((cloud.radius() / STEP).round() as i64, (cloud.place[2] / STEP).round() as i64)).or_default() += cloud.mass;
    }
    let spread = rings.iter().flat_map(|(&(radius, height), mass)| {
        (0..PLACES).map(move |k| {
            let azimuth = TAU * (k as f64 + 0.5) / PLACES as f64;
            let radius = radius as f64 * STEP;
            ([radius * cos(azimuth), radius * sin(azimuth), height as f64 * STEP], mass / PLACES as f64)
        })
    });
    [terminal(clouds.iter().map(|c| (c.place, c.mass))), terminal(spread)]
}

/// A tip of the long bar in Veneziani et al. 2017 (A&A 599, A7): the longitudes (degrees) of the field
/// they mapped, |b| < 1°, and the rectangle of their Fig. 1 whose clumps they call the bar's, toward the
/// Sun and toward l = 90° of the centre (pc, for their Sun at 8.5 kpc).
struct BarEnd {
    longitudes: (f64, f64),
    sunward: (f64, f64),
    across: (f64, f64),
}

const BAR_ENDS: [BarEnd; 2] = [
    BarEnd { longitudes: (19.0, 33.0), sunward: (2200.0, 4200.0), across: (1000.0, 4000.0) },
    BarEnd { longitudes: (-20.0, -10.0), sunward: (-3000.0, -1100.0), across: (-4250.0, -1500.0) },
];
const FIELD_LATITUDE_DEG: f64 = 1.0;
/// Far edge (pc) of their last distance bin, centred on 15.8 kpc.
const FIELD_DEPTH_PC: f64 = 18_000.0;
const BAR_SCALE: f64 = SOLAR_RADIUS_PC / 8500.0;

impl BarEnd {
    fn in_field(&self, x: f64, y: f64) -> bool {
        let (d, l) = (hypot(SUN[0] - x, y), atan2(y, SUN[0] - x).to_degrees());
        d < FIELD_DEPTH_PC * BAR_SCALE && (self.longitudes.0..self.longitudes.1).contains(&l)
    }

    fn in_tip(&self, x: f64, y: f64) -> bool {
        let inside = |v: f64, (low, high): (f64, f64)| (low * BAR_SCALE..high * BAR_SCALE).contains(&v);
        self.in_field(x, y) && inside(x, self.sunward) && inside(y, self.across)
    }

    /// Areas (pc²) of the tip and of the whole field.
    fn areas(&self) -> [f64; 2] {
        const CELL: f64 = 25.0;
        let half = (FIELD_DEPTH_PC / CELL) as i64;
        let (mut tip, mut field) = (0.0, 0.0);
        for i in -half..half {
            for j in -half..half {
                let (x, y) = ((i as f64 + 0.5) * CELL, (j as f64 + 0.5) * CELL);
                field += self.in_field(x, y) as u8 as f64;
                tip += self.in_tip(x, y) as u8 as f64;
            }
        }
        [tip * CELL * CELL, field * CELL * CELL]
    }

    /// Mean star formation rates per area (M☉ yr⁻¹ pc⁻²) of the tip and of the whole field.
    fn rates(&self, groups: &[Group]) -> [f64; 2] {
        let seen = |g: &Group| {
            let [x, y, z] = g.place;
            asin((z - SUN[2]) / sqrt(pow(SUN[0] - x, 2.0) + y * y + pow(z - SUN[2], 2.0))).to_degrees().abs() < FIELD_LATITUDE_DEG
        };
        let [tip, field] = self.areas();
        [
            embedded_rate(groups, |g| self.in_tip(g.place[0], g.place[1]) && seen(g)) / tip,
            embedded_rate(groups, |g| self.in_field(g.place[0], g.place[1]) && seen(g)) / field,
        ]
    }
}

/// W43's equivalent diameter (pc; Nguyen Luong et al. 2011), and Kennicutt 1998's star formation rate
/// (M☉/yr) per ionising photon per second, as they use for its glowing gas.
const COMPLEX_DIAMETER_PC: f64 = 140.0;
const RATE_PER_IONISING_PHOTON: f64 = 1.08e-53;

/// Star formation rate (M☉/yr) that the **H II regions** of the brightest complex of W43's size at the
/// bar's near end show: ionising light (photons/s) at places (pc), inside the tip's rectangle.
fn brightest_complex(nebulae: &[([f64; 3], f64)]) -> f64 {
    let near: Vec<_> = nebulae.iter().filter(|(p, _)| BAR_ENDS[0].in_tip(p[0], p[1])).collect();
    let within = |centre: &[f64; 3]| near.iter().filter(|(p, _)| hypot(p[0] - centre[0], p[1] - centre[1]) < 0.5 * COMPLEX_DIAMETER_PC).map(|n| n.1).sum::<f64>();
    RATE_PER_IONISING_PHOTON * near.iter().map(|(centre, _)| within(centre)).fold(0.0, f64::max)
}

/// Normal-equation sums for z = a sin φ + b cos φ over the groups of the 1 kpc ring at 15 kpc, by mass:
/// Chen et al. 2019's warp, a (R − R_w)^b sin(φ − φ_w), in one of their 1 kpc bins.
fn warp_sums(groups: &[Group]) -> [f64; 5] {
    let mut sums = [0.0; 5];
    for g in groups.iter().filter(|g| (14_500.0..15_500.0).contains(&g.radius())) {
        let [x, y, z] = g.place;
        let (s, c) = (y / g.radius(), x / g.radius());
        for (sum, term) in sums.iter_mut().zip([s * s, s * c, c * c, s * z, c * z]) {
            *sum += g.mass * term;
        }
    }
    sums
}

/// Amplitude (kpc) of the warp the sums fit.
fn warp_amplitude([ss, sc, cc, sz, cz]: [f64; 5]) -> f64 {
    let determinant = ss * cc - sc * sc;
    hypot((sz * cc - cz * sc) / determinant, (cz * ss - sz * sc) / determinant) / 1000.0
}

impl Galaxy {
    fn new(seed: u64) -> Galaxy {
        let tiles = (30_000.0 / GROUP_TILE_PC) as i64;
        let groups: Vec<Group> = (-tiles..tiles)
            .flat_map(|x| (-tiles..tiles).flat_map(move |y| groups_in_tile(seed, [x, y])))
            .map(|g| Group { place: g.center_pc, mass: g.target_mass, age: 1000.0 * g.age_gyr })
            .collect();
        let medium = Medium::new(seed);
        // Clouds sort into the arms' masks as groups of any age that counts do.
        let clouds: Vec<Group> = medium.molecular_clouds().map(|c| Group { place: c.centre_pc, mass: c.mass_solar, age: YOUNGEST_MYR }).collect();
        let nebulae: Vec<([f64; 3], f64)> = medium.hii_regions().map(|r| (r.centre_pc, r.ionising_photons_per_s)).collect();
        Galaxy {
            gas_arms: Mask::gas().masses(&clouds),
            gas_ridges: Mask::measured().masses(&clouds),
            terminal: terminals(&clouds),
            ..Galaxy::measure(&groups, &nebulae)
        }
    }

    fn measure(groups: &[Group], nebulae: &[([f64; 3], f64)]) -> Galaxy {
        let turned = turned(groups);
        Galaxy {
            rate: groups.iter().map(|g| g.mass).sum::<f64>() / (1e6 * formation_window_myr()),
            rings: std::array::from_fn(|k| embedded_rate(groups, |g| (g.radius() / RING_PC) as usize == k)),
            inside_solar: [embedded_rate(groups, |g| g.radius() < SOLAR_RADIUS_PC), embedded_rate(groups, |_| true)],
            arms: Mask::gas().masses(groups),
            ridges: Mask::measured().masses(groups),
            // The gas itself, unless the clouds are known: stars form from it at one rate per ring.
            gas_arms: Mask::gas().masses(groups),
            gas_ridges: Mask::measured().masses(groups),
            terminal: terminals(groups),
            armless: (Mask::gas().masses(&turned), Mask::measured().masses(&turned)),
            bar_ends: BAR_ENDS.map(|end| end.rates(groups)),
            complex: brightest_complex(nebulae),
            warp: warp_sums(groups),
        }
    }

    /// The galaxy as the gas gives it on average, before any cloud is drawn: the expected rate on a
    /// 50 pc grid of the mid-plane. It has no nebulae or warp.
    fn expected() -> Galaxy {
        const CELL: f64 = 50.0;
        let at = |k: i64| (k as f64 + 0.5) * CELL;
        let groups: Vec<Group> = (-500..500)
            .flat_map(|i| (-500..500).map(move |j| (at(i), at(j))))
            .map(|(x, y)| Group { place: [x, y, SUN[2]], mass: formation_rate(x, y) * CELL * CELL * (EMBEDDED_MYR - YOUNGEST_MYR), age: YOUNGEST_MYR })
            .collect();
        let galaxy = Galaxy::measure(&groups, &[]);
        Galaxy { rate: galaxy.inside_solar[1], complex: f64::NAN, warp: [f64::NAN; 5], ..galaxy }
    }
}

fn pooled<const N: usize>(galaxies: &[&Galaxy], of: impl Fn(&Galaxy) -> [f64; N]) -> [f64; N] {
    std::array::from_fn(|k| galaxies.iter().map(|g| of(g)[k]).sum::<f64>() / galaxies.len() as f64)
}

/// Rings summed over galaxies. The arms' contrasts are taken of these: a few giant groups hold much of a
/// ring's mass, and the median over one galaxy's rings then strays from 1 even without arms.
fn pooled_rings(galaxies: &[&Galaxy], of: impl Fn(&Galaxy) -> ArmMasses) -> ArmMasses {
    std::array::from_fn(|ring| std::array::from_fn(|k| galaxies.iter().map(|g| of(g)[ring][k]).sum()))
}

fn pooled_tangent(galaxies: &[&Galaxy], window: (f64, f64)) -> Option<f64> {
    tangent([&pooled(galaxies, |g| g.terminal[0]), &pooled(galaxies, |g| g.terminal[1])], window)
}

fn rows_of(galaxies: &[Galaxy]) -> Vec<Row> {
    let row = |key: &str, label: &str, estimate: Estimate| Row::new(key, label, estimate, 1);
    let fit = |galaxies: &[&Galaxy]| profile_fit(&pooled(galaxies, |g| g.rings));
    let bar_end = |k: usize| Estimate::Ratio(galaxies.iter().map(|g| (g.bar_ends[k][0], g.bar_ends[k][1])).collect());
    let mut rows = vec![
        row("star_formation_rate", "Star formation rate of the whole galaxy, from its young groups (M☉/yr)", Estimate::Mean(galaxies.iter().map(|g| g.rate).collect())),
        row("star_formation_profile_slope", "Slope of log₁₀ star formation rate per area, 5–16 kpc (dex/kpc)", jackknife(galaxies, |g| fit(g).map(|f| f.0))),
        row("star_formation_profile_intercept", "The same fit at R = 0 (log₁₀ M☉ yr⁻¹ kpc⁻²)", jackknife(galaxies, |g| fit(g).map(|f| f.1))),
        row(
            "star_formation_inside_solar_circle",
            "Share of star formation inside the solar circle",
            Estimate::Ratio(galaxies.iter().map(|g| (g.inside_solar[0], g.inside_solar[1])).collect()),
        )
        .pending("the inner disc: 17% of the stars form inside 3 kpc against Elia et al. 2022's 7%, whose survey misses sources there, with the depletion time held at 0.46 Gyr inside 5 kpc because neither fit behind it reaches further in"),
        row("molecular_arm_mask_contrast", "Molecular arm contrast: gas per area in the arms over between them, 5–12 kpc", jackknife(galaxies, |g| Some(Mask::gas().contrast(&pooled_rings(g, |g| g.gas_arms))))),
        row("young_star_arm_contrast", "Young-star arm contrast: rate per area in the arms over between them, 5–12 kpc", jackknife(galaxies, |g| Some(Mask::gas().contrast(&pooled_rings(g, |g| g.arms))))),
        row("young_star_ridge_contrast", "The same contrast on the spiral arms measured in the Milky Way", jackknife(galaxies, |g| Some(Mask::measured().contrast(&pooled_rings(g, |g| g.ridges))))),
        row("bar_end_formation_near", "Star formation per area at the bar's near end over that of its field, l 19–33°", bar_end(0)),
        row("bar_end_formation_far", "Star formation per area at the bar's far end over that of its field, l 340–350°", bar_end(1)),
        row(
            "bar_end_complex_formation_rate",
            "Star formation rate the H II regions of the brightest W43-sized complex at the bar's near end show (M☉/yr)",
            Estimate::Mean(galaxies.iter().map(|g| g.complex).collect()),
        ),
        row("cepheid_warp_15kpc", "Warp amplitude of young stars at 15 kpc (kpc)", jackknife(galaxies, |g| Some(warp_amplitude(pooled(g, |g| g.warp))))),
    ];
    rows.extend(TANGENTS.map(|(key, name, published, missed)| {
        let estimate = jackknife(galaxies, |g| pooled_tangent(g, tangent_window(published)));
        row(key, &format!("Longitude of the {name} in molecular gas (°)"), estimate).pending(missed)
    }));
    rows
}

/// Every seed's galaxy, on the machine's threads: each holds its groups and indexes only while it is measured.
fn galaxies(seeds: Range<u64>) -> Vec<Galaxy> {
    par_map(seeds.collect(), |&seed| Galaxy::new(seed))
}

pub fn rows() -> Vec<Row> {
    rows_of(&galaxies(SEEDS))
}

/// `gx_stats star-formation`: every row in each galaxy by itself, and the pooled profile by ring.
pub fn print_each() {
    let galaxies = galaxies(SEEDS);
    let values = |galaxies: &[Galaxy]| rows_of(galaxies).iter().map(|row| row.estimate.summary().0).collect::<Vec<_>>();
    let each: Vec<Vec<f64>> = galaxies.chunks(1).map(values).collect();
    let expected = values(&[Galaxy::expected()]);
    println!("| Row | expected | pooled | ± | seed {} | lowest | highest |\n|---|---|---|---|---|---|---|", SEEDS.start);
    for (k, (row, all)) in rows_of(&galaxies).iter().zip(values(&galaxies)).enumerate() {
        let one: Vec<f64> = each.iter().map(|v| v[k]).collect();
        let (low, high) = one.iter().fold((f64::MAX, f64::MIN), |(a, b), &v| (a.min(v), b.max(v)));
        let (_, spread, n) = row.estimate.summary();
        println!("| `{}` | {:.4} | {all:.4} | {:.4} | {:.4} | {low:.4} | {high:.4} |", row.key, expected[k], spread / sqrt(n as f64), one[0]);
    }
    println!();
    for (seed, values) in SEEDS.zip(&each) {
        println!("seed {seed}: {}", values.iter().map(|v| format!("{v:.4}")).collect::<Vec<_>>().join(" "));
    }
    let all: Vec<&Galaxy> = galaxies.iter().collect();
    println!("\nThe two arm contrasts, all the gas arms and the measured ones:");
    let contrasts = |arms: &ArmMasses, ridges: &ArmMasses| println!("  {:.4} {:.4}", Mask::gas().contrast(arms), Mask::measured().contrast(ridges));
    println!("molecular clouds");
    contrasts(&pooled_rings(&all, |g| g.gas_arms), &pooled_rings(&all, |g| g.gas_ridges));
    println!("young groups");
    contrasts(&pooled_rings(&all, |g| g.arms), &pooled_rings(&all, |g| g.ridges));
    println!("with every group turned to a random azimuth");
    contrasts(&pooled_rings(&all, |g| g.armless.0), &pooled_rings(&all, |g| g.armless.1));
    println!("expected from the gas, before any cloud is drawn");
    let galaxy = Galaxy::expected();
    contrasts(&galaxy.arms, &galaxy.ridges);
    println!("\nTangents, each window as it is and with either edge moved 3°: in the clouds, then the gas");
    for (key, _, published, _) in TANGENTS {
        let (low, high) = tangent_window(published);
        println!("{key}, {:.2}° to {:.2}°", low.rem_euclid(360.0), high.rem_euclid(360.0));
        for of in [&all[..], &[&galaxy]] {
            let found: Vec<_> = [(0.0, 0.0), (-3.0, 0.0), (3.0, 0.0), (0.0, -3.0), (0.0, 3.0)]
                .map(|(a, b)| pooled_tangent(of, (low + a, high + b)).map_or("none".into(), |l| format!("{l:.1}")))
                .into();
            println!("  {}", found.join(" "));
        }
    }
    let rings = pooled(&all, |g| g.rings);
    let total: f64 = pooled(&all, |g| [g.inside_solar[1]])[0];
    println!("\nR (kpc), log10 rate per area, share of the rate inside the ring's outer edge");
    let mut inside = 0.0;
    for (k, rate) in rings.iter().enumerate() {
        let (inner, outer) = (0.5 * k as f64, 0.5 * (k + 1) as f64);
        inside += rate;
        println!("{:.2} {:.3} {:.4}", 0.5 * (inner + outer), log10(rate / (PI * (outer * outer - inner * inner))), inside / total);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Evenly spread groups of the plane whose masses follow `density` at (R, azimuth).
    fn disc(density: impl Fn(f64, f64) -> f64) -> Vec<Group> {
        let golden = PI * (3.0 - sqrt(5.0));
        (0..400_000)
            .map(|k| {
                let (radius, azimuth) = (16_000.0 * sqrt((k as f64 + 0.5) / 400_000.0), golden * k as f64);
                Group { place: [radius * cos(azimuth), radius * sin(azimuth), 0.0], mass: density(radius, azimuth), age: 2.0 }
            })
            .collect()
    }

    #[test]
    fn the_arm_contrasts_are_those_of_the_masks_and_none_without_arms() {
        for mask in [Mask::gas(), Mask::measured()] {
            let mut groups = disc(|_, _| 1.0);
            assert!((mask.contrast(&mask.masses(&groups)) - 1.0).abs() < 0.03);
            for g in &mut groups {
                g.mass = if mask.on(g.place[0], g.place[1]) { 2.5 } else { 1.0 };
            }
            assert!((mask.contrast(&mask.masses(&groups)) - 2.5).abs() < 0.08);
        }
    }

    #[test]
    fn a_tangent_is_where_a_ring_of_gas_is_seen_edge_on() {
        // A narrow ring at 5 kpc is seen tangentially at asin(5/8.178) = 37.7° either side, less a little
        // for its width; an even disc shows no tangent there.
        let groups = disc(|radius, _| if (radius - 5000.0).abs() < 200.0 { 20.0 } else { 1.0 });
        let even = disc(|_, _| 1.0);
        let ([groups, spread], [_, even]) = (terminals(&groups), terminals(&even));
        for (window, expected) in [((30.0, 45.0), 37.7), ((-45.0, -30.0), 322.3)] {
            let found = tangent([&groups, &even], window).unwrap();
            assert!((found - expected).abs() < 2.0, "{found}");
        }
        assert_eq!(tangent([&spread, &even], (50.0, 70.0)), None);
    }

    #[test]
    fn tangent_windows_end_halfway_to_the_neighbours() {
        let window = |key: &str| tangent_window(TANGENTS.iter().find(|t| t.0 == key).unwrap().2);
        for (key, low, high) in [("arm_tangent_scutum", 27.55, 40.05), ("arm_tangent_sagittarius", 40.05, 58.75), ("arm_tangent_carina", -87.05, -65.35)] {
            let (a, b) = window(key);
            assert!((a - low).abs() < 1e-9 && (b - high).abs() < 1e-9, "{key}: {a} {b}");
        }
    }

    #[test]
    fn an_exponential_disc_has_its_own_profile() {
        // 400 000 groups over 16 kpc: 497.4 per kpc², over 2 Myr.
        let groups = disc(|radius, _| pow(10.0, -0.3 - 0.28 * radius / 1000.0) * 2e6 * PI * 256.0 / 400_000.0);
        let rings = std::array::from_fn(|k| embedded_rate(&groups, |g| (g.radius() / RING_PC) as usize == k));
        let (slope, intercept) = profile_fit(&rings).unwrap();
        assert!((slope + 0.28).abs() < 0.002 && (intercept + 0.3).abs() < 0.02, "{slope} {intercept}");
    }

    #[test]
    fn a_uniform_disc_has_no_bar_ends() {
        let groups = disc(|_, _| 1.0);
        for end in &BAR_ENDS {
            // The disc ends at 16 kpc, just beyond both fields.
            let [tip, field] = end.rates(&groups);
            assert!((tip / field - 1.0).abs() < 0.05, "{}", tip / field);
        }
        let point = |x: f64, q: f64| ([x, 2500.0, 0.0], q);
        let brightest = brightest_complex(&[point(3000.0, 1e51), point(3050.0, 1e51), point(3400.0, 1.5e51), point(-3000.0, 9e51)]);
        assert!((brightest / (2e51 * RATE_PER_IONISING_PHOTON) - 1.0).abs() < 1e-9);
    }

    #[test]
    fn the_warp_is_the_amplitude_of_the_sine() {
        let mut groups = disc(|_, _| 1.0);
        for g in &mut groups {
            g.place[2] = 850.0 * sin(atan2(g.place[1], g.place[0]) - 0.3) + 100.0;
        }
        assert!((warp_amplitude(warp_sums(&groups)) - 0.85).abs() < 0.005);
    }
}
