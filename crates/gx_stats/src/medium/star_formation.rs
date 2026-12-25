//! Star formation rows (#65): the **young groups** the gas gives birth to (ADR 0006), measured the way
//! the Milky Way's young stars are. Nothing here is an input: the rate, its radial profile, the arms'
//! contrast, the bar ends and the warp are all what the **molecular clouds** hand down.
//!
//! The Milky Way is one galaxy and a few giant clouds hold much of its gas, so each row pools
//! [`SEEDS`] galaxies and its error says how far they scatter; `gx_stats star-formation` prints each.

use super::par_map;
use crate::score::{Estimate, Row, jackknife};
use gx_core::Rng;
use gx_galaxy::clusters::{GROUP_TILE_PC, disc_formation_rate, formation_rate, formation_window_myr, groups_in_tile};
use gx_galaxy::medium::Medium;
use gx_galaxy::model::SUN;
use gx_galaxy::morphology::{ARMS, GAS_ARM_PITCH, SOLAR_RADIUS_PC, stellar_arm_phase};
use libm::{asin, atan2, cos, hypot, log10, pow, sin, sqrt};
use std::f64::consts::{PI, TAU};
use std::ops::Range;
use std::sync::OnceLock;

#[cfg(test)]
pub const KEYS: [&str; 11] = [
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
    arms: [[f64; 3]; ARM_RINGS],
    ridges: [[f64; 2]; ARM_RINGS],
    /// Molecular hydrogen (M☉) on and between the arms, as [`arm_masses`] sorts stars.
    gas_arms: [[f64; 3]; ARM_RINGS],
    /// The two with every group turned to a random azimuth: a galaxy without arms.
    armless: ([[f64; 3]; ARM_RINGS], [[f64; 2]; ARM_RINGS]),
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

/// Querejeta et al. 2024's masks: log-spiral bands along the stellar arms, 1–2 kpc wide.
const ARM_MASK_WIDTH_PC: f64 = 1500.0;
/// Radii (pc) where the arms are at full strength, as for the molecular gas's own contrast.
const ARM_RADII_PC: (f64, f64) = (5000.0, 12_000.0);

/// 500 pc rings the arms' contrast is measured in.
const ARM_RINGS: usize = ((ARM_RADII_PC.1 - ARM_RADII_PC.0) / RING_PC) as usize;

/// The groups Hα counts in the arms' rings, with the ring of each.
fn in_arm_rings(groups: &[Group]) -> impl Iterator<Item = (usize, &Group)> {
    let (from, to) = ARM_RADII_PC;
    groups.iter().filter(move |g| g.age < H_ALPHA_MYR && (from..to).contains(&g.radius())).map(move |g| (((g.radius() - from) / RING_PC) as usize, g))
}

/// Mass (M☉) formed in each ring on each of the two stellar arms and between them.
fn arm_masses(groups: &[Group]) -> [[f64; 3]; ARM_RINGS] {
    let mut mass = [[0.0; 3]; ARM_RINGS];
    for (ring, g) in in_arm_rings(groups) {
        let radius = g.radius();
        let off = (atan2(g.place[1], g.place[0]) - stellar_arm_phase(radius)).rem_euclid(TAU);
        let arm = (off / PI).round() as usize % 2;
        let along = (off + 0.5 * PI).rem_euclid(PI) - 0.5 * PI;
        let on = along.abs() * radius * sin(GAS_ARM_PITCH) < 0.5 * ARM_MASK_WIDTH_PC;
        mass[ring][if on { arm } else { 2 }] += g.mass;
    }
    mass
}

/// Querejeta et al. 2024's nominal contrast: in each 500 pc ring, the mean surface density of star
/// formation inside each arm's mask over that of the ring outside the masks; the median over rings and
/// arms.
fn arm_contrast(mass: &[[f64; 3]; ARM_RINGS]) -> f64 {
    let contrasts = mass.iter().enumerate().flat_map(|(k, &[one, two, between])| {
        let inner = ARM_RADII_PC.0 + k as f64 * RING_PC;
        let arm_area = ARM_MASK_WIDTH_PC * RING_PC / sin(GAS_ARM_PITCH);
        let ring_area = PI * RING_PC * (2.0 * inner + RING_PC);
        [one, two].map(|on| on / arm_area / (between / (ring_area - 2.0 * arm_area)))
    });
    median(contrasts.collect())
}

/// Azimuths (radians) either side of the Sun's that the measured arms cover: beyond, most have no
/// parallaxes.
const RIDGE_AZIMUTH: f64 = 0.5 * PI;

/// Whether (x, y) lies in a mask of the same width along any spiral arm *measured* in the Milky Way
/// (Lin et al. 2026's fits to masers, young stars and Cepheids).
fn on_ridge(x: f64, y: f64) -> bool {
    static RIDGES: OnceLock<Vec<(f64, f64)>> = OnceLock::new();
    let ridges = RIDGES.get_or_init(|| ARMS.iter().flat_map(|arm| arm.path().into_iter().step_by(2)).collect());
    let reach = 0.5 * ARM_MASK_WIDTH_PC;
    ridges.iter().any(|(u, v)| (x - u) * (x - u) + (y - v) * (y - v) < reach * reach)
}

/// Mass (M☉) formed in each ring between the arms measured in the Milky Way and on them, on the Sun's
/// side of the centre.
fn ridge_masses(groups: &[Group]) -> [[f64; 2]; ARM_RINGS] {
    let mut mass = [[0.0; 2]; ARM_RINGS];
    for (ring, g) in in_arm_rings(groups) {
        let [x, y, _] = g.place;
        if atan2(y, x).abs() < RIDGE_AZIMUTH {
            mass[ring][on_ridge(x, y) as usize] += g.mass;
        }
    }
    mass
}

/// The same contrast on those arms, all in one mask. [`arm_contrast`] asks how strongly young stars crowd
/// into the model's arms; this asks whether they crowd where the Galaxy's arms are.
fn ridge_contrast(mass: &[[f64; 2]; ARM_RINGS]) -> f64 {
    // Share of each ring's area in the mask.
    static COVER: OnceLock<Vec<f64>> = OnceLock::new();
    let cover = COVER.get_or_init(|| {
        let (radii, azimuths) = (10, 720);
        let on = |ring: usize, i: usize, j: usize| {
            let radius = ARM_RADII_PC.0 + RING_PC * (ring as f64 + (i as f64 + 0.5) / radii as f64);
            let azimuth = RIDGE_AZIMUTH * (2.0 * (j as f64 + 0.5) / azimuths as f64 - 1.0);
            on_ridge(radius * cos(azimuth), radius * sin(azimuth))
        };
        (0..ARM_RINGS).map(|ring| (0..radii * azimuths).filter(|k| on(ring, k / azimuths, k % azimuths)).count() as f64 / (radii * azimuths) as f64).collect()
    });
    median(mass.iter().zip(cover).map(|([between, on], cover)| on / cover / (between / (1.0 - cover))).collect())
}

fn median(mut values: Vec<f64>) -> f64 {
    values.sort_by(f64::total_cmp);
    let half = values.len() / 2;
    0.5 * (values[half - 1] + values[half])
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
        Galaxy { gas_arms: arm_masses(&clouds), ..Galaxy::measure(&groups, &nebulae) }
    }

    fn measure(groups: &[Group], nebulae: &[([f64; 3], f64)]) -> Galaxy {
        let turned = turned(groups);
        Galaxy {
            rate: groups.iter().map(|g| g.mass).sum::<f64>() / (1e6 * formation_window_myr()),
            rings: std::array::from_fn(|k| embedded_rate(groups, |g| (g.radius() / RING_PC) as usize == k)),
            inside_solar: [embedded_rate(groups, |g| g.radius() < SOLAR_RADIUS_PC), embedded_rate(groups, |_| true)],
            arms: arm_masses(groups),
            ridges: ridge_masses(groups),
            // The gas itself, unless the clouds are known: stars form from it at one rate per ring.
            gas_arms: arm_masses(groups),
            armless: (arm_masses(&turned), ridge_masses(&turned)),
            bar_ends: BAR_ENDS.map(|end| end.rates(groups)),
            complex: brightest_complex(nebulae),
            warp: warp_sums(groups),
        }
    }

    /// The galaxy as the gas gives it on average, before any cloud is drawn: the expected rate on a
    /// 50 pc grid of the mid-plane, with the clouds' arms `strength` times as strong. It has no nebulae or
    /// warp.
    fn expected(strength: f64) -> Galaxy {
        const CELL: f64 = 50.0;
        let at = |k: i64| (k as f64 + 0.5) * CELL;
        // From 5.5 kpc out the rate departs from its ring's mean by the arms alone.
        let rate = |x: f64, y: f64| {
            let radius = hypot(x, y);
            if radius < 5500.0 { return formation_rate(x, y) }
            let mean = disc_formation_rate(radius);
            mean + strength * (formation_rate(x, y) - mean)
        };
        let groups: Vec<Group> = (-500..500)
            .flat_map(|i| (-500..500).map(move |j| (at(i), at(j))))
            .map(|(x, y)| Group { place: [x, y, SUN[2]], mass: rate(x, y) * CELL * CELL * (EMBEDDED_MYR - YOUNGEST_MYR), age: YOUNGEST_MYR })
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
fn pooled_rings<const N: usize>(galaxies: &[&Galaxy], of: impl Fn(&Galaxy) -> [[f64; N]; ARM_RINGS]) -> [[f64; N]; ARM_RINGS] {
    std::array::from_fn(|ring| std::array::from_fn(|k| galaxies.iter().map(|g| of(g)[ring][k]).sum()))
}

fn rows_of(galaxies: &[Galaxy]) -> Vec<Row> {
    let row = |key: &str, label: &str, estimate: Estimate| Row::new(key, label, estimate, 1);
    let fit = |galaxies: &[&Galaxy]| profile_fit(&pooled(galaxies, |g| g.rings));
    let bar_end = |k: usize| Estimate::Ratio(galaxies.iter().map(|g| (g.bar_ends[k][0], g.bar_ends[k][1])).collect());
    vec![
        row("star_formation_rate", "Star formation rate of the whole galaxy, from its young groups (M☉/yr)", Estimate::Mean(galaxies.iter().map(|g| g.rate).collect())),
        row("star_formation_profile_slope", "Slope of log₁₀ star formation rate per area, 5–16 kpc (dex/kpc)", jackknife(galaxies, |g| fit(g).map(|f| f.0)))
            .pending("0.0015 too steep, a third of the row's own error: the rate the gas gives on average has −0.287, inside the range, and the few groups of the outermost rings steepen the drawn one"),
        row("star_formation_profile_intercept", "The same fit at R = 0 (log₁₀ M☉ yr⁻¹ kpc⁻²)", jackknife(galaxies, |g| fit(g).map(|f| f.1))),
        row(
            "star_formation_inside_solar_circle",
            "Share of star formation inside the solar circle",
            Estimate::Ratio(galaxies.iter().map(|g| (g.inside_solar[0], g.inside_solar[1])).collect()),
        )
        .pending("the inner disc: 17% of the stars form inside 3 kpc against Elia et al. 2022's 7%, whose survey misses sources there, with the depletion time held at 0.46 Gyr inside 5 kpc because neither fit behind it reaches further in"),
        row("molecular_arm_mask_contrast", "Molecular arm contrast: gas per area in the arms over between them, 5–12 kpc", jackknife(galaxies, |g| Some(arm_contrast(&pooled_rings(g, |g| g.gas_arms))))),
        row("young_star_arm_contrast", "Young-star arm contrast: rate per area in the arms over between them, 5–12 kpc", jackknife(galaxies, |g| Some(arm_contrast(&pooled_rings(g, |g| g.arms))))),
        row("young_star_ridge_contrast", "The same contrast on the spiral arms measured in the Milky Way", jackknife(galaxies, |g| Some(ridge_contrast(&pooled_rings(g, |g| g.ridges)))))
            .pending("where the arms lie, not how strong they are: clouds are seeded on the two broad stellar arms of a K-band fit, which only Norma's measured arm follows, with the Local arm in the gap between them; stronger cloud arms would lower this row. Clouds need the measured arms"),
        row("bar_end_formation_near", "Star formation per area at the bar's near end over that of its field, l 19–33°", bar_end(0))
            .pending("the gas's steep profile, not the bar: the tip lies on the molecular ring and its field reaches 11 kpc out, so the average rate the gas gives is already 1.85 times the field's"),
        row("bar_end_formation_far", "Star formation per area at the bar's far end over that of its field, l 340–350°", bar_end(1)),
        row(
            "bar_end_complex_formation_rate",
            "Star formation rate the H II regions of the brightest W43-sized complex at the bar's near end show (M☉/yr)",
            Estimate::Mean(galaxies.iter().map(|g| g.complex).collect()),
        ),
        row("cepheid_warp_15kpc", "Warp amplitude of young stars at 15 kpc (kpc)", jackknife(galaxies, |g| Some(warp_amplitude(pooled(g, |g| g.warp))))),
    ]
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
    let expected = values(&[Galaxy::expected(1.0)]);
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
    println!("\nThe two arm contrasts, model arms and measured arms:");
    let contrasts = |arms: &[[f64; 3]; ARM_RINGS], ridges: &[[f64; 2]; ARM_RINGS]| println!("  {:.4} {:.4}", arm_contrast(arms), ridge_contrast(ridges));
    println!("with every group turned to a random azimuth");
    contrasts(&pooled_rings(&all, |g| g.armless.0), &pooled_rings(&all, |g| g.armless.1));
    // 1 + A cos 2Δφ gives arms 1.49 times the gas between them at A = 0.31, and 2.0, the top of the
    // published range, at π/6.
    for amplitude in [0.31, PI / 6.0] {
        let galaxy = Galaxy::expected(amplitude / 0.31);
        println!("expected with cloud seeding amplitude {amplitude:.3}");
        contrasts(&galaxy.arms, &galaxy.ridges);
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
    fn the_arm_contrast_is_that_of_the_masks_and_none_without_arms() {
        assert!((arm_contrast(&arm_masses(&disc(|_, _| 1.0))) - 1.0).abs() < 0.03);
        let banded = disc(|radius, azimuth| {
            let along = (azimuth - stellar_arm_phase(radius) + 0.5 * PI).rem_euclid(PI) - 0.5 * PI;
            if along.abs() * radius * sin(GAS_ARM_PITCH) < 750.0 { 2.5 } else { 1.0 }
        });
        assert!((arm_contrast(&arm_masses(&banded)) - 2.5).abs() < 0.08);
    }

    #[test]
    fn the_ridge_contrast_sees_only_arms_that_lie_on_the_measured_ones() {
        assert!((ridge_contrast(&ridge_masses(&disc(|_, _| 1.0))) - 1.0).abs() < 0.03);
        let mut groups = disc(|_, _| 1.0);
        for g in &mut groups {
            g.mass = if on_ridge(g.place[0], g.place[1]) { 2.5 } else { 1.0 };
        }
        assert!((ridge_contrast(&ridge_masses(&groups)) - 2.5).abs() < 0.08);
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
