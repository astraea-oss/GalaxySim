//! Milky Way stellar arms, the gas arms on the observed ridges of young stars, and the present-day
//! thin-disc warp
//! (Python `morphology.py`; sources there and in the README).

use libm::{acos, atan2, cos, exp, floor, hypot, log, sin, sqrt, tan};
use std::collections::HashMap;
use std::f64::consts::{PI, TAU};
use std::sync::OnceLock;

/// Angle of the bar's near end from the Sun–centre line (Hunt & Vasiliev 2025: 25 ± 5°).
pub const BAR_ANGLE: f64 = 27.0 * (PI / 180.0);
/// The stellar **bar length** (glossary): how far the bar's excess of stars reaches along its long
/// axis, the photometric half-length of Wegg et al. (2015), 5.0 ± 0.2 kpc. Not the orbit length.
/// It does not set the bar's density (`model::long_bar_profile`) or the arms (`STELLAR_ARM_ANCHOR_PC`).
pub const BAR_HALF_LENGTH_PC: f64 = 5000.0;
/// How far stars trapped in bar-shaped orbits reach, ~3.5 ± 0.5 kpc (Lucey et al. 2023, Zhang et al.
/// 2024, Langford et al. 2026). Documented for later dynamics; nothing uses it yet.
pub const BAR_ORBIT_HALF_LENGTH_PC: (f64, f64) = (3500.0, 500.0);
/// Bar pattern speed Ω_b, 37 ± 4 km/s/kpc (Hunt & Vasiliev 2025 consensus range). Nothing uses it yet.
pub const BAR_PATTERN_SPEED_KM_S_KPC: (f64, f64) = (37.0, 4.0);
/// Bar corotation radius, 6.3 ± 0.7 kpc, derived from Ω_b with a flat 230–235 km/s rotation curve and
/// consistent with Portail 2017, Sanders 2019 and Clarke & Gerhard 2022. Nothing uses it yet.
pub const BAR_COROTATION_RADIUS_PC: (f64, f64) = (6300.0, 700.0);
pub const SOLAR_RADIUS_PC: f64 = 8178.0;
/// Where the broad stellar arms start and the azimuth their crests leave from. Equal to the bar's
/// length and angle today, but separate so that retuning the bar cannot rotate the arms.
const STELLAR_ARM_ANCHOR_PC: f64 = 5000.0;
const STELLAR_ARM_ANCHOR_ANGLE: f64 = 27.0 * (PI / 180.0);
const STELLAR_ARM_PITCH: f64 = 15.6 * (PI / 180.0);
const STELLAR_ARM_AMPLITUDE: f64 = 0.20;
const STELLAR_ARM_FULL_STRENGTH_PC: (f64, f64) = (8000.0, 12000.0);
const STELLAR_ARM_OUTER_LIMIT_PC: f64 = 18500.0;
const SOLAR_SPIRAL_GUARD_PC: f64 = 225.0;
const SOLAR_SPIRAL_TAPER_PC: f64 = 625.0;

const ARM_TILE_PC: f64 = 1000.0;

const WARP_START_PC: f64 = 9260.0;
const WARP_NODE: f64 = 17.4 * (PI / 180.0);
const WARP_SLOPE: f64 = 0.148;
const WARP_LIMIT_PC: f64 = 20000.0;

fn radians(degrees: f64) -> f64 {
    degrees * (PI / 180.0)
}

fn degrees(radians: f64) -> f64 {
    radians * (180.0 / PI)
}

/// Python's `round` (half to even).
pub fn round_half_even(x: f64) -> f64 {
    libm::rint(x)
}

pub fn smoothstep(fraction: f64) -> f64 {
    let t = fraction.clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// A fitted spiral arm (Lin et al. 2026, Table 3).
#[derive(Clone, Copy, Debug)]
pub struct SpiralArm {
    pub name: &'static str,
    pub radius_pc: f64,
    pub azimuth_deg: f64,
    pub pitch_deg: f64,
    pub width_pc: f64,
    pub azimuth_limits_deg: (f64, f64),
}

impl SpiralArm {
    pub fn radius_at(&self, angle_deg: f64) -> f64 {
        self.radius_pc * exp(-radians(angle_deg - self.azimuth_deg) * tan(radians(self.pitch_deg)))
    }

    pub fn path(&self) -> Vec<(f64, f64)> {
        let (low, high) = self.azimuth_limits_deg;
        let steps = libm::ceil((high - low) * 4.0) as i64;
        (0..=steps)
            .map(|index| {
                let angle_deg = low + (high - low) * index as f64 / steps as f64;
                let angle = radians(angle_deg);
                let radius = self.radius_at(angle_deg);
                (radius * cos(angle), radius * sin(angle))
            })
            .collect()
    }
}

pub const ARMS: [SpiralArm; 7] = [
    SpiralArm { name: "Norma", radius_pc: 5560.0, azimuth_deg: -2.4, pitch_deg: 14.86, width_pc: 360.0, azimuth_limits_deg: (-118.0, 146.0) },
    SpiralArm { name: "Perseus", radius_pc: 6060.0, azimuth_deg: 165.8, pitch_deg: 9.48, width_pc: 630.0, azimuth_limits_deg: (-35.0, 374.0) },
    SpiralArm { name: "Centaurus", radius_pc: 5310.0, azimuth_deg: -41.4, pitch_deg: 12.52, width_pc: 170.0, azimuth_limits_deg: (-93.0, 1.0) },
    SpiralArm { name: "Sagittarius", radius_pc: 6170.0, azimuth_deg: 49.3, pitch_deg: 2.00, width_pc: 440.0, azimuth_limits_deg: (20.0, 89.0) },
    SpiralArm { name: "Carina", radius_pc: 8100.0, azimuth_deg: -29.1, pitch_deg: 18.09, width_pc: 440.0, azimuth_limits_deg: (-95.0, 22.0) },
    SpiralArm { name: "Local", radius_pc: 7770.0, azimuth_deg: 24.5, pitch_deg: 13.56, width_pc: 380.0, azimuth_limits_deg: (-38.0, 57.0) },
    SpiralArm { name: "Outer", radius_pc: 11270.0, azimuth_deg: 63.2, pitch_deg: 5.33, width_pc: 690.0, azimuth_limits_deg: (4.0, 101.0) },
];
const NORMA: usize = 0;
const PERSEUS: usize = 1;
const CENTAURUS: usize = 2;
const SAGITTARIUS: usize = 3;
const CARINA: usize = 4;
const OUTER: usize = 6;

/// (azimuth °, radius pc, pitch °)
type Knot = (f64, f64, f64);

/// An inferred continuation joining fitted arms.
#[derive(Clone, Debug)]
pub struct ArmContinuation {
    pub name: &'static str,
    pub start: Knot,
    pub end: Knot,
    pub width_pc: f64,
    pub taper_start_deg: f64,
    pub taper_end_deg: f64,
}

impl ArmContinuation {
    /// Interpolate log radius with the tangent of each adjoining segment; (x, y, weight).
    pub fn path(&self) -> Vec<(f64, f64, f64)> {
        let (start_angle, start_radius, start_pitch) = self.start;
        let (end_angle, end_radius, end_pitch) = self.end;
        let span = end_angle - start_angle;
        let (start_log, end_log) = (log(start_radius), log(end_radius));
        let start_slope = -radians(span) * tan(radians(start_pitch));
        let end_slope = -radians(span) * tan(radians(end_pitch));
        let steps = libm::ceil(span * 4.0) as i64;
        (0..=steps)
            .map(|index| {
                let t = index as f64 / steps as f64;
                let angle = radians(start_angle + span * t);
                let blend = t * t * (3.0 - 2.0 * t);
                let radius = exp(
                    (1.0 - blend) * start_log + blend * end_log + t * (1.0 - t) * ((1.0 - t) * start_slope - t * end_slope),
                );
                let mut weight = 1.0;
                if self.taper_start_deg != 0.0 {
                    weight *= smoothstep(span * t / self.taper_start_deg);
                }
                if self.taper_end_deg != 0.0 {
                    weight *= smoothstep(span * (1.0 - t) / self.taper_end_deg);
                }
                (radius * cos(angle), radius * sin(angle), weight)
            })
            .collect()
    }
}

fn arm_knot(arm: usize, angle: f64, wrap: f64) -> Knot {
    (angle + wrap, ARMS[arm].radius_at(angle), ARMS[arm].pitch_deg)
}

fn far_sagittarius_knot(angle: f64) -> Knot {
    (angle, 6060.0 * exp(-radians(angle - 22.0) * tan(radians(1.7))), 1.7)
}

fn sightline_knot(longitude: f64, latitude: f64, distance_pc: f64, pitch: f64) -> Knot {
    let planar = distance_pc * cos(radians(latitude));
    let longitude = radians(longitude);
    let (x, y) = (SOLAR_RADIUS_PC - planar * cos(longitude), planar * sin(longitude));
    (degrees(atan2(y, x)), hypot(x, y), pitch)
}

pub fn far_maser() -> (f64, f64) {
    (SOLAR_RADIUS_PC - 20400.0 * cos(radians(7.47)), 20400.0 * sin(radians(7.47)))
}

fn continuation(name: &'static str, start: Knot, end: Knot, width_pc: f64, taper_start_deg: f64, taper_end_deg: f64) -> ArmContinuation {
    ArmContinuation { name, start, end, width_pc, taper_start_deg, taper_end_deg }
}

pub fn continuations() -> &'static [ArmContinuation] {
    static CONTINUATIONS: OnceLock<Vec<ArmContinuation>> = OnceLock::new();
    CONTINUATIONS.get_or_init(|| {
        let (fx, fy) = far_maser();
        let far_scutum: Knot = (degrees(atan2(fy, fx)), hypot(fx, fy), 15.0);
        let echo = sightline_knot(53.0, 4.3, 19000.0, 20.0);
        let bend: Knot = (125.0, 13900.0, 10.0);
        vec![
            continuation("Norma", arm_knot(NORMA, -197.0, 0.0), arm_knot(NORMA, -118.0, 0.0), 410.0, 24.0, 0.0),
            continuation("Carina", (-148.0, 15600.0, 12.0), arm_knot(CARINA, -95.0, 0.0), 500.0, 26.0, 0.0),
            continuation("Outer", arm_knot(OUTER, -78.0, 0.0), arm_knot(OUTER, 4.0, 0.0), 690.0, 25.0, 0.0),
            continuation("Outer", arm_knot(OUTER, 101.0, 0.0), (158.0, 9750.0, 8.0), 690.0, 0.0, 23.0),
            continuation("Far Sagittarius", arm_knot(SAGITTARIUS, 89.0, 0.0), far_sagittarius_knot(104.0), 440.0, 0.0, 0.0),
            continuation("Far Sagittarius", far_sagittarius_knot(104.0), far_sagittarius_knot(181.0), 440.0, 0.0, 24.0),
            continuation("Far Scutum–Centaurus", (93.0, 16400.0, 20.0), echo, 470.0, 9.0, 0.0),
            continuation("Far Scutum–Centaurus", echo, bend, 470.0, 0.0, 0.0),
            continuation("Far Scutum–Centaurus", bend, far_scutum, 470.0, 0.0, 0.0),
            continuation("Far Scutum–Centaurus", far_scutum, arm_knot(CENTAURUS, -93.0, 360.0), 380.0, 0.0, 0.0),
        ]
    })
}

/// Peak thin-disc displacement from the linear Cepheid fit of Chen et al. (2019).
pub fn warp_amplitude(radius: f64) -> f64 {
    WARP_SLOPE * (radius.min(WARP_LIMIT_PC) - WARP_START_PC).max(0.0)
}

/// Reduce the young ridge only in the gas-supported Perseus lull.
fn perseus_ridge_weight(x: f64, y: f64) -> f64 {
    if x <= 0.0 || y <= 0.0 {
        return 1.0;
    }
    let longitude = degrees(atan2(y, SOLAR_RADIUS_PC - x));
    let lull = smoothstep((longitude - 50.0) / (64.0 - 50.0)) * smoothstep((80.0 - longitude) / (80.0 - 76.0));
    1.0 - 0.30 * lull
}

/// A fitted arm's ridge, weaker in the Perseus lull.
fn weighted_ridge(arm: &SpiralArm) -> Vec<(f64, f64, f64)> {
    arm.path().into_iter().map(|(x, y)| (x, y, if arm.name == "Perseus" { perseus_ridge_weight(x, y) } else { 1.0 })).collect()
}

/// (x0, y0, dx, dy, 1/length², 1/width², penalty)
type Segment = [f64; 7];
pub type Tiles = HashMap<(i64, i64), Vec<Segment>>;

fn tile_of(v: f64) -> i64 {
    floor(v / ARM_TILE_PC) as i64
}

fn add_ridges(tiles: &mut Tiles, width_pc: f64, points: &[(f64, f64, f64)]) {
    let mut reduced = vec![points[0]];
    for point in &points[1..points.len() - 1] {
        let last = reduced[reduced.len() - 1];
        if hypot(point.0 - last.0, point.1 - last.1) >= 100.0 {
            reduced.push(*point);
        }
    }
    reduced.push(points[points.len() - 1]);
    let margin = 4.0 * width_pc;
    for pair in reduced.windows(2) {
        let ((x, y, start_weight), (u, v, end_weight)) = (pair[0], pair[1]);
        let (dx, dy) = (u - x, v - y);
        let weight = (start_weight + end_weight) / 2.0;
        let penalty = -2.0 * log(weight);
        let segment = [x, y, dx, dy, 1.0 / (dx * dx + dy * dy), 1.0 / (width_pc * width_pc), penalty];
        for ix in tile_of(x.min(u) - margin)..=tile_of(x.max(u) + margin) {
            for iy in tile_of(y.min(v) - margin)..=tile_of(y.max(v) + margin) {
                tiles.entry((ix, iy)).or_default().push(segment);
            }
        }
    }
}

/// Squared distance from a segment in its widths, without its penalty.
fn segment_distance_squared(x: f64, y: f64, &[x0, y0, dx, dy, inverse_length, inverse_width, _]: &Segment) -> f64 {
    let (u, v) = (x - x0, y - y0);
    let fraction = ((u * dx + v * dy) * inverse_length).clamp(0.0, 1.0);
    let a = u - fraction * dx;
    let b = v - fraction * dy;
    (a * a + b * b) * inverse_width
}

fn ridge_distance_squared(x: f64, y: f64, tiles: &Tiles) -> f64 {
    let mut nearest = 16.0f64;
    if let Some(segments) = tiles.get(&(tile_of(x), tile_of(y))) {
        for segment in segments {
            nearest = nearest.min(segment_distance_squared(x, y, segment) + segment[6]);
        }
    }
    nearest
}

fn with_unit_weight(points: Vec<(f64, f64)>) -> Vec<(f64, f64, f64)> {
    points.into_iter().map(|(x, y)| (x, y, 1.0)).collect()
}

/// (name, width pc, points (x, y, weight)) of the opposing-arm priors.
type PairedPath = (String, f64, Vec<(f64, f64, f64)>);
static PAIRED: OnceLock<Vec<PairedPath>> = OnceLock::new();

fn paired_paths(base: &Tiles) -> Vec<PairedPath> {
    let mut out = Vec::new();
    let mut sources: Vec<(&str, f64, Vec<(f64, f64, f64)>)> = [NORMA, PERSEUS]
        .iter()
        .map(|&arm| (ARMS[arm].name, ARMS[arm].width_pc, with_unit_weight(ARMS[arm].path())))
        .collect();
    sources.extend(continuations().iter().filter(|arm| arm.name == "Norma").map(|arm| (arm.name, arm.width_pc, arm.path())));
    for (name, width, points) in sources {
        let mut span: Vec<(f64, f64, f64)> = Vec::new();
        let label = format!("Opposing {name} continuation");
        for (x, y, strength) in points {
            let (x, y) = (-x, -y);
            let radius = hypot(x, y);
            let separation = sqrt(ridge_distance_squared(x, y, base));
            let weight = 0.9
                * strength
                * smoothstep((radius - 3100.0) / 1200.0)
                * smoothstep((16800.0 - radius) / 2100.0)
                * smoothstep((separation - 0.8) / 1.6);
            if weight > 0.005 {
                span.push((x, y, weight));
            } else {
                if span.len() > 1 {
                    out.push((label.clone(), 1.35 * width, span.clone()));
                }
                span.clear();
            }
        }
        if span.len() > 1 {
            out.push((label, 1.35 * width, span));
        }
    }
    out
}

/// The opposing-arm continuations drawn on the map: (name, width pc, points (x, y, weight)).
pub fn paired_arm_paths() -> &'static [PairedPath] {
    arm_tiles();
    PAIRED.get().expect("built with the arm tiles")
}

struct ArmTiles {
    fitted: Tiles,
    all: Tiles,
}

fn arm_tiles() -> &'static ArmTiles {
    static TILES: OnceLock<ArmTiles> = OnceLock::new();
    TILES.get_or_init(|| {
        let mut fitted = Tiles::new();
        for arm in &ARMS {
            add_ridges(&mut fitted, arm.width_pc, &with_unit_weight(arm.path()));
        }
        let mut inferred = Tiles::new();
        for arm in continuations() {
            add_ridges(&mut inferred, arm.width_pc, &arm.path());
        }
        let mut base = fitted.clone();
        for (tile, segments) in &inferred {
            base.entry(*tile).or_default().extend_from_slice(segments);
        }
        // Use the opposing primary arm as a prior where ridge support is sparse.
        let mut paired = Tiles::new();
        for (_, width, points) in paired_paths(&base) {
            add_ridges(&mut paired, width, &points);
        }
        let _ = PAIRED.set(paired_paths(&base));
        let mut all = Tiles::new();
        for arm in &ARMS {
            add_ridges(&mut all, arm.width_pc, &weighted_ridge(arm));
        }
        for extra in [&inferred, &paired] {
            for (tile, segments) in extra {
                all.entry(*tile).or_default().extend_from_slice(segments);
            }
        }
        // Python keys ARM_TILES by BASE ∪ PAIRED tiles; a tile only in the formation set never differs.
        ArmTiles { fitted, all }
    })
}

/// Squared distance from the observed ridges of young stars and masers in width units, including the
/// taper of free ends: of the measured arms alone, or with the inferred ones that fill the gaps
/// between them, on which the gas lies ([`GasArmRing`]).
pub fn arm_distance_squared(x: f64, y: f64, include_inferred: bool) -> f64 {
    let tiles = arm_tiles();
    ridge_distance_squared(x, y, if include_inferred { &tiles.all } else { &tiles.fitted })
}

/// Azimuth of the crest leaving the arm anchor (today the positive end of the bar).
pub fn stellar_arm_phase(radius: f64) -> f64 {
    STELLAR_ARM_ANCHOR_ANGLE - log(radius / STELLAR_ARM_ANCHOR_PC) / tan(STELLAR_ARM_PITCH)
}

fn solar_spiral_taper(distance: f64) -> f64 {
    smoothstep((distance - SOLAR_SPIRAL_GUARD_PC) / (SOLAR_SPIRAL_TAPER_PC - SOLAR_SPIRAL_GUARD_PC))
}

/// Mean of cos(2 azimuth) with the solar volume down-weighted.
fn masked_spiral_mean_uncached(radius: f64, solar_x: f64) -> f64 {
    if (radius - solar_x).abs() >= SOLAR_SPIRAL_TAPER_PC {
        return 0.0;
    }
    let product = 2.0 * radius * solar_x;
    let d = radius - solar_x;
    let limit = acos(1.0 - (SOLAR_SPIRAL_TAPER_PC * SOLAR_SPIRAL_TAPER_PC - d * d) / product);
    let chord_scale = sqrt(2.0 * product);
    let step = limit / 32.0;
    let (mut weight, mut moment) = (0.0, 0.0);
    for index in 0..32 {
        let azimuth = (index as f64 + 0.5) * step;
        let distance = hypot(d, chord_scale * sin(azimuth / 2.0));
        let missing = 1.0 - solar_spiral_taper(distance);
        weight += missing;
        moment += missing * cos(2.0 * azimuth);
    }
    -moment * step / (PI - weight * step)
}

fn masked_spiral_mean(radius: f64, solar_x: f64) -> f64 {
    if solar_x != SOLAR_RADIUS_PC {
        return masked_spiral_mean_uncached(radius, solar_x);
    }
    static TABLE: OnceLock<Vec<f64>> = OnceLock::new();
    let first = SOLAR_RADIUS_PC - SOLAR_SPIRAL_TAPER_PC;
    let table = TABLE.get_or_init(|| {
        (0..=(2.0 * SOLAR_SPIRAL_TAPER_PC) as usize)
            .map(|i| masked_spiral_mean_uncached(first + i as f64, SOLAR_RADIUS_PC))
            .collect()
    });
    let index = radius - first;
    if index < 0.0 || index >= table.len() as f64 { 0.0 } else { table[index as usize] }
}

/// Broad two-arm redistribution of thin-disc stars with unit ring mean.
pub fn spiral_contrast(radius: f64, azimuth: f64, solar_x: f64) -> f64 {
    if radius <= STELLAR_ARM_ANCHOR_PC || radius >= STELLAR_ARM_OUTER_LIMIT_PC {
        return 1.0;
    }
    let distance = hypot(radius * cos(azimuth) - solar_x, radius * sin(azimuth));
    if distance <= SOLAR_SPIRAL_GUARD_PC {
        return 1.0;
    }
    let (low, high) = STELLAR_ARM_FULL_STRENGTH_PC;
    let mut amplitude = STELLAR_ARM_AMPLITUDE * smoothstep((radius - STELLAR_ARM_ANCHOR_PC) / (low - STELLAR_ARM_ANCHOR_PC));
    amplitude *= smoothstep((STELLAR_ARM_OUTER_LIMIT_PC - radius) / (STELLAR_ARM_OUTER_LIMIT_PC - high));
    let phase = stellar_arm_phase(radius);
    let correction = masked_spiral_mean(round_half_even(radius), solar_x) * cos(2.0 * phase);
    1.0 + amplitude * solar_spiral_taper(distance) * (cos(2.0 * (azimuth - phase)) - correction)
}

/// A transition from 0 at t ≤ 0 to 1 at t ≥ 1 with every derivative continuous, so that adaptive
/// quadrature over it converges quickly (a smoothstep's kinked second derivative does not).
pub(crate) fn smooth_transition(t: f64) -> f64 {
    if t <= 0.0 {
        return 0.0;
    }
    if t >= 1.0 {
        return 1.0;
    }
    let (rise, fall) = (exp(-1.0 / t), exp(-1.0 / (1.0 - t)));
    rise / (rise + fall)
}

/// The table of the **gas arms**: rings every 100 pc, 512 azimuths each.
const GAS_ARM_RING_PC: f64 = 100.0;
const GAS_ARM_RINGS: usize = 206;
const GAS_ARM_AZIMUTHS: usize = 512;

/// The gas arms (ADR 0009): one map of where the spiral arms run, which **molecular clouds**, warm
/// ionised gas, dust lanes and cosmic-ray sources all follow. Young groups follow the clouds.
///
/// Its ridges are the seven arms measured in the Milky Way ([`ARMS`], Lin et al. 2026) and, where
/// nothing is measured, the *inferred* [`continuations`] and [`paired_arm_paths`]. Across a ridge it is a
/// Gaussian of the arm's width (the published dispersion of the young stars about the fitted line, or one
/// chosen for an inferred piece), 1 on
/// the ridge and less where a free end or a weak stretch tapers. Where arms meet they overlap, 1 − ∏(1 − g),
/// rather than the nearest taking over, which would crease the map between them. Warm ionised gas lies on
/// the same ridges with its own published widths ([`warm_ionised_arm_width`]).
///
/// The rings and azimuths below hold the coefficients of a fifth-degree B-spline, so the map has four
/// continuous derivatives (ADR 0004: its averages nest, and quadrature over it settles) and a ring's
/// mean is exactly the spline of the rings' means. The spline blurs arms by some 70 pc.
struct GasArms {
    /// Each with its first five again at the end, so that no six in a row wrap.
    rings: Vec<[f64; GAS_ARM_AZIMUTHS + 5]>,
    means: Vec<f64>,
}

impl GasArms {
    /// The map of `arms`, each with its height at (x, y).
    fn new(arms: &[Tiles], height: fn(f64, f64, &Tiles) -> f64) -> GasArms {
        let rings: Vec<[f64; GAS_ARM_AZIMUTHS + 5]> = (0..GAS_ARM_RINGS)
            .map(|ring| {
                let radius = ring as f64 * GAS_ARM_RING_PC;
                std::array::from_fn(|k| {
                    let azimuth = (k % GAS_ARM_AZIMUTHS) as f64 * TAU / GAS_ARM_AZIMUTHS as f64;
                    let (x, y) = (radius * cos(azimuth), radius * sin(azimuth));
                    let clear: f64 = arms.iter().map(|arm| 1.0 - height(x, y, arm)).product();
                    1.0 - clear
                })
            })
            .collect();
        let means = rings.iter().map(|ring| ring[..GAS_ARM_AZIMUTHS].iter().sum::<f64>() / GAS_ARM_AZIMUTHS as f64).collect();
        GasArms { rings, means }
    }
}

/// Brings a profile smoothly to 0 where the ridge map ends, 4 widths out.
fn ridge_taper(distance_squared: f64) -> f64 {
    let far = distance_squared / 16.0;
    let taper = 1.0 - far * far * far * far;
    taper * taper
}

/// A Gaussian across the ridges.
fn gaussian_ridge(x: f64, y: f64, arm: &Tiles) -> f64 {
    let distance_squared = ridge_distance_squared(x, y, arm);
    exp(-0.5 * distance_squared) * ridge_taper(distance_squared)
}

/// Yao, Manchester & Wang 2017's sech² across the ridges.
fn sech2_ridge(x: f64, y: f64, arm: &Tiles) -> f64 {
    let Some(segments) = arm.get(&(tile_of(x), tile_of(y))) else { return 0.0 };
    let height = |segment: &Segment| {
        // The segment's distance without its penalty, which stands for a weight.
        let distance_squared = segment_distance_squared(x, y, segment);
        if distance_squared >= 16.0 {
            return 0.0;
        }
        let across = 1.0 / libm::cosh(sqrt(distance_squared));
        exp(-0.5 * segment[6]) * across * across * ridge_taper(distance_squared)
    };
    segments.iter().map(height).fold(0.0, f64::max)
}

/// The ridges of [`arm_distance_squared`]'s whole map, each arm with the continuations that join it, as
/// wide as `width` makes an arm of a name and a published width; an arm it gives none is left out.
fn gas_arm_pieces(width: impl Fn(&str, f64) -> Option<f64>) -> Vec<Tiles> {
    let mut arms: Vec<(&str, Tiles)> = Vec::new();
    let mut add = |name: &'static str, own_width: f64, points: &[(f64, f64, f64)]| {
        let Some(width) = width(name, own_width) else { return };
        let place = arms.iter().position(|arm| arm.0 == name).unwrap_or_else(|| {
            arms.push((name, Tiles::new()));
            arms.len() - 1
        });
        add_ridges(&mut arms[place].1, width, points);
    };
    for arm in &ARMS {
        add(arm.name, arm.width_pc, &weighted_ridge(arm));
    }
    for arm in continuations() {
        let joins = match arm.name {
            "Far Sagittarius" => "Sagittarius",
            "Far Scutum–Centaurus" => "Centaurus",
            name => name,
        };
        add(joins, arm.width_pc, &arm.path());
    }
    for (name, width, points) in paired_arm_paths() {
        add(name, *width, points);
    }
    arms.into_iter().map(|arm| arm.1).collect()
}

fn gas_arms() -> &'static GasArms {
    static TABLE: OnceLock<GasArms> = OnceLock::new();
    TABLE.get_or_init(|| GasArms::new(&gas_arm_pieces(|_, width| Some(width)), gaussian_ridge))
}

/// Width (pc, of sech²(s/w)) of an arm's warm ionised gas: Yao, Manchester & Wang 2017 (YMW16), Table 2,
/// w_a, whose arms are Norma–Outer, Perseus, Carina–Sagittarius, Crux–Scutum (Centaurus here) and Local.
fn warm_ionised_arm_width(name: &str) -> f64 {
    if name.contains("Perseus") || name == "Centaurus" { 500.0 } else { 300.0 }
}

/// Where YMW16's four major arms' warm ionised gas lies.
fn major_warm_ionised_arms() -> &'static GasArms {
    static TABLE: OnceLock<GasArms> = OnceLock::new();
    TABLE.get_or_init(|| GasArms::new(&gas_arm_pieces(|name, _| (name != "Local").then(|| warm_ionised_arm_width(name))), sech2_ridge))
}

/// Where the Local Arm's lies.
fn local_warm_ionised_arm() -> &'static GasArms {
    static TABLE: OnceLock<GasArms> = OnceLock::new();
    TABLE.get_or_init(|| GasArms::new(&gas_arm_pieces(|name, _| (name == "Local").then(|| warm_ionised_arm_width(name))), sech2_ridge))
}

/// The six fifth-degree B-spline weights at `t` ∈ [0, 1) between the third and the fourth.
fn quintic_weights(t: f64) -> [f64; 6] {
    let mut weights = [1.0, 0.0, 0.0, 0.0, 0.0, 0.0];
    for degree in 1..6 {
        let scale = 1.0 / degree as f64;
        let mut carried = 0.0;
        for (k, weight) in weights.iter_mut().enumerate().take(degree) {
            let share = *weight * scale;
            *weight = carried + ((k + 1) as f64 - t) * share;
            carried = (t + (degree - k - 1) as f64) * share;
        }
        weights[degree] = carried;
    }
    weights
}

/// The [`GasArms`] around one galactocentric ring, 0 where the map ends (20 kpc).
pub struct GasArmRing {
    map: &'static GasArms,
    first: usize,
    weights: [f64; 6],
    /// Mean of the map around the ring.
    mean: f64,
}

impl GasArmRing {
    pub fn new(radius: f64) -> GasArmRing {
        GasArmRing::of(gas_arms(), radius)
    }

    /// The ring of the major arms' warm ionised gas and of the Local Arm's.
    pub(crate) fn warm_ionised(radius: f64) -> [GasArmRing; 2] {
        [major_warm_ionised_arms(), local_warm_ionised_arm()].map(|map| GasArmRing::of(map, radius))
    }

    fn of(map: &'static GasArms, radius: f64) -> GasArmRing {
        let place = radius / GAS_ARM_RING_PC;
        // The innermost rings hold no arm.
        if !(2.0..(GAS_ARM_RINGS - 3) as f64).contains(&place) {
            return GasArmRing { map, first: 0, weights: [0.0; 6], mean: 0.0 };
        }
        let first = place as usize - 2;
        let weights = quintic_weights(place - floor(place));
        let mean = weights.iter().zip(&map.means[first..]).map(|(w, m)| w * m).sum();
        GasArmRing { map, first, weights, mean }
    }

    /// The map at `azimuth`: 1 on a ridge, 0 far from every arm.
    pub fn ridge(&self, azimuth: f64) -> f64 {
        if self.mean == 0.0 {
            return 0.0;
        }
        let place = azimuth * (GAS_ARM_AZIMUTHS as f64 / TAU);
        let whole = floor(place);
        let first = (whole as i64 - 2).rem_euclid(GAS_ARM_AZIMUTHS as i64) as usize;
        let across = quintic_weights(place - whole);
        let mut sum = 0.0;
        for (along, ring) in self.weights.iter().zip(&self.map.rings[self.first..]) {
            sum += along * across.iter().zip(&ring[first..first + 6]).map(|(w, c)| w * c).sum::<f64>();
        }
        sum
    }

    /// Gas (or what follows it) that is `1 + excess` times as dense on a ridge as far from every arm,
    /// relative to its mean around the ring, which is exactly 1.
    pub fn contrast(&self, azimuth: f64, excess: f64) -> f64 {
        1.0 + excess * (self.ridge(azimuth) - self.mean) / (1.0 + excess * self.mean)
    }

    /// Gas that lies on the arms alone, relative to its mean around the ring; 0 where no arm runs.
    pub(crate) fn alone(&self, azimuth: f64) -> f64 {
        if self.mean > 0.0 { self.ridge(azimuth) / self.mean } else { 0.0 }
    }
}

/// The **dust lanes** around one ring: a modulation whose crests lie `inward_pc` inside the gas arms'
/// ridges at the same azimuth, `1 + excess` times as high as far from the arms, with mean 1 around the
/// ring and the radial window of [`gas_arm_window`]; none where the arms do not run.
pub(crate) struct ArmLaneRing(Option<(f64, f64, GasArmRing)>);

impl ArmLaneRing {
    pub(crate) fn new(radius: f64, excess: f64, inward_pc: f64) -> ArmLaneRing {
        let window = gas_arm_window(radius);
        ArmLaneRing((window > 0.0).then(|| (window, excess, GasArmRing::new(radius + inward_pc))))
    }

    /// The contrast at `azimuth`, with `fade` of it ([`solar_fade`]) left near the Sun.
    pub(crate) fn contrast(&self, azimuth: f64, fade: f64) -> f64 {
        self.0.as_ref().map_or(1.0, |(window, excess, arms)| 1.0 + window * fade * (arms.contrast(azimuth, *excess) - 1.0))
    }
}

/// 0 at the Sun (at `solar_x` on the +x axis), 1 from `fade_pc` out.
pub(crate) fn solar_fade(radius: f64, azimuth: f64, solar_x: f64, fade_pc: f64) -> f64 {
    smooth_transition(hypot(radius * cos(azimuth) - solar_x, radius * sin(azimuth)) / fade_pc)
}

/// The smooth radial window of the arms' warm ionised gas and **dust lanes**: 0 inside the bar's end
/// (5 kpc) and beyond 18.5 kpc, 1 from 8 to 12 kpc.
pub fn gas_arm_window(radius: f64) -> f64 {
    if radius <= STELLAR_ARM_ANCHOR_PC || radius >= STELLAR_ARM_OUTER_LIMIT_PC {
        return 0.0;
    }
    let (low, high) = STELLAR_ARM_FULL_STRENGTH_PC;
    smooth_transition((radius - STELLAR_ARM_ANCHOR_PC) / (low - STELLAR_ARM_ANCHOR_PC))
        * smooth_transition((STELLAR_ARM_OUTER_LIMIT_PC - radius) / (STELLAR_ARM_OUTER_LIMIT_PC - high))
}

/// (spiral contrast, warp height in pc) for one vertical column of sampling cells.
pub fn disc_structure(cell_x: i64, cell_y: i64, cell_pc: f64, solar_x: f64) -> (f64, f64) {
    let (x, y) = ((cell_x as f64 + 0.5) * cell_pc, (cell_y as f64 + 0.5) * cell_pc);
    let radius = hypot(x, y);
    let azimuth = atan2(y, x);
    let warp = warp_amplitude(radius) * sin(azimuth - WARP_NODE);
    (spiral_contrast(radius, azimuth, solar_x), warp)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_gas_arms_lie_on_the_ridges_and_average_to_one_around_every_ring() {
        for radius in [3000.0, 5040.0, 8178.0, 9999.0, 13_370.0, 17_000.0] {
            let ring = GasArmRing::new(radius);
            let samples: Vec<f64> = (0..4096).map(|k| k as f64 * TAU / 4096.0).collect();
            for excess in [0.5, 1.3, 19.0] {
                let mean = samples.iter().map(|&a| ring.contrast(a, excess)).sum::<f64>() / 4096.0;
                assert!((mean - 1.0).abs() < 1e-12, "{radius} pc: {mean}");
                assert!(samples.iter().all(|&a| (0.0..=1.0 + excess).contains(&ring.contrast(a, excess))));
            }
            for &a in &samples {
                // At least the nearest arm's height, but for the spline's blur.
                let nearest = exp(-0.5 * arm_distance_squared(radius * cos(a), radius * sin(a), true));
                assert!(ring.ridge(a) > nearest - 0.2, "{radius} pc, {a}: {} for {nearest}", ring.ridge(a));
            }
        }
        // Every measured arm is a ridge of the map.
        for arm in &ARMS {
            for (x, y) in arm.path() {
                let ridge = GasArmRing::new(hypot(x, y)).ridge(atan2(y, x));
                assert!(ridge > 0.6, "{} at ({x}, {y}): {ridge}", arm.name);
            }
        }
    }

    #[test]
    fn the_gas_arms_are_smooth_across_the_table_s_knots() {
        // One-sided slopes and curvatures agree at a ring and at an azimuth of the table.
        let step = 1.0;
        let along = |r: f64| GasArmRing::new(r).ridge(0.7);
        let around = |s: f64| GasArmRing::new(9000.0).ridge(100.0 * TAU / GAS_ARM_AZIMUTHS as f64 + s / 9000.0);
        let curvature = |f: &dyn Fn(f64) -> f64, at: f64| (f(at + step) - 2.0 * f(at) + f(at - step)) / (step * step);
        for (f, knot) in [(&along as &dyn Fn(f64) -> f64, 9000.0), (&around, 0.0)] {
            let (below, above) = (curvature(f, knot - 2.0), curvature(f, knot + 2.0));
            assert!((below - above).abs() < 1e-6, "{below} {above}");
        }
        assert!((quintic_weights(0.3).iter().sum::<f64>() - 1.0).abs() < 1e-15);
        assert!((quintic_weights(0.0)[2] - 66.0 / 120.0).abs() < 1e-15, "{:?}", quintic_weights(0.0));
    }
}
