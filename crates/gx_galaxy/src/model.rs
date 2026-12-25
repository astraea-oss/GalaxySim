//! The stellar density model, the initial mass function, ages and metallicities
//! (Python `model.py`, Model 27; sources in the README).

use crate::morphology::{BAR_ANGLE, SOLAR_RADIUS_PC, disc_structure};
use libm::{cos, exp, expm1, floor, hypot, log, pow, sin};
use std::sync::OnceLock;

pub const SUN: [f64; 3] = [SOLAR_RADIUS_PC, 0.0, 20.0];
pub const CELL_PC: f64 = 16.0;
pub const HYDROGEN_LIMIT: f64 = 0.075;
pub const MODEL_VERSION: u32 = 32;
pub const YOUNG_GROUP_AGE_GYR: f64 = 0.030;

// ---------------------------------------------------------------------------------------------
// Initial mass function

pub const IMF_EDGES: [f64; 8] = [0.01, 0.05, 0.22, 0.55, 0.75, 1.05, 2.0, 120.0];
const IMF_SLOPES: [f64; 7] = [0.60, 0.25, 1.30, 2.30, 1.20, 3.80, 2.30];

fn power_integral(lower: f64, upper: f64, slope: f64) -> f64 {
    let exponent = 1.0 - slope;
    if exponent == 0.0 { log(upper / lower) } else { (pow(upper, exponent) - pow(lower, exponent)) / exponent }
}

/// (lower, upper, slope, scale) per segment, computed once.
fn imf_segments() -> [(f64, f64, f64, f64); 7] {
    static SEGMENTS: OnceLock<[(f64, f64, f64, f64); 7]> = OnceLock::new();
    *SEGMENTS.get_or_init(compute_imf_segments)
}

/// Each segment's area, computed once (the IMF is sampled for every young-group member).
fn imf_spans() -> [f64; 7] {
    static SPANS: OnceLock<[f64; 7]> = OnceLock::new();
    *SPANS.get_or_init(|| imf_segments().map(|(lower, upper, slope, scale)| scale * power_integral(lower, upper, slope)))
}

/// lower^(1 − slope) per segment, computed once.
fn imf_bases() -> [f64; 7] {
    static BASES: OnceLock<[f64; 7]> = OnceLock::new();
    *BASES.get_or_init(|| imf_segments().map(|(lower, _, slope, _)| pow(lower, 1.0 - slope)))
}

fn compute_imf_segments() -> [(f64, f64, f64, f64); 7] {
    let mut out = [(0.0, 0.0, 0.0, 0.0); 7];
    let mut scale = 1.0;
    for (index, &slope) in IMF_SLOPES.iter().enumerate() {
        let (lower, upper) = (IMF_EDGES[index], IMF_EDGES[index + 1]);
        if index > 0 {
            scale *= pow(lower, slope - IMF_SLOPES[index - 1]);
        }
        out[index] = (lower, upper, slope, scale);
    }
    out
}

fn imf_area() -> f64 {
    static AREA: OnceLock<f64> = OnceLock::new();
    *AREA.get_or_init(|| imf_segments().iter().map(|&(lo, hi, slope, scale)| scale * power_integral(lo, hi, slope)).sum())
}

pub fn imf_cdf(mass: f64) -> f64 {
    let mut area = 0.0;
    for (lower, upper, slope, scale) in imf_segments() {
        if mass <= lower {
            break;
        }
        area += scale * power_integral(lower, mass.min(upper), slope);
    }
    (area / imf_area()).min(1.0)
}

/// Birth mass at a cumulative probability.
pub fn initial_mass(probability: f64) -> f64 {
    assert!((0.0..=1.0).contains(&probability), "IMF probability must be in [0, 1]");
    if probability == 1.0 {
        return IMF_EDGES[7];
    }
    let mut area = probability * imf_area();
    for (((lower, upper, slope, scale), span), base) in imf_segments().into_iter().zip(imf_spans()).zip(imf_bases()) {
        if area < span {
            let exponent = 1.0 - slope;
            let mass = pow(base + exponent * area / scale, 1.0 / exponent);
            return mass.max(lower).min(upper);
        }
        area -= span;
    }
    IMF_EDGES[7]
}

// ---------------------------------------------------------------------------------------------
// Populations, ages and chemistry

const SOLAR_LOW_MASS_DENSITY: f64 = 0.0670;

fn solar_density() -> f64 {
    SOLAR_LOW_MASS_DENSITY / (imf_cdf(0.60) - imf_cdf(HYDROGEN_LIMIT))
}

const THIN_DISC_BURSTS: [(f64, f64, f64); 2] = [(2.57, 1.25, 2.0), (0.53, 0.35, 2.75)];
const MAX_BIRTHRATE: f64 = 1.0 + 2.0 + 2.75;
const SOLAR_CALIBRATION_RADIUS_PC: f64 = 200.0;

#[derive(Clone, Copy, Debug)]
pub struct Population {
    pub name: &'static str,
    pub low_age: f64,
    pub high_age: f64,
    pub mean_feh: f64,
    pub sigma_feh: f64,
}

pub const POPULATIONS: [Population; 4] = [
    Population { name: "Thin disc", low_age: 0.001, high_age: 10.0, mean_feh: -0.05, sigma_feh: 0.20 },
    Population { name: "Thick disc", low_age: 8.0, high_age: 12.0, mean_feh: -0.60, sigma_feh: 0.25 },
    Population { name: "Stellar halo", low_age: 10.0, high_age: 13.5, mean_feh: -1.60, sigma_feh: 0.40 },
    Population { name: "Bulge", low_age: 8.0, high_age: 13.0, mean_feh: -0.05, sigma_feh: 0.35 },
];

// Jurić et al. (2008): (radial scale, vertical scale, weight) for the thin and thick discs.
pub const DISCS: [(f64, f64, f64); 2] = [(2600.0, 300.0, 1.0), (3600.0, 900.0, 0.12)];
pub const HALO_CORE_PC: f64 = 1000.0;
const BULGE_DENSITY: f64 = 6.65;
pub const BULGE_SCALES_PC: (f64, f64, f64) = (775.0, 614.0, 450.0);
const BULGE_PLANE_EXPONENT: f64 = 1.73;
const BAR_TAPER_END_PC: f64 = 6300.0;
const BAR_INNER_SCALE_PC: f64 = 1516.0;
const BAR_RADIAL_SCALE_PC: f64 = 1191.0;
const BAR_WIDTH_PC: f64 = 626.0;
pub const BAR_HEIGHT_PC: f64 = 180.0;
const LONG_BAR_DENSITY: f64 = 50.45;
const INNER_DISK_BREAK_PC: f64 = 5250.0;
const INNER_DISK_EQUIVALENT_RADIUS_PC: f64 = 3391.0;
const INNER_DISK_TRANSITION_PC: (f64, f64) = (4800.0, 7200.0);
const INNER_DISK_TRANSITION_MAX_PC: f64 = 900.0;
const OUTER_DISK_EXTRA_SLOPE: f64 = 0.12;
const OUTER_DISK_TRANSITION_PC: f64 = 250.0;
const DISK_CALIBRATION_RADIUS_PC: f64 = SOLAR_CALIBRATION_RADIUS_PC + std::f64::consts::SQRT_2 * CELL_PC;
const THIN_DISC_FLARE_PER_KPC: f64 = 0.178;
const THICK_TO_THIN_MEAN_MASS: f64 = 0.303 / 0.327;
const OUTER_BREAK_PC: f64 = 11000.0;

pub fn bar_cos_sin() -> (f64, f64) {
    static AXES: OnceLock<(f64, f64)> = OnceLock::new();
    *AXES.get_or_init(|| (cos(BAR_ANGLE), sin(BAR_ANGLE)))
}

fn smooth_radial_distance(distance: f64, width: f64) -> f64 {
    distance + width * expm1(-distance / width)
}

/// The default outer-disc profile (Model 27: extra slope 0.12, no far break, no rejoin).
fn outer_disc_radius(radius: f64) -> f64 {
    let distance = radius - SUN[0] - SOLAR_CALIBRATION_RADIUS_PC;
    radius + OUTER_DISK_EXTRA_SLOPE * smooth_radial_distance(distance, OUTER_DISK_TRANSITION_PC)
}

/// Join the inner and outer profiles smoothly to the solar calibration.
pub fn disk_equivalent_radius(radius: f64) -> f64 {
    let _ = OUTER_BREAK_PC;
    if radius - (SUN[0] + SOLAR_CALIBRATION_RADIUS_PC) > 0.0 {
        return outer_disc_radius(radius);
    }
    let anchor = SUN[0] - SOLAR_CALIBRATION_RADIUS_PC;
    if radius >= anchor {
        return radius;
    }
    let (transition_start, transition_end) = INNER_DISK_TRANSITION_PC;
    if radius <= transition_start {
        return INNER_DISK_EQUIVALENT_RADIUS_PC;
    }
    let span = anchor - INNER_DISK_BREAK_PC;
    let fraction = (radius - INNER_DISK_BREAK_PC).max(0.0) / span;
    let mut effective = INNER_DISK_EQUIVALENT_RADIUS_PC
        + fraction * fraction * ((anchor - INNER_DISK_EQUIVALENT_RADIUS_PC) * (3.0 - 2.0 * fraction) + span * (fraction - 1.0));
    if radius < transition_end {
        let t = (radius - transition_start) / (transition_end - transition_start);
        effective += INNER_DISK_TRANSITION_MAX_PC * t * t * pow(1.0 - t, 3.0) / (0.4 * 0.4 * pow(0.6, 3.0));
    }
    effective
}

fn disk_profile(radius: f64, height: f64, radial_scale: f64, vertical_scale: f64) -> f64 {
    exp((SUN[0] - radius) / radial_scale - height / vertical_scale)
}

/// Signed radial change in kpc beyond the calibrated solar neighbourhood.
pub fn radius_from_calibration(radius_pc: f64, inner_pc: f64, outer_pc: f64, guard_pc: f64) -> f64 {
    let offset = radius_pc.max(inner_pc).min(outer_pc) - SUN[0];
    libm::copysign((offset.abs() - guard_pc).max(0.0), offset) / 1000.0
}

/// Vertical stretch of the thin and thick discs beyond the solar control.
pub fn disk_flare_factors(radius: f64) -> (f64, f64) {
    let offset = radius_from_calibration(radius, 5000.0, 13000.0, DISK_CALIBRATION_RADIUS_PC);
    let thin_slope = if offset < 0.0 { 0.085 } else { THIN_DISC_FLARE_PER_KPC };
    (1.0 + thin_slope * offset, 1.0 + 0.060 * offset)
}

fn thick_disc_log_odds_shift(radius: f64) -> f64 {
    let offset = radius_from_calibration(radius, 5000.0, 14000.0, DISK_CALIBRATION_RADIUS_PC);
    -(if offset < 0.0 { 0.46 } else { 0.55 }) * offset
}

fn disk_weight_factors(radial: f64, disk_radius: f64, radial_upper: Option<f64>) -> (f64, f64) {
    let shift = thick_disc_log_odds_shift(radial);
    let upper_shift = radial_upper.map_or(shift, thick_disc_log_odds_shift);
    if shift == 0.0 && upper_shift == 0.0 {
        return (1.0, 1.0);
    }
    let [(rd1, zd1, w1), (rd2, zd2, w2)] = DISCS;
    let thin = w1 * zd1 * exp((SUN[0] - disk_radius) / rd1);
    let thick = w2 * zd2 * exp((SUN[0] - disk_radius) / rd2) * THICK_TO_THIN_MEAN_MASS;
    if thin == 0.0 || thick == 0.0 {
        return (1.0, 1.0);
    }
    let odds = thick / thin;
    let outer = radial_upper.map_or(disk_radius, disk_equivalent_radius);
    let min_odds = odds * exp(upper_shift);
    // At a point (no upper radius) the two are the same.
    let max_odds = if radial_upper.is_none() { min_odds } else { odds * exp(shift + (outer - disk_radius) * (1.0 / rd1 - 1.0 / rd2)) };
    ((1.0 + odds) / (1.0 + min_odds), (1.0 + 1.0 / odds) / (1.0 + 1.0 / max_odds))
}

pub fn halo_profile(radius: f64, height: f64) -> f64 {
    static SOLAR: OnceLock<f64> = OnceLock::new();
    let solar = *SOLAR.get_or_init(|| hypot(SUN[0], HALO_CORE_PC));
    let r = (radius * radius + (height / 0.64) * (height / 0.64) + HALO_CORE_PC * HALO_CORE_PC).sqrt();
    pow(solar / r, 2.8)
}

/// The part of [`bulge_profile`]'s exponent that depends on the place in the plane.
fn bulge_plane(major: f64, minor: f64) -> f64 {
    let (length, width, _) = BULGE_SCALES_PC;
    pow(major.abs() / length, BULGE_PLANE_EXPONENT) + pow(minor.abs() / width, BULGE_PLANE_EXPONENT)
}

fn bulge_at(plane: f64, height: f64) -> f64 {
    let (_, _, depth) = BULGE_SCALES_PC;
    BULGE_DENSITY * exp(-0.5 * (plane + (height / depth) * (height / depth)))
}

pub fn bulge_profile(major: f64, minor: f64, height: f64) -> f64 {
    bulge_at(bulge_plane(major, minor), height)
}

/// Flattened bar tapered at the ends and suppressed inside the bulge.
pub fn long_bar_profile(major: f64, minor: f64, height: f64, outer_major: Option<f64>) -> f64 {
    LongBar::new(major, minor, outer_major).at(height)
}

/// The factors of [`long_bar_profile`] at one place in the plane: its amplitude there and the part of
/// its exponent that does not depend on height. None beyond the bar's end.
#[derive(Clone, Copy, Debug)]
struct LongBar(Option<(f64, f64)>);

impl LongBar {
    fn new(major: f64, minor: f64, outer_major: Option<f64>) -> LongBar {
        let distance = major.abs();
        let along = distance / BAR_TAPER_END_PC;
        if along >= 1.0 {
            return LongBar(None);
        }
        let inner = outer_major.unwrap_or(distance);
        let inner_taper = -expm1(-0.5 * (inner / BAR_INNER_SCALE_PC) * (inner / BAR_INNER_SCALE_PC));
        let taper = 1.0 - pow(along, 8.0);
        let outer_taper = taper * taper;
        LongBar(Some((
            LONG_BAR_DENSITY * inner_taper * outer_taper,
            -distance / BAR_RADIAL_SCALE_PC - 0.5 * (minor / BAR_WIDTH_PC) * (minor / BAR_WIDTH_PC),
        )))
    }

    fn at(&self, height: f64) -> f64 {
        self.0.map_or(0.0, |(amplitude, exponent)| amplitude * exp(exponent - height / BAR_HEIGHT_PC))
    }
}

fn thin_density() -> f64 {
    static DENSITY: OnceLock<f64> = OnceLock::new();
    *DENSITY.get_or_init(thin_density_uncached)
}

fn thin_density_uncached() -> f64 {
    let profile: f64 = DISCS.iter().map(|&(rd, zd, weight)| weight * disk_profile(SUN[0], SUN[2], rd, zd)).sum();
    solar_density() / (profile + 0.005 * halo_profile(SUN[0], SUN[2]))
}

/// Densities (objects per pc³) of the thin disc, thick disc, halo and bulge.
pub type Densities = [f64; 4];

#[derive(Clone, Copy, Debug, Default)]
pub struct Bounds {
    pub outer_major: Option<f64>,
    pub radial_upper: Option<f64>,
    pub thin_height: Option<f64>,
}

pub fn densities_from_bounds(radial: f64, height: f64, major: f64, minor: f64, bounds: Bounds, arms: f64) -> Densities {
    let thin_height = bounds.thin_height.unwrap_or(height);
    PlaneFactors::new(radial, major, minor, bounds, arms).at(height, thin_height)
}

/// Every factor of the densities that depends on the place in the plane alone.
#[derive(Clone, Copy, Debug)]
struct PlaneFactors {
    radial: f64,
    disk_radius: f64,
    lows: [f64; 2],
    highs: [f64; 2],
    adjustments: [f64; 2],
    bulge: f64,
    bar: LongBar,
    arms: f64,
}

impl PlaneFactors {
    fn new(radial: f64, major: f64, minor: f64, bounds: Bounds, arms: f64) -> PlaneFactors {
        let disk_radius = disk_equivalent_radius(radial);
        let lower_flare = disk_flare_factors(radial);
        let upper_flare = bounds.radial_upper.map_or(lower_flare, disk_flare_factors);
        let mix = disk_weight_factors(radial, disk_radius, bounds.radial_upper);
        PlaneFactors {
            radial,
            disk_radius,
            lows: [lower_flare.0, lower_flare.1],
            highs: [upper_flare.0, upper_flare.1],
            adjustments: [mix.0, mix.1],
            bulge: bulge_plane(major, minor),
            bar: LongBar::new(major, minor, bounds.outer_major),
            arms,
        }
    }

    fn at(&self, height: f64, thin_height: f64) -> Densities {
        let thin_density = thin_density();
        let heights = [thin_height, height];
        let mut discs = [0.0; 2];
        for i in 0..2 {
            let (rd, zd, weight) = DISCS[i];
            let z = heights[i];
            let flare = (z / zd).max(self.lows[i]).min(self.highs[i]);
            discs[i] = thin_density * weight * disk_profile(self.disk_radius, z / flare, rd, zd) / flare * self.adjustments[i];
        }
        let mut bulge = bulge_at(self.bulge, height);
        bulge += self.bar.at(height);
        [discs[0] * self.arms, discs[1], thin_density * 0.005 * halo_profile(self.radial, height), bulge]
    }
}

/// The densities along one vertical line: [`densities`] at every height over a place in the plane,
/// with what does not depend on height worked out once.
#[derive(Clone, Copy, Debug)]
pub struct VerticalLine {
    plane: PlaneFactors,
    warp: f64,
}

impl VerticalLine {
    /// The line through (x, y), with the spiral structure and warp of its sampling cells
    /// ([`cell_structure`]).
    pub fn new(x: f64, y: f64, (arms, warp): (f64, f64)) -> VerticalLine {
        let (bc, bs) = bar_cos_sin();
        let major = bc * x + bs * y;
        let minor = -bs * x + bc * y;
        VerticalLine { plane: PlaneFactors::new(hypot(x, y), major, minor, Bounds::default(), arms), warp }
    }

    pub fn densities(&self, z: f64) -> Densities {
        self.plane.at(z.abs(), (z - self.warp).abs())
    }
}

/// (spiral contrast, warp height in pc) of the vertical column of [`CELL_PC`] sampling cells holding
/// (x, y).
pub fn cell_structure(x: f64, y: f64) -> (f64, f64) {
    disc_structure(floor(x / CELL_PC) as i64, floor(y / CELL_PC) as i64, CELL_PC, SUN[0])
}

/// Densities at a point (Galactocentric pc), with spiral structure and the warp.
pub fn densities(position: [f64; 3], structured: bool) -> Densities {
    let [x, y, z] = position;
    VerticalLine::new(x, y, if structured { cell_structure(x, y) } else { (1.0, 0.0) }).densities(z)
}

pub fn min_abs(low: f64, high: f64) -> f64 {
    low.max(-high).max(0.0)
}

/// Upper bounds of each density over a cell (the extrema of each factor).
pub fn cell_density_bounds(lower: [f64; 3], upper: [f64; 3], structured: bool) -> Densities {
    let [x, y, z] = lower;
    let [xx, yy, zz] = upper;
    let (bc, bs) = bar_cos_sin();
    let radius = hypot(min_abs(x, xx), min_abs(y, yy));
    let outer_radius = hypot(x.abs().max(xx.abs()), y.abs().max(yy.abs()));
    let major_lo = bc * x + bs * y;
    let major_hi = bc * xx + bs * yy;
    let major = min_abs(major_lo, major_hi);
    let minor = min_abs(-bs * xx + bc * y, -bs * x + bc * yy);
    let (mut arms, mut warp_low, mut warp_high) = (1.0, 0.0, 0.0);
    if structured {
        let (x0, y0) = (floor(x / CELL_PC) as i64, floor(y / CELL_PC) as i64);
        let (x1, y1) = (libm::ceil(xx / CELL_PC) as i64 - 1, libm::ceil(yy / CELL_PC) as i64 - 1);
        let (boost, warp) = disc_structure(x0, y0, CELL_PC, SUN[0]);
        arms = boost;
        warp_low = warp;
        warp_high = warp;
        if x1 != x0 || y1 != y0 {
            for cx in x0..=x1 {
                for cy in y0..=y1 {
                    let (boost, warp) = disc_structure(cx, cy, CELL_PC, SUN[0]);
                    arms = arms.max(boost);
                    warp_low = warp_low.min(warp);
                    warp_high = warp_high.max(warp);
                }
            }
        }
    }
    densities_from_bounds(
        radius,
        min_abs(z, zz),
        major,
        minor,
        Bounds {
            outer_major: Some(major_lo.abs().max(major_hi.abs())),
            radial_upper: Some(outer_radius),
            thin_height: Some(min_abs(z - warp_high, zz - warp_low)),
        },
        arms,
    )
}

/// Thin-disc cohort scale height (Model 27: 122 pc at birth, +37 pc per Gyr to 7 Gyr).
pub fn thin_disc_scale_height(age_gyr: f64) -> f64 {
    122.0 + 37.0 * age_gyr.min(7.0)
}

pub fn thin_disc_birthrate(age_gyr: f64) -> f64 {
    1.0 + THIN_DISC_BURSTS
        .iter()
        .map(|&(center, width, amplitude)| amplitude * exp(-0.5 * ((age_gyr - center) / width) * ((age_gyr - center) / width)))
        .sum::<f64>()
}

/// Radial Fe/H gradient, flattening inside 6 kpc.
pub fn thin_disc_iron_offset(radius_pc: f64) -> f64 {
    let disc_offset = radius_from_calibration(radius_pc, 6000.0, 15000.0, SOLAR_CALIBRATION_RADIUS_PC);
    let inner_offset = (6000.0 - radius_pc.max(3000.0)).max(0.0) / 1000.0;
    -0.070 * disc_offset + 0.035 * inner_offset
}

/// More weight to old stars inward and younger stars farther out.
pub fn thin_disc_age_tilt(radius_pc: f64) -> f64 {
    let offset = radius_from_calibration(radius_pc, 5000.0, 12000.0, SOLAR_CALIBRATION_RADIUS_PC);
    -0.012 * offset - 0.023 * offset.max(0.0)
}

/// Unnormalised density of thin-disc ages (Gyr) at a height (pc) and age tilt, the distribution
/// [`sample_age`] draws from: the star-formation history times each cohort's exponential profile
/// at that height (1/h e^(−z/h)), tilted towards older or younger stars with radius.
pub fn thin_disc_age_weight(age_gyr: f64, height: f64, age_tilt: f64) -> f64 {
    let scale = thin_disc_scale_height(age_gyr);
    exp(-height / scale + age_tilt * age_gyr) / scale * thin_disc_birthrate(age_gyr)
}

/// Age of a star of a population at a height (thin disc: conditioned on height and the
/// star-formation history, by rejection). `uniform(stage, attempt)` supplies keyed draws.
pub fn sample_age(population: usize, height: f64, age_tilt: f64, mut uniform: impl FnMut(&[u8], u64) -> f64) -> f64 {
    let profile = POPULATIONS[population];
    let age_span = profile.high_age - profile.low_age;
    if population != 0 {
        return profile.low_age + age_span * uniform(b"age", 0);
    }
    let min_height = thin_disc_scale_height(profile.low_age);
    let max_height = thin_disc_scale_height(profile.high_age);
    let peak = height.max(min_height).min(max_height);
    let peak_log_weight = -height / peak - log(peak);
    let tilt_peak = if age_tilt > 0.0 { profile.high_age } else { profile.low_age };
    let mut attempt = 0;
    loop {
        let age = profile.low_age + age_span * uniform(b"age", attempt);
        let scale = thin_disc_scale_height(age);
        let log_weight = -height / scale - log(scale) + age_tilt * (age - tilt_peak);
        let acceptance = exp(log_weight - peak_log_weight) * thin_disc_birthrate(age) / MAX_BIRTHRATE;
        if uniform(b"age-accept", attempt) < acceptance {
            return age;
        }
        attempt += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn imf_inverts() {
        for p in [0.0, 0.1, 0.5, 0.9, 0.999, 0.999999] {
            let m = initial_mass(p);
            assert!((imf_cdf(m) - p).abs() < 1e-12, "{p} {m}");
        }
    }
}
