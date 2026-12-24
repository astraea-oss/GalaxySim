//! Phase 4b: outer planetary systems, wide giants, circumbinary planets and belts (Python
//! `outer.py`). Separate streams from Phase 4a, so every 4a planet keeps its orbit; new planets are
//! placed around the frozen 4a planets in the birth frame, then evolved hosts engulf and widen them.

use crate::belts::{BeltKind, DEFAULT_SCENARIO, Scenario, belt_key, build_belt, chaotic_zone, draw_main_belt, sample_initial_mass, sculpt, snow_line_au};
use crate::histories::{Instability, instabilities};
use crate::planets::{
    DAYS_PER_YEAR, EARTH_PER_SUN, GIANT_A_RANGE, GIANT_CLEARANCE_HILL, Planet, Population, WIDE_RADIAL_EDGES, evolved_kind, giant_mass_split_u, giant_radius,
    holman_wiegert_s_type, host_suppressed, m_to_fgk, mass_loss_history, microlensing_range_au, mutual_hill_spacing, no_planet_kind, planets_for_host,
    sample_giant_mass, sample_giant_mass_in_bin, small_period_limit, stability_limits, star_subsystems, wide_residual,
};
use crate::planets::{draw_giants, draw_small, giant_host_weight, giant_shape_integral, present_giant_rate, sample_giant_a_in_range};
use gx_core::Rng;
use gx_core::rng::key;
use gx_galaxy::Birth;
use gx_galaxy::stellar::{Star, StellarGrid};
use libm::{acos, cbrt, cos, log, pow, sin, sqrt};
use std::collections::{HashMap, HashSet};
use std::f64::consts::PI;
use std::sync::OnceLock;

pub const OUTER_MODEL_VERSION: u32 = 5;

// Suzuki et al. (2016), Table 4, combined fit: planets per star per dex².
const SUZUKI_A: f64 = 0.61;
const SUZUKI_Q_BREAK: f64 = 1.7e-4;
const SUZUKI_N: f64 = -0.93;
const SUZUKI_P: f64 = 0.6;
const SUZUKI_M: f64 = 0.49;
const COLD_Q_MIN: f64 = 3e-6;
pub const COLD_MAX_EARTH: f64 = 30.0;
const MICROLENSING_GIANT_Q_MAX: f64 = 0.02;
pub const COLD_OUTER_SNOW: f64 = 10.0;
/// Outer radial continuation of cold planets beyond `COLD_OUTER_SNOW`: flat in d ln a out to
/// `COLD_EXTENDED_SNOW * a_snow` (specs/phase-4b-outer-systems.md; Poleski et al. 2021).
const COLD_EXTENDED_SNOW: f64 = 30.0;
/// Wide-orbit ice-giant enhancement (Poleski et al. 2021: 1.4 (+0.9/-0.6) planets per star in
/// 2 < s < 6, 1e-4 < q < 0.033). Forward-calibrated against the projected surviving population
/// (making `outer_poleski` a calibrated constraint). Weighted by `1 - m_to_fgk(M★)` (identical to
/// `microlensing_giant_candidates`) so FGK radial-velocity constraints at 2–32 au stay exact and
/// uncontaminated. Drawn continuously across 30 M⊕ in `q in [1e-4, min(1e-3, 300 M⊕ / M★)]`
/// (well below 2 M_J direct-imaging bands) over `a in [2.1 R_E, 8.6 R_E]` (flat in d log10 a).
const WIDE_ICE_Q_RANGE: (f64, f64) = (1e-4, 1e-3);
const WIDE_ICE_MAX_EARTH: f64 = 300.0;
const WIDE_ICE_RE_RANGE: (f64, f64) = (2.1, 8.6);
const WIDE_ICE_RATE_PER_DEX: f64 = 11.5;
/// Cold wide-orbit ice-giant eccentricity scale (Uranus e = 0.047, Neptune e = 0.009).
const WIDE_ICE_ECCENTRICITY_SIGMA: f64 = 0.025;
/// Outer edge of the circumbinary disc migration reservoir in units of the pair's formation snow
/// line (`3.5 a_snow`; Pierens & Nelson 2013; Kley & Haghighipour 2014; Thun & Kley 2018):
/// Saturn-class and ice-giant planets (`<= 110 M⊕`) formed inside this zone migrate inward and
/// stall at the binary cavity edge; heavier Jovians (`> 110 M⊕`) inside `1.1 a_crit` are
/// destabilised by resonant binary pumping (Pierens & Nelson 2008; Sutherland & Fabrycky 2016).
const CIRCUMBINARY_MIGRATION_SNOW: f64 = 3.5;
const CIRCUMBINARY_SATURN_MAX_EARTH: f64 = 110.0;
const COLD_ECCENTRICITY_SIGMA: f64 = 0.05;
const EINSTEIN_REF_AU: f64 = 3.5;
const LENS_DISTANCE_KPC: (f64, f64) = (4.0, 7.0);
const SOURCE_DISTANCE_KPC: f64 = 8.0;
const SCHWARZSCHILD_4GM_AU: f64 = 3.948e-8;
const KPC_AU: f64 = 2.06265e8;
const WIDE_GIANT_RANGE: (f64, f64) = (GIANT_A_RANGE.1, 300.0);
const CIRCUMBINARY_MAX_AU: f64 = 1.0;
const CAVITY_EDGE: (f64, f64) = (1.1, 1.5);
const MIN_PERIOD_RATIO: f64 = 1.2;
const MIN_HILL_SPACING: f64 = 10.0;
const MAX_PLACEMENT_ATTEMPTS: usize = 24;
const SMALL_ECCENTRICITY_SIGMA: f64 = 0.0355;
const MUTUAL_INCLINATION_SIGMA_DEG: f64 = 1.5;
const GIANT_METALLICITY_SLOPE: f64 = 1.2;
const GIANT_ECCENTRICITY_BETA: (f64, f64) = (0.867, 3.03);

// --- Lens geometry ---------------------------------------------------------------------

fn einstein_radius_au(lens_mass: f64, lens_kpc: f64) -> f64 {
    sqrt(SCHWARZSCHILD_4GM_AU * lens_mass * lens_kpc * (1.0 - lens_kpc / SOURCE_DISTANCE_KPC) * KPC_AU)
}

/// r⊥ / a for a circular orbit seen at a random orientation and phase.
pub fn projection_factor(u_cos_i: f64, u_phase: f64) -> f64 {
    let phase = 2.0 * PI * u_phase;
    sqrt(cos(phase) * cos(phase) + (u_cos_i * sin(phase)) * (u_cos_i * sin(phase)))
}

/// E[(h / g)^m]: h = R_E / R_E,ref from the lens-distance spread, g = r⊥ / a.
fn geometry_factor() -> f64 {
    static FACTOR: OnceLock<f64> = OnceLock::new();
    *FACTOR.get_or_init(|| {
        let mut rng = Rng::keyed(0, b"lens geometry", &[]);
        let samples = 200_000;
        let mut total = 0.0;
        for _ in 0..samples {
            let lens = LENS_DISTANCE_KPC.0 + rng.random() * (LENS_DISTANCE_KPC.1 - LENS_DISTANCE_KPC.0);
            let h = einstein_radius_au(1.0, lens) / EINSTEIN_REF_AU;
            let g = projection_factor(rng.random(), rng.random()).max(1e-6);
            total += pow(h / g, SUZUKI_M);
        }
        total / samples as f64
    })
}

pub fn einstein_scale_au(host_mass: f64) -> f64 {
    EINSTEIN_REF_AU * sqrt(host_mass)
}

/// Projected separation in Einstein radii for one random lens geometry.
pub fn draw_projected_separation(rng: &mut Rng, a_au: f64, host_mass: f64) -> f64 {
    let lens = LENS_DISTANCE_KPC.0 + rng.random() * (LENS_DISTANCE_KPC.1 - LENS_DISTANCE_KPC.0);
    a_au * projection_factor(rng.random(), rng.random()) / einstein_radius_au(host_mass, lens)
}

// --- Cold-planet occurrence --------------------------------------------------------------

fn q_segments(q_low: f64, q_high: f64) -> Vec<(f64, f64, f64)> {
    let mut segments = Vec::new();
    if q_low < SUZUKI_Q_BREAK {
        segments.push((q_low, q_high.min(SUZUKI_Q_BREAK), SUZUKI_P));
    }
    if q_high > SUZUKI_Q_BREAK {
        segments.push((q_low.max(SUZUKI_Q_BREAK), q_high, SUZUKI_N));
    }
    segments.retain(|s| s.1 > s.0);
    segments
}

/// ∫ x^k d log10 x.
fn power_integral(low: f64, high: f64, exponent: f64) -> f64 {
    if exponent.abs() < 1e-12 {
        (log(high) - log(low)) / log(10.0)
    } else {
        (pow(high, exponent) - pow(low, exponent)) / (exponent * log(10.0))
    }
}

/// Expected cold planets per host in [a_low, a_high] au and [q_low, q_high].
pub fn cold_rate(host_mass: f64, a_low: f64, a_high: f64, q_low: f64, q_high: Option<f64>) -> f64 {
    let q_high = q_high.unwrap_or(COLD_MAX_EARTH / (host_mass * EARTH_PER_SUN));
    if a_high <= a_low || q_high <= q_low {
        return 0.0;
    }
    let q_part: f64 = q_segments(q_low, q_high).iter().map(|&(lo, hi, k)| power_integral(lo / SUZUKI_Q_BREAK, hi / SUZUKI_Q_BREAK, k)).sum();
    let scale = einstein_scale_au(host_mass);
    SUZUKI_A / geometry_factor() * q_part * power_integral(a_low / scale, a_high / scale, SUZUKI_M)
}

pub const COLD_Q_MIN_PUBLIC: f64 = COLD_Q_MIN;

fn sample_q(rng: &mut Rng, q_low: f64, q_high: f64) -> f64 {
    let segments = q_segments(q_low, q_high);
    let weights: Vec<f64> = segments.iter().map(|&(lo, hi, k)| power_integral(lo / SUZUKI_Q_BREAK, hi / SUZUKI_Q_BREAK, k)).collect();
    let mut u = rng.random() * weights.iter().sum::<f64>();
    for (&(lo, hi, k), weight) in segments.iter().zip(&weights) {
        if u <= *weight {
            let (x0, x1) = (pow(lo / SUZUKI_Q_BREAK, k), pow(hi / SUZUKI_Q_BREAK, k));
            return SUZUKI_Q_BREAK * pow(x0 + rng.random() * (x1 - x0), 1.0 / k);
        }
        u -= weight;
    }
    q_high
}

fn sample_power_a(rng: &mut Rng, a_low: f64, a_high: f64) -> f64 {
    let (y0, y1) = (pow(a_low, SUZUKI_M), pow(a_high, SUZUKI_M));
    pow(y0 + rng.random() * (y1 - y0), 1.0 / SUZUKI_M)
}

pub fn period_axis(host_mass: f64, period_days: f64) -> f64 {
    cbrt(host_mass * (period_days / DAYS_PER_YEAR) * (period_days / DAYS_PER_YEAR))
}

// --- Wide giants -----------------------------------------------------------------------

fn wide_giant_ratio(host_mass: f64, low: f64, high: f64) -> f64 {
    let inner = giant_shape_integral(GIANT_A_RANGE.0, GIANT_A_RANGE.1, host_mass);
    if inner <= 0.0 { 0.0 } else { giant_shape_integral(low, high, host_mass) / inner }
}

fn sample_wide_a(rng: &mut Rng, low: f64, high: f64, host_mass: f64) -> f64 {
    sample_giant_a_in_range(rng.random(), low, high, host_mass)
}

// --- Placement -------------------------------------------------------------------------

/// Generation provenance of a planet in `SystemBodies`, used by `outer-audit` diagnostics.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum OuterProvenance {
    Frozen4a,
    WideGiant,
    MicrolensingGiant,
    Cold,
    WideIceGiant,
    CircumbinarySmall,
    CircumbinaryGiant,
    CircumbinaryCold,
    CircumbinaryWideIce,
    CircumbinaryWideGiant,
}

impl OuterProvenance {
    pub fn name(self) -> &'static str {
        match self {
            Self::Frozen4a => "frozen_4a",
            Self::WideGiant => "wide_giant",
            Self::MicrolensingGiant => "microlensing_giant",
            Self::Cold => "cold",
            Self::WideIceGiant => "wide_ice_giant",
            Self::CircumbinarySmall => "cb_small",
            Self::CircumbinaryGiant => "cb_giant",
            Self::CircumbinaryCold => "cb_cold",
            Self::CircumbinaryWideIce => "cb_wide_ice",
            Self::CircumbinaryWideGiant => "cb_wide_giant",
        }
    }
}

/// Per-host circumbinary funnel counters for `outer-audit`.
#[derive(Clone, Debug, Default)]
pub struct CbHostAudit {
    pub pre_all_6_10: u64,
    pub pre_all_gt_10: u64,
    pub pre_mig_6_10: u64,
    pub pre_mig_gt_10: u64,
    pub park_attempted: u64,
    pub park_placed: u64,
    pub cavity_ejected: u64,
}

/// Per-system diagnostic trace for `outer-audit` (RNG-neutral).
#[derive(Clone, Debug, Default)]
pub struct OuterTrace {
    pub record: Record,
    /// Aligned 1:1 with `HostBodies::planets` for each host component tuple.
    pub provenances: HashMap<Vec<u8>, Vec<OuterProvenance>>,
    /// Per-shared-host circumbinary funnel counts.
    pub cb_audit: HashMap<Vec<u8>, CbHostAudit>,
}

#[derive(Clone, Debug)]
pub struct Body {
    pub population: Population,
    pub mass: f64,
    pub radius: f64,
    /// Birth frame (au).
    pub a: f64,
    pub e: f64,
    /// A 4a planet.
    pub frozen: bool,
    pub provenance: OuterProvenance,
}

fn crosses(x: &Body, y: &Body) -> bool {
    let (first, second) = if x.a <= y.a { (x, y) } else { (y, x) };
    first.a * (1.0 + first.e) >= second.a * (1.0 - second.e)
}

/// 4a spacing rules plus the host's dynamical range on pericentre and apocentre.
fn fits(candidate: &Body, placed: &[Body], star_mass_earth: f64, allowed: (f64, f64)) -> bool {
    if candidate.a * (1.0 - candidate.e) < allowed.0 || candidate.a * (1.0 + candidate.e) > allowed.1 {
        return false;
    }
    placed.iter().all(|other| {
        let (inner, outer) = if candidate.a <= other.a { (candidate, other) } else { (other, candidate) };
        if pow(outer.a / inner.a, 1.5) < MIN_PERIOD_RATIO {
            return false;
        }
        let spacing = mutual_hill_spacing((inner.mass, inner.a), (outer.mass, outer.a), star_mass_earth);
        let giant = inner.population == Population::Giant || outer.population == Population::Giant;
        !(spacing < (if giant { GIANT_CLEARANCE_HILL } else { MIN_HILL_SPACING }) || crosses(inner, outer))
    })
}

/// Counters of what placement did (diagnostics for the benchmark).
pub type Record = HashMap<String, u64>;

fn count(record: &mut Option<&mut Record>, key: &str, amount: u64) {
    if let Some(record) = record.as_deref_mut() {
        *record.entry(key.to_string()).or_default() += amount;
    }
}

#[allow(clippy::too_many_arguments)]
fn place(rng: &mut Rng, candidates: Vec<Body>, placed: &mut Vec<Body>, host_mass: f64, allowed: (f64, f64), redraw: &dyn Fn(&mut Rng) -> f64, record: &mut Option<&mut Record>, label: &str) {
    let star_mass_earth = host_mass * EARTH_PER_SUN;
    for mut body in candidates {
        count(record, &format!("{label}_proposed"), 1);
        let mut done = false;
        for _ in 0..MAX_PLACEMENT_ATTEMPTS {
            if fits(&body, placed, star_mass_earth, allowed) {
                placed.push(body.clone());
                count(record, &format!("{label}_placed"), 1);
                done = true;
                break;
            }
            body.a = redraw(rng);
        }
        if !done {
            count(record, &format!("{label}_dropped"), 1);
        }
    }
}

fn rayleigh(rng: &mut Rng, sigma: f64) -> f64 {
    (sigma * sqrt(-2.0 * log(1.0 - rng.random()))).min(0.3)
}

pub fn outer_key(seed: u64, host_id: &[i64], stream: &[u8]) -> [u8; 16] {
    key(seed, stream, host_id)
}

/// Radial integral of Suzuki's `s^m d log10 s` up to `a_flat` (10 a_snow), then flat in `d log10 a`
/// from `a_flat` to `a_high` (30 a_snow).
fn cold_radial_parts(a_low: f64, a_high: f64, a_flat: f64, scale: f64) -> (f64, f64) {
    if a_high <= a_low {
        return (0.0, 0.0);
    }
    let lo1 = a_low;
    let hi1 = a_high.min(a_flat);
    let p1 = if hi1 > lo1 { power_integral(lo1 / scale, hi1 / scale, SUZUKI_M) } else { 0.0 };
    let lo2 = a_low.max(a_flat);
    let hi2 = a_high;
    let p2 = if hi2 > lo2 { pow(a_flat / scale, SUZUKI_M) * (log(hi2) - log(lo2)) / log(10.0) } else { 0.0 };
    (p1, p2)
}

fn sample_cold_a(rng: &mut Rng, a_low: f64, a_high: f64, a_flat: f64, scale: f64) -> f64 {
    let (p1, p2) = cold_radial_parts(a_low, a_high, a_flat, scale);
    let total = p1 + p2;
    if total <= 0.0 {
        return a_low;
    }
    if rng.random() * total < p1 {
        sample_power_a(rng, a_low, a_high.min(a_flat))
    } else {
        let lo2 = a_low.max(a_flat);
        lo2 * pow(a_high / lo2, rng.random())
    }
}

fn cold_candidates(rng: &mut Rng, host_mass: f64, a_low: f64, a_high: f64, a_flat: f64) -> Vec<Body> {
    let q_high = COLD_MAX_EARTH / (host_mass * EARTH_PER_SUN);
    if a_high <= a_low || q_high <= COLD_Q_MIN {
        return vec![];
    }
    let q_part: f64 = q_segments(COLD_Q_MIN, q_high).iter().map(|&(lo, hi, k)| power_integral(lo / SUZUKI_Q_BREAK, hi / SUZUKI_Q_BREAK, k)).sum();
    let scale = einstein_scale_au(host_mass);
    let (p1, p2) = cold_radial_parts(a_low, a_high, a_flat, scale);
    let rate = SUZUKI_A / geometry_factor() * q_part * (p1 + p2);
    let n = rng.poisson(rate);
    (0..n)
        .map(|_| {
            let mass = sample_q(rng, COLD_Q_MIN, q_high) * host_mass * EARTH_PER_SUN;
            let radius = giant_radius(mass, rng);
            let a = sample_cold_a(rng, a_low, a_high, a_flat, scale);
            Body { population: Population::Cold, mass, radius, a, e: rayleigh(rng, COLD_ECCENTRICITY_SIGMA), frozen: false, provenance: OuterProvenance::Cold }
        })
        .collect()
}

/// Suzuki giants above 30 M⊕ with the Johnson et al. (2010) metallicity factor.
fn microlensing_giant_candidates(rng: &mut Rng, host_mass: f64, a_low: f64, a_high: f64, weight: f64, feh: f64) -> Vec<Body> {
    let q_low = COLD_MAX_EARTH / (host_mass * EARTH_PER_SUN);
    if weight <= 0.0 || q_low >= MICROLENSING_GIANT_Q_MAX {
        return vec![];
    }
    let rate = weight * pow(10.0, GIANT_METALLICITY_SLOPE * feh) * cold_rate(host_mass, a_low, a_high, q_low, Some(MICROLENSING_GIANT_Q_MAX));
    (0..rng.poisson(rate))
        .map(|_| {
            let mass = sample_q(rng, q_low, MICROLENSING_GIANT_Q_MAX) * host_mass * EARTH_PER_SUN;
            let radius = giant_radius(mass, rng);
            let a = sample_power_a(rng, a_low, a_high);
            Body { population: Population::Giant, mass, radius, a, e: rng.betavariate(GIANT_ECCENTRICITY_BETA.0, GIANT_ECCENTRICITY_BETA.1), frozen: false, provenance: OuterProvenance::MicrolensingGiant }
        })
        .collect()
}

/// Wide-orbit ice-giant enhancement (Poleski et al. 2021), drawn on a dedicated keyed RNG stream
/// continuously across 30 M⊕ (`Cold` below 30 M⊕, `Giant` above) with Suzuki's mass-ratio shape on
/// `q in [1e-4, min(1e-3, 300 M⊕ / M★)]`, weighted by `weight` (`1 - m_to_fgk(M★)`), and flat in
/// `d log10 a` over `[2.1 R_E, 8.6 R_E]`.
fn wide_ice_giant_candidates(rng: &mut Rng, host_mass: f64, a_low: f64, a_high: f64, weight: f64) -> Vec<Body> {
    let q_lo = WIDE_ICE_Q_RANGE.0;
    let q_hi = WIDE_ICE_Q_RANGE.1.min(WIDE_ICE_MAX_EARTH / (host_mass * EARTH_PER_SUN));
    if weight <= 0.0 || a_high <= a_low || q_hi <= q_lo {
        return vec![];
    }
    let q_full: f64 = q_segments(WIDE_ICE_Q_RANGE.0, WIDE_ICE_Q_RANGE.1)
        .iter()
        .map(|&(lo, hi, k)| power_integral(lo / SUZUKI_Q_BREAK, hi / SUZUKI_Q_BREAK, k))
        .sum();
    let q_kept: f64 = q_segments(q_lo, q_hi)
        .iter()
        .map(|&(lo, hi, k)| power_integral(lo / SUZUKI_Q_BREAK, hi / SUZUKI_Q_BREAK, k))
        .sum();
    let dex = (log(a_high) - log(a_low)) / log(10.0);
    let rate = weight * WIDE_ICE_RATE_PER_DEX * dex * (q_kept / q_full.max(1e-12));
    (0..rng.poisson(rate))
        .map(|_| {
            let mass = sample_q(rng, q_lo, q_hi) * host_mass * EARTH_PER_SUN;
            let radius = giant_radius(mass, rng);
            let a = a_low * pow(a_high / a_low, rng.random());
            let population = if mass < COLD_MAX_EARTH { Population::Cold } else { Population::Giant };
            Body {
                population,
                mass,
                radius,
                a,
                e: rayleigh(rng, WIDE_ICE_ECCENTRICITY_SIGMA),
                frozen: false,
                provenance: OuterProvenance::WideIceGiant,
            }
        })
        .collect()
}

fn wide_candidates(rng: &mut Rng, host_mass: f64, feh: f64, a_high: f64) -> (Vec<Body>, (f64, f64)) {
    let (low, high) = (WIDE_GIANT_RANGE.0, WIDE_GIANT_RANGE.1.min(a_high));
    if high <= low {
        return (vec![], (low, high));
    }
    let rate = present_giant_rate() * giant_host_weight(host_mass, feh) * wide_giant_ratio(host_mass, low, high);
    let bodies = (0..rng.poisson(rate))
        .map(|_| {
            let mass = sample_giant_mass(rng.random());
            let radius = giant_radius(mass, rng);
            let a = sample_wide_a(rng, low, high, host_mass);
            Body { population: Population::Giant, mass, radius, a, e: rng.betavariate(GIANT_ECCENTRICITY_BETA.0, GIANT_ECCENTRICITY_BETA.1), frozen: false, provenance: OuterProvenance::WideGiant }
        })
        .collect();
    (bodies, (low, high))
}

fn place_reconciled_wide_giants(
    rng: &mut Rng,
    placed: &mut Vec<Body>,
    host_mass: f64,
    feh: f64,
    allowed: (f64, f64),
    record: &mut Option<&mut Record>,
    label: &str,
) {
    let residuals = wide_residual();
    let split = giant_mass_split_u();
    let mass_frac = [split, 1.0 - split];
    let weight = present_giant_rate() * giant_host_weight(host_mass, feh);
    if weight <= 0.0 {
        return;
    }
    for r_bin in 0..4 {
        let b_lo = WIDE_RADIAL_EDGES[r_bin];
        let b_hi = WIDE_RADIAL_EDGES[r_bin + 1].min(allowed.1);
        if b_hi <= b_lo {
            continue;
        }
        let bin_rate = weight * wide_giant_ratio(host_mass, b_lo, b_hi);
        // Place more massive (≥ 2 M_J) wide giants first, then lighter (< 2 M_J) wide giants.
        for m_bin in [1usize, 0usize] {
            let rate = bin_rate * mass_frac[m_bin] * residuals[m_bin][r_bin];
            if rate <= 0.0 {
                continue;
            }
            let candidates: Vec<Body> = (0..rng.poisson(rate))
                .map(|_| {
                    let mass = sample_giant_mass_in_bin(rng.random(), m_bin == 1);
                    let radius = giant_radius(mass, rng);
                    let a = sample_wide_a(rng, b_lo, b_hi, host_mass);
                    Body { population: Population::Giant, mass, radius, a, e: rng.betavariate(GIANT_ECCENTRICITY_BETA.0, GIANT_ECCENTRICITY_BETA.1), frozen: false, provenance: OuterProvenance::WideGiant }
                })
                .collect();
            place(rng, candidates, placed, host_mass, allowed, &|r| sample_wide_a(r, b_lo, b_hi, host_mass), record, label);
        }
    }
}

/// Wide giants first (rarer, more massive), then microlensing giants, then cold planets.
#[allow(clippy::too_many_arguments)]
fn add_outer_planets(
    rng: &mut Rng,
    placed: &mut Vec<Body>,
    host_mass: f64,
    feh: f64,
    primary_mass: f64,
    allowed: (f64, f64),
    record: &mut Option<&mut Record>,
    prefix: &str,
    microlensing_giants: bool,
    reconcile_wide: bool,
) {
    let snow = snow_line_au(host_mass);
    let wide_label = format!("{prefix}wide_giant");
    if reconcile_wide {
        place_reconciled_wide_giants(rng, placed, host_mass, feh, allowed, record, &wide_label);
    } else {
        let (wide, (w_low, w_high)) = wide_candidates(rng, host_mass, feh, allowed.1);
        place(rng, wide, placed, host_mass, allowed, &|r| sample_wide_a(r, w_low, w_high, host_mass), record, &wide_label);
    }
    let a_low = period_axis(host_mass, small_period_limit(primary_mass)).max(allowed.0);
    let a_flat = COLD_OUTER_SNOW * snow;
    let a_high = (COLD_EXTENDED_SNOW * snow).min(allowed.1);
    if microlensing_giants {
        let (g_low, g_high) = microlensing_range_au(host_mass);
        let (g_low, g_high) = (g_low.max(allowed.0), g_high.min(allowed.1));
        if g_high > g_low {
            let weight = 1.0 - m_to_fgk(host_mass);
            let candidates = microlensing_giant_candidates(rng, host_mass, g_low, g_high, weight, feh);
            place(rng, candidates, placed, host_mass, allowed, &|r| sample_power_a(r, g_low, g_high), record, &format!("{prefix}microlensing_giant"));
        }
    }
    if a_high > a_low {
        let scale = einstein_scale_au(host_mass);
        let candidates = cold_candidates(rng, host_mass, a_low, a_high, a_flat);
        place(rng, candidates, placed, host_mass, allowed, &|r| sample_cold_a(r, a_low, a_high, a_flat, scale), record, &format!("{prefix}cold"));
    }
}

// --- Hosts -----------------------------------------------------------------------------

/// Critical circumbinary semimajor axis (Holman & Wiegert 1999, Eq. 3).
pub fn holman_wiegert_p_type(binary_au: f64, eccentricity: f64, mu: f64) -> f64 {
    let mu = mu.clamp(0.1, 0.5);
    let e = eccentricity.min(0.7);
    binary_au * (1.60 + 5.10 * e - 2.22 * e * e + 4.12 * mu - 4.27 * e * mu - 5.09 * mu * mu + 4.61 * e * e * mu * mu)
}

/// An orbit centre: one star, a close or inner pair, or a whole triple.
#[derive(Clone, Debug)]
pub struct Host {
    pub components: Vec<u8>,
    /// (floor, ceiling) in au around this host.
    pub allowed: (f64, f64),
    pub birth_mass: f64,
    /// Index of the lowest component in `members`.
    pub lead: usize,
    pub shared: bool,
    /// 2× the largest past stellar radius, birth frame.
    pub floor_evolved: f64,
    /// Adiabatic orbit widening from stellar mass loss.
    pub widening: f64,
}

pub fn dynamical_hosts(members: &[Birth]) -> Vec<Host> {
    let masses: Vec<f64> = members.iter().map(|b| b.initial_mass).collect();
    let limits = stability_limits(members);
    let mut hosts: Vec<Host> = members
        .iter()
        .enumerate()
        .map(|(i, b)| Host { components: vec![b.component], allowed: (0.0, limits[i].0), birth_mass: b.initial_mass, lead: i, shared: false, floor_evolved: 0.0, widening: 1.0 })
        .collect();
    // Circumbinary hosts: every subsystem of two or more stars, smallest first. The floor is the
    // P-type limit of its own orbit; the ceiling the S-type limit of the orbit that contains it.
    let levels = star_subsystems(members);
    let mut shared: Vec<Host> = levels
        .iter()
        .map(|&(lo, k, hi)| {
            let orbit = members[k].orbit.as_ref().unwrap();
            let (side_a, side_b): (f64, f64) = (masses[lo..k].iter().sum(), masses[k..hi].iter().sum());
            let total = side_a + side_b;
            let floor = holman_wiegert_p_type(orbit.semimajor_au, orbit.eccentricity, side_a.min(side_b) / total);
            let ceiling = levels
                .iter()
                .find(|&&(plo, pk, phi)| (plo, pk) == (lo, hi) || (pk, phi) == (lo, hi))
                .map_or(f64::INFINITY, |&(plo, pk, phi)| {
                    let parent = members[pk].orbit.as_ref().unwrap();
                    let other: f64 = if pk == lo { masses[plo..pk].iter().sum() } else { masses[pk..phi].iter().sum() };
                    holman_wiegert_s_type(parent.semimajor_au, parent.eccentricity, other / masses[plo..phi].iter().sum::<f64>())
                });
            Host { components: (lo..hi).map(|c| c as u8).collect(), allowed: (floor, ceiling), birth_mass: total, lead: lo, shared: true, floor_evolved: 0.0, widening: 1.0 }
        })
        .collect();
    shared.sort_by_key(|h| (h.components.len(), h.components[0]));
    hosts.extend(shared);
    hosts
}

fn eligible(birth: &Birth, star: &Star) -> bool {
    !no_planet_kind(star.kind) && birth.initial_mass >= 0.075
}

/// Planets and belts of one orbit centre.
#[derive(Clone, Debug, Default)]
pub struct HostBodies {
    pub host: Vec<u8>,
    pub planets: Vec<Planet>,
    pub belts: Vec<crate::belts::Belt>,
    /// Giant instabilities that shaped this host's planets (Phase 5c.6).
    pub scatters: Vec<crate::planets::Scatter>,
}

/// Everything orbiting in one system, in host order (each star, then shared centres).
#[derive(Clone, Debug, Default)]
pub struct SystemBodies {
    pub hosts: Vec<HostBodies>,
}

impl SystemBodies {
    pub fn get(&self, components: &[u8]) -> Option<&HostBodies> {
        self.hosts.iter().find(|h| h.host == components)
    }
    fn get_mut(&mut self, components: &[u8]) -> &mut HostBodies {
        self.hosts.iter_mut().find(|h| h.host == components).unwrap()
    }
    /// Hosts sorted by component tuple (Python's `sorted(bodies.items())`).
    pub fn sorted(&self) -> Vec<&HostBodies> {
        let mut out: Vec<&HostBodies> = self.hosts.iter().collect();
        out.sort_by(|a, b| a.host.cmp(&b.host));
        out
    }
}

#[allow(clippy::too_many_arguments)]
fn to_planets(host_id: &[i64], bodies: &mut [Body], start_index: usize, luminosity: Option<f64>, current_mass: f64, widening: f64, plane: f64, rng: &mut Rng) -> Vec<Planet> {
    bodies.sort_by(|a, b| a.a.total_cmp(&b.a));
    bodies
        .iter()
        .enumerate()
        .map(|(offset, body)| {
            let a = body.a * widening;
            let temperature = luminosity.filter(|l| *l != 0.0).map(|l| 278.6 * pow(l, 0.25) * pow(a, -0.5) * pow(0.7, 0.25));
            Planet {
                host_id: host_id.to_vec(),
                index: start_index + offset,
                population: body.population,
                mass_earth: body.mass,
                radius_earth: body.radius,
                semimajor_au: a,
                period_days: DAYS_PER_YEAR * sqrt(a * a * a / current_mass),
                eccentricity: body.e,
                inclination_deg: plane + rng.gauss(0.0, MUTUAL_INCLINATION_SIGMA_DEG),
                equilibrium_k: temperature,
            }
        })
        .collect()
}

/// A shared host's ID: the lead's system ID plus −(1000 + the components as digits), so IDs stay
/// integers: (0, 1) → −1001, (0, 1, 2) → −1012 (Python appended the string "0+1").
pub fn shared_host_id(lead: &Birth, components: &[u8]) -> Vec<i64> {
    let mut id = lead.system_id().to_vec();
    id.push(-(1000 + components.iter().fold(0i64, |acc, c| acc * 10 + *c as i64)));
    id
}

/// Planets and belts for every orbit centre of one system (members sorted by component).
pub fn system_bodies(seed: u64, members: &[Birth], stars: &[Star], grid: &StellarGrid, record: Option<&mut Record>) -> SystemBodies {
    system_bodies_impl(seed, members, stars, grid, record, None)
}

/// Same as `system_bodies`, recording provenance and placement/circumbinary diagnostics into `trace`.
pub fn system_bodies_traced(seed: u64, members: &[Birth], stars: &[Star], grid: &StellarGrid, trace: &mut OuterTrace) -> SystemBodies {
    *trace = OuterTrace::default();
    let mut rec = Record::new();
    let res = system_bodies_impl(seed, members, stars, grid, Some(&mut rec), Some(trace));
    trace.record = rec;
    res
}

fn system_bodies_impl(
    seed: u64,
    members: &[Birth],
    stars: &[Star],
    grid: &StellarGrid,
    mut record: Option<&mut Record>,
    mut trace: Option<&mut OuterTrace>,
) -> SystemBodies {
    let scenario = DEFAULT_SCENARIO;
    let mut hosts = dynamical_hosts(members);
    let mut result = SystemBodies::default();
    let mut birth_frame: HashMap<Vec<u8>, Vec<Body>> = HashMap::new();
    let n = members.len();

    // Circumstellar hosts: frozen 4a planets plus new outer planets.
    for host in hosts.iter_mut().take(n) {
        let birth = &members[host.lead];
        let star = &stars[host.lead];
        let mut entry = HostBodies { host: host.components.clone(), ..HostBodies::default() };
        if !eligible(birth, star) {
            birth_frame.insert(host.components.clone(), vec![]);
            if let Some(t) = trace.as_deref_mut() {
                t.provenances.insert(host.components.clone(), vec![]);
            }
            result.hosts.push(entry);
            continue;
        }
        let (final_4a, scatters) = crate::planets::planets_and_scatters(seed, birth, members, star, Some(grid));
        entry.scatters = scatters;
        let frozen: Vec<Body> = planets_for_host(seed, birth, members, star, None)
            .iter()
            .map(|p| Body { population: p.population, mass: p.mass_earth, radius: p.radius_earth, a: p.semimajor_au, e: p.eccentricity, frozen: true, provenance: OuterProvenance::Frozen4a })
            .collect();
        let mut placed = frozen;
        let mut rng = Rng::from_key(outer_key(seed, &birth.id(), b"outer planets"));
        if !host_suppressed(seed, birth, members) {
            add_outer_planets(&mut rng, &mut placed, birth.initial_mass, birth.feh, birth.initial_mass, host.allowed, &mut record, "", true, true);
            let mut ice_rng = Rng::from_key(outer_key(seed, &birth.id(), b"wide ice giants"));
            let scale = einstein_scale_au(birth.initial_mass);
            let a_min_small = period_axis(birth.initial_mass, small_period_limit(birth.initial_mass));
            let ice_lo = (WIDE_ICE_RE_RANGE.0 * scale).max(a_min_small).max(host.allowed.0);
            let ice_hi = (WIDE_ICE_RE_RANGE.1 * scale).min(host.allowed.1);
            let weight = 1.0 - m_to_fgk(birth.initial_mass);
            if ice_hi > ice_lo && weight > 0.0 {
                let candidates = wide_ice_giant_candidates(&mut ice_rng, birth.initial_mass, ice_lo, ice_hi, weight);
                place(&mut ice_rng, candidates, &mut placed, birth.initial_mass, host.allowed, &|r| ice_lo * pow(ice_hi / ice_lo, r.random()), &mut record, "wide_ice_giant");
            }
        }
        let mut new: Vec<Body> = placed.iter().filter(|b| !b.frozen).cloned().collect();
        let (mut widening, mut floor) = (1.0, 0.0);
        if evolved_kind(star.kind) {
            let (largest, w) = mass_loss_history(grid, birth, star);
            widening = w;
            floor = 2.0 * largest;
            let before = new.len();
            new.retain(|b| b.a * (1.0 - b.e) > floor);
            count(&mut record, "outer_engulfed", (before - new.len()) as u64);
        }
        let current_mass = if evolved_kind(star.kind) { star.mass.max(1e-6) } else { birth.initial_mass };
        let plane = match final_4a.first() {
            Some(p) => p.inclination_deg,
            None => acos(1.0 - 2.0 * rng.random()) * 180.0 / PI,
        };
        let mut frame: Vec<Body> = placed.iter().filter(|b| b.frozen).cloned().collect();
        frame.extend(new.iter().cloned());
        let start = final_4a.len();
        let mut provs = vec![OuterProvenance::Frozen4a; start];
        entry.planets = final_4a;
        entry.planets.extend(to_planets(&birth.id(), &mut new, start, star.luminosity, current_mass, widening, plane, &mut rng));
        provs.extend(new.iter().map(|b| b.provenance));
        if let Some(t) = trace.as_deref_mut() {
            t.provenances.insert(host.components.clone(), provs);
        }
        birth_frame.insert(host.components.clone(), frame);
        host.floor_evolved = floor;
        host.widening = widening;
        result.hosts.push(entry);
    }

    // Shared hosts: circumbinary planets around close pairs.
    for host in hosts.iter_mut().skip(n) {
        let mut entry = HostBodies { host: host.components.clone(), ..HostBodies::default() };
        let components: Vec<&Star> = host.components.iter().map(|&c| &stars[c as usize]).collect();
        let births: Vec<&Birth> = host.components.iter().map(|&c| &members[c as usize]).collect();
        let mut placed = Vec::new();
        if host.components.len() == 2
            && members[host.lead + 1].orbit.as_ref().unwrap().semimajor_au < CIRCUMBINARY_MAX_AU
            && eligible(&members[host.lead], &stars[host.lead])
            && components.iter().all(|s| !no_planet_kind(s.kind))
        {
            placed = circumbinary_planets(seed, host, members, &mut record, trace.as_deref_mut());
        }
        let (widening, floor) = shared_evolution(grid, &births, &components);
        let mut survivors: Vec<Body> = placed.into_iter().filter(|b| b.a * (1.0 - b.e) > floor).collect();
        let current_mass: f64 = components.iter().zip(&births).map(|(s, b)| if evolved_kind(s.kind) { s.mass.max(1e-6) } else { b.initial_mass }).sum();
        let luminosity: f64 = components.iter().map(|s| s.luminosity.unwrap_or(0.0)).sum();
        let mut rng = Rng::from_key(outer_key(seed, &members[host.lead].id(), b"cb plane"));
        let plane = acos(1.0 - 2.0 * rng.random()) * 180.0 / PI;
        let host_id = shared_host_id(&members[host.lead], &host.components);
        entry.planets = to_planets(&host_id, &mut survivors, 0, Some(luminosity), current_mass, widening, plane, &mut rng);
        if let Some(t) = trace.as_deref_mut() {
            t.provenances.insert(host.components.clone(), survivors.iter().map(|b| b.provenance).collect());
        }
        birth_frame.insert(host.components.clone(), survivors);
        host.floor_evolved = floor;
        host.widening = widening;
        result.hosts.push(entry);
    }

    // Phase 4d: giant instabilities, worked out from the planets before belts are built.
    let events = instabilities(seed, members, &result);
    place_belts(seed, members, stars, &hosts, &birth_frame, &mut result, &scenario, &mut record, &events);
    result
}

fn shared_evolution(grid: &StellarGrid, births: &[&Birth], stars: &[&Star]) -> (f64, f64) {
    let (mut largest, mut initial, mut current): (f64, f64, f64) = (0.0, 0.0, 0.0);
    for (birth, star) in births.iter().zip(stars) {
        initial += birth.initial_mass;
        if evolved_kind(star.kind) {
            let (past, _) = mass_loss_history(grid, birth, star);
            largest = largest.max(past);
            current += star.mass.max(1e-6);
        } else {
            current += birth.initial_mass;
        }
    }
    (initial / current, 2.0 * largest)
}

/// Planets around a close pair: single-star draws scaled to the pair, outside the P-type limit.
/// Planets formed inside the binary's stability limit, plus Saturn-class and ice-giant planets
/// (`<= 110 M⊕`) formed inside the circumbinary disc migration zone (`a < 3.5 a_snow`; Pierens &
/// Nelson 2013; Kley & Haghighipour 2014), migrate inward and stall at the cavity edge
/// (`1.1–1.5 × a_crit`; Welsh et al. 2014) on damped eccentricities. Heavier Jovians (`> 110 M⊕`)
/// inside `1.1 a_crit` are destabilised by binary resonant pumping across all reservoirs.
fn circumbinary_planets(seed: u64, host: &Host, members: &[Birth], record: &mut Option<&mut Record>, trace: Option<&mut OuterTrace>) -> Vec<Body> {
    let mut rng = Rng::from_key(outer_key(seed, &members[host.lead].id(), b"circumbinary"));
    let primary = &members[0];
    let pair_mass = host.birth_mass;
    let snow = snow_line_au(pair_mass);
    let a_mig = CIRCUMBINARY_MIGRATION_SNOW * snow;
    let mut placed: Vec<Body> = Vec::new();

    // 1. Draw all candidate reservoirs before placement, retaining original formation radii.
    let small: Vec<Body> = draw_small(&mut rng, primary.initial_mass)
        .into_iter()
        .map(|(radius, period, mass, _)| Body { population: Population::Small, mass, radius, a: period_axis(pair_mass, period), e: 0.0, frozen: false, provenance: OuterProvenance::CircumbinarySmall })
        .collect::<Vec<_>>()
        .into_iter()
        .map(|mut b| {
            b.e = rayleigh(&mut rng, SMALL_ECCENTRICITY_SIGMA);
            b
        })
        .collect();
    let mut giants: Vec<Body> = draw_giants(&mut rng, pair_mass, primary.feh)
        .into_iter()
        .map(|(mass, a)| {
            let radius = giant_radius(mass, &mut rng);
            Body { population: Population::Giant, mass, radius, a, e: rng.betavariate(GIANT_ECCENTRICITY_BETA.0, GIANT_ECCENTRICITY_BETA.1), frozen: false, provenance: OuterProvenance::CircumbinaryGiant }
        })
        .collect();
    let a_low = period_axis(pair_mass, small_period_limit(primary.initial_mass)).max(host.allowed.0);
    let a_flat = COLD_OUTER_SNOW * snow;
    let a_high = (COLD_EXTENDED_SNOW * snow).min(host.allowed.1);
    let scale = einstein_scale_au(pair_mass);
    let mut cold: Vec<Body> = if a_high > a_low {
        cold_candidates(&mut rng, pair_mass, a_low, a_high, a_flat)
            .into_iter()
            .map(|mut b| {
                b.provenance = OuterProvenance::CircumbinaryCold;
                b
            })
            .collect()
    } else {
        vec![]
    };
    let (wide_raw, (w_low, w_high)) = wide_candidates(&mut rng, pair_mass, primary.feh, host.allowed.1);
    let wide: Vec<Body> = wide_raw
        .into_iter()
        .map(|mut b| {
            b.provenance = OuterProvenance::CircumbinaryWideGiant;
            b
        })
        .collect();
    let ice_lo = (WIDE_ICE_RE_RANGE.0 * scale).max(a_low).max(host.allowed.0);
    let ice_hi = (WIDE_ICE_RE_RANGE.1 * scale).min(host.allowed.1);
    let ice_weight = 1.0 - m_to_fgk(primary.initial_mass);
    let mut wide_ice: Vec<Body> = if ice_hi > ice_lo && ice_weight > 0.0 {
        let mut ice_rng = Rng::from_key(outer_key(seed, &members[host.lead].id(), b"cb wide ice"));
        wide_ice_giant_candidates(&mut ice_rng, pair_mass, ice_lo, ice_hi, ice_weight)
            .into_iter()
            .map(|mut b| {
                b.provenance = OuterProvenance::CircumbinaryWideIce;
                b
            })
            .collect()
    } else {
        vec![]
    };

    let floor = host.allowed.0;
    let mut cb_stats = CbHostAudit::default();
    for b in wide.iter().chain(&giants).chain(&cold).chain(&wide_ice).chain(&small) {
        if (6.0..10.0).contains(&b.radius) {
            cb_stats.pre_all_6_10 += 1;
        } else if b.radius >= 10.0 {
            cb_stats.pre_all_gt_10 += 1;
        }
        let in_mig_zone = b.a * (1.0 - b.e) < floor * CAVITY_EDGE.0
            || (b.population != Population::Small && b.mass <= CIRCUMBINARY_SATURN_MAX_EARTH && b.a < a_mig);
        if in_mig_zone {
            if (6.0..10.0).contains(&b.radius) {
                cb_stats.pre_mig_6_10 += 1;
            } else if b.radius >= 10.0 {
                cb_stats.pre_mig_gt_10 += 1;
            }
        }
    }

    // 2. Place wide giants first, then giants, migrating cold/wide-ice Saturns, then small planets.
    // Saturn-class and ice-giant planets (`<= 110 M⊕`) inside `a_mig` (`3.5 a_snow`) migrate
    // smoothly and stall at the tidal cavity wall (`1.1–1.5 a_crit`); massive Jovians (`> 110 M⊕`)
    // inside `1.1 a_crit` are destabilised by binary resonant pumping across every reservoir.
    // Outer non-migrating redraws are constrained strictly to `a >= a_mig` so retries never bypass
    // migration or cavity-ejection rules; if the redraw interval is empty, the original orbit is
    // still attempted once with full accounting.
    let mut wide_kept = Vec::with_capacity(wide.len());
    for b in wide {
        if b.mass > CIRCUMBINARY_SATURN_MAX_EARTH && b.a * (1.0 - b.e) < floor * CAVITY_EDGE.0 {
            cb_stats.cavity_ejected += 1;
            count(record, "cb_wide_giant_proposed", 1);
            count(record, "cb_wide_giant_ejected", 1);
        } else {
            wide_kept.push(b);
        }
    }
    place(&mut rng, wide_kept, &mut placed, pair_mass, host.allowed, &|r| sample_wide_a(r, w_low, w_high, pair_mass), record, "cb_wide_giant");
    giants.sort_by(|a, b| b.mass.total_cmp(&a.mass));
    cold.sort_by(|a, b| b.mass.total_cmp(&a.mass));
    wide_ice.sort_by(|a, b| b.mass.total_cmp(&a.mass));
    let park = |r: &mut Rng| floor * (CAVITY_EDGE.0 + r.random() * (CAVITY_EDGE.1 - CAVITY_EDGE.0));
    let star_mass_earth = pair_mass * EARTH_PER_SUN;

    let mut cold_mig = Vec::new();
    let mut cold_outer = Vec::new();
    for b in cold {
        let inside_cavity = b.a * (1.0 - b.e) < floor * CAVITY_EDGE.0;
        if b.mass > CIRCUMBINARY_SATURN_MAX_EARTH && inside_cavity {
            cb_stats.cavity_ejected += 1;
            count(record, "cb_cold_proposed", 1);
            count(record, "cb_cold_ejected", 1);
            continue;
        }
        if inside_cavity || (b.mass <= CIRCUMBINARY_SATURN_MAX_EARTH && b.a < a_mig) {
            cold_mig.push(b);
        } else {
            cold_outer.push(b);
        }
    }
    let mut ice_mig = Vec::new();
    let mut ice_outer = Vec::new();
    for b in wide_ice {
        let inside_cavity = b.a * (1.0 - b.e) < floor * CAVITY_EDGE.0;
        if b.mass > CIRCUMBINARY_SATURN_MAX_EARTH && inside_cavity {
            cb_stats.cavity_ejected += 1;
            count(record, "cb_wide_ice_proposed", 1);
            count(record, "cb_wide_ice_ejected", 1);
            continue;
        }
        if inside_cavity || (b.mass <= CIRCUMBINARY_SATURN_MAX_EARTH && b.a < a_mig) {
            ice_mig.push(b);
        } else {
            ice_outer.push(b);
        }
    }

    for mut body in giants.into_iter().chain(cold_mig).chain(ice_mig).chain(small) {
        let label = body.provenance.name();
        count(record, &format!("{label}_proposed"), 1);
        let inside_cavity = body.a * (1.0 - body.e) < floor * CAVITY_EDGE.0;
        if body.mass > CIRCUMBINARY_SATURN_MAX_EARTH && inside_cavity {
            cb_stats.cavity_ejected += 1;
            count(record, &format!("{label}_ejected"), 1);
            continue;
        }
        let migrates = body.population != Population::Small && body.mass <= CIRCUMBINARY_SATURN_MAX_EARTH && body.a < a_mig;
        let parked = migrates || inside_cavity;
        if parked {
            body.a = park(&mut rng);
            body.e = rayleigh(&mut rng, SMALL_ECCENTRICITY_SIGMA);
            cb_stats.park_attempted += 1;
            count(record, &format!("{label}_parked"), 1);
        }
        let mut ok = false;
        for _ in 0..(if parked { MAX_PLACEMENT_ATTEMPTS } else { 1 }) {
            if fits(&body, &placed, star_mass_earth, host.allowed) {
                placed.push(body.clone());
                count(record, &format!("{label}_placed"), 1);
                if parked {
                    cb_stats.park_placed += 1;
                }
                ok = true;
                break;
            }
            if parked {
                body.a = park(&mut rng);
            }
        }
        if !ok {
            count(record, &format!("{label}_dropped"), 1);
        }
    }
    let place_once = |bodies: Vec<Body>, placed: &mut Vec<Body>, record: &mut Option<&mut Record>, label: &str| {
        for body in bodies {
            count(record, &format!("{label}_proposed"), 1);
            if fits(&body, placed, star_mass_earth, host.allowed) {
                placed.push(body);
                count(record, &format!("{label}_placed"), 1);
            } else {
                count(record, &format!("{label}_dropped"), 1);
            }
        }
    };
    let cold_outer_lo = a_low.max(a_mig);
    if !cold_outer.is_empty() {
        if a_high > cold_outer_lo {
            place(&mut rng, cold_outer, &mut placed, pair_mass, host.allowed, &|r| sample_cold_a(r, cold_outer_lo, a_high, a_flat, scale), record, "cb_cold_outer");
        } else {
            place_once(cold_outer, &mut placed, record, "cb_cold_outer");
        }
    }
    let ice_outer_lo = ice_lo.max(a_mig);
    if !ice_outer.is_empty() {
        if ice_hi > ice_outer_lo {
            place(&mut rng, ice_outer, &mut placed, pair_mass, host.allowed, &|r| ice_outer_lo * pow(ice_hi / ice_outer_lo, r.random()), record, "cb_wide_ice_outer");
        } else {
            place_once(ice_outer, &mut placed, record, "cb_wide_ice_outer");
        }
    }
    if let Some(t) = trace {
        t.cb_audit.insert(host.components.clone(), cb_stats);
    }
    placed
}

/// Put one reservoir drawn by `birth` on the orbit centre where most of it survives.
#[allow(clippy::too_many_arguments)]
fn place_belt(
    seed: u64,
    birth: &Birth,
    kind: BeltKind,
    annulus: &dyn Fn(&Host) -> (f64, f64),
    initial: f64,
    hosts: &[Host],
    members: &[Birth],
    stars: &[Star],
    birth_frame: &HashMap<Vec<u8>, Vec<Body>>,
    result: &mut SystemBodies,
    taken: &mut HashSet<(Vec<u8>, BeltKind)>,
    age_myr: f64,
    scenario: &Scenario,
    record: &mut Option<&mut Record>,
    events: &[Instability],
) {
    let mut best: Option<(f64, &Host, (f64, f64, f64))> = None;
    for host in hosts {
        if !host.components.contains(&birth.component) || taken.contains(&(host.components.clone(), kind)) {
            continue;
        }
        if host.shared && (members[host.lead].component != birth.component || host.components.iter().any(|&c| no_planet_kind(stars[c as usize].kind))) {
            continue;
        }
        let (inner, outer) = annulus(host);
        let allowed = (host.allowed.0.max(host.floor_evolved), host.allowed.1);
        let blocked: Vec<(f64, f64)> = birth_frame
            .get(&host.components)
            .map(|bodies| bodies.iter().map(|b| chaotic_zone(b.a, b.e, b.mass / (host.birth_mass * EARTH_PER_SUN))).collect())
            .unwrap_or_default();
        if let Some(shaped) = sculpt(inner, outer, allowed, &blocked)
            && best.is_none_or(|(f, _, _)| shaped.2 > f)
        {
            best = Some((shaped.2, host, shaped));
        }
    }
    let Some((_, host, (low, high, fraction))) = best else {
        count(record, &format!("{}_belts_removed", kind.name()), 1);
        return;
    };
    if result.get(&host.components).unwrap().belts.iter().any(|b| b.inner_au / host.widening < high && b.outer_au / host.widening > low) {
        count(record, &format!("{}_belts_duplicate", kind.name()), 1);
        return;
    }
    if host.shared {
        taken.insert((host.components.clone(), kind));
    }
    count(record, &format!("{}_belts_kept", kind.name()), 1);
    let extra_loss = events
        .iter()
        .find(|e| e.host == host.components)
        .filter(|e| low >= e.edge_au / host.widening)
        .map_or(1.0, |e| e.depletion);
    if extra_loss > 1.0 {
        count(record, "belts_depleted", 1);
    }
    let lead = &members[host.lead];
    let mut stream_id = lead.id();
    stream_id.extend(host.components.iter().map(|&c| c as i64));
    stream_id.push(if kind == BeltKind::Main { 0 } else { 1 });
    let mut rng = Rng::from_key(belt_key(seed, &stream_id, b"large bodies"));
    let luminosity: f64 = host.components.iter().map(|&c| stars[c as usize].luminosity.unwrap_or(0.0)).sum();
    let belt = build_belt(
        host.components.clone(),
        kind,
        low,
        high,
        initial * fraction,
        host.birth_mass,
        luminosity,
        age_myr,
        scenario,
        snow_line_au(host.birth_mass),
        host.widening,
        &mut rng,
        extra_loss,
    );
    result.get_mut(&host.components).belts.push(belt);
}

#[allow(clippy::too_many_arguments)]
fn place_belts(seed: u64, members: &[Birth], stars: &[Star], hosts: &[Host], birth_frame: &HashMap<Vec<u8>, Vec<Body>>, result: &mut SystemBodies, scenario: &Scenario, record: &mut Option<&mut Record>, events: &[Instability]) {
    let age_myr = members[0].age_gyr * 1000.0;
    let mut taken = HashSet::new();
    let eligible_births: Vec<&Birth> = members.iter().zip(stars).filter(|(b, s)| eligible(b, s)).map(|(b, _)| b).collect();
    for birth in &eligible_births {
        let (radius, initial) = draw_main_belt(seed, &birth.id(), scenario);
        place_belt(seed, birth, BeltKind::Main, &|_| (0.75 * radius, 1.25 * radius), initial, hosts, members, stars, birth_frame, result, &mut taken, age_myr, scenario, record, events);
    }
    // Every star forms a planetesimal belt at its formation snow line (Phase 5c.3, Model 33); the
    // planets' chaotic zones, instabilities and collisional grinding decide what is left today.
    for birth in &eligible_births {
        let mut rng = Rng::from_key(belt_key(seed, &birth.id(), b"warm belts"));
        rng.random(); // the retired 1-in-3 draw, kept so the mass draw below is unchanged
        let initial = sample_initial_mass(&mut rng, scenario);
        place_belt(
            seed,
            birth,
            BeltKind::Warm,
            &|host| (0.75 * snow_line_au(host.birth_mass), 1.25 * snow_line_au(host.birth_mass)),
            initial,
            hosts,
            members,
            stars,
            birth_frame,
            result,
            &mut taken,
            age_myr,
            scenario,
            record,
            events,
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gx_galaxy::model::SUN;
    use gx_galaxy::{group_systems, neighbourhood};

    #[test]
    fn outer_trace_is_rng_neutral_and_matches_system_bodies() {
        let _lock = crate::planets::TEST_CAL_LOCK.lock().unwrap();
        let grid = StellarGrid::get();
        let mut checked = 0usize;
        for members in group_systems(neighbourhood(42, 12.0, SUN)).into_iter().take(80) {
            let stars: Vec<Star> = members.iter().map(|b| grid.evolve(b)).collect();
            let plain = system_bodies(42, &members, &stars, grid, None);
            let mut trace = OuterTrace::default();
            let traced = system_bodies_traced(42, &members, &stars, grid, &mut trace);
            assert_eq!(plain.hosts.len(), traced.hosts.len());
            for (a, b) in plain.hosts.iter().zip(&traced.hosts) {
                assert_eq!(a.host, b.host);
                assert_eq!(a.planets, b.planets);
                assert_eq!(a.belts.len(), b.belts.len());
                let provs = trace.provenances.get(&b.host).expect("provenance entry");
                assert_eq!(provs.len(), b.planets.len());
            }
            checked += 1;
        }
        assert!(checked >= 40);
    }

    #[test]
    fn wide_ice_giants_stay_below_imaging_band_and_continuous_across_30_mearth() {
        let mut rng = Rng::keyed(7, b"wide ice test", &[]);
        let (mut cold_n, mut giant_n) = (0usize, 0usize);
        for &m_star in &[0.2, 0.4, 0.7, 1.0, 1.4] {
            let scale = einstein_scale_au(m_star);
            let lo = WIDE_ICE_RE_RANGE.0 * scale;
            let hi = WIDE_ICE_RE_RANGE.1 * scale;
            for _ in 0..400 {
                for b in wide_ice_giant_candidates(&mut rng, m_star, lo, hi, 1.0) {
                    assert!(b.mass <= WIDE_ICE_MAX_EARTH + 1e-9, "wide ice giant exceeded cap: {}", b.mass);
                    assert!(b.mass < 2.0 * crate::planets::EARTH_PER_JUPITER, "must stay below 2 M_J imaging band");
                    assert!(b.a >= lo && b.a <= hi);
                    assert_eq!(b.provenance, OuterProvenance::WideIceGiant);
                    if b.mass < COLD_MAX_EARTH {
                        assert_eq!(b.population, Population::Cold);
                        cold_n += 1;
                    } else {
                        assert_eq!(b.population, Population::Giant);
                        giant_n += 1;
                    }
                }
            }
        }
        assert!(cold_n > 200 && giant_n > 200, "expected both Cold ({cold_n}) and Giant ({giant_n}) wide ice giants");
    }

    #[test]
    fn circumbinary_planets_respect_p_type_limit_and_hill_spacing() {
        let _lock = crate::planets::TEST_CAL_LOCK.lock().unwrap();
        let grid = StellarGrid::get();
        let mut cb_hosts = 0usize;
        let mut cb_planets = 0usize;
        for seed in 42..46u64 {
            for members in group_systems(neighbourhood(seed, 25.0, SUN)) {
                if members.len() < 2 {
                    continue;
                }
                let Some(orbit) = members[1].orbit.as_ref() else { continue };
                if orbit.semimajor_au >= CIRCUMBINARY_MAX_AU {
                    continue;
                }
                let stars: Vec<Star> = members.iter().map(|b| grid.evolve(b)).collect();
                let bodies = system_bodies(seed, &members, &stars, grid, None);
                let Some(pair) = bodies.get(&[0, 1]) else { continue };
                cb_hosts += 1;
                let m0 = members[0].initial_mass;
                let m1 = members[1].initial_mass;
                let floor = holman_wiegert_p_type(orbit.semimajor_au, orbit.eccentricity, m0.min(m1) / (m0 + m1));
                let star_mass_earth = (m0 + m1) * EARTH_PER_SUN;
                for p in &pair.planets {
                    cb_planets += 1;
                    // Allowing adiabatic widening for evolved hosts (widening >= 1), birth pericentre >= floor.
                    assert!(p.semimajor_au * (1.0 - p.eccentricity) + 1e-9 >= floor, "cb planet inside P-type limit: a={}, e={}, floor={floor}", p.semimajor_au, p.eccentricity);
                }
                for w in pair.planets.windows(2) {
                    let (inner, outer) = (&w[0], &w[1]);
                    assert!(inner.semimajor_au * (1.0 + inner.eccentricity) < outer.semimajor_au * (1.0 - outer.eccentricity) + 1e-9, "cb pair crosses");
                    let k = mutual_hill_spacing((inner.mass_earth, inner.semimajor_au), (outer.mass_earth, outer.semimajor_au), star_mass_earth);
                    let giant = inner.population == Population::Giant || outer.population == Population::Giant;
                    let min_k = if giant { GIANT_CLEARANCE_HILL } else { MIN_HILL_SPACING };
                    assert!(k + 1e-6 >= min_k, "cb pair Hill spacing {k} < {min_k}");
                }
            }
        }
        assert!(cb_hosts >= 50 && cb_planets >= 50, "expected circumbinary sample, got {cb_hosts} hosts, {cb_planets} planets");
    }
}
