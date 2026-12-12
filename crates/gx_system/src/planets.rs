//! Planetary systems from completeness-corrected occurrence rates (Python `planets.py`, Phase 4a,
//! planet model 3). Planets are a separate stream keyed by the galaxy seed and the host's ID and
//! never change the stars. Sources and provisional choices: specs/phase-4a-planets.md.

use gx_core::Rng;
use gx_core::rng::{key, normal_cdf, subkey};
use gx_galaxy::Birth;
use gx_galaxy::stellar::{Kind, Star, StellarGrid};
use libm::{acos, cbrt, exp, log, pow, sin, sqrt};
use serde_json::Value;
use std::f64::consts::PI;
use std::sync::OnceLock;

pub const PLANET_MODEL_VERSION: u32 = 5;
pub const EARTH_PER_JUPITER: f64 = 317.83;
pub const EARTH_PER_SUN: f64 = 332946.0;
pub const DAYS_PER_YEAR: f64 = 365.25;

// Small planets: SAG13 (Kopparapu et al. 2018, Eq. 4), R in R⊕ and P in years, broken at 3.4 R⊕.
const SAG13_BREAK_EARTH: f64 = 3.4;
const SAG13: [(f64, f64, f64); 2] = [(0.38, -0.19, 0.26), (0.73, -1.18, 0.59)];
const SMALL_RADIUS: (f64, f64) = (0.67, 6.0);
const SMALL_PERIOD_DAYS: (f64, f64) = (0.5, 640.0);
const SHORT_PERIOD_DAYS: f64 = 10.0;
const SHORT_PERIOD_SLOPE: f64 = 2.0;
const VALLEY: (f64, f64, f64, f64) = (1.5, 2.0, 100.0, 0.4);
const VALLEY_BELOW: (f64, f64) = (1.0, 1.5);
const VALLEY_ABOVE: (f64, f64) = (2.0, 3.0);
const M_DWARF_TARGET: (f64, f64, f64, f64) = (1.0, 4.0, 200.0, 2.5);
const GRID_RADIUS_BINS: usize = 48;
const GRID_PERIOD_BINS: usize = 72;
const SYSTEM_FRACTION: (f64, f64) = (0.8, 0.5);
const SMALL_PERIOD_LIMIT_DAYS: (f64, f64) = (200.0, 640.0);
const SIZE_CORRELATION: f64 = 0.5;
const MIN_PERIOD_RATIO: f64 = 1.2;
/// Primordial packing (Phase 5c.6): protoplanets finish oligarchic growth about 10 mutual Hill
/// radii apart (Kokubo & Ida 1998, 2002); sculpting by instabilities widens that over time.
const PRIMORDIAL_HILL_SPACING: f64 = 10.0;
/// Two planets are stable for ever above 2√3 mutual Hill radii (Gladman 1993).
const HILL_STABLE_SPACING: f64 = 3.464_101_615_137_754_6;
pub const GIANT_CLEARANCE_HILL: f64 = 8.0;
const SMALL_ECCENTRICITY_SIGMA: f64 = 0.0355;
const SINGLE_ECCENTRICITY_CAP: f64 = 0.8;
const MIN_PERICENTRE_STELLAR_RADII: f64 = 2.0;
const TIDAL_CIRCULAR_DAYS: f64 = 10.0;
/// Pu & Wu (2015) calibration mass ratio, and the Earth radii in an au.
const PU_WU_MU: f64 = 2e-5;
const EARTH_RADII_PER_AU: f64 = 23_481.0;
/// Giant scattering (Phase 5c.6 stage 2): Obertas et al. (2017) instability time
/// log10(t/P_in) = b K (μ/μ₀)^{1/12} + c (b = 1.086, c = −1.881, μ₀ = 3.0035×10⁻⁶); scattered
/// survivors' eccentricities Rayleigh σ = 0.3 (Jurić & Tremaine 2008); a survivor whose pericentre
/// falls inside 0.05 au circularises into a hot Jupiter (high-eccentricity migration).
const OBERTAS: (f64, f64, f64) = (1.086, -1.881, 3.0035e-6);
const SCATTERED_SIGMA: f64 = 0.3;
const GIANT_GROUP_MEAN: f64 = 3.0;
/// Primordial giants form outside the hot-Jupiter zone (Phase 5c.6): hot Jupiters are made by
/// scattering or by Kozai cycles from a stellar companion (Fabrycky & Tremaine 2007).
const PRIMORDIAL_GIANT_MIN_AU: f64 = 0.1;
const GIANT_GROUP_SPACING: (f64, f64) = (3.5, 6.0);
const HEM_PERICENTRE_AU: f64 = 0.05;
/// Stirred eccentricities stay below this (provisional).
const STIRRED_SIGMA_CAP: f64 = 0.3;
const HOT_JUPITER_DAYS: f64 = 10.0;
const LONELY_WITHIN_DAYS: f64 = 50.0;
const MUTUAL_INCLINATION_SIGMA_DEG: f64 = 1.5;
const OUTER_LARGER_SWAP: f64 = 0.3;

// Giants: Fulton et al. (2021) Eq. 5 shape in d ln a.
const GIANT_SHAPE: (f64, f64, f64) = (-0.86, 3.6, 1.59);
pub const GIANT_A_RANGE: (f64, f64) = (0.03, 30.0);
const GIANT_MASS: (f64, f64, f64) = (30.0, 900.0, 6000.0);
const GIANT_METALLICITY_SLOPE: f64 = 1.2;

// Chen & Kipping (2017) mass–radius relation.
const TERRAN_TO_NEPTUNIAN: f64 = 2.04;
const NEPTUNIAN_TO_JOVIAN: f64 = 0.414 * EARTH_PER_JUPITER;
const SLOPES: [f64; 3] = [0.2790, 0.589, -0.044];
const DISPERSION: [f64; 3] = [0.0403, 0.146, 0.0737];
pub const GIANT_MIN_EARTH: f64 = 30.0;

const SUPPRESSION_POINTS: [(f64, f64); 3] = [(1.0, 0.0), (10.0, 0.15), (200.0, 1.0)];
const PERIOD_WEIGHT_EDGES: [f64; 10] = [0.5, 2.0, 5.0, 10.0, 20.0, 40.0, 80.0, 160.0, 320.0, 640.0];
const CALIBRATION_MASSES: (f64, f64) = (0.6, 0.8);
const MAX_PLACEMENT_ATTEMPTS: usize = 24;
pub const MICROLENSING_OUTER_SNOW: f64 = 10.0;

pub fn no_planet_kind(kind: Kind) -> bool {
    matches!(kind, Kind::BrownDwarf | Kind::NeutronStar | Kind::BlackHole | Kind::WolfRayet)
}

pub fn evolved_kind(kind: Kind) -> bool {
    matches!(kind, Kind::Evolved | Kind::WhiteDwarf)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Population {
    Small,
    Giant,
    /// Microlensing cold planets beyond the small-planet limit (Phase 4b).
    Cold,
}

impl Population {
    pub fn name(self) -> &'static str {
        match self {
            Population::Small => "small",
            Population::Giant => "giant",
            Population::Cold => "cold",
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Planet {
    pub host_id: Vec<i64>,
    pub index: usize,
    pub population: Population,
    pub mass_earth: f64,
    pub radius_earth: f64,
    pub semimajor_au: f64,
    pub period_days: f64,
    pub eccentricity: f64,
    /// To the line of sight, isotropic for the system.
    pub inclination_deg: f64,
    pub equilibrium_k: Option<f64>,
}

impl Planet {
    /// Radial-velocity M sin i.
    pub fn minimum_mass_earth(&self) -> f64 {
        self.mass_earth * sin(self.inclination_deg * PI / 180.0).abs()
    }
}

// --- Mass–radius ---------------------------------------------------------------------

fn radius_at_breaks() -> (f64, f64) {
    let r1 = pow(TERRAN_TO_NEPTUNIAN, SLOPES[0]);
    (r1, r1 * pow(NEPTUNIAN_TO_JOVIAN / TERRAN_TO_NEPTUNIAN, SLOPES[1]))
}

pub fn mean_radius(mass_earth: f64) -> f64 {
    let (terran, jovian) = radius_at_breaks();
    if mass_earth <= TERRAN_TO_NEPTUNIAN {
        pow(mass_earth, SLOPES[0])
    } else if mass_earth <= NEPTUNIAN_TO_JOVIAN {
        terran * pow(mass_earth / TERRAN_TO_NEPTUNIAN, SLOPES[1])
    } else {
        jovian * pow(mass_earth / NEPTUNIAN_TO_JOVIAN, SLOPES[2])
    }
}

fn regime(mass_earth: f64) -> usize {
    if mass_earth <= TERRAN_TO_NEPTUNIAN {
        0
    } else if mass_earth <= NEPTUNIAN_TO_JOVIAN {
        1
    } else {
        2
    }
}

/// Invert the monotonic Terran and Neptunian branches.
pub fn mean_mass_for_radius(radius_earth: f64) -> f64 {
    let (terran, _) = radius_at_breaks();
    if radius_earth <= terran {
        pow(radius_earth, 1.0 / SLOPES[0])
    } else {
        TERRAN_TO_NEPTUNIAN * pow(radius_earth / terran, 1.0 / SLOPES[1])
    }
}

// --- Small-planet occurrence grid ----------------------------------------------------

fn sag13(radius_earth: f64, period_days: f64) -> f64 {
    let (gamma, alpha, beta) = SAG13[usize::from(radius_earth >= SAG13_BREAK_EARTH)];
    let period = period_days.max(SHORT_PERIOD_DAYS);
    let mut density = gamma * pow(radius_earth, alpha) * pow(period / DAYS_PER_YEAR, beta);
    if period_days < SHORT_PERIOD_DAYS {
        density *= pow(period_days / SHORT_PERIOD_DAYS, SHORT_PERIOD_SLOPE);
    }
    density
}

struct SmallGrid {
    radii: Vec<f64>,
    periods: Vec<f64>,
    d_ln_r: f64,
    d_ln_p: f64,
    column_totals: Vec<f64>,
    column_cumulative: Vec<Vec<f64>>,
    m_dwarf_scale: f64,
}

fn small_grid() -> &'static SmallGrid {
    static GRID: OnceLock<SmallGrid> = OnceLock::new();
    GRID.get_or_init(|| {
        let (lr0, lr1) = (log(SMALL_RADIUS.0), log(SMALL_RADIUS.1));
        let (lp0, lp1) = (log(SMALL_PERIOD_DAYS.0), log(SMALL_PERIOD_DAYS.1));
        let radii: Vec<f64> = (0..GRID_RADIUS_BINS).map(|i| exp(lr0 + (lr1 - lr0) * (i as f64 + 0.5) / GRID_RADIUS_BINS as f64)).collect();
        let periods: Vec<f64> = (0..GRID_PERIOD_BINS).map(|j| exp(lp0 + (lp1 - lp0) * (j as f64 + 0.5) / GRID_PERIOD_BINS as f64)).collect();
        let d_ln_r = (lr1 - lr0) / GRID_RADIUS_BINS as f64;
        let d_ln_p = (lp1 - lp0) / GRID_PERIOD_BINS as f64;
        let mut cells: Vec<Vec<f64>> = periods.iter().map(|&p| radii.iter().map(|&r| sag13(r, p) * d_ln_r * d_ln_p).collect()).collect();
        let (low, high, period_limit, factor) = VALLEY;
        for (column, &period) in cells.iter_mut().zip(&periods) {
            if period >= period_limit {
                continue;
            }
            let mut removed = 0.0;
            for (i, &radius) in radii.iter().enumerate() {
                if low <= radius && radius < high {
                    removed += column[i] * (1.0 - factor);
                    column[i] *= factor;
                }
            }
            for (lower, upper) in [VALLEY_BELOW, VALLEY_ABOVE] {
                let targets: Vec<usize> = (0..radii.len()).filter(|&i| lower <= radii[i] && radii[i] < upper).collect();
                let weight: f64 = targets.iter().map(|&i| column[i]).sum();
                let shares: Vec<f64> = targets.iter().map(|&i| removed / 2.0 * column[i] / weight).collect();
                for (&i, share) in targets.iter().zip(shares) {
                    column[i] += share;
                }
            }
        }
        let column_totals: Vec<f64> = cells.iter().map(|c| c.iter().sum()).collect();
        let column_cumulative = cells
            .iter()
            .map(|column| {
                let total: f64 = column.iter().sum();
                let mut running = 0.0;
                column.iter().map(|cell| {
                    running += cell;
                    running / total
                }).collect()
            })
            .collect();
        let (lo, hi, period_max, target) = M_DWARF_TARGET;
        let mut rate = 0.0;
        for (column, &period) in cells.iter().zip(&periods) {
            if period < period_max {
                for (cell, &radius) in column.iter().zip(&radii) {
                    if lo <= radius && radius < hi {
                        rate += cell;
                    }
                }
            }
        }
        SmallGrid { radii, periods, d_ln_r, d_ln_p, column_totals, column_cumulative, m_dwarf_scale: target / rate }
    })
}

/// 0 for M dwarfs (≤ 0.6 M☉), 1 for FGK (≥ 0.8 M☉), log-interpolated between.
pub fn m_to_fgk(host_mass: f64) -> f64 {
    (log(host_mass / 0.6) / log(0.8 / 0.6)).clamp(0.0, 1.0)
}

fn system_fraction(host_mass: f64) -> f64 {
    SYSTEM_FRACTION.0 + m_to_fgk(host_mass) * (SYSTEM_FRACTION.1 - SYSTEM_FRACTION.0)
}

pub fn small_period_limit(host_mass: f64) -> f64 {
    let t = m_to_fgk(host_mass);
    let (low, high) = SMALL_PERIOD_LIMIT_DAYS;
    exp(log(low) + t * (log(high) - log(low)))
}

fn small_rate_scale(host_mass: f64) -> f64 {
    let m_dwarf = small_grid().m_dwarf_scale;
    if host_mass <= 0.6 {
        m_dwarf
    } else if host_mass < 0.8 {
        let t = log(host_mass / 0.6) / log(0.8 / 0.6);
        exp((1.0 - t) * log(m_dwarf))
    } else if host_mass <= 1.4 {
        1.0
    } else if host_mass <= 2.0 {
        1.0 - 0.5 * (host_mass - 1.4) / 0.6
    } else if host_mass <= 3.0 {
        0.5 * (3.0 - host_mass)
    } else {
        0.0
    }
}

/// Johnson et al. (2010) f ∝ M★ 10^(1.2[Fe/H]); provisional taper above 2 M☉.
pub fn giant_host_weight(host_mass: f64, feh: f64) -> f64 {
    let mass_term = if host_mass <= 2.0 { host_mass } else { (2.0 * (3.0 - host_mass)).max(0.0) };
    mass_term * pow(10.0, GIANT_METALLICITY_SLOPE * feh)
}

#[derive(Clone)]
struct Calibration {
    low: Vec<f64>,
    high: Vec<f64>,
    giant_rate: f64,
}

/// Weights under trial while `calibrate` runs (None: the stored calibration).
static TRIAL: std::sync::RwLock<Option<Calibration>> = std::sync::RwLock::new(None);

fn calibration() -> Calibration {
    if let Some(trial) = TRIAL.read().unwrap().as_ref() {
        return trial.clone();
    }
    static CALIBRATION: OnceLock<Calibration> = OnceLock::new();
    CALIBRATION
        .get_or_init(|| {
            let v: Value = serde_json::from_str(include_str!("../../../data/planet_calibration.json")).unwrap();
            let weights = |m: &str| v["period_weights"][m].as_array().unwrap().iter().map(|w| w.as_f64().unwrap()).collect();
            Calibration { low: weights("0.6"), high: weights("0.8"), giant_rate: v["giant_rate"].as_f64().unwrap() }
        })
        .clone()
}

/// The calibrated giant rate (per unit host weight).
pub fn giant_rate() -> f64 {
    calibration().giant_rate
}

// --- Occurrence calibration (Python `calibrate_planets.py`, ported in Phase 5c.6) ------

/// Fulton et al. (2021): 14.1 giants (30 ≤ M sin i ≤ 6000 M⊕) per 100 stars at 2–8 au.
const GIANT_TARGET: (f64, f64, f64) = (2.0, 8.0, 0.141);
/// Small-planet weight classes: (birth-mass range, F/G/K or M).
const SMALL_CLASSES: [((f64, f64), bool); 2] = [((0.075, 0.6), false), ((0.8, 1.4), true)];
const SURVEY_HOST_MASS: (f64, f64) = (0.8, 1.5);

fn period_bin(period: f64) -> usize {
    PERIOD_WEIGHT_EDGES.partition_point(|&e| e <= period).saturating_sub(1).min(PERIOD_WEIGHT_EDGES.len() - 2)
}

/// Target small planets per period bin for one host: the scaled SAG13 grid it is drawn from.
fn small_targets(host_mass: f64) -> Vec<f64> {
    let grid = small_grid();
    let mut targets = vec![0.0; PERIOD_WEIGHT_EDGES.len() - 1];
    for (&period, &total) in grid.periods.iter().zip(&grid.column_totals) {
        if period < small_period_limit(host_mass) {
            targets[period_bin(period)] += small_rate_scale(host_mass) * total;
        }
    }
    targets
}

/// Iterate the input weights until the planets that come out (after placement, sculpting, giant
/// clearing and companions) match the occurrence targets: small-planet weights by period on M
/// dwarfs and on F, G and K stars (companions included), one giant rate on 0.8–1.5 M☉ F, G and K
/// hosts. `hosts`: (seed, host, its system's members, host today), from seeds the benchmarks never use.
pub fn calibrate(hosts: &[(u64, Birth, Vec<Birth>, Star)], rounds: usize) -> Value {
    let bins = PERIOD_WEIGHT_EDGES.len() - 1;
    let mut trial = Calibration { low: vec![1.0; bins], high: vec![1.0; bins], giant_rate: 1.0 };
    let fgk = |k: Kind| matches!(k, Kind::F | Kind::G | Kind::K);
    let classes: Vec<Vec<&(u64, Birth, Vec<Birth>, Star)>> = SMALL_CLASSES
        .iter()
        .map(|&((lo, hi), want_fgk)| hosts.iter().filter(|h| (lo..hi).contains(&h.1.initial_mass) && if want_fgk { fgk(h.3.kind) } else { h.3.kind == Kind::M }).collect())
        .collect();
    let survey: Vec<_> = hosts.iter().filter(|h| (SURVEY_HOST_MASS.0..SURVEY_HOST_MASS.1).contains(&h.1.initial_mass) && fgk(h.3.kind)).collect();
    let mut history = Vec::new();
    for round in 0..rounds {
        for (class, members) in classes.iter().enumerate() {
            *TRIAL.write().unwrap() = Some(trial.clone());
            let (mut counts, mut targets) = (vec![0.0; bins], vec![0.0; bins]);
            for (seed, birth, system, star) in members {
                for (t, x) in targets.iter_mut().zip(small_targets(birth.initial_mass)) {
                    *t += x;
                }
                for p in planets_for_host(*seed, birth, system, star, None) {
                    if p.population == Population::Small {
                        counts[period_bin(p.period_days)] += 1.0;
                    }
                }
            }
            let weights = if class == 0 { &mut trial.low } else { &mut trial.high };
            for ((w, t), m) in weights.iter_mut().zip(&targets).zip(&counts) {
                if *t > 0.0 && *m > 0.0 {
                    *w *= t / m;
                }
            }
        }
        *TRIAL.write().unwrap() = Some(trial.clone());
        let (lo, hi, target) = GIANT_TARGET;
        let giants: f64 = survey
            .iter()
            .map(|(seed, birth, system, star)| {
                planets_for_host(*seed, birth, system, star, None)
                    .iter()
                    .filter(|p| p.population == Population::Giant && (lo..hi).contains(&p.semimajor_au) && (30.0..=6000.0).contains(&p.minimum_mass_earth()))
                    .count() as f64
            })
            .sum::<f64>()
            / survey.len() as f64;
        trial.giant_rate *= target / giants;
        history.push(serde_json::json!({"round": round, "giants_2_8_au": giants, "phase_4a_giants": giants, "giant_rate": trial.giant_rate}));
    }
    *TRIAL.write().unwrap() = None;
    serde_json::json!({
        "period_weights": {"0.6": trial.low, "0.8": trial.high},
        "giant_rate": trial.giant_rate,
        "survey_hosts": survey.len(),
        "microlensing_giants_2_8_au": 0.0,
        "class_hosts": {"0.6": classes[0].len(), "0.8": classes[1].len()},
        "history": history,
    })
}

fn weighted_columns(host_mass: f64) -> Vec<f64> {
    let grid = small_grid();
    let c = calibration();
    let t = (log(host_mass / CALIBRATION_MASSES.0) / log(CALIBRATION_MASSES.1 / CALIBRATION_MASSES.0)).clamp(0.0, 1.0);
    let weights: Vec<f64> = c.low.iter().zip(&c.high).map(|(a, b)| exp((1.0 - t) * log(*a) + t * log(*b))).collect();
    let scale = small_rate_scale(host_mass);
    let limit = small_period_limit(host_mass);
    grid.periods
        .iter()
        .zip(&grid.column_totals)
        .map(|(&period, &total)| {
            let index = PERIOD_WEIGHT_EDGES.partition_point(|&e| e <= period).saturating_sub(1).min(weights.len() - 1);
            if period < limit { scale * weights[index] * total } else { 0.0 }
        })
        .collect()
}

// --- Giant distribution --------------------------------------------------------------

pub fn giant_density(a_au: f64) -> f64 {
    let (beta, a0, gamma) = GIANT_SHAPE;
    pow(a_au, beta) * (1.0 - exp(-pow(a_au / a0, gamma)))
}

fn giant_a_table() -> &'static (Vec<f64>, Vec<f64>) {
    static TABLE: OnceLock<(Vec<f64>, Vec<f64>)> = OnceLock::new();
    TABLE.get_or_init(|| {
        let steps = 600;
        let (low, high) = (log(GIANT_A_RANGE.0), log(GIANT_A_RANGE.1));
        let edges: Vec<f64> = (0..=steps).map(|i| low + (high - low) * i as f64 / steps as f64).collect();
        let weights: Vec<f64> = edges.windows(2).map(|w| giant_density(exp((w[0] + w[1]) / 2.0)) * (w[1] - w[0])).collect();
        let total: f64 = weights.iter().sum();
        let mut running = 0.0;
        let cumulative = weights.iter().map(|w| {
            running += w;
            running / total
        }).collect();
        (edges, cumulative)
    })
}

fn sample_giant_a(u: f64) -> f64 {
    let (edges, cumulative) = giant_a_table();
    let index = cumulative.partition_point(|&c| c <= u).min(cumulative.len() - 1);
    let lower = if index > 0 { cumulative[index - 1] } else { 0.0 };
    let t = (u - lower) / (cumulative[index] - lower).max(1e-300);
    exp(edges[index] + t * (edges[index + 1] - edges[index]))
}

/// Flat in ln M from 30 to 900 M⊕, then dN/d ln M ∝ M⁻¹ to 6000 M⊕.
pub fn sample_giant_mass(u: f64) -> f64 {
    let (low, knee, high) = GIANT_MASS;
    let flat = log(knee / low);
    let tail = 1.0 - knee / high;
    let x = u * (flat + tail);
    if x < flat { low * exp(x) } else { knee / (1.0 - (x - flat)) }
}

// --- Binary constraints --------------------------------------------------------------

fn suppression(separation_au: f64) -> f64 {
    let points = SUPPRESSION_POINTS;
    if separation_au <= points[0].0 {
        return 0.0;
    }
    if separation_au >= points[2].0 {
        return 1.0;
    }
    for pair in points.windows(2) {
        let ((a0, s0), (a1, s1)) = (pair[0], pair[1]);
        if separation_au < a1 {
            return s0 + (s1 - s0) * log(separation_au / a0) / log(a1 / a0);
        }
    }
    1.0
}

/// Critical semimajor axis for a planet around one star (Holman & Wiegert 1999, Eq. 1).
pub fn holman_wiegert_s_type(binary_au: f64, eccentricity: f64, mu: f64) -> f64 {
    let mu = mu.clamp(0.1, 0.9);
    let e = eccentricity.min(0.8);
    let factor = 0.464 - 0.380 * mu - 0.631 * e + 0.586 * mu * e + 0.150 * e * e - 0.198 * mu * e * e;
    factor.max(0.0) * binary_au
}

/// Per component: (outer stable semimajor axis in au, companion separations in au).
pub fn stability_limits(members: &[Birth]) -> Vec<(f64, Vec<f64>)> {
    let masses: Vec<f64> = members.iter().map(|b| b.initial_mass).collect();
    let levels = star_subsystems(members);
    (0..members.len())
        .map(|c| {
            // Orbits containing this star, innermost first.
            let around: Vec<&(usize, usize, usize)> = levels.iter().rev().filter(|&&(lo, _, hi)| lo <= c && c < hi).collect();
            let Some(&&(lo, k, hi)) = around.first() else { return (f64::INFINITY, vec![]) };
            let orbit = members[k].orbit.as_ref().expect("companion orbit");
            let (own, other) = if c < k { (lo..k, k..hi) } else { (k..hi, lo..k) };
            let (own, other): (f64, f64) = (masses[own].iter().sum(), masses[other].iter().sum());
            let separations = around.iter().map(|&&(_, k, _)| members[k].orbit.as_ref().unwrap().semimajor_au).collect();
            (holman_wiegert_s_type(orbit.semimajor_au, orbit.eccentricity, other / (other + own)), separations)
        })
        .collect()
}

/// (first, count) of the stars component k orbits.
fn host_range(members: &[Birth], k: usize) -> (usize, usize) {
    members[k].orbit.as_ref().map_or((0, 0), |o| (o.host[0] as usize, o.host.len()))
}

/// Every orbit of the system as (lo, k, hi): stars [lo, k) and [k, hi) on member k's orbit,
/// outermost first (`gx_core::hierarchy`).
pub fn star_subsystems(members: &[Birth]) -> Vec<(usize, usize, usize)> {
    gx_core::hierarchy::subsystems(|k| host_range(members, k), members.len())
}

/// Moe & Kratter suppression for every companion of the host.
pub fn companion_suppression(separations: &[f64]) -> f64 {
    separations.iter().map(|&s| suppression(s)).product()
}

// --- Evolved hosts -------------------------------------------------------------------

/// Largest past radius (au) and current widening factor for an evolved host.
pub fn mass_loss_history(grid: &StellarGrid, birth: &Birth, star: &Star) -> (f64, f64) {
    let samples = 48;
    let latest = if star.kind == Kind::WhiteDwarf {
        birth.age_gyr.min(grid.pre_remnant_end_gyr(birth) * 0.9995)
    } else {
        birth.age_gyr
    };
    let mut largest: f64 = 0.0;
    for i in 1..=samples {
        let age = latest * pow(i as f64 / samples as f64, 0.25);
        let past = grid.evolve(&Birth { age_gyr: age, ..birth.clone() });
        if matches!(past.kind, Kind::WhiteDwarf | Kind::NeutronStar | Kind::BlackHole) {
            continue;
        }
        if let Some(radius) = past.radius() {
            largest = largest.max(radius / 215.032);
        }
    }
    (largest, birth.initial_mass / star.mass.max(1e-6))
}

// --- Generation ----------------------------------------------------------------------

pub fn host_key(seed: u64, host_id: &[i64]) -> [u8; 16] {
    key(seed, b"planets", host_id)
}

/// Whether companions suppressed this host's planet-forming disc (the first draw of its stream).
pub fn host_suppressed(seed: u64, host: &Birth, members: &[Birth]) -> bool {
    let (_, separations) = &stability_limits(members)[host.component as usize];
    Rng::from_key(host_key(seed, &host.id())).random() >= companion_suppression(separations)
}

pub fn mutual_hill_spacing(inner: (f64, f64), outer: (f64, f64), star_mass_earth: f64) -> f64 {
    let mass = (inner.0 + outer.0) / (3.0 * star_mass_earth);
    let hill = cbrt(mass) * (inner.1 + outer.1) / 2.0;
    (outer.1 - inner.1) / hill
}

fn sample_column(columns: &[f64], u: f64) -> usize {
    let total: f64 = columns.iter().sum();
    let mut running = 0.0;
    for (index, weight) in columns.iter().enumerate() {
        running += weight;
        if u * total < running {
            return index;
        }
    }
    columns.len() - 1
}

/// (radius, period, mass, semimajor axis)
type Small = (f64, f64, f64, f64);

fn compatible(candidate: Small, placed: &[Small], star_mass_earth: f64) -> bool {
    placed.iter().all(|&other| {
        let (inner, outer) = if candidate.1 <= other.1 { (candidate, other) } else { (other, candidate) };
        outer.1 / inner.1 >= MIN_PERIOD_RATIO && mutual_hill_spacing((inner.2, inner.3), (outer.2, outer.3), star_mass_earth) >= PRIMORDIAL_HILL_SPACING
    })
}

fn small_mass(radius: f64, rng: &mut Rng) -> f64 {
    let mean = mean_mass_for_radius(radius);
    let sigma = DISPERSION[regime(mean)] / SLOPES[regime(mean)];
    for _ in 0..8 {
        let mass = mean * exp(rng.gauss(0.0, sigma));
        if mass < GIANT_MIN_EARTH {
            return mass;
        }
    }
    mean.min(GIANT_MIN_EARTH * 0.999)
}

pub fn giant_radius(mass: f64, rng: &mut Rng) -> f64 {
    mean_radius(mass) * exp(rng.gauss(0.0, DISPERSION[regime(mass)]))
}

/// The host's inner small planets, ordered outward. Draws too close to a placed planet are
/// redrawn; only planets that find no room after 24 attempts are dropped.
pub fn draw_small(rng: &mut Rng, host_mass: f64) -> Vec<Small> {
    let columns = weighted_columns(host_mass);
    let expected: f64 = columns.iter().sum();
    if expected <= 0.0 {
        return vec![];
    }
    let fraction = system_fraction(host_mass).min(expected);
    if rng.random() >= fraction {
        return vec![];
    }
    let count = 1 + rng.poisson(expected / fraction - 1.0);
    let grid = small_grid();
    let star_mass_earth = host_mass * EARTH_PER_SUN;
    let shared = rng.gauss(0.0, 1.0);
    let mut placed: Vec<Small> = Vec::new();
    for _ in 0..count {
        let z = sqrt(SIZE_CORRELATION) * shared + sqrt(1.0 - SIZE_CORRELATION) * rng.gauss(0.0, 1.0);
        let size_u = normal_cdf(z);
        for _ in 0..MAX_PLACEMENT_ATTEMPTS {
            let j = sample_column(&columns, rng.random());
            let period = exp(log(grid.periods[j]) + (rng.random() - 0.5) * grid.d_ln_p);
            let i = grid.column_cumulative[j].partition_point(|&c| c <= size_u).min(GRID_RADIUS_BINS - 1);
            let radius = exp(log(grid.radii[i]) + (rng.random() - 0.5) * grid.d_ln_r);
            let mass = small_mass(radius, rng);
            let candidate = (radius, period, mass, cbrt(host_mass * (period / DAYS_PER_YEAR) * (period / DAYS_PER_YEAR)));
            if compatible(candidate, &placed, star_mass_earth) {
                placed.push(candidate);
                break;
            }
        }
    }
    placed.sort_by(|a, b| a.1.total_cmp(&b.1));
    // Outer-larger tendency: swap an adjacent pair's sizes when the result still fits.
    for i in 0..placed.len().saturating_sub(1) {
        let (inner, outer) = (placed[i], placed[i + 1]);
        if inner.0 > outer.0 && rng.random() < OUTER_LARGER_SWAP {
            let swapped_inner = (outer.0, inner.1, outer.2, inner.3);
            let swapped_outer = (inner.0, outer.1, inner.2, outer.3);
            let others: Vec<Small> = placed[..i].iter().chain(&placed[i + 2..]).copied().collect();
            let mut with_outer = others.clone();
            with_outer.push(swapped_outer);
            if compatible(swapped_inner, &with_outer, star_mass_earth) && compatible(swapped_outer, &others, star_mass_earth) {
                placed[i] = swapped_inner;
                placed[i + 1] = swapped_outer;
            }
        }
    }
    placed
}

/// Phase 5c.6 stage 1: tightly packed primordial small planets go unstable on the Pu & Wu (2015)
/// timescale (scaled by (μ/2×10⁻⁵)^{1/12} and lowered by their eccentricity and inclination spread);
/// at each instability the closest pair collides (Safronov number Θ < 1) or the lighter planet is
/// ejected (Θ ≥ 1), and the survivors are stirred to σ_e = √Θ (velocities at escape speed),
/// σ_i = σ_e/2. Returns the survivors with their eccentricity and inclination (radians) scales, and
/// whether any instability happened.
fn sculpt_small(planets: &[Small], host_mass: f64, age_gyr: f64, rng: &mut Rng) -> (Vec<(Small, f64, f64)>, bool) {
    let star = host_mass * EARTH_PER_SUN;
    let theta = |p: &Small| p.2 / star * p.3 * EARTH_RADII_PER_AU / p.0;
    let mut state: Vec<(Small, f64, f64)> = planets.iter().map(|&p| (p, SMALL_ECCENTRICITY_SIGMA, MUTUAL_INCLINATION_SIGMA_DEG.to_radians())).collect();
    let (mut t_yr, age_yr, mut hot) = (0.0, age_gyr * 1e9, false);
    for _ in 0..30 {
        let n = state.len();
        if n < 2 {
            break;
        }
        let spacing: Vec<f64> = state.windows(2).map(|w| mutual_hill_spacing((w[0].0.2, w[0].0.3), (w[1].0.2, w[1].0.3), star)).collect();
        let (closest, k_min) = spacing.iter().enumerate().fold((0, f64::INFINITY), |acc, (i, &k)| if k < acc.1 { (i, k) } else { acc });
        let inner_period_yr = state[0].0.1 / DAYS_PER_YEAR;
        let wait_orbits = if n == 2 {
            if k_min >= HILL_STABLE_SPACING { break } else { 1.0 }
        } else {
            let mean = spacing.iter().sum::<f64>() / spacing.len() as f64;
            let spread = sqrt(spacing.iter().map(|k| (k - mean) * (k - mean)).sum::<f64>() / spacing.len() as f64);
            let mu = state.iter().map(|p| p.0.2).sum::<f64>() / n as f64 / star;
            let e_hill = state.windows(2).map(|w| cbrt((w[0].0.2 + w[1].0.2) / (3.0 * star))).sum::<f64>() / (n - 1) as f64;
            let rms = |f: fn(&(Small, f64, f64)) -> f64| sqrt(state.iter().map(|p| f(p) * f(p)).sum::<f64>() / n as f64);
            let k_eff = (mean - 0.5 * spread) * pow(mu / PU_WU_MU, 1.0 / 12.0) - 0.4 * rms(|p| p.1) / e_hill - rms(|p| p.2) / (4.0 * e_hill);
            // Survival s(τ) = 1 − exp(−y²), y = 0.5 K − 0.6 − 0.35 log τ; s = 0 once K < 1.2 + 0.7 log τ.
            let y = sqrt(-log(1.0 - rng.random()));
            let log_tau = ((0.5 * k_eff - 0.6 - y) / 0.35).min((k_eff - 1.2) / 0.7).max(0.0);
            pow(10.0, log_tau)
        };
        let t_event = t_yr + wait_orbits * inner_period_yr;
        if t_event > age_yr {
            break;
        }
        t_yr = t_event;
        hot = true;
        let (i, j) = (closest, closest + 1);
        let (p, q) = (state[i].0, state[j].0);
        let (big, small) = if p.2 >= q.2 { (p, q) } else { (q, p) };
        let survivor = if theta(&big) < 1.0 {
            // Collision: masses add, orbital angular momentum is kept.
            let mass = p.2 + q.2;
            let a = pow((p.2 * sqrt(p.3) + q.2 * sqrt(q.3)) / mass, 2.0);
            let radius = mean_radius(mass).min(SMALL_RADIUS.1);
            (radius, DAYS_PER_YEAR * sqrt(a * a * a / host_mass), mass, a)
        } else {
            // Ejection of the lighter planet: the survivor carries the pair's orbital energy.
            let a = 1.0 / (1.0 / big.3 + small.2 / big.2 / small.3);
            (big.0, DAYS_PER_YEAR * sqrt(a * a * a / host_mass), big.2, a)
        };
        state.remove(j);
        state[i].0 = survivor;
        state.sort_by(|x, y| x.0.3.total_cmp(&y.0.3));
        for planet in &mut state {
            let stirred = sqrt(theta(&planet.0)).min(STIRRED_SIGMA_CAP);
            planet.1 = planet.1.max(stirred);
            planet.2 = planet.2.max(stirred / 2.0);
        }
    }
    (state, hot)
}

/// A giant-planet instability in one host (Phase 5c.6 stage 2).
#[derive(Clone, Debug, PartialEq)]
pub struct Scatter {
    pub time_myr: f64,
    /// Mass of the planet thrown out, if one was (else the pair collided).
    pub ejected_mass_earth: Option<f64>,
    /// The survivor became a hot Jupiter by high-eccentricity migration.
    pub hot_jupiter: bool,
}

/// Petrovich (2015): an adjacent giant pair is unstable when a_out(1 − e_out)/a_in(1 + e_in) falls
/// below 2.4 max(μ)^{1/3} (a_out/a_in)^{1/2} + 1.15.
fn petrovich_unstable(inner: &Draft, outer: &Draft, star_mass_earth: f64) -> bool {
    let ratio = outer.a * (1.0 - outer.e) / (inner.a * (1.0 + inner.e));
    let mu = (inner.mass.max(outer.mass) / star_mass_earth).max(0.0);
    ratio < 2.4 * cbrt(mu) * sqrt(outer.a / inner.a) + 1.15
}

/// Giants scatter until the configuration outlives the system: each adjacent pair's instability time
/// comes from Obertas et al. (2017); a two-giant system only goes unstable if Petrovich says so.
/// Θ ≥ 1 throws the lighter giant out (the survivor keeps the pair's orbital energy, eccentricity
/// Rayleigh 0.3); Θ < 1 merges them.
fn sculpt_giants(mut giants: Vec<Draft>, host_mass: f64, age_gyr: f64, stellar_radius_au: f64, rng: &mut Rng) -> (Vec<Draft>, Vec<Scatter>) {
    let star = host_mass * EARTH_PER_SUN;
    let mut events = Vec::new();
    let age_yr = age_gyr * 1e9;
    let mut clock_yr: f64 = 0.0;
    for _ in 0..20 {
        giants.sort_by(|x, y| x.a.total_cmp(&y.a));
        let n = giants.len();
        if n < 2 {
            break;
        }
        let mut next: Option<(f64, usize)> = None;
        for i in 0..n - 1 {
            let (p, q) = (&giants[i], &giants[i + 1]);
            let unstable = petrovich_unstable(p, q, star);
            if !unstable && n == 2 {
                continue;
            }
            let k = mutual_hill_spacing((p.mass, p.a), (q.mass, q.a), star).max(0.0);
            let mu = (p.mass + q.mass) / 2.0 / star;
            let log_t = (OBERTAS.0 * k * pow(mu / OBERTAS.2, 1.0 / 12.0) + OBERTAS.1).max(0.0);
            let t = clock_yr + p.period / DAYS_PER_YEAR * pow(10.0, if unstable { log_t.min(6.0) } else { log_t });
            if next.is_none_or(|x| t < x.0) {
                next = Some((t, i));
            }
        }
        let Some((t, i)) = next.filter(|x| x.0 <= age_yr) else { break };
        clock_yr = t;
        let (p, q) = (giants[i], giants[i + 1]);
        let (big, small) = if p.mass >= q.mass { (p, q) } else { (q, p) };
        let theta = big.mass / star * big.a * EARTH_RADII_PER_AU / big.radius;
        let mut event = Scatter { time_myr: t / 1e6, ejected_mass_earth: None, hot_jupiter: false };
        let mut survivor = big;
        if theta >= 1.0 {
            event.ejected_mass_earth = Some(small.mass);
            survivor.a = 1.0 / (1.0 / big.a + small.mass / big.mass / small.a);
            survivor.e = (SCATTERED_SIGMA * sqrt(-2.0 * log(1.0 - rng.random()))).min(0.999);
            survivor.inclination_sigma = (survivor.e / 2.0).to_degrees();
            let pericentre = survivor.a * (1.0 - survivor.e);
            if pericentre < HEM_PERICENTRE_AU && pericentre > 2.0 * stellar_radius_au {
                // Tides circularise it at fixed angular momentum: a hot Jupiter.
                survivor.a *= 1.0 - survivor.e * survivor.e;
                survivor.e = 0.0;
                survivor.hem = true;
                event.hot_jupiter = true;
            }
        } else {
            let mass = p.mass + q.mass;
            survivor.a = pow((p.mass * sqrt(p.a) + q.mass * sqrt(q.a)) / mass, 2.0);
            survivor.mass = mass;
            survivor.e = SMALL_ECCENTRICITY_SIGMA;
        }
        survivor.period = DAYS_PER_YEAR * sqrt(survivor.a * survivor.a * survivor.a / host_mass);
        giants.remove(i + 1);
        giants[i] = survivor;
        if survivor.a * (1.0 - survivor.e) <= 2.0 * stellar_radius_au {
            giants.remove(i); // tidally disrupted
        }
        events.push(event);
    }
    (giants, events)
}

/// Kozai cycles from a stellar companion (Fabrycky & Tremaine 2007) on the innermost giant: with an
/// isotropic mutual inclination the peak eccentricity is √(1 − 5/3 cos² i); they run if the Kozai
/// time (2/3π) P_out²/P_in (equal-mass companion on a circular orbit, provisional) is shorter than
/// both the age and the giant's relativistic precession time, and no other giant lies within a
/// factor 5 in orbit (which would quench them). A peak pericentre inside 0.05 au makes a hot Jupiter.
fn kozai_migration(giants: &mut [Draft], scatters: &mut Vec<Scatter>, separations: &[f64], host_mass: f64, age_gyr: f64, stellar_radius_au: f64, rng: &mut Rng) {
    let Some(&companion) = separations.iter().min_by(|a, b| a.total_cmp(b)) else { return };
    let Some(i) = (0..giants.len()).min_by(|&x, &y| giants[x].a.total_cmp(&giants[y].a)) else { return };
    let g = giants[i];
    if g.hem || giants.iter().any(|o| o.a != g.a && o.a < 5.0 * g.a) || companion < 3.0 * g.a {
        return;
    }
    let cos_i = 2.0 * rng.random() - 1.0;
    let squared = 1.0 - 5.0 / 3.0 * cos_i * cos_i;
    if squared <= 0.0 {
        return;
    }
    let e_max = sqrt(squared);
    let p_in = sqrt(g.a * g.a * g.a / host_mass);
    let p_out = sqrt(companion * companion * companion / (2.0 * host_mass));
    let kozai_yr = 2.0 / (3.0 * PI) * p_out * p_out / p_in;
    // GR precession period ≈ P_in a c² / (3 G M) with c² a/(G M) = 1.01×10⁸ a/M (au, M☉).
    let gr_yr = p_in * 1.01e8 * g.a / host_mass / 3.0;
    let pericentre = g.a * (1.0 - e_max);
    if kozai_yr < age_gyr * 1e9 && kozai_yr < gr_yr && pericentre < HEM_PERICENTRE_AU && pericentre > 2.0 * stellar_radius_au {
        let giant = &mut giants[i];
        giant.a *= 1.0 - e_max * e_max;
        giant.e = 0.0;
        giant.hem = true;
        giant.period = DAYS_PER_YEAR * sqrt(giant.a * giant.a * giant.a / host_mass);
        scatters.push(Scatter { time_myr: kozai_yr / 1e6, ejected_mass_earth: None, hot_jupiter: true });
    }
}

/// Fabrycky & Tremaine (2007): a stellar companion drives Kozai cycles on a giant born near 1 au if
/// t_K ≈ (2/3π) P_out²/P_in (equal-mass companion, circular orbit; provisional) is shorter than the age.
fn kozai_companion(separations: &[f64], host_mass: f64, age_gyr: f64) -> bool {
    separations.iter().any(|&a| {
        let p_in = sqrt(1.0 / host_mass);
        let p_out = sqrt(a * a * a / (2.0 * host_mass));
        2.0 / (3.0 * PI) * p_out * p_out / p_in < age_gyr * 1e9
    })
}

/// Giants form in groups (Phase 5c.6 option 1): a disc either makes giants or not, and one that does
/// makes on average 3, spaced 3.5–6 mutual Hill radii apart, the compact starting conditions of
/// scattering simulations (Jurić & Tremaine 2008; Chatterjee et al. 2008; provisional). The
/// calibrated rate is the expected number of primordial giants per star; the first giant of a group
/// takes its orbit from the Fulton et al. (2021) shape and each next one sits on a random side.
pub fn draw_giant_group(rng: &mut Rng, host_mass: f64, feh: f64) -> Vec<(f64, f64)> {
    let rate = calibration().giant_rate * giant_host_weight(host_mass, feh);
    let size = rate.max(GIANT_GROUP_MEAN);
    if rate <= 0.0 || rng.random() >= rate / size {
        return vec![];
    }
    let count = 1 + rng.poisson(size - 1.0);
    let star = host_mass * EARTH_PER_SUN;
    // Giants form outside the hot-Jupiter zone; hot Jupiters come from high-eccentricity migration.
    let mut anchor = sample_giant_a(rng.random());
    for _ in 0..16 {
        if anchor >= PRIMORDIAL_GIANT_MIN_AU {
            break;
        }
        anchor = sample_giant_a(rng.random());
    }
    let mut group = vec![(sample_giant_mass(rng.random()), anchor.max(PRIMORDIAL_GIANT_MIN_AU))];
    for _ in 1..count {
        let mass = sample_giant_mass(rng.random());
        let spacing = rng.uniform(GIANT_GROUP_SPACING.0, GIANT_GROUP_SPACING.1);
        let outward = rng.random() < 0.5;
        let (inner, outer) = (group[0], group[group.len() - 1]);
        let (from, sign) = if outward { (outer, 1.0) } else { (inner, -1.0) };
        let half = spacing * cbrt((from.0 + mass) / (3.0 * star)) / 2.0;
        let a = if sign > 0.0 { from.1 * (1.0 + half) / (1.0 - half) } else { from.1 * (1.0 - half) / (1.0 + half) };
        if half >= 1.0 || !(PRIMORDIAL_GIANT_MIN_AU..GIANT_A_RANGE.1).contains(&a) {
            continue;
        }
        if outward { group.push((mass, a)) } else { group.insert(0, (mass, a)) }
    }
    group
}

pub fn draw_giants(rng: &mut Rng, host_mass: f64, feh: f64) -> Vec<(f64, f64)> {
    let rate = calibration().giant_rate * giant_host_weight(host_mass, feh);
    (0..rng.poisson(rate))
        .map(|_| {
            let a = sample_giant_a(rng.random());
            (sample_giant_mass(rng.random()), a)
        })
        .collect()
}

/// Between the small-planet limit and 10 formation snow lines (2.7 au M★/M☉), M-dwarf giants come
/// from the microlensing function in `outer`; between 0.6 and 0.8 M☉ a 4a giant there is kept with
/// probability m_to_fgk(M★).
pub fn microlensing_range_au(host_mass: f64) -> (f64, f64) {
    let p = small_period_limit(host_mass) / DAYS_PER_YEAR;
    (cbrt(host_mass * p * p), MICROLENSING_OUTER_SNOW * 2.7 * host_mass)
}

fn keep_rv_giants(seed: u64, host: &Birth, giants: Vec<(f64, f64)>) -> Vec<(f64, f64)> {
    let keep = m_to_fgk(host.initial_mass);
    if keep >= 1.0 {
        return giants;
    }
    let (low, high) = microlensing_range_au(host.initial_mass);
    let mut rng = Rng::from_key(subkey(&host_key(seed, &host.id()), b"rv giants", &[]));
    giants.into_iter().filter(|&(_, a)| !(low <= a && a < high) || rng.random() < keep).collect()
}

#[derive(Clone, Copy, Debug)]
struct Draft {
    giant: bool,
    /// Scale of its inclination offset from the system plane (degrees).
    inclination_sigma: f64,
    /// A hot Jupiter made by high-eccentricity migration after scattering.
    hem: bool,
    mass: f64,
    radius: f64,
    a: f64,
    period: f64,
    e: f64,
}

fn crosses(x: &Draft, y: &Draft) -> bool {
    let (first, second) = if x.a <= y.a { (x, y) } else { (y, x) };
    first.a * (1.0 + first.e) >= second.a * (1.0 - second.e)
}


/// Equilibrium temperature in kelvin (provisional single Bond albedo 0.3).
pub fn equilibrium_temperature(star: &Star, a_au: f64) -> Option<f64> {
    let luminosity = star.luminosity.filter(|l| *l != 0.0 && l.is_finite())?;
    if a_au <= 0.0 {
        return None;
    }
    Some(278.6 * pow(luminosity, 0.25) * pow(a_au, -0.5) * pow(0.7, 0.25))
}

/// Planets for one stellar component, ordered outward. `members` are all components of the host's
/// system; `star` is the host today.
/// With `grid` None, evolved hosts keep their birth-frame orbits (no engulfment or widening).
pub fn planets_for_host(seed: u64, host: &Birth, members: &[Birth], star: &Star, grid: Option<&StellarGrid>) -> Vec<Planet> {
    planets_and_scatters(seed, host, members, star, grid).0
}

/// The host's planets and the giant instabilities that shaped them.
pub fn planets_and_scatters(seed: u64, host: &Birth, members: &[Birth], star: &Star, grid: Option<&StellarGrid>) -> (Vec<Planet>, Vec<Scatter>) {
    if no_planet_kind(star.kind) || host.initial_mass < 0.075 {
        return (vec![], vec![]);
    }
    let host_id = host.id();
    let key = host_key(seed, &host_id);
    let mut rng = Rng::from_key(key);
    let host_mass = host.initial_mass;
    let star_mass_earth = host_mass * EARTH_PER_SUN;
    let limits = stability_limits(members);
    let (outer_limit, separations) = &limits[host.component as usize];
    let suppressed = rng.random() >= companion_suppression(separations);
    let small = draw_small(&mut rng, host_mass);
    let giants = keep_rv_giants(seed, host, draw_giant_group(&mut rng, host_mass, host.feh));
    if suppressed {
        return (vec![], vec![]);
    }
    let mut kept: Vec<Draft> = Vec::new();
    // Phase 5c.6 stage 1: the primordial small planets are sculpted by their own instabilities.
    let mut sculpt_rng = Rng::from_key(subkey(&key, b"sculpt", &[]));
    let (small, _hot) = sculpt_small(&small, host_mass, host.age_gyr, &mut sculpt_rng);
    let mut axes: Vec<f64> = small.iter().map(|s| s.0.3).collect();
    axes.sort_by(f64::total_cmp);
    let stellar_radius_au = (if evolved_kind(star.kind) { pow(host_mass, 0.8) } else { star.radius().unwrap_or(1.0) }) / 215.032;
    for &((radius, period, mass, a), sigma_e, sigma_i) in &small {
        let u = rng.random();
        // Tides keep the closest planets circular.
        let sigma = if period < TIDAL_CIRCULAR_DAYS { SMALL_ECCENTRICITY_SIGMA.min(sigma_e) } else { sigma_e };
        let mut cap = SINGLE_ECCENTRICITY_CAP.min(1.0 - MIN_PERICENTRE_STELLAR_RADII * stellar_radius_au / a);
        for &b in axes.iter().filter(|&&b| b != a) {
            cap = cap.min(0.9 * (b - a).abs() / (a + b));
        }
        let e = (sigma * sqrt(-2.0 * log(1.0 - u))).min(cap).max(0.0);
        kept.push(Draft { giant: false, inclination_sigma: sigma_i.to_degrees(), hem: false, mass, radius, a, period, e });
    }
    // Phase 5c.6 stage 2: giants form nearly circular and at least Hill-stable apart, then scatter.
    let mut giants = giants;
    giants.sort_by(|x, y| x.1.total_cmp(&y.1));
    let mut primordial: Vec<Draft> = Vec::new();
    for (mass, a) in giants {
        let period = DAYS_PER_YEAR * sqrt(a * a * a / host_mass);
        let e = (SMALL_ECCENTRICITY_SIGMA * sqrt(-2.0 * log(1.0 - rng.random()))).min(0.3);
        let draft = Draft { giant: true, inclination_sigma: MUTUAL_INCLINATION_SIGMA_DEG, hem: false, mass, radius: giant_radius(mass, &mut rng), a, period, e };
        let fits = primordial.iter().all(|o| {
            let (inner, outer) = if o.a <= draft.a { (o, &draft) } else { (&draft, o) };
            mutual_hill_spacing((inner.mass, inner.a), (outer.mass, outer.a), star_mass_earth) >= HILL_STABLE_SPACING && !crosses(inner, outer)
        });
        if fits {
            primordial.push(draft);
        }
    }
    let mut scatter_rng = Rng::from_key(subkey(&key, b"giant scattering", &[]));
    let (mut giants_kept, mut scatters) = sculpt_giants(primordial.clone(), host_mass, host.age_gyr, stellar_radius_au, &mut scatter_rng);
    let mut kozai_rng = Rng::from_key(subkey(&key, b"kozai", &[]));
    kozai_migration(&mut giants_kept, &mut scatters, separations, host_mass, host.age_gyr, stellar_radius_au, &mut kozai_rng);
    // Small planets: none form near a giant's birth orbit; those its final orbit reaches are lost;
    // the rest feel the secular pull of eccentric outer giants (forced e ≈ 5/4 (a/a_g) e_g/(1 − e_g²)).
    let clear = |planet: &Draft, giant: &Draft| {
        let (inner, outer) = if planet.a <= giant.a { (planet, giant) } else { (giant, planet) };
        mutual_hill_spacing((inner.mass, inner.a), (outer.mass, outer.a), star_mass_earth) < GIANT_CLEARANCE_HILL || crosses(planet, giant)
    };
    let mut final_: Vec<Draft> = giants_kept.clone();
    for planet in kept.iter().filter(|p| !p.giant) {
        if primordial.iter().chain(&giants_kept).any(|g| clear(planet, g)) {
            continue;
        }
        let mut planet = *planet;
        for g in giants_kept.iter().filter(|g| g.a > planet.a) {
            let forced = 1.25 * planet.a / g.a * g.e / (1.0 - g.e * g.e);
            planet.e = sqrt(planet.e * planet.e + forced * forced).min(SINGLE_ECCENTRICITY_CAP);
            planet.inclination_sigma = planet.inclination_sigma.max((forced / 2.0).to_degrees());
        }
        final_.push(planet);
    }
    final_.sort_by(|x, y| x.a.total_cmp(&y.a));

    // Hot-Jupiter neighbours (Phase 5c.6 stage 3): high-eccentricity migration clears planets inside
    // 50 days. It happens to giants scattered inward, and to hot Jupiters whose system had a giant
    // instability or a stellar companion able to drive Kozai cycles; the rest arrived by disc
    // migration and keep their neighbours.
    if final_.iter().any(|p| p.giant && p.period < HOT_JUPITER_DAYS) {
        let driven = final_.iter().any(|p| p.hem) || !scatters.is_empty() || kozai_companion(separations, host_mass, host.age_gyr);
        if driven {
            final_.retain(|p| (p.giant && p.period < HOT_JUPITER_DAYS) || p.period >= LONELY_WITHIN_DAYS);
        }
    }
    // Binary stability ceiling (Holman & Wiegert) on apocentre.
    if outer_limit.is_finite() {
        final_.retain(|p| p.a * (1.0 + p.e) <= *outer_limit);
    }
    // Evolved hosts: engulfment inside the largest past radius, then adiabatic widening.
    if let Some(grid) = grid.filter(|_| evolved_kind(star.kind) && !final_.is_empty()) {
        let (largest, widening) = mass_loss_history(grid, host, star);
        final_.retain(|p| p.a * (1.0 - p.e) > 2.0 * largest);
        for p in &mut final_ {
            p.a *= widening;
            p.period = 0.0;
        }
    }
    let current_mass = if evolved_kind(star.kind) { star.mass.max(1e-6) } else { host_mass };
    let inclination = acos(1.0 - 2.0 * rng.random()) * 180.0 / PI;
    final_.sort_by(|x, y| x.a.total_cmp(&y.a));
    let planets = final_
        .iter()
        .enumerate()
        .map(|(index, p)| {
            let offset = rng.gauss(0.0, p.inclination_sigma);
            Planet {
                host_id: host_id.clone(),
                index,
                population: if p.giant { Population::Giant } else { Population::Small },
                mass_earth: p.mass,
                radius_earth: p.radius,
                semimajor_au: p.a,
                period_days: DAYS_PER_YEAR * sqrt(p.a * p.a * p.a / current_mass),
                eccentricity: p.e,
                inclination_deg: inclination + offset,
                equilibrium_k: equilibrium_temperature(star, p.a),
            }
        })
        .collect();
    (planets, scatters)
}

/// Short plain-language class (postcards, system view). Beyond the formation snow line, planets
/// below giant mass are labelled icy (a game label).
pub fn describe(planet: &Planet, snow_au: Option<f64>) -> String {
    let climate = match planet.equilibrium_k {
        None => "unknown",
        Some(t) if t > 1000.0 => "scorching",
        Some(t) if t > 500.0 => "hot",
        Some(t) if t > 320.0 => "warm",
        Some(t) if t >= 200.0 => "temperate",
        Some(_) => "cold",
    };
    let icy = snow_au.is_some_and(|s| planet.semimajor_au > s) && planet.population != Population::Giant;
    let size = if planet.population == Population::Giant {
        if planet.mass_earth >= 0.3 * EARTH_PER_JUPITER { "gas giant" } else { "sub-Saturn" }
    } else if planet.radius_earth < 1.5 {
        if icy { "icy world" } else { "rocky planet" }
    } else if planet.radius_earth < 4.0 {
        if icy { "icy sub-Neptune" } else { "sub-Neptune" }
    } else if icy {
        "ice giant"
    } else {
        "Neptune-like planet"
    };
    format!("{climate} {size}")
}
