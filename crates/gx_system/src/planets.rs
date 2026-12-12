//! Planetary systems from completeness-corrected occurrence rates (Python `planets.py`, Phase 4a,
//! planet model 3). Planets are a separate stream keyed by the galaxy seed and the host's ID and
//! never change the stars. Sources and provisional choices: specs/phase-4a-planets.md.

use gx_core::Rng;
use gx_core::rng::{key, normal_cdf, subkey};
use gx_galaxy::Birth;
use gx_galaxy::stellar::{Kind, Star, StellarGrid};
use libm::{acos, cbrt, cos, exp, log, pow, sin, sqrt};
use serde_json::Value;
use std::f64::consts::PI;
use std::sync::OnceLock;

pub const PLANET_MODEL_VERSION: u32 = 8;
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
/// Primordial eccentricity of gap-opening gas giants in protoplanetary discs (Papaloizou et al.
/// 2001; Dunhill et al. 2013; Duffell & Chiang 2015).
const GIANT_PRIMORDIAL_ECCENTRICITY_SIGMA: f64 = 0.055;
/// Intra-system giant mass correlation from shared protoplanetary disc mass budget (Mordasini et
/// al. 2012; Bryan et al. 2016; Weiss et al. 2018).
const GIANT_MASS_CORRELATION: f64 = 0.75;
const SINGLE_ECCENTRICITY_CAP: f64 = 0.8;
const MIN_PERICENTRE_STELLAR_RADII: f64 = 2.0;
const TIDAL_CIRCULAR_DAYS: f64 = 10.0;
/// Pu & Wu (2015) calibration mass ratio, and the Earth radii in an au.
const PU_WU_MU: f64 = 2e-5;
const EARTH_RADII_PER_AU: f64 = 23_481.0;
/// Giant scattering (Phase 5c.6 stage 2): Obertas et al. (2017) instability time
/// log10(t/P_in) = b K (μ/μ₀)^{1/12} + c (b = 1.086, c = −1.881, μ₀ = 3.0035×10⁻⁶); scattered
/// survivors' eccentricities Rayleigh σ = 0.3 (Jurić & Tremaine 2008); high-eccentricity
/// survivors circularise by Hut (1981) tides or disrupt at the Guillochon et al. (2011) Roche limit.
const OBERTAS: (f64, f64, f64) = (1.086, -1.881, 3.0035e-6);
const SCATTERED_SIGMA: f64 = 0.3;
const GIANT_GROUP_MEAN: f64 = 3.0;
/// Primordial giants form outside the 10-day hot-Jupiter period zone (Phase 5c.6): hot Jupiters
/// are made by scattering, Kozai cycles, or secular chaos.
fn primordial_giant_min_au(host_mass: f64) -> f64 {
    let p_yr = HOT_JUPITER_DAYS / DAYS_PER_YEAR;
    cbrt(host_mass * p_yr * p_yr)
}
const GIANT_GROUP_SPACING: (f64, f64) = (3.5, 6.0);
/// Stirred eccentricities stay below this (provisional).
const STIRRED_SIGMA_CAP: f64 = 0.3;
const HOT_JUPITER_DAYS: f64 = 10.0;
const LONELY_WITHIN_DAYS: f64 = 50.0;
const MUTUAL_INCLINATION_SIGMA_DEG: f64 = 1.5;
const OUTER_LARGER_SWAP: f64 = 0.3;

// Giants: Fulton et al. (2021) Eq. 5 shape in d ln a, with turnover scaled phenomenologically
// by host mass as a_0(M★) = 3.6 * (M★/M☉)^δ au (approximating evolving snow lines in
// Kennedy & Kenyon 2008 and Mulders et al. 2015).
const GIANT_SHAPE: (f64, f64, f64) = (-0.86, 3.6, 1.59);
const GIANT_SNOW_SLOPE: f64 = 0.5;
pub const GIANT_A_RANGE: (f64, f64) = (0.03, 32.0);
/// Radial bins (au) for reconciling scattered Phase 4a giants beyond 32 au against the extrapolated
/// Phase 4b wide-giant budget.
pub const WIDE_RADIAL_EDGES: [f64; 5] = [32.0, 56.0, 100.0, 175.0, 300.0];
/// Mass split (2 M_J in Earth masses) separating lower-mass giants from SHINE-class massive giants
/// during wide-giant budget reconciliation.
pub const WIDE_MASS_SPLIT_EARTH: f64 = 2.0 * EARTH_PER_JUPITER;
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
    present_giant_rate: f64,
    wide_residual: [[f64; 4]; 2],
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
            let giant_rate = v["giant_rate"].as_f64().unwrap();
            let present_giant_rate = v["present_giant_rate"].as_f64().unwrap_or(0.6061297982228616);
            let wide_residual = v
                .get("wide_residual")
                .and_then(|w| w.as_array())
                .filter(|rows| rows.len() == 2)
                .map(|rows| {
                    let mut out = [[1.0; 4]; 2];
                    for (m, row) in rows.iter().enumerate() {
                        if let Some(cols) = row.as_array().filter(|c| c.len() == 4) {
                            for (r, val) in cols.iter().enumerate() {
                                out[m][r] = val.as_f64().unwrap_or(1.0).clamp(0.0, 1.0);
                            }
                        }
                    }
                    out
                })
                .unwrap_or([[1.0; 4]; 2]);
            Calibration { low: weights("0.6"), high: weights("0.8"), giant_rate, present_giant_rate, wide_residual }
        })
        .clone()
}

/// The calibrated primordial giant rate (per unit host weight, before scattering).
pub fn giant_rate() -> f64 {
    calibration().giant_rate
}

/// The present-day giant rate (per unit host weight) matching Fulton's 2–8 au occurrence without
/// scattering, for unscattered outer/circumbinary draws so they stay continuous at 32 au.
pub fn present_giant_rate() -> f64 {
    calibration().present_giant_rate
}

/// Residual wide-giant fraction `clamp(1 - N_scattered / N_target, 0, 1)` by
/// `[mass_bin (<2 M_J, >=2 M_J)][radial_bin in WIDE_RADIAL_EDGES]` for circumstellar hosts,
/// subtracting Phase 4a giants scattered beyond 32 au from the extrapolated Phase 4b budget.
pub fn wide_residual() -> [[f64; 4]; 2] {
    calibration().wide_residual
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
/// hosts, and the 32–300 au residual wide-giant fractions over `wide_hosts` (or `hosts` if empty).
/// `hosts`: (seed, host, its system's members, host today), from seeds the benchmarks never use.
pub fn calibrate(hosts: &[(u64, Birth, Vec<Birth>, Star)], wide_hosts: &[(u64, Birth, Vec<Birth>, Star)], rounds: usize) -> Value {
    let bins = PERIOD_WEIGHT_EDGES.len() - 1;
    let mut trial = Calibration { low: vec![1.0; bins], high: vec![1.0; bins], giant_rate: 1.0, present_giant_rate: 0.6, wide_residual: [[1.0; 4]; 2] };
    let fgk = |k: Kind| matches!(k, Kind::F | Kind::G | Kind::K);
    let classes: Vec<Vec<&(u64, Birth, Vec<Birth>, Star)>> = SMALL_CLASSES
        .iter()
        .map(|&((lo, hi), want_fgk)| hosts.iter().filter(|h| (lo..hi).contains(&h.1.initial_mass) && if want_fgk { fgk(h.3.kind) } else { h.3.kind == Kind::M }).collect())
        .collect();
    let survey: Vec<_> = hosts.iter().filter(|h| (SURVEY_HOST_MASS.0..SURVEY_HOST_MASS.1).contains(&h.1.initial_mass) && fgk(h.3.kind)).collect();
    // Present-day giant rate (without scattering): expected unscattered 2–8 au hits per unit rate.
    let (lo, hi, target) = GIANT_TARGET;
    let unscattered_hits: f64 = {
        let mut probe_rng = Rng::keyed(0, b"present giant rate", &[]);
        let mut hits = 0.0;
        for (_, birth, system, _) in &survey {
            let (outer_limit, separations) = &stability_limits(system)[birth.component as usize];
            let weight = giant_host_weight(birth.initial_mass, birth.feh) * companion_suppression(separations);
            let n = probe_rng.poisson(weight);
            for _ in 0..n {
                let a = sample_giant_a_for(probe_rng.random(), birth.initial_mass);
                let mass = sample_giant_mass(probe_rng.random());
                let sin_i = sin(acos(1.0 - 2.0 * probe_rng.random())).abs();
                if (lo..hi).contains(&a) && a <= *outer_limit && (30.0..=6000.0).contains(&(mass * sin_i)) {
                    hits += 1.0;
                }
            }
        }
        hits / survey.len() as f64
    };
    trial.present_giant_rate = target / unscattered_hits.max(1e-9);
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
        trial.giant_rate *= pow(target / giants, if round == 0 { 1.0 } else { 0.5 });
        history.push(serde_json::json!({"round": round, "giants_2_8_au": giants, "phase_4a_giants": giants, "giant_rate": trial.giant_rate}));
    }
    // Reconcile Phase 4a scattered giants beyond 32 au against the extrapolated Phase 4b budget.
    let wide_survey: Vec<_> = if wide_hosts.is_empty() {
        survey.clone()
    } else {
        wide_hosts.iter().filter(|h| (SURVEY_HOST_MASS.0..SURVEY_HOST_MASS.1).contains(&h.1.initial_mass) && fgk(h.3.kind)).collect()
    };
    *TRIAL.write().unwrap() = Some(trial.clone());
    let mut wide_scattered = [[0.0_f64; 4]; 2];
    let mut wide_target = [[0.0_f64; 4]; 2];
    let mass_split = giant_mass_split_u();
    let mass_frac = [mass_split, 1.0 - mass_split];
    for (seed, birth, system, star) in &wide_survey {
        if host_suppressed(*seed, birth, system) {
            continue;
        }
        let (outer_limit, _) = stability_limits(system)[birth.component as usize];
        let inner_int = giant_shape_integral(GIANT_A_RANGE.0, GIANT_A_RANGE.1, birth.initial_mass);
        if inner_int > 0.0 {
            let base = trial.present_giant_rate * giant_host_weight(birth.initial_mass, birth.feh) / inner_int;
            for r_bin in 0..4 {
                let b_lo = WIDE_RADIAL_EDGES[r_bin];
                let b_hi = WIDE_RADIAL_EDGES[r_bin + 1].min(outer_limit);
                if b_hi > b_lo {
                    let bin_rate = base * giant_shape_integral(b_lo, b_hi, birth.initial_mass);
                    wide_target[0][r_bin] += bin_rate * mass_frac[0];
                    wide_target[1][r_bin] += bin_rate * mass_frac[1];
                }
            }
        }
        for p in planets_for_host(*seed, birth, system, star, None) {
            if p.population == Population::Giant && p.semimajor_au >= WIDE_RADIAL_EDGES[0] && p.semimajor_au < WIDE_RADIAL_EDGES[4] {
                let r_bin = WIDE_RADIAL_EDGES.partition_point(|&e| e <= p.semimajor_au).saturating_sub(1).min(3);
                let m_bin = usize::from(p.mass_earth >= WIDE_MASS_SPLIT_EARTH);
                wide_scattered[m_bin][r_bin] += 1.0;
            }
        }
    }
    for m_bin in 0..2 {
        for r_bin in 0..4 {
            let t = wide_target[m_bin][r_bin];
            trial.wide_residual[m_bin][r_bin] = if t > 0.0 { (1.0 - wide_scattered[m_bin][r_bin] / t).clamp(0.0, 1.0) } else { 1.0 };
        }
    }
    *TRIAL.write().unwrap() = None;
    serde_json::json!({
        "period_weights": {"0.6": trial.low, "0.8": trial.high},
        "giant_rate": trial.giant_rate,
        "present_giant_rate": trial.present_giant_rate,
        "wide_radial_edges_au": WIDE_RADIAL_EDGES,
        "wide_mass_split_mj": WIDE_MASS_SPLIT_EARTH / EARTH_PER_JUPITER,
        "wide_residual": trial.wide_residual,
        "wide_scattered_counts": wide_scattered,
        "wide_target_counts": wide_target,
        "wide_survey_hosts": wide_survey.len(),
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

const GIANT_X_RANGE: (f64, f64) = (1e-4, 2000.0);
const GIANT_X_STEPS: usize = 2048;

pub fn giant_turnover_au(host_mass: f64) -> f64 {
    GIANT_SHAPE.1 * pow(host_mass.max(0.075), GIANT_SNOW_SLOPE)
}

fn giant_density_x(x: f64) -> f64 {
    let (beta, _, gamma) = GIANT_SHAPE;
    pow(x, beta) * (1.0 - exp(-pow(x, gamma)))
}

pub fn giant_density(a_au: f64) -> f64 {
    let (beta, a0, gamma) = GIANT_SHAPE;
    pow(a_au, beta) * (1.0 - exp(-pow(a_au / a0, gamma)))
}

struct GiantShapeTable {
    ln_lo: f64,
    ln_hi: f64,
    step: f64,
    cumulative: Vec<f64>,
}

fn giant_x_table() -> &'static GiantShapeTable {
    static TABLE: OnceLock<GiantShapeTable> = OnceLock::new();
    TABLE.get_or_init(|| {
        let (ln_lo, ln_hi) = (log(GIANT_X_RANGE.0), log(GIANT_X_RANGE.1));
        let step = (ln_hi - ln_lo) / GIANT_X_STEPS as f64;
        let mut cumulative = Vec::with_capacity(GIANT_X_STEPS + 1);
        cumulative.push(0.0);
        let mut running = 0.0;
        for i in 0..GIANT_X_STEPS {
            let x_mid = exp(ln_lo + (i as f64 + 0.5) * step);
            running += giant_density_x(x_mid) * step;
            cumulative.push(running);
        }
        GiantShapeTable { ln_lo, ln_hi, step, cumulative }
    })
}

fn giant_shape_cdf_x(x: f64) -> f64 {
    let t = giant_x_table();
    let ln_x = log(x).clamp(t.ln_lo, t.ln_hi);
    let pos = (ln_x - t.ln_lo) / t.step;
    let idx = (pos as usize).min(GIANT_X_STEPS - 1);
    let frac = (pos - idx as f64).clamp(0.0, 1.0);
    t.cumulative[idx] + frac * (t.cumulative[idx + 1] - t.cumulative[idx])
}

/// Dimensionless radial integral ∫ f(a / a_0(M★)) d ln a over [low_au, high_au].
pub fn giant_shape_integral(low_au: f64, high_au: f64, host_mass: f64) -> f64 {
    if high_au <= low_au {
        return 0.0;
    }
    let a0 = giant_turnover_au(host_mass);
    (giant_shape_cdf_x(high_au / a0) - giant_shape_cdf_x(low_au / a0)).max(0.0)
}

/// Sample a giant semimajor axis from f(a / a_0(M★)) restricted to [low_au, high_au].
pub fn sample_giant_a_in_range(u: f64, low_au: f64, high_au: f64, host_mass: f64) -> f64 {
    if high_au <= low_au {
        return low_au;
    }
    let t = giant_x_table();
    let a0 = giant_turnover_au(host_mass);
    let c_lo = giant_shape_cdf_x(low_au / a0);
    let c_hi = giant_shape_cdf_x(high_au / a0);
    if c_hi <= c_lo {
        return low_au;
    }
    let target = c_lo + u.clamp(0.0, 1.0) * (c_hi - c_lo);
    let idx = t.cumulative.partition_point(|&c| c <= target).saturating_sub(1).min(GIANT_X_STEPS - 1);
    let span = (t.cumulative[idx + 1] - t.cumulative[idx]).max(1e-300);
    let frac = ((target - t.cumulative[idx]) / span).clamp(0.0, 1.0);
    let x = exp(t.ln_lo + (idx as f64 + frac) * t.step);
    (a0 * x).clamp(low_au, high_au)
}

fn sample_giant_a_for(u: f64, host_mass: f64) -> f64 {
    sample_giant_a_in_range(u, GIANT_A_RANGE.0, GIANT_A_RANGE.1, host_mass)
}

/// Flat in ln M from 30 to 900 M⊕, then dN/d ln M ∝ M⁻¹ to 6000 M⊕.
pub fn sample_giant_mass(u: f64) -> f64 {
    let (low, knee, high) = GIANT_MASS;
    let flat = log(knee / low);
    let tail = 1.0 - knee / high;
    let x = u * (flat + tail);
    if x < flat { low * exp(x) } else { knee / (1.0 - (x - flat)) }
}

/// Exact cumulative fraction of `sample_giant_mass` below `WIDE_MASS_SPLIT_EARTH` (2 M_J).
pub fn giant_mass_split_u() -> f64 {
    let (low, knee, high) = GIANT_MASS;
    let flat = log(knee / low);
    let tail = 1.0 - knee / high;
    let x = if WIDE_MASS_SPLIT_EARTH < knee {
        log(WIDE_MASS_SPLIT_EARTH / low)
    } else {
        flat + 1.0 - knee / WIDE_MASS_SPLIT_EARTH
    };
    (x / (flat + tail)).clamp(0.0, 1.0)
}

/// Sample a giant mass conditioned on `< 2 M_J` (`high_mass == false`) or `≥ 2 M_J` (`true`).
pub fn sample_giant_mass_in_bin(u: f64, high_mass: bool) -> f64 {
    let split = giant_mass_split_u();
    let u_clamped = u.clamp(0.0, 1.0 - 1e-15);
    let u_mapped = if high_mass { split + u_clamped * (1.0 - split) } else { u_clamped * split };
    sample_giant_mass(u_mapped)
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

/// Stellar perturbers around `component`, innermost first: (semimajor_au, eccentricity, perturber_mass_sun).
fn companion_perturbers(members: &[Birth], component: usize) -> Vec<(f64, f64, f64)> {
    let masses: Vec<f64> = members.iter().map(|b| b.initial_mass).collect();
    let levels = star_subsystems(members);
    levels
        .iter()
        .rev()
        .filter(|&&(lo, _, hi)| lo <= component && component < hi)
        .map(|&(lo, k, hi)| {
            let orbit = members[k].orbit.as_ref().expect("companion orbit");
            let other = if component < k { k..hi } else { lo..k };
            let m_other: f64 = masses[other].iter().sum();
            (orbit.semimajor_au, orbit.eccentricity, m_other)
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

/// Rocky core mass–radius branch (Chen & Kipping 2017 Terran slope; matches Zeng et al. 2019 to ~1%).
fn rocky_radius(mass_earth: f64) -> f64 {
    pow(mass_earth.max(1e-6), SLOPES[0])
}

/// Giant-impact merger radius (Inamdar & Schlichting 2016; Lopez & Fortney 2014): rocky mergers
/// stay on the rocky branch; sub-Neptune collisions lose envelope mass fraction χ = m_small / m_tot
/// while envelope thickness scales as R_env ∝ (1 − χ)^0.59, keeping massive sub-Neptunes above
/// the radius valley instead of dumping stripped cores into 1.5–2.0 R⊕.
fn merger_radius(p: Small, q: Small) -> f64 {
    let (big, small) = if p.2 >= q.2 { (p, q) } else { (q, p) };
    let total = big.2 + small.2;
    let core = rocky_radius(total);
    let env_big = (big.0 - rocky_radius(big.2)).max(0.0);
    let keep = (1.0 - small.2 / total).max(0.0);
    (core + env_big * pow(keep, 0.59)).min(SMALL_RADIUS.1)
}

/// Laplace coefficient b_{3/2}^{(1)}(alpha) = (2/π) ∫_0^π cos ψ / (1 − 2 α cos ψ + α²)^{3/2} dψ.
fn laplace_b32_1(alpha: f64) -> f64 {
    let a = alpha.clamp(0.0, 0.92);
    let n = 24usize;
    let d = PI / n as f64;
    let mut sum = 0.0;
    for k in 0..n {
        let psi = (k as f64 + 0.5) * d;
        let c = cos(psi);
        let denom = (1.0 - 2.0 * a * c + a * a).max(1e-12);
        sum += c / (denom * sqrt(denom));
    }
    (2.0 / PI * sum * d).max(0.0)
}

/// Phase 5c.6 stage 1: evolve small planets from `t_start_yr` to `t_end_yr` under Pu & Wu (2015)
/// instability times (scaled by (μ/2×10⁻⁵)^{1/12} and lowered by their e and i spread).
/// At each instability the closest pair collides (Θ < 1, with envelope stripping) or ejects the
/// lighter planet (Θ ≥ 1), and survivors are stirred to σ_e = √Θ, σ_i = σ_e/2.
fn sculpt_small_step(state: &mut Vec<(Small, f64, f64)>, host_mass: f64, t_start_yr: f64, t_end_yr: f64, rng: &mut Rng) -> bool {
    if t_end_yr <= t_start_yr || state.len() < 2 {
        return false;
    }
    let star = host_mass * EARTH_PER_SUN;
    let theta = |p: &Small| p.2 / star * p.3 * EARTH_RADII_PER_AU / p.0;
    let (mut t_yr, mut hot) = (t_start_yr, false);
    for _ in 0..30 {
        let n = state.len();
        if n < 2 {
            break;
        }
        let spacing: Vec<f64> = state.windows(2).map(|w| mutual_hill_spacing((w[0].0.2, w[0].0.3), (w[1].0.2, w[1].0.3), star)).collect();
        let (closest, k_min) = spacing.iter().enumerate().fold((0, f64::INFINITY), |acc, (i, &k)| if k < acc.1 { (i, k) } else { acc });
        let inner_period_yr = state[0].0.1 / DAYS_PER_YEAR;
        let wait_orbits = if n == 2 {
            // Gladman (1993): eccentric pair goes Hill-unstable once pericentre/apocentre spacing
            // drops below 2√3 mutual Hill radii.
            let e_hill = cbrt((state[0].0.2 + state[1].0.2) / (3.0 * star));
            let k_eff_2 = k_min - (state[0].1 + state[1].1) / e_hill.max(1e-9);
            if k_eff_2 >= HILL_STABLE_SPACING { break } else { 1.0 }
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
        if t_event > t_end_yr {
            break;
        }
        t_yr = t_event;
        hot = true;
        let (i, j) = (closest, closest + 1);
        let (p, q) = (state[i].0, state[j].0);
        let (big, small) = if p.2 >= q.2 { (p, q) } else { (q, p) };
        let survivor = if theta(&big) < 1.0 {
            // Collision: masses add, orbital angular momentum is kept, envelope stripped by impact.
            let mass = p.2 + q.2;
            let a = pow((p.2 * sqrt(p.3) + q.2 * sqrt(q.3)) / mass, 2.0);
            let radius = merger_radius(p, q);
            (radius, DAYS_PER_YEAR * sqrt(a * a * a / host_mass), mass, a)
        } else {
            // Ejection of the lighter planet: the survivor carries the pair's orbital energy.
            let a = 1.0 / (1.0 / big.3 + small.2 / big.2 / small.3);
            (big.0, DAYS_PER_YEAR * sqrt(a * a * a / host_mass), big.2, a)
        };
        state.remove(j);
        state[i].0 = survivor;
        state.sort_by(|x, y| x.0.3.total_cmp(&y.0.3));
        for planet in state.iter_mut() {
            let stirred = sqrt(theta(&planet.0)).min(STIRRED_SIGMA_CAP);
            planet.1 = planet.1.max(stirred);
            planet.2 = planet.2.max(stirred / 2.0);
        }
    }
    hot
}

/// Secular forcing of outer giants on surviving inner small planets (Pu & Lai 2018; Lai & Pu 2017):
/// differential eccentricity and mutual inclination excitation are attenuated by the ratio of
/// giant secular precession to GR plus inner planet-planet self-gravity precession.
fn apply_giant_secular_stirring(state: &mut [(Small, f64, f64)], giants: &[Draft], host_mass: f64) {
    if state.is_empty() || giants.is_empty() {
        return;
    }
    let star = host_mass * EARTH_PER_SUN;
    let n = state.len();
    let mut self_precession = vec![0.0; n];
    for k in 0..n {
        let ak = state[k].0.3;
        for (j, other) in state.iter().enumerate() {
            if j == k {
                continue;
            }
            let aj = other.0.3;
            let (alpha, alpha_bar) = if ak < aj { (ak / aj, ak / aj) } else { (aj / ak, 1.0) };
            self_precession[k] += 0.25 * (other.0.2 / star) * alpha * alpha_bar * laplace_b32_1(alpha);
        }
    }
    for (k, entry) in state.iter_mut().enumerate() {
        let ak = entry.0.3;
        // Dimensionless GR apsidal precession ω_GR / n = 3 G M★ / (c² a).
        let w_gr = 2.9612e-8 * host_mass / ak;
        let w_self = self_precession[k];
        for g in giants.iter().filter(|g| g.a > ak && g.e > 0.0) {
            let one_minus_e2 = (1.0 - g.e * g.e).max(1e-4);
            let w_g = 0.75 * (g.mass / star) * pow(ak / g.a, 3.0) / (one_minus_e2 * sqrt(one_minus_e2));
            let coupling = w_g / (w_g + w_gr + w_self).max(1e-30);
            let e_bare = 1.25 * (ak / g.a) * g.e / one_minus_e2;
            let forced_e = e_bare * coupling;
            let forced_i = g.inclination_sigma.to_radians() * coupling;
            // entry.1 is the Rayleigh scale σ_e (<e²> = 2 σ_e²), so adding forced_e² to <e²> adds forced_e² / 2 to σ_e².
            entry.1 = sqrt(entry.1 * entry.1 + 0.5 * forced_e * forced_e).min(SINGLE_ECCENTRICITY_CAP);
            entry.2 = sqrt(entry.2 * entry.2 + forced_i * forced_i).min(1.0);
        }
    }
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

/// Tidal disruption pericentre (Guillochon et al. 2011; Petrovich 2015): 2.7 R_p (M★/M_p)^{1/3},
/// bounded below by 2 R★.
fn roche_limit_au(mass_earth: f64, radius_earth: f64, host_mass: f64, stellar_radius_au: f64) -> f64 {
    let rp_au = radius_earth / EARTH_RADII_PER_AU;
    (2.7 * rp_au * cbrt(host_mass * EARTH_PER_SUN / mass_earth.max(1e-6))).max(2.0 * stellar_radius_au)
}

/// Hut (1981) constant-time-lag tidal orbital decay timescale |a / (da/dt)| in years at
/// pseudo-synchronous spin (Socrates et al. 2012; Wu & Lithwick 2011: k_2 τ_p = 0.25 × 6.6 s).
const TIDAL_K2_TAU_S: f64 = 0.25 * 6.6;
const SECONDS_PER_YEAR: f64 = 365.25 * 86400.0;

fn tidal_decay_yr(a_au: f64, e: f64, mass_earth: f64, radius_earth: f64, host_mass: f64) -> f64 {
    if e <= 1e-6 || a_au <= 0.0 {
        return f64::INFINITY;
    }
    let x = (e * e).min(0.999_999);
    let one_minus_x = (1.0 - x).max(1e-9);
    let f1 = 1.0 + 15.5 * x + 31.875 * x * x + 11.5625 * x * x * x + 0.390625 * x * x * x * x;
    let f2 = 1.0 + 7.5 * x + 5.625 * x * x + 0.3125 * x * x * x;
    let f5 = 1.0 + 3.0 * x + 0.375 * x * x;
    let bracket = (f1 - f2 * f2 / f5).max(0.0);
    if bracket <= 0.0 {
        return f64::INFINITY;
    }
    let p_yr = sqrt(a_au * a_au * a_au / host_mass);
    let n_s = 2.0 * PI / (p_yr * SECONDS_PER_YEAR);
    let rp_au = radius_earth / EARTH_RADII_PER_AU;
    let star_mass_earth = host_mass * EARTH_PER_SUN;
    let rate_s = 6.0 * TIDAL_K2_TAU_S * n_s * n_s * (star_mass_earth / mass_earth) * pow(rp_au / a_au, 5.0) * bracket / pow(one_minus_x, 7.5);
    if rate_s <= 0.0 { f64::INFINITY } else { 1.0 / (rate_s * SECONDS_PER_YEAR) }
}

/// Largest pericentre (au) at which Hut (1981) tides circularise an orbit of semimajor axis `a_au`
/// within `remaining_yr`.
fn circularization_pericentre_au(a_au: f64, mass_earth: f64, radius_earth: f64, host_mass: f64, remaining_yr: f64) -> f64 {
    if remaining_yr <= 0.0 || a_au <= 0.0 {
        return 0.0;
    }
    let mut lo = 0.0;
    let mut hi = (0.25 * a_au).min(0.15);
    if tidal_decay_yr(a_au, 1.0 - hi / a_au, mass_earth, radius_earth, host_mass) <= remaining_yr {
        return hi;
    }
    for _ in 0..24 {
        let mid = 0.5 * (lo + hi);
        let e = (1.0 - mid / a_au).clamp(0.0, 0.999_999);
        if tidal_decay_yr(a_au, e, mass_earth, radius_earth, host_mass) <= remaining_yr {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
}

/// Angular momentum deficit of one giant (Earth masses × √au).
fn giant_amd(g: &Draft) -> f64 {
    let inc = g.inclination_sigma.to_radians().min(1.5);
    g.mass * sqrt(g.a) * (1.0 - sqrt((1.0 - g.e * g.e).max(0.0)) * cos(inc)).max(0.0)
}

/// Invert 1 − √(1 − e²) cos(e/2) = y for e ∈ [0, 0.999].
fn eccentricity_from_norm_amd(y: f64) -> f64 {
    let y = y.clamp(0.0, 0.98);
    if y <= 1e-12 {
        return 0.0;
    }
    let mut lo = 0.0_f64;
    let mut hi = 0.999_f64;
    for _ in 0..24 {
        let mid = 0.5 * (lo + hi);
        let val = 1.0 - sqrt((1.0 - mid * mid).max(0.0)) * cos(0.5 * mid);
        if val < y { lo = mid } else { hi = mid }
    }
    0.5 * (lo + hi)
}

/// Petrovich (2015): an adjacent giant pair is unstable when a_out(1 − e_out)/a_in(1 + e_in) falls
/// below 2.4 max(μ)^{1/3} (a_out/a_in)^{1/2} + 1.15.
fn petrovich_unstable(inner: &Draft, outer: &Draft, star_mass_earth: f64) -> bool {
    let ratio = outer.a * (1.0 - outer.e) / (inner.a * (1.0 + inner.e));
    let mu = (inner.mass.max(outer.mass) / star_mass_earth).max(0.0);
    ratio < 2.4 * cbrt(mu) * sqrt(outer.a / inner.a) + 1.15
}

fn scatter_rad_bin(a: f64) -> usize {
    if a < 2.0 {
        0
    } else if a < 8.0 {
        1
    } else if a < 10.0 {
        2
    } else if a < 32.0 {
        3
    } else {
        4
    }
}

fn encode_prim_tag(mass_earth: f64, a_au: f64) -> u8 {
    let m_bin = usize::from(mass_earth >= 2.0 * EARTH_PER_JUPITER);
    ((m_bin << 4) | scatter_rad_bin(a_au)) as u8
}

fn record_transition(diag: &mut Option<&mut GiantStageCounts>, tag: u8, outcome: usize) {
    if let Some(d) = diag.as_deref_mut() {
        let m_bin = ((tag >> 4) & 1) as usize;
        let r_bin = (tag & 0x0f) as usize;
        d.scatter_matrix[m_bin][r_bin][outcome] += 1;
    }
}

/// Phenomenological hyperbolic excess kinetic energy of an ejected giant in units of its initial
/// binding energy `|E_ej,0| = G M★ m_ej / (2 a_ej)` (`ε_ej = (v_∞ / v_orb)² = 0.30`, corresponding
/// to `v_∞ ≈ 0.55 v_orb`, i.e., multi-km/s escape velocities consistent with N-body free-floating
/// planet scattering distributions, e.g. Bhaskar & Perets 2025).
const ESCAPER_EXCESS_ENERGY: f64 = 0.30;

/// 3-body giant ejection conserving Keplerian energy and the projected angular-momentum proxy
/// `L = Σ m_k √a_k √(1 - e_k²) cos(inclination_sigma_k)` at the 3-body solve (inspired by
/// Chatterjee et al. 2008; Raymond et al. 2010). The lightest giant `ej` escapes hyperbolically
/// from the trio's energy-weighted effective encounter radius `a_enc = (m_in + m_out + m_ej) / B_tot`
/// with excess energy `E_ej' = +ε_ej |E_ej,0|`, leaving `s_in` inward and `s_out` outward with
/// post-encounter angular-momentum factors `j_k = √(1 - e_k²) cos(inclination_sigma_k)`:
///   m_in / a_in' + m_out / a_out' = B_tot + ε_ej m_ej / a_ej
///   m_in √a_in' j_in + m_out √a_out' j_out + m_ej √(2 a_enc + ε_ej a_enc² / a_ej) = L_tot
/// Returns `(a_in', a_out')` on the unique separated branch `R = a_out'/a_in' ≥ R_min`,
/// or `None` if no real solution exists for `(j_in, j_out)`.
fn solve_three_body_scatter(s_in: &Draft, s_out: &Draft, ej: &Draft, j_in: f64, j_out: f64) -> Option<(f64, f64)> {
    if j_in <= 1e-4 || j_out <= 1e-4 {
        return None;
    }
    let b_tot = s_in.mass / s_in.a + s_out.mass / s_out.a + ej.mass / ej.a;
    let a_enc = (s_in.mass + s_out.mass + ej.mass) / b_tot;
    let b_bound = b_tot + ESCAPER_EXCESS_ENERGY * ej.mass / ej.a;
    let l_of = |g: &Draft| {
        let inc = g.inclination_sigma.to_radians().min(1.5);
        g.mass * sqrt(g.a * (1.0 - g.e * g.e).max(0.0)) * cos(inc)
    };
    let l_tot = l_of(s_in) + l_of(s_out) + l_of(ej);
    let l_ej = ej.mass * sqrt(2.0 * a_enc + ESCAPER_EXCESS_ENERGY * a_enc * a_enc / ej.a);
    let l_need = l_tot - l_ej;
    if l_need <= 0.0 {
        return None;
    }
    let eval_l = |r: f64| {
        let a_in = (s_in.mass + s_out.mass / r) / b_bound;
        let a_out = r * a_in;
        let l_bound = s_in.mass * sqrt(a_in) * j_in + s_out.mass * sqrt(a_out) * j_out;
        (l_bound, a_in, a_out)
    };
    // Exact analytical minimum of L_bound(R) is at R_min = max(1, (j_in / j_out)^(2/3));
    // for R > R_min, L_bound(R) increases strictly monotonically to +∞.
    let r_min = pow(j_in / j_out, 2.0 / 3.0).max(1.0);
    if eval_l(r_min).0 > l_need {
        return None;
    }
    let mut lo = r_min;
    let mut hi = (r_min * 2.0).max(2.0);
    while eval_l(hi).0 < l_need {
        hi *= 2.0;
        if hi > 1e6 {
            return None;
        }
    }
    for _ in 0..48 {
        let mid = 0.5 * (lo + hi);
        if eval_l(mid).0 < l_need {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let (_, a_in, a_out) = eval_l(0.5 * (lo + hi));
    Some((a_in, a_out))
}

/// Giants scatter until the configuration outlives the system: each adjacent pair's instability time
/// comes from Obertas et al. (2017); a two-giant system only goes unstable if Petrovich says so.
/// Θ ≥ 1 throws the lightest participating giant out (exact Keplerian energy and projected
/// angular-momentum proxy conservation at the 3-body solve for dynamically coupled 3+ giant
/// encounters; energy conservation + AMD sharing for 2-giant encounters); Θ < 1 merges them.
/// High-e survivors circularise by Hut (1981) tides or are tidally disrupted inside the Roche limit.
fn sculpt_giants(
    mut giants: Vec<Draft>,
    host_mass: f64,
    age_gyr: f64,
    stellar_radius_au: f64,
    rng: &mut Rng,
    mut diag: Option<&mut GiantStageCounts>,
) -> (Vec<Draft>, Vec<Scatter>) {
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
        let rem_yr = (age_yr - clock_yr).max(0.0);
        if let Some(d) = diag.as_deref_mut() {
            if n == 2 {
                d.scatter_encounters_n2 += 1;
            } else {
                d.scatter_encounters_n3plus += 1;
            }
        }
        let (p, q) = (giants[i], giants[i + 1]);
        let (big, small) = if p.mass >= q.mass { (p, q) } else { (q, p) };
        let theta = big.mass / star * big.a * EARTH_RADII_PER_AU / big.radius;
        let mut event = Scatter { time_myr: t / 1e6, ejected_mass_earth: None, hot_jupiter: false };
        let ejected = theta >= 1.0;
        let mut did_three_body = false;
        let mut three_body_survivors: Option<(usize, usize)> = None;
        let mut a_ref_share = 0.0;

        if ejected {
            if let Some(d) = diag.as_deref_mut() {
                if n == 2 {
                    d.scatter_ejections_n2 += 1;
                } else {
                    d.scatter_ejections_n3plus += 1;
                }
            }
            // In ≥3-giant systems, check for a Hill-coupled third neighbour (within 10 mutual Hill
            // radii of the unstable pair) to participate in a 3-body encounter.
            let third_base = if n >= 3 {
                let left = (i > 0 && !giants[i - 1].hem)
                    .then(|| (mutual_hill_spacing((giants[i - 1].mass, giants[i - 1].a), (giants[i].mass, giants[i].a), star), i - 1))
                    .filter(|&(k, _)| k <= 10.0);
                let right = (i + 2 < n && !giants[i + 2].hem)
                    .then(|| (mutual_hill_spacing((giants[i + 1].mass, giants[i + 1].a), (giants[i + 2].mass, giants[i + 2].a), star), i))
                    .filter(|&(k, _)| k <= 10.0);
                match (left, right) {
                    (Some((kl, bl)), Some((kr, br))) => Some(if kl <= kr { bl } else { br }),
                    (Some((_, bl)), None) => Some(bl),
                    (None, Some((_, br))) => Some(br),
                    (None, None) => None,
                }
            } else {
                None
            };

            if let Some(base) = third_base {
                if let Some(d) = diag.as_deref_mut() {
                    d.three_body_eligible += 1;
                }
                let trio = [giants[base], giants[base + 1], giants[base + 2]];
                let ej_pos = (0..3).min_by(|&a, &b| trio[a].mass.total_cmp(&trio[b].mass)).unwrap_or(0);
                let ej = trio[ej_pos];
                let surv: Vec<Draft> = (0..3).filter(|&k| k != ej_pos).map(|k| trio[k]).collect();
                let (heavy, light) = if surv[0].mass >= surv[1].mass { (surv[0], surv[1]) } else { (surv[1], surv[0]) };
                let (mut s_in, mut s_out) = if rng.random() < heavy.mass / (heavy.mass + light.mass) { (heavy, light) } else { (light, heavy) };
                // Recoil eccentricity scale shared between the two surviving giants via equal
                // eccentricity variance (σ_pair = SCATTERED_SIGMA / √2 per survivor).
                let sigma_pair = SCATTERED_SIGMA / sqrt(2.0);
                let e_in = (sigma_pair * sqrt(-2.0 * log(1.0 - rng.random()))).min(0.95);
                let e_out = (sigma_pair * sqrt(-2.0 * log(1.0 - rng.random()))).min(0.95);
                let inc_in = (e_in / 2.0).to_degrees().max(MUTUAL_INCLINATION_SIGMA_DEG);
                let inc_out = (e_out / 2.0).to_degrees().max(MUTUAL_INCLINATION_SIGMA_DEG);
                let j_in = sqrt((1.0 - e_in * e_in).max(0.0)) * cos(inc_in.to_radians().min(1.5));
                let j_out = sqrt((1.0 - e_out * e_out).max(0.0)) * cos(inc_out.to_radians().min(1.5));
                if let Some((a_in, a_out)) = solve_three_body_scatter(&s_in, &s_out, &ej, j_in, j_out) {
                    if let Some(d) = diag.as_deref_mut() {
                        d.three_body_solved += 1;
                    }
                    record_transition(&mut diag, ej.prim_tag, 5);
                    event.ejected_mass_earth = Some(ej.mass);
                    s_in.a = a_in;
                    s_out.a = a_out;
                    s_in.period = DAYS_PER_YEAR * sqrt(a_in * a_in * a_in / host_mass);
                    s_out.period = DAYS_PER_YEAR * sqrt(a_out * a_out * a_out / host_mass);
                    s_in.e = e_in;
                    s_out.e = e_out;
                    s_in.inclination_sigma = inc_in;
                    s_out.inclination_sigma = inc_out;
                    giants.remove(base + 2);
                    giants[base] = s_in;
                    giants[base + 1] = s_out;
                    a_ref_share = sqrt(a_in * a_out);
                    three_body_survivors = Some((base, base + 1));
                    did_three_body = true;
                } else if let Some(d) = diag.as_deref_mut() {
                    d.three_body_infeasible += 1;
                }
            } else if n >= 3
                && let Some(d) = diag.as_deref_mut()
            {
                d.three_body_no_neighbour += 1;
            }

            if !did_three_body {
                let mut survivor = big;
                record_transition(&mut diag, small.prim_tag, 5);
                event.ejected_mass_earth = Some(small.mass);
                survivor.a = 1.0 / (1.0 / big.a + small.mass / big.mass / small.a);
                survivor.e = (SCATTERED_SIGMA * sqrt(-2.0 * log(1.0 - rng.random()))).min(0.999);
                survivor.inclination_sigma = (survivor.e / 2.0).to_degrees();
                survivor.period = DAYS_PER_YEAR * sqrt(survivor.a * survivor.a * survivor.a / host_mass);
                a_ref_share = survivor.a;
                giants.remove(i + 1);
                giants[i] = survivor;
            }
        } else {
            if let Some(d) = diag.as_deref_mut() {
                d.scatter_mergers += 1;
            }
            record_transition(&mut diag, small.prim_tag, 6);
            let mut survivor = big;
            let mass = p.mass + q.mass;
            survivor.a = pow((p.mass * sqrt(p.a) + q.mass * sqrt(q.a)) / mass, 2.0);
            survivor.mass = mass;
            survivor.e = (0.5 * sqrt(p.e * p.e + q.e * q.e)).max(SMALL_ECCENTRICITY_SIGMA);
            survivor.inclination_sigma = (survivor.e / 2.0).to_degrees().max(MUTUAL_INCLINATION_SIGMA_DEG);
            survivor.period = DAYS_PER_YEAR * sqrt(survivor.a * survivor.a * survivor.a / host_mass);
            giants.remove(i + 1);
            giants[i] = survivor;
        }

        // Share total AMD across dynamically coupled surviving giants (Jurić & Tremaine 2008;
        // Chatterjee et al. 2008): conserves the recoil AMD while exciting spectator giants and
        // making lighter survivors more eccentric. For a 3-body encounter that already solved
        // eccentricities for its two survivors, only redistribute when at least one additional
        // spectator giant is dynamically coupled alongside both survivors.
        let min_coupled = if did_three_body { 3 } else { 2 };
        if ejected && giants.len() >= min_coupled {
            let coupled: Vec<usize> = (0..giants.len())
                .filter(|&k| !giants[k].hem && (giants[k].a / a_ref_share).max(a_ref_share / giants[k].a) <= 10.0)
                .collect();
            let participants_coupled = match three_body_survivors {
                Some((k_in, k_out)) => coupled.contains(&k_in) && coupled.contains(&k_out),
                None => coupled.contains(&i),
            };
            if coupled.len() >= min_coupled && participants_coupled {
                if let Some(d) = diag.as_deref_mut() {
                    d.spectator_redistributions += 1;
                }
                let total_amd: f64 = coupled.iter().map(|&k| giant_amd(&giants[k])).sum();
                let weights: Vec<f64> = coupled.iter().map(|_| -log(1.0 - rng.random())).collect();
                let w_sum: f64 = weights.iter().sum::<f64>().max(1e-12);
                for (&k, &w) in coupled.iter().zip(&weights) {
                    let share = total_amd * (w / w_sum);
                    let lambda = giants[k].mass * sqrt(giants[k].a);
                    let e_new = eccentricity_from_norm_amd(share / lambda.max(1e-12));
                    giants[k].e = e_new;
                    giants[k].inclination_sigma = (e_new / 2.0).to_degrees().max(MUTUAL_INCLINATION_SIGMA_DEG);
                }
            }
        }

        // Check tidal disruption and tidal circularisation on all surviving giants.
        let mut idx = 0;
        while idx < giants.len() {
            let g = &mut giants[idx];
            if g.hem {
                idx += 1;
                continue;
            }
            let q_peri = g.a * (1.0 - g.e);
            let q_roche = roche_limit_au(g.mass, g.radius, host_mass, stellar_radius_au);
            if q_peri <= q_roche {
                let tag = g.prim_tag;
                if let Some(d) = diag.as_deref_mut() {
                    d.scatter_disruptions += 1;
                }
                record_transition(&mut diag, tag, 7);
                giants.remove(idx);
                continue;
            }
            if tidal_decay_yr(g.a, g.e, g.mass, g.radius, host_mass) <= rem_yr {
                g.a *= 1.0 - g.e * g.e;
                g.e = 0.0;
                g.hem = true;
                g.period = DAYS_PER_YEAR * sqrt(g.a * g.a * g.a / host_mass);
                event.hot_jupiter = true;
            }
            idx += 1;
        }
        events.push(event);
    }
    for g in &giants {
        record_transition(&mut diag, g.prim_tag, scatter_rad_bin(g.a));
    }
    (giants, events)
}

enum EklResult {
    None,
    /// Migrated into a circularised hot Jupiter at `a_final` after `time_myr`.
    Migrated { a_final: f64, time_myr: f64 },
    /// Driven inside the Roche limit faster than tides could arrest it.
    Disrupted,
    /// Active Kozai cycle that does not reach the tidal zone: observed eccentricity.
    Excited { e_obs: f64, i_deg: f64 },
}

/// Eccentric Kozai–Lidov outcome (Lithwick & Naoz 2011; Naoz et al. 2013; Liu, Muñoz & Lai 2015;
/// Anderson, Storch & Lai 2016) for an inner giant perturbed by `(a_out, e_out, m_out_sun)` at
/// initial mutual inclination `cos_i0`.
#[allow(clippy::too_many_arguments)]
fn ekl_outcome(
    g: &Draft,
    a_out: f64,
    e_out: f64,
    m_out_sun: f64,
    cos_i0: f64,
    host_mass: f64,
    rem_yr: f64,
    stellar_radius_au: f64,
    rng: &mut Rng,
) -> EklResult {
    if g.hem || a_out <= 2.5 * g.a || m_out_sun <= 0.0 || rem_yr <= 0.0 {
        return EklResult::None;
    }
    let one_minus_eo2 = (1.0 - e_out * e_out).max(1e-4);
    let p_in = sqrt(g.a * g.a * g.a / host_mass);
    let p_out = sqrt(a_out * a_out * a_out / (host_mass + m_out_sun));
    let t_kl = 2.0 / (3.0 * PI) * (p_out * p_out / p_in) * ((host_mass + m_out_sun) / m_out_sun) * one_minus_eo2 * sqrt(one_minus_eo2);
    if t_kl >= rem_yr {
        return EklResult::None;
    }
    // GR quenching parameter (Liu, Muñoz & Lai 2015 eq. 50): sets exact max eccentricity j_min ≥ 8/9 ε_GR.
    let eps_gr = 2.9612e-8 * host_mass * host_mass * pow(a_out, 3.0) * one_minus_eo2 * sqrt(one_minus_eo2) / (pow(g.a, 4.0) * m_out_sun);
    let j_min_gr = (8.0 / 9.0) * eps_gr;
    if j_min_gr >= 1.0 {
        return EklResult::None;
    }
    let e_gr = sqrt((1.0 - j_min_gr * j_min_gr).max(0.0));
    let eps_oct = (g.a / a_out) * e_out / one_minus_eo2;
    let j_z = sqrt((1.0 - g.e * g.e).max(0.0)) * cos_i0;
    let quad_sq = 1.0 - (5.0 / 3.0) * j_z * j_z;
    let e_quad = if quad_sq > 0.0 { sqrt(quad_sq) } else { g.e };
    let oct_flip = eps_oct > 0.002 && j_z.abs() < sqrt(10.0 * eps_oct).min(0.85) && (t_kl / eps_oct) < rem_yr;
    let e_peak = if oct_flip { e_gr } else { e_quad.min(e_gr) };
    if e_peak <= g.e {
        return EklResult::None;
    }
    let q_peak = g.a * (1.0 - e_peak);
    let q_roche = roche_limit_au(g.mass, g.radius, host_mass, stellar_radius_au);
    let q_circ = circularization_pericentre_au(g.a, g.mass, g.radius, host_mass, rem_yr);
    if q_peak <= q_circ {
        let t_drift = if oct_flip { t_kl / eps_oct } else { t_kl };
        // Anderson, Storch & Lai (2016): if tidal decay at the Roche limit is slower than the
        // Kozai cycle timescale t_KL, the giant plunges across the tidal zone and disrupts.
        if q_peak <= q_roche && tidal_decay_yr(g.a, (1.0 - q_roche / g.a).clamp(0.0, 0.999_999), g.mass, g.radius, host_mass) > t_kl {
            return EklResult::Disrupted;
        }
        let q_cap = q_peak.max(q_roche * 1.15).min(q_circ);
        let e_cap = (1.0 - q_cap / g.a).clamp(0.0, 0.999_999);
        let a_final = g.a * (1.0 - e_cap * e_cap);
        let time_myr = (t_drift.min(rem_yr)) / 1e6;
        return EklResult::Migrated { a_final, time_myr };
    }
    // Active Kozai cycle that stays outside tidal circularisation: observe at a random phase.
    let e_obs = g.e + (e_peak - g.e) * sin(0.5 * PI * rng.random());
    let i_deg = acos(cos_i0.clamp(-1.0, 1.0)).to_degrees().min(60.0);
    EklResult::Excited { e_obs, i_deg }
}

/// Phase 0 diagnostic counts for giant-planet formation, dynamical survival, and HJ channels.
#[derive(Clone, Debug, Default)]
pub struct GiantStageCounts {
    pub anchor_2_8: u64,
    pub anchor_8_32: u64,
    pub group_2_8: u64,
    pub group_8_32: u64,
    pub primordial_2_8: u64,
    pub primordial_8_32: u64,
    pub scattered_2_8: u64,
    pub scattered_8_32: u64,
    pub secular_2_8: u64,
    pub secular_8_32: u64,
    pub binary_2_8: u64,
    pub binary_8_32: u64,
    pub rv_2_8: u64,
    pub rv_8_32: u64,
    pub hj_scatter: u64,
    pub hj_stellar_ekl: u64,
    pub hj_planet_ekl: u64,
    pub hj_secular_chaos: u64,
    pub rv_removed_by_microlensing: u64,
    pub scatter_encounters_n2: u64,
    pub scatter_encounters_n3plus: u64,
    pub scatter_ejections_n2: u64,
    pub scatter_ejections_n3plus: u64,
    pub three_body_eligible: u64,
    pub three_body_solved: u64,
    pub three_body_infeasible: u64,
    pub three_body_no_neighbour: u64,
    pub spectator_redistributions: u64,
    pub scatter_mergers: u64,
    pub scatter_disruptions: u64,
    /// `[mass_bin (<2 M_J, >=2 M_J)][init_rad_bin (<2, 2-8, 8-10, 10-32, >=32)][outcome (5 rad bins, ejected, merged, disrupted)]`
    pub scatter_matrix: [[[u64; 8]; 5]; 2],
}

fn count_bands(giants: &[Draft], c28: &mut u64, c832: &mut u64) {
    for g in giants {
        if (2.0..8.0).contains(&g.a) {
            *c28 += 1;
        } else if (8.0..32.0).contains(&g.a) {
            *c832 += 1;
        }
    }
}

/// High-eccentricity migration via three physical secular channels:
/// 1. Stellar-companion Eccentric Kozai–Lidov using real companion (a_c, e_c, M_c).
/// 2. Planet-planet Eccentric Kozai–Lidov for 2-giant systems with scattering-excited inclination.
/// 3. Planet-planet Secular Chaos (Wu & Lithwick 2011) for ≥3-giant systems with overlapping
///    secular resonances and excess AMD.
#[allow(clippy::too_many_arguments)]
fn secular_giant_migration(
    giants: &mut Vec<Draft>,
    scatters: &mut Vec<Scatter>,
    perturbers: &[(f64, f64, f64)],
    host_mass: f64,
    age_gyr: f64,
    stellar_radius_au: f64,
    rng: &mut Rng,
    mut diag: Option<&mut GiantStageCounts>,
) {
    if giants.is_empty() {
        return;
    }
    giants.sort_by(|x, y| x.a.total_cmp(&y.a));
    let age_yr = age_gyr * 1e9;
    let t_last_yr = scatters.last().map_or(0.0, |s| s.time_myr * 1e6);
    let rem_yr = (age_yr - t_last_yr).max(0.0);
    if rem_yr <= 0.0 {
        return;
    }

    // Channel 1: Stellar-companion Eccentric Kozai–Lidov on the innermost giant (if unquenched by
    // another giant within a factor of 5 in semimajor axis).
    if let Some(&(a_c, e_c, m_c)) = perturbers.first() {
        let g = giants[0];
        let quenched_by_giant = giants.len() >= 2 && giants[1].a < 5.0 * g.a;
        if !g.hem && !quenched_by_giant && a_c >= 3.0 * g.a {
            let cos_i0 = 2.0 * rng.random() - 1.0;
            match ekl_outcome(&g, a_c, e_c, m_c, cos_i0, host_mass, rem_yr, stellar_radius_au, rng) {
                EklResult::Migrated { a_final, time_myr } => {
                    giants[0].a = a_final;
                    giants[0].e = 0.0;
                    giants[0].hem = true;
                    giants[0].period = DAYS_PER_YEAR * sqrt(a_final * a_final * a_final / host_mass);
                    scatters.push(Scatter { time_myr: (t_last_yr / 1e6 + time_myr).min(age_gyr * 1e3), ejected_mass_earth: None, hot_jupiter: true });
                    if let Some(d) = diag.as_deref_mut() {
                        d.hj_stellar_ekl += 1;
                    }
                    return;
                }
                EklResult::Disrupted => {
                    giants.remove(0);
                    scatters.push(Scatter { time_myr: (t_last_yr / 1e6 + 1.0).min(age_gyr * 1e3), ejected_mass_earth: None, hot_jupiter: false });
                    return;
                }
                EklResult::Excited { e_obs, i_deg } => {
                    let cap = if giants.len() >= 2 { 0.9 * (giants[1].a * (1.0 - giants[1].e) / g.a - 1.0).clamp(0.0, 0.95) } else { 0.95 };
                    giants[0].e = e_obs.min(cap).max(giants[0].e);
                    giants[0].inclination_sigma = giants[0].inclination_sigma.max(i_deg);
                }
                EklResult::None => {}
            }
        }
    }

    // Channel 2: Planet-planet Eccentric Kozai–Lidov (2 surviving giants, Nagasawa et al. 2008;
    // Petrovich 2015b), using their post-scattering inclination scale and outer eccentricity.
    if giants.len() == 2 && !giants[0].hem {
        let (g0, g1) = (giants[0], giants[1]);
        let sigma_mut = sqrt(g0.inclination_sigma.powi(2) + g1.inclination_sigma.powi(2)).to_radians();
        if sigma_mut > 0.05 && g1.a > 2.5 * g0.a {
            let i_mut = (sigma_mut * sqrt(-2.0 * log(1.0 - rng.random()))).min(PI * 0.95);
            match ekl_outcome(&g0, g1.a, g1.e, g1.mass / EARTH_PER_SUN, cos(i_mut), host_mass, rem_yr, stellar_radius_au, rng) {
                EklResult::Migrated { a_final, time_myr } => {
                    giants[0].a = a_final;
                    giants[0].e = 0.0;
                    giants[0].hem = true;
                    giants[0].period = DAYS_PER_YEAR * sqrt(a_final * a_final * a_final / host_mass);
                    scatters.push(Scatter { time_myr: (t_last_yr / 1e6 + time_myr).min(age_gyr * 1e3), ejected_mass_earth: None, hot_jupiter: true });
                    if let Some(d) = diag.as_deref_mut() {
                        d.hj_planet_ekl += 1;
                    }
                    return;
                }
                EklResult::Disrupted => {
                    giants.remove(0);
                    return;
                }
                EklResult::Excited { e_obs, .. } => {
                    let cap = 0.9 * (g1.a * (1.0 - g1.e) / g0.a - 1.0).clamp(0.0, 0.95);
                    giants[0].e = e_obs.min(cap).max(giants[0].e);
                }
                EklResult::None => {}
            }
        }
    }

    // Channel 3: Secular chaos in ≥3-giant systems (Wu & Lithwick 2011; Teyssandier et al. 2019).
    // Secular resonance overlap requires dynamically excited orbits (e_rms ≥ 0.15; cold circular
    // chains remain in regular Laplace–Lagrange motion); when total AMD exceeds the innermost
    // giant's critical AMD and diffusion beats GR precession and system age, g0 migrates inward.
    if giants.len() >= 3 && !giants[0].hem {
        let e_rms = sqrt(giants.iter().map(|g| g.e * g.e).sum::<f64>() / giants.len() as f64);
        let g0 = giants[0];
        let g1 = giants[1];
        let q_roche = roche_limit_au(g0.mass, g0.radius, host_mass, stellar_radius_au);
        let q_circ = circularization_pericentre_au(g0.a, g0.mass, g0.radius, host_mass, rem_yr);
        if e_rms >= 0.15 && q_circ > q_roche && g0.a > q_circ {
            let e_crit = 1.0 - q_circ / g0.a;
            let amd_crit = g0.mass * sqrt(g0.a) * (1.0 - sqrt((1.0 - e_crit * e_crit).max(0.0)));
            let amd_tot: f64 = giants.iter().map(giant_amd).sum();
            let star = host_mass * EARTH_PER_SUN;
            let p0_yr = sqrt(g0.a * g0.a * g0.a / host_mass);
            let w_sec = 0.75 * (g1.mass / star) * pow(g0.a / g1.a, 3.0) / pow((1.0 - g1.e * g1.e).max(1e-4), 1.5);
            let w_gr = 2.9612e-8 * host_mass / g0.a;
            let t_sec = p0_yr / w_sec.max(1e-30);
            if amd_tot > amd_crit && w_sec > w_gr && 100.0 * t_sec < rem_yr {
                // Circularise at the pericentre set by the migration epoch within rem_yr.
                let t_mig = (100.0 * t_sec) + rng.random() * (rem_yr - 100.0 * t_sec);
                let q_cap = circularization_pericentre_au(g0.a, g0.mass, g0.radius, host_mass, (rem_yr - t_mig).max(1e6));
                if q_cap <= q_roche {
                    giants.remove(0);
                    return;
                }
                let e_cap = (1.0 - q_cap / g0.a).clamp(0.0, 0.999_999);
                let a_final = g0.a * (1.0 - e_cap * e_cap);
                giants[0].a = a_final;
                giants[0].e = 0.0;
                giants[0].hem = true;
                giants[0].period = DAYS_PER_YEAR * sqrt(a_final * a_final * a_final / host_mass);
                // Conserve AMD: drain amd_crit proportionally from the outer giants.
                let outer_amd: f64 = giants[1..].iter().map(giant_amd).sum();
                if outer_amd > 0.0 {
                    let keep = ((outer_amd - amd_crit) / outer_amd).clamp(0.05, 1.0);
                    for g in &mut giants[1..] {
                        let new_amd = giant_amd(g) * keep;
                        let e_new = eccentricity_from_norm_amd(new_amd / (g.mass * sqrt(g.a)).max(1e-12));
                        g.e = e_new;
                        g.inclination_sigma = (e_new / 2.0).to_degrees().max(MUTUAL_INCLINATION_SIGMA_DEG);
                    }
                }
                scatters.push(Scatter { time_myr: (t_last_yr + t_mig) / 1e6, ejected_mass_earth: None, hot_jupiter: true });
                if let Some(d) = diag.as_deref_mut() {
                    d.hj_secular_chaos += 1;
                }
            }
        }
    }
}

/// Fabrycky & Tremaine (2007): a stellar companion drives Kozai cycles on a giant born near 1 au if
/// t_K < age (using actual companion mass and eccentricity).
fn kozai_companion(perturbers: &[(f64, f64, f64)], host_mass: f64, age_gyr: f64) -> bool {
    perturbers.iter().any(|&(a_c, e_c, m_c)| {
        let p_in = sqrt(1.0 / host_mass);
        let p_out = sqrt(a_c * a_c * a_c / (host_mass + m_c));
        let factor = pow((1.0 - e_c * e_c).max(1e-4), 1.5);
        2.0 / (3.0 * PI) * p_out * p_out / p_in * ((host_mass + m_c) / m_c.max(1e-6)) * factor < age_gyr * 1e9
    })
}

/// Giants form in groups (Phase 5c.6 option 1): a disc either makes giants or not, and one that does
/// makes on average 3, spaced 3.5–6 mutual Hill radii apart, the compact starting conditions of
/// scattering simulations (Jurić & Tremaine 2008; Chatterjee et al. 2008; provisional). Giant masses
/// in a group correlate via a shared disc mass budget (Mordasini et al. 2012; Bryan et al. 2016)
/// while keeping the exact marginal Fulton mass function.
pub fn draw_giant_group(rng: &mut Rng, host_mass: f64, feh: f64) -> Vec<(f64, f64)> {
    draw_giant_group_with_anchor(rng, host_mass, feh).1
}

fn draw_giant_group_with_anchor(rng: &mut Rng, host_mass: f64, feh: f64) -> (Option<f64>, Vec<(f64, f64)>) {
    let rate = calibration().giant_rate * giant_host_weight(host_mass, feh);
    let size = rate.max(GIANT_GROUP_MEAN);
    if rate <= 0.0 || rng.random() >= rate / size {
        return (None, vec![]);
    }
    let count = 1 + rng.poisson(size - 1.0);
    let star = host_mass * EARTH_PER_SUN;
    let shared_m = rng.gauss(0.0, 1.0);
    let draw_mass = |rng: &mut Rng| {
        let z = sqrt(GIANT_MASS_CORRELATION) * shared_m + sqrt(1.0 - GIANT_MASS_CORRELATION) * rng.gauss(0.0, 1.0);
        sample_giant_mass(normal_cdf(z))
    };
    // Giants form outside the 10-day hot-Jupiter zone; hot Jupiters come from high-eccentricity migration.
    let min_a = primordial_giant_min_au(host_mass);
    let anchor_a = sample_giant_a_in_range(rng.random(), min_a, GIANT_A_RANGE.1, host_mass);
    let mut group = vec![(draw_mass(rng), anchor_a)];
    for _ in 1..count {
        let mass = draw_mass(rng);
        let spacing = rng.uniform(GIANT_GROUP_SPACING.0, GIANT_GROUP_SPACING.1);
        let first_outward = rng.random() < 0.5;
        for outward in [first_outward, !first_outward] {
            let (inner, outer) = (group[0], group[group.len() - 1]);
            let (from, sign) = if outward { (outer, 1.0) } else { (inner, -1.0) };
            let half = spacing * cbrt((from.0 + mass) / (3.0 * star)) / 2.0;
            let a = if sign > 0.0 { from.1 * (1.0 + half) / (1.0 - half) } else { from.1 * (1.0 - half) / (1.0 + half) };
            if half < 1.0 && (min_a..GIANT_A_RANGE.1).contains(&a) {
                if outward { group.push((mass, a)) } else { group.insert(0, (mass, a)) }
                break;
            }
        }
    }
    (Some(anchor_a), group)
}

/// Unscattered present-day giant draws (for circumbinary systems in `outer.rs`).
pub fn draw_giants(rng: &mut Rng, host_mass: f64, feh: f64) -> Vec<(f64, f64)> {
    let rate = calibration().present_giant_rate * giant_host_weight(host_mass, feh);
    (0..rng.poisson(rate))
        .map(|_| {
            let a = sample_giant_a_for(rng.random(), host_mass);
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

fn keep_rv_giants(seed: u64, host: &Birth, giants: Vec<Draft>) -> Vec<Draft> {
    let keep = m_to_fgk(host.initial_mass);
    if keep >= 1.0 {
        return giants;
    }
    let (low, high) = microlensing_range_au(host.initial_mass);
    let mut rng = Rng::from_key(subkey(&host_key(seed, &host.id()), b"rv giants", &[]));
    giants.into_iter().filter(|g| !(low <= g.a && g.a < high) || rng.random() < keep).collect()
}

#[derive(Clone, Copy, Debug)]
struct Draft {
    giant: bool,
    /// Scale of its inclination offset from the system plane (degrees).
    inclination_sigma: f64,
    /// A hot Jupiter made by high-eccentricity migration after scattering or secular cycles.
    hem: bool,
    /// Packed primordial diagnostic tag `(mass_bin << 4) | init_rad_bin`.
    prim_tag: u8,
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
    planets_and_scatters_impl(seed, host, members, star, grid, None)
}

/// Same as `planets_and_scatters`, accumulating per-stage giant diagnostics into `diag`.
pub fn planets_and_scatters_diag(seed: u64, host: &Birth, members: &[Birth], star: &Star, grid: Option<&StellarGrid>, diag: &mut GiantStageCounts) -> (Vec<Planet>, Vec<Scatter>) {
    planets_and_scatters_impl(seed, host, members, star, grid, Some(diag))
}

fn planets_and_scatters_impl(
    seed: u64,
    host: &Birth,
    members: &[Birth],
    star: &Star,
    grid: Option<&StellarGrid>,
    mut diag: Option<&mut GiantStageCounts>,
) -> (Vec<Planet>, Vec<Scatter>) {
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
    let perturbers = companion_perturbers(members, host.component as usize);
    let suppressed = rng.random() >= companion_suppression(separations);
    let small = draw_small(&mut rng, host_mass);
    let (anchor_a, mut giants) = draw_giant_group_with_anchor(&mut rng, host_mass, host.feh);
    if suppressed {
        return (vec![], vec![]);
    }
    if let Some(d) = diag.as_deref_mut() {
        if let Some(a) = anchor_a {
            if (2.0..8.0).contains(&a) {
                d.anchor_2_8 += 1;
            } else if (8.0..32.0).contains(&a) {
                d.anchor_8_32 += 1;
            }
        }
        for &(_, a) in &giants {
            if (2.0..8.0).contains(&a) {
                d.group_2_8 += 1;
            } else if (8.0..32.0).contains(&a) {
                d.group_8_32 += 1;
            }
        }
    }
    let stellar_radius_au = (if evolved_kind(star.kind) { pow(host_mass, 0.8) } else { star.radius().unwrap_or(1.0) }) / 215.032;

    // Phase 5c.6 stage 2: giants form with gap-opening disc eccentricities and at least Hill-stable
    // apart, then scatter and undergo secular high-eccentricity migration.
    giants.sort_by(|x, y| x.1.total_cmp(&y.1));
    let mut primordial: Vec<Draft> = Vec::new();
    for (mass, a) in giants {
        let period = DAYS_PER_YEAR * sqrt(a * a * a / host_mass);
        let e = (GIANT_PRIMORDIAL_ECCENTRICITY_SIGMA * sqrt(-2.0 * log(1.0 - rng.random()))).min(0.3);
        let draft = Draft { giant: true, inclination_sigma: MUTUAL_INCLINATION_SIGMA_DEG, hem: false, prim_tag: encode_prim_tag(mass, a), mass, radius: giant_radius(mass, &mut rng), a, period, e };
        let fits = primordial.iter().all(|o| {
            let (inner, outer) = if o.a <= draft.a { (o, &draft) } else { (&draft, o) };
            mutual_hill_spacing((inner.mass, inner.a), (outer.mass, outer.a), star_mass_earth) >= HILL_STABLE_SPACING && !crosses(inner, outer)
        });
        if fits {
            primordial.push(draft);
        }
    }
    if let Some(d) = diag.as_deref_mut() {
        count_bands(&primordial, &mut d.primordial_2_8, &mut d.primordial_8_32);
    }
    let mut scatter_rng = Rng::from_key(subkey(&key, b"giant scattering", &[]));
    let (mut giants_kept, mut scatters) = sculpt_giants(primordial.clone(), host_mass, host.age_gyr, stellar_radius_au, &mut scatter_rng, diag.as_deref_mut());
    if let Some(d) = diag.as_deref_mut() {
        count_bands(&giants_kept, &mut d.scattered_2_8, &mut d.scattered_8_32);
        d.hj_scatter += scatters.iter().filter(|s| s.hot_jupiter).count() as u64;
    }
    let mut kozai_rng = Rng::from_key(subkey(&key, b"kozai", &[]));
    secular_giant_migration(&mut giants_kept, &mut scatters, &perturbers, host_mass, host.age_gyr, stellar_radius_au, &mut kozai_rng, diag.as_deref_mut());
    if let Some(d) = diag.as_deref_mut() {
        count_bands(&giants_kept, &mut d.secular_2_8, &mut d.secular_8_32);
    }
    let before_keep = giants_kept.len();
    let giants_kept = keep_rv_giants(seed, host, giants_kept);
    if let Some(d) = diag.as_deref_mut() {
        d.rv_removed_by_microlensing += (before_keep - giants_kept.len()) as u64;
    }

    // Phase 5c.6 stage 1 + giant-small coupling in chronological order:
    // 1. Small planets do not form within GIANT_CLEARANCE_HILL of primordial giants.
    // 2. Evolve small planets from t = 0 to the giant instability epoch t_scatter.
    // 3. Remove small planets cleared by post-scatter giants, apply secular-coupled giant forcing,
    //    and continue small-planet sculpting from t_scatter to age so destabilised multis merge.
    let age_yr = host.age_gyr * 1e9;
    let clear_small = |p: &Small, sigma_e: f64, giant: &Draft| {
        let (inner_m, inner_a, outer_m, outer_a) = if p.3 <= giant.a { (p.2, p.3, giant.mass, giant.a) } else { (giant.mass, giant.a, p.2, p.3) };
        let hit_hill = mutual_hill_spacing((inner_m, inner_a), (outer_m, outer_a), star_mass_earth) < GIANT_CLEARANCE_HILL;
        let p_draft = Draft { giant: false, inclination_sigma: 0.0, hem: false, prim_tag: 0, mass: p.2, radius: p.0, a: p.3, period: p.1, e: sigma_e.min(SINGLE_ECCENTRICITY_CAP) };
        hit_hill || crosses(&p_draft, giant)
    };
    let mut small_state: Vec<(Small, f64, f64)> = small
        .into_iter()
        .filter(|p| !primordial.iter().any(|g| clear_small(p, SMALL_ECCENTRICITY_SIGMA, g)))
        .map(|p| (p, SMALL_ECCENTRICITY_SIGMA, MUTUAL_INCLINATION_SIGMA_DEG.to_radians()))
        .collect();
    let mut sculpt_rng = Rng::from_key(subkey(&key, b"sculpt", &[]));
    let t_scatter_yr = if giants_kept.is_empty() {
        age_yr
    } else if let Some(first) = scatters.first() {
        (first.time_myr * 1e6).clamp(0.0, age_yr)
    } else {
        0.0
    };
    sculpt_small_step(&mut small_state, host_mass, 0.0, t_scatter_yr, &mut sculpt_rng);
    if !giants_kept.is_empty() {
        small_state.retain(|(p, se, _)| !giants_kept.iter().any(|g| clear_small(p, *se, g)));
        apply_giant_secular_stirring(&mut small_state, &giants_kept, host_mass);
        sculpt_small_step(&mut small_state, host_mass, t_scatter_yr, age_yr, &mut sculpt_rng);
    }

    let mut axes: Vec<f64> = small_state.iter().map(|s| s.0.3).collect();
    axes.sort_by(f64::total_cmp);
    let mut final_: Vec<Draft> = giants_kept.clone();
    for &((radius, period, mass, a), sigma_e, sigma_i) in &small_state {
        let u = rng.random();
        // Tides keep the closest planets circular.
        let sigma = if period < TIDAL_CIRCULAR_DAYS { SMALL_ECCENTRICITY_SIGMA.min(sigma_e) } else { sigma_e };
        let mut cap = SINGLE_ECCENTRICITY_CAP.min(1.0 - MIN_PERICENTRE_STELLAR_RADII * stellar_radius_au / a);
        for &b in axes.iter().filter(|&&b| b != a) {
            cap = cap.min(0.9 * (b - a).abs() / (a + b));
        }
        let e = (sigma * sqrt(-2.0 * log(1.0 - u))).min(cap).max(0.0);
        let draft = Draft { giant: false, inclination_sigma: sigma_i.to_degrees(), hem: false, prim_tag: 0, mass, radius, a, period, e };
        if !giants_kept.iter().any(|g| crosses(&draft, g)) {
            final_.push(draft);
        }
    }
    final_.sort_by(|x, y| x.a.total_cmp(&y.a));

    // Hot-Jupiter neighbours (Phase 5c.6 stage 3): high-eccentricity migration clears planets inside
    // 50 days. It happens to giants migrated inward by scattering, Kozai, or secular chaos.
    if final_.iter().any(|p| p.giant && p.period < HOT_JUPITER_DAYS) {
        let driven = final_.iter().any(|p| p.hem) || !scatters.is_empty() || kozai_companion(&perturbers, host_mass, host.age_gyr);
        if driven {
            final_.retain(|p| (p.giant && p.period < HOT_JUPITER_DAYS) || p.period >= LONELY_WITHIN_DAYS);
        }
    }
    // Binary stability ceiling (Holman & Wiegert) on apocentre.
    if outer_limit.is_finite() {
        final_.retain(|p| p.a * (1.0 + p.e) <= *outer_limit);
    }
    if let Some(d) = diag.as_deref_mut() {
        for p in final_.iter().filter(|p| p.giant) {
            if (2.0..8.0).contains(&p.a) {
                d.binary_2_8 += 1;
            } else if (8.0..32.0).contains(&p.a) {
                d.binary_8_32 += 1;
            }
        }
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
    let planets: Vec<Planet> = final_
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
    if let Some(d) = diag.as_deref_mut() {
        for p in planets.iter().filter(|p| p.population == Population::Giant && p.minimum_mass_earth() >= 30.0) {
            if (2.0..8.0).contains(&p.semimajor_au) {
                d.rv_2_8 += 1;
            } else if (8.0..32.0).contains(&p.semimajor_au) {
                d.rv_8_32 += 1;
            }
        }
    }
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn giant_cdf_matches_quadrature_and_is_additive_at_32_au() {
        for host_mass in [0.075, 0.3, 1.0, 2.5, 10.0] {
            let a0 = giant_turnover_au(host_mass);
            for (lo, hi) in [(GIANT_A_RANGE.0, GIANT_A_RANGE.1), (GIANT_A_RANGE.1, 300.0), (2.0, 8.0), (8.0, 32.0)] {
                let got = giant_shape_integral(lo, hi, host_mass);
                let steps = 10_000;
                let (ln_lo, ln_hi) = (log(lo), log(hi));
                let step = (ln_hi - ln_lo) / steps as f64;
                let exact: f64 = (0..steps).map(|i| giant_density_x(exp(ln_lo + (i as f64 + 0.5) * step) / a0) * step).sum();
                let rel = (got - exact).abs() / exact.max(1e-30);
                assert!(rel < 1e-4, "host_mass={host_mass} [{lo}, {hi}]: rel err {rel}");
            }
            let total = giant_shape_integral(GIANT_A_RANGE.0, 300.0, host_mass);
            let split = giant_shape_integral(GIANT_A_RANGE.0, GIANT_A_RANGE.1, host_mass) + giant_shape_integral(GIANT_A_RANGE.1, 300.0, host_mass);
            assert!((total - split).abs() < 1e-12 * total);
        }
    }

    #[test]
    fn giant_cdf_inversion_and_period_floor() {
        for host_mass in [0.1, 0.3, 1.0, 1.5] {
            let a_min = primordial_giant_min_au(host_mass);
            let period_days = DAYS_PER_YEAR * sqrt(a_min * a_min * a_min / host_mass);
            assert!((period_days - HOT_JUPITER_DAYS).abs() < 1e-9);
            let mut prev = 0.0;
            for k in 0..=20 {
                let u = k as f64 / 20.0;
                let a = sample_giant_a_in_range(u, a_min, GIANT_A_RANGE.1, host_mass);
                assert!(a >= a_min && a <= GIANT_A_RANGE.1);
                assert!(a >= prev);
                prev = a;
            }
            // Degenerate/empty intervals clamp cleanly to low_au.
            assert_eq!(sample_giant_a_in_range(0.5, 5.0, 5.0, host_mass), 5.0);
        }
    }

    #[test]
    fn diag_matches_ordinary_generation() {
        let grid = StellarGrid::get();
        let mut checked = 0usize;
        for members in gx_galaxy::group_systems(gx_galaxy::neighbourhood(42, 12.0, gx_galaxy::model::SUN)) {
            for birth in &members {
                let star = grid.evolve(birth);
                let plain = planets_and_scatters(42, birth, &members, &star, Some(grid));
                let mut diag = GiantStageCounts::default();
                let with_diag = planets_and_scatters_diag(42, birth, &members, &star, Some(grid), &mut diag);
                assert_eq!(plain.0, with_diag.0);
                assert_eq!(plain.1.len(), with_diag.1.len());
                checked += 1;
            }
        }
        assert!(checked > 20);
    }

    #[test]
    fn three_body_scatter_conserves_energy_and_angular_momentum() {
        let mk = |m_j: f64, a: f64, e: f64| Draft {
            giant: true,
            inclination_sigma: MUTUAL_INCLINATION_SIGMA_DEG,
            hem: false,
            prim_tag: 0,
            mass: m_j * EARTH_PER_JUPITER,
            radius: 11.2,
            a,
            period: DAYS_PER_YEAR * sqrt(a * a * a),
            e,
        };
        let cases = [
            (mk(1.0, 4.0, 0.05), mk(1.0, 5.5, 0.05), mk(1.0, 7.5, 0.05), 0.25, 0.35),
            (mk(2.0, 3.5, 0.04), mk(1.0, 5.0, 0.06), mk(0.3, 6.8, 0.05), 0.20, 0.35),
            (mk(3.0, 5.0, 0.05), mk(0.5, 7.2, 0.05), mk(0.5, 10.0, 0.05), 0.18, 0.30),
            (mk(0.5, 2.5, 0.05), mk(0.3, 3.4, 0.05), mk(0.2, 4.5, 0.05), 0.25, 0.25),
        ];
        for (s_in, s_out, ej, e_in, e_out) in cases {
            let j_in = sqrt(1.0 - e_in * e_in) * cos(0.5 * e_in);
            let j_out = sqrt(1.0 - e_out * e_out) * cos(0.5 * e_out);
            let (a_in, a_out) = solve_three_body_scatter(&s_in, &s_out, &ej, j_in, j_out).expect("valid 3-body root");
            assert!(a_out > a_in);
            let b_before = s_in.mass / s_in.a + s_out.mass / s_out.a + ej.mass / ej.a;
            let b_expected = b_before + ESCAPER_EXCESS_ENERGY * ej.mass / ej.a;
            let b_after = s_in.mass / a_in + s_out.mass / a_out;
            assert!((b_after - b_expected).abs() < 1e-10 * b_expected, "energy mismatch: {b_expected} vs {b_after}");
            let a_enc = (s_in.mass + s_out.mass + ej.mass) / b_before;
            let l_of = |g: &Draft| g.mass * sqrt(g.a * (1.0 - g.e * g.e)) * cos(g.inclination_sigma.to_radians());
            let l_before = l_of(&s_in) + l_of(&s_out) + l_of(&ej);
            let l_ej = ej.mass * sqrt(2.0 * a_enc + ESCAPER_EXCESS_ENERGY * a_enc * a_enc / ej.a);
            let l_after = s_in.mass * sqrt(a_in) * j_in + s_out.mass * sqrt(a_out) * j_out + l_ej;
            assert!((l_after - l_before).abs() < 1e-10 * l_before, "angular momentum mismatch: {l_before} vs {l_after}");
            assert!(a_out > s_out.a);
        }
        // Infeasible roots must return None cleanly: degenerate j, or circular post-encounter
        // survivors demanding more angular momentum than a highly eccentric initial trio holds.
        let (s_in, s_out, ej) = (mk(1.0, 4.0, 0.05), mk(1.0, 5.5, 0.05), mk(1.0, 7.5, 0.05));
        assert!(solve_three_body_scatter(&s_in, &s_out, &ej, 0.0, 0.9).is_none());
        assert!(solve_three_body_scatter(&s_in, &s_out, &ej, 0.9, 0.0).is_none());
        let (hi_in, hi_out, hi_ej) = (mk(1.0, 4.0, 0.90), mk(1.0, 5.5, 0.90), mk(1.0, 7.5, 0.90));
        assert!(solve_three_body_scatter(&hi_in, &hi_out, &hi_ej, 0.999, 0.999).is_none());
    }

    #[test]
    fn inert_distant_fourth_giant_does_not_redistribute_three_body_survivors() {
        let mk = |m_j: f64, a: f64, e: f64| Draft {
            giant: true,
            inclination_sigma: MUTUAL_INCLINATION_SIGMA_DEG,
            hem: false,
            prim_tag: 0,
            mass: m_j * EARTH_PER_JUPITER,
            radius: 11.2,
            a,
            period: DAYS_PER_YEAR * sqrt(a * a * a),
            e,
        };
        let trio = vec![mk(2.0, 3.0, 0.05), mk(1.2, 4.1, 0.05), mk(0.5, 5.4, 0.05)];
        let distant = mk(1.0, 200.0, 0.04);
        let mut with_distant = trio.clone();
        with_distant.push(distant);

        let mut checked = 0usize;
        for seed in 0..128u64 {
            let mut diag3 = GiantStageCounts::default();
            let mut rng3 = Rng::keyed(seed, b"inert spectator test", &[]);
            let (surv3, _) = sculpt_giants(trio.clone(), 1.0, 5.0, 1.0 / 215.032, &mut rng3, Some(&mut diag3));
            if diag3.three_body_solved != 1 || surv3.len() != 2 {
                continue;
            }
            let mut diag4 = GiantStageCounts::default();
            let mut rng4 = Rng::keyed(seed, b"inert spectator test", &[]);
            let (surv4, _) = sculpt_giants(with_distant.clone(), 1.0, 5.0, 1.0 / 215.032, &mut rng4, Some(&mut diag4));

            assert_eq!(diag4.three_body_solved, 1);
            assert_eq!(diag4.spectator_redistributions, 0);
            assert_eq!(surv4.len(), 3);
            for k in 0..2 {
                assert_eq!(surv3[k].a, surv4[k].a);
                assert_eq!(surv3[k].e, surv4[k].e);
                assert_eq!(surv3[k].inclination_sigma, surv4[k].inclination_sigma);
            }
            assert_eq!(surv4[2].a, distant.a);
            assert_eq!(surv4[2].e, distant.e);
            checked += 1;
        }
        assert!(checked >= 5, "expected at least 5 clean 3-body 2-survivor cases, got {checked}");
    }

    #[test]
    fn giant_mass_split_matches_two_jupiter_masses() {
        let split = giant_mass_split_u();
        assert!(split > 0.0 && split < 1.0);
        let at_split = sample_giant_mass(split);
        assert!((at_split - WIDE_MASS_SPLIT_EARTH).abs() < 1e-11 * WIDE_MASS_SPLIT_EARTH);
        for k in 0..=20 {
            let u = k as f64 / 20.0;
            let lo = sample_giant_mass_in_bin(u, false);
            let hi = sample_giant_mass_in_bin(u, true);
            assert!(lo >= GIANT_MASS.0 && lo < WIDE_MASS_SPLIT_EARTH);
            assert!(hi >= WIDE_MASS_SPLIT_EARTH && hi <= GIANT_MASS.2);
        }
    }
}
