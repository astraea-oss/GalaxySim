//! Planetary systems from completeness-corrected occurrence rates (Python `planets.py`, Phase 4a,
//! planet model 9). Planets are a separate stream keyed by the galaxy seed and the host's ID and
//! never change the stars. Sources and provisional choices: specs/phase-4a-planets.md.

use gx_core::Rng;
use gx_core::rng::{key, normal_cdf, subkey};
use gx_galaxy::Birth;
use gx_galaxy::stellar::{Kind, Star, StellarGrid};
use libm::{acos, cbrt, cos, exp, hypot, log, pow, sin, sqrt};
use serde_json::Value;
use std::f64::consts::PI;
use std::sync::OnceLock;

pub const PLANET_MODEL_VERSION: u32 = 9;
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
/// Intrinsic photoevaporation / core-powered-mass-loss radius valley before post-disc giant
/// impacts partially fill the 1.5–2.0 R⊕ gap (Fulton & Petigura 2018; Petigura et al. 2022;
/// Ho & Van Eylen 2023; Izidoro et al. 2022).
const VALLEY: (f64, f64, f64, f64) = (1.5, 2.0, 100.0, 0.30);
const VALLEY_BELOW: (f64, f64) = (1.0, 1.5);
const VALLEY_ABOVE: (f64, f64) = (2.0, 3.0);
const M_DWARF_TARGET: (f64, f64, f64, f64) = (1.0, 4.0, 200.0, 2.5);
const GRID_RADIUS_BINS: usize = 48;
const GRID_PERIOD_BINS: usize = 72;
const SYSTEM_FRACTION: (f64, f64) = (0.95, 0.51);
const SMALL_PERIOD_LIMIT_DAYS: (f64, f64) = (200.0, 640.0);
const SIZE_CORRELATION: f64 = 0.5;
/// Intra-system radial size-ordering correlation (Ciardi et al. 2013; Millholland et al. 2017;
/// Weiss et al. 2018; Burn et al. 2021): Gaussian-copula correlation between a planet's within-
/// system size residual and its radial rank inside the system, preserving the exact multiset of
/// accepted latent Gaussian size draws and exact Hill spacing during placement.
const SIZE_ORDER_CORRELATION: f64 = 0.88;
/// Gentler radial size-ordering correlation in the outer in-situ oligarchic zone (`P >= p_mig`),
/// where photoevaporation is negligible and temperate feeding-zone ordering is weaker.
const SIZE_ORDER_CORRELATION_OUT: f64 = 0.50;
const MIN_PERIOD_RATIO: f64 = 1.2;
/// Two planets are stable for ever above 2√3 mutual Hill radii (Gladman 1993).
const HILL_STABLE_SPACING: f64 = 3.464_101_615_137_754_6;
/// Lower edge of the shifted log-normal primordial spacing distribution (`K = K_min + ΔK`),
/// giving zero probability mass at the exact 2√3 Hill boundary.
const PRIMORDIAL_HILL_MIN: f64 = HILL_STABLE_SPACING * 1.02;
/// Primordial chain packing (Phase 5c.6 / Izidoro et al. 2017, 2021; Weiss et al. 2018; Burn et
/// al. 2021; Ballard & Johnson 2016): upper-truncated shifted log-normal `(median K, σ_ln(ΔK))`
/// on `(PRIMORDIAL_HILL_MIN, PRIMORDIAL_CHAIN_HILL_MAX]` inside the inner migration zone.
const PRIMORDIAL_CHAIN_HILL_M: (f64, f64) = (12.0, 0.10);
const PRIMORDIAL_CHAIN_HILL_FGK: (f64, f64) = (7.3, 1.18);
const PRIMORDIAL_CHAIN_HILL_MAX: f64 = 65.0;
/// Effective outer semimajor-axis boundary (au) of inner Type I migration pileup (Tanaka et al.
/// 2002; Ida & Lin 2008; Izidoro et al. 2017, 2021; Mulders et al. 2018): ~0.42 au (~100 d at
/// 1 M☉; ~140–180 d at 0.3–0.5 M☉). Beyond this radius, temperate planets finish in-situ
/// oligarchic growth near post-disc stability spacing (~14 R_H; Kokubo & Ida 2002; Chambers 2006).
const MIGRATION_LIMIT_AU: f64 = 0.42;
const OLIGARCHIC_HILL_SPACING: f64 = 14.0;
/// Maximum mutual Hill spacing between adjacent small planets that belong to the same
/// dynamically coupled Pu & Wu (2015) cluster (wider gaps split the system into independent
/// subsystems).
const SMALL_CLUSTER_HILL_MAX: f64 = 25.0;

fn migration_limit_days(host_mass: f64) -> f64 {
    DAYS_PER_YEAR * sqrt(MIGRATION_LIMIT_AU * MIGRATION_LIMIT_AU * MIGRATION_LIMIT_AU / host_mass)
}
const MAX_PLACEMENT_ATTEMPTS: usize = 24;
/// Isolation-mass reference spacing (Kokubo & Ida 1998, 2002; Dawson et al. 2016): chains tighter
/// than ~10 R_H finish gas dispersal as smaller isolation-mass embryos (M_iso ∝ K^{3/2}) that
/// assemble into final-mass planets via post-disc giant impacts.
const K_ISO_REF: f64 = 10.0;
pub const GIANT_CLEARANCE_HILL: f64 = 8.0;
/// Intrinsic Rayleigh eccentricity scale of unbroken dynamically cold multis (Van Eylen et al. 2019;
/// He et al. 2020), before giant-perturbed and surviving stirred multis are mixed in.
const SMALL_ECCENTRICITY_SIGMA: f64 = 0.025;
/// Primordial eccentricity of gap-opening gas giants in protoplanetary discs (Papaloizou et al.
/// 2001; Dunhill et al. 2013; Duffell & Chiang 2015).
const GIANT_PRIMORDIAL_ECCENTRICITY_SIGMA: f64 = 0.055;
/// Intra-system giant mass correlation from shared protoplanetary disc mass budget (Mordasini et
/// al. 2012; Bryan et al. 2016; Weiss et al. 2018).
const GIANT_MASS_CORRELATION: f64 = 0.75;
const SINGLE_ECCENTRICITY_CAP: f64 = 0.8;
const MIN_PERICENTRE_STELLAR_RADII: f64 = 2.0;
/// Modified tidal quality factors Q'_p for Goldreich & Soter (1966) eccentricity circularization:
/// rocky super-Earths (Q' ~ 500) vs volatile-envelope sub-Neptunes (Q' ~ 3×10⁴).
const TIDAL_Q_ROCKY: f64 = 500.0;
const TIDAL_Q_NEPTUNIAN: f64 = 3.0e4;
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
/// Intrinsic mutual inclination dispersion of dynamically cold multi-planet small systems (Fang &
/// Margot 2012: 1.5°–2.5°; Fabrycky et al. 2014; He, Ford & Ragozzine 2019).
const SMALL_INCLINATION_SIGMA_DEG: f64 = 1.75;
/// Primordial inclination dispersion of gap-opening gas giants (decoupled from small-planet cold
/// dispersion so small-planet tuning preserves Model 8 giant dynamics).
const GIANT_INCLINATION_SIGMA_DEG: f64 = 1.5;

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

fn pre_cav_sag13(radius_earth: f64, period_days: f64) -> f64 {
    let (gamma, alpha, beta) = SAG13[usize::from(radius_earth >= SAG13_BREAK_EARTH)];
    let period = period_days.max(SHORT_PERIOD_DAYS);
    gamma * pow(radius_earth, alpha) * pow(period / DAYS_PER_YEAR, beta)
}

fn sag13(radius_earth: f64, period_days: f64) -> f64 {
    let mut density = pre_cav_sag13(radius_earth, period_days);
    if period_days < SHORT_PERIOD_DAYS {
        density *= pow(period_days / SHORT_PERIOD_DAYS, SHORT_PERIOD_SLOPE);
    }
    density
}

struct SmallGrid {
    radii: Vec<f64>,
    periods: Vec<f64>,
    lp0: f64,
    d_ln_r: f64,
    d_ln_p: f64,
    column_totals: Vec<f64>,
    pre_cav_totals: Vec<f64>,
    column_cumulative: Vec<Vec<f64>>,
    m_dwarf_scale: f64,
}

fn column_overlap(grid: &SmallGrid, j: usize, lo: f64, hi: f64) -> f64 {
    if !lo.is_finite() || !hi.is_finite() || hi <= lo || lo <= 0.0 {
        return 0.0;
    }
    let c_lo = grid.lp0 + j as f64 * grid.d_ln_p;
    let c_hi = c_lo + grid.d_ln_p;
    let o_lo = c_lo.max(log(lo));
    let o_hi = c_hi.min(log(hi));
    ((o_hi - o_lo).max(0.0) / grid.d_ln_p).clamp(0.0, 1.0)
}

fn sample_period_in_column(grid: &SmallGrid, j: usize, lo: f64, hi: f64, u: f64) -> f64 {
    let c_lo = grid.lp0 + j as f64 * grid.d_ln_p;
    let c_hi = c_lo + grid.d_ln_p;
    let o_lo = c_lo.max(log(lo.max(SMALL_PERIOD_DAYS.0)));
    let o_hi = c_hi.min(log(hi.max(SMALL_PERIOD_DAYS.0))).max(o_lo);
    exp(o_lo + u.clamp(0.0, 1.0) * (o_hi - o_lo))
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
        let pre_cav_totals: Vec<f64> = periods.iter().map(|&p| radii.iter().map(|&r| pre_cav_sag13(r, p) * d_ln_r * d_ln_p).sum()).collect();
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
        SmallGrid { radii, periods, lp0, d_ln_r, d_ln_p, column_totals, pre_cav_totals, column_cumulative, m_dwarf_scale: target / rate }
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
    rate_low: f64,
    rate_high: f64,
    low: Vec<f64>,
    high: Vec<f64>,
    giant_rate: f64,
    present_giant_rate: f64,
    wide_residual: [[f64; 4]; 2],
}

#[derive(Clone, Copy)]
struct SmallSweepOverride {
    m_median_k: f64,
    m_sigma_delta: f64,
    use_iso: bool,
}

/// Weights under trial while `calibrate` or `m_dwarf_packing_sweep` runs (None: stored calibration).
static TRIAL: std::sync::RwLock<Option<Calibration>> = std::sync::RwLock::new(None);
static SWEEP_OVERRIDE: std::sync::RwLock<Option<SmallSweepOverride>> = std::sync::RwLock::new(None);

fn normalize_shape(weights: &mut [f64], targets: &[f64]) {
    let sum_t: f64 = targets.iter().copied().filter(|&t| t > 0.0).sum();
    if sum_t <= 0.0 {
        return;
    }
    let weighted_sum: f64 = weights.iter().zip(targets).filter(|(_, t)| **t > 0.0).map(|(w, t)| w * t).sum();
    if weighted_sum > 0.0 {
        let norm = weighted_sum / sum_t;
        for (w, &t) in weights.iter_mut().zip(targets) {
            if t > 0.0 {
                *w /= norm;
            } else {
                *w = 1.0;
            }
        }
    }
}

fn calibration() -> Calibration {
    if let Some(trial) = TRIAL.read().unwrap().as_ref() {
        return trial.clone();
    }
    static CALIBRATION: OnceLock<Calibration> = OnceLock::new();
    CALIBRATION
        .get_or_init(|| {
            let v: Value = serde_json::from_str(include_str!("../../../data/planet_calibration.json")).unwrap();
            let weights = |m: &str| v["period_weights"][m].as_array().unwrap().iter().map(|w| w.as_f64().unwrap()).collect();
            let rate = |m: &str| v.get("small_rate").and_then(|r| r.get(m)).and_then(|x| x.as_f64()).unwrap_or(1.0);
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
            Calibration { rate_low: rate("0.6"), rate_high: rate("0.8"), low: weights("0.6"), high: weights("0.8"), giant_rate, present_giant_rate, wide_residual }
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

/// Target small planets per period bin for one host: the scaled SAG13 grid integrated with exact
/// partial-cell overlaps against `PERIOD_WEIGHT_EDGES` and `small_period_limit(host_mass)`.
pub fn small_targets(host_mass: f64) -> Vec<f64> {
    let grid = small_grid();
    let scale = small_rate_scale(host_mass);
    let limit = small_period_limit(host_mass);
    let bins = PERIOD_WEIGHT_EDGES.len() - 1;
    let mut targets = vec![0.0; bins];
    for j in 0..grid.periods.len() {
        let total = scale * grid.column_totals[j];
        if total <= 0.0 {
            continue;
        }
        for b in 0..bins {
            let b_lo = PERIOD_WEIGHT_EDGES[b];
            let b_hi = PERIOD_WEIGHT_EDGES[b + 1].min(limit);
            if b_hi > b_lo {
                let frac = column_overlap(grid, j, b_lo, b_hi);
                if frac > 0.0 {
                    targets[b] += total * frac;
                }
            }
        }
    }
    targets
}

/// Stage B M-dwarf packing feasibility sweep: measures surviving 80–160 d and 1–4 R⊕ (< 200 d)
/// occurrence, placement efficiency, and merger losses across primordial M-dwarf spacing `(K_med, σ)`
/// and multiplicity scales on calibration hosts before optimizing shape weights.
pub fn m_dwarf_packing_sweep(hosts: &[(u64, Birth, Vec<Birth>, Star)]) -> Value {
    let m_hosts: Vec<_> = hosts.iter().filter(|h| (0.075..0.6).contains(&h.1.initial_mass) && h.3.kind == Kind::M).collect();
    let bins = PERIOD_WEIGHT_EDGES.len() - 1;
    let mut targets = vec![0.0; bins];
    for (_, birth, _, _) in &m_hosts {
        for (t, x) in targets.iter_mut().zip(small_targets(birth.initial_mass)) {
            *t += x;
        }
    }
    let target_per_host: Vec<f64> = targets.iter().map(|t| t / m_hosts.len().max(1) as f64).collect();
    let mut rows = Vec::new();
    let base = calibration();
    for &use_iso in &[false, true] {
        for &m_median_k in &[7.0, 8.0, 8.5, 9.5, 10.5, 12.0, 14.0, 16.0] {
            for &m_sigma_delta in &[0.25, 0.35] {
                for &rate_low in &[1.5, 2.5, 4.0, 6.0] {
                    let mut trial = base.clone();
                    trial.rate_low = rate_low;
                    trial.low = vec![1.0; bins];
                    *TRIAL.write().unwrap() = Some(trial);
                    *SWEEP_OVERRIDE.write().unwrap() = Some(SmallSweepOverride { m_median_k, m_sigma_delta, use_iso });
                    let mut counts = vec![0.0; bins];
                    let mut placed_counts = vec![0.0; bins];
                    let (mut proposed, mut placed, mut mergers, mut final_1_4) = (0.0, 0.0, 0.0, 0.0);
                    for (seed, birth, system, star) in &m_hosts {
                        if !host_suppressed(*seed, birth, system) {
                            let mut s_rng = Rng::from_key(subkey(&host_key(*seed, &birth.id()), b"small", &[]));
                            for p in draw_small(&mut s_rng, birth.initial_mass) {
                                placed_counts[period_bin(p.1)] += 1.0;
                            }
                        }
                        let mut trace = SmallHostTrace::default();
                        let (planets, _) = planets_and_scatters_small_trace(*seed, birth, system, star, None, &mut trace);
                        proposed += trace.proposed as f64;
                        placed += trace.placed as f64;
                        mergers += trace.sculpt_mergers as f64;
                        for p in planets.iter().filter(|p| p.population == Population::Small) {
                            counts[period_bin(p.period_days)] += 1.0;
                            if (1.0..4.0).contains(&p.radius_earth) && p.period_days < 200.0 {
                                final_1_4 += 1.0;
                            }
                        }
                    }
                    let n = m_hosts.len().max(1) as f64;
                    let per_host: Vec<f64> = counts.iter().map(|c| c / n).collect();
                    let placed_per_host: Vec<f64> = placed_counts.iter().map(|c| c / n).collect();
                    rows.push(serde_json::json!({
                        "use_iso": use_iso,
                        "m_median_k": m_median_k,
                        "m_sigma_delta": m_sigma_delta,
                        "rate_low": rate_low,
                        "placed_80_160": placed_per_host[6],
                        "placed_ratio_80_160": placed_per_host[6] / target_per_host[6].max(1e-9),
                        "placed_all_small": placed_counts.iter().sum::<f64>() / n,
                        "surv_80_160": per_host[6],
                        "target_80_160": target_per_host[6],
                        "ratio_80_160": per_host[6] / target_per_host[6].max(1e-9),
                        "surv_1_4_lt200": final_1_4 / n,
                        "surv_all_small": counts.iter().sum::<f64>() / n,
                        "target_all_small": target_per_host.iter().sum::<f64>(),
                        "placement_eff": placed / proposed.max(1.0),
                        "mergers_per_m": mergers / n,
                        "per_bin": per_host,
                        "placed_per_bin": placed_per_host,
                    }));
                }
            }
        }
    }
    *SWEEP_OVERRIDE.write().unwrap() = None;
    *TRIAL.write().unwrap() = None;
    serde_json::json!({
        "m_hosts": m_hosts.len(),
        "target_per_host": target_per_host,
        "rows": rows,
    })
}

/// Iterate the input weights until the planets that come out (after placement, sculpting, giant
/// clearing and companions) match the occurrence targets: decoupled scalar `small_rate` and
/// target-weighted normalized `period_weights` on M dwarfs and on F, G and K stars (companions
/// included), one giant rate on 0.8–1.5 M☉ F, G and K hosts, and the 32–300 au residual
/// wide-giant fractions over `wide_hosts` (or `hosts` if empty).
/// `hosts`: (seed, host, its system's members, host today), from seeds the benchmarks never use.
pub fn calibrate(hosts: &[(u64, Birth, Vec<Birth>, Star)], wide_hosts: &[(u64, Birth, Vec<Birth>, Star)], rounds: usize) -> Value {
    let bins = PERIOD_WEIGHT_EDGES.len() - 1;
    let mut trial = Calibration {
        rate_low: 1.5,
        rate_high: 1.5,
        low: vec![1.0; bins],
        high: vec![1.0; bins],
        giant_rate: 1.0,
        present_giant_rate: 0.6,
        wide_residual: [[1.0; 4]; 2],
    };
    let fgk = |k: Kind| matches!(k, Kind::F | Kind::G | Kind::K);
    let classes: Vec<Vec<&(u64, Birth, Vec<Birth>, Star)>> = SMALL_CLASSES
        .iter()
        .map(|&((lo, hi), want_fgk)| hosts.iter().filter(|h| (lo..hi).contains(&h.1.initial_mass) && if want_fgk { fgk(h.3.kind) } else { h.3.kind == Kind::M }).collect())
        .collect();
    let class_targets: Vec<Vec<f64>> = classes
        .iter()
        .map(|members| {
            let mut targets = vec![0.0; bins];
            for (_, birth, _, _) in members {
                for (t, x) in targets.iter_mut().zip(small_targets(birth.initial_mass)) {
                    *t += x;
                }
            }
            targets
        })
        .collect();
    let giant_pool = if wide_hosts.is_empty() { hosts } else { wide_hosts };
    let survey: Vec<_> = giant_pool.iter().filter(|h| (SURVEY_HOST_MASS.0..SURVEY_HOST_MASS.1).contains(&h.1.initial_mass) && fgk(h.3.kind)).collect();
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

    let eval_small_class = |t_cal: &Calibration, class: usize| -> (Vec<f64>, f64) {
        *TRIAL.write().unwrap() = Some(t_cal.clone());
        let mut counts = vec![0.0; bins];
        let mut m_window = 0.0;
        for (seed, birth, system, star) in &classes[class] {
            for p in planets_for_host(*seed, birth, system, star, None) {
                if p.population == Population::Small {
                    counts[period_bin(p.period_days)] += 1.0;
                    if class == 0 && (1.0..4.0).contains(&p.radius_earth) && p.period_days < 200.0 {
                        m_window += 1.0;
                    }
                }
            }
        }
        (counts, m_window / classes[class].len().max(1) as f64)
    };
    let score_residuals = |counts: &[f64], targets: &[f64]| -> (f64, Vec<f64>) {
        let mut max_err = 0.0_f64;
        let mut rels = Vec::with_capacity(bins);
        for (&m, &t) in counts.iter().zip(targets) {
            if t > 0.0 {
                let rel = (m - t) / t;
                rels.push(rel);
                if t >= 100.0 {
                    max_err = max_err.max(rel.abs());
                }
            } else {
                rels.push(0.0);
            }
        }
        (max_err, rels)
    };

    let mut history = Vec::new();
    let mut small_history = [Vec::new(), Vec::new()];
    let mut best_small = [(f64::INFINITY, trial.rate_low, trial.low.clone()), (f64::INFINITY, trial.rate_high, trial.high.clone())];

    // Calibrate giant rate first (giants are RNG-independent of small planets, while small-planet
    // clearing depends on giants).
    let giant_rounds = rounds.min(6);
    for round in 0..giant_rounds {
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
        history.push(serde_json::json!({"round": round, "giants_2_8_au": giants, "phase_4a_giants": giants, "giant_rate": trial.giant_rate}));
        trial.giant_rate *= pow(target / giants.max(1e-9), if round == 0 { 1.0 } else { 0.5 });
    }
    // Fresh final giant evaluation matching stored giant_rate.
    *TRIAL.write().unwrap() = Some(trial.clone());
    let final_giants: f64 = survey
        .iter()
        .map(|(seed, birth, system, star)| {
            planets_for_host(*seed, birth, system, star, None)
                .iter()
                .filter(|p| p.population == Population::Giant && (lo..hi).contains(&p.semimajor_au) && (30.0..=6000.0).contains(&p.minimum_mass_earth()))
                .count() as f64
        })
        .sum::<f64>()
        / survey.len() as f64;
    history.push(serde_json::json!({"round": giant_rounds, "giants_2_8_au": final_giants, "phase_4a_giants": final_giants, "giant_rate": trial.giant_rate}));

    // Calibrate decoupled small-planet scalar rate and target-weighted shape weights.
    for round in 0..rounds {
        for class in 0..2 {
            let (counts, m_win) = eval_small_class(&trial, class);
            let targets = &class_targets[class];
            let (max_err, rels) = score_residuals(&counts, targets);
            let sum_t: f64 = targets.iter().sum();
            let sum_m: f64 = counts.iter().sum();
            let cur_rate = if class == 0 { trial.rate_low } else { trial.rate_high };
            let cur_weights = if class == 0 { trial.low.clone() } else { trial.high.clone() };
            let mut zero_bins = Vec::new();
            for (b, (&t, &m)) in targets.iter().zip(&counts).enumerate() {
                if t > 0.0 && m == 0.0 {
                    zero_bins.push(b);
                }
            }
            small_history[class].push(serde_json::json!({
                "round": round,
                "rate": cur_rate,
                "weights": cur_weights,
                "counts": counts,
                "targets": targets,
                "rel_residuals": rels,
                "max_resolved_rel_err": max_err,
                "total_rel_err": if sum_t > 0.0 { (sum_m - sum_t) / sum_t } else { 0.0 },
                "zero_count_bins": zero_bins,
                "m_1_4_lt200": if class == 0 { Value::from(m_win) } else { Value::Null },
            }));
            if max_err < best_small[class].0 {
                best_small[class] = (max_err, cur_rate, cur_weights);
            }
            let damp = if round == 0 { 0.65 } else { 0.45 };
            let (rate, weights) = if class == 0 { (&mut trial.rate_low, &mut trial.low) } else { (&mut trial.rate_high, &mut trial.high) };
            if sum_t > 0.0 && sum_m > 0.0 {
                *rate = (*rate * pow(sum_t / sum_m, damp)).clamp(0.1, 20.0);
                for ((w, &t), &m) in weights.iter_mut().zip(targets).zip(&counts) {
                    if t > 0.0 {
                        let ratio = if m > 0.0 { (t / sum_t) / (m / sum_m) } else { 2.0 };
                        *w = (*w * pow(ratio, damp)).clamp(1e-2, 50.0);
                    }
                }
                normalize_shape(weights, targets);
            }
        }
    }
    // Evaluate the final updated weights too, then retain the best iteration per class.
    let mut final_small_eval = [Value::Null, Value::Null];
    for class in 0..2 {
        let (counts, m_win) = eval_small_class(&trial, class);
        let targets = &class_targets[class];
        let (max_err, rels) = score_residuals(&counts, targets);
        let cur_rate = if class == 0 { trial.rate_low } else { trial.rate_high };
        let cur_weights = if class == 0 { trial.low.clone() } else { trial.high.clone() };
        if max_err < best_small[class].0 {
            best_small[class] = (max_err, cur_rate, cur_weights);
        }
        if class == 0 {
            trial.rate_low = best_small[0].1;
            trial.low = best_small[0].2.clone();
        } else {
            trial.rate_high = best_small[1].1;
            trial.high = best_small[1].2.clone();
        }
        // Fresh evaluation of the actually selected best parameters.
        let (b_counts, b_m_win) = eval_small_class(&trial, class);
        let (b_max_err, b_rels) = score_residuals(&b_counts, targets);
        let sum_t: f64 = targets.iter().sum();
        let sum_m: f64 = b_counts.iter().sum();
        final_small_eval[class] = serde_json::json!({
            "rate": if class == 0 { trial.rate_low } else { trial.rate_high },
            "weights": if class == 0 { &trial.low } else { &trial.high },
            "counts": b_counts,
            "targets": targets,
            "rel_residuals": b_rels,
            "max_resolved_rel_err": b_max_err,
            "total_rel_err": if sum_t > 0.0 { (sum_m - sum_t) / sum_t } else { 0.0 },
            "m_1_4_lt200": if class == 0 { Value::from(b_m_win) } else { Value::Null },
            "last_round_max_resolved_rel_err": max_err,
            "last_round_m_1_4_lt200": if class == 0 { Value::from(m_win) } else { Value::Null },
            "last_round_rel_residuals": rels,
        });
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
        "small_rate": {"0.6": trial.rate_low, "0.8": trial.rate_high},
        "period_weights": {"0.6": trial.low, "0.8": trial.high},
        "small_final": {"0.6": final_small_eval[0], "0.8": final_small_eval[1]},
        "small_history": {"0.6": small_history[0], "0.8": small_history[1]},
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

/// Interpolated scalar multiplicity rate and target-weighted normalized period-bin shape weights.
fn small_rate_and_shape(host_mass: f64) -> (f64, Vec<f64>) {
    let c = calibration();
    let t = (log(host_mass / CALIBRATION_MASSES.0) / log(CALIBRATION_MASSES.1 / CALIBRATION_MASSES.0)).clamp(0.0, 1.0);
    let rate = exp((1.0 - t) * log(c.rate_low.max(1e-6)) + t * log(c.rate_high.max(1e-6)));
    let mut shape: Vec<f64> = c.low.iter().zip(&c.high).map(|(a, b)| exp((1.0 - t) * log(a.max(1e-6)) + t * log(b.max(1e-6)))).collect();
    let targets = small_targets(host_mass);
    normalize_shape(&mut shape, &targets);
    (rate, shape)
}

/// Pre-cavity base column intensities (before applying the disc cavity `p_cav`), weighted by the
/// decoupled scalar rate and target-weighted normalized shape weights.
fn pre_cav_weighted_columns(host_mass: f64) -> (Vec<f64>, f64) {
    let grid = small_grid();
    let (rate, shape) = small_rate_and_shape(host_mass);
    let scale = small_rate_scale(host_mass) * rate;
    let limit = small_period_limit(host_mass);
    let mut pre_cols = vec![0.0; grid.periods.len()];
    let mut expected_uncond = 0.0;
    for j in 0..grid.periods.len() {
        let overlap = column_overlap(grid, j, SMALL_PERIOD_DAYS.0, limit);
        if overlap <= 0.0 {
            continue;
        }
        let b = period_bin(grid.periods[j]);
        let w = shape[b];
        pre_cols[j] = scale * w * grid.pre_cav_totals[j];
        expected_uncond += scale * w * grid.column_totals[j] * overlap;
    }
    (pre_cols, expected_uncond)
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

fn compatible_hill(candidate: Small, placed: &[Small], star_mass_earth: f64, min_hill: f64, min_period_ratio: f64) -> bool {
    placed.iter().all(|&other| {
        let (inner, outer) = if candidate.1 <= other.1 { (candidate, other) } else { (other, candidate) };
        outer.1 / inner.1 >= min_period_ratio && mutual_hill_spacing((inner.2, inner.3), (outer.2, outer.3), star_mass_earth) + 1e-9 >= min_hill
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

fn period_column(grid: &SmallGrid, period: f64) -> usize {
    if !period.is_finite() || period <= SMALL_PERIOD_DAYS.0 {
        return 0;
    }
    let idx = ((log(period) - grid.lp0) / grid.d_ln_p).floor() as isize;
    idx.clamp(0, (GRID_PERIOD_BINS - 1) as isize) as usize
}

fn hill_step_period(from_a: f64, m_pair: f64, k_pair: f64, host_mass: f64, p_lo: f64, p_hi: f64, outward: bool) -> Option<(f64, f64)> {
    let star_mass_earth = host_mass * EARTH_PER_SUN;
    let half = k_pair * cbrt(m_pair / (3.0 * star_mass_earth)) / 2.0;
    if half >= 0.95 {
        return None;
    }
    let a = if outward { from_a * (1.0 + half) / (1.0 - half) } else { from_a * (1.0 - half) / (1.0 + half) };
    let p = DAYS_PER_YEAR * sqrt(a * a * a / host_mass);
    (p >= p_lo && p < p_hi).then_some((a, p))
}

fn draw_radius_mass(grid: &SmallGrid, col: usize, size_u: f64, rng: &mut Rng) -> (f64, f64) {
    let i = grid.column_cumulative[col].partition_point(|&c| c <= size_u).min(GRID_RADIUS_BINS - 1);
    let radius = exp(log(grid.radii[i]) + (rng.random() - 0.5) * grid.d_ln_r);
    let mass = small_mass(radius, rng);
    (radius, mass)
}

/// The host's inner small planets, ordered outward. Protoplanets migrate into compact chains
/// truncated at an independent magnetospheric disc cavity `p_cav` and spaced by a disc-level
/// shifted log-normal Hill separation (Izidoro et al. 2017, 2021; Weiss et al. 2018; Lee &
/// Chiang 2017).
pub fn draw_small(rng: &mut Rng, host_mass: f64) -> Vec<Small> {
    draw_small_traced(rng, host_mass, None)
}

fn draw_small_traced(rng: &mut Rng, host_mass: f64, mut trace: Option<&mut SmallHostTrace>) -> Vec<Small> {
    let (pre_cols, expected_uncond) = pre_cav_weighted_columns(host_mass);
    if let Some(t) = trace.as_deref_mut() {
        t.expected = expected_uncond;
    }
    if expected_uncond <= 0.0 {
        return vec![];
    }
    let fraction = system_fraction(host_mass).min(expected_uncond);
    if rng.random() >= fraction {
        return vec![];
    }
    let grid = small_grid();
    let star_mass_earth = host_mass * EARTH_PER_SUN;
    let p_min = SMALL_PERIOD_DAYS.0;
    let p_max = small_period_limit(host_mass);
    let p_mig = p_max.min(migration_limit_days(host_mass));

    // Independent magnetospheric inner disc cavity (Lee & Chiang 2017; Mulders et al. 2015):
    // P_cav ~ 10 U^{1/2} on [p_min, 10 d], so Pr(P_cav <= P) = min(P / 10, 1)^2 matches SAG13's
    // short-period drop-off identically when integrating the pre-cavity density over [P_cav, p_max).
    let p_cav = (SHORT_PERIOD_DAYS * pow(rng.random(), 1.0 / SHORT_PERIOD_SLOPE)).max(p_min);
    let mut col_in = vec![0.0; pre_cols.len()];
    let mut col_out = vec![0.0; pre_cols.len()];
    let out_lo = p_mig.max(p_cav);
    for j in 0..pre_cols.len() {
        let w = pre_cols[j];
        if w <= 0.0 {
            continue;
        }
        col_in[j] = w * column_overlap(grid, j, p_cav, p_mig);
        col_out[j] = w * column_overlap(grid, j, out_lo, p_max);
    }
    let expected_in: f64 = col_in.iter().sum();
    let expected_out: f64 = col_out.iter().sum();

    let count_in = if expected_in > 0.0 { rng.poisson((expected_in / fraction).max(0.0)) } else { 0 };
    let count_out = if expected_out > 0.0 { rng.poisson((expected_out / fraction).max(0.0)) } else { 0 };
    if let Some(t) = trace.as_deref_mut() {
        t.proposed = (count_in + count_out) as usize;
    }
    if count_in == 0 && count_out == 0 {
        return vec![];
    }

    let shared = rng.gauss(0.0, 1.0);
    let sweep = *SWEEP_OVERRIDE.read().unwrap();
    let (m_med_k, m_sig_delta, use_iso_flag) = match sweep {
        Some(ov) => (ov.m_median_k, ov.m_sigma_delta, ov.use_iso),
        None => (PRIMORDIAL_CHAIN_HILL_M.0, PRIMORDIAL_CHAIN_HILL_M.1, true),
    };
    // Smooth primordial disc-packing transition across the M/K boundary (0.48–0.62 M☉):
    // M dwarfs follow compact, near-uniform chains (Ballard & Johnson 2016; Burn et al. 2021),
    // while K/G/F stars span the broader FGK spacing distribution.
    let fgk = (log(host_mass / 0.48) / log(0.62 / 0.48)).clamp(0.0, 1.0);
    let delta_m = (m_med_k - PRIMORDIAL_HILL_MIN).max(1e-3);
    let delta_fgk = (PRIMORDIAL_CHAIN_HILL_FGK.0 - PRIMORDIAL_HILL_MIN).max(1e-3);
    let mu_delta = (1.0 - fgk) * log(delta_m) + fgk * log(delta_fgk);
    let sig_delta = (1.0 - fgk) * m_sig_delta + fgk * PRIMORDIAL_CHAIN_HILL_FGK.1;
    let max_delta = PRIMORDIAL_CHAIN_HILL_MAX - PRIMORDIAL_HILL_MIN;
    let mut k_disc = PRIMORDIAL_HILL_MIN + exp(mu_delta).min(max_delta);
    for _ in 0..32 {
        let delta = exp(mu_delta + rng.gauss(0.0, sig_delta));
        if delta <= max_delta {
            k_disc = PRIMORDIAL_HILL_MIN + delta;
            break;
        }
    }
    // Kokubo & Ida (1998, 2002) / Dawson et al. (2016): tighter migrated chains finish gas dispersal
    // as lighter isolation-mass embryos (M_iso ∝ K^{3/2}) that assemble via post-disc giant impacts.
    let f_iso = if use_iso_flag && count_in >= 2 {
        pow((k_disc / K_ISO_REF).min(1.0), 1.5)
    } else {
        1.0
    };

    let draw_size = |rng: &mut Rng| -> (f64, f64) {
        let eps = rng.gauss(0.0, 1.0);
        (sqrt(SIZE_CORRELATION) * shared + sqrt(1.0 - SIZE_CORRELATION) * eps, eps)
    };
    let draw_embryo = |col: usize, size_u: f64, rng: &mut Rng| -> (f64, f64) {
        let (r_t, m_t) = draw_radius_mass(grid, col, size_u, rng);
        if f_iso >= 0.999 {
            return (r_t, m_t);
        }
        let m = (m_t * f_iso).max(0.05);
        // Lighter cores with H/He envelopes retain puffed scale heights (Lopez & Fortney 2014),
        // while rocky embryos shrink along the rocky mass-radius branch.
        let r = if r_t >= VALLEY.1 { r_t } else { rocky_radius(m).min(r_t) };
        (r.min(SMALL_RADIUS.1), m)
    };

    let n_in = count_in as usize;
    let n_out = count_out as usize;
    let mut placed: Vec<Small> = Vec::new();
    // Inner Type I migration zone (p_cav <= P < p_mig): compact migrated chain anchored in col_in
    // with local boundary thinning so blocked ends do not force inward overflow.
    if n_in > 0 && expected_in > 0.0 {
        let anchor_col = sample_column(&col_in, rng.random());
        let anchor_p = sample_period_in_column(grid, anchor_col, p_cav, p_mig, rng.random());
        let (anchor_z, anchor_eps) = draw_size(rng);
        let (anchor_r, anchor_m) = draw_embryo(anchor_col, normal_cdf(anchor_z), rng);
        let anchor_a = cbrt(host_mass * (anchor_p / DAYS_PER_YEAR) * (anchor_p / DAYS_PER_YEAR));
        placed.push((anchor_r, anchor_p, anchor_m, anchor_a));
        let mut in_ze: Vec<(f64, f64)> = vec![(anchor_z, anchor_eps)];

        for _ in 1..n_in {
            let (z_base, eps) = draw_size(rng);
            let size_u = normal_cdf(z_base);
            let k_pair = (PRIMORDIAL_HILL_MIN + (k_disc - PRIMORDIAL_HILL_MIN) * rng.uniform(0.85, 1.15))
                .clamp(HILL_STABLE_SPACING, PRIMORDIAL_CHAIN_HILL_MAX);
            let mut propose = |outward: bool| -> Option<(Small, f64)> {
                let from = if outward { placed[placed.len() - 1] } else { placed[0] };
                let (_, p_est) = hill_step_period(from.3, 2.0 * from.2, k_pair, host_mass, p_cav, p_mig, outward)?;
                let col = period_column(grid, p_est);
                let (radius, mass) = draw_embryo(col, size_u, rng);
                let (a, period) = hill_step_period(from.3, from.2 + mass, k_pair, host_mass, p_cav, p_mig, outward)?;
                let candidate = (radius, period, mass, a);
                if !compatible_hill(candidate, &placed, star_mass_earth, HILL_STABLE_SPACING, 1.05) {
                    return None;
                }
                let w = col_in[period_column(grid, period)];
                (w > 0.0).then_some((candidate, w))
            };
            let cand_out = propose(true);
            let cand_in = propose(false);
            match (cand_out, cand_in) {
                (Some((co, w_out)), Some((ci, w_in))) => {
                    if rng.random() * (w_out + w_in) < w_out {
                        placed.push(co);
                        in_ze.push((z_base, eps));
                    } else {
                        placed.insert(0, ci);
                        in_ze.insert(0, (z_base, eps));
                    }
                }
                (Some((co, _)), None) => {
                    if rng.random() < 0.5 {
                        placed.push(co);
                        in_ze.push((z_base, eps));
                    }
                }
                (None, Some((ci, _))) => {
                    if rng.random() < 0.5 {
                        placed.insert(0, ci);
                        in_ze.insert(0, (z_base, eps));
                    }
                }
                (None, None) => break,
            }
        }

        // Apply intra-system radial size ordering to the actually placed migrated chain via a pure
        // Gaussian-copula permutation of `in_ze` (zero tail truncation, exact N(0,1) marginal),
        // then rebuild from `placed[0]` using the exact original pair Hill spacings (with scale-
        // invariant uniform period shift if the outer edge crosses `p_mig`).
        let m = placed.len();
        if m >= 2 && SIZE_ORDER_CORRELATION > 0.0 {
            let orig_k: Vec<f64> = placed
                .windows(2)
                .map(|w| mutual_hill_spacing((w[0].2, w[0].3), (w[1].2, w[1].3), star_mass_earth))
                .collect();
            let order_noise = sqrt((1.0 - SIZE_ORDER_CORRELATION * SIZE_ORDER_CORRELATION).max(0.0));
            let mut keyed: Vec<(f64, f64)> = in_ze
                .iter()
                .map(|&(z, eps)| (SIZE_ORDER_CORRELATION * eps + order_noise * rng.gauss(0.0, 1.0), z))
                .collect();
            keyed.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut rebuilt: Vec<Small> = Vec::with_capacity(m);
            let col0 = period_column(grid, placed[0].1);
            let (r0, m0) = draw_embryo(col0, normal_cdf(keyed[0].1), rng);
            rebuilt.push((r0, placed[0].1, m0, placed[0].3));
            let mut ok = true;
            for idx in 1..m {
                let from = rebuilt[idx - 1];
                let k_p = orig_k[idx - 1];
                if let Some((_, p_est)) = hill_step_period(from.3, 2.0 * from.2, k_p, host_mass, p_cav, p_mig * 4.0, true) {
                    let col = period_column(grid, p_est.min(p_mig * 0.999));
                    let (r, mass) = draw_embryo(col, normal_cdf(keyed[idx].1), rng);
                    if let Some((a, per)) = hill_step_period(from.3, from.2 + mass, k_p, host_mass, p_cav, p_mig * 4.0, true) {
                        rebuilt.push((r, per, mass, a));
                        continue;
                    }
                }
                ok = false;
                break;
            }
            if ok && rebuilt[m - 1].1 >= p_mig {
                let scale_p = placed[m - 1].1 / rebuilt[m - 1].1;
                if rebuilt[0].1 * scale_p >= p_cav {
                    let scale_a = pow(scale_p, 2.0 / 3.0);
                    for p in &mut rebuilt {
                        p.1 *= scale_p;
                        p.3 *= scale_a;
                    }
                } else {
                    ok = false;
                }
            }
            if ok
                && rebuilt[0].1 >= p_cav
                && rebuilt[m - 1].1 < p_mig
                && rebuilt.windows(2).all(|w| {
                    w[1].1 >= w[0].1 * 1.05
                        && mutual_hill_spacing((w[0].2, w[0].3), (w[1].2, w[1].3), star_mass_earth) >= HILL_STABLE_SPACING
                })
            {
                placed = rebuilt;
            }
        }
    }

    // Outer in-situ oligarchic zone (max(p_mig, p_cav) <= P < p_max): embryos finish near
    // post-disc oligarchic stability spacing with gentle within-zone feeding-zone size ordering.
    if n_out > 0 && expected_out > 0.0 {
        let n_inner_placed = placed.len();
        let mut out_ze: Vec<(f64, f64)> = Vec::new();
        for _ in 0..n_out {
            let (z_base, eps) = draw_size(rng);
            let size_u = normal_cdf(z_base);
            for _ in 0..MAX_PLACEMENT_ATTEMPTS {
                let j = sample_column(&col_out, rng.random());
                let period = sample_period_in_column(grid, j, out_lo, p_max, rng.random());
                let (radius, mass) = draw_radius_mass(grid, j, size_u, rng);
                let a = cbrt(host_mass * (period / DAYS_PER_YEAR) * (period / DAYS_PER_YEAR));
                let candidate = (radius, period, mass, a);
                if compatible_hill(candidate, &placed, star_mass_earth, OLIGARCHIC_HILL_SPACING, MIN_PERIOD_RATIO) {
                    placed.push(candidate);
                    out_ze.push((z_base, eps));
                    break;
                }
            }
        }
        let m_out = out_ze.len();
        if m_out >= 2 && SIZE_ORDER_CORRELATION_OUT > 0.0 {
            let mut out_pairs: Vec<(Small, f64, f64)> = placed
                .drain(n_inner_placed..)
                .zip(out_ze)
                .map(|(p, (z, e))| (p, z, e))
                .collect();
            out_pairs.sort_by(|a, b| a.0.1.total_cmp(&b.0.1));
            let orig_out: Vec<Small> = out_pairs.iter().map(|&(p, _, _)| p).collect();
            let orig_k: Vec<f64> = orig_out
                .windows(2)
                .map(|w| mutual_hill_spacing((w[0].2, w[0].3), (w[1].2, w[1].3), star_mass_earth))
                .collect();
            let order_noise = sqrt((1.0 - SIZE_ORDER_CORRELATION_OUT * SIZE_ORDER_CORRELATION_OUT).max(0.0));
            let mut keyed: Vec<(f64, f64)> = out_pairs
                .iter()
                .map(|&(_, z, eps)| (SIZE_ORDER_CORRELATION_OUT * eps + order_noise * rng.gauss(0.0, 1.0), z))
                .collect();
            keyed.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut rebuilt: Vec<Small> = Vec::with_capacity(m_out);
            let col0 = period_column(grid, orig_out[0].1);
            let (r0, m0) = draw_radius_mass(grid, col0, normal_cdf(keyed[0].1), rng);
            rebuilt.push((r0, orig_out[0].1, m0, orig_out[0].3));
            let mut ok = true;
            for idx in 1..m_out {
                let from = rebuilt[idx - 1];
                let k_p = orig_k[idx - 1];
                if let Some((_, p_est)) = hill_step_period(from.3, 2.0 * from.2, k_p, host_mass, out_lo, p_max * 4.0, true) {
                    let col = period_column(grid, p_est.min(p_max * 0.999));
                    let (r, mass) = draw_radius_mass(grid, col, normal_cdf(keyed[idx].1), rng);
                    if let Some((a, per)) = hill_step_period(from.3, from.2 + mass, k_p, host_mass, out_lo, p_max * 4.0, true) {
                        rebuilt.push((r, per, mass, a));
                        continue;
                    }
                }
                ok = false;
                break;
            }
            if ok && rebuilt[m_out - 1].1 >= p_max {
                let scale_p = orig_out[m_out - 1].1 / rebuilt[m_out - 1].1;
                if rebuilt[0].1 * scale_p >= out_lo {
                    let scale_a = pow(scale_p, 2.0 / 3.0);
                    for p in &mut rebuilt {
                        p.1 *= scale_p;
                        p.3 *= scale_a;
                    }
                } else {
                    ok = false;
                }
            }
            let fits_inner = ok
                && rebuilt[0].1 >= out_lo
                && rebuilt[m_out - 1].1 < p_max
                && compatible_hill(rebuilt[0], &placed, star_mass_earth, OLIGARCHIC_HILL_SPACING, MIN_PERIOD_RATIO)
                && rebuilt.windows(2).all(|w| {
                    w[1].1 >= w[0].1 * MIN_PERIOD_RATIO
                        && mutual_hill_spacing((w[0].2, w[0].3), (w[1].2, w[1].3), star_mass_earth) >= OLIGARCHIC_HILL_SPACING * 0.98
                });
            if fits_inner {
                placed.extend(rebuilt);
            } else {
                placed.extend(orig_out);
            }
        }
    }
    if let Some(t) = trace.as_deref_mut() {
        t.placed = placed.len();
    }
    placed.sort_by(|a, b| a.1.total_cmp(&b.1));
    placed
}

/// Rocky core mass–radius branch (Chen & Kipping 2017 Terran slope; matches Zeng et al. 2019 to ~1%).
fn rocky_radius(mass_earth: f64) -> f64 {
    pow(mass_earth.max(1e-6), SLOPES[0])
}

/// Goldreich & Soter (1966) tidal eccentricity circularization timescale (years) for a small planet.
fn small_tidal_circ_yr(a_au: f64, period_days: f64, mass_earth: f64, radius_earth: f64, host_mass: f64) -> f64 {
    let q_prime = if radius_earth <= rocky_radius(mass_earth) * 1.15 { TIDAL_Q_ROCKY } else { TIDAL_Q_NEPTUNIAN };
    let star_mass_earth = host_mass * EARTH_PER_SUN;
    let a_over_rp = a_au * EARTH_RADII_PER_AU / radius_earth.max(1e-3);
    let p_yr = period_days / DAYS_PER_YEAR;
    (4.0 / 63.0) * q_prime * (mass_earth / star_mass_earth) * pow(a_over_rp, 5.0) * (p_yr / (2.0 * PI))
}

/// Critical collision AMD C_c(alpha, gamma) * Lambda_2 for an adjacent pair (Laskar & Petit 2017,
/// Eq. 35): minimum angular momentum deficit required for apocentre/pericentre crossing
/// a_1(1 + e_1) = a_2(1 - e_2).
fn pair_critical_amd(m1: f64, a1: f64, m2: f64, a2: f64) -> f64 {
    if a2 <= a1 || m1 <= 0.0 || m2 <= 0.0 {
        return 0.0;
    }
    let alpha = a1 / a2;
    let gamma = m1 / m2;
    let lambda2 = m2 * sqrt(a2);
    let mut lo = 0.0;
    let mut hi = ((1.0 - alpha) / alpha).min(0.999_999);
    for _ in 0..20 {
        let e1 = 0.5 * (lo + hi);
        let e2 = 1.0 - alpha - alpha * e1;
        if e2 <= 0.0 {
            hi = e1;
            continue;
        }
        let lhs = gamma * sqrt(alpha) * e1 / sqrt((1.0 - e1 * e1).max(1e-12));
        let rhs = alpha * e2 / sqrt((1.0 - e2 * e2).max(1e-12));
        if lhs < rhs {
            lo = e1;
        } else {
            hi = e1;
        }
    }
    let e1 = 0.5 * (lo + hi);
    let e2 = (1.0 - alpha - alpha * e1).clamp(0.0, 0.999_999);
    let c = gamma * sqrt(alpha) * (1.0 - sqrt((1.0 - e1 * e1).max(0.0))) + (1.0 - sqrt((1.0 - e2 * e2).max(0.0)));
    c * lambda2
}

/// Dynamical state of one small planet during evolutionary sculpting.
#[derive(Clone, Copy, Debug)]
struct SmallState {
    /// Monotonic version ID; incremented on merger, ejection, or meaningful new excitation
    /// (passive tidal damping does NOT change `id`).
    id: u64,
    planet: Small,
    sigma_e: f64,
    sigma_i: f64,
    /// Sustained secular forced eccentricity from surviving outer giants (`sigma_e` damps toward
    /// `forced_e / √2`).
    forced_e: f64,
    stirred: bool,
    last_update_yr: f64,
}

/// Persistent event scheduler across pre- and post-scatter sculpting intervals so disconnected
/// clusters do not redraw deadlines when an unrelated cluster has an event, and splitting `[0, T]`
/// at `t_mid` with no giant change is invariant.
/// SplitMix64 mixer for deterministic, local-ancestry planet state IDs so disconnected clusters
/// share zero mutable allocator state across events.
fn mix64(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

fn derive_small_id(tag: u64, a: u64, b: u64) -> u64 {
    let h = mix64(tag.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ mix64(a) ^ mix64(b.rotate_left(17)));
    if h == 0 { 1 } else { h }
}

fn initial_small_id(planet: Small) -> u64 {
    derive_small_id(0, planet.3.to_bits(), planet.2.to_bits() ^ planet.0.to_bits().rotate_left(11))
}

#[derive(Clone, Debug)]
struct SmallScheduler {
    seed: u64,
    cluster_deadlines: Vec<(Vec<u64>, f64)>,
    pair_deadlines: Vec<((u64, u64), f64)>,
}

impl SmallScheduler {
    fn new(seed: u64) -> Self {
        Self { seed, cluster_deadlines: Vec::new(), pair_deadlines: Vec::new() }
    }

    fn lookup_cluster(&self, ids: &[u64]) -> Option<f64> {
        self.cluster_deadlines.iter().find(|(k, _)| k.as_slice() == ids).map(|&(_, t)| t)
    }

    fn lookup_pair(&self, pair: (u64, u64)) -> Option<f64> {
        self.pair_deadlines.iter().find(|&&(k, _)| k == pair).map(|&(_, t)| t)
    }
}

/// Semigroup-exact Goldreich–Soter tidal eccentricity damping of `sigma_e` from `s.last_update_yr`
/// to `t_yr` toward the sustained secular floor `s.forced_e / √2` (`0` when no outer giant forces
/// the orbit).
fn damped_sigma_e(s: &SmallState, t_yr: f64, host_mass: f64) -> f64 {
    let dt = t_yr - s.last_update_yr;
    if dt <= 0.0 {
        return s.sigma_e;
    }
    let tau_e = small_tidal_circ_yr(s.planet.3, s.planet.1, s.planet.2, s.planet.0, host_mass);
    if !(tau_e > 0.0 && tau_e.is_finite()) {
        return s.sigma_e;
    }
    let f2 = 0.5 * s.forced_e * s.forced_e;
    let s2 = s.sigma_e * s.sigma_e;
    if s2 <= f2 {
        return s.sigma_e;
    }
    let decay = exp(-(2.0 * dt / tau_e).min(200.0));
    sqrt(f2 + (s2 - f2) * decay)
}

fn damp_small_state_to(s: &mut SmallState, t_yr: f64, host_mass: f64) {
    if t_yr > s.last_update_yr {
        s.sigma_e = damped_sigma_e(s, t_yr, host_mass);
        s.last_update_yr = t_yr;
    }
}

/// Total AMD of dynamically stirred planets within one contiguous cluster (in units of G M★ = 1),
/// using RMS eccentricity √2 σ_e and RMS inclination √2 σ_i (Laskar & Petit 2017). Used as a
/// read-only diagnostic in `SmallHostTrace`.
fn cluster_stirred_amd(cluster: &[SmallState], t_yr: f64, host_mass: f64) -> f64 {
    let thresh = SMALL_ECCENTRICITY_SIGMA * 1.5;
    cluster
        .iter()
        .filter_map(|s| {
            let se = damped_sigma_e(s, t_yr, host_mass);
            (s.stirred && se > thresh).then(|| {
                let e_rms = (std::f64::consts::SQRT_2 * se).min(0.99);
                let i_rms = (std::f64::consts::SQRT_2 * s.sigma_i).min(PI * 0.5);
                s.planet.2 * sqrt(s.planet.3) * (1.0 - sqrt((1.0 - e_rms * e_rms).max(0.0)) * cos(i_rms))
            })
        })
        .sum()
}

/// Giant-impact merger radius (Inamdar & Schlichting 2016; Biersteker & Schlichting 2019;
/// Lopez & Fortney 2014; Owen & Wu 2017): symmetric in `(p, q)`. Rocky mergers stay on the rocky
/// branch; envelopes combine via mass-weighted envelope mass fraction conservation
/// (`f_comb = (m_p f_p + m_q f_q) / (m_p + m_q)` with `R_env ∝ f_env^0.59`) before losing impact
/// mass fraction `χ ≈ 0.5 min(m_p, m_q) / (m_p + m_q)`. Close-in (`P < 100 d`) post-impact
/// remnants left with tenuous envelopes below the evaporation threshold (`2.0 R⊕`) undergo runaway
/// photoevaporation + core-powered mass loss down to their bare rocky core.
fn merger_radius(p: Small, q: Small, period_days: f64) -> f64 {
    let total = p.2 + q.2;
    let core = rocky_radius(total);
    let env_p = (p.0 - rocky_radius(p.2)).max(0.0);
    let env_q = (q.0 - rocky_radius(q.2)).max(0.0);
    let inv = 1.0 / 0.59;
    let f_comb = (p.2 * pow(env_p, inv) + q.2 * pow(env_q, inv)) / total.max(1e-9);
    let env_comb = if f_comb > 0.0 { pow(f_comb, 0.59) } else { 0.0 };
    let keep = (1.0 - 0.5 * p.2.min(q.2) / total.max(1e-9)).max(0.0);
    let r = (core + env_comb * pow(keep, 0.59)).min(SMALL_RADIUS.1);
    if period_days < VALLEY.2 && env_comb > 0.0 && r < VALLEY.1 {
        core.min(SMALL_RADIUS.1)
    } else {
        r
    }
}

/// Laplace coefficient b_{3/2}^{(1)}(alpha) = (2/π) ∫_0^π cos ψ / (1 − 2 α cos ψ + α²)^{3/2} dψ.
/// Uses the exact half-angle tangent substitution tan(ψ/2) = ((1 − α)/(1 + α)) tan u on [0, π/2]
/// so the near-singular peak at ψ = 0 is resolved smoothly up to α → 0.99.
fn laplace_b32_1(alpha: f64) -> f64 {
    let a = alpha.clamp(0.0, 0.99);
    if a <= 0.0 {
        return 0.0;
    }
    let s = (1.0 - a) / (1.0 + a);
    let s2 = s * s;
    let n = 48usize;
    let du = (0.5 * PI) / n as f64;
    let mut sum = 0.0;
    for k in 0..n {
        let u = (k as f64 + 0.5) * du;
        let c = cos(u);
        let sn = sin(u);
        let c2 = c * c;
        let sn2 = sn * sn;
        let denom = sqrt((c2 + s2 * sn2).max(1e-30));
        sum += (c2 - s2 * sn2) / denom;
    }
    let pref = 4.0 / (PI * (1.0 - a) * (1.0 - a) * (1.0 + a));
    (pref * sum * du).max(0.0)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SmallEventKind {
    ColdDirect,
    StirredDirect,
    PuWu,
}

/// Phase 5c.6 stage 1 (Model 9b Stage C): evolve small planets from `t_start_yr` to `t_end_yr`
/// under:
/// 1. Direct eccentric-orbit crossing (`hypot(a1 e1_rms, a2 e2_rms) >= a2 - a1` or `K < 2√3`)
///    resolving on the synodic timescale `P1 / (1 - P1/P2)`.
/// 2. Pu & Wu (2015) multi-planet instability evaluated independently per contiguous dynamical
///    cluster (`K <= SMALL_CLUSTER_HILL_MAX`, `len >= 3`) with persistent, cluster-keyed deadlines.
/// 3. Semigroup-exact intermediate Goldreich–Soter tidal damping before each event.
/// 4. Local radial + AMD excitation restricted strictly to the participating dynamical cluster,
///    plus sustained giant-forcing refresh when surviving outer `giants` are present.
fn sculpt_small_step(
    state: &mut Vec<SmallState>,
    scheduler: &mut SmallScheduler,
    giants: &[Draft],
    host_mass: f64,
    t_start_yr: f64,
    t_end_yr: f64,
    mut trace: Option<&mut SmallHostTrace>,
) -> bool {
    if t_end_yr <= t_start_yr || state.len() < 2 {
        return false;
    }
    let star = host_mass * EARTH_PER_SUN;
    let theta = |p: &Small| p.2 / star * p.3 * EARTH_RADII_PER_AU / p.0;
    let stir_thresh = SMALL_ECCENTRICITY_SIGMA * 1.5;
    let (mut t_yr, mut hot) = (t_start_yr, false);
    let mut seen_amd_pairs: Vec<(u64, u64)> = Vec::new();

    for _ in 0..40 {
        let n = state.len();
        if n < 2 {
            break;
        }
        let spacing: Vec<f64> = state
            .windows(2)
            .map(|w| mutual_hill_spacing((w[0].planet.2, w[0].planet.3), (w[1].planet.2, w[1].planet.3), star))
            .collect();

        // Partition into contiguous dynamically coupled clusters (adjacent K <= SMALL_CLUSTER_HILL_MAX).
        let mut clusters: Vec<(usize, usize)> = Vec::new();
        let mut lo = 0usize;
        for (i, &k) in spacing.iter().enumerate() {
            if k > SMALL_CLUSTER_HILL_MAX {
                clusters.push((lo, i + 1));
                lo = i + 1;
            }
        }
        clusters.push((lo, n));

        if let Some(t) = trace.as_deref_mut() {
            for &(c_lo, c_hi) in &clusters {
                t.max_cluster_len = t.max_cluster_len.max(c_hi - c_lo);
                if c_hi - c_lo >= 2 {
                    let amd = cluster_stirred_amd(&state[c_lo..c_hi], t_yr, host_mass);
                    if amd > 0.0 {
                        for i in c_lo..c_hi - 1 {
                            let (s0, s1) = (&state[i], &state[i + 1]);
                            let se0 = damped_sigma_e(s0, t_yr, host_mass);
                            let se1 = damped_sigma_e(s1, t_yr, host_mass);
                            if s0.stirred && s1.stirred && se0 > stir_thresh && se1 > stir_thresh {
                                let pair_key = (s0.id, s1.id);
                                if !seen_amd_pairs.contains(&pair_key) {
                                    let cc = pair_critical_amd(s0.planet.2, s0.planet.3, s1.planet.2, s1.planet.3);
                                    if cc <= 0.0 || amd >= cc {
                                        seen_amd_pairs.push(pair_key);
                                        t.amd_exceedances += 1;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        let mut next_event: Option<(f64, usize, SmallEventKind)> = None;
        let mut consider = |t_cand: f64, idx: usize, kind: SmallEventKind| {
            if next_event.is_none_or(|(best_t, _, _)| t_cand < best_t) {
                next_event = Some((t_cand, idx, kind));
            }
        };

        // Channel 1: Direct eccentric radial crossing on all adjacent pairs. Stirred non-resonant
        // pairs precess through anti-aligned apsides (Δϖ = π) on secular timescales, crossing when
        // a_0 e_0 + a_1 e_1 >= a_1 − a_0; cold pairs use apsidal-averaged RMS excursion.
        for i in 0..n - 1 {
            let (s0, s1) = (&state[i], &state[i + 1]);
            let pair_key = (s0.id, s1.id);
            let stirred_pair_flag = s0.stirred || s1.stirred;
            let kind = if stirred_pair_flag { SmallEventKind::StirredDirect } else { SmallEventKind::ColdDirect };
            if let Some(t_dead) = scheduler.lookup_pair(pair_key) {
                consider(t_dead, i, kind);
                continue;
            }
            let se0 = damped_sigma_e(s0, t_yr, host_mass);
            let se1 = damped_sigma_e(s1, t_yr, host_mass);
            let e0_rms = (std::f64::consts::SQRT_2 * se0).min(0.99);
            let e1_rms = (std::f64::consts::SQRT_2 * se1).min(0.99);
            let delta_a = (s1.planet.3 - s0.planet.3).max(0.0);
            let radial_excursion = if stirred_pair_flag {
                s0.planet.3 * e0_rms + s1.planet.3 * e1_rms
            } else {
                hypot(s0.planet.3 * e0_rms, s1.planet.3 * e1_rms)
            };
            if spacing[i] < HILL_STABLE_SPACING || radial_excursion >= delta_a {
                let p0_yr = s0.planet.1 / DAYS_PER_YEAR;
                let ratio = (s0.planet.1 / s1.planet.1).clamp(0.0, 1.0 - 1e-4);
                let t_syn = p0_yr / (1.0 - ratio);
                let t_dead = t_yr + t_syn;
                scheduler.pair_deadlines.push((pair_key, t_dead));
                consider(t_dead, i, kind);
            }
        }

        // Channel 2: Pu & Wu (2015) multi-planet instability per contiguous cluster with len >= 3.
        for &(c_lo, c_hi) in &clusters {
            let len = c_hi - c_lo;
            if len < 3 {
                continue;
            }
            let sub = &state[c_lo..c_hi];
            let sp = &spacing[c_lo..c_hi - 1];
            let ids: Vec<u64> = sub.iter().map(|s| s.id).collect();
            let t_dead = if let Some(cached) = scheduler.lookup_cluster(&ids) {
                cached
            } else {
                let mean = sp.iter().sum::<f64>() / sp.len() as f64;
                let spread = sqrt(sp.iter().map(|k| (k - mean) * (k - mean)).sum::<f64>() / sp.len() as f64);
                let mu = sub.iter().map(|s| s.planet.2).sum::<f64>() / len as f64 / star;
                let e_hill = sub
                    .windows(2)
                    .map(|w| cbrt((w[0].planet.2 + w[1].planet.2) / (3.0 * star)))
                    .sum::<f64>()
                    / (len - 1) as f64;
                let rms_e = sqrt(
                    sub.iter()
                        .map(|s| {
                            let se = damped_sigma_e(s, t_yr, host_mass);
                            se * se
                        })
                        .sum::<f64>()
                        / len as f64,
                );
                let rms_i = sqrt(sub.iter().map(|s| s.sigma_i * s.sigma_i).sum::<f64>() / len as f64);
                let k_eff = (mean - 0.5 * spread) * pow(mu / PU_WU_MU, 1.0 / 12.0) - 0.4 * rms_e / e_hill - rms_i / (4.0 * e_hill);
                let p0_yr = sub[0].planet.1 / DAYS_PER_YEAR;
                let cluster_key: Vec<i64> = ids.iter().map(|&id| id as i64).collect();
                let mut c_rng = Rng::keyed(scheduler.seed, b"pu_wu_cluster", &cluster_key);
                let y = sqrt(-log(1.0 - c_rng.random()));
                let log_tau = ((0.5 * k_eff - 0.6 - y) / 0.35).min((k_eff - 1.2) / 0.7).max(0.0);
                let deadline = t_yr + pow(10.0, log_tau) * p0_yr;
                scheduler.cluster_deadlines.push((ids, deadline));
                deadline
            };
            let tight = c_lo + sp.iter().enumerate().fold((0, f64::INFINITY), |acc, (k, &v)| if v < acc.1 { (k, v) } else { acc }).0;
            consider(t_dead, tight, SmallEventKind::PuWu);
        }

        let Some((t_event, closest, kind)) = next_event else { break };
        if t_event > t_end_yr {
            break;
        }
        t_yr = t_event;
        hot = true;
        if let Some(t) = trace.as_deref_mut() {
            match kind {
                SmallEventKind::ColdDirect => t.cold_direct_encounters += 1,
                SmallEventKind::StirredDirect => t.stirred_direct_encounters += 1,
                SmallEventKind::PuWu => t.pu_wu_events += 1,
            }
        }

        // Advance tidal damping to `t_yr` before resolving the collision/ejection and applying new
        // excitation (passive damping preserves untouched planet IDs and cluster deadlines).
        for s in state.iter_mut() {
            damp_small_state_to(s, t_yr, host_mass);
        }

        let (i, j) = (closest, closest + 1);
        let (p, q) = (state[i].planet, state[j].planet);
        let cluster_ids: Vec<u64> = clusters
            .iter()
            .filter(|&&(c_lo, c_hi)| (c_lo..c_hi).contains(&i) || (c_lo..c_hi).contains(&j))
            .flat_map(|&(c_lo, c_hi)| state[c_lo..c_hi].iter().map(|s| s.id))
            .filter(|&id| id != state[i].id && id != state[j].id)
            .collect();
        let (big, small) = if p.2 >= q.2 { (p, q) } else { (q, p) };
        let surv_forced_e = if p.2 >= q.2 { state[i].forced_e } else { state[j].forced_e };
        let surv_se = state[i].sigma_e.max(state[j].sigma_e);
        let surv_si = state[i].sigma_i.max(state[j].sigma_i);

        // Colliding/scattering pair's mutual Safronov number Θ_pair = (m_p + m_q)/M★ · ā/(R_p + R_q)
        // (Goldreich, Lithwick & Sari 2004; Kokubo & Ida 2002): in 3D isotropic epicyclic
        // scattering ((5/4) σ_e² + σ_i² ≈ 1.26 Θ_pair for v_rand ≈ 0.8 v_esc with σ_i ≈ σ_e),
        // σ_e = σ_i = √(0.56 Θ_pair) (Jurić & Tremaine 2008; Zhu et al. 2018; He et al. 2020).
        let a_bar = 0.5 * (p.3 + q.3);
        let theta_pair = (p.2 + q.2) / star * a_bar * EARTH_RADII_PER_AU / (p.0 + q.0);
        let stirred_pair = sqrt(0.56 * theta_pair).min(STIRRED_SIGMA_CAP);
        let e_pair = (std::f64::consts::SQRT_2 * stirred_pair).min(0.95);
        let i_pair = (std::f64::consts::SQRT_2 * stirred_pair).min(PI * 0.45);
        let amd_inj = (p.2 + q.2) * sqrt(a_bar) * (1.0 - sqrt((1.0 - e_pair * e_pair).max(0.0)) * cos(i_pair));
        let amd_share = amd_inj / (1 + cluster_ids.len()) as f64;
        let survivor = if theta(&big) < 1.0 {
            if let Some(t) = trace.as_deref_mut() {
                t.sculpt_mergers += 1;
            }
            // Collision: masses add, orbital angular momentum is kept, envelope stripped by impact.
            let mass = p.2 + q.2;
            let a = pow((p.2 * sqrt(p.3) + q.2 * sqrt(q.3)) / mass, 2.0);
            let period = DAYS_PER_YEAR * sqrt(a * a * a / host_mass);
            let radius = merger_radius(p, q, period);
            (radius, period, mass, a)
        } else {
            if let Some(t) = trace.as_deref_mut() {
                t.sculpt_ejections += 1;
            }
            // Ejection of the lighter planet: the survivor carries the pair's orbital energy.
            let a = 1.0 / (1.0 / big.3 + small.2 / big.2 / small.3);
            (big.0, DAYS_PER_YEAR * sqrt(a * a * a / host_mass), big.2, a)
        };
        let surv_id = derive_small_id(1, state[i].id, state[j].id);
        state.remove(j);
        state[i] = SmallState {
            id: surv_id,
            planet: survivor,
            sigma_e: surv_se.max(stirred_pair),
            sigma_i: surv_si.max(stirred_pair),
            forced_e: surv_forced_e,
            stirred: true,
            last_update_yr: t_yr,
        };
        state.sort_by(|x, y| x.planet.3.total_cmp(&y.planet.3));

        // Combine smooth local crossing-zone excitation with secular AMD equipartition strictly
        // within the unstable contiguous cluster (Laskar & Petit 2017; He et al. 2020; Izidoro et
        // al. 2021): disconnected clusters (K > SMALL_CLUSTER_HILL_MAX) stay strictly decoupled
        // and retain their existing dispersions, IDs, and deadlines.
        let a_event = survivor.3;
        let e_cross = (std::f64::consts::SQRT_2 * stirred_pair).min(0.5);
        let a_lo = a_event * (1.0 - e_cross);
        let a_hi = a_event * (1.0 + e_cross);
        for s in state.iter_mut() {
            if s.id == surv_id || !cluster_ids.contains(&s.id) {
                continue;
            }
            let a = s.planet.3;
            let atten = if a < a_lo {
                pow((a / a_lo).max(0.0), 1.5)
            } else if a > a_hi {
                pow((a_hi / a).max(0.0), 1.5)
            } else {
                1.0
            };
            let eff_local = stirred_pair * atten;
            let eff_amd = sqrt(amd_share / (2.0 * s.planet.2 * sqrt(a)).max(1e-12)).min(STIRRED_SIGMA_CAP);
            let eff = eff_local.max(eff_amd);
            if eff > s.sigma_e + 1e-6 || eff > s.sigma_i + 1e-6 {
                s.sigma_e = s.sigma_e.max(eff);
                s.sigma_i = s.sigma_i.max(eff);
                s.stirred = true;
                s.id = derive_small_id(2, s.id, surv_id);
            }
        }
        // Recompute sustained giant secular forcing for the updated small-planet architecture
        // without re-adding giant excitation in quadrature.
        if !giants.is_empty() {
            refresh_giant_secular_floor(state, giants, host_mass);
        }
    }
    hot
}

/// Compute sustained secular forced eccentricity and inclination `(forced_e, forced_i)` of each
/// surviving inner small planet from outer `giants` (Pu & Lai 2018; Lai & Pu 2017), attenuated by
/// GR and current inner planet-planet self-gravity precession.
fn compute_giant_secular_forcing(state: &[SmallState], giants: &[Draft], host_mass: f64) -> Vec<(f64, f64)> {
    let n = state.len();
    if n == 0 || giants.is_empty() {
        return vec![(0.0, 0.0); n];
    }
    let star = host_mass * EARTH_PER_SUN;
    let mut self_precession = vec![0.0; n];
    for k in 0..n {
        let ak = state[k].planet.3;
        for (j, other) in state.iter().enumerate() {
            if j == k {
                continue;
            }
            let aj = other.planet.3;
            let (alpha, alpha_bar) = if ak < aj { (ak / aj, ak / aj) } else { (aj / ak, 1.0) };
            self_precession[k] += 0.25 * (other.planet.2 / star) * alpha * alpha_bar * laplace_b32_1(alpha);
        }
    }
    state
        .iter()
        .enumerate()
        .map(|(k, entry)| {
            let ak = entry.planet.3;
            // Dimensionless GR apsidal precession ω_GR / n = 3 G M★ / (c² a).
            let w_gr = 2.9612e-8 * host_mass / ak;
            let w_self = self_precession[k];
            let mut forced_e_sq = 0.0;
            let mut forced_i_sq = 0.0;
            for g in giants.iter().filter(|g| g.a > ak && g.e > 0.0) {
                let one_minus_e2 = (1.0 - g.e * g.e).max(1e-4);
                let w_g = 0.75 * (g.mass / star) * pow(ak / g.a, 3.0) / (one_minus_e2 * sqrt(one_minus_e2));
                let coupling = w_g / (w_g + w_gr + w_self).max(1e-30);
                let e_bare = 1.25 * (ak / g.a) * g.e / one_minus_e2;
                let forced_e = e_bare * coupling;
                let forced_i = g.inclination_sigma.to_radians() * coupling;
                forced_e_sq += forced_e * forced_e;
                forced_i_sq += forced_i * forced_i;
            }
            (sqrt(forced_e_sq).min(SINGLE_ECCENTRICITY_CAP), sqrt(forced_i_sq).min(1.0))
        })
        .collect()
}

/// Apply initial giant secular excitation at the giant-instability epoch: adds `(forced_e / √2,
/// forced_i)` in quadrature and sets each planet's sustained `forced_e` tidal floor.
fn apply_giant_secular_stirring(state: &mut [SmallState], giants: &[Draft], host_mass: f64) {
    if state.is_empty() || giants.is_empty() {
        return;
    }
    let forcing = compute_giant_secular_forcing(state, giants, host_mass);
    for (entry, (new_forced_e, forced_i)) in state.iter_mut().zip(forcing) {
        // entry.sigma_e is the Rayleigh scale σ_e (<e²> = 2 σ_e²), so adding forced_e² to <e²> adds forced_e² / 2 to σ_e².
        let new_se = sqrt(entry.sigma_e * entry.sigma_e + 0.5 * new_forced_e * new_forced_e).min(SINGLE_ECCENTRICITY_CAP);
        let new_si = sqrt(entry.sigma_i * entry.sigma_i + forced_i * forced_i).min(1.0);
        let raised = new_se > entry.sigma_e + 1e-6 || new_si > entry.sigma_i + 1e-6;
        entry.forced_e = new_forced_e;
        entry.sigma_e = new_se;
        entry.sigma_i = new_si;
        if raised {
            if new_se > SMALL_ECCENTRICITY_SIGMA * 1.5 {
                entry.stirred = true;
            }
            entry.id = derive_small_id(3, entry.id, new_se.to_bits() ^ new_si.to_bits().rotate_left(13));
        }
    }
}

/// Update each surviving planet's sustained `forced_e` tidal floor after a post-scatter merger or
/// ejection changes semimajor axes and self-precession screening, without re-adding giant
/// excitation in quadrature.
fn refresh_giant_secular_floor(state: &mut [SmallState], giants: &[Draft], host_mass: f64) {
    if state.is_empty() || giants.is_empty() {
        return;
    }
    let forcing = compute_giant_secular_forcing(state, giants, host_mass);
    for (entry, (new_forced_e, _)) in state.iter_mut().zip(forcing) {
        entry.forced_e = new_forced_e;
        let floor_se = new_forced_e / std::f64::consts::SQRT_2;
        if floor_se > entry.sigma_e + 1e-6 {
            entry.sigma_e = floor_se.min(SINGLE_ECCENTRICITY_CAP);
            if entry.sigma_e > SMALL_ECCENTRICITY_SIGMA * 1.5 {
                entry.stirred = true;
            }
            entry.id = derive_small_id(4, entry.id, entry.sigma_e.to_bits());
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
                let inc_in = (e_in / 2.0).to_degrees().max(GIANT_INCLINATION_SIGMA_DEG);
                let inc_out = (e_out / 2.0).to_degrees().max(GIANT_INCLINATION_SIGMA_DEG);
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
            survivor.inclination_sigma = (survivor.e / 2.0).to_degrees().max(GIANT_INCLINATION_SIGMA_DEG);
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
                    giants[k].inclination_sigma = (e_new / 2.0).to_degrees().max(GIANT_INCLINATION_SIGMA_DEG);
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
                        g.inclination_sigma = (e_new / 2.0).to_degrees().max(GIANT_INCLINATION_SIGMA_DEG);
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
    /// Post-damping Rayleigh eccentricity scale for small planets (0 for giants).
    ecc_sigma: f64,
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

/// Per-host small-planet diagnostic trace for Cluster 1 audits (read-only; does not alter RNG).
#[derive(Clone, Debug, Default)]
pub struct SmallHostTrace {
    pub suppressed: bool,
    pub expected: f64,
    pub proposed: usize,
    pub placed: usize,
    pub after_prim_clear: usize,
    pub after_pre_sculpt: usize,
    pub after_post_clear: usize,
    pub after_post_sculpt: usize,
    pub sculpt_mergers: usize,
    pub sculpt_ejections: usize,
    pub cold_direct_encounters: usize,
    pub stirred_direct_encounters: usize,
    pub pu_wu_events: usize,
    pub amd_exceedances: usize,
    pub max_cluster_len: usize,
    pub hot_pre: bool,
    pub hot_post: bool,
    pub has_giant_kept: bool,
    pub giant_stirred_max_delta_sigma_e: f64,
    pub giant_stirred_max_delta_sigma_i_deg: f64,
    pub final_small_sigmas: Vec<(f64, f64, f64, f64, f64)>, // (period_days, radius_earth, sigma_e, sigma_i_deg, e)
}

/// The host's planets and the giant instabilities that shaped them.
pub fn planets_and_scatters(seed: u64, host: &Birth, members: &[Birth], star: &Star, grid: Option<&StellarGrid>) -> (Vec<Planet>, Vec<Scatter>) {
    planets_and_scatters_impl(seed, host, members, star, grid, None, None)
}

/// Same as `planets_and_scatters`, accumulating per-stage giant diagnostics into `diag`.
pub fn planets_and_scatters_diag(seed: u64, host: &Birth, members: &[Birth], star: &Star, grid: Option<&StellarGrid>, diag: &mut GiantStageCounts) -> (Vec<Planet>, Vec<Scatter>) {
    planets_and_scatters_impl(seed, host, members, star, grid, Some(diag), None)
}

/// Same as `planets_and_scatters`, recording per-host small-planet stage trace into `trace`.
pub fn planets_and_scatters_small_trace(seed: u64, host: &Birth, members: &[Birth], star: &Star, grid: Option<&StellarGrid>, trace: &mut SmallHostTrace) -> (Vec<Planet>, Vec<Scatter>) {
    planets_and_scatters_impl(seed, host, members, star, grid, None, Some(trace))
}

fn planets_and_scatters_impl(
    seed: u64,
    host: &Birth,
    members: &[Birth],
    star: &Star,
    grid: Option<&StellarGrid>,
    mut diag: Option<&mut GiantStageCounts>,
    mut strace: Option<&mut SmallHostTrace>,
) -> (Vec<Planet>, Vec<Scatter>) {
    if let Some(t) = strace.as_deref_mut() {
        *t = SmallHostTrace::default();
    }
    if no_planet_kind(star.kind) || host.initial_mass < 0.075 {
        return (vec![], vec![]);
    }
    let host_id = host.id();
    let key = host_key(seed, &host_id);
    let mut sup_rng = Rng::from_key(key);
    let host_mass = host.initial_mass;
    let star_mass_earth = host_mass * EARTH_PER_SUN;
    let limits = stability_limits(members);
    let (outer_limit, separations) = &limits[host.component as usize];
    let perturbers = companion_perturbers(members, host.component as usize);
    let suppressed = sup_rng.random() >= companion_suppression(separations);
    if suppressed {
        if let Some(t) = strace.as_deref_mut() {
            t.suppressed = true;
        }
        return (vec![], vec![]);
    }
    let mut small_rng = Rng::from_key(subkey(&key, b"small", &[]));
    let small = draw_small_traced(&mut small_rng, host_mass, strace.as_deref_mut());
    let mut giant_rng = Rng::from_key(subkey(&key, b"giants", &[]));
    let (anchor_a, mut giants) = draw_giant_group_with_anchor(&mut giant_rng, host_mass, host.feh);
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
        let e = (GIANT_PRIMORDIAL_ECCENTRICITY_SIGMA * sqrt(-2.0 * log(1.0 - giant_rng.random()))).min(0.3);
        let draft = Draft {
            giant: true,
            inclination_sigma: GIANT_INCLINATION_SIGMA_DEG,
            ecc_sigma: 0.0,
            hem: false,
            prim_tag: encode_prim_tag(mass, a),
            mass,
            radius: giant_radius(mass, &mut giant_rng),
            a,
            period,
            e,
        };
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
    // 3. Damp to t_scatter, remove small planets cleared by post-scatter giants, apply secular-coupled
    //    giant forcing (updating sustained forced_e), and continue sculpting from t_scatter to age.
    let age_yr = host.age_gyr * 1e9;
    let clear_small = |p: &Small, sigma_e: f64, giant: &Draft| {
        let (inner_m, inner_a, outer_m, outer_a) = if p.3 <= giant.a { (p.2, p.3, giant.mass, giant.a) } else { (giant.mass, giant.a, p.2, p.3) };
        let hit_hill = mutual_hill_spacing((inner_m, inner_a), (outer_m, outer_a), star_mass_earth) < GIANT_CLEARANCE_HILL;
        let p_draft = Draft { giant: false, inclination_sigma: 0.0, ecc_sigma: sigma_e, hem: false, prim_tag: 0, mass: p.2, radius: p.0, a: p.3, period: p.1, e: sigma_e.min(SINGLE_ECCENTRICITY_CAP) };
        hit_hill || crosses(&p_draft, giant)
    };
    let mut sculpt_rng = Rng::from_key(subkey(&key, b"sculpt", &[]));
    let mut scheduler = SmallScheduler::new(sculpt_rng.random().to_bits());
    let mut small_state: Vec<SmallState> = small
        .into_iter()
        .filter(|p| !primordial.iter().any(|g| clear_small(p, SMALL_ECCENTRICITY_SIGMA, g)))
        .map(|p| SmallState {
            id: initial_small_id(p),
            planet: p,
            sigma_e: SMALL_ECCENTRICITY_SIGMA,
            sigma_i: SMALL_INCLINATION_SIGMA_DEG.to_radians(),
            forced_e: 0.0,
            stirred: false,
            last_update_yr: 0.0,
        })
        .collect();
    if let Some(t) = strace.as_deref_mut() {
        t.after_prim_clear = small_state.len();
        t.has_giant_kept = !giants_kept.is_empty();
    }
    let t_scatter_yr = if giants_kept.is_empty() {
        age_yr
    } else if let Some(first) = scatters.first() {
        (first.time_myr * 1e6).clamp(0.0, age_yr)
    } else {
        0.0
    };
    let hot_pre = sculpt_small_step(&mut small_state, &mut scheduler, &[], host_mass, 0.0, t_scatter_yr, strace.as_deref_mut());
    if let Some(t) = strace.as_deref_mut() {
        t.hot_pre = hot_pre;
        t.after_pre_sculpt = small_state.len();
        t.after_post_clear = small_state.len();
        t.after_post_sculpt = small_state.len();
    }
    if !giants_kept.is_empty() {
        for s in &mut small_state {
            damp_small_state_to(s, t_scatter_yr, host_mass);
        }
        small_state.retain(|s| !giants_kept.iter().any(|g| clear_small(&s.planet, s.sigma_e, g)));
        let before_stir: Vec<(f64, f64)> = if strace.is_some() { small_state.iter().map(|s| (s.sigma_e, s.sigma_i)).collect() } else { vec![] };
        apply_giant_secular_stirring(&mut small_state, &giants_kept, host_mass);
        if let Some(t) = strace.as_deref_mut() {
            t.after_post_clear = small_state.len();
            for (s, (bse, bsi)) in small_state.iter().zip(before_stir) {
                t.giant_stirred_max_delta_sigma_e = t.giant_stirred_max_delta_sigma_e.max(s.sigma_e - bse);
                t.giant_stirred_max_delta_sigma_i_deg = t.giant_stirred_max_delta_sigma_i_deg.max((s.sigma_i - bsi).to_degrees());
            }
        }
        let hot_post = sculpt_small_step(&mut small_state, &mut scheduler, &giants_kept, host_mass, t_scatter_yr, age_yr, strace.as_deref_mut());
        if let Some(t) = strace.as_deref_mut() {
            t.hot_post = hot_post;
            t.after_post_sculpt = small_state.len();
        }
    }

    // Final Goldreich–Soter tidal eccentricity damping to system age (toward sustained forced_e / √2).
    for s in &mut small_state {
        damp_small_state_to(s, age_yr, host_mass);
    }

    let mut axes: Vec<f64> = small_state.iter().map(|s| s.planet.3).collect();
    axes.sort_by(f64::total_cmp);
    let mut small_orbit_rng = Rng::from_key(subkey(&key, b"small orbits", &[]));
    let mut giant_orbit_rng = Rng::from_key(subkey(&key, b"giant orbits", &[]));
    let mut final_: Vec<Draft> = giants_kept.clone();
    for s in &small_state {
        let (radius, period, mass, a) = s.planet;
        let u = small_orbit_rng.random();
        let sigma = s.sigma_e;
        let mut cap = SINGLE_ECCENTRICITY_CAP.min(1.0 - MIN_PERICENTRE_STELLAR_RADII * stellar_radius_au / a);
        for &b in axes.iter().filter(|&&b| b != a) {
            cap = cap.min(0.9 * (b - a).abs() / (a + b));
        }
        let e = (sigma * sqrt(-2.0 * log(1.0 - u))).min(cap).max(0.0);
        let draft = Draft { giant: false, inclination_sigma: s.sigma_i.to_degrees(), ecc_sigma: sigma, hem: false, prim_tag: 0, mass, radius, a, period, e };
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
    let mut plane_rng = Rng::from_key(subkey(&key, b"plane", &[]));
    let inclination = acos(1.0 - 2.0 * plane_rng.random()) * 180.0 / PI;
    final_.sort_by(|x, y| x.a.total_cmp(&y.a));
    let planets: Vec<Planet> = final_
        .iter()
        .enumerate()
        .map(|(index, p)| {
            let offset = if p.giant {
                giant_orbit_rng.gauss(0.0, p.inclination_sigma)
            } else {
                small_orbit_rng.gauss(0.0, p.inclination_sigma)
            };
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
    if let Some(t) = strace.as_deref_mut() {
        for (draft, planet) in final_.iter().zip(&planets) {
            if !draft.giant {
                t.final_small_sigmas.push((planet.period_days, planet.radius_earth, draft.ecc_sigma, draft.inclination_sigma, planet.eccentricity));
            }
        }
    }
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

/// Serialises tests that read or mutate the global calibration (`TRIAL` / `SWEEP_OVERRIDE`).
#[cfg(test)]
pub(crate) static TEST_CAL_LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());

#[cfg(test)]
mod tests {
    use super::*;

    struct TrialGuard;
    impl Drop for TrialGuard {
        fn drop(&mut self) {
            *TRIAL.write().unwrap() = None;
            *SWEEP_OVERRIDE.write().unwrap() = None;
        }
    }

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
        let _lock = TEST_CAL_LOCK.lock().unwrap();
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
            inclination_sigma: GIANT_INCLINATION_SIGMA_DEG,
            ecc_sigma: 0.0,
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
            inclination_sigma: GIANT_INCLINATION_SIGMA_DEG,
            ecc_sigma: 0.0,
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

    #[test]
    fn cavity_marginal_recovery_both_sag13_branches() {
        for r in [1.2, 2.5, 4.5] {
            for p in [0.5, 1.0, 3.0, 9.5, 10.0, 25.0, 200.0] {
                let exact = pre_cav_sag13(r, p) * pow((p / SHORT_PERIOD_DAYS).min(1.0), SHORT_PERIOD_SLOPE);
                let got = sag13(r, p);
                assert!((got - exact).abs() <= 1e-12 * exact.max(1e-30), "r={r}, p={p}: {got} vs {exact}");
            }
        }
        let grid = small_grid();
        let n = 4096usize;
        let mut mean_col = vec![0.0; grid.periods.len()];
        for k in 0..n {
            let u = (k as f64 + 0.5) / n as f64;
            let p_cav = (SHORT_PERIOD_DAYS * pow(u, 1.0 / SHORT_PERIOD_SLOPE)).max(SMALL_PERIOD_DAYS.0);
            for j in 0..grid.periods.len() {
                mean_col[j] += grid.pre_cav_totals[j] * column_overlap(grid, j, p_cav, SMALL_PERIOD_DAYS.1);
            }
        }
        for v in &mut mean_col {
            *v /= n as f64;
        }
        let tot_mc: f64 = mean_col.iter().sum();
        let tot_grid: f64 = grid.column_totals.iter().sum();
        assert!((tot_mc - tot_grid).abs() / tot_grid < 0.005, "total marginal mismatch: {tot_mc} vs {tot_grid}");
        for j in 0..grid.periods.len() {
            let rel = (mean_col[j] - grid.column_totals[j]).abs() / grid.column_totals[j];
            assert!(rel < 0.015, "col {j} (P={:.2}d): marginal {mc:.6} vs grid {gt:.6} (rel {rel:.4})", grid.periods[j], mc = mean_col[j], gt = grid.column_totals[j]);
        }
    }

    #[test]
    fn target_weighted_shape_normalization() {
        let targets = vec![0.1, 0.3, 0.6, 0.0];
        let mut weights = vec![2.0, 4.0, 1.0, 7.0];
        normalize_shape(&mut weights, &targets);
        let sum_t: f64 = targets.iter().sum();
        let mean: f64 = weights.iter().zip(&targets).map(|(w, t)| w * t).sum::<f64>() / sum_t;
        assert!((mean - 1.0).abs() < 1e-12);
        assert_eq!(weights[3], 1.0);
        let snap = weights.clone();
        normalize_shape(&mut weights, &targets);
        for (a, b) in snap.iter().zip(&weights) {
            assert!((a - b).abs() < 1e-12);
        }
    }

    #[test]
    fn hill_step_round_trip_and_period_column_guards() {
        let grid = small_grid();
        assert_eq!(period_column(grid, f64::NAN), 0);
        assert_eq!(period_column(grid, -5.0), 0);
        assert_eq!(period_column(grid, SMALL_PERIOD_DAYS.0), 0);
        assert_eq!(period_column(grid, 1e6), GRID_PERIOD_BINS - 1);
        for (j, &p) in grid.periods.iter().enumerate() {
            assert_eq!(period_column(grid, p), j);
        }
        let host_mass = 0.5;
        let star = host_mass * EARTH_PER_SUN;
        let from_a = 0.15;
        let m1 = 3.0;
        let m2 = 4.0;
        for &k in &[HILL_STABLE_SPACING, 8.5, 20.0] {
            for outward in [true, false] {
                let (a2, p2) = hill_step_period(from_a, m1 + m2, k, host_mass, SMALL_PERIOD_DAYS.0, 640.0, outward).expect("valid hill step");
                let (inner, outer) = if outward { ((m1, from_a), (m2, a2)) } else { ((m2, a2), (m1, from_a)) };
                let got_k = mutual_hill_spacing(inner, outer, star);
                assert!((got_k - k).abs() < 1e-10, "outward={outward} k={k}: got {got_k}");
                let p1 = DAYS_PER_YEAR * sqrt(from_a * from_a * from_a / host_mass);
                let placed = [(1.5, p1, m1, from_a)];
                assert!(compatible_hill((1.7, p2, m2, a2), &placed, star, HILL_STABLE_SPACING, 1.05));
            }
        }
    }

    #[test]
    fn small_draw_respects_zone_and_period_bounds() {
        let _lock = TEST_CAL_LOCK.lock().unwrap();
        let mut rng = Rng::keyed(77, b"small bounds", &[]);
        for host_mass in [0.3, 0.7, 1.0] {
            let star = host_mass * EARTH_PER_SUN;
            let limit = small_period_limit(host_mass);
            let mut total = 0usize;
            for _ in 0..400 {
                let small = draw_small(&mut rng, host_mass);
                total += small.len();
                for (idx, p) in small.iter().enumerate() {
                    assert!(p.0 >= SMALL_RADIUS.0 * 0.5 && p.0 <= SMALL_RADIUS.1 + 1e-9);
                    assert!(p.1 >= SMALL_PERIOD_DAYS.0 - 1e-9 && p.1 <= limit + 1e-9, "m={host_mass} p={} limit={limit}", p.1);
                    assert!(p.2 > 0.0 && p.2 < GIANT_MIN_EARTH);
                    if idx > 0 {
                        let prev = small[idx - 1];
                        assert!(p.1 >= prev.1);
                        let k = mutual_hill_spacing((prev.2, prev.3), (p.2, p.3), star);
                        assert!(k + 1e-7 >= HILL_STABLE_SPACING, "m={host_mass} k={k}");
                    }
                }
            }
            assert!(total > 100);
        }
    }

    #[test]
    fn small_trace_is_rng_neutral_resets_and_matches_final_survivors() {
        let _lock = TEST_CAL_LOCK.lock().unwrap();
        let grid = StellarGrid::get();
        let mut reused = SmallHostTrace {
            suppressed: true,
            expected: 99.0,
            proposed: 99,
            placed: 99,
            final_small_sigmas: vec![(1.0, 1.0, 0.1, 1.0, 0.1)],
            ..SmallHostTrace::default()
        };
        let mut checked_hosts = 0usize;
        let mut checked_small = 0usize;
        for members in gx_galaxy::group_systems(gx_galaxy::neighbourhood(42, 12.0, gx_galaxy::model::SUN)) {
            for birth in &members {
                let star = grid.evolve(birth);
                let plain = planets_and_scatters(42, birth, &members, &star, Some(grid));
                let traced = planets_and_scatters_small_trace(42, birth, &members, &star, Some(grid), &mut reused);
                assert_eq!(plain.0, traced.0);
                assert_eq!(plain.1, traced.1);
                let small_planets: Vec<&Planet> = traced.0.iter().filter(|p| p.population == Population::Small).collect();
                assert_eq!(reused.final_small_sigmas.len(), small_planets.len());
                for (&(per, rad, se, si, e), p) in reused.final_small_sigmas.iter().zip(&small_planets) {
                    assert_eq!(per, p.period_days);
                    assert_eq!(rad, p.radius_earth);
                    assert_eq!(e, p.eccentricity);
                    assert!(se.is_finite() && se >= 0.0);
                    assert!(si.is_finite() && si >= 0.0);
                }
                if no_planet_kind(star.kind) || birth.initial_mass < 0.075 {
                    assert!(!reused.suppressed && reused.expected == 0.0 && reused.proposed == 0 && reused.final_small_sigmas.is_empty());
                }
                checked_hosts += 1;
                checked_small += small_planets.len();
            }
        }
        assert!(checked_hosts > 20 && checked_small > 20);
    }

    #[test]
    fn giant_rng_independence_from_small_changes() {
        let _lock = TEST_CAL_LOCK.lock().unwrap();
        let _guard = TrialGuard;
        let grid = StellarGrid::get();
        let base = calibration();
        let mut alt = base.clone();
        alt.rate_low *= 2.3;
        alt.rate_high *= 0.45;
        for (i, w) in alt.low.iter_mut().enumerate() {
            *w *= if i % 2 == 0 { 1.7 } else { 0.6 };
        }
        for (i, w) in alt.high.iter_mut().enumerate() {
            *w *= if i % 2 == 0 { 0.5 } else { 1.9 };
        }

        let mut giants_checked = 0usize;
        let mut small_changed = false;
        for members in gx_galaxy::group_systems(gx_galaxy::neighbourhood(42, 18.0, gx_galaxy::model::SUN)) {
            for birth in &members {
                let star = grid.evolve(birth);
                *TRIAL.write().unwrap() = Some(base.clone());
                let (p_base, s_base) = planets_and_scatters(42, birth, &members, &star, Some(grid));
                *TRIAL.write().unwrap() = Some(alt.clone());
                let (p_alt, s_alt) = planets_and_scatters(42, birth, &members, &star, Some(grid));

                let g_base: Vec<Planet> = p_base.iter().filter(|p| p.population == Population::Giant).cloned().collect();
                let g_alt: Vec<Planet> = p_alt.iter().filter(|p| p.population == Population::Giant).cloned().collect();
                assert_eq!(g_base.len(), g_alt.len());
                for (a, b) in g_base.iter().zip(&g_alt) {
                    assert_eq!(a.mass_earth, b.mass_earth);
                    assert_eq!(a.radius_earth, b.radius_earth);
                    assert_eq!(a.semimajor_au, b.semimajor_au);
                    assert_eq!(a.period_days, b.period_days);
                    assert_eq!(a.eccentricity, b.eccentricity);
                    assert_eq!(a.inclination_deg, b.inclination_deg);
                }
                assert_eq!(s_base, s_alt);
                giants_checked += g_base.len();
                let sm_base: Vec<&Planet> = p_base.iter().filter(|p| p.population == Population::Small).collect();
                let sm_alt: Vec<&Planet> = p_alt.iter().filter(|p| p.population == Population::Small).collect();
                if sm_base.len() != sm_alt.len() {
                    small_changed = true;
                }
            }
        }
        assert!(giants_checked >= 5, "expected at least 5 giants checked, got {giants_checked}");
        assert!(small_changed, "expected small-planet perturbation to change small counts");
    }

    fn mk_small_state(_sched: &mut SmallScheduler, r: f64, m: f64, a: f64, host_mass: f64, se: f64, si: f64, stirred: bool) -> SmallState {
        let p = DAYS_PER_YEAR * sqrt(a * a * a / host_mass);
        let planet = (r, p, m, a);
        SmallState { id: initial_small_id(planet), planet, sigma_e: se, sigma_i: si, forced_e: 0.0, stirred, last_update_yr: 0.0 }
    }

    #[test]
    fn laplace_b32_1_matches_high_res_quadrature() {
        for &alpha in &[0.0, 0.1, 0.5, 0.85, 0.92, 0.97] {
            let got = laplace_b32_1(alpha);
            if alpha == 0.0 {
                assert_eq!(got, 0.0);
                continue;
            }
            let n = 40_000usize;
            let d = PI / n as f64;
            let mut sum = 0.0;
            for k in 0..n {
                let psi = (k as f64 + 0.5) * d;
                let c = cos(psi);
                let denom = 1.0 - 2.0 * alpha * c + alpha * alpha;
                sum += c / (denom * sqrt(denom));
            }
            let exact = 2.0 / PI * sum * d;
            let rel = (got - exact).abs() / exact;
            assert!(rel < 1e-4, "alpha={alpha}: got {got}, exact {exact}, rel={rel}");
        }
    }

    #[test]
    fn scheduler_independence_across_disconnected_clusters() {
        let host_mass = 1.0;
        let star = host_mass * EARTH_PER_SUN;
        let cold_e = SMALL_ECCENTRICITY_SIGMA;
        let cold_i = SMALL_INCLINATION_SIGMA_DEG.to_radians();

        // Build two disconnected 3-planet clusters separated by K >> 25:
        // Cluster A (inner, around 0.04 au): tight (K ~ 6) in run 1 vs wide (K ~ 18) in run 2.
        // Cluster B (outer, around 0.85 au): identical K ~ 13 in both runs.
        let build = |seed: u64, k_inner: f64| {
            let mut sched = SmallScheduler::new(seed);
            let m = 3.0;
            let mut a = 0.04;
            let mut st = vec![mk_small_state(&mut sched, 1.5, m, a, host_mass, cold_e, cold_i, false)];
            for _ in 0..2 {
                let (next_a, _) = hill_step_period(a, 2.0 * m, k_inner, host_mass, 0.1, 1e4, true).unwrap();
                a = next_a;
                st.push(mk_small_state(&mut sched, 1.5, m, a, host_mass, cold_e, cold_i, false));
            }
            let mut b_a = 0.85;
            st.push(mk_small_state(&mut sched, 1.8, m, b_a, host_mass, cold_e, cold_i, false));
            for _ in 0..2 {
                let (next_a, _) = hill_step_period(b_a, 2.0 * m, 13.0, host_mass, 0.1, 1e4, true).unwrap();
                b_a = next_a;
                st.push(mk_small_state(&mut sched, 1.8, m, b_a, host_mass, cold_e, cold_i, false));
            }
            let gap_k = mutual_hill_spacing((st[2].planet.2, st[2].planet.3), (st[3].planet.2, st[3].planet.3), star);
            assert!(gap_k > SMALL_CLUSTER_HILL_MAX * 2.0, "expected decoupled gap, got K={gap_k}");
            (st, sched)
        };

        let mut verified = 0usize;
        for seed in 0..32u64 {
            let (mut s_tight, mut sch_tight) = build(seed, 6.0);
            let (mut s_wide, mut sch_wide) = build(seed, 18.0);
            let b_ids_orig: Vec<u64> = s_tight[3..6].iter().map(|s| s.id).collect();
            let mut t_tight = SmallHostTrace::default();
            let mut t_wide = SmallHostTrace::default();
            sculpt_small_step(&mut s_tight, &mut sch_tight, &[], host_mass, 0.0, 5e9, Some(&mut t_tight));
            sculpt_small_step(&mut s_wide, &mut sch_wide, &[], host_mass, 0.0, 5e9, Some(&mut t_wide));

            let b_tight: Vec<&SmallState> = s_tight.iter().filter(|s| s.planet.3 > 0.5).collect();
            let b_wide: Vec<&SmallState> = s_wide.iter().filter(|s| s.planet.3 > 0.5).collect();
            assert_eq!(b_tight.len(), b_wide.len(), "seed {seed}: outer cluster count diverged");
            for (x, y) in b_tight.iter().zip(&b_wide) {
                assert_eq!(x.planet.3, y.planet.3);
                assert_eq!(x.planet.2, y.planet.2);
                assert!((x.sigma_e - y.sigma_e).abs() < 1e-12);
                assert!((x.sigma_i - y.sigma_i).abs() < 1e-12);
            }
            if t_tight.sculpt_mergers > t_wide.sculpt_mergers && b_tight.len() == 3 {
                assert_eq!(sch_tight.lookup_cluster(&b_ids_orig), sch_wide.lookup_cluster(&b_ids_orig));
                verified += 1;
            }
        }
        assert!(verified >= 5, "expected at least 5 seeds where inner merged while outer kept exact deadline, got {verified}");
    }

    #[test]
    fn disconnected_clusters_just_above_25_hill_stay_decoupled() {
        let host_mass = 1.0;
        let star = host_mass * EARTH_PER_SUN;
        let cold_e = SMALL_ECCENTRICITY_SIGMA;
        let cold_i = SMALL_INCLINATION_SIGMA_DEG.to_radians();

        // Astra P0 regression: an inner pair (3 M⊕ + 3 M⊕) collides near ~0.16 au, separated from
        // an outer 3-planet cluster (~0.29 au) by a gap that remains just above
        // SMALL_CLUSTER_HILL_MAX (~26 R_H even for the 6 M⊕ merged survivor). Previously,
        // `eff_local` leaked ~0.06 dispersion across this gap and invalidated the outer cluster.
        let m = 3.0;
        let a0 = 0.155;
        let (a1, _) = hill_step_period(a0, 2.0 * m, 3.0, host_mass, 0.1, 1e4, true).unwrap();
        let a_surv = pow((m * sqrt(a0) + m * sqrt(a1)) / (2.0 * m), 2.0);
        let (b0, _) = hill_step_period(a_surv, 2.0 * m + m, 26.0, host_mass, 0.1, 1e4, true).unwrap();
        let (b1, _) = hill_step_period(b0, 2.0 * m, 18.0, host_mass, 0.1, 1e4, true).unwrap();
        let (b2, _) = hill_step_period(b1, 2.0 * m, 18.0, host_mass, 0.1, 1e4, true).unwrap();

        let post_gap_k = mutual_hill_spacing((2.0 * m, a_surv), (m, b0), star);
        assert!(post_gap_k > SMALL_CLUSTER_HILL_MAX && post_gap_k < SMALL_CLUSTER_HILL_MAX + 1.5, "expected post-merger K_gap ~ 26, got {post_gap_k}");
        assert!(b0 < 0.35, "outer cluster should be near ~0.30 au where old eff_local leaked, got {b0}");

        for seed in 0..16u64 {
            let mut sched = SmallScheduler::new(seed);
            let mut st = vec![
                mk_small_state(&mut sched, 1.5, m, a0, host_mass, cold_e, cold_i, false),
                mk_small_state(&mut sched, 1.5, m, a1, host_mass, cold_e, cold_i, false),
                mk_small_state(&mut sched, 1.5, m, b0, host_mass, cold_e, cold_i, false),
                mk_small_state(&mut sched, 1.5, m, b1, host_mass, cold_e, cold_i, false),
                mk_small_state(&mut sched, 1.5, m, b2, host_mass, cold_e, cold_i, false),
            ];
            let mut sched_ctrl = SmallScheduler::new(seed);
            let mut st_ctrl = vec![
                mk_small_state(&mut sched_ctrl, 1.5, m, b0, host_mass, cold_e, cold_i, false),
                mk_small_state(&mut sched_ctrl, 1.5, m, b1, host_mass, cold_e, cold_i, false),
                mk_small_state(&mut sched_ctrl, 1.5, m, b2, host_mass, cold_e, cold_i, false),
            ];
            let b_orig: Vec<(u64, f64, f64, f64)> = st[2..5].iter().map(|s| (s.id, s.planet.3, s.sigma_e, s.sigma_i)).collect();
            let b_ids_orig: Vec<u64> = b_orig.iter().map(|x| x.0).collect();

            let mut tr = SmallHostTrace::default();
            let hot = sculpt_small_step(&mut st, &mut sched, &[], host_mass, 0.0, 1e7, Some(&mut tr));
            sculpt_small_step(&mut st_ctrl, &mut sched_ctrl, &[], host_mass, 0.0, 1e7, None);
            assert!(hot && tr.sculpt_mergers == 1, "seed {seed}: expected exactly 1 inner merger, got {}", tr.sculpt_mergers);
            let outer: Vec<&SmallState> = st.iter().filter(|s| b_ids_orig.contains(&s.id)).collect();
            assert_eq!(outer.len(), 3, "seed {seed}: outer cluster IDs were invalidated across K=26 gap");
            for (s, &(_, orig_a, orig_se, orig_si)) in outer.iter().zip(&b_orig) {
                assert!((s.planet.3 - orig_a).abs() < 1e-12);
                assert!(s.sigma_e <= orig_se + 1e-12, "seed {seed}: outer sigma_e excited from {orig_se} to {}", s.sigma_e);
                assert!((s.sigma_i - orig_si).abs() < 1e-12, "seed {seed}: outer sigma_i excited from {orig_si} to {}", s.sigma_i);
                assert!(!s.stirred, "seed {seed}: outer planet marked stirred across K=26 gap");
            }
            let got_deadline = sched.lookup_cluster(&b_ids_orig);
            let ctrl_deadline = sched_ctrl.lookup_cluster(&b_ids_orig);
            assert!(got_deadline.is_some());
            assert_eq!(got_deadline, ctrl_deadline, "seed {seed}: outer deadline differed from standalone control");
        }
    }

    #[test]
    fn two_independently_evolving_clusters_are_bitwise_independent() {
        // Astra P1 regression: local-ancestry ID derivation ensures an unrelated inner cluster
        // merging does not alter the replacement IDs or subsequent Pu & Wu draws of an
        // independently evolving 4-planet outer cluster across multiple mergers.
        let host_mass = 1.0;
        let star = host_mass * EARTH_PER_SUN;
        let cold_e = SMALL_ECCENTRICITY_SIGMA;
        let cold_i = SMALL_INCLINATION_SIGMA_DEG.to_radians();
        let m = 3.0;

        let mut b_axes = vec![0.60];
        for _ in 0..3 {
            let (next_a, _) = hill_step_period(*b_axes.last().unwrap(), 2.0 * m, 8.2, host_mass, 0.1, 1e4, true).unwrap();
            b_axes.push(next_a);
        }
        let mut a_axes = vec![0.04];
        for _ in 0..2 {
            let (next_a, _) = hill_step_period(*a_axes.last().unwrap(), 2.0 * m, 5.5, host_mass, 0.1, 1e4, true).unwrap();
            a_axes.push(next_a);
        }
        let gap_k = mutual_hill_spacing((3.0 * m, *a_axes.last().unwrap()), (m, b_axes[0]), star);
        assert!(gap_k > SMALL_CLUSTER_HILL_MAX * 2.0, "expected decoupled gap, got K={gap_k}");

        let mut both_merged = 0usize;
        for seed in 0..48u64 {
            let mut sch_both = SmallScheduler::new(seed);
            let mut st_both = Vec::new();
            for &a in &a_axes {
                st_both.push(mk_small_state(&mut sch_both, 1.5, m, a, host_mass, cold_e, cold_i, false));
            }
            for &a in &b_axes {
                st_both.push(mk_small_state(&mut sch_both, 1.8, m, a, host_mass, cold_e, cold_i, false));
            }

            let mut sch_outer = SmallScheduler::new(seed);
            let mut st_outer = Vec::new();
            for &a in &b_axes {
                st_outer.push(mk_small_state(&mut sch_outer, 1.8, m, a, host_mass, cold_e, cold_i, false));
            }

            let mut tr_both = SmallHostTrace::default();
            let mut tr_outer = SmallHostTrace::default();
            sculpt_small_step(&mut st_both, &mut sch_both, &[], host_mass, 0.0, 5e9, Some(&mut tr_both));
            sculpt_small_step(&mut st_outer, &mut sch_outer, &[], host_mass, 0.0, 5e9, Some(&mut tr_outer));

            let outer_from_both: Vec<&SmallState> = st_both.iter().filter(|s| s.planet.3 > 0.4).collect();
            assert_eq!(outer_from_both.len(), st_outer.len(), "seed {seed}: outer survivor count diverged");
            for (x, y) in outer_from_both.iter().zip(&st_outer) {
                assert_eq!(x.id, y.id, "seed {seed}: outer replacement ID diverged");
                assert_eq!(x.planet.3.to_bits(), y.planet.3.to_bits(), "seed {seed}: outer a diverged");
                assert_eq!(x.planet.2.to_bits(), y.planet.2.to_bits(), "seed {seed}: outer mass diverged");
                assert_eq!(x.sigma_e.to_bits(), y.sigma_e.to_bits(), "seed {seed}: outer sigma_e diverged");
                assert_eq!(x.sigma_i.to_bits(), y.sigma_i.to_bits(), "seed {seed}: outer sigma_i diverged");
            }
            if tr_outer.sculpt_mergers >= 1 && tr_both.sculpt_mergers > tr_outer.sculpt_mergers {
                both_merged += 1;
            }
        }
        assert!(both_merged >= 10, "expected >= 10 seeds where BOTH inner and 4-planet outer clusters merged, got {both_merged}");
    }

    #[test]
    fn post_scatter_merger_updates_sustained_giant_forcing() {
        let host_mass = 1.0;
        let cold_e = SMALL_ECCENTRICITY_SIGMA;
        let cold_i = SMALL_INCLINATION_SIGMA_DEG.to_radians();
        let mut sched = SmallScheduler::new(42);
        let a0 = 0.08;
        let (a1, _) = hill_step_period(a0, 6.0, 3.0, host_mass, 0.1, 1e4, true).unwrap();
        let (a2, _) = hill_step_period(a1, 6.0, 14.0, host_mass, 0.1, 1e4, true).unwrap();
        let mut st = vec![
            mk_small_state(&mut sched, 1.5, 3.0, a0, host_mass, cold_e, cold_i, false),
            mk_small_state(&mut sched, 1.5, 3.0, a1, host_mass, cold_e, cold_i, false),
            mk_small_state(&mut sched, 1.8, 3.0, a2, host_mass, cold_e, cold_i, false),
        ];
        let giant = Draft {
            giant: true,
            inclination_sigma: 5.0,
            ecc_sigma: 0.0,
            hem: false,
            prim_tag: 0,
            mass: 300.0,
            radius: 11.0,
            a: 1.5,
            period: DAYS_PER_YEAR * sqrt(1.5_f64.powi(3) / host_mass),
            e: 0.35,
        };
        let giants = [giant];
        apply_giant_secular_stirring(&mut st, &giants, host_mass);
        let pre_forced_0 = st[0].forced_e;
        let pre_forced_2 = st[2].forced_e;

        let mut tr = SmallHostTrace::default();
        let hot = sculpt_small_step(&mut st, &mut sched, &giants, host_mass, 0.0, 1e5, Some(&mut tr));
        assert!(hot && tr.sculpt_mergers >= 1, "expected inner pair (K=3.0) to merge immediately");
        let expected = compute_giant_secular_forcing(&st, &giants, host_mass);
        for (s, &(fe, _)) in st.iter().zip(&expected) {
            assert!((s.forced_e - fe).abs() < 1e-12, "stale forced_e {} vs recomputed {fe}", s.forced_e);
        }
        // Architecture changed (3 -> 2 planets, new semimajor axis & self-precession), so forcing updated:
        assert!((st[0].forced_e - pre_forced_0).abs() > 1e-6 || (st.last().unwrap().forced_e - pre_forced_2).abs() > 1e-6);

        // Calling refresh_giant_secular_floor repeatedly must be idempotent (no quadrature double-counting):
        let se_before: Vec<f64> = st.iter().map(|s| s.sigma_e).collect();
        refresh_giant_secular_floor(&mut st, &giants, host_mass);
        refresh_giant_secular_floor(&mut st, &giants, host_mass);
        for (s, &before) in st.iter().zip(&se_before) {
            assert!((s.sigma_e - before).abs() < 1e-13, "refresh double-counted sigma_e: {before} -> {}", s.sigma_e);
        }
    }

    #[test]
    fn scheduler_interval_partition_invariance() {
        let host_mass = 0.5;
        let cold_e = SMALL_ECCENTRICITY_SIGMA;
        let cold_i = SMALL_INCLINATION_SIGMA_DEG.to_radians();
        let build = |seed: u64| {
            let mut sched = SmallScheduler::new(seed);
            let m = 3.0;
            let mut a = 0.05;
            let mut st = vec![mk_small_state(&mut sched, 1.6, m, a, host_mass, cold_e, cold_i, false)];
            for _ in 0..4 {
                let (next_a, _) = hill_step_period(a, 2.0 * m, 8.8, host_mass, 0.1, 1e4, true).unwrap();
                a = next_a;
                st.push(mk_small_state(&mut sched, 1.6, m, a, host_mass, cold_e, cold_i, false));
            }
            (st, sched)
        };
        let t_total = 5e9;
        let t_mid = 1.2e8;
        let mut merged_cases = 0usize;
        for seed in 0..40u64 {
            let (mut s_full, mut sch_full) = build(seed);
            let (mut s_split, mut sch_split) = build(seed);
            let mut tr_full = SmallHostTrace::default();
            let mut tr_split = SmallHostTrace::default();

            let hot_full = sculpt_small_step(&mut s_full, &mut sch_full, &[], host_mass, 0.0, t_total, Some(&mut tr_full));
            let hot_1 = sculpt_small_step(&mut s_split, &mut sch_split, &[], host_mass, 0.0, t_mid, Some(&mut tr_split));
            for s in &mut s_split {
                damp_small_state_to(s, t_mid, host_mass);
            }
            let hot_2 = sculpt_small_step(&mut s_split, &mut sch_split, &[], host_mass, t_mid, t_total, Some(&mut tr_split));

            for s in &mut s_full {
                damp_small_state_to(s, t_total, host_mass);
            }
            for s in &mut s_split {
                damp_small_state_to(s, t_total, host_mass);
            }
            assert_eq!(hot_full, hot_1 || hot_2, "seed {seed}: hot flag mismatch");
            assert_eq!(s_full.len(), s_split.len(), "seed {seed}: survivor count mismatch");
            assert_eq!(tr_full.sculpt_mergers, tr_split.sculpt_mergers);
            assert_eq!(tr_full.pu_wu_events, tr_split.pu_wu_events);
            assert_eq!(tr_full.stirred_direct_encounters, tr_split.stirred_direct_encounters);
            for (a, b) in s_full.iter().zip(&s_split) {
                assert!((a.planet.3 - b.planet.3).abs() < 1e-12);
                assert!((a.planet.2 - b.planet.2).abs() < 1e-12);
                assert!((a.sigma_e - b.sigma_e).abs() < 1e-10, "seed {seed}: sigma_e {} vs {}", a.sigma_e, b.sigma_e);
                assert!((a.sigma_i - b.sigma_i).abs() < 1e-12);
            }
            if tr_full.sculpt_mergers > 0 {
                merged_cases += 1;
            }
        }
        assert!(merged_cases >= 10, "expected at least 10 merging seeds, got {merged_cases}");
    }

    #[test]
    fn cold_pairs_do_not_immediately_collapse() {
        let cold_e = SMALL_ECCENTRICITY_SIGMA;
        let cold_i = SMALL_INCLINATION_SIGMA_DEG.to_radians();
        for &(host_mass, m_p, k) in &[(1.0, 2.0, 6.0), (1.0, 3.0, 7.5), (0.35, 2.0, 5.5), (0.35, 3.0, 8.5)] {
            let mut sched = SmallScheduler::new(123);
            let a0 = 0.08;
            let (a1, _) = hill_step_period(a0, 2.0 * m_p, k, host_mass, 0.1, 1e4, true).unwrap();
            let mut st = vec![
                mk_small_state(&mut sched, 1.4, m_p, a0, host_mass, cold_e, cold_i, false),
                mk_small_state(&mut sched, 1.4, m_p, a1, host_mass, cold_e, cold_i, false),
            ];
            let mut trace = SmallHostTrace::default();
            let hot = sculpt_small_step(&mut st, &mut sched, &[], host_mass, 0.0, 5e9, Some(&mut trace));
            assert!(!hot, "cold pair (M*={host_mass}, m={m_p}, K={k}) should survive");
            assert_eq!(st.len(), 2);
            assert_eq!(trace.cold_direct_encounters, 0);
            assert_eq!(trace.sculpt_mergers, 0);
        }
    }

    #[test]
    fn amd_marginal_exceedance_does_not_force_collapse() {
        // Two stirred non-crossing planets with high inclination (high AMD > C_c) but modest
        // eccentricity (radial excursion < delta_a): Stage C must record AMD exceedance
        // diagnostically without forcing a deterministic 10^3-orbit collision.
        let host_mass = 1.0;
        let mut sched = SmallScheduler::new(99);
        let a0 = 0.10;
        let (a1, _) = hill_step_period(a0, 6.0, 12.0, host_mass, 0.1, 1e4, true).unwrap();
        let mut st = vec![
            mk_small_state(&mut sched, 1.8, 3.0, a0, host_mass, 0.05, 0.30, true),
            mk_small_state(&mut sched, 1.8, 3.0, a1, host_mass, 0.05, 0.30, true),
        ];
        let amd = cluster_stirred_amd(&st, 0.0, host_mass);
        let cc = pair_critical_amd(3.0, a0, 3.0, a1);
        assert!(amd > cc, "test setup requires AMD ({amd}) > C_c ({cc})");
        let e_rms = std::f64::consts::SQRT_2 * 0.05;
        assert!(a0 * e_rms + a1 * e_rms < a1 - a0, "test setup must be non-crossing even at anti-aligned apsides");

        let mut trace = SmallHostTrace::default();
        let hot = sculpt_small_step(&mut st, &mut sched, &[], host_mass, 0.0, 5e9, Some(&mut trace));
        assert!(!hot, "marginal AMD exceedance must not trigger deterministic collision");
        assert_eq!(st.len(), 2);
        assert_eq!(trace.sculpt_mergers, 0);
        assert_eq!(trace.amd_exceedances, 1);
    }

    #[test]
    fn intermediate_tidal_damping_semigroup_and_secular_floor() {
        let host_mass = 1.0;
        // Close-in rocky planet (P ~ 3 d, tau_e ~ few × 10^7 yr):
        let a = 0.04;
        let p = DAYS_PER_YEAR * sqrt(a * a * a / host_mass);
        let base = SmallState {
            id: 1,
            planet: (1.2, p, 1.8, a),
            sigma_e: 0.20,
            sigma_i: 0.10,
            forced_e: 0.04,
            stirred: true,
            last_update_yr: 0.0,
        };
        let tau = small_tidal_circ_yr(a, p, 1.8, 1.2, host_mass);
        assert!(tau > 1e6 && tau < 1e9, "expected intermediate tidal timescale, got {tau}");

        // 1. Semigroup exactness across arbitrary split times:
        let mut one_step = base;
        damp_small_state_to(&mut one_step, 5.0 * tau, host_mass);
        let mut two_step = base;
        damp_small_state_to(&mut two_step, 1.3 * tau, host_mass);
        damp_small_state_to(&mut two_step, 5.0 * tau, host_mass);
        assert!((one_step.sigma_e - two_step.sigma_e).abs() < 1e-13);

        // 2. Long-time damping approaches sustained secular floor forced_e / sqrt(2):
        let mut long_forced = base;
        damp_small_state_to(&mut long_forced, 100.0 * tau, host_mass);
        let expected_floor = base.forced_e / std::f64::consts::SQRT_2;
        assert!((long_forced.sigma_e - expected_floor).abs() < 1e-12);

        // 3. Without an outer giant (forced_e = 0), damps all the way below 0.025 (no universal floor):
        let mut long_free = SmallState { forced_e: 0.0, ..base };
        damp_small_state_to(&mut long_free, 100.0 * tau, host_mass);
        assert!(long_free.sigma_e < 1e-6, "expected full circularization without giant, got {}", long_free.sigma_e);
    }

    #[test]
    fn merger_radius_is_symmetric_and_physical() {
        let rocky_heavy: Small = (rocky_radius(4.0), 15.0, 4.0, 0.12);
        let rocky_light: Small = (rocky_radius(2.0), 22.0, 2.0, 0.15);
        let sub_nep_light: Small = (2.6, 20.0, 3.5, 0.14);
        let sub_nep_heavy: Small = (3.1, 35.0, 6.0, 0.21);

        // 1. Exact (p, q) <-> (q, p) symmetry across all combinations and both period regimes:
        for &(p, q) in &[(rocky_heavy, sub_nep_light), (sub_nep_light, sub_nep_heavy), (rocky_heavy, rocky_light)] {
            for &per in &[15.0, 150.0] {
                let r_pq = merger_radius(p, q, per);
                let r_qp = merger_radius(q, p, per);
                assert!((r_pq - r_qp).abs() < 1e-13, "merger_radius asymmetric at P={per}: {r_pq} vs {r_qp}");
            }
        }
        // 2. Rocky + rocky stays on the rocky branch:
        let r_rr = merger_radius(rocky_heavy, rocky_light, 20.0);
        assert!((r_rr - rocky_radius(6.0)).abs() < 1e-12);
        // 3. Heavier rocky + lighter sub-Neptune retains a real envelope rather than dropping it:
        let r_rs = merger_radius(rocky_heavy, sub_nep_light, 150.0);
        assert!(r_rs > rocky_radius(7.5) + 0.5, "sub-Neptune envelope should survive merger: got {r_rs}");
        // 4. Equal-mass, equal-envelope merger loses ~16% of envelope thickness (0.75^0.59, never inflates):
        let env0 = sub_nep_light.0 - rocky_radius(sub_nep_light.2);
        let r_eq = merger_radius(sub_nep_light, sub_nep_light, 150.0);
        let env_new = r_eq - rocky_radius(2.0 * sub_nep_light.2);
        let expected_ratio = pow(0.75, 0.59);
        assert!((env_new / env0 - expected_ratio).abs() < 1e-12, "equal-envelope ratio {} vs {expected_ratio}", env_new / env0);
        // 5. Close-in tenuous envelope remnant below 2.0 R⊕ is photoevaporated to bare rocky core:
        let thin_env: Small = (rocky_radius(1.5) + 0.25, 10.0, 1.5, 0.09);
        let r_strip = merger_radius(thin_env, rocky_light, 15.0);
        assert!((r_strip - rocky_radius(3.5)).abs() < 1e-12, "close-in tenuous remnant should strip to core, got {r_strip}");
    }

    #[test]
    fn radial_size_ordering_lifts_outer_larger() {
        let _lock = TEST_CAL_LOCK.lock().unwrap();
        let (mut outer_gt, mut pairs) = (0usize, 0usize);
        let mut radii = Vec::new();
        for seed in 0..1500u64 {
            let mut rng = Rng::keyed(seed, b"radial size test", &[]);
            let ps = draw_small(&mut rng, 1.0);
            for p in &ps {
                radii.push(p.0);
            }
            for w in ps.windows(2) {
                pairs += 1;
                if w[1].0 > w[0].0 {
                    outer_gt += 1;
                }
            }
        }
        assert!(pairs > 500);
        let frac = outer_gt as f64 / pairs as f64;
        assert!(frac > 0.58 && frac < 0.76, "expected primordial outer_larger in (0.58, 0.76), got {frac:.4}");
        radii.sort_by(f64::total_cmp);
        let med = radii[radii.len() / 2];
        assert!(med > 1.0 && med < 2.6, "unexpected median small radius {med:.3}");
    }
}
