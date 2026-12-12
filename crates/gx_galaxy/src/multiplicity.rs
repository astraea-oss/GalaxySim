//! Seeded binary and triple systems (Python `multiplicity.py`, Model 26+).
//!
//! Each sampled object is kept as a system primary with a probability that depends on its birth
//! mass; kept primaries receive coeval companions. The keep probability is solved from the highest
//! masses down so that primaries plus companions reproduce the calibrated mass function.

use crate::model::{IMF_EDGES, imf_cdf};
use gx_core::rng::draw;
use libm::{cos, log, log10, pow, sqrt};
use std::f64::consts::TAU;
use std::sync::OnceLock;

const MULTIPLICITY_EDGES: [f64; 9] = [0.01, 0.075, 0.15, 0.30, 0.60, 1.05, 2.0, 8.0, 120.0];
const MULTIPLE_FRACTION: [f64; 8] = [0.22, 0.180, 0.215, 0.283, 0.441, 0.474, 0.65, 0.80];
const HIGHER_ORDER_FRACTION: [f64; 8] = [0.019, 0.012, 0.029, 0.045, 0.137, 0.118, 0.35, 0.50];
const MASS_RATIO_EDGES: [f64; 6] = [0.01, 0.1, 0.6, 1.4, 8.0, 120.0];
const MASS_RATIO_GAMMA: [f64; 5] = [4.2, 0.4, 0.3, -0.5, -0.1];
const MIN_MASS_RATIO: f64 = 0.1;
pub const MIN_COMPANION_MASS: f64 = 0.01;
const LOG_P_RANGE: (f64, f64) = (-0.3, 8.0);
pub const DAYS_PER_YEAR: f64 = 365.25;

#[derive(Clone, Copy, Debug)]
enum PeriodMode {
    /// Log-normal around a separation (au) converted with the system mass.
    PeakAu(f64, f64),
    /// Log-normal around log10 P (days).
    LogP(f64, f64),
    /// Flat in log10 P between two values.
    Flat(f64, f64),
    /// (log10 P)^index between two values of log10 P (Sana et al. 2012: index −0.55 on 0.15–3.5).
    Power(f64, f64, f64),
}

const PERIOD_EDGES: [f64; 6] = [0.01, 0.1, 0.6, 1.5, 8.0, 120.0];
const PERIOD_MODES: [&[(f64, PeriodMode)]; 5] = [
    &[(1.0, PeriodMode::PeakAu(4.5, 0.5))],
    &[(1.0, PeriodMode::PeakAu(5.3, 1.3))],
    &[(1.0, PeriodMode::LogP(5.03, 2.3))],
    &[(0.5, PeriodMode::LogP(1.0, 0.5)), (0.5, PeriodMode::PeakAu(350.0, 1.0))],
    // Sana et al. (2012): 69% of O stars have a spectroscopic companion (log P 0.15–3.5); with the
    // 80% multiple fraction, 86% of companions follow their distribution and the rest are wide.
    &[(0.8625, PeriodMode::Power(-0.55, 0.15, 3.5)), (0.1375, PeriodMode::Flat(3.5, 7.0))],
];
const SOLVER_BINS: usize = 480;
const MAX_ORBIT_ATTEMPTS: u8 = 16;

/// Orbit of one component, or of an inner pair, about its host (component indices).
#[derive(Clone, Debug, PartialEq)]
pub struct Orbit {
    pub host: Vec<u8>,
    pub period_days: f64,
    pub semimajor_au: f64,
    pub eccentricity: f64,
}

#[derive(Clone, Debug)]
pub struct SystemPlan {
    pub masses: Vec<f64>,
    /// orbits[k − 1] belongs to component k.
    pub orbits: Vec<Orbit>,
}

fn bin(edges: &[f64], mass: f64) -> usize {
    let upper = edges.partition_point(|&edge| edge <= mass);
    upper.saturating_sub(1).min(edges.len() - 2)
}

/// (multiple-system fraction, triple-or-higher fraction) for a primary mass.
pub fn multiplicity(mass: f64) -> (f64, f64) {
    let index = bin(&MULTIPLICITY_EDGES, mass);
    (MULTIPLE_FRACTION[index], HIGHER_ORDER_FRACTION[index])
}

fn companions_per_primary(mass: f64) -> f64 {
    let (multiple, higher) = multiplicity(mass);
    multiple + higher
}

fn mass_ratio_lower(mass: f64) -> f64 {
    MIN_MASS_RATIO.max(MIN_COMPANION_MASS / mass)
}

pub fn mass_ratio_cdf(q: f64, mass: f64) -> f64 {
    let lower = mass_ratio_lower(mass);
    if q <= lower {
        return 0.0;
    }
    if q >= 1.0 {
        return 1.0;
    }
    let gamma = MASS_RATIO_GAMMA[bin(&MASS_RATIO_EDGES, mass)];
    let exponent = gamma + 1.0;
    (pow(q, exponent) - pow(lower, exponent)) / (1.0 - pow(lower, exponent))
}

fn sample_mass_ratio(mass: f64, u: f64) -> f64 {
    let lower = mass_ratio_lower(mass);
    if lower >= 1.0 {
        return 1.0;
    }
    let gamma = MASS_RATIO_GAMMA[bin(&MASS_RATIO_EDGES, mass)];
    let exponent = gamma + 1.0;
    pow(pow(lower, exponent) + u * (1.0 - pow(lower, exponent)), 1.0 / exponent)
}

fn keep_table() -> &'static (Vec<f64>, Vec<f64>) {
    static TABLE: OnceLock<(Vec<f64>, Vec<f64>)> = OnceLock::new();
    TABLE.get_or_init(|| {
        let (low, high) = (log10(IMF_EDGES[0]), log10(IMF_EDGES[7]));
        let mut edges: Vec<f64> =
            (0..=SOLVER_BINS).map(|i| pow(10.0, low + (high - low) * i as f64 / SOLVER_BINS as f64)).collect();
        edges[0] = IMF_EDGES[0];
        edges[SOLVER_BINS] = IMF_EDGES[7];
        let objects: Vec<f64> = edges.windows(2).map(|w| imf_cdf(w[1]) - imf_cdf(w[0])).collect();
        let mut incoming = vec![0.0; SOLVER_BINS];
        let mut keep = vec![1.0; SOLVER_BINS];
        for j in (0..SOLVER_BINS).rev() {
            if objects[j] <= 0.0 {
                continue;
            }
            let centre = sqrt(edges[j] * edges[j + 1]);
            let rate = companions_per_primary(centre);
            let shares: Vec<f64> = (0..=j)
                .map(|i| mass_ratio_cdf((edges[i + 1] / centre).min(1.0), centre) - mass_ratio_cdf(edges[i] / centre, centre))
                .collect();
            let kept = (objects[j] - incoming[j]) / (1.0 + rate * shares[j]);
            assert!(kept >= 0.0, "companions exceed the sampled objects near {centre:.3} M☉");
            keep[j] = kept / objects[j];
            for i in 0..j {
                incoming[i] += kept * rate * shares[i];
            }
        }
        (edges, keep)
    })
}

pub fn primary_probability(mass: f64) -> f64 {
    let (edges, keep) = keep_table();
    keep[bin(edges, mass)]
}

fn uniform(key: &[u8; 16], stage: &[u8], index: u64) -> f64 {
    let mut tag = b"system:".to_vec();
    tag.extend_from_slice(stage);
    draw(key, &tag, index)
}

fn normal(key: &[u8; 16], stage: &[u8], index: u64) -> f64 {
    let u = 1.0 - uniform(key, &[stage, b":u"].concat(), index);
    let v = uniform(key, &[stage, b":v"].concat(), index);
    sqrt(-2.0 * log(u)) * cos(TAU * v)
}

/// Rough zero-age main-sequence radius (au), only used to avoid contact orbits.
fn radius_au(mass: f64) -> f64 {
    let radius_solar = 0.1f64.max(if mass < 1.0 { pow(mass, 0.8) } else { pow(mass, 0.57) });
    radius_solar / 215.03
}

fn log_period(primary_mass: f64, total_mass: f64, key: &[u8; 16], stage: &[u8], index: u64) -> f64 {
    let modes = PERIOD_MODES[bin(&PERIOD_EDGES, primary_mass)];
    let mut pick = uniform(key, &[stage, b":mode"].concat(), index);
    let mut chosen = modes[modes.len() - 1].1;
    for &(weight, mode) in modes {
        chosen = mode;
        if pick < weight {
            break;
        }
        pick -= weight;
    }
    let value = match chosen {
        PeriodMode::Flat(lo, hi) => lo + (hi - lo) * uniform(key, &[stage, b":flat"].concat(), index),
        PeriodMode::LogP(mean, sigma) => mean + sigma * normal(key, stage, index),
        PeriodMode::Power(index_, lo, hi) => {
            let k = index_ + 1.0;
            let u = uniform(key, &[stage, b":flat"].concat(), index);
            pow(pow(lo, k) + u * (pow(hi, k) - pow(lo, k)), 1.0 / k)
        }
        PeriodMode::PeakAu(peak_au, sigma) => {
            let mean = log10(DAYS_PER_YEAR * sqrt(peak_au * peak_au * peak_au / total_mass));
            mean + sigma * normal(key, stage, index)
        }
    };
    value.max(LOG_P_RANGE.0).min(LOG_P_RANGE.1)
}

pub fn semimajor_au(period_days: f64, total_mass: f64) -> f64 {
    libm::cbrt(total_mass * (period_days / DAYS_PER_YEAR) * (period_days / DAYS_PER_YEAR))
}

/// Moe & Di Stefano (2017): circular below 2 days, ≤ 0.4 below 20 days, thermal beyond.
fn eccentricity(period_days: f64, key: &[u8; 16], stage: &[u8], index: u64) -> f64 {
    if period_days <= 2.0 {
        return 0.0;
    }
    let mut limit = 1.0 - pow(period_days / 2.0, -2.0 / 3.0);
    if period_days < 20.0 {
        limit = limit.min(0.4);
    }
    limit = limit.min(0.95);
    limit * sqrt(uniform(key, &[stage, b":e"].concat(), index))
}

fn pair_orbit(host: &[u8], primary_mass: f64, masses: &[f64], key: &[u8; 16], stage: &[u8], index: u64) -> Orbit {
    let total: f64 = masses.iter().sum();
    let contact = 2.0 * masses.iter().map(|&m| radius_au(m)).sum::<f64>();
    for attempt in 0..MAX_ORBIT_ATTEMPTS {
        let tag = [stage, &[attempt]].concat();
        let period = pow(10.0, log_period(primary_mass, total, key, &tag, index));
        let e = eccentricity(period, key, &tag, index);
        let axis = semimajor_au(period, total);
        if axis * (1.0 - e) > contact {
            return Orbit { host: host.to_vec(), period_days: period, semimajor_au: axis, eccentricity: e };
        }
    }
    let axis = contact * 1.05;
    Orbit {
        host: host.to_vec(),
        period_days: DAYS_PER_YEAR * sqrt(axis * axis * axis / total),
        semimajor_au: axis,
        eccentricity: 0.0,
    }
}

/// Minimum outer/inner semimajor-axis ratio for a stable coplanar triple (Mardling & Aarseth).
pub fn mardling_aarseth_limit(outer_mass_ratio: f64, outer_eccentricity: f64) -> f64 {
    2.8 * pow(1.0 + outer_mass_ratio, 0.4) * pow(1.0 + outer_eccentricity, 0.4) * pow(1.0 - outer_eccentricity, -1.2)
}

/// The system for a sampled object, or None if this object is absorbed as a companion slot.
pub fn system_plan(mass: f64, key: &[u8; 16], index: u64) -> Option<SystemPlan> {
    if uniform(key, b"keep", index) >= primary_probability(mass) {
        return None;
    }
    let (multiple, higher) = multiplicity(mass);
    let pick = uniform(key, b"order", index);
    let size = if pick < higher {
        3
    } else if pick < multiple {
        2
    } else {
        1
    };
    if size == 1 {
        return Some(SystemPlan { masses: vec![mass], orbits: vec![] });
    }
    let mut masses = vec![mass];
    for component in 1..size {
        let q = sample_mass_ratio(mass, uniform(key, &[b"q".as_slice(), &[component as u8]].concat(), index));
        masses.push(MIN_COMPANION_MASS.max(q * mass));
    }
    let inner = pair_orbit(&[0], mass, &masses[..2], key, b"inner", index);
    if size == 2 {
        return Some(SystemPlan { masses, orbits: vec![inner] });
    }
    let outer_ratio = masses[2] / (masses[0] + masses[1]);
    let mut outer = None;
    let mut last = None;
    for attempt in 0..MAX_ORBIT_ATTEMPTS {
        let candidate = pair_orbit(&[0, 1], mass, &masses, key, &[b"outer".as_slice(), &[attempt]].concat(), index);
        if candidate.semimajor_au >= inner.semimajor_au * mardling_aarseth_limit(outer_ratio, candidate.eccentricity) {
            outer = Some(candidate);
            break;
        }
        last = Some(candidate);
    }
    let outer = outer.unwrap_or_else(|| {
        let last = last.expect("attempted");
        let axis = 1.05 * inner.semimajor_au * mardling_aarseth_limit(outer_ratio, last.eccentricity);
        let total: f64 = masses.iter().sum();
        Orbit {
            host: vec![0, 1],
            period_days: DAYS_PER_YEAR * sqrt(axis * axis * axis / total),
            semimajor_au: axis,
            eccentricity: last.eccentricity,
        }
    });
    Some(SystemPlan { masses, orbits: vec![inner, outer] })
}

pub fn expected_systems_per_object() -> f64 {
    let (edges, keep) = keep_table();
    edges.windows(2).zip(keep).map(|(w, p)| (imf_cdf(w[1]) - imf_cdf(w[0])) * p).sum::<f64>()
        / (imf_cdf(IMF_EDGES[7]) - imf_cdf(IMF_EDGES[0]))
}

