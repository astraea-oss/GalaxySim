//! History and rogue-planet rows (Python `history_benchmark.py`; seeds 42–45, 25 pc; rogues 12 pc).

use crate::hosts::systems;
use crate::score::{Estimate, Row, jackknife};
use gx_core::Rng;
use gx_galaxy::model::SUN;
use gx_galaxy::sampler::neighbourhood_with;
use gx_galaxy::stellar::{Kind, StellarGrid};
use gx_system::outer::system_bodies;
use gx_system::planets::{Planet, Population};
use gx_system::rogues::{REFERENCE_MASS, neighbourhood_rogues};
use libm::{acos, cos, log, pow, sin, sqrt};
use std::f64::consts::PI;

const KEPLER_CDPP_6H: f64 = 60e-6;
const KEPLER_YEARS: f64 = 4.0;
const DETECTION_SNR: f64 = 7.1;
const VIEWS: usize = 100;

#[derive(Default)]
struct Seed {
    reference: f64,
    rogue_masses: Vec<f64>,
    hot: (f64, f64),
    warm: (f64, f64),
    /// Detected systems with 1, 2 and ≥ 3 detected small planets.
    detected: [f64; 3],
    singles: Vec<f64>,
    multis: Vec<f64>,
    inner: (f64, f64),
    inner_given_cold: (f64, f64),
}

/// Maximum-likelihood k of dN/d ln M ∝ M^−k on [low, high].
fn slope_mle(values: &[f64], low: f64, high: f64) -> Option<f64> {
    if values.len() < 30 {
        return None;
    }
    let mean_log = values.iter().map(|v| log(*v)).sum::<f64>() / values.len() as f64;
    let (mut lo, mut hi) = (0.01, 4.0);
    for _ in 0..80 {
        let k = (lo + hi) / 2.0;
        let (a, b) = (pow(low, -k), pow(high, -k));
        let expected = (a * log(low) - b * log(high)) / (a - b) + 1.0 / k;
        if expected > mean_log {
            lo = k;
        } else {
            hi = k;
        }
    }
    Some((lo + hi) / 2.0)
}

fn rayleigh(values: &[f64]) -> Option<f64> {
    (!values.is_empty()).then(|| sqrt(values.iter().map(|e| e * e).sum::<f64>() / (2.0 * values.len() as f64)))
}

pub(crate) fn is_kepler_small(p: &Planet) -> bool {
    (1.0..6.0).contains(&p.radius_earth) && 5.0 < p.period_days && p.period_days < 400.0
}

pub(crate) fn kepler_detects(p: &Planet, r_star_sun: f64, plane: f64, centre_deg: f64, omega: f64) -> bool {
    let r_star = r_star_sun / 215.032;
    let i = plane + (p.inclination_deg - centre_deg) * PI / 180.0;
    let e = p.eccentricity;
    let k = p.radius_earth / (r_star_sun * 109.1);
    let b = p.semimajor_au / r_star * cos(i).abs() * (1.0 - e * e) / (1.0 + e * sin(omega));
    if b >= 1.0 + k {
        return false;
    }
    let duration_h = p.period_days * 24.0 / PI * r_star / p.semimajor_au * sqrt(((1.0 + k) * (1.0 + k) - b * b).max(0.0)) * sqrt(1.0 - e * e) / (1.0 + e * sin(omega));
    let transits = KEPLER_YEARS * 365.25 / p.period_days;
    k * k / KEPLER_CDPP_6H * sqrt(transits * duration_h / 6.0) > DETECTION_SNR
}

/// Observe one FGK host across `VIEWS` random viewing planes using the exact `histories.rs` RNG
/// draw sequence, invoking `on_view(det_centre_all, det_centre_small)` for each view.
/// Returns the number of intrinsic Kepler-window small planets on the host.
pub(crate) fn observe_kepler_host<F: FnMut(&[(f64, f64)], &[f64])>(planets: &[Planet], r_star_sun: f64, rng: &mut Rng, mut on_view: F) -> usize {
    let small: Vec<&Planet> = planets.iter().filter(|p| is_kepler_small(p)).collect();
    if small.is_empty() {
        return 0;
    }
    let centre_all = planets.iter().map(|p| p.inclination_deg).sum::<f64>() / planets.len() as f64;
    let centre_small = small.iter().map(|p| p.inclination_deg).sum::<f64>() / small.len() as f64;
    let mut det_all = Vec::with_capacity(small.len());
    let mut det_small = Vec::with_capacity(small.len());
    for _ in 0..VIEWS {
        let plane = acos(2.0 * rng.random() - 1.0);
        det_all.clear();
        det_small.clear();
        for p in &small {
            let omega = 2.0 * PI * rng.random();
            if kepler_detects(p, r_star_sun, plane, centre_all, omega) {
                det_all.push((p.eccentricity, p.period_days));
            }
            if kepler_detects(p, r_star_sun, plane, centre_small, omega) {
                det_small.push(p.eccentricity);
            }
        }
        on_view(&det_all, &det_small);
    }
    small.len()
}

pub fn rows(seeds: std::ops::Range<u64>) -> Vec<Row> {
    let grid = StellarGrid::get();
    let python_seeds = 4;
    let mut per_seed = Vec::new();
    for seed in seeds {
        let mut s = Seed::default();
        s.reference = neighbourhood_with(seed, 12.0, SUN, false).iter().filter(|b| (REFERENCE_MASS.0..=REFERENCE_MASS.1).contains(&b.initial_mass)).count() as f64;
        s.rogue_masses = neighbourhood_rogues(seed, 12.0, SUN).iter().map(|r| r.mass_earth).collect();
        let mut rng = Rng::keyed(seed, b"transit survey", &[]);
        for sys in systems(seed, 25.0) {
            if sys.members[0].initial_mass < 0.075 {
                continue;
            }
            let bodies = system_bodies(seed, &sys.members, &sys.stars, grid, None);
            for (birth, star) in sys.members.iter().zip(&sys.stars) {
                let planets: &[Planet] = &bodies.get(&[birth.component]).unwrap().planets;
                // Huang, Wu & Triaud (2016) neighbours of hot and warm Jupiters.
                if star.temperature.is_some_and(|t| (4500.0..=6500.0).contains(&t)) {
                    for (i, p) in planets.iter().enumerate() {
                        if p.population != Population::Giant || !(8.0..=20.0).contains(&p.radius_earth) {
                            continue;
                        }
                        let close = planets.iter().enumerate().any(|(j, q)| j != i && q.radius_earth > 2.0 && q.period_days < 50.0);
                        let bucket = if p.period_days < 10.0 {
                            &mut s.hot
                        } else if p.period_days < 200.0 {
                            &mut s.warm
                        } else {
                            continue;
                        };
                        bucket.1 += 1.0;
                        bucket.0 += f64::from(close);
                    }
                }
                let fgk = matches!(star.kind, Kind::F | Kind::G | Kind::K);
                // Rosenthal et al. (2022): inner small planets and cold giants, M sin i.
                if fgk && (0.8..1.5).contains(&birth.initial_mass) {
                    let inner = planets.iter().any(|p| (0.023..=1.0).contains(&p.semimajor_au) && (2.0..=30.0).contains(&p.minimum_mass_earth()));
                    let cold = planets.iter().any(|p| (0.23..=10.0).contains(&p.semimajor_au) && (30.0..=6000.0).contains(&p.minimum_mass_earth()));
                    s.inner.1 += 1.0;
                    s.inner.0 += f64::from(inner);
                    if cold {
                        s.inner_given_cold.1 += 1.0;
                        s.inner_given_cold.0 += f64::from(inner);
                    }
                }
                // A Kepler-like survey seen from many random directions.
                let Some(r_star_sun) = star.radius().filter(|r| fgk && 0.5 < *r && *r < 2.0) else {
                    continue;
                };
                observe_kepler_host(planets, r_star_sun, &mut rng, |detected, _| match detected.len() {
                    0 => {}
                    1 => {
                        s.detected[0] += 1.0;
                        s.singles.push(detected[0].0);
                    }
                    n => {
                        s.detected[(n - 1).min(2)] += 1.0;
                        s.multis.extend(detected.iter().map(|&(e, _)| e));
                    }
                });
            }
        }
        per_seed.push(s);
    }
    let ratio = |f: fn(&Seed) -> (f64, f64)| Estimate::Ratio(per_seed.iter().map(f).collect());
    let pooled = |f: fn(&[&Seed]) -> Option<f64>| jackknife(&per_seed, f);
    vec![
        Row::new("history_rogues_per_object", "Rogue planets per reference object", Estimate::Ratio(per_seed.iter().map(|s| (s.rogue_masses.len() as f64, s.reference)).collect()), python_seeds),
        Row::new(
            "history_rogue_slope",
            "Rogue mass-function slope",
            pooled(|sub| slope_mle(&sub.iter().flat_map(|s| s.rogue_masses.iter().copied()).filter(|m| (1.0..3330.0).contains(m)).collect::<Vec<_>>(), 1.0, 3330.0)),
            python_seeds,
        ),
        Row::new("history_hot_jupiter_neighbours", "Hot Jupiters with a close companion", ratio(|s| s.hot), python_seeds),
        Row::new("history_warm_jupiter_neighbours", "Warm Jupiters with a close companion", ratio(|s| s.warm), python_seeds),
        Row::new("history_single_share", "Detected systems with one detected small planet", ratio(|s| (s.detected[0], s.detected.iter().sum())), python_seeds),
        Row::new("history_single_rayleigh", "Rayleigh scale of detected single small planets", pooled(|sub| rayleigh(&sub.iter().flat_map(|s| s.singles.iter().copied()).collect::<Vec<_>>())), python_seeds),
        Row::new("history_multi_rayleigh", "Rayleigh scale of small planets in detected multis", pooled(|sub| rayleigh(&sub.iter().flat_map(|s| s.multis.iter().copied()).collect::<Vec<_>>())), python_seeds),
        Row::new("history_inner_overall", "Sun-like hosts with an inner small planet", ratio(|s| s.inner), python_seeds),
        Row::new("history_inner_given_cold", "Hosts of a cold giant with an inner small planet", ratio(|s| s.inner_given_cold), python_seeds),
    ]
}

