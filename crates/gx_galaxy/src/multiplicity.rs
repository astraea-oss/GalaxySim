//! Seeded multiple-star systems of any size (Model 29: companion cascade; Python `multiplicity.py`
//! for Models 26–28).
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

/// Companions per star (20 pc census for 0.075–2 M☉; Duchêne & Kraus 2013 for brown dwarfs and
/// above 2 M☉): the cascade's Poisson rate.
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
            // Expected companions per primary in each lower bin, from the cascade table (companions
            // of companions included, stars lost to decay excluded: they stay single objects).
            let ratios = &cascade_table()[j / TABLE_GROUP];
            let mut per_bin = vec![0.0; j + 1];
            for (d, &n) in ratios.iter().enumerate() {
                per_bin[j.saturating_sub(d)] += n;
            }
            let kept = (objects[j] - incoming[j]) / (1.0 + per_bin[j]);
            assert!(kept >= 0.0, "companions exceed the sampled objects near {centre:.3} M☉");
            keep[j] = kept / objects[j];
            for i in 0..j {
                incoming[i] += kept * per_bin[i];
            }
        }
        (edges, keep)
    })
}

/// Solver bins per cascade-table row and samples per row.
const TABLE_GROUP: usize = 4;
const TABLE_SAMPLES: u64 = 1000;

/// For each group of solver bins: expected companions per primary at each companion/primary mass
/// ratio, in steps of one solver bin width (index d: ratio 10^(−d·width)), from cascades drawn at
/// fixed keys with primaries log-uniform across the group.
fn cascade_table() -> &'static Vec<Vec<f64>> {
    static TABLE: OnceLock<Vec<Vec<f64>>> = OnceLock::new();
    TABLE.get_or_init(|| {
        let (low, high) = (log10(IMF_EDGES[0]), log10(IMF_EDGES[7]));
        let width = (high - low) / SOLVER_BINS as f64;
        let rows = SOLVER_BINS.div_ceil(TABLE_GROUP);
        (0..rows)
            .map(|row| {
                let table_key = gx_core::rng::key(0, b"cascade table v1", &[row as i64]);
                let mut counts = vec![0.0; SOLVER_BINS + 1];
                for sample in 0..TABLE_SAMPLES {
                    let u = draw(&table_key, b"mass", sample);
                    let log_mass = low + width * (row * TABLE_GROUP) as f64 + u * width * TABLE_GROUP as f64;
                    let mass = pow(10.0, log_mass.min(high));
                    let (node, _) = cascade(mass, &table_key, sample);
                    let mut plan = SystemPlan { masses: Vec::new(), orbits: Vec::new() };
                    flatten(&node, &mut plan);
                    for &companion in &plan.masses[1..] {
                        let d = (log10(mass / companion).max(0.0) / width) as usize;
                        counts[d.min(SOLVER_BINS)] += 1.0;
                    }
                }
                counts.iter().map(|c| c / TABLE_SAMPLES as f64).collect()
            })
            .collect()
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

/// The system for a sampled object, or None if this object is absorbed as a companion slot
/// (Model 29: the companion cascade).
pub fn system_plan(mass: f64, key: &[u8; 16], index: u64) -> Option<SystemPlan> {
    if uniform(key, b"keep", index) >= primary_probability(mass) {
        return None;
    }
    let (node, _) = cascade(mass, key, index);
    let mut plan = SystemPlan { masses: Vec::new(), orbits: Vec::new() };
    flatten(&node, &mut plan);
    Some(plan)
}

/// Components in depth-first order; the first star of each pair's second side carries that orbit,
/// with the first side as its host (see `gx_core::hierarchy`).
fn flatten(node: &Node, plan: &mut SystemPlan) {
    match node {
        Node::Star(mass) => plan.masses.push(*mass),
        Node::Pair { a, b, period_days, eccentricity } => {
            let lo = plan.masses.len();
            flatten(a, plan);
            let k = plan.masses.len();
            plan.orbits.push(Orbit {
                host: (lo..k).map(|c| c as u8).collect(),
                period_days: *period_days,
                semimajor_au: semimajor_au(*period_days, node.mass()),
                eccentricity: *eccentricity,
            });
            flatten(b, plan);
        }
    }
}

/// Model 28 systems (fixed "triple or higher" share, at most three stars), kept for the 5c.1
/// comparison report only.
pub fn model_28_plan(mass: f64, key: &[u8; 16], index: u64) -> Option<SystemPlan> {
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


// --- Phase 5c.1 prototype: companion cascade (not used by the generator yet) -------------------

/// A star, or two sub-systems on an orbit. `a` holds the heavier primary star.
#[derive(Clone, Debug, PartialEq)]
pub enum Node {
    Star(f64),
    Pair { a: Box<Node>, b: Box<Node>, period_days: f64, eccentricity: f64 },
}

impl Node {
    pub fn mass(&self) -> f64 {
        match self {
            Node::Star(m) => *m,
            Node::Pair { a, b, .. } => a.mass() + b.mass(),
        }
    }

    pub fn stars(&self) -> usize {
        match self {
            Node::Star(_) => 1,
            Node::Pair { a, b, .. } => a.stars() + b.stars(),
        }
    }

    /// Mass of the heaviest single star inside.
    pub fn primary(&self) -> f64 {
        match self {
            Node::Star(m) => *m,
            Node::Pair { a, b, .. } => a.primary().max(b.primary()),
        }
    }

    pub fn period(&self) -> Option<f64> {
        match self {
            Node::Star(_) => None,
            Node::Pair { period_days, .. } => Some(*period_days),
        }
    }

    pub fn semimajor_au(&self) -> Option<f64> {
        self.period().map(|p| semimajor_au(p, self.mass()))
    }

    /// Sizes of the two sides of the outermost orbit, larger first.
    pub fn split(&self) -> Option<(usize, usize)> {
        match self {
            Node::Star(_) => None,
            Node::Pair { a, b, .. } => Some((a.stars().max(b.stars()), a.stars().min(b.stars()))),
        }
    }
}

const CASCADE_DEPTH: usize = 4;

/// Every star, primary or companion, gets a Poisson number of companions with the measured rate for
/// its own mass, each with a period from that mass's distribution. Around one star, companions nest
/// in period order; a companion's own companions must fit inside its orbit. Any orbit that breaks the
/// Mardling–Aarseth limit with its neighbour loses the lighter star (dynamical decay).
/// Returns the system and the number of stars lost as unstable.
pub fn cascade(mass: f64, key: &[u8; 16], index: u64) -> (Node, u32) {
    let mut lost = 0;
    let node = around(mass, None, key, index, b"c", 0, &mut lost);
    let node = stabilise(node, &mut lost);
    (node, lost)
}

/// Final check with every mass in place: an inner orbit that breaks the Mardling–Aarseth limit loses
/// its outermost companion.
fn stabilise(node: Node, lost: &mut u32) -> Node {
    let Node::Pair { a, b, period_days, eccentricity } = node else { return node };
    let (mut a, mut b) = (*a, *b);
    loop {
        let outer = semimajor_au(period_days, a.mass() + b.mass());
        let unstable = |inner: &Node, other: &Node| {
            inner.semimajor_au().is_some_and(|ai| ai * mardling_aarseth_limit(other.mass() / inner.mass(), eccentricity) > outer)
        };
        if unstable(&a, &b) {
            a = outermost_lost(a, lost);
        } else if unstable(&b, &a) {
            b = outermost_lost(b, lost);
        } else {
            break;
        }
    }
    let (a, b) = (stabilise(a, lost), stabilise(b, lost));
    Node::Pair { a: Box::new(a), b: Box::new(b), period_days, eccentricity }
}

fn outermost_lost(node: Node, lost: &mut u32) -> Node {
    match node {
        Node::Pair { a, b, .. } => {
            *lost += b.stars() as u32;
            *a
        }
        star => star,
    }
}

/// `parent`: (orbit semimajor axis au, eccentricity, mass on the other side) of the orbit this star is in.
fn around(mass: f64, parent: Option<(f64, f64, f64)>, key: &[u8; 16], index: u64, path: &[u8], depth: usize, lost: &mut u32) -> Node {
    let stage = [b"cascade:".as_slice(), path].concat();
    let count = if depth >= CASCADE_DEPTH { 0 } else { poisson(companions_per_primary(mass), uniform(key, &[stage.as_slice(), b":n"].concat(), index)) };
    let mut drafts: Vec<(f64, Orbit)> = (0..count)
        .map(|i| {
            let tag = [stage.as_slice(), &[i as u8]].concat();
            let q = sample_mass_ratio(mass, uniform(key, &[tag.as_slice(), b":q"].concat(), index));
            let companion = MIN_COMPANION_MASS.max(q * mass);
            (companion, pair_orbit(&[], mass, &[mass, companion], key, &[tag.as_slice(), b":orbit"].concat(), index))
        })
        .collect();
    drafts.sort_by(|x, y| x.1.period_days.total_cmp(&y.1.period_days));
    // Nest in period order; each new orbit must clear the one inside it.
    let mut kept: Vec<(f64, Orbit)> = Vec::new();
    for (companion, orbit) in drafts {
        if let Some((inner_mass, inner_orbit)) = kept.last() {
            let inside = mass + kept.iter().map(|k| k.0).sum::<f64>() - inner_mass;
            let total_in = inside + inner_mass;
            let a_in = semimajor_au(inner_orbit.period_days, total_in);
            let a_out = semimajor_au(orbit.period_days, total_in + companion);
            if a_in * mardling_aarseth_limit(companion / total_in, orbit.eccentricity) > a_out {
                *lost += 1;
                if companion > *inner_mass {
                    kept.pop();
                    kept.push((companion, orbit));
                }
                continue;
            }
        }
        kept.push((companion, orbit));
    }
    // The whole set must fit inside this star's own orbit.
    if let Some((a_parent, e_parent, other)) = parent {
        while let Some((_, outer)) = kept.last() {
            let total = mass + kept.iter().map(|k| k.0).sum::<f64>();
            if semimajor_au(outer.period_days, total) * mardling_aarseth_limit(other / total, e_parent) <= a_parent {
                break;
            }
            kept.pop();
            *lost += 1;
        }
    }
    let mut node = Node::Star(mass);
    let mut inside = mass;
    for (i, (companion, orbit)) in kept.into_iter().enumerate() {
        let a = semimajor_au(orbit.period_days, inside + companion);
        let child_path = [path, &[b'a' + i as u8]].concat();
        let child = around(companion, Some((a, orbit.eccentricity, inside)), key, index, &child_path, depth + 1, lost);
        inside += child.mass();
        node = Node::Pair { a: Box::new(node), b: Box::new(child), period_days: orbit.period_days, eccentricity: orbit.eccentricity };
    }
    node
}

fn poisson(mean: f64, u: f64) -> usize {
    let (mut k, mut p) = (0, libm::exp(-mean));
    let mut cdf = p;
    while u > cdf && k < 12 {
        k += 1;
        p *= mean / k as f64;
        cdf += p;
    }
    k
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::initial_mass;
    use gx_core::hierarchy;

    /// Primaries plus every companion reproduce the calibrated mass function (the solver's job).
    #[test]
    fn cascade_preserves_mass_function() {
        let edges = [0.01, 0.075, 0.3, 1.0, 3.0, 120.0];
        let (mut objects, mut stars) = ([0.0f64; 5], [0.0f64; 5]);
        let k = gx_core::rng::key(7, b"mass function test", &[]);
        for index in 0..200_000u64 {
            let mass = initial_mass(draw(&k, b"m", index));
            objects[bin(&edges, mass)] += 1.0;
            if let Some(plan) = system_plan(mass, &k, index) {
                for m in plan.masses {
                    stars[bin(&edges, m)] += 1.0;
                }
            }
        }
        for i in 0..5 {
            let ratio = stars[i] / objects[i];
            assert!((ratio - 1.0).abs() < 0.03 + 3.0 / objects[i].sqrt(), "bin {i}: {} stars for {} objects", stars[i], objects[i]);
        }
    }

    /// Every flattened plan is a valid hierarchy that passes Mardling–Aarseth at every level.
    #[test]
    fn plans_are_stable_hierarchies() {
        let k = gx_core::rng::key(8, b"hierarchy test", &[]);
        let mut largest = 0;
        for index in 0..20_000u64 {
            let mass = pow(10.0, -1.0 + 2.5 * draw(&k, b"m", index));
            let (node, _) = cascade(mass, &k, index);
            let mut plan = SystemPlan { masses: Vec::new(), orbits: Vec::new() };
            flatten(&node, &mut plan);
            let host = |c: usize| if c == 0 { (0, 0) } else { (plan.orbits[c - 1].host[0] as usize, plan.orbits[c - 1].host.len()) };
            let n = plan.masses.len();
            largest = largest.max(n);
            assert!(hierarchy::valid(host, n), "{plan:?}");
            for (lo, split, hi) in hierarchy::subsystems(host, n) {
                let outer = &plan.orbits[split - 1];
                for (a, b) in [(lo, split), (split, hi)] {
                    let Some(inner_split) = hierarchy::split(host, a, b) else { continue };
                    let inner = &plan.orbits[inner_split - 1];
                    let (m_in, m_other): (f64, f64) = (plan.masses[a..b].iter().sum(), plan.masses[lo..hi].iter().sum::<f64>() - plan.masses[a..b].iter().sum::<f64>());
                    assert!(inner.semimajor_au * mardling_aarseth_limit(m_other / m_in, outer.eccentricity) <= outer.semimajor_au * (1.0 + 1e-9), "{plan:?}");
                }
            }
        }
        assert!(largest >= 4, "no quadruples in 20 000 systems");
        // Massive primaries have the most companions; records and flight allow up to twelve stars.
        for index in 0..100_000u64 {
            let (node, _) = cascade(60.0, &k, index);
            assert!(node.stars() <= 12, "{} stars", node.stars());
        }
    }
}
