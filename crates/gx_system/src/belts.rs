//! Planetesimal belts: the Sibthorpe et al. (2018) population evolved with Wyatt et al. (2007)
//! (Python `belts.py`; details and sources there and in specs/phase-4b-outer-systems.md).

use gx_core::Rng;
use gx_core::rng::key;
use libm::{cbrt, exp, log, pow, sqrt};
use std::f64::consts::PI;

pub const AU_M: f64 = 1.495978707e11;
pub const EARTH_KG: f64 = 5.9722e24;
const RHO: f64 = 2700.0;
const SIZE_INDEX: f64 = 11.0 / 6.0;
const RADIUS_RANGE_AU: (f64, f64) = (1.0, 1000.0);
const RADIUS_GAMMA: f64 = -1.7;
const MASS_SIGMA_DEX: f64 = 1.14;
const FIT_A: f64 = 5.5e5;
const FIT_B: f64 = 0.1;
const MIN_RETAINED: f64 = 0.1;
pub const GAME_BELT_EARTH: f64 = 1e-4;
pub const DWARF_PLANET_KM: f64 = 400.0;
const DUST_FLOOR_UM: f64 = 1.0;
const M_DWARF_MASS: f64 = 0.6;
const LARGE_D_MAX_KM: f64 = 1000.0;
const LARGE_BINS: usize = 12;
const MMSN_ROCK: f64 = 7.1;
const MMSN_ICE_FACTOR: f64 = 4.2;
const BUDGET_MMSN: f64 = 10.0;
const AU_CM: f64 = 1.495978707e13;
const EARTH_G: f64 = 5.9722e27;

/// Free parameters of the collisional cascade (Phase 4b default: D_c = 100 km, e = 0.05).
#[derive(Clone, Copy, Debug)]
pub struct Scenario {
    pub d_c_km: f64,
    pub eccentricity: f64,
    pub large_slope: Option<f64>,
    pub strength_index: f64,
}

pub const DEFAULT_SCENARIO: Scenario = Scenario { d_c_km: 100.0, eccentricity: 0.05, large_slope: Some(3.5), strength_index: 1.36 };

impl Scenario {
    pub fn m_mid(&self) -> f64 {
        FIT_B * sqrt(self.d_c_km)
    }
    pub fn q_d(&self) -> f64 {
        pow(FIT_A * pow(self.eccentricity, 5.0 / 3.0) / sqrt(self.d_c_km), 6.0 / 5.0)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum BeltKind {
    /// Sibthorpe population.
    Main,
    /// Second belt at the snow line.
    Warm,
}

impl BeltKind {
    pub fn name(self) -> &'static str {
        match self {
            BeltKind::Main => "main",
            BeltKind::Warm => "warm",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Composition {
    Rocky,
    Mixed,
    Icy,
}

impl Composition {
    pub fn name(self) -> &'static str {
        match self {
            Composition::Rocky => "rocky",
            Composition::Mixed => "mixed",
            Composition::Icy => "icy",
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Belt {
    /// Component numbers the belt orbits.
    pub host: Vec<u8>,
    pub kind: BeltKind,
    pub inner_au: f64,
    pub outer_au: f64,
    pub initial_mass_earth: f64,
    pub mass_earth: f64,
    pub fractional_luminosity: f64,
    pub temperature_k: Option<f64>,
    pub largest_body_km: f64,
    pub composition: Composition,
    pub cascade_mass_earth: f64,
    pub large_mass_earth: f64,
    pub large_bodies: u64,
    pub over_budget: bool,
    pub self_limited: bool,
}

impl Belt {
    pub fn radius_au(&self) -> f64 {
        (self.inner_au + self.outer_au) / 2.0
    }
    pub fn width_ratio(&self) -> f64 {
        (self.outer_au - self.inner_au) / self.radius_au()
    }
    pub fn is_game_belt(&self) -> bool {
        self.mass_earth >= GAME_BELT_EARTH
    }
    pub fn has_dwarf_planets(&self) -> bool {
        self.largest_body_km >= DWARF_PLANET_KM && self.large_bodies > 0
    }
}

// --- Wyatt et al. (2007) collisional evolution -----------------------------------------

/// Eq. 11 with e = I: smallest planetesimal able to destroy one of size D_c, over D_c.
fn x_c(r_au: f64, star_mass: f64, s: &Scenario) -> f64 {
    let e = s.eccentricity;
    1.3e-3 * cbrt(s.q_d() * r_au / (star_mass * 2.25 * e * e))
}

/// Eq. 10.
fn g_factor(x: f64) -> f64 {
    let q = SIZE_INDEX;
    (pow(x, 5.0 - 3.0 * q) - 1.0)
        + (6.0 * q - 10.0) / (3.0 * q - 4.0) * (pow(x, 4.0 - 3.0 * q) - 1.0)
        + (3.0 * q - 5.0) / (3.0 * q - 3.0) * (pow(x, 3.0 - 3.0 * q) - 1.0)
}

/// Eq. 9 in Myr (coefficient 3.8×10⁻⁶).
fn collision_time_myr(mass_earth: f64, r_au: f64, width_ratio: f64, star_mass: f64, s: &Scenario) -> f64 {
    let x = x_c(r_au, star_mass, s);
    if x >= 1.0 || mass_earth <= 0.0 {
        return f64::INFINITY;
    }
    3.8e-6 * RHO * pow(r_au, 3.5) * width_ratio * s.d_c_km / (sqrt(star_mass) * mass_earth) * 8.0 / (9.0 * g_factor(x))
}

/// Eq. 12.
fn evolved_mass(initial: f64, r_au: f64, width_ratio: f64, star_mass: f64, age_myr: f64, s: &Scenario) -> f64 {
    let t_c = collision_time_myr(initial, r_au, width_ratio, star_mass, s);
    if t_c.is_infinite() { initial } else { initial / (1.0 + age_myr / t_c) }
}

fn smallest_grain_um(luminosity: f64, star_mass: f64) -> f64 {
    let size = 0.8 * (luminosity / star_mass) * (2700.0 / RHO);
    if star_mass < M_DWARF_MASS { size.max(DUST_FLOOR_UM) } else { size }
}

fn cross_section_au2(mass_earth: f64, d_min_um: f64, d_c_km: f64) -> f64 {
    let (d_min, d_max) = (d_min_um * 1e-6, d_c_km * 1e3);
    let k = mass_earth * EARTH_KG * 3.0 / (RHO * PI * (sqrt(d_max) - sqrt(d_min)));
    PI * k / 2.0 * (1.0 / sqrt(d_min) - 1.0 / sqrt(d_max)) / (AU_M * AU_M)
}

/// Eq. 4: f = σ / (4π r²).
fn fractional_luminosity(mass_earth: f64, r_au: f64, luminosity: f64, star_mass: f64, s: &Scenario) -> f64 {
    if luminosity == 0.0 || mass_earth <= 0.0 {
        return 0.0;
    }
    cross_section_au2(mass_earth, smallest_grain_um(luminosity, star_mass), s.d_c_km) / (4.0 * PI * r_au * r_au)
}

/// Eq. 7, blackbody grains.
pub fn dust_temperature(r_au: f64, luminosity: f64) -> Option<f64> {
    (luminosity > 0.0).then(|| 278.3 * pow(luminosity, 0.25) / sqrt(r_au))
}

fn planck_ratio(wavelength_um: f64, temperature: f64) -> f64 {
    let x = 14387.77 / (wavelength_um * temperature);
    if x > 700.0 { 0.0 } else { 1.0 / ((exp(x) - 1.0) * pow(temperature, 4.0)) }
}

/// Disc-to-photosphere flux density ratio for blackbody dust with fractional luminosity f.
pub fn flux_ratio(f: f64, dust_k: Option<f64>, star_k: Option<f64>, wavelength_um: f64) -> f64 {
    match (dust_k, star_k) {
        (Some(d), Some(s)) if f != 0.0 && d != 0.0 && s != 0.0 => f * planck_ratio(wavelength_um, d) / planck_ratio(wavelength_um, s),
        _ => 0.0,
    }
}

// --- Population draws ----------------------------------------------------------------

pub fn belt_key(seed: u64, host_id: &[i64], stream: &[u8]) -> [u8; 16] {
    key(seed, stream, host_id)
}

fn sample_radius(u: f64) -> f64 {
    let (low, high) = RADIUS_RANGE_AU;
    let k = RADIUS_GAMMA + 1.0;
    pow(pow(low, k) + u * (pow(high, k) - pow(low, k)), 1.0 / k)
}

pub fn sample_initial_mass(rng: &mut Rng, s: &Scenario) -> f64 {
    s.m_mid() * pow(10.0, MASS_SIGMA_DEX * rng.gauss(0.0, 1.0))
}

/// (radius in au, initial mass in M⊕) of the host's birth belt.
pub fn draw_main_belt(seed: u64, host_id: &[i64], s: &Scenario) -> (f64, f64) {
    let mut rng = Rng::from_key(belt_key(seed, host_id, b"belts"));
    let radius = sample_radius(rng.random());
    (radius, sample_initial_mass(&mut rng, s))
}

/// Formation snow line, the microlensing convention 2.7 au (M★/M☉).
pub fn snow_line_au(star_mass: f64) -> f64 {
    2.7 * star_mass
}

fn composition(inner: f64, outer: f64, snow: f64) -> Composition {
    if outer <= snow {
        Composition::Rocky
    } else if inner >= snow {
        Composition::Icy
    } else {
        Composition::Mixed
    }
}

// --- Sculpting -----------------------------------------------------------------------

/// Radial range a planet clears: its radial excursion plus the chaotic-zone half width
/// (Wisdom 1980; Mustill & Wyatt 2012 once e exceeds about 0.21 μ^(3/7)).
pub fn chaotic_zone(a_au: f64, eccentricity: f64, mass_ratio: f64) -> (f64, f64) {
    let mut width = 1.3 * pow(mass_ratio, 2.0 / 7.0);
    if eccentricity > 0.21 * pow(mass_ratio, 3.0 / 7.0) {
        width = width.max(1.8 * pow(eccentricity, 0.2) * pow(mass_ratio, 0.2));
    }
    width *= a_au;
    (a_au * (1.0 - eccentricity) - width, a_au * (1.0 + eccentricity) + width)
}

fn free_segments(interval: (f64, f64), blocked: &[(f64, f64)]) -> Vec<(f64, f64)> {
    let mut segments = vec![interval];
    for &(low, high) in blocked {
        let mut next = Vec::new();
        for &(a, b) in &segments {
            if high <= a || low >= b {
                next.push((a, b));
                continue;
            }
            if low > a {
                next.push((a, low));
            }
            if high < b {
                next.push((high, b));
            }
        }
        segments = next;
    }
    segments
}

/// Widest part of [inner, outer] inside `allowed` and clear of `blocked`: (inner, outer, kept fraction).
pub fn sculpt(inner: f64, outer: f64, allowed: (f64, f64), blocked: &[(f64, f64)]) -> Option<(f64, f64, f64)> {
    let (low, high) = (inner.max(allowed.0), outer.min(allowed.1));
    if high <= low {
        return None;
    }
    let segments = free_segments((low, high), blocked);
    // Python's max() keeps the first of equal widths.
    let mut best: Option<(f64, f64)> = None;
    for s in segments {
        if best.is_none_or(|b| s.1 - s.0 > b.1 - b.0) {
            best = Some(s);
        }
    }
    let (a, b) = best?;
    let fraction = (b - a) / (outer - inner);
    (fraction >= MIN_RETAINED).then_some((a, b, fraction))
}

// --- Large bodies --------------------------------------------------------------------

fn kernel_integral(target: f64, low: f64, high: f64) -> f64 {
    if high <= low {
        return 0.0;
    }
    let f = |d: f64| -target * target / 2.5 * pow(d, -2.5) - 2.0 * target / 1.5 * pow(d, -1.5) - 2.0 * pow(d, -0.5);
    f(high) - f(low)
}

fn hazard_ratio(diameter: f64, x_cascade: f64, s: &Scenario) -> f64 {
    let d_c = s.d_c_km;
    let reference = kernel_integral(d_c, x_cascade * d_c, d_c);
    if reference <= 0.0 {
        return 0.0;
    }
    let ratio = x_cascade * pow(diameter / d_c, s.strength_index / 3.0);
    kernel_integral(diameter, ratio * diameter, d_c) / reference
}

fn large_birth_bins(s: &Scenario) -> Vec<(f64, f64)> {
    let Some(slope) = s.large_slope else {
        return vec![];
    };
    let d_c = s.d_c_km;
    let edges: Vec<f64> = (0..=LARGE_BINS).map(|i| d_c * pow(LARGE_D_MAX_KM / d_c, i as f64 / LARGE_BINS as f64)).collect();
    edges
        .windows(2)
        .map(|w| {
            let (low, high) = (w[0], w[1]);
            let k = 4.0 - slope;
            let integral = if k.abs() < 1e-9 { log(high / low) } else { (pow(high, k) - pow(low, k)) / k };
            (sqrt(low * high), pow(d_c, slope - 3.5) * integral / (2.0 * sqrt(d_c)))
        })
        .collect()
}

pub fn body_mass_earth(diameter_km: f64) -> f64 {
    RHO * PI / 6.0 * pow(diameter_km * 1e3, 3.0) / EARTH_KG
}

fn solids_budget_earth(inner: f64, outer: f64, star_mass: f64, snow: f64) -> f64 {
    let steps = 40;
    let width = (outer - inner) / steps as f64;
    let mut total = 0.0;
    for i in 0..steps {
        let r = inner + (i as f64 + 0.5) * width;
        let sigma = MMSN_ROCK * pow(r, -1.5) * (if r > snow { MMSN_ICE_FACTOR } else { 1.0 }) * star_mass;
        total += 2.0 * PI * r * width * AU_CM * AU_CM * sigma;
    }
    BUDGET_MMSN * total / EARTH_G
}

/// Surviving large bodies: (mass in M⊕, count, largest km, self-limited).
#[allow(clippy::too_many_arguments)]
fn large_bodies(initial_cascade: f64, budget: f64, radius: f64, width: f64, birth_mass: f64, age_myr: f64, s: &Scenario, rng: &mut Rng, extra_loss: f64) -> (f64, u64, f64, bool) {
    let bins = large_birth_bins(s);
    if bins.is_empty() || initial_cascade <= 0.0 {
        return (0.0, 0, 0.0, false);
    }
    let birth_total = initial_cascade * bins.iter().map(|b| b.1).sum::<f64>();
    let scale = if birth_total > 0.0 { ((budget - initial_cascade).max(0.0) / birth_total).min(1.0) } else { 0.0 };
    let x = x_c(radius, birth_mass, s);
    let t_c0 = collision_time_myr(initial_cascade, radius, width, birth_mass, s);
    let decay = if t_c0.is_infinite() { 0.0 } else { log(1.0 + age_myr / t_c0) };
    let q_top = s.q_d() * pow(LARGE_D_MAX_KM / s.d_c_km, s.strength_index);
    let x_top = 1.3e-3 * cbrt(q_top * radius / (birth_mass * 2.25 * s.eccentricity * s.eccentricity));
    let (mut self_decay, mut limited) = (1.0, false);
    if x_top < 1.0 && birth_total * scale > 0.0 {
        let t_self = 3.8e-6 * RHO * pow(radius, 3.5) * width * LARGE_D_MAX_KM / (sqrt(birth_mass) * birth_total * scale) * 8.0 / (9.0 * g_factor(x_top));
        self_decay = 1.0 / (1.0 + age_myr / t_self);
        limited = t_self < age_myr;
    }
    let (mut mass, mut count, mut largest) = (0.0, 0, 0.0);
    for (diameter, share) in bins {
        let survive = if x < 1.0 { exp(-hazard_ratio(diameter, x, s) * decay) } else { 1.0 };
        let expected = initial_cascade * share * scale * survive * self_decay / body_mass_earth(diameter) / extra_loss;
        let n = rng.poisson(expected);
        if n > 0 {
            mass += n as f64 * body_mass_earth(diameter);
            count += n;
            largest = diameter;
        }
    }
    (mass, count, largest, limited)
}

/// Evolve a sculpted annulus (birth frame) and package it. Grinding uses the host's birth mass.
#[allow(clippy::too_many_arguments)]
pub fn build_belt(host: Vec<u8>, kind: BeltKind, inner: f64, outer: f64, initial_mass: f64, birth_mass: f64, luminosity: f64, age_myr: f64, s: &Scenario, snow: f64, widening: f64, rng: &mut Rng, extra_loss: f64) -> Belt {
    let radius = (inner + outer) / 2.0;
    let width = (outer - inner) / radius;
    let cascade = evolved_mass(initial_mass, radius, width, birth_mass, age_myr, s);
    let budget = solids_budget_earth(inner, outer, birth_mass, snow);
    let (large, count, largest, limited) = large_bodies(initial_mass, budget, radius, width, birth_mass, age_myr, s, rng, extra_loss);
    let radius_now = radius * widening;
    Belt {
        host,
        kind,
        inner_au: inner * widening,
        outer_au: outer * widening,
        initial_mass_earth: initial_mass,
        mass_earth: cascade + large,
        fractional_luminosity: fractional_luminosity(cascade, radius_now, luminosity, birth_mass / widening, s),
        temperature_k: dust_temperature(radius_now, luminosity),
        largest_body_km: if largest != 0.0 { largest } else { s.d_c_km },
        composition: composition(inner, outer, snow),
        cascade_mass_earth: cascade,
        large_mass_earth: large,
        large_bodies: count,
        over_budget: initial_mass > budget,
        self_limited: limited,
    }
}

pub fn describe_belt(belt: &Belt) -> String {
    let name = match belt.composition {
        Composition::Rocky => "asteroid belt",
        Composition::Mixed => "asteroid belt (rocky and icy)",
        Composition::Icy => "Kuiper belt",
    };
    if belt.is_game_belt() { name.to_string() } else { format!("sparse {name}") }
}
