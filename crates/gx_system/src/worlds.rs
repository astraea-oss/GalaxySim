//! Phase 4c: what each planet is like — bulk composition, atmosphere, climate, water and spin
//! (Python `worlds.py`; sources in specs/phase-4c-worlds.md). Derived from the frozen planets and
//! their host; random draws come from a stream keyed by the planet's host id and index.

use crate::planets::{Planet, Population};
use gx_core::Rng;
use gx_core::rng::key;
use gx_galaxy::Birth;
use gx_galaxy::stellar::{Kind, Star};
use libm::{exp, log, log10, pow, sqrt};
use std::f64::consts::PI;

pub const WORLD_MODEL_VERSION: u32 = 1;
pub const G: f64 = 6.674e-11;
pub const EARTH_KG: f64 = 5.9722e24;
pub const EARTH_M: f64 = 6.371e6;
pub const SUN_KG: f64 = 1.98847e30;
pub const AU_M: f64 = 1.495978707e11;
pub const YEAR_S: f64 = 3.15576e7;
const K_B: f64 = 1.380649e-23;
const M_H: f64 = 1.6735e-27;
const JUPITER_EARTH: f64 = 317.83;
const SOLAR_TEFF: f64 = 5780.0;

const ZENG_RANGE: (f64, f64) = (1.0, 8.0);
const ZENG_CMF_MAX: f64 = 0.4;
const EARTH_CMF: f64 = 0.33;
const ROCKY_TOLERANCE: f64 = 0.03;
const MIN_ENVELOPE: f64 = 1e-4;
const WATER_CAP: f64 = 0.5;
const WATER_PRIOR: (f64, f64) = (0.1, 0.8);
const LOPEZ_FORTNEY: (f64, f64, f64, f64, f64) = (2.06, -0.21, 0.59, 0.044, -0.18);
const MEAN_MOLECULAR_H2: f64 = 2.35;
const THORNGREN: (f64, f64, f64) = (57.9, 0.61, 1.82);
const HZ_TEFF_RANGE: (f64, f64) = (2600.0, 7200.0);
const TRIPLE_POINT_PA: f64 = 611.7;
const LAVA_K: f64 = 1500.0;
const DELIVERED_WATER: (f64, f64) = (1e-5, 1e-3);
const THIN_ATMOSPHERE_MASS: f64 = 0.3;
pub const EARTH_HEAT_FLUX: f64 = 0.09;
pub const IO_HEAT_FLUX: f64 = 1.0;

/// (Q, k2, I/MR², initial spin range in hours) for rocky bodies and giants (provisional).
pub fn tides(giant: bool) -> (f64, f64, f64, (f64, f64)) {
    if giant { (1e5, 0.5, 0.25, (9.0, 18.0)) } else { (100.0, 0.3, 0.33, (10.0, 40.0)) }
}

fn albedo(state: &str) -> f64 {
    match state {
        "airless" => 0.1,
        "thin" => 0.2,
        "temperate" => 0.3,
        "hothouse" => 0.75,
        "frozen" => 0.6,
        "gas giant" => 0.5,
        "hot gas giant" => 0.1,
        "gas dwarf" => 0.3,
        _ => unreachable!("albedo of {state}"),
    }
}

fn optical_depth(state: &str) -> f64 {
    match state {
        "airless" => 0.0,
        "thin" => 0.1,
        "temperate" | "frozen" => 0.84,
        "hothouse" => 140.0,
        _ => unreachable!(),
    }
}

// --- Interior relations -----------------------------------------------------------------

/// Seager et al. (2007): log10 Rs = k1 + (1/3) log10 Ms − k2 Ms^k3, M = M1 Ms, R = R1 Rs.
fn seager_radius(mass_earth: f64, material: &str) -> f64 {
    let (m1, r1, k1, k2, k3) = match material {
        "iron" => (5.80, 2.52, -0.209594, 0.0804, 0.394),
        "rock" => (10.55, 3.90, -0.209490, 0.0804, 0.394),
        "water" => (5.52, 4.43, -0.209396, 0.0807, 0.375),
        _ => unreachable!(),
    };
    let ms = mass_earth / m1;
    r1 * pow(10.0, k1 + log10(ms) / 3.0 - k2 * pow(ms, k3))
}

fn zeng_radius(mass_earth: f64, cmf: f64) -> f64 {
    (1.07 - 0.21 * cmf) * pow(mass_earth, 1.0 / 3.7)
}

/// Pure-silicate radius: Zeng CMF = 0 inside 1–8 M⊕, Seager silicate rescaled outside.
pub fn rock_radius(mass_earth: f64) -> f64 {
    let clamped = mass_earth.clamp(ZENG_RANGE.0, ZENG_RANGE.1);
    if (ZENG_RANGE.0..=ZENG_RANGE.1).contains(&mass_earth) {
        return zeng_radius(mass_earth, 0.0);
    }
    seager_radius(mass_earth, "rock") * zeng_radius(clamped, 0.0) / seager_radius(clamped, "rock")
}

fn earthlike_radius(mass_earth: f64) -> f64 {
    let clamped = mass_earth.clamp(ZENG_RANGE.0, ZENG_RANGE.1);
    rock_radius(mass_earth) * zeng_radius(clamped, EARTH_CMF) / zeng_radius(clamped, 0.0)
}

fn water_core_radius(mass_earth: f64, water_fraction: f64) -> f64 {
    pow(earthlike_radius(mass_earth), 1.0 - water_fraction) * pow(seager_radius(mass_earth, "water"), water_fraction)
}

fn lopez_fortney_radius(mass_earth: f64, f_env: f64, flux: f64, age_gyr: f64, temperature: f64, core: &dyn Fn(f64) -> f64) -> f64 {
    let (a, b, c, d, e) = LOPEZ_FORTNEY;
    let envelope = a * pow(mass_earth, b) * pow(f_env / 0.05, c) * pow(flux.max(1e-3), d) * pow(age_gyr.max(0.01) / 5.0, e);
    let radius = core(mass_earth * (1.0 - f_env)) + envelope;
    let gravity = G * mass_earth * EARTH_KG / ((radius * EARTH_M) * (radius * EARTH_M));
    let scale_height = K_B * temperature.max(50.0) / (MEAN_MOLECULAR_H2 * M_H * gravity);
    radius + 9.0 * scale_height / EARTH_M
}

fn solve_envelope(mass_earth: f64, radius: f64, flux: f64, age_gyr: f64, temperature: f64, core: &dyn Fn(f64) -> f64) -> Option<f64> {
    let (mut low, mut high) = (1e-5, 0.5);
    let radius_at = |f: f64| lopez_fortney_radius(mass_earth, f, flux, age_gyr, temperature, core);
    if radius_at(low) > radius || radius_at(high) < radius {
        return None;
    }
    for _ in 0..60 {
        let mid = sqrt(low * high);
        if radius_at(mid) < radius {
            low = mid;
        } else {
            high = mid;
        }
    }
    Some(sqrt(low * high))
}

fn solve_cmf(mass_earth: f64, radius: f64) -> Option<f64> {
    if !(ZENG_RANGE.0..=ZENG_RANGE.1).contains(&mass_earth) {
        return None;
    }
    let cmf = (1.07 - radius / pow(mass_earth, 1.0 / 3.7)) / 0.21;
    (0.0..=ZENG_CMF_MAX).contains(&cmf).then_some(cmf)
}

// --- Records -----------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq)]
pub struct World {
    pub host_id: Vec<i64>,
    pub index: usize,
    /// Earth-like rock, iron-rich rock, water-rich, gas dwarf, ice giant, sub-Saturn, gas giant.
    pub bulk: &'static str,
    pub composition_status: &'static str,
    pub core_mass_fraction: Option<f64>,
    pub water_fraction: Option<f64>,
    pub envelope_fraction: Option<f64>,
    pub heavy_elements_earth: Option<f64>,
    pub density_g_cm3: f64,
    pub gravity_m_s2: f64,
    pub escape_km_s: f64,
    /// Orbit-averaged incident bolometric flux, Earth units.
    pub flux_earth: f64,
    /// none, thin, substantial, hydrogen envelope.
    pub atmosphere: &'static str,
    pub atmosphere_probability: Option<f64>,
    /// inner, conservative, optimistic, outer, undefined.
    pub habitable_zone: &'static str,
    /// airless, hothouse, temperate, frozen, thin-aired, magma ocean, gas.
    pub climate: &'static str,
    pub surface: &'static str,
    pub surface_temperature_k: Option<f64>,
    pub equilibrium_k: Option<f64>,
    /// none, liquid possible, ice, steam, unknown.
    pub water: &'static str,
    pub spin: &'static str,
    pub spin_hours: f64,
    pub day_hours: Option<f64>,
    pub tidal_heat_w_m2: f64,
    pub flags: Vec<String>,
}

impl World {
    pub fn potentially_habitable(&self) -> bool {
        matches!(self.bulk, "Earth-like rock" | "iron-rich rock" | "water-rich")
            && self.atmosphere == "substantial"
            && self.habitable_zone == "conservative"
            && self.water == "liquid possible"
    }

    pub fn label(&self) -> String {
        world_label(self)
    }
}

pub fn world_key(seed: u64, host_id: &[i64], index: usize, stream: &[u8]) -> [u8; 16] {
    let mut parts = host_id.to_vec();
    parts.push(index as i64);
    key(seed, stream, &parts)
}

/// What a world needs from its host (one star or a close pair).
#[derive(Clone, Debug)]
pub struct Host {
    /// Current mass, M☉.
    pub mass: f64,
    pub birth_mass: f64,
    pub luminosity: Option<f64>,
    /// K, luminosity-weighted for pairs.
    pub temperature: Option<f64>,
    pub age_gyr: f64,
    pub kind: Kind,
    pub flags: Vec<String>,
}

impl Host {
    pub fn widening(&self) -> f64 {
        self.birth_mass / self.mass.max(1e-6)
    }
    pub fn snow_line_au(&self) -> f64 {
        2.7 * self.birth_mass
    }
}

pub fn host_for(components: &[u8], members: &[Birth], stars: &[Star]) -> Host {
    let births: Vec<&Birth> = components.iter().map(|&c| &members[c as usize]).collect();
    let hosts: Vec<&Star> = components.iter().map(|&c| &stars[c as usize]).collect();
    let birth_mass: f64 = births.iter().map(|b| b.initial_mass).sum();
    let current: f64 = hosts
        .iter()
        .zip(&births)
        .map(|(s, b)| if matches!(s.kind, Kind::Evolved | Kind::WhiteDwarf | Kind::NeutronStar | Kind::BlackHole) { s.mass } else { b.initial_mass })
        .sum();
    let lum: f64 = hosts.iter().map(|s| s.luminosity.unwrap_or(0.0)).sum();
    let temps: Vec<(f64, f64)> = hosts.iter().filter_map(|s| s.temperature.filter(|t| *t != 0.0).map(|t| (s.luminosity.unwrap_or(0.0), t))).collect();
    let temperature = (!temps.is_empty() && lum > 0.0).then(|| temps.iter().map(|(l, t)| l * t).sum::<f64>() / temps.iter().map(|(l, _)| l).sum::<f64>());
    let mut flags = Vec::new();
    if components.len() > 1 {
        flags.push("circumbinary host: summed light".to_string());
    }
    let kind = hosts[0].kind;
    if matches!(kind, Kind::Evolved | Kind::WhiteDwarf) {
        flags.push("evolved host".to_string());
    }
    if temperature.is_none_or(|t| !(HZ_TEFF_RANGE.0..=HZ_TEFF_RANGE.1).contains(&t)) {
        flags.push("host outside habitable-zone fits".to_string());
    }
    Host { mass: current, birth_mass, luminosity: (lum != 0.0).then_some(lum), temperature, age_gyr: births[0].age_gyr, kind, flags }
}

// --- Derivation ---------------------------------------------------------------------------

/// Kopparapu et al. (2014) limits (Earth-normalised flux), 1 M⊕, T_eff clamped to 2600–7200 K.
pub fn hz_limit(name: &str, temperature: f64) -> f64 {
    let (s0, a, b, c, d) = match name {
        "recent_venus" => (1.776, 2.136e-4, 2.533e-8, -1.332e-11, -3.097e-15),
        "runaway_greenhouse" => (1.107, 1.332e-4, 1.58e-8, -8.308e-12, -1.931e-15),
        "maximum_greenhouse" => (0.356, 6.171e-5, 1.698e-9, -3.198e-12, -5.575e-16),
        "early_mars" => (0.320, 5.547e-5, 1.526e-9, -2.874e-12, -5.011e-16),
        _ => unreachable!(),
    };
    let t = temperature.clamp(HZ_TEFF_RANGE.0, HZ_TEFF_RANGE.1) - SOLAR_TEFF;
    s0 + a * t + b * t * t + c * t * t * t + d * t * t * t * t
}

pub fn habitable_zone(flux: f64, temperature: Option<f64>) -> &'static str {
    let Some(t) = temperature else {
        return "undefined";
    };
    if flux > hz_limit("recent_venus", t) {
        "inner"
    } else if flux > hz_limit("runaway_greenhouse", t) {
        "optimistic"
    } else if flux >= hz_limit("maximum_greenhouse", t) {
        "conservative"
    } else if flux >= hz_limit("early_mars", t) {
        "optimistic"
    } else {
        "outer"
    }
}

/// Berta-Thompson et al. (2026) 3D cosmic shoreline: probability of keeping an atmosphere.
pub fn shoreline_probability(flux: f64, escape_km_s: f64, luminosity: f64) -> f64 {
    let s50 = pow(10.0, 2.62) * pow(escape_km_s / 11.18, 5.90) * pow(luminosity.max(1e-6), 1.17);
    let x = log10(flux.max(1e-12) / s50) / 0.247;
    1.0 / (1.0 + exp(x.min(700.0)))
}

fn equilibrium(flux: f64, albedo: f64) -> Option<f64> {
    (flux > 0.0).then(|| 278.6 * pow(flux, 0.25) * pow(1.0 - albedo, 0.25))
}

fn despin_years(mass_earth: f64, radius_earth: f64, a_au: f64, host_mass_sun: f64, spin_hours: f64, giant: bool) -> f64 {
    let (q, k2, inertia, _) = tides(giant);
    let (m, r, a, mh) = (mass_earth * EARTH_KG, radius_earth * EARTH_M, a_au * AU_M, host_mass_sun * SUN_KG);
    let omega0 = 2.0 * PI / (spin_hours * 3600.0);
    let n = sqrt(G * (mh + m) / (a * a * a));
    let torque = 1.5 * (k2 / q) * G * mh * mh * pow(r, 5.0) / pow(a, 6.0);
    inertia * m * r * r * (omega0 - n).abs() / torque / YEAR_S
}

/// (21/2)(k2/Q) G M_h² R⁵ n e² / a⁶ over 4πR² (W m⁻²); synchronous, low e.
pub fn tidal_heat_flux(mass_host_kg: f64, radius_m: f64, a_m: f64, eccentricity: f64, k2_over_q: f64) -> f64 {
    let n = sqrt(G * mass_host_kg / (a_m * a_m * a_m));
    let power = 10.5 * k2_over_q * G * mass_host_kg * mass_host_kg * pow(radius_m, 5.0) * n * eccentricity * eccentricity / pow(a_m, 6.0);
    power / (4.0 * PI * radius_m * radius_m)
}

pub fn derive(seed: u64, planet: &Planet, host: &Host) -> World {
    let mut rng = Rng::from_key(world_key(seed, &planet.host_id, planet.index, b"worlds"));
    let mut flags = host.flags.clone();
    let (m, r) = (planet.mass_earth, planet.radius_earth);
    let (a, e) = (planet.semimajor_au, planet.eccentricity);
    let flux = host.luminosity.unwrap_or(0.0) / (a * a) / sqrt((1.0 - e * e).max(1e-6));
    let beyond_snow = a / host.widening() > host.snow_line_au();
    let age = host.age_gyr;
    let density = m * EARTH_KG / (4.0 / 3.0 * PI * pow(r * EARTH_M, 3.0)) / 1000.0;
    let gravity = G * m * EARTH_KG / ((r * EARTH_M) * (r * EARTH_M));
    let escape = sqrt(2.0 * G * m * EARTH_KG / (r * EARTH_M)) / 1000.0;
    let t_eq_ref = equilibrium(flux, 0.3).unwrap_or(50.0);

    let (mut cmf, mut water, mut f_env, mut heavy) = (None, None, None, None);
    let mut status = "resolved";
    let bulk: &'static str;
    if planet.population == Population::Giant || m >= 30.0 {
        let (base, index, scatter) = THORNGREN;
        let h = base * pow(m / JUPITER_EARTH, index) * pow(scatter, rng.gauss(0.0, 1.0));
        heavy = Some(h.max(0.01 * m).min(0.95 * m));
        bulk = if m >= 95.0 { "gas giant" } else { "sub-Saturn" };
        if m >= 13.0 * JUPITER_EARTH {
            flags.push("above the deuterium-burning limit".to_string());
        }
    } else {
        let (r_iron, r_rock) = (seager_radius(m, "iron"), rock_radius(m));
        let r_water_cap = water_core_radius(m, WATER_CAP);
        let choose_water = rng.random() < if beyond_snow { WATER_PRIOR.1 } else { WATER_PRIOR.0 };
        if r < r_iron {
            bulk = "iron-rich rock";
            status = "denser than pure iron";
            cmf = Some(1.0);
        } else if r <= r_rock * (1.0 + ROCKY_TOLERANCE) {
            let solved = match solve_cmf(m, r) {
                Some(c) => c,
                None => {
                    status = "outside model grid";
                    ((r_rock - r) / (r_rock - r_iron)).clamp(0.0, 1.0)
                }
            };
            cmf = Some(solved);
            bulk = if solved <= 0.4 { "Earth-like rock" } else { "iron-rich rock" };
        } else if r <= r_water_cap && choose_water {
            let (mut low, mut high) = (0.0, WATER_CAP);
            for _ in 0..50 {
                let mid = (low + high) / 2.0;
                if water_core_radius(m, mid) < r {
                    low = mid;
                } else {
                    high = mid;
                }
            }
            water = Some((low + high) / 2.0);
            bulk = "water-rich";
        } else {
            let wet = beyond_snow && choose_water;
            let core: &dyn Fn(f64) -> f64 = if wet { &|mc| water_core_radius(mc, WATER_CAP) } else { &earthlike_radius };
            f_env = solve_envelope(m, r, flux, age, t_eq_ref, core);
            if wet {
                water = Some(WATER_CAP);
            }
            match f_env {
                Some(f) if f < MIN_ENVELOPE => {
                    f_env = None;
                    if !wet {
                        water = None;
                    }
                    bulk = if water.is_some() { "water-rich" } else { "Earth-like rock" };
                    cmf = if water.is_some() { None } else { Some(EARTH_CMF) };
                    status = "rocky within scatter";
                }
                None => {
                    bulk = "gas dwarf";
                    status = "unresolved";
                }
                Some(f) => {
                    bulk = if beyond_snow && m >= 10.0 { "ice giant" } else { "gas dwarf" };
                    let outside = !(1.0..=20.0).contains(&m) || !(0.1..=1000.0).contains(&flux) || !(0.1..=10.0).contains(&age) || f > 0.20;
                    if outside || (20.0 < m && m < 30.0) {
                        status = "outside model grid";
                    }
                }
            }
        }
    }

    // Atmosphere.
    let mut probability = None;
    let atmosphere = if matches!(bulk, "gas giant" | "sub-Saturn" | "gas dwarf" | "ice giant") {
        "hydrogen envelope"
    } else {
        let p = shoreline_probability(flux, escape, host.luminosity.unwrap_or(0.0));
        probability = Some(p);
        if rng.random() < p {
            if m < THIN_ATMOSPHERE_MASS { "thin" } else { "substantial" }
        } else {
            "none"
        }
    };
    let zone = if host.temperature.is_some_and(|t| t != 0.0) { habitable_zone(flux, host.temperature) } else { "undefined" };

    // Climate, surface temperature and water.
    let (climate, surface, t_surface, water_state, t_eq);
    if atmosphere == "hydrogen envelope" {
        let giant_bulk = matches!(bulk, "gas giant" | "sub-Saturn");
        let state = if giant_bulk && t_eq_ref > 1000.0 {
            "hot gas giant"
        } else if giant_bulk {
            "gas giant"
        } else {
            "gas dwarf"
        };
        t_eq = equilibrium(flux, albedo(state));
        climate = "gas";
        surface = "no solid surface";
        t_surface = None;
        water_state = "unknown";
    } else {
        let hot = host.temperature.is_some_and(|t| t != 0.0 && flux > hz_limit("runaway_greenhouse", t));
        let cold = host.temperature.is_some_and(|t| t != 0.0 && flux < hz_limit("maximum_greenhouse", t));
        let state = if atmosphere == "none" {
            "airless"
        } else if atmosphere == "thin" {
            "thin"
        } else if zone == "inner" || hot {
            "hothouse"
        } else if zone == "outer" || cold {
            "frozen"
        } else {
            "temperate"
        };
        t_eq = equilibrium(flux, albedo(state));
        t_surface = t_eq.map(|t| t * pow(1.0 + 0.75 * optical_depth(state), 0.25));
        let substellar = t_eq.map_or(0.0, |t| std::f64::consts::SQRT_2 * t);
        let inventory = match water {
            Some(w) => w,
            None => {
                let (lo, hi) = DELIVERED_WATER;
                pow(10.0, log10(lo) + rng.random() * (log10(hi) - log10(lo)))
            }
        };
        if matches!(state, "airless" | "thin") && substellar > LAVA_K {
            climate = "magma ocean";
            surface = "lava";
            flags.push("magma ocean (shoreline baseline excludes it)".to_string());
            water_state = "none";
        } else {
            climate = if state != "thin" {
                state
            } else if t_surface.unwrap_or(0.0) < 273.0 {
                "frozen"
            } else {
                "thin-aired"
            };
            let mut w = match t_surface {
                None => "unknown",
                Some(t) if atmosphere == "substantial" && (273.0..373.0).contains(&t) && state == "temperate" => "liquid possible",
                Some(t) if t < 273.0 => "ice",
                Some(_) if state == "hothouse" && atmosphere == "substantial" => "steam",
                Some(_) => "none",
            };
            if matches!(w, "liquid possible" | "ice" | "steam") && inventory < 1e-5 {
                w = "none";
            }
            water_state = w;
            surface = surface_name(state, water_state, water);
        }
    }
    let _ = TRIPLE_POINT_PA;

    // Spin and tides.
    let giant = atmosphere == "hydrogen envelope" && m >= 10.0;
    let (q, k2, _, spin_range) = tides(giant);
    let spin_hours = exp(log(spin_range.0) + rng.random() * (log(spin_range.1) - log(spin_range.0)));
    let host_mass = host.mass.max(1e-6);
    let locked = despin_years(m, r, a, host_mass, spin_hours, giant) < age * 1e9;
    let orbit_hours = planet.period_days * 24.0;
    let day = solar_day(orbit_hours, if locked { orbit_hours } else { spin_hours });
    let heat = if locked { tidal_heat_flux(host_mass * SUN_KG, r * EARTH_M, a * AU_M, e, k2 / q) } else { 0.0 };

    World {
        host_id: planet.host_id.clone(),
        index: planet.index,
        bulk,
        composition_status: status,
        core_mass_fraction: cmf,
        water_fraction: water,
        envelope_fraction: f_env,
        heavy_elements_earth: heavy,
        density_g_cm3: density,
        gravity_m_s2: gravity,
        escape_km_s: escape,
        flux_earth: flux,
        atmosphere,
        atmosphere_probability: probability,
        habitable_zone: zone,
        climate,
        surface,
        surface_temperature_k: t_surface,
        equilibrium_k: t_eq,
        water: water_state,
        spin: if locked { "tidally locked" } else { "free" },
        spin_hours: if locked { orbit_hours } else { spin_hours },
        day_hours: day,
        tidal_heat_w_m2: heat,
        flags,
    }
}

/// Length of a solar day in hours; None for a synchronous rotator.
pub fn solar_day(orbit_hours: f64, spin_hours: f64) -> Option<f64> {
    if (orbit_hours - spin_hours).abs() < 1e-9 {
        return None;
    }
    Some((1.0 / (1.0 / spin_hours - 1.0 / orbit_hours)).abs())
}

fn surface_name(state: &str, water_state: &str, water_fraction: Option<f64>) -> &'static str {
    if state == "airless" {
        return "bare rock";
    }
    if water_state == "liquid possible" {
        return if water_fraction.is_some_and(|w| w > 0.01) { "global ocean" } else { "land and seas" };
    }
    if water_state == "ice" {
        return if water_fraction.is_some_and(|w| w != 0.0) { "ice shell" } else { "frozen rock and ice" };
    }
    if state == "hothouse" {
        return "scorched rock under clouds";
    }
    "desert"
}

pub fn world_label(world: &World) -> String {
    let t_eq = world.equilibrium_k.unwrap_or(0.0);
    if matches!(world.bulk, "gas giant" | "sub-Saturn") {
        let hot = t_eq > 1000.0;
        return format!("{}{}", if hot { "hot " } else { "" }, if hot && world.bulk == "gas giant" { "Jupiter" } else { world.bulk });
    }
    if world.bulk == "ice giant" {
        return "ice giant".into();
    }
    if world.bulk == "gas dwarf" {
        return format!("{}gas dwarf", if t_eq > 500.0 { "hot " } else { "" });
    }
    if world.climate == "magma ocean" {
        return "lava world".into();
    }
    let mut name = match world.surface {
        "global ocean" => "ocean world",
        "land and seas" => "temperate world",
        "ice shell" => "frozen water world",
        "frozen rock and ice" => "frozen world",
        "scorched rock under clouds" => "hothouse world",
        "desert" => "desert world",
        "bare rock" => "airless rock",
        other => other,
    };
    if world.bulk == "water-rich" && !matches!(name, "ocean world" | "frozen water world") {
        name = "water world";
    }
    if name == "airless rock" && t_eq > 600.0 {
        name = "hot airless rock";
    }
    name.to_string()
}
