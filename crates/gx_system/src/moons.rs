//! Phase 4c: moons and rings for every planet (Python `moons.py`; specs/phase-4c-worlds.md).
//! Moons are born on an orbit and migrated by the planet's tides to the system age (Barnes &
//! O'Brien 2002), and lost at the Roche or stability limit (Domingos et al. 2006). Rates marked
//! "game" are gameplay choices, not measurements.

use crate::outer::SystemBodies;
use crate::planets::Planet;
use crate::worlds::{AU_M, EARTH_KG, EARTH_M, G, Host, SUN_KG, World, YEAR_S, derive, host_for, tidal_heat_flux, tides, world_key};
use gx_core::Rng;
use gx_galaxy::Birth;
use gx_galaxy::stellar::Star;
use libm::{cbrt, exp, log10, pow, sqrt};
use std::f64::consts::PI;

pub const MOON_MODEL_VERSION: u32 = 3;
const GIANT_MOON_RATIO: (f64, f64) = (-3.698_970_004_336_018_7, 0.15); // log10(2.0e-4)
const ICE_GIANT_MOON_RATIO: (f64, f64) = (-3.958_607_314_841_775, 0.15); // log10(1.1e-4)
const LARGE_MOON_COUNT: (i64, i64) = (1, 5);
const FIRST_MOON_RP: (f64, f64) = (4.0, 8.0);
const MOON_SPACING: (f64, f64) = (1.5, 2.5);
const ICY_MOON_RP: f64 = 8.0;
/// The last giant impact on a rocky planet (Phase 5c.5): impactor/target mass ratio log-uniform in
/// 0.01–0.5 and speed 1–1.5 × mutual escape speed, the range of late-stage N-body assembly
/// (provisional); impact angle from dP = sin 2θ dθ (isotropic impacts, Shoemaker 1962). A moon forms
/// in the moon-forming window of impact simulations (Canup 2004): 30–60°, at most 1.1 × escape
/// speed, impactor at least 5% of the target.
const LAST_IMPACT_RATIO: (f64, f64) = (0.01, 0.5);
const LAST_IMPACT_SPEED: (f64, f64) = (1.0, 1.5);
const MOON_FORMING_ANGLE_DEG: (f64, f64) = (30.0, 60.0);
const MOON_FORMING_SPEED: f64 = 1.1;
const MOON_FORMING_RATIO: f64 = 0.05;
const IMPACT_MOON_RATIO: (f64, f64) = (1e-3, 3e-2);
const IMPACT_MOON_RP: (f64, f64) = (3.0, 5.0);
const CAPTURED_SMALL_PROBABILITY: f64 = 0.3;
const TRITON_PROBABILITY: f64 = 0.25;
const TRITON_RATIO: f64 = 2.1e-4;
/// Fresh ring ice darkens under meteoroid pollution within a few hundred Myr (Kempf et al. 2023:
/// Saturn's rings have an exposure age below 400 Myr); rings of rocky planets spread away as fast.
const RING_BRIGHT_GYR: f64 = 0.4;
const FORCED_E: f64 = 0.004;

fn density(composition: &str) -> f64 {
    match composition {
        "rocky" => 3300.0,
        "icy" => 1900.0,
        _ => 900.0, // ice
    }
}

fn moon_k2_q(composition: &str) -> f64 {
    if composition == "rocky" { 0.015 } else { 0.005 }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Moon {
    pub index: usize,
    /// regular, impact, captured, captured retrograde.
    pub origin: &'static str,
    pub mass_earth: f64,
    pub radius_earth: f64,
    /// Current semimajor axis in planet radii.
    pub distance_rp: f64,
    pub period_hours: f64,
    pub eccentricity: f64,
    pub composition: &'static str,
    pub locked: bool,
    pub tidal_heat_w_m2: f64,
    pub temperature_k: Option<f64>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct MoonSystem {
    pub moons: Vec<Moon>,
    /// none, faint, bright.
    pub rings: &'static str,
    pub ring_outer_rp: Option<f64>,
    pub irregular_moons: u64,
    pub lost_moons: u64,
    /// (inner, outer) prograde limits in planet radii.
    pub stable_rp: (f64, f64),
    /// Origins of every moon drawn at formation, kept or lost.
    pub formed: Vec<&'static str>,
}

pub fn roche_rp(planet_density: f64, moon_density: f64) -> f64 {
    2.44 * cbrt(planet_density / moon_density)
}

fn stability_limit(hill: f64, e_planet: f64, e_moon: f64, retrograde: bool) -> f64 {
    if retrograde {
        0.9309 * (1.0 - 1.0764 * e_planet - 0.9812 * e_moon) * hill
    } else {
        0.4895 * (1.0 - 1.0305 * e_planet - 0.2738 * e_moon) * hill
    }
}

/// Barnes & O'Brien (2002) Eq. 7 integrated over the age; None if the moon falls in.
#[allow(clippy::too_many_arguments)]
fn migrate(a_birth: f64, moon_kg: f64, planet_kg: f64, planet_r: f64, corotation: f64, age_s: f64, q: f64, k2: f64, retrograde: bool) -> Option<f64> {
    let rate = 39.0 * k2 * moon_kg * pow(planet_r, 5.0) / (2.0 * q) * sqrt(G / planet_kg) * age_s;
    let outward = !retrograde && a_birth > corotation;
    let x = pow(a_birth, 6.5) + if outward { rate } else { -rate };
    (x > 0.0).then(|| pow(x, 1.0 / 6.5))
}

/// Moons and rings of one planet; `host` is its orbit centre.
pub fn moons_for(seed: u64, planet: &Planet, world: &World, host: &Host) -> MoonSystem {
    let mut rng = Rng::from_key(world_key(seed, &planet.host_id, planet.index, b"moons"));
    let mp = planet.mass_earth * EARTH_KG;
    let rp = planet.radius_earth * EARTH_M;
    let rho_p = mp / (4.0 / 3.0 * PI * rp * rp * rp);
    let a_p = planet.semimajor_au * AU_M;
    let star_kg = host.mass.max(1e-6) * SUN_KG;
    let hill = a_p * cbrt(mp / (3.0 * star_kg));
    let giant = matches!(world.bulk, "gas giant" | "sub-Saturn");
    let ice_giant = world.bulk == "ice giant";
    let (q, k2, _, _) = tides(giant || ice_giant);
    let spin_s = world.spin_hours * 3600.0;
    let corotation = cbrt(G * mp * spin_s * spin_s / (4.0 * PI * PI));
    let age_s = host.age_gyr * 1e9 * YEAR_S;
    let formed_beyond_snow = planet.semimajor_au / host.widening() > host.snow_line_au();
    let outer_limit = stability_limit(hill, planet.eccentricity, 0.0, false);
    let stable = (roche_rp(rho_p, density("rocky")), outer_limit / rp);

    // (origin, mass kg, birth a m, composition, retrograde, eccentricity)
    let mut births: Vec<(&'static str, f64, f64, &'static str, bool, f64)> = Vec::new();
    let mut impact_spin = None;
    if giant || ice_giant {
        let (mean, scatter) = if ice_giant { ICE_GIANT_MOON_RATIO } else { GIANT_MOON_RATIO };
        let budget = mp * pow(10.0, rng.gauss(mean, scatter));
        let count = rng.randint(LARGE_MOON_COUNT.0, LARGE_MOON_COUNT.1);
        let weights: Vec<f64> = (0..count).map(|_| exp(rng.gauss(0.0, 0.7))).collect();
        let total: f64 = weights.iter().sum();
        let mut a = rng.uniform(FIRST_MOON_RP.0, FIRST_MOON_RP.1) * rp;
        let resonant = count >= 3 && rng.random() < 0.5;
        for (i, w) in weights.iter().enumerate() {
            let composition = if formed_beyond_snow && a / rp > ICY_MOON_RP { "icy" } else { "rocky" };
            let e = if resonant && i == 0 { FORCED_E } else { rng.uniform(0.0005, 0.002) };
            births.push(("regular", budget * w / total, a, composition, false, e));
            a *= rng.uniform(MOON_SPACING.0, MOON_SPACING.1);
        }
        if ice_giant && rng.random() < TRITON_PROBABILITY {
            births.push(("captured retrograde", mp * TRITON_RATIO, rng.uniform(10.0, 20.0) * rp, "icy", true, 0.0));
        }
    } else {
        if matches!(world.bulk, "Earth-like rock" | "iron-rich rock" | "water-rich") {
            let (g_lo, g_hi) = LAST_IMPACT_RATIO;
            let gamma = pow(10.0, log10(g_lo) + rng.random() * (log10(g_hi) - log10(g_lo)));
            let speed = rng.uniform(LAST_IMPACT_SPEED.0, LAST_IMPACT_SPEED.1);
            let angle = 0.5 * libm::acos(1.0 - 2.0 * rng.random());
            let degrees = angle.to_degrees();
            if (MOON_FORMING_ANGLE_DEG.0..=MOON_FORMING_ANGLE_DEG.1).contains(&degrees) && speed <= MOON_FORMING_SPEED && gamma >= MOON_FORMING_RATIO {
                let (lo, hi) = IMPACT_MOON_RATIO;
                let ratio = pow(10.0, log10(lo) + rng.random() * (log10(hi) - log10(lo)));
                births.push(("impact", mp * ratio, rng.uniform(IMPACT_MOON_RP.0, IMPACT_MOON_RP.1) * rp, "rocky", false, 0.01));
                // Spin from the impact's angular momentum, no faster than break-up.
                let (target, impactor) = (mp / (1.0 + gamma), mp * gamma / (1.0 + gamma));
                let escape = sqrt(2.0 * G * mp / (rp * (1.0 + cbrt(gamma))));
                let lever = rp * (1.0 + cbrt(gamma)) * libm::sin(angle);
                let momentum = target * impactor / mp * speed * escape * lever;
                let omega = (momentum / (0.33 * mp * rp * rp)).min(sqrt(G * mp / (rp * rp * rp)));
                impact_spin = Some(2.0 * PI / omega);
            }
        }
        if rng.random() < CAPTURED_SMALL_PROBABILITY {
            for _ in 0..rng.randint(1, 2) {
                let mass = mp * pow(10.0, rng.uniform(-9.0, -7.0));
                let a = rng.uniform(2.5, 7.0) * rp;
                births.push(("captured", mass, a, "icy", false, rng.uniform(0.0, 0.02)));
            }
        }
    }

    let (mut moons, mut lost) = (Vec::new(), 0);
    let mut youngest_ring: Option<(f64, &'static str)> = None; // (age Gyr, composition of the moon)
    for &(origin, mass, a_birth, composition, retrograde, e) in &births {
        let rho_m = density(composition);
        let roche = roche_rp(rho_p, rho_m) * rp;
        let limit = stability_limit(hill, planet.eccentricity, e, retrograde);
        if a_birth < roche.max(1.05 * rp) || a_birth > limit {
            lost += 1;
            continue;
        }
        let mut co = corotation;
        if let Some(spin) = impact_spin.filter(|_| origin == "impact" && world.spin != "tidally locked") {
            co = cbrt(G * mp * spin * spin / (4.0 * PI * PI));
        }
        let a_now = match migrate(a_birth, mass, mp, rp, co, age_s, q, k2, retrograde) {
            Some(a) if a >= roche.max(rp) && a <= limit => a,
            fate => {
                lost += 1;
                // Spiralled inside the Roche limit: torn apart into a ring at that time (Canup 2010).
                if fate.is_none_or(|a| a < roche.max(rp)) {
                    let rate = 39.0 * k2 * mass * pow(rp, 5.0) / (2.0 * q) * sqrt(G / mp);
                    let crossed_s = (pow(a_birth, 6.5) - pow(roche.max(rp), 6.5)) / rate;
                    let ring_age_gyr = (age_s - crossed_s) / (1e9 * YEAR_S);
                    if youngest_ring.is_none_or(|(age, _)| ring_age_gyr < age) {
                        youngest_ring = Some((ring_age_gyr, composition));
                    }
                }
                continue;
            }
        };
        let radius = cbrt(3.0 * mass / (4.0 * PI * rho_m));
        let period = 2.0 * PI * sqrt(a_now * a_now * a_now / (G * (mp + mass))) / 3600.0;
        // Moon despinning under the planet's tides (rocky priors); almost always locked.
        let (mq, mk2, inertia, _) = tides(false);
        let omega0 = 2.0 * PI / (12.0 * 3600.0);
        let n = 2.0 * PI / (period * 3600.0);
        let torque = 1.5 * (mk2 / mq) * G * mp * mp * pow(radius, 5.0) / pow(a_now, 6.0);
        let locked = inertia * mass * radius * radius * (omega0 - n).abs() / torque < age_s;
        let heat = if locked { tidal_heat_flux(mp, radius, a_now, e, moon_k2_q(composition)) } else { 0.0 };
        moons.push(Moon {
            index: moons.len(),
            origin,
            mass_earth: mass / EARTH_KG,
            radius_earth: radius / EARTH_M,
            distance_rp: a_now / rp,
            period_hours: period,
            eccentricity: e,
            composition,
            locked,
            tidal_heat_w_m2: heat,
            temperature_k: world.equilibrium_k,
        });
    }

    let mut irregular = 0;
    if (giant || ice_giant) && stability_limit(hill, planet.eccentricity, 0.0, true) / rp > 100.0 {
        irregular = rng.poisson(if giant { 30.0 } else { 10.0 });
    }
    // Rings: a moon torn apart at the Roche limit makes one, bright while young if the moon was icy
    // (Phase 5c.4); giants otherwise keep a faint ring of impact debris.
    let (mut rings, mut ring_outer) = ("none", None);
    let ice_roche = roche_rp(rho_p, density("ice"));
    let young = youngest_ring.filter(|(age, _)| *age < RING_BRIGHT_GYR);
    if let Some((_, composition)) = young {
        let icy = composition != "rocky";
        rings = if icy && world.equilibrium_k.unwrap_or(1e9) < 150.0 { "bright" } else { "faint" };
        ring_outer = Some(if icy { ice_roche.min(2.3) } else { roche_rp(rho_p, density("rocky")).min(1.8) });
    } else if giant || ice_giant {
        rings = "faint";
        ring_outer = Some(ice_roche.min(1.8));
    }
    MoonSystem { moons, rings, ring_outer_rp: ring_outer, irregular_moons: irregular, lost_moons: lost, stable_rp: stable, formed: births.iter().map(|b| b.0).collect() }
}

/// One planet with what it is like and its moons.
#[derive(Clone, Debug)]
pub struct WorldRow {
    pub planet: Planet,
    pub world: World,
    pub moons: MoonSystem,
}

/// Worlds of every host with planets, in host order: (host components, rows).
pub fn system_worlds(seed: u64, members: &[Birth], stars: &[Star], bodies: &SystemBodies) -> Vec<(Vec<u8>, Vec<WorldRow>)> {
    let mut result = Vec::new();
    for entry in &bodies.hosts {
        if entry.planets.is_empty() {
            continue;
        }
        let host = host_for(&entry.host, members, stars);
        let rows = entry
            .planets
            .iter()
            .map(|planet| {
                let world = derive(seed, planet, &host);
                let moons = moons_for(seed, planet, &world, &host);
                WorldRow { planet: planet.clone(), world, moons }
            })
            .collect();
        result.push((entry.host.clone(), rows));
    }
    result
}
