//! Phase 4c + Phase 5c.8: moons and rings for every planet (Python `moons.py`;
//! specs/phase-4c-worlds.md; specs/phase-5c8-moons.md). Moons form in circumplanetary discs,
//! giant impacts, or captures from local planetesimal belts; they migrate under the planet's tides
//! to the system age (Barnes & O'Brien 2002) and are lost at the Roche or stability limit
//! (Domingos et al. 2006).

use crate::belts::{Belt, Composition};
use crate::outer::SystemBodies;
use crate::planets::Planet;
use crate::worlds::{AU_M, EARTH_KG, EARTH_M, G, Host, SUN_KG, World, YEAR_S, derive, host_for, tidal_heat_flux, tides, world_key};
use gx_core::Rng;
use gx_galaxy::Birth;
use gx_galaxy::stellar::Star;
use libm::{cbrt, exp, log, log10, pow, sqrt};
use std::f64::consts::PI;

pub const MOON_MODEL_VERSION: u32 = 4;
const GIANT_MOON_RATIO: (f64, f64) = (-3.698_970_004_336_018_7, 0.15); // log10(2.0e-4)
const ICE_GIANT_MOON_RATIO: (f64, f64) = (-3.958_607_314_841_775, 0.15); // log10(1.1e-4)
/// Circumplanetary disc bounds (Canup & Ward 2002, 2006; Batygin & Morbidelli 2020): inner
/// magnetospheric cavity in planet radii, outer truncation as a fraction of the Hill radius,
/// minimum disc/cavity ratio to host regular moons, and minimum ratio for convergent resonant
/// chains (2:1 or 3:2 mean-motion resonances).
const CPD_CAVITY_RP: (f64, f64) = (3.5, 6.0);
const CPD_TRUNCATION_HILL: f64 = 0.35;
const CPD_MIN_RATIO: f64 = 1.6;
const CPD_RESONANT_RATIO: f64 = 6.0;
const MAX_REGULAR_MOONS: usize = 6;
const MMR_2_1_A: f64 = 1.587_401_051_968_199_4; // 2^(2/3)
const MMR_3_2_A: f64 = 1.310_370_697_104_448_2; // (3/2)^(2/3)
const NON_RESONANT_SPACING: (f64, f64) = (1.7, 2.4);
const FORCED_E_RANGE: (f64, f64) = (0.004, 0.009);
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
/// Triton-like binary-exchange capture (Agnor & Hamilton 2006), anchored to Neptune (17.15 M⊕,
/// 30.07 au, R_Hill ≈ 0.7746 au, outer Kuiper belt ~0.01 M⊕ -> λ = 0.30, ~26% capture rate).
const NEPTUNE_HILL_M: f64 = 0.7746 * AU_M;
const TRITON_LAMBDA_NEPTUNE: f64 = 0.30;
const TRITON_MAX_MASS_EARTH: f64 = 50.0;
const TRITON_RATIO: f64 = 2.1e-4;
const KUIPER_REF_EARTH: f64 = 0.01;
/// Small captured moons on non-giant worlds, anchored to Mars (0.107 M⊕, 1.524 au,
/// R_Hill ≈ 0.00724 au) adjacent to a 4×10⁻⁴ M⊕ asteroid belt (λ ≈ 1.2; Venus/beltless << 0.1).
const MARS_HILL_M: f64 = 0.00724 * AU_M;
const ASTEROID_BELT_EARTH: f64 = 4e-4;
const SMALL_CAPTURE_ANCHOR: f64 = 1.65;
const SMALL_CAPTURE_SIGMA_LN: f64 = 0.40;
const SMALL_CAPTURE_BASELINE: f64 = 0.02;
const MAX_SMALL_CAPTURED: u64 = 4;
/// Fresh ring ice darkens under meteoroid pollution within a few hundred Myr (Kempf et al. 2023:
/// Saturn's rings have an exposure age below 400 Myr); rings of rocky planets spread away as fast.
const RING_BRIGHT_GYR: f64 = 0.4;
/// Close-pass icy planetesimal / Centaur Roche disruption on cold belted giants (Dones 1991;
/// Hyodo et al. 2017), anchored to Saturn (95.16 M⊕, 9.537 au, R_p = 9.14 R⊕ -> σ_Saturn ≈ 1.227e17 m²,
/// λ_ring,Saturn = 0.15 over RING_BRIGHT_GYR).
const SATURN_RING_SIGMA_M2: f64 = 1.227e17;
const SATURN_RING_LAMBDA: f64 = 0.15;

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

/// Outer-belt icy planetesimal supply weight in formation coordinates (0 if no surviving icy/mixed
/// outer belt beyond the birth snow line; 1.0 for a 0.01 M⊕ Kuiper belt).
fn outer_belt_weight(belts: &[Belt], snow_au: f64, widening: f64) -> f64 {
    let mut best = 0.0_f64;
    for b in belts {
        if b.composition != Composition::Rocky && (b.outer_au / widening) > snow_au && b.mass_earth > 0.0 {
            let w = pow((b.mass_earth / KUIPER_REF_EARTH).max(1e-4), 0.25).clamp(0.5, 2.0);
            if w > best {
                best = w;
            }
        }
    }
    best
}

/// True when two adjacent surviving regular moons have a period ratio within 5% of 2:1 or 3:2.
fn is_mmr_pair(p_inner: f64, p_outer: f64) -> bool {
    if p_inner <= 0.0 || p_outer <= p_inner {
        return false;
    }
    let ratio = p_outer / p_inner;
    (1.90..=2.10).contains(&ratio) || (1.425..=1.575).contains(&ratio)
}

/// Local planetesimal density at `a_p_au` from the host's surviving belts (1.0 inside a 4e-4 M⊕ belt).
fn local_belt_density(belts: &[Belt], a_p_au: f64) -> f64 {
    let a = a_p_au.max(1e-6);
    let mut sum = 0.0;
    for b in belts {
        if b.mass_earth <= 0.0 || b.inner_au <= 0.0 || b.outer_au <= 0.0 {
            continue;
        }
        let ratio = if a < b.inner_au {
            b.inner_au / a
        } else if a > b.outer_au {
            a / b.outer_au
        } else {
            1.0
        };
        let z = log(ratio) / SMALL_CAPTURE_SIGMA_LN;
        let prox = exp(-0.5 * z * z);
        let mass_w = sqrt((b.mass_earth / ASTEROID_BELT_EARTH).min(100.0));
        sum += prox * mass_w;
    }
    sum
}

/// Moons and rings of one planet; `host` is its orbit centre and `belts` are the host's belts.
pub fn moons_for(seed: u64, planet: &Planet, world: &World, host: &Host, belts: &[Belt]) -> MoonSystem {
    let mut rng = Rng::from_key(world_key(seed, &planet.host_id, planet.index, b"moons"));
    let mp = planet.mass_earth * EARTH_KG;
    let rp = planet.radius_earth * EARTH_M;
    let rho_p = mp / (4.0 / 3.0 * PI * rp * rp * rp);
    let a_p = planet.semimajor_au * AU_M;
    let star_kg = host.mass.max(1e-6) * SUN_KG;
    let hill = a_p * cbrt(mp / (3.0 * star_kg));
    let widening = host.widening();
    let a_birth_au = planet.semimajor_au / widening;
    let birth_star_kg = host.birth_mass.max(1e-6) * SUN_KG;
    let hill_birth = (a_birth_au * AU_M) * cbrt(mp / (3.0 * birth_star_kg));
    let giant = matches!(world.bulk, "gas giant" | "sub-Saturn");
    let ice_giant = world.bulk == "ice giant";
    let (q, k2, _, _) = tides(giant || ice_giant);
    let spin_s = world.spin_hours * 3600.0;
    let corotation = cbrt(G * mp * spin_s * spin_s / (4.0 * PI * PI));
    let age_s = host.age_gyr * 1e9 * YEAR_S;
    let snow_au = host.snow_line_au();
    let formed_beyond_snow = a_birth_au > snow_au;
    let outer_limit = stability_limit(hill, planet.eccentricity, 0.0, false);
    let outer_limit_birth = stability_limit(hill_birth, planet.eccentricity, 0.0, false);
    let stable = (roche_rp(rho_p, density("rocky")), outer_limit / rp);
    let outer_belt = outer_belt_weight(belts, snow_au, widening);

    // (origin, mass kg, birth a m, composition, retrograde, eccentricity, coupled_chain)
    let mut births: Vec<(&'static str, f64, f64, &'static str, bool, f64, bool)> = Vec::new();
    let mut formed: Vec<&'static str> = Vec::new();
    let mut disrupted_regular: u64 = 0;
    let mut impact_spin = None;
    let mut coupled_regular_chain = false;
    if giant || ice_giant {
        // 1. Regular moons from the circumplanetary disc (Canup & Ward 2006; Batygin & Morbidelli 2020).
        let r_cav = rng.uniform(CPD_CAVITY_RP.0, CPD_CAVITY_RP.1) * rp;
        let r_disc = (CPD_TRUNCATION_HILL * hill_birth).min(outer_limit_birth);
        if r_disc > CPD_MIN_RATIO * r_cav {
            let (mean, scatter) = if ice_giant { ICE_GIANT_MOON_RATIO } else { GIANT_MOON_RATIO };
            let budget = mp * pow(10.0, rng.gauss(mean, scatter));
            let resonant = r_disc >= CPD_RESONANT_RATIO * r_cav;
            let mut remaining = budget;
            let mut a = r_cav;
            let mut regular: Vec<(&'static str, f64, f64, &'static str, bool, f64, bool)> = Vec::new();
            while a <= r_disc && regular.len() < MAX_REGULAR_MOONS && remaining > 0.08 * budget {
                let frac = rng.uniform(0.14, 0.42);
                let mass = if regular.len() + 1 == MAX_REGULAR_MOONS || remaining <= 0.25 * budget {
                    remaining
                } else {
                    (budget * frac).min(remaining)
                };
                remaining = (remaining - mass).max(0.0);
                let composition = if formed_beyond_snow && a / rp > ICY_MOON_RP { "icy" } else { "rocky" };
                let e = rng.uniform(0.0005, 0.002);
                regular.push(("regular", mass, a, composition, false, e, false));
                formed.push("regular");
                a *= if resonant {
                    if rng.random() < 0.7 { MMR_2_1_A } else { MMR_3_2_A }
                } else {
                    rng.uniform(NON_RESONANT_SPACING.0, NON_RESONANT_SPACING.1)
                };
            }
            if resonant && regular.len() >= 3 {
                coupled_regular_chain = regular[0].2 > corotation;
                for m in &mut regular {
                    m.6 = coupled_regular_chain;
                }
                for m in regular.iter_mut().take(2) {
                    m.5 = rng.uniform(FORCED_E_RANGE.0, FORCED_E_RANGE.1);
                }
            }
            births.extend(regular);
        }
        // 2. Triton-like binary-exchange capture (Agnor & Hamilton 2006).
        if (ice_giant || planet.mass_earth < TRITON_MAX_MASS_EARTH) && formed_beyond_snow {
            let disc_factor = if outer_belt > 0.0 { outer_belt } else { 0.15 };
            let hill_ratio = (hill_birth / NEPTUNE_HILL_M).clamp(0.05, 4.0);
            let radial_decay = pow((a_birth_au / 30.0).max(0.25), -0.25);
            let lambda_triton = TRITON_LAMBDA_NEPTUNE * hill_ratio * disc_factor * radial_decay;
            if rng.random() < 1.0 - exp(-lambda_triton) {
                // Capture disrupts pre-existing regular moons (Neptune/Triton).
                disrupted_regular = births.len() as u64;
                births.clear();
                coupled_regular_chain = false;
                births.push(("captured retrograde", mp * TRITON_RATIO, rng.uniform(10.0, 20.0) * rp, "icy", true, 0.0, false));
                formed.push("captured retrograde");
            }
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
                births.push(("impact", mp * ratio, rng.uniform(IMPACT_MOON_RP.0, IMPACT_MOON_RP.1) * rp, "rocky", false, 0.01, false));
                formed.push("impact");
                // Spin from the impact's angular momentum, no faster than break-up.
                let (target, impactor) = (mp / (1.0 + gamma), mp * gamma / (1.0 + gamma));
                let escape = sqrt(2.0 * G * mp / (rp * (1.0 + cbrt(gamma))));
                let lever = rp * (1.0 + cbrt(gamma)) * libm::sin(angle);
                let momentum = target * impactor / mp * speed * escape * lever;
                let omega = (momentum / (0.33 * mp * rp * rp)).min(sqrt(G * mp / (rp * rp * rp)));
                impact_spin = Some(2.0 * PI / omega);
            }
        }
        // 3. Small captured moons scaling with Hill cross-section × local planetesimal density.
        let hill_ratio = (hill / MARS_HILL_M).min(4.0);
        let rho_local = local_belt_density(belts, planet.semimajor_au) + SMALL_CAPTURE_BASELINE;
        let lambda_small = (SMALL_CAPTURE_ANCHOR * hill_ratio * hill_ratio * rho_local).min(6.0);
        let n_captured = rng.poisson(lambda_small).min(MAX_SMALL_CAPTURED);
        let comp = if formed_beyond_snow { "icy" } else { "rocky" };
        for _ in 0..n_captured {
            let mass = mp * pow(10.0, rng.uniform(-9.0, -7.0));
            let a = rng.uniform(2.5, 7.0) * rp;
            births.push(("captured", mass, a, comp, false, rng.uniform(0.0, 0.02), false));
            formed.push("captured");
        }
    }

    // Coupled resonant chain migration: locked outward-migrating regular chains conserve their
    // mean-motion period ratios under the combined tidal torque (Peale & Lee 2002; Lainey et al. 2009).
    let chain_scale = if coupled_regular_chain && !births.is_empty() {
        let a0 = births[0].2;
        let mut m_eff = 0.0;
        let mut torque_eff = 0.0;
        let mut valid_birth = true;
        for &(_, mass, a_birth, composition, retrograde, e, _) in &births {
            let roche = roche_rp(rho_p, density(composition)) * rp;
            let limit = stability_limit(hill, planet.eccentricity, e, retrograde);
            if a_birth < roche.max(1.05 * rp) || a_birth > limit {
                valid_birth = false;
                break;
            }
            let r = a_birth / a0;
            m_eff += mass * sqrt(r);
            torque_eff += mass * mass / pow(r, 6.0);
        }
        if valid_birth && m_eff > 0.0 {
            migrate(a0, torque_eff / m_eff, mp, rp, corotation, age_s, q, k2, false).map(|a0_now| a0_now / a0)
        } else {
            None
        }
    } else {
        None
    };

    // Survive migration and collect orbital parameters before finalizing resonant tidal heating.
    // (origin, mass, a_now, radius, period_h, e, composition)
    let mut survivors: Vec<(&'static str, f64, f64, f64, f64, f64, &'static str)> = Vec::new();
    let mut lost = disrupted_regular;
    let mut youngest_ring: Option<(f64, &'static str)> = None; // (age Gyr, composition of the moon)
    for &(origin, mass, a_birth, composition, retrograde, e, in_chain) in &births {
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
        let migrated = if in_chain && let Some(scale) = chain_scale {
            Some(a_birth * scale)
        } else {
            migrate(a_birth, mass, mp, rp, co, age_s, q, k2, retrograde)
        };
        let a_now = match migrated {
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
        survivors.push((origin, mass, a_now, radius, period, e, composition));
    }

    // Drop forced eccentricity if a regular moon is no longer part of a surviving MMR pair.
    let reg_indices: Vec<usize> = survivors.iter().enumerate().filter(|(_, s)| s.0 == "regular").map(|(i, _)| i).collect();
    let mut in_surviving_mmr = vec![false; survivors.len()];
    for pair in reg_indices.windows(2) {
        let (i, j) = (pair[0], pair[1]);
        if is_mmr_pair(survivors[i].4, survivors[j].4) {
            in_surviving_mmr[i] = true;
            in_surviving_mmr[j] = true;
        }
    }

    let mut moons = Vec::with_capacity(survivors.len());
    for (idx, (origin, mass, a_now, radius, period, mut e, composition)) in survivors.into_iter().enumerate() {
        if origin == "regular" && e >= FORCED_E_RANGE.0 && !in_surviving_mmr[idx] {
            e = 0.001;
        }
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
    // 4. Rings: evaluate both young Roche-disrupted moons (Phase 5c.4) and close-pass icy
    // planetesimal / Centaur Roche disruptions on cold belted giants (Dones 1991; Hyodo et al. 2017)
    // independently, so a young rocky disruption does not suppress an icy Centaur ring.
    let (mut rings, mut ring_outer) = ("none", None);
    let ice_roche = roche_rp(rho_p, density("ice"));
    let cold_ice = world.equilibrium_k.unwrap_or(1e9) < 150.0;
    let young = youngest_ring.filter(|(age, _)| *age < RING_BRIGHT_GYR);
    let young_bright = young.is_some_and(|(_, comp)| comp != "rocky" && cold_ice);
    let centaur_bright = if (giant || ice_giant) && cold_ice && outer_belt > 0.0 {
        let r_roche_m = ice_roche * rp;
        let v_esc_sq = 2.0 * G * mp / r_roche_m;
        let v_orb_sq = G * star_kg / a_p.max(1.0);
        let sigma = r_roche_m * r_roche_m * (1.0 + v_esc_sq / v_orb_sq);
        let exposure = (host.age_gyr / RING_BRIGHT_GYR).clamp(0.0, 1.0);
        let lambda_ring = (SATURN_RING_LAMBDA * (sigma / SATURN_RING_SIGMA_M2) * outer_belt * exposure).min(0.8);
        rng.random() < 1.0 - exp(-lambda_ring)
    } else {
        false
    };
    if young_bright || centaur_bright {
        rings = "bright";
        ring_outer = Some(ice_roche.min(2.3));
    } else if let Some((_, composition)) = young {
        let icy = composition != "rocky";
        rings = "faint";
        ring_outer = Some(if icy { ice_roche.min(2.3) } else { roche_rp(rho_p, density("rocky")).min(1.8) });
    } else if giant || ice_giant {
        rings = "faint";
        ring_outer = Some(ice_roche.min(1.8));
    }
    MoonSystem { moons, rings, ring_outer_rp: ring_outer, irregular_moons: irregular, lost_moons: lost, stable_rp: stable, formed }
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
                let moons = moons_for(seed, planet, &world, &host, &entry.belts);
                WorldRow { planet: planet.clone(), world, moons }
            })
            .collect();
        result.push((entry.host.clone(), rows));
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::belts::{BeltKind, Composition};
    use crate::planets::Population;
    use crate::worlds::derive;
    use gx_galaxy::stellar::Kind;

    fn sun_host() -> Host {
        Host {
            mass: 1.0,
            birth_mass: 1.0,
            luminosity: Some(1.0),
            temperature: Some(5778.0),
            age_gyr: 4.5,
            kind: Kind::G,
            flags: Vec::new(),
        }
    }

    fn planet_fixture(mass_earth: f64, radius_earth: f64, semimajor_au: f64, population: Population) -> Planet {
        let period_days = 365.25 * pow(semimajor_au, 1.5);
        Planet {
            host_id: vec![1],
            index: 0,
            population,
            semimajor_au,
            period_days,
            eccentricity: 0.02,
            inclination_deg: 1.0,
            radius_earth,
            mass_earth,
            equilibrium_k: Some(255.0 / sqrt(semimajor_au)),
        }
    }

    fn belt_fixture(inner_au: f64, outer_au: f64, mass_earth: f64, kind: BeltKind, composition: Composition) -> Belt {
        Belt {
            host: vec![0],
            kind,
            inner_au,
            outer_au,
            initial_mass_earth: mass_earth,
            mass_earth,
            fractional_luminosity: 1e-7,
            temperature_k: Some(60.0),
            largest_body_km: 500.0,
            composition,
            cascade_mass_earth: mass_earth * 0.5,
            large_mass_earth: mass_earth * 0.5,
            large_bodies: 10,
            over_budget: false,
            self_limited: false,
        }
    }

    #[test]
    fn jupiter_forms_resonant_regular_chain_and_hot_jupiter_forms_none() {
        let host = sun_host();
        let jupiter = planet_fixture(318.0, 11.2, 5.2, Population::Giant);
        let j_world = derive(1, &jupiter, &host);
        let mut total_moons = 0usize;
        let mut with_forced_e = 0usize;
        let mut saw_rocky_inner = false;
        let mut saw_icy_outer = false;
        let n = 200;
        for seed in 0..n {
            let ms = moons_for(seed, &jupiter, &j_world, &host, &[]);
            assert_eq!(ms.formed.len(), ms.moons.len() + ms.lost_moons as usize, "moon accounting mismatch");
            assert!(ms.moons.iter().all(|m| m.origin == "regular"));
            total_moons += ms.moons.len();
            let has_forced = ms.moons.iter().any(|m| m.eccentricity >= FORCED_E_RANGE.0);
            if has_forced {
                with_forced_e += 1;
                // Forced eccentricity requires a surviving MMR pair after 4.5 Gyr of tidal migration.
                let has_mmr = ms.moons.windows(2).any(|w| is_mmr_pair(w[0].period_hours, w[1].period_hours));
                assert!(has_mmr, "forced eccentricity survived without a surviving MMR pair (seed {seed})");
            }
            if ms.moons.iter().any(|m| m.composition == "rocky") {
                saw_rocky_inner = true;
            }
            if ms.moons.iter().any(|m| m.composition == "icy") {
                saw_icy_outer = true;
            }
        }
        let mean_moons = total_moons as f64 / n as f64;
        assert!((2.5..=6.0).contains(&mean_moons), "Jupiter mean regular moons {mean_moons:.2}");
        assert!(with_forced_e as f64 / n as f64 > 0.7, "expected resonant forced eccentricity on most wide Jupiters, got {with_forced_e}/{n}");
        assert!(saw_rocky_inner && saw_icy_outer, "expected both rocky inner and icy outer moons around Jupiter");

        let hot_jup = planet_fixture(318.0, 11.2, 0.05, Population::Giant);
        let hj_world = derive(1, &hot_jup, &host);
        let kuiper = vec![belt_fixture(30.0, 50.0, 0.01, BeltKind::Main, Composition::Icy)];
        for seed in 0..100 {
            let ms = moons_for(seed, &hot_jup, &hj_world, &host, &kuiper);
            assert!(ms.moons.is_empty(), "hot Jupiter should form no regular moons");
            assert_ne!(ms.rings, "bright", "hot Jupiter should never have bright icy rings");
            assert_eq!(ms.formed.len(), ms.moons.len() + ms.lost_moons as usize);
        }
    }

    #[test]
    fn saturn_bright_rings_require_outer_icy_belt_and_cold_temperature() {
        let host = sun_host();
        let saturn = planet_fixture(95.16, 9.14, 9.537, Population::Giant);
        let s_world = derive(1, &saturn, &host);
        let kuiper = vec![belt_fixture(30.0, 50.0, 0.01, BeltKind::Main, Composition::Icy)];
        let n = 1000;
        let belted_bright = (0..n).filter(|&s| moons_for(s, &saturn, &s_world, &host, &kuiper).rings == "bright").count();
        let beltless_bright = (0..n).filter(|&s| moons_for(s, &saturn, &s_world, &host, &[]).rings == "bright").count();
        let rate = belted_bright as f64 / n as f64;
        assert!((0.08..=0.25).contains(&rate), "Saturn belted bright ring rate {rate:.3} outside 0.08..0.25");
        assert!(beltless_bright < belted_bright / 5, "beltless Saturn had {beltless_bright} vs belted {belted_bright}");

        // Warm giant above 150 K cannot hold bright icy rings even with an outer belt.
        let mut warm_world = s_world.clone();
        warm_world.equilibrium_k = Some(160.0);
        let warm_bright = (0..200).filter(|&s| moons_for(s, &saturn, &warm_world, &host, &kuiper).rings == "bright").count();
        assert_eq!(warm_bright, 0, "giants above 150 K should not have bright icy rings");

        // Young host (< 0.4 Gyr) gets proportionally reduced exposure.
        let mut young_host = host.clone();
        young_host.age_gyr = 0.04;
        let young_bright = (0..n).filter(|&s| moons_for(s, &saturn, &s_world, &young_host, &kuiper).rings == "bright").count();
        assert!(young_bright < belted_bright / 3, "0.04 Gyr host had {young_bright} vs 4.5 Gyr {belted_bright}");

        // Widened rocky inner belt around an evolved host must not qualify as an icy outer supply.
        let mut wd_host = host.clone();
        wd_host.mass = 0.5; // widening = 2.0
        let widened_rocky = vec![belt_fixture(3.0, 4.5, 0.01, BeltKind::Warm, Composition::Rocky)];
        assert_eq!(outer_belt_weight(&widened_rocky, wd_host.snow_line_au(), wd_host.widening()), 0.0);
    }

    #[test]
    fn neptune_triton_capture_rate_and_regular_moon_clearing() {
        let host = sun_host();
        let neptune = planet_fixture(17.15, 3.88, 30.07, Population::Cold);
        let n_world = derive(1, &neptune, &host);
        let kuiper = vec![belt_fixture(30.0, 50.0, 0.01, BeltKind::Main, Composition::Icy)];
        let n = 1000;
        let mut tritons = 0usize;
        let mut surviving_tritons = 0usize;
        for seed in 0..n {
            let ms = moons_for(seed, &neptune, &n_world, &host, &kuiper);
            assert_eq!(ms.formed.len(), ms.moons.len() + ms.lost_moons as usize, "moon accounting mismatch");
            let has_triton = ms.formed.contains(&"captured retrograde");
            if has_triton {
                tritons += 1;
                assert!(ms.moons.iter().all(|m| m.origin != "regular"), "Triton capture must clear regular moons");
                assert!(ms.lost_moons > 0, "cleared regular moons should be counted in lost_moons");
                if ms.moons.iter().any(|m| m.origin == "captured retrograde") {
                    surviving_tritons += 1;
                }
            }
        }
        let rate = tritons as f64 / n as f64;
        assert!((0.18..=0.35).contains(&rate), "Neptune Triton capture rate {rate:.3} outside 0.18..0.35");
        assert!(surviving_tritons > tritons / 2, "expected most captured Tritons to survive migration ({surviving_tritons}/{tritons})");
    }

    #[test]
    fn mars_next_to_belt_captures_more_small_moons_than_beltless_venus() {
        let host = sun_host();
        let mars = planet_fixture(0.107, 0.532, 1.524, Population::Small);
        let venus = planet_fixture(0.815, 0.949, 0.723, Population::Small);
        let m_world = derive(1, &mars, &host);
        let v_world = derive(1, &venus, &host);
        let asteroid_belt = vec![belt_fixture(2.1, 3.3, 4e-4, BeltKind::Warm, Composition::Rocky)];
        let n = 1000;
        let mut mars_captured = 0usize;
        let mut mars_surviving = 0usize;
        for s in 0..n {
            let ms = moons_for(s, &mars, &m_world, &host, &asteroid_belt);
            assert_eq!(ms.formed.len(), ms.moons.len() + ms.lost_moons as usize);
            let formed_cap = ms.formed.iter().filter(|&&o| o == "captured").count();
            assert!(formed_cap <= MAX_SMALL_CAPTURED as usize, "small capture cap exceeded: {formed_cap}");
            mars_captured += formed_cap;
            for m in ms.moons.iter().filter(|m| m.origin == "captured") {
                mars_surviving += 1;
                assert_eq!(m.composition, "rocky", "inner-system small capture should be rocky");
                let ratio = m.mass_earth / mars.mass_earth;
                assert!((0.99e-9..=1.01e-7).contains(&ratio), "small capture mass ratio {ratio:e} out of bounds");
            }
        }
        let venus_captured: usize = (0..n).map(|s| moons_for(s, &venus, &v_world, &host, &[]).formed.iter().filter(|&&o| o == "captured").count()).sum();
        let mars_mean = mars_captured as f64 / n as f64;
        let venus_mean = venus_captured as f64 / n as f64;
        assert!(mars_mean > 0.8, "Mars mean captured moons {mars_mean:.2} too low");
        assert!(mars_surviving > 0, "expected surviving small captured moons around Mars");
        assert!(venus_mean < 0.1, "beltless Venus mean captured moons {venus_mean:.3} too high");
        assert!(mars_mean > 10.0 * venus_mean, "Mars ({mars_mean:.2}) should greatly exceed beltless Venus ({venus_mean:.3})");

        // Beyond the snow line, small captured moons are icy.
        let cold_rock = planet_fixture(0.5, 0.8, 10.0, Population::Small);
        let cr_world = derive(1, &cold_rock, &host);
        let outer_belt = vec![belt_fixture(8.0, 15.0, 0.01, BeltKind::Main, Composition::Icy)];
        let icy_surviving: usize = (0..200)
            .flat_map(|s| moons_for(s, &cold_rock, &cr_world, &host, &outer_belt).moons)
            .filter(|m| m.origin == "captured")
            .inspect(|m| assert_eq!(m.composition, "icy"))
            .count();
        assert!(icy_surviving > 0, "expected icy small captures beyond snow line");
    }
}
