//! Phase 5c.3: infrared excesses and asteroid belts of Sun-like stars within 25 pc (seeds 42–49).

use crate::hosts::systems;
use gx_galaxy::stellar::{Kind, StellarGrid};
use gx_system::belts::{BeltKind, GAME_BELT_EARTH};
use gx_system::outer::system_bodies;
use libm::{exp, pow};
use serde_json::{Value, json};

fn planck_ratio(wavelength_um: f64, temperature: f64) -> f64 {
    let x = 14387.77 / (wavelength_um * temperature);
    if x > 700.0 { 0.0 } else { 1.0 / ((exp(x) - 1.0) * pow(temperature, 4.0)) }
}

/// Disc / photosphere flux density of a whole system at one wavelength (blackbody dust and stars).
fn excess(stars: &[gx_galaxy::stellar::Star], bodies: &gx_system::outer::SystemBodies, wavelength: f64, only: Option<BeltKind>) -> f64 {
    let photosphere: f64 = stars.iter().filter_map(|s| Some(s.luminosity? * planck_ratio(wavelength, s.temperature?))).sum();
    if photosphere <= 0.0 {
        return 0.0;
    }
    let mut disc = 0.0;
    for entry in &bodies.hosts {
        let luminosity: f64 = entry.host.iter().map(|&c| stars[c as usize].luminosity.unwrap_or(0.0)).sum();
        for b in entry.belts.iter().filter(|b| only.is_none_or(|k| b.kind == k)) {
            if let Some(t) = b.temperature_k {
                disc += b.fractional_luminosity * luminosity * planck_ratio(wavelength, t);
            }
        }
    }
    disc / photosphere
}

pub fn report() -> Value {
    let grid = StellarGrid::get();
    let (mut n, mut ex24, mut ex70, mut warm24, mut game, mut warm_game, mut warm_any, mut planet_systems, mut game_in_planet_systems) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    for seed in 42..50 {
        for sys in systems(seed, 25.0) {
            if !matches!(sys.stars[0].kind, Kind::F | Kind::G | Kind::K) || sys.members[0].age_gyr < 0.3 {
                continue;
            }
            let bodies = system_bodies(seed, &sys.members, &sys.stars, grid, None);
            n += 1.0;
            // Spitzer MIPS: 24 µm excesses above about 10% of the photosphere, 70 µm above about 50%
            // (approximate thresholds of Trilling et al. 2008).
            ex24 += f64::from(excess(&sys.stars, &bodies, 24.0, None) >= 0.10);
            ex70 += f64::from(excess(&sys.stars, &bodies, 70.0, None) >= 0.5);
            warm24 += f64::from(excess(&sys.stars, &bodies, 24.0, Some(BeltKind::Warm)) >= 0.10);
            let belts: Vec<_> = bodies.hosts.iter().flat_map(|h| h.belts.iter()).collect();
            let has_game = belts.iter().any(|b| b.mass_earth >= GAME_BELT_EARTH);
            game += f64::from(has_game);
            warm_any += f64::from(belts.iter().any(|b| b.kind == BeltKind::Warm));
            warm_game += f64::from(belts.iter().any(|b| b.kind == BeltKind::Warm && b.mass_earth >= GAME_BELT_EARTH));
            if bodies.hosts.iter().any(|h| !h.planets.is_empty()) {
                planet_systems += 1.0;
                game_in_planet_systems += f64::from(has_game);
            }
        }
    }
    json!({
        "model_version": gx_galaxy::model::MODEL_VERSION,
        "sun_like_systems_over_0_3_gyr": n,
        "excess_24um": ex24 / n,
        "excess_70um": ex70 / n,
        "excess_24um_from_warm_belts": warm24 / n,
        "with_a_warm_belt": warm_any / n,
        "with_a_warm_asteroid_belt": warm_game / n,
        "with_an_asteroid_belt": game / n,
        "planet_systems_with_an_asteroid_belt": game_in_planet_systems / planet_systems,
        "targets": {"excess_24um": "0.042 (+0.020, −0.011), Trilling et al. 2008", "excess_70um": "0.164 (+0.028, −0.029), Trilling et al. 2008"},
    })
}

/// Phase 5c.6 stage 2: radial-velocity-like giants around F, G and K stars within 25 pc (seeds
/// 42–49): eccentricities (against Kipping 2013) and how many systems scattered.
pub fn giants_report() -> Value {
    use gx_system::planets::Population;
    let grid = StellarGrid::get();
    let (mut eccentricities, mut hosts, mut scattered, mut ejections, mut hem, mut hot_jupiters) = (Vec::new(), 0.0, 0.0, 0.0, 0.0, 0.0);
    let mut multi_giant_hosts = 0.0;
    for seed in 42..50 {
        for sys in systems(seed, 25.0) {
            if sys.members[0].initial_mass < 0.075 {
                continue;
            }
            let bodies = system_bodies(seed, &sys.members, &sys.stars, grid, None);
            for (birth, star) in sys.members.iter().zip(&sys.stars) {
                if !matches!(star.kind, Kind::F | Kind::G | Kind::K) {
                    continue;
                }
                let Some(entry) = bodies.get(&[birth.component]) else { continue };
                hosts += 1.0;
                let giants: Vec<_> = entry.planets.iter().filter(|p| p.population == Population::Giant).collect();
                multi_giant_hosts += f64::from(giants.len() >= 2 || !entry.scatters.is_empty());
                scattered += f64::from(!entry.scatters.is_empty());
                ejections += entry.scatters.iter().filter(|s| s.ejected_mass_earth.is_some()).count() as f64;
                hem += entry.scatters.iter().filter(|s| s.hot_jupiter).count() as f64;
                for p in &giants {
                    let msini = p.minimum_mass_earth();
                    if p.period_days < 10.0 && msini > 95.0 {
                        hot_jupiters += 1.0;
                    }
                    if p.period_days > 10.0 && (0.1..5.0).contains(&p.semimajor_au) && (95.0..4130.0).contains(&msini) {
                        eccentricities.push(p.eccentricity);
                    }
                }
            }
        }
    }
    eccentricities.sort_by(f64::total_cmp);
    let n = eccentricities.len() as f64;
    let share = |f: &dyn Fn(f64) -> bool| eccentricities.iter().filter(|&&e| f(e)).count() as f64 / n;
    json!({
        "fgk_hosts": hosts,
        "rv_giants": n,
        "eccentricity": {"mean": eccentricities.iter().sum::<f64>() / n, "median": eccentricities.get(eccentricities.len() / 2),
                         "below_0_1": share(&|e| e < 0.1), "above_0_3": share(&|e| e > 0.3), "above_0_5": share(&|e| e > 0.5)},
        "hosts_with_a_giant_instability": scattered / hosts,
        "share_of_multi_giant_hosts_that_scattered": scattered / multi_giant_hosts.max(1.0),
        "ejected_planets_per_fgk_host": ejections / hosts,
        "hot_jupiters_from_scattering_per_fgk_host": hem / hosts,
        "hot_jupiters_per_fgk_host": hot_jupiters / hosts,
        "kipping_2013_beta_0_867_3_03": {"mean": 0.2225, "note": "medians and tail shares computed alongside in the spec"},
    })
}
