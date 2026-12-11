//! World and moon rows (Python `world_benchmark.py`; seeds 42–45, 25 pc).

use crate::hosts::systems;
use crate::score::{Estimate, Row, jackknife};
use gx_galaxy::stellar::{Kind, StellarGrid};
use gx_system::moons::system_worlds;
use gx_system::outer::system_bodies;
use gx_system::planets::Population;
use gx_system::worlds::{EARTH_KG, EARTH_M, G, habitable_zone, shoreline_probability};
use libm::{pow, sqrt};

fn k13_limit(name: &str, temperature: f64) -> f64 {
    let (s0, a, b, c, d) = match name {
        "recent_venus" => (1.7753, 1.4316e-4, 2.9875e-9, -7.5702e-12, -1.1635e-15),
        "moist_greenhouse" => (1.0140, 8.1774e-5, 1.7063e-9, -4.3241e-12, -6.6462e-16),
        "maximum_greenhouse" => (0.3438, 5.8942e-5, 1.6558e-9, -3.0045e-12, -5.2983e-16),
        _ => (0.3179, 5.4513e-5, 1.5313e-9, -2.7786e-12, -4.8997e-16),
    };
    let t = temperature.clamp(2600.0, 7200.0) - 5780.0;
    s0 + a * t + b * t * t + c * t * t * t + d * pow(t, 4.0)
}

#[derive(Default)]
struct Seed {
    bryson: (f64, f64),
    dc: (f64, f64),
    rocky_small: (f64, f64),
    rocky_large: (f64, f64),
    envelopes: Vec<f64>,
    galilean: (f64, f64),
    rings: (f64, f64),
}

/// Planets on the observed side of the 3D cosmic shoreline (11 fixtures; Python's calibration).
fn shoreline_fixtures() -> f64 {
    let fixtures: [(f64, f64, f64, f64, bool); 11] = [
        (2.37, 1.286, 73.7, 0.0029, false),
        (1.84, 1.19, 19.3, 0.00438, false),
        (1.374, 1.116, 4.153, 0.000553, false),
        (1.308, 1.097, 2.214, 0.000553, false),
        (0.633, 0.699, 576.0, 0.029, false),
        (8.8, 1.95, 2390.0, 0.57, true),
        (0.0553, 0.383, 6.67, 1.0, false),
        (0.815, 0.949, 1.91, 1.0, true),
        (1.0, 1.0, 1.0, 1.0, true),
        (0.0123, 0.273, 1.0, 1.0, false),
        (0.107, 0.532, 0.43, 1.0, true),
    ];
    fixtures
        .iter()
        .filter(|(m, r, f, l, has)| {
            let escape = sqrt(2.0 * G * m * EARTH_KG / (r * EARTH_M)) / 1000.0;
            (shoreline_probability(*f, escape, *l) >= 0.5) == *has
        })
        .count() as f64
}

pub fn rows(seeds: std::ops::Range<u64>) -> Vec<Row> {
    let grid = StellarGrid::get();
    let python_seeds = 4;
    let mut per_seed = Vec::new();
    for seed in seeds {
        let mut s = Seed::default();
        for sys in systems(seed, 25.0) {
            if sys.members[0].initial_mass < 0.075 {
                continue;
            }
            let bodies = system_bodies(seed, &sys.members, &sys.stars, grid, None);
            let worlds = system_worlds(seed, &sys.members, &sys.stars, &bodies);
            for (birth, star) in sys.members.iter().zip(&sys.stars) {
                let own = worlds.iter().find(|(h, _)| h == &[birth.component]).map(|(_, rows)| rows.as_slice()).unwrap_or(&[]);
                let t = star.temperature.unwrap_or(0.0);
                if matches!(star.kind, Kind::F | Kind::G | Kind::K) && (4800.0..=6300.0).contains(&t) {
                    s.bryson.1 += 1.0;
                    s.bryson.0 += own.iter().filter(|r| (0.5..=1.5).contains(&r.planet.radius_earth) && habitable_zone(r.world.flux_earth, Some(t)) == "conservative").count() as f64;
                }
                if star.kind == Kind::M && t != 0.0 && t < 4000.0 {
                    s.dc.1 += 1.0;
                    s.dc.0 += own
                        .iter()
                        .filter(|r| (1.0..=1.5).contains(&r.planet.radius_earth) && (k13_limit("maximum_greenhouse", t)..=k13_limit("moist_greenhouse", t)).contains(&r.world.flux_earth))
                        .count() as f64;
                }
            }
            for (_, rows) in &worlds {
                for r in rows {
                    let (p, w, m) = (&r.planet, &r.world, &r.moons);
                    let rocky = matches!(w.bulk, "Earth-like rock" | "iron-rich rock");
                    if p.population != Population::Giant {
                        if (1.0..1.5).contains(&p.radius_earth) {
                            s.rocky_small.1 += 1.0;
                            s.rocky_small.0 += f64::from(rocky);
                        }
                        if (1.75..3.0).contains(&p.radius_earth) {
                            s.rocky_large.1 += 1.0;
                            s.rocky_large.0 += f64::from(rocky);
                        }
                    }
                    if w.bulk == "gas dwarf"
                        && let Some(f) = w.envelope_fraction.filter(|f| *f != 0.0)
                    {
                        s.envelopes.push(f);
                    }
                    if (0.1..=1.0).contains(&p.semimajor_au) && p.radius_earth > 2.0 {
                        let regular: f64 = m.moons.iter().filter(|x| x.origin == "regular").map(|x| x.mass_earth).sum();
                        s.galilean.1 += 1.0;
                        s.galilean.0 += f64::from(regular >= 1e-4 * p.mass_earth);
                    }
                    if matches!(w.bulk, "gas giant" | "sub-Saturn") && p.period_days < 50.0 {
                        s.rings.1 += 1.0;
                        s.rings.0 += f64::from(m.ring_outer_rp.is_some_and(|r| r > 2.0));
                    }
                }
            }
        }
        per_seed.push(s);
    }
    let ratio = |f: fn(&Seed) -> (f64, f64)| Estimate::Ratio(per_seed.iter().map(f).collect());
    let envelope = jackknife(&per_seed, |sub| {
        let mut all: Vec<f64> = sub.iter().flat_map(|s| s.envelopes.iter().copied()).collect();
        all.sort_by(f64::total_cmp);
        let n = all.len();
        (n > 0).then(|| if n % 2 == 1 { all[n / 2] } else { 0.5 * (all[n / 2 - 1] + all[n / 2]) })
    });
    vec![
        Row::new("world_bryson", "Rocky planets 0.5–1.5 R⊕ in the conservative zone per Sun-like star", ratio(|s| s.bryson), python_seeds),
        Row::new("world_dc_conservative", "1–1.5 R⊕ planets per M dwarf, moist to maximum greenhouse", ratio(|s| s.dc), python_seeds),
        Row::new("world_rocky_small", "Planets of 1–1.5 R⊕ that come out rocky", ratio(|s| s.rocky_small), python_seeds),
        Row::new("world_rocky_large", "Planets of 1.75–3 R⊕ that come out rocky", ratio(|s| s.rocky_large), python_seeds),
        Row::new("world_envelope_median", "Median hydrogen envelope of gas dwarfs", envelope, python_seeds),
        Row::new("world_galilean", "Planets above 2 R⊕ at 0.1–1 au keeping Galilean-like moons", ratio(|s| s.galilean), python_seeds),
        Row::new("world_rings", "Giants inside 50 days with rings beyond 2 planet radii", ratio(|s| s.rings), python_seeds),
        Row::new("world_shoreline_fixtures", "Planets on the observed side of the 3D cosmic shoreline", Estimate::Value(shoreline_fixtures(), 0.0), 1),
    ]
}
