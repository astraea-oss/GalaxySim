//! Planet rows (Python `planet_benchmark.py`; seeds 42–53, 25 pc).

use crate::hosts::systems;
use crate::score::{Estimate, Row, jackknife};
use gx_galaxy::stellar::{Kind, StellarGrid};
use gx_system::planets::{EARTH_PER_JUPITER, Planet, Population, companion_suppression, mutual_hill_spacing, planets_for_host, stability_limits};
use std::collections::HashMap;

fn fgk(kind: Kind) -> bool {
    matches!(kind, Kind::F | Kind::G | Kind::K)
}

#[derive(Default)]
struct Seed {
    hot_jupiters: (f64, f64),
    small_m: (f64, f64),
    giants_2_8: (f64, f64),
    giants_8_32: (f64, f64),
    habitable_m: (f64, f64),
    m_giants: (f64, f64),
    metallicity: HashMap<i64, (f64, f64)>,
    valley: [f64; 3],
    spacings: Vec<f64>,
    outer_larger: (f64, f64),
    suppressed: (f64, f64),
    violations: f64,
}

fn add(pair: &mut (f64, f64), hit: f64) {
    pair.0 += hit;
    pair.1 += 1.0;
}

pub fn rows(seeds: std::ops::Range<u64>) -> Vec<Row> {
    let grid = StellarGrid::get();
    let python_seeds = 12;
    let mut per_seed = Vec::new();
    for seed in seeds {
        let mut s = Seed::default();
        for system in systems(seed, 25.0) {
            for (birth, star) in system.members.iter().zip(&system.stars) {
                let planets: Vec<Planet> = planets_for_host(seed, birth, &system.members, star, Some(grid));
                let msini = |p: &Planet| p.minimum_mass_earth();
                let small = |p: &&Planet| p.population == Population::Small;
                let giant = |p: &&Planet| p.population == Population::Giant;
                if fgk(star.kind) {
                    add(&mut s.hot_jupiters, f64::from(planets.iter().any(|p| p.period_days < 10.0 && msini(p) > 0.3 * EARTH_PER_JUPITER)));
                    for p in planets.iter().filter(small).filter(|p| p.period_days < 100.0) {
                        for (i, (lo, hi)) in [(1.0, 1.5), (1.5, 2.0), (2.0, 3.0)].into_iter().enumerate() {
                            if lo <= p.radius_earth && p.radius_earth < hi {
                                s.valley[i] += 1.0 / libm::log(hi / lo);
                            }
                        }
                    }
                    let smalls: Vec<&Planet> = planets.iter().filter(small).collect();
                    for pair in smalls.windows(2) {
                        let (a, b) = (pair[0], pair[1]);
                        s.spacings.push(mutual_hill_spacing((a.mass_earth, a.semimajor_au), (b.mass_earth, b.semimajor_au), birth.initial_mass * 332946.0));
                        add(&mut s.outer_larger, f64::from(b.radius_earth > a.radius_earth));
                    }
                }
                if star.kind == Kind::M {
                    add(&mut s.small_m, 0.0);
                    s.small_m.0 += planets.iter().filter(small).filter(|p| 1.0 <= p.radius_earth && p.radius_earth < 4.0 && p.period_days < 200.0).count() as f64;
                    let l = star.luminosity.unwrap_or(0.0);
                    add(&mut s.habitable_m, 0.0);
                    s.habitable_m.0 += planets
                        .iter()
                        .filter(small)
                        .filter(|p| (1.0..2.0).contains(&p.radius_earth) && l != 0.0 && (0.36..=1.1).contains(&(l / (p.semimajor_au * p.semimajor_au))))
                        .count() as f64;
                    add(&mut s.m_giants, f64::from(planets.iter().any(|p| (10.0..100.0).contains(&p.period_days) && (100.0..=1000.0).contains(&msini(p)))));
                }
                if (0.8..1.5).contains(&birth.initial_mass) && fgk(star.kind) {
                    let count = |lo: f64, hi: f64| planets.iter().filter(giant).filter(|p| lo <= p.semimajor_au && p.semimajor_au < hi && msini(p) >= 30.0).count() as f64;
                    s.giants_2_8.0 += 100.0 * count(2.0, 8.0);
                    s.giants_2_8.1 += 1.0;
                    s.giants_8_32.0 += 100.0 * count(8.0, 32.0);
                    s.giants_8_32.1 += 1.0;
                    let bin = libm::rint(birth.feh / 0.2) as i64;
                    let entry = s.metallicity.entry(bin).or_default();
                    entry.0 += 1.0;
                    entry.1 += f64::from(planets.iter().filter(giant).any(|p| p.semimajor_au < 2.5 && msini(p) >= 95.0));
                }
                if birth.component == 0 && (0.8..1.2).contains(&birth.initial_mass) && fgk(star.kind) {
                    let limits = stability_limits(&system.members);
                    s.suppressed.0 += 1.0 - companion_suppression(&limits[0].1);
                    s.suppressed.1 += 1.0;
                }
                if !matches!(star.kind, Kind::Evolved | Kind::WhiteDwarf) {
                    let limit = stability_limits(&system.members)[birth.component as usize].0;
                    s.violations += planets.iter().filter(|p| p.semimajor_au * (1.0 + p.eccentricity) > limit).count() as f64;
                }
            }
        }
        per_seed.push(s);
    }
    let ratio = |f: fn(&Seed) -> (f64, f64)| Estimate::Ratio(per_seed.iter().map(f).collect());
    let slope = jackknife(&per_seed, |subset| {
        let mut bins: HashMap<i64, (f64, f64)> = HashMap::new();
        for s in subset {
            for (k, v) in &s.metallicity {
                let e = bins.entry(*k).or_default();
                e.0 += v.0;
                e.1 += v.1;
            }
        }
        // Python's bins need ≥ 150 hosts over 12 seeds; scale the floor with the seeds pooled.
        let floor = 150.0 * subset.len() as f64 / python_seeds as f64;
        let mut points: Vec<(f64, f64)> = bins
            .iter()
            .filter(|(_, (total, hits))| *total >= floor && *hits > 0.0)
            .map(|(k, (total, hits))| (*k as f64 * 0.2, libm::log10(hits / total)))
            .collect();
        points.sort_by(|a, b| a.0.total_cmp(&b.0));
        (points.len() >= 3).then(|| linear_slope(&points))
    });
    let valley = jackknife(&per_seed, |subset| {
        let sum = |i: usize| subset.iter().map(|s| s.valley[i]).sum::<f64>();
        Some(sum(1) / ((sum(0) + sum(2)) / 2.0))
    });
    let hill = jackknife(&per_seed, |subset| {
        let mut all: Vec<f64> = subset.iter().flat_map(|s| s.spacings.iter().copied()).collect();
        all.sort_by(f64::total_cmp);
        let n = all.len();
        Some(if n % 2 == 1 { all[n / 2] } else { 0.5 * (all[n / 2 - 1] + all[n / 2]) })
    });
    let violations: f64 = per_seed.iter().map(|s| s.violations).sum();
    vec![
        Row::new("planet_hot_jupiters", "Hot Jupiters around FGK stars", ratio(|s| s.hot_jupiters), python_seeds),
        Row::new("planet_small_per_m_dwarf", "Small planets (1–4 R⊕, P < 200 d) per M dwarf", ratio(|s| s.small_m), python_seeds),
        Row::new("planet_giants_2_8", "Giants per 100 Sun-like stars, 2–8 au", ratio(|s| s.giants_2_8), python_seeds),
        Row::new("planet_giants_8_32", "Giants per 100 Sun-like stars, 8–32 au", ratio(|s| s.giants_8_32), python_seeds),
        Row::new("planet_m_dwarf_habitable", "Habitable-zone planets of 1–2 R⊕ per M dwarf", ratio(|s| s.habitable_m), python_seeds),
        Row::new("planet_m_dwarf_giants", "M dwarfs with a giant at 10–100 d", ratio(|s| s.m_giants), python_seeds),
        Row::new("planet_giant_metallicity_slope", "Giant-host fraction vs [Fe/H] (log slope)", slope, python_seeds),
        Row::new("planet_radius_valley", "Occurrence at 1.5–2.0 R⊕ relative to neighbours", valley, python_seeds),
        Row::new("planet_hill_median", "Median spacing of adjacent small planets (mutual Hill radii)", hill, python_seeds),
        Row::new("planet_outer_larger", "Adjacent pairs where the outer planet is larger", ratio(|s| s.outer_larger), python_seeds),
        Row::new("planet_binary_suppression", "Sun-like primaries whose close planets a companion suppresses", ratio(|s| s.suppressed), python_seeds),
        Row::new("planet_stability_violations", "Planets beyond a binary's stability limit", Estimate::Value(violations, 0.0), python_seeds),
    ]
}

fn linear_slope(points: &[(f64, f64)]) -> f64 {
    let n = points.len() as f64;
    let mx = points.iter().map(|p| p.0).sum::<f64>() / n;
    let my = points.iter().map(|p| p.1).sum::<f64>() / n;
    points.iter().map(|(x, y)| (x - mx) * (y - my)).sum::<f64>() / points.iter().map(|(x, _)| (x - mx) * (x - mx)).sum::<f64>()
}
