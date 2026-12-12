//! Outer-system and gameplay rows (Python `outer_benchmark.py`; seeds 42–49, 25 pc).

use crate::hosts::systems;
use crate::score::{Estimate, Row, jackknife};
use gx_core::Rng;
use gx_galaxy::Birth;
use gx_galaxy::model::SUN;
use gx_galaxy::stellar::{Kind, Star, StellarGrid};
use gx_system::belts::{BeltKind, DEFAULT_SCENARIO, GAME_BELT_EARTH, build_belt, snow_line_au};
use gx_system::outer::{SystemBodies, draw_projected_separation, projection_factor, system_bodies};
use gx_system::planets::{EARTH_PER_JUPITER, EARTH_PER_SUN, Population, evolved_kind};
use libm::{erf, exp, log10, pow, sqrt};
use serde_json::Value;

const KUIPER_BELT_EARTH: f64 = 0.020;
const Q_BREAK: f64 = 1.7e-4;

fn fgk(kind: Kind) -> bool {
    matches!(kind, Kind::F | Kind::G | Kind::K)
}

struct Sys {
    members: Vec<Birth>,
    stars: Vec<Star>,
    bodies: SystemBodies,
    distance_pc: f64,
    projected_au: Vec<f64>,
}

impl Sys {
    fn widening(&self, components: &[u8]) -> f64 {
        let initial: f64 = components.iter().map(|&c| self.members[c as usize].initial_mass).sum();
        let current: f64 = components
            .iter()
            .map(|&c| {
                let (b, s) = (&self.members[c as usize], &self.stars[c as usize]);
                if evolved_kind(s.kind) { s.mass } else { b.initial_mass }
            })
            .sum();
        initial / current.max(1e-6)
    }

    fn has_planets(&self) -> bool {
        self.bodies.hosts.iter().any(|h| !h.planets.is_empty())
    }

    /// (game belt, outer object, belt plus a separate outer object)
    fn gameplay(&self) -> (bool, bool, bool) {
        let (mut belts, mut outer_belts, mut outer_planets) = (0usize, Vec::new(), 0usize);
        let mut belt_ids = Vec::new();
        for entry in &self.bodies.hosts {
            let mass: f64 = entry.host.iter().map(|&c| self.members[c as usize].initial_mass).sum();
            let snow = snow_line_au(mass);
            let widening = self.widening(&entry.host);
            for (i, b) in entry.belts.iter().enumerate() {
                if b.mass_earth >= GAME_BELT_EARTH {
                    belts += 1;
                    belt_ids.push((entry.host.clone(), i));
                    if b.radius_au() / widening > snow {
                        outer_belts.push((entry.host.clone(), i));
                    }
                }
            }
            outer_planets += entry.planets.iter().filter(|p| p.semimajor_au / widening > snow).count();
        }
        let outer = outer_planets + outer_belts.len();
        // A belt plus some other outer object (a planet, or a different outer belt).
        let joint = belt_ids.iter().any(|b| outer_planets > 0 || outer_belts.iter().any(|o| o != b));
        (belts > 0, outer > 0, joint)
    }

    fn flux_ratio(&self) -> (f64, Vec<(f64, f64)>) {
        let mut stars = 0.0;
        for s in &self.stars {
            if let (Some(l), Some(t)) = (s.luminosity, s.temperature) {
                stars += l * planck_ratio(100.0, t);
            }
        }
        if stars <= 0.0 {
            return (0.0, vec![]);
        }
        let mut discs = 0.0;
        let mut belts = Vec::new();
        for entry in &self.bodies.hosts {
            let luminosity: f64 = entry.host.iter().map(|&c| self.stars[c as usize].luminosity.unwrap_or(0.0)).sum();
            for b in &entry.belts {
                if let Some(t) = b.temperature_k
                    && b.fractional_luminosity != 0.0
                {
                    let flux = b.fractional_luminosity * luminosity * planck_ratio(100.0, t);
                    discs += flux;
                    belts.push((luminosity, b.radius_au()));
                }
            }
        }
        (discs / stars, belts)
    }
}

fn planck_ratio(wavelength_um: f64, temperature: f64) -> f64 {
    let x = 14387.77 / (wavelength_um * temperature);
    if x > 700.0 { 0.0 } else { 1.0 / ((exp(x) - 1.0) * pow(temperature, 4.0)) }
}

fn detection_probability(ratio: f64, photosphere: f64, sigma: f64) -> f64 {
    if sigma <= 0.0 {
        return 0.0;
    }
    0.5 * (1.0 + erf((ratio * photosphere / sigma - 3.0) / std::f64::consts::SQRT_2))
}

fn photosphere_mjy(star: &Star, distance_pc: f64) -> f64 {
    let (Some(_), Some(t), Some(radius)) = (star.luminosity, star.temperature, star.radius()) else {
        return 0.0;
    };
    let radius_m = radius * 6.957e8;
    let nu = 2.99792458e8 / 100e-6;
    let x = 6.62607015e-34 * nu / (1.380649e-23 * t);
    let b_nu = 2.0 * 6.62607015e-34 * nu * nu * nu / (2.99792458e8 * 2.99792458e8) / (exp(x) - 1.0);
    std::f64::consts::PI * b_nu * pow(radius_m / (distance_pc * 3.0857e16), 2.0) / 1e-29
}

fn q_density(low: f64, high: f64, mass: f64) -> f64 {
    let integral = |a: f64, b: f64, k: f64| (pow(b, k) - pow(a, k)) / (k * libm::log(10.0));
    let (lo, hi) = (low / (mass * EARTH_PER_SUN), high / (mass * EARTH_PER_SUN));
    let mut total = 0.0;
    for (a, b, k) in [(lo, hi.min(Q_BREAK), 0.6), (lo.max(Q_BREAK), hi, -0.93)] {
        if b > a {
            total += integral(a / Q_BREAK, b / Q_BREAK, k);
        }
    }
    total
}

#[derive(Default)]
struct Seed {
    cassan: (f64, f64),
    poleski: (f64, f64),
    seam: (f64, f64, f64, f64), // above, below, expected above, expected below
    shine: (f64, f64),
    gpies: (f64, f64),
    circumbinary: (f64, f64),
    debris_sum: [Vec<f64>; 3],  // per DEBRIS target, Σ detection probability over this seed's F/G/K pool
    debris_pool: [f64; 3],
    debris_m: (f64, f64),
    binary_middle: (f64, f64),
    white_dwarfs: (f64, f64),
    game_belt: (f64, f64),
    outer: (f64, f64),
    belt_and_outer: (f64, f64),
}

pub fn rows(seeds: std::ops::Range<u64>) -> Vec<Row> {
    let grid = StellarGrid::get();
    let python_seeds = 8;
    let debris: Value = serde_json::from_str(include_str!("../../../data/debris_reference.json")).unwrap();
    let targets: Vec<(usize, f64, f64, bool)> = debris["stars"]
        .as_array()
        .unwrap()
        .iter()
        .map(|t| {
            let f = |k: &str| t[k].as_f64().unwrap();
            let class = "FGK".find(t["class"].as_str().unwrap()).unwrap();
            let sigma = sqrt(f("sigma_f100") * f("sigma_f100") + f("sigma_s100") * f("sigma_s100"));
            (class, sigma, f("s100"), (f("f100") - f("s100")) / sigma > 3.0)
        })
        .collect();
    let k_sigmas: Vec<f64> = targets.iter().filter(|t| t.0 == 2).map(|t| t.1).collect();
    let class_noise: [Vec<f64>; 3] = [0, 1, 2].map(|k| targets.iter().filter(|t| t.0 == k).map(|t| t.1 / t.2).collect());
    let mut per_seed = Vec::new();
    for seed in seeds {
        let mut s = Seed::default();
        let mut rng = Rng::keyed(seed, b"benchmark projections", &[]);
        let all: Vec<Sys> = systems(seed, 25.0)
            .into_iter()
            .filter(|sys| sys.members[0].initial_mass >= 0.075)
            .map(|sys| {
                let bodies = system_bodies(seed, &sys.members, &sys.stars, grid, None);
                let projected_au = sys.members[1..].iter().map(|m| m.orbit.as_ref().unwrap().semimajor_au * projection_factor(rng.random(), rng.random())).collect();
                Sys { distance_pc: sys.members[0].distance_to(SUN), members: sys.members, stars: sys.stars, bodies, projected_au }
            })
            .collect();
        let mut m_primaries: Vec<&Sys> = Vec::new();
        for sys in &all {
            for (birth, star) in sys.members.iter().zip(&sys.stars) {
                let entry = sys.bodies.get(&[birth.component]).unwrap();
                if (0.14..1.0).contains(&birth.initial_mass) && matches!(star.kind, Kind::M | Kind::K | Kind::G | Kind::F) {
                    s.cassan.1 += 1.0;
                    s.cassan.0 += entry.planets.iter().filter(|p| (0.3 * EARTH_PER_JUPITER..10.0 * EARTH_PER_JUPITER).contains(&p.mass_earth) && (0.5..10.0).contains(&p.semimajor_au)).count() as f64;
                    s.poleski.1 += 1.0;
                    for p in &entry.planets {
                        let q = p.mass_earth / (birth.initial_mass * EARTH_PER_SUN);
                        let sep = draw_projected_separation(&mut rng, p.semimajor_au, birth.initial_mass);
                        if 2.0 < sep && sep < 6.0 && 1e-4 < q && q < 0.033 {
                            s.poleski.0 += 1.0;
                        }
                        if (0.5..10.0).contains(&p.semimajor_au) {
                            if (20.0..30.0).contains(&p.mass_earth) {
                                s.seam.1 += 1.0;
                            } else if (30.0..45.0).contains(&p.mass_earth) {
                                s.seam.0 += 1.0;
                            }
                        }
                    }
                    s.seam.2 += q_density(30.0, 45.0, birth.initial_mass);
                    s.seam.3 += q_density(20.0, 30.0, birth.initial_mass);
                }
                let imaging = |lo: f64, hi: f64| entry.planets.iter().any(|p| (2.0 * EARTH_PER_JUPITER..13.0 * EARTH_PER_JUPITER).contains(&p.mass_earth) && (lo..hi).contains(&p.semimajor_au));
                if fgk(star.kind) {
                    s.shine.1 += 1.0;
                    s.shine.0 += f64::from(imaging(10.0, 100.0));
                }
                if birth.initial_mass < 1.5 && (fgk(star.kind) || star.kind == Kind::M) {
                    s.gpies.1 += 1.0;
                    s.gpies.0 += f64::from(imaging(3.0, 100.0));
                }
                if star.kind == Kind::WhiteDwarf {
                    s.white_dwarfs.1 += 1.0;
                    s.white_dwarfs.0 += f64::from(!entry.belts.is_empty() || !entry.planets.is_empty());
                }
            }
            let primary = sys.stars[0].kind;
            // Close pairs led by the primary (in A + (B, C) systems stars A and B are not a pair).
            if let Some(pair) = sys.bodies.get(&[0, 1])
                && sys.members[1].orbit.as_ref().unwrap().period_days < 100.0
                && (fgk(primary) || primary == Kind::M)
            {
                s.circumbinary.1 += 1.0;
                s.circumbinary.0 += f64::from(pair.planets.iter().any(|p| (6.0..10.0).contains(&p.radius_earth) && p.period_days < 300.0));
            }
            let (ratio, _) = sys.flux_ratio();
            if let Some(class) = ["F", "G", "K"].iter().position(|k| Kind::from_name(k) == Some(primary)) {
                s.debris_pool[class] += 1.0;
                if s.debris_sum[class].is_empty() {
                    s.debris_sum[class] = vec![0.0; targets.len()];
                }
                for (i, t) in targets.iter().enumerate() {
                    if t.0 == class {
                        s.debris_sum[class][i] += detection_probability(ratio, t.2, t.1);
                    }
                }
                if sys.members.len() >= 2 && (25.0..135.0).contains(&sys.projected_au[0]) {
                    let noise = &class_noise[class];
                    s.binary_middle.1 += 1.0;
                    s.binary_middle.0 += noise.iter().map(|n| detection_probability(ratio, 1.0, *n)).sum::<f64>() / noise.len() as f64;
                }
            }
            if primary == Kind::M {
                m_primaries.push(sys);
            }
            if sys.has_planets() {
                let (belt, outer, joint) = sys.gameplay();
                for (pair, hit) in [(&mut s.game_belt, belt), (&mut s.outer, outer), (&mut s.belt_and_outer, joint)] {
                    pair.1 += 1.0;
                    pair.0 += f64::from(hit);
                }
            }
        }
        m_primaries.sort_by(|a, b| a.distance_pc.total_cmp(&b.distance_pc));
        for sys in m_primaries.iter().take(94) {
            let photosphere: f64 = sys.stars.iter().map(|st| photosphere_mjy(st, sys.distance_pc.max(0.5))).sum();
            let (ratio, _) = sys.flux_ratio();
            s.debris_m.1 += 1.0;
            s.debris_m.0 += k_sigmas.iter().map(|sigma| detection_probability(ratio, photosphere, *sigma)).sum::<f64>() / k_sigmas.len() as f64;
        }
        per_seed.push(s);
    }
    let ratio = |f: fn(&Seed) -> (f64, f64)| Estimate::Ratio(per_seed.iter().map(f).collect());
    let seam = jackknife(&per_seed, |sub| {
        let sum = |f: fn(&Seed) -> f64| sub.iter().map(|s| f(s)).sum::<f64>();
        let (above, below) = (sum(|s| s.seam.0), sum(|s| s.seam.1));
        (below > 0.0).then(|| (above / below) / (sum(|s| s.seam.2) / sum(|s| s.seam.3)))
    });
    let debris_total = jackknife(&per_seed, |sub| {
        let mut expected = 0.0;
        for (i, t) in targets.iter().enumerate() {
            let pool: f64 = sub.iter().map(|s| s.debris_pool[t.0]).sum();
            let sum: f64 = sub.iter().map(|s| s.debris_sum[t.0].get(i).copied().unwrap_or(0.0)).sum();
            expected += sum / pool;
        }
        Some(expected / targets.len() as f64)
    });
    // Kuiper belt percentile among isolated Sun-like belts at 4.6 Gyr (seed-independent draws).
    let (kuiper, kuiper_n) = kuiper_percentile();
    vec![
        Row::new("outer_cassan_jupiters", "Giants of 0.3–10 Jupiter masses at 0.5–10 au, per star", ratio(|s| s.cassan), python_seeds),
        Row::new("outer_poleski", "Wide-orbit planets, 2–6 Einstein radii, per star", ratio(|s| s.poleski), python_seeds),
        Row::new("outer_seam_ratio", "Planets just above vs below 30 M⊕, relative to Suzuki's law", seam, python_seeds),
        Row::new("outer_shine", "F, G, K stars with a 2–13 Jupiter-mass planet at 10–100 au", ratio(|s| s.shine), python_seeds),
        Row::new("outer_gpies", "Stars below 1.5 M☉ with a 2–13 Jupiter-mass planet at 3–100 au", ratio(|s| s.gpies), python_seeds),
        Row::new("outer_circumbinary", "Binaries under 100 days with a 6–10 R⊕ circumbinary planet", ratio(|s| s.circumbinary), python_seeds),
        Row::new("outer_debris_total", "DEBRIS F, G, K stars with a 100 µm excess", debris_total, python_seeds),
        Row::new("outer_debris_m", "Nearest M dwarfs with a 100 µm excess", ratio(|s| s.debris_m), python_seeds),
        Row::new("outer_binary_middle", "Binaries 25–135 au apart with a detectable disc", ratio(|s| s.binary_middle), python_seeds),
        Row::new("outer_white_dwarf_reservoir", "White dwarfs keeping a belt or planet", ratio(|s| s.white_dwarfs), python_seeds),
        Row::new(
            "outer_kuiper_percentile",
            "Kuiper belt's place among isolated Sun-like belts",
            Estimate::Value(kuiper, sqrt(2.0 * kuiper * (1.0 - kuiper) / kuiper_n)),
            1,
        ),
        Row::new("gameplay_game_belt", "Planet systems with an asteroid belt of any kind", ratio(|s| s.game_belt), python_seeds),
        Row::new("gameplay_outer", "Planet systems with a planet or belt beyond the snow line", ratio(|s| s.outer), python_seeds),
        Row::new("gameplay_belt_and_outer", "Planet systems with a belt and a separate outer object", ratio(|s| s.belt_and_outer), python_seeds),
    ]
}

/// Share of isolated 1 M☉ belts at 30–50 au (4.6 Gyr) lighter than the Kuiper belt, and the sample size.
fn kuiper_percentile() -> (f64, f64) {
    let mut rng = Rng::keyed(0, b"solar percentiles", &[]);
    let (mut below, mut n) = (0.0, 0.0);
    for _ in 0..100_000 {
        let u = rng.random();
        let radius = libm::pow(1.0 + u * (libm::pow(1000.0, -0.7) - 1.0), 1.0 / -0.7);
        let g = rng.gauss(0.0, 1.0);
        if !(30.0..50.0).contains(&radius) {
            continue;
        }
        let mass = DEFAULT_SCENARIO.m_mid() * pow(10.0, 1.14 * g);
        let belt = build_belt(vec![0], BeltKind::Main, 0.75 * radius, 1.25 * radius, mass, 1.0, 1.0, 4600.0, &DEFAULT_SCENARIO, 2.7, 1.0, &mut rng, 1.0);
        n += 1.0;
        below += f64::from(belt.mass_earth < KUIPER_BELT_EARTH);
    }
    let _ = (log10(1.0), Population::Small);
    (below / n, n)
}
