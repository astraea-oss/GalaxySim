//! Phase 5b.0: which pairs interact, when and by which case (no generated value changes).

use gx_core::rng::{draw, key};
use gx_galaxy::binary::{circularised_au, core_mass, critical_mass_ratio, first_overflow, roche_lobe_fraction, SOLAR_RADII_PER_AU};
use gx_galaxy::model::{SUN, imf_cdf, initial_mass, IMF_EDGES};
use gx_galaxy::multiplicity::system_plan;
use gx_galaxy::stellar::{Kind, PHASE_GROUPS, RadiusHistory, StellarGrid};
use gx_galaxy::{group_systems, neighbourhood};
use serde_json::{Value, json};
use std::collections::BTreeMap;

const CASES: [&str; 4] = ["A (main sequence)", "B (gap or giant branch)", "C (core helium burning)", "C (AGB)"];

#[derive(Default)]
struct Tally {
    systems: f64,
    multiple: f64,
    by_case: [f64; 4],
    unstable: f64,
    /// Stars above the sample's lower mass (primaries and companions), and those in interacting pairs.
    stars: f64,
    interacting_stars: f64,
}

impl Tally {
    fn json(&self) -> Value {
        let share = |x: f64| x / self.systems;
        let interacting: f64 = self.by_case.iter().sum();
        json!({
            "systems": self.systems,
            "multiple": share(self.multiple),
            "interact": share(interacting),
            "by_case": CASES.iter().zip(self.by_case).map(|(c, n)| (c.to_string(), json!(share(n)))).collect::<BTreeMap<_, _>>(),
            "unstable": share(self.unstable),
            "main_sequence_share_of_interacting": self.by_case[0] / interacting.max(1.0),
            "per_star_interact": self.interacting_stars / self.stars,
        })
    }
}

/// Lifetime interaction of primaries drawn from the IMF between `low` and `high` M☉ at solar [Fe/H].
fn lifetime(low: f64, high: f64, samples: u64) -> Tally {
    let history = RadiusHistory::get();
    let (lo, hi, total) = (imf_cdf(low), imf_cdf(high), imf_cdf(IMF_EDGES[7]));
    let mut tally = Tally::default();
    let mut index = 0u64;
    while tally.systems < samples as f64 {
        index += 1;
        let k = key(42, b"binaries census", &[low.to_bits() as i64, index as i64]);
        let mass = initial_mass((lo + draw(&k, b"mass", 0) * (hi - lo)) / total);
        let Some(plan) = system_plan(mass, &k, index) else { continue };
        tally.systems += 1.0;
        let in_range: Vec<bool> = plan.masses.iter().map(|&m| m >= low).collect();
        tally.stars += in_range.iter().filter(|&&x| x).count() as f64;
        if plan.masses.len() < 2 {
            continue;
        }
        tally.multiple += 1.0;
        let (m1, m2) = (plan.masses[0], plan.masses[1]);
        if let Some((group, _, _)) = first_overflow(history, m1, 0.0, m2, circularised_au(&plan.orbits[0])) {
            tally.by_case[group] += 1.0;
            tally.interacting_stars += in_range[..2].iter().filter(|&&x| x).count() as f64;
            if m1 / m2 > critical_mass_ratio(m1, group, giant_core(m1, group)) {
                tally.unstable += 1.0;
            }
        }
    }
    tally
}

/// Core mass at the tip of a phase group (luminosity from the radius at a giant-branch temperature).
fn giant_core(mass: f64, group: usize) -> f64 {
    if group == 0 {
        return 0.0;
    }
    let span = RadiusHistory::get().span(mass, 0.0, group).unwrap();
    // L = R² (T/T☉)⁴ at 4000 K, a typical cool-giant temperature (provisional, for 5b.0 only).
    let luminosity = span.max_radius * span.max_radius * libm::pow(4000.0 / 5772.0, 4.0);
    core_mass(mass, luminosity, group)
}

/// Systems near the Sun whose inner pair has already interacted, by case.
fn today(seeds: std::ops::Range<u64>) -> Value {
    let (grid, history) = (StellarGrid::get(), RadiusHistory::get());
    let (mut systems, mut multiple) = (0.0, 0.0);
    let mut by_case = [0.0; 4];
    let mut kinds: BTreeMap<String, f64> = BTreeMap::new();
    for seed in seeds.clone() {
        for members in group_systems(neighbourhood(seed, 25.0, SUN)) {
            systems += 1.0;
            if members.len() < 2 {
                continue;
            }
            multiple += 1.0;
            let (p, c) = (&members[0], &members[1]);
            let orbit = c.orbit.as_ref().unwrap();
            let Some((group, _, lobe)) = first_overflow(history, p.initial_mass, p.feh, c.initial_mass, circularised_au(orbit)) else { continue };
            let star = grid.evolve(p);
            let now = match star.kind {
                Kind::WhiteDwarf | Kind::NeutronStar | Kind::BlackHole => 4,
                _ => match star.phase.map(|x| x as i8) {
                    Some(0) => 0,
                    Some(2) => 1,
                    Some(3) => 2,
                    Some(4 | 5 | 6) => 3,
                    _ => continue,
                },
            };
            let happened = group < now || (group == now && star.radius().is_some_and(|r| r >= lobe));
            if happened {
                by_case[group] += 1.0;
                *kinds.entry(star.kind.name().to_string()).or_default() += 1.0;
            }
        }
    }
    let n = seeds.count() as f64;
    json!({
        "systems_per_seed": systems / n,
        "multiple_per_seed": multiple / n,
        "interacted_per_seed": by_case.iter().sum::<f64>() / n,
        "interacted_share_of_systems": by_case.iter().sum::<f64>() / systems,
        "by_case_per_seed": CASES.iter().zip(by_case).map(|(c, x)| (c.to_string(), json!(x / n))).collect::<BTreeMap<_, _>>(),
        "primary_today_per_seed": kinds.into_iter().map(|(k, x)| (k, json!(x / n))).collect::<BTreeMap<_, _>>(),
    })
}

pub fn report() -> Value {
    let _ = (roche_lobe_fraction(1.0), SOLAR_RADII_PER_AU, PHASE_GROUPS);
    json!({
        "o_star_primaries_15_60": lifetime(15.0, 60.0, 20_000).json(),
        "sun_like_primaries_0.8_1.2": lifetime(0.8, 1.2, 20_000).json(),
        "within_25_pc_today": today(42..46),
        "targets": {
            "o_stars_interact": "71 ± 8% (Sana et al. 2012), over half on the main sequence",
            "o_stars_merge": "20–30% (Sana et al. 2012)",
        },
    })
}
