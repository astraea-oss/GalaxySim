//! Phase 5b.2: what pair evolution changes, with it switched off (Model 29) and on.

use gx_core::rng::{draw, key};
use gx_galaxy::binary::{Outcome, PAIR_EVOLUTION, evolve_system};
use gx_galaxy::model::{IMF_EDGES, SUN, imf_cdf, initial_mass};
use gx_galaxy::multiplicity::system_plan;
use gx_galaxy::stellar::{Kind, StellarGrid};
use gx_galaxy::{group_systems, neighbourhood};
use gx_system::planets::star_subsystems;
use serde_json::{Value, json};
use std::sync::atomic::Ordering;

const SEEDS: std::ops::Range<u64> = 42..66;

/// White dwarfs and close pairs within 20 pc (Toonen et al. 2017; Holberg et al. 2013; Liebert et al. 2005).
fn neighbourhood_rows() -> Value {
    let grid = StellarGrid::get();
    let (mut wd, mut with_companion, mut double, mut double_resolved, mut light, mut sirius) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    let (mut systems, mut stars, mut close_wd_pairs, mut merged, mut gained) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for seed in SEEDS {
        for members in group_systems(neighbourhood(seed, 20.0, SUN)) {
            systems += 1.0;
            stars += members.len() as f64;
            let now: Vec<_> = members.iter().map(|b| grid.evolve(b)).collect();
            let levels = star_subsystems(&members);
            // Separation of two components: the orbit of the smallest subsystem holding both.
            let apart = |i: usize, j: usize| {
                levels.iter().rev().find(|&&(lo, k, hi)| lo <= i && j < hi && i < k && k <= j).map(|&(_, k, _)| members[k].orbit.as_ref().unwrap().semimajor_au)
            };
            for (i, s) in now.iter().enumerate() {
                if members[i].evolution.rejuvenated.is_some() {
                    gained += 1.0;
                }
                if s.kind != Kind::WhiteDwarf {
                    continue;
                }
                wd += 1.0;
                light += f64::from(s.mass < 0.45);
                if members.len() > 1 {
                    with_companion += 1.0;
                }
                let others = || now.iter().enumerate().filter(move |&(j, _)| j != i);
                if others().any(|(_, o)| o.kind == Kind::WhiteDwarf) {
                    double += 1.0;
                    if others().any(|(j, o)| o.kind == Kind::WhiteDwarf && apart(i.min(j), i.max(j)).is_some_and(|a| a > 10.0)) {
                        double_resolved += 1.0;
                    }
                }
                if others().any(|(_, o)| matches!(o.kind, Kind::O | Kind::B | Kind::A | Kind::F | Kind::G | Kind::K | Kind::Evolved)) {
                    sirius += 1.0;
                }
                if others().any(|(j, o)| o.kind != Kind::WhiteDwarf && apart(i.min(j), i.max(j)).is_some_and(|a| a < 0.1)) {
                    close_wd_pairs += 1.0;
                }
            }
            // Merger products: rejuvenated stars with no stripped companion left.
            if members.iter().any(|b| b.evolution.rejuvenated.is_some()) && !members.iter().any(|b| b.evolution.stripped.is_some()) {
                merged += 1.0;
            }
        }
    }
    let n = SEEDS.count() as f64;
    json!({
        "white_dwarfs_per_seed": wd / n,
        "white_dwarfs_with_a_companion": with_companion / wd,
        "double_white_dwarfs": double / wd,
        "double_white_dwarfs_wider_than_10_au": double_resolved / wd,
        "white_dwarfs_below_0_45_msun": light / wd,
        "sirius_like_share_of_white_dwarfs": sirius / wd,
        "white_dwarfs_within_0_1_au_of_a_star_per_seed": close_wd_pairs / n,
        "systems_with_a_merger_product_per_seed": merged / n,
        "stars_that_gained_mass_or_merged_per_seed": gained / n,
        "systems_per_seed": systems / n,
        "objects_per_system": stars / systems,
    })
}

/// O-star primaries (15–60 M☉) over their whole lives (Sana et al. 2012).
fn o_stars(samples: u64) -> Value {
    let (lo, hi, total) = (imf_cdf(15.0), imf_cdf(60.0), imf_cdf(IMF_EDGES[7]));
    let (mut systems, mut interact, mut merge, mut on_ms, mut first) = (0.0, 0.0, 0.0, 0.0, 0.0f64);
    let mut by_outcome = [0.0; 5];
    for index in 0..samples {
        let k = key(42, b"outcomes o stars", &[index as i64]);
        let mass = initial_mass((lo + draw(&k, b"mass", 0) * (hi - lo)) / total);
        let mut plan = None;
        for attempt in 0..1000u64 {
            if let Some(p) = system_plan(mass, &k, index * 1000 + attempt) {
                plan = Some(p);
                break;
            }
        }
        let Some(mut plan) = plan else { continue };
        systems += 1.0;
        let (_, events) = evolve_system(&mut plan.masses, &mut plan.orbits, 0.05, 0.0);
        if let Some(e) = events.first() {
            interact += 1.0;
            first += 1.0;
            on_ms += f64::from(e.group == 0);
        }
        if events.iter().any(|e| matches!(e.outcome, Outcome::Merger | Outcome::EnvelopeMerger)) {
            merge += 1.0;
        }
        for e in &events {
            by_outcome[e.outcome as usize] += 1.0;
        }
    }
    json!({
        "systems": systems,
        "interact": interact / systems,
        "merge": merge / systems,
        "first_interaction_on_main_sequence": on_ms / first.max(1.0),
        "interactions_per_system": {
            "main-sequence merger": by_outcome[0] / systems, "common envelope survived": by_outcome[1] / systems,
            "merged inside a common envelope": by_outcome[2] / systems, "stable transfer": by_outcome[3] / systems,
        },
        "sana_2012": {"interact": "0.71 ± 0.08", "merge": "0.20–0.30", "first_interaction_on_main_sequence": "over half"},
    })
}

pub fn report() -> Value {
    PAIR_EVOLUTION.store(false, Ordering::Relaxed);
    let off = neighbourhood_rows();
    PAIR_EVOLUTION.store(true, Ordering::Relaxed);
    let on = neighbourhood_rows();
    json!({
        "model_version": gx_galaxy::model::MODEL_VERSION,
        "within_20pc": {"pair_evolution_off": off, "pair_evolution_on": on,
            "targets": {"white_dwarfs_with_a_companion": "about 0.25 (Toonen et al. 2017)", "double_white_dwarfs_wider_than_10_au": "about 0.017 resolved (Toonen et al. 2017)",
                        "white_dwarfs_below_0_45_msun": "about 0.10 (Liebert et al. 2005)", "sirius_like_share_of_white_dwarfs": "about 0.08 (Holberg et al. 2013)"}},
        "o_star_primaries_15_60": o_stars(20_000),
    })
}
