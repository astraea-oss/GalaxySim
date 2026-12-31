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

/// O-star primaries (15–60 M☉) over their whole lives (Sana et al. 2012) and first-supernova
/// disruption / XRB outcomes (Phase 5b.5).
fn o_stars(samples: u64) -> Value {
    let (lo, hi, total) = (imf_cdf(15.0), imf_cdf(60.0), imf_cdf(IMF_EDGES[7]));
    let (mut systems, mut interact, mut merge, mut on_ms, mut first) = (0.0, 0.0, 0.0, 0.0, 0.0f64);
    let (mut first_sn_disrupted, mut first_sn_bound, mut first_sn_collision, mut xrb) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let mut runaway_speeds: Vec<f64> = Vec::new();
    let mut by_outcome = [0.0; 12];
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
        let (ev, events) = evolve_system(&mut plan.masses, &mut plan.orbits, 0.05, 0.0, &k, index);
        if let Some(e) = events.iter().find(|e| {
            !matches!(e.outcome, Outcome::SupernovaBound | Outcome::SupernovaDisrupted | Outcome::SupernovaCollision | Outcome::XrayBinary)
        }) {
            interact += 1.0;
            first += 1.0;
            on_ms += f64::from(e.group == 0);
        }
        if events.iter().any(|e| matches!(e.outcome, Outcome::Merger | Outcome::EnvelopeMerger | Outcome::SupernovaCollision)) {
            merge += 1.0;
        }
        // Count first supernova outcome per system without double-counting double-SN systems.
        if let Some(first_sn) = events.iter().find(|e| {
            matches!(e.outcome, Outcome::SupernovaBound | Outcome::SupernovaDisrupted | Outcome::SupernovaCollision)
        }) {
            match first_sn.outcome {
                Outcome::SupernovaDisrupted => first_sn_disrupted += 1.0,
                Outcome::SupernovaBound => first_sn_bound += 1.0,
                Outcome::SupernovaCollision => first_sn_collision += 1.0,
                _ => {}
            }
        }
        if events.iter().any(|e| e.outcome == Outcome::XrayBinary) {
            xrb += 1.0;
        }
        for e in &ev {
            if let Some(r) = e.runaway {
                runaway_speeds.push(r.speed_km_s);
            }
        }
        for e in &events {
            by_outcome[e.outcome as usize] += 1.0;
        }
    }
    runaway_speeds.sort_by(f64::total_cmp);
    let sn_total = (first_sn_disrupted + first_sn_bound + first_sn_collision).max(1.0);
    json!({
        "systems": systems,
        "interact": interact / systems,
        "merge": merge / systems,
        "first_interaction_on_main_sequence": on_ms / first.max(1.0),
        "first_sn_disrupted_share": first_sn_disrupted / sn_total,
        "first_sn_bound_share": first_sn_bound / sn_total,
        "first_sn_collision_share": first_sn_collision / sn_total,
        "xrb_share_of_o_systems": xrb / systems,
        "runaway_median_km_s": runaway_speeds.get(runaway_speeds.len() / 2),
        "interactions_per_system": {
            "main-sequence merger": by_outcome[0] / systems, "common envelope survived": by_outcome[1] / systems,
            "merged inside a common envelope": by_outcome[2] / systems, "stable transfer": by_outcome[3] / systems,
            "supernova bound": by_outcome[Outcome::SupernovaBound as usize] / systems,
            "supernova disrupted": by_outcome[Outcome::SupernovaDisrupted as usize] / systems,
            "supernova collision": by_outcome[Outcome::SupernovaCollision as usize] / systems,
            "x-ray binary": by_outcome[Outcome::XrayBinary as usize] / systems,
        },
        "sana_2012": {"interact": "0.71 ± 0.08", "merge": "0.20–0.30", "first_interaction_on_main_sequence": "over half"},
    })
}

/// Contact binaries, Algols and cataclysmic variables in larger volumes (Rucinski 1998, 2002, 2007;
/// Pala et al. 2020).
fn decay_rows(radius_pc: f64, seeds: std::ops::Range<u64>) -> Value {
    let grid = StellarGrid::get();
    let (mut fgk, mut contact, mut algol, mut cv, mut merged) = (0.0, 0.0, 0.0, 0.0, 0.0);
    let (mut gk_giants, mut barium_giants, mut strong_barium) = (0.0, 0.0, 0.0);
    let (mut runaways, mut bound_sn_pairs, mut xrb_count, mut total_mass_msun) = (0.0, 0.0, 0.0, 0.0);
    let mut by_age = [[0.0f64; 2]; 3]; // (contact, FGK) for < 2, 2–5, > 5 Gyr
    let mut periods: Vec<f64> = Vec::new();
    let mut cv_periods_h: Vec<f64> = Vec::new();
    let seeds_n = seeds.clone().count() as f64;
    for seed in seeds {
        for members in group_systems(neighbourhood(seed, radius_pc, SUN)) {
            let age = members[0].age_gyr;
            let bin = if age < 2.0 { 0 } else if age < 5.0 { 1 } else { 2 };
            let now: Vec<_> = members.iter().map(|b| grid.evolve(b)).collect();
            for (b, s) in members.iter().zip(&now) {
                total_mass_msun += s.mass;
                if b.evolution.runaway.is_some() {
                    runaways += 1.0;
                }
                if s.kind == Kind::Evolved && s.temperature.is_some_and(|t| (3900.0..5600.0).contains(&t)) {
                    gk_giants += 1.0;
                    // A giant's convective envelope holds about 80% of its mass (provisional).
                    if let Some(acc) = b.evolution.accreted.filter(|a| b.age_gyr >= a.from_gyr) {
                        let dex = acc.barium_dex(0.8 * s.mass);
                        barium_giants += f64::from(dex >= 0.25);
                        strong_barium += f64::from(dex >= 0.5);
                    }
                }
            }
            let stars = now.iter().filter(|s| matches!(s.kind, Kind::F | Kind::G | Kind::K)).count() as f64;
            fgk += stars;
            by_age[bin][1] += stars;
            // The pair's own orbit belongs to its higher-numbered member.
            let state = |o: Outcome| members.iter().rposition(|b| b.evolution.last_outcome == Some(o));
            if let Some(i) = state(Outcome::Contact) {
                contact += 1.0;
                by_age[bin][0] += 1.0;
                if let Some(o) = members[i].orbit.as_ref() {
                    periods.push(o.period_days);
                }
            }
            algol += f64::from(state(Outcome::Transferring).is_some());
            merged += f64::from(state(Outcome::ContactMerger).is_some());
            // Count intact innermost pairs that share the same SupernovaBound event_id.
            for (lo, k_sub, hi) in star_subsystems(&members) {
                if k_sub - lo == 1
                    && hi - k_sub == 1
                    && members[lo].evolution.events.iter().flatten().any(|a| {
                        a.outcome == Outcome::SupernovaBound
                            && members[k_sub].evolution.events.iter().flatten().any(|b| b.outcome == Outcome::SupernovaBound && b.event_id == a.event_id)
                    })
                {
                    bound_sn_pairs += 1.0;
                }
            }
            xrb_count += f64::from(state(Outcome::XrayBinary).is_some());
            if let Some(i) = state(Outcome::Cataclysmic) {
                cv += 1.0;
                if let Some(o) = members[i].orbit.as_ref() {
                    cv_periods_h.push(o.period_days * 24.0);
                }
            }
        }
    }
    periods.sort_by(f64::total_cmp);
    cv_periods_h.sort_by(f64::total_cmp);
    let volume = 4.0 / 3.0 * std::f64::consts::PI * radius_pc.powi(3) * seeds_n;
    // Scale local count to a 5×10¹⁰ M☉ Milky Way stellar mass for galaxy-wide expected counts.
    let galaxy_scale = 5.0e10 / total_mass_msun.max(1.0);
    json!({
        "radius_pc": radius_pc, "seeds": seeds_n,
        "fgk_stars_per_seed": fgk / seeds_n,
        "contact_binaries_per_fgk_star": contact / fgk,
        "contact_binaries_per_fgk_star_by_age": {"under_2_gyr": by_age[0][0] / by_age[0][1], "2_to_5_gyr": by_age[1][0] / by_age[1][1], "over_5_gyr": by_age[2][0] / by_age[2][1]},
        "contact_binaries": contact,
        "contact_period_days": {"shortest": periods.first(), "median": periods.get(periods.len() / 2)},
        "contact_mergers_today_per_fgk_star": merged / fgk,
        "algols_per_seed": algol / seeds_n,
        "g_k_giants": gk_giants,
        "barium_giants_share_of_g_k_giants": barium_giants / gk_giants,
        "strong_barium_giants_share": strong_barium / gk_giants,
        "cataclysmic_variables": cv,
        "cataclysmic_variables_per_pc3": cv / volume,
        "cataclysmic_period_hours": {"shortest": cv_periods_h.first(), "median": cv_periods_h.get(cv_periods_h.len() / 2), "longest": cv_periods_h.last()},
        "runaways": runaways,
        "bound_sn_pairs": bound_sn_pairs,
        "xray_binaries": xrb_count,
        "galaxy_wide_expected": {
            "runaways": (runaways * galaxy_scale).round(),
            "bound_sn_pairs": (bound_sn_pairs * galaxy_scale).round(),
            "xray_binaries": (xrb_count * galaxy_scale).round(),
        },
        "targets": {"contact_binaries_per_fgk_star": "about 0.002 (Rucinski 2002, 2006)", "by_age": "about 0.001 at 0.8 Gyr rising to 0.003–0.004 at 5–7 Gyr (Rucinski 1998)",
                    "shortest_contact_period_days": "about 0.22 (Rucinski 2007)", "cataclysmic_variables_per_pc3": "4.8e-6 (+0.6, −0.8) (Pala et al. 2020)",
                    "barium_giants_share_of_g_k_giants": "0.010 ± 0.005, [Ba/Fe] ≥ 0.25 (MacConnell et al. 1972; Jorissen et al. 1998; de Castro et al. 2016)"},
    })
}

/// Estimate galaxy-wide active X-ray binaries (HMXBs and LMXBs) by sampling massive-primary
/// systems (`8–60 M☉`) at random ages over the disc's 10 Gyr history and scaling to a 5×10¹⁰ M☉
/// Milky Way stellar mass (1.2×10⁹ massive stars born over 10 Gyr at the IMF's 0.0044 share).
fn galaxy_xrb_estimate(samples: u64) -> Value {
    let (lo, hi, total) = (imf_cdf(8.0), imf_cdf(60.0), imf_cdf(IMF_EDGES[7]));
    let massive_share = (hi - lo) / total;
    // Mean birth mass per IMF object is ~0.35 M☉; 5×10¹⁰ M☉ of formed stars ≈ 1.43×10¹¹ objects.
    let galaxy_massive_systems = (5.0e10 / 0.35) * massive_share;
    let (mut hmxb, mut lmxb, mut bound_sn, mut disrupted_sn) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let mut tested = 0.0f64;
    for index in 0..samples {
        let k = key(42, b"outcomes galaxy xrb", &[index as i64]);
        let mass = initial_mass((lo + draw(&k, b"mass", 0) * (hi - lo)) / total);
        let age = draw(&k, b"age", 0) * 10.0;
        let mut plan = None;
        for attempt in 0..1000u64 {
            if let Some(p) = system_plan(mass, &k, index * 1000 + attempt) {
                plan = Some(p);
                break;
            }
        }
        let Some(mut plan) = plan else { continue };
        tested += 1.0;
        if plan.masses.len() < 2 {
            continue;
        }
        let (ev, events) = evolve_system(&mut plan.masses, &mut plan.orbits, age, 0.0, &k, index);
        disrupted_sn += events.iter().filter(|e| e.outcome == Outcome::SupernovaDisrupted).count() as f64;
        // Count surviving bound SN pairs per innermost pair in the remaining hierarchy where both
        // current members share the same SupernovaBound `event_id` (prevents a survivor from an
        // earlier disrupted/merged inner pair carrying its old bound tag into a new tertiary pair).
        let host_range = |c: usize| if c == 0 { (0, 0) } else { (plan.orbits[c - 1].host[0] as usize, plan.orbits[c - 1].host.len()) };
        for (lo, k_sub, hi) in gx_core::hierarchy::subsystems(host_range, plan.masses.len()) {
            if k_sub - lo == 1
                && hi - k_sub == 1
                && ev[lo].events.iter().flatten().any(|a| {
                    a.outcome == Outcome::SupernovaBound
                        && ev[k_sub].events.iter().flatten().any(|b| b.outcome == Outcome::SupernovaBound && b.event_id == a.event_id)
                })
            {
                bound_sn += 1.0;
            }
        }
        if let Some(xrb_ev) = events.iter().rev().find(|e| e.outcome == Outcome::XrayBinary)
            && ev.iter().any(|e| e.last_outcome == Some(Outcome::XrayBinary))
        {
            if xrb_ev.donor_mass >= 8.0 {
                hmxb += 1.0;
            } else {
                lmxb += 1.0;
            }
        }
    }
    let scale = galaxy_massive_systems / tested.max(1.0);
    json!({
        "massive_systems_sampled": tested,
        "hmxb_in_sample": hmxb,
        "lmxb_in_sample": lmxb,
        "galaxy_wide_expected_hmxb": (hmxb * scale).round(),
        "galaxy_wide_expected_lmxb": (lmxb * scale).round(),
        "galaxy_wide_expected_xrb": ((hmxb + lmxb) * scale).round(),
        "galaxy_wide_expected_bound_sn_pairs": (bound_sn * scale).round(),
        "galaxy_wide_expected_disrupted_sn_pairs": (disrupted_sn * scale).round(),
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
        "galaxy_wide_massive_pairs": galaxy_xrb_estimate(50_000),
        "contact_binaries_and_algols_50pc": decay_rows(50.0, 42..48),
        "cataclysmic_variables_100pc": decay_rows(100.0, 42..44),
    })
}
