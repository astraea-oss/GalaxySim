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

/// Phase 0 diagnostic audit: stage-by-stage 2–8 vs 8–32 au giant attrition, HJ migration
/// channels, SHINE source breakdown, M-dwarf 10–100 d breakdown, and mass-stratified seam/Cassan.
pub fn giant_audit(seed_start: u64, seed_count: u64) -> Value {
    use gx_system::planets::{EARTH_PER_JUPITER, EARTH_PER_SUN, GiantStageCounts, Population, planets_and_scatters_diag};
    const Q_BREAK: f64 = 1.7e-4;
    let q_density = |low: f64, high: f64, mass: f64| -> f64 {
        let integral = |a: f64, b: f64, k: f64| (pow(b, k) - pow(a, k)) / (k * libm::log(10.0));
        let (lo, hi) = (low / (mass * EARTH_PER_SUN), high / (mass * EARTH_PER_SUN));
        let mut total = 0.0;
        for (a, b, k) in [(lo, hi.min(Q_BREAK), 0.6), (lo.max(Q_BREAK), hi, -0.93)] {
            if b > a {
                total += integral(a / Q_BREAK, b / Q_BREAK, k);
            }
        }
        total
    };

    let grid = StellarGrid::get();
    let mut survey_diag = GiantStageCounts::default();
    let mut fgk_diag = GiantStageCounts::default();
    let mut m_diag = GiantStageCounts::default();

    let (mut survey_hosts, mut fgk_hosts, mut m_hosts) = (0.0, 0.0, 0.0);
    let (mut assembled_2_8, mut assembled_8_32) = (0.0, 0.0);
    let (mut radial_below_32, mut radial_above_32, mut radial_exp_below, mut radial_exp_above) = (0.0, 0.0, 0.0, 0.0);
    let (mut hj_actual, mut m_giant_4a, mut m_giant_assembled) = (0.0, 0.0, 0.0);
    let (mut shine_4a, mut shine_wide_only, mut shine_both, mut shine_total) = (0.0, 0.0, 0.0, 0.0);

    // Mass bins for seam and Cassan over 0.14–1.0 M☉: [0] <0.6, [1] 0.6–0.8, [2] 0.8–1.0.
    let mut seam_bins = [(0.0f64, 0.0f64, 0.0f64, 0.0f64); 3];
    let mut cassan_bins = [(0.0f64, 0.0f64); 3];

    let seed_end = seed_start + seed_count;
    for seed in seed_start..seed_end {
        for sys in systems(seed, 25.0) {
            if sys.members[0].initial_mass < 0.075 {
                continue;
            }
            let bodies = system_bodies(seed, &sys.members, &sys.stars, grid, None);
            for (birth, star) in sys.members.iter().zip(&sys.stars) {
                let is_fgk = matches!(star.kind, Kind::F | Kind::G | Kind::K);
                let is_survey = is_fgk && (0.8..1.5).contains(&birth.initial_mass);
                let is_m = star.kind == Kind::M;

                let mut local = GiantStageCounts::default();
                let (p4a, _) = planets_and_scatters_diag(seed, birth, &sys.members, star, Some(grid), &mut local);
                let Some(entry) = bodies.get(&[birth.component]) else { continue };

                let merge = |dst: &mut GiantStageCounts, src: &GiantStageCounts| {
                    dst.anchor_2_8 += src.anchor_2_8;
                    dst.anchor_8_32 += src.anchor_8_32;
                    dst.group_2_8 += src.group_2_8;
                    dst.group_8_32 += src.group_8_32;
                    dst.primordial_2_8 += src.primordial_2_8;
                    dst.primordial_8_32 += src.primordial_8_32;
                    dst.scattered_2_8 += src.scattered_2_8;
                    dst.scattered_8_32 += src.scattered_8_32;
                    dst.secular_2_8 += src.secular_2_8;
                    dst.secular_8_32 += src.secular_8_32;
                    dst.binary_2_8 += src.binary_2_8;
                    dst.binary_8_32 += src.binary_8_32;
                    dst.rv_2_8 += src.rv_2_8;
                    dst.rv_8_32 += src.rv_8_32;
                    dst.hj_scatter += src.hj_scatter;
                    dst.hj_stellar_ekl += src.hj_stellar_ekl;
                    dst.hj_planet_ekl += src.hj_planet_ekl;
                    dst.hj_secular_chaos += src.hj_secular_chaos;
                    dst.rv_removed_by_microlensing += src.rv_removed_by_microlensing;
                    dst.scatter_encounters_n2 += src.scatter_encounters_n2;
                    dst.scatter_encounters_n3plus += src.scatter_encounters_n3plus;
                    dst.scatter_ejections_n2 += src.scatter_ejections_n2;
                    dst.scatter_ejections_n3plus += src.scatter_ejections_n3plus;
                    dst.three_body_eligible += src.three_body_eligible;
                    dst.three_body_solved += src.three_body_solved;
                    dst.three_body_infeasible += src.three_body_infeasible;
                    dst.three_body_no_neighbour += src.three_body_no_neighbour;
                    dst.spectator_redistributions += src.spectator_redistributions;
                    dst.scatter_mergers += src.scatter_mergers;
                    dst.scatter_disruptions += src.scatter_disruptions;
                    for m in 0..2 {
                        for r in 0..5 {
                            for o in 0..8 {
                                dst.scatter_matrix[m][r][o] += src.scatter_matrix[m][r][o];
                            }
                        }
                    }
                };

                if is_survey {
                    survey_hosts += 1.0;
                    merge(&mut survey_diag, &local);
                    radial_exp_below += gx_system::planets::giant_shape_integral(25.4, 32.0, birth.initial_mass);
                    radial_exp_above += gx_system::planets::giant_shape_integral(32.0, 40.3, birth.initial_mass);
                    for p in entry.planets.iter().filter(|p| p.population == Population::Giant) {
                        if (25.4..32.0).contains(&p.semimajor_au) {
                            radial_below_32 += 1.0;
                        } else if (32.0..40.3).contains(&p.semimajor_au) {
                            radial_above_32 += 1.0;
                        }
                    }
                    for p in entry.planets.iter().filter(|p| p.population == Population::Giant && p.minimum_mass_earth() >= 30.0) {
                        if (2.0..8.0).contains(&p.semimajor_au) {
                            assembled_2_8 += 1.0;
                        } else if (8.0..32.0).contains(&p.semimajor_au) {
                            assembled_8_32 += 1.0;
                        }
                    }
                }
                if is_fgk {
                    fgk_hosts += 1.0;
                    merge(&mut fgk_diag, &local);
                    hj_actual += f64::from(p4a.iter().any(|p| p.period_days < 10.0 && p.minimum_mass_earth() > 0.3 * EARTH_PER_JUPITER));
                    let has_4a_shine = p4a
                        .iter()
                        .any(|p| (2.0 * EARTH_PER_JUPITER..13.0 * EARTH_PER_JUPITER).contains(&p.mass_earth) && (10.0..100.0).contains(&p.semimajor_au));
                    let has_all_shine = entry
                        .planets
                        .iter()
                        .any(|p| (2.0 * EARTH_PER_JUPITER..13.0 * EARTH_PER_JUPITER).contains(&p.mass_earth) && (10.0..100.0).contains(&p.semimajor_au));
                    // Detect whether any non-4a (wide/outer) planet alone triggers SHINE:
                    let has_wide_shine = entry
                        .planets
                        .iter()
                        .filter(|p| p.population == Population::Giant && (2.0 * EARTH_PER_JUPITER..13.0 * EARTH_PER_JUPITER).contains(&p.mass_earth) && (10.0..100.0).contains(&p.semimajor_au))
                        .any(|p| !p4a.iter().any(|q| (q.semimajor_au - p.semimajor_au).abs() < 1e-9 && (q.mass_earth - p.mass_earth).abs() < 1e-9));
                    if has_all_shine {
                        shine_total += 1.0;
                    }
                    match (has_4a_shine, has_wide_shine) {
                        (true, true) => shine_both += 1.0,
                        (true, false) => shine_4a += 1.0,
                        (false, true) => shine_wide_only += 1.0,
                        (false, false) => {}
                    }
                }
                if is_m {
                    m_hosts += 1.0;
                    merge(&mut m_diag, &local);
                    m_giant_4a += f64::from(p4a.iter().any(|p| (10.0..100.0).contains(&p.period_days) && (100.0..=1000.0).contains(&p.minimum_mass_earth())));
                    m_giant_assembled += f64::from(entry.planets.iter().any(|p| (10.0..100.0).contains(&p.period_days) && (100.0..=1000.0).contains(&p.minimum_mass_earth())));
                }
                if (0.14..1.0).contains(&birth.initial_mass) && matches!(star.kind, Kind::M | Kind::K | Kind::G | Kind::F) {
                    let bin = if birth.initial_mass < 0.6 {
                        0
                    } else if birth.initial_mass < 0.8 {
                        1
                    } else {
                        2
                    };
                    cassan_bins[bin].1 += 1.0;
                    cassan_bins[bin].0 += entry
                        .planets
                        .iter()
                        .filter(|p| (0.3 * EARTH_PER_JUPITER..10.0 * EARTH_PER_JUPITER).contains(&p.mass_earth) && (0.5..10.0).contains(&p.semimajor_au))
                        .count() as f64;
                    for p in &entry.planets {
                        if (0.5..10.0).contains(&p.semimajor_au) {
                            if (20.0..30.0).contains(&p.mass_earth) {
                                seam_bins[bin].1 += 1.0;
                            } else if (30.0..45.0).contains(&p.mass_earth) {
                                seam_bins[bin].0 += 1.0;
                            }
                        }
                    }
                    seam_bins[bin].2 += q_density(30.0, 45.0, birth.initial_mass);
                    seam_bins[bin].3 += q_density(20.0, 30.0, birth.initial_mass);
                }
            }
        }
    }

    let stage = |c28: f64, c832: f64| {
        let p28 = 100.0 * c28 / survey_hosts;
        let p832 = 100.0 * c832 / survey_hosts;
        json!({"2_8_per_100": p28, "8_32_per_100": p832, "ratio_8_32_to_2_8": p832 / p28.max(1e-9)})
    };
    let seam_obj = |(a, b, ea, eb): (f64, f64, f64, f64)| {
        let ratio = if b > 0.0 && ea > 0.0 && eb > 0.0 { (a / b) / (ea / eb) } else { 0.0 };
        json!({"above_30_45": a, "below_20_30": b, "seam_ratio": ratio})
    };
    let seam_all = (
        seam_bins.iter().map(|x| x.0).sum(),
        seam_bins.iter().map(|x| x.1).sum(),
        seam_bins.iter().map(|x| x.2).sum(),
        seam_bins.iter().map(|x| x.3).sum(),
    );
    let cassan_all = (cassan_bins.iter().map(|x| x.0).sum::<f64>(), cassan_bins.iter().map(|x| x.1).sum::<f64>());

    let format_matrix = |mat: &[[u64; 8]; 5]| {
        let rows = ["lt_2", "2_to_8", "8_to_10", "10_to_32", "ge_32"];
        let mut out = serde_json::Map::new();
        for (i, name) in rows.iter().enumerate() {
            let r = mat[i];
            out.insert(
                (*name).to_string(),
                json!({
                    "to_lt_2": r[0], "to_2_8": r[1], "to_8_10": r[2], "to_10_32": r[3], "to_ge_32": r[4],
                    "ejected": r[5], "merged": r[6], "disrupted": r[7],
                    "total": r.iter().sum::<u64>()
                }),
            );
        }
        Value::Object(out)
    };
    let radial_seam_32au = if radial_below_32 > 0.0 && radial_exp_above > 0.0 {
        (radial_above_32 / radial_below_32) / (radial_exp_above / radial_exp_below)
    } else {
        0.0
    };

    json!({
        "seeds": format!("{seed_start}..{seed_end}"),
        "hosts": {"survey_fgk_0_8_1_5": survey_hosts, "fgk_all": fgk_hosts, "m_dwarf": m_hosts},
        "stage_per_100_survey_hosts": {
            "1_anchor": stage(survey_diag.anchor_2_8 as f64, survey_diag.anchor_8_32 as f64),
            "2_group": stage(survey_diag.group_2_8 as f64, survey_diag.group_8_32 as f64),
            "3_primordial": stage(survey_diag.primordial_2_8 as f64, survey_diag.primordial_8_32 as f64),
            "4_scattered": stage(survey_diag.scattered_2_8 as f64, survey_diag.scattered_8_32 as f64),
            "5_secular": stage(survey_diag.secular_2_8 as f64, survey_diag.secular_8_32 as f64),
            "6_binary": stage(survey_diag.binary_2_8 as f64, survey_diag.binary_8_32 as f64),
            "7_rv_4a": stage(survey_diag.rv_2_8 as f64, survey_diag.rv_8_32 as f64),
            "8_rv_assembled": stage(assembled_2_8, assembled_8_32),
        },
        "radial_seam_32au_survey": {
            "below_25_4_to_32": radial_below_32,
            "above_32_to_40_3": radial_above_32,
            "norm_ratio": radial_seam_32au,
        },
        "scatter_audit_survey": {
            "encounters_n2": survey_diag.scatter_encounters_n2,
            "encounters_n3plus": survey_diag.scatter_encounters_n3plus,
            "ejections_n2": survey_diag.scatter_ejections_n2,
            "ejections_n3plus": survey_diag.scatter_ejections_n3plus,
            "three_body_eligible": survey_diag.three_body_eligible,
            "three_body_solved": survey_diag.three_body_solved,
            "three_body_infeasible": survey_diag.three_body_infeasible,
            "three_body_no_neighbour": survey_diag.three_body_no_neighbour,
            "three_body_solve_rate": survey_diag.three_body_solved as f64 / survey_diag.three_body_eligible.max(1) as f64,
            "spectator_redistributions": survey_diag.spectator_redistributions,
            "mergers": survey_diag.scatter_mergers,
            "disruptions": survey_diag.scatter_disruptions,
            "matrix_lt_2mj": format_matrix(&survey_diag.scatter_matrix[0]),
            "matrix_ge_2mj": format_matrix(&survey_diag.scatter_matrix[1]),
        },
        "hj_migration_events_per_fgk_host": {
            "scatter": fgk_diag.hj_scatter as f64 / fgk_hosts,
            "stellar_ekl": fgk_diag.hj_stellar_ekl as f64 / fgk_hosts,
            "planet_ekl": fgk_diag.hj_planet_ekl as f64 / fgk_hosts,
            "secular_chaos": fgk_diag.hj_secular_chaos as f64 / fgk_hosts,
            "actual_hj_host_fraction": hj_actual / fgk_hosts,
        },
        "shine_fgk_breakdown": {
            "total": shine_total / fgk_hosts,
            "from_4a_only": shine_4a / fgk_hosts,
            "from_wide_only": shine_wide_only / fgk_hosts,
            "from_both": shine_both / fgk_hosts,
        },
        "m_dwarf_giants_10_100d": {
            "4a_host_fraction": m_giant_4a / m_hosts,
            "assembled_host_fraction": m_giant_assembled / m_hosts,
            "all_period_rv_removed_by_microlensing_per_m_host": m_diag.rv_removed_by_microlensing as f64 / m_hosts,
        },
        "seam_by_host_mass": {
            "lt_0_6": seam_obj(seam_bins[0]),
            "0_6_to_0_8": seam_obj(seam_bins[1]),
            "0_8_to_1_0": seam_obj(seam_bins[2]),
            "all_0_14_to_1_0": seam_obj(seam_all),
        },
        "cassan_by_host_mass": {
            "lt_0_6": cassan_bins[0].0 / cassan_bins[0].1.max(1.0),
            "0_6_to_0_8": cassan_bins[1].0 / cassan_bins[1].1.max(1.0),
            "0_8_to_1_0": cassan_bins[2].0 / cassan_bins[2].1.max(1.0),
            "all_0_14_to_1_0": cassan_all.0 / cassan_all.1.max(1.0),
        }
    })
}

/// Phase-0 Cluster 1 diagnostic audit: M-dwarf small-planet attrition funnel and FGK Kepler
/// transit multiplicity & eccentricity breakdown by dynamical history and intrinsic multiplicity.
pub fn small_audit(seed_start: u64, seed_count: u64) -> Value {
    use crate::histories::observe_kepler_host;
    use gx_core::Rng;
    use gx_system::planets::{Population, SmallHostTrace, planets_and_scatters_small_trace};
    use libm::sqrt;

    const P_EDGES: [f64; 10] = [0.5, 2.0, 5.0, 10.0, 20.0, 40.0, 80.0, 160.0, 320.0, 640.0];

    let grid = StellarGrid::get();
    let seed_end = seed_start.checked_add(seed_count).expect("seed range overflow");

    // M-dwarf funnel accumulators
    let (mut m_hosts, mut m_suppressed, mut m_nonzero_proposed, mut m_nonzero_placed, mut m_hot_hosts) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let (mut m_expected, mut m_proposed, mut m_placed, mut m_after_prim, mut m_after_pre, mut m_after_post, mut m_mergers, mut m_ejections) =
        (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let (mut m_cold_direct, mut m_stirred_direct, mut m_pu_wu, mut m_amd_ex, mut m_max_cl) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let (mut m_final_all, mut m_final_1_4_lt200, mut m_final_lt1, mut m_final_ge4) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let mut m_final_pbin = [0.0_f64; 9];
    let mut m_final_1_4_pbin = [0.0_f64; 9];

    // FGK Kepler survey accumulators
    // Categories: 0=calm_no_giant, 1=self_hot_no_giant, 2=giant_calm, 3=giant_and_self_hot
    let mut fgk_hosts = 0.0_f64;
    let mut fgk_with_kepler_small = 0.0_f64;
    let mut fgk_suppressed = 0.0_f64;
    let (mut fgk_proposed, mut fgk_placed, mut fgk_mergers, mut fgk_ejections) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let (mut fgk_cold_direct, mut fgk_stirred_direct, mut fgk_pu_wu, mut fgk_amd_ex) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let mut cat_hosts = [0.0_f64; 4];
    let mut cat_single_sys = [0.0_f64; 4];
    let mut cat_multi_sys = [0.0_f64; 4];
    let mut cat_single_e2 = [0.0_f64; 4];
    let mut cat_single_n = [0.0_f64; 4];
    let mut cat_multi_e2 = [0.0_f64; 4];
    let mut cat_multi_n = [0.0_f64; 4];
    let mut cat_sigma_e_sum = [0.0_f64; 4];
    let mut cat_sigma_i_sum = [0.0_f64; 4];
    let mut cat_planet_n = [0.0_f64; 4];

    // Intrinsic Kepler-window multiplicity buckets: 1, 2, 3, 4+
    let mut mult_hosts = [0.0_f64; 4];
    let mut mult_single_sys = [0.0_f64; 4];
    let mut mult_multi_sys = [0.0_f64; 4];
    let mut mult_single_e2 = [0.0_f64; 4];
    let mut mult_single_n = [0.0_f64; 4];
    let mut mult_multi_e2 = [0.0_f64; 4];
    let mut mult_multi_n = [0.0_f64; 4];

    // Check sensitivity to `centre` (all planets vs small-only)
    let (mut det_all_1, mut det_all_m, mut det_smallc_1, mut det_smallc_m) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let (mut all_s_e2, mut all_s_n, mut all_m_e2, mut all_m_n) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let (mut sc_s_e2, mut sc_s_n, mut sc_m_e2, mut sc_m_n) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);

    // Period breakdown of detected singles vs multis: <10d, 10-40d, 40-160d, 160-400d
    let mut det_s_p = [0.0_f64; 4];
    let mut det_m_p = [0.0_f64; 4];
    let mut det_s_pe2 = [0.0_f64; 4];
    let mut det_m_pe2 = [0.0_f64; 4];

    for seed in seed_start..seed_end {
        let mut rng = Rng::keyed(seed, b"transit survey", &[]);
        for sys in systems(seed, 25.0) {
            if sys.members[0].initial_mass < 0.075 {
                continue;
            }
            let bodies = system_bodies(seed, &sys.members, &sys.stars, grid, None);
            for (birth, star) in sys.members.iter().zip(&sys.stars) {
                let mut trace = SmallHostTrace::default();
                let (planets_4a, _scatters) = planets_and_scatters_small_trace(seed, birth, &sys.members, star, Some(grid), &mut trace);
                let assembled_planets = &bodies.get(&[birth.component]).unwrap().planets;

                if star.kind == Kind::M {
                    m_hosts += 1.0;
                    if trace.suppressed {
                        m_suppressed += 1.0;
                    } else {
                        m_expected += trace.expected;
                        m_proposed += trace.proposed as f64;
                        m_placed += trace.placed as f64;
                        if trace.proposed > 0 {
                            m_nonzero_proposed += 1.0;
                        }
                        if trace.placed > 0 {
                            m_nonzero_placed += 1.0;
                        }
                        m_after_prim += trace.after_prim_clear as f64;
                        m_after_pre += trace.after_pre_sculpt as f64;
                        m_after_post += trace.after_post_sculpt as f64;
                        m_mergers += trace.sculpt_mergers as f64;
                        m_ejections += trace.sculpt_ejections as f64;
                        m_cold_direct += trace.cold_direct_encounters as f64;
                        m_stirred_direct += trace.stirred_direct_encounters as f64;
                        m_pu_wu += trace.pu_wu_events as f64;
                        m_amd_ex += trace.amd_exceedances as f64;
                        m_max_cl += trace.max_cluster_len as f64;
                        if trace.hot_pre || trace.hot_post {
                            m_hot_hosts += 1.0;
                        }
                    }
                    for p in planets_4a.iter().filter(|p| p.population == Population::Small) {
                        m_final_all += 1.0;
                        let bin = P_EDGES.partition_point(|&e| e <= p.period_days).saturating_sub(1).min(8);
                        m_final_pbin[bin] += 1.0;
                        if p.radius_earth < 1.0 {
                            m_final_lt1 += 1.0;
                        } else if p.radius_earth < 4.0 && p.period_days < 200.0 {
                            m_final_1_4_lt200 += 1.0;
                            m_final_1_4_pbin[bin] += 1.0;
                        } else if p.radius_earth >= 4.0 {
                            m_final_ge4 += 1.0;
                        }
                    }
                }

                let fgk = matches!(star.kind, Kind::F | Kind::G | Kind::K);
                let Some(r_star_sun) = star.radius().filter(|r| fgk && 0.5 < *r && *r < 2.0) else {
                    continue;
                };
                fgk_hosts += 1.0;
                if trace.suppressed {
                    fgk_suppressed += 1.0;
                } else {
                    fgk_proposed += trace.proposed as f64;
                    fgk_placed += trace.placed as f64;
                    fgk_mergers += trace.sculpt_mergers as f64;
                    fgk_ejections += trace.sculpt_ejections as f64;
                    fgk_cold_direct += trace.cold_direct_encounters as f64;
                    fgk_stirred_direct += trace.stirred_direct_encounters as f64;
                    fgk_pu_wu += trace.pu_wu_events as f64;
                    fgk_amd_ex += trace.amd_exceedances as f64;
                }

                let hot = trace.hot_pre || trace.hot_post;
                let cat = match (trace.has_giant_kept, hot) {
                    (false, false) => 0,
                    (false, true) => 1,
                    (true, false) => 2,
                    (true, true) => 3,
                };
                let n_small_kepler = assembled_planets.iter().filter(|p| crate::histories::is_kepler_small(p)).count();
                if n_small_kepler == 0 {
                    continue;
                }
                fgk_with_kepler_small += 1.0;
                cat_hosts[cat] += 1.0;
                for &(per, rad, se, si, _) in &trace.final_small_sigmas {
                    if (1.0..6.0).contains(&rad) && 5.0 < per && per < 400.0 {
                        cat_sigma_e_sum[cat] += se;
                        cat_sigma_i_sum[cat] += si;
                        cat_planet_n[cat] += 1.0;
                    }
                }
                let mb = (n_small_kepler - 1).min(3);
                mult_hosts[mb] += 1.0;

                observe_kepler_host(assembled_planets, r_star_sun, &mut rng, |det_all, det_sc| {
                    match det_all.len() {
                        0 => {}
                        1 => {
                            let (e, per) = det_all[0];
                            det_all_1 += 1.0;
                            all_s_e2 += e * e;
                            all_s_n += 1.0;
                            cat_single_sys[cat] += 1.0;
                            cat_single_e2[cat] += e * e;
                            cat_single_n[cat] += 1.0;
                            mult_single_sys[mb] += 1.0;
                            mult_single_e2[mb] += e * e;
                            mult_single_n[mb] += 1.0;
                            let pb = if per < 10.0 { 0 } else if per < 40.0 { 1 } else if per < 160.0 { 2 } else { 3 };
                            det_s_p[pb] += 1.0;
                            det_s_pe2[pb] += e * e;
                        }
                        _ => {
                            det_all_m += 1.0;
                            cat_multi_sys[cat] += 1.0;
                            mult_multi_sys[mb] += 1.0;
                            for &(e, per) in det_all {
                                all_m_e2 += e * e;
                                all_m_n += 1.0;
                                cat_multi_e2[cat] += e * e;
                                cat_multi_n[cat] += 1.0;
                                mult_multi_e2[mb] += e * e;
                                mult_multi_n[mb] += 1.0;
                                let pb = if per < 10.0 { 0 } else if per < 40.0 { 1 } else if per < 160.0 { 2 } else { 3 };
                                det_m_p[pb] += 1.0;
                                det_m_pe2[pb] += e * e;
                            }
                        }
                    }
                    match det_sc.len() {
                        0 => {}
                        1 => {
                            det_smallc_1 += 1.0;
                            sc_s_e2 += det_sc[0] * det_sc[0];
                            sc_s_n += 1.0;
                        }
                        _ => {
                            det_smallc_m += 1.0;
                            for &e in det_sc {
                                sc_m_e2 += e * e;
                                sc_m_n += 1.0;
                            }
                        }
                    }
                });
            }
        }
    }

    let ray = |e2: f64, n: f64| if n > 0.0 { sqrt(e2 / (2.0 * n)) } else { 0.0 };
    let cat_names = ["calm_no_giant", "self_hot_no_giant", "giant_calm", "giant_and_self_hot"];
    let mut cat_map = serde_json::Map::new();
    for c in 0..4 {
        let tot = cat_single_sys[c] + cat_multi_sys[c];
        cat_map.insert(
            cat_names[c].to_string(),
            json!({
                "hosts": cat_hosts[c],
                "host_share_of_kepler_small": cat_hosts[c] / fgk_with_kepler_small.max(1.0),
                "mean_sigma_e": cat_sigma_e_sum[c] / cat_planet_n[c].max(1.0),
                "mean_sigma_i_deg": cat_sigma_i_sum[c] / cat_planet_n[c].max(1.0),
                "det_single_sys": cat_single_sys[c],
                "det_multi_sys": cat_multi_sys[c],
                "single_share": cat_single_sys[c] / tot.max(1.0),
                "share_of_all_det_singles": cat_single_sys[c] / det_all_1.max(1.0),
                "share_of_all_det_multi_planets": cat_multi_n[c] / all_m_n.max(1.0),
                "single_rayleigh": ray(cat_single_e2[c], cat_single_n[c]),
                "multi_rayleigh": ray(cat_multi_e2[c], cat_multi_n[c]),
            }),
        );
    }
    let mult_names = ["n_1", "n_2", "n_3", "n_4plus"];
    let mut mult_map = serde_json::Map::new();
    for m in 0..4 {
        let tot = mult_single_sys[m] + mult_multi_sys[m];
        mult_map.insert(
            mult_names[m].to_string(),
            json!({
                "hosts": mult_hosts[m],
                "host_share": mult_hosts[m] / fgk_with_kepler_small.max(1.0),
                "single_share": mult_single_sys[m] / tot.max(1.0),
                "share_of_all_det_singles": mult_single_sys[m] / det_all_1.max(1.0),
                "share_of_all_det_multi_sys": mult_multi_sys[m] / det_all_m.max(1.0),
                "single_rayleigh": ray(mult_single_e2[m], mult_single_n[m]),
                "multi_rayleigh": ray(mult_multi_e2[m], mult_multi_n[m]),
            }),
        );
    }

    let p_labels = ["5_10d", "10_40d", "40_160d", "160_400d"];
    let mut p_map = serde_json::Map::new();
    for i in 0..4 {
        p_map.insert(
            p_labels[i].to_string(),
            json!({
                "single_share_of_det": det_s_p[i] / all_s_n.max(1.0),
                "single_rayleigh": ray(det_s_pe2[i], det_s_p[i]),
                "multi_share_of_det": det_m_p[i] / all_m_n.max(1.0),
                "multi_rayleigh": ray(det_m_pe2[i], det_m_p[i]),
            }),
        );
    }

    let m_unsup = (m_hosts - m_suppressed).max(1.0);
    let fgk_unsup = (fgk_hosts - fgk_suppressed).max(1.0);
    json!({
        "seeds": format!("{seed_start}..{seed_end}"),
        "m_dwarf_funnel": {
            "hosts": m_hosts,
            "suppressed_frac": m_suppressed / m_hosts.max(1.0),
            "unsup_with_proposed_small_frac": m_nonzero_proposed / m_unsup,
            "unsup_with_placed_small_frac": m_nonzero_placed / m_unsup,
            "hot_frac_of_unsup": m_hot_hosts / m_unsup,
            "per_all_m_host": {
                "expected_input_mean_unsup": m_expected / m_unsup,
                "proposed": m_proposed / m_hosts,
                "placed": m_placed / m_hosts,
                "placement_drop_frac": 1.0 - m_placed / m_proposed.max(1.0),
                "after_prim_giant_clear": m_after_prim / m_hosts,
                "after_pre_sculpt": m_after_pre / m_hosts,
                "after_post_sculpt": m_after_post / m_hosts,
                "sculpt_mergers": m_mergers / m_hosts,
                "sculpt_ejections": m_ejections / m_hosts,
                "cold_direct_encounters": m_cold_direct / m_hosts,
                "stirred_direct_encounters": m_stirred_direct / m_hosts,
                "pu_wu_events": m_pu_wu / m_hosts,
                "amd_exceedances": m_amd_ex / m_hosts,
                "mean_max_cluster_len_unsup": m_max_cl / m_unsup,
                "final_all_small": m_final_all / m_hosts,
                "final_lt1_rearth": m_final_lt1 / m_hosts,
                "final_1_4_lt200d": m_final_1_4_lt200 / m_hosts,
                "final_ge4_rearth": m_final_ge4 / m_hosts,
            },
            "final_all_by_pbin_per_m": m_final_pbin.iter().map(|x| x / m_hosts).collect::<Vec<_>>(),
            "final_1_4_by_pbin_per_m": m_final_1_4_pbin.iter().map(|x| x / m_hosts).collect::<Vec<_>>(),
        },
        "fgk_kepler": {
            "hosts": fgk_hosts,
            "suppressed_frac": fgk_suppressed / fgk_hosts.max(1.0),
            "with_kepler_small_frac": fgk_with_kepler_small / fgk_hosts.max(1.0),
            "proposed_per_unsup": fgk_proposed / fgk_unsup,
            "placed_per_unsup": fgk_placed / fgk_unsup,
            "placement_drop_frac": 1.0 - fgk_placed / fgk_proposed.max(1.0),
            "mergers_per_unsup": fgk_mergers / fgk_unsup,
            "ejections_per_unsup": fgk_ejections / fgk_unsup,
            "cold_direct_per_unsup": fgk_cold_direct / fgk_unsup,
            "stirred_direct_per_unsup": fgk_stirred_direct / fgk_unsup,
            "pu_wu_per_unsup": fgk_pu_wu / fgk_unsup,
            "amd_exceedances_per_unsup": fgk_amd_ex / fgk_unsup,
            "overall_centre_all": {
                "single_share": det_all_1 / (det_all_1 + det_all_m).max(1.0),
                "single_rayleigh": ray(all_s_e2, all_s_n),
                "multi_rayleigh": ray(all_m_e2, all_m_n),
            },
            "overall_centre_small_only": {
                "single_share": det_smallc_1 / (det_smallc_1 + det_smallc_m).max(1.0),
                "single_rayleigh": ray(sc_s_e2, sc_s_n),
                "multi_rayleigh": ray(sc_m_e2, sc_m_n),
            },
            "by_dynamical_category": Value::Object(cat_map),
            "by_intrinsic_multiplicity": Value::Object(mult_map),
            "by_period_band": Value::Object(p_map),
        }
    })
}

/// Phase 4b / Cluster 2 outer-system diagnostic audit: provenance-resolved Poleski/Cassan/seam
/// breakdowns by host mass, suppression/truncation/placement funnels, circumbinary geometric
/// parking feasibility, and frozen-4a + guardrail cross-checks.
pub fn outer_audit(seed_start: u64, seed_count: u64) -> Value {
    use gx_core::Rng;
    use gx_system::outer::{
        OuterProvenance, OuterTrace, draw_projected_separation, einstein_scale_au, holman_wiegert_p_type, system_bodies_traced,
    };
    use gx_system::planets::{EARTH_PER_JUPITER, EARTH_PER_SUN, host_suppressed, stability_limits};
    use libm::pow;
    use std::collections::HashMap;

    const Q_BREAK: f64 = 1.7e-4;
    const PROJ_REPS: usize = 10;
    let q_density = |low: f64, high: f64, mass: f64| -> f64 {
        let integral = |a: f64, b: f64, k: f64| (pow(b, k) - pow(a, k)) / (k * libm::log(10.0));
        let (lo, hi) = (low / (mass * EARTH_PER_SUN), high / (mass * EARTH_PER_SUN));
        let mut total = 0.0;
        for (a, b, k) in [(lo, hi.min(Q_BREAK), 0.6), (lo.max(Q_BREAK), hi, -0.93)] {
            if b > a {
                total += integral(a / Q_BREAK, b / Q_BREAK, k);
            }
        }
        total
    };
    let fgk = |k: Kind| matches!(k, Kind::F | Kind::G | Kind::K);
    let mass_bin = |m: f64| -> usize {
        if m < 0.3 { 0 } else if m < 0.6 { 1 } else if m < 0.8 { 2 } else { 3 }
    };
    let prov_idx = |p: OuterProvenance| -> usize {
        match p {
            OuterProvenance::Frozen4a => 0,
            OuterProvenance::Cold => 1,
            OuterProvenance::MicrolensingGiant => 2,
            OuterProvenance::WideGiant => 3,
            OuterProvenance::WideIceGiant => 4,
            _ => 5,
        }
    };
    let prov_names = ["frozen_4a", "cold", "microlensing_giant", "wide_giant", "wide_ice_giant", "other"];
    let bin_names = ["0.14_0.30", "0.30_0.60", "0.60_0.80", "0.80_1.00"];

    let grid = StellarGrid::get();
    let seed_end = seed_start.checked_add(seed_count).expect("seed range overflow");

    let mut hosts = [0.0_f64; 4];
    let mut suppressed = [0.0_f64; 4];
    let mut trunc_lt_2re = [0.0_f64; 4];
    let mut poleski_by_prov = [[0.0_f64; 6]; 4];
    let mut leak_lt2 = [0.0_f64; 4];
    let mut leak_gt6 = [0.0_f64; 4];
    let mut cassan_by_prov = [[0.0_f64; 6]; 4];
    let mut seam = [(0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64); 4];
    let mut seam_above_prov = [[0.0_f64; 6]; 4];
    let mut seam_below_prov = [[0.0_f64; 6]; 4];

    let mut rec_totals: HashMap<String, u64> = HashMap::new();
    let (mut shine_hit, mut shine_n, mut gpies_hit, mut gpies_n) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let (mut fgk_rv_hosts, mut fgk_rv_2_8_4a, mut fgk_rv_2_8_outer, mut fgk_rv_8_32_4a, mut fgk_rv_8_32_outer) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let (mut wd_hit, mut wd_n) = (0.0_f64, 0.0_f64);
    let (mut cb_all_hosts, mut cb_total, mut cb_access, mut cb_6_10, mut cb_gt_10) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let (mut cb_pre_all_6_10, mut cb_pre_mig_6_10, mut cb_access_pre_mig_6_10, mut cb_pre_all_gt_10) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let (mut cb_q_park_att, mut cb_q_park_plac, mut cb_q_ejected) = (0u64, 0u64, 0u64);
    let mut frozen_4a_checksum: u64 = 0;

    for seed in seed_start..seed_end {
        let mut proj_rng = Rng::keyed(seed, b"outer audit proj", &[]);
        for sys in systems(seed, 25.0) {
            if sys.members[0].initial_mass < 0.075 {
                continue;
            }
            let mut trace = OuterTrace::default();
            let bodies = system_bodies_traced(seed, &sys.members, &sys.stars, grid, &mut trace);
            for (k, v) in &trace.record {
                *rec_totals.entry(k.clone()).or_default() += *v;
            }
            let limits = stability_limits(&sys.members);
            for (birth, star) in sys.members.iter().zip(&sys.stars) {
                let comp = vec![birth.component];
                let entry = bodies.get(&comp).unwrap();
                let provs = trace.provenances.get(&comp).map(Vec::as_slice).unwrap_or(&[]);

                for (p, &prov) in entry.planets.iter().zip(provs) {
                    if prov == OuterProvenance::Frozen4a {
                        frozen_4a_checksum = frozen_4a_checksum.wrapping_add(p.semimajor_au.to_bits() ^ p.mass_earth.to_bits().rotate_left(17));
                    }
                }

                if (0.14..1.0).contains(&birth.initial_mass) && matches!(star.kind, Kind::M | Kind::K | Kind::G | Kind::F) {
                    let b = mass_bin(birth.initial_mass);
                    hosts[b] += 1.0;
                    if host_suppressed(seed, birth, &sys.members) {
                        suppressed[b] += 1.0;
                    }
                    let limit = limits[birth.component as usize].0;
                    if limit < 2.0 * einstein_scale_au(birth.initial_mass) {
                        trunc_lt_2re[b] += 1.0;
                    }
                    for (p, &prov) in entry.planets.iter().zip(provs) {
                        let pi = prov_idx(prov);
                        if (0.3 * EARTH_PER_JUPITER..10.0 * EARTH_PER_JUPITER).contains(&p.mass_earth) && (0.5..10.0).contains(&p.semimajor_au) {
                            cassan_by_prov[b][pi] += 1.0;
                        }
                        let q = p.mass_earth / (birth.initial_mass * EARTH_PER_SUN);
                        if 1e-4 < q && q < 0.033 {
                            for _ in 0..PROJ_REPS {
                                let sep = draw_projected_separation(&mut proj_rng, p.semimajor_au, birth.initial_mass);
                                if sep < 2.0 {
                                    leak_lt2[b] += 1.0 / PROJ_REPS as f64;
                                } else if sep < 6.0 {
                                    poleski_by_prov[b][pi] += 1.0 / PROJ_REPS as f64;
                                } else {
                                    leak_gt6[b] += 1.0 / PROJ_REPS as f64;
                                }
                            }
                        }
                        if (0.5..10.0).contains(&p.semimajor_au) {
                            if (20.0..30.0).contains(&p.mass_earth) {
                                seam[b].1 += 1.0;
                                seam_below_prov[b][pi] += 1.0;
                            } else if (30.0..45.0).contains(&p.mass_earth) {
                                seam[b].0 += 1.0;
                                seam_above_prov[b][pi] += 1.0;
                            }
                        }
                    }
                    seam[b].2 += q_density(30.0, 45.0, birth.initial_mass);
                    seam[b].3 += q_density(20.0, 30.0, birth.initial_mass);
                }

                // Assembled-catalogue Fulton FGK RV giant check (0.8–1.5 M☉, M sin i >= 30 M⊕).
                if (0.8..1.5).contains(&birth.initial_mass) && fgk(star.kind) {
                    fgk_rv_hosts += 1.0;
                    for (p, &prov) in entry.planets.iter().zip(provs) {
                        if p.population == gx_system::planets::Population::Giant && p.minimum_mass_earth() >= 30.0 {
                            if (2.0..8.0).contains(&p.semimajor_au) {
                                if prov == OuterProvenance::Frozen4a { fgk_rv_2_8_4a += 1.0; } else { fgk_rv_2_8_outer += 1.0; }
                            } else if (8.0..32.0).contains(&p.semimajor_au) {
                                if prov == OuterProvenance::Frozen4a { fgk_rv_8_32_4a += 1.0; } else { fgk_rv_8_32_outer += 1.0; }
                            }
                        }
                    }
                }

                let imaging = |lo: f64, hi: f64| entry.planets.iter().any(|p| (2.0 * EARTH_PER_JUPITER..13.0 * EARTH_PER_JUPITER).contains(&p.mass_earth) && (lo..hi).contains(&p.semimajor_au));
                if fgk(star.kind) {
                    shine_n += 1.0;
                    shine_hit += f64::from(imaging(10.0, 100.0));
                }
                if birth.initial_mass < 1.5 && (fgk(star.kind) || star.kind == Kind::M) {
                    gpies_n += 1.0;
                    gpies_hit += f64::from(imaging(3.0, 100.0));
                }
                if star.kind == Kind::WhiteDwarf {
                    wd_n += 1.0;
                    wd_hit += f64::from(!entry.belts.is_empty() || !entry.planets.is_empty());
                }
            }

            cb_all_hosts += trace.cb_audit.len() as f64;
            let primary = sys.stars[0].kind;
            if let Some(pair) = bodies.get(&[0, 1])
                && let Some(orbit) = sys.members[1].orbit.as_ref()
                && orbit.period_days < 100.0
                && (fgk(primary) || primary == Kind::M)
            {
                cb_total += 1.0;
                let (m0, m1) = (sys.members[0].initial_mass, sys.members[1].initial_mass);
                let a_crit = holman_wiegert_p_type(orbit.semimajor_au, orbit.eccentricity, m0.min(m1) / (m0 + m1));
                let p_park_min = orbit.period_days * pow(1.1 * a_crit / orbit.semimajor_au.max(1e-9), 1.5);
                let accessible = p_park_min < 300.0;
                if accessible {
                    cb_access += 1.0;
                }
                if pair.planets.iter().any(|p| (6.0..10.0).contains(&p.radius_earth) && p.period_days < 300.0) {
                    cb_6_10 += 1.0;
                }
                if pair.planets.iter().any(|p| p.radius_earth >= 10.0 && p.period_days < 300.0) {
                    cb_gt_10 += 1.0;
                }
                if let Some(st) = trace.cb_audit.get(&vec![0, 1]) {
                    if st.pre_all_6_10 > 0 {
                        cb_pre_all_6_10 += 1.0;
                    }
                    if st.pre_mig_6_10 > 0 {
                        cb_pre_mig_6_10 += 1.0;
                        if accessible {
                            cb_access_pre_mig_6_10 += 1.0;
                        }
                    }
                    if st.pre_all_gt_10 > 0 {
                        cb_pre_all_gt_10 += 1.0;
                    }
                    cb_q_park_att += st.park_attempted;
                    cb_q_park_plac += st.park_placed;
                    cb_q_ejected += st.cavity_ejected;
                }
            }
        }
    }

    let total_hosts: f64 = hosts.iter().sum();
    let format_prov = |arr: &[f64; 6], denom: f64| {
        let mut m = serde_json::Map::new();
        let d = denom.max(1.0);
        for (i, &name) in prov_names.iter().enumerate() {
            m.insert(name.to_string(), json!(arr[i] / d));
        }
        m.insert("total".to_string(), json!(arr.iter().sum::<f64>() / d));
        Value::Object(m)
    };
    let mut by_mass = serde_json::Map::new();
    let (mut tot_pol, mut tot_cas) = ([0.0_f64; 6], [0.0_f64; 6]);
    let mut tot_seam = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    for b in 0..4 {
        for i in 0..6 {
            tot_pol[i] += poleski_by_prov[b][i];
            tot_cas[i] += cassan_by_prov[b][i];
        }
        tot_seam.0 += seam[b].0;
        tot_seam.1 += seam[b].1;
        tot_seam.2 += seam[b].2;
        tot_seam.3 += seam[b].3;
        let h = hosts[b].max(1.0);
        let s_ratio = if seam[b].1 > 0.0 && seam[b].2 > 0.0 && seam[b].3 > 0.0 {
            (seam[b].0 / seam[b].1) / (seam[b].2 / seam[b].3)
        } else {
            0.0
        };
        by_mass.insert(
            bin_names[b].to_string(),
            json!({
                "hosts": hosts[b],
                "suppressed_frac": suppressed[b] / h,
                "truncated_lt_2re_frac": trunc_lt_2re[b] / h,
                "poleski_2_6": format_prov(&poleski_by_prov[b], h),
                "poleski_leak_lt_2": leak_lt2[b] / h,
                "poleski_leak_gt_6": leak_gt6[b] / h,
                "cassan_jupiters": format_prov(&cassan_by_prov[b], h),
                "seam": {
                    "above_30_45": seam[b].0,
                    "above_by_prov": format_prov(&seam_above_prov[b], 1.0),
                    "below_20_30": seam[b].1,
                    "below_by_prov": format_prov(&seam_below_prov[b], 1.0),
                    "exp_above": seam[b].2,
                    "exp_below": seam[b].3,
                    "ratio": s_ratio,
                },
            }),
        );
    }
    let total_seam_ratio = if tot_seam.1 > 0.0 && tot_seam.2 > 0.0 && tot_seam.3 > 0.0 {
        (tot_seam.0 / tot_seam.1) / (tot_seam.2 / tot_seam.3)
    } else {
        0.0
    };
    let funnel = |prefix: &str| {
        let prop = *rec_totals.get(&format!("{prefix}_proposed")).unwrap_or(&0);
        let plac = *rec_totals.get(&format!("{prefix}_placed")).unwrap_or(&0);
        let drop = *rec_totals.get(&format!("{prefix}_dropped")).unwrap_or(&0);
        let ejec = *rec_totals.get(&format!("{prefix}_ejected")).unwrap_or(&0);
        json!({"proposed": prop, "placed": plac, "dropped": drop, "ejected": ejec, "drop_frac": drop as f64 / prop.max(1) as f64})
    };

    json!({
        "seeds": format!("{seed_start}..{seed_end}"),
        "microlensing_hosts_0_14_1_0": total_hosts,
        "overall": {
            "suppressed_frac": suppressed.iter().sum::<f64>() / total_hosts.max(1.0),
            "truncated_lt_2re_frac": trunc_lt_2re.iter().sum::<f64>() / total_hosts.max(1.0),
            "poleski_2_6": format_prov(&tot_pol, total_hosts),
            "poleski_leak_lt_2": leak_lt2.iter().sum::<f64>() / total_hosts.max(1.0),
            "poleski_leak_gt_6": leak_gt6.iter().sum::<f64>() / total_hosts.max(1.0),
            "cassan_jupiters": format_prov(&tot_cas, total_hosts),
            "seam_ratio": total_seam_ratio,
        },
        "by_host_mass": Value::Object(by_mass),
        "placement_funnel": {
            "wide_giant": funnel("wide_giant"),
            "microlensing_giant": funnel("microlensing_giant"),
            "cold": funnel("cold"),
            "wide_ice_giant": funnel("wide_ice_giant"),
        },
        "circumbinary": {
            "qualifying_binaries_lt_100d": cb_total,
            "all_cb_hosts_generated": cb_all_hosts,
            "accessible_p_park_lt_300d_frac": cb_access / cb_total.max(1.0),
            "with_pre_all_6_10_frac": cb_pre_all_6_10 / cb_total.max(1.0),
            "with_pre_mig_6_10_frac": cb_pre_mig_6_10 / cb_total.max(1.0),
            "with_access_and_pre_mig_6_10_frac": cb_access_pre_mig_6_10 / cb_total.max(1.0),
            "with_pre_all_gt_10_frac": cb_pre_all_gt_10 / cb_total.max(1.0),
            "final_6_10_lt_300d_frac": cb_6_10 / cb_total.max(1.0),
            "final_gt_10_lt_300d_frac": cb_gt_10 / cb_total.max(1.0),
            "qualifying_funnel": {
                "park_attempted": cb_q_park_att,
                "park_placed": cb_q_park_plac,
                "cavity_ejected": cb_q_ejected,
            },
            "all_cb_hosts_record": {
                "cb_giant": funnel("cb_giant"),
                "cb_cold_mig": funnel("cb_cold"),
                "cb_cold_outer": funnel("cb_cold_outer"),
                "cb_wide_ice_mig": funnel("cb_wide_ice"),
                "cb_wide_ice_outer": funnel("cb_wide_ice_outer"),
                "cb_small": funnel("cb_small"),
                "cb_wide_giant": funnel("cb_wide_giant"),
            }
        },
        "guardrails": {
            "assembled_fgk_rv_hosts": fgk_rv_hosts,
            "assembled_fgk_giants_2_8_per_100": {
                "frozen_4a": 100.0 * fgk_rv_2_8_4a / fgk_rv_hosts.max(1.0),
                "outer": 100.0 * fgk_rv_2_8_outer / fgk_rv_hosts.max(1.0),
                "total": 100.0 * (fgk_rv_2_8_4a + fgk_rv_2_8_outer) / fgk_rv_hosts.max(1.0),
            },
            "assembled_fgk_giants_8_32_per_100": {
                "frozen_4a": 100.0 * fgk_rv_8_32_4a / fgk_rv_hosts.max(1.0),
                "outer": 100.0 * fgk_rv_8_32_outer / fgk_rv_hosts.max(1.0),
                "total": 100.0 * (fgk_rv_8_32_4a + fgk_rv_8_32_outer) / fgk_rv_hosts.max(1.0),
            },
            "shine": shine_hit / shine_n.max(1.0),
            "gpies": gpies_hit / gpies_n.max(1.0),
            "white_dwarf_reservoir": wd_hit / wd_n.max(1.0),
            "main_belts_kept": rec_totals.get("main_belts_kept").copied().unwrap_or(0),
            "main_belts_removed": rec_totals.get("main_belts_removed").copied().unwrap_or(0),
            "warm_belts_kept": rec_totals.get("warm_belts_kept").copied().unwrap_or(0),
            "warm_belts_removed": rec_totals.get("warm_belts_removed").copied().unwrap_or(0),
            "belts_depleted": rec_totals.get("belts_depleted").copied().unwrap_or(0),
            "frozen_4a_checksum": format!("{frozen_4a_checksum:#018x}"),
        }
    })
}
