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
