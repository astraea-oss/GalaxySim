//! Young groups are born in the galaxy's molecular clouds (#64, ADR 0006 and 0008).

use gx_core::units::GAS_PER_HYDROGEN;
use gx_galaxy::clusters::{
    GROUP_TILE_PC, YoungGroup, central_formation_rate, depletion_time_yr, disc_formation_rate, formation_rate, group_surface_density, groups_in_sphere, groups_in_tile,
    measured_formation_rate,
};
use gx_galaxy::medium::{Medium, MolecularCloud, MolecularCloudId, smooth_gas_warp_pc};
use gx_galaxy::model::SUN;
use gx_galaxy::morphology::SOLAR_RADIUS_PC;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::TAU;
use std::sync::{Arc, OnceLock};

const SEED: u64 = 42;

/// Every young group of the galaxy.
fn all_groups() -> &'static [YoungGroup] {
    static ALL: OnceLock<Vec<YoungGroup>> = OnceLock::new();
    ALL.get_or_init(|| (-50..50).flat_map(|tx| (-50..50).flat_map(move |ty| groups_in_tile(SEED, [tx, ty]))).collect())
}

fn medium() -> Arc<Medium> {
    Medium::shared(SEED)
}

fn radius(p: [f64; 3]) -> f64 {
    p[0].hypot(p[1])
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt()
}

#[test]
fn groups_do_not_depend_on_the_order_they_are_asked_for() {
    // One tile from each: a disc cloud's, the central zone's, one near Sol; first alone, then after its neighbours.
    for (seed, tile) in [(11, [-9, 6]), (12, [0, 0]), (13, [16, 0])] {
        let alone = format!("{:?}", groups_in_tile(seed, tile));
        let centre = tile.map(|t| (t as f64 + 0.5) * GROUP_TILE_PC);
        // Seeds 100 to 103 push this one out of memory, so it is drawn again in another order.
        for other in 100..104 {
            groups_in_tile(other, tile);
        }
        groups_in_sphere(seed, [centre[0], centre[1], 0.0], 300.0);
        assert!(alone.len() > 2, "no group in {tile:?}");
        assert_eq!(alone, format!("{:?}", groups_in_tile(seed, tile)));
    }
}

#[test]
fn ids_are_unique_and_find_their_group() {
    let groups = all_groups();
    let ids: BTreeSet<[i64; 3]> = groups.iter().map(|g| g.id).collect();
    assert_eq!(ids.len(), groups.len());
    assert!(groups.iter().all(|g| (0..1 << 32).contains(&g.id[2])), "H II regions' ids hold 32 bits of it");
}

#[test]
fn a_sphere_holds_every_group_that_reaches_into_it() {
    for (centre, reach) in [(SUN, 400.0), ([4500.0, 2300.0, 0.0], 150.0), ([0.0, 100.0, 0.0], 100.0), ([-6000.0, 9000.0, 300.0], 900.0)] {
        let found: BTreeSet<[i64; 3]> = groups_in_sphere(SEED, centre, reach).iter().map(|g| g.id).collect();
        let all: BTreeSet<[i64; 3]> = all_groups().iter().filter(|g| distance(g.center_pc, centre) <= reach + g.radius_pc).map(|g| g.id).collect();
        assert!(!all.is_empty());
        assert_eq!(found, all);
    }
}

#[test]
fn groups_are_born_at_the_cores_of_their_cloud_s_filaments() {
    let medium = medium();
    let (mut at_core, mut checked) = (0, 0);
    for group in all_groups().iter().step_by(1009) {
        let cloud = medium.molecular_cloud(group.cloud).expect("the medium holds the group's cloud");
        assert!(distance(group.birthplace_pc, cloud.centre_pc) < 1.1 * cloud.radius_pc, "{:?} was born outside its cloud", group.id);
        checked += 1;
        at_core += medium.filaments_within(group.birthplace_pc, 0.05).iter().flat_map(|f| &f.cores).any(|c| distance(c.centre_pc, group.birthplace_pc) < 1e-6) as usize;
    }
    // Clouds too quiet for a core give the middle of their heaviest filament.
    assert!(checked > 100 && at_core as f64 > 0.9 * checked as f64, "{at_core} of {checked}");
}

#[test]
fn the_youngest_groups_are_still_embedded_and_older_ones_have_drifted_off() {
    for group in all_groups() {
        let moved = distance(group.center_pc, group.birthplace_pc);
        if group.age_gyr < 0.003 {
            assert_eq!(moved, 0.0);
        } else {
            assert!(moved > 0.0);
        }
    }
    let old: Vec<f64> = all_groups().iter().filter(|g| g.age_gyr > 0.02).map(|g| distance(g.center_pc, g.birthplace_pc)).collect();
    let mean = old.iter().sum::<f64>() / old.len() as f64;
    assert!((60.0..250.0).contains(&mean), "groups over 20 Myr old have moved {mean} pc");
}

#[test]
fn each_cloud_forms_stars_at_its_own_rate() {
    let medium = medium();
    let mut formed: BTreeMap<MolecularCloudId, [f64; 2]> = BTreeMap::new();
    for group in all_groups() {
        formed.entry(group.cloud).or_default()[(group.age_gyr >= 0.003) as usize] += group.target_mass;
    }
    // Clouds of the disc by activity: what they made in the last 2 Myr follows their rate today, and what
    // they made before that their gas over its depletion time.
    let mut clouds: Vec<MolecularCloud> = medium.molecular_clouds().filter(|c| !c.catalogued && c.zone.is_none() && c.mass_solar > 1.0e5).collect();
    clouds.sort_by(|a, b| (a.star_formation_rate / a.mass_solar).total_cmp(&(b.star_formation_rate / b.mass_solar)));
    for (name, part) in [("quiet", &clouds[..clouds.len() * 3 / 4]), ("active", &clouds[clouds.len() * 3 / 4..])] {
        let sum = |k: usize| part.iter().filter_map(|c| formed.get(&c.id)).map(|f| f[k]).sum::<f64>();
        let today: f64 = part.iter().map(|c| c.star_formation_rate).sum();
        let average: f64 = part.iter().map(|c| GAS_PER_HYDROGEN * c.mass_solar / depletion_time_yr(radius(c.centre_pc))).sum();
        assert!((sum(0) / 2.0e6 / today - 1.0).abs() < 0.12, "{name}: {} of {today} M☉/yr today", sum(0) / 2.0e6);
        assert!((sum(1) / 27.0e6 / average - 1.0).abs() < 0.05, "{name}: {} of {average} M☉/yr on average", sum(1) / 27.0e6);
    }
}

#[test]
fn groups_near_sol_come_from_the_catalogued_clouds_at_the_measured_rate() {
    let medium = medium();
    let within = |p: [f64; 3]| (p[0] - SUN[0]).hypot(p[1] - SUN[1]) < 1000.0;
    let older: Vec<&YoungGroup> = all_groups().iter().filter(|g| within(g.birthplace_pc) && g.age_gyr >= 0.003).collect();
    let catalogued = older.iter().filter(|g| medium.molecular_cloud(g.cloud).expect("every group's cloud is in the medium").catalogued).count();
    assert!(catalogued as f64 > 0.95 * older.len() as f64, "{catalogued} of {} older groups come from catalogued clouds", older.len());
    // Quintana, Wright & Martínez García 2025: 2896 M☉ Myr⁻¹ within 1 kpc, against some 8000 at the
    // solar circle's mean.
    let rate = older.iter().map(|g| g.target_mass).sum::<f64>() / 27.0;
    println!("{rate} M☉/Myr within 1 kpc, from {} groups", older.len());
    assert!((1200.0..4500.0).contains(&rate), "{rate} M☉/Myr within 1 kpc");
}

#[test]
fn young_groups_inherit_the_gas_warp() {
    // The warped outer disc on its two sides and across the line of nodes: groups' mean height is the gas's.
    let mut heights = BTreeMap::<i32, [f64; 3]>::new();
    for g in all_groups().iter().filter(|g| (13_000.0..17_000.0).contains(&radius(g.center_pc))) {
        let sector = (g.center_pc[1].atan2(g.center_pc[0]).rem_euclid(TAU) / TAU * 8.0) as i32;
        let sum = heights.entry(sector).or_default();
        *sum = [sum[0] + g.center_pc[2], sum[1] + smooth_gas_warp_pc(g.center_pc[0], g.center_pc[1]), sum[2] + 1.0];
    }
    let (mut top, mut bottom) = (0.0f64, 0.0f64);
    for (sector, [z, warp, n]) in heights {
        assert!((z / n - warp / n).abs() < 90.0, "sector {sector}: groups at {} pc, gas at {} pc", z / n, warp / n);
        (top, bottom) = (top.max(z / n), bottom.min(z / n));
    }
    assert!(top > 400.0 && bottom < -200.0, "the warp lifts groups to {top} pc and drops them to {bottom} pc");
}

#[test]
fn the_galaxy_forms_stars_as_its_gas_is_depleted() {
    let ring = |r: f64| disc_formation_rate(r) + central_formation_rate(r);
    let step = 25.0;
    let expected: f64 = (0..1000).map(|k| (k as f64 + 0.5) * step).map(|r| 1e-6 * TAU * r * step * ring(r)).sum();
    let drawn = all_groups().iter().map(|g| g.target_mass).sum::<f64>() / 29.0e6;
    // A few hundred giant clouds hold much of the gas, so one galaxy's total scatters by about 6%.
    assert!((drawn / expected - 1.0).abs() < 0.2, "{drawn} M☉/yr of {expected}");
    // The central molecular zone, over its own depletion time.
    let centre: f64 = (0..400).map(|k| k as f64 + 0.5).map(|r| 1e-6 * TAU * r * central_formation_rate(r)).sum();
    assert!((centre / 0.09 - 1.0).abs() < 0.03, "{centre} M☉/yr in the central molecular zone");
    // Outside the bar the gas reproduces the measured profile it was calibrated on.
    for kpc in [6.0, 8.0, 10.0, 12.0] {
        let ratio = disc_formation_rate(1000.0 * kpc) / measured_formation_rate(1000.0 * kpc);
        assert!((ratio - 1.0).abs() < 0.15, "{kpc} kpc: {ratio} of the measured rate");
    }
    // Rings are the mean of the points on them, bar and all, and beyond the inner zones the disc is all.
    for r in [150.0, 1000.0, 3400.0, 4600.0, 5490.0, 5510.0, SOLAR_RADIUS_PC] {
        let mean = (0..5000).map(|k| TAU * (k as f64 + 0.5) / 5000.0).map(|a| formation_rate(r * a.cos(), r * a.sin())).sum::<f64>() / 5000.0;
        assert!((ring(r) / mean - 1.0).abs() < 0.02, "{r} pc: {} over {mean}", ring(r));
    }
}

#[test]
fn the_expected_density_is_the_drawn_one() {
    let step = 100.0;
    let (mut expected, mut drawn) = (0.0, 0.0);
    for i in -120..120 {
        for j in -120..120 {
            let (x, y) = ((i as f64 + 0.5) * step, (j as f64 + 0.5) * step);
            if (9000.0..12_000.0).contains(&x.hypot(y)) {
                expected += group_surface_density(x, y) * step * step;
            }
        }
    }
    drawn += all_groups().iter().filter(|g| (9000.0..12_000.0).contains(&radius(g.birthplace_pc))).count() as f64;
    assert!((drawn / expected - 1.0).abs() < 0.1, "{drawn} groups of {expected}");
}

#[test]
fn massive_system_births_preserves_low_mass_runaways_from_disrupted_supernovae() {
    use gx_galaxy::clusters::{massive_system_births, member_births};
    let mut saw_low_mass_runaway = false;
    for group in all_groups().iter().filter(|g| g.age_gyr >= 0.01 && g.target_mass >= 1000.0).take(150) {
        let strict = member_births(group, 8.0);
        let with_runaways = massive_system_births(group, 8.0);
        assert!(strict.iter().all(|b| b.initial_mass >= 8.0));
        if with_runaways.iter().any(|b| b.initial_mass < 8.0 && b.evolution.runaway.is_some()) {
            saw_low_mass_runaway = true;
            break;
        }
    }
    assert!(saw_low_mass_runaway, "expected at least one young group with a < 8 M☉ runaway from a disrupted massive binary");
}
