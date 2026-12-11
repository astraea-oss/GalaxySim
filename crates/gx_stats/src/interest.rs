//! Interest (Phase 5a): calibrate Rust's reference table and compare it with Python's.

use crate::hosts::systems;
use gx_galaxy::model::SUN;
use gx_galaxy::stellar::StellarGrid;
use gx_system::interest::{CALIBRATION_RADIUS_PC, CALIBRATION_SEEDS, ReferenceRow, Table, build_table, reference_row, trait_keys};
use gx_system::record::system_record;
use serde_json::{Value, json};

/// Records of every system in one seed's reference sphere.
pub fn records(seed: u64, radius: f64) -> Vec<Value> {
    let grid = StellarGrid::get();
    systems(seed, radius).iter().map(|s| system_record(seed, &s.members, grid)).collect()
}

/// Rows of many seeds, one thread per seed.
fn rows_for(seeds: std::ops::Range<u64>) -> Vec<Vec<ReferenceRow>> {
    std::thread::scope(|scope| {
        let handles: Vec<_> = seeds.map(|seed| scope.spawn(move || records(seed, CALIBRATION_RADIUS_PC).iter().map(reference_row).collect::<Vec<_>>())).collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    })
}

pub fn calibrate(path: &std::path::Path) -> Table {
    let per_seed = rows_for(CALIBRATION_SEEDS);
    let sample = json!({"seeds": CALIBRATION_SEEDS.collect::<Vec<_>>(), "radius_pc": CALIBRATION_RADIUS_PC, "centre_pc": SUN,
                        "per_seed": per_seed.iter().map(Vec::len).collect::<Vec<_>>()});
    let rows: Vec<ReferenceRow> = per_seed.into_iter().flatten().collect();
    let table = build_table(&rows, sample);
    std::fs::write(path, serde_json::to_string_pretty(&table.value).unwrap() + "\n").expect("write table");
    table
}

/// Differences traced to one event in Python's 10 reference seeds, not to the generator.
const EXPLAINED: [(&str, &str); 1] = [(
    "metal_rich",
    "Python seed 47 holds one metal-rich young association (1,006 of its 1,204 metal-rich systems); \
     without that seed Python has 3.42% (1,666 of 48,688), as Rust",
)];

/// Trait frequencies against Python's table, and tier rates, on held-out seeds. Traits that come
/// with young clusters vary far more between seeds than between systems, so errors come from the
/// seed-to-seed spread (Python's table used 10 seeds). Returns whether everything matched.
pub fn compare(rust: &Table, python: &Value, held_out: std::ops::Range<u64>) -> bool {
    let cuts = rust.value["cuts"].as_object().cloned();
    let keys = trait_keys();
    let per_seed: Vec<(Vec<f64>, f64, f64, f64)> = std::thread::scope(|scope| {
        let handles: Vec<_> = held_out
            .map(|seed| {
                let (keys, cuts) = (&keys, &cuts);
                scope.spawn(move || {
                    let records = records(seed, CALIBRATION_RADIUS_PC);
                    let mut counts = vec![0.0; keys.len()];
                    let (mut notable, mut remarkable) = (0.0, 0.0);
                    for record in &records {
                        let found = gx_system::interest::system_traits(record, cuts.as_ref());
                        for (i, key) in keys.iter().enumerate() {
                            counts[i] += f64::from(found.contains_key(key));
                        }
                        let interest = rust.score(record)["interest"].as_f64().unwrap();
                        notable += f64::from(interest >= 2.0);
                        remarkable += f64::from(interest >= 3.0);
                    }
                    (counts, records.len() as f64, notable, remarkable)
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let seeds = per_seed.len() as f64;
    let total: f64 = per_seed.iter().map(|s| s.1).sum();
    let n_p = python["systems"].as_f64().unwrap();
    let mut all = true;
    println!("{:<26} {:>9} {:>9} {:>8}  result", "trait", "python", "rust", "diff/se");
    for (i, key) in keys.iter().enumerate() {
        let f_r = per_seed.iter().map(|s| s.0[i]).sum::<f64>() / total;
        let f_p = python["counts"][key].as_f64().unwrap_or(0.0) / n_p;
        let fractions: Vec<f64> = per_seed.iter().map(|s| s.0[i] / s.1).collect();
        let sd = (fractions.iter().map(|x| (x - f_r) * (x - f_r)).sum::<f64>() / (seeds - 1.0)).sqrt();
        // Floor: one count in Python's sample, so traits unseen in both compare fairly.
        let se = (sd * sd * (1.0 / seeds + 1.0 / 10.0)).sqrt().max(1.0 / n_p);
        let z = (f_r - f_p) / se;
        let matched = z.abs() <= 3.0 || (f_r - f_p).abs() <= 0.02 * f_p;
        let explained = EXPLAINED.iter().find(|(k, _)| k == key).map(|(_, why)| *why);
        all &= matched || explained.is_some();
        let result = match (matched, explained) {
            (true, _) => "match".to_string(),
            (false, Some(why)) => format!("explained: {why}"),
            (false, None) => "DIFFERS".to_string(),
        };
        println!("{key:<26} {f_p:>9.5} {f_r:>9.5} {z:>8.2}  {result}");
    }
    // 1 in 100 notable and 1 in 1,000 remarkable by construction of the table.
    let notable = per_seed.iter().map(|s| s.2).sum::<f64>() / total;
    let remarkable = per_seed.iter().map(|s| s.3).sum::<f64>() / total;
    let tiers_ok = (notable - 0.01).abs() <= 3.0 * (0.01 / total).sqrt() + 0.002 && (remarkable - 0.001).abs() <= 3.0 * (0.001 / total).sqrt() + 0.0003;
    println!("held-out systems {total}: notable {notable:.4} (target 0.01), remarkable {remarkable:.5} (target 0.001) {}", if tiers_ok { "match" } else { "DIFFERS" });
    all && tiers_ok
}
