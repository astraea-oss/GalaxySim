//! Galaxy Sim statistics: the Rust scorecard against the published Python values (I5).
//!
//!     gx_stats scorecard [census|planets|outer|worlds|histories|all] [--seeds N]
//!
//! Writes reports/rust-scorecard.json and exits non-zero if any row differs from Python's
//! Model 27 value by more than 3 standard errors (and 2%).

mod census;
mod histories;
mod hosts;
mod outer;
mod planets;
mod score;
mod worlds;

use serde_json::{Value, json};
use std::path::Path;
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let command = args.first().map(String::as_str).unwrap_or("scorecard");
    let group = args.get(1).filter(|a| !a.starts_with("--")).map(String::as_str).unwrap_or("all");
    let scale: u64 = args
        .iter()
        .position(|a| a == "--seeds")
        .and_then(|i| args.get(i + 1))
        .and_then(|v| v.parse().ok())
        .unwrap_or(4);
    match command {
        "scorecard" => scorecard(group, scale),
        other => {
            eprintln!("unknown command {other}; try: gx_stats scorecard [census|planets|outer|worlds|histories|all] [--seeds N]");
            std::process::exit(2);
        }
    }
}

fn root() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap().parent().unwrap()
}

/// `scale` multiplies Python's seed counts (Rust is fast enough to beat Python's own noise).
fn scorecard(group: &str, scale: u64) {
    let card: Value =
        serde_json::from_str(&std::fs::read_to_string(root().join("reports/scorecard.json")).expect("reports/scorecard.json"))
            .expect("scorecard JSON");
    let mut rows = Vec::new();
    let started = Instant::now();
    if matches!(group, "census" | "all") {
        rows.extend(census::rows(42..42 + 24 * scale, 42..42 + 3 * scale));
        eprintln!("census measured in {:.1} s", started.elapsed().as_secs_f64());
    }
    if matches!(group, "planets" | "all") {
        rows.extend(planets::rows(42..42 + 12 * scale));
        eprintln!("planets measured in {:.1} s", started.elapsed().as_secs_f64());
    }
    if matches!(group, "outer" | "all") {
        rows.extend(outer::rows(42..42 + 8 * scale));
        eprintln!("outer systems measured in {:.1} s", started.elapsed().as_secs_f64());
    }
    if matches!(group, "worlds" | "all") {
        rows.extend(worlds::rows(42..42 + 4 * scale));
        eprintln!("worlds measured in {:.1} s", started.elapsed().as_secs_f64());
    }
    if matches!(group, "histories" | "all") {
        rows.extend(histories::rows(42..42 + 4 * scale));
        eprintln!("histories measured in {:.1} s", started.elapsed().as_secs_f64());
    }
    let (out, all) = score::compare(&rows, &card);
    let path = root().join("reports/rust-scorecard.json");
    let previous: Value = std::fs::read_to_string(&path).ok().and_then(|t| serde_json::from_str(&t).ok()).unwrap_or(json!({}));
    let mut merged: serde_json::Map<String, Value> =
        previous["rows"].as_object().cloned().unwrap_or_default();
    for row in out {
        merged.insert(row["key"].as_str().unwrap().to_string(), row);
    }
    let report = json!({"model_version": gx_galaxy::model::MODEL_VERSION, "seed_scale": scale, "rows": merged});
    std::fs::write(&path, serde_json::to_string_pretty(&report).unwrap() + "\n").expect("write report");
    println!("{} ({})", path.display(), if all { "all rows match Python" } else { "some rows differ" });
    if !all {
        std::process::exit(1);
    }
}
