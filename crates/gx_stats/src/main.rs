//! Galaxy Sim statistics: the Rust scorecard against the published Python values (I5).
//!
//!     gx_stats scorecard [census|structure|planets|outer|worlds|histories|medium|sky|non_visible_bands|outside_view|other_galaxies|all] [--seeds N]
//!     gx_stats sky-postcards | sky-budget [--all-bands] | medium-budget
//!     gx_stats star-formation         # the young-group rows of the medium, galaxy by galaxy
//!     gx_stats prepare-colours [DIR]  # data/mist_colours.bin.gz from the MIST BC tables in DIR (default downloads/mist)
//!     gx_stats prepare-ultraviolet [DIR]  # data/mist_ultraviolet.bin.gz from the MIST GALEX tables in DIR (default downloads/mist/galex)
//!     gx_stats calibrate-planets      # data/planet_calibration.json (12 small-planet rounds)
//!     gx_stats packing-sweep          # M-dwarf 80-160 d packing headroom sweep on calibration seeds
//!     gx_stats small-audit [--seed-start N] [--seeds N]
//!     gx_stats giant-audit [--seed-start N] [--seeds N]
//!     gx_stats calibrate-interest     # data/interest_reference.json from the reference sample
//!     gx_stats interest               # trait rates against Python's table, tiers on held-out seeds
//!     gx_stats region RADIUS_LY OUTPUT [--seed N]
//!     gx_stats cascade [--samples N]  # Phase 5c.1 companion cascade prototype (reports/companion-cascade.json)
//!     gx_stats outcomes               # Phase 5b.2 pair evolution off vs on (reports/binary-outcomes.json)
//!     gx_stats dust                   # Phase 5c.3 infrared excesses and belts (reports/dust.json)
//!     gx_stats binaries               # Phase 5b.0 interaction census (reports/binary-interactions.json)
//!     gx_stats map navigation --write prototype/galaxy_map/galaxy_navigation.json
//!     gx_stats prepare-dust-emission  # data/dust_emission.json from Draine's grain tables (downloads/draine)
//!     gx_stats reduce-clouds [--explore]  # by hand only: dust maps → data/catalogued_clouds.json
//!     gx_stats reduce-remnants  # by hand only: Green 2024 + distances → data/catalogued_remnants.json
//!     gx_stats reduce-bubble              # by hand only: Edenhofer 2024 → data/local_bubble.json
//!     gx_stats reduce-local               # by hand only: Linsky 2022, Launhardt 2010 → data/local_clouds.json
//!     gx_stats reduce-nebular             # by hand only: Cloudy grids → data/nebular_lines.json
//!     gx_stats reduce-plasma              # by hand only: Cloudy hot plasma → data/hot_plasma.json
//!     gx_stats reduce-xuv                 # by hand only: ROSAT and GALEX maps → non_visible_bands targets
//!     gx_stats reduce-radio               # by hand only: HI4PI, Dame, Haslam, WMAP, Fermi → region means for data/published_targets.json
//!
//! Writes reports/rust-scorecard.json and exits non-zero if any row differs from Python's
//! Model 27 value by more than 3 standard errors (and 2%).

mod binaries;
mod cascade;
mod colours;
mod outcomes;
mod census;
mod download;
mod dust;
mod dust_emission;
mod fits;
mod histories;
mod hosts;
mod medium;
mod medium_dust;
mod medium_scattering;
mod non_visible;
mod non_visible_xuv;
mod sky;
mod interest;
mod other_galaxies;
mod outer;
mod outside;
mod planets;
mod reduce;
mod reduce_remnants;
mod reduce_bubble;
mod reduce_local;
mod reduce_nebular;
mod reduce_plasma;
mod reduce_xuv;
mod reduce_radio;
mod score;
mod segment;
mod structure;
mod worlds;

use serde_json::{Value, json};
use std::path::Path;
use std::time::Instant;

fn parse_audit_args(args: &[String], cmd: &str, default_start: u64, default_count: u64) -> (u64, u64) {
    let mut seed_start = default_start;
    let mut seed_count = default_count;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seed-start" if i + 1 < args.len() => {
                seed_start = args[i + 1].parse().expect("seed-start");
                i += 2;
            }
            "--seeds" if i + 1 < args.len() => {
                seed_count = args[i + 1].parse().expect("seeds");
                i += 2;
            }
            other => {
                eprintln!("unknown {cmd} flag {other}");
                std::process::exit(2);
            }
        }
    }
    if seed_count == 0 {
        eprintln!("{cmd}: --seeds must be >= 1");
        std::process::exit(2);
    }
    if seed_start.checked_add(seed_count).is_none() {
        eprintln!("{cmd}: seed range overflow ({seed_start} + {seed_count})");
        std::process::exit(2);
    }
    (seed_start, seed_count)
}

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
        "sky-budget" => sky::budget(&args[1..]),
        "medium-budget" => medium::budget(),
        "star-formation" => medium::star_formation::print_each(),
        "reduce-clouds" => reduce::run(root(), &args[1..]),
        "prepare-dust-emission" => dust_emission::prepare(root()),
        "reduce-remnants" => reduce_remnants::run(root()),
        "reduce-bubble" => reduce_bubble::run(root(), &args[1..]),
        "reduce-local" => reduce_local::run(root(), &args[1..]),
        "reduce-nebular" => reduce_nebular::run(root()),
        "reduce-plasma" => reduce_plasma::run(root()),
        "reduce-xuv" => reduce_xuv::run(root()),
        "reduce-radio" => reduce_radio::run(root(), &args[1..]),
        "prepare-colours" => colours::prepare(Path::new(args.get(1).map(String::as_str).unwrap_or("downloads/mist"))),
        "prepare-ultraviolet" => colours::prepare_ultraviolet(Path::new(args.get(1).map(String::as_str).unwrap_or("downloads/mist/galex"))),
        "sky-postcards" => sky::postcards(),
        "scorecard" => {
            if scale == 0 {
                eprintln!("scorecard: --seeds must be >= 1");
                std::process::exit(2);
            }
            scorecard(group, scale);
        }
        "map" => {
            // gx_stats map COMMAND ARGS… [--write PATH]: the galaxy map's data (see gx_system::map::run).
            let mut rest: Vec<String> = args[1..].to_vec();
            let write = rest.iter().position(|a| a == "--write").map(|i| {
                let path = rest.remove(i + 1);
                rest.remove(i);
                path
            });
            let started = Instant::now();
            let result = gx_system::map::run(&rest);
            let text = serde_json::to_string(&result).unwrap();
            match write {
                Some(path) => {
                    std::fs::write(&path, text + "\n").expect("write map data");
                    eprintln!("{path} in {:.1} s", started.elapsed().as_secs_f64());
                }
                None => println!("{text}"),
            }
            if result.get("error").is_some() {
                std::process::exit(1);
            }
        }
        "region" => {
            // gx_stats region RADIUS_LY OUTPUT [--seed N]: real Sol plus generated systems around it.
            let radius: f64 = args.get(1).and_then(|v| v.parse().ok()).expect("radius in ly");
            let output = args.get(2).expect("output path");
            let seed: u64 = args.iter().position(|a| a == "--seed").and_then(|i| args.get(i + 1)).and_then(|v| v.parse().ok()).unwrap_or(42);
            let pack = gx_system::export::region_pack(seed, radius);
            std::fs::write(output, serde_json::to_string(&pack).unwrap() + "\n").expect("write region");
            println!("{output}: {} systems", pack["systems"].as_array().unwrap().len());
        }
        "binaries" => {
            let started = Instant::now();
            let report = binaries::report();
            let path = root().join("reports/binary-interactions.json");
            std::fs::write(&path, serde_json::to_string_pretty(&report).unwrap() + "\n").expect("write report");
            println!("{}", serde_json::to_string_pretty(&report).unwrap());
            eprintln!("{} in {:.1} s", path.display(), started.elapsed().as_secs_f64());
        }
        "outcomes" => {
            let started = Instant::now();
            let report = outcomes::report();
            let path = root().join("reports/binary-outcomes.json");
            std::fs::write(&path, serde_json::to_string_pretty(&report).unwrap() + "\n").expect("write report");
            println!("{}", serde_json::to_string_pretty(&report).unwrap());
            eprintln!("{} in {:.1} s", path.display(), started.elapsed().as_secs_f64());
        }
        "giants" => {
            let report = dust::giants_report();
            std::fs::write(root().join("reports/giants.json"), serde_json::to_string_pretty(&report).unwrap() + "\n").expect("write report");
            println!("{}", serde_json::to_string_pretty(&report).unwrap());
        }
        "giant-audit" => {
            let (seed_start, seed_count) = parse_audit_args(&args, "giant-audit", 42, 16);
            let started = Instant::now();
            let report = dust::giant_audit(seed_start, seed_count);
            println!("{}", serde_json::to_string_pretty(&report).unwrap());
            eprintln!("giant-audit in {:.1} s", started.elapsed().as_secs_f64());
        }
        "small-audit" => {
            let (seed_start, seed_count) = parse_audit_args(&args, "small-audit", 42, 8);
            let started = Instant::now();
            let report = dust::small_audit(seed_start, seed_count);
            println!("{}", serde_json::to_string_pretty(&report).unwrap());
            eprintln!("small-audit in {:.1} s", started.elapsed().as_secs_f64());
        }
        "outer-audit" => {
            let (seed_start, seed_count) = parse_audit_args(&args, "outer-audit", 42, 8);
            let started = Instant::now();
            let report = dust::outer_audit(seed_start, seed_count);
            println!("{}", serde_json::to_string_pretty(&report).unwrap());
            eprintln!("outer-audit in {:.1} s", started.elapsed().as_secs_f64());
        }
        "packing-sweep" => {
            let started = Instant::now();
            let grid = gx_galaxy::stellar::StellarGrid::get();
            let seeds: Vec<u64> = (9000..9008).collect();
            let mut hosts = Vec::new();
            for &seed in &seeds {
                for members in gx_galaxy::group_systems(gx_galaxy::neighbourhood(seed, 25.0, gx_galaxy::model::SUN)) {
                    for birth in members.iter().filter(|b| b.initial_mass >= 0.075 && b.initial_mass < 0.6) {
                        hosts.push((seed, birth.clone(), members.clone(), grid.evolve(birth)));
                    }
                }
            }
            let report = gx_system::planets::m_dwarf_packing_sweep(&hosts);
            println!("{}", serde_json::to_string_pretty(&report).unwrap());
            eprintln!("packing-sweep in {:.1} s ({} M-dwarf candidates)", started.elapsed().as_secs_f64(), hosts.len());
        }
        "dust" => {
            let report = dust::report();
            std::fs::write(root().join("reports/dust.json"), serde_json::to_string_pretty(&report).unwrap() + "\n").expect("write report");
            println!("{}", serde_json::to_string_pretty(&report).unwrap());
        }
        "calibrate-planets" => {
            // Re-solve the planet input weights against the occurrence targets (seeds 9000–9007,
            // never used by the benchmarks) and measure the 32–300 au scattered-giant residual over
            // 64 disjoint calibration seeds (9000–9063); rebuild afterwards so the generator embeds them.
            let started = Instant::now();
            let grid = gx_galaxy::stellar::StellarGrid::get();
            let seeds: Vec<u64> = (9000..9008).collect();
            let mut hosts = Vec::new();
            for &seed in &seeds {
                for members in gx_galaxy::group_systems(gx_galaxy::neighbourhood(seed, 25.0, gx_galaxy::model::SUN)) {
                    for birth in members.iter().filter(|b| b.initial_mass >= 0.075) {
                        hosts.push((seed, birth.clone(), members.clone(), grid.evolve(birth)));
                    }
                }
            }
            let mut wide_hosts: Vec<_> = hosts
                .iter()
                .filter(|h| (0.8..1.5).contains(&h.1.initial_mass))
                .cloned()
                .collect();
            for seed in 9008..9064 {
                for members in gx_galaxy::group_systems(gx_galaxy::neighbourhood(seed, 25.0, gx_galaxy::model::SUN)) {
                    for birth in members.iter().filter(|b| (0.8..1.5).contains(&b.initial_mass)) {
                        wide_hosts.push((seed, birth.clone(), members.clone(), grid.evolve(birth)));
                    }
                }
            }
            let mut result = gx_system::planets::calibrate(&hosts, &wide_hosts, 12);
            result["seeds"] = serde_json::json!(seeds);
            result["wide_seeds"] = serde_json::json!("9000..9064");
            let path = root().join("data/planet_calibration.json");
            std::fs::write(&path, serde_json::to_string_pretty(&result).unwrap() + "\n").expect("write calibration");
            println!("{}", serde_json::to_string_pretty(&result).unwrap());
            eprintln!("{} in {:.1} s ({} hosts, {} wide-survey candidates); rebuild to embed it", path.display(), started.elapsed().as_secs_f64(), hosts.len(), wide_hosts.len());
        }
        "cascade" => {
            let started = Instant::now();
            let samples: u64 = args.iter().position(|a| a == "--samples").and_then(|i| args.get(i + 1)).and_then(|v| v.parse().ok()).unwrap_or(20_000);
            let report = cascade::report(samples);
            let path = root().join("reports/companion-cascade.json");
            std::fs::write(&path, serde_json::to_string_pretty(&report).unwrap() + "\n").expect("write report");
            eprintln!("{} in {:.1} s", path.display(), started.elapsed().as_secs_f64());
        }
        "calibrate-interest" => {
            let started = Instant::now();
            let table = interest::calibrate(&root().join("data/interest_reference.json"));
            eprintln!("{} reference systems in {:.1} s", table.systems(), started.elapsed().as_secs_f64());
        }
        "interest" => {
            let rust = gx_system::interest::Table::from_value(
                serde_json::from_str(&std::fs::read_to_string(root().join("data/interest_reference.json")).unwrap()).unwrap(),
            )
            .expect("run gx_stats calibrate-interest first");
            let python: Value = serde_json::from_str(
                &std::fs::read_to_string(root().join("data/reference/python_interest_reference.json")).expect("Python's interest table"),
            )
            .unwrap();
            if !interest::compare(&rust, &python, 52..112) {
                std::process::exit(1);
            }
        }
        other => {
            eprintln!("unknown command {other}; try: gx_stats scorecard [census|structure|planets|outer|worlds|histories|medium|sky|non_visible_bands|outside_view|other_galaxies|all] [--seeds N] | reduce-remnants | sky-postcards | sky-budget [--all-bands] | medium-budget | star-formation | binaries | cascade [--samples N] | outcomes | dust | giants | giant-audit [--seed-start N] [--seeds N] | small-audit [--seed-start N] [--seeds N] | outer-audit [--seed-start N] [--seeds N] | packing-sweep | calibrate-planets | calibrate-interest | interest | region RADIUS_LY OUTPUT [--seed N] | map COMMAND ARGS… [--write PATH] | prepare-colours [DIR] | prepare-ultraviolet [DIR] | prepare-dust-emission | reduce-clouds [--explore] | reduce-bubble | reduce-local | reduce-radio | reduce-nebular | reduce-plasma | reduce-xuv");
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
    if matches!(group, "structure" | "all") {
        rows.extend(structure::rows());
        eprintln!("outer disc measured in {:.1} s", started.elapsed().as_secs_f64());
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
    if matches!(group, "medium" | "all") {
        rows.extend(medium::rows());
        eprintln!("medium measured in {:.1} s", started.elapsed().as_secs_f64());
    }
    if matches!(group, "sky" | "all") {
        rows.extend(sky::rows());
        eprintln!("sky measured in {:.1} s", started.elapsed().as_secs_f64());
    }
    if matches!(group, "non_visible_bands" | "all") {
        rows.extend(non_visible::rows());
        rows.extend(non_visible_xuv::rows());
        eprintln!("non-visible bands measured in {:.1} s", started.elapsed().as_secs_f64());
    }
    if matches!(group, "outside_view" | "all") {
        rows.extend(outside::rows());
        eprintln!("outside view measured in {:.1} s", started.elapsed().as_secs_f64());
    }
    if matches!(group, "other_galaxies" | "all") {
        rows.extend(other_galaxies::rows());
        eprintln!("other galaxies measured in {:.1} s", started.elapsed().as_secs_f64());
    }
    let targets: Value = serde_json::from_str(&std::fs::read_to_string(root().join("data/published_targets.json")).expect("data/published_targets.json"))
        .expect("published targets JSON");
    let (out, all) = score::compare(&rows, &card, &targets);
    let path = root().join("reports/rust-scorecard.json");
    let previous: Value = std::fs::read_to_string(&path).ok().and_then(|t| serde_json::from_str(&t).ok()).unwrap_or(json!({}));
    let mut merged: serde_json::Map<String, Value> =
        previous["rows"].as_object().cloned().unwrap_or_default();
    for row in out {
        merged.insert(row["key"].as_str().unwrap().to_string(), row);
    }
    let report = json!({"model_version": gx_galaxy::model::MODEL_VERSION, "seed_scale": scale, "rows": merged});
    std::fs::write(&path, serde_json::to_string_pretty(&report).unwrap() + "\n").expect("write report");
    println!("{} ({})", path.display(), if all { "all rows pass" } else { "some rows differ or fall outside their published range" });
    if !all {
        std::process::exit(1);
    }
}
