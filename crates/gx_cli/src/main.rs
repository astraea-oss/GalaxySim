//! Galaxy Sim headless pilot.
//!
//!     cargo run -p gx_cli -- play          # JSON lines on stdin and stdout
//!     cargo run -p gx_cli -- help          # scenarios, ships, commands, units, an example departure
//!     cargo run -p gx_cli -- field-maps [--size N] [--out PATH]   # reports/field-maps.html

mod field_maps;

use gx_sim::Pilot;
use std::io::{BufRead, Write};

fn main() {
    let mode = std::env::args().nth(1).unwrap_or_else(|| "help".into());
    match mode.as_str() {
        "play" => {
            let mut pilot = Pilot::default();
            let stdin = std::io::stdin();
            let mut stdout = std::io::stdout().lock();
            for line in stdin.lock().lines() {
                let Ok(line) = line else { break };
                if line.trim().is_empty() {
                    continue;
                }
                writeln!(stdout, "{}", pilot.handle_line(&line)).unwrap();
                stdout.flush().unwrap();
            }
        }
        "field-maps" => {
            let args: Vec<String> = std::env::args().skip(2).collect();
            let option = |name: &str| args.iter().position(|a| a == name).and_then(|i| args.get(i + 1)).cloned();
            let size = option("--size").map_or(121, |s| s.parse().expect("--size N"));
            let root = field_maps::repo_root();
            let out = option("--out").map_or_else(|| root.join("reports/field-maps.html"), Into::into);
            let data = field_maps::maps(&root, size).unwrap_or_else(|e| panic!("{e}"));
            std::fs::write(&out, field_maps::page(&data)).expect("write report");
            println!("{}", out.display());
        }
        _ => println!("{}", serde_json::to_string_pretty(&gx_sim::help()).unwrap()),
    }
}
