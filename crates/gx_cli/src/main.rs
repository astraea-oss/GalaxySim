//! Galaxy Sim headless pilot.
//!
//!     cargo run -p gx_cli -- play          # JSON lines on stdin and stdout
//!     cargo run -p gx_cli -- help          # scenarios, ships, commands, units, an example departure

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
        _ => println!("{}", serde_json::to_string_pretty(&gx_sim::help()).unwrap()),
    }
}
