# Galaxy Sim local gate (no CI remote yet; Linux/Windows parity pending a second platform).

# Rust unit and golden tests.
test:
    cargo test --offline --workspace

# Rebuild the cross-language golden vectors (deliberate baseline update only).
golden:
    python3 -m prototype.galaxy_lab.golden_rust

# Re-record the departure the Godot flight check replays (deliberate baseline update only).
recording:
    cargo build --offline --release -p gx_cli
    ./target/release/gx_cli play < prototype/flight/recordings/earth_departure.jsonl

# Everything: Rust, Python and the headless Godot checks.
check: test
    cargo build --offline -p gx_gd
    cargo test --offline --release -p gx_sim --test generated
    python3 -m unittest discover -s prototype/tests
    godot --headless --path prototype/flight --script res://load_check.gd
    godot --headless --path prototype/flight --script res://flight_check.gd
    godot --headless --path prototype/galaxy_map --script res://system_check.gd
    godot --headless --path prototype/galaxy_map --script res://inspection_check.gd
    godot --headless --path prototype/galaxy_map --script res://navigation_check.gd
    godot --headless --path prototype/galaxy_map --script res://orbit_check.gd

# Criterion benchmarks (from milestone 6.1).
bench:
    cargo bench --offline --workspace
