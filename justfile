# Galaxy Sim local gate (no CI remote yet; Linux/Windows parity pending a second platform).

# Rust unit and golden tests.
test:
    cargo test --offline --workspace

# Re-record the departure the Godot flight check replays (deliberate baseline update only).
recording:
    cargo build --offline --release -p gx_cli
    ./target/release/gx_cli play < prototype/flight/recordings/earth_departure.jsonl

# Everything: Rust and the headless Godot checks (the statistics are `just scorecard`).
check: test
    cargo build --offline -p gx_gd
    cargo test --offline --release -p gx_sim --test generated
    godot --headless --path prototype/flight --import
    godot --headless --path prototype/galaxy_map --import
    godot --headless --path prototype/flight --script res://load_check.gd
    godot --headless --path prototype/flight --script res://flight_check.gd
    godot --headless --path prototype/galaxy_map --script res://system_check.gd
    godot --headless --path prototype/galaxy_map --script res://inspection_check.gd
    godot --headless --path prototype/galaxy_map --script res://navigation_check.gd
    godot --headless --path prototype/galaxy_map --script res://orbit_check.gd

# Fly: the Godot flight scene with the release extension (a standalone export needs Godot export templates).
flight scenario="earth-departure" ship="reference":
    cargo build --offline --release -p gx_gd
    godot --path prototype/flight -- --scenario {{scenario}} --ship {{ship}}

# Galaxy Sim's statistics against the published values (all groups: about 4 minutes).
scorecard group="all":
    cargo run --offline --release -p gx_stats -- scorecard {{group}}

# Rebuild the interest reference table, then check it against Python's (deliberate update only).
interest:
    cargo run --offline --release -p gx_stats -- calibrate-interest
    cargo run --offline --release -p gx_stats -- interest

# Rebuild the galaxy map's whole-galaxy overview (about 40 s).
navigation:
    cargo run --offline --release -p gx_stats -- map navigation --seed 42 --write prototype/galaxy_map/galaxy_navigation.json

# Drive field maps for three ship sizes (reports/field-maps.html, about 1 s).
field-maps:
    cargo run --offline --release -p gx_cli -- field-maps

# The galaxy map (its system view's "Fly here" opens the flight scene).
map:
    cargo build --offline -p gx_gd
    godot --path prototype/galaxy_map

# Criterion benchmarks (from milestone 6.1).
bench:
    cargo bench --offline --workspace
