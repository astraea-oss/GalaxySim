# Galaxy Sim local gate. CI (.github/workflows/ci.yml) runs `just test` on Linux and Windows.

# Rust unit and golden tests.
test:
    cargo test --offline --workspace

# Everything: Rust and the headless Godot checks (the statistics are `just scorecard`).
check: test
    cargo build --offline -p gx_gd
    godot --headless --path prototype/galaxy_map --import
    godot --headless --path prototype/galaxy_map --script res://system_check.gd
    godot --headless --path prototype/galaxy_map --script res://inspection_check.gd
    godot --headless --path prototype/galaxy_map --script res://navigation_check.gd
    godot --headless --path prototype/galaxy_map --script res://orbit_check.gd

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

# The galaxy map.
map:
    cargo build --offline -p gx_gd
    godot --path prototype/galaxy_map
