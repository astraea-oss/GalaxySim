# Phase 6: gravity fields, drives and flight (draft spec)

Status: draft for review, 11 December 2026. Folds in Phase 0 (Rust workspace) and Phase 0a
(first playable flight), which flight needs first. The galaxy and system generator stays in Python
for now; Rust flies the systems it exports.

## Decisions (user, 11 December 2026)

1. **Rust now.** Build the Cargo workspace from PLAN.md §3 (`gx_core`, `gx_field`, `gx_sim`, `gx_cli`,
   `gx_gd`) instead of a Python flight prototype.
2. **In-system pace:** the grav engine at full throttle takes 1–3 minutes from a 1 au orbit to a 5 au
   orbit around a Sun-like star.
3. **Jumping is lax:** a jump is blocked only right next to a gravity well, and the spool-up takes
   longer the deeper the ship sits in a well. This replaces the hard jump threshold and the moat of
   PLAN.md §2 (updated with this phase).
4. **Ship masses:** SM2 blocks are about 1 t each and current builds are 500–2,800 t, so constants are
   tuned for 10 t to 1,000,000 t with a 1,000 t reference ship, all provisional and in one table.

## 1. Workspace (Phase 0)

- `Galaxy_Sim/Cargo.toml` workspace; crates as PLAN.md §3, only those this phase needs:
  - `gx_core`: units (SI internally; au, pc, M☉ conversions), 3D vectors in f64, stable hashing
    (blake2b, matching the Python keys), deterministic maths through `libm`.
  - `gx_field`: bodies on Kepler orbits, g and T queries.
  - `gx_sim`: ship state, pilot commands, drives, fixed-tick dynamics, events, recordings.
  - `gx_cli`: the headless pilot (JSON lines).
  - `gx_gd`: Godot extension (gdext, the `godot` crate version SM2 uses) wrapping `gx_sim`.
- `justfile`: `just test`, `just check` (Rust tests, Python tests, Godot headless checks), `just bench`.
  There is no git remote yet, so CI on Linux and Windows is set up when one exists; until then
  `just check` is the gate.

## 2. Systems for flight

- **Export:** `python3 -m prototype.galaxy_lab.system_view flight --system-id … --pc …` writes a flight
  record: every star, planet and large moon with mass, radius and canonical orbital elements.
- **Canonical orbits (new Python stream `orbits v1`):** argument of periapse, longitude of ascending
  node, inclination to the host's reference plane and mean anomaly at epoch t = 0. Planets of one
  host share a plane with small mutual inclinations (the 4a values); circumbinary planets orbit the
  pair's barycentre; moons orbit their planet in its equatorial plane. Stellar orbits follow the
  multiplicity hierarchy (B about A, C about the A–B barycentre). The Phase 4e display stream is
  retired: the map's system view uses these elements, so what you see is what you fly.
- **Fixtures (Phase 0a):** two hand-written records: a Sun-like star with an Earth-like planet and
  moon, and an equal-mass binary (two 1 M☉ stars, 1 au apart) for the midpoint route.
- **Unstable systems:** none are generated as unstable yet, so analytic Kepler positions suffice.

## 3. Fields

- g = Σ G·Mᵢ/rᵢ² and T = Σ 2G·Mᵢ/rᵢ³ over stars, planets and moons at time t (scalar sums, as in
  PLAN.md §2, so the binary midpoint is not a false calm).
- Kepler positions solved with Newton iterations in `libm`; per-body position cache per tick.
- Budget: one g/T query ≤ 1 µs for a 20-body system (Criterion benchmark).

## 4. Drives (provisional constants, one table in `gx_sim::drives`)

Reference ship m₀ = 1,000 t; mass scaling exponents chosen so the extremes stay playable.

- **Conventional:** a = F/m, always available, the only drive in combat. Presets give 1–5 g.
- **Grav engine:** speed cap = E_max · S(g) · C(T·L), as PLAN.md §2.
  - S(g) = clamp(log(g/g_min)/log(g_full/g_min), 0, 1), g_full = 6×10⁻³ m s⁻² (the Sun at 1 au),
    g_min(m) = 2.4×10⁻⁷ (m/m₀)^0.25 m s⁻² (about 160 au from the Sun for the reference ship).
  - E_max = 6×10⁹ m s⁻¹ (about 20 c): averaging S ≈ 0.8 between 1 and 5 au gives about 2 minutes,
    with acceleration and braking set by the design response rate.
  - C(T·L) = clamp(1 − T·L/τ, 0, 1), L(m) = 200 m (m/m₀)^(1/3), τ chosen so the exclusion radius
    r_ex = (2G·M·L/τ)^(1/3) is about 10 Earth radii around Earth for the reference ship.
  - Above the cap the ship slows toward it at the design rate (no speed multiplication by the well).
- **Jump drive:**
  - **Blocked** where g ≥ g_block(m) = 0.1 m s⁻² (m₀/m)^0.5: within about 10 Earth radii of Earth,
    16 Jupiter radii of Jupiter and 0.24 au of the Sun for the reference ship; heavier ships must be
    farther out.
  - **Spool-up:** t_spool = t₀ (m/m₀)^0.3 · max(1, g/g_quiet)^0.25 with t₀ = 10 s and
    g_quiet = 10⁻⁶ m s⁻²: about 10 s in deep space, 90 s at 1 au from the Sun, 3 minutes at the
    block limit. Spooling continues while flying; it aborts if the ship enters a blocked region and
    restarts from zero.
  - **Range and arrival:** jump to a selected system within range R(m) = 10 pc (m₀/m)^0.2; arrival
    outside the target's blocked region, at a seeded point 1.5 × its stellar block radius out.
- **Moat:** gone as a jump barrier. Between where the grav engine fades (g < g_min) and deep space,
  only the conventional drive and the jump work, which is the intended interstellar regime.

## 5. Flight simulation

- Fixed tick of 1/60 s in simulation time; ship position in metres relative to the system
  barycentre (f64), velocity in m s⁻¹; time-warp is advancing many ticks per frame, never a bigger
  tick.
- State hash (blake2b of the canonical state) per tick on request; recordings hold the scenario,
  ship settings, seed, generator and simulation versions, drive constants and tick-stamped inputs.

## 6. Headless pilot (`gx_cli play`)

As PLAN.md §3: one JSON request per line, one flushed reply per line; help lists scenarios, ship
presets, commands, units and an example departure. Commands: `load`, `reset`, `targets`, `select`,
`point_at`, `point_away`, `throttle`, `drive`, `jump`, `cockpit`, `debug`, `advance` (ticks, duration,
or until an event with a tick limit: jump ready, closest approach, collision, drive change),
`record`, `replay`. Rejections carry a stable code and the pilot message (for example
`jump_blocked`: "Too close to Earth: move 41,000 km farther out"). Errors leave the session usable.

## 7. Godot flight scene

- `gx_gd` exposes a `FlightSession` node; a minimal scene (`prototype/flight`) shows the system in
  3D with the ship, a cockpit panel (speed, active drive, cap, jump state and spool timer, target
  distance and closing speed) and keyboard controls.
- The galaxy map's system view gains "Fly here", which exports the flight record and opens the scene.
- A recording can be replayed in Godot to a chosen tick, then flown from there.

## 8. Checks (gate)

- Rust unit tests: Kepler positions (periapse/apoapse, period), field values against analytic
  cases (one body, equal binary midpoint), drive formulas against the constants table, exclusion
  radius for Earth.
- Determinism: golden state hashes for fixture flights; batch advance equals single ticks; replay
  reproduces drive transitions and the final hash; a rejected jump leaves the ship unchanged.
- Python/Rust agreement: the flight record's positions at t = 0 and t = 1 yr match between Python
  and Rust to 1 m.
- Pacing: reference ship, Sun-like generated system, 1 au to 5 au at full throttle in 60–180 s;
  spool times at deep space, 1 au and the block limit within 10% of the table.
- Autonomous pilot (Phase 0a gate): starting near the fixture planet, a scripted pilot reads the
  cockpit, explains the blocked jump, flies out, sees the spool finish and jumps; on the binary
  fixture it flies through the midpoint and reports cap and spool time there.
- Godot headless check: replay the autonomous flight to the jump tick and match the CLI state hash.
- Performance: field query ≤ 1 µs (Criterion).

## Out of scope

Combat, the ship builder and SM2 integration, N-body integration for unstable systems, gravity of
belts, relativity, multiplayer, and porting the galaxy generator to Rust.
