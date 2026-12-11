# Phase 6: gravity fields, drives and flight (spec, revision 2)

Status: revised 11 December 2026 after Astra's review and the user's drive decisions. Folds in
Phase 0 (Rust workspace) and Phase 0a (first playable flight). The galaxy and system generator stays
in Python; Rust flies the systems it exports. Every constant here is provisional and lives in one
table (`gx_sim::constants`), gated by tests at the reference ship and at both mass extremes.

## Decisions (user, 11 December 2026)

1. **Rust now** for flight (`gx_core`, `gx_field`, `gx_sim`, `gx_cli`, `gx_gd`).
2. **In-system pace:** grav engine, 1 au → 5 au around a Sun-like star in 1–3 minutes.
3. **Jumping is lax:** blocked only right next to a gravity well; spool-up longer deeper in a well.
   The blocked zone barely grows with mass; mass mostly lengthens spool-up.
4. **Leaving a planet** on conventional thrust until the grav engine can engage: 2–5 minutes.
5. **Drives come from the ship's blocks, not mass alone.** Ships are built from blocks: jump-drive
   blocks give range and charge rate; mass makes jumping harder; charging draws reactor power, so a
   huge ship charging a long jump can drain its reactor and shut its other systems down (a reason not
   to jump in combat) but reaches very far; medium ships drain less and jump less far; tiny ships
   barely jump. Masses 10 t–1,000,000 t, about 1 t per block, reference 1,000 t.
6. **Players see light years** for interstellar distances (au inside systems, km near bodies).

## 1. Ship configuration

A ship is `{mass_t, thrust_n, jump_blocks, reactor_mw, systems_mw, grav_field_m}`. Presets until SM2
supplies real builds (5% of blocks as jump drives):

| Preset | Mass | Thrust | Jump blocks | Reactor | Other systems |
|---|---|---|---|---|---|
| Scout | 10 t | 30 g | 1 | 2 MW | 0.5 MW |
| Reference | 1,000 t | 25 g | 50 | 80 MW | 20 MW |
| Capital | 1,000,000 t | 2.5 g | 50,000 | 20,000 MW | 5,000 MW |

## 2. Drives

- **Natural gravity** (vector sum over all bodies) always acts on the ship's normal velocity.
- **Conventional:** thrust/mass along the heading, always available, the only drive in combat.
- **Grav engine (field velocity):** the ship carries two velocities, *normal* (Newtonian: thrust and
  gravity) and *field* (inertialess). Position advances by their sum.
  - Cap = E_max · S(g) · C(T·L) with E_max = 6×10⁹ m s⁻¹ (about 20 c);
    S(g) = clamp(ln(g/g_min)/ln(g_full/g_min), 0, 1), g_full = 6×10⁻³ m s⁻², g_min = 2.4×10⁻⁷ m s⁻²
    (about 157 au from the Sun); C = clamp(1 − T·L/τ, 0, 1), field length L = 200 m (m/m₀)^(1/6),
    τ = 3.95×10⁻⁵ m s⁻² so the tidal exclusion around Earth is 2.5 R⊕ for the reference ship
    (1.9 R⊕ at 10 t, 3.7 R⊕ at 1,000,000 t).
  - Field velocity is measured relative to the **dominant body** (largest G·M/r²) and relaxes each tick
    toward throttle × cap along the heading with response time 4 s; throttle 0 or disengaging relaxes
    it to zero (the field collapses; momentum is not kept), so no ship coasts faster than light.
    Heading turns at up to 90° s⁻¹.
  - Outward the cap fades smoothly to zero near g_min; ships jump long before. Reference radial
    1 → 5 au at full throttle: 126 s plus about 8 s to accelerate and stop.
- **Jump drive (energy model):**
  - Energy for a jump of d light years: E(d) = e₀ · m^(2/3) · d, e₀ = 0.4545 MJ t^(−2/3) ly⁻¹ (mass
    makes jumping harder).
  - Capacity: E_cap = 30 MJ × jump blocks, so range = E_cap / (e₀ m^(2/3)): scout 14 ly, reference
    33 ly, capital 330 ly at 5% jump blocks.
  - Charge power P = rate × min(1 MW × jump blocks, reactor); rate is a pilot setting (0–100%). Other
    systems get reactor − P; when that is below their need, they go offline in proportion (the capital
    at full rate takes its whole reactor).
  - Well penalty: charging stores P·Δt / W(g) with W = max(1, g/10⁻⁶ m s⁻²)^0.2 (W = 5.7 at 1 au from the
    Sun, 10 at the reference block limit). Stored energy persists while the jump is permitted and
    carries over when the target changes; entering a blocked region discharges it to zero.
  - Ready when stored ≥ E(distance to target); the `jump` command commits. Quiet-space full-range
    spool: 30 s for scout and reference, 75 s for the capital (reactor-limited); at 1 au from the Sun
    ×5.7.
  - **Blocked** where g ≥ g_block = 0.1 (m₀/m)^0.1 m s⁻²: Sun 0.19 / 0.24 / 0.34 au, Earth about
    8 / 10 / 14 R⊕ (scout / reference / capital).
  - **Arrival:** evaluated at the destination at the arrival tick for the arriving ship: 12 seeded
    directions in the destination's stellar plane at 3 × its block radius from the host barycentre,
    first point outside every blocked region and body; otherwise ×1.5 farther, up to 5 times, else
    the jump is refused before anything changes. Arrival keeps heading, zero field velocity and the
    destination dominant body's velocity.

## 3. Systems for flight (`orbits v1` contract)

- Python owns elements; Rust owns positions and velocities at ticks (for CLI and Godot alike).
- `system_view flight` exports, per body: stable ID, parent ID, mass (kg), radius (m), and elements
  a (m), e, i, Ω, ω, M₀ (radians), period (s, the generated period controls mean motion), epoch t = 0,
  right-handed axes with the stellar plane as x–y. Floats at round-trip precision. Schema version 1.
- Stars: coplanar hierarchy; B's relative orbit about A and C's about the A–B barycentre, each split
  by mass. Hosts A, B, C, AB, ABC supported.
- Planets: one seeded node per host; each planet's inclination is its offset from the host's median
  generated inclination; seeded ω and M₀ keyed by seed, system ID, body ID and purpose.
- Moons: zero obliquity (in the parent's orbital plane), retrograde captures at i = 180°, distance
  and period converted once from planet radii and hours; individually modelled moons only.
- The map's system view switches from its display stream to these elements (schema bump, map
  regression test), so what the map shows is what is flown.
- Unstable records are refused explicitly (none are generated yet).

## 4. Fields and simulation

- g = Σ G·Mᵢ/rᵢ², T = Σ 2G·Mᵢ/rᵢ³ (scalar drive inputs), plus the vector gravity for normal motion.
- Fixed 60 Hz integer ticks; time = tick / 60 s from the epoch; f64 metres relative to the system
  barycentre; Godot subtracts the camera origin in f64 before rendering.
- Swept encounters each tick (the ship moves up to 100,000 km per tick): segment against moving body
  spheres and blocked regions; same-tick events ordered collision, block entry, spool ready, arrival.
- Warp = more ticks per frame, never longer ticks; if a frame falls behind, achieved warp drops and
  no tick is skipped. Budget: 167 µs per whole tick in a busy generated system (100× warp at 60 fps).
- State hash: blake2b over fixed-endian f64 bit patterns (finite-checked, −0 normalised) of every
  value that affects the next tick, including stored jump energy, target and rate. Recordings embed
  the exact system records used.

## 5. Headless pilot (`gx_cli play`)

JSON lines on stdin/stdout, one flushed reply per request, every reply with tick, outcome and events;
time paused between requests. Commands: `help`, `load`/`reset` (scenario, ship preset or custom
config, position, velocity, heading, tick; resolved state echoed), `targets` (bodies and reachable
systems with distance in ly), `select`, `point_at`, `point_away`, `throttle`, `drive`
(conventional/grav), `charge_rate`, `jump`, `cockpit` (position, speed, active drive, requested
throttle, applied cap, target distance and closing speed, stored jump energy, spool ETA, systems
power, block reason), `debug` (g, T, S, C, W and thresholds), `advance` (ticks, seconds rounded to
ticks, or until an event with a tick limit, returning stop reason and elapsed ticks), `record`,
`replay`. Rejections carry a stable code and the pilot's message (e.g. `jump_blocked`: "Too close to
Earth's gravity: climb about 19,000 km farther out"). Malformed input leaves the session usable.

## 6. Milestones and gates

| Milestone | Gate |
|---|---|
| **6.0 Workspace** | Cargo workspace, `justfile`; units, keyed blake2b streams matching Python, seed → sector ID golden vectors, stage independence; `gx_gd` builds and loads in headless Godot 4.5 with the godot crate pinned in the lockfile. Linux/Windows parity recorded as pending until a second platform runs. |
| **6.1 Fixture flight** | Hand-written fixtures: Sun + Earth + Moon + a reachable outbound system, and an equal 1 M☉ circular binary 1 au apart (stars at ±0.5 au; midpoint g = 0.04744 m s⁻², reference ship S = 1, C ≈ 1, jump permitted). CLI passes: low-orbit climb in 2–5 min, 1→5 au in 1–3 min with braking, blocked jump explained, charge and jump, perpendicular midpoint route, collision, approach from above the cap, replay hash equality, batch = single ticks. Minimal Godot scene replays to the jump tick, matches the hash and takes over. |
| **6.2 Generated flight** | `orbits v1` exporter and hierarchy solver; Python/Rust positions agree on fixtures to 1 m at one year and within a scale-aware tolerance on a generated corpus; departures and binary routes on generated systems including an M dwarf, a giant star, a white dwarf, a triple and a retrograde moon, at all three presets; whole-tick budget; system and field goldens. |
| **6.3 Map and acceptance** | "Fly here" in the system view; field heatmaps with collision, zero-cap and jump-block contours per preset; a flight build; cockpit-first exploratory flights with recorded findings and replays; sign-off. |

## Out of scope

Combat, the ship builder and real SM2 block stats, N-body integration for unstable systems, belt
gravity, relativity, multiplayer and porting the galaxy generator to Rust.

## Milestone 6.0 results (11 December 2026)

- Cargo workspace (`Cargo.toml`, `crates/gx_core`, `crates/gx_gd`) and `justfile` (`just test`,
  `just check`, `just golden`, `just bench`); builds offline from the local crate cache.
- `gx_core`: SI units and conversions (IAU nominal values), Python-compatible keys (`PyValue` repr and
  unkeyed personalised BLAKE2b-128), a counter-based stream, cell and sector indices. Golden vectors
  from `python3 -m prototype.galaxy_lab.golden_rust` (history, outer and world keys including string
  and nested IDs, the stream, cells and sectors at negative coordinates and edges) all match; stage
  independence tested.
- `gx_gd` (godot crate 0.5.5 pinned, API 4.6) loads in headless Godot 4.7.2: `prototype/flight/
  load_check.gd` instantiates `FlightSession` and reproduces a Python key.
- Linux/Windows hash parity: pending until a Windows build runs.

## Milestone 6.1 results (11 December 2026)

- `gx_field` (orbits v1 systems, Kepler positions and velocities, g, T, vector gravity), `gx_sim`
  (ship presets, drives, 60 Hz ticks, swept collisions and block crossings, jump charging and
  arrival, events, cockpit/debug readouts, state hash, recordings and replay) and `gx_cli play`
  (JSON lines; `gx_cli help` lists scenarios, ships, commands, units and an example departure).
- Fixtures (`crates/gx_sim/fixtures`): a Sun-like star with Earth-like planet, Moon and Jupiter-like
  planet; an equal 1 M☉ binary 1 au apart; a red dwarf 4.24 ly away as the outbound destination.
- Measured (fixtures, reference ship unless named):
  - jump from 400 km altitude refused: "Too close to Earth-like planet's gravity: climb about
    58,398 km farther out";
  - conventional climb until the grav engine engages: scout 195 s, reference 274 s, capital
    about 20 minutes (user, 11 December: huge ships should be slow out of wells to favour landers,
    runners and transports; capital thrust lowered from 10 g to 2.5 g, 9.8 → 19.7 minutes);
  - clear of the jump-blocked zone 0.8–1.0 s later on the grav engine;
  - charging for the 4.24 ly jump: scout 46 s, reference 22 s, capital 6 s with its other systems
    knocked offline (reactor fully drawn), as intended;
  - 1 au → within 0.1 au of the 5.2 au planet at full throttle: 152 s; at rest within 90 s of
    cutting the throttle;
  - binary midpoint: g = 0.04744 m s⁻², S = 1, C ≈ 1, jump permitted; charging for 4.24 ly 33 s
    (reference) and 8 s (capital); the perpendicular route passes between the stars;
  - deep space (2,000 au): no grav engine, jump permitted, conventional drive only.
- Gate tests (`cargo test -p gx_sim`, 12): departure for all three presets, rejected jump leaves the
  hash unchanged, batch = single ticks, record → replay hash equality and replay-then-take-over,
  pacing, midpoint, collision, malformed input, already-satisfied waits, field speed following a
  falling cap.
- Godot (`prototype/flight`): `flight_check.gd` replays the CLI recording to the jump tick, matches the
  CLI state hash, takes over and jumps; the flight scene runs from a replay and responds to keys.
- Speed: the 5-minute departure (17,780 ticks) simulates in about 13 ms (release build).

## Milestone 6.2 results (11 December 2026)

- **Canonical orbits:** `system_view` (version 2) draws the `orbits v1` stream: one node per host,
  inclination as the offset from the host's median generated inclination, seeded periapse and mean
  anomaly per planet and per moon, moons in their planet's orbital plane (retrograde captures
  reversed), coplanar stellar orbits. The map's system view now shows these orbits (display stream
  retired); the interest table was rebuilt for the new version with identical contents.
- **Export:** `python3 -m prototype.galaxy_lab.flight_export pack` writes a flight pack (start system
  plus every system within 35 ly by default: 468 systems around the circumbinary fixture in 2.4 s);
  `agreement` writes an 8-case generated corpus (M dwarf, eccentric binary, triple, circumbinary,
  white dwarf, 22-body system, retrograde moon, giant star); `corpus-packs` writes 15 ly packs around
  each for the Rust tests. Rust loads packs (`load` with `pack_path`, scenarios `orbit` and `arrival`).
- **Python/Rust agreement:** every body of the corpus at t = 0 and one year agrees to within 6 cm
  (tolerance 1 m or 10⁻¹² of the distance). JSON floats are now parsed with exact round-trip.
- **Generated departures (all 24 jump):** from one planet radius above the first planet (or the jump
  arrival point when a system has no planets), climb, engage the grav engine, clear the block,
  charge for the nearest reachable system and jump. Climbs: scout 0–77 s, reference 0–214 s, capital
  762–1,163 s (13–19 minutes); charging 4–53 s. The capital in the triple needed 8.5 minutes of grav
  flight to clear the jump block (combined stellar gravity) — to look at in 6.3.
- Starting one stellar radius above an M dwarf, the capital cannot climb at all (2.5 g against about
  27 g of stellar gravity): physically right, so planetless systems now start at the arrival point.
- **Budget (Criterion, 22-body system):** whole tick 2.9 µs (budget 167 µs), g/T query 135 ns (budget
  1 µs), all body positions 2.5 µs.
- **Goldens:** the agreement corpus is reproduced exactly by Python (`test_flight_export.py`), and
  field values at fixed points are pinned in `crates/gx_field/tests/field_golden.json`
  (re-bless with `GX_BLESS=1`). Unstable records are refused.

## Milestone 6.3 results (11 December 2026)

- **Fly here:** the galaxy map's system view has a ship picker and "Fly here". It exports the open system
  and every system within 35 ly (`flight_export pack`, about 2 s) and opens `prototype/flight` in a new
  window in orbit around the first planet (or at the jump arrival point). `system_check.gd` presses the
  button and checks the exported pack.
- **Field maps** (`just field-maps` → `reports/field-maps.html`): for the scout, reference and capital ship,
  around an Earth-like planet (close up and wide), a Sun-like star, two Suns 1 au apart, a red dwarf with
  close planets in a triple, and a giant star: grav-engine fraction, tidal shut-off, jump-blocked zones and
  bodies. Close to the Earth-like planet the grav engine is off over 3%, 6% and 15% of an 8 R⊕ square
  for the three ships, and jumps are blocked over 79%, 98% and 100% of it.
- **Flight build:** `just flight [scenario] [ship]` builds the release extension and opens the flight scene;
  `just map` opens the galaxy map. No Godot export templates are installed on this machine, so a
  standalone exported build is pending them.
- **Exploratory flights** (replays in `prototype/flight/recordings/findings`; replay with
  `{"cmd":"replay","path":"<file>.json"}` in `gx_cli play`, or `godot --path prototype/flight -- --replay <file>`):

| # | Flight | Expected | Observed before | First tick | Fix |
|---|---|---|---|---|---|
| E1 | Capital in orbit around C b, 0.019 au from red dwarf C (triple) | Cockpit names what blocks the jump and how far to climb | "Too deep in this system's combined gravity to jump (near C b)" | 0 | Name the body whose block sphere needs the longest climb: "Too close to M dwarf C's gravity: climb about 0.095 au farther out from it"; cockpit `block_body` |
| E3 | Reference ship at 1 au, grav full throttle at the Earth-like planet | Arrive near the planet | Crashed into it after 39 s (100,000 km per tick at 20 c; the 16,000 km tidal zone cannot slow it) | 2,347 | Grav flight drops out at a body's tidal limit, at rest in its frame, with a hint to switch to conventional thrust or turn away |
| E4 | Full throttle to the 5.2 au planet, cut at 0.1 au | Stop near it | Overshoot about 0.16 au (4 s response from 20 c) | 9,159 | Braking response 1 s: stops 0.071 au from the planet after 30 s |
| E7 | Capital leaving C b, then away from star C | Clear the star's block in seconds | Stuck for over 10 minutes: engaging the grav engine snapped the ship to the star's frame and the planet's tidal zone (moving at 70 km/s) swept over it | 59,135 | The local frame is the body whose Hill sphere holds the ship (moon, planet, else the strongest star): clears in 2.6 s |

- Constants version 2 (braking response); the departure recording was re-made; all four finding replays
  reproduce their hashes (`finding_recordings_replay_exactly`).
- **Legibility (screenshots):** the cockpit text, block reasons and charge countdown read clearly; the flight
  view is a flat top-down log-scale view (3D bodies are Phase 7); ring labels can overlap near
  10⁶–10¹⁰ m. Sense of speed at 20 c is conveyed only by numbers and the moving bodies.
- **Pending:** Linux/Windows hash parity (no second platform yet), a standalone exported build (export
  templates), and your sign-off.
