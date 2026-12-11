# Galaxy Sim × SM2 integration plan

Status: agreed 11 December 2026 (decisions below made with the user that day). I0–I5 done 11 December.

## Where the two projects stand

| | Galaxy Sim | SM2 (StarMade 2 in Godot) |
|---|---|---|
| Purpose | Seeded Milky Way: stars, multiples, planets, moons, belts, histories, interest; drive model and flight sim | The game: block-built ships, building, combat, shields, weapons, local flight, travel HUD |
| Code | Python generator (`prototype/galaxy_lab`); Rust flight crates `gx_core`, `gx_field`, `gx_sim`, `gx_cli`, `gx_gd` (godot 0.5.5) | Rust extension `godot_sm_2` (godot 0.5.3, 3,950 lines) + `main.gd` (12,500 lines), Godot 4.6 |
| Systems | Any of ~10¹¹ generated systems, exported as `orbits v1` packs; bodies move on Kepler orbits | Two hand-made systems (Sol with real planets and moons, a Vega test system); bodies fixed in place |
| Travel | Conventional (thrust/mass, Newtonian gravity), grav engine (≤ 20 c, cap from g and tides), jump (energy from jump-drive blocks, reactor drain, blocked next to wells); fixed 60 Hz ticks, replayable | Local flight (arcade, top speed ~100 m/s), supercruise (base 81 c, slowed near mass), "system warp" to a chosen body in 3–12 s, jump charge/travel with range 60 million km ÷ mass factor; variable frame time |
| Ship stats | Presets (scout 10 t / reference 1,000 t / capital 10⁶ t, 2.5–30 g) | From blocks: mass, thrust (30 kN per thruster), generators (power), **Jump Reactor** block (id 14), batteries; the saved build is 2,069 blocks, 1,175 t, about **0.6 g** |
| Linux | Builds and runs | Rust builds unchanged; Godot runs after adding one `linux.*` line to `RustExtension.gdextension` (tested on a scratch copy) |

## Proposed milestones

1. **I0 — SM2 on Linux and the repository layout.** Move SM2 out of the Galaxy Sim folder, make an initial
   commit in SM2's repository (it has none yet), add Galaxy Sim as a submodule, add Linux libraries to
   `RustExtension.gdextension` and `just` recipes; align both on godot crate 0.5.5. Gate: SM2 opens on
   Linux with the saved world and builds against the submodule's crates.
   **Done 11 December:** SM2 now lives in `~/Desktop/Projects/SM2` (own repository: `9ba7d46` the July
   prototype unchanged, `aa2a7ec` I0) with Galaxy Sim at `SM2/galaxy_sim/`. The extension links `gx_core`,
   `gx_field` and `gx_sim` (godot 0.5.5); its 50 Rust tests pass; `just check` in SM2 loads the extension
   headless, reads Galaxy Sim's version through it, loads the saved world (23 ships) and runs the main
   scene, restoring `world.json` byte for byte (the game saves on exit).
2. **I1 — Generated systems in SM2.** SM2's Rust depends on `gx_core` and `gx_field`. SM2's `StarSystem`
   is built from `orbits v1` records; bodies move on their orbits; local sky, orbit lines and labels read
   positions from `gx_field` snapshots (camera-relative f64 → f32). Sol stays hand-made but converted to
   `orbits v1` with real elements. Gate: Sol and a generated system render in SM2 with moving bodies.
   **Done 11 December** (Galaxy Sim `0c32af6`, SM2 `9298910`): `sol_system.py` writes the real Solar System
   (J2000 elements; 8 planets, Ceres, Pluto, Eris, 27 moons, moons converted from their planet's equator,
   Uranus's at about 98°). SM2 builds every system from `orbits v1` (Galaxy Sim Z-up metres → SM2 Y-up km);
   ships move with the body they are parked at; saves store the galaxy clock and offsets from bodies, and old
   saves are converted from the fixed Sol. Screenshots: Mars from Incires 1, a generated K dwarf and planet.
3. **I2 — One drive model.** Replace SM2's supercruise/system warp/jump with `gx_sim` drives, fed by SM2
   ship stats (mass, thrust, Jump Reactor count, generator output, other systems' draw); cockpit HUD from
   `gx_sim`'s cockpit; fixed-tick accumulator inside SM2's frame loop. Gate: depart Sol's Earth, cross the
   system, jump to a generated neighbour, with an SM2-built ship.
   **Done 11 December** (SM2 `d8e1ad1`): one `gx_sim` Session flies the active ship at 60 Hz; stats from the
   build (1 PU/s = 1 kW; Jump Reactor blocks). Autopilot (J on a selected body or station) flies the grav
   engine, steers around tidal zones, climbs out on thrusters when needed, holds at the target; jump = J to
   set (climb out, charge), J to jump; T/G throttle, B drive, H cancel. In game, the saved flagship (1,175 t,
   0.52 g, no Jump Reactors) flies Incires 1 → Earth in 108 s and is told to add Jump Reactors; with 60
   blocks' worth it climbs out of Earth's block zone, charges in 60 s and jumps 4.1 ly. Incires 1 now orbits
   Mars (7.7 h).
4. **I3 — Galaxy content and navigation.** Bundled region pack around Sol (Python export); the galaxy map
   and system view (from `prototype/galaxy_map`) become SM2's navigation screen (N); notable systems and
   interest reasons in the HUD. Gate: plot and fly a multi-jump route.
   **Done 11 December** (Galaxy Sim `2f637e3`, SM2 `60936e1`): the pack carries each system's summary,
   interest, rarity and reasons; SM2 bundles 50 ly (1,259 systems, 2.8 MB; `just region 100` gives 10,044 in
   22 MB). The galaxy chart (M) is SM2-native rather than the prototype map (which runs Python): top-down
   region, interest tiers, jump range, details, fewest-jump routes (Rust, 11 ms). In game a 3-jump, 37 ly
   route to an F star (interest 3.18) is plotted and flown with J in 75 s.
5. **I4 — Saves and determinism.** Ship locations saved by galaxy system ID; replays of SM2 flights;
   Linux and Windows parity check.
   **Done 11 December, except running on Windows** (SM2 `4ec4935`): saves by Galaxy Sim ID; parked ships
   keep exact offsets; every pilot input is recorded by tick and replays bit for bit (39,740 ticks with
   irregular frames in a test; the in-game check replays its own flight); `/flightlog` and `/replay` in the
   developer console; flight trigonometry uses libm and the Rust type-checks for Windows, but nothing has
   been run on Windows yet.
6. **I5 — Generator in Rust (later, large).** Port the Python generator (stars → planets → worlds →
   moons → histories → interest) to Rust crates per PLAN.md §3, removing Python and the pack size limit.
   Phase 7 rendering (body shaders from derived properties) follows.
   **Done 11 December** (user chose: Rust replaces Python, matching the published statistics rather
   than individual systems; plan and results in `specs/i5-rust-generator.md`): `gx_galaxy`, `gx_system`
   and `gx_stats` reproduce all 54 scorecard rows and the interest tiers; SM2 generates systems in the game
   and the galaxy grows where ships go (no bundled region); the galaxy map runs on Rust; Python is retired.

## Decisions (user, 11 December 2026)

1. **Code layout: Galaxy Sim is an independent repository that SM2 includes.** Galaxy Sim must stay useful
   and workable on its own (generator, reports, map, flight sandbox) and never depends on SM2. SM2 is the
   game and pulls Galaxy Sim in at a pinned revision (git submodule, e.g. `SM2/galaxy_sim/`), with Cargo
   path dependencies on its crates (`gx_core`, `gx_field`, `gx_sim`). SM2 lives in its own folder and
   contains Galaxy Sim (done in I0). Until Galaxy Sim has a remote, the submodule can point at the local repository.
2. **Travel: Galaxy Sim drives plus an autopilot.** The grav engine and the block/reactor jump replace SM2's
   supercruise, system warp and jump; SM2's "warp to a body" becomes an autopilot that flies the grav
   engine there.
3. **Thrust and gravity: real gravity, thrust from the build.** Gravity always acts. Ships get the thrust
   their thruster blocks give; not every ship can land on or take off from a planet (landers, shuttles and
   runners exist for that). The saved SM2 build (about 0.6 g) can orbit but not land on an Earth-like
   world, and climbing out of a planet's tidal zone takes it a long time (spiralling out with prograde
   burns). The ship presets in `gx_sim` become test cases; real builds supply mass, thrust, Jump Reactor
   count, generator output and other systems' draw.
4. **Galaxy data: bundled packs now, generator in Rust later.** Python exports packs at development time
   (for example every system within ~100 ly of Sol); the game ships the data. I5 ports the generator.
5. **Sol:** keep the real Solar System at Sol (SM2's hand-made system converted to `orbits v1`), generated
   systems everywhere else (assumed; PLAN Phase 8 adds real nearby stars later).

## Risks

- `main.gd` is 12,500 lines and owns travel, HUD and rendering together; I1–I2 touch much of it. Work in
  small, tested steps, keeping SM2's own behaviour for anything not yet migrated.
- Two GDExtensions (SM2's and `gx_gd`) must not both load in one project; SM2 calls the crates directly.
- Scale: SM2 positions are f64 km with 10⁶ km sectors; `gx_sim` uses f64 metres about the barycentre;
  rendering must stay camera-relative.
