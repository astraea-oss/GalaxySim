# Phase 4e: planetary systems in the Godot map (draft spec)

Status: draft for review, 11 December 2026. Builds on Phase 4d (planet stream 3, outer stream 1,
worlds 1, moons 1, histories 1, rogues 1) and the Phase 2 Godot map in `prototype/galaxy_map`.

## Goal

Everything since Phase 4a is visible only in HTML reports. This phase lets the player pick any
star on the map, open its system and read it: stars, planets, moons, rings, belts and history.
It changes no generated values: the map shows exactly what the reports score.

## Principle: one source of truth

The map already asks the Python generator for a region (`inspection.py`, run by
`region_loader.gd`). Systems are fetched the same way. A single function builds the system
record, and both the postcards report and the map use it, so they cannot disagree. Values used
only for drawing (orbit orientation, where each planet is on its orbit) come from a separate
display stream and are marked as visual only.

## 1. System record (Python, `system_view.py`)

- `system_record(seed, members, grid)` returns the postcard card (stars, planets with world,
  moons and rings, belts, history, summary) plus drawing data:
  - per orbit centre ("host"): name, member stars, conservative and optimistic habitable-zone
    edges (Kopparapu 2014, from the host's combined luminosity and the hotter star's
    temperature), formation snow line, and the stable range already used for placement;
  - per star: radius (R☉) for drawing, colour key, and for companions their orbit around their
    host (semimajor axis, eccentricity);
  - per planet: a display name (host letter plus b, c, d… outward, as in exoplanet naming),
    argument of periapse and mean anomaly at epoch (display stream, visual only), and the
    period for animation.
- `postcards.py` is refactored to call `system_record`, and its HTML keeps working.
- CLI: `python -m prototype.galaxy_lab.system_view --seed 42 --id 510:0:1:0:131 --pc x y z`.
  The system is regenerated from the star's position with `neighbourhood(seed, 0.001, pc)` and
  matched on its system ID, so any star or companion on the map opens its whole system. Brown
  dwarfs and remnants open too (with no planets, as generated).

## 2. Region catalogue additions (`inspection.py`)

- Every star marker carries its system's planet count, belt count, whether it has a habitable-
  zone world, and the one-line summary (for example "G star with 2 super-Earths, a cold Jupiter
  and an icy belt"). About 4 ms per system, so a 10 pc sphere costs about 1.5 s more.
- Region totals: systems with planets, with belts, with a world in the habitable zone.
- Rogue planets inside the sphere (Phase 4d): exact count and the 400 nearest as markers with
  mass, radius, temperature and label.

## 3. Godot map changes

- **Catalogue layers:** "Planetary systems" (stars whose system has at least one planet) and
  "Rogue planets". The statistics table gains the planet totals.
- **Star details:** the summary line, planet and belt counts, and an "Open system" button.
  Double-click keeps its current meaning (centre the view).
- **Rogue details:** label, mass, radius, intrinsic temperature, age.

## 4. System view (`system_view.gd`, new)

Replaces the star chart while open, keeping the sidebar; "Back to galaxy" returns to the same
map view and selection.

- **Layout:** a top-down orrery on a logarithmic distance scale with labelled rings at 0.01,
  0.1, 1, 10, 100 and 1000 AU, zoomed to fit the system (scroll to zoom, drag to pan). Linear
  scale is out of scope.
- **Orbit centres:** single stars show one diagram. Binaries and triples get a selector, one
  entry per host ("Star 1", "Star 2", "Stars 1 and 2"), and the other stars appear as bodies on
  their orbits around the chosen centre, so circumbinary and S-type systems are both readable.
- **Drawn:** stars coloured by type; habitable zone as a shaded green band (conservative darker,
  optimistic lighter); snow line dashed; belts as dotted bands whose density follows mass;
  planets as dots sized by log radius and coloured by world type; eccentric orbits as ellipses
  (sampled in true space, then mapped to the log scale); ring systems as an ellipse round the
  planet; moon count beside each planet.
- **Animation:** planets move on Kepler orbits. Speed control: paused, 1 day/s, 1 year/s,
  100 years/s. Visual only.
- **Details panel:** clicking a body shows its card. Planet: world type, mass, radius, density,
  gravity, flux, equilibrium and surface temperature, atmosphere, surface, water, day length,
  habitable-zone status, moons (each with size, distance, composition, volcanic flag) and rings.
  Star: type, mass, temperature, luminosity, age, iron abundance. Belt: range, mass label,
  composition, temperature, largest bodies. A "History" section lists the log.
- **Hover:** name and world type.

## 5. Checks

- Python tests: the system record is deterministic; postcards and `system_record` agree; every
  star of a system opens the same record; region planet counts equal the records' counts;
  rogue markers equal `neighbourhood_rogues` within the sphere.
- Headless Godot check (`system_check.gd`, like the existing checks): Sol's region loads with
  planet counts; the "Planetary systems" layer lists only stars with planets; opening a system
  shows one drawn body per planet, belt and star in the record; clicking a planet shows its
  card; the host selector switches centres in a binary; "Back to galaxy" restores the map
  selection and zoom; the rogue layer lists rogues.
- Existing Godot checks (`inspection_check`, `navigation_check`, `orbit_check`) still pass.

## Out of scope

3D bodies and shaders (Phase 7), flying between bodies and gravity fields (Phase 6), the Rust
port, a hand-authored Solar System at Sol, and linear-scale or side-on views.

## Review changes (Astra 6.2, 11 December 2026) — these override the draft

1. **System identity.** A marker's `id` is its `system_id` for a primary and `system_id` plus the
   component number for a companion; both Python and Godot take the first five parts as the system
   ID. A record is found with `neighbourhood(seed, 0.01, pc)` around the marker's original catalogue
   coordinates (never a screen or camera position), matched on system ID, sorted by component and
   checked for completeness. This also covers cluster members and existing overview bright stars.
2. **Habitable zone as the world generator defines it.** Bands use `worlds.host_for` (summed light,
   luminosity-weighted temperature for shared hosts) and `hz_limit`, as circular-orbit radii
   √(L / S_edge), keeping the 2600–7200 K clamp and its out-of-fit flag; no band when undefined. Planet
   status comes from its `World` (orbit-averaged flux), so an eccentric planet can sit outside the band
   it is classed in. The legend says so.
3. **Explicit fields and predicates.** Planets export `habitable_zone` (the five-way class),
   `in_habitable_zone` (conservative class and not a giant: the region "habitable-zone world" count)
   and `potentially_habitable` (stricter) separately, plus density, gravity, flux, and ring outer
   radius. Belts export largest body size and count, and `game_belt` separately from "any belt".
   Nulls stay null. Every system opens, including empty and substellar ones; postcard sampling is
   separate from record building.
4. **Separate region survey.** Ordinary inspection is unchanged. After it loads, the map requests a
   planet survey of the same sphere: one pass per distinct system (no moons or history), totals,
   a per-system summary keyed by system ID for every marker, the 400 nearest systems with planets
   (selected from the full scan, not the capped star markers), and rogues by `neighbourhood_rogues`
   with exact count and the 400 nearest (stable tie-break). The map shows "Surveying planets…" until
   it arrives. Full records load only when a system is opened, cached by seed and system ID.
5. **Frames and hierarchy.** Star positions are composed in AU from the stored hierarchy (B's
   relative orbit about A; C about the AB barycentre), then the chosen centre is subtracted. Tracks:
   relative ellipses for the other star of a pair, mass-weighted ellipses about a barycentre, and the
   outer ellipse for C (approximate when centred on A or B, labelled). Only the chosen host's planets
   and belts are drawn; other stars show their planet counts and switch frame when clicked.
   Placement limits are labelled as generator limits; an unbounded ceiling is JSON null; actual
   stellar eccentricities are drawn.
6. **Visual epoch and transform.** Periapse direction and mean anomaly at a fixed epoch come from a
   versioned display stream keyed by seed, the body's stable ID (planet `host_id` and `index`;
   star system ID and component) and purpose. Positions advance mean anomaly with the generated
   period and solve Kepler's equation. One radial transform R = k·ln(1 + r/r0), with r0 = r_max/10⁴,
   is used for orbits, dots, bands, labels and hit tests; zoom changes r_max.
7. **Mode transitions.** The system view is a sibling of the live chart. Opening it hides the chart,
   stops its input and clears held keys; map header actions and late region callbacks are held while
   it is open; "Back" (always available) restores the untouched chart. The headless check uses real
   input for Open, planet selection, host switching and Back, opens a companion from the list and an
   overview bright star, and opens a second system while the first is loading. Python fixtures cover
   a grouped system, a white dwarf with survivors and a shared host, and the pre-refactor postcard
   output is kept as a fixture.

Optional suggestions taken: designations A b, B b, AB b (game designations assigned outward); a
legend (log distance, exaggerated body sizes, circular-orbit habitable zone, formation snow line);
moon distances in planet radii with irregular moons counted separately; the view opens on the
selected star's host with planet and belt counts beside each host choice.

## First results (system view 1; seed 42)

- Sol's 10 pc sphere: 223 of 349 systems have planets, 243 have belts, 155 have a non-giant world in
  the conservative habitable zone (10 potentially habitable), and 9,534 rogue planets lie inside it.
- Cost: opening a system about 1 s (mostly Python start-up); a 10 pc survey 2.2 s, 20 pc 8.6 s, run
  after the ordinary catalogue so inspection stays as fast as before.
- The refactored postcards reproduce the saved pre-refactor output exactly (fixture test).
- Checks passing: 10 Python tests (`test_system_view.py`: determinism, every star opens the same
  record, cluster member, white dwarf with survivors, circumbinary host, outward designations,
  habitable-zone bands against world classes, survey counts and summaries against full records,
  rogue counts and nearest markers against `neighbourhood_rogues`); the headless `system_check.gd`
  (survey totals, planetary-system and rogue layers, Open system by real clicks, one drawn body per
  star, planet and belt, planet card, Back restoring zoom, region and selection, a companion opened
  from the list, host switching, a second system opened while the first loads, an overview bright
  star, and an e = 0.9 orbit at periapse and apoapse); and the existing inspection, navigation and
  orbit checks.
- The view fits the chosen centre's planets, belts and habitable zone; companions too far away are
  pinned to the edge with their distance (for example "B · 9 planets · 3202 AU away").
