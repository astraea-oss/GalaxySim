# Galaxy Sim: Plan

A procedural, physically grounded Milky Way for a third-person space sandbox,
built in Rust with Godot as the front end.

---

## 1. Goal

### What we are building
A deterministic galaxy generator that:

1. **Is more accurate than Elite Dangerous's Stellar Forge, and can prove it.**
   - Its stellar population matches modern data: about 70–75% M dwarfs, white dwarfs at
     about 5–8% of stars with roughly 10 white dwarfs per neutron star, brown dwarfs at about
     1 per 4–5 stars, and O and Wolf-Rayet stars as rare as they really are.
   - Its planet population includes sub-Neptunes, super-Earths, rogue planets, lava worlds,
     and other classes Elite leaves out.
   - It has the post-2014 structure: a bar, spiral arms with young clusters, the warp, and a halo.
2. **Is beautiful because it is accurate, not in spite of it.**
   - Rare bright stars dominate the sky. Brightness is rendered physically, with eye-like
     exposure adaptation.
   - Hot stars cluster in the arms and nebulae, giving regions distinct character: quiet red
     gaps between arms, brilliant arms, an old golden core.
3. **Produces coherent, occasionally remarkable systems.**
   - Systems have a recognisable structure ("peas in a pod" spacing and sizing) and a history
     that explains them.
   - Unusual bodies and star configurations (contact binaries, unstable triples, iron planets,
     ocean moons, pulsar planets) emerge from physics at realistic rarity, not from hand-placed
     randomness.
   - Each body's appearance follows from its properties: derived values drive the Godot shaders.
4. **Supplies the gravity data a game needs.**
   - Body positions at any time, and at each point in space **g** (gravity strength), **T** (tidal
     shear) and the gravity vector (`gx_field`).
   - What a game does with them (drives, jump rules, the moat) is game design and lives in
     SM2's `PLAN.md`.

### Design pillars
- **Deterministic:** the same seed produces the same galaxy on every machine. Only player
  changes are stored.
- **Derived, not chosen:** labels and rarities come out of the physics.
- **Measurable:** every claim about realism is backed by a statistics report against
  published targets.
- **Engine-independent:** all generation logic lives in Rust crates that don't depend on
  Godot. Godot only renders and handles input.

### Out of scope for this plan
Gameplay systems (ships, drives and flight, ship builder, economy, factions, combat), networking,
and art production. This plan covers the galaxy and its systems. Drives, flight and exploration pacing
moved to SM2's `PLAN.md` on 14 December 2026, and the flight code (`gx_sim`, `gx_cli`) moved to SM2's
`rust/crates` the same day (SM2 PLAN.md §5); `prototype/flight` and the map's "Fly here" are retired.

---

## 2. Drives (moved)

The drive model moved to SM2's `PLAN.md` (detailed spec: SM2 `docs/specs/drives.md`) on
14 December 2026, with the moat restored. Galaxy Sim supplies the inputs it reads: g, T, the
gravity vector and body positions (`gx_field`).

---

## 3. Architecture

A Cargo workspace that mirrors Ad Astra Factoria's layout:

```
Galaxy_Sim/
  crates/
    gx_core     coordinates (64-bit, galaxy-centred), stable hashing, per-stage RNG streams,
                units, deterministic maths (libm / fixed-point)
    gx_astro    physical relations: IMF, mass–radius, T_eq, atmospheric escape, tides,
                Roche/Hill limits, triple stability, simplified binary evolution
    gx_galaxy   density model, sector octree, stellar sampling, stellar evolution lookup,
                clusters, bright-star catalogue for each large sector, aggregate light
    gx_system   multiple-star tree → system type → history events → derivation →
                classification → interest score
    gx_field    orbits (`orbits v1`), body positions, g/T and vector gravity queries
    gx_stats    headless runner: bulk generation, reports against targets, plots
    gx_gd       Godot extension (gdext 0.5.5): the generator behind the galaxy map
  data/         isochrone tables (MIST/PARSEC), later Gaia and exoplanet catalogues
  godot/        Godot project
  reports/      generated statistics reports and plots (gitignored except baselines)
  PLAN.md
```

### Determinism rules
- Seeds are hashed, never taken from a shared generator:
  `hash(galaxy_seed, level, x, y, z)` for sectors and `hash(system_seed, STAGE_ID, index)`
  for each stage. Retuning one stage must not change the output of the others.
- Canonical outputs (positions, masses, IDs, orbits) use only basic f64 arithmetic, `libm`,
  or fixed-point maths. Never use platform `sin`/`exp`/`pow` for these.
- Visual-only values may use whatever is fastest.

### Headless flight interface

Moved to SM2's `PLAN.md` §3 (SM2 is the game; github.com/astraea-oss/SM2).

---

## 4. Phases

Each phase ends with a **review gate** (§5). A phase is finished only when its gate passes and
you've signed off.

### Phase 0: Workspace setup
- Workspace, `gx_core` (hashing, RNG streams, coordinates, units), CI running tests on Linux
  and Windows, a `justfile`.
- **Output:** a seed produces a sector ID and RNG streams with stable hashes.

### Phase 0a: First playable flight
- Done as part of Phase 6 milestone 6.1; flight now belongs to SM2 (§2).

### Phase 1: Stellar population (in a small region)
- The Python galaxy prototype was the first simulation milestone; since I5 (December 2026) the
  generator is Rust (`gx_galaxy`, `gx_system`) and Python is retired. The model and its sources are
  described in [the generator model](specs/generator-model.md); the published reports stay in `reports/`.
  The flight sandbox follows the galaxy work.
- `gx_astro`: Kroupa/Chabrier IMF down to 0.01 M☉, lookup in MIST/PARSEC isochrone tables,
  final states (white dwarf, neutron star, black hole).
- `gx_galaxy`: thin disc, thick disc, halo, and bulge/bar densities with age and metallicity
  distributions. Poisson sampling for each sector.
- **Output:** a generated region of about 100 pc around the Sun. Check the number
  of individual stars and brown dwarfs by mass against population estimates that
  account for missed objects and include individual companions. Use RECONS for the
  nearby-star census and the Gaia colour–brightness diagram to check stellar colours
  and brightness.

### Phase 2: Galaxy structure and scale
- Use Model 9 as the structural baseline. Test the long bar against its measured
  extent and keep the simulated density profile alongside the nearby-star checks.
- Check stellar surface density along and across the inner bar against published
  Milky Way profiles. Reserve validation radii and check the solar mass column
  against a separate estimate.
- Compare equal 100-pc spheres in the inner disc, solar neighbourhood and outer
  disc using the same birth-mass bands and count scale across model versions.
  Use the solar neighbourhood as the control for age and iron-abundance changes.
- Check disc thickness by age and the share of old stellar mass in those three
  regions. Use the resulting flared disc as the smooth background for spiral
  arms, the warp, clusters and associations. Preserve the measured mass per
  area as structure is added, and track the remaining outer-disc age bias.
- Model 16 uses finite spiral-arm fits from young Cepheids and compares them
  with measured maser positions. Use a separate radial star-formation profile
  for the youngest thin-disc population, and generate its clusters and
  associations through the same path used for the map and the local catalogue.
  Check the mean density around each ring, the thin-disc warp and the local
  rate of compact young groups. Treat the far-side arm connections and the
  spread of dispersed young stars as provisional.
- Model 17 extends the spiral pattern through the poorly mapped side of the
  disc. Blend the inferred ridges into the fitted arm segments and anchor the
  far-side Scutum–Centaurus path to its measured maser position.
- Model 18 uses the paired main arms to fill gaps in angular coverage while
  retaining uneven branches. Check the resulting young-group density in equal
  wedges on opposite sides and preserve its average at each radius.
- Model 19 redistributes diffuse thin-disc stars into two broad arms attached
  to the bar, preserving the mass per ring and the calibrated volume at Sol.
  Check stellar-mass contrast and sample generated arm and interarm sectors.
- Validate named arm segments in the full 3D model. Record which survey or
  tracer constrains each feature, where it looked, what it could detect or
  measure, and how uncertain the distances are. Use published corrections
  within their stated range. For direct catalogue comparisons, apply the
  survey footprint, distance, dust extinction, crowding and sample cuts to a
  simulated catalogue wherever they affect that sample. Apply these effects
  only for validation.
- Use named maser positions with their distance uncertainties to anchor young
  arm segments. Use infrared constraints for broad stellar arms, and check
  arm connections against independent tracers where available. Use counts or
  apparent gaps to constrain density only where coverage and completeness
  support that inference. Treat regions with little coverage as uncertain and
  test plausible continuations against the measured landmarks, the radial mass
  and star-formation budgets, and the neighbouring segments. Keep the same
  segments and metrics in successive reports.
- Nebula placement.
- Sector octree, aggregate light for each sector, bright-star catalogue.
- A navigable Godot galaxy map with a point cloud, density glow, pan and zoom,
  coordinate lookup, and sector selection. At local scales, query the stellar
  generator for selectable objects, type filters, and exact counts by type
  within the inspected volume. Inspect groups at galaxy scale and plot
  destinations to individual objects. Show saved flagship builds at known
  system locations. Use an orbit camera at both scales, with face-on and
  edge-on presets, a movable focus with a range grid, and neighbourhood queries
  at an explicit height. Allow any selected object to become the journey start
  and show the next leg's lateral, signed vertical, and direct distances.
  Exercise navigation, catalogue inspection, and camera controls headlessly.
- **Output:** a whole-galaxy map, density profiles, and the age and type distribution of
  each region.
- **Baseline (signed off 10 December 2026):** Model 25 is the Phase 2 structural
  baseline. Further outer-disc tuning is paused, because the remaining differences are
  smaller than the disagreement between the published studies (Lian and Imig differ by
  35% at the solar radius). Open residuals, tracked on the scorecard: total mass at 12 kpc
  above Lian and Imig, the asymmetric giant excess just below the warped midplane, and an
  age-dependent outer flare (the along/across bar ratio at 12 kpc was resolved in #36 by
  evaluating it on the bar+disc without the two-arm stellar spiral, matching Portail et al.
  2017's non-spiral bar model). A single thicker flare (0.285 per kpc) improved the Gaia giant counts but
  failed the age-group thickness check, and a weaker global warp did not remove the
  regional asymmetry. Model 27 refits the thin-disc age–height relation to Imig et al.
  (2025) at the solar radius (122 pc at birth plus 37 pc per Gyr), which removes the 17%
  shortfall for 2–4 Gyr stars near the Sun with every local census check still in range.

### Phase 2b: Interstellar medium and sky
- Galaxy Sim gains its **interstellar medium** (glossary): six gas phases, interstellar dust,
  molecular clouds with filaments and cores, H II bubbles, pillars and globules, supernova remnants
  and superbubbles, the Galactic magnetic field and cosmic rays. It is one scale-consistent
  continuous function (ADR 0004), canonical (ADR 0005), catalogued near Sol and seeded elsewhere
  (ADR 0002), and sits behind a small query interface in `gx_galaxy`: density per phase averaged
  over a chosen scale at a point, and column per phase, total hydrogen column, extinction and
  reddening along a line. Star records stay intrinsic; callers apply extinction through the line
  query. See issue #37 for the full specification.
- A new visual-only **sky bake** (`gx_sky`, ADR 0007) turns the stars and the medium into the sky
  SM2 draws, from any viewpoint, including inside a nebula and outside the galaxy.
- **v33:** the medium, the sky bake and every check except the star-formation switch. Young groups
  keep the fitted Elia formation rate. Phase 2's Gaia comparisons switch to the model's own
  extinction.
- **v34:** star formation derived from the gas (ADR 0006): young groups are born in the dense
  structure of molecular clouds. Rows this moves are judged on their published ranges, and the young
  lineage's golden entries are re-baselined.
  - As built (#64, ADR 0008): a cloud forms stars at its gas over a depletion time of 0.46 Gyr at 5 kpc,
    0.73 at the Sun and 2.0 at 15, held at 0.46 inside 5 kpc, and 0.53 in the central molecular zone.
    Nothing is scaled to a total: the clouds make 2.4 M☉/yr (2.1–2.8 over 20 seeds), 0.53–0.58 Gyr
    galaxy-wide, above Licquia & Newman 2015's 1.65 ± 0.19 and inside Elia et al. 2022's 2.0 ± 0.7.
  - The way dense gas forms stars then varies with radius (1.5 times Lada et al. 2010's rate at 5 kpc,
    1.05 at the Sun, 0.4 at 15 kpc), because clouds' dense shares do not.
  - Near Sol groups are born in the catalogued clouds (review of Phase 2b), whose molecular cores hold
    0.33 M☉ pc⁻² of hydrogen within 1 kpc against CO's 0.68 and the solar circle's 1.25: half the shortfall
    is real. Their rate agrees with the one counted from OB stars there.
  - Young groups cover ages 1–30 Myr and field stars start at 30 Myr, so stars under 1 Myr are in
    neither. The field disc's own recent star formation is far higher than the groups'; changing it
    would move field stars, and waits for its own decision.
  - Checked by #65 (`reports/v34-checks.md`), with nothing retuned: the total rate, the profile's
    normalisation, the contrast on the model's own arms, the bar's far end, a W43-like complex and the warp
    at 15 kpc are inside their published ranges. Pending: too much forms inside the solar circle. Young stars did not
    crowd onto the Milky Way's *measured* arms, which v35 answers.
- **v35:** the gas follows the Milky Way's measured spiral arms (ADR 0009). Molecular clouds, the arms'
  warm ionised gas, dust lanes and cosmic-ray sources share one map: the seven arms of Lin et al. 2026, with
  *inferred* continuations where nothing is measured. Young groups, H II regions, remnants and pillars
  follow through the clouds. Old stars keep their two broad arms, and field stars do not move. Arms hold 1.5
  times the molecular gas between them (Colombo et al. 2022); ring means are unchanged. Atomic gas has no
  arms: no contrast is published for it on these. The arms' warm ionised gas keeps YMW16's own widths and its
  thin Local Arm. The checks against arm tangents in gas, which the map did not
  use, are only partly met.
- The medium follows measurements where they conflict with #37's numbers. The local atomic plateau
  is 6.9 M☉ pc⁻² hydrogen only (McKee, Parravano & Hollenbach 2015), not ~10, which reads a value
  with helium as hydrogen only. Interstellar dust follows each gas phase through that phase's **depletion**:
  cold atomic gas is fully depleted and warm atomic gas carries 0.42 of its dust per hydrogen
  (Jenkins 2009), scaled so the gas at the Sun, phases mixed by mass, has gas-to-dust 136 (rising
  0.087 dex/kpc outward). Extinction comes from Gordon 2023 in every band (SF11 is
  a cross-check, not a source), on a scale set by Lenz et al. 2017's N_HI/E(B−V) for atomic gas.
- Rows that need later tickets are marked pending in the scorecard: they are measured and printed
  against their range but do not fail the card. Today the Galactic-centre A_Ks waits for an inner-Galaxy
  extinction law, the hot gas inside 3 kpc for an inner hot-gas profile, and the reddened-sight-line
  N_H/E(B−V) stays pending: the phases' fixed dust per hydrogen sets it, not turbulent structure. The outer
  molecular vertical centroid is measured in the area its CO survey covered, which cuts off the warped layer
  toward l = 90°. Turbulent structure (#46) adds 13 turbulence rows; the warm
  ionised structure function and sight-line scatter pass and the rest are
  pending, each with its reason: the atomic ones on the smooth gas near Sol, the emission measure on the warm ionised layer's filling factor. The Local Bubble (#49) brought
  the low-column N_HI/E(B−V) inside its range and halved the polar reddening; the rest of the polar
  excess is the smooth layers above the bubble, which wait for the 3-D dust map to replace them within
  its range (a follow-up to #49). Two #53 rows are pending on follow-ups, not
  tickets: the mean of the north and south polar-cap rotation measures, which no mirror-symmetric field gives (only the half-difference
  is scored), and Platania et al.'s 0.408–7.5 GHz synchrotron index of 2.76, which the measured
  local electron spectrum (index 2.9–3.4 at 3–20 GeV) cannot give; the 2.3–33 GHz index (3.22) is
  scored instead. Remnants' optical [S II]/Hα is measured on #58's own Cloudy shock grid.
- The Galactic magnetic field is UF23 (eight-variant ensemble, Base by default) with UF26's random
  field, its disc on the gas warp; cosmic rays are separable analytic spectra normalised to the
  local interstellar spectra at the Sun, from the sim's own star formation flattened to Fermi's ring
  densities; the Fermi and eROSITA bubbles add hot gas, shock heating and (Fermi) electrons and
  field. Their γ-ray and X-ray brightness is scored with the γ-ray (#60) and X-ray (#59) skies.
- The X-ray and ultraviolet sky (#59, `gx_sky::xray`, `UltravioletBand`) bakes 0.25, 0.75, 1.5 and
  2–10 keV from our own Cloudy hot-plasma table behind photoelectric absorption (hot gas, remnants,
  Sazonov et al. 2006's stars, the extragalactic background), and GALEX FUV and NUV from MIST
  colours, G23 extinction and dust scattering. `non_visible_bands` scores ROSAT, the hard X-ray ridge
  and GALEX. The ridge passes; 18 rows are pending, likely on the Local Bubble's hot gas, the inner
  hot halo's density, bright catalogued remnants, scattered ultraviolet light near the plane and
  unexplained far-ultraviolet light. The ROSAT rows leave out what outshines 10 times its region's
  median; three pass only because of that (`data/README.md`).
- The radio and γ-ray sky (#60, `gx_sky::radio`) bakes 21 cm with cold-gas self-absorption, CO
  J=1–0 through an outward-rising X_CO with the CMZ's lower one, 408 MHz / 1.42 GHz / 22.8 GHz
  continuum (synchrotron from #53 as it is, free-free from ionised gas and H II regions, spinning
  dust, the CMB) and 0.03–1000 GeV γ rays (pion decay, bremsstrahlung, inverse Compton, the Fermi
  bubbles), anchored to the local emissivity. `non_visible_bands` scores region means against
  HI4PI, Dame CO, Haslam, WMAP K and Fermi's diffuse model, sampled on sight-line grids fine
  enough in latitude for the plane. Four plane rows are pending. The inner atomic disc follows Marasco et al.
  2017 (4.5 M☉ pc⁻² averaged over 3 kpc–R₀, rising to the local 6.9 at R₀), which brings the inner
  21 cm and inner γ rays inside their ranges, with `atomic_mass` restated as hydrogen only (Kalberla
  & Dedes' surface densities include helium, per McKee et al. 2015). The anticentre's 21 cm is still
  1.26× HI4PI, like the local sky. The outer
  molecular gas is low (CO), #53's
  synchrotron is bright (408 MHz), and the outer γ-ray index is too steep (2.80 against 2.65). The
  free-free was counted too high until the code review: the ray took the H II regions' gas a second
  time and packed the rest denser than the optical sky's pressure balance allows. #52's supernova
  remnants shine in the continuum as limb-brightened shells at their Σ–D brightness; their shock
  lines come from #58's own Cloudy shock grid (the published libraries carry no licence).
- Molecular clouds hold **filaments** and **prestellar cores** (#47): curved Plummer cylinders 0.10 pc
  wide with p = 2.2 and cores from Könyves et al. 2015's mass function, exact in every query down to
  0.02 pc. How much of a cloud is in filaments, and how unevenly, follows its star formation, drawn
  with the spread of Lee et al. 2016 and normalised so all dense gas together forms 1.7 M☉ yr⁻¹ (Lada
  et al. 2010). A cloud first splits into 48 clumps that fill it evenly, which gives its column PDF a
  lognormal body; the molecular statistics #46 left pending are now in range, with 11 new rows.
- CO-dark gas (Model 36, ADR 0010): the molecular hydrogen CO surveys miss, at Pineda et al. 2013's
  surface density, in complexes the size of the nearby clouds' envelopes. It fills the gaps between the
  inner plane's clouds, scored against Marshall et al. 2006's extinction to 3 kpc in six sectors.
- Molecular clouds follow the measured size at a given mass, R = 31 pc (M / 10⁵ M☉)^0.37 above 2×10⁴ M☉
  (our fit to Miville-Deschênes et al. 2017's catalogue), not their M = 36.7 R^2.2 inverted, which made
  10⁷ M☉ clouds 300 pc in radius. They stay round: the catalogue shows no flattening up to 130 pc. A
  cloud's centre strays from the mid-plane by the layer's published dispersion less its own, so the
  layer is 123 pc thick at R₀ over seven seeds. Nearby clouds whose young stars have been counted form
  stars at their published rates.
- Supernova remnants (#52) come from the sim's own young-group stars that collapsed in the last
  15 Myr, plus field collapses and Type Ia seeded by rate (2.4 per century, 3.5:1). Truelove &
  McKee 1999 and Cioffi et al. 1988 give each remnant's size and stage until its shock slows to twice
  the local fast magnetosonic speed; Weaver et al. 1977 bubbles grow around groups with two or more
  supernovae until they stall against the gas and field pressure. Radio brightness is a synchrotron
  estimate with ε_e = 10⁻³, scored as a population (Green's count above his completeness limit, sizes,
  Σ–D), not remnant by remnant. Remnants do not yet move gas into shells or carry filaments from the
  turbulent noise (#46).
- Warm ionised gas is YMW16's thick and thin discs plus their spiral-arm ionised gas, whose ring mean
  rides on the medium's single set of gas arms (ADR 0009, from the bar's end), with YMW16's
  weak Local Arm. Together they hold 1.2×10⁹ M☉ of hydrogen, between
  Ferrière 2001's ≳ 1.13×10⁹ and KK09's 2×10⁹ (a mass-model value from an older, higher column). The
  diffuse layer's rows (column, mid-plane density, temperatures) are measured at Sol, where the
  pulsars and WHAM measure it, away from the arms. Ionising leakage (#50) reshapes the arm gas
  around leaky H II regions rather than adding to it: each leaky region's halo takes its Strömgren
  share of the arm gas and the smooth arms keep the rest, so the warm ionised mass is unchanged. Hot disc gas Nakashima et al. 2018's disc (their
  n counts every particle, so hydrogen is 0.61/1.36 of it); hot halo gas Miller & Bregman 2015's β
  model normalised to their 3.8×10⁹ M☉ within 50 kpc. Temperatures, ionisation state and filling
  factors are derived at query time, never stored.
- H II regions (#50) are those of the young groups, born in molecular clouds since v34. Each blows a bubble
  into its parent clump (Hosokawa–Inutsuka expansion, stalled by the clump's turbulent pressure,
  StarBench), with an ionised shell 0.25–0.4 of its radius thick. A region whose clump is too small
  to absorb its light is density bounded: it leaks the rest (its **leak fraction**, ≥ 40%
  luminosity weighted, as Pellegrini et al. 2012 find) and has no ionised rim. The galaxy map's
  nebula records keep their older Spitzer radii (capped at 30 pc) until they read the medium's.
  Bright leaky regions are fainter in Hα than their output, so above 10³⁷ erg/s only ~37% are optically
  thin, where Pellegrini et al. find most are: the bright end needs more than mass-limited leakage.
- Nebular lines (#58, `gx_sky`, visual only): line bands (Hα, [N II], [O III], [S II]) and 19
  lines inside every broad band's passband, from the diffuse warm ionised gas, H II region shells
  and halos, and radiative remnants. Ratios to Hα are PyNeb fits × Méndez-Delgado et al. 2022
  abundances × ion fractions from our own Cloudy grids (`gx_stats reduce-nebular`,
  `data/nebular_lines.json`). Diffuse clouds are capped at thermal pressure balance, which brings
  the diffuse share of Hα to ~29% (PHANGS 20–55%); the medium's f(z) alone gave 77%. Two rows are
  pending on follow-ups: H II [S II]/Hα (leaky regions are wholly density bounded, so they have no
  S⁺ zone; real ones leak through holes) and the [N II] rise toward faint sight lines (the line
  sky's Hα range at |b| > 10° is too narrow). The Magellanic Stream's Hα is not drawn.
- New rows are judged on a committed published-targets table (`data/published_targets.json`: value,
  accepted range, citation); existing rows keep comparing with Python's card.
- **Gate (at v33 and again at v34):** the standard checklist; a green `medium` scorecard group plus
  the `sky`, star-formation and arm-contrast checks; sky postcards from the review seeds and from
  outside; and the bake-time and medium-query performance budgets. Golden hashes are a regression
  alarm, the published ranges are the gate (ADR 0006).
- **Signed off (31 December 2026, Model 36, #66 / #37):** `medium` (including all v34 star-formation
  and arm-contrast rows) has 0 non-pending failures; Model 36 sky postcards (review seeds and exterior
  views) checked; 29-band light bake meets its 60 s budget (51.5 s; single V-band bake 31.1 s under
  load). Six remaining non-pending `outside_view` / `sky` optical colour and face-on dimming rows are
  tracked separately in #81.

### Phase 3: Multiple-star systems
- **First milestone (Model 26):** seeded binary and triple systems. Systems are formed by
  regrouping the individually sampled objects, so the calibrated individual mass function and
  local census counts are preserved. Companion rates for 0.075–2 M☉ primaries come from
  the Kirkpatrick et al. (2024) 20-pc census, other primaries from Duchêne & Kraus (2013).
  The check is both system and object counts against the census. Binary evolution, unstable
  triples and quadruples come next.
- `SysNode` hierarchy tree. Companion fraction, period, mass ratio and eccentricity from
  Raghavan 2010 and Moe & Di Stefano 2017.
- Mardling–Aarseth stability test. Unstable young triples are kept and flagged. Unstable old
  ones decay into runaway stars or mergers.
- Simplified binary evolution (Hurley 2002 rules): contact binaries, Algol-type systems,
  cataclysmic variables, X-ray binaries, blue stragglers, Sirius-like pairs.
- **Output:** a multiplicity report, and rarity counts for each exotic configuration.

### Phase 4: Planetary systems
- **Phase 4a (in progress):** empirical planet population on every generated star, scored
  against surveys on the scorecard, with 50 postcards for reading through. See
  `specs/phase-4a-planets.md` for the design, review changes and open items.
- **Phase 4b (first version built):** cold planets, wide giants, circumbinary planets and
  planetesimal belts, scored against microlensing, imaging, debris-disc and white-dwarf
  surveys, plus gameplay shares of systems with belts and outer objects. See
  `specs/phase-4b-outer-systems.md`.
- **Phase 4c (first version built):** composition, atmospheres, climate, water, spin and tides
  for every planet, plus moons and rings, with player-facing world types. See
  `specs/phase-4c-worlds.md`.
- **Phase 4d (first version built):** rogue planets, lonely hot Jupiters, dynamically hot
  systems, giant-planet instabilities with belt depletion, and per-system history logs. See
  `specs/phase-4d-histories.md`.
- **Phase 4e (first version built):** planetary systems in the Godot map. A region planet
  survey with planetary-system and rogue-planet layers, and a system view (log-scale orrery,
  host selector for multiple stars, body cards, history) built from the same record as the
  postcards. See `specs/phase-4e-system-view.md`.
- Starting conditions: disc mass, snow line, S-type and P-type stable zones.
- System type sampling (compact multi-planet, Solar System-like, hot Jupiter, eccentric
  giants, sparse), plus peas-in-a-pod sizing and spacing.
- History events: migration, scattering (which produces rogue planets), resonance capture,
  giant impacts, moon capture, tidal disruption (which produces rings), atmosphere
  stripping, Kozai–Lidov cycles, and consequences of stellar evolution.
- Derivation: mass→radius (Chen & Kipping), composition, T_eq, cosmic shoreline atmosphere
  retention, tidal locking, radiogenic and tidal heating, greenhouse, phase of water.
- Classification from derived properties. Event log saved for each system.
- **Output:** a planet population report against occurrence rates, plus a sample of
  "postcards".

### Phase 5: Interest tuning
- **Phase 5a (first version built):** interest scores calibrated against 55,112 systems near the Sun,
  with reasons, a Notable systems map layer, postcards and a regional report. See
  `specs/phase-5-interest.md`. Binary evolution and quadruples are complete through 5b.6 at Model 37
  (`specs/phase-5b-binary-evolution.md`: companion cascade, pair interactions, orbital decay, barium
  stars, supernovae in pairs, X-ray binaries, system records, log lines, and interest traits).
- Interest scoring for each body and system (rarity, extremes, unusual combinations).
- Tune uncertain event rates within the bounds the literature allows.
- **Output:** interest-score histograms by region. How many notable finds a player meets per
  jump is a game pacing check, now in SM2 (PLAN.md §4).

### Phase 6: Gravity fields (drives moved to SM2)
- `gx_field`: g/T queries, analytic Kepler positions for stable systems, a deterministic
  fixed-timestep simulation for flagged unstable systems.
- `orbits v1` export: what the map shows is what a game flies.
- Drives, flight milestones 6.0–6.3 and their results moved to SM2's `PLAN.md` on 14 December 2026.

### Phase 7: Rendering
- Physical star brightness and exposure adaptation. Galaxy Sim supplies the sky bake (Phase 2b:
  stars, the interstellar medium and other galaxies from the observer's position); SM2 draws it as
  the skybox.
- Derived properties drive body shaders (temperature, volcanism, ice, atmosphere, rings),
  plus visuals for contact binaries and accretion.
- **Output:** screenshots of the same set of systems at each iteration.

### Phase 8: Real data merge
- Gaia DR3 stars filled according to catalogue completeness (procedural stars only below the
  Gaia detection limit), known exoplanets, catalogues of clusters and nebulae. Licence and
  attribution checked.
- **Output:** the solar neighbourhood shows real stars with no duplicates and no gaps at the
  boundary.

---

## 5. How output is reviewed

Each gate uses the checks applicable to its deliverables. I run the automated checks and
prepare the reports, and you review the results at each gate.

### 5.1 Determinism (automated, every commit)
- Golden-hash tests: fixed seeds → hashes of sectors, systems and fields stored in the repo.
  Any change fails CI unless the baseline is deliberately updated.
- Hashes must match across platforms (Linux and Windows in CI).
- Independence between stages: changing parameters in stage N must leave the hashes of
  earlier stages unchanged.

### 5.2 Statistics (`gx_stats`, every phase)
- Generate a large sample (10⁵–10⁷ objects depending on the phase) and compare it against
  published targets. Rows judged on the literature live in `data/published_targets.json` with a
  value, an accepted range and a citation; the rest compare with Python's published card.
- The report shows pass, warn or fail for each metric, plus plots (colour–brightness diagram,
  mass function, period and mass-ratio histograms, planet radius against period, density
  maps).
- Starting targets:

| Metric | Target | Source |
|---|---|---|
| M-dwarf share of stars (not counting brown dwarfs) | ~70–75% | RECONS, Gaia census |
| White dwarf share | ~5–8% | 20-pc white dwarf census |
| White dwarf : neutron star ratio | ~10 : 1 | Population estimates |
| Brown dwarfs : stars | ~1 : 4–5 | Kirkpatrick et al. 2021 |
| Multiplicity of Sun-like stars | 56 / 33 / 8 / 3 % (single / binary / triple / higher) | Raghavan et al. 2010 |
| Multiplicity of M dwarfs | ~25% | Duchêne & Kraus 2013 |
| Objects per system with a stellar primary, 20 pc | 1.35 | Kirkpatrick et al. 2024 |
| Contact binaries among Sun-like stars | ~1 in 500 | W UMa surveys |
| Hot Jupiters around FGK stars | ~0.5–1% | Kepler and RV surveys |
| Radius gap at 1.5–2 R⊕ | Present | Fulton et al. 2017 |
| Planets ≥ 1 per M dwarf on average | Yes | Kepler and TESS M-dwarf studies |

- The **scorecard** (Python's published values in `reports/scorecard.json`; the Rust generator is measured
  against them with `just scorecard`, results in `reports/rust-scorecard.json`) puts the same
  checks for every model version in one table, with each published value or the range
  where studies disagree. Every trial is compared there before it is adopted.
- An **Elite comparison table** goes in every stellar report: our share for each type
  against Elite's (from EDAstro) against reality. This is how the "more accurate" claim is
  backed up.

### 5.3 Visual review (from Phase 2 onwards)
- A fixed set of review seeds: about 20 hand-picked locations covering the core, arms,
  gaps between arms, halo and solar neighbourhood. They are re-rendered every iteration so
  changes can be compared directly.
- Godot debug overlays: star type colours, g/T heatmaps, jump-block shells, stability flags.

### 5.4 Interest review (from Phase 4 onwards)
- **Postcards:** 50 randomly sampled systems summarised in a single report (stars, bodies,
  event log, interest score, thumbnail). Read through them like a player would: are they
  coherent, varied, and occasionally surprising?
- Whether exploration pays off along player routes is a game pacing check, now in SM2
  (PLAN.md §4).

### 5.5 Performance (from Phase 1 onwards)
Criterion benchmarks with starting budgets, to be revised once measured:
- One planetary system (stars, planets, history, derivation): ≤ 1 ms
- One sector at map level of detail: ≤ 5 ms
- A g/T field query: ≤ 1 µs
- Galaxy map overview: interactive frame rate on mid-range hardware
- Sky bake at 6×1024² on 8 threads (v33, `gx_stats sky-budget`): starlight grid ≤ 30 s, once per
  galaxy, then ≤ 30 s for a V bake or ≤ 60 s for all 29 ultraviolet to infrared and line bands. Radio,
  γ-ray and X-ray bakes have no budget yet: they march every texel and take hours at this size
- Medium queries on one thread, on average (v33, `gx_stats medium-budget`): a point ≤ 0.05 ms; cubes up to
  1 pc ≤ 1 ms, 50 pc ≤ 15 ms, 800 pc ≤ 150 ms, 3.2 kpc ≤ 600 ms, 12.8 kpc ≤ 1.5 s, 25.6 kpc ≤ 5 s,
  51.2 kpc ≤ 1.5 s, wider ≤ 0.5 s; a 40 kpc sight line in the plane ≤ 6 ms

### 5.6 Autonomous flight playtests

Moved to SM2's `PLAN.md` §3 (SM2 is the game; github.com/astraea-oss/SM2).

### Gate checklist (each phase)
- [ ] Determinism tests pass, and baselines were only updated deliberately
- [ ] Statistics report: no fails, and every warn explained
- [ ] Visual review seeds checked
- [ ] Performance within budget, or the budget revised with a reason
- [ ] You've signed off

---

## 6. Open questions
- Galaxy seed strategy: a single canonical galaxy, or one per server or save?
- Multiplayer: is canonical generation server-authoritative, or must every client
  regenerate identically? This decides how strict the fixed-point rules need to be.
- Starting playable region: the whole galaxy at launch, or an expanding frontier?
- Licence check for Gaia, MIST/PARSEC, and catalogue redistribution in a commercial game.
- Drive constants are a game question, now in SM2 (PLAN.md §6).
