# Phase 5a: interest scoring (draft spec)

Status: draft for review, 11 December 2026. Builds on Phases 4a–4e. Binary evolution (contact
binaries, cataclysmic variables, X-ray binaries, blue stragglers, Sirius-like pairs), deferred from
Phase 3, becomes Phase 5b with its own spec. Nothing here changes a generated value.

## Goal

Tell the player, for every system and body, whether it is unusual and why, with numbers that mean
something ("rarer than 99.7% of systems near the Sun"), and measure how often exploration turns up
notable finds.

## 1. Traits

A trait is a yes/no fact about a system, read from `system_record` (Phase 4e). Each has a plain
label. First list (grouped; thresholds provisional where marked):

- **Stars:** O, B or A star; Wolf–Rayet star; giant star; young star (pre-main sequence); white
  dwarf; neutron star; black hole; brown-dwarf system; binary; triple; close binary (period < 10 d);
  very eccentric binary (e > 0.8); metal-poor (iron abundance < −0.5); metal-rich (> +0.3);
  very old (> 10 Gyr).
- **Architecture:** no planets; 8 or more planets; hot Jupiter; lonely hot Jupiter; warm Jupiter;
  cold giant beyond 10 au; wide giant beyond 30 au; planets around both stars of a binary;
  circumbinary planets; planets around a white dwarf; two belts (Solar-like layout); belt with dwarf
  planets; very massive belt (> 0.1 M⊕); giant-planet instability that ejected a planet.
- **Worlds (system has at least one):** each player world type (ocean world, temperate world,
  lava world, desert world, hothouse world, frozen water world, …); potentially habitable world;
  two or more potentially habitable worlds; world in the habitable zone of a binary pair;
  ultra-short-period planet (< 1 day); highly eccentric planet (e > 0.5); iron-rich world;
  planet above the deuterium-burning limit; bright rings; ringed planet in the habitable zone;
  4 or more large moons; impact moon (Moon-like); volcanic moon; moon larger than Mars;
  moon in the habitable zone (a large moon of a giant in the conservative zone).
- **Extremes (calibrated percentiles):** hottest surface, coldest world with air, longest day,
  densest and least dense planet, most massive belt, widest planet orbit; each is a trait when the
  system holds a body beyond the 99.9th percentile of the calibration sample.

## 2. Score

- **Trait frequency f:** the share of systems with that trait in a calibration sample.
- **Raw score:** the sum of −log₁₀ f over the system's traits with f < 0.1 (common traits add
  nothing). Summing treats traits as independent; it only orders systems.
- **Interest:** the calibrated rarity of the raw score, I = −log₁₀(share of calibration systems with
  a raw score at least as high). I = 2 means "about 1 in 100 systems is this unusual". Labels:
  notable (I ≥ 2), remarkable (I ≥ 3), extraordinary (I ≥ 4).
- **Why:** the three rarest traits, each with its frequency ("circumbinary planets · 1 in 90
  systems").
- **Bodies:** the same scheme per planet (world type, extremes, moons, rings, habitability), so the
  system view can flag the notable body.

## 3. Calibration

- **Sample:** every system in a 25 pc sphere around the Sun for seeds 42, 43 and 44 (about 25,000
  systems), stored as `data/interest_reference.json` with trait frequencies, raw-score quantiles,
  extreme-value percentiles and the generator versions. A version change makes the scorer refuse
  a stale table.
- **Reference:** rarity is measured against the solar neighbourhood. Other regions are scored
  against the same table, so an inner-disc region with more giants shows more notable giants.
- **Determinism:** the score depends only on the record and the table; no random draws.

## 4. Reports

- `interest_benchmark.py` + HTML:
  - trait frequencies with plain labels, the count in the sample and a binomial error;
  - interest histograms for 100 pc spheres in the inner disc, solar neighbourhood and outer disc
    (the regional-benchmark centres), a halo point and a young association;
  - **finds per 100 jumps:** simulated routes from each region centre, jumping each time to a random
    unvisited system 2–8 pc away (provisional jump range), counting notable, remarkable and
    extraordinary systems and the commonest reasons (a game pacing check, owned by SM2 `PLAN.md` §4
    since 14 December 2026; the range is out of date);
  - the 20 most interesting systems in the solar-neighbourhood sample with their reasons.
- Postcards show each system's interest and reasons.

## 5. Map

- The region survey adds each system's interest and top reason; a "Notable systems" layer lists the
  notable ones in the sphere, highest first.
- The system view and System tab show the interest label, the reasons and the notable bodies.

## 6. Provisional rates (listed, not tuned in 5a)

The report tabulates the provisional model rates that most affect rare traits, with their literature
range: impact-moon share (1/12), bright-ring share on cold giants (0.25), second warm belt (1/3),
instability ejection share (0.5), dynamically hot system share (0.3), disc-migration share of hot
Jupiters (0.05), rogue unbound share (0.99). Tuning any of them is a separate decision with a
scorecard comparison.

## Checks

- Tests: trait detection on fixture systems (circumbinary, white dwarf with planets, triple, lonely
  hot Jupiter); interest is monotonic in the raw score; the calibration reproduces itself (share of
  calibration systems with I ≥ 2 is 1% ± sampling error); the scorer refuses a table from other
  generator versions; survey, postcards and system record agree.
- Godot: `system_check.gd` extended for the Notable systems layer and the reasons in the System tab.

## Out of scope

Binary evolution (Phase 5b), player-route design beyond random jumps, interest from nebulae and
clusters (scenery rather than systems), and any change to generated values.

## Review changes (Astra 6.2, 11 December 2026) — these override the draft

1. **Distinct discoveries.** Traits are grouped in families of nested or equivalent facts (hot Jupiter ⊃
   lonely hot Jupiter; giant beyond 10 au ⊃ beyond 30 au; ocean world, temperate world, potentially
   habitable and Earth-sized rocky world with possible liquid water all describe modelled liquid
   water). The raw score sums, over families, the strongest included trait. Frequencies stay
   system-level (a find on any planet). Up to three *contributing* reasons are shown with the body
   or host designation; a zero score shows no rarity reason. Tier rates are reported by planet count.
2. **Exact tail lookup.** The table stores every distinct raw score (rounded to 10⁻⁶) with its
   inclusive exceedance count. I = −log₁₀(count/N); zero scores get I = 0; ties share I, so a tie at
   the cutoff can leave fewer than 1% notable. A score above the reference maximum shows "above all N
   reference systems" with I = log₁₀ N. A trait unseen in the reference is shown as "unseen in
   reference" and weighted as 1 in N (finite). Trait inclusion (f < 0.1) and weights are frozen in the
   table. Self-tests use exact fixture ranks (all-zero, tied cutoff, unseen trait, above maximum).
3. **Sample.** Fit on 25 pc spheres around the Sun for seeds 42–51 (about 54,000 systems); validate on
   seeds 52–54. Report counts and seed-to-seed spread. Tiers: notable (I ≥ 2) and remarkable
   (I ≥ 3); "exceptional" (I ≥ 4) is provisional and labelled with its handful of reference systems.
   Inner disc, outer disc, thick-disc/halo and an association are held-out comparisons scored
   against the Sun's table.
4. **Executable predicates and names** (examples): planets around both stars = planets on host [0] and
   on host [1]; circumbinary = a planet whose host has two or more stars; hot Jupiter = giant
   population, period < 10 d; lonely = no other planet on that host within 50 d; warm Jupiter = giant
   population, 10–200 d; mass above the deuterium-burning limit = mass ≥ 13 Jupiter masses; large moon
   of a giant in the habitable zone = giant-population planet classed conservative with a moon of
   radius ≥ 0.3 R⊕; tidally locked temperate world; Solar-like belts = two belts above the gameplay
   threshold on one host; dwarf planets = `Belt.has_dwarf_planets`; ejection from the structured
   instability record (exported in the system record), never from history prose.
5. **Extremes.** One value per eligible system (max, or min for coldest-with-air and least dense);
   the cut is the 99.9th (or 0.1th) percentile over eligible systems, stored with the eligible count;
   null temperatures and null days are excluded; "air" means a thin or substantial atmosphere;
   density badges need `composition_status` = resolved. Scope: a system score, plus planet badges
   (the planet-level traits each planet triggered); stars, belts and moons count through system
   traits; rogues are out of scope.
6. **Routes.** Start at the system nearest each region centre; each jump picks uniformly among
   unvisited systems 2–8 pc away (full shell, no region clipping); 100 arrivals per route, 10 routes
   per region; report finds per route (median, spread, chance of none), stranded routes, distinct
   reasons, cumulative tiers, and a uniform draw from the same region for comparison. Thick disc:
   1.5 kpc above the plane at the solar radius. Association: the nearest association to the Sun for
   the seed, by group ID.
7. **One extractor.** The survey scores full system records (moons, rings and instabilities included),
   so map, postcards and reports agree; notable systems are selected from the full scan, including
   planetless ones, before any display cap.
8. **Versions.** The table records trait-schema and scorer versions, generator versions, sample
   definition, counts and a fingerprint; scores computed against another table are refused while
   ordinary inspection keeps working.

Optional suggestions taken: Earth-sized rocky world with possible liquid water (0.8–1.25 R⊕, Earth-like
rock, potentially habitable); retrograde captured moon. Binary evolution stays in 5b, with Algol-type
systems restored to its checklist; Trojans wait for co-orbital modelling.

## First results (scorer 2, trait schema 1; reference seeds 42–51, 55,683 systems)

- **Scorer 1 (plain sum) failed the player test.** Rich systems pile up traits at 1 in 10 to 1 in 50,
  so a notable system needed a raw score of 12 and a black hole on its own (1 in 1,547 systems) rated
  only "more unusual than 81%". Testing decays of 0.5, 0.25, 0.1 and 0 (pure maximum) and inclusion
  limits of 1 in 10, 1 in 33 and 1 in 100 on the reference sample, **scorer 2 adds the family-best
  traits rarest first with weights 1, 0.1, 0.01, …**: a black hole alone is notable (1 in 166), an
  ocean world alone notable (1 in 158), two potentially habitable worlds 1 in 370, a neutron star
  1 in 51; combinations still break ties.
- **Validation (seeds 52–54, 16,265 systems):** notable 0.89% (expected 1%), remarkable 0.11%
  (expected 0.1%), exceptional 4 systems (about 1.6 expected; provisional tier).
- **By planet count (validation):** notable 0.29% of systems without planets, 1.6% with 1–3, 0.8%
  with 4–7 and 1.6% with 8 or more. Planet-rich systems hold more chances of a rare find, so no
  correction is applied.
- **Regions (seed 52, 20 pc spheres):** notable share 1.0% inner disc, 0.7% solar neighbourhood,
  1.6% outer disc (386 systems), 1.2% thick disc (87 systems) and 1.2% at the nearest association.
- **Finds per 100 jumps (2–8 pc jumps, 10 routes each; now SM2's pacing check, `PLAN.md` §4):** median 0–1 notable systems per 100 jumps;
  30–60% of routes find none; every thick-disc route (1.5 kpc above the plane, typical neighbour
  13 light years away) ran out of unvisited systems within 8 pc after about 42 jumps.
- Commonest notable reasons: two or more potentially habitable worlds, B stars, hot Jupiters, the
  hottest surfaces, ocean worlds, black holes, tidally heated icy moons, belts with extreme mass.
- Never seen in the reference: O stars, Wolf–Rayet stars and resolved iron-rich worlds (weighted as
  1 in 55,683 if met).
- Checks: 9 Python tests (`test_interest.py`) and the extended `system_check.gd` (Notable systems
  layer, interest and reasons in the System tab) pass.
