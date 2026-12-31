# Phase 5c: conditions, not percentages (draft plan)

The generator decides some outcomes by rolling a fixed percentage ("25% of ice giants capture a
Triton"). This plan replaces each such roll with the conditions that produce the outcome, so the share
comes out of the simulation. The old percentages become scorecard checks.

## 1. Rules for every replacement

1. **Allowed inputs:**
   - Measured *birth* distributions: the stellar mass function, companion statistics of young or
     evolution-corrected samples, and planet occurrence rates.
   - Physical constants and efficiencies with literature values: tidal Q, common-envelope α, the
     impact-angle distribution.
2. **Not allowed:**
   - A present-day outcome share used as an input.
   - A constant adjusted until a target is hit.
3. **Weakly measured constants:** if a process constant is poorly measured (for example a capture
   rate), set it from data independent of the check it will be judged by (for example the Solar
   System), and say so in the spec.
4. **When a check misses:**
   - Physical parameters may move only within their published ranges.
   - If the check still misses, record the gap in the scorecard; don't paper over it.
5. **Version bumps:**
   - Each new rule draws from its own seeded stream, so unrelated outputs don't shift.
   - Each milestone bumps the version of the model it touches (`MODEL_VERSION`,
     `PLANET_MODEL_VERSION`, `MOON_MODEL_VERSION`, `HISTORY_MODEL_VERSION`).
   - The interest table is rebuilt and the SM2 submodule bumped once per release.

## 2. Audit

Every roll found in the generator (2026-12-12), and what replaces it.

| Where | Rolled today | Kind | Replacement (milestone) |
|---|---|---|---|
| `multiplicity.rs` | "Triple or more" share per mass bin, fitted to today's 20 pc census | Outcome used as input | Companion cascade (5c.1) |
| 5b spec | 30% of higher-order systems are quadruples, 2:1 two-pairs to triple-plus-one | Outcome | Companion cascade (5c.1) |
| `multiplicity.rs` | Companion fractions fitted to today's census | Present-day, not birth | Birth fractions; census becomes a check after 5b evolution (5c.1) |
| `multiplicity.rs` (Model 28) | 86%/14% split chosen so 69% of O stars have a close companion | Matched by construction | Moe & Di Stefano companion frequency per period decade, no split (5c.1) |
| 5b spec | Contact-binary lifetime "tuned to the target" | Tuned | Contact evolution to the Darwin instability (5c.2) |
| 5b spec | Cataclysmic-variable mass-loss rates fixed (10⁻⁹, 5×10⁻¹¹ M☉/yr) | Fixed outcome | Mass transfer driven by angular-momentum loss (5c.2) |
| 5b spec | Barium stars from a fixed birth-period window (100–10⁴ d) | Fixed outcome | Wind accretion and envelope dilution (5c.2) |
| `outer.rs` | 1 in 3 stars gets a warm belt | Outcome | Every star forms one; evolution decides (5c.3) |
| `moons.rs` | 25% of cold giants get bright rings | Outcome | Rings from moons torn apart at the Roche limit (5c.4) |
| `moons.rs` | 1 in 12 rocky worlds gets an impact moon | Outcome | Last giant impact's mass ratio and angle (5c.5) |
| `histories.rs` | 50% of systems with 2+ outer giants go unstable | Outcome | Instability time from spacing (5c.6) |
| `histories.rs` | 50% of instabilities eject a planet; ejected mass a coin flip | Outcome | Ejection versus collision from the Safronov number (5c.6) |
| `planets.rs` | 30% of systems "dynamically hot"; every single-planet system hot | Outcome | Hot when packing makes the system unstable within its age, or an outer giant excites it (5c.7) |
| `planets.rs` | 5% of hot Jupiters keep inner neighbours | Outcome | Migration channel from whether a perturber exists (5c.7) |
| `moons.rs` | 25% of ice giants capture a Triton | Outcome | Binary-exchange capture rate from the planetesimal disc (5c.8) |
| `moons.rs` | 30% of rocky worlds capture small moons | Outcome | Capture rate ∝ Hill sphere × planetesimal density (5c.8) |
| `moons.rs` | 1–5 regular moons; 50% of 3+ moon systems resonant | Outcome | Moon formation and migration in the planet's disc (5c.8, design open) |
| `planets.rs` | Giant eccentricities from the observed present-day distribution; "e > 0.2" then counts as an instability | Outcome used as input (circular) | Giants born near-circular, eccentricity from scattering (5c.9) |
| `planets.rs` | Planet suppression in close binaries (Moe & Kratter rate) | Measured conditional rate | Optional: disc truncated by the companion (5c.9) |

**Kept as they are:**
- Irregular moon counts per giant: Jewitt & Haghighipour (2007) find similar numbers around each
  giant, so a fixed mean is the measurement.
- Planet occurrence rates (SAG13, Fulton 2021): birth input.
- Spiral-arm contrast for young groups (`GROUP_ARM_SHARE`): this sets how much denser star formation
  is in the arms, a structure condition, not "72% of groups placed in arms".
- Rogue planets: a measured population (Sumi 2023). Add a check that compares it with planets ejected
  in 5c.6, without forcing the two to agree.

## 3. Milestones

Each milestone ends with these steps:
1. Run the new rule.
2. Add the old percentage as a scorecard check.
3. Run `just check` and the scorecard.
4. Write up the results in plain numbers.

Order: easy and self-contained first, then work that changes calibrated statistics.

### 5c.1 Companion cascade (replaces 5b.1 quadruples)

- **Birth input:** companion frequency per decade of orbital period, as a function of primary mass.
  - Moe & Di Stefano (2017) for primaries of 0.8 M☉ and up.
  - Winters et al. (2019) and the 20 pc census for M dwarfs and brown dwarfs.
  - Companion masses from the existing mass-ratio distribution.
- **Cascade:**
  - Companions are drawn for the primary.
  - Each companion, and the primary itself, may have its own closer companion, drawn from the same
    statistics for its own mass.
  - Close pairs are allowed only where the Mardling–Aarseth limit can be met.
  - Tokovinin (2014) finds subsystems in secondaries about as often as in primaries, which supports
    drawing each level independently.
- **Unstable results:** the lightest member is ejected (dynamical decay) and becomes a single star.
  Ejected stars are counted so the companion-slot solver still reproduces the mass function.
- **Results that emerge:** triples, quadruples, two-pairs versus triple-plus-one, and how all of
  these change with mass.
- **Checks** (census within 20 pc, 2,745 systems):

  | Check | Census |
  |---|---|
  | Triples | 111 |
  | Quadruples | 12 |
  | 5+ star systems | 6 |
  | Two-pairs : triple-plus-one | 8 : 4 |
  | Quadruples with primaries below 0.3 M☉ | 0 of 1,538 |
  | Sun-like stars, singles : binaries : triples : quadruples : 5+ (Tokovinin 2014) | 54 : 33 : 8 : 4 : 1 |
  | O stars that interact (Sana 2012) | 71 ± 8% |
  | O stars, cascade versus Model 28 | 68% under Model 28 |

- **Order of work:**
  1. Prototype as a `gx_stats` command first, with no generator change, and compare with the checks.
  2. Then generalise hierarchies past 3 stars: stability limits, planet hosts, records, export. This
     is the work 5b.1 already planned.
- **Census after evolution:** once 5b.2 evolves binaries, the present-day census becomes the check
  for birth fractions plus evolution, not an input.

### 5c.2 Binary-evolution processes (folded into 5b.2–5b.4)

- **Contact binaries:**
  - Angular-momentum loss (magnetic braking, already in 5b) shrinks the orbit until contact.
  - In contact, mass flows to the primary and q falls.
  - The pair merges at the Darwin instability, when orbital angular momentum drops below three times
    the stars' spin angular momentum (Rasio 1995).
  - Contact lifetime is the result.
  - Checks: 0.2% of FGK dwarfs, rising with age (Rucinski); shortest period 0.22 d.
- **Cataclysmic variables:**
  - The donor's mass-loss rate follows from angular-momentum loss and the donor's mass–radius
    response (Knigge, Baraffe & Patterson 2011).
  - The period gap and period minimum then come out of the model.
  - Check: 4.8 × 10⁻⁶ pc⁻³ (Pala 2020).
- **Barium stars:**
  - The companion accretes from the AGB donor's wind, by Bondi–Hoyle accretion or by wind
    Roche-lobe overflow for close orbits (Mohamed & Podsiadlowski 2007).
  - Accreted s-process material is diluted into the accretor's envelope once it becomes a giant.
  - A barium star is one above the observers' [Ba/Fe] threshold (a definition, not a tuned share).
  - Check: 1.0 ± 0.5% of G–K giants.
- **Common envelope (α, λ) and mass-transfer efficiency β:** literature values, not tuned.
  λ could later come from envelope structure.

### 5c.3 Warm belts

- **Rule:**
  - Every eligible star forms a planetesimal belt at its formation snow line, with an initial mass
    from the existing disc-mass distribution.
  - The belt code already evolves belts by collisions, giant clearing and instabilities; that
    evolution decides what survives.
- **Check:** warm-dust detection around about a third of stars (Ballering et al. 2013, 2017). It is
  measured on the belt's current dust brightness against the survey's detection limit.

### 5c.4 Rings

- **Rule:**
  - The moon code already migrates moons by tides and drops those that fall inside the Roche limit.
  - Such a moon is torn apart and becomes a ring: icy moons give bright rings, rocky moons dark ones.
  - Rings then darken from meteoroid pollution over a few hundred million years (Kempf et al. 2023)
    and spread over time.
  - Giants with no lost moon keep a faint ring from impact debris.
- **Check:** Solar System (one bright ring system out of four giants); the bright-ring share in the
  galaxy is reported, not targeted.

### 5c.5 Impact moons

- **Rule:**
  - Rocky planets end assembly with a last giant impact.
  - The impactor mass ratio is drawn from the embryo mass distribution.
  - The impact angle follows dP ∝ sin 2θ, the standard result for isotropic impacts.
  - The impact speed is near mutual escape speed.
  - A moon forms when the impact falls in the moon-forming range from impact simulations (Canup
    2004: angle near 45°, impactor around a tenth of the planet's mass).
  - The moon's mass comes from the debris-disc relation (Ida, Canup & Stewart 1997).
  - The planet's fast post-impact spin follows from the impact's angular momentum.
- **Check:** Solar System (Earth yes; Venus and Mars no). The galaxy share is reported.

### 5c.6 Giant-planet instabilities and ejections

- **When:** instability time from the giants' spacing in mutual Hill radii and their masses
  (Chambers et al. 1996; Marzari & Weidenschilling 2002 for giants). Systems whose time is shorter
  than their age have gone unstable, at that time.
- **Outcome:**
  - The Safronov number (escape speed squared over orbital speed squared, halved) decides
    ejection versus collision (Ford & Rasio 2008).
  - The lighter giant is the one lost.
  - Belt depletion comes from the scattering giant's mass and orbit, not a log-uniform draw.
- **Checks:**
  - Giant eccentricity distribution (until 5c.9, a consistency check).
  - Debris-disc rows already in the scorecard.
  - Rogue planets ejected per star, compared with Sumi (2023).

### 5c.7 Dynamically hot systems and hot Jupiters

- **Hot systems:**
  - Planets are drawn as today.
  - A system is hot if its inner planets' spacing gives an instability time shorter than its age
    (Pu & Wu 2015; Volk & Gladman 2015), or if an eccentric outer giant excites it.
  - Hot systems get raised eccentricities and inclinations; collisions merge planets.
  - Single-planet systems are no longer hot by default.
- **Hot-Jupiter channel:**
  - High-eccentricity migration needs a perturber: an outer giant, a stellar companion (Kozai–Lidov;
    Fabrycky & Tremaine 2007), or a scattering event from 5c.6.
  - With a perturber, inner neighbours are cleared. Without one, the hot Jupiter arrived by disc
    migration and keeps them.
- **Checks:**
  - Kepler two-population split (He, Ford & Ragozzine 2019).
  - Share of hot Jupiters with close neighbours: a few to about 10% (Huang, Wu & Triaud 2016;
    Wu et al. 2023).

### 5c.8 Captured and regular moons

- **Triton-like captures:**
  - Binary-exchange capture (Agnor & Hamilton 2006).
  - The encounter rate comes from the planetesimal disc around the ice giant during disc dispersal
    and the giant's Hill radius.
  - A capture disrupts existing regular moons, as it did at Neptune.
- **Small captures:** the expected number scales with Hill-sphere area times local planetesimal
  density; the constant is set from the Solar System.
- **Regular moons:**
  - Moon count and resonances from formation and migration in the circumplanetary disc (Canup & Ward
    2006).
  - Resonant chains form where convergent migration stalls at an inner cavity (Batygin & Morbidelli
    2020).
  - Design open: this needs its own short spec before building.

### 5c.9 Later, larger changes

- **Giant eccentricities from scattering:**
  - Giants form near-circular; eccentricity comes from 5c.6.
  - The observed eccentricity distribution (Kipping 2013 beta) becomes a check.
  - This changes Phase 4 planet calibration, so it comes last.
- **Planets in close binaries:**
  - Optional replacement of the measured suppression rate.
  - The companion truncates the disc at about a third of the separation, cutting its solid budget and
    lifetime.
  - Check: Moe & Kratter (2021).

## 4. Results

### 5c.1 Companion cascade (Model 29, built 2026-12-12)

Built as specified, with one change of rule found during the prototype. "A star with a companion
rolls again with the same chance" chains companions without limit: Sun-like stars got three times
the census's quadruples, and stars above 8 M☉ mostly became 5+ star systems. The built rule draws a
Poisson number of companions per star, at the companions-per-star rate for its mass. No value was
tuned; the companions-per-star rates are Model 28's.

| Check | Census / literature | Model 28 | Model 29 |
|---|---|---|---|
| Triples within 20 pc (`gx_stats cascade`, census primaries) | 111 | 158 | 91 |
| Quadruples within 20 pc | 12 | 0 | 17 |
| 5+ star systems within 20 pc | 6 | 0 | 2.5 |
| Sun-like singles : binaries : triples : quadruples : 5+ (%) | 55.9 : 30.4 : 11.6 : 1.8 : 0.3 | 56.2 : 30.2 : 13.6 : 0 : 0 | 55.6 : 32.9 : 9.3 : 1.9 : 0.3 |
| Sun-like quadruples that are two pairs | 4 of 6 | none | 65% |
| Quadruples with primaries below 0.3 M☉ | 0 of 1,538 systems | 0 | 0.1% (about 1.5 expected) |
| O stars whose closest companion interacts | 71 ± 8% (Sana) | 68% | 66% |
| Triples within SM2's 50 ly (generated region vs real sky) | 62 | about 66 | 33 |
| Quadruples within 50 ly | 6 | 0 | 11 |
| 5–6 star systems within 50 ly | 5 | 0 | 2 |
| Objects per system with a stellar primary, 20 pc | 1.349 | 1.351 | 1.336 |

Across the interest reference sample (55,000 systems near the Sun), triples fall from 5.25% to
2.95% of systems and quadruples or larger rise from 0 to 0.61%. Systems with any orbit under 10 days
rise from 0.96% to 1.38%: Model 28 pushed the outer orbit of a triple wider until it was stable,
while the cascade keeps every companion on the measured period distribution. More close companions
mean more planet suppression, so planet counts fall by a few percent.

Scorecard rows whose position against the observed range matters (all others keep their side):

| Row | Observed range | Model 28 | Model 29 |
|---|---|---|---|
| Sun-like primaries whose close planets a companion suppresses | 0.28–0.38 | 0.20 | 0.22 (closer) |
| Giants per 100 Sun-like stars, 2–8 au | 12.3–16.1 | 13.2 | 12.2 (just below) |
| Small planets per M dwarf | 2.3–2.7 | 2.26 | 2.17 (further below) |

Six rows now differ from the frozen Python model (white dwarfs keeping a belt or planet 0.68 → 0.60,
belt plus outer object 0.51 → 0.50, wide-orbit planets 0.084 → 0.079, and the three above), all
from the extra close companions. Binary interactions (`gx_stats binaries`): O stars that interact 67.6% → 66.5% (Sana 71 ± 8%);
unstable transfer 30% → 24% (20–30%); share on the main sequence 34% → 38% (Sana: over half, still
short); O stars with any companion 80% → 73%; Sun-like stars that interact 12.3% → 14.5%.
Galaxy-wide: young groups unchanged at 8,390; nebulae 4,160 → 4,201;
ionizing stars 20,589 → 20,454; ionizing photons 1.577 → 1.560 × 10⁵³ s⁻¹.

**Open:**
- **Triples come out about half the real count** near the Sun (33 against 62 within 50 ly), while
  quadruples and larger come out about right.
  - The losses are largest for red dwarfs. Their period distribution is narrow, so two
    independent companions often land too close to each other and one is lost.
  - Independent draws from one distribution are the simplest formation picture. Real wide and
    close companions form by different routes (core fragmentation versus disc fragmentation), which
    is the likely next refinement. Whether to pursue it is open.
- **Giant-planet surveys mostly exclude close binaries.** The "giants per Sun-like star" row should
  probably be measured the same way before the 12.2 is read as a miss.

### 5c.2 Binary-evolution processes (Models 30–31, built 2026-12-12)

Contact binaries and cataclysmic variables come from orbital decay, and barium stars from wind
accretion (Bondi–Hoyle plus wind Roche-lobe overflow), as specified. No lifetime, rate or window is
set by hand. Results: `specs/phase-5b-binary-evolution.md`, Milestones 5b.2–5b.4.

### 5c.3 Warm belts (outer model 2, built 2026-12-12)

Every eligible star now forms a planetesimal belt at its formation snow line (Sibthorpe initial
mass). The existing rules decide what is left: planets' chaotic zones, instabilities and collisional
grinding. `gx_stats dust` covers Sun-like systems over 0.3 Gyr within 25 pc, 8 seeds, 7,715 systems:

| | Before (1 in 3) | After (every star) | Observed |
|---|---|---|---|
| With a warm belt left today | 20% | 55% | — |
| With a warm belt of asteroid-belt mass (≥ 10⁻⁴ M⊕) | 15% | 43% | — |
| With an asteroid belt of any kind | 71% | 77% | — |
| 24 µm excess (≥ 10% of the photosphere) | 0.25% | 0.30% | 4.2 (+2.0, −1.1)% (Trilling et al. 2008) |
| 70 µm excess (≥ 50% of the photosphere) | 10.6% | 10.7% | 16.4 ± 2.9% |

Scorecard and interest traits:
- *Gameplay rows (both inside their ranges):* planet systems with an asteroid belt 0.81 → 0.84;
  belt plus a separate outer object 0.50 → 0.58.
- *Interest traits:* two belts 5.3% → 16.0% of systems; dwarf planets 57% → 61%.
- *Debris rows (100 µm):* unchanged.

**Open: warm dust is missing in the model, and was before this change.** Belts at a few au grind
to almost no dust over billions of years, so steady-state belts cannot make the observed 24 µm
excesses of old stars. The likely cause is the known need for transient dust (Wyatt et al. 2007), a
candidate process rule for later.

### 5c.4 Rings (moon model 2, built 2026-12-12)

**Rule.**
- A moon that tides drag inside the Roche limit is torn apart into a ring (Canup 2010). The time it
  crossed follows from the existing migration law.
- The ring is bright if the moon was icy, the planet is colder than 150 K and the ring is younger
  than 0.4 Gyr: fresh ice darkens under meteoroid pollution (Kempf et al. 2023). Otherwise it is
  faint.
- Giants without such a ring keep a faint ring of impact debris.

**Results.**
- *Systems with a bright-ringed planet:* 6.2% → 1.7%.
- *Planets within 150 ly:*

  | Planets | Rings |
  |---|---|
  | Giants | none bright, all faint (25% of cold giants bright before) |
  | Frozen worlds and frozen water worlds | 0.9–1.2% bright |
  | Small worlds | 1–2.5% faint |

- *Scorecard:* unchanged.

**Open: bright rings on giants now never form.** Giants' regular moons lie outside corotation, so
tides push them outward and they never reach the Roche limit. The processes that could make young
rings around giants are not modelled yet: moons destabilised by resonances (Wisdom et al. 2022),
icy bodies torn apart on close passes (Dones 1991; Hyodo et al. 2017), and moons migrating into the
planet inside its gas disc (Canup 2010). They belong with 5c.8. Against the Solar System this is
0 of 4 giants bright, where Saturn is 1 of 4; if Saturn's rings are young, they are a rare event in
any case.

### 5c.5 Impact moons (moon model 3, built 2026-12-12)

**Rule.** Every rocky planet has a last giant impact.
- *Angle:* the impact angle follows dP = sin 2θ dθ.
- *Impactor and speed:* the impactor/target mass ratio is log-uniform in 0.01–0.5 and the speed is
  1–1.5 × escape speed, the range of late-stage assembly (provisional inputs, not outcome shares).
- *Moon:* a moon forms in Canup's (2004) window: 30–60°, at most 1.1 × escape speed, impactor at
  least 5% of the target.
- *Spin:* the planet's spin after a moon-forming impact comes from the impact's angular momentum,
  capped at break-up, instead of a random 3–7 h. An Earth–Theia impact gives 4.3 h.

**Results.**
- *Moons per rocky planet:* about 6% (1 in 17) form one, against 1 in 12 before.
- *Systems with an impact moon:* 4.1% → 2.9%.
- *Scorecard:* unchanged.
- *Solar System:* Earth yes; Venus and Mars no.

### 5c.8 Captured moons, regular moons and bright giant rings (moon model 4, built 2026-12-31)

Full design in `specs/phase-5c8-moons.md`. Replaces the remaining fixed-percentage moon rolls in
`crates/gx_system/src/moons.rs` (`1–5` regular moons, `50%` resonant, `25%` Triton, `30%` small
captures) and closes the 5c.4 bright-ring gap on giants.

**Rules.**
- *Regular moons and resonant chains:* circumplanetary disc between inner magnetospheric cavity
  `r_cav ∈ [3.5, 6.0] R_p` and outer truncation `r_disc = min(0.35 R_Hill, outer_limit)`. If
  `r_disc ≤ 1.6 r_cav`, no regular moons form (hot Jupiters). Otherwise moons pack outward up to
  6 moons until the Canup & Ward (2006) mass budget is filled; wide discs (`r_disc ≥ 6 r_cav`) lock
  into first-order `2:1` / `3:2` mean-motion resonances with forced eccentricity `0.004–0.009` on
  the inner pair (Batygin & Morbidelli 2020).
- *Triton-like captures:* binary-exchange rate `λ_triton` for cold ice giants / sub-50 M⊕ giants
  beyond the snow line, scaling with `R_Hill / R_Hill,Neptune`, outer-belt supply and radial decay
  (anchored to Neptune `λ = 0.30`; Agnor & Hamilton 2006). Capture clears pre-existing regular moons
  (recorded in `lost_moons`).
- *Small captured moons:* on non-giant worlds, `Poisson(λ_small)` (capped at 4) scaling with
  `(R_Hill / R_Hill,Mars)² × ρ_local(belts, a_p)` anchored to Mars next to the asteroid belt
  (`λ ≈ 1.2`; beltless Venus `≪ 0.1`). Composition is `"icy"` beyond the snow line, else `"rocky"`.
- *Bright rings on cold giants:* in addition to late icy-moon Roche crossing (5c.4), cold giants
  (`T_eq < 150 K`) with a surviving outer belt undergo close-pass icy planetesimal / Centaur Roche
  disruption at rate `λ_ring` scaling with `R_roche² (1 + v_esc² / v_orb²)` anchored to Saturn
  (`λ_ring,Saturn = 0.15` over `0.4 Gyr`; Dones 1991; Hyodo et al. 2017).

**Results** (55,112 reference systems in `data/interest_reference.json`, `moon_model = 4`,
`scorer = 4` vs `moon_model = 3`, `scorer = 3`):

| Metric / trait | Moon model 3 | Moon model 4 | Notes |
|---|---|---|---|
| `world_galilean` (scorecard) | 0.0583 | 0.0559 | inside (closer to Python 0.0419) |
| `world_rings` (scorecard) | 0.0000 | 0.0037 | inside, match (`0.94σ`) |
| `bright_rings` | 1.88% (1,034) | 13.25% (7,303) | cold belted giants form young bright rings |
| `many_moons` (excl. tiny captures) | 35.36% (19,489) | 44.05% (24,275) | wide CPDs pack 3–6 large regular moons |
| `volcanic_moon` | 3.15% (1,735) | 18.24% (10,050) | coupled resonant chains stay close & heated |
| `heated_icy_moon` | 0.22% (120) | 0.71% (394) | resonant forced `e` beyond `8 R_p` |
| `retrograde_moon` | 13.94% (7,680) | 12.56% (6,924) | belt- & birth-Hill-driven Triton capture |
| `big_moon` | 3.69% (2,032) | 2.50% (1,377) | budget split across packed chains |
| `hz_giant_moon` | 1.09% (600) | 0.95% (523) | tighter `0.35 R_Hill` CPDs at 1 au |
| `impact_moon` / `ringed_hz_giant` | 2.34% / 1.61% | 2.34% / 1.61% | unchanged (0-system diff) |

- *Solar System checks (unit tests in `moons.rs`):* Jupiter forms a coupled resonant multi-moon
  chain preserving `2:1` / `3:2` period ratios and rocky/icy split over 4.5 Gyr; hot Jupiter at
  `0.05 au` forms zero regular moons and zero bright rings; Saturn with an icy outer belt has
  `~14%` bright-ring rate vs near-zero without a belt, zero above 150 K, and age-clamped exposure
  below `0.4 Gyr`; Neptune has `~26%` Triton capture rate, clears regular moons on capture, and
  satisfies exact `formed.len() == moons.len() + lost_moons` accounting; Mars next to an asteroid
  belt averages `~1.2` captured rocky small moons vs `< 0.05` on beltless Venus.

## 5. What changes in the game

- Milestones 5c.3–5c.8 change planets, moons, rings and belts in existing star systems.
- 5c.1 adds quadruples and changes some triples.
- Every change regenerates the galaxy, so SM2 systems change at each submodule bump.
- Saves and replays are tied to the generator version as they are now.
