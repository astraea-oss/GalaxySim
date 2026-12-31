# Phase 5b: binary evolution and quadruples (draft spec)

Status: draft for review, 11 December 2026. Builds on Model 26 multiplicity (Phase 3), the Rust
generator (I5) and the interest scorer (Phase 5a). Milestone 5b.0 changes no generated value; every
later milestone does, and is adopted only when the scorecard passes.

## Goal

Stars in close pairs stop evolving as if they were alone. A giant that outgrows its companion's orbit
hands over mass or swallows it; the outcomes are the systems astronomers actually find near the Sun:
contact binaries, Algols, blue stragglers, white dwarfs with close red-dwarf companions, cataclysmic
variables, barium stars, white dwarfs that lost their companion to a merger. Quadruple systems (two
pairs, or a triple with a distant fourth star) join binaries and triples. Each outcome is rare enough
to be a find, and each rate is checked against a published survey.

## 1. What exists

- Systems of 1–3 coeval stars (`gx_galaxy::multiplicity`): mass ratios, log-normal periods and
  thermal eccentricities by primary mass (Duchêne & Kraus 2013, Raghavan et al. 2010, Moe & Di
  Stefano 2017); triples hierarchical and Mardling–Aarseth stable. Orbits that would put the stars in
  contact at birth are redrawn, so the model has no contact binaries.
- The "triple or higher" share (Raghavan: 8% triples and 3% higher among Sun-like stars) is
  generated entirely as triples.
- Each star evolves alone on MIST tracks (`gx_galaxy::stellar`); the stellar orbit never changes.

## 2. Rules

All rules are evaluated once per system at generation time from the birth state and today's age, with
keyed draws only where a rule needs one. No time integration of the stars themselves; orbital decay
(§2.6) is a closed-form or fixed-step integral.

### 2.1 Radius history

From the embedded MIST isochrones, per metallicity and per 0.01 dex bin of initial mass: the onset
age and largest radius of each phase group, main sequence (MIST phase 0), Hertzsprung gap and giant
branch (2), core helium burning including red supergiants (3) and AGB (4, 5). A star of initial mass
M has, at any age, a largest-radius-so-far: the maxima of completed phases plus its current radius.

### 2.2 Roche-lobe overflow

The donor is the star that first fills its Roche lobe (Eggleton 1983,
R_L/a = 0.49 q^{2/3} / (0.6 q^{2/3} + ln(1 + q^{1/3}))), with a taken as a(1 − e²) (tides circularise
the orbit at fixed angular momentum before overflow; provisional). The case is the donor's phase at
onset: A (main sequence), B (gap and giant branch), C (core helium burning or AGB). Triples and
quadruples: each inner pair is tested; an outer star is tested against the inner pair's total mass
(rare, provisional: treated as a common envelope engulfing the pair).

### 2.3 Stable or unstable

Hurley, Tout & Pols (2002) critical mass ratios q = M_donor / M_accretor: main sequence 3.0
(0.695 below 0.7 M☉), Hertzsprung gap 4.0, giants with convective envelopes
q_crit = (1.67 − x + 2 (M_c/M)^5) / 2.13 with x = 0.3; white-dwarf donors 0.628. Core masses:
degenerate helium cores from the core-mass–luminosity relation L = 2.3 × 10⁵ M_c⁶ L☉ (Boothroyd &
Sackmann 1988), AGB cores from Paczyński (1970) L = 5.9 × 10⁴ (M_c − 0.522), non-degenerate cores
0.1 M at the end of the main sequence (provisional).

### 2.4 Outcomes

| Interaction | Today |
|---|---|
| Unstable, main sequence donor | Merger: one main-sequence star of 0.9 (M₁ + M₂) (Glebbeek et al. 2008), rejuvenated with Hurley eq. 80 (10% of the burnt hydrogen mixed); a blue straggler when it lies above its population's turnoff |
| Unstable, giant donor | Common envelope, α λ energy formalism (Webbink 1984), α = 1, λ = 0.5 (provisional, tuned to §3). If the companion fits inside its Roche lobe at the new separation: a post-common-envelope binary (white dwarf or helium star + companion, hours to days). Otherwise a merger: the giant's core becomes the remnant and the companion is consumed (provisional) |
| Stable | The donor loses its envelope; half of it lands on the accretor (β = 0.5, provisional), the rest leaves with the accretor's specific angular momentum. Donor → helium white dwarf (degenerate core), or a helium star that ends as a white dwarf of its core mass, or a neutron star above 1.4 M☉ of core. The accretor is rejuvenated (blue straggler if above the turnoff). While transfer lasts (nuclear time for case A, thermal time for case B) the pair is semi-detached: an Algol |
| Supernova in a pair (5b.5) | Mass loss plus a natal kick (Hobbs et al. 2005, 265 km s⁻¹ Maxwellian; black holes scaled by 1.4 M☉ / M). Unbound pairs split: the companion is a runaway and the remnant leaves the system. Bound pairs with a close companion become X-ray binaries once it overflows |

White dwarfs lighter than the 0.4 M☉ cooling grid use the 0.4 M☉ curve (provisional).

### 2.5 Wind pollution

A companion of an AGB star with initial mass 1.3–4 M☉ that did not overflow, with a birth period of
100–10⁴ days, receives s-process material: today it is a barium star (barium giant when it is itself
a G–K giant; barium dwarf otherwise). Window provisional, tuned to §3.

### 2.6 Orbital decay

Detached pairs with a star of 0.35–1.3 M☉ (convective envelope, not fully convective) lose angular
momentum by magnetic braking (Verbunt & Zwaan 1981 / Rappaport et al. 1983, γ = 3); every pair also
loses it to gravitational radiation. Integrated from birth (or from the end of a common envelope) to
today:

- **Contact binaries (W UMa):** two main-sequence stars whose orbit has shrunk until the primary fills
  its Roche lobe. Contact lasts τ_contact, then the pair merges (provisional τ_contact, tuned to §3).
- **Cataclysmic variables:** a white dwarf whose companion (below 1 M☉) has come into contact; the
  donor then loses mass at 10⁻⁹ M☉ yr⁻¹ above 0.2 M☉ and 5 × 10⁻¹¹ below (magnetic braking, then
  gravitational radiation; provisional). Systems past the period minimum stay CVs (period bouncers).

### 2.7 Quadruples

*Superseded (2026-12-12): a fixed quadruple share is an outcome set by hand. Model 29's companion
cascade (Phase 5c.1) produces quadruples instead; the original draft follows for the record.*

The "triple or higher" share splits into triples and quadruples: 30% of higher-order systems are
quadruples (between Raghavan et al. 2010, 3/11, and Tokovinin 2014, about 5/13; provisional), of which
two thirds are 2+2 (two pairs in a wide orbit) and one third 3+1 (Tokovinin 2014 finds 2+2 more
common; split provisional). Every level passes the Mardling–Aarseth limit. The companion-slot solver
keeps the calibrated mass function. Quintuples and larger (about 1%) stay out.

### 2.8 Planets

Planets form against the birth orbits. An interaction moves the stability limits: planets inside the
new limits, or inside a common envelope, are removed and noted in the system log; circumbinary planets
widen with the lost mass as around evolved hosts now (Phase 4b).

## 3. Targets (scorecard)

| Check | Target | Source |
|---|---|---|
| O stars that interact with a companion in their lifetime | 71 ± 8%, over half of them on the main sequence | Sana et al. 2012 |
| O stars that merge | 20–30% | Sana et al. 2012 |
| Contact binaries among FGK main-sequence stars | 0.2% (1 in 500) | Rucinski 2002, 2006 |
| Contact binary share rising with age | about 1/1000 at 0.8 Gyr to 1/250–1/300 at 5–7 Gyr | Rucinski 1998 (clusters) |
| Shortest contact-binary period | about 0.22 d | Rucinski 2007 |
| Cataclysmic variable space density | 4.8 (+0.6, −0.8) × 10⁻⁶ pc⁻³ (150 pc) | Pala et al. 2020 |
| White dwarfs with a companion, 20 pc | about 25% | Toonen et al. 2017 |
| Resolved double white dwarfs, 20 pc | about 1.7% of white dwarfs | Toonen et al. 2017 |
| White dwarfs below 0.45 M☉ (helium cores) | about 10% | Liebert et al. 2005 |
| Sirius-like systems (white dwarf + K or earlier star), 20 pc | about 8% of white dwarfs | Holberg et al. 2013 |
| Barium stars among G–K giants | 1.0 ± 0.5% | MacConnell et al. 1972; Jorissen et al. 1998 |
| Systems by number of stars, FG dwarfs | 54 : 33 : 8 : 4 (+1 five or more) | Tokovinin 2014 |
| Objects per system with a stellar primary, 20 pc | 1.35 (unchanged) | Kirkpatrick et al. 2024 |

Every existing scorecard row must still pass, or a moved row is explained.

## 4. Milestones

| Milestone | Gate |
|---|---|
| **5b.0 Interaction census** | Radius history and Roche-lobe test; `gx_stats binaries` reports which pairs interact, when and by which case, for O-star and Sun-like primaries. No generated value changes. Compared with Sana et al. |
| **5b.1 Quadruples** (superseded by Phase 5c.1, the companion cascade, Model 29) | 2+2 and 3+1 systems; stability limits, shared planet hosts, records and orbit export generalised to any hierarchy; census rows still pass; Tokovinin row |
| **5b.2 Interaction outcomes** | Mergers, common envelopes, stable transfer, Algols, blue stragglers, stripped remnants; white-dwarf companion, double white dwarf, low-mass white dwarf and Sirius-like rows |
| **5b.3 Orbital decay** | Contact binaries (rate, age trend, period cut-off), post-common-envelope binaries and cataclysmic variables |
| **5b.4 Wind pollution** | Barium stars |
| **5b.5 Supernovae in pairs** | Kicks, disrupted pairs, runaway companions, X-ray binaries (galaxy-wide expected counts reported) |
| **5b.6 In the game** | Record fields and system-log lines ("Star B was swallowed by star A's envelope 2.1 billion years ago"), interest traits (contact binary, Algol, blue straggler, post-common-envelope binary, cataclysmic variable, barium star, merger product, X-ray binary, quadruple), interest table rebuilt, generator version bumped, SM2 submodule bumped |

## Out of scope

Unresolved-pair photometry, mass transfer from triples' outer stars beyond the engulfing rule,
dynamical decay of unstable triples, AM CVn stars, type Ia supernovae, Thorne–Żytkow objects,
quintuples and larger.

## Milestone 5b.0 results (12 December 2026)

- **Radius history** (`gx_galaxy::stellar::RadiusHistory`): built from the embedded MIST isochrones in
  about 0.1 s. Short phases are sampled only every 1–3 mass bins; gaps of up to 6 bins (15% in mass)
  are interpolated and each bin takes the largest radius within ±2 bins. At solar [Fe/H] the Sun
  reaches 1.6 R☉ at the end of the main sequence, 170 R☉ at the red-giant tip (after 10.0 Gyr) and
  350 R☉ on the AGB; a 3 M☉ star 554 R☉ on the AGB; a 25 M☉ star 1,150 R☉ as a red supergiant.
- **Overflow test** (`gx_galaxy::binary`): Eggleton Roche lobe, circularised separation, Hurley
  critical mass ratios, core masses (§2.2–2.3).
- **Interaction census** (`gx_stats binaries` → `reports/binary-interactions.json`, 0.3 s):

| Check | Model | Target |
|---|---|---|
| O-star primaries (15–60 M☉) that interact in their lifetime | 59% (54% counting every O star) | 71 ± 8% (Sana et al. 2012) — **warn** |
| … of those, on the main sequence (case A) | 47% | over half |
| O-star primaries with unstable transfer (merger or common envelope) | 22% | 20–30% merge |
| Sun-like primaries (0.8–1.2 M☉) that interact in their lifetime | 12% (10% as red giants, 2% on the AGB) | — |
| … of those, unstable (common envelope) | 92% | — |
| Systems within 25 pc whose inner pair has already interacted | 65 per seed of 5,464 (1.2%); the primary is now a white dwarf in 54 | — |

- **The warn, resolved as Model 28 (12 December 2026):** above 8 M☉, half of the Model 26–27 periods
  were flat in log P out to 10⁷ days, so about a quarter of O-star companions were too wide ever to
  interact. Model 28 gives 86% of their companions Sana et al.'s own distribution
  (f(log P) ∝ (log P)^−0.55 on 0.15–3.5, i.e. their 69% spectroscopic binary fraction within our 80%
  multiple fraction) and keeps the rest flat out to 10⁷ days (wide companions, Moe & Di Stefano 2017).

| O-star primaries (15–60 M☉) | Model 27 | Model 28 | Sana et al. 2012 |
|---|---|---|---|
| Interact in their lifetime | 59% | 68% | 71 ± 8% — pass |
| Counting every O star (companions too) | 54% | 62% | — |
| Unstable transfer (merger or common envelope) | 22% | 30% | 20–30% merge — pass (edge) |
| Share of interactions on the main sequence | 47% | 34% | over half — **warn** |

  The main-sequence share is low because MIST's main-sequence radii (25 R☉ at 40 M☉ when hydrogen
  runs out) set the case A limit at periods of about 7 days, where Sana's distribution has only 38%
  of its binaries; their estimate used larger main-sequence radii. It matters once 5b.2 decides what
  case A produces.

  Unchanged: periods are drawn separately from masses, so the galaxy overview is identical (8,390
  young groups, 4,160 nebulae, 20,589 ionizing stars, 1.58 × 10⁵³ ionizing photons s⁻¹; the spec's
  earlier note that the nebulae would move was wrong). 13 of 54 scorecard rows moved by under half a
  standard error and all still match; the interest table (rebuilt for Model 28) gives 1.01% notable
  and 0.101% remarkable on held-out systems.

## Milestone 5b.2 results (Model 30, 2026-12-12)

Built as §2.4, with these choices (all provisional, none tuned):
- **Main-sequence timing.** A main-sequence donor's radius grows linearly in time from its ZAMS
  radius to its largest main-sequence radius, so case A overflow happens partway through the main
  sequence, not at birth.
- **Core masses.** Case A donors keep 10% of their mass as a helium core (at least 0.15 M☉). Giant
  luminosity at overflow is taken at 4000 K.
- **Transfer duration.** Stable transfer lasts the donor's remaining main-sequence time (case A) or
  its thermal timescale (later cases). A pair still transferring today is left as it is.
- **Massive donors.** Stripped massive donors are helium (Wolf–Rayet) stars for a tenth of their
  main-sequence lifetime, then collapse.
- **Accretor rejuvenation.** A star that gains mass has its burnt hydrogen fraction scaled by
  M/M′. White-dwarf accretors keep nothing (novae).
- **Not modelled yet.** An outer star overflowing onto an inner pair is not modelled yet.

`gx_stats outcomes` (24 seeds within 20 pc; pair evolution off = Model 29):

| Check | Target | Off | On |
|---|---|---|---|
| O stars that interact in their lifetime | 71 ± 8% | — | 68.7% |
| O stars that merge | 20–30% | — | 22.4% |
| O-star first interactions on the main sequence | over half | — | 44.5% |
| White dwarfs below 0.45 M☉ | about 10% | 0% | 20% |
| White dwarfs with a companion | about 25% | 63% | 58% |
| Double white dwarfs wider than 10 au (share of white dwarfs) | about 1.7% resolved | 22% | 22% |
| Sirius-like systems (share of white dwarfs) | about 8% | 26% | 18% |
| White dwarfs within 0.1 au of a star (per seed) | — | 6.6 | 3.9 |
| Objects per system with a stellar primary, 20 pc | 1.35 | 1.336 | 1.328 |

**Scorecard.**
- *Back in range or back to matching:* white dwarfs keeping a belt or planet 0.60 → 0.71 (back to
  matching), and giants per 100 Sun-like stars 2–8 au 12.2 → 12.5 (back inside 12.3–16.1).
- *Rows differing from the frozen Python model:* 6 → 3.
- *Galaxy-wide:* nebulae 4,201 → 4,781 and ionizing photons 1.56 → 1.74 × 10⁵³ s⁻¹, because
  massive mergers make younger, heavier stars. Ionizing stars 20,454 → 20,918; young groups unchanged.

**Open: white-dwarf companions.** The white-dwarf rows were far from the surveys before pair
evolution too (63% of white dwarfs with a companion against about 25%).
- *Why the model is high:* white-dwarf progenitors (1–8 M☉) carry the 0.6–1.0 companions per star
  of their mass.
- *Why the survey is low:* the survey sees resolved or known companions only. Toonen et al. (2017)
  discuss the same gap between progenitor and white-dwarf multiplicity.
- *What's needed:* a fair check observes the model the way the survey does (resolution, faint
  companions) before reading these as misses.

Too many low-mass white dwarfs (20% against 10%) point at the case A and red-giant core masses.

## Milestone 5b.3 results (Model 31, 2026-12-12): orbital decay, built with the Phase 5c.2 rules

**Rules.** No tuned lifetimes or rates. The original draft's tuned contact lifetime and fixed
cataclysmic-variable mass-loss rates are replaced:
- **Decay.** Main-sequence pairs, and main-sequence stars around white dwarfs, lose orbital angular
  momentum to gravitational radiation and to magnetic braking. Braking uses Rappaport, Verbunt &
  Joss (1983), γ = 3, for 0.35–1.3 M☉ stars. It acts only once tides have synchronised the star
  (Zahn 1977: 10⁴ yr ((1 + q)/2q)² P⁴).
- **Contact binaries.** When a main-sequence star fills its lobe, an unstable mass ratio merges at
  once. Otherwise the pair is a contact binary: angular-momentum loss at fixed total mass moves mass
  onto the primary until the Darwin instability, J_orb < 3 J_spin with k² = 0.06 (Rasio 1995), and
  then it merges. Contact lifetimes are the result.
- **Cataclysmic variables.** A white dwarf's companion that fills its lobe loses mass at
  −Ṁ₂/M₂ = (J̇/J)/(5/6 + ξ/2 − q). Braking switches off below 0.35 M☉ and donors are degenerate below
  0.07 M☉, so the period minimum is a result.

`gx_stats outcomes` (contact binaries: 6 seeds within 50 pc and 2 within 100 pc; cataclysmic variables
within 100 pc):

| Check | Target | Model 31 |
|---|---|---|
| Contact binaries per F–K star | about 0.002 | 0.0025–0.0029 |
| … under 2 Gyr / 2–5 Gyr / over 5 Gyr | 0.001 at 0.8 Gyr rising to 0.003–0.004 at 5–7 Gyr | 0.0018–0.0020 / 0.0029–0.0030 / 0.0031–0.0042 |
| Shortest contact period | about 0.22 d | 0.26 d (median 0.34 d) |
| Cataclysmic variables per pc³ | 4.8 (+0.6, −0.8) × 10⁻⁶ | 6.4–7.5 × 10⁻⁶ |
| Shortest cataclysmic-variable period | about 80 min (period minimum) | 1.4 h (median 3.2 h, longest 4.1 h) |

**Open.**
- Cataclysmic variables come out about 1.5× too common.
- Their periods are too short: few lie above 4 h, where many are observed. The donor follows the
  main-sequence mass–radius relation instead of being bloated by mass loss, and no period gap
  detachment is modelled.

**Scorecard.** Unchanged except Sun-like primaries whose close planets a companion suppresses,
0.220 → 0.215. Rows differing from the frozen Python model: 3 → 2. Galaxy-wide numbers unchanged.

## Milestone 5b.4 results (Model 32, 2026-12-12): barium stars from wind accretion (Phase 5c.2 rules)

The draft's fixed birth-period window is replaced.

**Rules.**
- **Who is polluted.** A companion of a 1.3–8 M☉ star that reaches the AGB without overflowing
  catches part of its wind (the envelope down to the white-dwarf mass).
- **How much it catches.** The larger of two captures:
  - *Bondi–Hoyle–Lyttleton* (Boffin & Jorissen 1988), α = 1 and wind speed 15 km s⁻¹ (Höfner &
    Olofsson 2018).
  - *Wind Roche-lobe overflow* (Mohamed & Podsiadlowski 2007), using the fit of Abate et al. (2013)
    with the dust condensation radius of Höfner (2007).
- **What it carries.** The wind's [Ba/Fe] is an approximate reading of the FRUITY AGB models
  (Cristallo et al. 2011, 2015), rising towards low metallicity.
- **Barium star.** In a giant the material is mixed through 80% of the star (its convective
  envelope, provisional). A barium star is one at [Ba/Fe] ≥ 0.25, the observers' threshold (de Castro
  et al. 2016).
- **Bondi–Hoyle alone fails.** It gave 0–0.1% of G–K giants: orbits close enough to catch much wind
  end in a common envelope. Wind Roche-lobe overflow is the known resolution.

| Check | Target | Model 32 |
|---|---|---|
| Barium stars among G–K giants | 1.0 ± 0.5% | 0.52% (963 giants within 50 pc) and 0.96% (2,593 within 100 pc); 0.84% combined |
| Strong barium giants ([Ba/Fe] ≥ 0.5) | — | 0.10–0.46% |

No scorecard row, interest trait or galaxy-wide number moves; barium enters the game in 5b.6.

## Milestones 5b.5–5b.6 results (Model 37, 2026-12-31)

**5b.5 Supernovae in pairs (`gx_galaxy::binary`, `gx_galaxy::stellar::Runaway`).**
- **Kicks:** 3D Maxwellian with σ = 265 km s⁻¹ (Hobbs et al. 2005), scaled by 1.4 M☉ / M for black
  holes, applied to the actual pre-supernova eccentric `(r, v)` at a deterministic orbital phase
  drawn from a per-system, per-explosion `sn-kick` subkey.
- **Disrupted, bound, and collision:** unbound pairs split — the compact remnant leaves the system
  and the surviving companion is recorded as a runaway (`Evolution::runaway`, carrying the departed
  progenitor's pre-collapse mass, remnant mass, and original component); young-group supernova
  remnants (`gx_galaxy::medium::remnants`) use those fields directly without linking to the
  surviving runaway. Bound pairs take the kicked `(a_f, e_f)` orbit, or record
  `Outcome::SupernovaCollision` if the physical pericentre falls inside the companion's current
  radius. Unstable mergers onto collapsed remnants keep the compact object intact.
- **X-ray binaries:** bound NS/BH pairs become `Outcome::XrayBinary` when a close companion fills
  its Roche lobe (via nuclear expansion or orbital decay) or when a massive companion (≥ 8 M☉)
  orbits within 300 days (wind-fed HMXB).
- **`gx_stats outcomes` (Model 37):**
  - O-star primaries (15–60 M☉, 20,000 systems): **68.3%** interact, **25.1%** merge (Sana et al.
    2012: 71 ± 8%, 20–30%); first-supernova shares **90.2%** disrupted, **9.6%** bound, **0.14%**
    direct collision; median runaway speed **7.3 km s⁻¹**.
  - Galaxy-wide expected counts (50,000 massive pairs scaled to 5 × 10¹⁰ M☉): ~2.9 × 10⁸ disrupted
    pairs / runaways over the disc's history, ~7.9 × 10⁶ surviving bound NS/BH pairs, and ~3 × 10⁴
    active X-ray binaries (3 in 50,000 massive pairs active today; 0 within 100 pc).

**5b.6 In the game (`gx_system::record`, `histories`, `interest`).**
- **Record fields** (`SYSTEM_VIEW_VERSION = 3`): each star row exposes `binary_state`,
  `blue_straggler`, `barium_dex`, `barium_star`, `runaway_km_s`, `rejuvenated_from_gyr`, and
  `stripped_from_gyr`.
- **System-log lines** (`HISTORY_MODEL_VERSION = 3`): logs mergers, contact mergers, envelope
  mergers, common envelopes, stable transfer, Algols, contact binaries, cataclysmic variables,
  barium stars, bound supernovae, runaways, and X-ray binaries.
- **Interest traits** (`SCORER_VERSION = 3`, `data/interest_reference.json` rebuilt on 55,112
  systems; held-out notable **1.09%**, remarkable **0.122%**): `contact_binary` (0.061%), `algol`
  (0.004%), `blue_straggler` (0.062%), `post_common_envelope` (0.535%), `cataclysmic_variable`
  (0.007%), `barium_star` (0.151%), `merger_product` (0.707%), `xray_binary` (< 0.002%),
  `runaway_star` (0.207%), alongside `quadruple` (0.479%).
- **SM2 submodule bump:** ready to pull Galaxy Sim `main` into `~/Desktop/Projects/SM2` whenever
  desired.

