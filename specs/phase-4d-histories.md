# Phase 4d: dynamical histories and rogue planets (draft spec)

Status: draft for review, 11 December 2026. Builds on Phase 4c (worlds 1, moons 1), Phase 4b
(outer stream 1) and planet stream 2.

## Principle: do not count history twice

The planets and belts already generated come from surveys of present-day systems: giant
eccentricities from Kipping (2013), occurrence after placement, belts from the Sibthorpe
et al. (2018) fit to today's dust. Those already include whatever migration, scattering and
depletion happened. Phase 4d therefore does three things, and only these:

1. **Adds observed features the model lacks:** rogue (free-floating) planets, lonely hot
   Jupiters, and dynamically hot single small planets.
2. **Applies history only where nothing observed constrains the result:** the large-body
   reservoir added in 4b.2, which no survey measures, is depleted in systems whose giant
   planets went through an instability. The dust-producing cascade is left as fitted.
3. **Explains what exists** with a short history log per system, drawn consistently with its
   present architecture, for players to read.

## 1. Rogue planets (new galaxy population)

- **Mass function:** Sumi et al. (2023), MOA-II: dN/d log M = 2.18 (+0.52/−1.40) (M/8 M⊕)^−0.96
  (+0.47/−0.27) per star per dex for 0.33 M⊕ to 0.02 M☉, about 21 (+23/−13) per star and
  80 M⊕ per star in total. Generation stops at 0.01 M☉ (3,330 M⊕), where the stellar sampler's
  brown dwarfs begin, so nothing is counted twice.
- **Where:** each 16 pc cell gets Poisson(21 × N★) rogues, where N★ is the number of stars the
  cell's sampler produces, positioned uniformly in the cell and sharing ages, metallicities and
  kinematics drawn from its stars (*provisional*: rogues follow the stars). Seeded per cell
  with its own stream, so stars are unchanged. On demand only: `cell_rogues(seed, key)` and
  `neighbourhood_rogues(seed, radius)`.
- **Properties:** radius from Chen & Kipping; surface temperature from internal heat alone
  (Earth-like rock about 35 K for Earth's 0.09 W m⁻²; giants cooling like Jupiter, about 100 K
  at 4.5 Gyr, scaling as M^0.4 t^−0.3, *provisional*); rogue giants keep regular moons with the
  4c budget, rocky rogues none (*provisional*). Labels: frozen rogue world, rogue ice giant,
  rogue gas giant.
- **Checks:** Sumi et al. mass function and total (implementation); Mróz et al. (2017) Jupiter-
  mass rogues ≤ 0.25 per star at 95%, best 0.05 (held out, consistent check of the Sumi slope).

## 2. Lonely hot Jupiters (changes planets: stream 3)

Huang, Wu & Triaud (2016): hot Jupiters (P < 10 d) have no detectable companions inward of
50 days down to 2 R⊕, with one exception (WASP-47) among about 45; about half of warm Jupiters
(10–200 d) have close small companions. Interpreted as high-eccentricity migration destroying
inner systems.

- A hot Jupiter arrived by high-eccentricity migration with probability 1 − f_disc, f_disc =
  0.05 (*provisional*, WASP-47-like disc migration). Then every small or cold planet with
  P < 50 d is removed (recorded in the history log).
- **Checks:** hot Jupiters with a 2 R⊕+ companion inside 50 d (≈ 1 in 45); warm Jupiters with
  close companions (about half; held out, tests the 4a architecture).

## 3. Dynamically hot single planets (changes planets: stream 3)

Van Eylen et al. (2019): Kepler systems with one transiting planet have eccentricity dispersion
σ = 0.32 ± 0.06, against 0.083 (+0.015/−0.020) for multis; Mills et al. (2019): mean 0.167 for
singles and 0.036 ± 0.012 for multis. The 4a model uses Rayleigh σ = 0.03 for every small planet.

- Systems whose inner small-planet system has a single planet draw its eccentricity from a
  Rayleigh distribution with σ = 0.32 (*provisional*: intrinsic singles stand in for the
  dynamically hot population). Multis are unchanged.
- **Check:** a transit forward model. A planet transits when |cos i| < R★/a for the system's
  line-of-sight inclination, which 4a already draws with mutual inclinations. Classify FGK
  systems by the number of transiting planets (R > 1 R⊕, P < 400 d) and compare the mean
  eccentricity of transiting singles and multis with Mills et al. and Van Eylen et al. (held out).

## 4. Giant-planet instabilities and belt depletion

- **Which systems:** systems with two or more giants (≥ 30 M⊕) beyond the snow line, or any
  giant with e > 0.2, are given an instability history. The share with e > 0.2 follows from the
  Kipping distribution already in place (Jurić & Tremaine 2008 show scattering reproduces it);
  multi-giant systems without a current eccentric giant get one with probability 0.5
  (*provisional*, Nice-model-like).
- **Time:** log-uniform 10 Myr to 1 Gyr (*provisional*; the Solar System's was within about
  100 Myr, Nesvorný 2018).
- **Consequences applied:**
  - the large-body reservoir of belts beyond the innermost giant is reduced by a factor drawn
    log-uniform in 10–1000 (*provisional*; the Kuiper belt lost about 99%, the asteroid belt
    about 99.9%);
  - rocky worlds get a "late heavy bombardment" flag (flavour only).
- **Not applied:** the dust cascade is unchanged (Sibthorpe's fit already includes depleted
  systems; Moro-Martín et al. 2015 and Yelverton et al. 2020 find no significant link between
  RV planets and debris discs). Giant orbits are unchanged (Kipping already describes them).
- **Ejections:** the history names a planet that was likely ejected (mass drawn from the
  giant mass function), for flavour. The rogue population itself stays empirical, since
  scattering of giants is known to produce far fewer rogues than Sumi et al. measure.
- **Checks:** Kuiper belt and asteroid belt percentiles among Sun-like systems with outer
  giants (sanity); debris detection fractions with and without RV giants (Yelverton et al.
  2020: no significant difference; held out); directly imaged giants more common around debris
  stars (Meshkat et al. 2017, 6.3% vs 0.7%, tentative; diagnostic).

## 5. History log for players

Each system gets an ordered list of events with approximate times: formation, giant-impact
moon formation (4c), hot-Jupiter migration, giant instability and ejection, belt depletion,
late heavy bombardment, host star leaving the main sequence and engulfing planets (from the
existing evolved-host rules), and white-dwarf pollution (4b). Generated on demand from the
system's bodies, with a seeded stream for times.

## 6. Diagnostics, not changed

- Inner small planets given a cold giant: Rosenthal et al. (2022) find 42 (+17/−13)% against
  27.6% overall (inner: 0.023–1 au, 2–30 M⊕; cold giant: 0.23–10 au, 30–6000 M⊕, both M sin i).
  The model draws them independently, so it will show no enhancement; reported, not fixed here.

## Outputs

- `histories.py` (history classification, depletion, log), `rogues.py` (rogue population),
  planet stream 3 changes in `planets.py` (hot-Jupiter loneliness, hot singles), with a
  recalibration.
- `history_benchmark.py` + HTML; postcards show each system's history; scorecard rows; tests.

## Out of scope

Stellar flybys in birth clusters, orbital decay of hot Jupiters, obliquities, binary-driven
Kozai cycles in detail, and the Godot display.

## Review changes (Astra 6.2, 11 December 2026; reviewed after the first build) — these override the draft

1. **Rogue denominator.** Sumi et al.'s 2.18 per dex is per reference object: main-sequence stars,
   brown dwarfs and white dwarfs (initial masses up to 8 M☉), toward the bulge, and the 21 per object
   include very wide bound planets. Rogues are seeded by every object of 0.01–8 M☉ birth mass, with
   an explicit unbound share of 99% (provisional). The same rate is assumed throughout the Galaxy.
2. **Integrals and Mróz.** Over 0.33–3,330 M⊕ the central law gives 21.04 objects and 74.3 M⊕.
   Mróz et al. fit a delta function at 1 M_J (0.05 per main-sequence star, ≤ 0.25 at 95%), so it is
   context, not a scored check.
3. **Huang et al. definitions.** 0 of 45 hot-Jupiter hosts and 10 of 27 warm-Jupiter hosts have a
   close companion (P < 50 d, R > 2 R⊕, interior or exterior), for 8–20 R⊕ giants around
   4500–6500 K stars. Varying the giant clearance (8 to 4 Hill radii) moves warm Jupiters only from
   18% to 21%, so the clearance is unchanged and the shortfall is a Phase 4a item.
4. **Eccentricities.** Van Eylen et al. report half-normal scales (0.32 singles, 0.083 multis);
   Mills et al. Rayleigh scales (0.167 and 0.0355). Calm systems now use Rayleigh 0.0355 (Mills);
   30% of systems (He, Ford & Ragozzine 2019) plus intrinsic singles are dynamically hot with
   Rayleigh 0.25 and 10° mutual inclinations (provisional), capped so no orbits cross and no
   pericentre comes within 2 stellar radii; orbits inside 10 days stay circular.
5. **Transit survey.** Random viewing directions, argument of periapse, impact parameter
   b = (a/R★)|cos i|(1 − e²)/(1 + e sin ω) < 1 + Rp/R★, four-year S/N with 60 ppm six-hour noise above
   7.1, hosts 0.5–2 R☉, 1–6 R⊕, 5–400 d. The duration-ratio distribution is the stronger check; not yet
   built.
6. **Causal depletion.** Instabilities are worked out from the planets before belts are built, and
   the extra loss (90–99.9%) is applied once to every large-body size bin before the bodies are drawn.
   Eccentric giants always count as a past instability; two or more calm outer giants with
   probability 0.5 (both provisional). Events are dated 10 Myr–1 Gyr; a young system may not have had
   one yet. Ejection (50%) and bombardment (only with inner planets) are possible outcomes.
7. **Diagnostics with their selections.** Yelverton et al.: 26/201 RV hosts vs 25/294 controls
   (context: dust cannot test the depletion). Meshkat et al.: context (model giants stop at 300 au).
   Rosenthal et al.: 27.6% (+5.8/−4.8) overall and 42% (+17/−13) given a cold giant, on F, G, K hosts of
   0.8–1.5 M☉ matching the Fulton calibration sample.
8. **Rogue temperatures** are intrinsic effective temperatures: 35.5 K for Earth's 0.09 W m⁻², 107 K
   for Jupiter's 7.49 W m⁻², valid for ages 0.1–13.8 Gyr. Rogue moons are not generated yet.

## First results (planet stream 3, histories 1, rogues 1; 4 seeds)

Passing: rogues 20.0 per reference object (Sumi 8–44 × 0.99) with mass-function slope 0.96; no hot
Jupiter with a close companion (0 of 45); multi-planet eccentricity scales Rayleigh 0.047 (Mills
0.0235–0.0475) and half-normal 0.067 (Van Eylen 0.043–0.113); debris detection with/without an RV
giant 1.05 (context); inner small planets 30.7% overall and 39% given a cold giant (Rosenthal
22.8–33.4% and 29–59%); every Phase 4c check unchanged. 48% of systems with giants have had an
instability; histories change belts only slightly (median belt mass 3.0 → 2.8×10⁻³ M⊕, belts above
the gameplay threshold 77.1% → 76.6%). Planet checks from Phases 4a–4b are where they were.

Open: detected single planets are not hot enough (Rayleigh 0.080 vs Mills 0.167; half-normal 0.112
vs Van Eylen 0.20–0.44) and only 69% of detected systems are single (Kepler 83%). A trial thinning
of hot systems to half their planets moved these the wrong way and cut small planets per M dwarf
to 2.0, so it was reverted; reproducing the Kepler dichotomy needs a structural change to the 4a
architecture. Warm Jupiters with close companions 19.7% (Huang 21.5–55.8%), also a 4a item.
