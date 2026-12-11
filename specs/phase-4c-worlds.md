# Phase 4c: what each world is like, and its moons and rings (draft spec)

Status: draft for review, 11 December 2026. Builds on Phase 4b (outer stream 1, planet
stream 2) and Model 27 stars.

## Goal

Every generated planet currently has a mass, radius, orbit and equilibrium temperature. A
player visiting it needs to know what it is: rock, water or gas; whether it has an atmosphere;
how hot the surface is; whether water can be liquid; whether one face always points at the
star; whether it has moons or rings. Phase 4c derives these from the planet, its host and its
age, using published relations, and checks them against the Solar System and exoplanet data.

Dramatic histories (migration, scattering, rogue planets, belt depletion) remain Phase 4d.

## Design rules

1. **Orbits, masses and radii from 4a/4b are unchanged.** Properties are derived from them.
   Where a property needs a random draw (core fraction, water content, spin, moons), it comes
   from a separate seeded stream keyed by the planet's id and the galaxy seed.
2. **On demand.** `world(planet, host, system, grid)` returns a `World` record;
   `moons(planet, ...)` returns moons and rings. Neither runs during galaxy sampling.
3. **Empirical first.** Each relation names its source. Choices without a measured rate are
   marked *provisional*.

## 1. Bulk composition

The radius comes from Chen & Kipping (2017), which is empirical. Composition is inferred from
mass and radius, the same way observers interpret exoplanets.

- **Rocky reference.** Zeng et al. (2016): R = (1.07 − 0.21 CMF) (M/M⊕)^(1/3.7) R⊕ for
  core-mass fraction CMF (Earth 0.33). Pure rock (CMF = 0) gives the largest rocky radius.
- **Rocky planets** (R at or below pure rock): solve for CMF, clipped to 0–0.8. Planets denser
  than CMF 0.8 are counted and reported. The radius is not changed.
- **Above pure rock:**
  - *Formed beyond the snow line* (cold planets, and any planet whose birth-frame orbit lies
    beyond 2.7 au (M★/M☉)): a water-rich interior, water fraction solved from Zeng et al.
    (2016) or (2019) water-rock curves up to 50% water, then an H/He envelope if still too
    large (*provisional*; whether sub-Neptunes are water worlds is debated, e.g. Luque & Pallé
    2022).
  - *Formed inside the snow line:* an Earth-like core plus an H/He envelope. The envelope mass
    fraction f_env is solved from Lopez & Fortney (2014):
    R_env = 2.06 R⊕ (M/M⊕)^−0.21 (f_env/5%)^0.59 (F/F⊕)^0.044 (age/5 Gyr)^−0.11
    (*verify coefficients*), with R = R_core + R_env.
- **Giants (≥ 30 M⊕):** heavy-element mass M_Z = 57.9 (M/M_J)^0.61 M⊕ (Thorngren et al. 2016;
  *verify prefactor*). Bulk metallicity Z = M_Z / M.
- **Hot-Jupiter inflation (optional, for review).** Chen & Kipping radii carry inflation only
  as scatter. Thorngren & Fortney (2018) give a heating efficiency peaking at about 2.5% near
  T_eq ≈ 1500 K. Either add a T_eq-dependent radius for giants above about 1000 K (a new
  `radius` on the World record), or defer it. This would change the radii reported for hot
  giants.

Derived: density, surface gravity, escape velocity.

## 2. Atmospheres

- **H/He envelopes:** planets with f_env > 0 and giants have primordial atmospheres by
  construction.
- **Rocky and water planets: the cosmic shoreline** (Zahnle & Catling 2017). Bodies with
  atmospheres and bodies without are divided by I ∝ v_esc⁴, where I is the insolation
  (bolometric, or better the cumulative XUV fluence) relative to Earth's. The line was drawn by
  eye. Proposal: use the cumulative-XUV form, normalised so that Mars sits near the line,
  Mercury and the Moon fall on the airless side, and Venus, Earth and Titan on the atmosphere
  side (*verify against Zahnle & Catling Fig. 1/2 and the 2025 3D shoreline,
  Berta-Thompson et al.*).
- **XUV history.** L_XUV/L_bol saturates near 10⁻³ (logarithm −3.0 to −3.5, *verify*) until
  a saturation time that lengthens for cooler stars (about 0.1 Gyr for the Sun, ≳ 1 Gyr for
  M dwarfs; Jackson et al. 2012, Johnstone et al. 2021), then declines about as t^−1.5. The
  cumulative fluence uses the host's age and luminosity.
- **Classes:** airless; thin (Mars-like, within a factor of a few of the line); substantial
  (Earth/Venus-like); hydrogen envelope; plus "steam" for planets above the runaway
  greenhouse limit (below).

## 3. Climate, water and surface

- **Habitable-zone limits:** Kopparapu et al. (2014) effective-flux polynomials in
  T_eff − 5780 K, for 1 M⊕: runaway greenhouse S₀ = 1.107, a = 1.332×10⁻⁴,
  b = 1.58×10⁻⁸, c = −8.308×10⁻¹², d = −1.931×10⁻¹⁵; maximum greenhouse S₀ = 0.356,
  a = 6.171×10⁻⁵, b = 1.698×10⁻⁹, c = −3.198×10⁻¹², d = −5.575×10⁻¹⁶. Recent-Venus and
  early-Mars limits mark the optimistic zone. Valid 2600–7200 K; clamp outside.
- **Bond albedo by class** (*provisional*): airless rock 0.1, Earth-like 0.3, hothouse 0.75,
  icy 0.6, gas giant 0.34, hot Jupiter 0.1. T_eq is recomputed with it.
- **Climate state for rocky and water worlds with an atmosphere:** hothouse (Venus-like) above
  the runaway limit; temperate between the limits; frozen below maximum greenhouse.
  Surface temperature: a grey-greenhouse estimate T_s = T_eq (1 + 0.75 τ)^¼, with τ by class
  (Earth-like τ ≈ 0.84 gives 288 K) (*provisional*).
- **Water inventory:** water-rich if formed beyond the snow line; otherwise a delivered-water
  draw (Earth-like 10⁻⁴ to 10⁻³ by mass; *provisional*).
- **Surface water:** liquid possible when temperate, with an atmosphere and water; ice when
  frozen; steam when hothouse.
- **Lava worlds:** dayside temperature (no heat redistribution, T_eq × 2^½) above about
  1500 K for airless or thin-atmosphere rocks.

## 4. Spin and tides

- **Tidal locking** (Gladman et al. 1996): t_lock = ω a⁶ I Q / (3 G M★² k₂ R⁵), with
  I = 0.33 M R² for rock, initial spin 1 day (rock) or 10 hours (giants),
  Q = 100 and k₂ = 0.3 for rock, Q = 10⁵ and k₂ = 0.5 for giants (*provisional*). Locked if
  t_lock < age; with e > 0.1, a 3:2 spin–orbit resonance like Mercury instead. Thick
  atmospheres can hold planets off synchronous rotation (Venus); noted, not modelled.
- **Spin when not locked:** log-uniform 10–40 h for rocky planets, 9–18 h for giants
  (*provisional*; Solar System range).
- **Tidal heating** of eccentric planets and moons: Ė = (21/2)(k₂/Q) G M_host² R⁵ n e² / a⁶.
  Labelled "tidally heated" above Earth's internal heat flux (0.09 W m⁻²) and "volcanic like
  Io" above 1 W m⁻² (Io is about 2.5).

## 5. Moons and rings (new seeded stream)

- **Where moons can orbit:** from the Roche limit out to the prograde stability limit,
  0.4895 (1 − 1.0305 e_p) R_Hill (Domingos et al. 2006). Close-in planets lose moons to tidal
  migration (Barnes & O'Brien 2002): drop moons whose tidal inspiral or outspiral time is
  shorter than the age (*verify the formula*).
- **Regular moon systems of giants** (≥ 30 M⊕): total moon mass about 10⁻⁴ of the planet's
  (Canup & Ward 2006; Jupiter 2.1×10⁻⁴, Saturn 2.5×10⁻⁴, Uranus 1.0×10⁻⁴). Two to six large
  moons with log-normal masses, spaced geometrically from about 5 to 30 planetary radii. Icy
  or rocky by distance from the star (*provisional*).
- **Captured moons:** small irregular moons for giants (counts only), and a Triton-like large
  captured moon for some Neptune-mass planets (*provisional*, about 1 in 4).
- **Rocky planets:** a giant-impact moon for more than 1 in 10 terrestrial planets (Elser et
  al. 2011), with moon/planet mass ratio about 10⁻³–10⁻² (*provisional*); small captured
  moons (Phobos/Deimos-like) for some others (*provisional*).
- **Moon properties:** radius from mass and composition, temperature, tidal locking (almost
  always, to the planet), tidal heating with small forced eccentricities.
- **Rings:** faint rings for every giant (all four Solar System giants have them); bright,
  massive rings for about 1 in 4 giants (*provisional*; one Solar System case, plus J1407b).

## 6. Classification for players

Labels from the derived properties: lava world, hot airless rock, desert world, temperate
world (liquid water possible), ocean world, frozen world, hothouse world (Venus-like), water
world, gas dwarf (sub-Neptune), ice giant, gas giant, hot Jupiter. Plus flags: potentially
habitable (rocky or water world, keeps an atmosphere, in the conservative habitable zone,
liquid water possible), tidally locked, volcanic, has moons, has rings.

## Checks

| Check | Target | Source | Status |
|---|---|---|---|
| Rocky planets 0.5–1.5 R⊕ in the conservative HZ per Sun-like star (4800–6300 K) | 0.37 (+0.48/−0.21) to 0.60 (+0.90/−0.36) | Bryson et al. 2021 | held out (tests 4a with 4c limits) |
| 1–1.5 R⊕ planets in the HZ per M dwarf | update with Kopparapu limits | Dressing & Charbonneau 2015 | held out |
| Solar System bodies on the right side of the shoreline | all of Mercury, Venus, Earth, Moon, Mars, Titan, Ganymede, Callisto, Triton, Pluto | Zahnle & Catling 2017 | sanity (used to place the line) |
| JWST rocky planets around M dwarfs without thick atmospheres (LHS 3844 b, GJ 1132 b, TRAPPIST-1 b and c) | airless or thin | Kreidberg et al. 2019; Greene et al. 2023; Zieba et al. 2023 | held out *(verify parameters)* |
| Sub-Neptune envelope fractions | most 0.1–10%, typically about 1% | Lopez & Fortney 2014 | diagnostic |
| Jupiter's and Saturn's heavy-element masses at their masses | inside the published ranges | interior models | sanity |
| Moon-to-planet mass ratio for giants | about 10⁻⁴ | Canup & Ward 2006 | implementation |
| Galilean-analogue moon systems around warm Kepler giants | η < 0.38 (95%), best 0.16 | Teachey et al. 2018 | held out |
| Terrestrial planets with a massive moon | > 10% | Elser et al. 2011 | design (simulation) |
| Mercury 3:2, Earth not locked, the Moon and Galilean moons locked | as observed | Solar System | sanity |

## Outputs

- `worlds.py` (composition, atmosphere, climate, spin, classification), `moons.py`.
- `world_benchmark.py` and HTML: the checks above, distributions of world types by star type,
  and how common potentially habitable worlds are.
- Postcards: each planet's type, atmosphere, surface, moons and rings.
- Scorecard rows; tests (determinism, stage independence, Solar System sanity).

## Out of scope

Atmospheric chemistry beyond classes, obliquity and seasons, magnetic fields, biology, and
dramatic histories (Phase 4d).

## Review changes (Astra 6.2, 11 December 2026) — these override the draft above

1. **Composition can be unresolved.** Zeng et al. (2016) is used only inside its calibrated
   range (1–8 M⊕, CMF 0–0.4). Outside it, pure iron, silicate and water curves (Seager et al.
   2007) bound the answer. Outcomes: Earth-like, iron-rich but feasible, outside the model
   grid, and denser than pure iron (inconsistent). Masses and radii are never changed.
   Frequencies are reported separately for radius-selected (inner) and mass-selected (cold)
   planets.
2. **Lopez & Fortney inversion.** 50× solar opacity coefficients 2.06, −0.21, 0.59, 0.044,
   −0.18 (−0.11 is the solar-opacity age term). R = R_core(M_core) + R_env + R_atm, with
   R_atm ≈ 9H and M_core = (1 − f_env) M. Grid limits (1–20 M⊕, 0.1–1000 F⊕, 0.1–10 Gyr,
   0.01–20% H/He) are flagged when exceeded, as is the 20–30 M⊕ gap; no solution means
   unresolved. A radius under 3% above pure rock is treated as rocky. Where both water-rich
   and H/He fit, formation location weights a seeded choice (game prior). The 50% water cap is
   a game prior. Formation location uses the birth-frame orbit against 2.7 au (M★,birth/M☉).
3. **Giants.** M_Z = 57.9 (M/M_J)^0.61 M⊕ with a factor-1.82 intrinsic scatter, kept inside
   (0, M). Checked against predictive scatter, not one interior model (Jupiter median 58 M⊕;
   Juno-based analyses give about 11–30). Hot-Jupiter inflation deferred.
4. **Atmospheres: the 3D cosmic shoreline** (Berta-Thompson et al. 2026) as a probability:
   S₅₀ = 10^2.62 (v_esc/11.18 km s⁻¹)^5.90 (L★/L☉)^1.17 and
   P_atm = 1 / (1 + exp(log₁₀(S/S₅₀) / 0.247)), one seeded draw per planet. Surface pressure
   class (thin or substantial) is a separate game prior. Magma-ocean worlds are flagged.
5. **Zahnle & Catling (2017) and explicit XUV histories** are sensitivity models only (Mars-
   anchored 6.7×10⁻⁴ v⁴ normalisation). They are not combined with the 3D luminosity term.
6. **Habitable zone, climate and water are separate.** Kopparapu et al. (2014) rows as in the
   draft plus recent Venus (1.776, 2.136e−4, 2.533e−8, −1.332e−11, −3.097e−15) and early Mars
   (0.320, 5.547e−5, 1.526e−9, −2.874e−12, −5.011e−16), on incident flux. Hosts outside
   2600–7200 K or evolved are flagged. Albedos and greenhouse depths are game priors.
   Liquid water needs accessible water, a substantial atmosphere (above 611.7 Pa) and a
   suitable surface temperature. Lava: substellar temperature √2 T_eq above 1500 K.
7. **Units and hosts.** Flux in Earth units from luminosity and orbit-averaged distance
   (factor 1/√(1 − e²)). Circumbinary hosts use summed luminosity and a luminosity-weighted
   temperature (flagged). Earth fixture: 5.51 g cm⁻³, 9.82 m s⁻², 11.18 km s⁻¹.
8. **Spin.** Despin time t = I |ω₀ − n| / N with N = (3/2)(k₂/Q) G M_h² R⁵ / a⁶; locked (1:1)
   if shorter than the age. No automatic 3:2. Heating (21/2)(k₂/Q) G M_h² R⁵ n e² / a⁶ in
   watts, divided by 4πR² before thresholds; Io fixture with k₂/Q = 0.015 gives about
   2 W m⁻².
9. **Moons.** Domingos et al. (2006) prograde 0.4895 (1 − 1.0305 e_p − 0.2738 e_m) R_H,
   retrograde 0.9309 (1 − 1.0764 e_p − 0.9812 e_m) R_H. Fluid Roche limit 2.44 R_p (ρ_p/ρ_m)^⅓.
   Moons are born on an orbit and migrated to the system age with Barnes & O'Brien (2002)
   Eq. 7, outward outside corotation and inward inside it (retrograde moons decay); lost if
   they reach the Roche limit or the stability limit.
10. **Moon and ring targets.** Regular systems: budget about 2×10⁻⁴ of the planet (Canup & Ward
    2.1, 2.5, 1.1×10⁻⁴), 1–5 large moons, orbits out to the stability limit. Ice giants get
    their own branch. Big impact moons: about 1 in 12 (scenarios 1 in 45 to 1 in 4; Elser et al.
    2011), mass ratios up to 0.03. Teachey et al. is scored against a matched selection; ring
    rates are game rates, checked against Aizawa et al. (2018): under 15% of short-period
    planets with rings beyond 2 R_p.
11. **Atmosphere fixtures** (calibration, since the shoreline fit used them): LHS 3844 b,
    GJ 1132 b, TRAPPIST-1 b and c, GJ 367 b (no thick atmosphere), 55 Cnc e (secondary
    atmosphere). Brightness temperatures are not compared with surface temperatures.
12. **Occurrence checks count radius-selected planets per eligible star**, with no
    composition or atmosphere filter: Bryson et al. (2021) and Dressing & Charbonneau (2015)
    with their own habitable-zone definitions (a correlated cross-check).

World records carry one bulk type plus separate surface, atmosphere and spin fields.

## First results (worlds 1, moons 1; 4 seeds, 87,251 planets within 25 pc)

All scored checks pass: rocky habitable-zone planets per Sun-like star 0.24 (Bryson 0.16–1.5);
1–1.5 R⊕ habitable-zone planets per M dwarf 0.30 conservative, 0.42 optimistic (Dressing &
Charbonneau 0.09–0.33, 0.16–0.42; correlated); all 11 shoreline fixtures on the observed side
(calibration); 86% of 1–1.5 R⊕ planets rocky and 0.4% of 1.75–3 R⊕ (Rogers 2015); median gas-dwarf
envelope 1.0%; 13% of Jupiter-mass planets inside the Juno-based 11–30 M⊕ heavy-element range;
regular-moon mass 1.9×10⁻⁴ of the giant; 4% of planets above 2 R⊕ at 0.1–1 au keep Galilean-like
moons (Teachey < 38%); 8.4% of rocky planets form an impact moon and 2.2% keep it; no wide rings
on short-period giants (Aizawa < 15%); Earth–Moon 51 R⊕ after 4.5 Gyr; Io 2.2 W m⁻².

Built-in changes found while building: impact moons migrate with a post-impact spin of 3–7 h
(Canup 2004), since with today's spin they would form inside corotation and fall in; envelopes
below 0.01% (the smallest Lopez & Fortney model) count as rocky ("rocky within scatter").

Population: 1.0% of planets are potentially habitable (901, in 892 systems, about 5% of star
systems); 65% of planets are tidally locked to their star; hydrogen envelopes 47%, substantial
atmospheres 36%, airless 15%. Composition is resolved for 47% of inner planets and 13% of cold
ones, mostly because sub-Earth masses and very cold or very hot fluxes lie outside the published
grids. Sensitivity: an even water-rich prior changes 3% of planet types; a tenfold planet Q keeps
21% more moons.
