# Phase 4a: planet population (draft spec)

Status: draft for review, 10 December 2026. Builds on Model 27.

## Goal

Every generated system gets a seeded planetary system whose statistics match published
occurrence rates, with orbits that respect the stars it formed around. The milestone is a
population we can check against surveys and read through as "postcards". Formation
history events (migration, scattering, impacts, Kozai cycles) are Phase 4b.

## Design rules

1. **Stage independence.** Planets are a separate seeded stream keyed by the host's
   `Birth.id` and the galaxy seed. Generating or retuning planets never changes any star,
   and the existing star catalogue hash stays the same.
2. **On demand.** `planets_for_system(seed, members)` returns the planets for one system.
   The galaxy sampler does not create planets, so star-only queries keep their speed.
3. **Empirical first.** Occurrence comes from completeness-corrected survey rates, not
   from a formation model. Where the literature gives no rate, the spec says so and
   marks the choice provisional.

## Hosts

- **Single stars and wide-binary components (S-type).** Each main-sequence or pre-main-
  sequence component can host planets.
- **Binary suppression.** Planets close to a star in a binary are suppressed with a factor
  interpolated in log separation: 0 below 1 au, 0.15 at 10 au, 1 beyond 200 au
  (Moe & Kratter 2021, arXiv:1912.01699). Target: about 43% ± 7% of Sun-like primaries
  lose their close planets.
- **Orbital stability.** S-type planets must lie inside the Holman & Wiegert (1999) Eq. 1
  critical semimajor axis for their component. For triples, use the inner pair's orbit for
  the inner stars and the outer orbit for the tertiary.
- **Circumbinary (P-type) planets.** Allowed around binaries with semimajor axis below 1 au,
  outside the Holman & Wiegert Eq. 3 limit. The rate is provisional: the same giant-planet
  rate as single stars, small planets suppressed to 0.25 of the single-star rate.
- **Evolved hosts.** For white dwarfs, giants and other evolved components, remove planets
  inside the star's maximum past radius (from the MIST track, or 1–3 au on the AGB),
  and widen survivors by initial mass / current mass (adiabatic mass loss). Neutron stars
  and black holes get no planets in 4a.
- **Brown dwarfs** get no planets in 4a (rates are poorly constrained).

## Occurrence model

All rates are intrinsic (completeness-corrected) numbers per star.

### Small and intermediate planets, 0.5–6 R⊕

- FGK stars: SAG13 baseline parametric fit (Kopparapu et al. 2018, Eq. 4):
  d²N/(d ln R d ln P) = Γ R^α P^β, with Γ = 0.38, α = −0.19, β = 0.26 below 3.4 R⊕ and
  Γ = 0.73, α = −1.18, β = 0.59 above, R in R⊕ and P in days.
- SAG13 is fitted over about 10–640 days. Below 10 days, occurrence falls steeply; use
  dN/d ln P ∝ P² joined continuously at 10 days (provisional, to be checked against the
  SAG13 grid's shortest bins). Beyond 640 days, hold dN/d ln P flat out to 10 au
  (provisional: cold small planets are poorly constrained).
- M dwarfs (≤ 0.6 M☉): same shape, normalised so that 1–4 R⊕ at P < 200 d gives
  2.5 ± 0.2 planets per star (Dressing & Charbonneau 2015). Interpolate the normalisation
  in log stellar mass between 0.6 and 0.8 M☉.
- A and early F stars (> 1.4 M☉): scale small-planet rates down linearly to 0.5× at 2 M☉
  (provisional).

### Giant planets, 30–6000 M⊕

- Separation distribution: Fulton et al. (2021) Eq. 5 shape,
  C (a/au)^β (1 − e^−(a/a₀)^γ), with β = −0.86, a₀ = 3.6 au, γ = 1.59.
  Normalise so a Sun-like star at solar metallicity has 14.1 giants per 100 stars at
  2–8 au. The 8–32 au integral (8.9 per 100 stars) is the check.
- Mass function: flat in ln M from 30 to 900 M⊕, falling above (slope −1 in ln M,
  provisional; Fulton et al. report the fall-off at about 2σ).
- Host dependence: rate ∝ (M★ / M☉) × 10^(1.2 [Fe/H]) (Johnson et al. 2010).
  M dwarfs: check against Bonfils et al. (2013), about 2% for 10–100 days.
- Hot Jupiters (P < 10 d, M > 0.3 M_J) come from the same distribution. Check: 0.5–1.2%
  of FGK stars (Kepler about 0.5%, Wright et al. 2012 RV 1.2 ± 0.38%).

### Overlap

Small planets are drawn in radius (0.5–6 R⊕); giants in mass (≥ 30 M⊕). A 6 R⊕ planet
corresponds to roughly 30 M⊕ on the Chen & Kipping relation, so the two populations meet
without double counting.

## System architecture

- **Planet count.** Draw the expected number of planets in each population from the rates
  above. To capture multiplicity and "peas in a pod" structure (Weiss et al. 2018):
  1. With probability f_sys a star has an inner small-planet system. Its mean number of
     planets is λ / f_sys, so the population rate is preserved. f_sys starts at 0.5 for FGK
     (provisional, tuned to Kepler multiplicity).
  2. Planets in one system share a size scale: log R = system log R + scatter (σ = 0.15
     dex, provisional), so neighbouring sizes correlate.
  3. Periods are placed outward from the innermost: each spacing is drawn as a mutual Hill
     separation, log-normal around 20 with nothing below 10 and no period ratio below 1.2.
- **Giants** are drawn independently and inserted. Small planets closer than 8 mutual
  Hill radii to a giant (provisional) are removed.
- **Eccentricities**: small planets in multi-planet systems Rayleigh σ = 0.03; giants
  drawn from a beta distribution (provisional parameters to be verified, e.g. Kipping
  2013).
- **Inclinations**: mutual inclinations Rayleigh σ = 1.5° for small-planet systems
  (provisional); kept for later transit and rendering use.

## Derived properties

- **Mass ↔ radius**: Chen & Kipping (2017) piecewise power law. Terran slope 0.279 to
  2.04 M⊕, Neptunian 0.589 to 0.414 M_J, Jovian −0.044 to 0.080 M☉. Invert for small
  planets drawn in radius. Apply the published scatter as a seeded draw.
- **Radius gap**: for P < 100 d, planets drawn between 1.5 and 2.0 R⊕ are stripped to
  rocky cores with probability 0.5 (radius / 1.5–2, provisional), giving at least a
  factor 2 deficit at 1.5–2.0 R⊕ while keeping the planet count (Fulton et al. 2017).
- **Equilibrium temperature**: T_eq = 278.6 K × (L/L☉)^¼ × (a/au)^−½ × (1 − A)^¼, with a
  Bond albedo by class (provisional), using the host's current luminosity.
- **Classification** (for postcards only): hot/warm/cold × rocky / sub-Neptune /
  Neptune / giant, and whether it is in the conservative habitable zone.

## Checks (new "Planets" group on the scorecard)

| Check | Target | Source |
|---|---|---|
| Hot Jupiters around FGK stars | 0.5–1.2% | Kepler; Wright et al. 2012 |
| Small planets (1–4 R⊕, P < 200 d) per M dwarf | 2.5 ± 0.2 | Dressing & Charbonneau 2015 |
| Giants per 100 Sun-like stars, 2–8 au | 14.1 (+2.0 / −1.8) | Fulton et al. 2021 |
| Giants per 100 Sun-like stars, 8–32 au (not fitted) | 8.9 (+3.0 / −2.4) | Fulton et al. 2021 |
| Giant rate vs [Fe/H] (slope in log) | 1.2 | Johnson et al. 2010 |
| Radius-gap deficit at 1.5–2.0 R⊕, P < 100 d | ≥ 2× | Fulton et al. 2017 |
| Adjacent period ratios below 1.2 | none | Weiss et al. 2018 |
| Pairs ≥ 10 mutual Hill radii apart | ≈ 93% | Weiss et al. 2018 |
| Sun-like primaries with close planets suppressed by a companion | 43% ± 7% | Moe & Kratter 2021 |
| Planets inside a binary's stability limit | 0 | Holman & Wiegert 1999 |
| SAG13 grid occurrence, 10–640 d (fitted shape, implementation check) | per-bin | Kopparapu et al. 2018 |

Every check runs on seeded populations around stars generated by the galaxy sampler
(solar neighbourhood, several seeds), so host mass, metallicity and multiplicity come from
the model rather than from an idealised sample.

## Outputs

- `planets.py`: occurrence, architecture and derived properties.
- `planet_benchmark.py` + HTML: the checks above, with published ranges.
- `postcards.py` + HTML: 50 randomly drawn systems within 50 pc, each with its stars,
  planets, temperatures and a short plain-language summary, to read like a player.
- Tests: determinism, stage independence (star hash unchanged), stability limits,
  occurrence checks within tolerance.
- Scorecard rows and a README section.

## Out of scope for 4a

Formation history and events, moons, rings, atmospheres beyond the stripped/not-stripped
flag, rogue planets, planets around brown dwarfs and compact remnants, and Godot display.

## Review changes (Astra 6.2, 10 December 2026) — these override the draft above

1. **SAG13 units.** The coefficients take R in R⊕ and **P in years**, integrated over
   d ln R d ln P. Verified against Kopparapu et al. Table 3: warm super-Earths
   (1.0–1.75 R⊕, 1.12–0.30 Earth flux) integrate to 0.22 with years against the tabulated
   0.21; using days would inflate the branches by 4.6× and 32×.
2. **Small-planet range.** Baseline small planets cover 10–640 d around FGK hosts. Colder
   small planets are labelled unmodelled in 4a. Below 10 d a provisional turnover is used
   until radius-dependent short-period bins are added.
3. **Giants own M ≥ 30 M⊕.** Small planets are generated only as the residual SAG13 rate
   after subtracting the giants' radius contribution in each radius–period bin, with masses
   from Chen & Kipping restricted below 30 M⊕. Bins where giants alone exceed the target are
   flagged.
4. **Giant calibration in survey observables.** Fulton et al.'s 14.1 per 100 stars at
   2–8 au is in M sin i (30–6000 M⊕) over an FGKM sample. Normalise after projecting masses
   with isotropic inclinations and averaging the Johnson weights over comparable generated
   hosts. Hot Jupiters are scored as hosts with P < 10 d and M sin i > 0.3 M_J; Bonfils
   uses 100–1000 M⊕ M sin i at 10–100 d.
5. **Architecture calibrated after placement.** Input rate weights per radius–period bin
   are iterated until the final planets match the targets, then validated on held-out
   seeds. The Hill-spacing floor is a rule, not a validated check. Orbit crossing,
   including giant–giant pairs, is checked with eccentricities.
6. **Radius valley encoded directly** as a density deficit (factor 0.4) at 1.5–2.0 R⊕ for
   P < 100 d, with the removed density moved to the neighbouring radii, instead of a
   stripping step.
7. **Binary suppression applied once.** The Holman & Wiegert ceiling is enforced first;
   residual suppression is then set to recover the empirical final close-planet rate by
   companion separation. Target for volume-limited Sun-like primaries: 33% ± 5% suppressed
   (the 43% figure includes magnitude selection).
8. **Circumbinary planets are deferred** to 4b.
9. **Evolved hosts.** The maximum past radius comes from sampling the host's birth mass
   along the tracks up to its present age (or just before its end age), comparing
   periastron with radius at each epoch and widening orbits by M_initial / M(t).

## First results (planet stream version 1, Model 27 stars)

Scored on planets around every star within 25 pc in 12 galaxy seeds (88,275 objects), using
seeds the calibration never saw. Calibration iterates small-planet weights by period on
generated M dwarfs and FGK stars (companions included) and one giant rate on Sun-like hosts.

Passing: hot Jupiters 0.8% of FGK stars; giants per 100 Sun-like stars
15.09 at 2–8 au (calibrated) and 6.82 at 8–32 au (held out);
giant-host metallicity slope 1.09; radius-valley ratio
0.39; habitable-zone 1–2 R⊕ planets per M dwarf 0.30;
adjacent size correlation 0.50; outer planet larger in
56.0% of pairs; no period ratios below 1.2 and no planets beyond a
binary's stability limit.

Open items:
- Small planets per M dwarf 2.21 against 2.5 ± 0.2. Most generated M
  dwarfs are 0.1–0.3 M☉, where the 10-Hill-radius spacing needs period ratios of about 1.55
  and the SAG13 period shape crowds planets into 40–200 d. Dressing & Charbonneau's
  sample is mostly early M dwarfs.
- Median FGK spacing 14.18 mutual Hill radii against about 20 in Kepler.
- Sun-like primaries suppressed by companions 19.6% against
  33% ± 5%. Moe & Kratter derive 33% with 0.67 companions per Sun-like star; the
  census-calibrated model has about 0.58, and their suppression shape between 10 and
  200 au is uncertain.
- M dwarfs with a warm giant 0.6% against 2% (+3/−1).
- Postcards show compact inner systems and little beyond the survey ranges, because small
  planets stop at 640 d (FGK) and 200 d (M dwarfs). Outer systems need 4b.
