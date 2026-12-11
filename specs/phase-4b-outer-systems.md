# Phase 4b: outer systems, belts and circumbinary planets (draft spec)

Status: draft for review, 10 December 2026. Builds on Phase 4a (planet stream version 1)
and Model 27 stars.

## Goal

Phase 4a filled the inner systems that transit and radial-velocity surveys measure, but the
postcards show what that leaves out: most systems are a tight group of small planets inside
about 0.5 au and nothing further out. Phase 4b fills the outer systems with:

1. **Cold planets** beyond the survey range, from microlensing occurrence rates.
2. **Wide giants** beyond 30 au, continuing the Fulton et al. (2021) shape and checked
   against direct imaging.
3. **Planetesimal belts** (asteroid- and Kuiper-belt analogues), from the collisional
   debris-disc population model fitted to Herschel.
4. **Circumbinary (P-type) planets and belts**, deferred from 4a.

**Gameplay target (from the user):** more than half of all star systems should have an
asteroid belt and an outer system. The literature supports this: debris-disc surveys only
detect bright belts, and the population fit is consistent with every star being born with a
planetesimal belt (Sibthorpe et al. 2018). The Solar System's own belts would be far below
every survey's detection limit. So these are reported as design targets. They are not
survey checks, and nothing is tuned to reach them artificially.

Formation-history events (migration, scattering, Kozai cycles, late instabilities) and
moons remain out of scope. They are Phase 4c.

## Design rules

1. **4a planets are unchanged.** The new bodies come from a separate seeded stream
   (`person=b"outer planets"` and `b"belts"`) keyed by host `Birth.id` and galaxy seed. Every
   4a planet keeps its orbit and properties, and new bodies must fit around them. The only
   4a output that changes is circumbinary hosts, which had no planets before.
2. **Stars unchanged.** As in 4a, the star catalogue hash stays the same.
3. **Empirical first, provisional where unconstrained.** Each rate names its source, or is
   marked *provisional* with the reason.
4. **On demand.** `system_bodies(seed, members, grid)` returns planets and belts for one
   system. The galaxy sampler stays star-only.

## 1. Cold planets (microlensing)

Microlensing measures planets beyond the snow line around hosts of about 0.3–0.8 M☉
(median about 0.5–0.6 M☉), parameterised by mass ratio q = M_p/M★ and projected separation.

- **Rate.** Suzuki et al. (2016) broken power law:
  d²N/(d log q d log s) = A (q/q_br)^n s^m, with n = −0.93 above the break, p ≈ 0.6
  (+0.5/−0.4) below it, q_br = 1.7×10⁻⁴ and m ≈ 0.5.
  *Verify:* the normalisation A per dex², the pivot of s, and whether to adopt the later
  break q_br ≈ 0.55×10⁻⁴ (Udalski et al. 2018; Jung et al. 2019).
- **Separation scale.** Use a/a_snow with a_snow = 2.7 au (M★/M☉), the microlensing
  convention, so rates transfer across host masses in q and a/a_snow. The fitted range of
  s maps to about 0.5–10 a_snow. Beyond 10 a_snow, hold dN/d log a flat to 30 a_snow
  (*provisional*, guided by Poleski et al. 2021, who find wide-orbit ice giants common).
- **Mass range.** q from 3×10⁻⁶ (about 1 M⊕ around the Sun) up to the mass where giants
  take over: **cold planets own M < 30 M⊕, and 4a giants own M ≥ 30 M⊕**, the same rule as
  in 4a. Below q = 10⁻⁵ the rate is an extrapolation of the low-q slope (*provisional*).
- **Where they start.** Cold planets fill from the end of 4a small-planet coverage
  (P = 640 d for FGK, 200 d for M dwarfs, interpolated as in 4a) outward, so 4a and 4b do
  not overlap in period.
- **Placement.** Draw candidates in (q, a), then keep them only if they respect the
  4a spacing rules (period ratio ≥ 1.2, ≥ 10 mutual Hill radii, no orbit crossing with
  eccentricities, 8 Hill radii from giants). On a collision, redraw the period (the 4a
  method), up to 24 attempts. The input rate is calibrated after placement so the kept
  planets match the target, as in 4a.
- **Composition.** Beyond a_snow, planets are icy: the Chen & Kipping mass–radius relation
  is used unchanged (it is empirical, and its Neptunian branch already includes volatiles),
  but postcards label them "ice giant", "icy super-Earth" or "icy world".
- **Eccentricity.** Rayleigh σ = 0.05 for cold planets (*provisional*).

## 2. Wide giants (30–300 au)

- Continue the 4a Fulton et al. (2021) separation shape from 30 to 300 au, with the
  normalisation and mass function unchanged. These come from the new stream, so 4a giants
  inside 30 au are identical.
- Held-out check against direct imaging (see Checks). The Fulton shape is only constrained
  to about 30 au, so if the extrapolation overshoots, add an outer cut-off instead of
  retuning the inner rate.

## 3. Planetesimal belts

### Population (Sibthorpe et al. 2018, building on Wyatt et al. 2007)

- **Every star is born with one main planetesimal belt.** Its initial mass is log-normal,
  with width 1.14 dex. Its radius follows N(r) ∝ r^γ with γ = −1.7 between 1 and 1000 au,
  with width dr = r/2. Planetesimals have ρ = 2700 kg m⁻³, e = I, and size distribution
  q = 11/6.
- **Collisional evolution.** Wyatt et al. (2007), Eqs. 9–12:
  M(t) = M(0) / (1 + t / t_c(0)), with t_c from Eq. 9 and X_c from Eq. 11. Use the
  Sibthorpe best fit: A = D_c^½ Q_D*^⅚ e^−⁵ᐟ³ = 5.5×10⁵ (km^½ J^⅚ kg^−⅚),
  B = M_mid D_c^−½ = 0.1 M⊕ km^−½, γ = −1.7.
- **The fit leaves D_c (largest planetesimal size) free.** That sets the absolute belt
  mass, which the game needs. Choose D_c so the Kuiper belt (about 0.02–0.1 M⊕ at 40 au,
  4.6 Gyr) and the asteroid belt (4×10⁻⁴ M⊕ at 2–3.3 au) sit inside the generated
  distributions for Sun-like stars of that age (*provisional; report their percentiles*).
- **Fractional luminosity** f from the belt's cross-section (Wyatt Eq. 4, blow-out size from
  Eq. 5, current L★). Used only for the survey-detection checks and as a "dustiness" value.
- **Host dependence.** Same population for all hosts above 0.075 M☉, scaled through the
  Wyatt equations (M★ in t_c and X_c; L★ in blow-out size and temperature). The M-dwarf
  detection rate is a held-out check.

### Inner (asteroid-belt) analogues

The Sibthorpe model is one belt per star, and about half of those birth radii fall inside
3 au, which already gives many asteroid-belt analogues. In addition, when a star has a giant
planet with a ≥ a_snow, place a second, inner belt between the 4:1 and 2:1 mean-motion
resonances of the innermost such giant (0.40–0.63 a_giant, as in the Solar System). If an
inner planet sits in that gap, use the widest clear gap inside the giant instead. Its
initial mass is drawn from the same log-normal and evolved with the same equations
(*provisional*: there is no occurrence rate for faint inner belts). Checked against
exozodi surveys (HOSTS, Ertel et al. 2020).

### Sculpting by planets and companions

- **Planets.** No belt may lie inside a planet's chaotic zone,
  Δa = 1.3 (M_p/M★)^(2/7) a (Wisdom 1980), widened by the planet's eccentricity. A belt that
  overlaps is truncated. If less than 0.2 r of width survives, move it to the nearest clear
  gap on the side where it started. If no gap exists, remove it, logged as "cleared by
  planets".
- **Companions.** A circumstellar belt must lie inside the Holman & Wiegert (1999) S-type
  limit. A circumbinary belt must lie outside the P-type limit (Eq. 3). Belts that cannot
  satisfy either are removed. This is what should reproduce the lack of discs in binaries
  of 25–135 au (Yelverton et al. 2019, held out).
- **Evolved hosts.** Belts inside 2× the largest past radius are removed. Survivors widen by
  M_initial/M_now. Belts that survive around white dwarfs are the source of metal pollution
  (held-out check).

### Belt properties for the game

`Belt(host_id, kind ("inner"/"main"/"circumbinary"), inner_au, outer_au, mass_earth,
fractional_luminosity, composition ("rocky"/"mixed"/"icy" by equilibrium temperature:
above 200 K rocky, 150–200 K mixed, below 150 K icy), largest_body_km)`.
`largest_body_km = D_c`, with dwarf-planet-sized bodies flagged above 400 km.

**Is it a belt for gameplay?** The game counts a belt if its mass is at least 10⁻⁴ M⊕ (a
quarter of the asteroid belt). Fainter belts are still generated and shown as "sparse".

## 4. Circumbinary (P-type) planets

- **Hosts.** Binaries (and the inner pair of a triple) with a < 1 au. Planets orbit the
  pair's barycentre outside the Holman & Wiegert Eq. 3 limit (about 2–4 a_bin).
- **Rate.** Kepler circumbinary giants are about as common as around single stars
  (Armstrong et al. 2014; Martin & Triaud 2014). Use the 4a giant rate for the summed mass
  and 4a small planets suppressed to 0.25 of the single-star rate (*provisional, as in the
  4a draft*). Cold planets and belts follow sections 1 and 3, using the total mass.
- **Close-binary S-type suppression stays.** Circumbinary bodies replace, not add to, the
  planets that suppression removes.

## System view and outputs

- `system_bodies(seed, members, grid) → {host_key: (planets, belts)}`, where `host_key` is a
  component id or `("pair", ...)` for circumbinary bodies.
- **Postcards.** Log axis from 0.01 to 1000 au, belts as shaded bands, a snow-line tick, and
  summaries such as "K dwarf with 2 rocky planets, an asteroid belt, an ice giant and a
  Kuiper belt".
- **Benchmark.** `outer_benchmark.py` and HTML, linked from the planet report.
- **Scorecard.** New "Outer systems" group plus two gameplay rows.
- **Tests.** 4a planets identical before and after 4b; determinism; belts clear of planets'
  chaotic zones; circumbinary bodies outside the P-type limit; stars unchanged.

## Checks

Survey checks use generated hosts matching each survey's host range, on held-out seeds.

| Check | Target | Source | Status |
|---|---|---|---|
| Cold planets 10–30 M⊕ at 0.5–10 au, per star (0.3–0.8 M☉ hosts) | 0.52 (+0.22/−0.29) | Cassan et al. 2012 | held out *(verify ranges)* |
| Cold planets 5–10 M⊕ at 0.5–10 au, per star | 0.62 (+0.35/−0.37) | Cassan et al. 2012 | held out *(verify)* |
| Giants 0.3–10 M_J at 0.5–10 au around microlensing hosts (tests the 4a giants) | 0.17 (+0.06/−0.09) | Cassan et al. 2012 | held out *(verify)* |
| Wide-orbit ice giants, 5–15 au | 1.4 (+0.9/−0.6) per star | Poleski et al. 2021 | held out, loose (two detections) |
| Mass-ratio slope above the break | −0.93 ± 0.13 | Suzuki et al. 2016 | implementation check |
| Giants 5–13 M_J at 10–100 au, 0.2–1.5 M☉ hosts | about 0.8% (+0.8/−0.5) | Nielsen et al. 2019 | held out *(verify)* |
| Planetary companions 1–75 M_J, 5–300 au, FGK | 0.7% (0.3–2.9) | Vigan et al. 2021 | held out *(verify sensitivity)* |
| Detectable debris discs, FGK (DEBRIS-like 100 µm limit) | 17.1% (+2.6/−2.3) | Sibthorpe et al. 2018 | implementation check (fit data) |
| Detectable discs by type F / G / K | 23.9% / 14.3% / 13.0% | Sibthorpe et al. 2018 Table 2 | trend check |
| Detectable discs in binaries 25–135 au | about 0% (0 of N) | Yelverton et al. 2019 | held out |
| Detectable discs in binaries > 135 au / < 25 au | about 19% / 8% (+21/−8) | Yelverton et al. 2019 | held out |
| Detectable belt radius vs stellar luminosity | R ∝ L^0.19 | Matrà et al. 2018 | held out (slope only) |
| Detectable discs around M dwarfs | low (verify number) | Lestrade/Luppe et al. | held out *(verify)* |
| White dwarfs with a surviving belt or planet able to pollute | ≥ 27% (25–50%) | Koester et al. 2014 | held out |
| Exozodi (warm dust) detections, Sun-like stars | verify | Ertel et al. 2020 (HOSTS) | held out *(verify)* |
| Kuiper-belt and asteroid-belt percentiles for Sun-like stars at 4.6 Gyr | inside 5–95% | Solar System | sanity |
| 4a checks unchanged | as 4a | — | regression |
| **Gameplay:** systems with a belt ≥ 10⁻⁴ M⊕ | > 50% | user target | design |
| **Gameplay:** systems with a planet or belt beyond a_snow | > 50% | user target | design |

**Detection model for the debris checks.** Model a Herschel PACS 100 µm detection as
disc-to-star flux ratio above a calibration-limited threshold, with the dust at the belt's
blackbody temperature (Wyatt et al. 2007 Eq. 7). The threshold is set once from the DEBRIS
sensitivity, not tuned to the detection fraction (*verify the threshold and the method with
the reviewer*).

## Open questions for review

1. Is the single-belt Sibthorpe population, plus the giant-driven inner belt, a defensible
   way to get "most systems have belts"? Or should the model be two independent belts per
   star from the start (an outer belt fitted to cold-dust surveys and an inner one to exozodi)?
2. Suzuki 2016 or the later break (0.55×10⁻⁴)? And how should hosts below 0.3 M☉ and above
   0.8 M☉ be scaled: in q only, or with a host-mass dependence?
3. How should D_c be fixed, given that the fit leaves it degenerate?
4. Is extending the flat cold-planet rate to 30 a_snow defensible, or should it stop at 10?
5. Is a calibrated flux-ratio threshold good enough for the DEBRIS-like detection check?

## Review changes (Astra 6.2, 10 December 2026) — these override the draft above

1. **Collision-time units.** Wyatt et al. (2007) Eq. 9 with the printed 3.8 gives years; the
   code uses 3.8×10⁻⁶ for Myr. Regression fixture: 1 M⊕ at 10 au, dr/r = 0.5, 1 M☉,
   D_c = 100 km, e = I = 0.05, Q_D* = 1220 J kg⁻¹ gives X_c = 0.1683 and t_c = 52.5 Myr.
   Left uncorrected, nearly every primordial belt would have survived.
2. **Suzuki in measured coordinates.** A = 0.61 per dex² at s = 1, q = 1.7×10⁻⁴; n = −0.93,
   p = 0.6, m = 0.49, with s = r⊥ / R_E. The intrinsic rate in a divides A by the mean lens and
   projection factor (1.21 for lenses at 4–7 kpc, source at 8 kpc). Hosts of any mass use the
   same rate in q and a / R_E (R_E ∝ M★^½), with no extra host-mass factor. The full
   fixed-break fit is used; the later break is a different inference.
3. **Partition at birth; score the assembled catalogue.** Cold planets have true mass
   < 30 M⊕ and periods beyond the 4a small-planet limit for the birth mass. Wide giants come
   from a separate stream at 30–300 au with 0.0804 times the 4a giant rate (the ratio of the
   Fulton shape integrals). New bodies are placed against frozen 4a planets in the birth
   frame. Survey checks count every qualifying body, and the seam at 30 M⊕ is reported.
4. **Cassan et al. (2012) rows are consistency checks**, because Suzuki's fit includes
   Cassan's data. Poleski et al. (2021) is scored in its own window: 2 < s < 6,
   10⁻⁴ < q < 0.033, 1.4 (+0.9/−0.6) per star.
5. **Imaging targets replaced.** GPIES: none in 177 stars below 1.5 M☉; 95% upper limit 6.9%
   for 2–13 M_J at 3–100 au. SHINE: 0.7% (0.3–2.9%) for FGK at 2–13 M_J, 3–100 au under its
   uniform comparison model. The 0.8% in the draft belonged to brown dwarfs.
6. **Belt population as published.** dN/dr ∝ r^−1.7 (54.1% of birth belts inside 3 au),
   1.14 dex is the σ of log₁₀ M₀, dr = r/2 is the full width. Radii are the model's radii as in
   Sibthorpe et al., who use blackbody radii in the dynamics; true radii of resolved cold belts
   are typically larger (Pawellek & Krivov 2015), noted as a caveat.
7. **Consistent mass and sculpting.** D_c is the top of the grinding cascade. Mass is taken as
   uniform in radius across a belt, so a planet's chaotic zone (Wisdom 1980; Mustill & Wyatt
   2012 for eccentric planets) removes mass in proportion to the width it clears. A belt keeps
   its widest clear segment and is removed if under 10% survives. Belts are never moved at
   full mass. M dwarfs, where radiation pressure cannot remove grains, use a 1 µm minimum
   grain size (provisional).
8. **DEBRIS forward model.** Each of the 271 FGK stars with a 100 µm entry in Sibthorpe et al.
   Table A1 is paired with generated systems of the same class; a detection needs χ > 3 at
   100 µm with that star's photosphere and noise. The observed 100 µm-only count is taken from
   the same table. These are reproduction diagnostics, since the population was fitted to
   DEBRIS.
9. **Other debris rows use each survey's observable.** Yelverton et al. 2019: 18/231 below
   25 au, 0/78 at 25–135 au (95% upper limit 3.8%), 18/95 above 135 au, in projected
   separation. DEBRIS M dwarfs: 2/94. Matrà et al. 2018: slope only, as a diagnostic. White
   dwarfs: a surviving reservoir is a prerequisite for the ≥ 27% accreting (Koester et al. 2014).
   HOSTS stays as context for the inner-belt variant.
10. **Circumbinary planets.** Scored against Armstrong et al. (2014), 10% (+18/−6.5, 95%) for
    6–10 R⊕ inside 300 days. One reservoir per pair or triple: only the lead star's draw may
    become a shared belt. For the inner pair of a triple, both the binary's P-type floor and
    the tertiary's S-type ceiling apply.
11. **Gameplay scored as asked; definitions fixed first.** Report the joint share of systems
    with an asteroid belt and a distinct outer object, plus each marginal. Asteroid belt is
    defined by location (part of it inside the formation snow line) and mass, not by its
    generation tag. D_c = 100 km, the 10⁻⁴ M⊕ threshold and the 10 snow-line outer limit
    were fixed before the gameplay numbers were examined. Sensitivity cases: D_c = 10 and
    1000 km, the inner-belt variant, cold planets to 30 snow lines, and belt birth mass ∝ M★.

## First results (outer stream version 1, planet stream version 1, Model 27 stars)

Scored on every star system within 25 pc in 8 galaxy seeds (35,891 systems); sensitivity
rows use 3 seeds. Report: `reports/outer-systems.html`.

**Gameplay (all star systems).** Belt with at least 10⁻⁴ M⊕ of grinding mass: 52%. Planet or
belt beyond the snow line: 74%. Both, as separate objects: 27%. Asteroid belt (part inside
the snow line, at least 10⁻⁴ M⊕): 2%; with a separate outer object: 1%. Any surviving belt:
81%. Warm belts grind down: at 2.7 au around a Sun-like star the cascade ceiling after
4.6 Gyr is 1.4×10⁻⁴ M⊕ with D_c = 1000 km, and 4×10⁻⁵ with 100 km. Of the belts that do not
survive at all, about four in five are destroyed by companion stars and one in five is
cleared by planets.

**Passing:** giants 0.3–10 M_J around microlensing hosts 0.13 per star (0.08–0.23); GPIES
limit (3.3% against ≤ 6.9%); DEBRIS FGK 100 µm detections 14.5% against 13.7% observed, and
each of F, G and K inside its interval; binaries closer than 25 au with a detectable disc 9.3%
(5–12%) and wider than 135 au 20.9% (14–27%); detectable-belt radius slope 0.15
(0.19 ± 0.04, diagnostic); white dwarfs keeping a reservoir 71% (≥ 27%); Kuiper belt at the
7th percentile; the asteroid belt's part below 100 km at the 54th percentile.

**Open items:**
- Cassan cold-planet bins 0.10 (5–10 M⊕) and 0.16 (10–30 M⊕) against 0.62 and 0.52. Suzuki's
  break predicts fewer sub-Neptunes than Cassan's single power law; these are consistency rows.
- Poleski wide-orbit planets 0.08 per star against 1.4 (+0.9/−0.6), mass-ratio slope above
  the break −0.39 against −0.93, and 0.32 times as many planets just above 30 M⊕ as just below.
  All three point at the same seam: the Phase 4a giant mass function (flat in ln M, rate ∝ M★)
  gives too few Neptune-to-Saturn-mass giants around M dwarfs. Fixing it means changing 4a
  giants around low-mass hosts, which is a separate decision.
- SHINE: 2.3% of FGK stars with a 2–13 M_J planet at 10–100 au against 0.46% (0.2–1.9%)
  implied there. Mostly 4a giants at 10–30 au; not forward-modelled for imaging completeness.
- Circumbinary 6–10 R⊕ planets inside 300 d around binaries under 100 d: 0.7% against 10%
  (3.5–28%). The provisional circumbinary rates are too low.
- DEBRIS-like M dwarfs 7.3% detectable against 2/94 (1.4–4.8%).
- Binaries 25–135 au apart with a detectable disc 6.4% against ≤ 3.8%.
- The asteroid belt's total mass (4×10⁻⁴ M⊕) is above every modelled belt at its radius and
  age, because the model holds only the grinding cascade; most of the real belt's mass is in
  bodies above 100 km.

## Phase 4b.2 draft: surviving large bodies and M-dwarf giants (for review)

### A. Large bodies that outlive the grinding cascade

The Wyatt model holds only the cascade, bodies up to D_c (100 km). Real belts also keep bodies
too big to have been destroyed in the system's lifetime: about 60% of the asteroid belt's
mass is in its four largest bodies, and the main-belt size distribution above about 100 km is
thought primordial (Bottke et al. 2005). Löhne, Krivov & Rodmann (2008) show the same in
size-resolved collisional models: large bodies keep their birth mass and total belt mass
falls much more slowly than 1/t.

Proposal:
- **Birth mass above D_c.** Continue the cascade's size distribution (dN/dD ∝ D^−3.5) from D_c
  to D_max = 1000 km (Ceres-sized; provisional). The large bodies then start with
  M₀ (√D_max − √D_c) / √D_c = 2.16 M₀, where M₀ is the fitted cascade mass. Dust comes only
  from the cascade, so the debris-disc fit and its checks are unchanged.
- **Survival.** A body of size D > D_c is destroyed only by cascade projectiles larger than
  X_c D. Relative to the cascade's own top bodies, its collision rate is
  φ(D) = (D/D_c)² [(X_c D)^−2.5 − D_c^−2.5] / [(X_c D_c)^−2.5 − D_c^−2.5] for X_c D < D_c,
  and 0 above that, with X_c held fixed (conservative: real strength rises with size). The
  cascade's rate falls as 1/t_c(M(t)) = M(t) / (M₀ t_c0), which integrates to
  ln(1 + t/t_c0). So the surviving fraction of size-D bodies is (1 + t/t_c0)^−φ(D). This
  equals the cascade's own decay at D = D_c and 1 for bodies above D_c / X_c (roughly
  600–900 km). Destroyed large bodies are not fed back into the cascade (conservative).
- **Belt mass for the game** = cascade mass + surviving large-body mass. Report both.
- **What this cannot do yet.** The Solar System's belts were also depleted dynamically, by
  roughly 99.9% for the asteroid belt (giant-planet migration and resonances). That is
  formation history (Phase 4c). Without it, warm belts keep about 0.1–0.2 M₀ in bodies near
  1000 km, so the asteroid and Kuiper belts will sit low in the generated distributions. That
  is reported, not tuned away. Also open: whether such a massive warm belt would have grown
  into planets, and whether the large-body reservoir should be capped by an isolation-mass
  argument.

Expected effect: most surviving belts pass the 10⁻⁴ M⊕ game threshold, so "any belt" rises
towards the 81% of systems with a surviving belt. The asteroid-belt share (belts reaching
inside the snow line) is limited to about 17% by where belts are born, so the joint
asteroid-and-outer share stays low unless a second, inner belt is added.

### B. Giants around M dwarfs from the microlensing function

The seam checks show the Phase 4a giant model (Fulton separation shape, flat in ln M, rate
∝ M★) gives too few Neptune-to-Saturn-mass planets around low-mass hosts. The ratio just
above / just below 30 M⊕ is 0.32, the slope above the break is −0.39 against −0.93, and
Poleski wide planets come out at 0.08 per star against 1.4.

Proposal:
- Around M dwarfs, giants beyond the small-planet period limit (P > 200 d, the microlensing
  regime) are drawn from the same Suzuki function as cold planets, continued above 30 M⊕ to
  q = 0.033 (Poleski's upper bound; about 5500 M⊕ around a 0.5 M☉ star). Giants inside the
  limit keep the 4a model, which is checked against radial-velocity surveys (Bonfils et al.).
- Between 0.6 and 0.8 M☉, blend with the weight used elsewhere in 4a (log interpolation): keep
  4a giants beyond the limit with probability t and draw microlensing giants with rate
  (1 − t). FGK stars (t = 1) are unchanged.
- **This changes Phase 4a output for hosts below 0.8 M☉** (planet stream version 2). The
  Fulton giant calibration (survey hosts 0.5–1.5 M☉) then counts the assembled catalogue,
  since microlensing giants replace some 4a giants on its low-mass hosts.
- Checks: the seam ratio and slope become consistency checks (one function on both sides).
  Cassan's Jupiter bin (0.3–10 M_J, currently passing at 0.13) and Poleski stay held out. The
  Suzuki extrapolation to s = 2–6 gives about 0.36 per star, so Poleski is still expected to
  fail (Poleski et al. say exactly this), but the model would then reflect the fitted
  microlensing rate.
- Also re-check the M-dwarf debris rate and the 4a M-dwarf checks (small planets, Bonfils
  giants inside 100 days).

## Review changes for 4b.2 (Astra 6.2) and what was built

1. **Collision kernel** (D + d)² as in Wyatt Eq. 10; φ(D) = I(D)/I(D_c); survival
   (1 + t/t_c0)^−φ(D). Cutoffs at 10 au: 594 km (constant strength), 341 km (Q_D* ∝ D^1.36).
2. **Strength above D_c** anchored at the fitted Q_D*. Baseline uses the gravity-regime
   scaling b = 1.36 (Benz & Asphaug 1999), which every size-resolved model uses; constant
   strength is a sensitivity row. Large bodies also grind among themselves: they decay as a
   second cascade topped at 1000 km (Wyatt Eq. 12). This happens in 57% of belts, mostly warm
   ones.
3. **Birth size distribution and solids budget.** Continuation of D^−3.5 to 1000 km
   (2.16 M₀) is the baseline; a steep main-belt-like D^−5.5 (0.32 M₀) is a sensitivity row.
   Large bodies are capped at 10× the minimum-mass solar nebula solids in the annulus, less
   the cascade; the cascade alone exceeds that in 15% of belts (flagged, not altered).
   Survivors are drawn as discrete bodies in 12 log bins.
4. **Reservoir checks** on assembled systems: Sun-like belts at 2–3.5 au keep a median
   1.0×10⁻³ M⊕ with 37 bodies above 100 km (asteroid belt: 4×10⁻⁴ M⊕, a few hundred).
   White dwarfs with a belt able to feed 10⁶ g/s for 100 Myr: 56% (≥ 27%).
5. **Microlensing giants around M dwarfs.** Suzuki continues above 30 M⊕ from the
   small-planet period limit to 10 snow lines, generation cut at q = 0.02, with the Johnson
   metallicity factor (mean 0.96 locally). 4a giants in that range are kept with probability
   m_to_fgk(M★), so FGK stars are unchanged.
6. **RV projection fixed:** M sin i, not M cos i (isotropic i = arccos(1 − 2u)). Fulton is
   calibrated on F, G and K hosts of 0.8–1.5 M☉ (the survey is mostly FGK; an IMF-weighted
   0.5–1.5 M☉ mix would let microlensing giants on K/M hosts cut FGK giants by 44%). The
   giant rate fell from 1.14 to 0.58. The Johnson metallicity check now counts giants with
   M sin i ≥ 0.3 M_J inside 2.5 au, as in that paper.
7. **Bonfils long-period bins and Poleski's Suzuki extrapolation** added as held-out rows.
   The seam is scored against Suzuki's broken law integrated over the same hosts.

## Results after 4b.2 (planet stream 2, 8 seeds, 35,891 systems)

Gameplay: belt ≥ 10⁻⁴ M⊕ 75%, outer object 81%, belt plus a separate outer object 38%,
asteroid belt reaching inside the snow line 12% (30% for F, G, K primaries), asteroid belt
plus outer object 7%. Cold planets out to 30 snow lines (sensitivity) gives belt plus
outer object 50.5%. Inner belts inside giants add about one point.

Now passing: seam ratio 0.78 of Suzuki's expectation, slope above the break −0.83, SHINE 1.4%,
GPIES 1.5%, Fulton 2–8 au 13.6, Bonfils 100–1000 d 0.6%, DEBRIS F/G/K, Yelverton close and
wide binaries, Matrà slope 0.14, white-dwarf reservoir and feed, asteroid belt at the 12th
percentile (isolated draws).

Open: Cassan bins (consistency; Suzuki's break gives fewer sub-Neptunes and Jupiters 0.06
vs 0.17); Poleski 0.09 (Suzuki extrapolation itself gives 0.4); Fulton 8–32 au 6.2 against
6.5–11.9 (previously masked by a 2–8 au overshoot); Bonfils 1000–10,000 d 1.6% against
3–9%; Bonfils 10–100 d 0.4% against 1–5%; circumbinary 0.1%; DEBRIS M dwarfs 8.3%;
binaries 25–135 au 6.5%; Kuiper belt at the 3rd percentile (no dynamical depletion yet);
hot Jupiters 0.50%, at the edge of 0.5–1.2%.

## Phase 4b.3: second warm belts and gameplay definitions (for review)

**Gameplay definitions, agreed with the user on 10 December 2026.** The target is more
than a third of **systems that have at least one planet**. An asteroid belt is any belt, rocky
or icy, of at least 10⁻⁴ M⊕ (cascade plus surviving large bodies); icy Kuiper-type belts count
as asteroid fields in the game. Reported alongside: outer object, belt plus a separate outer
object, warm belt (reaching inside the formation snow line) and two belts (warm plus a
separate cold one, the Solar System's layout). The user wants Solar-System-like two-belt
systems to occur, but not to dominate.

**Second warm belts.** The giant-triggered inner-belt variant is replaced. Each eligible
star independently gets a second, warm belt with probability 1/3 (provisional). That is the
two-temperature share among Spitzer excess sources, 74 of 225 (Ballering et al. 2013). Chen
et al. (2014) fit about 66% with two temperatures; Kennedy & Wyatt (2014) argue most
two-temperature discs are two spatial belts. The warm belt is centred on the formation snow
line, 2.7 au (M★/M☉), with full width r/2 (2.0–3.4 au for the Sun). Warm dust temperatures
cluster near 190 K across stellar types (Morales et al. 2011), and warm components follow the
primordial snow line (Ballering et al. 2017). Its birth mass comes from the same log-normal,
and it is sculpted, evolved and given large bodies like the main belt. If it overlaps a belt
already on that host, it is treated as that belt (merged). A shared pair or triple gets at
most one warm reservoir.

Two-seed check, systems with planets: asteroid belt 83%, outer object 91%, belt plus outer
object 53%, warm belt 21%, two belts 10%. DEBRIS F, G, K detections stay inside their
intervals. Star systems without planets: 23% of all systems (12% of single stars, 72% of
multiples closer than 10 au), and 54% of those keep a belt.

### Review changes for 4b.3 (Astra 6.2) and the circumbinary fix

1. **Two belts are counted around one orbit centre:** a warm belt plus a separate counted
   belt lying wholly beyond that host's snow line. Pooling belts across the stars of a
   multiple had inflated the share from about 6.8% to 10%.
2. **Duplicate suppression after sculpting.** The host is chosen on the sculpted annulus
   first. Only a surviving annulus that overlaps a belt already on that host is suppressed, and
   the first belt keeps its mass and edges.
3. **What the surveys measure.** Ballering et al. (2013): 100 cold-only, 51 warm-only and 74
   two-component excess sources, that is 32.9% of excess sources or 42.5% of those with cold
   dust. Neither is a rate per star. The 1/3 birth probability, its independence from the main
   belt, its use for M dwarfs and the reuse of the main-belt mass distribution are assumptions.
4. **Snow-line centre.** Ballering et al. (2017) fit single-component warm belts at
   3.68 au (M★/M☉)^1.08 with 0.16 dex scatter (29 systems). The 2.7 au (M★/M☉) centre and
   full width r/2 are modelling choices; the dust temperature at the solar centre is 169 K,
   against Morales et al.'s 190 K. Still to do: a Spitzer warm/cold forward model scored
   against the 100/51/74 split. HOSTS (10/38 with N-band excess) stays as context.
5. **Debris checks.** The warm belts barely move the existing debris checks (M dwarfs
   7.94 → 7.97%, binaries 25–135 au 4.48 → 4.49% on seeds 42–43). Both failures predate them.

**Circumbinary planets.** Draws whose orbits fall inside the binary's stability limit were
being deleted. Migrating circumbinary planets stall at the cavity edge, which is why Kepler's
sit at about 1.1–1.5 times the critical semimajor axis (Welsh et al. 2014; Pierens & Nelson
2013). They are now parked there on near-circular orbits. Small circumbinary planets use the
single-star rate, since Armstrong et al. (2014) find only those above 10 R⊕ rarer. The
Armstrong window (6–10 R⊕, under 300 days) stays low because single stars in the model reach
only about 1.5% there: close-in sub-Saturns are scarce generally (a Phase 4a item).
