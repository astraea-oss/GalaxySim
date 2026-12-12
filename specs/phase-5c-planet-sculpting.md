# Phase 5c.6–5c.9: primordial planets and dynamical sculpting (draft spec)

Status: agreed 2026-12-12; replaces the separate 5c.6, 5c.7 and 5c.9 milestones of
`phase-5c-conditions-not-percentages.md`.

## Why

The Phase 4 planet generator draws planets as they are observed today. Two choices make that
circular:
- **Spacing.** Small planets sit at least 10 mutual Hill radii apart and giants at least 8.
- **Eccentricities.** Giant eccentricities come from today's distribution (Kipping 2013 beta).

Both are outcomes of instabilities that already happened. On top of that, a fixed share is set to
go unstable (50% of multi-giant systems, every giant with e > 0.2), a share is "dynamically hot"
(30%, plus every single-planet system), and a share ejects a planet (50%).

This phase instead forms planets in their primordial state and lets instabilities sculpt them. The
present-day spacings, eccentricities, Kepler multiplicities and hot-Jupiter neighbours become checks.

## Rules

### Primordial systems

Planet counts, sizes and periods are drawn from the occurrence rates as now (SAG13, Fulton et al.
2021); those are birth inputs.
- **Small planets.** They form with period ratios of at least 1.2, about 10 mutual Hill radii
  apart: protoplanets finish oligarchic growth at that spacing (Kokubo & Ida 1998, 2002). They start with the
  eccentricity and inclination spread of dynamically cold multi-planet systems: Rayleigh σ_e =
  0.0355 and σ_i = 1.5° (Van Eylen et al. 2019; Fabrycky et al. 2014). Those systems show no sign of
  past instability.
- **Giants.** Giants (5c.6 stage) form nearly circular as well.

### Small-planet instabilities (stage 1)

**When.** For systems of three or more planets, Pu & Wu (2015) give the fraction surviving to time τ
(in inner orbits):

  s = 1 − exp{−[0.5 K_eff − 0.6 − 0.35 log τ]²},  and s = 0 when K_eff < 1.2 + 0.7 log τ,

with these inputs:
- *Effective spacing.* K_eff = K_mean − 0.5 σ_K over adjacent pairs.
- *Mass scaling.* K_eff is scaled by (μ/2 × 10⁻⁵)^{1/12} for planet mass. This is the μ^{1/12}
  scaling under which Chambers et al. (1996) and Obertas et al. (2017) agree.
- *Eccentricity and inclination.* K_eff is lowered by 0.4 σ_e/e_H + σ_i/(4 e_H) (Pu & Wu eq. 15).

One keyed draw per configuration gives its survival quantile, and so its instability time.
Two-planet systems are stable while they are Hill-stable.

**What happens.** At an instability the closest pair meets. The Safronov number
Θ = (m/M★)(a/R) decides the outcome:
- *Θ < 1:* the pair collides and merges (mass added, orbital angular momentum kept, radius from the
  mass–radius relation).
- *Θ ≥ 1:* the lighter planet is ejected; the survivor's orbit follows from energy conservation.

The survivors are stirred until random velocities reach their escape speed (Goldreich et al. 2004):
Rayleigh σ_e = v_esc/(√2 v_orb) and σ_i = σ_e/2. The new configuration is tested again from that
time, until a configuration outlives the system's age.

**What "dynamically hot" now means.** A system is dynamically hot if it had an instability; the 30%
roll and the "every single planet is hot" rule go.

### Giant instabilities (stage 2)

**When.** Adjacent giant pairs are tested with Petrovich (2015):
r_ap = a_out(1 − e_out)/[a_in(1 + e_in)] against Y = 2.4 [max(μ_in, μ_out)]^{1/3} (a_out/a_in)^{1/2} + 1.15.

**What happens.** An unstable pair scatters: Θ ≥ 1 ejects the lighter planet, and Θ < 1 merges the
two. Survivors take eccentricities from scattering, Rayleigh σ_e = 0.3 (Jurić & Tremaine 2008), and
their orbits follow from energy conservation.

**What it replaces.** The Kipping beta draw, the 50% instability and 50% ejection rolls, and the
"e > 0.2 counts as an instability" rule. Belt depletion and system-log events come from these
instabilities.

### Hot-Jupiter neighbours (stage 3)

A hot Jupiter clears its inner neighbours (high-eccentricity migration) only if something could have
driven it: a giant instability in its system, an eccentric outer giant, or a stellar companion close
enough for Kozai cycles within the system's age. Otherwise it arrived by disc migration and keeps them.

## Checks (scorecard rows, present-day; none is an input)

| Row | Range | Before |
|---|---|---|
| Detected Kepler systems with one detected small planet | 0.75–0.90 | 0.685 |
| Rayleigh scale of detected single small planets | 0.159–0.18 | 0.081 |
| Rayleigh scale of small planets in detected multis | 0.0235–0.0475 | 0.046 |
| Median spacing of adjacent small planets (mutual Hill radii) | 15–30 | 14.4 |
| Small planets per M dwarf | 2.3–2.7 | 2.18 |
| Hot Jupiters / warm Jupiters with a close companion | 0–0.079 / 0.22–0.56 | 0 / 0.17 |
| Sun-like hosts with an inner small planet; given a cold giant | 0.23–0.33; 0.29–0.59 | 0.28; 0.36 |
| Giant eccentricities (stage 2) | Kipping (2013) beta (0.867, 3.03) | drawn from it |
| Rogue planets per reference object (stage 2) | 7.9–43.6 | 20.4 |

Every other row must stay where it is, or a moved row is explained.

## Stage 1 results (planet model 4, 2026-12-12)

**Occurrence calibration ported.** The generator calibrates its small-planet input weights (by
period, M dwarfs and F–K stars) and its giant rate. The weights are solved so that the planets
left after placement, sculpting, giant clearing and companions match the occurrence targets. This
was the retired Python `calibrate_planets.py`; it is now `gx_stats calibrate-planets`, on seeds
9000–9007. The targets are present-day occurrence rates, so they set the primordial (birth) input,
in the same way the companion solver keeps the stellar mass function.

**First trial: Hill-limit packing.** Primordial packing at the Hill limit (2√3) gave 83% detected
singles and a median spacing of 17.2. But planets collided so often that M dwarfs kept only 1.15
small planets each, against 2.3–2.7 observed. The calibration then could not converge (M-dwarf
weights above 25–97): extra input planets only collide more. Random periods packed at the Hill
limit are far tighter and more irregular than formation leaves them, so primordial packing uses
the oligarchic spacing instead.

**Results** (scorecard, against moon model 3 / outer model 2):

| Row | Range | Before | After |
|---|---|---|---|
| Median spacing of adjacent small planets (mutual Hill radii) | 15–30 | 14.4 | 16.0 (now inside) |
| Small planets per M dwarf | 2.3–2.7 | 2.18 | 2.16 |
| Habitable-zone 1–2 R⊕ planets per M dwarf | 0.16–0.55 | 0.30 | 0.28 |
| Radius valley ratio | 0–0.5 | 0.39 | 0.47 |
| Detected systems with one detected small planet | 0.75–0.90 | 0.685 | 0.630 |
| Rayleigh scale of detected single small planets | 0.159–0.18 | 0.081 | 0.074 |
| Rayleigh scale of small planets in detected multis | 0.0235–0.0475 | 0.046 | 0.046 |

- *Interest traits:* systems with 8 or more planets 20.2% → 15.9%; Earth analogues 2.3% → 2.0%.
- *Every other row:* in place.

**Open: the excess of hot single planets (the Kepler dichotomy) is not produced.** Systems that
start at oligarchic spacing seldom go unstable on their own. The 30% "hot" roll was propping up
the single-planet rows (which were outside their ranges before too), and with it gone they move
slightly further away.

The known extra source is stirring by eccentric outer giants and stellar companions (Mustill et al.
2017; Becker & Adams 2017; Huang et al. 2017). It belongs to stage 2, where giant eccentricities come
from scattering: scattered giants destroy or stir the inner planets.

## Stages 2–3 results (planet model 5, history model 2, 2026-12-12): option 1

**First attempt.** Giants drawn independently from the occurrence rates, then left to scatter. This
failed:
- *Too few scatter:* only 0.6% of Sun-like stars ever scattered, because Poisson draws leave 75–85%
  of giant hosts with a single giant.
- *Eccentricities too low:* radial-velocity giant eccentricities averaged 0.07, against 0.22.
- *Hot Jupiters keep neighbours:* the pre-placed hot Jupiters kept theirs (12%).

**Agreed fix (option 1, with points from a review of that attempt).**
- *Giants form in groups.* A disc either forms giants or not; one that does forms on average 3,
  spaced 3.5–6 mutual Hill radii apart, the compact starting conditions of scattering simulations
  (Jurić & Tremaine 2008; Chatterjee et al. 2008). That mean group size and spacing are provisional
  inputs.
- *Giants form outside 0.1 au.* Hot Jupiters are made only by high-eccentricity migration: either a
  scattering pericentre inside 0.05 au, or Kozai cycles from a stellar companion (Fabrycky &
  Tremaine 2007). The Kozai cycles use a random inclination, a Kozai time shorter than the age and
  the relativistic precession, and no giant within a factor 5.
- *Calibration.* The calibration solves the primordial giant rate (1.28 per unit host weight)
  against Fulton's present-day 2–8 au count.
- *Eccentricity input.* The scattering survivors' Rayleigh 0.3 is an input prior, so the
  eccentricity check is partly an input.

**Radial-velocity giants around F–K stars within 25 pc:**

| | Model | Kipping (2013) |
|---|---|---|
| Mean eccentricity | 0.203 | 0.222 |
| Median | 0.114 | 0.173 |
| Share below 0.1 | 49% | 33% |
| Share above 0.3 | 29% | 29% |
| Share above 0.5 | 10.2% | 10.1% |

- *How often giants scatter:* 14% of F–K hosts had a giant instability (81% of multi-giant hosts).
- *Ejections:* 0.22 planets thrown out per host.

**Scorecard against stage 1.**

| Row | Range | Stage 1 | Now |
|---|---|---|---|
| Warm Jupiters with a close companion | 0.22–0.56 | 0.18 | 0.25 (now inside) |
| Giants per 100 Sun-like stars, 8–32 au | 6.5–11.9 | 6.2 | 6.5 (now inside) |
| Hot Jupiters with a close companion | 0–0.079 | 0 | 0 |
| Hot Jupiters around F–K stars | 0.005–0.012 | 0.0045 | 0.0034 |
| Giants of 0.3–10 M_J at 0.5–10 au (microlensing) | 0.08–0.23 | 0.055 | 0.065 |
| M dwarfs with a giant at 10–100 d | 0.01–0.05 | 0.0039 | 0.0067 |
| F–K stars with a 2–13 M_J planet at 10–100 au (imaging) | 0.002–0.019 | 0.013 | 0.023 (now outside) |
| Rayleigh scale of small planets in detected multis | 0.0235–0.0475 | 0.047 | 0.050 (now outside) |
| Detected singles; their Rayleigh scale | 0.75–0.90; 0.159–0.18 | 0.63; 0.074 | 0.63; 0.080 |

- *Interest traits:* giants of 10 M_J or more 4.3% → 5.8% of systems; ejected giants 1.4% → 2.1%;
  hot Jupiters 0.28% → 0.16%.
- *Every other row:* in place.

**A variant.** Letting group members start inside 0.1 au (disc-migrated hot Jupiters) put hot
Jupiters in range (0.70%) but left 9% of them with close neighbours (limit 7.9%). The adopted rule
keeps every giant outside 0.1 au.

**Open.**
- *Hot Jupiters.* The migration channels modelled make about half the observed hot Jupiters.
  Secular chaos in multi-giant systems (Wu & Lithwick 2011) is the missing channel.
- *Wide giants.* Groups put slightly too many giants at 10–100 au for direct imaging.
- *Eccentric giants stir inner multis.* This raises their eccentricities to just over the limit.
- *Kepler single-planet excess.* Not fixed by giants (cold giants are too rare, as expected). The
  next experiment is compact resonant chains of small planets that break after the disc disperses
  (Izidoro et al. 2017, 2021). Tight packing already gave 83% singles in the stage 1 trial; it
  failed there only because random, irregular periods collapsed the counts.

