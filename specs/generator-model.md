# The generator model

This was the guide to the Python prototype (`prototype/galaxy_lab`), retired in I5.8 (December 2026)
after the Rust generator reproduced its published statistics (`specs/i5-rust-generator.md`). It stays as
the description of the model, its sources and its provisional choices. The Python commands below no
longer run; their code is in git history (before commit "I5.8"). Rust equivalents:

| Then | Now |
|---|---|
| `model.py`, `morphology.py`, `multiplicity.py`, `clusters.py`, `stellar.py`, `nebulae.py`, `sectors.py` | `crates/gx_galaxy` |
| `planets.py`, `outer.py`, `belts.py`, `worlds.py`, `moons.py`, `histories.py`, `rogues.py`, `system_view.py`, `interest.py`, `flight_export.py`, `inspection.py`, `navigation.py` | `crates/gx_system` |
| `scorecard.py` and the `*_benchmark.py` checks | `just scorecard` (`gx_stats scorecard`) |
| `interest calibrate` | `just interest` (`gx_stats calibrate-interest`, then `gx_stats interest`) |
| `flight_export region` | `gx_stats region RADIUS_LY OUTPUT` |
| `navigation` | `just navigation` |
| `flight_export pack` | `gx_stats map pack --seed S --system-id ID --pc X Y Z` |
| `field_maps` | `just field-maps` (`gx_cli field-maps`) |
| the research scripts (`outer_disc_*`, `age_height_trial`, `calibrate_*`, `prepare_*`) | not ported; results in `reports/` |

Data files: `data/README.md`.

```sh
python3 -m unittest discover -s prototype/tests -v
python3 -m prototype.galaxy_lab
python3 -m prototype.galaxy_lab --radius 200 --output reports/200pc
python3 -m prototype.galaxy_lab --seed 123 --radius 25 --trials 128 --output reports/seed-123 --catalogue reports/seed-123.csv
```

Open the generated `stellar-population.html` in a browser. The report has selectable
face-on and edge-on density slices and a Gaia colour–magnitude diagram. Its JSON companion
contains exact counts, census comparisons and a hash of the generated catalogue. The default
run generates a 100-pc-radius sphere and compares 128 separately seeded 10-pc realizations.
Generation and rendering work offline with the included reduced source tables.

## Model

- The sampler works in fixed 16-pc cells. It uses Poisson draws at a conservative local
  density bound and accepts each candidate with probability given by its actual local density
  divided by that bound. A radius query crops the same underlying cells. Each point counts
  one individual object. Model 26 groups these objects into multiple systems (see below).
- Thin and thick discs and an oblate stellar halo use the scale parameters from
  [Jurić et al. (2008)](https://arxiv.org/abs/astro-ph/0510520). The halo has a 1-kpc core
  to keep the central density finite. The elongated Gaussian bulge and population
  metallicity distributions are provisional. The map is a smooth density slice. Spiral
  structure, warp and clustering belong to the later structure phase.
- Birth masses below 0.75 M☉ follow [Kirkpatrick et al. (2024)](https://www.ipac.caltech.edu/publication/2024ApJS..271...55K).
  The exponents above 0.75 M☉ are 1.20 through 1.05 M☉, 3.80 through 2 M☉
  and 2.30 beyond that. These are effective local synthesis parameters. They
  balance the 20-pc population by birth mass, the count of living stars, and the
  nearby white-dwarf density using the existing single-star evolution tracks.
  The model anchors the density of stars formed between 0.075 and 0.60 M☉ at
  0.0670 pc⁻³. The total includes brown dwarfs, which have masses and
  cooling-dependent infrared photometry in the catalogue.
- Thin-disc formation per unit disc area has a constant floor over 10 Gyr with
  two enhancements. Their centers are 2.57 and 0.53 Gyr ago and their Gaussian
  widths are 1.25 and 0.35 Gyr. The timing follows
  [Mor et al. (2019)](https://arxiv.org/abs/1901.07564) and
  [Sysoliatina & Just (2021)](https://doi.org/10.1051/0004-6361/202038840).
  The enhancement amplitudes of 2.0 and 2.75 times the floor are local fit
  parameters. At a specified height, the model multiplies the formation rate by
  `exp(-|z|/h)/h`, where the cohort
  scale height rises linearly from its birth value and stays flat beyond 7 Gyr. The form
  follows [Cukanovaite et al. (2023)](https://arxiv.org/abs/2209.13919) and
  [Roberts et al. (2025)](https://arxiv.org/abs/2502.09579), whose white-dwarf relation
  (65 pc at birth to 140 pc at 7 Gyr) was used through Model 26. Model 27 uses 122 pc at
  birth rising 37 pc per Gyr, fitted to the Imig et al. (2025) 2–4, 4–6 and 6–8 Gyr
  half-mass heights at the solar radius (see the age–height trial below). Conditioning on height
  preserves the analytic spatial density profile. The thick disc, halo and bulge retain
  provisional age ranges. Beyond the solar calibration range, the thin-disc model
  shifts the iron abundance and gently reweights the ages by radius. The iron gradient
  follows the trend found by [Hayden et al. (2015)](https://doi.org/10.1088/0004-637x/808/2/132),
  with an inner flattening informed by [Katz et al. (2021)](https://doi.org/10.1051/0004-6361/202140453).
  The age prescription approximates the weak gradient measured by
  [Frankel et al. (2019)](https://arxiv.org/abs/1909.07118). Abundance is assigned using
  the star's present radius as a proxy for its formation environment.
- Living stars use nonrotating [MIST v1.2](https://mist.science/model_grids.html) isochrones
  with Gaia EDR3 photometry. The lookup interpolates within a phase in mass, log age and
  metallicity. The grid at [Fe/H] = −2.5 loses its upper mass coverage at late ages, so
  the lookup uses the neighbouring grids there. Below 0.1 solar masses it extrapolates the
  low-mass photometry. White dwarfs use the [Hollands et al. (2024)](https://arxiv.org/abs/2311.14801)
  Fit 2 relation from 1 to 6 M☉. The outer anchors at 0.84 and 8.39 M☉ come from
  [Miller et al. (2026)](https://arxiv.org/abs/2510.24877), Table 4 Full Sample Fit 1.
  A seed-stable 0.045 M☉ spread represents variation in mass loss, informed by
  the cluster fit. It is bounded by the single-star mass floor, the birth mass,
  and the upper limit of the [Montréal H-atmosphere cooling tables](https://www.astro.umontreal.ca/~bergeron/CoolingModels/).
  The progenitor mass thresholds for neutron stars and black holes are provisional.
- The Python catalogue hash detects drift in the reference implementation. The production
  Rust generator will need its own cross-platform numerical contract.

## Multiple-star systems

Model 26 turns the sampled objects into seeded single, binary and triple systems without
changing how many objects exist at each birth mass. Each sampled object is kept as a system
primary with a probability that depends on its birth mass. A kept primary receives
companions that share its position, age and composition. The keep probability is solved
from the highest masses down, so that kept primaries plus companions reproduce the
calibrated individual mass function in expectation (`multiplicity.py`). Primary
identifiers are unchanged from Model 25. Companions append their component number, and
`Birth.system_id` groups a system. A radius query never splits a system.

- **Companion rates.** For 0.075–2 M☉ primaries, the share of multiple systems and of
  triples or higher come from the [Kirkpatrick et al. (2024) 20-pc census](https://exoplanetarchive.ipac.caltech.edu/docs/20pcCensus.html),
  Table 4 grouped by `SystemHierarchy` and binned by the largest adopted initial mass.
  Brown-dwarf primaries and primaries above 2 M☉ use [Duchêne & Kraus (2013), Table 1](https://arxiv.org/abs/1303.3028),
  because the census misses close brown-dwarf pairs and many white-dwarf companions.
  Since Model 29 the two shares only set one number per mass, the companions per star (their
  sum); how many systems are triples, quadruples or larger is no longer set (see below).
- **Mass ratios** follow q^γ from Duchêne & Kraus, Table 1, with q ≥ 0.1 and companions
  of at least 0.01 M☉.
- **Periods** are log-normal with the Duchêne & Kraus typical separations (4.5 AU, 5.3 AU)
  and the [Raghavan et al. (2010)](https://arxiv.org/abs/1007.0414) solar-type peak of about
  300 years. For 1.5–8 M☉ the bimodal form uses provisional widths. Above 8 M☉ (Model 28,
  December 2026) 86% of companions follow [Sana et al. (2012)](https://arxiv.org/abs/1207.6397),
  f(log P) ∝ (log P)^−0.55 on log P 0.15–3.5 (their 69% spectroscopic binary fraction within the
  80% multiple fraction), and the rest are flat in log P out to 10⁷ days; Model 26–27 used half
  log-normal around 5 days and half flat from 2 to 10⁷ days, which left only 59% of O stars
  interacting against Sana's 71 ± 8% (now 68%; `gx_stats binaries`). Masses, the nebulae and every
  scorecard row are unchanged or within half a standard error.
  Orbits that would put the stars in contact are redrawn.
- **Eccentricities** are thermal at long periods, below 0.4 under 20 days and zero under
  2 days, following [Moe & Di Stefano (2017)](https://arxiv.org/abs/1606.05347).
- **Hierarchies (Model 29, December 2026: the companion cascade).** Every star, primary or
  companion, gets a Poisson number of companions with the companions-per-star rate of its own
  mass, each with a mass ratio and period from that mass's distributions. Around one star the
  companions nest in period order; each orbit must pass the Mardling–Aarseth limit with the one
  inside it and a companion's own companions must fit inside its orbit, or the lighter star is
  lost (dynamical decay; it stays a single object, so the mass function holds). Triples,
  quadruples, two-pairs versus triple-plus-one and their change with mass all come out of this
  rule; Models 26–28 set a "triple or higher" share per mass and made every such system a triple
  whose outer orbit was redrawn or widened. Systems can hold up to twelve stars; each star's
  orbit names the stars it orbits (`gx_core::hierarchy`). The keep-probability solver takes
  companions per primary and their masses from cascades drawn at fixed keys
  (`multiplicity::tests::cascade_preserves_mass_function`). Results against Model 28 and the
  census: `specs/phase-5c-conditions-not-percentages.md` §4 and `gx_stats cascade`.
- **Pair evolution (Model 30, December 2026; `gx_galaxy::binary`).** Each innermost pair is
  followed from birth to today through Roche-lobe overflow (MIST radius history, Eggleton lobes)
  and its outcome by the Hurley et al. (2002) stability limits: main-sequence mergers (90% of the
  mass kept, rejuvenated), common envelopes (α = 1, λ = 0.5), mergers inside an envelope, and
  stable transfer (half the envelope accreted, the rest leaving with the accretor's angular
  momentum), up to three interactions per star. Results are kept per star as overrides in system
  time (`stellar::Evolution`), so every caller of `StellarGrid::evolve` sees them and past ages
  stay right; mergers remove a component and orbits around a pair widen as it loses mass.
  Photometry does not yet blend unresolved pairs. Results: `specs/phase-5b-binary-evolution.md`
  (Milestone 5b.2) and `gx_stats outcomes`.

Run `python3 -m prototype.galaxy_lab.systems_benchmark` for the 20-pc comparison. Over 24
seeds the model has 1.349 objects per system with a stellar primary against 1.349 in the
census; that ratio is not set directly by the companion rates. Rebuild the census
reference with `python3 -m prototype.galaxy_lab.prepare_multiplicity Kirkpatrick2024_20pcCensus_Table4_Parameters.csv`.

Grouping massive stars into pairs concentrates them into fewer young groups. In the seed-42
map export, emission nebulae fall from 4,703 to 4,172 while the total number of ionizing
stars (19,206 to 19,420) and their ionizing output (1.47 × 10⁵³ photons/s) are unchanged.

Known differences: the model has fewer 2–8 M☉ birth masses within 20 pc than Table 4
(already present in Model 25), and the Duchêne & Kraus rates above 2 M☉ give more
1–2 M☉ stars as companions than the census detects around white dwarfs.

## Age–height trial

`python3 -m prototype.galaxy_lab.age_height_trial` refits the thin-disc age–height relation
(`AgeHeightRelation`: birth height, slope and saturation age) to the Imig et al. (2025)
half-mass heights of the 2–4, 4–6 and 6–8 Gyr groups at the solar radius. The inner and outer
regions and the two oldest groups are held out. The report runs the scorecard's local census
checks with both relations and counts living stars above 1 M☉ within 20 pc. Model 27
adopted the fitted relation. The trial report compares it with the earlier white-dwarf
relation, which remains available as `WHITE_DWARF_AGE_HEIGHT`. The generator and vertical benchmark accept an
`age_height` argument for trials.

## Planets (Phase 4a)

`planets.py` gives every stellar component a seeded planetary system keyed by the galaxy
seed and the host's `Birth.id`. Planets never change stars. Occurrence is empirical:
SAG13 small planets (R in R⊕, P in years) scaled to Dressing & Charbonneau for M dwarfs,
Fulton et al. (2021) giants scaled by Johnson et al. (2010), Chen & Kipping masses and
radii, an encoded radius valley, Weiss et al. spacing rules, Holman & Wiegert stability
limits, Moe & Kratter companion suppression, and engulfment plus orbital widening for
evolved hosts. Sources and provisional choices are in `specs/phase-4a-planets.md`.

```sh
python3 -m prototype.galaxy_lab.calibrate_planets   # refit input weights (separate seeds)
python3 -m prototype.galaxy_lab.planet_benchmark    # survey checks, reports/planet-population.html
python3 -m prototype.galaxy_lab.postcards           # 50 random systems, reports/postcards.html
```

## Outer systems and belts (Phase 4b)

`outer.py` adds bodies around the frozen Phase 4a planets from separate seeded streams, so
every 4a planet is unchanged. Cold planets below 30 M⊕ follow the Suzuki et al. (2016)
microlensing mass-ratio function out to 10 snow lines; wide giants continue the Fulton
shape from 30 to 300 au; close binaries get circumbinary planets outside the Holman &
Wiegert P-type limit. `belts.py` gives every eligible star one planetesimal belt from the
Sibthorpe et al. (2018) population, sculpted by planets' chaotic zones and companions'
stability limits and ground down with Wyatt et al. (2007). `system_bodies(seed, members,
grid)` returns planets and belts for every orbit centre (each star, a close pair, a whole
triple). Design, review changes and results: `specs/phase-4b-outer-systems.md`.

```sh
python3 -m prototype.galaxy_lab.outer_benchmark     # survey checks and gameplay shares, reports/outer-systems.html
python3 -m prototype.galaxy_lab.prepare_debris PDF  # rebuild data/debris_reference.json (DEBRIS Table A1)
```

## Worlds, moons and rings (Phase 4c)

`worlds.py` derives what each planet is like from its frozen mass, radius and orbit and its
host: bulk composition read from mass and radius (Zeng et al. 2016, Seager et al. 2007, Lopez &
Fortney 2014, Thorngren et al. 2016), whether it keeps an atmosphere (the 3D cosmic shoreline of
Berta-Thompson et al. 2026, as a probability), habitable-zone position (Kopparapu et al. 2014),
climate, water, tidal locking and tidal heating. `moons.py` gives giants regular moon systems
(Canup & Ward 2006), rocky planets occasional impact moons (Elser et al. 2011) and small
captured moons, migrates every moon by tides to the system's age (Barnes & O'Brien 2002) and
adds rings. `system_worlds(seed, members, stars, bodies)` returns `(planet, World, MoonSystem)`
for every orbit centre. Design and review changes: `specs/phase-4c-worlds.md`.

```sh
python3 -m prototype.galaxy_lab.world_benchmark     # checks and world types, reports/worlds.html
```

## Interest (Phase 5a)

`interest.py` reads each system record for yes/no traits (rare stars, circumbinary planets, ocean
worlds, Moon-like impact moons, extreme temperatures and so on), grouped in families so one discovery
is never counted twice. A system's raw score adds the family-best surprisals, rarest first, with
weights 1, 0.1, 0.01, …; its interest is the empirical rarity of that score among 55,683 reference
systems within 25 pc of the Sun (seeds 42–51): notable from 1 in 100, remarkable from 1 in 1,000,
exceptional (provisional) from 1 in 10,000. The table in `data/interest_reference.json` is tied to
the generator, trait-schema and scorer versions and refused when stale.

```sh
python3 -m prototype.galaxy_lab.interest calibrate      # rebuild the reference table (about 20 s)
python3 -m prototype.galaxy_lab.interest_benchmark      # reports/interest.html (about 2 minutes)
```

## Histories and rogue planets (Phase 4d)

Planets and belts already come from surveys of present-day systems, so history is not applied
twice. `planets.py` (stream 3) adds what the surveys show and the model lacked: lonely hot
Jupiters (Huang, Wu & Triaud 2016) and dynamically hot systems with tilted, eccentric orbits
(He, Ford & Ragozzine 2019; Mills et al. 2019). `histories.py` assigns giant-planet
instabilities consistent with each system's giants and removes large bodies (not dust) from
belts beyond them, and writes a history log. `rogues.py` adds rogue planets between the stars
from the Sumi et al. (2023) mass function. Design and review: `specs/phase-4d-histories.md`.

```sh
python3 -m prototype.galaxy_lab.history_benchmark   # checks, reports/histories.html
python3 -m prototype.galaxy_lab.scorecard --record-later   # refresh all planet-dependent scorecard rows
```

## Scorecard

`python3 -m prototype.galaxy_lab.scorecard --record` measures the current model on a fixed
set of checks and saves it in `data/scorecard_history.json`. The report shows every saved
version side by side, with the published value or the range where studies disagree.
Local census checks are measured from the generator with fixed seeds. Outer-disc checks are
read from the structure benchmark reports and labelled with the version that measured them.

## Reading the comparison

The population check counts individual objects in eight 20-pc simulated
neighbourhoods. It uses the initial-mass estimates from
[Kirkpatrick et al. (2024), Table 18](https://authors.library.caltech.edu/records/zvfbd-ch025).
The estimates include individual companions and account for missing members
where the data support a correction. The report uses the table's five
0.1-solar-mass bins from 0.10 to 0.60 M☉. It combines the smaller bins into
three groups from 0.025 to 0.10 M☉ to show the brown-dwarf and low-mass stellar
counts across the hydrogen-burning limit. Above 0.60 M☉ the report also checks
living stars against individual components in Table 4, including the Sun,
using their adopted birth masses and excluding white dwarfs by type or mass note.
The birth-mass comparison includes estimates for white-dwarf progenitors through
8 M☉. Counts below 0.025 M☉ and the abundance of living massive stars are less
constrained in this volume.

### Larger regions

At radii of at least 40 pc, the report counts the same six higher birth-mass
bands across nested volumes of 40 pc, 100 pc where available, and the requested
radius. These are counts in one generated neighbourhood. The normal run
generates 100 pc and the CLI supports a radius of 200 pc for the larger view.

The regional comparison uses those same six birth-mass bands and three fixed
100-pc spheres at 5, 8.178 and 12 kpc from the Galactic centre. All spheres use
seed 42 and the same 20-pc height above the disc plane. The chart uses a fixed
count scale across versions and includes all generated objects in each band.
Living thin-disc ages and iron abundance are shown in the accompanying table.
Run `python3 -m prototype.galaxy_lab.regional_benchmark` to save a new model
version to the comparison before regenerating the HTML report.

Model 10 adds the flatter, extended part of the Galactic bar. It continues along
the existing bulge axis, tapers inside the bulge and ends at 5 kpc along either
side of that axis. Its 180-pc vertical scale and approximate extent follow
[Wegg et al. (2015)](https://doi.org/10.1093/mnras/stv745). The horizontal profile
is a simplified tapered shape. It uses the bulge's stellar population and is
normalized to the long bar's 5.4 billion solar masses in
[Portail et al. (2017), Table 2](https://arxiv.org/abs/1608.07954). The compact
bulge and axisymmetric disc have their Model 9 density laws. The density map
switches between the archived Model 9–17 grids and the current model on the same
axes and colour scale. The fixed comparison points measure density along and
across the bar at the same radius and height.

Model 11 fits the inner disc, bulge and bar to stellar mass per area along and
across the bar. The reference points are the two solid curves in
[Portail et al. (2017), Figure 21](https://arxiv.org/html/1608.07954#S9.F21),
averaged between opposing sides in log density. The fit uses points between
0.9 and 6.3 kpc and reserves six interleaved radii to measure the fit's
predictive error. The bar keeps its 180-pc vertical scale and its published
total mass as a target. The inner disc joins the solar calibration smoothly.
The report also checks the solar mass column using
[Lian et al. (2025)](https://arxiv.org/html/2508.13665v1).
Model 12 fits the decline in the outer disc using the total stellar mass
curve from [Lian et al. (2025), Figure 2](https://arxiv.org/html/2508.13665v1#S3.F2)
and the authors' Gaia normalization. It fits at 9.5, 11.5, and 13.5 kpc and
checks the four interleaved radii from 8.5 to 14.5 kpc. The fit changes only
the radial decline of the thin and thick discs beyond the solar calibration,
joining them smoothly to the original slope. Vertical structure and the
relative populations were outside the scope of this fit. Run
`python3 -m prototype.galaxy_lab.structure_benchmark` to regenerate both
surface-density comparisons.

Model 23 refits the stellar disc near the end of the bar. The density law
falls more quickly between 4.8 and 7.2 kpc, using a smooth monotonic change
to the effective disc radius. The fit balances the corrected Lian mass
profile and the living-star profile in Chiu et al. The benchmark averages
240 directions per radius and accounts for young stars in groups. It uses
living stars and remnants for Lian and living stars born above 0.1 solar
masses for Chiu. The plotted radial curves supply central estimates and
disagree around the bar end. The Portail comparison retains its original
axes, reference points and mass definition. [Lian et al. correction](https://iopscience.iop.org/article/10.3847/2041-8213/ae6e40/pdf#page=2) ·
[Chiu et al., Figure 11](https://arxiv.org/html/2612.00209v1#S4.SS3) ·
[Portail et al., Figure 21](https://arxiv.org/html/1608.07954#S9.F21)

The independent directional check uses red-clump model stars selected by
helium-burning phase and infrared magnitude. It compares mirrored sectors
with the published dust-cut and completeness-corrected profiles. The
simulation uses the reported azimuthal coverage, whose effective dust
window varies within each sector. The comparison constrains directional
contrast among those giants. [Wu et al., Figures 22 and 24](https://arxiv.org/html/2604.24456v1#S5.SS3)

Model 24 refits the outer-disc decline using the Lian and Imig present-day
total stellar mass profiles and the Chiu living-star profile. A single
slope parameter minimizes the mean squared log-density error with equal
weight per study at 9.5, 11.5 and 13.5 kpc. The interleaved radii check the
fit, and the Portail directional curves are an independent comparison with
an earlier outer-disc reconstruction. The Imig comparison converts each
published population's initial mass using the authors' age-dependent
surviving-mass prescription. [Imig et al., equations 9 and 13](https://arxiv.org/html/2507.17629v2)

### Red-clump comparison in the outer disc

Run `python3 -m prototype.galaxy_lab.outer_red_clump` for the HTML and JSON
comparison. Model 25 uses the red-clump result to make the outer decline
shallower. The fit uses counts of helium-burning giants in the survey's
published completeness window and anchors their scale at 9–10 kpc. This
checks relative counts as a function of radius, direction and height. The
main comparison uses cells with at least 60% completeness and centres
within 10 kpc of the Sun. Sensitivity checks use a tighter 8 kpc and 70%
window and a second published completeness grid. The survey window affects
the comparison code. [GaiaUnlimited paper](https://arxiv.org/html/2410.22036v3)

The included reduced reference stores catalogue counts and effective
completeness in the paper's fixed 250 pc by 10° by 250 pc cells. To rebuild
it, export VizieR table `J/A+A/701/A270/catalog` as TSV in 36 half-open
longitude slices. Name the files `catalog_000.tsv`, `catalog_010.tsv`,
and so on. Request `GLON,GLAT,Gmag,distw1,e_distw1` in that order, with
`Gmag < 17.5`, `distw1 > 0.7 kpc` and `|GLAT| ≤ 60°`. Pass the
`cylinbin/sfhier_3d.pkl` and `sfcylin_3dust_g18/sfhier_3d.pkl` grids in
that order to `python3 -m prototype.galaxy_lab.prepare_outer_red_clump`
after the catalogue directory. The preparation command uses NumPy and
checks the grid hashes before reading their numerical arrays.
[Catalogue](https://doi.org/10.26093/cds/vizier/bc-nx/lcha) ·
[Completeness grids](https://github.com/shouryakhanna/RedClumpSF_fit-demo/tree/main/rcdemo/selfuncdir)

Run `python3 -m prototype.galaxy_lab.outer_disc_experiment` for the Chiu
comparison. It fits a smooth broken radial decline beyond the solar
calibration to Chiu's living-star columns at 9.5, 11.5, and 13.5 kpc, with
the break fixed at 11 kpc. The report evaluates the interleaved radii
against Chiu, Lian, and Imig with each study's mass definition, applies the
same GaiaUnlimited survey windows to both profiles, and samples living
stars in equal-sized volumes with the generator. The trial profile is
available through the generator's `outer_disc` argument.

The gentle-bend trial uses a broader slope transition at the same break.
It fits the curve's departure from a straight line in log density, using
the same three interior radii and the plotted endpoints. It keeps the solar
calibration and the current model's density at 14.5 kpc. The report also
shows how extrapolating that fitted slope affects densities farther out.

The lower-density trial keeps the gentle slope change and fits an extra
decline with equal weight for living-star mass and mass including remnants.
Lian and Imig split the weight for total mass. The trial uses the same three
fit radii and returns smoothly to the default profile between 14.5 and
22 kpc. A separate bar-end trial relaxes the disc density dip using Portail's
two directions at 5.1 and 5.4 kpc, then checks the full-ring density at 5.5 kpc.

Run `python3 -m prototype.galaxy_lab.outer_disc_flare` to fit the diffuse
thin-disc flare with the live radial profile and warp fixed. It fits the
main survey window's training regions and evaluates reserved regions in all
three windows. The report checks height relative to the warped midplane,
sector omissions, latitude and completeness splits, and unchanged
height-integrated densities.

Run `python3 -m prototype.galaxy_lab.outer_disc_flare_review` to check the
fitted flare against Imig's heights by age and fit a warp-only diagnostic
against the near-midplane red-clump counts. The default coefficient 0.178
per kpc comes from Xiang et al. The 0.285 trial is an empirical fit to
GaiaUnlimited red-clump counts in this simulator's linear flare model. The
trial increases the error in the outer-disc age-height comparison, so the
main model retains the 0.178 coefficient.

Models 13 and 14 add disc flaring and refine the age mix by radius. The outer
thin-disc flare follows [Xiang et al. (2018), Table 3b](https://doi.org/10.3847/1538-4365/aad237).
The inward change and the thick-disc flare are conservative approximations.
The age model favours the old disc inward and the young disc outward while
preserving the mass column using the mean surviving mass of each component.
The observed age and thickness comparison uses
[Imig et al. (2025)](https://doi.org/10.3847/1538-4357/adf723), their published
age and abundance bins, and the surviving-mass correction in Equation 13.
The report compares the height enclosing half of the mass in each age bin,
and the fraction of checked stellar mass 8 billion years and older.
Rebuild it with `python3 -m prototype.galaxy_lab.vertical_benchmark`.

Model 16 uses the young-Cepheid arm fits, widths, and azimuth ranges from
[Lin et al. (2026), Table 3](https://arxiv.org/html/2609.34208v1#S3.SS3).
The report compares simulated young group positions with measured masers
from [Reid et al. (2019), Table 1](https://doi.org/10.3847/1538-4357/ab4a11),
using the same distance cuts. Those masers were assigned to arms in the
published catalogue, so they provide a check on the pattern's location.
The far-side connections are provisional. The arm modulation preserves the
mean density around each ring and tapers around the Sun. The thin-disc
midplane follows the linear Cepheid warp of
[Chen et al. (2019), Table 1](https://arxiv.org/abs/1902.00998).

A dedicated recent star-formation model supplies thin-disc objects under
30 Myr. It uses the outer radial fit from
[Elia et al. (2022), Figure 6](https://doi.org/10.3847/1538-4357/aca27d),
with a smooth inner reduction and a separate central molecular zone.
Each group shares an age and composition and can be reconstructed from
the tiles around a query. Group target masses follow a truncated power law
with slope −2 from 50 to 20,000 M☉. All stars in this age range are assigned
to compact clusters or loose associations. An association's scale radius
grows by one parsec per million years. This approximates the dispersal of
unbound groups at speeds comparable to the stellar motions measured by
[Wright et al. (2024)](https://doi.org/10.1093/mnras/stae1806).
The report compares local compact groups under 3 Myr with the nearby
embedded-cluster rate from
[Lada & Lada (2003)](https://doi.org/10.1146/annurev.astro.41.011802.094844).
CSV catalogues include the group identifier for member stars. The ID columns
identify the source tile and member, and the position columns give the location
of each star in space.
List the groups in any generated region with
`python3 -m prototype.galaxy_lab.clusters --seed 42 --center 5000 0 0 --radius 100`.

Model 17 continues the spiral ridges across parts of the disc where accurate
distances are sparse. Group generation and the diffuse disc both use the full
pattern. The report keeps the Cepheid fits as solid lines and draws the
inferred continuations as dashed lines. The far-side Scutum–Centaurus path runs
through the parallax position of the star-forming region G007.47+00.05 from
[Sanna et al. (2017)](https://doi.org/10.1126/science.aan5452). The nearby maser
comparison still uses only the fitted ridges.

Model 18 uses the approximate twofold pattern of Norma and Perseus from
[Xu et al. (2023)](https://doi.org/10.3847/1538-4357/acc45c) to infer additional
continuations in gaps. The inferred paths taper near existing ridges. The
generator removes part of the large-scale one-sided angular variation while
preserving the mean formation rate at each radius and leaving local structure.
The report measures the expected near–far split and opposite wedges in the
8–12 kpc band. The inferred continuations represent a plausible reconstruction.

Model 19 gives the diffuse thin disc its own two broad stellar arms with a
15.6° pitch, based on the K-band fit in
[Drimmel & Spergel (2001), §V.2](https://arxiv.org/html/astro-ph/0101259#S5.SS2).
Their crest starts at the ends of the bar and the contrast tapers in and out
with radius. The density has unit mean around each ring, with a small
correction for the protected 225 pc region around Sol. The overview and
individual stellar catalogues use this same density. The Cepheid and maser
ridges describe young groups and use their own formation profile.

Model 20 reduces recent group formation along the near-side Perseus lull.
The strongest part of the reduction lies at Galactic longitudes 64°–76°,
where Zhang et al. (2013) report weak CO. It tapers over the wider
50°–80° interval discussed by [Sakai et al. (2022)](https://arxiv.org/html/2111.14900)
using several tracers of recent star formation. The depth is a provisional
model choice. The mass and star-formation totals are checked separately.
The named Perseus geometry check propagates the Reid et al. parallax errors
and uses the targeted positions solely to test the corresponding ridge.

Model 21 continues far Sagittarius along the shallow-pitch fit of
[Bian et al. (2024)](https://arxiv.org/html/2405.11439#S4.T3). It approaches
Perseus and tapers near the possible junction. The precise connection remains
uncertain. Compare the old bridge, the adopted continuation, and separate
truncated tracks against the targets published by
[Lin et al. (2026)](https://arxiv.org/html/2609.34219v1#S3.SS2) with
`python3 -m prototype.galaxy_lab.bridge_benchmark`. The test uses the measured
directions with their distance uncertainties, and checks the more precise
parallaxes separately.

The independent white-dwarf check uses the 20–40 pc shell outside the original
20-pc volume. It compares model remnant masses with the corrected masses of
confirmed objects in [O'Brien et al. (2024), Table A1](https://cygnus.astro.warwick.ac.uk/phrtxn/).
The 0.649–0.899 M☉ remnant interval corresponds to birth masses of 2–4 M☉ under
the earlier Cummings relation. The report keeps that interval for the paired
comparison. The version selector uses the same 24 seeded neighbourhoods,
the same two mass ranges and the same corrected O’Brien census estimates for
every saved model version. The observational shares use objects with available
mass estimates. Under **Other white dwarf checks**, the report shows the shares
before the authors' mass correction. Between 40 and 100 pc, it compares the same remnant bands with
hydrogen-atmosphere DA white dwarfs at 6000 K or warmer and Galactic latitude
above 30° from [Kilic et al. (2025), Table 2](https://doi.org/10.3847/1538-4357/ad9bb3).
This northern-footprint check measures shares within the hot sample.

Record the current model version on the fixed benchmark with
`python3 -m prototype.galaxy_lab.remnant_benchmark`. The saved comparison
has one entry per model version and keeps earlier entries available.

At 100 pc the report also compares the mass density of living stars above
0.20 M☉ and that of white dwarfs with [Lutsenko et al. (2025), Table 1](https://doi.org/10.3847/1538-4357/adec66).
The living-star estimate includes their published correction for unresolved
companions. Both densities use the full volume of the 100-pc sphere.

The stellar denominator includes individual living stars and white dwarfs. The model
uses the [CNS5](https://doi.org/10.1051/0004-6361/202244250) absolute-G range of
8.16–16.60 for M-dwarf candidates across both volumes. CNS5 identifies the main
sequence by excluding giants and white dwarfs using colour and brightness. Its
selection can include cool stars whose evolutionary tracks tag them as pre-main
sequence. The 25-pc photometric check includes those simulated candidates too.
The 10-pc proxy compares with RECONS spectral counts. The JSON includes the
photometric count and counts restricted by the simulated evolutionary stage.
The simulated 95% range captures variation between seeds.

The first simulation produced a 25-pc white-dwarf fraction of 8.7% at seed 42,
against 5.0% for CNS5. The 40-pc comparison uses
[O'Brien et al. (2024)](https://doi.org/10.1093/mnras/stad3773) as a check beyond
the 20-pc mass calibration volume. They report 1,076 confirmed Gaia white dwarfs
and up to 1,124 including candidates, boundary cases, and known objects Gaia missed.
The 10-, 25- and 40-pc catalogues share part of the same physical volume. The regression
checks use three seeds and allow 1 percentage point for the CNS5 white-dwarf share,
5 points for the photometric M-dwarf share, 10% for the 25-pc star count and 12% for
the 40-pc possible white-dwarf count.

## Gaia photometry

The colour–magnitude plot switches between raw MIST, the original median offset,
and the metallicity correction.
The fitting subset uses nearby catalogue stars recorded as single K or M stars, with
Gaia photometry and 2MASS Kₛ uncertainty at most 0.10 mag and no flagged contamination.
Approximately one third of systems are reserved for evaluation using a stable
catalogue identifier. The fit uses four separate simulation seeds.

The near-infrared diagnostic compares MIST absolute Kₛ against the
[Mann et al. (2019) dynamical mass–Kₛ relation](https://doi.org/10.3847/1538-4357/aaf3bc)
over 0.10–0.67 M☉. The Gaia fit interpolates catalogue-minus-model median offsets in
`G − Kₛ` and `BP − RP` in half-magnitude bins of absolute Kₛ. It applies to cool
dwarfs near solar metallicity and fades at the edge of the fitted range. The fit
changes the Gaia magnitudes and keeps stellar mass, bolometric luminosity, temperature,
radius and Kₛ from the tracks. The JSON contains the holdout offsets, colour widths,
and separate dynamical Kₛ check.

The width correction uses the [Cifuentes et al. CARMENES catalogue](https://doi.org/10.1051/0004-6361/202038295).
The fit uses 30 quality-filtered APOGEE measurements beyond 20.5 pc and 16 nearby
stars matched by Karmn identifier to the Kirkpatrick training split. A quadratic
in absolute Kₛ removes the mean trend over 5.5–8.5 mag. The resulting response
is 0.84 mag/dex in BP − RP. The unused nearby APOGEE and Mann groups give 0.70
and 0.74 mag/dex. In the simulation the original response reaches about 1.85
mag/dex at absolute Kₛ = 8.25. The excess is removed near solar metallicity,
then the median Gaia offsets are refitted using the existing training split.
The slope correction tapers out over absolute Kₛ 8.5–9.5 and at the edges of the
metallicity range. Physical stellar parameters and sampled metallicities stay as generated.

At seed 42 and absolute G 12–12.5, the interquartile BP − RP width is 0.17 mag
after correction, down from 0.37 mag. The held-out catalogue width is 0.12 mag
from 27 stars in that bin, and the full plotted catalogue width is 0.15 mag.
The remaining spread varies with brightness, with a larger discrepancy beyond G = 13.

### Faint tail and metal-poor dwarfs

The stellar model blends the solar [Baraffe BHAC15 grid](https://perso.ens-lyon.fr/isabelle.baraffe/BHAC15dir/)
into MIST over 0.10–0.13 M☉. The brown-dwarf branch uses BHAC15 for warm
objects within its coverage and [Sonora Bobcat](https://doi.org/10.5281/zenodo.5063476)
for cooler objects. It uses the solar Sonora evolution table and 2MASS Kₛ photometry.
It selects the age and mass first, so it does not assign an old low-mass brown dwarf
the brightness of the least massive star still covered by BHAC15.

The faint Gaia median locus uses Kirkpatrick training stars with uncontaminated
Kₛ photometry. For plots the mock catalogue uses the measured fraction with all
Gaia bands and the measured colour residual width by Kₛ bin. This models the scatter
and missing colours of the sample approximately. It does not propagate detailed
Gaia passband uncertainties into galaxy physics. Brown dwarfs outside the empirical
or modelled Gaia range retain infrared properties.

The metal-poor locus uses [Hejazi et al. (2020)](https://doi.org/10.3847/1538-3881/ab563c)
Tables 3, 4 and 8. The fit uses 68 quality-filtered objects outside 20 pc, with
43 in the separate validation split. Median absolute errors are 0.09 mag in (G-K_s)
and 0.10 mag in BP − RP. The high-proper-motion sample constrains the
locus. Local abundances use the simulation's existing density model and are checked
with the 20-pc catalogue. The fit uses spectroscopic [M/H] with model [Fe/H] as a
proxy. It blends into the previous calibration at higher metallicity and tapers
outside the sampled Kₛ interval.

The faintest old, near-solar late dwarfs now receive 65% of the difference between
the 5-Gyr BHAC15 Kₛ track and the [Mann et al. dynamical relation](https://doi.org/10.3847/1538-4357/aaf3bc).
The adjustment fades outside the ~0.075–0.10 M☉ interval, before 3 Gyr and
away from near-solar metallicity. Just below the hydrogen-burning limit it blends
out as brown dwarfs cool. The empirical Gaia relation uses the corrected Kₛ.
Cool brown dwarfs with Kₛ between 12.75 and 13.25 also receive G-band estimates
using the last measured G − Kₛ offset, with BP − RP unavailable in that interval.

The mock Gaia view samples the fraction of individual entries with complete
G, BP and RP in the Kirkpatrick training split. The rates use broad bins in the
catalogue's adopted mass from 0.075 to 0.67 M☉. Some masses for unresolved
components are estimates. The model uses these rates as a proxy for photometry
availability. The individual simulated objects view shows generated colours
wherever the model provides both passbands. The JSON records the annotated
red-box bins and cyan-wing strips for both views and the previous model.

### Catalogue brightness diagnostic

The luminosity audit averages eight simulated volumes per report and compares
individual simulated objects with published magnitudes in [CNS5](https://dc.g-vo.org/tableinfo/cns5.main)
and [Kirkpatrick Table 4](https://exoplanetarchive.ipac.caltech.edu/docs/20pcCensus.html).
The Gaia comparison uses CNS5 resulting G magnitudes, including deblended values,
and the CNS5 white-dwarf cut. The Kₛ count uses that cut in CNS5 when colour is
available. In Kirkpatrick it requires one component per row, positive Kₛ error
at most 0.10 mag, no contamination flag and no white-dwarf classification.
The earlier IR counts used a colour-fitting sample that also required a spectral type.

At Kₛ 8.5–9.5 within 20 pc, there are 249 CNS5 entries with Kₛ and 226 Kirkpatrick
entries with usable Kₛ. The standard run averages about 314 generated objects.
Kirkpatrick also lists 165 individual components with estimated masses of 0.10–0.15 M☉
without usable Kₛ, including 117 whose adopted-mass note points to the catalogue
notes. This adjacent mass band diagnoses missing photometry. Those entries have
no measured assignment to the Kₛ bin. Use the mass comparison above to assess
the number of individual objects, and the brightness comparison to identify
differences in the measured magnitude distribution.

## Data provenance

`data/sources.json` pins the URLs and SHA-256 of the source inputs used in this run.
The observational diagram uses columns from [Kirkpatrick et al. Table 4](https://exoplanetarchive.ipac.caltech.edu/docs/20pcCensus.html).
The data preparation command takes the source MIST UBVRIplus archive and Table 4 CSV.
It downloads the Montréal cooling tables and produces the reduced data with deterministic
compression. MIST phase boundaries are kept, with interior knots reduced subject to
per-column interpolation tolerances at the original knots.
The metallicity sample uses the pinned Cifuentes author table at revision
`9c3badabaebab95f42cb27e99206af1fa4e36acc` with source SHA-256
`3d4160d5f7efc8f4fa2ba9096de30967fa4b6fbea5f27316e5d625bd4cf6e696`.

```sh
python3 -m prototype.galaxy_lab.prepare_data path/to/mist.txz path/to/kirkpatrick.csv
python3 -m prototype.galaxy_lab.metallicity_sample path/to/kirkpatrick.csv
python3 -m prototype.galaxy_lab.calibrate_gaia
```

To rebuild the cool-dwarf extension, use NumPy for offline data preparation and
pass the two BHAC15 isochrone tables, the Kirkpatrick CSV, Hejazi Tables 3, 4 and 8,
and the Sonora Bobcat evolution and photometry archive. Runtime generation still
uses the Python standard library.

```sh
python3 -m prototype.galaxy_lab.prepare_extensions BHAC15_iso.2mass BHAC15_iso.GAIA \
  kirkpatrick.csv ajab563ct3_mrt.txt ajab563ct4_mrt.txt ajab563ct8_mrt.txt \
  evolution_and_photometery.tar.gz
```

Rebuild the luminosity reference with Kirkpatrick Tables 4 and 18 and a
[CNS5 TAP](https://dc.g-vo.org/tap) CSV export of the following ADQL query.

```sql
SELECT cns5_id, n_components, component_id, parallax, parallax_error,
       g_mag_resulting, g_rp_resulting, k_mag, k_mag_error, w1_mag
FROM cns5.main
```

```sh
python3 -m prototype.galaxy_lab.prepare_luminosity cns5-luminosity.csv kirkpatrick.csv apjsad24e2t18_mrt.txt
```

The larger-region reference uses
[O'Brien et al.'s Table A1 CSV](https://cygnus.astro.warwick.ac.uk/phrtxn/TableA1_full_sample.csv).

```sh
python3 -m prototype.galaxy_lab.prepare_expansion TableA1_full_sample.csv
```

Pass `--kilic apjad9bb3t2_mrt.txt kilic-gaia-astrometry.csv` to rebuild the
hot comparison. The astrometry CSV uses `source_id,parallax,ra,dec` from
[Gaia DR3](https://dc.g-vo.org/tableinfo/gaia.dr3lite) for the qualifying DA
source IDs from Table 2.

## Godot navigation map

From the project root, launch the map with `godot --path prototype/galaxy_map`.
The map opens on the generated stars within 10 pc of Sol. Click a star or
young group to inspect its properties. Filter by stellar type, compact cluster,
or association. Double-click an object to centre the view at the current zoom.
Double-click empty space or choose **Inspect focus** to query a 2–20 pc sphere.
The type table counts all generated objects in that sphere.
In dense volumes the chart and list show up to 400 of the nearest objects per
stellar type. Shrink the radius for a closer look.

Use **WASD** to move the focus in the Galactic plane, **Q** to lower it, and
**E** to raise it. The range grid follows the focus and adapts to zoom. Hold
Shift to move more slowly. Right-drag to orbit, middle-drag to pan, and use the
wheel to zoom about the focus. Ctrl-wheel zooms about the pointer. Choose
**Inspect focus** to generate a catalogue around the moving grid centre.
Concentric range rings sit in the Galactic X/Y plane at the reference height
and flatten to a line when viewed edge-on. Select an object to see a point on
the plane at its direct 3D distance and a constant-radius arc to the object.
The Navigate panel also shows lateral and signed vertical distances.
The camera tilts from directly above the map through edge-on to directly below
it, spanning 180 degrees on the viewing sphere. It can orbit all the way
around horizontally.

The camera menu includes **Face-on** and **Edge-on** presets. **Fit galaxy**
returns to the overview, which combines a sampled 3D stellar density and individually
selectable young groups of at least 1,300 M☉ in target birth mass. The local
catalogue draws each generated object's full position. Pass `-- --overview`
after the Godot command to open directly at galaxy scale.

The **Nebulae** filter shows generated hydrogen emission regions. The generator
places each region at the centre of its hot young stars, weighted by their
ionizing output. A simplified gas-density and expansion model gives each
region its radius, up to 30 pc. Local inspection reproduces the same regions
and reports their source group. This covers emission complexes around young
groups of at least 350 M☉ and ages below 8 Myr. The model's count is a procedural
estimate. [WISE Galactic H II region catalogue](https://arxiv.org/abs/1312.6202)

At overview scale, a selection looks up its 2 kpc cube in a 3D octree. The panel
reports estimated total stellar luminosity across all wavelengths, in solar
units. Each cube indexes up to eight bright stars drawn from real generated
stars in sampled diffuse cells and scanned young groups. At local scale the
panel sums the luminosity of every object in the sphere and **Bright stars**
shows its eight brightest generated stars. These are intrinsic luminosities
before dust attenuation.

Model 22 extends the inferred outer Scutum–Centaurus path to the dust echo
identified by [Vaia et al. (2026)](https://arxiv.org/html/2604.24617#S4.SS4).
It keeps the far-side [Sanna et al. parallax](https://arxiv.org/abs/1710.06489)
as an anchor and uses the [Sakai et al. kinematic distance](https://arxiv.org/abs/2211.12534)
as an independent check. The model uses the echo's planar position. Its height
and width describe dust along one line of sight. The arm's path between the
landmarks and its young-star density are inferred.

The overview samples each column in proportion to its modeled stellar counts.
The halo's column is integrated over the displayed heights of ±15 kpc. Above
and below the Galactic disc, the stellar halo is diffuse. Its total stellar
mass is approximately two to three percent of the Milky Way's stellar mass.
[Deason et al. (2019)](https://doi.org/10.1093/mnras/stz2793) ·
[Licquia & Newman (2015)](https://doi.org/10.1088/0004-637X/806/1/96)

Use **Navigate** to enter Galactic X, Y, and an optional Z in kiloparsecs. A
blank Z uses the warped disc midplane. Select an object and choose **Use as
start** to centre the grid on it, then select another object and choose
**Set next stop**. Both actions switch the measurement reference to the journey
start. Use the measurement menu to switch between that star and the grid centre.
**Saved builds** reads the flagship
save in this workspace and shows placed block counts and saved build modes.
Legacy system 1 is Sol. Builds with other or missing system addresses have no
assigned position in the procedural galaxy map.

**Planetary systems (Phase 4e).** After a local catalogue loads, the map surveys
the same sphere for planets: how many systems have planets, belts and a world in
the habitable zone, and how many rogue planets drift between the stars. The
**Planetary systems** layer shows the nearest 400 systems with planets, and
**Rogue planets** the nearest 400 rogues. Select any star, companion or bright
star and press **Open system** for a top-down view of its stars, planets,
belts, habitable zone and snow line on a log distance scale, with planets moving
on their orbits. Click a body for its card (moons, rings, air, water,
temperatures, day length); the **System** tab also holds the history log. In a
binary or triple, the orbit-centre menu switches between each star and each
pair. Orbit orientations and positions along orbits are for display only.
**Back to galaxy** (or Escape) returns to the unchanged map. Both the map and
the postcards report build systems with `system_view.system_record`.

The Godot project calls Python 3 when it loads a local catalogue. Regenerate
its overview seed data with `python3 -m prototype.galaxy_lab.navigation --seed 42`.
Run the scripted navigation and inspection checks from the project root.

```sh
godot --headless --path prototype/galaxy_map --script res://navigation_check.gd
godot --headless --path prototype/galaxy_map --script res://inspection_check.gd
godot --headless --path prototype/galaxy_map --script res://orbit_check.gd
godot --headless --path prototype/galaxy_map --script res://system_check.gd
python3 -m prototype.galaxy_lab.system_view survey --centre 8178 0 --height 20 --radius 10
python3 -m prototype.galaxy_lab.system_view record --system-id 509:-1:0:0:302 --pc 8156.415522 -3.031944 15.193068
python3 -m prototype.galaxy_lab.inspection --centre 8178 0 --height 20 --radius 10
python3 -m prototype.galaxy_lab.sectors --point 8178 0 20 --radius 2000
python3 -m prototype.galaxy_lab.scutum_benchmark
```

## Flight (Phase 6, Rust)

The flight simulation lives in the Cargo workspace (`crates/`): `gx_core` (units, keys shared with
Python, streams, cells), `gx_field` (Kepler orbits and gravity), `gx_sim` (ships, drives, ticks,
recordings), `gx_cli` (the headless pilot) and `gx_gd` (the Godot extension used by
`prototype/flight`). Run `just check` for every Rust and Godot check.

```sh
cargo run --release -p gx_cli -- help     # scenarios, ships, commands and an example departure
cargo run --release -p gx_cli -- play     # JSON lines on stdin/stdout
cargo build -p gx_gd && godot --path prototype/flight -- --scenario earth-departure --ship reference
just flight inner-system capital              # the same, release build
just map                                      # galaxy map; System view → "Fly here"
just field-maps                               # reports/field-maps.html
cargo run --release -p gx_stats -- map pack --seed 42 --system-id ID --pc X Y Z --write pack.json
```
