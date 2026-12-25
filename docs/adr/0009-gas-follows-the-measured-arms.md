# The gas follows the Milky Way's measured spiral arms, the old stars do not

Molecular clouds, the arms' warm ionised gas, dust lanes and cosmic-ray sources follow the same gas arms: the seven arm pieces measured in the Milky Way, joined by *inferred* continuations where nothing is measured. Young groups, H II regions, supernova remnants and pillars follow through the clouds and have no arm term of their own. Old stars keep their two broad arms.

Issue #37 had the gas reuse the stars' two-armed spiral, and until Model 34 it did. The evidence is against it. Two broad arms dominate the old stars, while dust, H II regions and masers trace about four plus the Local Arm (Drimmel & Spergel 2001; Reid et al. 2019). With gas on the stars' arms, young groups in Model 34 did not crowd onto the measured arms at all (contrast 1.00).

## The map

- **Measured:** Lin et al. 2026, Table 3 (`morphology::ARMS`): Norma, Perseus, Centaurus, Sagittarius, Carina, Local and Outer.
- **Inferred:** the continuations of Models 17, 18 and 21, and fainter counterparts of Norma and Perseus opposite the centre, where no ridge is near. They are labelled as inferred in the code and drawn apart from the measured arms on maps.
- **Widths:** for all but the ionised gas, a Gaussian: on the measured arms the published 170 to 690 pc, the scatter of the young stars about each fitted line. The inferred pieces' are chosen, not measured: 380 to 690 pc for the continuations, and 1.35 times the original's, up to 850 pc, for the counterparts. SEDIGISM's clouds have half their number within 290 pc of an arm, a Gaussian of 430 pc, which agrees.
- **Strength:** one number, set before any check was looked at. The half of each ring nearest the arms holds 1.5 times the molecular gas of the other half over 5 to 12 kpc, after Colombo et al. 2022, who find about 1.5 for the mass in arms over that between them, on nearly equal areas. They give no error; the ± 0.5 of the scorecard's range and the 5 to 12 kpc are this project's own choice, where their area is nominally 3 to 15 kpc within SEDIGISM's longitudes (−60° < l < 18°). Clouds are then 2.70 times as dense on a ridge as far from every arm.
- **Where arms meet:** their profiles overlap smoothly, one minus the product of each arm's gap. Letting the nearest arm win would crease the map between arms, which costs the averaging more.
- **Mean:** 1 around every ring, exactly, so radial profiles do not change and total masses do not change on average. The map is a table with four continuous derivatives, a function of position alone, so averages of it nest (ADR 0004). Catalogued clouds near Sol are untouched (ADR 0002).

## Warm ionised gas

It lies on the same lines, but its amounts, widths and profile are those of Yao, Manchester & Wang 2017 (YMW16), Table 2. Their pulsars measure this gas, where the map's widths come from young stars.

- **Widths:** 300 pc, and 500 pc for Perseus and Centaurus (Crux–Scutum), as sech². There is nothing between arms, as in their model.
- **Local Arm:** their 0.0057 cm⁻³ and 300 pc, against 0.10 to 0.14 cm⁻³ in the major arms. Clouds keep a full Local Arm.
- **Major arms:** only the ring mean is YMW16's. Their gas is spread along this map's lines, so the density on a ridge is not theirs.
- **No fade around Sol.** Until this decision the arms' ionised gas faded out within 1.5 kpc of Sol. That only hid a Local Arm at a major arm's strength and the gas a floor put between arms. With both gone there is nothing to hide, so the fade is removed. The dust lanes keep theirs: near Sol the catalogued clouds and the measured extinction already hold that dust.

**This was decided after the scorecard had been seen.** The first version of Model 35 gave the Local Arm a major arm's share and the gaps a twentieth of a ridge, and gas beside Sol came out at 0.020 cm⁻³, above the measured 0.011 to 0.015. The values above are YMW16's, not fitted to that row, which is now 0.013.

What the choice of widths and gaps does, at seed 42 with the Local Arm as above:

| Widths | Gap as a share of a ridge | Beside Sol (cm⁻³) | `turb_warm_ionised_em_mean` | `lines_sky_em_sinb_log_mean` | 23 GHz, inner plane (µK) |
|---|---|---|---|---|---|
| YMW16 (used) | 0 | 0.0132 | 0.375 | 0.381 | 16,777 |
| YMW16 | 0.05 | 0.0200 | 0.520 | 0.457 | 16,776 |
| YMW16 | 0.10 | 0.0255 | 0.627 | 0.502 | 16,775 |
| the map's | 0 | 0.0185 | 0.526 | 0.465 | 16,783 |
| the map's | 0.05 | 0.0226 | 0.602 | 0.498 | 16,782 |
| the map's | 0.10 | 0.0262 | 0.667 | 0.523 | 16,782 |

The two emission measures depend on both choices, by up to 1.8 times. The 23 GHz row depends on neither: its rise since Model 34 is the draw of H II regions near Sol, whose flux toward the inner plane is the same in both models over 20 galaxies.

## What is uncertain

- **How many arms there are.** Xu et al. 2023 and Lin et al. 2026 argue for two main inner arms, Norma and Perseus, that extend into several outer ones; Reid et al. 2019 for four. Lin et al.'s Cepheids do not decide it. The map takes the measured pieces and imposes no count.
- **The far side.** Beyond the centre almost everything is inferred, and how the pieces join is a guess.
- **Age.** The map traces Cepheids 20 to 60 Myr old. Lin et al. find them 0.1 to 0.2 kpc from the masers' arms, less than an arm's width.
- **The contrast.** Colombo et al.'s ratio depends on which arms are assumed (1.4 on Reid et al.'s). Our measure is mass per area, for which their Table 2 gives 1.7, though their text rounds both to 1.5. It is not clearly the better number: they count all of an arm's clouds but only the area that holds half of them, and the 51 kpc² they give between arms does not follow from their own formula, which gives 73. A ratio of 1.7 would need ridges 4.2 times as dense as the gaps instead of 2.7.
- **The outer ionised ridges.** YMW16's ring mean is that of four arms, and beyond 13 kpc this map has fewer, so their crests are too dense: up to 0.18 cm⁻³ at 15 kpc, where one of YMW16's arms has 0.05 to 0.06.

## Checking it

Rows that ask whether clouds and young groups lie on this map are circular: they show that the draw keeps the arms, not that the arms are right. The independent check is the longitudes where arms are seen end on in gas (Hou & Han 2015, Table 1). Lin et al. fitted only Cepheid positions and state that tangents were not an input. The dependence that remains is Centaurus: their first assignment of stars to arms came from Xu et al. 2023, who placed that arm by its tangent.

Hou & Han list two peaks for Centaurus, so it has two rows. Each peak is looked for between the halfway points to the neighbouring published tangents, and beyond the outermost, as far out as on its other side. The clouds are compared with the same clouds spread evenly around their rings.

| Tangent | Gas tracers | Line seen end on | Gas, before clouds are drawn | Clouds, Model 35 | Clouds, Model 34 |
|---|---|---|---|---|---|
| Scutum | 30.5–30.8° | 32.2° (Norma) | 32.4° | 31.4 ± 0.2° | 36.4° |
| Sagittarius | 49.2–50.8° | 49.4° | 49.6° | 54.1 ± 9.6° | 57.9° |
| Carina | 282.0–284.5° | 285.3° | 276.9° | 278.9 ± 10.0° | 286.1° |
| Centaurus, 306° | 304.3–305.8° | 305.0° (Norma) | 306.4° | 306.9 ± 4.3° | 303.4° |
| Centaurus, 311° | 309.1–312.2° | 317.1° | no peak | 317.9 ± 14.2° | 308.9° |
| Norma | 327.2–329.3° | 329.5° (Perseus) | 329.4° | 324.4 ± 11.4° | no peak |

**The lines agree; the clouds confirm nothing.** Five of the six lines lie within 1.5° of the tracers' median. The sixth is Centaurus at 317.1°, 6° from the published 311.2°; Lin et al. themselves discuss 316°. The peak at 306° is the Norma line's: without that line the gas has none there. An earlier version of this check used one Centaurus row, 304.3° to 312.2°, which passed because of Norma.

The smooth gas is inside one range of six (Sagittarius) and the drawn clouds none. Norma misses by 0.1°, less than the 0.25° bins. Model 34's smooth gas is inside none and has no peak for Sagittarius, Centaurus at 311° or Norma, but its peaks at 276.9° and 306.6° are where Model 35's are, so those two say nothing about the arms. In 20 galaxies a few giant clouds still move most peaks by 4° to 14°. All six misses are pending, not tuned.

**Carina** is a limit of the measurement. At l < 291° the cut in velocity lets in gas beside Sol, and that sets the peak at 276.9°; without the gas within 1.5 kpc it is at 289°, from the Carina line.

**The windows** matter for the two Centaurus rows and Norma, which share edges. Moved by 3°, an edge between them can take in the neighbour's peak or cut off its own: the clouds' 306.9° becomes 302.4°, 317.9° becomes 306.9° or 310.9° (which would pass), and 324.4° becomes 317.9°. Scutum, Sagittarius and Carina do not move.

Only longitudes are quoted, so ADR 0003 is unaffected.

## Considered Options

- **Keep the gas on the stars' two arms, with more contrast**: rejected. It lowers the contrast on the measured arms, because the arms are elsewhere.
- **Four ideal log-spiral arms** (Reid et al. 2019's scheme): rejected. It would impose symmetry that the measurements do not show.
- **Only the measured arms**: rejected. The far side would have no arms, and a ring's gas would crowd onto the Sun's side.
- **Arms in atomic gas**: not done. The published contrast, about 3 beyond the solar circle (Levine, Blitz & Heiles 2006), is on four arms of another shape, with 20–25° pitch, and nothing is published for the inner Galaxy. The dust lanes stay a modulation of dust per hydrogen until a contrast on these arms exists.
- **Moving the magnetic field onto these arms**: rejected. Unger & Farrar 2023's field is fitted as a whole, and magnetic arms need not lie on gas arms.
- **Scoring against H II regions**: not used. Most distances in the WISE catalogue are kinematic, with a near–far ambiguity where the arms matter, and masers shaped the arms that Lin et al. started from.

## Consequences

Every cloud, young group, nebula and remnant moved in Model 35; field stars did not (`reports/arms/` maps both models, for one galaxy and, against the average at each radius, for 20). Averages over cubes of 3 kpc and more cost about three times as much as before, because the arms are narrower than the two-armed wave. Three sizes miss their time budgets: 12.8 kpc (2.0 s of CPU against 1.5), 102 kpc (0.69 against 0.5) and 205 kpc (0.72 against 0.5). Only the scorecard asks for those.
