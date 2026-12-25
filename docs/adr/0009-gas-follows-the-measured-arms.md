# The gas follows the Milky Way's measured spiral arms, the old stars do not

Molecular clouds, the arms' warm ionised gas, dust lanes and cosmic-ray sources follow the same gas arms: the seven arm pieces measured in the Milky Way, joined by *inferred* continuations where nothing is measured. Young groups, H II regions, supernova remnants and pillars follow through the clouds and have no arm term of their own. Old stars keep their two broad arms.

Issue #37 had the gas reuse the stars' two-armed spiral, and until Model 34 it did. The evidence is against it. Two broad arms dominate the old stars, while dust, H II regions and masers trace about four plus the Local Arm (Drimmel & Spergel 2001; Reid et al. 2019). With gas on the stars' arms, young groups in Model 34 did not crowd onto the measured arms at all (contrast 1.00).

## The map

- **Measured:** Lin et al. 2026, Table 3 (`morphology::ARMS`): Norma, Perseus, Centaurus, Sagittarius, Carina, Local and Outer.
- **Inferred:** the continuations of Models 17, 18 and 21, and fainter counterparts of Norma and Perseus opposite the centre, where no ridge is near. They are labelled as inferred in the code and drawn apart from the measured arms on maps.
- **Widths:** for all but the ionised gas, the published ones, 170 to 690 pc, the scatter of the young stars about each fitted line, taken as a Gaussian. SEDIGISM's clouds have half their number within 290 pc of an arm, a Gaussian of 430 pc, which agrees.
- **Strength:** one number, set before any check was looked at. The half of each ring nearest the arms holds 1.5 times the molecular gas of the other half over 5 to 12 kpc, Colombo et al. 2022's 1.5 ± 0.5, whose arms and gaps cover nearly equal areas. Clouds are then 2.70 times as dense on a ridge as far from every arm.
- **Where arms meet:** their profiles overlap smoothly, one minus the product of each arm's gap. Letting the nearest arm win would crease the map between arms, which costs the averaging more.
- **Mean:** 1 around every ring, exactly, so radial profiles do not change and total masses do not change on average. The map is a table with four continuous derivatives, a function of position alone, so averages of it nest (ADR 0004). Catalogued clouds near Sol are untouched (ADR 0002).

## Warm ionised gas

It lies on the same lines, but its amounts, widths and profile are those of Yao, Manchester & Wang 2017 (YMW16), Table 2. Their pulsars measure this gas, where the map's widths come from young stars.

- **Widths:** 300 pc, and 500 pc for Perseus and Centaurus (Crux–Scutum), as sech². There is nothing between arms, as in their model.
- **Local Arm:** their 0.0057 cm⁻³ and 300 pc, against 0.10 to 0.14 cm⁻³ in the major arms. Clouds keep a full Local Arm.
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
- **The contrast.** Colombo et al.'s ratio depends on which arms are assumed (1.4 on Reid et al.'s) and is measured in the inner Galaxy only.

## Checking it

Rows that ask whether clouds and young groups lie on this map are circular: they show that the draw keeps the arms, not that the arms are right. The independent check is the longitudes where arms are seen end on in gas (Hou & Han 2015, Table 1). Lin et al. fitted only Cepheid positions and state that tangents were not an input. The dependence that remains is Centaurus: their first assignment of stars to arms came from Xu et al. 2023, who placed that arm by its tangent.

| Arm | Gas tracers | Map's own lines | Gas, before clouds are drawn | Clouds, Model 35 | Clouds, Model 34 |
|---|---|---|---|---|---|
| Scutum | 30.5–30.8° | 32.2° (Norma) | 32.6° | 31.4 ± 0.4° | 36.4° |
| Sagittarius | 49.2–50.8° | 49.4° | 49.6° | 54.1 ± 8.0° | 57.9° |
| Carina | 282.0–284.5° | 285.3° | 276.6° | 278.9 ± 10.4° | 286.4° |
| Centaurus | 304.3–312.2° | 317.1° | 303.4° | 307.1 ± 7.9° | 303.4° |
| Norma | 327.2–329.3° | 329.5° (Perseus) | 329.1° | no peak | 319.9° |

The result is mixed. The map's lines lie within 1.6° of the tracers' median except Centaurus, 6° off. The smooth gas has two of five tangents inside the tracers' range and the drawn clouds one. Model 34's smooth gas had none, and no peak at all for Sagittarius and Norma; its Carina and Centaurus peaks were where Model 35's are, so those two say nothing about the arms. In 20 galaxies a few giant clouds still move a peak by about 8°, so Centaurus is inside partly by luck, and the drawn rows barely tell Model 35 from Model 34. The four misses are pending, not tuned.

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
