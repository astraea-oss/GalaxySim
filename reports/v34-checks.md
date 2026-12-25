# v34 checks: star formation against the Milky Way (#65)

Model 35 answers the question of the clouds' arms: `docs/adr/0009-gas-follows-the-measured-arms.md`.

For the owner's sign-off; nothing here is signed off yet. Model version 34, measured again at `24ff4fc`
with the dust resolved (`29b6cc6`) and the Phase 2b review's fixes; "#65" is the first measurement, at `ca7b4fa`,
and v33 is `68ed660`. Nothing was retuned and the arm fallback was not used. The review put back published
ranges that had been widened; nothing was widened.

## ADR 0006's rule is not met: the owner decides

ADR 0006 says rows inside their range must stay inside and rows outside must not move further out. Neither
step since v33 meets it. The ADR has not been changed.

- **v34 itself (#65).** Of the 228 rows it moved, 5 left their range and 29 that were outside moved further
  out.
- **The dust fix.** Drawing the sky's dust at full resolution moved 70 rows. 2 left their range
  (`sky_longitude_000`, `sky_longitude_330`) and 4 moved further out (`sky_longitude_030`,
  `sky_brightest_l`, `scattering_h_alpha_share`, `lines_warm_ionised_n_ii_rise_1kpc`); `sky_coalsack` and
  `sky_ophiuchus_split` came inside. The old, coarser dust hid that the inner plane is too bright.
- **The review's fixes.** Of the 268 rows they moved, 2 left their range (`lines_hii_o_iii_h_alpha`, `sky_faintest_l`), 22 moved further
  out and 8 came inside, by today's ranges.
- **Altogether since v33**, 8 rows left their range and 24 that were outside are further out (tables below).

## Results

| Criterion | Result |
|---|---|
| Elia profile moves from input to check | **Done, two of its three rows miss.** Nothing reads the profile as an input any more, but the check is partly circular (below) |
| Total star formation rate | **Met.** 2.39 M☉/yr, range 1.46 to 2.7; 2.05 to 2.64 over 20 galaxies, all inside |
| Young-star arm contrast | **Met on the model's own arms** (1.34, range 1.06 to 4.08), **not on the Milky Way's measured arms** (1.00: none) |
| Bar-end share, W43 | **Partly met.** Far end 1.34 (1.28 to 2.48) inside; near end 2.04 (0.88 to 1.78) outside; a W43-like complex 0.0109 M☉/yr (0.01 to 0.1), only just inside |
| Cepheid warp at 15 kpc | **Met.** 0.92 kpc, range 0.85 ± 15% |
| Moved rows no worse than in v33 | **Not met** (above). 8 of 254 moved rows left their range and 24 that were outside moved further out |

## Decision for the owner: the clouds' arms are in the wrong place

v33 put young groups on the spiral arms measured in the Milky Way. In v34 they follow the clouds, and the
clouds are seeded on a different spiral: two broad stellar arms from a K-band fit (Drimmel & Spergel
2001), which start at the bar's ends by construction. Two causes were possible, a contrast that is too weak
or arms in the wrong place. It is the second.

| Test, 5 to 12 kpc | Model's own arms | Milky Way's measured arms |
|---|---|---|
| v34, 20 galaxies pooled | 1.34 ± 0.07 | 1.00 ± 0.09 |
| Same groups at random azimuths (no arms) | 1.00 | 1.01 |
| Expected from the gas, clouds' arm amplitude 0.31 (arms hold 1.5 times the gas between them) | 1.40 | 0.92 |
| Expected at 0.52 (2.0 times, top of the published range) | 1.70 | 0.87 |

- **The fallback would not help.** Stronger cloud arms lower the contrast on the measured arms.
- **It is not a turned or mirrored pattern.** Turning the model's arms by any angle, in steps of 10°, raises
  the contrast on the measured arms to at most 1.13, which is its value unturned (whole disc, mask one arm
  width either side).
- **Two arms cannot match the measured ones.** 1 is on a model arm's crest, −1 midway between arms: Norma
  +0.94, Outer +0.61, Perseus +0.27, Carina +0.03, Centaurus −0.49, Sagittarius −0.63, Local −0.98. On the
  Sun's azimuth the model's crests are at 5.7 and 13.7 kpc; measured Perseus is at 9.8.
- **It is a design choice, not a slip.** #37 has the gas use "the existing single set of arms", and the
  clouds have used the stellar arms since #44. So it is reported here and not changed.
- **It may explain other rows.** The Local arm falls between the model's arms, so gas near Sol is seeded below
  its ring's average. That likely adds to the shortage of young groups near Sol behind the infrared and
  ultraviolet rows below; this was not isolated.

A fix would seed clouds on the measured arms. That moves every cloud, young group, nebula and medium
golden, and raises whether dust lanes, atomic gas and the magnetic field should follow, so it needs its own
ticket and model version.

## The new rows

Each row pools 20 galaxies (seeds 42 to 61). "Expected" is the same measurement on the rate the gas gives
before any cloud is drawn, so it has no chance in it.

| Row | Range | Expected | Pooled | Seed 42 | Lowest to highest seed | Seeds inside |
|---|---|---|---|---|---|---|
| `star_formation_rate` | 1.46 to 2.7 | 2.3960 | 2.3872 ± 0.0347 | 2.5000 | 2.0519 to 2.6391 | 20 of 20 |
| `star_formation_profile_slope` | -0.29 to -0.27 | -0.2873 | -0.2920 ± 0.0042 **miss** | -0.3047 | -0.3582 to -0.2650 | 4 of 20 |
| `star_formation_profile_intercept` | -0.46 to -0.14 | -0.2667 | -0.2448 ± 0.0339 | -0.1293 | -0.5148 to 0.2933 | 7 of 20 |
| `star_formation_inside_solar_circle` | 0.79 to 0.89 | 0.9050 | 0.9075 ± 0.0020 **miss** | 0.9043 | 0.8804 to 0.9239 | 1 of 20 |
| `molecular_arm_mask_contrast` | 1.26 to 4.41 | 1.3997 | 1.3235 ± 0.0400 | 1.2078 | 1.0130 to 1.6036 | 6 of 20 |
| `young_star_arm_contrast` | 1.06 to 4.08 | 1.3997 | 1.3391 ± 0.0685 | 1.2023 | 0.9632 to 1.6203 | 17 of 20 |
| `young_star_ridge_contrast` | 1.06 to 4.08 | 0.9174 | 0.9963 ± 0.0874 **miss** | 1.1089 | 0.8292 to 2.0613 | 14 of 20 |
| `bar_end_formation_near` | 0.88 to 1.78 | 1.8530 | 2.0439 ± 0.3321 **miss** | 2.2249 | 0.2060 to 4.8267 | 8 of 20 |
| `bar_end_formation_far` | 1.28 to 2.48 | 1.3727 | 1.3437 ± 0.1960 | 0.4370 | 0.2404 to 2.9474 | 8 of 20 |
| `bar_end_complex_formation_rate` | 0.01 to 0.1 | – | 0.0109 ± 0.0017 | 0.0200 | 0.0019 to 0.0262 | 9 of 20 |
| `cepheid_warp_15kpc` | 0.7225 to 0.9775 | – | 0.9239 ± 0.0152 | 0.8760 | 0.8526 to 1.0574 | 17 of 20 |

One galaxy often misses where the pooled value passes, seed 42 included: its far bar end is at 0.44.
`molecular_arm_mask_contrast` came with the review. It asks the same of the clouds themselves, and unlike
`molecular_arm_contrast` its range leaves out a galaxy without arms.

### What each row measures, and against what

- **Total rate.** Mass of all young groups over the 29 Myr they formed in. Licquia & Newman 2015 (1.65 ±
  0.19) and Elia et al. 2022 (2.0 ± 0.7). It is above Licquia & Newman's own error.
- **Profile.** Elia et al. 2022, eq. 2 and Fig. 6: rings 0.5 kpc wide, fitted from 5 to 16 kpc. Their
  tracer is protostellar clumps, so only groups younger than 3 Myr count. **Partly circular:** #64's
  depletion time is measured gas over this same fit, so beyond 5 kpc the rows check that clouds and groups
  hand the profile down, not that the gas predicts it.
  - *Slope*: misses by 0.0020, half its own error; the expected slope is inside.
  - *Share inside the solar circle*: a real miss, 91% against 84%. 17% of stars form inside 3 kpc against
    Elia's 7%. Their survey misses sources there, and our depletion time is held constant inside 5 kpc,
    where neither fit reaches. Elia give no error on 84%; ±5% is our research note's tolerance.
- **Arm contrast.** Querejeta et al. 2024 (PHANGS), §2.7: rings of 500 pc, rate per area inside
  log-spiral masks over that of the rest of the ring, median over rings. Their rates come from Hα, so
  groups younger than 10 Myr. Masks are 1.5 kpc wide (theirs 1 to 2).
  - *No such number is published for the Milky Way.* Elia et al. see arms in star formation but give no
    ratio. The range is the quartiles for spirals that are not grand design (median 2.00), because Colombo
    et al. 2022 class the Milky Way as flocculent. Against grand-design spirals (1.53 to 6.30) the model's
    1.34 would fail.
  - *Pooling was added after a first measurement* (numbers from #65). Per galaxy, as the source does it, the two rows average
    1.18 and 1.18, both inside. But a galaxy without arms then gives 0.97 and 1.05, so the second pass meant
    nothing. Pooling brings the no-arms case to 1 and turns the second row into a miss.
- **Bar ends.** Veneziani et al. 2017, Table 3 and Fig. 1: rate per area in their rectangle at each tip
  over that of their whole field, embedded groups, |b| < 1°. The near end misses because the tip lies on the
  molecular ring while its field reaches 11 kpc from the centre: the expected ratio is already 1.85.
- **W43.** Nguyen Luong et al. 2011: 0.01 M☉/yr from its glow, 0.1 from its gas. The row takes the ionising
  light of the brightest 140 pc wide patch of nebulae in the near-end rectangle.
- **Warp.** Chen et al. 2019: z = A sin(φ − φ_w) in a 1 kpc ring. The tracer differs: Cepheids are roughly
  20 to 250 Myr old, these groups 1 to 30. The model's older Cepheids are field stars, whose warp *is* Chen's
  fit, so testing them would test nothing.

One earlier row still misses: galaxy-wide depletion time is 0.58 Gyr against 0.6 to 1.0 (#64, pending).

## Moved rows against v33

254 of 360 rows moved: 188 stay inside, 13 come inside, 21 stay outside but no further out, 8 leave their range and 24 that were outside move further out.

`outside_color_nuv_r`, `atomic_mass_outside_r0`, `molecular_centroid_14kpc_layer`, `molecular_arm_mask_contrast`,
`turb_molecular_dense_share_any`, `filament_mass_share_any` and `filament_dense_share_any` are new with the
review, so v33 has nothing to compare. All rows are judged by today's ranges.

### Ranges the review put back

| Row | Was | Is | Value | |
|---|---|---|---|---|
| `atomic_mass` | 5.6e9 to 7.6e9 | 6.3e9 to 8.5e9 | 6.29e9 | now misses |
| `lines_warm_ionised_over_hii_o_iii` | 0.05 to 1 | 0.05 to 0.2 | 0.873 | now misses |
| `lines_sky_em_sinb_log_mean` | 0 to 0.3 | 0.126 to 0.166 | 0.255 | now misses |
| `lines_sky_em_sinb_log_sigma` | 0.1 to 0.4 | 0.17 to 0.21 | 0.199 | still passes |
| `snr_rate_per_century` | 1.2 to 3.4 | 1.69 to 2.65 | 2.43 | still passes |

### Every row that left its range or moved further out

| Row | v33 | #65 | Now | Published range | | Distance out grew by, of the range's width | Pending |
|---|---|---|---|---|---|---|---|
| `galex_fuv_high` | 375.6 | 292.8 | 270 | 309 to 599 | **left its range** | 13% | yes |
| `ir_dust_temperature_inner` | 24.31 | 26.21 | 26.37 | 22 to 26 | **left its range** | 9.1% | yes |
| `lines_hii_o_iii_h_alpha` | 0.1234 | 0.09322 | 0.08921 | 0.09 to 0.36 | **left its range** | 0.29% | yes |
| `lines_warm_ionised_n_ii_rise_1kpc` | 1.311 | 1.266 | 1.252 | 1.3 to 5 | **left its range** | 1.3% | yes |
| `pillar_aspect` | 0.1669 | 0.1559 | 0.1557 | 0.16 to 0.28 | **left its range** | 3.5% | yes |
| `sky_faintest_l` | 150 | 150 | 180 | 150 to 150 | **left its range** | – | yes |
| `sky_longitude_000` | 21.94 | 21.95 | 21.32 | 21.54 to 22.34 | **left its range** | 27% | yes |
| `sky_longitude_330` | 21.45 | 21.41 | 21.04 | 21.34 to 22.14 | **left its range** | 37% | yes |
| `dust_gc_extinction_ks` | 3.255 | 3.295 | 3.294 | 2.32 to 2.52 | **further out** | 19% | yes |
| `dust_hydrogen_per_reddening_reddened` | 8.361e+21 | 8.384e+21 | 8.425e+21 | 5.45e+21 to 6.15e+21 | **further out** | 9% | yes |
| `field_synchrotron_index` | 3.174887385 | 3.175012308 | 3.175012309 | 2.65 to 2.87 | **further out** | 0.057% | yes |
| `globulette_planetary_share` | 0.4519 | 0.447 | 0.4437 | 0.5 to 1 | **further out** | 1.6% | yes |
| `ir_dust_temperature_outer` | 15.63 | 16.03 | 16.13 | 12.4 to 15.4 | **further out** | 17% | yes |
| `ir_dust_temperature_solar` | 19.49 | 20.14 | 20.23 | 16.6 to 18.6 | **further out** | 37% | yes |
| `lines_warm_ionised_over_hii_o_iii` | 0.65 | 0.8286 | 0.8727 | 0.05 to 0.2 | **further out** | 1.5e+02% | yes |
| `outside_abs_mag_b` | -20.697 | -20.69752 | -20.69749 | -20.66 to -20.06 | **further out** | 0.081% | no |
| `outside_color_bv` | 0.61681 | 0.61673 | 0.61674 | 0.7 to 0.9 | **further out** | 0.035% | no |
| `outside_color_gr` | 0.513573 | 0.513497 | 0.513504 | 0.65 to 0.81 | **further out** | 0.043% | no |
| `outside_color_uv` | 0.62287 | 0.62273 | 0.62274 | 0.91 to 1.31 | **further out** | 0.033% | no |
| `planet_binary_suppression` | 0.21508 | 0.21503 | 0.21505 | 0.28 to 0.38 | **further out** | 0.028% | no |
| `rosat_r12_mid_inner` | 551.7 | 555.2 | 555.1 | 175 to 377 | **further out** | 1.7% | yes |
| `rosat_r12_plane_inner` | 465.4 | 496.1 | 471.5 | 107 to 267 | **further out** | 3.8% | yes |
| `rosat_r45_high` | 214.56 | 214.77 | 214.64 | 87.8 to 166 | **further out** | 0.094% | yes |
| `rosat_r45_mid_inner` | 860.4 | 865.7 | 861.1 | 250 to 464 | **further out** | 0.34% | yes |
| `rosat_r67_high` | 175.78 | 175.87 | 175.86 | 91.7 to 170 | **further out** | 0.093% | yes |
| `rosat_r67_mid_inner` | 505.5 | 510 | 509.9 | 184 to 342 | **further out** | 2.8% | yes |
| `sky_brightest_l` | 330 | 330 | 0 | 300 to 300 | **further out** | – | yes |
| `sky_longitude_030` | 21.7075 | 21.707 | 21.4962 | 21.85 to 22.65 | **further out** | 26% | yes |
| `turb_atomic_sightline_scatter_high` | 0.4237 | 0.4237 | 0.4148 | 0.47 to 0.53 | **further out** | 15% | yes |
| `turb_atomic_sightline_scatter_low` | 0.126413459262602 | 0.126413459262602 | 0.106165898699864 | 0.21 to 0.27 | **further out** | 34% | yes |
| `turb_warm_ionised_em_mean` | 0.2467 | 0.2484 | 0.2485 | 0.126 to 0.166 | **further out** | 4.4% | yes |
| `turb_warm_ionised_em_width` | 0.34587 | 0.3465 | 0.34655 | 0.17 to 0.21 | **further out** | 1.7% | yes |

The four `outside_` rows and `planet_binary_suppression` are not marked pending; all five already missed in v33.
Bins of the plane (`_l` rows) have a single accepted value, so no share of a width.

### Every other moved row

<details><summary>Table</summary>

| Row | v33 | #65 | Now | Published range | |
|---|---|---|---|---|---|
| `atomic_extraplanar_fraction` | 0.1021 | 0.1021 | 0.102 | 0.05 to 0.15 | stays inside |
| `atomic_hwhm_solar` | 155.2 | 155.2 | 155.3 | 120 to 180 | stays inside |
| `atomic_midplane_density_solar` | 0.6325 | 0.6325 | 0.6318 | 0.46 to 1.2 | stays inside |
| `atomic_outer_scale_length` | 3.79580106288567 | 3.79580106288567 | 3.79580106288567 | 3.25 to 4.25 | stays inside |
| `atomic_warp_m1_slope` | 197.12135118828 | 197.12135118828 | 197.12135118828 | 147.8 to 246.2 | stays inside |
| `bok_count_500pc` | 211 | 211 | 210 | 178 to 720 | stays inside |
| `bok_diameter` | 0.6115 | 0.6115 | 0.613 | 0.2 to 1 | stays inside |
| `bok_mass` | 10.9773 | 10.9773 | 10.9772 | 5 to 50 | stays inside |
| `brown_dwarfs_20pc` | 506.2 | 509.5 | 504 | 443.8 to 542.4 | stays inside |
| `cmz_molecular_mass` | 4.17394e+07 | 4.173938e+07 | 4.173939e+07 | 2e+07 to 6e+07 | stays inside |
| `cmz_positive_longitude_share` | 0.729737 | 0.72974 | 0.729735 | 0.65 to 0.85 | stays inside |
| `co_centre` | 156 | 156.9 | 157.2 | 78 to 162 | stays inside |
| `co_plane_inner` | 27.41 | 27.45 | 28.06 | 19 to 39.4 | stays inside |
| `co_plane_outer` | 0.5269 | 0.5269 | 0.7403 | 1.68 to 3.5 | outside, no further |
| `cometary_count` | 8.857 | 14.03 | 12.91 | 4 to 36 | stays inside |
| `cometary_tail` | 1.192 | 1.321 | 1.282 | 2 to 8 | outside, no further |
| `core_mass_peak` | 0.6221 | 0.6221 | 0.6202 | 0.34 to 0.75 | stays inside |
| `core_mass_sigma` | 0.4683 | 0.4683 | 0.4674 | 0.42 to 0.57 | stays inside |
| `core_mass_slope` | -1.325 | -1.325 | -1.322 | -1.45 to -1.21 | stays inside |
| `core_star_mass_ratio` | 0.3542 | 0.3542 | 0.3553 | 0.3 to 0.5 | stays inside |
| `core_supercritical_share` | 0.756 | 0.756 | 0.7572 | 0.65 to 0.85 | stays inside |
| `cr_proton_index_inner` | -0.112679083 | -0.112714806 | -0.112714807 | -0.164 to -0.024 | stays inside |
| `cr_proton_index_outer` | 0.198436625 | 0.198420717 | 0.198420718 | 0.135 to 0.275 | stays inside |
| `cr_proton_ring_12_25kpc` | 0.58704911 | 0.58717797 | 0.58717798 | 0.49 to 0.62 | stays inside |
| `cr_proton_ring_6_8kpc` | 1.3842994 | 1.3879403 | 1.3879404 | 1.12 to 1.41 | stays inside |
| `dense_gas_star_formation_rate` | 1.678 | 2.411 | 2.395 | 1.46 to 2.7 | stays inside |
| `dust_gas_to_dust_gradient` | 0.09523 | 0.09617 | 0.09631 | 0.062 to 0.132 | stays inside |
| `dust_gas_to_dust_solar` | 123.46 | 122.64 | 122.56 | 100 to 150 | stays inside |
| `dust_hydrogen_per_reddening_low_column` | 7.9274e+21 | 7.9271e+21 | 7.9272e+21 | 7.92e+21 to 9.68e+21 | stays inside |
| `dust_midplane_extinction_solar` | 0.6052 | 0.6102 | 0.6101 | 0.47 to 2.35 | stays inside |
| `fermi_bubble_gamma_index` | 1.999 | 1.992 | 1.99 | 1.8 to 2.2 | stays inside |
| `fermi_bubble_gamma_intensity` | 5.888e-07 | 6.203e-07 | 6.29e-07 | 4.66e-07 to 7.75e-07 | stays inside |
| `fermi_bubble_gamma_latitude` | 51 | 50.5 | 50.5 | 50 to 58 | stays inside |
| `fermi_bubble_gamma_luminosity` | 5.299e+37 | 5.62e+37 | 5.711e+37 | 3.5e+37 to 6.8e+37 | stays inside |
| `field_rm_polar_antisymmetric` | 3.25873 | 3.25902 | 3.25897 | 2.72 to 3.58 | stays inside |
| `field_rm_polar_symmetric` | 0.02995 | 0.02965 | 0.0304 | 2.72 to 3.58 | outside, no further |
| `field_synchrotron_index_high` | 3.2211160064 | 3.2213016515 | 3.2213016525 | 3.14 to 3.3 | stays inside |
| `filament_dense_share` | 0.83573 | 0.83573 | 0.83568 | 0.8 to 1 | stays inside |
| `filament_mass_share` | 0.29913 | 0.29913 | 0.29914 | 0.15 to 1 | stays inside |
| `galex_fuv_mid_inner` | 5140 | 3480 | 3218 | 1790 to 3330 | comes inside |
| `galex_fuv_mid_outer` | 3492 | 2432 | 1436 | 1110 to 2070 | comes inside |
| `galex_fuv_upper` | 987.5 | 698.6 | 615.9 | 603 to 1130 | stays inside |
| `galex_nuv_high` | 775.8 | 701.3 | 672 | 490 to 926 | stays inside |
| `galex_nuv_mid_inner` | 6733 | 5897 | 5588 | 1760 to 3260 | outside, no further |
| `galex_nuv_mid_outer` | 4033 | 3093 | 2538 | 1310 to 2450 | outside, no further |
| `galex_nuv_plane_outer` | 7362 | 5617 | 4641 | 2320 to 4300 | outside, no further |
| `galex_nuv_upper` | 1711 | 1481 | 1384 | 703 to 1320 | outside, no further |
| `gameplay_belt_and_outer` | 0.7911 | 0.79114 | 0.79082 | 0.3333 to 1 | stays inside |
| `gameplay_game_belt` | 0.82951 | 0.82949 | 0.82923 | 0.3333 to 1 | stays inside |
| `gameplay_outer` | 0.951132 | 0.951182 | 0.951133 | 0.3333 to 1 | stays inside |
| `gamma_high` | 5.662e-12 | 5.903e-12 | 5.959e-12 | 4.41e-12 to 8.19e-12 | stays inside |
| `gamma_index_plane_inner` | 2.598 | 2.593 | 2.592 | 2.4 to 2.6 | stays inside |
| `gamma_index_plane_outer` | 2.7981 | 2.7972 | 2.797 | 2.55 to 2.75 | outside, no further |
| `gamma_mid_outer` | 2.013e-11 | 2.041e-11 | 2.049e-11 | 1.43e-11 to 2.65e-11 | stays inside |
| `gamma_plane_inner` | 4.137e-10 | 4.297e-10 | 4.327e-10 | 2.71e-10 to 5.03e-10 | stays inside |
| `gamma_plane_outer` | 8.486e-11 | 8.539e-11 | 8.548e-11 | 5.95e-11 to 1.11e-10 | stays inside |
| `hard_ridge_far` | 0.1293 | 0.1194 | 0.1171 | 0 to 0.18 | stays inside |
| `hard_ridge_field` | 5.121 | 6.406 | 5.145 | 4.97 to 9.23 | stays inside |
| `hard_ridge_latitude` | 0.3504 | 0.3496 | 0.3494 | 0.223 to 0.415 | stays inside |
| `hard_ridge_sides` | 7.882 | 8.149 | 8.256 | 5.67 to 10.5 | stays inside |
| `haslam_mid_outer` | 6.511 | 6.485 | 6.357 | 4.16 to 7.72 | stays inside |
| `haslam_plane_inner` | 327.7 | 319 | 250.2 | 161 to 269 | comes inside |
| `haslam_plane_outer` | 41.77 | 42.73 | 36.43 | 17 to 28.4 | outside, no further |
| `hi21_high` | 2.5863e+20 | 2.5863e+20 | 2.5862e+20 | 1.48e+20 to 2.74e+20 | stays inside |
| `hi21_mid_outer` | 1.23e+21 | 1.23e+21 | 1.204e+21 | 6.67e+20 to 1.24e+21 | stays inside |
| `hi21_plane_inner` | 7.084e+21 | 7.084e+21 | 7.043e+21 | 5.18e+21 to 8.63e+21 | stays inside |
| `hi21_plane_outer` | 5.944e+21 | 5.944e+21 | 5.93e+21 | 3.53e+21 to 5.89e+21 | outside, no further |
| `hii_leak_fraction` | 0.45 | 0.4702 | 0.4642 | 0.4 to 0.55 | stays inside |
| `hii_optically_thin_fraction` | 0.4049 | 0.4187 | 0.4177 | 0.23 to 0.5 | stays inside |
| `hii_shell_thickness` | 0.2986 | 0.3022 | 0.2969 | 0.2 to 0.4 | stays inside |
| `history_inner_overall` | 0.29566 | 0.29582 | 0.29577 | 0.228 to 0.334 | stays inside |
| `history_warm_jupiter_neighbours` | 0.2702 | 0.2702 | 0.2706 | 0.2153 to 0.5577 | stays inside |
| `inner_warm_ionised_mass_3kpc` | 3.518e+07 | 3.663e+07 | 3.667e+07 | 2.95e+07 to 1.18e+08 | stays inside |
| `ir_dirbe_100um_per_hydrogen` | 0.5119 | 0.5701 | 0.5257 | 0.49 to 0.73 | stays inside |
| `ir_dirbe_12um_per_hydrogen` | 0.01558 | 0.01735 | 0.01587 | 0.0203 to 0.0377 | outside, no further |
| `ir_dirbe_240um_per_hydrogen` | 0.6719 | 0.6949 | 0.6752 | 0.67 to 1.01 | stays inside |
| `ir_dust_power_per_hydrogen` | 3.872 | 4.306 | 3.946 | 2.8 to 4 | stays inside |
| `lines_diffuse_h_alpha_share` | 0.2951 | 0.3213 | 0.3179 | 0.2 to 0.55 | stays inside |
| `lines_em_per_rayleigh` | 2.25395093 | 2.25395093 | 2.25395092 | 2.18 to 2.32 | stays inside |
| `lines_hii_n_ii_h_alpha` | 0.21097 | 0.2230863 | 0.2230861 | 0.2 to 0.4 | stays inside |
| `lines_hii_rim_bounded_over_thin` | 4.11 | 3.911 | 3.938 | 1.5 to 1e+06 | stays inside |
| `lines_hii_rim_contrast` | 5.33 | 5.102 | 5.132 | 1.5 to 1e+06 | stays inside |
| `lines_hii_s_ii_h_alpha` | 0.05821 | 0.07 | 0.07058 | 0.06 to 0.14 | comes inside |
| `lines_hii_temperature` | 7202 | 7178 | 7136 | 5000 to 8000 | stays inside |
| `lines_sky_em_sinb_log_mean` | 0.3688 | 0.2562 | 0.2552 | 0.126 to 0.166 | outside, no further |
| `lines_sky_em_sinb_log_sigma` | 0.2081 | 0.1925 | 0.1989 | 0.17 to 0.21 | stays inside |
| `lines_sky_h_alpha_sinb` | 1.001 | 0.7498 | 0.7429 | 0.34 to 1.36 | stays inside |
| `lines_warm_ionised_n_ii_h_alpha` | 0.3003 | 0.3306 | 0.3341 | 0.3 to 1 | stays inside |
| `lines_warm_ionised_o_iii_h_alpha` | 0.08024 | 0.07724 | 0.07786 | 0.03 to 0.09 | stays inside |
| `lines_warm_ionised_o_iii_h_alpha_1kpc` | 0.007434 | 0.007423 | 0.007422 | 0 to 0.02 | stays inside |
| `lines_warm_ionised_o_iii_h_alpha_400pc` | 0.02293 | 0.02224 | 0.02238 | 0.015 to 0.035 | stays inside |
| `lines_warm_ionised_recombinations` | 3.059e+06 | 3.062e+06 | 3.068e+06 | 2.7e+06 to 6e+06 | stays inside |
| `lines_warm_ionised_s_ii_h_alpha_1kpc` | 0.1962 | 0.2237 | 0.2255 | 0.2 to 0.4 | comes inside |
| `lines_warm_ionised_s_ii_n_ii` | 0.6001 | 0.6348 | 0.6343 | 0.4 to 1 | stays inside |
| `lines_warm_ionised_s_plus_fraction` | 0.6763 | 0.6778 | 0.6783 | 0.45 to 0.8 | stays inside |
| `local_bubble_shell_mass` | 655217 | 655218 | 653858 | 5.3e+05 to 6.7e+05 | stays inside |
| `low_mass_stars_20pc` | 2221 | 2237 | 2211 | 2080 to 2542 | stays inside |
| `m_dwarf_share_25pc` | 0.7488 | 0.7482 | 0.7494 | 0.6689 to 0.7689 | stays inside |
| `molecular_arm_contrast` | 1.143 | 1.143 | 1.14 | 1 to 2 | stays inside |
| `molecular_fwhm_outer` | 160.32 | 159.94 | 159.95 | 144 to 216 | stays inside |
| `molecular_fwhm_solar` | 134.4 | 134.1 | 134 | 102 to 138 | stays inside |
| `molecular_mass` | 1.027103e+09 | 1.027102e+09 | 1.027899e+09 | 7e+08 to 1.3e+09 | stays inside |
| `molecular_scale_length` | 2.1023 | 2.1023 | 2.1019 | 1.7 to 2.3 | stays inside |
| `multiple_share_sunlike_20pc` | 0.4349 | 0.43491 | 0.4344 | 0.39 to 0.49 | stays inside |
| `objects_per_stellar_system_20pc` | 1.3266 | 1.3264 | 1.3263 | 1.282 to 1.416 | stays inside |
| `og_dwarfs_median_dv` | 0.030127515 | 0.03012752 | 0.028547188 | 0 to 0.1 | stays inside |
| `og_igl_r` | 7.75315373 | 7.75315372 | 7.74675401 | 6.35 to 8.59 | stays inside |
| `og_lmc_bv` | 0.511505 | 0.51151 | 0.511196 | 0.41 to 0.61 | stays inside |
| `og_lmc_v` | 0.3648 | 0.3649 | 0.3638 | 0.1 to 0.7 | stays inside |
| `og_m31_bv` | 0.946587 | 0.946589 | 0.945824 | 0.82 to 1.02 | stays inside |
| `og_m31_v` | 3.52371 | 3.52372 | 3.5212 | 3.14 to 3.74 | stays inside |
| `og_m33_bv` | 0.579045 | 0.579046 | 0.578897 | 0.45 to 0.65 | stays inside |
| `og_m33_v` | 5.793169 | 5.793173 | 5.792686 | 5.42 to 6.02 | stays inside |
| `og_smc_bv` | 0.454537 | 0.454538 | 0.454932 | 0.35 to 0.55 | stays inside |
| `og_smc_v` | 2.24158 | 2.24159 | 2.24282 | 1.95 to 2.55 | stays inside |
| `outer_debris_total` | 0.1311 | 0.1312 | 0.131 | 0.09995 to 0.1812 | stays inside |
| `outer_gpies` | 0.016228 | 0.016228 | 0.0162284 | 0 to 0.069 | stays inside |
| `outer_poleski` | 0.8035 | 0.8036 | 0.8053 | 0.8 to 2.3 | stays inside |
| `outer_shine` | 0.01619 | 0.016189 | 0.016192 | 0.002 to 0.019 | stays inside |
| `outside_abs_mag_ks` | -22.10857 | -22.10868 | -22.10867 | -22.58 to -22.08 | stays inside |
| `outside_abs_mag_v` | -21.3138 | -21.3143 | -21.3142 | -21.55 to -20.95 | stays inside |
| `outside_absorbed_fraction` | 0.13138 | 0.13113 | 0.13114 | 0.12 to 0.22 | stays inside |
| `outside_arm_interarm_ks` | 1.2737 | 1.2739 | 1.274 | 1.2 to 2 | stays inside |
| `outside_bulge_bar_share_ks` | 0.26979 | 0.269853 | 0.269854 | 0.1 to 0.3 | stays inside |
| `outside_faceon_dimming_v` | 0.16954 | 0.16929 | 0.16932 | 0.02 to 0.15 | outside, no further |
| `outside_sb_r0_b` | 23.37352 | 23.37319 | 23.3732 | 23.1 to 23.9 | stays inside |
| `outside_sb_r0_i` | 21.94543 | 21.94529 | 21.94534 | 21.9 to 22.7 | stays inside |
| `outside_sb_r0_v` | 22.82212 | 22.82187 | 22.8219 | 22.7 to 23.4 | stays inside |
| `outside_scale_length_ks` | 2.35208 | 2.35206 | 2.35205 | 2.25 to 2.8 | stays inside |
| `outside_scale_length_ratio_bk` | 1.16154 | 1.16117 | 1.16116 | 1 to 1.9 | stays inside |
| `outside_scale_length_v` | 2.62645 | 2.62582 | 2.62579 | 2.4 to 3.1 | stays inside |
| `pillar_count` | 17.06 | 16.73 | 16.31 | 3 to 18 | stays inside |
| `pillar_forming_star_share` | 0.008588 | 0.03797 | 0.03799 | 0.15 to 0.34 | outside, no further |
| `pillar_length` | 1.154 | 1.117 | 1.112 | 0.6 to 3 | stays inside |
| `pillar_rim_brightness` | 16.28 | 6.726 | 7.223 | 1.2 to 22.1 | stays inside |
| `pillar_rim_density` | 330.5 | 363.8 | 348.7 | 164 to 872 | stays inside |
| `pillar_width` | 0.1668 | 0.1491 | 0.1484 | 0.13 to 0.46 | stays inside |
| `planet_giant_metallicity_slope` | 1.1004 | 1.0971 | 1.1 | 0.9 to 1.5 | stays inside |
| `planet_giants_2_8` | 13.104 | 13.097 | 13.103 | 12.3 to 16.1 | stays inside |
| `planet_giants_8_32` | 6.566 | 6.567 | 6.568 | 6.5 to 11.9 | stays inside |
| `planet_hot_jupiters` | 0.006148 | 0.006148 | 0.006149 | 0.005 to 0.012 | stays inside |
| `planet_outer_larger` | 0.586127 | 0.586111 | 0.586129 | 0.55 to 0.75 | stays inside |
| `planet_radius_valley` | 0.42738 | 0.42739 | 0.42734 | 0 to 0.5 | stays inside |
| `rosat_r12_high` | 812.89 | 813.03 | 812.93 | 494 to 940 | stays inside |
| `rosat_r12_mid_outer` | 643.8 | 639.1 | 640.2 | 217 to 445 | outside, no further |
| `rosat_r12_plane_outer` | 548.4 | 559.7 | 532.2 | 186 to 394 | outside, no further |
| `rosat_r45_mid_outer` | 112.2 | 94.15 | 93.61 | 66.1 to 127 | stays inside |
| `rosat_r45_plane_inner` | 383.5 | 402.7 | 326.6 | 160 to 300 | outside, no further |
| `rosat_r45_plane_outer` | 129.7 | 193.5 | 66.33 | 51.2 to 100 | comes inside |
| `rosat_r67_mid_outer` | 130.6 | 120.6 | 121.1 | 84 to 156 | stays inside |
| `rosat_r67_plane_inner` | 494.2 | 483.8 | 462.9 | 251 to 465 | comes inside |
| `rosat_r67_plane_outer` | 113.4 | 140.2 | 79.33 | 76.3 to 142 | stays inside |
| `scattering_100um_b` | 4.576 | 4.361 | 3.875 | 1 to 4.5 | comes inside |
| `scattering_colour_rb` | 1.563 | 1.601 | 1.629 | 1.6 to 2.6 | comes inside |
| `scattering_h_alpha_share` | 0.3586 | 0.2795 | 0.2812 | 0.11 to 0.27 | outside, no further |
| `scattering_share_high_latitude` | 0.1194 | 0.1164 | 0.1147 | 0.1 to 0.2 | stays inside |
| `sky_aquila_rift` | 0.9434 | 0.99 | 0.9319 | 0.5 to 1.5 | stays inside |
| `sky_coalsack` | 0.7804 | 0.8228 | 0.3103 | 0.2 to 0.7 | comes inside |
| `sky_cosecant_s10` | 48.79 | 48.68 | 48.63 | 30 to 50 | stays inside |
| `sky_inner_anticentre_bv` | 0.4205 | 0.4134 | 0.502 | 0.3 to 0.7 | stays inside |
| `sky_integrated_v` | -6.789 | -6.766 | -6.794 | -6.84 to -6.44 | stays inside |
| `sky_latitude_00_02` | 21.92 | 21.95 | 21.86 | 21.7 to 22.3 | stays inside |
| `sky_latitude_02_05` | 21.91 | 21.92 | 21.85 | 21.66 to 22.26 | stays inside |
| `sky_latitude_05_10` | 22.01 | 22.04 | 22.02 | 21.79 to 22.39 | stays inside |
| `sky_latitude_10_15` | 22.328 | 22.34 | 22.332 | 22.12 to 22.72 | stays inside |
| `sky_latitude_15_20` | 22.611 | 22.6171 | 22.6107 | 22.39 to 22.99 | stays inside |
| `sky_latitude_20_30` | 22.881 | 22.883 | 22.882 | 22.74 to 23.34 | stays inside |
| `sky_latitude_30_40` | 23.235 | 23.238 | 23.236 | 23.09 to 23.69 | stays inside |
| `sky_latitude_40_50` | 23.493 | 23.492 | 23.494 | 23.34 to 23.94 | stays inside |
| `sky_latitude_50_60` | 23.66 | 23.658 | 23.661 | 23.5 to 24.1 | stays inside |
| `sky_latitude_60_70` | 23.743 | 23.745 | 23.746 | 23.62 to 24.22 | stays inside |
| `sky_latitude_70_80` | 23.824 | 23.827 | 23.828 | 23.7 to 24.3 | stays inside |
| `sky_latitude_80_90` | 23.8598 | 23.8725 | 23.8717 | 23.82 to 24.42 | stays inside |
| `sky_longitude_060` | 21.83 | 21.87 | 21.76 | 21.42 to 22.22 | stays inside |
| `sky_longitude_090` | 21.99 | 22.03 | 21.97 | 21.68 to 22.48 | stays inside |
| `sky_longitude_120` | 22.157 | 22.208 | 22.163 | 22.11 to 22.91 | stays inside |
| `sky_longitude_150` | 22.21 | 22.24 | 22.25 | 22.01 to 22.81 | stays inside |
| `sky_longitude_180` | 22.115 | 22.133 | 22.132 | 21.75 to 22.55 | stays inside |
| `sky_longitude_210` | 22.05 | 22.08 | 22.07 | 21.55 to 22.35 | stays inside |
| `sky_longitude_240` | 21.88 | 21.92 | 21.9 | 21.48 to 22.28 | stays inside |
| `sky_longitude_270` | 21.74 | 21.71 | 21.7 | 21.13 to 21.93 | stays inside |
| `sky_longitude_300` | 21.423 | 21.416 | 21.269 | 21.16 to 21.96 | stays inside |
| `sky_ophiuchus_split` | 2.032 | 2.071 | 0.9789 | 0.6 to 1.8 | comes inside |
| `sky_plane_bv` | 0.9071 | 0.9101 | 0.9077 | 0.89 to 1.09 | stays inside |
| `sky_plane_pole_ratio` | 6.025 | 5.98 | 6.42 | 5 to 10 | stays inside |
| `sky_plane_v` | 21.91 | 21.93 | 21.85 | 21.7 to 22.3 | stays inside |
| `sky_polar_bv` | 0.68101 | 0.68105 | 0.68111 | 0.7 to 0.86 | outside, no further |
| `sky_poles_v` | 23.8598 | 23.8725 | 23.8717 | 23.8 to 24.4 | stays inside |
| `sky_scattered_share` | 0.2733 | 0.2751 | 0.2621 | 0.2 to 0.35 | stays inside |
| `sky_south_minus_north` | -0.2125 | -0.2274 | -0.1892 | -0.4 to -0.1 | stays inside |
| `snr_collapse_to_thermonuclear` | 3.501 | 3.462 | 3.544 | 2.5 to 5 | stays inside |
| `snr_count_catalogue` | 28 | 36 | 34 | 28 to 112 | stays inside |
| `snr_count_total` | 5003 | 5112 | 5119 | 2400 to 5600 | stays inside |
| `snr_diameter_geomean` | 13.39 | 12.85 | 13.62 | 10.8 to 21.1 | stays inside |
| `snr_hot_volume_share` | 0.2491 | 0.2058 | 0.1993 | 0.1 to 0.4 | stays inside |
| `snr_rate_per_century` | 2.408 | 2.387 | 2.431 | 1.69 to 2.65 | stays inside |
| `snr_sigma_d_slope` | 3.838 | 3.186 | 4.254 | 2.4 to 5.4 | stays inside |
| `snr_sii_halpha` | 0.70497 | 0.70531 | 0.70502 | 0.4 to 2 | stays inside |
| `stars_25pc` | 5655 | 5652 | 5638 | 4707 to 5753 | stays inside |
| `tail_decline` | 0.296061 | 0.296053 | 0.296052 | 0.292 to 0.396 | stays inside |
| `total_mass_12kpc` | 7.12808 | 7.12744 | 7.12741 | 5.2 to 6.85 | outside, no further |
| `turb_cirrus_contrast` | 0.1136603 | 0.1136641 | 0.1136644 | 0.25 to 0.45 | outside, no further |
| `turb_molecular_dense_share` | 0.13469 | 0.13469 | 0.1347 | 0.085 to 0.39 | stays inside |
| `turb_molecular_pdf_tail_slope` | -2.074 | -2.074 | -2.076 | -2.5 to -1.7 | stays inside |
| `turb_molecular_pdf_width` | 0.493039 | 0.493039 | 0.49304 | 0.28 to 0.51 | stays inside |
| `turb_molecular_pdf_width_giant` | 0.51836 | 0.5183 | 0.51834 | 0.47 to 0.59 | stays inside |
| `turb_molecular_power_index` | -2.6494 | -2.6494 | -2.6492 | -2.8 to -2.6 | stays inside |
| `turb_warm_ionised_sightline_scatter` | 0.2098 | 0.2019 | 0.1958 | 0.12 to 0.22 | stays inside |
| `turb_warm_ionised_structure_slope` | 0.72297 | 0.72301 | 0.72302 | 0.567 to 0.767 | stays inside |
| `warm_ionised_mass` | 1.82975e+09 | 1.82878e+09 | 1.82879e+09 | 1.13e+09 to 2.6e+09 | stays inside |
| `warm_ionised_midplane_density_solar` | 0.01243 | 0.01247 | 0.01248 | 0.0109 to 0.015 | stays inside |
| `warm_ionised_perpendicular_column` | 21.1254 | 21.1249 | 21.1251 | 18 to 26 | stays inside |
| `warm_ionised_temperature_1kpc` | 9468.36 | 9468.23 | 9468.22 | 9000 to 1.2e+04 | stays inside |
| `warm_ionised_temperature_midplane` | 6799 | 6922 | 6921 | 6000 to 8000 | stays inside |
| `white_dwarf_share_25pc` | 0.04864 | 0.04853 | 0.04886 | 0.04048 to 0.06048 | stays inside |
| `wmap23_mid_outer` | 218 | 212.6 | 187 | 179 to 333 | stays inside |
| `wmap23_plane_inner` | 3.02e+04 | 2.812e+04 | 1.167e+04 | 8050 to 1.5e+04 | comes inside |
| `wmap23_plane_outer` | 2078 | 2315 | 1006 | 833 to 1550 | comes inside |
| `world_envelope_median` | 0.01314 | 0.01317 | 0.01319 | 0.003 to 0.03 | stays inside |
| `world_galilean` | 0.058313 | 0.058291 | 0.058285 | 0 to 0.38 | stays inside |
| `world_rocky_large` | 0.02253 | 0.02254 | 0.02256 | 0 to 0.1 | stays inside |
| `world_rocky_small` | 0.88343 | 0.88339 | 0.88332 | 0.6 to 1 | stays inside |

</details>

## Reproduce

`gx_stats star-formation` prints the new rows galaxy by galaxy, with the expected values and both no-arms
checks. `gx_stats scorecard all` writes `reports/rust-scorecard.json`. The turning test and the per-arm
numbers came from a one-off probe at #65 that is not in the repository.
