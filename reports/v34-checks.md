# v34 checks: star formation against the Milky Way (#65)

For the owner's sign-off; nothing here is signed off yet. Model version 34, measured at `ca7b4fa`.
v33 is `68ed660`. Nothing was retuned, no published range was changed, and the arm fallback was not used.

## Results

| Criterion | Result |
|---|---|
| Elia profile moves from input to check | **Done, two of its three rows miss.** Nothing reads the profile as an input any more, but the check is partly circular (below) |
| Total star formation rate | **Met.** 2.41 M☉/yr, range 1.46 to 2.7; 2.07 to 2.66 over 20 galaxies, all inside |
| Young-star arm contrast | **Met on the model's own arms** (1.33, range 1.06 to 4.08), **not on the Milky Way's measured arms** (0.97: none) |
| Bar-end share, W43 | **Partly met.** Far end 1.34 (1.28 to 2.48) inside; near end 2.07 (0.88 to 1.78) outside; a W43-like complex 0.0103 M☉/yr (0.01 to 0.1), only just inside |
| Cepheid warp at 15 kpc | **Met.** 0.93 kpc, range 0.85 ± 15% |
| Moved rows no worse than in v33 | **Not met.** 5 of 228 moved rows left their range and 29 that were outside moved further out |

## Decision for the owner: the clouds' arms are in the wrong place

v33 put young groups on the spiral arms measured in the Milky Way. In v34 they follow the clouds, and the
clouds are seeded on a different spiral: two broad stellar arms from a K-band fit (Drimmel & Spergel
2001), which start at the bar's ends by construction. Two causes were possible, a contrast that is too weak
or arms in the wrong place. It is the second.

| Test, 5 to 12 kpc | Model's own arms | Milky Way's measured arms |
|---|---|---|
| v34, 20 galaxies pooled | 1.33 ± 0.06 | 0.97 ± 0.09 |
| Same groups at random azimuths (no arms) | 1.01 | 1.03 |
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
| `star_formation_rate` | 1.46 to 2.7 | 2.4137 | 2.4119 ± 0.0350 | 2.5331 | 2.0738 to 2.6565 | 20 of 20 |
| `star_formation_profile_slope` | -0.29 to -0.27 | -0.2873 | -0.2915 ± 0.0042 **miss** | -0.2964 | -0.3592 to -0.2641 | 4 of 20 |
| `star_formation_profile_intercept` | -0.46 to -0.14 | -0.2635 | -0.2465 ± 0.0344 | -0.2100 | -0.5259 to 0.3144 | 8 of 20 |
| `star_formation_inside_solar_circle` | 0.79 to 0.89 | 0.9050 | 0.9080 ± 0.0020 **miss** | 0.9024 | 0.8811 to 0.9227 | 1 of 20 |
| `young_star_arm_contrast` | 1.06 to 4.08 | 1.3997 | 1.3275 ± 0.0565 | 1.1749 | 1.0135 to 1.6471 | 17 of 20 |
| `young_star_ridge_contrast` | 1.06 to 4.08 | 0.9174 | 0.9735 ± 0.0903 **miss** | 1.2037 | 0.7873 to 2.0489 | 13 of 20 |
| `bar_end_formation_near` | 0.88 to 1.78 | 1.8530 | 2.0737 ± 0.3446 **miss** | 1.6562 | 0.2052 to 5.1190 | 9 of 20 |
| `bar_end_formation_far` | 1.28 to 2.48 | 1.3727 | 1.3424 ± 0.1980 | 0.4650 | 0.3535 to 3.1248 | 8 of 20 |
| `bar_end_complex_formation_rate` | 0.01 to 0.1 | – | 0.0103 ± 0.0018 | 0.0044 | 0.0019 to 0.0302 | 7 of 20 |
| `cepheid_warp_15kpc` | 0.7225 to 0.9775 | – | 0.9291 ± 0.0163 | 0.8772 | 0.8524 to 1.0748 | 17 of 20 |

One galaxy often misses where the pooled value passes, seed 42 included: its W43-like complex makes only
0.0044 M☉/yr and its far bar end 0.47.

### What each row measures, and against what

- **Total rate.** Mass of all young groups over the 29 Myr they formed in. Licquia & Newman 2015 (1.65 ±
  0.19) and Elia et al. 2022 (2.0 ± 0.7). It is above Licquia & Newman's own error.
- **Profile.** Elia et al. 2022, eq. 2 and Fig. 6: rings 0.5 kpc wide, fitted from 5 to 16 kpc. Their
  tracer is protostellar clumps, so only groups younger than 3 Myr count. **Partly circular:** #64's
  depletion time is measured gas over this same fit, so beyond 5 kpc the rows check that clouds and groups
  hand the profile down, not that the gas predicts it.
  - *Slope*: misses by 0.0015, a third of its own error; the expected slope is inside.
  - *Share inside the solar circle*: a real miss, 91% against 84%. 17% of stars form inside 3 kpc against
    Elia's 7%. Their survey misses sources there, and our depletion time is held constant inside 5 kpc,
    where neither fit reaches. Elia give no error on 84%; ±5% is our research note's tolerance.
- **Arm contrast.** Querejeta et al. 2024 (PHANGS), §2.7: rings of 500 pc, rate per area inside
  log-spiral masks over that of the rest of the ring, median over rings. Their rates come from Hα, so
  groups younger than 10 Myr. Masks are 1.5 kpc wide (theirs 1 to 2).
  - *No such number is published for the Milky Way.* Elia et al. see arms in star formation but give no
    ratio. The range is the quartiles for spirals that are not grand design (median 2.00), because Colombo
    et al. 2022 class the Milky Way as flocculent. Against grand-design spirals (1.53 to 6.30) the model's
    1.33 would fail.
  - *Pooling was added after a first measurement.* Per galaxy, as the source does it, the two rows average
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

228 of 360 rows moved: 169 stay inside, 5 come inside, 20 stay outside but no further out, 5 leave their range and 29 that were outside move further out.

### The rows the issue names

*Stellar mass per area at 12 kpc* was outside and moved slightly closer. *Living-star density lost from 13.5
to 14.5 kpc*, the local census and every world row stay inside. One planet row, `planet_binary_suppression`,
was outside and moved further out, by 0.00005 against its own error of 0.006.

| Row | v33 | v34 | Published range | |
|---|---|---|---|---|
| `brown_dwarfs_20pc` | 506.2 | 509.5 | 443.8 to 542.4 | stays inside |
| `low_mass_stars_20pc` | 2221 | 2237 | 2080 to 2542 | stays inside |
| `m_dwarf_share_25pc` | 0.7488 | 0.7482 | 0.6689 to 0.7689 | stays inside |
| `multiple_share_sunlike_20pc` | 0.4349 | 0.43491 | 0.39 to 0.49 | stays inside |
| `objects_per_stellar_system_20pc` | 1.327 | 1.326 | 1.282 to 1.416 | stays inside |
| `stars_25pc` | 5655 | 5652 | 4707 to 5753 | stays inside |
| `white_dwarf_share_25pc` | 0.04864 | 0.04853 | 0.04048 to 0.06048 | stays inside |
| `history_inner_given_cold` | 0.3514 | 0.3515 | 0.29 to 0.59 | stays inside |
| `history_inner_overall` | 0.2957 | 0.2958 | 0.228 to 0.334 | stays inside |
| `history_single_rayleigh` | 0.17037 | 0.17036 | 0.159 to 0.18 | stays inside |
| `history_single_share` | 0.7858 | 0.7859 | 0.75 to 0.9 | stays inside |
| `gameplay_belt_and_outer` | 0.7911 | 0.79114 | 0.3333 to 1 | stays inside |
| `gameplay_game_belt` | 0.82951 | 0.82949 | 0.3333 to 1 | stays inside |
| `gameplay_outer` | 0.9511 | 0.9512 | 0.3333 to 1 | stays inside |
| `outer_binary_middle` | 0.04786 | 0.04784 | 0 to 0.038 | outside, no further |
| `outer_debris_total` | 0.1311 | 0.1312 | 0.09995 to 0.1812 | stays inside |
| `outer_poleski` | 0.8035 | 0.8036 | 0.8 to 2.3 | stays inside |
| `outer_shine` | 0.01619 | 0.016189 | 0.002 to 0.019 | stays inside |
| `planet_binary_suppression` | 0.2151 | 0.215 | 0.28 to 0.38 | **further out** |
| `planet_giant_metallicity_slope` | 1.1 | 1.097 | 0.9 to 1.5 | stays inside |
| `planet_giants_2_8` | 13.104 | 13.097 | 12.3 to 16.1 | stays inside |
| `planet_giants_8_32` | 6.566 | 6.567 | 6.5 to 11.9 | stays inside |
| `planet_hill_median` | 16.5961 | 16.5965 | 15 to 30 | stays inside |
| `planet_outer_larger` | 0.58613 | 0.58611 | 0.55 to 0.75 | stays inside |
| `planet_radius_valley` | 0.42738 | 0.42739 | 0 to 0.5 | stays inside |
| `tail_decline` | 0.29606 | 0.29605 | 0.292 to 0.396 | stays inside |
| `total_mass_12kpc` | 7.128 | 7.127 | 5.2 to 6.85 | outside, no further |
| `world_bryson` | 0.175 | 0.1749 | 0.16 to 1.5 | stays inside |
| `world_envelope_median` | 0.01314 | 0.01317 | 0.003 to 0.03 | stays inside |
| `world_galilean` | 0.05831 | 0.05829 | 0 to 0.38 | stays inside |
| `world_rocky_large` | 0.02253 | 0.02254 | 0 to 0.1 | stays inside |
| `world_rocky_small` | 0.88343 | 0.88339 | 0.6 to 1 | stays inside |

### Every row that left its range or moved further out

| Row | v33 | v34 | Published range | | Distance out grew by, of the range's width | Already pending |
|---|---|---|---|---|---|---|
| `galex_fuv_high` | 375.6 | 292.8 | 309 to 599 | **left its range** | 5.6% | yes |
| `ir_dust_power_per_hydrogen` | 3.872 | 4.306 | 2.8 to 4 | **left its range** | 26% | yes |
| `ir_dust_temperature_inner` | 24.31 | 26.21 | 22 to 26 | **left its range** | 5.1% | yes |
| `lines_wim_n_ii_rise_1kpc` | 1.311 | 1.266 | 1.3 to 5 | **left its range** | 0.92% | yes |
| `pillar_aspect` | 0.1669 | 0.1559 | 0.16 to 0.28 | **left its range** | 3.4% | yes |
| `dust_gc_extinction_ks` | 3.255 | 3.295 | 2.32 to 2.52 | **further out** | 20% | yes |
| `dust_hydrogen_per_reddening_reddened` | 8.361e+21 | 8.384e+21 | 5.45e+21 to 6.15e+21 | **further out** | 3.2% | yes |
| `field_rm_polar_symmetric` | 0.02995 | 0.02965 | 2.72 to 3.58 | **further out** | 0.035% | yes |
| `field_synchrotron_index` | 3.1749 | 3.175 | 2.65 to 2.87 | **further out** | 0.057% | yes |
| `globulette_planetary_share` | 0.4519 | 0.447 | 0.5 to 1 | **further out** | 0.98% | yes |
| `haslam_plane_outer` | 41.77 | 42.73 | 17 to 28.4 | **further out** | 8.4% | yes |
| `ir_dust_temperature_outer` | 15.63 | 16.03 | 12.4 to 15.4 | **further out** | 13% | yes |
| `ir_dust_temperature_solar` | 19.49 | 20.14 | 16.6 to 18.6 | **further out** | 32% | yes |
| `outside_abs_mag_b` | -20.697 | -20.698 | -20.66 to -20.06 | **further out** | 0.087% | no |
| `outside_color_bv` | 0.6168 | 0.6167 | 0.7 to 0.9 | **further out** | 0.038% | no |
| `outside_color_gr` | 0.5136 | 0.5135 | 0.65 to 0.81 | **further out** | 0.048% | no |
| `outside_color_uv` | 0.6229 | 0.6227 | 0.91 to 1.31 | **further out** | 0.035% | no |
| `planet_binary_suppression` | 0.2151 | 0.215 | 0.28 to 0.38 | **further out** | 0.053% | no |
| `rosat_r12_mid_inner` | 551.7 | 555.2 | 175 to 377 | **further out** | 1.7% | yes |
| `rosat_r12_plane_inner` | 465.4 | 496.1 | 107 to 267 | **further out** | 19% | yes |
| `rosat_r12_plane_outer` | 548.4 | 559.7 | 186 to 394 | **further out** | 5.4% | yes |
| `rosat_r45_high` | 214.6 | 214.8 | 87.8 to 166 | **further out** | 0.26% | yes |
| `rosat_r45_mid_inner` | 860.4 | 865.7 | 250 to 464 | **further out** | 2.5% | yes |
| `rosat_r45_plane_inner` | 383.5 | 402.7 | 160 to 300 | **further out** | 14% | yes |
| `rosat_r45_plane_outer` | 129.7 | 193.5 | 51.2 to 100 | **further out** | 1.3e+02% | yes |
| `rosat_r67_high` | 175.8 | 175.9 | 91.7 to 170 | **further out** | 0.12% | yes |
| `rosat_r67_mid_inner` | 505.5 | 510 | 184 to 342 | **further out** | 2.9% | yes |
| `sky_coalsack` | 0.7804 | 0.8228 | 0.2 to 0.7 | **further out** | 8.5% | yes |
| `sky_longitude_030` | 21.7075 | 21.707 | 21.85 to 22.65 | **further out** | 0.061% | yes |
| `sky_ophiuchus_split` | 2.032 | 2.071 | 0.6 to 1.8 | **further out** | 3.3% | no |
| `turb_atomic_sightline_scatter_low` | 0.126413459262602 | 0.126413459262602 | 0.21 to 0.27 | **further out** | 4.6e-14% | yes |
| `turb_warm_ionised_em_mean` | 0.2467 | 0.2484 | 0.126 to 0.166 | **further out** | 4.1% | yes |
| `turb_warm_ionised_em_width` | 0.3459 | 0.3465 | 0.17 to 0.21 | **further out** | 1.6% | yes |
| `wmap23_plane_outer` | 2078 | 2315 | 833 to 1550 | **further out** | 33% | yes |

`planet_binary_suppression`, the four `outside_` rows and `sky_ophiuchus_split` are not marked pending. All
six already missed in v33.

### Every other moved row

<details><summary>Table</summary>

| Row | v33 | v34 | Published range | |
|---|---|---|---|---|
| `atomic_outer_scale_length` | 3.79580106288567 | 3.79580106288567 | 3.25 to 4.25 | stays inside |
| `cmz_molecular_mass` | 4.17394e+07 | 4.173938e+07 | 2e+07 to 6e+07 | stays inside |
| `cmz_positive_longitude_share` | 0.729737 | 0.72974 | 0.65 to 0.85 | stays inside |
| `cometary_count` | 8.857 | 14.03 | 4 to 36 | stays inside |
| `cometary_tail` | 1.192 | 1.321 | 2 to 8 | outside, no further |
| `cr_proton_index_inner` | -0.11268 | -0.11271 | -0.164 to -0.024 | stays inside |
| `cr_proton_index_outer` | 0.19844 | 0.19842 | 0.135 to 0.275 | stays inside |
| `cr_proton_ring_12_25kpc` | 0.587 | 0.5872 | 0.49 to 0.62 | stays inside |
| `cr_proton_ring_6_8kpc` | 1.384 | 1.388 | 1.12 to 1.41 | stays inside |
| `dense_gas_star_formation_rate` | 1.678 | 2.411 | 1.46 to 2.7 | stays inside |
| `dust_gas_to_dust_gradient` | 0.09523 | 0.09617 | 0.062 to 0.132 | stays inside |
| `dust_gas_to_dust_solar` | 123.5 | 122.6 | 100 to 150 | stays inside |
| `dust_hydrogen_per_reddening_low_column` | 7.9274e+21 | 7.9271e+21 | 7.92e+21 to 9.68e+21 | stays inside |
| `dust_midplane_extinction_solar` | 0.6052 | 0.6102 | 0.47 to 2.35 | stays inside |
| `field_rm_polar_antisymmetric` | 3.2587 | 3.259 | 2.72 to 3.58 | stays inside |
| `field_synchrotron_index_high` | 3.2211 | 3.2213 | 3.14 to 3.3 | stays inside |
| `hii_leak_fraction` | 0.45 | 0.4702 | 0.4 to 0.55 | stays inside |
| `hii_optically_thin_fraction` | 0.4049 | 0.4187 | 0.23 to 0.5 | stays inside |
| `hii_shell_thickness` | 0.2986 | 0.3022 | 0.2 to 0.4 | stays inside |
| `inner_warm_ionised_mass_3kpc` | 3.518e+07 | 3.663e+07 | 2.95e+07 to 1.18e+08 | stays inside |
| `ir_dirbe_100um_per_hydrogen` | 0.5119 | 0.5701 | 0.49 to 0.73 | stays inside |
| `ir_dirbe_12um_per_hydrogen` | 0.01558 | 0.01735 | 0.0203 to 0.0377 | outside, no further |
| `ir_dirbe_240um_per_hydrogen` | 0.6719 | 0.6949 | 0.67 to 1.01 | stays inside |
| `lines_diffuse_h_alpha_share` | 0.2951 | 0.3213 | 0.2 to 0.55 | stays inside |
| `lines_hii_n_ii_h_alpha` | 0.211 | 0.2231 | 0.2 to 0.4 | stays inside |
| `lines_hii_o_iii_h_alpha` | 0.1234 | 0.09322 | 0.09 to 0.36 | stays inside |
| `lines_hii_rim_bounded_over_thin` | 4.11 | 3.911 | 1.5 to 1e+06 | stays inside |
| `lines_hii_rim_contrast` | 5.33 | 5.102 | 1.5 to 1e+06 | stays inside |
| `lines_hii_s_ii_h_alpha` | 0.05821 | 0.07 | 0.06 to 0.14 | comes inside |
| `lines_hii_temperature` | 7202 | 7178 | 5000 to 8000 | stays inside |
| `lines_sky_em_sinb_log_mean` | 0.3688 | 0.2562 | 0 to 0.3 | comes inside |
| `lines_sky_em_sinb_log_sigma` | 0.2081 | 0.1925 | 0.1 to 0.4 | stays inside |
| `lines_sky_h_alpha_sinb` | 1.001 | 0.7498 | 0.34 to 1.36 | stays inside |
| `lines_wim_n_ii_h_alpha` | 0.3003 | 0.3306 | 0.3 to 1 | stays inside |
| `lines_wim_o_iii_h_alpha` | 0.08024 | 0.07724 | 0.03 to 0.09 | stays inside |
| `lines_wim_o_iii_h_alpha_1kpc` | 0.007434 | 0.007423 | 0 to 0.02 | stays inside |
| `lines_wim_o_iii_h_alpha_400pc` | 0.02293 | 0.02224 | 0.015 to 0.035 | stays inside |
| `lines_wim_over_hii_o_iii` | 0.65 | 0.8286 | 0.05 to 1 | stays inside |
| `lines_wim_recombinations` | 3.059e+06 | 3.062e+06 | 2.7e+06 to 6e+06 | stays inside |
| `lines_wim_s_ii_h_alpha_1kpc` | 0.1962 | 0.2237 | 0.2 to 0.4 | comes inside |
| `lines_wim_s_ii_n_ii` | 0.6001 | 0.6348 | 0.4 to 1 | stays inside |
| `lines_wim_s_plus_fraction` | 0.6763 | 0.6778 | 0.45 to 0.8 | stays inside |
| `local_bubble_shell_mass` | 655217 | 655218 | 5.3e+05 to 6.7e+05 | stays inside |
| `molecular_fwhm_outer` | 160.3 | 159.9 | 144 to 216 | stays inside |
| `molecular_fwhm_solar` | 134.4 | 134.1 | 102 to 138 | stays inside |
| `molecular_mass` | 1.027103e+09 | 1.027102e+09 | 7e+08 to 1.3e+09 | stays inside |
| `pillar_count` | 17.06 | 16.73 | 3 to 18 | stays inside |
| `pillar_forming_star_share` | 0.008588 | 0.03797 | 0.15 to 0.34 | outside, no further |
| `pillar_length` | 1.154 | 1.117 | 0.6 to 3 | stays inside |
| `pillar_rim_brightness` | 16.28 | 6.726 | 1.2 to 22.1 | stays inside |
| `pillar_rim_density` | 330.5 | 363.8 | 164 to 872 | stays inside |
| `pillar_width` | 0.1668 | 0.1491 | 0.13 to 0.46 | stays inside |
| `scattering_100um_b` | 4.576 | 4.361 | 1 to 4.5 | comes inside |
| `scattering_colour_rb` | 1.563 | 1.601 | 1.6 to 2.6 | comes inside |
| `scattering_h_alpha_share` | 0.3586 | 0.2795 | 0.11 to 0.27 | outside, no further |
| `scattering_share_high_latitude` | 0.1194 | 0.1164 | 0.1 to 0.2 | stays inside |
| `snr_collapse_to_thermonuclear` | 3.501 | 3.462 | 2.5 to 5 | stays inside |
| `snr_count_catalogue` | 28 | 36 | 28 to 112 | stays inside |
| `snr_count_total` | 5003 | 5112 | 2400 to 5600 | stays inside |
| `snr_diameter_geomean` | 13.39 | 12.85 | 10.8 to 21.1 | stays inside |
| `snr_hot_volume_share` | 0.2491 | 0.2058 | 0.1 to 0.4 | stays inside |
| `snr_rate_per_century` | 2.408 | 2.387 | 1.2 to 3.4 | stays inside |
| `snr_sigma_d_slope` | 3.838 | 3.186 | 2.4 to 5.4 | stays inside |
| `snr_sii_halpha` | 0.705 | 0.7053 | 0.4 to 2 | stays inside |
| `turb_cirrus_contrast` | 0.11366 | 0.113664 | 0.25 to 0.45 | outside, no further |
| `turb_molecular_pdf_width_giant` | 0.5184 | 0.5183 | 0.47 to 0.59 | stays inside |
| `turb_warm_ionised_sightline_scatter` | 0.2098 | 0.2019 | 0.12 to 0.22 | stays inside |
| `turb_warm_ionised_structure_slope` | 0.72297 | 0.72301 | 0.567 to 0.767 | stays inside |
| `warm_ionised_mass` | 1.83e+09 | 1.829e+09 | 1.13e+09 to 2.6e+09 | stays inside |
| `warm_ionised_midplane_density_solar` | 0.01243 | 0.01247 | 0.0109 to 0.015 | stays inside |
| `warm_ionised_perpendicular_column` | 21.13 | 21.12 | 18 to 26 | stays inside |
| `warm_ionised_temperature_1kpc` | 9468.4 | 9468.2 | 9000 to 1.2e+04 | stays inside |
| `warm_ionised_temperature_midplane` | 6799 | 6922 | 6000 to 8000 | stays inside |
| `co_centre` | 156 | 156.9 | 78 to 162 | stays inside |
| `co_plane_inner` | 27.41 | 27.45 | 19 to 39.4 | stays inside |
| `fermi_bubble_gamma_index` | 1.999 | 1.992 | 1.8 to 2.2 | stays inside |
| `fermi_bubble_gamma_intensity` | 5.888e-07 | 6.203e-07 | 4.66e-07 to 7.75e-07 | stays inside |
| `fermi_bubble_gamma_latitude` | 51 | 50.5 | 50 to 58 | stays inside |
| `fermi_bubble_gamma_luminosity` | 5.299e+37 | 5.62e+37 | 3.5e+37 to 6.8e+37 | stays inside |
| `gamma_high` | 5.662e-12 | 5.903e-12 | 4.41e-12 to 8.19e-12 | stays inside |
| `gamma_index_plane_inner` | 2.598 | 2.593 | 2.4 to 2.6 | stays inside |
| `gamma_index_plane_outer` | 2.798 | 2.797 | 2.55 to 2.75 | outside, no further |
| `gamma_mid_outer` | 2.013e-11 | 2.041e-11 | 1.43e-11 to 2.65e-11 | stays inside |
| `gamma_plane_inner` | 4.137e-10 | 4.297e-10 | 2.71e-10 to 5.03e-10 | stays inside |
| `gamma_plane_outer` | 8.486e-11 | 8.539e-11 | 5.95e-11 to 1.11e-10 | stays inside |
| `haslam_mid_outer` | 6.511 | 6.485 | 4.16 to 7.72 | stays inside |
| `haslam_plane_inner` | 327.7 | 319 | 161 to 269 | outside, no further |
| `wmap23_mid_outer` | 218 | 212.6 | 179 to 333 | stays inside |
| `wmap23_plane_inner` | 3.02e+04 | 2.812e+04 | 8050 to 1.5e+04 | outside, no further |
| `galex_fuv_mid_inner` | 5140 | 3480 | 1790 to 3330 | outside, no further |
| `galex_fuv_mid_outer` | 3492 | 2432 | 1110 to 2070 | outside, no further |
| `galex_fuv_upper` | 987.5 | 698.6 | 603 to 1130 | stays inside |
| `galex_nuv_high` | 775.8 | 701.3 | 490 to 926 | stays inside |
| `galex_nuv_mid_inner` | 6733 | 5897 | 1760 to 3260 | outside, no further |
| `galex_nuv_mid_outer` | 4033 | 3093 | 1310 to 2450 | outside, no further |
| `galex_nuv_plane_outer` | 7362 | 5617 | 2320 to 4300 | outside, no further |
| `galex_nuv_upper` | 1711 | 1481 | 703 to 1320 | outside, no further |
| `hard_ridge_far` | 0.1293 | 0.1194 | 0 to 0.18 | stays inside |
| `hard_ridge_field` | 5.121 | 6.406 | 4.97 to 9.23 | stays inside |
| `hard_ridge_latitude` | 0.3504 | 0.3496 | 0.223 to 0.415 | stays inside |
| `hard_ridge_sides` | 7.882 | 8.149 | 5.67 to 10.5 | stays inside |
| `rosat_r12_high` | 812.9 | 813 | 494 to 940 | stays inside |
| `rosat_r12_mid_outer` | 643.8 | 639.1 | 217 to 445 | outside, no further |
| `rosat_r45_mid_outer` | 112.2 | 94.15 | 66.1 to 127 | stays inside |
| `rosat_r67_mid_outer` | 130.6 | 120.6 | 84 to 156 | stays inside |
| `rosat_r67_plane_inner` | 494.2 | 483.8 | 251 to 465 | outside, no further |
| `rosat_r67_plane_outer` | 113.4 | 140.2 | 76.3 to 142 | stays inside |
| `og_lmc_bv` | 0.511505 | 0.51151 | 0.41 to 0.61 | stays inside |
| `og_lmc_v` | 0.3648 | 0.3649 | 0.1 to 0.7 | stays inside |
| `og_m31_bv` | 0.946587 | 0.946589 | 0.82 to 1.02 | stays inside |
| `og_m31_v` | 3.52371 | 3.52372 | 3.14 to 3.74 | stays inside |
| `og_m33_bv` | 0.579045 | 0.579046 | 0.45 to 0.65 | stays inside |
| `og_m33_v` | 5.793169 | 5.793173 | 5.42 to 6.02 | stays inside |
| `og_smc_bv` | 0.454537 | 0.454538 | 0.35 to 0.55 | stays inside |
| `og_smc_v` | 2.24158 | 2.24159 | 1.95 to 2.55 | stays inside |
| `og_dwarfs_median_dv` | 0.030127515 | 0.03012752 | 0 to 0.1 | stays inside |
| `og_igl_r` | 7.75315373 | 7.75315372 | 6.35 to 8.59 | stays inside |
| `outside_abs_mag_ks` | -22.1086 | -22.1087 | -22.58 to -22.08 | stays inside |
| `outside_abs_mag_v` | -21.3138 | -21.3143 | -21.55 to -20.95 | stays inside |
| `outside_absorbed_fraction` | 0.1314 | 0.1311 | 0.12 to 0.22 | stays inside |
| `outside_arm_interarm_ks` | 1.2737 | 1.2739 | 1.2 to 2 | stays inside |
| `outside_bulge_bar_share_ks` | 0.2698 | 0.2699 | 0.1 to 0.3 | stays inside |
| `outside_faceon_dimming_v` | 0.1695 | 0.1693 | 0.02 to 0.15 | outside, no further |
| `outside_sb_r0_b` | 23.374 | 23.373 | 23.1 to 23.9 | stays inside |
| `outside_sb_r0_i` | 21.9454 | 21.9453 | 21.9 to 22.7 | stays inside |
| `outside_sb_r0_v` | 22.8221 | 22.8219 | 22.7 to 23.4 | stays inside |
| `outside_scale_length_ks` | 2.35208 | 2.35206 | 2.25 to 2.8 | stays inside |
| `outside_scale_length_ratio_bk` | 1.162 | 1.161 | 1 to 1.9 | stays inside |
| `outside_scale_length_v` | 2.6264 | 2.6258 | 2.4 to 3.1 | stays inside |
| `sky_aquila_rift` | 0.9434 | 0.99 | 0.5 to 1.5 | stays inside |
| `sky_cosecant_s10` | 48.79 | 48.68 | 30 to 50 | stays inside |
| `sky_dgl_share` | 0.2733 | 0.2751 | 0.2 to 0.35 | stays inside |
| `sky_inner_anticentre_bv` | 0.4205 | 0.4134 | 0.3 to 0.7 | stays inside |
| `sky_integrated_v` | -6.789 | -6.766 | -6.84 to -6.44 | stays inside |
| `sky_latitude_00_02` | 21.92 | 21.95 | 21.7 to 22.3 | stays inside |
| `sky_latitude_02_05` | 21.91 | 21.92 | 21.66 to 22.26 | stays inside |
| `sky_latitude_05_10` | 22.01 | 22.04 | 21.79 to 22.39 | stays inside |
| `sky_latitude_10_15` | 22.33 | 22.34 | 22.12 to 22.72 | stays inside |
| `sky_latitude_15_20` | 22.61 | 22.62 | 22.39 to 22.99 | stays inside |
| `sky_latitude_20_30` | 22.881 | 22.883 | 22.74 to 23.34 | stays inside |
| `sky_latitude_30_40` | 23.235 | 23.238 | 23.09 to 23.69 | stays inside |
| `sky_latitude_40_50` | 23.493 | 23.492 | 23.34 to 23.94 | stays inside |
| `sky_latitude_50_60` | 23.66 | 23.658 | 23.5 to 24.1 | stays inside |
| `sky_latitude_60_70` | 23.743 | 23.745 | 23.62 to 24.22 | stays inside |
| `sky_latitude_70_80` | 23.82 | 23.83 | 23.7 to 24.3 | stays inside |
| `sky_latitude_80_90` | 23.86 | 23.87 | 23.82 to 24.42 | stays inside |
| `sky_longitude_000` | 21.94 | 21.95 | 21.54 to 22.34 | stays inside |
| `sky_longitude_060` | 21.83 | 21.87 | 21.42 to 22.22 | stays inside |
| `sky_longitude_090` | 21.99 | 22.03 | 21.68 to 22.48 | stays inside |
| `sky_longitude_120` | 22.16 | 22.21 | 22.11 to 22.91 | stays inside |
| `sky_longitude_150` | 22.21 | 22.24 | 22.01 to 22.81 | stays inside |
| `sky_longitude_180` | 22.11 | 22.13 | 21.75 to 22.55 | stays inside |
| `sky_longitude_210` | 22.05 | 22.08 | 21.55 to 22.35 | stays inside |
| `sky_longitude_240` | 21.88 | 21.92 | 21.48 to 22.28 | stays inside |
| `sky_longitude_270` | 21.74 | 21.71 | 21.13 to 21.93 | stays inside |
| `sky_longitude_300` | 21.423 | 21.416 | 21.16 to 21.96 | stays inside |
| `sky_longitude_330` | 21.45 | 21.41 | 21.34 to 22.14 | stays inside |
| `sky_plane_bv` | 0.9071 | 0.9101 | 0.89 to 1.09 | stays inside |
| `sky_plane_pole_ratio` | 6.025 | 5.98 | 5 to 10 | stays inside |
| `sky_plane_v` | 21.91 | 21.93 | 21.7 to 22.3 | stays inside |
| `sky_polar_bv` | 0.681 | 0.6811 | 0.7 to 0.86 | outside, no further |
| `sky_poles_v` | 23.86 | 23.87 | 23.8 to 24.4 | stays inside |
| `sky_south_minus_north` | -0.2125 | -0.2274 | -0.4 to -0.1 | stays inside |

</details>

## Reproduce

`gx_stats star-formation` prints the new rows galaxy by galaxy, with the expected values and both no-arms
checks. `gx_stats scorecard all` writes `reports/rust-scorecard.json`. The turning test and the per-arm
numbers came from a one-off probe that is not in the repository.
