# A reference for the view from outside the Milky Way

Research for [#27](https://github.com/astraea-oss/GalaxySim/issues/27) (map: [#3](https://github.com/astraea-oss/GalaxySim/issues/3)).
Researched 2026-12-19. All values were read from the arXiv abstract pages or the arXiv/ar5iv full text of the cited papers. Derived numbers (marked **derived**) are my arithmetic on those values, and the arithmetic is shown.

## Answer in one paragraph

Nobody has seen the Milky Way from outside, so every "outside view" number is an inference. They come in two families. (1) **Analogue predictions**: the Milky Way's integrated magnitudes and colours, inferred from SDSS/GALEX/2MASS/WISE galaxies that match its stellar mass, SFR, bulge fraction, scale length and bar. The best set is **Fielder et al. 2021** (FUV to W4, face-on b/a ≈ 0.9, with dust as observed), which supersedes **Licquia, Newman & Brinchmann 2015** for optical colour. (2) **Inside-out reconstructions**: local face-on surface brightness at the solar circle (**Melchior, Combes & Gould 2007**; Flynn et al. 2006), disc scale lengths from a meta-analysis (**Licquia & Newman 2016**), a radiative-transfer model of stars and dust fitted to all-sky maps (**Natale et al. 2022**), and the NIR arm/interarm ratio (**Drimmel & Spergel 2001**). Both families agree well. An exponential disc built from Fielder's B, V and I magnitudes and Licquia's scale length predicts face-on B, V and I surface brightness at R₀ within 0.0–0.7 mag of Melchior and Flynn (§4). Recommended scorecard targets are in the table below. Every target is **model-dependent**: the analogue values rely on a Copernican assumption, and the inside-out values on extinction corrections. Score them with wide tolerances, as range checks. **No real face-on image of the Milky Way exists to bundle.** Images of analogue galaxies can be bundled from SDSS (CC BY; data public domain), Legacy Surveys (CC BY 4.0) and IRSA/S4G (CC0), but a picture of NGC X is a style reference, not a target.

## Proposed scorecard targets (group: `outside_view`)

Conventions: the scorecard row holds `reference` and `accepted` range. Unless noted, the tolerance is the published 1σ, rounded up, and **at least ±0.1 mag** for any magnitude so that bandpass and aperture details do not dominate. The measurement column says what the sim must render.

| key | Quantity | Reference | Accepted | Source | What the sim measures |
|---|---|---|---|---|---|
| `mw_abs_mag_B` | M_B (Vega), face-on, dust included | −20.36 | −20.36 ± 0.30 | Fielder+21 Tab. A3 (−19.59 ± 0.25 − 5 log h, at h = 0.7) | integrated B flux from a face-on observer at ≥ 100 kpc |
| `mw_abs_mag_V` | M_V (Vega) | −21.25 | ± 0.30 | Fielder+21 Tab. A3 (−20.48 ± 0.24) | integrated V |
| `mw_abs_mag_Ks` | M_Ks (AB) | −22.33 | ± 0.25 | Fielder+21 Tab. A3 (−21.56 ± 0.20) | integrated K; least dust-sensitive, so the best check of stellar mass-to-light |
| `mw_color_BV` | B−V (Vega), integrated | 0.80 | ± 0.10 | Fielder+21 Tab. A2 (0.80 ± 0.05) | integrated colour; tolerance doubled for model systematics |
| `mw_color_gr` | g−r (AB), integrated | 0.73 | ± 0.08 | Fielder+21 Tab. A1 (0.73 ± 0.04); LNB15: 0.682 +0.066/−0.056 | integrated colour, needs an SDSS g, r response or a UBVRI → ugriz transform |
| `mw_color_UV` | U−V (Vega) | 1.11 | ± 0.20 | Fielder+21 Tab. A2 (1.11 ± 0.12) | sensitive to young stars and dust together |
| `mw_color_NUVr` | NUV−r (AB) | 3.60 | ± 0.60 | Fielder+21 Tab. A1 (3.60 ± 0.38) | only if the sim gains a NUV band; strong test of SFR and attenuation |
| `mw_disc_scale_length_opt` | disc scale length, optical | 2.71 kpc | 2.4–3.1 kpc | Licquia & Newman 2016 (2.71 +0.22/−0.20) | exponential fit to the face-on V (or R) radial profile, outside the bar (R ≳ 5 kpc) |
| `mw_disc_scale_length_ir` | disc scale length, NIR | 2.51 kpc | 2.25–2.8 kpc | Licquia & Newman 2016 (2.51 +0.15/−0.13) | same fit in K |
| `mw_scale_length_ratio_BK` | h_B / h_K | 1.45 | 1.0–1.9 | Natale+22 (3.2 ± 0.9 / 2.2 ± 0.6 kpc); LN16 finds the visible/IR ratio "very similar" to external spirals | dust + age gradient makes blue discs look longer; ratio of the two fits above |
| `mw_sb_R0_faceon_B` | face-on μ_B at the solar circle | 23.5 mag arcsec⁻² | 23.1–23.9 | Melchior+07 Tab. 6: 23.49 (Hipparcos, corrected), 23.51 (USNO), 23.09 (Pioneer); van der Kruit 1986: 23.8 ± 0.1 | mean face-on surface brightness in an annulus 7.5–8.9 kpc, all azimuths |
| `mw_sb_R0_faceon_V` | face-on μ_V at R₀ | 23.0 | 22.7–23.4 | Melchior+07: 23.10 (corrected direct), 23.33 (indirect); Flynn+06 (via Melchior): 22.93 | same annulus |
| `mw_sb_R0_faceon_I` | face-on μ_I at R₀ | 22.3 | 21.9–22.7 | Melchior+07: 22.44 (I_C corrected), 22.63 (indirect); Flynn+06: 22.03 | same annulus |
| `mw_arm_interarm_K` | stellar arm/interarm surface-brightness ratio, K | 1.32 | 1.2–2.0 | Drimmel & Spergel 2001 §4.3 (1.32 in K, 1.2 in J); upper end from S4G 3.6 µm (Elmegreen+11) | azimuthal max/min of face-on K brightness along the arms at R ≈ 5–9 kpc |
| `mw_dust_absorbed_fraction` | fraction of stellar luminosity absorbed by dust | 0.16 | 0.12–0.22 | Natale+22 §6.1.1 (16 ± 1%) | (intrinsic − escaping stellar luminosity) / intrinsic, summed over all directions; inclination-independent energy balance |
| `mw_faceon_dimming_R0_V` | face-on V dimming at the solar circle | 0.06 mag | 0.02–0.15 | Melchior+07 Tab. 1 (23.37 with dust vs 23.31 without); total disc thickness ≈ 0.12 mag A_V (§2.1.1, fn. 3) | μ_V(R₀) rendered with dust minus without dust |
| `mw_bulge_bar_fraction` | bulge (+ bar) share of light | B/T = 0.16 | 0.10–0.30 | LN16 / Fielder+21 input (0.16 ± 0.03, r-band photometric); BHG16 §4.2.4: bulge mass / total stellar mass 0.3 ± 0.06 | light within the bulge/bar region over the total, K band; the two definitions differ (see §3) |

Optional, lower confidence:

| key | Quantity | Reference | Source | Note |
|---|---|---|---|---|
| `mw_central_sb_B` | face-on central disc μ₀,B | ~20.6 mag arcsec⁻² (**derived**, §4) | Fielder M_B, LN16 h, B/T | ~1 mag brighter than Freeman's (1970) 21.65 ± 0.3 for typical spirals, consistent with the compact disc. The bar replaces the inner disc, so score the outer-disc extrapolation, not the pixel at R = 0 |
| `mw_halpha_lum` | dust-corrected Hα luminosity | ~3 × 10⁴¹ erg s⁻¹ (**derived**) | SFR 1.65 ± 0.19 M☉ yr⁻¹ (BHG16 §2.2) with the Kennicutt & Evans 2012 (ARA&A 50, 531) Hα calibration log SFR = log L_Hα − 41.27. The constant was confirmed only via citing papers, and its IMF label (Kroupa vs Chabrier, which differ little) was not read from Table 1; verify | SFR estimates range 1.25 (Natale+22) to 1.65; ±40% |
| `mw_attenuation_inclination_B` | B dimming, face-on → edge-on disc | +0.2 → +1.1 mag (typical spiral) | Driver+07 abstract | MW is less opaque than the typical MGC disc (see §3), so expect the low side; use as an upper bound |

## 1. Analogue predictions of integrated light

### Fielder et al. 2021 (the primary source)

Fielder, Newman, Andrews, Zasowski, Boardman, Licquia, Masters & Salim 2021, MNRAS 508, 4459, "Constraining the Milky Way's Ultraviolet to Infrared SED with Gaussian Process Regression", [arXiv:2106.14900](https://arxiv.org/abs/2106.14900), DOI 10.1093/mnras/stab2618. **Licence: CC BY-SA 4.0** (arXiv).

- Method: Gaussian process regression trained on ~external galaxy photometry (SDSS, GALEX, 2MASS, WISE), predicting the Milky Way at its own property values.
- Inputs (§2.3): M* = 5.48 +1.18/−0.94 × 10¹⁰ M☉; SFR 1.65 ± 0.19 M☉ yr⁻¹; B/T 0.16 ± 0.03; disc scale length 2.48 +0.14/−0.15 kpc; bar vote fraction 0.3–0.6; R₀ = 8.178 kpc.
- **Inclination: face-on, b/a drawn from 0.8–1.0.** No internal dust correction is applied. These are what a face-on outside observer sees, dust included, which is exactly the sim's measurement.
- Conventions: AB for SDSS/GALEX/2MASS/WISE, **Vega for UBVRI**; absolute magnitudes are M − 5 log h (H₀ = 100 h). Rest frame z = 0. Colours use SDSS model magnitudes, absolute magnitudes use cmodel.

Selected values (Tables A1–A3; uncertainties are 1σ):

| | value | | value |
|---|---|---|---|
| M_FUV − 5 log h | −16.34 ± 0.66 | FUV−r | 4.24 ± 0.59 |
| M_NUV | −17.12 ± 0.49 | NUV−r | 3.60 ± 0.38 |
| M_u | −18.53 ± 0.33 | u−r | 2.14 ± 0.14 |
| M_g | −19.91 ± 0.24 | g−r | 0.73 ± 0.04 |
| M_r | −20.68 ± 0.53 | r−i | 0.30 ± 0.03 |
| M_i | −20.95 ± 0.21 | i−z | 0.27 ± 0.03 |
| M_z | −21.34 ± 0.24 | U−B | 0.30 ± 0.08 |
| M_U | −19.47 ± 0.39 | B−V | 0.80 ± 0.05 |
| M_B | −19.59 ± 0.25 | U−V | 1.11 ± 0.12 |
| M_V | −20.48 ± 0.24 | V−R | 0.54 ± 0.03 |
| M_R | −20.91 ± 0.21 | R−I | 0.60 ± 0.04 |
| M_I | −21.65 ± 0.20 | J−r | −0.89 ± 0.11 |
| M_J | −21.65 ± 0.20 | H−r | −1.11 ± 0.14 |
| M_H | −21.75 ± 0.21 | Ks−r | −0.78 ± 0.15 |
| M_Ks | −21.56 ± 0.20 | W1−W2 | −0.57 ± 0.08 |
| M_W1 | −21.80 ± 0.30 | W2−W3 | 0.91 ± 0.33 |
| M_W3 | −22.21 ± 0.48 | W3−W4 | 0.40 ± 0.49 |
| M_W4 | −22.39 ± 0.67 | | |

Check before use: M_I and M_J both read −21.65 ± 0.20 in the ar5iv rendering of Table A3. Confirm against the journal PDF before encoding M_I or M_J. The scorecard rows above avoid both.

The tables also give partial derivatives with respect to each input. These let the scorecard **re-centre a target on the sim's own inputs** instead of the literature MW. For example, ∂(B−V)/∂(log M*) = 0.17, ∂(B−V)/∂(log SFR) = −0.16, ∂(B−V)/∂(B/T) = 0.08. The ∂/∂(b/a) columns give inclination slopes at b/a = 0.9 (e.g. ∂M_B/∂(b/a) = −0.58: B dims as the disc tilts). The paper warns that colour changes non-linearly for highly inclined discs, so do not extrapolate to edge-on. It says only qualitatively that edge-on views are fainter in UV/optical and brighter in IR.

Fielder et al. find the MW in the star-forming region of UV and IR diagnostic diagrams, though optical colour-mass work had placed it in the green valley (abstract).

### Licquia, Newman & Brinchmann 2015 (optical colour, earlier)

ApJ 809, 96, [arXiv:1508.04446](https://arxiv.org/abs/1508.04446). Licence: arXiv non-exclusive distribution 1.0. Abstract: ⁰(g−r) = 0.682 +0.066/−0.056 and ⁰M_r − 5 log h = −21.00 +0.38/−0.37, from SDSS analogues matched on M* and SFR. At h = 0.7 that is M_r = −21.77. The method makes the Copernican assumption explicit. Its g−r agrees with Fielder's 0.73 ± 0.04 within 1σ. Its M_r is 0.3 mag brighter than Fielder's (−20.68 ± 0.53), also within errors, but the two use different magnitude definitions (Fielder: cmodel), and Fielder adds B/T, scale length and bar to the match. Prefer Fielder.

### Bland-Hawthorn & Gerhard 2016 (review)

ARA&A 54, 529, [arXiv:1602.07702](https://arxiv.org/abs/1602.07702). Licence: arXiv non-exclusive 1.0. Table 2 lists "likely values" from SDSS analogues: M_B −20.70, M_V −21.37, M_K not given, g−r 0.65, B−V 0.73, V−R 0.54, R−I 0.58, without uncertainties. The page I read did not state its H₀ convention. Its B−V (0.73) is bluer than Fielder's 0.80; the spread is a fair estimate of systematic uncertainty, hence the ±0.10 tolerance on `mw_color_BV`. It also gives the structural numbers used below: thin disc scale length 2.6 ± 0.5 kpc (§5.1.2), thick disc 2.0 ± 0.2 kpc (§5.2.2), long bar half-length 5.0 ± 0.2 kpc (§4.4), total stellar mass 5 ± 1 × 10¹⁰ M☉, bulge stellar mass 1.4–1.7 × 10¹⁰ M☉, bulge/total stellar mass 0.3 ± 0.06 (§4.2.4).

### Boardman et al. 2020a, 2020b (context, not targets)

- Boardman et al. 2020a, MNRAS 491, 3672, "Milky Way analogues in MaNGA: multiparameter homogeneity and comparison to the Milky Way", [arXiv:1910.12896](https://arxiv.org/abs/1910.12896). Uses the Licquia & Newman 1σ ranges as selection cuts (M* 4.6–7.2 × 10¹⁰ M☉, B/T 0.13–0.19, R_d 2.51–2.93 kpc, SFR 1.46–1.84 M☉ yr⁻¹). Only 15 galaxies pass all four cuts in the parent sample, none in MaNGA, so the final 62 analogues are matched on M* and B/T only. Their disc scale lengths span 1.8–9.6 kpc (median ≈ 4.8 kpc from Table 1) and "largely ... significantly higher than has been calculated for the MW" (§4.3.2). The paper gives no numerical colours or surface brightnesses.
- Boardman et al. 2020b, MNRAS 498, 4943, "Are the Milky Way and Andromeda unusual?", [arXiv:2009.02576](https://arxiv.org/abs/2009.02576). The MW is within 1σ of analogues in SFR and B/T but "atypically compact" in disc scale length, within 2σ of SF- and bulge-selected samples (§3.1, §4). No colour analysis.
- Licquia, Newman & Bershady 2016, ApJ 833, 220, [arXiv:1610.05769](https://arxiv.org/abs/1610.05769): the MW obeys the Tully-Fisher relation, but on the luminosity-velocity-radius relation it is unusually compact; the expected scale length is ~5 kpc, ~1.4σ tension with observation.

**Consequence for the sim:** do not tune the disc to look like a "typical" analogue image. The MW's compact disc (~2.6 kpc) makes it **higher in surface brightness** than most analogues of the same mass. Analogue images are a style reference only.

## 2. Inside-out reconstructions

### Disc scale length: Licquia & Newman 2016

ApJ 831, 71, "Sizing Up the Milky Way", [arXiv:1607.05281](https://arxiv.org/abs/1607.05281). Licence: arXiv non-exclusive 1.0. Bayesian mixture-model meta-analysis of 29 measurements (15 visible, 14 IR): **visible 2.71 +0.22/−0.20 kpc, IR 2.51 +0.15/−0.13 kpc, combined 2.64 ± 0.13 kpc**. The ratio of visible to IR scale length is similar to external spirals. Natale et al. 2022 find 2.2 ± 0.6 kpc (K) and 3.2 ± 0.9 kpc (B) in a radiative-transfer fit. Drimmel & Spergel 2001 use 0.28 R☉ (2.24 kpc at their R☉ = 8 kpc). These are all consistent with LN16 within errors.

How to measure in the sim: fit an exponential to the azimuthally averaged face-on profile. Exclude the bar region (R < 5 kpc, BHG16 §4.4) and the outer disc beyond any break. Choose the fitting range once and record it in the scorecard note, because scale lengths depend strongly on range.

### Local face-on surface brightness: Melchior, Combes & Gould 2007

A&A 462, 965, "The surface brightness of the Galaxy at the solar neighbourhood", [arXiv:astro-ph/0610884](https://arxiv.org/abs/astro-ph/0610884), DOI 10.1051/0004-6361:20066188. Licence: arXiv "assumed 1991–2003" (all rights reserved; cite numbers only).

- Builds the face-on surface brightness at the Sun from Hipparcos plus a spectral library ("synthetic"), and from integrated all-sky data (USNO-A2, Pioneer 10/11, COBE/DIRBE) with cosecant averaging. Assumes h_R = 2.5 kpc, R☉ = 8 kpc.
- Table 6, face-on (mag arcsec⁻²; corrected direct / indirect): U 23.34 / 23.78; **B 23.49 / 23.81; V 23.10 / 23.33**; R_C 22.80 / 23.00; **I_C 22.44 / 22.63**. In L☉ pc⁻²: B 15.5, V 15.1, I_C 13.6 (corrected direct).
- Integrated all-sky estimates are brighter: Pioneer B 23.09, R 22.27; USNO B 23.51, R 22.6. The paper attributes the factor-of-~2 deficit of the Hipparcos synthesis to a local stellar-density minimum (Gould's Belt) (§6). **This matters for the sim: a model without Gould's Belt should land nearer the integrated (brighter) values.**
- Flynn et al. 2006, as tabulated by Melchior: B 23.51, V 22.93, I 22.03.
- van der Kruit 1986: B 23.8 ± 0.1 (Pioneer, no extinction correction).
- Extinction: correction factors ×1.72 in B and ×1.41 in R for the *inside* view (§4). The extinction of the full disc thickness is 0.12 mag in V (§2.1.1, fn. 3). Table 1 (simulation, V): face-on with dust 23.37, face-on without dust 23.31, from the Solar Neighbourhood 23.90. So the **face-on dust dimming at R₀ is only ~0.06 mag in V**, much less than the inside view's correction. Scattered light contributes < 6% (§2.1.3).
- Uncertainties: no formal errors on the Table 6 values. The spread between methods (~0.4 mag in B, ~0.6 mag in I) is the honest uncertainty and sets the accepted ranges above.
- DIRBE face-on totals at R₀ (Table 7, 10⁻⁶ W m⁻²): J 7.50, K 3.74, L 1.31, 4.9 µm 0.50, 60 µm 0.77, 100 µm 1.88, 140 µm 2.81, 240 µm 1.30 (12 and 25 µm affected by zodiacal residuals). These could seed IR face-on targets alongside the dust-emission research; unit conversion to surface brightness needs care and is left to that work.

### Radiative-transfer model of stars and dust: Natale et al. 2022

Natale, Popescu, Rushton, Yang, Thirlwall & Pricopi 2022, MNRAS 509, 2339, "A radiation transfer model for the Milky Way. II", [arXiv:2111.02180](https://arxiv.org/abs/2111.02180), DOI 10.1093/mnras/stab2771. **Licence: CC BY 4.0** (arXiv).

- Axisymmetric stars + dust model fitted to NIR, MIR and submm all-sky maps. This is the closest published analogue of what the sim will do.
- **Absorbed fraction of stellar luminosity: 16 ± 1%** (§6.1.1), lower than M33 (35 ± 3%) and typical of early-type spirals. 71% of the dust luminosity is powered by young stars.
- **Face-on B optical depth τ_B^f(R_in) = 1.48 ± 0.1** at R_in = 4.5 kpc (§6.1.5). Dust mass 4.78 ± 0.06 × 10⁷ M☉; dust disc scale length 5.2 ± 0.8 kpc, scale height 0.14 ± 0.02 kpc.
- Old stellar disc scale length 2.2 ± 0.6 kpc (K), 3.2 ± 0.9 kpc (B); scale height 140 ± 20 pc at centre, 300 ± 20 pc at R☉. Young disc scale length 3.2 ± 0.9 kpc. Inner thin disc within 4.5 kpc. Bulge Sérsic n = 4, R_eff = 0.4 kpc. SFR 1.25 ± 0.2 M☉ yr⁻¹; M* = (4.9 ± 0.3) × 10¹⁰ M☉. MW lies in the green valley of the GAMA spiral main sequence (§7.4).
- Attenuation curves for the MW seen from outside at 56° and 90° (§7.3, eqs. 9–10): at 56° steeper than the Fitzpatrick extinction curve with a similar 2175 Å bump; edge-on flatter and the bump disappears. A good qualitative check for the sim's outside renders: compare the attenuation curve (rendered with dust / without dust, per band) at those two inclinations.
- Model-dependence: axisymmetric (no arms, no bar), and dust geometry from fitting, not observation.

### Arm/interarm contrast

- **Drimmel & Spergel 2001**, ApJ 556, 181, "Three Dimensional Structure of the Milky Way Disk", [arXiv:astro-ph/0101259](https://arxiv.org/abs/astro-ph/0101259). Licence: arXiv "assumed 1991–2003". From DIRBE NIR fits: "the arm–interarm ratio in the NIR surface brightness is 1.2 and 1.32 for J and K respectively" (§4.3); fractional azimuthal variation (Σmax − Σmin)/Σmin = 0.32 (§6.2). Two arms dominate the stars, four arms the dust (traced by H II regions). Later work (Antoja et al. 2011, [arXiv:1106.1170](https://arxiv.org/abs/1106.1170)) treats 1.32 as a lower limit, because the arm scale height in the model was probably underestimated.
- **Elmegreen et al. 2011**, ApJ 737, 32, S4G, [arXiv:1106.4840](https://arxiv.org/abs/1106.4840). Licence: arXiv non-exclusive 1.0. Arm/interarm contrast at 3.6 µm in 46 galaxies, defined A = 2.5 log[2 I_arm / (I_inter1 + I_inter2)] at the arm peak (§4.2, eq. 3). Mean contrasts: flocculent 0.75 ± 0.35 mag (ratio ~2.0), multiple-arm 0.81 ± 0.28 mag (~2.1), grand design 1.14 ± 0.44 mag (~2.9). On 16 galaxies with both: B 0.93 ± 0.32 mag, 3.6 µm 0.99 ± 0.46 mag. (Ratios are my conversion, 10^(0.4A).)
- Bittner et al. 2017, MNRAS 471, 1070 ([arXiv:1706.09904](https://arxiv.org/abs/1706.09904)) re-measure S4G contrasts and find multi-armed and grand-design contrasts similar, flocculent lower.
- The two scales disagree: the MW's 1.32 (0.30 mag) in K versus a typical 2–3 (0.8–1.1 mag) at 3.6 µm in analogues. Part of this is definition (Drimmel & Spergel's ratio is a model amplitude averaged over the arm; Elmegreen's is measured at the arm crest, including young-star light at 3.6 µm). So `mw_arm_interarm_K` takes 1.32 as the floor and ~2 as the ceiling. Measure with Elmegreen's formula in the sim, and record the definition in the scorecard note. **Optical (B, V) contrast should exceed the K contrast** in the sim, because young stars and H II regions sit on the arms and dust lanes darken the inner edge. That ordering is a cheap qualitative check.

### Inclination-dependent attenuation: Driver et al. 2007

MNRAS 379, 1022, "The Millennium Galaxy Catalogue: the B-band attenuation of bulge and disc light", [arXiv:0704.2140](https://arxiv.org/abs/0704.2140). Licence: arXiv "assumed 1991–2003". From 10,095 bulge-disc decompositions with the Tuffs et al. (2004) dust model: **B attenuation 0.2–1.1 mag for discs and 0.8–2.6 mag for bulges**, face-on to edge-on; mean central face-on B opacity of spiral discs **τ_B^f = 3.8 ± 0.7**; 37% of disc and 71% of bulge B photons absorbed. Natale et al.'s MW value (1.48 at 4.5 kpc, a different radius and model) and 16% absorbed fraction suggest the **MW is less dusty than the typical MGC spiral**. Use Driver's numbers as an upper envelope for the sim's inclination sweep (face-on vs edge-on B dimming of the disc ≲ 0.9 mag; bulge dimmed far more than the disc).

## 3. Bulge and bar contribution

Two definitions are in use and must not be mixed:
- **Photometric B/T = 0.16 ± 0.03** (r band, Simard-style bulge-disc decomposition; LN16, adopted by Fielder+21 and the Boardman cuts). An outside observer fitting a 2-component model would get this. In decompositions the bar is usually absorbed into the disc or the bulge, depending on the fit.
- **Mass ratio ~0.3 ± 0.06** for the box/peanut bulge (BHG16 §4.2.4), inside the VVV box ±2.2 × ±1.4 × ±1.2 kpc. Plus a long bar of ~10¹⁰ M☉ out to 5.0 ± 0.2 kpc (BHG16 §4.3–4.4).

Recommendation: score light inside an aperture rather than a decomposition, e.g. the K-band fraction of total light within R < 2.2 kpc. The sim already places the bar and bulge (specs/generator-model.md, Models 10–11), so this is a test of the light model. The accepted range 0.10–0.30 brackets both definitions; narrow it after the first measurement.

## 4. Cross-check: do the analogue and inside-out numbers agree? (derived)

For an exponential disc, μ₀ = M_disc + 21.572 + 2.5 log₁₀(2π h²) with h in pc, and μ(R) = μ₀ + 1.0857 R/h. The constant 21.572 converts L☉ pc⁻² to mag arcsec⁻², and M☉ cancels. Inputs: Fielder M (converted to h = 0.7), disc fraction 1 − B/T = 0.84, h = 2.71 kpc (optical) or 2.51 kpc (K), R₀ = 8.18 kpc.

| Band | M (h = 0.7) | M_disc | μ₀ (derived) | μ(R₀) derived | μ(R₀) observed |
|---|---|---|---|---|---|
| B | −20.36 | −20.18 | 20.6 | 23.8 | 23.1–23.8 (Melchior, vdK) |
| V | −21.25 | −21.07 | 19.7 | 22.9 | 22.93–23.33 |
| I | −22.42 | −22.24 | 18.5 | 21.8 | 22.03–22.63 |
| Ks (AB) | −22.33 | −22.15 | 18.4 | 22.0 | (no published face-on value found) |

B and V agree to within the spread of the observed values. I is 0.3–0.9 mag brighter than observed, plausibly because a single exponential with optical h overweights the bar region in red light. The agreement says the two families are mutually consistent, so the sim can be held to both. It also gives a **derived face-on central disc brightness μ₀,B ≈ 20.6**, about 1 mag above the Freeman (1970, ApJ 160, 811) value 21.65 ± 0.3 for typical spirals (Freeman's value is quoted from memory, not re-read for this note). That fits the compact-disc finding.

## 5. Which values are model-dependent

| Value | Depends on |
|---|---|
| All Fielder / LNB15 magnitudes and colours | Copernican assumption (MW is typical among galaxies with its M*, SFR, B/T, R_d, bar); the MW input values themselves; the SDSS aperture definitions; dust as in the analogue sample |
| Melchior / Flynn local surface brightness | the extinction correction to face-on; the local stellar density (Gould's Belt); assumed h_R and z⊙ |
| LN16 scale length | the meta-analysis priors; fitting ranges in the input papers; whether the bar region was excluded |
| Natale+22 absorbed fraction, τ_B^f, dust scale length | axisymmetric geometry; the dust model; fit to the plane-strip maps only |
| Drimmel & Spergel arm ratio | parametric arm model, assumed arm scale height (probably underestimated) |
| Driver+07 attenuation vs inclination | the Tuffs et al. 2004 dust geometry; a population average, not the MW |
| B/T | decomposition method; bar treatment |

The least model-dependent targets are the integrated **Ks magnitude** (dust matters least) and the **disc scale lengths** (direct measurements, many of them). The most model-dependent are the UV colours and the arm contrast.

## 6. Licences and images

- **Numbers** from any of these papers can be cited in the scorecard whatever the paper's licence. arXiv licences per paper: Fielder+21 CC BY-SA 4.0; Natale+22 CC BY 4.0; Khoperskov et al. 2026 (below) CC0; LNB15, LN16, LNB16, Elmegreen+11, Bittner+17, BHG16 arXiv non-exclusive 1.0; Melchior+07, Driver+07, Drimmel & Spergel 2001 arXiv "assumed 1991–2003". Only the CC0/CC BY ones may have figures redistributed, and CC BY-SA would impose share-alike on a bundled derivative figure, so **do not bundle figures from Fielder+21**.
- **No real face-on image of the Milky Way exists.** The well-known face-on renderings (e.g. NASA/JPL-Caltech/R. Hurt) are artist's illustrations, not data. They are not CC0/CC BY (not checked in detail, as they are not targets) and should not be bundled.
- **Analogue galaxy images that could be bundled** as visual references:
  - SDSS: "We provide all images on a Creative Commons Attribution license (CC-BY)"; "All SDSS data released in our public data releases are considered in the public domain" ([SDSS image use policy](https://sdss.org/collaboration/image-use-policy/)). Older SDSS-III/classic pages restricted commercial use, so cite the current policy.
  - DESI Legacy Surveys: "Images are licensed under a Creative Commons Attribution 4.0 International License", credit "Legacy Surveys / D. Lang (Perimeter Institute)" unaltered ([acknowledgment page](https://www.legacysurvey.org/acknowledgment/)).
  - IRSA (S4G 3.6/4.5 µm images, DOI 10.26131/IRSA425): public IRSA data are CC0, with acknowledgment expected; Euclid and DSS are exceptions (CC BY-NC) ([IRSA data use terms](https://irsa.ipac.caltech.edu/data_use_terms.html)).
- Candidate analogues to fetch: NGC 3521 (proposed MW near-twin, [arXiv:2512.14664](https://arxiv.org/abs/2512.14664), not read in detail), and Boardman 2020a's MaNGA list (Table 1). Pick barred Sbc galaxies with h ≈ 2.5–3 kpc to respect the compact-disc finding.

## 7. Newer work to watch

Khoperskov et al. 2026, "The Milky Way as a distant galaxy: an IFU and panchromatic view", [arXiv:2606.14973](https://arxiv.org/abs/2606.14973), CC0, submitted to A&A. Builds mock IFU cubes of the MW from an APOGEE-constrained orbit-superposition model and from SKIRT radiative transfer of a hydro simulation. The abstract is about recovering kinematics and stellar populations, not photometric targets, so it adds nothing to the table yet. Being CC0, its mock images could later be bundled as a style reference.

## Open questions

- Confirm Fielder+21 Table A3 M_I vs M_J against the journal PDF.
- Verify the Kennicutt & Evans 2012 Table 1 Hα constant and the Freeman 1970 central surface brightness, which were not read from the primary text.
- BHG16 Table 2's H₀ convention was not read; its magnitudes are therefore cited only as a systematic spread, not as targets.
- No published face-on K or mid/far-IR surface brightness profile was found beyond Melchior's DIRBE totals at R₀. The IR outside-view targets should come from the dust-emission research (`research/dust-emission.md` on its branch).
- No published face-on Hα, [O III], [S II] or [N II] map or luminosity of the MW was found. The Hα row is derived from SFR and is the weakest target.
- The sim needs SDSS g, r (and ideally GALEX NUV) responses, or a documented UBVRI→ugriz transform, before the AB colour rows can be scored.
