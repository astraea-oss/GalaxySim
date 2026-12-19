# Turbulence statistics of each gas phase, and H II bubble relations (issue #20)

Research note answering GitHub issue #20, the follow-up to *Smallest structure the sim must define*
(#11): structure down to a 0.1 pc floor in every gas phase, scored statistically. I read every number
below in the full text of the paper that reports it (arXiv preprint, checked December 2026), unless it
is marked **(abstract)**, meaning I read only the arXiv abstract. Numbers one paper quotes from another
are labelled "as quoted by X". **Derived** means I computed it from cited inputs; it is not a
measurement.

Conventions used throughout:

- **N-PDF**: the probability distribution of column density over a map, binned in ln N or log N.
  η = ln(N/⟨N⟩). Lognormal width σ_η is in natural-log units unless marked "dex".
- **Tail slope s**: p(η) ∝ N^s for the power-law part of a log-binned N-PDF. A spherical profile
  ρ ∝ r^−α gives s = −2/(α−1), so the isothermal sphere (α = 2) gives s = −2 (Federrath & Klessen 2013,
  as used by Schneider 2015b). Lombardi 2015 reports n = −s.
- **Power-spectrum index γ**: P(k) ∝ k^γ for a 2D map. For an optically thin tracer and scales smaller
  than the depth of the emitting layer, a 2D map has the same index as the 3D density field (the
  premise MD2007 use to infer the 3D spectrum). Lazarian & Pogosyan's (2000) "thick-slice" result for
  velocity-integrated H I, as applied by Dickey 2001, makes the same point.
- **Measured at a resolution**: every statistic carries the beam it was measured at. §8 lists which
  statistics depend on resolution.

---

## 0. Scorecard summary

The scorecard can compute each "Generated-field statistic" directly from the medium function (ADR 0004)
by sampling it on a grid or along sightlines. Tolerances are the observed cloud-to-cloud or
region-to-region spread unless marked otherwise.

| # | Phase | Generated-field statistic | Target | Tolerance | Source |
|---|---|---|---|---|---|
| M1 | molecular | N-PDF of a quiescent cloud (no star formation), lognormal width σ_η, at 0.1 pc | **0.28–0.50** (median ≈ 0.45) | range shown | Kainulainen 2009, Table 1 |
| M2 | molecular | N-PDF lognormal σ_η of a star-forming cloud, fitted over η ∈ [−0.5, 1], at 0.1 pc | **0.29–0.51** (median ≈ 0.39) | range shown | Kainulainen 2009 |
| M3 | molecular | same, for a GMC at 0.6 pc | **0.47–0.59** | range shown | Kainulainen 2009 |
| M4 | molecular | N-PDF tail slope s above A_K ≈ 0.2 mag (A_V ≈ 2), active star-forming clouds (Oph, Orion A/B, Perseus, California, Taurus) | **s = −1.7 to −2.5** (mean −2.0) | ±0.3 | Lombardi 2015, Table 1 |
| M5 | molecular | same, quiescent clouds (Pipe, Polaris) | **s = −3.0 to −3.9** | ±0.4 | Lombardi 2015 |
| M6 | molecular | tail slope in a massive GMC above A_V ≈ 6–14 | ρ ∝ r^−α with **α = 1.3–2**, i.e. s ≈ −2 to −7 | — | Schneider 2015b (MNRAS 453 L41) |
| M7 | molecular | Aquila N-PDF tail at Herschel resolution (18″, ≈ 0.02 pc) | **s = −2.9 ± 0.1**; cumulative M(>N) ∝ N^−1.9±0.1 above A_V ≈ 7 | ±0.1 | Könyves 2015 |
| M8 | molecular | fraction of cloud mass above A_V ≈ 7 (dense gas) | **≈ 17 %** (Aquila); 15–39 % above the first tail break in massive GMCs | factor 2 | Könyves 2015; Schneider 2015b |
| M9 | molecular | 2D power spectrum of projected column, 0.01–8 pc, diffuse/translucent cloud | **γ = −2.7 ± 0.1** | ±0.1 | Miville-Deschênes 2010 (Polaris) |
| M10 | molecular | velocity structure function δv = v₀ ℓ^γ | **v₀ = 0.90 ± 0.19 km s⁻¹, γ = 0.56 ± 0.02** (pc) | ±10–20 % cloud to cloud | Heyer & Brunt 2004 |
| M11 | molecular | filament inner width (FWHM, crest-averaged) | **median 0.10 pc, IQR 0.07 pc** | contested; see §1.4 | Arzoumanian 2019 |
| M12 | molecular | filament radial profile, Plummer index p | **p = 2.2 ± 0.3** | ±0.4 | Arzoumanian 2019 |
| M13 | molecular | share of mass in filaments | **> 15 %** of cloud mass, **> 80 %** of gas above N_H₂ = 7 × 10²¹ cm⁻² | — | Arzoumanian 2019 |
| M14 | molecular | prestellar core mass function (CMF) | lognormal peak **0.62 M☉, σ = 0.47 dex**; above ~1 M☉ **dN/dlog M ∝ M^−1.33±0.06** | peak 0.3–0.6 M☉ (robust/candidate cores) | Könyves 2015 |
| M15 | molecular | where cores sit | **~90 %** above A_V ≈ 7; **~75 %** in filaments with M_line ≳ 16 M☉ pc⁻¹ | ±10 pp | Könyves 2015 |
| A1 | atomic | 2D power spectrum of the projected H I column (velocity-integrated), Galactic plane, 6–130 pc | **γ ≈ −4.0** (thin velocity channels −3.0) | ±0.3 | Dickey 2001 |
| A2 | atomic | same, diffuse high-latitude cirrus (21 cm) | **γ = −3.6 ± 0.2** | ±0.2 | MD2003 as quoted by MD2007 |
| A3 | atomic + dust | 100 µm cirrus power spectrum, 5′–12.5° | **⟨γ⟩ = −2.9 ± 0.2**, range −3.6 to −2.5; **γ = −0.26 log₁₀⟨I⟩ − 2.77** | ±0.2 | MD2007 |
| A4 | atomic + dust | cirrus contrast on 12.5° fields, ⟨I₁₀₀⟩ < 10 MJy sr⁻¹ | **σ_I/⟨I⟩ ≈ 0.35** (σ² = 0.12⟨I⟩^2.0±0.1) | ±0.1 | MD2007 |
| A5 | atomic | PDF of sightline-mean ⟨n_H I⟩ to stars (log₁₀ σ) | **0.24 ± 0.02** at \|b\| < 5°; **0.50 ± 0.02** at \|b\| ≥ 5° | ±0.03 | Berkhuijsen & Fletcher 2008 |
| A6 | atomic | H I mass in cold, unstable and warm H I | CNM **28 %**, unstable **20 %**, WNM **52 %** | ±10 pp | Murray 2018 (21-SPONGE) |
| A7 | atomic | CNM sheet column distribution | **dN/dN_⊥ ∝ N_⊥^−1** for 2.6 × 10¹⁸ – 2.6 × 10²⁰ cm⁻² | — | Heiles & Troland 2005 **(abstract)** |
| W1 | warm ionised | PDF of EM sin\|b\| (\|b\| > 10°, H II regions removed) | lognormal, **⟨log EM sin\|b\|⟩ = 0.146, σ = 0.190 dex** (EM in pc cm⁻⁶) | ±0.02 dex | Hill 2008 |
| W2 | warm ionised | same, by latitude | mean **0.260** at 10–30°, **0.038** at 60–90° | ±0.02 | Hill 2008 |
| W3 | warm ionised | sonic Mach number of the turbulence | **M_s ≈ 1.4–2.4** (Hill 2008); **≲ 2** (Gaensler 2011) | — | Hill 2008; Gaensler 2011 **(abstract)** |
| W4 | warm ionised | midplane filling factor and clump density | **f = 0.04 ± 0.01, n_e = 0.34 ± 0.06 cm⁻³** (⟨n_e⟩ = 0.014); f rises to ~0.3 at \|z\| ≈ 1–1.5 kpc | — | Gaensler 2008 **(abstract)** |
| W5 | warm ionised | PDF of sightline-mean ⟨n_e⟩ to pulsars | log₁₀ σ = **0.12–0.22** | ±0.03 | Berkhuijsen & Fletcher 2008 |
| W6 | warm ionised | 3D density spectrum | **Kolmogorov, index −11/3**, unbroken from 10⁶ m to ~10¹⁷ m (~3 pc); amplitude C_n² ≈ 3 × 10⁻⁴ m⁻²⁰/³ | slope ±0.1 | Armstrong 1995 as quoted by Chepurnov & Lazarian 2010 |
| W7 | warm ionised | outer scale of electron-density turbulence | **~1–few pc in spiral arms; ~100 pc between arms** | — | Haverkorn 2008 **(abstract)** |
| H1 | hot halo | sightline scatter of log N(O VI) sin\|b\| | **σ ≈ 0.15–0.26 dex** per sky region; patchiness parameter 0.25 dex | ±0.05 | Savage 2003 |
| H2 | hot halo | spread of X-ray emission measure | 0.18 keV component **0.005–0.03**, 0.7 keV component **0.0005–0.004 cm⁻⁶ pc** | range | Bluem 2022 **(abstract)** |
| H3 | hot disc | sightline scatter of O VI density in the disc | mean n(O VI) = 1.7 × 10⁻⁸ cm⁻³; "large dispersion", possibly a power law in column | qualitative | Jenkins 2001 **(abstract)** |
| B1 | H II | expansion radius vs time | **R(t) = R_St (1 + (7/4)√(4/3) c_i t / R_St)^(4/7)** (Hosokawa–Inutsuka) | ≲ 2 % vs codes | Bisbas 2015 |
| B2 | H II | stagnation radius | **R_stag = R_St (8/3)^(2/3) (c_i/c_o)^(4/3)** | — | Bisbas 2015 (Raga-II) |
| B3 | H II | dynamical age of Galactic H II regions | **1.9 ± 0.7 Myr** (119 HRDS regions) | — | Tremblin 2014 |
| B4 | H II | class by size (size, n_e, EM) | hypercompact ~0.003 pc; ultracompact ≲ 0.1 pc (n_e ≳ 10⁴); compact ≲ 0.5 pc (≳ 5 × 10³); classical ~10 pc (~100 cm⁻³); giant ~100 pc (~30); supergiant > 100 pc (~10) | — | Kurtz & Franco 2002, Table 1 |
| B5 | H II | IR bubble shell thickness / outer size | peak **≈ 0.25** (GLIMPSE, CP06) or **≈ 0.4** (MWP, which adds 24 µm data); larger bubbles have thinner shells | ±0.1 | Simpson 2012 (MWP DR1) |
| B6 | H II | bubble eccentricity | peak **0.6–0.7**, 65 % between 0.55 and 0.85 (CP06); 0.35 in MWP averaged ellipses | — | Churchwell 2006 via search snippet; Simpson 2012 |
| B7 | H II | bubbles that enclose ionised gas | **86 %** (20 cm radio continuum); 98 % have 24 µm emission inside | — | Deharveng 2010 **(abstract)** |
| B8 | H II | bubbles with a collected cold-dust shell | **40 %** surrounded by cold dust; another 28 % have interacting condensations | — | Deharveng 2010 **(abstract)** |

---

## 1. Molecular gas (inside molecular clouds only)

### 1.1 Column-density PDF: lognormal body

- **Kainulainen et al. 2009** (A&A 508, L35; arXiv:0911.5648): 2MASS NICEST extinction maps of 23
  clouds. Nearby clouds were smoothed to a common **0.1 pc** resolution, and the more distant GMCs
  (Orion A/B, Perseus, Cepheus, California) to **0.6 pc**. Lognormal fits in η = ln(A_V/⟨A_V⟩) were made
  over η ∈ [−0.5, 1]. "The dispersions … span the range σ ≈ 0.3–0.5." Table 1:
  - Star-forming clouds at 0.1 pc: Oph 0.48, Taurus 0.49, Serpens 0.51, Cha I 0.35, Cha II 0.35,
    Lupus III 0.35, CrA 0.44, Lupus I 0.43, L1228 0.32, Pipe 0.29, L134 0.39, L204 0.41, L1333 0.38.
  - Non-star-forming clouds at 0.1 pc: L1719 0.50, Musca 0.45, Cha III 0.46, Coalsack 0.28,
    Lupus V 0.42.
  - Star-forming GMCs at 0.6 pc: Ori A 0.5, Per 0.49, Ori B 0.59, Cep 0.47, California 0.51.
  - Lognormals fit at 0.5 < A_V < 3–5 mag. **Active star-forming clouds always have power-law-like wings;
    quiescent clouds are lognormal over the whole range** (or show only a small excess).
- **Caveat: the lognormal body may not be real.** Lombardi, Alves & Lada 2015 (A&A 576, L1;
  arXiv:1502.03859) find "the intrinsic functional form of the PDF cannot be securely determined below
  A_K ≃ 0.1 mag". Alves, Lombardi & Lada 2017 (arXiv:1707.02636) **(abstract)** find, using the last
  closed contour as the completeness limit, "no observational evidence for log-normal PDFs". The
  low-column turnover is set by where the map boundary cuts the cloud and by foreground/background
  material. **Score σ_η only with the cloud defined by its last closed contour**, and expect it to move
  with that choice. The tail slope is the more robust target.
- **Mach number and forcing.** σ²_ln ρ = ln(1 + b² M²), with b = 1/3 for solenoidal driving. Taurus and
  IC 5146 favour **b ≈ 0.5** (Price, Federrath & Brunt 2011, arXiv:1010.3754) **(abstract)**. Compressive
  forcing gives a σ three times larger at the same Mach number (Federrath 2010, arXiv:0905.1060)
  **(abstract)**. Use this to set the 3D lognormal width from a cloud's Mach number. The column PDF is
  narrower than the 3D PDF by an amount that depends on the power spectrum.

### 1.2 Column-density PDF: power-law tail

- **Lombardi 2015**, Herschel/Planck maps calibrated to extinction (log₁₀-binned PDF; n = −s), Table 1.
  The slope applies for A_K ≳ 0.2 mag over about two decades, with a break at A_K ≈ 0.1–0.2 mag:
  - Oph 1.8, Orion B 2.0, California 2.5, Perseus 1.7, Orion A 1.9, Taurus 2.3 (all star-forming).
  - **Polaris 3.9, Pipe 3.0** (quiescent and steep).
  - "slopes ranging roughly between −4 and −2". A truncated singular isothermal sphere gives s = −2.
- **Schneider et al. 2015b** (MNRAS 453, L41; arXiv:1507.08869): Herschel maps at 36″ of CepOB3, MonR2
  and NGC 6334. The PDF is lognormal at low N, with a first tail above A_V ≈ 6–14 (α = 1.3–2 for
  ρ ∝ r^−α) and a second, flatter tail (α > 2) above A_V ≈ 40, 60 and 140 in hubs and ridges about 1 pc
  across with n > 10⁴ cm⁻³. Mass above the first break is 17 %, 39 % and 32 %; above the second it is
  0.5 %, 15 % and 15 %. **Foreground and background emission narrows the lognormal and steepens the
  tail.**
- **Könyves 2015** (Aquila, arXiv:1507.05926): N-PDF tail slope −2.9 ± 0.1. M(>N) ∝ N^−1.9±0.1 above
  A_V > 7; 17 % of the mass is above A_V ≈ 7–8.
- Stutz & Kainulainen 2015 **(abstract)** and Abreu-Vicente 2015 **(abstract)**: flatter tails go with
  more Class 0 protostars, and starless clumps have the narrowest, most lognormal PDFs. **The tail is an
  evolutionary clock**, so the generator should tie tail slope to the cloud's star-formation state.
- Lombardi 2015 notes, and Alves 2017 **(abstract)** confirms: "the slope of a cloud PDF is invariant to
  distance but not to the spatial arrangement of cloud material".

### 1.3 Power spectrum and velocity scaling

- **Miville-Deschênes et al. 2010** (Polaris Flare, Herschel-SPIRE 250 µm; arXiv:1005.2746): one power law
  with **γ = −2.7 ± 0.1 from 30″ to 8°, i.e. 0.01 to 8 pc** (d ≤ 150 pc). "The inertial range of
  turbulence extends down to the 0.01 pc scale." Polaris is a cirrus cloud between the diffuse and
  molecular phases.
- Stutzki et al. 1998, as quoted by MD2007: γ = −2.8 from CO in Polaris. **Denser, colder gas has flatter
  spectra** (more small-scale power) than diffuse H I (−3.6).
- Roy et al. 2019 (arXiv:1903.12608) **(abstract)**: 0.1 pc filaments contribute only about 1/5 of the
  power near the filament scale. **A scale-free spectrum and a characteristic filament width can
  coexist**, so the scorecard should test both.
- **Heyer & Brunt 2004** (arXiv:astro-ph/0409420), 27 GMCs in ¹²CO:
  - Structure function δv = v₀ ℓ^γ, with v₀ mean 0.90 km s⁻¹ (sd 0.19) and the composite bisector giving
    exponent 0.56 ± 0.02.
  - The cloud-to-cloud size–linewidth relation is σ_v = (0.96 ± 0.17) L^0.59±0.07.
  - Cloud-to-cloud variation in v₀ and γ is ≲ 10–20 %.
- Larson 1981, as quoted by Tremblin 2014: ⟨σ⟩ = 1.1 km s⁻¹ (r/pc)^0.38 and ⟨n⟩ = 3400 cm⁻³ (r/pc)^−1.1.
  These give the ram pressure that stalls H II regions (§6).

### 1.4 Filaments

- **Arzoumanian et al. 2019** (A&A 621, A42; arXiv:1810.00721): 599 filaments in 8 Gould Belt clouds
  (d < 500 pc), Herschel.
  - **Median crest-averaged inner width 0.10 pc, IQR 0.07 pc**, consistent across half-power, Gaussian
    and Plummer estimates.
  - Plummer fits: flat inner diameter D_flat median 0.10–0.13 pc (sd ≈ 0.08–0.10). With p free,
    D_flat = 0.12–0.15 pc and **p = 2.2** (sd 0.3–0.4).
  - **> 15 % of cloud mass and > 80 % of dense gas (N_H₂ ≥ 7 × 10²¹) is in filaments.**
  - Critical line mass M_line,crit = 2c_s²/G ≈ 16 M☉ pc⁻¹. Subcritical filaments lie along B and are
    unbound (α_vir > 2); supercritical filaments are self-gravitating (α_vir ~ 1) and mostly
    perpendicular to B.
- Arzoumanian 2011 (IC 5146): width 0.10 ± 0.03 pc; profiles fall as r^−1.5 to r^−2.5.
- **Disputed.** Panopoulou et al. 2017 (arXiv:1611.07532) **(abstract)**: the narrow width distribution
  comes from averaging along filaments, and widths vary along each filament. Panopoulou et al. 2022
  (arXiv:2111.08125) **(abstract)**: mean width per cloud scales with distance as **about 4–5 beams**,
  so "the data are inconsistent with 0.1 pc being the universal characteristic width". **Score the
  width as a soft target (0.05–0.2 pc), not a hard one.**

### 1.5 Dense cores and the core mass function

- **Könyves et al. 2015** (Aquila, arXiv:1507.05926):
  - 651 starless cores (about 60 % bound, i.e. prestellar) and 58 protostellar cores.
  - CMF lognormal peak **0.62 M☉ (robust cores) or 0.34 M☉ (with candidates), σ ≈ 0.47–0.57 dex**.
  - High-mass end **dN/dlog M ∝ M^−1.33±0.06** (Salpeter is −1.35), though a lognormal fits equally well
    there.
  - CMF and IMF are offset by an efficiency of ~40 %. Prestellar lifetime ~1 Myr.
  - **~90 % of prestellar cores lie above background A_V ≈ 7; ~75 % lie in filaments with
    M_line ≳ 16 M☉ pc⁻¹.**
  - Dense gas forms stars at an efficiency of SFR/M_dense ≈ (5 ± 2) × 10⁻⁸ yr⁻¹.
  - **Core FWHM sizes ~0.01–0.1 pc.** The survey is 90 % complete at ~0.2–0.3 M☉.
- Rathborne et al. 2009 (Pipe, arXiv:0904.4169) **(abstract)**: CMF knee at 2.7 ± 1.3 M☉, IMF shape
  scaled up ×4.5 (efficiency 22 ± 8 %).
- Fiorellino et al. 2021 (Serpens, arXiv:2010.15241) **(abstract)**: lognormal up to 2 M☉, then a power
  law with slope −2.05 ± 0.34 (I believe dN/dM; the abstract does not say). 81 % of prestellar cores lie
  on filaments.
- Lada, Lombardi & Alves 2010 (arXiv:1009.2985) **(abstract)**: SFR ∝ mass above **A_K ≈ 0.8 mag
  (~116 M☉ pc⁻², n(H₂) ~ 10⁴ cm⁻³)**, SFR = (4.6 ± 2.6) × 10⁻⁸ M_0.8 M☉ yr⁻¹. This is consistent with
  Könyves's dense-gas efficiency and ties the gas law (#6) to the structure here.

---

## 2. Atomic gas (and the dust cirrus that traces it)

- **H I power spectrum.** Dickey et al. 2001 (SGPS, 4th quadrant; arXiv:astro-ph/0107604):
  - Thin velocity channels give slope **−3** at 3′–1°, i.e. **6–130 pc** at the tangent point. This is the
    same as Green 1993 (−3 ± 0.2) and the SMC.
  - Averaging over broad velocity steepens warm gas from **≈ −3.1 to ≈ −4.0** (channel examples: −2.5 →
    −3.6, −3.3 → −4.1).
  - In the Lazarian–Pogosyan picture the velocity-integrated slope is the **3D density slope, ≈ −4**,
    steeper than Kolmogorov (−11/3).
- **Diffuse 21 cm cirrus:** γ = −3.6 ± 0.2 (Miville-Deschênes 2003a, Ursa Major, as quoted by MD2007).
  H I filaments reach the 0.03 pc resolution (MD 1998, arXiv:astro-ph/9804209) **(abstract)**.
- **Dust cirrus at 100 µm.** Miville-Deschênes et al. 2007 (A&A 469, 595; arXiv:0704.2175), 236 IRIS
  maps:
  - Index at 5′–12.5°: **⟨γ⟩ = −2.9 ± 0.2**, range −3.6 to −2.5. Brighter fields are steeper:
    **γ = −0.26 log₁₀⟨I₁₀₀⟩ − 2.77**.
  - Normalisation at k = 0.01 arcmin⁻¹: **P = 2.7 × 10⁶ ⟨I⟩^2.0±0.1** Jy² sr⁻¹ (⟨I⟩ in MJy sr⁻¹) below
    10 MJy sr⁻¹, and 2.0 × 10⁵ ⟨I⟩^3.1 above. **σ_L² = 0.12 ⟨I⟩^2.0** (MJy² sr⁻²) below 10 MJy sr⁻¹, so the
    contrast σ/⟨I⟩ ≈ 0.35 does not depend on brightness. This replaces Gautier 1992's ⟨I⟩³ scaling.
  - Skewness and kurtosis are high (strongly non-Gaussian). A Gaussian random field fails; the paper
    gives a modified-fBm recipe that matches.
  - Converting I₁₀₀ to column assumes constant dust temperature. The contrast and the index are
    dimensionless, so the scorecard can apply them to the dust column directly.
- **Density PDF (sightline-averaged).** Berkhuijsen & Fletcher 2008 (MNRAS 390, L19; arXiv:0806.4316),
  375 stars:
  - log₁₀⟨n_H I⟩ is lognormal. All stars: peak −0.57, σ 0.34. At \|b\| < 5°: −0.52, σ 0.24. At
    \|b\| ≥ 5°: −0.80, σ 0.50.
  - Warm H I alone (140 sightlines): peak 0.10 cm⁻³, σ 0.28 (0.18 at low b, 0.33 at high b).
  - Low-latitude PDFs are narrower because the sightlines cross more turbulent cells.
- **Cold/warm split.** Murray et al. 2018 (21-SPONGE, arXiv:1806.06065) **(abstract)**: CNM
  (T_s < 250 K) holds 28 % of H I mass, unstable gas (250–1000 K) 20 %, WNM 52 %. The CNM fraction along
  most sightlines is < 50 %.
- Heiles & Troland 2005 (arXiv:astro-ph/0501482) **(abstract)**: CNM median B = 6.0 ± 1.8 µG, with
  turbulence and magnetism in rough equipartition. CNM sheet columns follow N_⊥^−1 over
  0.026–2.6 × 10²⁰ cm⁻².
- **Morphology.** Clark, Peek & Putman 2014 (arXiv:1312.1338) **(abstract)**: slender H I "fibers"
  (N_H I ~ 5 × 10¹⁸ cm⁻²) many degrees long, aligned with the magnetic field. Atomic structure is
  **anisotropic along B**, which an isotropic noise field will not reproduce. This could be scored with
  the Rolling Hough Transform alignment against the model's field direction, if the sim gets one.

## 3. Warm ionised gas

- **EM distribution.** Hill et al. 2008 (ApJ 686, 363; arXiv:0805.0155), WHAM \|b\| > 10° with 19 H II
  regions removed:
  - EM sin\|b\| is "extraordinarily well fit by a lognormal": **⟨log EM sin\|b\|⟩ = 0.146 ± 0.001,
    σ = 0.190 ± 0.001** (log₁₀, EM in pc cm⁻⁶).
  - The mean falls from 0.260 (10–30°) to 0.038 (60–90°). It may widen at low b.
  - Matched by isothermal MHD turbulence with **M_s ≈ 1.4–2.4**, weakly dependent on B.
  - The WHAM beam is 1° (about 17 pc at 1 kpc), so this is a large-scale statistic.
- Hill, Reynolds & Benjamin 2007 (arXiv:astro-ph/0701477) **(abstract)**: high-EM sightlines are
  dominated by clumps with n_e > 0.1 cm⁻³ a few pc long; low-EM sightlines run through hundreds of pc of
  lower-density gas.
- **Filling factor.** Gaensler et al. 2008 (arXiv:0808.2550) **(abstract)**: scale height 1830 (+120/−250)
  pc. At midplane ⟨n_e⟩ = 0.014 ± 0.001 cm⁻³ from clouds of n_e = 0.34 ± 0.06 cm⁻³ filling 0.04 ± 0.01;
  the filling factor peaks at ~30 % at \|z\| ≈ 1–1.5 kpc. Berkhuijsen & Fletcher 2008 (Table 1): cloud
  density N_c = 0.19 cm⁻³ and filling factor F_v = 0.08–0.12, each lognormal with log₁₀ σ ≈ 0.3.
  ⟨n_e⟩ has log₁₀ σ = 0.12–0.22.
- **Power spectrum ("big power law in the sky").** Armstrong, Rickett & Spangler 1995 (ApJ 443, 209; not
  on arXiv, as quoted by Chepurnov & Lazarian 2010, arXiv:0905.4413):
  - The electron-density spectrum is consistent with Kolmogorov (3D index −11/3) from **10⁶ to 10¹³ m**.
  - Chepurnov & Lazarian extend it with WHAM to **~10¹⁷ m (≈ 3 pc)**, with amplitude
    **F₀ ≈ 3 × 10⁻⁴ m⁻²⁰/³** (Cordes 1991: 3.2 × 10⁻⁴).
  - **Derived**, assuming ∫P d³q = ⟨δn²⟩: δn_e,rms between points 0.1 pc apart ≈ **0.014 cm⁻³**, and
    ≈ 0.03 cm⁻³ at 1 pc. The normalisation convention is not stated in what I read; it may differ by
    (2π)³. Treat the amplitude as order-of-magnitude and score the **slope** (structure-function index
    2/3).
- **Outer scale.** Haverkorn et al. 2008 (arXiv:0802.2740) **(abstract)**: from RM structure functions,
  the outer scale is **~1 pc in spiral arms**, where stellar winds and H II regions drive it. Between
  arms there are fluctuations on larger scales (~100 pc, supernovae) with a shallow spectrum. Haverkorn
  2004: outer scale ≈ 2 pc, attributed to individual H II regions.
- **Scintillation and scattering are below the 0.1 pc floor.** Bhat et al. 2004 (arXiv:astro-ph/0401067)
  **(abstract)**: τ_d ∝ ν^−3.9±0.2 against 4.4 for pure Kolmogorov, implying an inner scale of ~300–800 km.
  These probe 10⁶–10¹³ m, far below 0.1 pc (3 × 10¹⁵ m). **The sim cannot reproduce them directly.** They
  enter only through the slope and amplitude of the extrapolated spectrum.

## 4. Hot disc gas

- No measured density PDF or power spectrum at pc scales exists. The only statistics are sightline
  scatter:
  - Jenkins, Bowen & Sembach 2001 (arXiv:astro-ph/0109363) **(abstract)**: disc O VI averages
    n(O VI) = 1.7 × 10⁻⁸ cm⁻³ with a large sightline-to-sightline dispersion, suggesting a broad
    (power-law?) size distribution of O VI regions.
  - Ampuku et al. 2023 (arXiv:2312.02551) **(abstract)**: an unresolved 0.8–1.0 keV disc plasma with
    EM (8–11) × 10⁻⁴ cm⁻⁶ pc in five 14° fields, possibly partly from stars.
- Simulations (Hill et al. 2012, arXiv:1202.0552) **(abstract)** put hot gas at 30–40 % of the midplane
  volume, in supernova remnants. **Recommendation:** structure hot disc gas as bubbles and cavities
  (complementary to the warm phases), with no separate turbulence target. Score it by filling fraction
  and O VI scatter.

## 5. Hot halo gas

- Savage et al. 2003 (ApJS 146, 125; arXiv:astro-ph/0208140), 100 FUSE sightlines:
  - log[N(O VI) sin\|b\|] spread by region: north 15–45° 14.10 ± 0.17, south 14.06 ± 0.26, north 45–90°
    14.35 ± 0.15, south 14.12 ± 0.25.
  - Best model: patchy plane-parallel layer, h = 2.3 kpc, n₀ = 1.7 × 10⁻⁸ cm⁻³, **patchiness 0.25 dex**,
    plus a 0.25 dex northern excess.
  - Irregularities look alike on scales from < 1° to 180°, so the halo is clumpy at all scales. The O VI
    Doppler b is 30–99 km s⁻¹ (mean 60), wider than thermal (turbulent or bulk flows).
- Bluem et al. 2022 (HaloSat, arXiv:2208.02477) **(abstract)**: EM ranges 0.005–0.03 (kT ≈ 0.18 keV) and
  0.0005–0.004 cm⁻⁶ pc (kT ≈ 0.7 keV), described as "clumpy".
- **No 0.1 pc statistic is observable for the hot halo.** A smooth halo with lognormal sightline
  scatter of ~0.25 dex on degree scales meets every constraint.

## 6. H II regions: bubble size, shell and rim against age and ionising output

- **Strömgren radius** (Bisbas 2015, arXiv:1507.05621): R_St = (3Q / (4π α_B n²))^(1/3), with
  α_B ≈ 2.7 × 10⁻¹³ cm³ s⁻¹ at 10⁴ K. **Derived:** Q = 10⁴⁹ s⁻¹ in n = 10³ cm⁻³ gives R_St ≈ 0.67 pc.
  The ionisation front is ≈ 1.7 × 10⁻⁴ pc (ρ / 10⁻²⁰ g cm⁻³)⁻¹ thick, far below the floor, so it is a
  sharp edge.
- **Expansion** (StarBench, Bisbas 2015):
  - Spitzer: R = R_St (1 + 7c_i t / 4R_St)^(4/7).
  - Hosokawa–Inutsuka (with shell inertia): R = R_St (1 + (7/4)√(4/3) c_i t / R_St)^(4/7).
  - Late phase stagnation: R_stag = R_St (8/3)^(2/3) (c_i/c_o)^(4/3).
  - All twelve codes follow a modified law, and StarBench gives a combined early/late formula that
    matches to ≲ 2 %. Test case: R_St = 0.314 pc → R_stag = 2.31 pc at ~3 Myr.
  - Shell thickness depends on resolution in the codes themselves.
- **Turbulent clouds stall expansion earlier.** Tremblin et al. 2014 (A&A 568, A4; arXiv:1406.1801):
  expansion slows until the ionised pressure balances the turbulent ram pressure,
  P_turb ≈ ρ(c₀² + σ²/3) with Larson's σ(r) and n(r). This gives isochrones in the
  pressure–size plane. **Mean dynamical age of 119 HRDS H II regions: 1.9 ± 0.7 Myr**, with no trend in
  ionising flux.
- **Size classes** (Kurtz & Franco 2002, arXiv:astro-ph/0111351, Table 1):

  | Class | Size (pc) | n_e (cm⁻³) | EM (pc cm⁻⁶) | Ionised mass (M☉) |
  |---|---|---|---|---|
  | hypercompact | ~0.003 | ≳ 10⁶ | ≳ 10¹⁰ | ~10⁻³ |
  | ultracompact | ≲ 0.1 | ≳ 10⁴ | ≳ 10⁷ | ~10⁻² |
  | compact | ≲ 0.5 | ≳ 5 × 10³ | ≳ 10⁷ | ~1 |
  | classical | ~10 | ~100 | ~10² | ~10⁵ |
  | giant | ~100 | ~30 | ~5 × 10⁵ | 10³–10⁶ |
  | supergiant | > 100 | ~10 | ~10⁵ | 10⁶–10⁸ |

  (The superscripts in the PDF text are partly garbled. The class sizes and n_e are clear; check the EM
  values against the journal table before scoring.) n_e ∝ D⁻¹ holds across UC to compact (Rivera-Soto
  2020 **(abstract)**). **Hypercompact and ultracompact regions are below the 0.1 pc floor.**
- **IR bubble geometry** (8 µm PAH rim outside the ionised gas; Watson 2008, arXiv:0806.0609):
  - Churchwell 2006 (GLIMPSE, 322 bubbles; via search snippet, not read): angular diameters peak at
    1′–3′, 88 % are < 4′, and eccentricities peak at 0.6–0.7.
  - Simpson 2012 (MWP DR1, arXiv:1201.6357): thickness relative to size peaks at **≈ 0.4 (MWP) vs ≈ 0.25
    (CP06)**. Figure 17 labels this thickness / outer diameter, but the text says "relative to their
    size", so the normaliser is ambiguous. **Larger bubbles have thinner shells relative to their
    diameter.**
  - MWP DR1 holds 86 % of Paladini's H II regions. Brut finds 10–30 % of MWP objects are interlopers
    (Beaumont 2014 **(abstract)**). MWP DR2 has 1394 high-reliability bubbles (Jayasinghe 2019
    **(abstract)**).
  - Deharveng 2010 **(abstract)**: 86 % of bubbles enclose radio H II regions ionised by O–B2 stars, 98 %
    have 24 µm hot dust inside, and the interiors are devoid of PAHs. Of resolved cases, 40 % have
    collected cold-dust shells (collect and collapse).
- **Rim brightness (derived from photon balance, not a measured catalogue relation).**
  - In an ionisation-bounded region every ionising photon gives one recombination. Case B at 10⁴ K
    yields ≈ 0.45 Hα photons per recombination (α_Hα,eff / α_B; Osterbrock & Ferland, textbook value,
    not re-read).
  - Total Hα photon rate ≈ 0.45 Q, independent of geometry.
  - A uniform Strömgren sphere has central EM = 3Q / (2π α_B R²).
  - A shell of fractional thickness f = ΔR/R, seen through its limb, is brighter than the centre by
    ≈ √(2/f): **≈ 4.5 for f = 0.1, ≈ 2.2 for f = 0.4**.
  - A rim facing the star receives flux Φ = Q / (4πR²) and re-emits ≈ 0.45 Φ / 4π Hα photons per sr
    face-on.
  - This makes rim brightness a consistency check (total Hα must equal ≈ 0.45 Q) rather than an
    independent target.

## 7. What the scorecard can compute from a generated field

All of these need only density samples from the medium function:

1. **N-PDF of a cloud.** Project density through a molecular cloud on a 0.1 pc grid, cut at the last
   closed contour, and histogram ln N. Fit a lognormal over η ∈ [−0.5, 1] (M1–M3) and a power law above
   A_V ≈ 2 (M4–M7, s). Also report the mass fraction above A_V = 7 and A_K = 0.8 (M8, and Lada 2010).
2. **2D power spectrum of a projected map.** Use apodised FFT of column maps: a cloud over 0.1–10 pc (M9,
   expect −2.7 to −2.8) and an atomic-gas slab over 6–130 pc (A1, ≈ −4; A2 ≈ −3.6 for diffuse cirrus).
   Fit the index and compare with A3's brightness dependence using dust column as the proxy for I₁₀₀.
3. **Contrast σ/⟨N⟩** of dust column on 12.5° fields seen from Sol at high latitude (A4 ≈ 0.35). Also
   skewness and kurtosis, which must be clearly positive.
4. **Sightline statistics.** Mean density to random stars (A5, W5); EM sin\|b\| over \|b\| > 10° excluding
   H II regions (W1, W2, which needs 1° beam averaging); O VI-like column scatter through hot halo gas
   (H1).
5. **3D structure function** of warm ionised density, D(r) ∝ r^(2/3) between 0.1 pc and the outer scale
   (W6, W7).
6. **Filament extraction** (DisPerSE-like ridge finding) on cloud column maps: width at half power,
   Plummer p, mass fraction in filaments (M11–M13). Needs sampling finer than 0.1 pc to be meaningful
   (see §8).
7. **Cores.** Clump-find on the column map above A_V ≈ 7 for masses and positions (M14, M15). Partly
   possible at the floor; see §8.
8. **H II bubbles.** For each H II region record R, Q, age and ambient n. Check R against B1/B2 (with the
   Tremblin turbulence stall), the shell thickness ratio (B5), and total Hα ≈ 0.45 Q.

**Not computable** (no generated-field statistic exists): velocity statistics (M10, W3) unless the
medium gets a velocity field; CNM/WNM mass split (A6) unless temperature is modelled; scintillation and
scattering (below the floor); B-field alignment (needs a field model).

## 8. Resolution dependence (flag before scoring)

| Statistic | Resolution effect | Handle |
|---|---|---|
| N-PDF lognormal σ_η | Changes with beam: σ at 0.6 pc is higher for GMCs than at 0.1 pc for small clouds, but samples differ. Depends strongly on map boundary, foreground and background | Smooth to the reference beam (0.1 or 0.6 pc); define the cloud by the last closed contour |
| N-PDF tail slope | Invariant to distance (Alves 2017), but foreground steepens it (Schneider 2015b) | Score directly; no foreground in the generated cloud map |
| Power-spectrum index | Robust where resolved; the beam and noise must be divided out of observations | Fit only between 2× grid spacing and box/4 |
| Filament width | **Observed widths scale to ~4–5 beams** (Panopoulou 2022). With a 0.1 pc floor, generated filaments cannot be narrower than ~0.1–0.2 pc FWHM | Soft target; see Surprises |
| CMF | Completeness ~0.2–0.3 M☉ at Herschel 18″ (0.02 pc at 260 pc). Cores are 0.01–0.1 pc FWHM | Score only M ≳ 1 M☉ slope and the fraction of cores in filaments |
| EM PDF | 1° WHAM beam (~17 pc at 1 kpc) | Average generated EM over 1° beams |
| Sightline mean densities | Depend on path length (central limit narrowing) | Use the same star and pulsar distance distribution |
| Hot gas scatter | Degree-scale pencil beams (O VI) or 14° fields (HaloSat) | Match beams |

## 9. Surprises that may affect other tickets

1. **The 0.1 pc floor (#11) sits exactly at the filament width and above most core sizes.** Herschel
   filaments have FWHM ≈ 0.1 pc and prestellar cores have FWHM 0.01–0.1 pc. A medium smooth below 0.1 pc
   cannot reproduce either: filaments come out at the floor (~0.1–0.2 pc), and cores can only be
   represented as sub-floor point masses. Either lower the floor in molecular clouds to ~0.02–0.03 pc
   (it scales with cost only inside dense structure) or treat cores as discrete objects seeded on
   filaments (like young groups). The "young groups born in the dense structure" decision depends on
   this.
2. **Lognormal N-PDFs are contested.** Lombardi/Alves/Lada argue cloud PDFs are pure power laws above
   the last closed contour. The tail slope (≈ −2 for star-forming clouds, −3 to −4 for quiescent ones)
   is the robust target, and it tracks evolutionary state. So turbulence parameters per cloud should be
   tied to the cloud's star-formation activity (#6).
3. **Atomic gas is anisotropic along the magnetic field** (H I fibers, filament alignment), and the warm
   ionised medium's outer scale is ~1 pc in arms vs ~100 pc between arms. Isotropic noise with one
   outer scale will miss both. The open "explicitly shaped filament networks" item gains weight.
4. **Hot gas has no small-scale turbulence data at all.** Only degree-scale sightline scatter
   (~0.25 dex) exists, so hot phases need no turbulence model beyond bubbles and patchiness. That is a
   cost saving.
5. **The power spectrum is phase-dependent.** Dense and cold gas is flatter (−2.7 to −2.8); diffuse H I
   is steeper (−3.6 to −4). Brighter cirrus fields are steeper (MD2007). One shared noise spectrum for
   all phases fails the scorecard.

## Sources

Read in full text (arXiv): Kainulainen 2009 (0911.5648); Lombardi 2015 (1502.03859); Schneider 2015b
(1507.08869); Könyves 2015 (1507.05926); Arzoumanian 2019 (1810.00721); Miville-Deschênes 2010
(1005.2746); Miville-Deschênes 2007 (0704.2175); Heyer & Brunt 2004 (astro-ph/0409420); Dickey 2001
(astro-ph/0107604); Berkhuijsen & Fletcher 2008 (0806.4316); Hill 2008 (0805.0155); Chepurnov & Lazarian
2010 (0905.4413); Savage 2003 (astro-ph/0208140); Bisbas 2015 (1507.05621); Tremblin 2014 (1406.1801);
Simpson 2012 (1201.6357); Kurtz & Franco 2002 (astro-ph/0111351); Watson 2008 (0806.0609); Anderson 2014
(1312.6202).

Abstract only: Alves 2017 (1707.02636); Price 2011 (1010.3754); Federrath 2010 (0905.1060); Stutz &
Kainulainen 2015 (1504.05188); Abreu-Vicente 2015 (1507.00538); Roy 2019 (1903.12608); Arzoumanian 2011
(1103.0201); Panopoulou 2017 (1611.07532); Panopoulou 2022 (2111.08125); Rathborne 2009 (0904.4169);
Fiorellino 2021 (2010.15241); Lada 2010 (1009.2985); Murray 2018 (1806.06065); Heiles & Troland 2005
(astro-ph/0501482); Clark 2014 (1312.1338); Miville-Deschênes 1998 (astro-ph/9804209); Hill 2007
(astro-ph/0701477); Gaensler 2008 (0808.2550); Gaensler 2011 (1110.2896); Haverkorn 2008 (0802.2740);
Haverkorn 2004 (astro-ph/0403655); Bhat 2004 (astro-ph/0401067); Jenkins 2001 (astro-ph/0109363); Ampuku
2023 (2312.02551); Hill 2012 (1202.0552); Bluem 2022 (2208.02477); Deharveng 2010 (1008.0926); Beaumont
2014 (1406.2692); Jayasinghe 2019 (1905.12625); Rivera-Soto 2020 (2007.12276).

Not read (as quoted only): Armstrong, Rickett & Spangler 1995; Larson 1981; Stutzki 1998; Green 1993;
Gautier 1992; Miville-Deschênes 2003a; Churchwell 2006 (ApJ 649, 759; numbers from a search-result
snippet of its abstract); Osterbrock & Ferland (Hα yield per recombination).
