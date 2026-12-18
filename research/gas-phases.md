# Where each gas phase is and how it is measured

Research for issue #4 (map #3, interstellar medium). The question: where H I, H₂ (traced by CO), warm ionised gas and hot gas sit in the Milky Way, and which measured totals and tolerances the `medium` scorecard group should cite.

Every number below was read from the primary paper (full text or arXiv abstract). Heyer & Dame (2015) is paywalled and has no arXiv copy, so its figures are quoted second-hand from Rice et al. (2016), which states them explicitly. Those rows are marked *(via Rice16)*.

## Conventions that change the numbers

- **R₀.** Galaxy Sim uses R₀ = 8.178 kpc (`crates/gx_galaxy/src/morphology.rs`, `SOLAR_RADIUS_PC`). The sources use other values: KK09 and Levine+06 use 8.5 kpc, Ferrière 2001/2007 rescale to 8.5 kpc, NS06/NS16 use 8.0 kpc, and YMW16 places its arms with 8.3 kpc. Kinematic-distance masses scale roughly as R₀² and lengths as R₀. Between 8.0 and 8.5 kpc that is about a 6 % effect on lengths and 12 % on masses. Most tolerances below are larger than that, so the effect can be absorbed, but a profile fit should rescale R to R/R₀.
- **Helium.** Some masses include helium and metals and some do not. MD17 multiplies by μ = 1.36. Ferrière 2001 uses Σ = 1.42 m_p N, so 70.4 % H. HD15, NS06/NS16 and KK09 quote hydrogen-phase masses. The scorecard must state which convention the sim reports. The recommendation is **hydrogen only, with helium as an explicit ×1.36 (or ×1.42 for Ferrière) factor**.
- **Scale-height definitions.** The sources mix HWHM, FWHM, exponential *h* and sech² *H*. YMW16 gives the conversions: HWHM = 0.693 h_exp = 0.881 H_sech². Each check must compare like with like.
- **X_CO.** The standard value is X_CO = 2×10²⁰ cm⁻² (K km s⁻¹)⁻¹ ± 30 % (Bolatto+13, as adopted by Rice16 and MD17). NS06 used 1.8×10²⁰. X_CO probably rises in the outer Galaxy: RD16 finds 3.7×10²⁰ at R = 11 kpc.

## 1. Atomic gas (H I, 21 cm)

**Total.** M_HI ≈ 8×10⁹ M☉ (KK09 §3.1, from the Kalberla+07 mass model). NS16 independently finds 7.2×10⁹ M☉ within R = 30 kpc (R₀ = 8 kpc) and calls it consistent with KK09. About 10 % of the H I is "anomalous" or extraplanar (KK09; Kalberla & Dedes 2008).

**Radial profile.**
- Inner Galaxy: Σ_HI rises from ~1 M☉ pc⁻² near the centre to ~10 M☉ pc⁻² at R ≈ 10 kpc (MD17 §4.2.1, using NS16 data). KK09 says the surface densities "saturate" at ~10 M☉ pc⁻² for R ≲ 12.5 kpc. Ferrière 2001 Fig. 1 shows a flat-topped H I profile from 3.5 to ~14 kpc that vanishes toward small R. This contrasts with the peaked H₂ profile.
- Outer Galaxy: Σ(R) ≈ 30 M☉ pc⁻² · exp(−(R−R₀)/3.75 kpc) (KK09 §3.1.3; Kalberla & Dedes 2008). This fit is valid outward of the plateau, out to R ≈ 35 kpc. Levine+06 fit Σ = 4.5 exp(−(R−14 kpc)/4.3 kpc) M☉ pc⁻² beyond 14 kpc.
- Midplane density: n(R) ≈ 0.9 cm⁻³ · exp(−(R−R₀)/3.15 kpc) for 7 ≲ R ≲ 35 kpc (KK09 §3.1.3).
- Beyond 35 kpc there is a patchy turbulent halo out to ~60 kpc with scale length 7.5 kpc and σ ≈ 74 km s⁻¹ (KK09; Kalberla & Dedes 2008).
- The disk is lopsided: for R ≳ 15 kpc most of the neutral gas lies in the southern half (KK09; Kalberla & Dedes 2008).
- The H I mass inside the solar circle is method-dependent: 0.75×10⁹ M☉ (NS16, sech² vertical model) versus 1.8×10⁹ M☉ (Kalberla & Dedes 2008, exponential model). **Do not use inner H I mass as a tight target.**

**Vertical structure and flare.**
- Near the Sun, 3.5 < R < R₀, the profile is n(z) = 0.57 cm⁻³ [0.70 e^{−(z/127 pc)²} + 0.19 e^{−(z/318 pc)²} + 0.11 e^{−|z|/403 pc}] (Dickey & Lockman 1990, as given in Ferrière 2001 eq. 2). The FWHM is 230 pc, and the layer is ≲100 pc thick inside 3.5 kpc.
- Phase split at the Sun: CNM has h ≈ 150 pc and n₀ ≈ 0.3 cm⁻³; WNM has h ≈ 400 pc and n₀ ≈ 0.1 cm⁻³; the faint halo component has h ≈ 4 kpc and n₀ ≈ 0.001 cm⁻³ (KK09 §3.2, from Kalberla 2003).
- Flare: the HWHM is h(R) = 0.15 kpc · exp((R−R₀)/9.8 kpc) for 5 ≲ R ≲ 35 kpc (KK09 §3.1.4). Levine+06 measure the thickness growing by a factor ≈ 8 between R = 10 and 30 kpc, with the south thinner than the north.

**Warp.** The H I warp is noticeable from R ≳ 9 kpc and also appears in CO, stars and H II regions (KK09 §3.1.2). It reaches up to ~5 kpc in the north (KK09), or ~+4 kpc north versus −1.5 kpc south (Ferrière 2001). Levine+06 Table 1 fits it as W₀ + W₁ sin(φ−φ₁) + W₂ sin(2φ−φ₂), with each mode growing linearly:

| mode | onset R_k | slope k₁ (pc kpc⁻¹) |
|---|---|---|
| m=0 | 15 kpc | 150 |
| m=1 | 10 kpc | 197 |
| m=2 | 15 kpc | 171 |

(The quadratic k₂ terms are small and negative.) The m=2 mode causes the north–south asymmetry. Scalloping modes at m≈10 and 15 have amplitudes well below those of the warp modes. NS16 report that the inner H I and H₂ disks are "corrugated".

**Arms.** In H I, maps of surface density give no clear spiral pattern (KK09 §3.1.7). Arms appear as perturbations: four logarithmic spirals with pitch 20–25° (Levine, Blitz & Heiles 2006b). Overdense regions coincide with a *thinner* gas layer. NS16 trace the total-gas (H I + H₂) arms with pitch 11–15°.

## 2. Molecular gas (H₂ via CO)

**Total.**
- M_H2 = (1.0 ± 0.3)×10⁹ M☉ *(HD15 via Rice16)*. Of this, ~6.9×10⁸ M☉ lies inside the solar circle and ~2.7×10⁸ M☉ outside, with the outer value uncertain by ±50 %.
- MD17: 1.2×10⁹ M☉ including helium (μ = 1.36), from a catalogue of 8 107 clouds that recovers 98 % of the CO emission at |b| < 5°. That is ≈ 0.9×10⁹ M☉ of H₂ alone.
- NS16: 8.5×10⁸ M☉ (reached by R ≈ 12 kpc; R₀ = 8 kpc). H₂ is 11 % of all neutral gas.
- RD16: 6.5×10⁸ M☉ *within the coverage of their surveys*. This is a lower bound and does not cover the whole Galaxy. 25 % of it is "diffuse" CO, and that share rises from ~10–20 % at R = 3–4 kpc to 50 % at 15 kpc.

**Radial profile.**
- The profile has a central peak (the CMZ) and a second peak, the "molecular ring", at ~0.5 R₀ (NS06). NS06 Table 1 gives Σ_H2 by radius (X = 1.8×10²⁰, R₀ = 8 kpc):

  | R (kpc) | 0–1 | 1–2 | 2–3 | 3–4 | 4–5 | 5–6 | 6–7 | 7–8 | 8–9 | 9–10 | 10–11 |
  |---|---|---|---|---|---|---|---|---|---|---|---|
  | Σ_H2 (M☉ pc⁻²) | 26.7±20.3 | 6.0±5.4 | 3.5±1.8 | 3.5±1.6 | 4.6±2.0 | 3.9±2.0 | 2.8±1.4 | 1.9±1.0 | 0.9±0.7 | 0.5±0.4 | 0.3±0.2 |
  | FWHM (pc) | 48±20 | 56±18 | 68±14 | 88±24 | 78±12 | 102±10 | 84±22 | 90±30 | 186±20 | 182±20 | 160±20 |

- For R > 3 kpc, Σ_H2 falls off exponentially with **scale length 2.0 kpc** (MD17). MD17 note this differs significantly from the older 3.5 kpc of Williams & McKee (1997).
- Molecular fraction f_mol = H₂/(H I+H₂) (Koda+16):
  - ≈ 100 % at the Galactic centre;
  - > 50 % out to R ≈ 6 kpc;
  - 10–20 % at 8.5 kpc averaged over the full disk thickness, or ~50 % in the midplane;
  - about 10 % in the solar neighbourhood (MD17).
- Cloud populations (from MD17, for ticket #6): 60 % of clouds are in the inner Galaxy and hold 85 % of the molecular mass. The high-mass end follows dN/d ln M ∝ M^(−2.0±0.1).

**Vertical structure.**
- At the Sun: FWHM 120 ± 18 pc, Gaussian H_m = 71 pc, n_H2(0) = 0.53 cm⁻³ (Bronfman+88). Clemens+88 give FWHM 136 ± 17 pc, growing as R^0.58 (both via Ferrière 2001).
- Inner Galaxy: FWHM ≈ 110 pc overall. The diffuse CO component has FWHM 130–200 pc and the dense CS-traced gas ≈ 50 pc (RD16). NS06: FWHM 48 pc at the centre rising to ~160 pc at 11 kpc.
- The outer molecular disk flares and warps with the H I. Its centroid rises from a few pc at R₀ to ~150 pc at R = 14 kpc (RD16). It lies above the plane toward l = 90° and below toward l = 270° (MD17).

**Arm contrast.**
- In the inner Galaxy the molecular mass in the arms is only **≈ 1.5×** that of the inter-arm medium (SEDIGISM; Colombo+22). Flux PDFs show no significant arm/inter-arm difference.
- Azimuthal variation of f_mol is ~20 % in the molecule-dominated inner disk and 40–50 % in the atom-dominated outskirts (Koda+16).
- Gas in the inner Galaxy stays molecular through the arm–interarm cycle.

**Bar region and CMZ.**
- **CMZ:** molecular mass 2–6×10⁷ M☉ within R ≃ 300 pc (Henshaw+23, citing Dahmen+98 and Ferrière+07). That is 3–10 % of all molecular gas in only 0.1 % of the disk area. About ¾ of the emission is at positive longitude and velocity.
  - The CMZ is a ring-like structure with radius ~100–200 pc on x₂ orbits.
  - Ferrière+07 model it with 1.9×10⁷ M☉ H₂ and 1.7×10⁶ M☉ H I. Their inner disk has ~4×10⁶ M☉ and their torus at 130–230 pc ~1.6×10⁷ M☉; they quote ~6×10⁷ M☉ for all matter in 0–500 pc (Launhardt+02).
- **Bar clearing ("holed" Galactic-bulge disk; Ferrière+07):**
  - Outside the CMZ, gas sits in a tilted elliptical disk on x₁ orbits. It is 3.2 kpc long with axis ratio 3.1:1, and its hole is half that size (inner half-size 800 × 258 pc).
  - It is tilted 13.5° about the x-axis and inclined 20°, with its major axis at 48.5°. It holds 3.4×10⁷ M☉ H₂ and 3.5×10⁶ M☉ H I.
  - Between 1.3 and 3 kpc lies a "depression zone" with only ~1.3×10⁷ M☉ H₂ after X_CO correction (Sanders+84, corrected). Its Σ_H2 is ~3.5 M☉ pc⁻² in NS06, so the deficit is relative rather than an empty hole.
  - Ionised gas inside 3 kpc totals 7.1×10⁷ M☉ H⁺: 5.9×10⁷ M☉ WIM and 1.2×10⁷ M☉ hot.

## 3. Warm ionised medium (WIM; pulsar DM and Hα)

**Gaensler+08** (high-latitude pulsars with independent distances, excluding low-latitude sight lines contaminated by H II regions and arms):
- exponential scale height **H = 1830 (+120 / −250) pc**;
- midplane volume-averaged density **⟨n_e⟩₀ = 0.014 ± 0.001 cm⁻³**;
- cloud density n_c = 0.34 ± 0.06 cm⁻³;
- midplane filling factor f = 0.04 ± 0.01, rising to ~30 % at |z| ≈ 1–1.5 kpc.

The perpendicular DM is n₀H ≈ 25.6 pc cm⁻³.

**YMW16** (189 pulsars with independent distances; Table 2):
- Thick disk (the diffuse WIM), sech²: n₁₀ = 0.01132 ± 0.00043 cm⁻³ and H₁ = 1673 ± 53 pc. The product n₁₀H₁ = 18.9 ± 0.9 cm⁻³ pc. The disk is cut off radially beyond B_d = 15 kpc with sech²((R−15 kpc)/2.5 kpc), falling to ~15 % by 19 kpc. There is no radial gradient inside 15 kpc.
- Thin disk (the molecular-ring annulus): n₂₀ = 0.404 ± 0.051 cm⁻³, ring radius B₂ = 4 kpc, sech² radial width A₂ = 1.2 kpc. Its scale height is K₂·H(R), with K₂ = 1.54 ± 0.16 and H(R) = 32 + 1.6×10⁻³R + 4.0×10⁻⁷R² pc (R in pc). This shape is fitted to the CO flare of NS06.
- Spiral arms: 4 arms (Hou & Han 2014 H II-region fit, pitch 9.8–11.4°) with n_a ≈ 0.10–0.135 cm⁻³ at R = 4 kpc. Widths are 300–500 pc, the radial scale A_a = 11.7 ± 1.5 kpc, and the vertical factor K_a = 5.0 ± 0.15. The Local arm is weak (0.0057 cm⁻³).
- Galactic-centre disk: n_GC0 = 6.2 ± 2.6 cm⁻³, A_GC = 160 pc, H_GC = 35 pc.
- Local Bubble factor J_LB = 0.48 ± 0.06. Gum Nebula n = 1.84 cm⁻³. Loop I n = 1.9 cm⁻³.
- Warp γ_w = 0.14 ± 0.07.
- Fermi bubbles are modelled as ellipsoidal cavities, but J_FB is fixed at 1, so they have no effect.

**Earlier models.** NE2001 has H ≈ 950 pc with n₀ = 0.035 cm⁻³ (YMW16 §1). YMW16 notes that its own midplane density is ≈ ⅓ of NE2001's and its scale height ~70 % larger. The robust observable is the product n₀H, not either factor alone.

**Totals.** M_WIM ≈ 2×10⁹ M☉ (KK09) and ≳ 1.6×10⁹ M☉ including helium (Ferrière 2001 Table I). Σ_WIM at the Sun is ≈ 1.4 M☉ pc⁻², with n ≈ 0.2–0.5 cm⁻³ in clouds and T ≈ 8000 K.

## 4. Hot ionised gas (X-rays, O VII/O VIII)

- **Disk-like hot component** (Nakashima+18, Suzaku):
  - n = n₀ e^{−R/R₀} e^{−|z|/z₀} with n₀ = 3.8 (+2.2/−1.2)×10⁻³ cm⁻³, R₀ = 7.0 (+2.1/−1.7) kpc, z₀ = 2.7 (+0.8/−0.7) kpc.
  - Mass ~5×10⁷ M☉. T = 0.26 keV (3.0×10⁶ K), varying by ±30 %.
  - It emits most of the X-rays. Earlier absorption studies found n₀ = 1–5×10⁻³ cm⁻³ and z₀ = 2–9 kpc. A disk+sphere fit gives z₀ = 1.8 (+0.7/−0.8) kpc.
- **Spherical halo** (Miller & Bregman 2015):
  - modified β-model with n₀r_c^{3β} = 1.35 ± 0.24 cm⁻³ kpc^{3β} and β = 0.50 ± 0.03, at T ≈ 2×10⁶ K;
  - mass 3.8 (±0.3)×10⁹ M☉ within 50 kpc and 4.3 (+0.9/−0.8)×10¹⁰ M☉ within 250 kpc;
  - metallicity ≳ 0.3 Z☉.
  - It holds most of the hot mass but little of the emission.
- **Local hot gas.** Local Bubble n_H ≈ 0.0065 cm⁻³ at T ~10⁶ K. Superbubbles give a local hot volume filling factor of ~20 % (Ferrière 1998, via Ferrière 2001). McKee & Ostriker's ~70 % is now considered too high.

## Recommended `medium` scorecard targets

Tolerances follow the source's own uncertainty where one is given. Where sources disagree, the tolerance (marked †) spans their spread.

| Check | Target | Tolerance | Source |
|---|---|---|---|
| H I total mass (disk, R < 30–35 kpc, H only) | 8.0×10⁹ M☉ | 7.2–8.0×10⁹; ±15 %† | KK09; NS16 |
| H I extraplanar / anomalous fraction | 10 % | ±5 pp† | KK09; Kalberla & Dedes 08 |
| H I outer surface-density scale length (R₀ < R < 35 kpc) | 3.75 kpc | ±0.5 kpc† (Levine+06: 4.3 kpc beyond 14 kpc) | KK09 |
| H I Σ plateau (inner, R ≲ 12 kpc) | ~10 M☉ pc⁻² peak near 10 kpc, ~1 at centre | factor 1.5† | KK09; MD17 / NS16 |
| H I midplane n at R₀ / scale length | 0.9 cm⁻³ (local avg 0.57, Dickey & Lockman) / 3.15 kpc | ±0.3 cm⁻³†, ±0.5 kpc† | KK09; Ferrière 01 |
| H I HWHM flare | 0.15 kpc · e^{(R−R₀)/9.8 kpc} | ±20 %† at each R; ×8 thickness growth from 10 to 30 kpc | KK09; Levine+06 |
| H I warp m=1 slope (R > 10 kpc) | 197 pc kpc⁻¹ | ±25 %† | Levine+06 Table 1 |
| H I warp N/S asymmetry | max +4 to +5 kpc N, −1.5 kpc S | qualitative (m=2 present) | Ferrière 01; KK09 |
| H₂ total mass (H only) | 1.0×10⁹ M☉ | ±0.3×10⁹ | HD15 (via Rice16); MD17 0.9 (H only) |
| H₂ inside / outside R₀ | 6.9×10⁸ / 2.7×10⁸ M☉ | ±30 % / ±50 % | HD15 (via Rice16) |
| H₂ Σ scale length (R > 3 kpc) | 2.0 kpc | ±0.5 kpc† | MD17 |
| H₂ molecular-ring Σ (4–6 kpc) | 4–5 M☉ pc⁻² (X = 1.8e20) | ±2 | NS06 Table 1 |
| H₂ FWHM at R₀ | 120 pc | ±18 pc | Bronfman+88 via Ferrière 01 |
| H₂ FWHM inner (3–7 kpc) | ~90–110 pc | ±25 pc | NS06; RD16 |
| f_mol | > 50 % inside 6 kpc; 10–20 % at R₀ (column) | ±10 pp† | Koda+16; MD17 |
| H₂ arm / inter-arm mass ratio (inner) | 1.5 | ±0.5† | Colombo+22 |
| CMZ H₂ mass (R ≲ 300 pc) | 2–6×10⁷ M☉ | range | Henshaw+23; Dahmen+98; Ferrière+07 |
| CMZ positive-l share | ~75 % | ±10 pp† | Henshaw+23 |
| Bar depression zone 1.3–3 kpc H₂ | ~1.3×10⁷ M☉ (Σ ≈ 3.5) | factor 2† | Ferrière+07; NS06 |
| WIM perpendicular DM n₀H (one side) | 18.9 pc cm⁻³ (sech²) | ±0.9; 25.6 (exp, Gaensler) as upper | YMW16; Gaensler+08 |
| WIM scale height | 1.67 kpc (sech²) / 1.83 kpc (exp) | ±53 pc / +120 −250 pc | YMW16; Gaensler+08 |
| WIM midplane ⟨n_e⟩ | 0.0113 / 0.014 cm⁻³ | ±0.0004 / ±0.001 | YMW16; Gaensler+08 |
| WIM midplane filling factor | 0.04 | ±0.01 (→ ~0.3 at 1–1.5 kpc) | Gaensler+08 |
| WIM total mass | 2×10⁹ M☉ (≳ 1.6×10⁹ with He) | ±30 %† | KK09; Ferrière 01 |
| Thin ionised ring peak n_e | 0.40 cm⁻³ at R = 4 kpc | ±0.05 | YMW16 |
| Hot disk z₀ / R₀ / n₀ | 2.7 kpc / 7.0 kpc / 3.8×10⁻³ cm⁻³ | +0.8 −0.7 / +2.1 −1.7 / +2.2 −1.2 | Nakashima+18 |
| Hot halo mass (< 50 kpc) | 3.8×10⁹ M☉ | ±0.3×10⁹ | Miller & Bregman 15 |
| Local hot filling factor | ~20 % | factor 2† | Ferrière 98 via Ferrière 01 |

## Findings that touch other tickets

1. **Arm contrast for molecular gas is low.** Colombo+22 find an arm/inter-arm mass ratio of ≈ 1.5, and Koda+16 find that gas stays molecular between arms. The map's starting position of "high gas contrast" arms is not supported for the inner disk; it is supported only for H I and for star formation. This bears on #6 and #9.
2. **The gas warp is not the stars' warp.** The sim's warp is a pure m=1 starting at 9.26 kpc with a slope of 148 pc kpc⁻¹ and node 17.4°. The H I warp has m=1 at ≈ 197 pc kpc⁻¹ from 10 kpc, plus m=0 and m=2 modes from 15 kpc, giving a +4–5 kpc north versus −1.5 kpc south asymmetry. If gas strictly shares the stellar warp, the far-north outer disk and the view from outside will be wrong. This bears on #9, #11 and #16.
3. **The H₂ scale length is 2.0 kpc beyond 3 kpc** (MD17). Most of the H₂ is inside R₀. Star formation derived from H₂ will therefore concentrate young groups inward more than the present model may, which affects #13 (re-baselining).
4. **The bar region is not a clean hole.** Inside the sim's 5 kpc bar there is a CMZ (2–6×10⁷ M☉, lopsided toward +l), a tilted, holed x₁ disk out to 1.6 kpc, and a 1.3–3 kpc depression that still has Σ_H2 ≈ 3.5. Ferrière+07's geometry uses a 3.2 kpc bar half-length, whereas the sim uses 5 kpc (the long bar), so the clearing radius needs a decision.
5. **Mass conventions decide pass or fail.** H₂ estimates range from 0.65×10⁹ (survey-limited) to 1.2×10⁹ M☉ (with helium). The scorecard must fix whether masses include helium and which R₀ they use.
6. **For the WIM, score n₀H (the perpendicular DM), not H alone.** Scale heights from 0.95 to 1.83 kpc all fit the same DMs once n₀ adjusts. YMW16 also has no radial WIM gradient inside 15 kpc.
7. **Hot gas is two components.** The emission comes from a thick disk with z₀ ≈ 2–3 kpc and only ~5×10⁷ M☉. The mass sits in a halo of ~4×10⁹ M☉ within 50 kpc. For the sky query (#7) only the disk component matters for X-ray emission and n_e.

## Sources

- Kalberla, P. M. W. & Kerp, J. 2009, ARA&A 47, 27, "The H I distribution of the Milky Way" (KK09). Full text: https://pages.astro.umd.edu/~richard/ASTRO620/HI_dist_MW_Kerp.pdf
- Kalberla, P. M. W. & Dedes, L. 2008, A&A 487, 951, arXiv:0804.4831
- Levine, E. S., Blitz, L. & Heiles, C. 2006, ApJ 643, 881, arXiv:astro-ph/0601697 (Levine+06)
- Nakanishi, H. & Sofue, Y. 2006, PASJ 58, 847, arXiv:astro-ph/0610769 (NS06)
- Nakanishi, H. & Sofue, Y. 2016, PASJ 68, 5, arXiv:1511.08877 (NS16)
- Heyer, M. & Dame, T. M. 2015, ARA&A 53, 583, doi:10.1146/annurev-astro-082214-122324 (HD15; paywalled). Figures taken from Rice, T. S. et al. 2016, ApJ 822, 52, arXiv:1602.02791 §4.1 (Rice16)
- Miville-Deschênes, M.-A., Murray, N. & Lee, E. J. 2017, ApJ 834, 57, arXiv:1610.05918 (MD17)
- Roman-Duval, J. et al. 2016, ApJ 818, 144, arXiv:1601.00937 (RD16)
- Koda, J., Scoville, N. & Heyer, M. 2016, ApJ 823, 76, arXiv:1604.01053 (Koda+16)
- Colombo, D. et al. 2022, A&A 658, A54, arXiv:2110.06071 (SEDIGISM; Colombo+22)
- Henshaw, J. D. et al. 2023, PPVII, arXiv:2203.11223 (Henshaw+23)
- Ferrière, K., Gillard, W. & Jean, P. 2007, A&A 467, 611, arXiv:astro-ph/0702532 (Ferrière+07)
- Ferrière, K. 2001, Rev. Mod. Phys. 73, 1031, arXiv:astro-ph/0106359 (Table I; §II)
- Gaensler, B. M., Madsen, G. J., Chatterjee, S. & Mao, S. A. 2008, PASA 25, 184, arXiv:0808.2550 (Gaensler+08)
- Yao, J. M., Manchester, R. N. & Wang, N. 2017, ApJ 835, 29, arXiv:1610.09448 (YMW16; Table 2)
- Nakashima, S. et al. 2018, ApJ 862, 34, arXiv:1806.04832 (Nakashima+18; Table 3)
- Miller, M. J. & Bregman, J. N. 2015, ApJ 800, 14, arXiv:1412.3116
