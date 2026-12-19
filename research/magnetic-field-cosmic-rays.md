# Magnetic field and cosmic-ray models

Research for [#35](https://github.com/astraea-oss/GalaxySim/issues/35) (map: [#3](https://github.com/astraea-oss/GalaxySim/issues/3); parent feature: [#32](https://github.com/astraea-oss/GalaxySim/issues/32)).
Researched 2026-12-19. Companion note: `research/dust-emission.md` (#23) defines the starlight (ISRF) grid that inverse Compton reuses here.

## Answer in one paragraph

Use **Unger & Farrar 2023 (UF23)** for the coherent field and **Unger & Farrar 2026 (UF26, preprint)** for the random-field amplitude. UF23 is the only modern global model that is smooth, divergence-free, fully closed-form, and ships with uncertainties: a parameter covariance plus an **ensemble of eight variants** that brackets the systematics. It also has a permissively licensed reference implementation (**BSD-2-Clause** C++, Zenodo record CC BY 4.0). It uses **R⊙ = 8.178 kpc**, the same value as the sim's `SOLAR_RADIUS_PC`. UF26 was built on top of UF23 with the same R⊙ and gives a two-to-three-parameter axisymmetric random field: local rms ≈ 4.1–4.4 µG, 1/e height ≈ 1 kpc, no spiral arms. Keep **JF12 + its Planck retune "JF12b" (Planck 2016 XLII)** as a cross-check model only. Its arm geometry is borrowed from NE2001 at 11.5° and R⊙ = 8.5 kpc, its arm-region field is discontinuous, and the Planck retune has no uncertainties ("chosen by eye"). **Do not thread the field onto the sim's arms.** UF23's pitch (10–12°) and arm phases are fitted, and the field does not have to coincide with matter arms. Use the sim's arms, warp and flare where matter really sets the physics: the cosmic-ray sources, the gas targets for pion decay and bremsstrahlung, and the thermal electrons for rotation measures. For cosmic rays, use **separable analytic distributions**: n(x, E) = J_LIS(E) × radial factor × vertical factor. Take the **local interstellar spectra from the closed-form fits of Bisschoff, Potgieter & Aslam 2019**, constrained by Voyager 1 and PAMELA, extended above 100 GeV with the AMS-02 spectral features. Use a **thin-source, absorbing-boundary vertical profile** with halo half-height H = 4–6 kpc (UF23 needs H ≥ 2.9–3.5 kpc). Use a radial profile from the sim's own star-formation/SNR distribution, flattened to match the **Fermi-LAT emissivity gradient** (the "CR gradient problem"). Anchor gamma rays to the **measured local emissivity per H atom**: (1.63 ± 0.05) × 10⁻²⁶ ph s⁻¹ sr⁻¹ H⁻¹ above 100 MeV (Abdo et al. 2009), with spectra from Casandjian 2015. Score against the Haslam 408 MHz profiles tabulated in §4.1 (computed here from the Remazeilles 2015 map), polarized synchrotron at 23/30 GHz, the local field (total 6 ± 2 µG; regular ≈ 2 µG as a kpc-scale average), polar-cap RMs (north 0.0 ± 0.5, south +6.3 ± 0.7 rad m⁻²) and the local CR spectra.

## 1. Which magnetic-field model

### 1.1 Comparison

| | **UF23** (Unger & Farrar 2024, ApJ 970, 95) | **JF12** (Jansson & Farrar 2012a,b) | **JF12b/c** (Planck 2016 XLII) | **Sun08 / Sun10** (Sun et al. 2008; Sun & Reich 2010) | **Han et al. 2006, 2018** | **KST24** (Korochkin, Semikoz & Tinyakov 2025, A&A 693, A284) |
|---|---|---|---|---|---|---|
| Disc | "Fourier spiral": m = 1, 2, 3 modes at r₀ = 5 kpc, fitted pitch α, smooth; or a single local "spur" | 8 log-spiral regions, i = 11.5°, boundaries from NE2001 arms; molecular ring 3–5 kpc | JF12 with b₆ (Perseus) 3.5 µG instead of 4.2 µG (c: more changes) | ASS + reversal ring, pitch −12° (NE2001 average) | arm/interarm reversals from pulsar RMs | spiral arms, pitch ≈ 20° |
| Halo | toroidal (N/S amplitudes) + poloidal X-field ("coasting" or exponential); "twistX" derives the toroidal field from shear of the poloidal field | toroidal (N/S) + X-field | X-field reduced 4.6 → 1.8 µG | double toroidal, opposite sign N/S | — | toroidal + X-field + **Local Bubble** + Fan region |
| Random / striated | coherent only; striation 1 + ξ (ξ_base = 0.35 ± 0.03). Random field: **UF26** | striated β = 1.36; random 13-param spiral model (JF12b) | random: GRF, 4 even arms 0.8, odd 0.4 (relative); β = 10 | random 3 µG uniform (Sun08) | — | none needed (Local Bubble replaces striation) |
| Free params | **20** (base) | 21–22 regular + 13 random | hand-tuned, no fit | ~10, hand-tuned | not a fitted analytic global model | not verified |
| Fit data | 41 686 extragalactic RMs (2838 pixels) + WMAP K + Planck 30 GHz Q/U (also COSMOGLOBE); NE2001 or YMW16 n_e; DRAGON CRE with h_D = 2–10 kpc | WMAP7 22 GHz Q, U (and I for the random field) + > 40 000 extragalactic RMs | Planck 30 GHz synchrotron, Haslam 408 MHz, Planck 353 GHz dust | 408 MHz, 1.4 GHz, WMAP 22.8 GHz PI, RMs | 477 + earlier pulsar RMs | RMs + WMAP/Planck polarization (LOFAR check) |
| Uncertainties | covariance matrix + profile likelihood; **8-model ensemble** | MCMC 1σ per parameter | none ("chosen by eye ... no associated uncertainties") | none | — | yes (method in paper) |
| R⊙ | **8.178 kpc** | 8.5 kpc | 8.5 kpc | 8.5 kpc | — | not checked |
| Closed form | yes, smooth, ∇·B = 0 (except the radial fade functions) | yes, but discontinuous between regions | yes | yes | — | yes |
| Reference code | [GitHub, **BSD-2-Clause**](https://github.com/MichaelUnger/GalacticMagneticFieldUF23); [Zenodo 10.5281/zenodo.10627090](https://doi.org/10.5281/zenodo.10627090), **CC BY 4.0** | none from authors; in CRPropa (**GPL-3.0**) | hammurabi / hammurabiX (**GPL-3.0**) | hammurabi (GPL-3.0) | — | none found |

Sources: UF23 Tables 1–3, §4–5, §7.8 and footnote 17; JF12a §5 and Table 1; JF12b abstract, Table 1 and §4; Planck 2016 XLII §3.3 and Table C.1; Sun et al. 2008 §6; Han et al. 2006 abstract; Han et al. 2018 abstract; KST24 abstract. The licences were read from the GitHub API and the Zenodo API on 2026-12-19.

### 1.2 UF23 details that matter for implementation

- **Disc field** (UF23 eq. 10–15): B(r₀, φ₀) = Σ_{m=1..3} B_m cos(m(φ₀ − φ_m)), with r₀ = 5 kpc and φ₀ = φ − ln(r/r₀)/tan α. Then B_d = (sin α, cos α, 0) B(r₀, φ₀) (r₀/r) h_d(z) g_d(r). Both fades are logistic: h_d at z_d ≈ 0.8 kpc with width w_d ≈ 0.1 kpc; g_d between r₁ = 5 kpc and r₂ = 20 kpc, with widths of 0.5 kpc. **Base pitch α = 10.11 ± 0.13°**; the ensemble spans 9.9–12.1°. The paper's summary pitch for the local field is 11 ± 1°.
- **Base parameters** (Table 3): B₁, B₂, B₃ = 1.09, 2.66, 3.12 µG; φ₁, φ₂, φ₃ = 263°, 97.8°, 35.1°. Toroidal halo: B_N = 3.26, B_S = −3.09 µG, z_t = 4.0 kpc, r_t = 10.19 kpc, w_t = 1.7 kpc. Poloidal: B_p = 0.978 µG, p = 1.43, z_p = 4.5 kpc, r_p = 7.29 kpc, w_p = 0.112 kpc. Striation ξ = 0.346.
- **Ensemble** (Table 2 names): base, expX, spur, neCL, twistX, nebCor, synCG, cre10. Total coherent energy within 20 kpc: {1.3, 1.5, 1.2, 1.2, 0.6, 2.3, 1.2, 1.0} × 10⁵⁵ erg. A factor of ~4 in energy is today's model systematic.
- **CR halo**: the fit quality degrades quickly below h_D ≈ 4 kpc. The 5σ lower limits are **h_D ≥ 2.9 kpc (NE2001) and 3.5 kpc (YMW16)** (UF23 eq. 49). The cosmic-ray model choice matters here (§2).
- **Golden test** from the README: base at (1, 3, 2) kpc → (−1.7697, 0.85706, 0.66356) µG. I compiled the BSD code and reproduced it. Values for the other variants at the same point, from that build: expX (−1.4513, 1.3754, 1.4031); spur (−1.9006, 0.9044, 0.6652); neCL (−1.5118, 0.8062, 0.6794); twistX (−0.8381, 0.5309, 0.4359); nebCor (−2.3675, 1.1433, 0.9048); synCG (−1.5132, 0.7575, 0.5256); cre10 (−1.6816, 0.8216, 0.6618). Use them as unit tests for a Rust port.
- **Frame**: UF23 puts the Galactic Centre at the origin, the Sun on −x, and +y toward l = 90° (its local field points toward atan2(y, x) ≈ 80°). The sim puts the Sun on **+x** with y = d sin l (`morphology.rs::sightline_knot`). The mapping is therefore a **reflection**: x_UF = −x_sim, y_UF = y_sim, z_UF = z_sim, and B_sim = (−B_x,UF, B_y,UF, B_z,UF). Test it by checking that the local field points toward l ≈ 80°.

### 1.3 The random field: UF26

Unger & Farrar, "The Random Magnetic Field of the Milky Way", [arXiv:2608.21293](https://arxiv.org/abs/2608.21293) (v2, 28 Sep 2026, submitted to ApJ; article CC BY-SA 4.0; **no code release found**). It is fitted to the Planck reconstruction of the 408 MHz sky, keeps 97% of the sky, uses the UF23 coherent fields and the UF23 CRE models, and adopts R⊙ = 8.178 kpc.
- Form (eq. 12–14): b_d(r, z) = b_d,⊙ V_d(z) S_d(r) E_d(r)/E_d(R⊙), with E_d = exp(−√(r² + r_c²)/l_r), V_d = sech(arcosh(e) · z/z_d) (1/e at z_d), and S_d a logistic truncation at R_max = 18 kpc, w = 2 kpc.
- **expDisk**: b_d,⊙ = 4.4 ± 0.6 µG, z_d = 1.0 ± 0.2 kpc, l_r = 15 ± 6 kpc, r_c = 1 kpc. **ringDisk**: b_d,⊙ = 4.1 ± 0.6 µG, z_d = 0.9 ± 0.1 kpc, plus a Gaussian annulus with b_a,0 = 4.1 ± 0.7 µG, r_a = 4.5 ± 0.6 kpc, w_a = 2.0 ± 0.2 kpc, z_a = 1.9 ± 0.2 kpc (Table 2).
- No evidence for spiral arms in the random field: adding a 4+1-arm pattern gives Δχ² = 11 for 7 more parameters. No thick random disc either: its amplitude is < 0.7 µG as z₂ → h_D. A large local foreground term was needed, and an isotropic monopole of 4–7 K remains.
- Only the rms enters the ensemble-averaged synchrotron intensity. A procedural turbulent realization (seeded, divergence-free, outer scale ~100 pc; JF12b §1, Planck XLII §2.2) is needed only for the visual "galactic variance" and for polarization depolarization. It is not needed for scoring.

JF12b's random field puts **37 µG** in arm 7 (at r = 5 kpc, falling as r⁻¹). UF26 §8.3 and Planck XLII §3.3.2 both say this was driven by local outer-Galaxy features. Planck replaced it with four equal arms. This is another reason not to adopt JF12 wholesale.

### 1.4 Local values implied by UF23 (computed from the reference code)

At the Sun (UF23 frame (−8.178, 0, 0.0208) kpc), |B_coh| = **0.29 µG (base)**. Across the ensemble it is 0.20–0.47 µG. In UF23 the Sun sits just inside a magnetic arm, near a sign change of B_φ. Along the Sun–GC line, B_y(x) is +2.3 µG at x = −9.0 and −0.2 µG at x = −8.0. The **rms within 1 kpc of the Sun (z = 0) is 1.26 µG (base), 1.44 (neCL) and 1.60 (spur)**, with maxima of 2.4–3.8 µG. At |z| = 1–2 kpc the halo gives 1.6–1.8 µG. **Score the regular field as a kpc-scale average, not at a point.** JF12b found the same tension for JF12: the horizontal local coherent field is 0.5–1.2 µG.

## 2. Cosmic-ray electrons and protons without GALPROP

### 2.1 What Planck 2016 XLII and Orlando & Strong 2013 use

- **Orlando & Strong 2013** (MNRAS 436, 2127). They use **GALPROP** plain diffusion with halo height 4 kpc, as baseline, and the Strong et al. 2010 source distribution (LMPDS). They also test a Lorimer 2006 pulsar distribution and a 10 kpc halo. The field is Sun08/Sun10-style, the Pshirkov ASS and BSS models, and an anisotropic random component. Findings: an anisotropic ("striated") field of 0.7–1.1 × the regular field is required. The local random field is **4.7–5.3 µG**, with scale lengths of 30 kpc in R and 4 kpc in z. The local regular field is 1.5–2.3 µG. **A halo > 4 kpc** is favoured by the high-latitude profiles, and 10 kpc fits best. A flat outer-Galaxy source distribution matches the data best. Changing the source distribution changes outer-Galaxy synchrotron by a factor of 2 (Conclusions 1–5, Table 1).
- **Planck 2016 XLII** uses the GALPROP lepton model **"z10LMPDE" from Orlando13**: |z|_max = 10 kpc, D₀ = 6 × 10²⁸ cm² s⁻¹, electron injection 1.6 / 2.5 / 2.2 with breaks at 4 GV and 50 GV, normalized to 0.3 × 10⁻⁹ (cm² sr s MeV)⁻¹ at 34.5 GeV (Table C.3). The same model is the Commander synchrotron template. They note an effective β = −3.1 from 408 MHz to 30 GHz, "at the steep end of reasonable".
- **UF23 / UF26** use **DRAGON** plain diffusion with h_D = 2–10 kpc (6 kpc for base) and D/h_D = 0.046 kpc Myr⁻¹ at 10 GV (UF23 §4.2). Synchrotron data were converted with β_s = −3.15.
- Older analytic forms, kept for cross-checks:
  - JF12 "WMAP model": C(r, z) = C₀ e^(−r/h_r) sech²(z/h_z), with h_r = 5 kpc, h_z = 1 kpc, p = 3, C(Earth) = 4.0 × 10⁻⁵ cm⁻³ at 10 GeV (JF12a eq. 3–4).
  - Sun08: C = C₀ exp(−(R − R⊙)/8 kpc − |z|/1 kpc), with C₀ = 6.4 × 10⁻⁵ cm⁻³, constant inside 3 kpc and zero above 1 kpc (eq. 11). Orlando & Strong note that this spectrum is 2× theirs.

### 2.2 Local interstellar spectra (closed form)

Bisschoff, Potgieter & Aslam 2019 (ApJ, [doi:10.3847/1538-4357/ab1e4a](https://doi.org/10.3847/1538-4357/ab1e4a), [arXiv:1902.10438](https://arxiv.org/abs/1902.10438)), eq. 12–14. These are GALPROP-plus-3D-modulation fits constrained by **Voyager 1 beyond the heliopause** and **PAMELA 2009**, valid from 4 MeV to 100 GeV. J is in m⁻² s⁻¹ sr⁻¹ GeV⁻¹ (per nucleon for protons), E is kinetic energy in GeV, E₀ = 1 GeV and β = v/c:

- electrons: J_e = 255.0 β⁻² E⁻¹ ((E + 0.63)/1.63)^(−2.43) + 6.4 E² ((E + 15)/16)^(−26)
- positrons: J_e+ = 25.0 β⁻² E^0.1 ((E^1.1 + 0.2^1.1)/(1 + 0.2^1.1))^(−3.31) + 23.0 E^0.5 ((E + 2.2)/3.2)^(−9.5)
- protons: J_p = 2620.0 β⁻² E^1.1 ((E^0.98 + 0.7^0.98)/(1 + 0.7^0.98))^(−4.0) + 30.0 E² ((E + 8)/9)^(−12)
- He, C, B and O are in eq. 15–18. A He/p ratio is needed for the nuclear enhancement of pion production.

Evaluated here: J_p = 3452, 26.1 and 0.049 at 1, 10 and 100 GeV; J_e = 261, 0.274 and 1.1 × 10⁻⁴ at the same energies. **Cross-check**: J_e(10 GeV) gives C = n(E) m_e γ³ = **4.4 × 10⁻⁵ cm⁻³** for a p = 3 law. JF12 adopted 4.0 × 10⁻⁵ and Sun08 quoted 3.2 × 10⁻⁵ as the measured value.

Above 100 GeV, the spectra need extending:
- **AMS-02 protons** (PRL 114, 171103, 2015) harden progressively at high rigidity. Take the break values from the paper's Table I CSV; they were not extracted here.
- **AMS-02 electrons** (PRL 122, 101101, 2019) change index at E₀ = 42.1 (+5.4/−5.2) GeV, from γ = −3.295 ± 0.026 (18–27 GeV) to −3.180 ± 0.008 (56–1400 GeV). These numbers come via the AMS summary pages, not the PRL text.
- Voyager 1 (Cummings et al. 2016, ApJ 831, 18) fixes the < 100 MeV end. H and He share one spectral shape there, with a peak H intensity about 15× the 1 AU value.

### 2.3 Spatial distribution: separable analytic model (recommended form)

n_i(R, φ, z, E) = J_LIS,i(E) · 4π/v · F_i(R, φ) · V_i(z; E)

- **Sources** S(R, φ): the sim's own star-formation / SNR surface density. It already follows its arms and bar, and the medium plan derives star formation from gas. For calibration, use the published radial forms:
  - SNRs: Green 2015 (MNRAS 454, 1517) has (R/R⊙)^α exp(−β(R − R⊙)/R⊙) with α = 1.09, β = 3.87; Case & Bhattacharya 1998 have α = 2.00, β = 3.53 (both with R⊙ = 8.5).
  - Pulsars: Lorimer et al. 2006 model C has B = 1.9(3), C = 5.0(6) in the same form (Table 7).
- **Radial smoothing (protons)**: diffusion smears sources over ~H. The Fermi-measured CR density falls **more slowly than the sources** beyond 5 kpc (Acero et al. 2016 §5.4, the "CR gradient problem"), and GALPROP with SNR sources predicts too steep a gradient. Fit F_p(R) to the Fermi emissivity-per-H profile (Acero 2016 Fig. 8b; Yang, Aharonian & Evoli 2016 Fig. 7) instead of using raw sources. A practical form is S(R) convolved with a 2D Gaussian of σ ≈ H/2, plus a floor so that F_p(R ≥ 15 kpc) ≳ 0.3 F_p(R⊙). Treat both numbers as fit parameters, not as literature values.
- **Proton spectral tilt**: the proton index is 2.81 ± 0.08 in the local annulus (Acero 2016; PAMELA gives 2.820). The pion photon index above 2 GeV runs from ≈ 2.4 in the innermost ring to 2.8 in the outermost (Yang et al. 2016 §III; Acero 2016 Fig. 8c). Model it as J_p(E) × (E/10 GeV)^(−Δ(R)) with Δ(R⊙) = 0. Default it on, because the memory note says to model what is physically present.
- **Vertical profile**: for a thin source layer, diffusion D and free escape at |z| = H, with energy losses treated as catastrophic with time τ(E), the steady state is
  V(z) = sinh((H − |z|)/ℓ) / sinh(H/ℓ), with ℓ = √(D τ).
  It tends to 1 − |z|/H for protons (ℓ ≫ H) and to e^(−|z|/ℓ) for high-energy electrons. This is my derivation from the standard diffusion equation, not a published fit; validate it against UF26 Fig. 3 (E·n_cre at 3 GeV vs z at r = 8.2 kpc for h_D = 2–10 kpc).
  - Electron losses: b(E) ≈ 1.02 × 10⁻¹⁶ (U_B + U_rad)/(eV cm⁻³) E² GeV s⁻¹, so τ ≈ 310 Myr / (E/GeV × U/eV cm⁻³). This is the standard synchrotron+Thomson rate; Klein–Nishina suppression of the starlight term matters above ~100 GeV.
  - With D/H = 0.046 kpc Myr⁻¹ at 10 GV (UF23) and H = 6 kpc, D ≈ 0.28 kpc² Myr⁻¹. At 10 GeV and U ≈ 2 eV cm⁻³ this gives ℓ ≈ 2 kpc. The **2–20 GeV electrons that make 408 MHz–23 GHz synchrotron** (ν_c ≈ 13.1 MHz (b/µG)(E/GeV)²; UF26 §4: 2–6 GeV for 408 MHz) therefore fill a large part of the halo. The 23 GHz electrons (≈ 20 GeV in 4 µG) are more confined.
- **Halo height**: default **H = 6 kpc** (UF23 base, Fermi GIEM 6 kpc), with H = 4 and 10 kpc as variants (Orlando13 favours 10 kpc). The constraints are H ≥ 2.9–3.5 kpc (UF23) and current estimates of 2–10 kpc (UF23 §4.2 citing Weinrich 2020, Evoli 2020, Maurin 2022).
- **Electron radial profile**: use the source profile smoothed over min(ℓ, H). Electrons stay closer to the sources than protons.

### 2.4 Gamma emissivity per H atom

There are two routes, and both are cheap.

1. **Measured route** (recommended as the anchor):
   - Local H I emissivity: **(1.63 ± 0.05) × 10⁻²⁶ ph s⁻¹ sr⁻¹ H⁻¹ above 100 MeV, plus 10% systematic** (Abdo et al. 2009, ApJ 703, 1249; mid-latitude third quadrant). The measured spectrum matches calculations from directly measured CR spectra to within 10%.
   - Casandjian 2015 (ApJ 806, 240) gives the local H I emissivity spectrum from 50 MeV to 50 GeV (10° < |b| < 70°), X_CO = 0.902 × 10²⁰ cm⁻² (K km s⁻¹)⁻¹, and the first detection of gamma emission from H II. He states that the emissivities are reproduced **only if solar modulation is accounted for**, so use LIS, not 1 AU spectra.
   - Diffuse emission = q_local(E_γ) × F_p(R, z) × tilt × (n_HI + 2n_H2 + n_HII) from the sim's medium. q_local includes the local bremsstrahlung share.
2. **Physical route** (for the spectral tilt and the bubbles):
   - Pion decay from J_p via the Kafexhiu et al. 2014 cross-section parametrization (PRD 90, 123014; threshold to PeV, ≤ 20% error), times a nuclear-enhancement factor computed from the He/p LIS ratio.
   - Inverse Compton from J_e on the **CMB** (blackbody, T = 2.7255 K) and on the starlight grid of `research/dust-emission.md`, decomposed into a few diluted graybodies, using the Khangulyan, Aharonian & Kelner 2014 closed forms (ApJ 783, 100; ~1% accuracy, isotropic and anisotropic).
   - Bremsstrahlung from J_e on the gas, with the standard cross-sections (Blumenthal & Gould 1970; not re-checked here).
   - Precompute each as a table of emissivity per unit target density (or per unit radiation energy density) against E_γ. The bake then multiplies by the local densities.

Fermi's own interstellar model (GIEM, Acero et al. 2016 ApJS 223, 26) fits **free emissivities per Galactocentric annulus** plus an IC template, Loop I and the Fermi bubbles. Its fitted emissivities are the target set (§4.3).

### 2.5 Fermi and eROSITA bubbles

- Fermi bubbles: they extend about 50° above and below the GC and about 40° in longitude, with dN/dE ~ E⁻² (Su, Slatyer & Finkbeiner 2010, ApJ 724, 1044). Later work gives ±55° in latitude; a power law with an exponential cutoff (index 1.9 ± 0.2, cutoff 110 ± 50 GeV) or a log-parabola; luminosity 4.4 (+2.4/−0.9) × 10³⁷ erg s⁻¹ (100 MeV–500 GeV); a sharp edge of width 3.4 (+3.7/−2.6)°; and an implied field of 5–20 µG (Ackermann et al. 2014, ApJ 793, 64). Acero 2016 adds a catenary-like base at |b| < 20° with enhanced emission within 4° of the GC.
- eROSITA bubbles: ≈ 14 kpc above and below the GC, ~10⁵⁶ erg (Predehl et al. 2020, Nature 588, 227).
- Recommended model: two analytic bipolar shells in the sim's frame, with a hard electron population (an IC source on CMB + starlight) or a proton population. Use the uniform-brightness interior that the Fermi template assumes, with an edge sharpness of ~3°. UF23 masked them in its fit, so they do not double-count in the field.

## 3. Fitting the sim's geometry

The sim's stellar arms follow Lin et al. 2026, with pitches of 2–18°: Norma 14.86°, Perseus 9.48°, Sagittarius 2.00°, Carina 18.09°, Local 13.56°, Outer 5.33°. The young-group arms use 15.6°, and the stellar arm amplitude starts near the 5 kpc bar end (`morphology.rs`). Other relevant facts:
- **Field pitch ≠ matter pitch.** UF23's fitted pitch is 9.9–12.1° (local 11 ± 1°). KST24 converges to ~20°, close to the Gaia upper-main-sequence arms. JF12's 11.5° is not fitted: it is the NE2001 arm geometry (JF12b §4). Sun08's −12° is the NE2001 average.
- **Magnetic arms need not coincide with gas arms.** Beck 2016 (A&ARv 24, 4): ordered fields are strongest in **interarm** regions (10–15 µG), and dynamo "magnetic arms" lie between gaseous arms. Turbulent fields are strongest in the arms (20–30 µG). Van Eck et al. 2015 (ApJ 799, 35) find that magnetic pitch angles correlate with total gas density and SFR.
- UF26 finds **no** spiral arm signal in the random field.

Recommendations:
1. **Coherent field: use UF23 unchanged** in its own frame (§1.2 reflection), at the same R⊙. Re-threading it onto the sim's arms would invalidate the fitted B_m, φ_m and α. JF12 cannot be re-threaded either, because its b_i belong to NE2001 regions (r₋ₓ = 5.1, 6.3, 7.1, 8.3, 9.8, 11.4, 12.7, 15.5 kpc on the −x axis at R⊙ = 8.5).
2. **Bar**: UF23 cuts the disc spiral inside r₁ = 5 kpc (set to the YMW16 molecular-ring edge), which already matches the sim's 5 kpc bar end. The UF26 ringDisk annulus at r_a = 4.5 ± 0.6 kpc plays the role of the molecular-ring/bar-end turbulence. Use **ringDisk** as the default for that reason.
3. **Warp and flare: an explicit deviation, flagged in the spec.**
   - Evaluate the **disc** components (UF23 disc, UF26 random disc, the CR vertical profile, the CR sources) at z′ = z − z_warp(R, φ), using the same warp function as the gas.
   - Optionally scale z_d and z_d,rand with the gas flare beyond R ≈ 12 kpc.
   - Leave the toroidal and poloidal halo unwarped.
   - Justification: the published fits have little leverage beyond the toroidal cutoff r_t ≈ 10 kpc and the CRE model extent (UF26 truncates at 18 kpc, where n_cre "do not extend to large radii"). The sim's own gas and CR sources do warp, so an unwarped thin field would decouple emission from gas in the outer disc.
   - The shift breaks ∇·B = 0 only at O(dz_warp/dR) ≈ 0.15 (the sim's `WARP_SLOPE`). Score the outer-Galaxy synchrotron latitude centroid and the RM latitude asymmetry with and without it.
4. **Thermal electrons for RMs**: UF23 was fitted with YMW16 or NE2001 n_e. The sim's warm ionized medium (#5/#9) will differ, so RMs test the product. Run one scoring pass with UF23 + the sim's n_e and one with UF23 + an analytic YMW16 thick disc (h_WIM = 1.67 kpc) to separate field errors from n_e errors.
5. **Ensemble**: expose the 8 UF23 variants and the 2 UF26 variants as a canonical "field_model" parameter, with base + ringDisk as the default. The variants span what is known (UF23 §8). Hashes then move only when the choice changes.

## 4. Scoring targets

### 4.1 Haslam 408 MHz (Remazeilles et al. 2015, destriped and desourced; computed here)

These profiles are from `haslam408_dsds_Remazeilles2014.fits` (LAMBDA, HEALPix N_side = 512, RING, Galactic, 56′ beam, sources > 2 Jy removed). I read the map with numpy, using my own RING pix2ang, and took plain pixel means. The values **include** the survey zero level, the CMB and extragalactic background. UF26 applied the Wehus et al. 2017 correction (a monopole of 8.9 ± 1.3 K and a dipole of ≈ 3 K) and still needed a residual monopole of 4–7 K. Planck XLII uses a **±3 K zero-level** uncertainty band.

Longitude profile, |b| ≤ 5°, 10° bins (K):

| l | 0 | ±10 | ±20 | ±30 | ±40 | ±50 | ±60 | ±70 | ±80 | ±90 | 120 | 150 | 180 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| +l | 290 | 246 | 213 | 195 | 159 | 107 | 69 | 74 | 117 (Cygnus) | 69 | 57 | 51 | 38 |
| −l | — | 219 | 229 | 202 | 127 | 122 | 83 | 82 | 59 | 54 | 32 (−120) | 39 (−150) | — |

Plane values (|b| ≤ 1°): l = 0: 978 K; l = ±30: 359 K; l = 60: 95 K; l = 90: 64 K; l = 120: 56 K; l = 180: 39 K.

Latitude profile, 10° bins (K), inner (|l| ≤ 90°) / outer (|l| > 90°):

| b | −85 | −65 | −45 | −25 | −15 | −5 | +5 | +15 | +25 | +45 | +65 | +85 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| inner | 20.9 | 19.8 | 23.0 | 29.3 | 39.4 | 106.9 | 109.9 | 46.8 | 34.5 | 27.6 | 24.8 | 19.6 |
| outer | 20.9 | 18.9 | 19.6 | 23.4 | 29.1 | 44.9 | 41.0 | 28.0 | 21.9 | 18.2 | 17.9 | 17.5 |

Poles: NGP (b > 80°) 18.6 K, SGP 20.9 K; |b| > 30° mean 22.0 K; sky minimum 11.0 K.

Suggested tolerance: after subtracting a fitted monopole (as UF26 does), match the profiles to ±15% in |b| > 10° and ±25% in the plane. Free-free emission is ~10% of 408 MHz in the inner plane (Orlando13 §4), and free-free absorption matters at |b| < 2°. Loop I/NPS (+b, l ≈ 30°) and the Fan region are local features that the global model will miss: mask them, as UF23 and UF26 do. The reference fit quality of UF26 is χ²/ndf = 1.19 (Disk + Ring + Spur).

### 4.2 Synchrotron spectrum and polarization

- Temperature spectral index: 2.76 ± 0.11 over 0.4–7.5 GHz (Platania et al. 1998, ApJ 505, 473). 408–1420 MHz values range over ~2.3–3.0 across the sky (Reich & Reich 1988, via secondary citation). The effective 408 MHz → 30 GHz index is β ≈ −3.1 (Planck XLII), and UF23 used −3.15. Sun08 notes β ≈ −2.5 below 408 MHz.
- **1.4 GHz**: Stockert + Villa Elisa (Reich 1982; Reich & Reich 1986; Reich, Testori & Reich 2001). Use T-T consistency with 408 MHz: the predicted 408/1420 ratio should give β within 2.6–3.0 off-plane.
- **23 GHz**: WMAP K-band I and P (JF12 fitted WMAP7; UF23 averaged WMAP + Planck Q/U). Polarized intensity is a direct test of the coherent + striated field. The reference fit quality of UF23 base is χ²/ndf = 7923/6500 = 1.22 (RM + Q + U).
- Planck: the 30 GHz polarized synchrotron (Commander / PR3/PR4) and the 408 MHz reconstruction used by UF26. Planck products are CC BY-NC 3.0 IGO (per `research/dust-emission.md`), so use them offline only. LAMBDA products (Haslam, WMAP) are NASA public data.

### 4.3 Gamma rays

- Local emissivity above 100 MeV: 1.63 ± 0.05 (stat) ± ~10% (syst) × 10⁻²⁶ ph s⁻¹ sr⁻¹ H⁻¹ (Abdo 2009). Spectral shape 50 MeV–50 GeV from Casandjian 2015.
- Radial gradient: CR density peaks around 3–5 kpc. Beyond 5 kpc it falls more slowly than GALPROP with SNR sources predicts, which overestimates the slope (Acero 2016 §5.4). The measured CR density in the inner Galaxy exceeds the outer Galaxy by "a factor of a few at 10 GeV" (Yang et al. 2016 abstract). Score F_p(R) against Acero 2016 Fig. 8b within its error bars; digitise it when writing the scorecard.
- Spectral tilt: the photon index above 2 GeV is 2.4 (inner) → 2.8 (outer) (Yang 2016), and the local proton index is 2.81 ± 0.08 (Acero 2016).
- Fermi bubbles: shape and spectrum as in §2.5. Luminosity 4.4 × 10³⁷ erg s⁻¹ within the +2.4/−0.9 range.

### 4.4 Local field and rotation measures

| Quantity | Value | Source | Use |
|---|---|---|---|
| Total local field | 6 ± 2 µG (equipartition) | Beck 2001, SSR 99, 243 | total = √(B_coh² (1+ξ)² + b_rand²) averaged over ~1 kpc; UF23 + UF26 give ≈ 4.5–5 µG, inside the band |
| Regular, from pulsar RMs | ≈ 2 µG locally, ≈ 4 µG at 3 kpc | Han et al. 2006, ApJ 642, 868 | kpc-scale rms of B_coh (§1.4) |
| Regular, Beck 2001 | 4 ± 1 µG (polarization; upper limit) and 1.4 ± 0.2 µG (pulsar RM; lower limit) | Beck 2001 | bracketing |
| Regular / random, Sun08 | 2 µG / 3 µG | Sun et al. 2008 abstract | cross-check |
| Random rms | 4.1–4.4 ± 0.6 µG | UF26 Table 2 | direct |
| Very local (LIC) field | 2.93 ± 0.08 µG | Zirnstein et al. 2016, ApJL 818, L18 (via library record) | sanity only; LIC-scale, not Galactic |
| Polar-cap RMs | NGP 0.0 ± 0.5, SGP +6.3 ± 0.7 rad m⁻² (|b| > 77°; σ ≈ 9 rad m⁻²); no coherent vertical field at the Sun; random WIM field ≲ 1 µG | Mao et al. 2010, ApJ 714, 1170 | needs the sim's n_e; score sign and size |
| RM sky | 41 686 extragalactic RMs (UF23 compilation: Taylor 2009 NVSS 37 543, Xu & Han 2014, Van Eck 2022 catalog, O'Sullivan 2023) | UF23 §3.1 | longitude sign pattern: same sign above and below the plane for 90° < l < 270°, antisymmetric in the inner Galaxy (UF23 eq. 9) |

RM = −0.812 ∫ n_e B·dr (UF23 convention; rad m⁻² for cm⁻³, µG, pc).

### 4.5 Local CR spectra

Score the sim's J at R⊙ against Bisschoff 2019 eq. 12–14 within ±10% from 10 MeV to 100 GeV, and against AMS-02 above that. Do not compare to 1 AU spectra below ~20 GeV without modulation. If the sim models the Sun's heliosphere, use force-field φ only as an optional display.

## 5. Cost

- The UF23 field is a few exp, log and trig calls per evaluation: sub-µs, no grids. UF26 adds a sech and an exp.
- The CR model is separable, so there is one 1D LIS table per species plus F(R, φ) (an analytic or 2D lookup) and the V(z) closed form.
- Synchrotron: precompute j_ν(B⊥) for the electron LIS shape at 408 MHz, 1.4 GHz and 23 GHz (1D tables in B⊥, folded with the synchrotron kernel). Use the isotropic angle average for the random part and B⊥ from coherent + striated for Q/U. Faraday rotation only matters at 408 MHz–1.4 GHz polarization, which these bands do not score.
- Gamma rays: one emissivity table per process per band, times local n_H or U, at each ray step. It is optically thin, so like IR the rays cannot terminate early; the dust note's LOD mitigation applies.

## 6. Open points

- UF26 is a preprint (submitted Aug 2026) with no code release. Re-check its parameters on publication.
- KST24's parameter table and licence were not extracted. Its 20° pitch and Local Bubble component are the strongest alternative to UF23's 11° and could become an ensemble member later.
- AMS-02 proton break parameters and the Voyager 1 electron index were not read from the primary text. Take them from the AMS Table I CSV and Cummings et al. 2016 when building the target table.
- The Fermi emissivity-vs-radius points (Acero 2016 Fig. 8b, c) need digitising.
- The analytic V(z) and the radial smoothing in §2.3 are this note's proposal. Validate them against the UF23/UF26 DRAGON n_cre curves (UF26 Fig. 3) before committing.
- The Haslam gain uncertainty (commonly quoted as ~10%) was not verified from Haslam 1982. Only the ±3 K zero level (Planck XLII) and the Wehus 2017 offsets (via UF26) were checked.
- Licences: UF23 code is BSD-2-Clause, compatible with the repo's MIT licence; keep its copyright notice if the Rust port follows it closely. JF12 implementations in CRPropa and hammurabi are GPL-3.0, so re-implement from the papers instead. Parameters published in papers are citable facts.

## Sources

- Unger & Farrar 2024, ApJ 970, 95, [arXiv:2311.12120](https://arxiv.org/abs/2311.12120): §4–5, eq. 10–15 and 49–50, Tables 1–3; code [GitHub UF23](https://github.com/MichaelUnger/GalacticMagneticFieldUF23) (BSD-2-Clause), [Zenodo 10627090](https://doi.org/10.5281/zenodo.10627090) (CC BY 4.0)
- Unger & Farrar 2026, "The Random Magnetic Field of the Milky Way", [arXiv:2608.21293](https://arxiv.org/abs/2608.21293) (v2): eq. 12–16, Tables 1–2, §7–8
- Jansson & Farrar 2012a, ApJ 757, 14, [arXiv:1204.3662](https://arxiv.org/abs/1204.3662): eq. 3–10, Table 1
- Jansson & Farrar 2012b, ApJL 761, L11, [arXiv:1210.7820](https://arxiv.org/abs/1210.7820): Table 1, §4
- Planck Collaboration 2016, intermediate XLII, A&A 596, A103, [arXiv:1601.00546](https://arxiv.org/abs/1601.00546): §3, Tables C.1 and C.3
- Sun, Reich, Waelkens & Enßlin 2008, A&A 477, 573, [arXiv:0711.1572](https://arxiv.org/abs/0711.1572): §6, eq. 11
- Orlando & Strong 2013, MNRAS 436, 2127, [arXiv:1309.2947](https://arxiv.org/abs/1309.2947): Tables 1–2, Conclusions
- Orlando 2018, MNRAS 475, 2724, [arXiv:1712.07127](https://arxiv.org/abs/1712.07127) (electron LIS from multi-frequency data; abstract only)
- Han et al. 2006, ApJ 642, 868, [arXiv:astro-ph/0601357](https://arxiv.org/abs/astro-ph/0601357); Han et al. 2018, ApJS 234, 11, [arXiv:1712.01997](https://arxiv.org/abs/1712.01997)
- Korochkin, Semikoz & Tinyakov 2025, A&A 693, A284, [arXiv:2407.02148](https://arxiv.org/abs/2407.02148) (abstract)
- Beck 2001, SSR 99, 243, [arXiv:astro-ph/0012402](https://arxiv.org/abs/astro-ph/0012402); Beck 2016, A&ARv 24, 4, [arXiv:1509.04522](https://arxiv.org/abs/1509.04522)
- Van Eck et al. 2015, ApJ 799, 35, [arXiv:1411.1386](https://arxiv.org/abs/1411.1386)
- Mao et al. 2010, ApJ 714, 1170, [arXiv:1003.4519](https://arxiv.org/abs/1003.4519)
- Zirnstein et al. 2016, ApJL 818, L18, doi:10.3847/2041-8205/818/1/L18 (value via the Princeton library record and the NASA release)
- Bisschoff, Potgieter & Aslam 2019, ApJ, [arXiv:1902.10438](https://arxiv.org/abs/1902.10438): eq. 12–18, Table 2
- Cummings et al. 2016, ApJ 831, 18 (ADS record 2016ApJ...831...18C; summary only)
- AMS Collaboration 2015, PRL 114, 171103 (protons); 2019, PRL 122, 101101 (electrons; values via [AMS summary](https://ams02.space/fr/node/89))
- Abdo et al. 2009, ApJ 703, 1249, [arXiv:0908.1171](https://arxiv.org/abs/0908.1171)
- Casandjian 2015, ApJ 806, 240, [arXiv:1506.00047](https://arxiv.org/abs/1506.00047)
- Acero et al. 2016, ApJS 223, 26, [arXiv:1602.07246](https://arxiv.org/abs/1602.07246): §5.4
- Yang, Aharonian & Evoli 2016, PRD 93, 123007, [arXiv:1602.04710](https://arxiv.org/abs/1602.04710): §III, Fig. 7
- Green 2015, MNRAS 454, 1517, [arXiv:1508.02931](https://arxiv.org/abs/1508.02931): eq. 4, Table 2; Case & Bhattacharya 1998 via Green
- Lorimer et al. 2006, MNRAS 372, 777, [arXiv:astro-ph/0607640](https://arxiv.org/abs/astro-ph/0607640): eq. 10, Table 7
- Kafexhiu et al. 2014, PRD 90, 123014, [arXiv:1406.7369](https://arxiv.org/abs/1406.7369)
- Khangulyan, Aharonian & Kelner 2014, ApJ 783, 100, [arXiv:1310.7971](https://arxiv.org/abs/1310.7971)
- Su, Slatyer & Finkbeiner 2010, ApJ 724, 1044, [arXiv:1005.5480](https://arxiv.org/abs/1005.5480); Ackermann et al. 2014, ApJ 793, 64, [arXiv:1407.7905](https://arxiv.org/abs/1407.7905)
- Predehl et al. 2020, Nature 588, 227, [arXiv:2012.05840](https://arxiv.org/abs/2012.05840)
- Remazeilles et al. 2015, MNRAS 451, 4311, [arXiv:1411.3628](https://arxiv.org/abs/1411.3628); map from [LAMBDA](https://lambda.gsfc.nasa.gov/product/foreground/2014_haslam_408_get.cfm); Haslam et al. 1982, A&AS 47, 1
- Platania et al. 1998, ApJ 505, 473, [arXiv:astro-ph/9707252](https://arxiv.org/abs/astro-ph/9707252)
- CRPropa3 and hammurabiX licences: GitHub API (GPL-3.0)
