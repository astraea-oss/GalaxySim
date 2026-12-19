# Dust temperature, emission and infrared targets

Research for [#23](https://github.com/astraea-oss/GalaxySim/issues/23) (map: [#3](https://github.com/astraea-oss/GalaxySim/issues/3); seam decision: [#14](https://github.com/astraea-oss/GalaxySim/issues/14)).
Researched 2026-12-19. "Dust" here is **interstellar dust**, the medium component from [#5](https://github.com/astraea-oss/GalaxySim/issues/5) and [#9](https://github.com/astraea-oss/GalaxySim/issues/9). It is not the debris dust of `reports/dust.json`.

## Answer in one paragraph

Support ten IR bands: **3.3 and 7.7 µm (PAH), 12, 24, 70, 100, 160, 250, 350 and 500 µm**. Together they cover the three grain populations: PAHs, stochastically heated very small grains, and big grains in equilibrium. Every band maps onto a JWST, WISE, Spitzer, IRAS or Herschel filter. Do not compute the emission from grain physics at bake time. Precompute a **lookup table of emission per H atom against starlight intensity U**, one row per band, from a published dust model: Draine & Li 2007 (DL07), whose MW model has q_PAH = 4.6%, or THEMIS. At U = 1 the DL07 model reproduces the DIRBE high-latitude dust emission per H to within the 20% calibration error for λ ≥ 100 µm. For each medium sample the bake then does one table lookup per band, scaled by n_H × (dust-to-gas ratio / local value). Big-grain temperature follows T ∝ U^(1/(4+β)), which is T ∝ U^(1/6) for β = 2. Estimate U from the model's own stars, as a **coarse 3D grid computed once per galaxy** (~100–125 pc cells, a handful of UV/optical/NIR bands, attenuated by the model's dust). Porter et al. 2017 built the GALPROP 3D ISRF in exactly this form, at 125 pc. Add two local terms: **point heating from young groups and O/B stars** (a 10⁵ L☉ source holds U > 1 out to ~11 pc and U > 100 out to ~1 pc), and **self-shielding** inside clouds from the column the medium query already gives. Score against published numbers:
- dust temperature at the solar circle 17.6 ± 0.1 K (β = 1.8), falling from 24.0 K to 13.9 K with radius in H I gas (Planck 2011 XXI)
- high-latitude dust T = 20.3 ± 1.3 K, β = 1.59 ± 0.12 (Planck 2014 XI), or 17.5 K with β fixed at 2 (Boulanger et al. 1996). Fitted T depends on β, so score band ratios, not T.
- dust power per H 3.4 ± 0.6 × 10⁻³¹ W H⁻¹ (Planck 2014 XI)
- DIRBE emission per H in eight bands (Arendt et al. 1998), and DIRBE plane brightness at l ≈ 44–48° (Hauser et al. 1998)

The data are bundlable: **IRSA states its public data (IRAS, IRIS, DIRBE, Spitzer GLIMPSE/MIPSGAL, WISE) are CC0**. ESA archive data (**Herschel Hi-GAL** and Planck) is CC BY-NC 3.0 IGO, so use it offline only, like Planck. The numbers published in papers can be cited regardless. The ISRF grid takes seconds once per galaxy. In the bake, the extra cost is a table lookup per band per sample the ray march already takes. The real cost is that **IR rays cannot terminate early**, because the Galaxy is nearly transparent beyond ~5 µm.

## 1. Which bands, and why

The IR spectrum of the diffuse ISM has three physically distinct parts (Draine & Li 2007, ApJ 657, 810; Li & Draine 2001, ApJ 554, 778):

| Part | Grains | Heating | Where it peaks |
|---|---|---|---|
| PAH features (3.3, 6.2, 7.7, 8.6, 11.3, 12.7 µm) | PAH molecules, < ~1000 C atoms for the 7.7 µm feature | single-photon (stochastic) heating; the emitted spectrum per unit absorbed power is almost independent of U | 3–13 µm |
| Mid-IR continuum | very small grains, ~5–200 Å | stochastic; grains below ~50 Å spike to T ≳ 40 K after each photon (Li & Draine 2001 §8) | 12–60 µm |
| Far-IR / submm | big grains, ≳ 0.01 µm | steady equilibrium temperature, T ∝ U^(1/(4+β)) | 100–500 µm |

Sodroski et al. (1994, ApJ 428, 638) used DIRBE 140 and 240 µm data. They found that the IRAS 60 µm emission is not equilibrium emission: small, transiently heated grains (~5–200 Å) contribute heavily. A single modified blackbody therefore cannot produce bands below ~70 µm.

Recommended set (each band maps onto a filter with an existing all-sky or plane survey to score against):

| Band | Physics | Survey / instrument analogue | Why keep it |
|---|---|---|---|
| **3.3 µm** | PAH C–H stretch | JWST NIRCam F335M; WISE W1 (3.4); IRAC 1 (3.6) | JWST PAH look; stars dominate here, so the bake's stellar layer must also be computed at 3.3 µm |
| **7.7 µm** | strongest PAH complex | JWST MIRI F770W; IRAC 4 (8.0); GLIMPSE | the iconic "JWST mid-IR" band; (νL_ν)₇.₉ / L_TIR ≈ 0.2 for q_PAH = 4.6% (DL07 §9) |
| **12 µm** | 11.3/12.7 µm PAH plus VSG | WISE W3; IRAS 12; MIRI F1130W | WISE 12 µm full-sky dust atlas exists (Meisner & Finkbeiner 2014) |
| **24 µm** | VSG; warm dust around H II regions | MIPS 24 (MIPSGAL); WISE W4 (22); MIRI F2100W | traces embedded star formation |
| **70 µm** | VSG and warm big grains | MIPS 70; PACS 70; IRAS 60 | the band where the warm, locally heated (Hi-GAL) component shows |
| **100 µm** | big grains, near the SED peak | IRAS/IRIS 100; DIRBE 100 | the SFD anchor; best-calibrated all-sky band |
| **160 µm** | big grains at the peak | PACS 160; MIPS 160; DIRBE 140 | peak of the 17–20 K SED |
| **250, 350, 500 µm** | cold big grains (Rayleigh–Jeans side) | SPIRE (Hi-GAL); DIRBE 240 | column density tracers; cold cores |

Dropping bands: 3.3 µm is the cheapest to drop because stars dominate it. 350 µm can be interpolated between 250 and 500 µm. A minimum useful set is 7.7, 24, 100 and 250 µm, one per regime. Because all bands come from one emission-per-H table, the marginal cost of a band is one table column.

## 2. How the emission is computed

### 2.1 Equilibrium temperature of big grains

A big grain balances absorbed starlight against thermal emission: ∫C_abs c u_λ dλ = ∫C_abs 4π B_λ(T) dλ (Li & Draine 2001, eq. 19). With C_abs ∝ λ^−β in the far-IR, the emitted power scales as T^(4+β), so

**T_d = T_0 · U^(1/(4+β))**, with U = u_★ / u_★,MMP83 (DL07 §4, which gives T ∝ U^(1/6) for β = 2; the same relation is used to model the Hi-GAL temperature gradient, Marsh et al. 2017 §4.3).

- With β ≈ 1.6–1.8 the exponent is 1/5.6–1/5.8. A factor of 10 in U raises T by ~1.5×.
- T_0 (at U = 1) is ~17.5 K for β = 2 (Boulanger et al. 1996, A&A 312, 256), 17.6 K for β = 1.8 (Planck 2011 XXI), and ~20 K for β ≈ 1.6 (Planck 2014 XI). These are the same dust fitted with different β (§4.3).
- Dwek et al. (1997, ApJ 475, 565): beyond 140 µm, emission is dominated by graphite at T ~ 17–20 K and silicate at T ~ 15–18 K in the local ISRF.

The **modified blackbody** I_ν = τ_ν B_ν(T_d), with τ_ν = (σ_e/N_H) N_H (ν/ν₀)^β, is enough for λ ≥ 100 µm. Its opacity per H:
- τ/N_H = 1.0 × 10⁻²⁵ (λ/250 µm)⁻² cm² (Boulanger et al. 1996)
- 0.92 ± 0.05 × 10⁻²⁵ cm² at 250 µm in H I at the solar circle, constant with radius (Planck 2011 XXI)
- σ_e(353 GHz) = (7.1 ± 0.6) × 10⁻²⁷ cm² H⁻¹ × (ν/353 GHz)^1.53 (Planck 2014 XVII)

Opacity per H rises from diffuse to dense gas while T falls (Planck 2014 XI abstract), so molecular gas needs a higher emissivity per H than atomic gas.

### 2.2 Stochastic heating: PAHs and very small grains

Small grains have heat capacities so low that one UV photon heats them far above the equilibrium temperature. Their emission must be computed from a temperature probability distribution P(T) (Li & Draine 2001 §6; DL07). For a game, use these properties:
- At fixed size distribution, the **emitted spectrum per unit absorbed power is almost independent of U** in the single-photon regime. PAH and VSG band emission per H therefore scales ∝ U (and with the PAH abundance q_PAH). Only the big-grain bands change shape with U.
- Model mismatches give the tolerances for these bands. At U = 1, the Li & Draine 2001 model is 18% low at 60 µm, at 55% of the observed value at 12 µm, and at 40% at 5 µm (Li & Draine 2001 §8). DL07 revised the PAH properties to fix most of this. **Use ≥ ±30% tolerance in the 3.3–24 µm bands.**
- q_PAH falls with metallicity: galaxies with 12 + log(O/H) < 8.1 have q_PAH < 1.5% (DL07 §9). With the model's metallicity gradient, outer-disc PAH emission per H should drop more than its big-grain emission. This is a second-order effect. Make it a parameter, default off.

### 2.3 Standard dust models (sources for the emission table)

| Model | What it provides | Availability / licence |
|---|---|---|
| **Draine & Li 2007** (silicate–graphite–PAH) | emission spectra per H for U from 0.1 to 10⁵ (and U_max up to 10⁶), q_PAH 0.47–4.58%, already convolved to IRAS, DIRBE, IRAC, MIPS and IRS bands (DL07 Table 4 for U = 1) | ASCII files, `DL07spec.tgz` (3.9 MB), at [Draine's site](https://www.astro.princeton.edu/~draine/dust/irem.html); **no licence stated**. Use it offline to derive our own table, or recompute. |
| **THEMIS** (Jones et al. 2017, A&A 602, A46): amorphous hydrocarbon + silicate, evolving | emission/extinction via the DustEM code | DustEM Fortran code and THEMIS input data from IAS ([DustEM](https://www.ias.u-psud.fr/DUSTEM/), unreachable during this research); **licence not verified** |
| **DustEM / Compiègne et al. 2011** (A&A 525, A103) | four components (PAH, small amorphous carbon, large amorphous carbon, silicates) fitted to the diffuse high-latitude SED | same as above |

DL07 U = 1, MW (q_PAH = 4.58%) band emissivity per H, ⟨νj_ν⟩ in erg s⁻¹ sr⁻¹ H⁻¹ (DL07 Table 4): IRAC 3.6 µm 1.41e-26, 4.5 µm 3.96e-27, 5.8 µm 3.15e-26, **8.0 µm 7.62e-26**, IRS 16 µm 3.47e-26, 22 µm 2.32e-26, **MIPS 24 µm 2.11e-26**, **70 µm 9.89e-26**, **160 µm 1.94e-25**. The model's dust mass per H is M_dust/M_H = 0.0104, i.e. gas-to-dust 1.36/0.0104 ≈ 131, which matches the ≈ 136 adopted in #5.

**Recommendation:** derive the table offline from published model physics: grain cross-sections from the papers, plus our own P(T) solver run offline. Store per band ε_b(U) = νj_ν/N_H on ~40 log-spaced U values from 10⁻² to 10⁵, at the MW q_PAH. Commit the table and the generator script. Do not bundle `DL07spec` verbatim until its licence is clarified. Alternatively, ask Draine for permission. The physics and numbers are citable either way.

### 2.4 Per-sample emission in the bake

For each ray-march sample s:

```
U(s)      = U_grid(s) · e^(−τ_shield(s)) + Σ_local L_i,heat / (4π r_i² c u_MMP) · e^(−τ_i)
j_b(s)    = n_H(s) · (D/G(s) / D/G_☉) · ε_b(U(s))            (per band b)
I_b      += j_b(s) · e^(−τ_b(0→s)) · Δs
```

- D/G is the per-phase dust-to-gas ratio already decided: ≈1/136 at the Sun, falling with the metallicity gradient, ~0 in hot gas (#5, #9). For the far-IR, apply an emissivity boost of ~1.5–2× in molecular gas. Planck 2014 XI finds σ_e353 rising into denser gas (whole sky 8.4 vs diffuse 6.5–7.0 × 10⁻²⁷ cm² H⁻¹, Table 4). The Planck 2011 XXI molecular value is degenerate with X_CO.
- τ_b at IR wavelengths comes from the same G23 law (#5, valid to 32 µm) and the opacity law above for longer wavelengths. Beyond ~5 µm it is negligible except through dense cores.
- The warm ionised medium also carries dust. Planck 2014 XI reports excess dust emission below N_HI = 10²⁰ cm⁻², possibly from dust in the warm ionised medium. Hot gas stays dust-free.

## 3. The interstellar radiation field from the model's stars

### 3.1 Reference fields

| Model | Method | Grid | Notes |
|---|---|---|---|
| **Mathis, Mezger & Panagia 1983** (A&A 128, 212) | semi-empirical; galactocentric dependence | radial | Defines U = 1. Starlight dominates 0.09–8 µm, dust re-emission 8–1000 µm. Long-wavelength starlight is three diluted blackbodies, (W, T) = (10⁻¹⁴, 7500 K), (10⁻¹³, 4000 K), (4 × 10⁻¹³, 3000 K), plus a UV component (Li & Draine 2001 eq. 18). U_MMP = 1 corresponds to χ = 1.23 relative to Habing at 1000 Å, or G₀ = 1.14 (Li & Draine 2001 note 5). Total starlight energy density 8.64 × 10⁻¹³ erg cm⁻³ ≈ 0.54 eV cm⁻³ (Draine & Weingartner 1996, citing MMP83; secondary attribution) |
| **Porter, Jóhannesson & Moskalenko 2017** (ApJ 846, 67; GALPROP 3D ISRF) | Monte Carlo RT (FRaNKIE), self-consistent scattering, absorption and re-emission; DL07 dust | **±15 kpc in x, y at 0.125 kpc; z ±3 kpc in 52 log bins**; 256 wavelengths 0.0912 µm–10 mm; 5 × 10⁸ packets standard | Two stellar/dust geometries: R12 (Robitaille 2012, arms and spurs) and F98 (Freudenreich 1998, bar and warp). Both match DIRBE/IRIS all-sky intensities within errors. Both under-predict the outer-Galaxy mid-IR. Run time not stated. |
| **Popescu et al. 2017** (MNRAS 470, 2539) | axisymmetric RT fitted to COBE, IRAS and Planck maps | 23 radial × 22 vertical irregular points, 50 pc spacing near the centre and plane | First self-consistent fit of the MW's continuum emission. Total SFR of the two thin discs is 1.25 M☉/yr. **Clumpiness F**: the fraction of non-ionising UV absorbed locally in birth clouds is 0 for the main thin disc and **0.4 for the inner thin disc** (§2). It differs systematically from GALPROP in the UV and mid-IR. Axisymmetric, so no arm/inter-arm contrast. Tables "available in electronic format"; licence not stated. |

### 3.2 Cheap approximation for Galaxy Sim (recommended)

1. **Emissivity grid.** Bin the model's stellar luminosity density into a Cartesian grid at ~100–125 pc (Porter's resolution). Use 4–6 bands (FUV 0.15, NUV 0.23, U/B 0.44, V, I, K) over ±16 kpc × ±16 kpc × ±3 kpc: ~320 × 320 × 60 ≈ 6 × 10⁶ cells. Sources: the smooth stellar components (thin/thick disc, bar/bulge, halo) analytically, plus the young lineage (young groups) summed in. Young groups dominate the UV, so they must be included.
2. **Propagation.** The optically thin field is the convolution of emissivity with 1/(4πr²c). Do it by **3D FFT** with ×2 zero padding (~640 × 640 × 120 ≈ 5 × 10⁷ points). Per band that is ~5 N log₂N ≈ 6 × 10⁹ flops forward and back, **≲ 1 s per band on 8 cores**. Model attenuation with a kernel e^(−r/ℓ_b)/(4πr²). The attenuation length is ℓ_b ≈ 1/(κ_b ρ_dust,mid): ~1 kpc in V for ~1 mag/kpc, and ~3–4× shorter in the FUV. Optionally make it z-dependent by splitting the grid into a few z-slabs. If the FFT kernel is too crude near dense arms, the alternative is a few-direction ray cast per cell: ~10⁶ coarse cells × 64 directions × 100 steps ≈ 6 × 10⁹ steps, ~10 s on 8 cores.
3. **Calibrate** with one global factor per band, so that U at the Sun equals 1 against MMP83. Then check the radial profile against Porter (R12/F98) and Popescu.
4. **Dust re-emission component** of the ISRF (8–1000 µm): it barely heats dust (MMP83 shows silicate grains inside GMCs are heated by the far-IR, but in diffuse gas starlight dominates). Ignore it for heating.
5. **Local heating.** Diffuse U plus point terms from luminous sources within a cutoff. A source of heating luminosity L reaches U = 1 at r₁ = √(L / (4π c u_MMP)) ≈ **11 pc × (L / 10⁵ L☉)^½** (derived from u_MMP = 8.64e-13 erg cm⁻³). That is ~35 pc for a 10⁶ L☉ young group, and U = 100 at r₁/10. A spatial hash of young groups and H II-region stars, the same one #22 needs for ionising luminosity, makes this cheap. Following Popescu's F, part of a young group's UV is absorbed in its own birth cloud. That light reappears as warm (24/70 µm) emission near the group, and the young-group/cloud geometry in the model already places it.
6. **Self-shielding.** Inside molecular clouds and cores, attenuate U by e^(−τ_UV,eff) with τ from the column to the cloud surface. Approximate it with the cloud's own column from its centre, since clouds are discrete per ADR 0001. This produces the observed cold cores: Planck sees T < 13 K in only ~100 sky pixels (Planck 2014 XI). Without shielding, a 0.1 pc core would glow at the diffuse 18–20 K.

The ISRF grid depends only on the galaxy, not on the observer. Compute it once per galaxy (seconds) and cache it with the medium. It is visual-only and belongs in `gx_sky`, not in the canonical `gx_galaxy` (ADR 0005/0007), unless gameplay later needs local radiation.

## 4. Measured targets for the scorecard

### 4.1 Dust temperature and spectral index

| Target | Value | Tolerance / spread | Source |
|---|---|---|---|
| Dust T in H I at the solar circle | **17.6 K** (β = 1.8 fixed) | ±0.1 K stat; use ±1 K | Planck 2011 XXI (A&A 536, A21), §4.1 |
| Radial gradient of H I dust T | **24.0 K (inner) → 13.9 K (outer)**, falling steadily | ring-by-ring values in the paper's Fig. 9 | Planck 2011 XXI, abstract and conclusions |
| Molecular-phase dust T | flatter; peaks in the 3–6 kpc molecular ring and again outside the solar circle (heated by embedded star formation) | qualitative | Planck 2011 XXI §4.1 |
| β (free fit, plane) | 1.8 ± 0.1 | | Planck 2011 XXI §4.1 |
| High-latitude T and β, \|b\| > 15° | **T = 20.3 K (σ 1.3), β = 1.59 (σ 0.12)** | | Planck 2014 XI (A&A 571, A11), Table 3 |
| Whole-sky T, β | 19.7 K (σ 1.4), 1.62 (σ 0.10) | | Planck 2014 XI Table 3 |
| Lowest-N_HI sky | 20.8 K, β 1.55 | | Planck 2014 XI Table 3 |
| High-latitude, β = 2 | **17.5 K** | | Boulanger et al. 1996 |
| Hi-GAL PPMAP mean T vs R | ~flat inside ~6 kpc, then steepening decline | per-sightline T σ ≈ 3.2 K (median), no trend with R | Marsh et al. 2017 (MNRAS 471, 2730), §4.3, §5 |
| Far-IR luminosity split (plane) | 60–75% from cold (17–22 K) dust in H I, 15–30% from ~19 K dust in H₂, < 10% from ~29 K dust in H II regions | | Sodroski et al. 1994, abstract |

**Score band ratios, not fitted temperatures.** T and β are degenerate: the same high-latitude dust is 17.5 K at β = 2 and 20.3 K at β = 1.59. Either fit the model's own output with the paper's fixed β, or score I₁₀₀/I₂₄₀, I₁₄₀/I₂₄₀ and similar directly against DIRBE.

### 4.2 Emission per H atom (high latitude, U ≈ 1)

DIRBE ΔλI_λ/ΔN_H at |b| ≳ 25° (Arendt et al. 1998, ApJ 508, 74, as tabulated in Li & Draine 2001 Table 4). The DIRBE 1σ uncertainty is ±20% (Dwek et al. 1997, as quoted by Li & Draine 2001). The I_ν column is converted by this note (I_ν = λI_λ / ν).

| DIRBE band (λ_eff) | λI_λ/N_H (10⁻²⁶ erg s⁻¹ sr⁻¹ H⁻¹) | I_ν per 10²⁰ H cm⁻² (MJy sr⁻¹) |
|---|---|---|
| 3.5 µm (3.53) | 0.97 | 0.0011 |
| 4.9 µm (4.88) | 1.11 | 0.0018 |
| 12 µm (12.3) | 7.16 | 0.029 |
| 25 µm (20.8) | 3.57 | 0.025 |
| 60 µm (56.0) | 5.30 | 0.099 |
| 100 µm (97.7) | 18.6 | **0.61** |
| 140 µm (148) | 22.5 | 1.11 |
| 240 µm (248) | 10.1 | 0.84 |

Further per-H targets:
- **Total dust power per H**: 3.4 × 10⁻³¹ W H⁻¹ (σ 0.6 × 10⁻³¹) at \|b\| > 15°, 3.5 × 10⁻³¹ over the whole sky. It is "about constant" at high latitude even though T and τ/N_H anti-correlate (Planck 2014 XI Table 4 and abstract). The same 3.4 × 10⁻³¹ W H⁻¹ appears for the southern cap (Planck 2014 XVII §4.1). This is the cleanest single check on the ISRF normalisation, because the power per H is ∝ U.
- Dwek et al. 1997: total IR intensity 6.0 × 10⁻³¹ W per H (from a DIRBE-based model; it includes the mid-IR and uses a different gas normalisation). Record it as context, not as a target.
- 857 GHz (350 µm) emissivity: mean 0.43 MJy sr⁻¹ per 10²⁰ H (range 0.20–0.57) (Planck 2014 XVII §4.1).
- Submm opacity: σ_e353 = (7.1 ± 0.6) × 10⁻²⁷ cm² H⁻¹ (Planck 2014 XVII), 7.0 × 10⁻²⁷ at \|b\| > 15° (Planck 2014 XI Table 4).

### 4.3 Galactic-plane brightness (from inside, l ≈ 44–48°)

DIRBE λI_λ in the plane (Hauser et al. 1998, as tabulated in Li & Draine 2001 Table 4; MJy/sr converted by this note):

| Band (µm) | 2.2 | 3.5 | 4.9 | 12 | 25 | 60 | 100 | 140 | 240 |
|---|---|---|---|---|---|---|---|---|---|
| l = 44°–44°40′, −0°40′ ≤ b ≤ 0 (MJy/sr) | 4.9 | 4.1 | 2.7 | 15.5 | 14.6 | 91 | **375** | 958 | 678 |
| l = 47°30′–48°, \|b\| ≤ 15′ (MJy/sr) | 5.3 | 4.1 | 2.5 | 12.3 | 11.0 | 68 | 294 | 736 | 519 |

DIRBE beams are 0.7°, so compare after smoothing the bake to DIRBE resolution. Li & Draine needed U ≈ 2 to fit these sightlines (their §9).

**Longitude and latitude profiles** should come from committed summary tables, as for the optical sky (#7):
- median I_ν against l in |b| < 1°, 1° < |b| < 5° and so on, per band, from IRIS 12/25/60/100 and DIRBE 140/240 (CC0)
- the same for GLIMPSE 8 µm and MIPSGAL 24 µm (CC0, |l| ≤ 65°, |b| ≤ 1°)
- WISE 12 µm cirrus (Meisner & Finkbeiner 2014)

Hi-GAL 70–500 µm is ESA data, CC BY-NC 3.0 IGO: reduce it offline for comparison only, and cite the published profiles (Marsh 2017; PPMAP products at Cardiff, licence not stated).

### 4.4 Global

- Galaxy luminosity: Porter 2017 and Popescu 2017 reproduce DIRBE/IRIS within errors. A clean single primary value for the MW's total IR luminosity was **not found** in this research. A FIRAS/DIRBE fit uses log L/L☉ = 10.25, from a figure caption only, not verified. Leave it as an open target or derive it from the model.
- PAH power fraction: (νL_ν)₇.₉ / L_TIR ≈ 0.2 for q_PAH = 4.6% (DL07 §9). Treat it as a model-internal consistency check.

## 5. Dataset licences

| Dataset | Bands | Licence | Bundle? |
|---|---|---|---|
| IRAS, IRIS (Miville-Deschênes & Lagache 2005), Spitzer GLIMPSE/MIPSGAL, WISE, COBE/DIRBE via IRSA | 3.5–240 µm | **"Most data served by IRSA are public, with no usage restrictions" under CC0** per NASA policy, commercial use allowed, licence conveyed with the data; acknowledge IRSA and the mission ([IRSA data use terms](https://irsa.ipac.caltech.edu/data_use_terms.html)). The IRIS copy at CADC is under the Open Government Licence – Canada; cite Miville-Deschênes & Lagache 2005 and DOI 10.26131/IRSA94. | Yes (summary tables) |
| SFD 1998 (100 µm + DIRBE temperature map) | 100 µm | CC0 (#5) | Yes |
| WISE 12 µm dust atlas (Meisner & Finkbeiner 2014) | 12 µm | derived from WISE (CC0) by the authors; hosted at Harvard and LAMBDA; **product licence not verified** | check first |
| Herschel Hi-GAL, Planck | 70–500 µm, submm | **CC BY-NC 3.0 IGO**; commercial use needs ESA authorisation via data.licences@esa.int ([ESA ESDC terms](https://www.cosmos.esa.int/web/esdc/terms-and-conditions)) | No, offline only |
| PPMAP Hi-GAL temperature cubes (Marsh 2017) | — | derived from Hi-GAL; no licence stated | No |
| DL07 model spectra | — | no licence stated | No (regenerate) |
| DustEM / THEMIS | — | not verified (site down) | No until checked |
| GALPROP ISRF files, Popescu 2017 ISRF tables | — | not verified | Offline comparison only |

## 6. Compute cost

| Step | When | Cost estimate (8-core CPU) |
|---|---|---|
| ISRF emissivity grid (~6 × 10⁶ cells × 4–6 bands, analytic components + young groups) | once per galaxy | ~1 s (young groups dominate if there are many: O(N_groups) splats) |
| FFT propagation with attenuation kernel | once per galaxy | ≲ 1 s per band, ~5 s total; a ray-cast alternative ~10 s |
| Emission tables ε_b(U) | offline, committed | 0 at runtime |
| Per bake sample: U lookup (trilinear), local point-source sum (hash, typically 0–10 sources), shielding term, then 1 lookup per IR band | per ray-march step | ~20–50 ns + ~5 ns per band; small next to evaluating the 0.1 pc canonical density at the same step |
| **IR ray length** | per ray | the main cost. τ_V is large in the plane, so optical rays can stop early, but IR rays (≥ 5 µm) see through the whole disc and must be marched to the galaxy edge. In-plane rays are ~3–10× longer than optical rays that terminate at τ ≈ 10. |

Mitigation for the IR ray length: IR emission at a 1024² face (~5′ pixels) beyond a few kpc is smooth. March IR bands at a coarser LOD (larger steps, octave-limited density noise) beyond a distance that depends on pixel footprint. This is the same mip-style LOD a canonical scale-consistent function (ADR 0004) should already support. Alternatively, bake IR at half resolution. Budget check: 6.3 × 10⁶ rays × ~500 coarse steps × ~50 ns ≈ 160 core-s ≈ 20 s on 8 cores, inside the ~1 min budget (#16).

## 7. Open points

- Licences of the DL07 spectra, DustEM/THEMIS, GALPROP ISRF files and the WISE 12 µm atlas: ask or check before bundling anything derived verbatim.
- Exact per-ring dust temperatures (Planck 2011 XXI Fig. 9) and the Sodroski 1997 radial values were not extracted. Digitise them when writing the scorecard.
- MW total IR luminosity: no primary value found (§4.4).
- MMP83 total energy density is quoted through Draine & Weingartner 1996 (8.64 × 10⁻¹³ erg cm⁻³). Another secondary source says 0.43 eV cm⁻³, probably over a different wavelength range. Confirm against MMP83 itself before normalising U.

## Sources

- Draine & Li 2007, ApJ 657, 810, [arXiv:astro-ph/0608003](https://arxiv.org/abs/astro-ph/0608003), Tables 3–4, §4, §9; model spectra [Draine IR emission page](https://www.astro.princeton.edu/~draine/dust/irem.html)
- Li & Draine 2001, ApJ 554, 778, [arXiv:astro-ph/0011319](https://arxiv.org/abs/astro-ph/0011319), eq. 18–19, Table 4, §8–9
- Arendt et al. 1998, ApJ 508, 74; Hauser et al. 1998, ApJ 508, 25 (via Li & Draine 2001 Table 4)
- Dwek et al. 1997, ApJ 475, 565 ([abstract](https://www.cita.utoronto.ca/~mamd/BIB/dwek97.html))
- Boulanger et al. 1996, A&A 312, 256 ([abstract](https://www.cita.utoronto.ca/~mamd/BIB/boulanger96.html))
- Sodroski et al. 1994, ApJ 428, 638 ([abstract](https://www.cita.utoronto.ca/~mamd/BIB/sodroski94.html))
- Planck Collaboration 2011, early results XXI, A&A 536, A21, [arXiv:1101.2032](https://arxiv.org/abs/1101.2032)
- Planck Collaboration 2014, XI, A&A 571, A11, [arXiv:1312.1300](https://arxiv.org/abs/1312.1300), Tables 3–4
- Planck Collaboration 2014, intermediate XVII, A&A 566, A55, [arXiv:1312.5446](https://arxiv.org/abs/1312.5446), §4.1
- Marsh et al. 2017, MNRAS 471, 2730, [arXiv:1707.03808](https://arxiv.org/abs/1707.03808)
- Mathis, Mezger & Panagia 1983, A&A 128, 212 ([abstract](https://www.cita.utoronto.ca/~mamd/BIB/mathis83.html))
- Draine & Weingartner 1996, ApJ 470, 551, [arXiv:astro-ph/9605046](https://arxiv.org/abs/astro-ph/9605046) (MMP energy density)
- Porter, Jóhannesson & Moskalenko 2017, ApJ 846, 67, [arXiv:1708.00816](https://arxiv.org/abs/1708.00816), §II–III
- Popescu et al. 2017, MNRAS 470, 2539, [arXiv:1705.06652](https://arxiv.org/abs/1705.06652), §2, §4
- Jones et al. 2017 (THEMIS), A&A 602, A46, [arXiv:1703.00775](https://arxiv.org/abs/1703.00775); Compiègne et al. 2011, A&A 525, A103, [arXiv:1010.2769](https://arxiv.org/abs/1010.2769)
- Meisner & Finkbeiner 2014, ApJ 781, 5, [arXiv:1312.0947](https://arxiv.org/abs/1312.0947)
- Miville-Deschênes & Lagache 2005, ApJS 157, 302 (IRIS); [IRSA data use terms](https://irsa.ipac.caltech.edu/data_use_terms.html); [ESA ESDC terms](https://www.cosmos.esa.int/web/esdc/terms-and-conditions)
