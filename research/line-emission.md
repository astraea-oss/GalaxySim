# Line emission of H II regions and warm ionised gas (issue #22)

Research note answering GitHub issue #22, which came out of *The seam SM2 consumes* (#14). The sky bake
supports the Hα, [O III] and [S II] bands, so SM2 can show natural colour and the Hubble palette. This
note covers what sets each line's brightness in H II regions and in the warm ionised gas, the narrow-band
filter conventions, and measured values to use as scorecard targets.

How to read it. I read every number below in the full text of the paper that reports it (arXiv preprint,
checked December 2026), unless it is marked **(abstract)**, meaning I read only the abstract, or
**(search summary)**, meaning I saw it only in a search-result summary and did not open the source.
Numbers that one paper quotes from another are labelled "as quoted by X". **Derived** means I computed
it from cited inputs; it is not a measurement. **PyNeb** means I computed it with PyNeb 1.1.32 (default
atomic data: H I recombination from Storey & Hummer 1995; [O III] collision strengths from Storey, Sochi
& Badnell 2014; [S II] from Tayal & Zatsarinny 2010 with transition probabilities from Rynkun et al. 2019;
[N II] from Tayal 2011). PyNeb is GPL, so it is an offline tool only; the fitted coefficients below are
numerical facts and can go in our code.

Conventions:

- **R (rayleigh)**: 1 R = 10⁶/4π photons s⁻¹ cm⁻² sr⁻¹ = 2.4 × 10⁻⁷ erg s⁻¹ cm⁻² sr⁻¹ at Hα (Haffner
  2003, §3.3.1). In SI that is 2.41 × 10⁻¹⁰ W m⁻² sr⁻¹ at Hα. **Derived**: for the same photon rate,
  1 R is 3.16 × 10⁻¹⁰ W m⁻² sr⁻¹ at [O III] 500.7 nm and 2.35 × 10⁻¹⁰ at [S II] 672 nm (scaled by λ_Hα/λ).
- **EM (emission measure)** = ∫ n_e n_p dl, in pc cm⁻⁶.
- **Line ratios** are in energy units, as in WHAM papers. **WHAM's "[S II]/Hα" is λ6716 only**, while
  PHANGS and most extragalactic work use the doublet sum λλ6716+6731. At low density the doublet sum is
  1.69 × λ6716 (§1.4). The sky bake's [S II] band holds both lines, so a WHAM ratio must be multiplied by
  ≈ 1.69 before it is compared with the band.
- T₄ = T_e / 10⁴ K.
- "WIM" is our *warm ionised gas*; "DIG" (diffuse ionised gas) is the same phase in other galaxies.

---

## 0. Scorecard summary

Scope: **L** = line physics (unit checks of the emissivity code), **H** = H II regions, **W** = warm
ionised gas (WIM), **S** = the whole sky bake. Tolerances are the observed spread unless marked otherwise.
Intensities are before extinction unless the row says "observed". The sky bake must apply the model's own
dust to compare with observed values; WHAM numbers are *not* extinction-corrected.

| # | Scope | Generated-field statistic | Target | Tolerance | Source |
|---|---|---|---|---|---|
| L1 | line physics | EM ↔ Hα intensity | **EM = 2.75 T₄^0.9 I_Hα(R)** pc cm⁻⁶ (2.25 at 8000 K) | ±3 % (PyNeb gives 2.77 at 10⁴ K) | Haffner 1999 eq. 2; Haffner 2009 §II.A |
| L2 | line physics | Hα effective recombination coefficient, case B | **α_eff(Hα) = 1.168 × 10⁻¹³ cm³ s⁻¹ at 10⁴ K**, ∝ T₄^−1.0 | ±1 % | PyNeb (Storey & Hummer 1995) |
| L3 | line physics | Hα photons per ionising photon (case B, 10⁴ K) | **0.45**; L_Hα = 1.36 × 10⁻¹² Q(H⁰) erg s⁻¹ | ±3 % | **Derived** from L2 and α_B = 2.6 × 10⁻¹³ (Storey & Hummer 1995, as quoted by Kewley 2019) |
| L4 | line physics | intrinsic Hα/Hβ (case B) | **2.86 at 10⁴ K, 2.92 at 8000 K** | ±1 % | PyNeb |
| L5 | line physics | [O III] λ5007/λ4959 | **2.98** (fixed by atomic physics) | ±1 % | PyNeb |
| L6 | line physics | [S II] λ6716/λ6731 vs n_e | **1.45 (n_e ≤ 10), 1.35 (100), 0.90 (10³), 0.52 (10⁴), 0.45 (high-density limit)** | ±2 % | PyNeb (8000–10⁴ K) |
| L7 | line physics | [S II]/Hα, [N II]/Hα, [O III]/Hα per ionic abundance vs T₄ | the fits in §1.3 | ±15 % against Haffner 1999 / Madsen 2006 formulas | PyNeb; Haffner 1999 eqs. 8–11; Madsen 2006 eqs. 2–5 |
| H1 | H II regions | [N II] λ6583/Hα, average over O-star H II regions | **0.27** | range 0.20–0.40 | Madsen 2006 §4 |
| H2 | H II regions | [S II] λ6716/Hα, average over O-star H II regions | **0.11** | range ≈ 0.06–0.14 | Madsen 2006 §4; Haffner 1999 §3.3 (NGC 7000: 0.06, NGC 1499: 0.14) |
| H3 | H II regions | [O III] λ5007/Hα, average over WHAM H II regions | **0.18** with large scatter, rising with the star's T_eff | factor 2 | Madsen 2006 §4 (but see the 0.094 discrepancy in §4.1) |
| H4 | H II regions | where classical H II regions sit in the [N II]/Hα vs [S II]/Hα plane | **[N II]/Hα ≈ 0.25, [S II]/Hα ≈ 0.1**; T_e = 6000–7000 K; S⁺/S ≈ 0.25 | ±30 % | Madsen 2004, as quoted by Haffner 2009 §II.C |
| H5 | H II regions | ionisation stratification of a radiation-bounded region | [O III] fills the centre; a **low-ionisation envelope** (high [S II]/[O III]) surrounds it, thicker than the H⁰/H⁺ front; **density-bounded (optically thin) regions lack the envelope** | qualitative | Pellegrini 2012 §2.1 |
| H6 | H II regions | fraction of optically thin H II regions | **40 % (LMC), 33 % (SMC)**; thin regions dominate above L_Hα ≥ 10³⁷ erg s⁻¹ | ±10 pp | Pellegrini 2012 (abstract) |
| H7 | H II regions | luminosity-weighted escape fraction of ionising photons from H II regions | **≥ 0.42 (LMC), ≥ 0.40 (SMC)** (lower limits) | — | Pellegrini 2012 |
| H8 | H II regions | Hα brightness of a bright nearby H II region | NGC 7000 (North America): **I_Hα = 800 R** | — | Haffner 1999 §3.3 |
| H9 | H II regions | gas-phase abundance gradients (t² = 0) | **12+log(O/H) = 8.86 − 0.044 R_G**, **N: 8.20 − 0.063 R_G**, **S: 7.20 − 0.035 R_G** (R_G in kpc) | slopes ±0.009, ±0.009, ±0.011 | Méndez-Delgado 2022, gradient table (t² = 0) |
| W1 | WIM | median I_Hα sin\|b\| over the WHAM northern sky | **0.68 R** (log = −0.17) | the plane-parallel fit is approximate: I sin\|b\| falls ×2 from sin\|b\| = 0.2 to 1.0 | Haffner 2003 §4.4 |
| W2 | WIM | lognormal PDF of EM sin\|b\| (\|b\| > 10°, H II regions removed) | ⟨log EM sin\|b\|⟩ = **0.146, σ = 0.190 dex** | ±0.02 dex | Hill 2008, already W1 in `research/turbulence-statistics.md` |
| W3 | WIM | Perseus arm Hα vs latitude: scale height of n_e and midplane intensity | **H = 1.0 ± 0.1 kpc** for \|z\| = 750–1700 pc; **I₀ = 5.7 ± 0.2 R** (extrapolated midplane, Perseus arm, observed) | ±0.1 kpc | Haffner 1999 §3.2 |
| W4 | WIM | [N II] λ6583/Hα in the diffuse WIM | **≈ 0.5 typical, sometimes > 1.0** | range 0.3–1.0 | Madsen 2006 §4 |
| W5 | WIM | [S II] λ6716/Hα in the WIM, high-latitude filaments | **≈ 0.2–0.4** (vs ≈ 0.1 in H II regions) | range | Madsen 2006 §5 |
| W6 | WIM | trend of [S II]/Hα and [N II]/Hα | both **rise as I_Hα falls, most steeply below 1 R**, and rise with \|z\| (Perseus arm) | qualitative + slope from Haffner 1999 Fig. 8 | Haffner 1999; Haffner 2009 §II.C |
| W7 | WIM | [S II]/[N II] | **roughly constant**, varying no more than ×2 except near an ionising star; range 0.48–0.84 in one filament | ×2 | Haffner 1999; Haffner 2009; Madsen 2006 §5 |
| W8 | WIM | electron temperature | **6000–9000 K** (Haffner 1999) / **7000–10 000 K** (Madsen 2004); T rises from ≈ 7000 K near the plane to **≳ 9000 K at \|z\| ≈ 1 kpc** (Perseus arm); WIM ≈ **2000 K warmer** than classical H II regions | ±1000 K | Haffner 1999; Madsen 2006 §2; Haffner 2009 §II.C |
| W9 | WIM | S⁺/S | **0.25–0.8**, local diffuse average **0.6–0.65**; 0.3–0.7 by velocity component | ±0.15 | Haffner 1999 §4; Haffner 2009 §II.C |
| W10 | WIM | [O III] λ5007/Hα near the plane | **≈ 0.06** | ±0.03 | Reynolds 1985 as confirmed by Madsen 2006 §2 |
| W11 | WIM | [O III]/Hα vs height along a vertical filament | **0.06 at z ≈ 200 pc, 0.025 at 400 pc, ≤ 0.01 above 700 pc** (O⁺⁺/O ≈ 0.1, 0.04, ≲ 0.02) | ±0.01 | Madsen 2006 §5 |
| W12 | WIM | [O III]/Hα in the WIM relative to H II regions | **≈ 10 %** of the H II region value | factor 2 | Haffner 2009 §II.B |
| W13 | WIM | hydrogen ionisation rate needed by the WIM near the Sun | **≈ 4 × 10⁶ s⁻¹ per cm² column** through the disc, ≈ **1/8** of the stellar ionising photons | factor 1.5 | Reynolds 1984 and Madsen 2006, as quoted by Haffner 2009 §II.A |
| W14 | WIM | ionising flux implied by the Hα skins of H I clouds | **4πJ ≈ 2 × 10⁶ photons cm⁻² s⁻¹**; ionisation parameter 10⁻⁴–10⁻³ | factor 2 | Reynolds 1995, as quoted by Haffner 2009 §II.B |
| W15 | WIM | ionised fraction | **H⁺/H > 90 %** for T > 8000 K | — | Reynolds 1998 and Hausen 2002, as quoted by Haffner 2009 §II.B |
| S1 | sky (external check) | share of a spiral's extinction-corrected Hα that comes from the DIG | **median 37 %, range 20–55 %** (19 PHANGS galaxies, 50 pc resolution) | range | Belfiore 2022 §3.1 |
| S2 | sky (external check) | DIG doublet [S II]/Hα vs face-on Σ_Hα | **log ≈ 0.0 at Σ_Hα < 10³⁸ erg s⁻¹ kpc⁻²; log ≈ −0.5 at 10⁴⁰** (≈ 3.5 R and 350 R face-on, **Derived**) | ±0.1 dex | Belfiore 2022 §5.2.2 |
| S3 | sky (external check) | mean free path of ionising photons in the disc plane | **1.9 kpc** (average; 1.0 and 1.8 kpc in two example galaxies) | factor 2 | Belfiore 2022 (abstract, §4.3) |
| S4 | sky (external check) | contrast in Σ_Hα between DIG and H II regions | **≈ 1 dex**; DIG log Σ_Hα = 38.2 ± 0.6 | ±0.3 dex | Belfiore 2022 §3.1 |

---

## 1. Line physics: computing each line from model quantities

### 1.1 Hα (recombination line)

Hα is emitted in recombination, so its volume emissivity is

  4π j_Hα = n_e n_p α_eff(Hα; T) h ν_Hα.

PyNeb (Storey & Hummer 1995 data, case B, n_e = 10 cm⁻³) gives, over 5000–15 000 K to 0.3 %:

  **4π j_Hα / (n_e n_p) = 3.747 × 10⁻²⁵ T₄^−1.002 e^(−0.059/T₄) erg cm³ s⁻¹**

and α_eff(Hα) = 1.168 × 10⁻¹³ cm³ s⁻¹ at 10⁴ K. Integrating along a sightline gives the WHAM relation
(Haffner 1999 eq. 2; Madsen 2006 eq. 1; Haffner 2003):

  **EM = 2.75 T₄^0.9 I_Hα(R)**, i.e. **I_Hα(R) = EM / (2.75 T₄^0.9)**.

Check (**Derived**): I_Hα(R) = α_eff × EM(cm⁻⁵) / 10⁶ = 1.168 × 10⁻¹³ × 3.086 × 10¹⁸ / 10⁶ × EM = EM / 2.77
at 10⁴ K, and 2.25 at 8000 K, matching Haffner 2009's "1 R ↔ EM = 2.25 cm⁻⁶ pc at 8000 K".

Case B Hα/Hβ = 2.86 at 10⁴ K, 2.92 at 8000 K, 2.99 at 6000 K (PyNeb). Madsen 2006 quotes the *photon*
ratio 3.94 at 8000 K, which is the same thing in photon units.

**Whole H II region** (**Derived**): with α_B(10⁴ K) = 2.6 × 10⁻¹³ cm³ s⁻¹ (Storey & Hummer 1995, as quoted
by Kewley 2019 §1.3), a radiation-bounded region converts each ionising photon into 0.45 Hα photons, so
**L_Hα = 1.36 × 10⁻¹² Q(H⁰) erg s⁻¹** for the part of Q absorbed in the region. Photons that escape
(H7) go to the WIM instead (§3.4).

Strömgren sphere (**Derived**, R_S = (3Q / 4π n² α_B)^1/3, central EM = 2 n² R_S, T₄ = 1):

| Q(H⁰) (s⁻¹) | n (cm⁻³) | R_S (pc) | central EM (pc cm⁻⁶) | central I_Hα (R) |
|---|---|---|---|---|
| 10⁴⁸ | 30 | 3.3 | 5.9 × 10³ | 2.1 × 10³ |
| 10⁴⁹ | 10 | 14.6 | 2.9 × 10³ | 1.1 × 10³ |
| 10⁴⁹ | 100 | 3.2 | 6.3 × 10⁴ | 2.3 × 10⁴ |
| 10⁵⁰ | 1000 | 1.5 | 2.9 × 10⁶ | 1.1 × 10⁶ |

These are 10³–10⁶ R against a WIM of ~1 R at high latitude, so the sky bake needs a high dynamic range in
the line bands.

### 1.2 Collisionally excited lines: the general form

[O III], [S II] and [N II] are forbidden lines excited by electron collisions. Haffner 1999 (eq. 5) gives
the low-density form (each excitation ends in a photon):

  I_ν (ph s⁻¹ cm⁻² sr⁻¹) = (1/4π) ∫ 8.63 × 10⁻⁶ Ω(i,j) / (ω_i T^0.5) f_ν n_i n_e e^(−E_ij/kT) dl,

with Ω the collision strength, ω_i the ground-level statistical weight, E_ij the excitation energy and f_ν
the branching fraction into the line. Dividing by Hα removes the path integral, so in gas of uniform
temperature and ionisation the **line-to-Hα ratio depends only on T, the ionic abundance and (above the
critical density) n_e**:

  line/Hα = (X/H) (X^i/X) (H⁺/H)⁻¹ × A T₄^b e^(−c/T₄).

The exponential is the key sensitivity: the excitation energy is ≈ 1.9 eV for [N II] λ6583 and [S II],
and ≈ 2.5 eV for [O III] λ5007, so a 1000 K change near 8000 K changes these ratios by ~30–50 %. This is
why the WIM, ~2000 K warmer than H II regions, has much higher [N II]/Hα and [S II]/Hα (Haffner 2009 §II.C).

### 1.3 Fitted emissivity ratios (use these in code)

PyNeb, n_e = 10 cm⁻³, energy units, fitted over 5000–15 000 K (max error shown):

| Line | Ratio to Hα per (X^i/H⁺) = A T₄^b e^(−c/T₄) | A | b | c | max err |
|---|---|---|---|---|---|
| [O III] λ5007 | per O⁺⁺/H⁺ | 1.633 × 10⁵ | 0.717 | 2.809 | 0.2 % |
| [S II] λ6716 + λ6731 | per S⁺/H⁺ | 1.133 × 10⁶ | 0.508 | 2.076 | 0.2 % |
| [S II] λ6716 | per S⁺/H⁺ | 6.747 × 10⁵ | 0.490 | 2.084 | 0.2 % |
| [N II] λ6583 | per N⁺/H⁺ | 1.441 × 10⁵ | 0.576 | 2.124 | 0.4 % |

Cross-checks against the published WHAM forms (at T₄ = 0.8):

- [O III]/Hα: Madsen 2006 eq. 5, 1.74 × 10⁵ T₄^0.4 e^(−2.88/T₄) (Osterbrock 1989; Otte 2002) → 4350;
  PyNeb → 4178 (−4 %).
- [N II]/Hα: Haffner 1999 eq. 11, 1.63 × 10⁵ T₄^0.426 e^(−2.18/T₄) → 9710; Madsen 2006 eq. 2 uses
  1.62 × 10⁵ T₄^0.4; PyNeb → 8750 (−10 %).
- [S II] λ6716/Hα: from Haffner 1999 eqs. 2 and 8 (2.79 × 10⁵ T₄^−0.593 e^(−2.14/T₄) EM, in photons),
  converted to energy units: **Derived** 7.5 × 10⁵ T₄^0.307 e^(−2.14/T₄) → 4.8 × 10⁴; PyNeb → 4.3 × 10⁴
  (−12 %). The older Aller (1984) collision strengths account for the difference.
- [S II]/[N II]: Haffner 1999 eq. 10 gives 4.69 (S/N)(S⁺/S)/(N⁺/N) e^(0.04/T₄) T₄^−0.119 for λ6716/λ6583,
  a very weak function of T, which is why the ratio traces S⁺/S rather than temperature.

The 10–12 % differences set the L7 tolerance. PyNeb uses the newer atomic data, so it should be preferred.

### 1.4 Density dependence

- **[S II] doublet ratio** (PyNeb, 8000–10⁴ K): λ6716/λ6731 = 1.46 (n_e = 1), 1.45 (10), 1.35 (100),
  1.19 (300), 0.90 (10³), 0.66 (3 × 10³), 0.52 (10⁴), 0.45 (10⁵). It is the standard density diagnostic,
  sensitive between ~10² and ~10⁴ cm⁻³ (Kewley 2019 §1.4, figure of density-sensitive ratios). The WIM (n_e ~ 0.1) is at the low-density limit.
- **[S II] collisional de-excitation**: the critical densities of the two upper levels are 1.6 × 10³ and
  4.2 × 10³ cm⁻³ (PyNeb, 10⁴ K). The doublet sum, relative to its low-density value, is 0.98 at
  n_e = 100, **0.85 at 10³, 0.40 at 10⁴, 0.06 at 10⁵**. Dense H II regions (compact, ultracompact) are
  therefore [S II]-faint; the fits in §1.3 must be multiplied by this factor.
- **[O III] λ5007**: critical density 6.9 × 10⁵ cm⁻³, so it is density-independent for every H II region
  the model makes (factor 0.91 at 10⁵ cm⁻³).
- **[O III] λ4959** = λ5007 / 2.98, always. The [O III] band should hold both lines only if the filter is
  wide enough (§2).

### 1.5 Ionic fractions: what depends on the star

The fits need X^i/X for each ion. What sets it (Haffner 1999 §4; Madsen 2006 §2; Haffner 2009 §II.B–C;
Pellegrini 2012 §2.1):

- **N⁺/N ≈ H⁺/H**: similar first ionisation potentials (14.5 vs 13.6 eV) and charge exchange, and the
  second potential is 29.6 eV. Photoionisation models give **N⁺/N ≈ 0.8** over a wide range of spectra and
  ionisation parameters (Sembach 2000, as quoted by Madsen 2006).
- **S⁺/S** is set by the S⁺ → S⁺⁺ edge at 23.3 eV, just below He⁰'s 24.6 eV edge. It is **≈ 0.25 in
  classical H II regions** (high ionisation parameter near the star) and **0.25–0.8 in the WIM**, local
  average 0.6–0.65 (W9).
- **O⁺⁺/O** needs photons above 35.1 eV, so it depends steeply on the star's T_eff. Measured: O⁺⁺/O
  ≈ 0.1 at z ≈ 200 pc, falling to ≲ 0.02 above 700 pc (W11). [O III]/Hα and He I/Hα rise with the star's
  T_eff; He I/Hα runs from 0.011 for an O9.5 V star (S276) to 0.037 for WN6 + O6 I (S132) (Madsen 2006
  §4). Pellegrini 2012 models stars of 30 500, 38 000 and 44 500 K (O9.5 V, O6 V, O3 V; Martins 2005
  calibration) and shows ionisation structure "greatly differing" with T_eff.
- **Ionisation parameter** q = Φ_H⁰ / n_H, U = q/c. Local H II regions have **−3.2 < log U < −2.9**
  (Dopita 2000, as quoted by Kewley 2019 §1.3). The WIM has 10⁻⁴–10⁻³ (W14). Low U means low ionisation,
  hence more S⁺ and less O⁺⁺.

**I did not find a primary source with a closed-form O⁺⁺/O(T_eff, U, Z) or S⁺/S(T_eff, U, Z) relation**,
so this is open question 1 in §6. The practical recommendation (§5) is a small, precomputed photoionisation
table.

### 1.6 Worked check: the recipe reproduces the observations

**Derived**: abundances at R_G = 8.2 kpc from Méndez-Delgado 2022 (H9): O/H = 3.2 × 10⁻⁴, N/H = 4.8 ×
10⁻⁵, S/H = 8.2 × 10⁻⁶. With the §1.3 fits:

| Case | T₄ | ionic fractions | predicted | observed |
|---|---|---|---|---|
| classical H II region | 0.70 | S⁺/S 0.25, N⁺/N 0.8 | [S II]λ6716/Hα **0.06**, [N II]/Hα **0.22** | 0.06–0.14 (H2), 0.27 (H1) |
| local WIM | 0.80 | S⁺/S 0.6, N⁺/N 0.8 | [S II]λ6716/Hα **0.22**, [N II]/Hα **0.34** | 0.2–0.4 (W5), ≈ 0.5 (W4) |
| high-z WIM | 0.90 | S⁺/S 0.6, N⁺/N 0.8 | [S II]λ6716/Hα **0.31**, [N II]/Hα **0.49** | rising toward ≈ 0.5–1 (W4, W6) |
| WIM near plane | 0.80 | O⁺⁺/O 0.1 | [O III]/Hα **0.13** | 0.06 (W10) |
| H II region, hot star | 0.80 | O⁺⁺/O 0.5 | [O III]/Hα **0.66** | 0.18 average, large scatter (H3) |

H II regions and the WIM come out within ~30 % using physical T and ionic fractions alone. [O III] needs
the right O⁺⁺/O, which the WHAM numbers suggest is lower than my guesses (≈ 0.05 near the plane).

---

## 2. Narrow-band filters and the Hubble palette

**The Hubble palette** ("SHO") maps **[S II] → red, Hα → green, [O III] → blue**. It comes from the WFPC2
images of M16 (Hester et al. 1996, AJ 111, 2349), whose filters were F673N ([S II]), F656N (Hα) and F502N
([O III]) **(search summary**: I confirmed the filter assignment from the HST proposal and the colour
mapping from a figure caption quoting Hester 1996, not from the paper). The 2014 WFC3 re-image used
F657N (Hα + [N II]) for green instead.

HST WFC3/UVIS narrow-band filters (WFC3 Instrument Handbook §6.5; width = passband rectangular width, the
equivalent width divided by peak throughput, not FWHM):

| Filter | Pivot λ (Å) | Width (Å) | Lines inside |
|---|---|---|---|
| F656N | 6561.4 | 17.6 | Hα; [N II] λ6548 and λ6583 at the edges (±8.8 Å half-width) |
| F657N | 6566.6 | 121 | Hα + both [N II] lines |
| F658N | 6584 | 27.6 | [N II] λ6583 |
| F502N | 5009.6 | 65.3 | [O III] λ5007 (λ4959 is 50 Å away, outside) |
| F673N | 6765.9 | 117.8 | [S II] λ6716 + λ6731 |
| F631N | 6304.3 | 58.3 | [O I] λ6300 |
| F487N | 4871.4 | 60.4 | Hβ |
| F645N | 6453.6 | 84.2 | continuum |

**[N II] contamination of "Hα"**: the SHASSA Hα filter (3.2 nm) transmits 39 % at λ6548 and 26 % at
λ6583 against 78 % at Hα. Gaustad 2001 (§2.2) works the case where λ6583 equals Hα: about 33 % of the
measured "Hα" is then [N II]. VTSS and most amateur Hα filters (typically 3–7 nm, not checked against a
primary source) have the same problem. WHAM resolves the lines spectrally and does not.

Implication: for "natural colour" (UBVRI, eye) and for photos with wide Hα filters, **[N II] λλ6548,6583 is
part of the red light**, comparable to Hα in the WIM (W4). See §5.3.

---

## 3. How the lines vary in space

### 3.1 Across an H II region: ionisation stratification

Pellegrini 2012 §2.1 (Cloudy models, Q = 10⁴⁹ s⁻¹, T_eff 38 000 and 43 000 K): "highly ionized inner zones
dominated by O²⁺ and S²⁺ to outer envelopes dominated by O⁺ and S⁺. The low-ionization transition zone is
thicker than the narrow H⁰/H⁺ ionization front where the [S II] volume emissivity peaks." Hence:

- **[O III]** fills the inner, high-U volume and fades before the edge. For a cool star (late O, B) the
  O⁺⁺ zone shrinks to nothing and the region is [O III]-faint.
- **Hα** follows n_e n_p and fills the whole ionised volume. In a bubble blown into a cloud (our model's H II
  regions; shell/radius 0.25–0.4 from #20) it is limb-brightened in the dense shell.
- **[S II]** (and [N II], [O I]) peak at the **ionisation front** at the rim, and in the low-ionisation
  envelope just inside it. On pillars and globules this is the bright rim seen in the Hubble palette.
- In the **Hubble palette**, a radiation-bounded region therefore looks blue/teal inside, green in the
  body and red/orange at the rim. **A density-bounded (optically thin) region has no red rim** and leaks
  ionising photons (H5, H6).
- Observed contrast: the ζ Oph H II region shows the ion temperature rising from **6000 K at the centre to
  8000 K at the edge** (hardening of the radiation with distance), with nonthermal width falling from 8 to
  4 km s⁻¹ (Baker 2004, as quoted by Haffner 2009 §II.C).

### 3.2 With height in the warm ionised gas

- **Hα** falls with \|z\| with an n_e scale height of **1.0 ± 0.1 kpc** in the Perseus arm (W3); Haffner
  1999 notes T rising with \|z\| would raise this by ~20 %, and extinction would lower it ~10 %. Haffner's H is the
  n_e scale height (I_Hα ∝ e^(−2\|z\|/H), so Hα itself falls with H/2). Haffner 2009 gives **1000–1800 pc** for
  the range of n_e scale heights. The map's adopted WIM scale height (≈ 1.7 kpc, from #4) sits at the top
  of that range and above the Perseus-arm value; check which quantity #4's number describes.
- **[N II]/Hα and [S II]/Hα rise** with \|z\| and with falling I_Hα, most steeply below 1 R (W6). The rise is
  mostly **temperature** (≈ 7000 K → ≳ 9000 K at 1 kpc, W8), since [S II]/[N II] stays roughly constant
  (W7). WHAM directions with I_Hα < 1 R have [N II], [S II] (and [O II]) comparable to Hα (Haffner 2009
  §II.C).
- **[O III]/Hα falls** with height in the Milky Way (W11): the hard (> 35 eV) photons die out within a few
  hundred pc. This differs from some edge-on galaxies where [O III]/Hα ≳ 0.2 and rises with z (Collins & Rand
  2001; Miller & Veilleux 2003, as quoted by Madsen 2006). PHANGS attributes [O III] in faint DIG to hot,
  low-mass evolved stars ("HOLMES"), contributing ~2 % of the Hα but much of the [O III] (Belfiore 2022
  abstract). The Milky Way's WIM near the Sun shows little of that.
- Superbubble walls (Orion–Eridanus) have enhanced [S II]/Hα and very low [O III]/Hα (≲ 0.02) and He I/Hα
  (≲ 0.015) (Madsen 2006 §6).
- **Required heating**: photoionisation alone has trouble explaining the highest [N II]/Hα and [S II]/Hα and
  the rise of T with z; an extra heat source of order 10⁻²⁶ erg s⁻¹ cm⁻³ is discussed (Haffner 2009 §II.C and
  §VII). For a generator this does not matter: **give the WIM a temperature that rises
  with \|z\|** (or falls with n_e) and the line ratios follow.

### 3.3 With metallicity (Galactic radius)

At fixed T and ionic fractions, every forbidden-line ratio scales linearly with X/H (§1.3), and the
gradients are −0.044 (O), −0.063 (N) and −0.035 (S) dex kpc⁻¹ (H9). But metal lines are the main coolant,
so lower metallicity also means hotter gas, which raises the ratios exponentially. In PHANGS, the
higher-metallicity inner regions have *lower* [S II]/Hα at fixed Σ_Hα (Belfiore 2022 §5.2). **The model
should not scale line ratios by abundance alone**; T must respond too (open question 2).

### 3.4 The H II region–WIM connection

Ionising photons that leak from H II regions (H7) power the WIM (W13). PHANGS reproduces the DIG Hα map with
leakage from H II regions and a **1.9 kpc** in-plane mean free path (S3); the WIM line ratios rise as the
leaked radiation dilutes and hardens. This links H II region optical depth (radiation- or density-bounded),
which also sets whether a region has an [S II] rim (§3.1), to the WIM Hα budget.

---

## 4. Measured surveys and how to score against them

### 4.1 What each survey offers

| Survey | What | Resolution / sensitivity | Licence | Use |
|---|---|---|---|---|
| **WHAM-SS** (Haffner 2003 north; south DR1) | velocity-resolved Hα, all sky (north: δ > −30°, 37 565 spectra) | 1°, 12 km s⁻¹, 0.15 R (3σ) | **none stated** on the data-release page; figures "suitable for use in presentations or posters with proper attribution" | offline only: W1, latitude profiles |
| WHAM [N II], [S II], [O III], He I pointed maps (Haffner 1999; Madsen 2006) | line ratios | 1° | published tables | offline only: W4–W12 |
| **Finkbeiner 2003** composite (VTSS + SHASSA + WHAM) on LAMBDA | full-sky velocity-integrated Hα | 6′ FWHM | **none stated** on the LAMBDA page; "available on the WWW for public use" (abstract) | offline only: sky Hα postcards |
| **SHASSA** (Gaustad 2001) | southern Hα images, δ < +15° | 0.8′; 2 R per pixel, 0.5 R smoothed; includes [N II] | **no licence**; acknowledgement and citation required for publications | offline only |
| **VTSS** (Dennison 1998) | northern Hα images | arcmin | not checked | offline only |
| **PHANGS-MUSE** (Emsellem 2022; Belfiore 2022; Groves 2023) | resolved line maps of 19 spirals; 30 790 nebulae, 23 244 H II regions | ~50–70 pc | **no licence found** (ESO archive and CADC; PHANGS data page states none) | offline only: S1–S4 |
| **PyNeb** atomic data | emissivities | — | **GPL-3** code; atomic data from papers | offline tool; fitted coefficients are facts we can commit |

None of these is cleared for bundling. All targets above are **scalar summaries that go in committed
scorecard tables with citations**, the same approach the dust research (#5) took for non-commercial maps.

Note on H3: Madsen 2006 states an average H II region [O III]/Hα of **0.18** in §4 and §6, but the Fig. 9
caption gives **0.094** for "the H II region average". I used 0.18 with a factor-2 tolerance; someone with
Table 2 open should settle it.

### 4.2 Recommended sky-bake checks

1. **Hα all-sky** from Sol: median I_Hα sin\|b\| = 0.68 R over \|b\| > 3°, falling by ×2 between sin\|b\| =
   0.2 and 1 (W1); the EM sin\|b\| lognormal (W2). Compare the observed sky (with the model's extinction).
2. **Perseus-arm latitude profile** at ℓ = 125°–152°: ln I_Hα vs tan\|b\|, giving H ≈ 1.0 kpc (W3).
3. **Line-ratio vs intensity**: on the bake, [N II]/Hα and [S II]/Hα vs I_Hα must rise below ~1 R; H II
   region pixels cluster at ([N II], [S II])/Hα ≈ (0.25, 0.1) (H4, W4–W7).
4. **[O III] budget**: WIM [O III]/Hα ≤ 0.06, falling with \|b\|; H II regions ~0.1–0.2 or more (H3, W10–W12).
5. **From outside the Galaxy**: DIG fraction 20–55 % of Hα (S1); doublet [S II]/Hα vs Σ_Hα (S2); DIG vs H II
   contrast ~1 dex (S4).

---

## 5. Recommendations for the model

### 5.1 What each H II region needs (canonical medium, `gx_galaxy`)

- Q(H⁰) and an effective T_eff of the ionising source (earliest star dominates, Pellegrini 2012).
- Shell density n_e (sets R_S, the [S II] doublet ratio and de-excitation), electron temperature T_e,
  metallicity from the gradient (H9).
- **Optical depth class** (radiation- vs density-bounded) or an escape fraction, which sets the [S II] rim
  and feeds photons to the WIM.
- Ionic fractions O⁺⁺/O, S⁺/S, N⁺/N as a function of radius in the bubble. Recommended: a small table of
  **ionic fraction vs (T_eff, log U, Z, normalised radius)** precomputed offline with a photoionisation code
  (e.g. Cloudy) and committed as our own data. Until then, a two-zone model works: inner zone (r < r_O⁺⁺)
  with O⁺⁺/O from T_eff, S⁺/S ≈ 0.1; envelope with O⁺⁺ ≈ 0, S⁺/S → 1 at the front; r_O⁺⁺/R_S grows with T_eff.
- T_e from 6000–7000 K for solar-neighbourhood H II regions (H4), hotter at low metallicity.

### 5.2 What the warm ionised gas needs

- n_e (already present), **a temperature field T(z)** rising from ≈ 7000 K at the plane to ≈ 9000–10 000 K
  at \|z\| ≈ 1 kpc (W8), and S⁺/S ≈ 0.6 (W9), N⁺/N ≈ 0.8, O⁺⁺/O ≈ 0.1 → ≲ 0.02 with height (W11).
- These give [N II], [S II] and [O III] directly from §1.3; no extra free parameters.

### 5.3 What the sky bake should compute (`gx_sky`)

- Per voxel/sample: j_Hα from n_e n_p and T (§1.1); j_[O III] (λ5007, plus λ4959 = λ5007/2.98 if the band
  is wide); j_[S II] (λ6716 + λ6731) with the density factor (§1.4).
- Apply the model's extinction at each line's wavelength. Radiance in W m⁻² sr⁻¹ (convention for R above).
- **Add [N II] λλ6548,6583** (λ6548 = λ6583/3, Gaustad 2001), at least into the broad R band and as an
  optional narrow band, because it is ≈ 0.3–1 × Hα in the WIM and contaminates every wide Hα filter.
- Expect dynamic range ~10⁶ between bright compact H II regions and the faint WIM.

---

## 6. Open questions

1. **Closed-form ionic fractions.** No primary source found giving O⁺⁺/O and S⁺/S as functions of (T_eff, U,
   Z); needs an offline Cloudy grid committed as a table (Cloudy's licence still to check).
2. **WIM temperature vs metallicity and height**: the observed T(z) is phenomenological, and the heat source
   unknown. Is a fitted T(z, R) acceptable for the canonical medium?
3. **H3 discrepancy** (0.18 vs 0.094) in Madsen 2006 needs Table 2.
4. **Orion and other reference nebulae**: I did not extract surface brightness and line ratios for Orion,
   M16, Rosette etc. They would make good per-object postcards.
5. **Planetary nebulae and supernova remnants** (MASH is a PN catalogue) are strong [O III] and [S II]
   sources in real narrow-band skies. They are in the fog; without them the model's [O III] sky will be
   dimmer and its [S II] filaments (SNRs) missing.
6. **Scattered Hα**: part of the low-latitude Hα may be light scattered by dust (Wood & Reynolds 1999, as
   quoted by Haffner 2003). Does the bake model dust scattering of line light?

---

## 7. References

- Belfiore F. et al. 2022, A&A 659, A26, "A tale of two DIGs" — [arXiv:2111.14876](https://arxiv.org/abs/2111.14876)
- Gaustad J. E. et al. 2001, PASP 113, 1326, SHASSA — [arXiv:astro-ph/0108518](https://arxiv.org/abs/astro-ph/0108518)
- Finkbeiner D. P. 2003, ApJS 146, 407, full-sky Hα template — [arXiv:astro-ph/0301558](https://arxiv.org/abs/astro-ph/0301558); data: [LAMBDA](https://lambda.gsfc.nasa.gov/product/foreground/fg_halpha_get.html)
- Groves B. et al. 2023, MNRAS 520, 4902, PHANGS–MUSE nebular catalogue — [arXiv:2301.03811](https://arxiv.org/abs/2301.03811) (abstract and data-availability only)
- Haffner L. M., Reynolds R. J., Tufte S. L. 1999, ApJ 523, 223 — [arXiv:astro-ph/9904143](https://arxiv.org/abs/astro-ph/9904143)
- Haffner L. M. et al. 2003, ApJS 149, 405, WHAM Northern Sky Survey — [arXiv:astro-ph/0309117](https://arxiv.org/abs/astro-ph/0309117)
- Haffner L. M. et al. 2009, Rev. Mod. Phys. 81, 969, "The warm ionized medium in spiral galaxies" — [arXiv:0901.0941](https://arxiv.org/abs/0901.0941)
- Hester J. J. et al. 1996, AJ 111, 2349, WFPC2 imaging of M16 — [ADS](https://ui.adsabs.harvard.edu/abs/1996AJ....111.2349H) **(search summary)**
- Hill A. S. et al. 2008, ApJ 686, 363 — see `research/turbulence-statistics.md`
- Kewley L. J., Nicholls D. C., Sutherland R. S. 2019, ARA&A 57, 511 — [arXiv:1910.09730](https://arxiv.org/abs/1910.09730)
- Madsen G. J., Reynolds R. J., Haffner L. M. 2006, ApJ 652, 401 — [arXiv:astro-ph/0609558](https://arxiv.org/abs/astro-ph/0609558)
- Méndez-Delgado J. E. et al. 2022, MNRAS 510, 4436, Galactic abundance gradients with Gaia EDR3 distances — [arXiv:2112.12600](https://arxiv.org/abs/2112.12600)
- Arellano-Córdova K. Z. et al. 2020, MNRAS 496, 1051 — [arXiv:2005.11372](https://arxiv.org/abs/2005.11372) (companion gradient study, not used for numbers)
- Pellegrini E. W. et al. 2012, ApJ 755, 40, optical depth of H II regions in the Magellanic Clouds — [arXiv:1202.3334](https://arxiv.org/abs/1202.3334)
- STScI, WFC3 Instrument Handbook §6.5, UVIS spectral elements — [hst-docs.stsci.edu](https://hst-docs.stsci.edu/wfc3ihb/chapter-6-uvis-imaging-with-wfc3/6-5-uvis-spectral-elements)
- WHAM-SS data release — [astro.wisc.edu](https://www.astro.wisc.edu/research/research-areas/galactic-astronomy/wham/wham-sky-survey/wham-ss-data-release)
- PHANGS data page — [sites.google.com/view/phangs/home/data](https://sites.google.com/view/phangs/home/data)
- PyNeb 1.1.32 (Luridiana, Morisset & Shaw 2015, A&A 573, A42), GPL-3 — atomic data: Storey & Hummer 1995 (H I), Storey, Sochi & Badnell 2014 ([O III]), Tayal & Zatsarinny 2010 and Rynkun et al. 2019 ([S II]), Tayal 2011 ([N II])
