# Milky Way molecular clouds, the gas–star-formation law, and where young groups sit (issue #6)

Research note answering GitHub issue #6. Every number below was read in the full text of the paper
that reports it (arXiv preprint, checked December 2026). Numbers that one paper quotes from another
are labelled "as quoted by X". Anything I could not confirm in a primary text is marked **unverified**.
Heyer & Dame (2015, ARA&A 53, 583) is not on arXiv and I could not get the full text, so its
numbers appear only as other papers quote them.

Conventions: γ is the differential index in dN/dM ∝ M^γ, so γ = −1.6 means dN/dM ∝ M^−1.6.
Masses are H₂ only unless the text says "incl. He" (factor 1.36). "Inner" and "outer" Galaxy mean
inside and outside the solar circle.

---

## 1. Cloud counts and catalogue completeness

| Catalogue | Tracer / method | N clouds | Mass captured | Limits |
|---|---|---|---|---|
| **Miville-Deschênes, Murray & Lee 2017 (MD17)** | Dame+2001 ¹²CO, Gaussian decomposition plus hierarchical clustering, whole plane, \|b\| < 5° | **8107** | **98 % of ¹²CO emission**; total H₂ **1.2 × 10⁹ M☉** (1.6 × 10⁹ incl. He, μ = 1.36) | X_CO = 2 × 10²⁰ cm⁻² (K km s⁻¹)⁻¹, R₀ = 8.5 kpc. Masses run from "a few M☉" to 2.2 × 10⁷ M☉ |
| **Rice et al. 2016** | Dame+2001 ¹²CO, dendrograms | **1064** (1039 with resolved distances) | 2.45 × 10⁸ M☉ = **25 (+10.7/−5.8) %** of the Galaxy's H₂ | Mass floor 3 × 10³ M☉ (outer) and 3 × 10⁴ M☉ (inner). Excludes \|l\| ≲ 13° and \|v_LSR\| ≲ 10 km s⁻¹ local gas. R₀ = 8.34 kpc |
| Rice 2016, by region | | 428 inner, 611 outer | inner 1.93 × 10⁸ (28 % of the inner H₂; "35 %" after a coverage correction); outer 5.37 × 10⁷ (19.9 %) | |
| Lee, Miville-Deschênes & Murray 2016 | the MD17 catalogue after size cuts | 5469 GMCs, of which 191 are matched to star-forming complexes | | |
| Roman-Duval et al. 2010 | GRS ¹³CO plus UMSB ¹²CO, inner Galaxy, quadrant I | 580 (750 with M–R masses) | complete above 4 × 10⁴ M☉ | |
| Colombo et al. 2019 (COHRS) | ¹²CO(3–2), SCIMES, quadrant I | > 85 000 (about 35 500 well resolved, about 540 with good distances) | 35 % of clouds lie within the arms | |
| Duarte-Cabral et al. 2021 (SEDIGISM) | ¹³CO(2–1), SCIMES, inner Galaxy | 10 663 (10 300 with distances; science sample 6664) | | |

- Heyer & Dame (2015), as quoted by MD17 and Rice16: total H₂ = **(1.0 ± 0.3) × 10⁹ M☉**, of which
  **about 6.9 × 10⁸** lies inside the solar circle and **about 2.7 × 10⁸** outside. The outer value is
  uncertain by ±50 %.
- MD17 vs Rice16: MD17 itself notes that Rice16 holds 25 % of the H₂ mass while MD17 holds 98 % of the
  emission. The two catalogues are not inconsistent; they define a "cloud" differently. MD17
  assigns all emission, including faint diffuse gas, to clouds. Rice16 keeps only massive, well-located
  ones. **A cloud count is only meaningful with a mass floor attached.**
- MD17 mass budget: about 5000 clouds with M ≤ 10⁵ M☉ hold < 10 % of the mass. **Half the mass is in
  clouds with M > 8.4 × 10⁵ M☉, and there are about 460 of those.** About 60 % of clouds are in the
  inner Galaxy, and they hold 85 % of the mass.
- MD17 sight lines: 30 % cross a single cloud and 25 % cross two.

## 2. Mass function

| Source | Region | γ (dN/dM ∝ M^γ) | Truncation / max | Fit range |
|---|---|---|---|---|
| **Rice 2016** | inner (QI + QIV) | **−1.6 ± 0.1**, truncated, N₀ = 11 ± 6 | **M₀ = (1.0 ± 0.2) × 10⁷ M☉** (QI 8.6 ± 2.6 × 10⁶; QIV 1.5 ± 0.6 × 10⁷) | M > 10⁵ M☉ |
| **Rice 2016** | outer (QII + QIII) | **−2.2 ± 0.1**, not truncated | M₀ = (1.5 ± 0.5) × 10⁶ M☉; "almost no clouds above 10⁶ M☉ outside the solar circle" | M > 3 × 10⁴ M☉ |
| Rosolowsky 2005 | inner MW | −1.5 ± 0.1, truncated | M_max = 10^6.5 M☉ (Rice16 quotes "≈ 3 × 10⁶") | heterogeneous catalogues |
| Rosolowsky 2005 | outer MW | −2.1 ± 0.2, no cutoff | — | |
| Rosolowsky 2005 | M33 / LMC | −2.9 ± 0.4 / −1.7 ± 0.2 (LMC truncated at 10^6.5) | | |
| Colombo 2019 (COHRS) | quadrant I | **−1.7**, truncated | M₀ ~ 3 × 10⁶ M☉; size function dN/dR ∝ R^−2.8, R₀ = 70 pc | three decades in mass |
| Roman-Duval 2010 | GRS, inner | −1.64 ± 0.25 (written as "Φ = dN/d ln M ∝ M^−1.64", but compared with γ = −1.5 literature, so in practice γ; the notation is ambiguous) | | M > 10⁵ M☉ |
| Williams & McKee 1997, as quoted by Rice16 | QI inner | −1.6 | M₀ = 6 × 10⁶ M☉ | |
| **MD17** | all clouds | high-mass end "dN/d ln M ∼ M^−2.0±0.1" | max cloud 2.2 × 10⁷ M☉ | extreme high-mass tail |

**Discrepancy to note.** MD17 does *not* report separate inner and outer slopes. The ~1.6 / ~2.2 pair
in the issue comes from Rice16, and Rosolowsky 2005 gives 1.5 / 2.1. MD17's single tail slope is
printed as dN/d ln M ∝ M^−2.0, which would mean γ = −3.0. Yet in the same caption MD17 says "the
largest clouds hold most of the molecular gas", and its cumulative-mass figure puts half the mass in
M > 8.4 × 10⁵. Both statements require γ > −2. The text and the figure caption also differ in the
sign of the exponent. **I treat MD17's slope as unreliable or mislabelled and use Rice16 for γ.**

Medians from MD17 Table 2 (all / inner / outer):
- M: 3.8 / 7.8 / 1.6 × 10⁴ M☉. Means: 15.1 / 22.6 / 5.4 × 10⁴ M☉.
- R: 25.1 / 25.2 / 24.9 pc. The most probable R is about 30 pc, and the range runs from < 1 to about
  150 pc.
- Σ: 16.5 / 31.6 / 7.0 M☉ pc⁻². Means: 28.6 / 41.9 / 10.4.
- σ_v: 3.6 / 4.6 / 2.5 km s⁻¹.
- Median α_vir = 8.5. Only 15 % of clouds have α_vir ≤ 3, but those hold 40 % of the mass.
- Median τ_ff = 10.1 Myr (inner 7.6, outer 17.2).

The size distribution is nearly identical in the inner and outer Galaxy. Inner clouds are more massive
because they are denser per unit area (higher Σ), not because they are larger.

## 3. Size–mass relation and surface density (Larson's third law)

- **MD17: M = 36.7 R^2.2±0.2** (M☉, pc; bisector fit, Pearson r = 0.89). The exponent is compatible with 2,
  and Σ is uncorrelated with R (r = 0.08), so n_H₂ ∝ R⁻¹. The scatter plot shows **two ridgelines: inner
  and outer clouds lie on separate M–R sequences**. As a check, R = 25 pc gives 4.4 × 10⁴ M☉, close to
  the median mass.
- Roman-Duval 2010: M = (228 ± 18) R^2.36±0.04, with a median Σ of 144 M☉ pc⁻² (GRS ¹³CO).
- Heyer et al. 2009: re-deriving the Solomon+87 clouds from ¹³CO gives **median Σ = 42 M☉ pc⁻²**, against
  206 M☉ pc⁻² from Solomon et al. 1987's virial masses. Heyer 2009 also finds σ_v/R^½ ∝ Σ^0.5.
- Solomon 1987 "Σ ~ 170 M☉ pc⁻²" (as quoted by MD17 and Lombardi 2010). MD17 attributes the high
  Solomon / Roman-Duval values to brightness-threshold cloud definitions, which miss the faint outskirts.
- Lombardi, Alves & Lada 2010 (local clouds, NIR extinction): M = a π R^γ with γ ≈ 2.0 at every
  threshold. Σ is set by the threshold: a = 41 M☉ pc⁻² above A_K = 0.1, 73 above 0.2, 149 above 0.5,
  264 above 1.0 and 380 above 1.5, with about 11–14 % scatter. Within a single cloud the M–R relation
  does *not* hold. The constant column density is a property of a cloud ensemble at a fixed threshold.
- **Σ changes with Galactocentric radius.** MD17 finds Σ spans 2–300 M☉ pc⁻² and decreases systematically
  with R_gal. The mode of the outer-Galaxy Σ distribution is about 1/10 of the inner mode, and the
  median ratio inner/outer is about 4.5. Part of this may come from X_CO rising with R_gal. Heyer & Dame
  estimate that effect at up to ~50 % (as quoted by MD17), which is smaller than the observed factor 4.

## 4. Galactocentric distribution of H₂

- MD17 (cloud-based Σ_H₂ in rings): **Σ_H₂ = 83 exp(−R_gal / 2.0 kpc) M☉ pc⁻²**, fitted over 4–17 kpc. That
  gives about 1.2 M☉ pc⁻² at 8.5 kpc and about 6.8 at 5 kpc. The scale length of 2.0 kpc replaces the
  3.5 kpc of Williams & McKee 1997. The local molecular fraction f_H₂ is about 10 %. The ring
  enhancement inside about 6–8 kpc comes mainly from **higher Σ per cloud** and only secondarily from
  more clouds.
- MD17 describes the "molecular ring" as lying between 3 and 6 kpc (introduction) or 3–7 kpc (section
  4.2.1). Their face-on map suggests arm-like structure, not a true ring.
- Roman-Duval 2010 (quadrant I): the azimuthal Σ_H₂ **peaks between 4 and 5 kpc**. It is enhanced along the
  Scutum-Crux and Sagittarius arms; the Perseus arm is not detected in molecular gas. Rice16 and MD17
  also find few clouds in the nearby Perseus arm.
- Lee 2016: the Milky Way Σ_SFR and Σ_gas profiles are "both well-fitted with an exponential profile of
  scale length ∼2.0" kpc. Σ_SFR dips where α_vir rises: inside 4 kpc and outside 8 kpc.
- Elia 2022 (Hi-GAL): Σ_SFR peaks at the CMZ and again near 5 kpc. Beyond that,
  **log Σ_SFR = −0.28 (±0.01) R_gal − 0.30 (±0.16)** for R ≥ 5 kpc, which is a scale length of 1.55 kpc.
  84 % of the SFR lies inside the solar circle, and 1 % lies beyond 13.5 kpc.
- **Central Molecular Zone (Longmore 2013).** Gas mass within r_GC ≤ 500 pc is about 2–6 × 10⁷ M☉
  (Ferrière 2007 as quoted). Their own estimate is about 6 × 10⁷, and the HiGAL value is 4.1 × 10⁷.
  For \|l\| < 1°, \|b\| < 0.5° the mass is 1.8 × 10⁷ M☉ and the SFR is 0.012–0.018 M☉ yr⁻¹. Including
  \|b\| < 1° raises the SFR to 0.06.
- Longmore 2013, deficit and Galactic share: dense-gas or volumetric laws predict **about 0.4–0.8
  M☉ yr⁻¹, an order of magnitude too high**. The CMZ box holds about 2.8 % of the Galactic SFR
  (5.6 % for \|l\| < 4°, \|b\| < 1°).
- Elia 2022 CMZ estimates: 0.06 ± 0.02 M☉ yr⁻¹ in the Barnes+17 box, and 0.11–0.12 M☉ yr⁻¹ in Longmore's
  boxes. Elia disagrees with Longmore on the latter.

## 5. Star-formation law and depletion time

**Extragalactic, kpc scale**
- Kennicutt 1998, disc-averaged total gas: **Σ_SFR = (2.5 ± 0.7) × 10⁻⁴ (Σ_gas / M☉ pc⁻²)^1.4±0.15**
  M☉ yr⁻¹ kpc⁻².
- Bigiel et al. 2008, 750 pc, 7 spirals: **Σ_SFR ∝ Σ_H₂^1.0±0.2**. Mean **τ_dep(H₂ incl. He) = 2.0 × 10⁹ yr**
  with RMS 0.8 × 10⁹, 0.19 dex scatter, over Σ_H₂ ≈ 3–50 M☉ pc⁻². Σ_HI saturates at about 9 M☉ pc⁻².
- Leroy et al. 2008: H₂ SFE = 5.25 ± 2.5 × 10⁻¹⁰ yr⁻¹, so **τ_dep = 1.9 Gyr**, nearly constant with
  environment in spirals.
- **Leroy et al. 2013**, 30 galaxies at 1 kpc, Milky Way α_CO, incl. He: **τ_dep = 2.2 Gyr with 0.3 dex
  (1σ) scatter**, N = 1 ± 0.15. τ_dep is shorter in low-mass, low-metallicity galaxies, mostly an α_CO
  effect, and lower in nuclear concentrations.

**Milky Way, Galactic scale**
- Total SFR: **Licquia & Newman 2015: 1.65 ± 0.19 M☉ yr⁻¹** (Kroupa IMF). Chomiuk & Povich 2011:
  **1.9 ± 0.4 M☉ yr⁻¹**. **Elia 2022: 2.0 ± 0.7** (1.7 ± 0.6 from clumps with reliable distances).
- **Milky Way depletion time.** Combining 1.2 × 10⁹ M☉ H₂ (MD17) with SFR 1.65–2.0 gives
  τ_dep = **0.6–0.73 Gyr for H₂ only, or 0.82–0.99 Gyr incl. He**. With Heyer & Dame's (1.0 ± 0.3) × 10⁹
  it is 0.5–0.8 Gyr for H₂ only. **That is about 2–3 times shorter than the Leroy 2013 value of 2.2 Gyr**,
  and lies at the edge of the 0.3 dex scatter. This is my own arithmetic from the cited numbers.
- Radial τ_dep (my arithmetic from MD17 Σ_H₂ and the Elia 2022 fit, incl. He): about 0.46 Gyr at 5 kpc,
  0.77 at 8.5 kpc, 1.3 at 12 kpc and 2.0 at 15 kpc. Because the Elia SFR scale length (1.55 kpc) is
  shorter than the H₂ scale length (2.0 kpc), τ_dep rises outward roughly as e^{R/6.9 kpc}. Lee 2016 instead
  finds both profiles have about a 2 kpc scale length, i.e. a flat τ_dep.
- Elia 2022, using MD17 Σ_H₂ in 1 kpc rings: **Σ_SFR ∝ Σ_H₂^1.14±0.07 for R_gal ≥ 3 kpc**. Points inside 3 kpc
  are excluded; they hold 7 % of the SFR. Other Milky Way values quoted by Elia: Luna 2006 n = 1.2 ± 0.2;
  Sofue & Nakanishi 2017 n = 1.12 ± 0.05.
- Elia states that MD17 used X_CO = 1 × 10²⁰. MD17's own text says 2 × 10²⁰. This is a factor 2
  normalisation discrepancy, and **I trust MD17's own statement**.
- MD17 gravity-only SFR: Σ M/τ_ff = 215 M☉ yr⁻¹ (160 from the total mass / median τ_ff). Against about
  2 M☉ yr⁻¹ observed, that means **ε_ff ≈ 1 % on average**.
- Krumholz & McKee 2005 (theory): SFR_ff ≈ 0.014 (α_vir/1.3)^−0.68 (𝓜/100)^−0.32. "Only 1–2 % of a cloud
  is transformed into stars" per free-fall time.

**Milky Way, cloud scale: the dense-gas law**
- **Lada, Lombardi & Alves 2010** (local clouds, extinction maps plus YSO counts):
  SFR = 4.6 ± 2.6 × 10⁻⁸ M_0.8 M☉ yr⁻¹, where **M_0.8 is the mass above A_K ≈ 0.8 mag**
  (Σ ≈ 116 M☉ pc⁻², n ≈ 10⁴ cm⁻³). That corresponds to a dense-gas depletion time of about 22 Myr.
- Lada et al. 2012: SFR = 4.6 × 10⁻⁸ f_DG M_G. The relation is linear in dense gas over about 9 orders
  of magnitude (clouds to galaxies). Kennicutt–Schmidt nonlinearity is attributed to f_DG varying.
- Heiderman et al. 2010: local clouds lie **up to 17 times above the extragalactic Kennicutt–Schmidt law**
  (54 times in high-Σ regions). The threshold is **Σ_th = 129 ± 14 M☉ pc⁻²**, above which the relation
  is linear.
- **Evans, Heiderman & Vutisalchavakul 2014** (29 c2d / Gould Belt clouds):
  - Whole-cloud depletion times: **median 106 Myr, mean 201 Myr, σ 240 Myr**. ε_ff has median 0.016,
    mean 0.018 and σ 0.013.
  - Dense gas (A_V > 8): t_dep median 45 Myr and ε_ff median 0.019.
  - log(Ṁ*/M_dense) = −1.61 ± 0.23 (Myr⁻¹), i.e. Ṁ* ≈ 0.025 M_dense per Myr.
  - Σ_SFR/(Σ_gas/t_ff) shows no correlation cloud by cloud.
  - Local context: Σ_mol is about 1 M☉ pc⁻² and Σ_SFR about 3 × 10⁻³ M☉ yr⁻¹ kpc⁻² (Misiriotis 2006
    as quoted).
- **Lee, Miville-Deschênes & Murray 2016** (191 star-forming-complex / GMC pairs, WMAP free-free):
  - Integrated SFE ε: median **0.011**, mean 0.033.
  - **σ_log ε = 0.79 ± 0.22 dex** and **σ_log ε_ff = 0.91 ± 0.22 dex**. ε and ε_ff each span 3–4 decades.
  - KM05-type models predict only 0.12–0.24 dex.
  - Lee 2016 concludes that cloud-scale star formation is time-variable. The median ε_ff appears in a
    figure that I could not read as text, so its value is **unverified**; it is about 10⁻²
    order of magnitude.
- **Murray 2011** (13 brightest WMAP free-free sources, 32 host GMCs): ε_GMC = 0.002–0.2, with a Q-weighted
  mean of 0.08 against a Galactic average of about 0.005. Q-weighted ⟨ε_ff⟩ = 0.16–0.24, against a Galactic
  0.008. **GMC lifetime 17 ± 4 Myr**, about 2 free-fall times.

**Why the two scales disagree.** Local clouds have τ_dep of about 0.1 Gyr (Evans 2014). The Milky Way
as a whole has about 0.6–1 Gyr, and nearby galaxies about 2 Gyr. The order-of-magnitude gap between
cloud scale and galaxy scale arises because most CO-traced H₂ lies below the dense-gas threshold, and
because local SFRs are averaged over 2 Myr YSO lifetimes rather than 10–100 Myr (Lada 2012 discusses
this). A model that derives SFR from gas must choose its scale: per kpc² use about 1–2 Gyr; per cloud
use dense gas; per free-fall time use ε_ff ≈ 0.01 with about 0.9 dex scatter.

## 6. Young groups, H II regions and their parent clouds

- **Lada & Lada 2003** (embedded clusters within about 2 kpc):
  - The embedded phase lasts about 2–3 Myr. Clusters older than about 5 Myr are "rarely associated with
    molecular gas" (Leisawitz+89, as quoted). Cloud lifetimes do not exceed 5–10 Myr (as quoted).
  - Embedded-cluster birthrate: 2–4 Myr⁻¹ kpc⁻². That is 8–16 times the open-cluster rate of
    0.25 Myr⁻¹ kpc⁻².
  - **< 4–7 % survive to Pleiades age as bound clusters; < 10 % survive beyond 10 Myr.**
  - Embedded clusters form **70–90 % of stars in GMCs**. 90 % of embedded-cluster stars are in rich
    clusters (≥ 100 members, > 50 M☉).
  - Embedded-cluster mass function: dN/dM ∝ M^−2 for 50–1000 M☉. SFE is 10–30 %, rarely much above
    30 % before emergence.
- **Anderson et al. 2009** (301 inner-Galaxy H II regions, GRS ¹³CO):
  - **About 80 % have clear CO/H II associations in position and velocity.** By position: 70 % positive,
    14 % ambiguous, 16 % no correlation.
  - **90 % of UC and compact H II regions have good associations, but only 64 % of diffuse ones.** This
    is evidence for an evolutionary sequence from clump to dispersal.
  - Mean \|V_mol − V_HII\| = 3.0 ± 2.4 km s⁻¹.
- **Anderson et al. 2014** (WISE H II catalogue):
  - 8399 entries: 1523 known; 1986 radio-continuum candidates (about 95 % real), of which 650 are in
    known groups; 4124 radio-quiet; 115 lacking radio data.
  - Molecular velocities are found for 2262 sources (30 % of objects with r < 4′).
    \|ΔV\| = 3.1 ± 2.3 km s⁻¹.
- Clouds with massive star formation are rare by number. In SEDIGISM, about 4 % of clouds (330 of the
  science sample) carry high-mass star-formation signposts. In Lee16, 191 of 5469 MD17 GMCs (about
  3.5 %) host a WMAP star-forming complex.
- **Kruijssen et al. 2019** (NGC 300; ALMA CO + Hα at about 20 pc):
  - Gas and young stars are de-correlated below about 150 pc.
  - **GMC lifetime t_CO = 10.8 (+2.1/−1.7) Myr** (9–18 Myr range).
  - **GMC–H II coexistence t_fb = 1.5 ± 0.2 Myr**, before supernovae at about 3 Myr. Dispersal is by
    photoionisation and winds.
  - **Separation between independent regions λ = 100–150 pc**, about the disc scale height.
  - Integrated SFE 2.5 (+1.9/−1.1) %. Mass loading η_fb = 40.
  - Only about 3 % of Hα peaks appear to be embedded.
- **Chevance et al. 2020** (9 PHANGS galaxies):
  - **GMC lifetimes 10–30 Myr.** An inert phase with no Hα takes up 75–90 % of the lifetime.
  - **Dispersal 1–5 Myr** after massive stars emerge.
  - SFE 4–10 %. **Mean GMC–H II separation 100–300 pc.**
  - For Σ_H₂ ≥ 8 M☉ pc⁻², lifetime tracks galactic dynamical timescales.
- Milky Way lifetimes: Murray 2011 gives 17 ± 4 Myr. Lada & Lada (quoting Leisawitz) gives 5–10 Myr.
- Arms. Roman-Duval 2010 finds Σ_H₂ enhanced on Scutum-Crux and Sagittarius, which suggests clouds form in
  arms and are disrupted between them. Colombo 2019 finds only 35 % of COHRS clouds and flux inside arms.
  Elia 2022 finds Σ_SFR on-arm (within 0.5 kpc of an arm) skewed higher, but **no on-arm vs off-arm
  difference in clump evolutionary stage or SFR per unit mass**: arms gather more gas rather than
  converting it more efficiently. I did not verify a quantitative Milky Way arm-to-young-group
  *offset* (age gradient across arms) from a primary source; **unverified / not covered**.

---

## Scorecard targets

| Quantity | Value | Tolerance | Citation |
|---|---|---|---|
| Total MW H₂ mass | 1.2 × 10⁹ M☉ (1.6 × 10⁹ incl. He) | ±30 % (H&D: 1.0 ± 0.3 × 10⁹) | MD17; Heyer & Dame 2015 via MD17 |
| H₂ inside / outside solar circle | 6.9 × 10⁸ / 2.7 × 10⁸ M☉; MD17: 85 % of mass inner | outer ±50 % | H&D 2015 via Rice16; MD17 |
| Cloud count, all emission (CfA beam) | 8107 | definition-dependent; compare only at the same floor | MD17 |
| Clouds M > 8.4 × 10⁵ M☉ | about 460, holding 50 % of the mass | ±25 % | MD17 |
| Clouds M ≤ 10⁵ M☉ | about 5000, holding < 10 % of the mass | ±25 % | MD17 |
| Massive-cloud count (inner ≥ 3 × 10⁴, outer ≥ 3 × 10³ M☉) | 1064, holding 25 % of H₂ | +11 / −6 % in mass | Rice16 |
| Mass function, inner Galaxy | γ = −1.6, truncated at M₀ = 1.0 × 10⁷ M☉ | γ ±0.1; M₀ ±0.2 dex (Rosolowsky: 10^6.5; COHRS 3 × 10⁶) | Rice16; Rosolowsky 2005; Colombo 2019 |
| Mass function, outer Galaxy | γ = −2.2, no truncation, few clouds > 10⁶ M☉ | γ ±0.1 (Rosolowsky −2.1 ± 0.2) | Rice16 |
| Largest cloud | 2.2 × 10⁷ M☉ | ±0.3 dex | MD17 |
| Median cloud M (all / in / out) | 3.8 / 7.8 / 1.6 × 10⁴ M☉ | ±0.2 dex | MD17 Table 2 |
| Median cloud R | 25 pc (mode about 30); in ≈ out | ±20 % | MD17 |
| Size–mass | M = 36.7 R^2.2 | exponent ±0.2; normalisation ±0.3 dex | MD17 |
| Median cloud Σ (all / in / out) | 16.5 / 31.6 / 7.0 M☉ pc⁻² | ±0.2 dex; X_CO-dependent (2 × 10²⁰) | MD17 |
| Σ range and trend | 2–300 M☉ pc⁻², falling with R_gal | qualitative | MD17 |
| Σ_H₂ radial profile | 83 e^{−R/2.0 kpc} M☉ pc⁻², 4–17 kpc | scale length ±0.3 kpc (**my tolerance**); peak 4–5 kpc | MD17; Roman-Duval 2010 |
| CMZ gas (r < 500 pc) | 2–6 × 10⁷ M☉ | range | Longmore 2013 |
| MW SFR | 1.65 ± 0.19 M☉ yr⁻¹ (range 1.65–2.0) | ±0.4 | Licquia & Newman 2015; Chomiuk & Povich 2011; Elia 2022 |
| SFR inside solar circle | 84 % | ±5 % | Elia 2022 |
| Σ_SFR slope, R ≥ 5 kpc | log Σ_SFR = −0.28 R − 0.30 | ±0.03 dex kpc⁻¹ | Elia 2022 |
| CMZ SFR | 0.04–0.12 M☉ yr⁻¹ (box-dependent); ≲ 6 % of the MW SFR | factor 2 | Longmore 2013; Elia 2022 |
| Galaxy-scale τ_dep (MW) | 0.6–1.0 Gyr (H₂ / incl. He) | ±0.2 dex | derived: MD17 + LN15 |
| kpc-scale τ_dep (nearby discs) | 2.2 Gyr, N = 1 | 0.3 dex | Leroy 2013; Bigiel 2008 |
| MW Σ_SFR–Σ_H₂ index (R ≥ 3 kpc) | n = 1.14 | ±0.07 | Elia 2022 |
| Dense-gas law | SFR = 4.6 × 10⁻⁸ M(A_K > 0.8) M☉ yr⁻¹ | ±0.25 dex | Lada 2010; Lada 2012 |
| Local-cloud τ_dep (whole cloud) | median 106 Myr | about 0.3 dex | Evans 2014 |
| ε_ff (mean) | about 0.01–0.02 | — | MD17; Evans 2014; KM05 |
| Spread in per-cloud ε_ff and ε | σ_log = 0.91 / 0.79 dex; median ε 0.011 | ±0.22 dex | Lee 2016 |
| Fraction of clouds with massive star formation | about 4 % by number | factor 2 | Duarte-Cabral 2021; Lee 2016 |
| Embedded phase / gas removal | 2–3 Myr embedded; > 5 Myr rarely gas-associated | ±1–2 Myr | Lada & Lada 2003 |
| GMC lifetime | 10–30 Myr (MW: 17 ± 4) | — | Chevance 2020; Kruijssen 2019; Murray 2011 |
| GMC–H II coexistence | 1–5 Myr (1.5 in NGC 300) | — | Chevance 2020; Kruijssen 2019 |
| Independent region separation | 100–300 pc | — | Kruijssen 2019; Chevance 2020 |
| H II regions with a CO counterpart | about 80 % overall; 90 % UC/compact, 64 % diffuse | ±10 % | Anderson 2009 |
| H II–CO velocity offset | \|ΔV\| ≈ 3 ± 2.4 km s⁻¹ | — | Anderson 2009; Anderson 2014 |
| Bound-cluster survival | < 4–7 % to Pleiades age; < 10 % past 10 Myr | — | Lada & Lada 2003 |
| Embedded-cluster birthrate (local) | 2–4 Myr⁻¹ kpc⁻² (lower limit) | — | Lada & Lada 2003 |

## Implications for the model

The current model (`crates/gx_galaxy/src/clusters.rs`, `nebulae.rs`) works as follows:
- Young groups are drawn from `disc_formation_rate` = Elia 2022 (10^(−0.30 − 0.28 R) beyond 5 kpc, with
  a smoothstep inner dip). This is multiplied by `1 + 0.72 · arm_excess`, and a Gaussian CMZ ring of
  0.09 M☉ yr⁻¹ is added.
- Groups have masses 50–2 × 10⁴ M☉ drawn from dN/dM ∝ M⁻², uniform ages of 1–30 Myr, and a 70 pc
  vertical scale.
- H II regions are attached to groups younger than 8 Myr with M ≥ 350 M☉.
- **Molecular clouds do not exist in the model.**

My numerical integration of the disc term gives 2.30 M☉ yr⁻¹, or about 2.4 with the CMZ. That
assumes the arm term averages to about zero per ring, which I have not checked. About 90 % of it lies
inside 8.2 kpc. This matches Elia's 2.0 ± 0.7 and 84 %, but it is about 45 % above Licquia & Newman's
1.65 ± 0.19, so a 2σ miss on the tighter value.

1. **Is gas → SFR needed?** Not for totals: the fitted Elia profile already encodes the measured SFR, and
   the Milky Way Σ_SFR–Σ_H₂ relation is close to linear (n = 1.14). If clouds are introduced, the cheaper
   consistent approach is the reverse: **place GMCs from Σ_H₂ = 83 e^{−R/2}**, with the Rice16 mass function
   (γ = −1.6 truncated at 10⁷ inside R₀, −2.2 outside) and M = 36.7 R^2.2. Then parent young groups to
   clouds, rather than deriving the SFR from the clouds. Deriving SFR from gas with an extragalactic
   2 Gyr τ_dep would **under-produce the MW SFR by a factor of about 2–3**. The Milky Way's own τ_dep is
   about 0.6–1 Gyr.
2. **Radial shape mismatch.** Elia's 1.55 kpc SFR scale length against MD17's 2.0 kpc H₂ scale length means
   τ_dep rises by about 4 times from 5 to 15 kpc. Lee 2016 finds equal scale lengths, about 2 kpc. If clouds are
   added from MD17, the outer disc will look gas-rich and star-poor relative to the group placement. That
   is plausible (outer clouds have low Σ and high α_vir), but the scorecard should flag it rather than force
   agreement.
3. **CMZ.** 0.09 M☉ yr⁻¹ sits within the 0.04–0.12 range. Any gas-based SFR would need a CMZ suppression of
   about 10 times (Longmore 2013) to hold this value given 2–6 × 10⁷ M☉ of dense gas.
4. **Spatial association.** Groups are placed independently of any gas, so nothing yet enforces the observed
   associations:
   - about 80 % of H II regions sit on a CO cloud (90 % of compact ones), within about 3 km s⁻¹;
   - groups younger than about 3–5 Myr should be embedded or co-located with their cloud;
   - older groups should be gas-free, since coexistence ends after 1–5 Myr of massive-star feedback;
   - independent regions are separated by about 100–300 pc.

   The model's 8 Myr H II cutoff is consistent with O-star lifetimes. An added cloud layer, though,
   should **remove or offset the parent cloud after about 2–5 Myr**. It should also keep about 75–90 %
   of clouds starless at any time (Chevance), which matches the 4 % of SEDIGISM clouds with massive
   star formation.
5. **Group mass function.** The model's dN/dM ∝ M⁻² over 50–2 × 10⁴ M☉ matches Lada & Lada's
   embedded-cluster index of −2. With a 30 Myr window it implicitly counts unbound associations; the < 10 %
   bound survival past 10 Myr belongs in whatever "Compact cluster" vs "Association" split is used.
6. **Arm boost.** Elia shows that arms raise Σ_SFR, i.e. they gather mass, without changing the SFR per unit
   mass. That supports a multiplicative arm boost on placement density. A boost on cluster mass or
   efficiency would not be supported. Colombo's 35 % of clouds in arms is a check if clouds are added.

## References

- Miville-Deschênes, M.-A., Murray, N., Lee, E. J. 2017, ApJ 834, 57 — [arXiv:1610.05918](https://arxiv.org/abs/1610.05918) · [ADS](https://ui.adsabs.harvard.edu/abs/2017ApJ...834...57M)
- Rice, T. S., Goodman, A. A., Bergin, E. A., Beaumont, C., Dame, T. M. 2016, ApJ 822, 52 — [arXiv:1602.02791](https://arxiv.org/abs/1602.02791) · [ADS](https://ui.adsabs.harvard.edu/abs/2016ApJ...822...52R)
- Heyer, M., Dame, T. M. 2015, ARA&A 53, 583 — [doi:10.1146/annurev-astro-082214-122324](https://doi.org/10.1146/annurev-astro-082214-122324) (full text not read; numbers via MD17 and Rice16)
- Roman-Duval, J. et al. 2010, ApJ 723, 492 — [arXiv:1010.2798](https://arxiv.org/abs/1010.2798)
- Rosolowsky, E. 2005, PASP 117, 1403 — [arXiv:astro-ph/0508679](https://arxiv.org/abs/astro-ph/0508679)
- Colombo, D. et al. 2019, MNRAS 483, 4291 — [arXiv:1812.04688](https://arxiv.org/abs/1812.04688)
- Duarte-Cabral, A. et al. 2021, MNRAS 500, 3027 — [arXiv:2012.01502](https://arxiv.org/abs/2012.01502)
- Heyer, M., Krawczyk, C., Duval, J., Jackson, J. M. 2009, ApJ 699, 1092 — [arXiv:0809.1397](https://arxiv.org/abs/0809.1397)
- Lombardi, M., Alves, J., Lada, C. J. 2010, A&A 519, L7 — [arXiv:1008.4251](https://arxiv.org/abs/1008.4251)
- Kennicutt, R. C. 1998, ApJ 498, 541 — [arXiv:astro-ph/9712213](https://arxiv.org/abs/astro-ph/9712213)
- Bigiel, F. et al. 2008, AJ 136, 2846 — [arXiv:0810.2541](https://arxiv.org/abs/0810.2541)
- Leroy, A. K. et al. 2008, AJ 136, 2782 — [arXiv:0810.2556](https://arxiv.org/abs/0810.2556)
- Leroy, A. K. et al. 2013, AJ 146, 19 — [arXiv:1301.2328](https://arxiv.org/abs/1301.2328)
- Lada, C. J., Lombardi, M., Alves, J. F. 2010, ApJ 724, 687 — [arXiv:1009.2985](https://arxiv.org/abs/1009.2985)
- Lada, C. J., Forbrich, J., Lombardi, M., Alves, J. F. 2012, ApJ 745, 190 — [arXiv:1112.4466](https://arxiv.org/abs/1112.4466)
- Heiderman, A. et al. 2010, ApJ 723, 1019 — [arXiv:1009.1621](https://arxiv.org/abs/1009.1621)
- Evans, N. J., Heiderman, A., Vutisalchavakul, N. 2014, ApJ 782, 114 — [arXiv:1401.3287](https://arxiv.org/abs/1401.3287)
- Krumholz, M. R., McKee, C. F. 2005, ApJ 630, 250 — [arXiv:astro-ph/0505177](https://arxiv.org/abs/astro-ph/0505177)
- Licquia, T. C., Newman, J. A. 2015, ApJ 806, 96 — [arXiv:1407.1078](https://arxiv.org/abs/1407.1078)
- Chomiuk, L., Povich, M. S. 2011, AJ 142, 197 — [arXiv:1110.4105](https://arxiv.org/abs/1110.4105)
- Lee, E. J., Miville-Deschênes, M.-A., Murray, N. W. 2016, ApJ 833, 229 — [arXiv:1608.05415](https://arxiv.org/abs/1608.05415)
- Longmore, S. N. et al. 2013, MNRAS 429, 987 — [arXiv:1208.4256](https://arxiv.org/abs/1208.4256)
- Murray, N. 2011, ApJ 729, 133 — [arXiv:1007.3270](https://arxiv.org/abs/1007.3270)
- Elia, D. et al. 2022, ApJ 941, 162 — [arXiv:2211.05573](https://arxiv.org/abs/2211.05573)
- Lada, C. J., Lada, E. A. 2003, ARA&A 41, 57 — [arXiv:astro-ph/0301540](https://arxiv.org/abs/astro-ph/0301540)
- Anderson, L. D. et al. 2009, ApJS 181, 255 — [arXiv:0810.3685](https://arxiv.org/abs/0810.3685)
- Anderson, L. D. et al. 2014, ApJS 212, 1 — [arXiv:1312.6202](https://arxiv.org/abs/1312.6202)
- Kruijssen, J. M. D. et al. 2019, Nature 569, 519 — [arXiv:1905.08801](https://arxiv.org/abs/1905.08801)
- Chevance, M. et al. 2020, MNRAS 493, 2872 — [arXiv:1911.03479](https://arxiv.org/abs/1911.03479)

Journal volume and page numbers not printed in the arXiv text (several ApJ, AJ, MNRAS and ARA&A
pages above) are from memory and are **unverified**. The arXiv IDs and titles were all checked against
the downloaded PDFs.
