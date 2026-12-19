# Catalogues for nearby clouds and the Local Bubble

Research for [#18](https://github.com/astraea-oss/GalaxySim/issues/18) (map: [#3](https://github.com/astraea-oss/GalaxySim/issues/3); decision: [#10](https://github.com/astraea-oss/GalaxySim/issues/10), ADRs 0002 and 0003).
Researched 2026-12-19. **Catalogued** means taken from a real catalogue and **seeded** means procedural (GLOSSARY.md).

Licences were read from each repository's own metadata: the Harvard Dataverse API `license` field and the Zenodo API `license` field. Paper statements come from the arXiv full text. During this research the CDS/VizieR site at Strasbourg returned 404 on every page, including its licence page and ReadMe files. VizieR rows and column descriptions were therefore read from the CfA mirror (`vizier.cfa.harvard.edu`, ASU interface).

## Answer in one paragraph

**The Local Bubble shell is solved and licence-clean.** O'Neill et al. (2024) give the shell on a HEALPix N_side = 256 grid (786,432 directions), built from the Edenhofer 2024 map. For each direction it lists inner edge, peak and outer edge, thickness, density, mass and the surface normal, with 12-draw uncertainties. It is **CC0** on Harvard Dataverse. Pelgrims et al. (2020) give the older inner surface at N_side = 128 with spherical-harmonic smoothings, also **CC0**. The "Zucker 2022" surface is the Pelgrims surface. Zucker 2022's 165 ± 6 pc sphere is an expansion-model radius centred on (39, 7, −18) pc, and that centre is not the Sun. **The Local Interstellar Cloud and its neighbours are available but not licence-clean.** Redfield & Linsky (2008) list 15 warm clouds within 15 pc, and Linsky et al. (2019) give a 9-coefficient 3D shape for the LIC. Both are © AAS tables with no stated data licence, so ADR 0003 blocks them until permission is obtained. The CC BY 4.0 paper by Linsky et al. (2022) has the sightline data needed to re-derive them. **Molecular clouds are the real blocker.** Chen et al. (2020) is the only homogeneous catalogue that gives distance, mass and size for every cloud with a stated completeness range: 567 clouds, |b| < 10°, complete at 1–3 kpc. It is MNRAS/VizieR data with **no stated licence**. The licence-clean sets are small: Zucker 2020 (CC0, distances only, 326 sightlines toward 93 named clouds), Zucker 2021 (CC0, 3D extents and masses for 12 clouds) and Dharmawardena 2022 (CC BY 4.0, 16 complexes in 3D). The recommended path is to **segment Edenhofer 2024 (CC BY 4.0) offline into our own cloud table within 1.25 kpc**. Its completeness limit is then whatever we set, and ADR 0003 explicitly allows a reduced summary table. Use Chen 2020 only if its authors or CDS confirm commercial reuse. Seeded clouds fill in below M_min(d, l, b) ≈ Σ_min Ω_min d². That gives about 2–4 × 10⁻³ M☉ (d/pc)² for Chen-like catalogues, or a smaller value set by our own segmentation threshold.

## 1. Molecular clouds

### 1.1 Candidate catalogues

| Catalogue | Contents | Entries | Coverage | Licence (as stated by repository) | Size, format |
|---|---|---|---|---|---|
| **Chen et al. 2020**, MNRAS 493, 351 (arXiv:2001.11682); VizieR J/MNRAS/493/351; also `paperdata.china-vo.org/diskec/dustcloud/table1.txt` | l, b, solid angle Ω (deg²), radius r (pc), distance d₀ ± error, depth Δd ± error, mean E(BP−RP), **mass M**, surface density Σ | **567** | 0° ≤ l < 360°, **\|b\| < 10°**, d₀ from 34 pc to 3.6 kpc | **Not stated.** The VizieR header points to `licences_vizier.html`, which was unreachable. VizieR's usage rules say commercial use depends on the data's origin and that the catalogue ReadMe or the journal policy decides. MNRAS 2020 is © OUP/RAS, and the arXiv copy carries arXiv's non-exclusive distribution licence only. **Flag: not usable under ADR 0003 without permission.** | 30 kB CSV/TSV |
| **Zucker et al. 2020**, A&A 633, A51 (arXiv:2001.00591); Dataverse doi:10.7910/DVN/07L7YZ | Per sightline: l, b, distance d (16/50/84 %), foreground extinction, x, y, z. **No mass or size.** | **326** sightlines toward **93** named clouds (Star Formation Handbook regions) | Targeted, not a survey: about 60 star-forming regions at 150 pc – 2.5 kpc | **CC0 1.0** | 56 kB ASCII |
| Zucker et al. 2019, ApJ 879, 125; Dataverse doi:10.7910/DVN/JGMNHI, 74Y5KU | Average distance ± statistical and systematic error for 27 local clouds, plus a per-sightline table for each | 27 clouds | Targeted local clouds | **CC0 1.0** | ~200 kB ASCII |
| **Zucker et al. 2021**, ApJ 919, 35; Dataverse doi:10.7910/DVN/CAVMAQ (Table 1), EIPHPR (Table 3), YQYBRD (skeletons), NMRLP1 (3D masks, 1 pc voxels) | l, b, d_min/med/max, x/y/z extents, skeleton length; mass from NICEST and from Leike 2020 | **12** clouds (Chamaeleon, Ophiuchus, Lupus, Taurus, Perseus, Musca, Pipe, Cepheus, CrA, Orion A, Orion B, λ Ori) | Within about 400 pc | **CC0 1.0** (the masks ask users to cite Leike et al. 2020) | Tables < 1 kB; masks 2.6–27 MB each |
| **Dharmawardena et al. 2022**, MNRAS (arXiv:2210.03615); Zenodo doi:10.5281/zenodo.7061955 | 3D density cubes at ~1 pc and dendrogram catalogues (mass, extents, aspect ratio) | **16** complexes, out to 2.5 kpc (Carina is the farthest) | Targeted | **CC BY 4.0** | Tables 10 kB (`PaperTables_CSVs.zip`); cubes ~330 MB per complex |
| Rice et al. 2016, ApJ 822, 52; Dataverse doi:10.7910/DVN/EWY90X | Whole-Galaxy ¹²CO dendrogram catalogue | 1064 | **Excludes \|v_LSR\| ≲ 10 km/s local gas.** Only **12** of its clouds have d < 1 kpc, with kinematic errors of ±0.3–0.6 kpc. | **CC0 1.0** | 487 kB FITS |
| Miville-Deschênes et al. 2017, ApJ 834, 57; VizieR J/ApJ/834/57 | Whole-Galaxy CO clouds | 8107 | Kinematic distances, unreliable locally | Not stated (VizieR, © AAS 2017). Flag. | — |
| Edenhofer et al. 2024, A&A 685, A82; Zenodo doi:10.5281/zenodo.10658339 | 3D dust density, 69 pc – 1.25 kpc, 14′ angular resolution, 0.4–7 pc in distance | (a map, not a catalogue) | All sky | **CC BY 4.0** | GB-scale |

Two more leads were found but not read: Guo, Chen & Liu 2022 (MNRAS, arXiv:2201.09578), with 250 southern clouds, 71 of them at b < −10°; and the "superclouds" paper (arXiv:2507.14883), with 7 kpc-scale structures of 10⁵–10⁶ M☉ each, which is not a cloud catalogue. Both are MNRAS or A&A, so their licences are probably unstated too.

### 1.2 Chen 2020 in detail (the only homogeneous mass-and-size catalogue)

- **Method:** dendrograms run on the Chen 2019 3D E(BP−RP) map, which covers the whole disc at |b| < 10° with 6′ resolution and a depth limit of about 4 kpc. The thresholds are min value 0.05 mag kpc⁻¹, min delta 0.06 mag kpc⁻¹ and min npix 20. Distance comes from fitting stellar reddening against distance. Mass is M = μ m_H d₀² Σ δA_V ΔlΔb cos b / DGR, with μ = 1.37, DGR = 4.15 × 10⁻²² mag cm² and A_V = 2.33 E(BP−RP) (§3). **The mass is total gas traced by dust (H I + H₂), not H₂ alone.** That matters because ADR 0001 says molecular gas lives only in molecular clouds.
- **Typical distance error < 5 %.** The median e_d₀/d₀ across the table is 2.4 %.
- **Completeness, as the paper states it:** "The catalogue should be complete between 1 and 3 kpc. For distances larger than 3 kpc, our sample is incomplete due to the limited depth of the adopted 3D colour excess maps, while for distances closer than 1 kpc, it is incomplete mainly due to the incomplete coverage of Galactic latitudes" (§4). Far, low-density clouds "could be under our detection threshold". The paper gives **no mass limit**. The lower envelope below was computed from the table itself:

| d₀ bin (pc) | N | min M (M☉) | 5th percentile M | median M | min Σ (M☉ pc⁻²) | min Ω (deg²) |
|---|---|---|---|---|---|---|
| 0–150 | 61 | 6 | 10 | 135 | 16 | 0.20 |
| 150–300 | 70 | 86 | 122 | 880 | 20 | 0.12 |
| 300–500 | 73 | 465 | 915 | 4,075 | 18 | 0.29 |
| 500–1000 | 146 | 2,538 | 3,333 | 11,538 | 17 | 0.20 |
| 1000–2000 | 154 | 3,856 | 7,397 | 26,388 | 14 | 0.16 |
| 2000–3000 | 51 | 14,618 | 21,529 | 82,788 | 15 | 0.24 |
| 3000–4000 | 12 | 28,887 | — | 229,546 | 17 | 0.35 |

The detection floor is a surface density Σ_min ≈ 15–20 M☉ pc⁻² (A_V ≈ 0.6–0.8 mag) and a minimum solid angle Ω_min ≈ 0.12–0.35 deg², so **M_min ∝ d²**. Total catalogued mass is 2.1 × 10⁷ M☉.

### 1.3 Coverage gaps that matter for the sky from Sol

- **High latitude near Sol:** Chen covers only |b| < 10°. At d = 300 pc that is only |z| < 52 pc. Taurus (b ≈ −15°), Ophiuchus (+17°), Chamaeleon (−16°), Orion A/B (−14° to −20°), Perseus (−20°), CrA (−25°), Cepheus (+16°) and Polaris all fall outside it (positions from Zucker 2021 Table 1). For these, Zucker 2021 (CC0) and Dharmawardena 2022 (CC BY) give 3D shapes and masses for the named complexes. **No paper states a completeness limit for |b| > 10° within ~500 pc.**
- **Inside the Local Bubble:** Zucker et al. 2022 state that "every well-known molecular cloud within ~200 pc of the Sun lies on the surface of the Local Bubble". The CO-dark cloud Eos (94 pc, M_H₂ ≈ 3.4 × 10³ M☉, arXiv:2504.17843) also sits on the bubble surface. Seeded clouds must not be placed inside the cavity.
- **Double counting with the shell:** the O'Neill shell mass (6.0 ± 0.7 × 10⁵ M☉) and Zucker 2022's swept-up mass (1.4 (+0.65/−0.62) × 10⁶ M☉) are dust-traced and include the surface molecular clouds. If the shell is given mass as well as geometry, subtract the catalogued clouds' masks first.

## 2. Local Bubble shell

| Dataset | Contents | Grid | Range and limits | Licence | Size |
|---|---|---|---|---|---|
| **O'Neill et al. 2024**, ApJ 973, 136 (arXiv:2403.04961); Dataverse doi:10.7910/DVN/INB1RB | Per direction: x, y, z, l, b, peak distance d, thickness, n_peak, A_G, mass, inclination γ, normal (nx, ny, nz), d_inner, d_outer and their xyz. `MeanDraws` adds σ for each quantity from 12 map draws. Edge tables at A′₀.₅ (fiducial) and A′₀.₉ | HEALPix **N_side = 256** (786,432 rows; 13.7′ pixels); LOS sampled at 1 pc | Sampled from **69 pc** (E24 is undefined inside that) to 650 pc. Shell = first significant peak. Inner edge median 150 pc (2σ 80–322); peak median 170 (91–362); outer median 191 (101–395); thickness median 35 pc; total mass (6.0 ± 0.7) × 10⁵ M☉. An open northern cap makes it a "Local Chimney". | **CC0 1.0**. Derived from Edenhofer 2024, which is CC BY 4.0, so cite E24 too. | 138 MB FITS per table (doubles); 170 MB with σ; the 1.1 GB `Shell_xyz` grid is not needed |
| **Pelgrims et al. 2020**, A&A 636, A17 (arXiv:1911.09691); Dataverse doi:10.7910/DVN/RHPVNC | Inner-edge distance r_inner (raw) and spherical-harmonic smoothings at l_max = 2, 4, 6, 8, 10, 20, 30, 40 | HEALPix **N_side = 128**, RING | Lallement 2019 map, 25 pc resolution, probed to 400 pc. Inner edge = first inflection point of dA_V/dr. The paper finds the shell present at the poles at ~200–300 pc. | **CC0 1.0**. The upstream Lallement 2019 licence was not checked. | 14 MB FITS |
| Zucker et al. 2022, Nature 601, 334 (arXiv:2201.05124) | Uses the Pelgrims surface (refs 10, 13). The **165 ± 6 pc** radius is the present-day radius of a spherical expansion model centred on **(x, y, z) = (39, 7, −18) pc in the LSR frame 14.4 Myr ago**, not a fit to the shell around the Sun | — | — | Dataverse tables (cluster data) **CC0** | — |

**Recommendation:** use O'Neill 2024 `MeanDraws` (A′₀.₅). Resample it offline to N_side = 32 or 64 (12k or 49k pixels) and keep d_inner, d_peak, d_outer and σ_d as float32. That is about 0.2–0.8 MB, committed under `data/` with CC0 and citations for O'Neill 2024 and Edenhofer 2024. Keep Pelgrims l_max = 6–10 as a smooth cross-check and scorecard target. The 165 pc sphere is only a last-resort fallback, and it is not centred on Sol.

## 3. Local Interstellar Cloud and neighbours

| Source | Contents | Coverage, completeness | Licence | Size |
|---|---|---|---|---|
| **Redfield & Linsky 2008**, ApJ 673, 283 (arXiv:0709.4480), Tables 16–18 | 15 warm clouds (LIC, G, Blue, Aql, Eri, Aur, Hyades, Mic, Oph, Gem, NGP, Leo, Dor, Vel, Cet). Each has a heliocentric velocity vector, central (l, b), **upper-limit distance** (closest star with absorption, 1.3–15.5 pc), projected area (1,360–18,270 deg²), T, ξ, depletions and a morphology tag | From 270 velocity components along 157 sight lines toward stars within 100 pc. A cloud needs ≥ 4 sight lines. Detected down to a projected area of log A ≈ 3.1 (~1,260 deg²). Toy models predict **~35–55 clouds within 15 pc** to fit 1.7 absorbers per sight line, with a filling factor of 5.5–19 %. 18.8 % of absorbers are unassigned. | **Not stated**. © AAS 2008; arXiv default licence; not on VizieR. **Flag.** | < 5 kB |
| **Linsky, Redfield & Tilipman 2019**, ApJ 886, 41 (arXiv:1910.01243), Table 3 | LIC 3D shape: centre (−0.8, +0.7, −0.4) pc plus 9 spherical-harmonic coefficients (l ≤ 2, a₀,₀ = 4.708), fitted to 62 HST sight lines at n(H I) = 0.2 cm⁻³ | Sun near the LIC edge (exit in ≲ 3,000 yr). Reduced χ² = 8.3. | **Not stated**. © AAS; arXiv non-exclusive licence only. **Flag.** | 12 numbers |
| **Linsky et al. 2022**, AJ (doi:10.3847/1538-3881/ac816b; arXiv:2204.02428) | 100 velocity components with T and ξ; per-sight-line filling factors for stars within 10 pc | Within 4 pc, space is completely filled by partially ionised clouds; beyond that it is partly filled. Favours **n(H I) ≈ 0.10 cm⁻³**, which would make the 2019 LIC shape about 2× larger, since distance ∝ 1/n. | **CC BY 4.0** (arXiv licence field; AAS journals are open access) | Small tables |

**Recommendation:** model the 15 Redfield & Linsky clouds as catalogued and seed the other ~20–40 warm clouds within 15 pc below a projected area of ~1,260 deg². Before bundling, either (a) get written permission from Redfield and Linsky for the Table 16/18 values and the 2019 Table 3 coefficients, or (b) re-derive the cloud assignments and LIC shape from data under CC BY. The numbers are factual measurements, but ADR 0003 needs a stated licence. Record the 0.1 vs 0.2 cm⁻³ density choice as an open parameter.

## 4. Recommended set

| Component | Bundle | Licence | Note |
|---|---|---|---|
| Local Bubble shell | O'Neill 2024 MeanDraws, resampled to N_side 32/64 | CC0 (+ cite E24, CC BY) | Pelgrims 2020 as a cross-check |
| Molecular clouds ≤ 1.25 kpc | **Our own segmentation of Edenhofer 2024**: dendrogram or watershed, output a table of centroid, mass, 3D extent or ellipsoid, and threshold | CC BY 4.0 (attribute E24) | We set the threshold, so the completeness limit is exact and covers all latitudes. ADR 0003 allows offline reduction to a summary table, and ADR 0002 forbids only shipping the voxels. |
| Named local clouds (3D shapes) | Zucker 2021 Tables 1 and 3 (+ skeletons); Dharmawardena 2022 tables | CC0; CC BY 4.0 | Validate the segmentation against them, or seed their shapes |
| Distances (cross-check) | Zucker 2019/2020 | CC0 | Scorecard: catalogued cloud distances within the 5 % (or 10 % beyond 1.5 kpc) systematic error |
| Clouds 1.25–3 kpc | Chen 2020 **if permission is granted**. Otherwise segment Bayestar19 (CC0, dec > −30° only) or leave these distances to seeded clouds | ? / CC0 | Chen's completeness is stated at 1–3 kpc, \|b\| < 10° |
| LIC + neighbours | Redfield & Linsky 2008 + Linsky 2019 shape, **after permission**; Linsky 2022 parameters | ? / CC BY 4.0 | Seed the remaining ~20–40 clouds |

## 5. Stating the completeness limit M_min(d, l, b)

Every dust-based catalogue detects a cloud once its column clears a threshold over a minimum solid angle. That gives one rule:

> **M_min(d, l, b) = Σ_min(l, b) · Ω_min · d²** inside the catalogue's footprint F (a set of (l, b) and a distance range [d_lo(l, b), d_hi(l, b)]), and **M_min = ∞** outside F, where everything is seeded.

- For **Chen 2020**: F = {|b| < 10°, 1 kpc ≤ d ≤ 3 kpc}, with Σ_min ≈ 20 M☉ pc⁻² and Ω_min ≈ 0.3 deg². That gives M_min ≈ 1.8 × 10⁻³ (d/pc)² M☉: 1.8 × 10³ at 1 kpc, 7 × 10³ at 2 kpc and 1.6 × 10⁴ at 3 kpc. This tracks the table's 5th percentile within a factor of ~2. Calibrate k = Σ_min Ω_min by finding the turnover of dN/dlog M in distance shells. Do not trust the d < 1 kpc entries for completeness because of the latitude cut.
- For **our own E24 segmentation**: Σ_min and Ω_min are the segmentation's own thresholds. E24's angular resolution is 14′ (Ω ≈ 0.05 deg² per beam), and F is the whole sky at 69 pc ≤ d ≤ 1.25 kpc. Bring d_hi(l, b) closer in directions where the map's per-pixel uncertainty grows, such as behind dense clouds and toward the inner plane. Use the map's own variance as the guide.
- **Seeded clouds** are then drawn from the mass function (Rice16 slopes, #6) truncated at **M < M_min(d, l, b)** inside F and drawn freely outside it. Seeded clouds are never placed inside the Local Bubble's d_inner(l, b). The mass budget per volume is reduced by the catalogued mass, so the total matches the H₂ surface density.
- **Check:** project catalogued + seeded clouds onto the sky and compare with SFD (CC0, rescaled by 0.86, #5) at |b| > 10°. A missing cloud above M_min shows up as unexplained extinction, and a duplicated one as excess.

## Sources

- Chen, B.-Q. et al. 2020, MNRAS 493, 351 — [arXiv:2001.11682](https://arxiv.org/abs/2001.11682); data via VizieR J/MNRAS/493/351 ([CfA mirror](http://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/MNRAS/493/351)) and http://paperdata.china-vo.org/diskec/dustcloud/table1.txt
- Zucker, C. et al. 2020, A&A 633, A51 — [arXiv:2001.00591](https://arxiv.org/abs/2001.00591); [doi:10.7910/DVN/07L7YZ](https://doi.org/10.7910/DVN/07L7YZ)
- Zucker, C. et al. 2019, ApJ 879, 125 — [doi:10.7910/DVN/JGMNHI](https://doi.org/10.7910/DVN/JGMNHI), [doi:10.7910/DVN/74Y5KU](https://doi.org/10.7910/DVN/74Y5KU)
- Zucker, C. et al. 2021, ApJ 919, 35 — [doi:10.7910/DVN/CAVMAQ](https://doi.org/10.7910/DVN/CAVMAQ), [EIPHPR](https://doi.org/10.7910/DVN/EIPHPR), [YQYBRD](https://doi.org/10.7910/DVN/YQYBRD), [NMRLP1](https://doi.org/10.7910/DVN/NMRLP1)
- Zucker, C. et al. 2022, Nature 601, 334 — [arXiv:2201.05124](https://arxiv.org/abs/2201.05124); [doi:10.7910/DVN/ZU97QD](https://doi.org/10.7910/DVN/ZU97QD)
- Dharmawardena, T. E. et al. 2022, MNRAS — [arXiv:2210.03615](https://arxiv.org/abs/2210.03615); [doi:10.5281/zenodo.7061955](https://doi.org/10.5281/zenodo.7061955)
- Rice, T. S. et al. 2016, ApJ 822, 52 — [doi:10.7910/DVN/EWY90X](https://doi.org/10.7910/DVN/EWY90X)
- Miville-Deschênes, M.-A. et al. 2017, ApJ 834, 57 — VizieR J/ApJ/834/57
- Edenhofer, G. et al. 2024, A&A 685, A82 — [doi:10.5281/zenodo.10658339](https://doi.org/10.5281/zenodo.10658339)
- O'Neill, T. J. et al. 2024, ApJ 973, 136 — [arXiv:2403.04961](https://arxiv.org/abs/2403.04961); [doi:10.7910/DVN/INB1RB](https://doi.org/10.7910/DVN/INB1RB)
- Pelgrims, V. et al. 2020, A&A 636, A17 — [arXiv:1911.09691](https://arxiv.org/abs/1911.09691); [doi:10.7910/DVN/RHPVNC](https://doi.org/10.7910/DVN/RHPVNC)
- Redfield, S. & Linsky, J. L. 2008, ApJ 673, 283 — [arXiv:0709.4480](https://arxiv.org/abs/0709.4480)
- Linsky, J. L., Redfield, S. & Tilipman, D. 2019, ApJ 886, 41 — [arXiv:1910.01243](https://arxiv.org/abs/1910.01243)
- Linsky, J. L. et al. 2022, AJ — [arXiv:2204.02428](https://arxiv.org/abs/2204.02428), [doi:10.3847/1538-3881/ac816b](https://doi.org/10.3847/1538-3881/ac816b)
- Eos cloud: Burkhart, B. et al. 2025 — [arXiv:2504.17843](https://arxiv.org/abs/2504.17843) (abstract only)
- Guo, H., Chen, B. & Liu, X. 2022, MNRAS — [arXiv:2201.09578](https://arxiv.org/abs/2201.09578) (abstract only)
- VizieR usage rules ("commercial use depends on origin; see ReadMe or journal policy"): https://vizier.cds.unistra.fr/viz-bin/cite/ (via search summary; the CDS site was down when checked)
