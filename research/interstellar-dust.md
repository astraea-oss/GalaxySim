# Interstellar dust: distribution, extinction laws and dust maps

Research for [#5](https://github.com/astraea-oss/GalaxySim/issues/5) (map: [#3](https://github.com/astraea-oss/GalaxySim/issues/3)).
Researched 2026-12-18. "Interstellar dust" is the medium component. It is a different thing from the **debris dust** of debris discs (`reports/dust.json`).

## Answer in one paragraph

Give interstellar dust the same structure as the gas, with a dust-to-gas mass ratio of about 1/136 at the Sun. Make the ratio fall outward **faster than metallicity**: the gas-to-dust ratio γ rises by 0.087 dex/kpc, γ ∝ Z^−1.4 (Giannetti et al. 2017). Put the arm dust lanes about 300 pc inside the CO and H I arm ridge (Vallée 2016). Compute extinction with the Gordon et al. (2023) R_V-dependent law at R_V = 3.1. The observed Galactic-plane mean is 3.32 ± 0.18 (Schlafly et al. 2016), so R_V can be a tunable parameter. N_H/E(B−V) is not one number. Bohlin et al. (1978) measured total H I+H₂ toward reddened OB stars and got 5.8 × 10²¹ cm⁻² mag⁻¹. Lenz et al. (2017) measured H I alone in diffuse gas below N_HI = 4 × 10²⁰ cm⁻² and got 8.8 × 10²¹. Score each in its own regime. To validate, use Bayestar19 (CC0) and Edenhofer 2024 (CC BY 4.0) in 3D, and SFD (CC0, rescaled by 0.86) and Lenz 2017 (CC0) in 2D. Planck dust maps are **CC BY-NC 3.0 IGO (non-commercial)**: use them for offline comparison only, never bundle them.

## 1. How interstellar dust is distributed relative to gas

### Dust-to-gas ratio and its gradient

| Quantity | Value | Source |
|---|---|---|
| Local hydrogen-to-dust mass ratio | ~100 | Giannetti et al. 2017, A&A 606, L12, §1 |
| Local gas-to-dust mass ratio γ (including He) | **136** (commonly assumed range 100–150) | Giannetti et al. 2017, §1 |
| Radial gradient of γ | **log γ = 0.087 (+0.045/−0.025) · R_GC + 1.44 (+0.21)**, R_GC in kpc, R☉ = 8.34 kpc | Giannetti et al. 2017, eq. 2 (fit spans the inner disc to R_GC > 14 kpc) |
| γ against metallicity | γ ∝ Z^(−1.4 +0.3/−1.0) | Giannetti et al. 2017, abstract |
| Solar G/D (dust model reference value) | 162 (Zubko et al. 2004) | Rémy-Ruyer et al. 2014, A&A 563, A31, Table 1 notes |
| G/D against O/H in other galaxies | slope −1 down to 12+log(O/H) ≈ 8.0; below the break 7.96 ± 0.47 the slope is −3.1 ± 1.8 | Rémy-Ruyer et al. 2014, §4 (X_CO,MW case) |

Eq. 2 gives γ ≈ 147 at R☉, which agrees with 136 within the fit's intrinsic scatter. At 4 kpc it gives ≈ 61 and at 16 kpc ≈ 680. The fit is poorly constrained at small radii. **Suggested scorecard target:** dust-to-gas mass ratio at R☉ = 1/136 (range 1/100–1/150), Giannetti et al. 2017. Gradient d log γ / dR = 0.087 (+0.045, −0.025) dex/kpc, Giannetti et al. 2017.

For the model, set the dust density to ρ_gas / γ(R). Because Z^−1.4 is steeper than linear, interstellar dust thins faster than gas in the outer disc. Rémy-Ruyer et al. find a slope of −1 down to a break, which is enough for every radius in the Milky Way disc. Their steep low-metallicity slope matters only for the SMC and LMC (see "Not yet specified" on #3).

### Disc geometry (Drimmel & Spergel 2001 dust model)

These values come from a COBE/DIRBE FIR+NIR fit, Drimmel & Spergel 2001, ApJ 556, 181, Table 1, with R☉ = 8 kpc.

- Axisymmetric dust disc: ρ ∝ exp(−r/h_r) · **sech²(z/h_d)**, with h_r = **2.26 kpc** (0.28 R☉).
- Base scale height h_0,d = **134.4 pc**, flaring linearly at 14.8 pc/kpc beyond the flare radius. The abstract text gives 134 pc rising to **188 pc at the Solar circle**.
- The disc has a central hole: for r < 0.5 R☉ the density is tapered as exp(−(r−0.5)²/0.25²).
- Spiral-arm component: Gaussian cross-arm profile, with half-width ∝ R and a flaring arm scale height. Two arms dominate in the dust, plus a separate local (Orion) arm segment.
- The dust warp starts within the Solar circle.

**Convention trap:** h_d is a sech² scale. For large z, sech²(z/h) ≈ 4 exp(−2z/h), so the equivalent exponential scale height is h/2: **≈ 67 pc** at the base and **≈ 94 pc** at R☉. Other tickets that quote gas or stellar scale heights should state which form they use.

### Dust lanes on the inner edges of arms

- In the Milky Way, the hot-dust (mid- and near-IR) lane sits on the **inner** (Galactic-centre side) edge of each arm. The broad ¹²CO and H I emission peaks at mid-arm. Masers and cold dust sit in a lane about 200 pc out from the dust lane, and synchrotron and radio recombination lines in a lane about 100 pc out (Vallée 2016, ApJ 821, 53, abstract).
- The mean dust-lane to CO offset is **≈ 315 pc** (Vallée 2018, arXiv:1808.01379), or **340 ± 56 pc** for hot dust to mid-arm CO (Vallée 2016, body text, as surfaced by search and not re-read). The dust tangent is closer to the Galactic centre than the CO tangent for every arm (Vallée 2017, arXiv:1711.05228).
- Caveat: these numbers come from one author's tangent catalogues, and the per-arm spread is large. Treat 300 ± 100 pc as an order-of-magnitude placement, not a tight target. The physical picture is the density-wave shock that compresses gas on the arm's inner (upstream) side inside corotation.

## 2. Extinction law and R_V

| Item | Value | Source |
|---|---|---|
| Recommended law | **G23**: R_V-dependent, spectroscopic, 912 Å–32 µm, valid for R_V 2.3–5.6 | Gordon et al. 2023, ApJ 950, 86 (arXiv:2304.01991) |
| Classic diffuse-ISM R_V | 3.1 | Cardelli et al. 1989, quoted in Schlafly & Finkbeiner 2011 §6 |
| Galactic-plane mean R_V (APOGEE + PS1 + 2MASS + WISE, tens of thousands of stars) | **3.32, σ = 0.18**; only 0.8 % of sightlines have R_V > 4 | Schlafly et al. 2016, ApJ 821, 78, §5 and Fig. 15 |
| Law preferred for the SFD recalibration | Fitzpatrick 1999, R_V = 3.1, preferred over O'Donnell 1994 and CCM 1989 | Schlafly & Finkbeiner 2011, ApJ 737, 103 |

- A_V = R_V · E(B−V). Keep R_V as a parameter. Default to 3.1 to match the map's starting position (#3), and record the observed 3.32 ± 0.18 as the scorecard spread. Do not draw R_V per sightline above about 4.
- G23 is the only law that is consistent from the far UV through the mid-IR, and the sky query renders across many bands. Gordon et al. note it may be non-linear in 1/R_V in the UV. The reference implementation is the Python `dust_extinction` package. Its licence was not checked: verify it before porting the coefficients to Rust (the coefficients themselves are published in the paper).
- Per-band coefficients A_b / E(B−V)_SFD for F99 at R_V = 3.1 (Schlafly & Finkbeiner 2011, Table 6). These already include the 0.86 SFD rescaling:

| Band | 3.1 | (R_V = 2.1 / 4.1 / 5.1) |
|---|---|---|
| Landolt U | 4.334 | 5.614 / 3.773 / 3.460 |
| Landolt B | 3.626 | 4.355 / 3.290 / 3.096 |
| Landolt V | 2.742 | 2.953 / 2.645 / 2.589 |
| Landolt R | 2.169 | 2.124 / 2.189 / 2.201 |
| Landolt I | 1.505 | 1.410 / 1.548 / 1.573 |
| SDSS u, g, r | 4.239, 3.303, 2.285 | |
| UKIRT J, H, K | 0.709, 0.449, 0.302 | |

  Bayestar19 extinction vector per unit of its reddening E, for PS1 g r i z y: 3.518, 2.617, 1.971, 1.549, 1.263 (Green et al. 2019, Table 1).

### Galactic-centre extinction (scorecard target)

**A_Ks = 2.42 ± 0.10** toward Sgr A* (r < 0.5″), with a NIR power law A_λ ∝ λ^(−2.11 ± 0.06) shortward of 2.8 µm (Fritz et al. 2011, ApJ 737, 73). Score this in K_s, not in V. Converting to A_V depends strongly on the law: the GC NIR slope is steeper than a diffuse R_V = 3.1 curve, so the A_V you get (~30–45 mag) is not a robust target.

### Midplane extinction per kpc (open)

No primary source found during this research gives a single local value of midplane A_V per kpc. Derive it as a scorecard target by integrating Edenhofer 2024 (×2.8 to A_V) or Bayestar19 along b = 0 over 0–1 kpc in several longitudes, and record the median and spread. The commonly quoted ~0.7–1.8 mag/kpc was **not verified** against a primary source.

## 3. N_H / E(B−V): Bohlin 1978 vs Lenz 2017

| Value (cm⁻² mag⁻¹) | What it measures | Source |
|---|---|---|
| **5.8 × 10²¹**, ±6 % | N(H I + H₂)/E(B−V), from Lyα and H₂ absorption toward 75 early-type stars (reddened sightlines, E(B−V) mostly > 0.1) | Bohlin, Savage & Drake 1978, ApJ 224, 132, as quoted in Lenz et al. 2017 §5 |
| (5.94 ± 0.37) × 10²¹ | the same quantity, with FUSE H₂ | quoted in Lenz et al. 2017 §5 |
| 8.3 × 10²¹ | N_HI/E(B−V), \|b\| ≥ 20°, without the SF11 recalibration | Liszt 2014, ApJ 783, 17, via Lenz et al. 2017 |
| **8.8 × 10²¹**, ~10 % systematic | N_HI/E(B−V) for diffuse, mostly atomic gas, N_HI < 4 × 10²⁰ cm⁻² (E(B−V) ≲ 45 mmag), \|v_LSR\| < 90 km/s; fit slope (1.113 ± 0.002) × 10⁻²² cm² mag | Lenz, Hensley & Doré 2017, ApJ 846, 38, abstract and §5–6 |

Lenz et al. state that you can "arrive at any N_HI/E(B−V) value between those of Bohlin et al. (1978) and Liszt (2014b) depending simply on the range of column densities employed in the fit". The two values are not rivals. The difference comes from the column-density regime, from whether H₂ is counted, and from the 14 % SFD recalibration. **Recommendation:** in the sim, tie dust to *total* hydrogen through γ(R). Score two separate checks on the sky query:

1. **High-latitude, low-column check:** N_HI/E(B−V) = 8.8 × 10²¹ (±10 %), on sightlines with N_HI < 4 × 10²⁰ cm⁻². Source: Lenz et al. 2017.
2. **Total-gas check on reddened sightlines:** N_H/E(B−V) = 5.8 × 10²¹ (±6 %, with a wider tolerance of ~±15 % to cover the calibration scatter above). Source: Bohlin et al. 1978.

Lenz et al. also find **no significant reddening from intermediate- and high-velocity clouds**. The dust-to-gas ratio of extraplanar gas is therefore much lower than in the disc, which matters if the medium ticket models high-velocity clouds.

## 4. Dust maps for validation

All sizes were checked against the hosting repository's API or file listing on 2026-12-18.

### 3D maps

| Map | Coverage | Resolution | Units | Licence | Download |
|---|---|---|---|---|---|
| **Bayestar19**: Green et al. 2019, ApJ 887, 93 | Dec > −30° (¾ of the sky); 120 log distance bins, 63 pc–63 kpc, reliable to "several kpc" (it stops where stars run out in the plane) | angular 3.4′–13.7′ (adaptive HEALPix) | arbitrary E; **E(g−r) = 0.901 E**; see the PS1 vector above | **CC0 1.0** | Harvard Dataverse [doi:10.7910/DVN/2EJ9TX](https://doi.org/10.7910/DVN/2EJ9TX): `bayestar2019.h5` 728 MB or `.fits.gz` 543 MB |
| **Edenhofer et al. 2024**, A&A 685, A82 (arXiv:2308.01295) | all-sky, 69 pc–1.25 kpc; a lower-data validation map reaches 2 kpc | 14′ (HEALPix N_side 256), 516 log distance bins with 0.4–7 pc spacing | ZGR23 (Zhang, Green & Rix 2023) units; **A_V ≈ 2.8 × value** (paper's conversion for display); other bands via the ZGR23 curve, [doi:10.5281/zenodo.7692680](https://doi.org/10.5281/zenodo.7692680) | **CC BY 4.0** | Zenodo [doi:10.5281/zenodo.8187943](https://doi.org/10.5281/zenodo.8187943): 122.7 GB in total; the smallest useful file is `mean_and_std_healpix.fits` at 3.3 GB (the 2 kpc version is 4.1 GB) |
| **Vergely, Lallement & Cox 2022**, A&A 664, A174 | 3 × 3 × 0.8 kpc at 10 pc; up to 10 × 10 × 0.8 kpc at 50 pc | 10 pc or 50 pc Cartesian voxels | extinction density (mag/pc; the ReadMe gives the reference wavelength, ~550 nm, not verified) | **No explicit licence found**: CDS-hosted (VizieR J/A+A/664/A174) with the usual CDS acknowledgement. The CDS FTP was down during this research | CDS: `cube_ext.dat` ≈ 7.0 GB plus a FITS subdirectory (from the search index; not checked directly) |
| **Lallement et al. 2022**, A&A 661, A147 (Gaia EDR3 + 2MASS) | 6 × 6 × 0.8 kpc around the Sun | (see VLC22) | as above | CDS | CDS |
| **Local Bubble**: Zucker et al. 2022, Nature 601, 334 | the shell within ~200 pc; the shell geometry comes from the Leike, Glatzle & Enßlin 2020 and Pelgrims et al. 2020 dust maps | — | — | **CC0** (Dataverse [doi:10.7910/DVN/E8PQOD](https://doi.org/10.7910/DVN/E8PQOD); the files are stellar tracebacks of a few kB each, not a dust cube) | small |

Scorecard targets from Zucker et al. 2022 for the **Local Bubble**:

- Current radius **165 ± 6 pc** (spherical model).
- Expansion velocity **6.7 (+0.5/−0.4) km/s**.
- Age **14.4 (+0.7/−0.8) Myr**.
- Swept-up shell mass **1.4 (+0.65/−0.62) × 10⁶ M☉** (from 3D dust).
- 15 (+11/−7) supernovae; ambient density before the bubble 2.7 (+1.6/−1.0) cm⁻³.
- The Sun entered the bubble about 5 Myr ago.
- Every well-known molecular cloud within ~200 pc lies on the shell surface.

The 165 pc radius is a spherical idealisation: the real cavity is strongly non-spherical and open toward the Galactic poles.

### 2D maps

| Map | Coverage | Resolution | Units | Licence | Download |
|---|---|---|---|---|---|
| **SFD 1998**, ApJ 500, 525 | all-sky | 6′ FWHM (LAMBDA); polar ZEA 4096² | E(B−V); **true E(B−V) = 0.86 × SFD** (SF11) | **CC0 1.0** (Dataverse [doi:10.7910/DVN/EWCNL5](https://doi.org/10.7910/DVN/EWCNL5)) | `SFD_dust_4096_{ngp,sgp}.fits`, 2 × 67 MB; LAMBDA HEALPix N_side 512, 25 MB |
| **Lenz, Hensley & Doré 2017** | ~39–40 % of the sky (low-column high latitudes) | 16.1′ | E(B−V), H I-based | **CC0 1.0** ([doi:10.7910/DVN/AFJNWJ](https://doi.org/10.7910/DVN/AFJNWJ)) | `ebv_lhd.hpx.fits` 50 MB |
| **Planck 2013 (PR1)**, A&A 571, A11 | all-sky | 5′ | τ₃₅₃, radiance, and a radiance-based E(B−V) calibrated on SDSS quasars (intended for extragalactic, high-latitude use) | **CC BY-NC 3.0 IGO** (ESA archive terms; commercial use needs ESA authorisation) plus the Planck acknowledgement text | `HFI_CompMap_ThermalDustModel_2048_R1.20.fits` 1.5 GB (IRSA mirror) |
| **Planck GNILC (PR2)**, A&A 596, A109 | all-sky | 5′ to ~21′ (variable, GNILC; from memory, not verified here) | dust model, opacity, E(B−V) | **CC BY-NC 3.0 IGO** | `COM_CompMap_Dust-GNILC-Model-Opacity_2048_R2.00.fits` 192 MB |

Planck licence sources: [ESA ESDC terms](https://cosmos.esa.int/web/esdc/terms-and-conditions), which list Planck with the credit line "ESA, Planck Collaboration", and the [Planck data-use page](https://www.cosmos.esa.int/web/planck/planck-data-use). The `dustmaps` Python package (Green 2018, JOSS) wraps all of the above, plus DECaPS (1′, southern plane), Chen 2014, Marshall 2006, IPHAS, Gaia TGE and CSFD.

### Validation approach

Even the smallest map files (0.5–3.3 GB) are too large to ship or to fetch in CI. Reduce them offline, once, to small summary tables, and commit those under `data/` with their licence and citation. Example summaries: median cumulative E(B−V) against distance in (l, b) bins, the 2D E(B−V) distribution at |b| > 30°, and Local Bubble wall distances by direction. Use Bayestar19, SFD and Lenz (all CC0) as the primary references. Use Edenhofer for the nearest 1.25 kpc, with attribution. Compare against Planck offline only.

## 5. Suggested `medium` scorecard targets (dust)

| Check | Target | Citation |
|---|---|---|
| Dust-to-gas mass ratio at R☉ | 1/136 (1/100–1/150) | Giannetti et al. 2017 |
| Gas-to-dust gradient | 0.087 (+0.045, −0.025) dex/kpc | Giannetti et al. 2017 |
| R_V, mean and spread | 3.32 ± 0.18 (default 3.1) | Schlafly et al. 2016 |
| N_HI/E(B−V), N_HI < 4e20 | 8.8e21 cm⁻² mag⁻¹ ± 10 % | Lenz et al. 2017 |
| N_H/E(B−V), reddened sightlines | 5.8e21 ± 6 % (tolerance ~15 %) | Bohlin et al. 1978 |
| GC extinction | A_Ks = 2.42 ± 0.10 | Fritz et al. 2011 |
| Dust disc scale length / height | h_r 2.26 kpc; sech² h_d 134 pc base, 188 pc at R☉ | Drimmel & Spergel 2001 |
| Dust lane offset inside the CO ridge | ~300 ± 100 pc | Vallée 2016, 2018 |
| Local Bubble radius | 165 ± 6 pc | Zucker et al. 2022 |
| Midplane A_V/kpc and high-latitude E(B−V) | to derive from Bayestar19, Edenhofer, SFD×0.86 or Lenz | — |

## Sources

- Bohlin, Savage & Drake 1978, ApJ 224, 132. Value checked through its quotation in Lenz et al. 2017: ADS now redirects to a JavaScript-only site that could not be read.
- Drimmel & Spergel 2001, ApJ 556, 181, [arXiv:astro-ph/0101259](https://arxiv.org/abs/astro-ph/0101259)
- Edenhofer et al. 2024, A&A 685, A82, [arXiv:2308.01295](https://arxiv.org/abs/2308.01295); data [Zenodo 8187943](https://zenodo.org/records/8187943)
- Fritz et al. 2011, ApJ 737, 73, [arXiv:1105.2822](https://arxiv.org/abs/1105.2822)
- Giannetti et al. 2017, A&A 606, L12, [arXiv:1710.05721](https://arxiv.org/abs/1710.05721)
- Gordon et al. 2023, ApJ 950, 86, [arXiv:2304.01991](https://arxiv.org/abs/2304.01991)
- Green et al. 2019, ApJ 887, 93, [arXiv:1905.02734](https://arxiv.org/abs/1905.02734); data [doi:10.7910/DVN/2EJ9TX](https://doi.org/10.7910/DVN/2EJ9TX)
- Lallement et al. 2022, A&A 661, A147, [arXiv:2203.01627](https://arxiv.org/abs/2203.01627)
- Lenz, Hensley & Doré 2017, ApJ 846, 38, [arXiv:1706.00011](https://arxiv.org/abs/1706.00011); data [doi:10.7910/DVN/AFJNWJ](https://doi.org/10.7910/DVN/AFJNWJ)
- Planck Collaboration 2014, A&A 571, A11, [arXiv:1312.1300](https://arxiv.org/abs/1312.1300); Planck Collaboration 2016, A&A 596, A109, [arXiv:1605.09387](https://arxiv.org/abs/1605.09387)
- Rémy-Ruyer et al. 2014, A&A 563, A31, [arXiv:1312.3442](https://arxiv.org/abs/1312.3442)
- Schlafly & Finkbeiner 2011, ApJ 737, 103, [arXiv:1012.4804](https://arxiv.org/abs/1012.4804)
- Schlafly et al. 2016, ApJ 821, 78, [arXiv:1602.03928](https://arxiv.org/abs/1602.03928)
- Schlegel, Finkbeiner & Davis 1998, ApJ 500, 525, [arXiv:astro-ph/9710327](https://arxiv.org/abs/astro-ph/9710327); [LAMBDA SFD product](https://lambda.gsfc.nasa.gov/product/foreground/fg_sfd_info.html); data [doi:10.7910/DVN/EWCNL5](https://doi.org/10.7910/DVN/EWCNL5)
- Vallée 2016, ApJ 821, 53, [arXiv:1603.08871](https://arxiv.org/abs/1603.08871); Vallée 2018, [arXiv:1808.01379](https://arxiv.org/abs/1808.01379); Vallée 2017, [arXiv:1711.05228](https://arxiv.org/abs/1711.05228)
- Vergely, Lallement & Cox 2022, A&A 664, A174, [arXiv:2205.09087](https://arxiv.org/abs/2205.09087)
- Zucker et al. 2022, Nature 601, 334, [arXiv:2201.05124](https://arxiv.org/abs/2201.05124); data [doi:10.7910/DVN/E8PQOD](https://doi.org/10.7910/DVN/E8PQOD)
- `dustmaps` documentation: <https://dustmaps.readthedocs.io/en/latest/maps.html>
