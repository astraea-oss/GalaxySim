# Prior art: how galaxy models and sky renderers handle extinction

Research for issue #8 (map #3, "Interstellar medium and sky query"), December 2026.

**Question.** How do the Besançon model, Galaxia and Gaia Sky (and similar galaxy models or renderers) represent extinction and render the sky? This covers analytic dust models versus 3D maps, how the column is integrated, per-band handling, caching and cost.

## Answer in brief

- **Every star-count model treats extinction as one scalar per star:** A_V or E(B−V) out to the star's distance. Each band then gets a fixed ratio A_λ/A_V from one extinction law with R_V = 3.1 (Mathis 1990 or Cardelli et al. 1989). None of them carries a spectrum through the dust. TRILEGAL says outright that this ratio really depends on the star's spectrum, and it computes the ratio once for a G2V star "for the sake of simplicity".
- **Analytic dust is a smooth double-exponential disc,** sometimes with a warp, flare, arms and a local arm (Drimmel). Every author agrees it is wrong in the Galactic plane. The fixes are a 3D map (Marshall 2006), direction-dependent rescaling to a 2D emission map (SFD at infinity), or user-supplied clouds along the line of sight.
- **Nobody integrates the column at query time.** Drimmel ships galactocentric Cartesian grids of A_V for each component and uses trilinear interpolation. The interpolation error is about 0.2%, and it is "orders of magnitude faster" than integrating. Galaxia bakes a heliocentric (l, b, r) grid of 1024 × 1024 × 512 log-spaced bins. **All of these tables hold extinction from the Sun.** None works from another viewpoint.
- **Rescaling to SFD is "painting".** Drimmel, Galaxia and TRILEGAL all force the column at infinity to equal the observed 2D map along each direction. That sets the right column seen from the Sun, but the correction is tied to the Sun's position and is spread along the whole line of sight. It contradicts this map's "derived, not painted, right from any viewpoint" rule. For us, SFD and Planck belong in the scorecard only.
- **Star-count models render no sky.** They output catalogues. The renderers are Gaia Sky and Celestia. Gaia Sky bakes a crude analytic extinction into star magnitudes when it builds a catalogue. It draws the Milky Way either as billboard particles (dust uses subtractive blending) or, in current development, as two ray-marched 3D textures: emissive (gas and stars) and occlusive (dust). It uses grey scalar extinction `exp(-σ·ρ·ds)`, skips empty bricks and renders dust at half resolution. Celestia's dust lane is only a gap in its emission sprites.
- **Implication for Galaxy Sim:** our "medium as a continuous function, viewed from any point" has no direct precedent among the astronomy codes. The closest working pattern is Gaia Sky's: voxelise an analytic galaxy density into a 3D texture once, then ray-march emission and absorption per view. Galaxy Sim can do the same per band in HDR, which Gaia Sky does not.

## 1. Besançon Galaxy Model (BGM)

**Extinction representation.** Robin et al. (2003), §2.6, models the intervening material "at medium and high latitudes, as a double exponential or an Einasto law, similar to the thin disc of youngest stars". The paper warns that this "is representative of the mean extinction only", and that at very low latitudes "it is better to apply, on a case by case basis, alternative distributions determined from observed colour-magnitude diagrams". The conclusion admits misfits near the plane "due to the crude model of extinction, which does not account for high or irregular absorbing clouds and the absence of spiral arm modelisation". [Robin et al. 2003, A&A 409, 523; arXiv:astro-ph/0401052]

**Normalisation and clouds.** In the online model the diffuse disc has "an ad hoc local normalisation (usually 0.7 mag kpc⁻¹ for high latitude lines of sight)". Users can add "any number of clouds ... along the line of sight, defined by their distance and extinction (A_V). A cloud covers the entire field of view and therefore affects all the stars at distances greater than it." In other words, clouds are infinite screens across the field, not 3D objects. [Marshall et al. 2006, §3.3; arXiv:astro-ph/0604427]

**3D map option.** Marshall et al. (2006) built a 3D extinction map by comparing 2MASS J−K_s colours with BGM-simulated colours. The simulated stars are sorted by distance and binned so that each colour bin's excess gives A_Ks at the bin's median distance, using A_Ks = 0.67 × E(J−K_s) (Mathis 1990). The map covers more than 64,000 lines of sight at 15′ spacing over |l| ≤ 100°, |b| ≤ 10°. Each CDS table row holds the l, b of one sightline plus a list of (A_Ks, distance, uncertainties) bins and a χ². The stars in between get linearly interpolated extinction. Derived structure: dust scale height 125 (+17/−7) pc, an asymmetric warp, and a dust lane along the bar about 5.2 kpc long at 30 ± 5° to the Sun–GC line. [Marshall et al. 2006, abstract, §4–5]

**Current model.** The renewed BGM implements both Drimmel & Spergel (2001) and Marshall (2006). It notes that Marshall covers only |l| < 100°, |b| < 10°, while Drimmel "covers the full sky and has saturation problems in the complex regions near the Galactic centre". In star-count tests, Marshall seems to underestimate absorption at short distances (few K giants nearby). Drimmel overestimates it at large distances: too few giants, and their peak is too red. [Czekaj et al. 2014, A&A 564, A102, §4.9 and §6; arXiv:1402.3257] The model's description page lists the same three options today: a diffuse thin disc ("not reliable for the galactic plane"), the Marshall 2006 3D map, or a user-supplied distribution along the line of sight. [model.obs-besancon.fr/modele_descrip.php]

**Per band.** "The reddening in each photometric band is obtained from the extinction law of Mathis (1990) ... We adopt ... R_V = 3.1 ... the effect of the choice of R_V is negligible at λ > 0.7 µm." Apparent magnitudes are computed "star by star ... reddened as a function of intervening extinction on the line of sight." [Robin 2003, §2.6, §3.1]

**Simulation and cost model.** The model is Monte Carlo per field: stars are drawn from the expected density with Poisson noise, in distance steps along a cone. There is no sky image, only a catalogue for each requested field. [Robin 2003, §3.1]

**Gaia's own simulator (GUMS/GOG)** is built on the BGM but uses the Drimmel et al. (2003) 3D model with the Cardelli et al. (1989) law. [Robin et al. 2012, A&A 543, A100, §2.3; arXiv:1202.0132]

## 2. Drimmel & Spergel (2001) / Drimmel et al. (2003)

This model is the canonical analytic-plus-correction 3D dust model, and the one most other codes borrow.

- **Density model.** Three components: "a warped, but otherwise axisymmetric disk with a radial temperature gradient, spiral arms as mapped by known HII regions, and a local Orion-Cygnus arm segment". The structure is fitted to COBE/DIRBE far-infrared data. κ_V and the split between density and emissivity come from modelling extinction in the DIRBE near-infrared. In 2003 the arms were extended to the far side of the Galaxy using the geometry of Bland-Hawthorn & Maloney (2002). [Drimmel et al. 2003, A&A 409, 205, §2; arXiv:astro-ph/0307273]
- **Column integration.** A_V(x) = 1.086 τ_V = 1.086 κ_V ∫₀ˣ ρ_d ds. The total Galactic extinction is the integral to infinity. [ibid., Eq. 1]
- **Rescaling (painting).** For each DIRBE pixel, one component is multiplied by a factor f_i(l, b) so that the predicted 240 µm emission matches. Above |b| > 30° the disc factor instead forces A(∞) to equal SFD. The authors note that this "add[s] (detract[s]) dust along the entire line-of-sight ... no bias with respect to distance". In other words, the correction has no distance information. [ibid., §2, Eqs. 2–5]
- **Caching.** "Such integrations are time consuming ... we have constructed a set of three-dimensional cartesian grids of extinction in V, each corresponding to a separate component", together with a table of rescaling factors. Large-scale grids cover 30 × 30 × 1 kpc (out to R = 15 kpc) with 200 pc spacing in the plane and 20 pc vertically. Finer local grids around the Sun avoid interpolation errors above 5% within 500 pc. "Trilinear interpolation ... is orders of magnitude faster than numerically integrating ... and the interpolation error is of the order of 0.2%." The grids store extinction from the Sun to each cell, so they are heliocentric. The peak spiral-arm extinction in the plane is 5.7 mag in V. [ibid., §3]
- **Python access today:** `mwdust` (Bovy et al. 2016) wraps Drimmel03, Marshall06, Green15 and others. Its "Combined" map stitches Marshall (inner plane), Green and Drimmel (to fill the gaps) on a HEALPix grid. [Bovy et al. 2016, ApJ 818, 130, Appendix; arXiv:1509.06751]

## 3. Galaxia

- **Extinction is a post-process.** "During the star spawning process we do not take into account the effect of photometric errors or extinction ... there is no perfect 3d model for extinction ... extinction can be easily handled as a post processing step." Users generate a slightly wider colour-magnitude range, add extinction, then cut. [Sharma et al. 2011, ApJ 730, 3, §2.2; arXiv:1101.3561]
- **Dust model.** A double-exponential disc with the stellar disc's warp and flare: ρ_Dust ∝ ρ₀/k_flare · exp(−(R−R⊙)/h_R) · exp(−|z−z_warp|/(k_flare h_z)). Fitted to SFD E(B−V) over |b| < 15°, the parameters are h_R = 4200 pc, h_z = 88 pc and ρ₀ = 0.54 mag/kpc. [ibid., §2.6, Eqs. 16–17]
- **Column integration and cache.** The disc is integrated along lines of sight into a 3D map in (l, b, r): "1024 × 1024 while in the radial directions 512 logarithmically spaced bins in the range 0.01 < r < 30 kpc ... Values for any arbitrary position were obtained from the maps by linear interpolation". **The default scheme** is a direction-dependent ρ₀ chosen "such that the total extinction at infinity along a given line of sight equals the value in the Schlegel et al. (1998) maps", using 4096 × 4096 SFD. [ibid., §2.6] These ship as `Extinction/ExMap3d_1024.ebf` and `Extinction/Schlegel_4096.ebf`. [Galaxia user guide, galaxia.sourceforge.net/Galaxia3pub.html]
- **Known bias.** The paper itself warns that SFD overestimates by about 30% where A_V > 0.5 mag, which also biases the fitted h_z low. [Sharma 2011, §2.6] Later Galaxia-based work applies an empirical tanh correction to SFD at high E(B−V). [Sharma et al. 2014, arXiv:1405.7435]
- **Per band.** The catalogue stores absolute magnitudes plus `exbv_schlegel` (E(B−V) at the star from the 3D model), `exbv_schlegel_inf` and `exbv_solar` (scale it by 0.53 to match SFD). The user computes m_i = M_i + 5 log₁₀(100 r/kpc) + E(B−V)·A_i/E(B−V). The coefficients assume R_V = 3.1 and come from the SFD table, for example SDSS u g r i z = 5.155, 3.793, 2.751, 2.086, 1.479 and Landolt V = 3.315. [Galaxia user guide]
- **Cost.** Serial C++ using about 500 MB RAM, independent of catalogue size. Pre-processing all nodes takes about 250 s. Generation runs at up to 0.2 M stars/s (0.16 M/s for V < 20). An all-sky V < 20 catalogue of 4 billion stars takes about 6.5 h on one 2.44 GHz core. [Sharma 2011, §5]

## 4. TRILEGAL (similar population-synthesis model)

The disc extinction layer has "an exponentially-decreasing density in the vertical direction" with h_z = 110 pc (Lyngå 1982). It is normalised to either a local 0.75 mag/kpc or, by default, "a total absorption at infinity A_V^∞ as given by Schlegel et al. (1998)". A_V per star is converted to each band with tabulated A_λ/A_V. The paper notes "this ratio is not strictly constant but depends on the spectral type of the star and the extinction curve". It computes the ratio for a G2V star with A_V < 0.5 on the Cardelli R_V = 3.1 curve, then "applied to stars of all spectral types and reddening values ... just for the sake of simplicity". [Girardi et al. 2005, A&A 436, 895, §3.2, §3.4; arXiv:astro-ph/0504047]

## 5. Gaia Sky (renderer)

Sources: the Gaia Sky documentation (master build of 18 Dec 2026, `GaiaSky-master.pdf`), the 3.7.3 "Procedural galaxies" page, and the source at codeberg.org/gaiasky/gaiasky, commit c23b58a.

- **Stars: extinction baked into the catalogue.** "Extinction and reddening factors are applied to star magnitudes and colors ... When the extinction value A_g is present in the catalog ... it is applied directly. Otherwise, we default to the following analytical extinction". The formula renders as A_g = min(3.2, 150/|sin b| · 5.9e−4) and E(BP−RP) = min(1.6, A_g · 2.9e−4). The PDF layout of that formula is garbled, and the docs mislabel b as longitude. This is a csc(b) slab law, applied once at catalogue generation. Magnitudes do not change when the camera leaves the Sun. [docs, "Magnitude/color corrections"] The code is not in the main repo's data loaders, so it presumably lives in the catalogue-generation tooling.
- **Milky Way as billboards.** A galaxy is a set of channels (GAS, HII, STAR, DUST, BULGE, POINT), each a GPU-generated particle cloud of camera-facing billboards. Stars, gas and H II use additive blending. "Subtractive: particles darken what is behind them. Used for dust lanes ... Selecting the DUST particle type forces subtractive blending and disables depth writes". Gas and dust are drawn into a buffer with "approximately 4 times fewer pixels". [docs, Procedural galaxies]
- **Milky Way as volumes (current development).** A flipped sphere hosts a ray-marcher over 3D textures: `galaxy_emissive_rgba` (RGB chromaticity × A brightness) and `galaxy_occlusive_rgba` (A = normalised dust density). "An absorbing volume (dust) emits nothing and only attenuates what is behind it". Volumes can be voxelised at load time "from the analytic galaxy density model: each field is one component of the galaxy (a gas disk, a bulge, a dust lane)". DUST fields reduce into the occlusive texture and everything else into the emissive one, with up to 8 fields per slot. [docs, Volume component and 3D texture format]
  - Integration: front-to-back with a fixed step count per ray (minimum 40, configurable per quality level). Transmittance is `exp(-DUST_SIGMA * dustDensity * step)`, a single grey scalar with no per-channel reddening. A comment says σ "is the only parameter that fixes their relative scale [gas vs dust]. Start at 100, sweep 30-300." The march stops early when transmittance falls below 0.001. [`assets/shader/volume.galaxy.fragment.glsl`, lines 131–135, 323, 554–634]
  - Acceleration: a brick occupancy grid (one texel per 4³ voxels holding the maximum density) lets the march skip empty bricks: "on a galaxy volume that is most of the march". The loader crops the empty shell of the grid. [ibid., lines 180–201; docs]
  - Occlusion: dust writes depth only above a density threshold, so "the dense lanes of a dust volume hide the stars behind them while its diffuse tail does not". In other words, background stars are hidden by thresholded depth, not attenuated. [docs]
- **The renderer's own claim:** dust is artistic, with σ hand-tuned. No physical units, extinction law or bands.

## 6. Other prior art (brief)

- **Celestia.** Galaxies are point "blobs" sampled from 2D Hubble-type template PNGs (S0, Sa, Sb, Sc ...). The "dust lane" is emulated by lowering the sampling probability near the plane (`B` = "the darkness of the 'dust lane'"), so there is no absorption at all. [CelestiaProject/Celestia, `src/celengine/galaxyform.cpp`, lines 65–83, 191–196]
- **SKIRT 9.** A public Monte Carlo dust (and gas) radiative-transfer code with absorption, scattering, polarisation, kinematics, line transfer and self-consistent dust temperature and re-emission. It is used to make UV–submm images of simulated Milky Way-like galaxies (e.g. Auriga). It is the physically complete end of the range but takes minutes to hours per image, so it suits validation (Milky Way band brightness, attenuation curves) rather than runtime. [Camps & Baes 2020, Astronomy and Computing 31, 100381; arXiv:2003.00721; Kapoor et al. 2021, arXiv:2107.06595]
- **SpaceEngine.** No primary technical documentation was found. Its official manual URL for galaxy add-ons returned 404, and searches found only third-party material. Its galaxy rendering is unverified and should not be cited.
- **Modern empirical 3D dust maps** (for scorecard targets, not for runtime): Green et al. 2019 (Bayestar19), Vergely et al. 2022 and Edenhofer et al. 2024 supersede Marshall and Drimmel near the Sun, but all are heliocentric and limited to a few kpc. Gaia DR3's own processing used Lallement et al. 2019, valid to about 3 kpc in the plane. [Gaia DR3 documentation, §cu2 extinction model] These were not read in depth here; #5 (dust distribution, laws and maps) and #10 (procedural vs real 3D dust maps near Sol) own them.

## 7. Comparison table

| | Dust representation | Column method | Viewpoint | Per band | Cache / cost |
|---|---|---|---|---|---|
| Besançon 2003 | Double-exp/Einasto disc, 0.7 mag/kpc + LOS screens | Per star along cone | Sun | Mathis 1990, R_V 3.1, A_λ/A_V | None needed (per field MC) |
| BGM 2014+ | Marshall 2006 or Drimmel 2003 map | Interpolate tabulated A(d) | Sun | as above | Precomputed maps |
| Drimmel 2003 | 3-component analytic + DIRBE/SFD rescaling | ∫κρ ds baked to Cartesian grids | Sun (grids) | V only; user converts | Trilinear, 0.2% err, ≫ faster than integration |
| Galaxia | Warped/flared double-exp disc, SFD-normalised at ∞ | Baked (l,b,log r) 1024²×512 grid | Sun | E(B−V)×SFD coefficient, R_V 3.1 | Post-process; 0.2 M stars/s, ~500 MB RAM |
| TRILEGAL | Exp slab h_z 110 pc, SFD at ∞ | Analytic per star | Sun | G2V A_λ/A_V, Cardelli 3.1 | Analytic |
| GUMS/GOG | Drimmel 2003 | grids | Sun | Cardelli 1989 | grids |
| Gaia Sky | csc b law (stars, baked); 3D dust texture (galaxy) | Ray-march, fixed steps, brick skip | Any (galaxy); Sun (star mags) | Grey scalar | 3D textures on GPU, half-res |
| Celestia | None (sprite depletion) | — | Any | — | — |
| SKIRT | Arbitrary 3D grid, full RT | Monte Carlo photon packets | Any | Full spectrum | Offline, expensive |

## 8. What this means for the map (#3)

1. **Per-band handling is solved by convention.** A column (A_V or N_H via a dust-to-gas ratio), multiplied by a fixed A_λ/A_V ratio from Cardelli/Fitzpatrick with R_V = 3.1, is what every scientific model does. Galaxy Sim can match them exactly and still keep star records intrinsic. TRILEGAL's caveat (the ratio depends on the SED) only matters for broad bands at high A_V. Integrating radiance per band in the sky query sidesteps it.
2. **Heliocentric caches are the norm, and they do not fit our requirement.** Galaxia's (l, b, r) grid and Drimmel's grids store extinction from the Sun. To work from any viewpoint, Galaxy Sim must cache the density (as Gaia Sky does) and integrate per query, or cache per observer. This supports the candidate ADR "medium as a continuous function" with an optional voxel bake for the sky only.
3. **Rescaling to SFD/Planck is the standard way to get the sky right from Sol, and it is painting.** It gives the right total column but puts the correction at no particular distance and only works from the Sun. If the map keeps "derived, not painted", Galaxy Sim gives up the trick everyone else uses, and its sky from Sol will match SFD only statistically. SFD and Planck then become scorecard targets, not inputs.
4. **The smooth disc fails in the plane in every paper,** which supports "discrete molecular clouds seeded per tile + turbulent noise". The only cloud precedent in the astronomy codes is Besançon's LOS screens.
5. **Candidate scorecard values** (check against #5 and #7):

| Quantity | Value | Source |
|---|---|---|
| Dust scale height | 125 (+17/−7) pc | Marshall 2006 |
| Dust scale height | 88 pc (biased low by SFD) | Galaxia |
| Dust scale height | 110 pc | TRILEGAL / Lyngå 1982 |
| Dust radial scale length | 4.2 kpc | Galaxia |
| Local A_V rate | 0.7 mag/kpc | BGM |
| Local A_V rate | 0.75 mag/kpc | TRILEGAL |
| Local E(B−V) rate | 0.54 mag/kpc | Galaxia |
| Local E(B−V) rate | 0.47 mag/kpc beyond 70 pc | Galaxia's Hipparcos test |
| Dust bar lane | about 5.2 kpc long, at 30° | Marshall 2006 |
| SFD overestimate where A_V > 0.5 | about 30% | Arce & Goodman 1999; Cambrésy 2005, via Sharma 2011 |

6. **Rendering cost reference:** Gaia Sky's real-time volume needs at least 40 steps per ray, brick skipping and a half-resolution buffer for dust. For SM2's baked skybox (no per-frame volume) this is far more budget than needed: an offline bake can afford hundreds of steps per texel.

## Sources

- Robin, Reylé, Derrière, Picaud 2003, A&A 409, 523, "A synthetic view on structure and evolution of the Milky Way": https://arxiv.org/abs/astro-ph/0401052
- Marshall, Robin, Reylé, Schultheis, Picaud 2006, A&A 453, 635, "Modelling the Galactic interstellar extinction distribution in three dimensions": https://arxiv.org/abs/astro-ph/0604427
- Czekaj, Robin, Figueras, Luri, Haywood 2014, A&A 564, A102, "The Besançon Galaxy model renewed I": https://arxiv.org/abs/1402.3257
- Besançon model description page: https://model.obs-besancon.fr/modele_descrip.php
- Robin et al. 2012, A&A 543, A100, "Gaia Universe Model Snapshot": https://arxiv.org/abs/1202.0132
- Drimmel & Spergel 2001, ApJ 556, 181: https://arxiv.org/abs/astro-ph/0101259
- Drimmel, Cabrera-Lavers, López-Corredoira 2003, A&A 409, 205, "A three-dimensional Galactic extinction model": https://arxiv.org/abs/astro-ph/0307273
- Bovy, Rix, Green, Schlafly, Finkbeiner 2016, ApJ 818, 130 (mwdust combined map): https://arxiv.org/abs/1509.06751
- Sharma, Bland-Hawthorn, Johnston, Binney 2011, ApJ 730, 3, "Galaxia": https://arxiv.org/abs/1101.3561
- Galaxia user guide: https://galaxia.sourceforge.net/Galaxia3pub.html
- Sharma et al. 2014 (SFD correction used with Galaxia): https://arxiv.org/abs/1405.7435
- Girardi et al. 2005, A&A 436, 895, "Star counts in the Galaxy (TRILEGAL)": https://arxiv.org/abs/astro-ph/0504047
- Gaia Sky documentation (master PDF): https://gaia.ari.uni-heidelberg.de/gaiasky/docs-pdf/GaiaSky-master.pdf; Procedural galaxies: https://gaia.ari.uni-heidelberg.de/gaiasky/docs/3.7.3/Procedural-galaxies.html
- Gaia Sky source: https://codeberg.org/gaiasky/gaiasky (commit c23b58a, `assets/shader/volume.galaxy.fragment.glsl`)
- Celestia source: https://github.com/CelestiaProject/Celestia/blob/master/src/celengine/galaxyform.cpp
- Camps & Baes 2020, SKIRT 9: https://arxiv.org/abs/2003.00721; Kapoor et al. 2021: https://arxiv.org/abs/2107.06595
- Gaia DR3 extinction model documentation: https://gea.esac.esa.int/archive/documentation/GDR3/Data_processing/chap_cu2sim/sec_cu2UM/ssec_cu2extmodel.html
