# Observables for the sky itself

Research for [#7](https://github.com/astraea-oss/GalaxySim/issues/7) (map [#3](https://github.com/astraea-oss/GalaxySim/issues/3)).

**Question.** What measurements describe the Milky Way sky as seen from Sol: integrated starlight
surface brightness and colour by Galactic latitude and longitude (Leinert et al. 1998 and newer), dark
lanes visible to the eye, and which of these can serve as sky scorecard targets?

**Short answer.** Use a Gaia DR3 + Hipparcos integrated-starlight (ISL) map as the main reference. I
built one for this ticket (method in §2). From the stars alone it gives a median V surface brightness
of **22.0 mag/arcsec² (≈ 205 S10(V)) in the plane (|b| < 5°)** and **24.1 mag/arcsec² (≈ 29 S10(V))
at the poles**. That is a plane-to-pole contrast of **≈ 7×**. The colour is **B−V ≈ 0.78** at high
latitude, **≈ 1.0** in the plane, and **1.3–1.5** towards the reddened inner Galaxy. At |b| > 15° the
brightness follows a cosecant law, I(b)·sin|b| ≈ 40 S10(V). Diffuse galactic light (DGL, starlight
scattered by dust) adds another 20–35 % on top of the stars. Six checks are robust enough for the
scorecard: the latitude profile, the longitude profile of the plane, the pole level, the colour
gradient, the north–south asymmetry, and the contrast of three named dark lanes (the Aquila Rift,
the Ophiuchus–Sagittarius split and the Coalsack). §5 lists them with values and tolerances.

---

## 1. Sources and how far to trust them

| Source | What it gives | Trust |
|---|---|---|
| **Gaia DR3 `gaia_source`** (Gaia Collaboration 2023), queried live for this ticket | Summed G, BP, RP flux of 1.8 × 10⁹ stars per HEALPix pixel. The ISL map in §2–3 is built from it | Primary data. Gaia misses faint stars in the most crowded bulge fields, see the caveats |
| **Hipparcos new reduction** (van Leeuwen 2007) | 18 430 stars with no Gaia DR3 counterpart (mostly the brightest, G ≲ 3–6) | Primary data |
| **Gaia DR3 documentation, Table 5.9** ([photometric relationships](https://gea.esac.esa.int/archive/documentation/GDR3/Data_processing/chap_cu5pho/cu5pho_sec_photSystem/cu5pho_ssec_photRelations.html)) | Conversions from G and BP−RP to Johnson V and B: G−V σ = 0.030, G−B σ = 0.063 | Primary |
| **Masana, Carrasco, Bará & Ribas 2021**, MNRAS 501, 5443, [arXiv:2101.01500](https://arxiv.org/abs/2101.01500) (GAMBONS) | An independent Gaia DR2 + Hipparcos ISL map, a DGL model, the V zero-point radiance, and the contribution of each component at the zenith | Peer-reviewed, the closest prior art |
| **Melchior, Combes & Gould 2007**, A&A 462, 965, [arXiv:astro-ph/0610884](https://arxiv.org/abs/astro-ph/0610884) | The cosecant-law method. Pioneer 10/11 all-sky B and R maps, measured beyond 3.26 AU and free of zodiacal light, analysed by quadrant | Peer-reviewed |
| **Postman et al. 2024**, ApJ, [arXiv:2407.06273](https://arxiv.org/abs/2407.06273) (New Horizons LORRI) | The extragalactic optical background measured from outside the zodiacal cloud | Peer-reviewed, primary |
| **Zucker et al. 2020**, A&A 633, A51, [arXiv:2001.00591](https://arxiv.org/abs/2001.00591), and **Zucker et al. 2019**, ApJ 879, 125, [arXiv:1902.01425](https://arxiv.org/abs/1902.01425) | Distances, from Gaia DR2 parallaxes plus photometry, to the clouds that make up the naked-eye dark lanes | Peer-reviewed, primary |
| **Leinert et al. 1998**, A&AS 127, 1 ("The 1997 reference of diffuse night sky brightness") | The historical reference compilation of ISL tables, built from Roach & Megill 1961 photometry and Pioneer 10 (Toller 1981) | **I could not read the full text.** aanda.org returns 403 and the CDS mirror returns 404. I use it only as the papers above quote it. §6 lists what is still to check |

## 2. Method for the Gaia ISL map (reproducible)

One asynchronous ADQL query on the Gaia archive (`https://gea.esac.esa.int/tap-server/tap/async`)
sums the flux in each HEALPix level-5 pixel. There are 12 288 pixels of 3.36 deg² each, about 1.8°
across:

```sql
SELECT GAIA_HEALPIX_INDEX(5, source_id) AS hpx, COUNT(*) AS n,
       SUM(phot_g_mean_flux) AS fg, SUM(phot_bp_mean_flux) AS fbp,
       SUM(phot_rp_mean_flux) AS frp, COUNT(phot_bp_mean_flux) AS nbp
FROM gaiadr3.gaia_source GROUP BY hpx
```

A second query adds the Hipparcos stars that have no DR3 match:
`hipparcos_newreduction LEFT JOIN gaiadr3.hipparcos2_best_neighbour … WHERE source_id IS NULL`.
These carry **10.7 % of the total V flux** of the sky. Masana et al. 2021 found about 20 % against
DR2, which had fewer bright stars.

Steps:

1. Convert each pixel's fluxes to magnitudes with the DR3 Vega zero points (G 25.6874, BP 25.3385,
   RP 24.7479).
2. Convert G to V and B with Table 5.9, using the pixel's flux-weighted BP−RP.
3. Use V ≈ Hp for the Hipparcos stars.
4. Rotate pixel centres from ICRS to Galactic coordinates.

Surface brightness μ = m_pixel + 2.5 log₁₀(4.351 × 10⁷ arcsec²). Unit conversions:

- **S10(V):** S10 = 10^(−0.4(μ − 27.78)). The 27.78 is Leinert's Table 2 conversion, as quoted by
  Nawar et al., [arXiv:1011.2941](https://arxiv.org/abs/1011.2941), so it is secondary.
- **In-band V radiance:** L = 143.17 W m⁻² sr⁻¹ × 10^(−0.4 μ) (Masana et al. 2021, Table 2).

The Python that turns the query output into the tables below is short (HEALPix nested pix2ang plus a
rotation matrix). It was a scratch script and is not committed. Rebuilding it takes about 30 minutes
from the steps above.

**What this map contains.** Stars only, at the top of the atmosphere, seen from Sol, with all real
extinction already applied (stars are seen through the actual dust). This is the observable the sky
query must reproduce once its stars and dust are combined. It contains **no DGL, no zodiacal light,
no airglow and no extragalactic light**.

**Caveats.**

- Gaia DR3 is incomplete in the most crowded fields (the inner bulge, |l| < 10° and |b| < 5°).
  Masana et al. 2021 used the Besançon model to estimate the light of stars too faint for Gaia
  (G > 21): it is > 3 % only near the plane and the Galactic centre. In those pixels, treat the values
  as lower limits by up to about 0.1–0.3 mag.
- Pixel means are dominated by single bright stars. Sirius is the brightest pixel at 18.0
  mag/arcsec² (l = 226°, b = −8.5°), then Canopus and Arcturus. So the robust statistics below use
  **median pixels**. For total-flux checks, mean flux is also given.
- The colour conversions carry about 0.03–0.06 mag of scatter per star. The integrated colour of a
  pixel adds a small non-linearity error, about ≤ 0.05 mag in B−V.

## 3. Results: ISL surface brightness and colour

### 3.1 Latitude profile, averaged over longitude

| abs(b) | median μ_V (mag/arcsec²) | 16–84 % range of pixels | median S10(V) | mean-flux μ_V | mean in-band V (nW m⁻² sr⁻¹) | median B−V |
|---|---|---|---|---|---|---|
| 0–2° | 22.00 | 21.51–22.46 | 205 | 21.80 | 273 | 0.99 |
| 2–5° | 21.96 | 21.41–22.48 | 212 | 21.79 | 276 | 0.99 |
| 5–10° | 22.09 | 21.62–22.61 | 188 | 21.90 | 250 | 0.95 |
| 10–15° | 22.42 | 21.98–22.80 | 139 | 22.26 | 178 | 0.88 |
| 15–20° | 22.69 | 22.30–23.04 | 108 | 22.53 | 140 | 0.85 |
| 20–30° | 23.04 | 22.64–23.35 | 79 | 22.81 | 107 | 0.83 |
| 30–40° | 23.39 | 22.98–23.71 | 57 | 23.19 | 76 | 0.82 |
| 40–50° | 23.64 | 23.17–23.97 | 45 | 23.38 | 63 | 0.80 |
| 50–60° | 23.80 | 23.32–24.15 | 39 | 23.46 | 59 | 0.78 |
| 60–70° | 23.92 | 23.37–24.28 | 35 | 23.44 | 60 | 0.79 |
| 70–80° | 24.00 | 23.49–24.39 | 32 | 23.75 | 45 | 0.78 |
| 80–90° | 24.12 | 23.47–24.47 | 29 | 23.79 | 44 | 0.78 |

- **The whole sky in starlight** adds up to an integrated V = −6.64 mag. The all-sky mean is μ_V =
  22.68 mag/arcsec², or 109 S10(V).
- **Cross-check against GAMBONS.** Masana et al. 2021, Table 4, give a year-averaged ISL at the
  zenith of 75 nW m⁻² sr⁻¹ (in-band V) for a 40° N observer. This map's mean-flux value at
  |b| = 30–40° is 76.
- **Cosecant law.** A plane-parallel disc predicts I(b)·sin|b| = constant. With mean flux the map
  gives 37.7, 40.4, 38.9, 40.3, 43.7, 49.0, 39.4 and 39.3 S10(V) for the |b| bands from 15–20° to
  80–90°. The 50–70° bump is Arcturus and other bright stars. So **I·sin|b| = 40 ± 4 S10(V)** at
  |b| > 15°. Melchior et al. 2007 apply the same law to the Pioneer 10/11 maps and find it linear up
  to 1/sin|b| ≈ 6. They also find that the all-sky Pioneer data are about 2× brighter than a
  Hipparcos-only estimate of the local stars, and attribute the difference to the local density
  minimum of Gould's Belt.
- **North–south asymmetry.** The southern Galactic hemisphere is brighter at every latitude. The
  median gap is 0.27 mag at |b| = 2–5°, 0.23 at 5–10°, 0.15 at 10–20°, 0.10 at 20–40° and 0.11 at
  40–90°. This is the signature of the Sun sitting above the midplane, which Melchior et al. 2007 also
  see in their simulations and in the DIRBE data.

### 3.2 The plane by longitude (median pixel, |b| < 5°)

| l | 0–30 | 30–60 | 60–90 | 90–120 | 120–150 | 150–180 | 180–210 | 210–240 | 240–270 | 270–300 | 300–330 | 330–360 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| μ_V | 21.94 | 22.25 | 21.82 | 22.08 | 22.51 | 22.41 | 22.15 | 21.95 | 21.88 | **21.53** | **21.56** | 21.74 |
| S10(V) | 216 | 162 | 243 | 190 | 129 | 141 | 178 | 215 | 229 | 317 | 308 | 260 |
| B−V | **1.49** | 1.29 | 0.99 | 0.99 | 1.03 | 0.93 | 0.82 | 0.78 | 0.82 | 0.92 | 1.15 | 1.29 |

What stands out:

- **The brightest stretch of the plane is Carina–Centaurus (l ≈ 270–330°), not the Galactic centre.**
  Towards the centre itself, |b| < 2° is only 22.06 mag/arcsec²: dust hides the bulge in the plane.
  The bright Sagittarius window just south of the plane (l = 0–5°, b = −5° to −2°) reaches **20.5**.
  The mean-flux ratio of the Galactic-centre half of the plane to the anticentre half
  (|l| < 30° vs 150–210°, |b| < 10°) is only **1.7**.
- **The faintest stretch of the plane is l ≈ 120–180°** (Perseus–Auriga outer disc) at 22.4–22.5.
  The darkest single pixels in the plane are the **Aquila Rift**, at 23.4–23.7 mag/arcsec² (l = 18–35°,
  b = 1–5°), as dark as the Galactic poles.
- **Colour tracks dust.** The inner Galaxy is reddened to B−V ≈ 1.3–1.5. The anticentre and the
  third quadrant (l = 180–270°) are close to the high-latitude colour of 0.78–0.82.

### 3.3 Coarse l × |b| grid (median μ_V, mag/arcsec²), for a 2-D scorecard check

| l \ abs(b) | 0–5 | 5–15 | 15–30 | 30–60 | 60–90 |
|---|---|---|---|---|---|
| 0–30 | 21.94 | 22.11 | 23.01 | 23.46 | 23.88 |
| 30–60 | 22.25 | 22.18 | 22.80 | 23.45 | 23.98 |
| 60–90 | 21.82 | 22.07 | 22.82 | 23.52 | 23.95 |
| 90–120 | 22.08 | 22.42 | 23.02 | 23.64 | 23.94 |
| 120–150 | 22.51 | 22.58 | 23.01 | 23.63 | 24.03 |
| 150–180 | 22.41 | 22.80 | 23.19 | 23.73 | 24.02 |
| 180–210 | 22.15 | 22.48 | 22.94 | 23.66 | 24.02 |
| 210–240 | 21.95 | 22.32 | 22.93 | 23.64 | 23.98 |
| 240–270 | 21.88 | 22.31 | 22.93 | 23.63 | 24.00 |
| 270–300 | 21.53 | 22.12 | 22.93 | 23.54 | 23.99 |
| 300–330 | 21.56 | 21.96 | 22.76 | 23.48 | 23.89 |
| 330–360 | 21.74 | 21.82 | 22.72 | 23.45 | 23.92 |

The same grid in median B−V:

| l \ abs(b) | 0–5 | 5–15 | 15–30 | 30–60 | 60–90 |
|---|---|---|---|---|---|
| 0–30 | 1.49 | 1.18 | 0.98 | 0.83 | 0.81 |
| 30–60 | 1.29 | 1.02 | 0.88 | 0.82 | 0.78 |
| 60–90 | 0.99 | 0.90 | 0.83 | 0.81 | 0.79 |
| 90–120 | 0.99 | 0.90 | 0.83 | 0.78 | 0.80 |
| 120–150 | 1.03 | 0.91 | 0.78 | 0.81 | 0.78 |
| 150–180 | 0.93 | 0.93 | 0.84 | 0.79 | 0.78 |
| 180–210 | 0.82 | 0.81 | 0.76 | 0.77 | 0.78 |
| 210–240 | 0.78 | 0.78 | 0.76 | 0.76 | 0.76 |
| 240–270 | 0.82 | 0.82 | 0.80 | 0.78 | 0.79 |
| 270–300 | 0.92 | 0.88 | 0.83 | 0.82 | 0.78 |
| 300–330 | 1.15 | 0.94 | 0.87 | 0.84 | 0.79 |
| 330–360 | 1.29 | 1.05 | 0.89 | 0.84 | 0.79 |

### 3.4 Light that is not in the star map

- **Diffuse galactic light (DGL).** DGL is starlight scattered by dust. Leinert et al. 1998, as
  quoted by Masana et al. 2021 §5.2, put it at **20–30 % of the total integrated light of the Milky
  Way**. Masana caps DGL/ISL at **0.35**, Toller's (1981) highest value, and models DGL from the
  SFD 100 µm map with the Kawara et al. 2017 coefficients. At the zenith, DGL is about 10 nW m⁻² sr⁻¹
  against 75 for ISL (Masana Table 4). For the sky query, total galactic light = ISL × (1.1 to 1.35),
  with the higher factor at low latitude where dust is thick.
- **Extragalactic light.** New Horizons LORRI, at heliocentric distances where zodiacal light is
  negligible, measured the cosmic optical background as **11.16 ± 1.65 nW m⁻² sr⁻¹** (λI_λ at
  0.608 µm), and **8.17 ± 1.18** of that is accounted for by galaxies (Postman et al. 2024). Masana et
  al. 2021 adopt **1.1 nW m⁻² sr⁻¹** in-band in V from Driver et al. 2016. That is about 2.5 % of the
  ISL at the pole, so it is a floor for the sky query, not a feature.
- **Zodiacal light and airglow.** These dominate the view from Earth: 95 and 165 nW m⁻² sr⁻¹ at the
  zenith, against 75 for ISL (Masana Table 4). They are not part of the Galaxy. The sky query should
  leave them out. If SM2 wants zodiacal light at 1 AU, it is a separate solar-system layer.

## 4. Dark lanes visible to the naked eye

At this map's resolution of about 1.8°, three structures are clear dips in the ISL. Their distances
come from Gaia-based cloud distance catalogues, so the sim can place them as real 3-D objects:

| Feature | Where (l, b) | Distance | Contrast in the Gaia ISL map |
|---|---|---|---|
| **Great Rift, Aquila part** (Aquila Rift / Serpens) | l ≈ 16–40°, b ≈ 0 to +17° | 160–280 pc at b = 9–17° (Zucker 2020: 163, 208, 254, 278, 280 pc). The Serpens/Aquila Rift complex near (32°, +3°) is 484 ± 24 pc (Zucker 2019) | The strip l = 20–40°, b = 0 to +5° has a median of **22.88**, against **21.93** for b = −6° to −1° just below it: **≈ 0.95 mag darker**. Its darkest pixels, 23.4–23.7, are as dark as the poles |
| **Ophiuchus / Pipe**, the dark side of the Galactic-centre bulge | l ≈ 355–10°, b ≈ +2 to +10° | Ophiuchus 139–144 pc (Zucker 2019) | l = 0–10°, b = +2 to +8° has a median of **22.04**, against **20.87** for the Sagittarius star cloud at b = −8° to −2°: **≈ 1.2 mag**. This is the north–south split of the bulge that the eye sees |
| **Coalsack** | l ≈ 300–305°, b ≈ −3 to +3° | 182–193 pc (Zucker 2020) | **21.60**, against 21.38 on the Crux/Centaurus side and 20.90 on the Carina side: 0.2–0.7 mag. The Coalsack is only about 5° across, so it is diluted at 1.8°. Expect about 1 mag at ≤ 0.5° resolution |
| Cygnus Rift (northern Great Rift), Taurus dark clouds | l ≈ 60–80°, b ≈ 0°; l ≈ 165–180°, b ≈ −20° to −10° (Taurus 141 ± 7 pc, Zucker 2019) | — | Not cleanly separable at level 5. Taurus is at 23.32, among the darkest areas at its latitude. Needs a level-7 map (about 0.46°) |

## 5. Proposed sky scorecard targets (`medium` group, or a new `sky` group)

All targets are for the view **from Sol, starlight only (ISL)**: the stars of the sky query seen
through the medium, before DGL is added. The reference is the Gaia DR3 + Hipparcos map above, with
Masana et al. 2021 as the independent cross-check. Each tolerance takes the larger of two things:
the scatter of a deterministic model about a smooth sky (the 16–84 % pixel spread is ±0.4–0.5 mag)
and the known systematics of Gaia and the colour conversions.

| # | Target | Value | Tolerance | Citation |
|---|---|---|---|---|
| S1 | Median μ_V, abs(b) < 5° | 22.0 mag/arcsec² (≈ 205 S10(V)) | ±0.3 mag | Gaia DR3 + Hipparcos (this note); Masana+2021 |
| S2 | Median μ_V, abs(b) > 80° (poles) | 24.1 mag/arcsec² (≈ 29 S10(V)) | ±0.3 mag | same |
| S3 | Plane/pole median flux ratio | 7.2 | 5–10 | same |
| S4 | Cosecant law, mean-flux I·sin abs(b), averaged over abs(b) = 15–90° | 40 S10(V) | ±25 % | same; method from Melchior+2007 |
| S5 | Latitude profile, all 12 bins of §3.1 (median μ_V) | table §3.1 | ±0.3 mag per bin, or RMS ≤ 0.25 mag | same |
| S6 | Longitude profile of the plane, 12 bins of §3.2 | table §3.2. Brightest at l = 270–330°, faintest at l = 120–180° | ±0.4 mag per bin, and the brightest and faintest 60° sectors must match | same |
| S7 | B−V at abs(b) > 60° | 0.78 | ±0.08 | same; DR3 Table 5.9 |
| S8 | B−V of the plane towards the inner Galaxy (l = 330–30°, abs(b) < 5°) minus the anticentre (l = 150–210°) | +0.5 (1.4 vs 0.88) | ±0.2 | same |
| S9 | South minus north median μ_V, abs(b) = 2–10° | −0.25 mag (south brighter) | sign must match, magnitude 0.1–0.4 | same |
| S10 | Aquila Rift dip: μ_V(l = 20–40°, b = 0 to +5°) − μ_V(l = 20–40°, b = −6 to −1°) | +0.95 mag | +0.5 to +1.5 | same; cloud distances Zucker+2019/2020 |
| S11 | Galactic-centre north–south split: μ_V(l = 0–10°, b = +2 to +8°) − μ_V(l = 350–10°, b = −8 to −2°) | +1.2 mag | +0.6 to +1.8 | same |
| S12 | Total galactic light / ISL (once DGL is modelled) | 1.25 | 1.1–1.4 (cap 1.35 per sightline) | Leinert+1998 via Masana+2021; Toller 1981 |
| S13 | Integrated V magnitude of all starlight | −6.64 | ±0.2 | same. Bright stars dominate this, so it tests the bright-star catalogue more than the smooth model |

**Which are worth it.**

- **S1, S2, S5, S6, S7, S8 and S10** are the core set. Each checks one model ingredient: disc
  normalisation and scale height (S2, S4, S5), the radial and arm structure seen through dust (S6),
  dust column and reddening (S8, S10, S11), and the Sun's height above the plane (S9).
- **S13** belongs to the star tickets, not the medium tickets.
- **S12** needs the DGL decision first. Leave it out until the sky query decides whether to model
  scattered light.

## 6. Open points and surprises

- **Leinert et al. 1998 could not be read here.** The ISL tables in it are older than Gaia, and the
  Gaia map supersedes them as a target. Someone with journal access should still check its
  latitude-averaged ISL table against §3.1. Expect agreement within about 30 % at |b| > 10°.
- **The Galactic centre is not the brightest part of the plane** (§3.2). If the sim renders the
  bulge as the brightest strip in the plane, its dust is too thin. This also affects the extinction
  tickets: the Galactic-centre extinction target has to make |b| < 2° at l = 0 fainter than Carina.
- **The darkest parts of the plane are as dark as the poles** (Aquila Rift, about 23.5–23.7). Dust
  lanes in the sky are driven by clouds closer than 500 pc. The Local Bubble, the 3-D dust and the
  "discrete clouds seeded per tile" questions need the clouds within 300 pc (Ophiuchus, Aquila,
  Coalsack, Taurus at 140–280 pc) to come out right. A smooth medium will not pass S10 or S11.
- **Bright stars carry a lot of the light.** The 18 k Hipparcos stars that Gaia lacks hold 11 % of
  the sky's V flux, and a single star sets the brightest pixel. Use pixel medians for medium checks.
- **The view from outside the Milky Way** has no Gaia reference. Melchior et al. 2007 give a
  face-on surface brightness of the solar neighbourhood of μ_V ≈ 23.1–23.4 mag/arcsec² from local
  stars, and ≈ 22.5 if the Pioneer value is extrapolated (their Table 6). That is a possible "seen
  from outside" anchor for the sky postcards and needs its own ticket.
- **Resolution.** Level 5 (1.8°) is enough for S1–S11. For the Coalsack, the Cygnus Rift and lane
  shapes, rerun the same query at level 7 (0.46°, 196 608 pixels). The archive handled level 5 in
  under 3 minutes.
