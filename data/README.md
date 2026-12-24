# Generator data

Generator data is embedded at build time. The scorecard also reads reference files offline.

| File | Used by | What it is |
|---|---|---|
| `stellar_tracks.bin.gz` | `gx_galaxy::stellar` | MIST v1.2 isochrones (Gaia EDR3 photometry; 9 metallicities × 107 ages) and Montréal white-dwarf cooling curves, packed from the prototype's CSV tables. Format: `b"GXTRACK1"`, u32 groups; per group f64 [Fe/H], f64 log age, u32 rows; per row f64 initial mass, six f32 (current mass, log Teff, log L, G, BP−RP, Ks), i8 phase. Then `b"GXCOOL01"`, u32 masses; per mass f64 mass, u32 rows; per row f64 cooling age (Gyr) and four f32 (log Teff, log L, G, BP−RP). Little-endian, gzip. |
| `mist_colours.bin.gz` | `gx_sky::photometry` | MIST v1.2 bolometric corrections at A_V = 0 (Choi et al. 2016, ApJ 823, 102; Dotter 2016, ApJS 222, 8), the same model family as the isochrones: [Fe/H] −2, −1.5, −1, −0.5, 0, +0.5 × 52 Teff (2500–100 000 K) × 26 log g (−4 to 9.5) × 13 bands (Bessell U B V R I, 2MASS J H Ks in Vega; SDSS u g r i z in AB). Format: `b"GXBC0001"`, u32 counts ([Fe/H], Teff, log g, bands), f64 Teff and log g axes, then per [Fe/H] an f64 value and f32 BCs ordered Teff, log g, band. Little-endian, gzip. Rebuild with `gx_stats prepare-colours downloads/mist` after extracting `UBVRIplus.txz` into `downloads/mist/ubv` and `SDSSugriz.txz` into `downloads/mist/sdss` from <https://mist.science/BC_tables/v1/> (SHA-256 524dc5d0…e622c4 and f2d6eb56…7d78 when fetched on 2026-12-24). |
| `cool_dwarfs.json` | `gx_galaxy::stellar` | Low-mass and brown-dwarf tracks (incl. Sonora), faint-star photometry knots, subdwarf fit. |
| `gaia_correction.json` | `gx_galaxy::stellar` | Local Gaia calibration of K/M dwarf G and BP−RP. |
| `luminosity_reference.json` | (reference) | CNS5/Kirkpatrick luminosity-function bins used by the original fits. |
| `planet_calibration.json` | `gx_system::planets` | Small-planet period weights and the giant rate, calibrated on generated hosts. |
| `published_targets.json` | `gx_stats scorecard` | Published value (null for a consistency check), accepted range and citation for scorecard rows judged against the literature rather than Python's card. A row listed here passes when it is inside its range, unless the scorecard marks it pending on later work (then it is reported but does not fail the card). |
| `debris_reference.json` | `gx_stats` | DEBRIS 100 µm photometry (Sibthorpe et al. 2018, Table A1) for the debris forward model. |
| `sol_orbits_v1.json` | `gx_system::export`, SM2 | The real Solar System (J2000 elements, 8 planets, Ceres, Pluto, Eris, 27 moons, looks). |
| `interest_reference.json` | `gx_system::interest` | Rust's interest table (`just interest`): trait counts and raw-score exceedance among 54,721 systems within 25 pc (seeds 42–51). |
| `reference/python_interest_reference.json` | `gx_stats interest` | Python's interest table, the reference Rust's trait rates are checked against. |

## Sky scorecard references (ADR 0003)

The `sky` targets are the rounded project benchmarks in
[#37](https://github.com/astraea-oss/GalaxySim/issues/37),
[#43](https://github.com/astraea-oss/GalaxySim/issues/43) and
[#55](https://github.com/astraea-oss/GalaxySim/issues/55): S1–S13 of the
study, and its latitude and longitude tables as per-bin rows. The
`outside_view` targets cite their papers directly (Fielder et al. 2021,
Licquia & Newman 2016, Melchior et al. 2007, Natale et al. 2022, Drimmel &
Spergel 2001). The
[#7 study](https://github.com/astraea-oss/GalaxySim/blob/research/sky-observables/research/sky-observables.md)
compared integrated starlight offline, transforming Gaia photometry to V
and adding unmatched Hipparcos stars. The scorecard reads the benchmarks
at runtime. No catalogue, map, pixel sums or source-derived lookup table
from that study ships with the renderer.

* **Gaia DR3** (Gaia Collaboration 2016, A&A 595 A1 and 2023, A&A 674 A1).
  Credit goes to ESA and Gaia DPAC. The ESA Gaia mission data were processed
  by the Data Processing and Analysis Consortium, funded by national
  institutions, particularly those participating in the Gaia Multilateral
  Agreement. See [release credits](https://www.cosmos.esa.int/web/gaia-users/credits)
  and the [CC BY-NC 3.0 IGO data licence](https://www.cosmos.esa.int/web/gaia-users/license).
* **Hipparcos** (ESA, new reduction by van Leeuwen 2007, A&A 474, 653).
  Credit goes to ESA. The [ESA archive terms](https://www.cosmos.esa.int/web/esdc/terms-and-conditions)
  cover both missions and require prior authorisation for commercial use
  of archive data or products. No separate commercial redistribution grant
  is assumed for the new reduction. Keep these sources offline.

## Sky bake constants

* **Band zero points** (`gx_sky::zero_flux_w_m2`): pivot wavelength, effective
  width and Vega zero point of the Generic/Bessell U B V R I, 2MASS J H Ks and
  SLOAN/SDSS u g r i z filters from the SVO Filter Profile Service (Rodrigo &
  Solano 2020, <https://svo2.cab.inta-csic.es/theory/fps/>). SDSS uses the AB
  zero point, 3631 Jy. These are a few published numbers per filter, written
  into the code.
* **Dust albedo** (`gx_sky` outside view): 35 values read from Draine's
  `kext_albedo_WD_MW_3.1_60_D03.all` (Draine 2003, ApJ 598, 1017; Weingartner &
  Draine 2001 grains, R_V = 3.1), from
  <https://www.astro.princeton.edu/~draine/dust/extcurvs/>. They are cited
  results, written into the code.
* **Downloads** for data preparation go to the git-ignored `downloads/` folder
  at the workspace root.
