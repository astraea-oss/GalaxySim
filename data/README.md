# Generator data

Generator data is embedded at build time. The scorecard also reads reference files offline.

| File | Used by | What it is |
|---|---|---|
| `stellar_tracks.bin.gz` | `gx_galaxy::stellar` | MIST v1.2 isochrones (Gaia EDR3 photometry; 9 metallicities × 107 ages) and Montréal white-dwarf cooling curves, packed from the prototype's CSV tables. Format: `b"GXTRACK1"`, u32 groups; per group f64 [Fe/H], f64 log age, u32 rows; per row f64 initial mass, six f32 (current mass, log Teff, log L, G, BP−RP, Ks), i8 phase. Then `b"GXCOOL01"`, u32 masses; per mass f64 mass, u32 rows; per row f64 cooling age (Gyr) and four f32 (log Teff, log L, G, BP−RP). Little-endian, gzip. |
| `cool_dwarfs.json` | `gx_galaxy::stellar` | Low-mass and brown-dwarf tracks (incl. Sonora), faint-star photometry knots, subdwarf fit. |
| `gaia_correction.json` | `gx_galaxy::stellar` | Local Gaia calibration of K/M dwarf G and BP−RP. |
| `luminosity_reference.json` | (reference) | CNS5/Kirkpatrick luminosity-function bins used by the original fits. |
| `planet_calibration.json` | `gx_system::planets` | Small-planet period weights and the giant rate, calibrated on generated hosts. |
| `published_targets.json` | `gx_stats scorecard` | Published value (null for a consistency check), accepted range and citation for scorecard rows judged against the literature rather than Python's card. A row listed here passes when it is inside its range, unless the scorecard marks it pending on later work (then it is reported but does not fail the card). |
| `debris_reference.json` | `gx_stats` | DEBRIS 100 µm photometry (Sibthorpe et al. 2018, Table A1) for the debris forward model. |
| `local_group_mcconnachie2012.json` | `gx_galaxy::medium` | The 101 galaxies other than the Milky Way in McConnachie 2012 (AJ 144, 4) tables 1–5: positions, distances, velocities, magnitudes, sizes, masses and metallicities. Numbers only. See below. |
| `sol_orbits_v1.json` | `gx_system::export`, SM2 | The real Solar System (J2000 elements, 8 planets, Ceres, Pluto, Eris, 27 moons, looks). |
| `interest_reference.json` | `gx_system::interest` | Rust's interest table (`just interest`): trait counts and raw-score exceedance among 54,721 systems within 25 pc (seeds 42–51). |
| `reference/python_interest_reference.json` | `gx_stats interest` | Python's interest table, the reference Rust's trait rates are checked against. |

## Sky scorecard references (ADR 0003)

The three V-band targets are the rounded project benchmarks in
[#37](https://github.com/astraea-oss/GalaxySim/issues/37) and
[#43](https://github.com/astraea-oss/GalaxySim/issues/43). The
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

## Local Group catalogue (ADR 0003)

`local_group_mcconnachie2012.json` holds the numbers of McConnachie 2012, "The observed
properties of dwarf galaxies in and around the Local Group" (AJ 144, 4), as served by VizieR
(catalogue J/AJ/144/4, table `catalog`). Only numerical facts are kept, with names and
morphological types to identify each galaxy; no comments, references or other text from the
paper. RA and Dec are converted to decimal degrees, and masses from 10⁶ M☉ to M☉.

To reproduce it, download the table as tab-separated values:

```
curl -o mcconnachie2012.tsv "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/144/4&-out.max=unlimited&-out.all"
```

Then keep the rows whose `SubG` is `MW`, `M31` or `Rest`, less "The Galaxy". Map them as follows:

| Field | Column |
|---|---|
| `name`, `type` | `Name`, `MType` |
| `ra_deg`, `dec_deg` | `RAJ2000`, `DEJ2000` |
| `l_deg`, `b_deg` | `GLON`, `GLAT` |
| `distance_kpc`, `distance_err_kpc`, `distance_lg_kpc` | `D`, `E_D`, `D(LG)` |
| `v_helio_km_s` | `HRV` |
| `v0_mag`, `abs_v_mag` | `Vmag`, `VMag` |
| `half_light_arcmin`, `half_light_pc` | `R1`, `R2` |
| `ellipticity`, `pa_deg`, `mu_v0` | `Ell`, `PA`, `muV` |
| `stellar_mass_msun`, `hi_mass_msun` | `Mass`, `M.HI` (× 10⁶) |
| `fe_h` | `[Fe/H]` |

`subgroup` is `milky_way`, `andromeda` or `rest`. Blank cells become `null`.

The parameters of the four galaxies modelled in 3D and of the Magellanic Stream are published
numbers cited in `crates/gx_galaxy/src/medium/local_group/`. They are not data files.
