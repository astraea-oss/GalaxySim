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
| `catalogued_clouds.json` | `gx_galaxy::medium` | Catalogued clouds near Sol (ADR 0002): our own segmentation of Edenhofer et al. 2024, written by `gx_stats reduce-clouds`. See [Catalogued clouds](#catalogued-clouds-adr-0002-adr-0003) below. |
| `catalogued_remnants.json` | `gx_galaxy::medium` | Catalogued supernova remnants (ADR 0002): Green's catalogue with Ranasinghe & Leahy distances, written by `gx_stats reduce-remnants`. See [Catalogued supernova remnants](#catalogued-supernova-remnants-adr-0002-adr-0003) below. |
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

## Catalogued clouds (ADR 0002, ADR 0003)

`catalogued_clouds.json` lists the clouds within 1.25 kpc of Sol (1,340 rows, 68 kB). Each row
gives the catalogue, the heliocentric Galactic Cartesian centroid (pc), the hydrogen mass and
projected radius of the whole cloud, and the mass and radius of its molecular core. The rest of the
mass is the cloud's atomic envelope. The file's metadata records the segmentation thresholds, the
footprint and the conversions.

* **Source:** Edenhofer, G. et al. 2024, A&A 685, A82, "A parsec-scale Galactic 3D dust map out to
  1.25 kpc from the Sun". Data: Zenodo [doi:10.5281/zenodo.10658339](https://doi.org/10.5281/zenodo.10658339)
  (v1.0.2), file `mean_and_std_healpix.fits` (3,252,715,200 bytes, md5
  `10c823a5fcf81b47b6e15530bcdf54dc`; HEALPix N_side 256 NESTED × 516 distance shells, 68.6–1248 pc).
  Licence **CC BY 4.0**: the table is a reduced derivative of that map, and the citation above is
  its attribution. Only the table is committed. The map itself is never bundled.
* **Reproduce:** `cargo run --offline --release -p gx_stats -- reduce-clouds` (about a minute on 12
  threads and 8 GB of memory). The command downloads the file with `curl` into the git-ignored
  `downloads/edenhofer2024/` folder if it is missing, checks its size, and rewrites the table. The
  output is deterministic. The command is run by hand and never in CI. `--explore` also prints the
  excess-density histogram. `--boundary`, `--sigma-min` and `--molecular-av` override the thresholds
  for exploration only. `GX_SEGMENT_DEBUG=1` lists the largest trunks.
* **Conversion:** A_V = 2.8 × the map's E (Zhang, Green & Rix 2023 units; Edenhofer et al. 2024) and
  E(B−V) = A_V / 3.1. Hydrogen comes from the medium's own N_H/E(B−V) of fully depleted gas
  (`medium::cloud_hydrogen_per_reddening`, 5.1×10²¹ cm⁻² mag⁻¹ at R₀), so the medium gives the map's
  reddening back. Each voxel keeps only the dust **in excess of the model's smooth atomic layers**
  (`Medium::smooth_reddening_per_pc`, galaxy seed 42), so catalogued and smooth dust together
  reproduce the map instead of double counting it. **Re-run the reduction whenever the smooth atomic
  layers or the dust-to-gas scale change.**
* **Segmentation:** voxels whose excess hydrogen density is at least 5 cm⁻³ form connected trunks.
  Each trunk is split, dendrogram fashion, at densities ×2, ×4, … (8 levels) wherever two or more
  sub-regions are detected clouds on their own. The remaining voxels go to the nearest sub-region.
  A cloud is **detected** when its solid angle Ω ≥ Ω_min = 4 pixels (0.2098 deg², about four
  beams of the map's 14′) and its mean surface density Σ ≥ Σ_min = 2 M☉ pc⁻² (hydrogen; the measured
  Σ of clouds in the smoothed map is 1–10). The completeness limit is therefore
  **M_min(d) = Σ_min Ω_min d² = 1.278×10⁻⁴ (d/pc)² M☉** across the footprint (all sky, 68.6–1248 pc),
  and infinite outside it. Seeded molecular clouds are drawn only below M_min there.
* **Molecular core and atomic envelope (ADR 0001):** the gas behind more than A_V = 0.5 of the map's
  extinction through the cloud's whole complex is molecular. That is the column at which atomic gas
  saturates, Σ_HI ≈ 9 M☉ pc⁻² with helium (Bigiel et al. 2008), at the model's N_H/E(B−V). At
  A_V = 1 the map's smoothed columns would leave Taurus 11% molecular against more than half from
  CO. The core's radius comes from the solid angle of its molecular sight lines. The rest of the
  mass is cold atomic gas in the envelope.
* **Checks:** total masses match dust-based masses of named clouds. For example, Orion A has
  5.4×10⁴ M☉ against Lombardi et al. 2011's 7.5×10⁴ M☉ with helium (5.5×10⁴ hydrogen). The map's
  columns are smoothed, so molecular masses are low: 6.5×10⁵ M☉ inside 1.25 kpc. Chen et al. 2020
  and Planck are offline cross-checks only (no stated commercial licence, or CC BY-NC); neither is
  bundled.
* **Bayestar19** (Green et al. 2019, CC0, doi:10.7910/DVN/2EJ9TX) is to add 1.25–3 kpc at
  dec > −30°. That footprint is a per-pixel distance reach, and the medium already reads it. It is
  not reduced yet.

## Catalogued supernova remnants (ADR 0002, ADR 0003)

`catalogued_remnants.json` lists the 189 remnants of Green's catalogue that have a distance
(16 kB): name, Galactic l and b, distance (pc), major and minor angular diameters (arcmin),
morphology, 1 GHz flux density (Jy), spectral index, supernova type and age where measured, and
other names. Its metadata records the sources, the epoch (2024.0) and the completeness thresholds.

* **Sources:** Green, D. A. 2025, J. Astrophys. Astron. 46, 14, catalogue of Galactic supernova
  remnants, October 2024 version: `https://www.mrao.cam.ac.uk/surveys/snrs/snrs.data.html`
  (31,994 bytes, 310 remnants). Distances: Ranasinghe & Leahy 2022, ApJ 940, 63, Table 1 of the
  LaTeX source of arXiv:2209.04570v2 (revised distance where given, else the literature distance;
  bounds are skipped). Types and ages: Ranasinghe & Leahy 2020, Tables 1 and 2 of arXiv:2003.08998v4,
  plus the six historical remnants (G1.9+0.3, Kepler, Cas A, Tycho, the Crab, SN 1006) whose dates
  are hard-coded in the reducer with their references. The Crab's distance is Trimble 1973's 2.0
  kpc, replacing the Gaia outlier of 3.37 kpc. Licence: **numbers only** (ADR 0003): positions,
  sizes, fluxes, distances, types and ages taken as facts from the cited publications.
* **Reproduce:** `cargo run --offline --release -p gx_stats -- reduce-remnants`. The command
  downloads the three files with `curl` into the git-ignored `downloads/green2024/`,
  `downloads/ranasinghe2022/` and `downloads/ranasinghe2020/` folders if missing, unpacks the arXiv
  sources with `tar`, joins the tables on 0.1° Galactic coordinates and rewrites the table. Run by
  hand, never in CI.
* **Completeness:** Green 2015 (MNRAS 454, 1517) finds the catalogue complete above a 1 GHz surface
  brightness Σ of ~10⁻²⁰ W m⁻² Hz⁻¹ sr⁻¹, with remnants under ~4′ under-represented; Ranasinghe &
  Leahy 2022 take selection effects to vanish within ~1 kpc. 66 of Green's 310 remnants are above
  the Σ limit, 56 of them at least 4′ across. In the medium a derived remnant is **replaced** (left
  out, and listed by `Medium::replaced_remnants`) when it is above the Σ limit and either within
  1 kpc of Sol or at least 4′ across. Every catalogued remnant is in the medium; the fainter ones
  beyond 1 kpc (outside completeness) sit beside derived remnants, a ~3% excess.

