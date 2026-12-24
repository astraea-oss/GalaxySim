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
| `catalogued_clouds.json` | `gx_galaxy::medium` | Catalogued clouds near Sol (ADR 0002): our own segmentation of Edenhofer et al. 2024, written by `gx_stats reduce-clouds`. See [Catalogued clouds](#catalogued-clouds-adr-0002-adr-0003) below. |
| `local_group_mcconnachie2012.json` | `gx_galaxy::medium` | The 101 galaxies other than the Milky Way in McConnachie 2012 (AJ 144, 4) tables 1–5: positions, distances, velocities, magnitudes, sizes, masses and metallicities. Numbers only. See below. |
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

## Magnetic field, cosmic rays and bubbles (#53, ADR 0003)

Nothing is bundled: every number is a published constant written into the code with its citation.

* **UF23 coherent field** (Unger & Farrar 2024, ApJ 970, 95; arXiv:2311.12120): the eight
  variants' parameters and field functions are ported from the reference C++ implementation
  ([github.com/MichaelUnger/GalacticMagneticFieldUF23](https://github.com/MichaelUnger/GalacticMagneticFieldUF23); Zenodo doi:10.5281/zenodo.10627090, CC BY 4.0),
  under its **BSD-2-Clause** licence, whose notice `gx_galaxy/src/medium/field.rs` reproduces. The
  tests compare the port with the reference code's own test values (`Test/testUF23Field.cxx`) at
  1e-6. UF26's random-field parameters (Unger & Farrar 2026, arXiv:2608.21293) are quoted from the
  paper.
* **Local cosmic-ray spectra**: the closed-form fits of Bisschoff, Potgieter & Aslam 2019 with the
  AMS-02 and DAMPE breaks, all quoted from the papers (`cosmic_rays.rs`).
* **Cosmic-ray density and index per Galactocentric ring** (Yang, Aharonian & Evoli 2016, PRD 93,
  123007; arXiv:1602.04710 v1, Figs. 6 and 7): digitised from the figures' gnuplot sources. To
  reproduce: download the e-print `https://arxiv.org/e-print/1602.04710v1` into the git-ignored
  `downloads/yang2016/` folder and unpack it; `emiss_ring.eps` (Fig. 7, emissivity above 1 GeV) and
  `index_ring.eps` (Fig. 6, photon index above 2 GeV) draw each point and error bar as PostScript
  moves in plot coordinates; map them to data values with the tick marks the same files draw (the
  emissivity axis is logarithmic). The points at the ring midpoints 1.5, 3, 5, 7, 10 and 18.5 kpc
  are emissivities 4.33, 4.01, 6.33, 2.90, 2.30 and 1.27 ×10⁻²⁷ ph s⁻¹ sr⁻¹ H⁻¹ (error bars 0.033,
  0.032, 0.022, 0.030, 0.040 and 0.030 dex) and indices 2.538, 2.458, 2.460, 2.507, 2.601 and 2.806
  (±0.05; ±0.11 for the first). Only these numbers are used: as `published_targets.json` rows and
  to fit the radial floor and the proton tilt (`cosmic_rays.rs`).
* **Bubbles**: Predehl et al. 2020, Miller & Bregman 2016 and Ackermann et al. 2014, quoted
  (`bubbles.rs`).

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
