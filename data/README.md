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
| `cloud_star_formation.json` | `gx_galaxy::medium` | Published star formation rates of 19 nearby cloud regions (Lada et al. 2010, Evans et al. 2014). See [Star formation in catalogued clouds](#star-formation-in-catalogued-clouds) below. |
| `catalogued_remnants.json` | `gx_galaxy::medium` | Catalogued supernova remnants (ADR 0002): Green's catalogue with Ranasinghe & Leahy distances, written by `gx_stats reduce-remnants`. See [Catalogued supernova remnants](#catalogued-supernova-remnants-adr-0002-adr-0003) below. |
| `local_group_mcconnachie2012.json` | `gx_galaxy::medium` | The 101 galaxies other than the Milky Way in McConnachie 2012 (AJ 144, 4) tables 1–5: positions, distances, velocities, magnitudes, sizes, masses and metallicities. Numbers only. See below. |
| `local_bubble.json` | `gx_galaxy::medium`, `gx_stats scorecard` | The Local Bubble's shell per N_side 32 direction (inner, peak and outer edges; excess hydrogen column), written by `gx_stats reduce-bubble`. See [Local Bubble](#local-bubble-adr-0002-adr-0003) below. |
| `local_clouds.json` | `gx_galaxy::medium`, `gx_stats scorecard` | The Local Interstellar Cloud and its neighbours, Bok globules and Loop I, written by `gx_stats reduce-local`. See [Local clouds](#local-clouds-adr-0002-adr-0003) below. |
| `nebular_lines.json` | `gx_sky` (visual only) | Ionisation and shock grids behind the sky's nebular lines (#58): our own Cloudy c25.00 output, written by `gx_stats reduce-nebular`. See [Nebular lines](#nebular-lines-adr-0003) below. |
| `hot_plasma.json` | `gx_sky::xray` (visual only) | X-ray emission of hot gas, stars and the extragalactic background behind 29 hydrogen columns, in four bands and three ROSAT count rates (#59): our own Cloudy c25.00 output, written by `gx_stats reduce-plasma`. See [X-ray and ultraviolet sky](#x-ray-and-ultraviolet-sky-59-adr-0003) below. |
| `mist_ultraviolet.bin.gz` | `gx_sky::photometry` (visual only) | MIST v1.2 bolometric corrections in GALEX FUV and NUV (AB, A_V = 0) on the grid and in the format of `mist_colours.bin.gz`, with 2 bands. Written by `gx_stats prepare-ultraviolet`; see the same section. |
| `dust_emission.json` | `gx_sky::dust`, `gx_stats scorecard` | Infrared emission per hydrogen atom of Milky Way dust in 10 bands (3.3–500 µm) against starlight intensity U = 0.01–1000, for diffuse and dense gas, written by `gx_stats prepare-dust-emission` from our own grain physics. See [Dust emission](#dust-emission-56-adr-0003) below. |
| `sol_orbits_v1.json` | `gx_system::export`, SM2 | The real Solar System (J2000 elements, 8 planets, Ceres, Pluto, Eris, 27 moons, looks). |
| `interest_reference.json` | `gx_system::interest` | Rust's interest table (`just interest`): trait counts and raw-score exceedance among 54,721 systems within 25 pc (seeds 42–51). |
| `reference/python_interest_reference.json` | `gx_stats interest` | Python's interest table, the reference Rust's trait rates are checked against. |

## Licences still to be settled (ADR 0003)

**Redistribution of the MIST tables is not clearly allowed. The owner must settle it before a
release ships them:** ask the MIST team, or replace the tables. This covers three bundled files:
`stellar_tracks.bin.gz` (its isochrones), `mist_colours.bin.gz` and `mist_ultraviolet.bin.gz`.

* **MIST:** checked 25 December 2026 at <https://mist.science/> (home, references and model grids
  pages). Every page is marked "© MIST. All rights reserved". None states a licence or grants
  redistribution, of the files or of tables made from them. They ask users to cite Dotter 2016,
  Choi et al. 2016, Dotter 2026 and Bauer et al. 2025.
* **Draine's dust tables:** checked 25 December 2026 at
  <https://www.astro.princeton.edu/~draine/dust/dust.html>, `dustmix.html` and `scat.html`. They
  state no licence or terms, only which papers to cite. No file of Draine's is bundled, but the 35
  albedo and ⟨cos θ⟩ values in `gx_sky::outside` are copied from one, and `dust_emission.json` is
  computed from two others (see Dust emission). A few dozen published numbers are likely less of a
  problem than MIST's grids; the owner should confirm that too.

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

The `other_galaxies` targets cite their papers directly: RC3 (de Vaucouleurs et al.
1991) for the big four's V_T, (B−V)_T and D25; McConnachie 2012 for the dwarfs;
Brüns et al. 2005 and Fox et al. 2014 for the Magellanic Stream; and Driver et
al. 2016 (ApJ 827, 108) for the galaxy counts (Table 3, its machine-readable
compilation, `apjaa28a0_table3.tar.gz` on the article page) and the integrated
galaxy light (Table 2). `gx_sky` seeds its background galaxies from a 18-node
r-band count curve and colours them with the Table 2 spectrum; both are a
handful of published numbers in `crates/gx_sky/src/galaxies.rs`, not a
redistributed table.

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
  layers or the gas-to-dust ratio change.**
* **Segmentation:** voxels whose excess hydrogen density is at least 5 cm⁻³ form connected trunks.
  Each trunk is split, dendrogram fashion, at densities ×2, ×4, … (8 levels) wherever two or more
  sub-regions are detected clouds on their own. The remaining voxels go to the nearest sub-region.
  A cloud is **detected** when its solid angle Ω ≥ Ω_min = 4 pixels (0.2098 deg², about four
  beams of the map's 14′) and its mean surface density Σ ≥ Σ_min = 2 M☉ pc⁻² (hydrogen; the measured
  Σ of clouds in the smoothed map is 1–10). The completeness limit is therefore
  **M_min(d) = Σ_min Ω_min d² = 1.278×10⁻⁴ (d/pc)² M☉** across the footprint (all sky, 68.6–1248 pc),
  and infinite outside it. Seeded molecular clouds are drawn only below M_min there.
* **Molecular core and atomic envelope (ADR 0001):** the gas on sight lines with more than A_V = 0.5
  of the map's extinction through the cloud's whole complex is molecular. That is the column at which
  atomic gas saturates, Σ_HI ≈ 9 M☉ pc⁻² with helium (Bigiel et al. 2008), at the model's
  N_H/E(B−V). The atomic gas that shields such a sight line is already in the smooth layers, which
  were subtracted from the map, so it isn't subtracted again. The core's radius comes from the solid angle of its molecular sight lines. The rest of the
  mass is cold atomic gas in the envelope.
* **Checks:** total masses match dust-based masses of named clouds. For example, Orion A has
  5.4×10⁴ M☉ against Lombardi et al. 2011's 7.5×10⁴ M☉ with helium (5.5×10⁴ hydrogen). The
  molecular cores hold 1.42×10⁶ M☉ of hydrogen inside 1.25 kpc. Within 1 kpc of Sol that is
  0.33 M☉ pc⁻² (0.58 with the envelopes), against 0.68 from CO in the same area (Dame et al. 1987,
  at X = 2×10²⁰) and about 1.25 on the solar circle on average: the Sun's surroundings really are poor
  in molecular gas. Summed over six nearby clouds (Orion A and B, California, Perseus, Taurus,
  Ophiuchus) the cores have 0.56 of Lada et al. 2010's extinction masses, and the clouds 0.66. The
  map is made from stars seen through the clouds, so it likely misses their densest parts. Chen et al. 2020
  and Planck are offline cross-checks only (no stated commercial licence, or CC BY-NC); neither is
  bundled.
* **Bayestar19** (Green et al. 2019, CC0, doi:10.7910/DVN/2EJ9TX) is to add 1.25–3 kpc at
  dec > −30° (ADR 0002), and **is not reduced yet**: beyond 1.25 kpc every cloud is seeded. Harvard
  Dataverse, its only home, was unavailable on 24 and 25 December 2026 (each request redirects to a
  status page that answers 403). The footprint is a per-pixel distance reach, which the medium
  already reads, so the reduction needs only the map.

## Local Bubble (ADR 0002, ADR 0003)

`local_bubble.json` gives the Local Bubble's shell along each NESTED HEALPix N_side 32 direction from
the Sun (12,288 rows, 434 kB): the median inner edge, peak and outer edge (pc) over the direction's
64 N_side 256 sight lines, and their mean hydrogen column (cm⁻²) of the shell's dust in excess of the
model's smooth layers and the catalogued clouds. The medium empties its smooth layers inside the
inner edge (and inside Loop I beyond it) and lays that column between the edges as cold atomic gas.

* **Source:** the Edenhofer et al. 2024 map, the same file as [Catalogued clouds](#catalogued-clouds-adr-0002-adr-0003)
  (Zenodo doi:10.5281/zenodo.10658339, `mean_and_std_healpix.fits`, md5
  `10c823a5fcf81b47b6e15530bcdf54dc`). Licence **CC BY 4.0**; the table is a reduced derivative.
* **Method:** O'Neill, T. J. et al. 2024, ApJ 973, 136, "The Local Bubble is a Local Chimney"
  (arXiv:2403.04961), §2.2, re-implemented: differential extinction A′ (map units per pc) sampled
  at 1 pc from 69 to 650 pc, smoothed with a Gaussian of σ = 7 pc (ends reflected); the shell is the
  first peak with prominence ≥ 2.04×10⁻⁶; the edges are where A′ falls to the peak minus half its
  prominence on either side (the outer edge stops at the minimum before the next significant peak
  if one lies closer). The excess column sums the map's excess hydrogen density (the conversion of
  [Catalogued clouds](#catalogued-clouds-adr-0002-adr-0003)) between the edges, less each
  catalogued cloud's chord, clamped at zero.
* **Why not O'Neill's own tables:** their `MeanDraws` tables are **CC0** on Harvard Dataverse
  (doi:10.7910/DVN/INB1RB), and #49 asked for them, but the Dataverse answered every scripted
  download (curl, the native API, the access URLs) with HTTP 403 and a bot challenge on 2026-12-24.
  The re-implementation reproduces their published summary: median inner, peak and outer edges 150.5,
  169 and 191 pc (theirs 150, 170 and 191), thickness 35.3 pc (35), and 6.01×10⁵ M☉ in their mass
  convention (n = 1653 A′, ×1.37; theirs (6.0 ± 0.7)×10⁵). Swap in `MeanDraws` when it can be
  downloaded; it also carries each edge's σ over 12 map draws.
* **Reproduce:** `cargo run --offline --release -p gx_stats -- reduce-bubble` (about 45 s on 12
  threads and 8 GB of memory). It reads the map from `downloads/edenhofer2024/` (downloading it with
  `curl` if missing) and `catalogued_clouds.json`, and rewrites the table deterministically. Run by
  hand, never in CI. **Re-run it after `reduce-clouds`, and whenever the smooth layers or the
  gas-to-dust ratio change.**

## Star formation in catalogued clouds

`cloud_star_formation.json` gives the star formation rates of the nearby clouds whose young stars have
been counted, transcribed by hand from two papers' tables (numbers only):

* **Lada, C. J., Lombardi, M. & Alves, J. F. 2010, ApJ 724, 687** (arXiv:1009.2985), Table 2: Orion A
  and B, California, Perseus, Taurus, Ophiuchus, Corona Australis, the Pipe, and Lupus 1, 3 and 4.
* **Evans, N. J., Heiderman, A. & Vutisalchavakul, N. 2014, ApJ 782, 114** (arXiv:1401.3287), Table 1,
  for clouds not in the first: Aquila with Serpens (one cloud in the dust map), Chamaeleon I–III, Musca,
  IC 5146, Lupus 5 and 6 (joined to Lupus 3), and the sums of Ophiuchus North 1–6 and Cepheus 1–4.

Both take the number of young stellar objects × 0.5 M☉ / 2 Myr, so the rates do not depend on distance;
Evans et al. put them within a factor of about 2. Each row also has a box of Galactic longitude, latitude
and distance, drawn by us around the region's clouds in `catalogued_clouds.json`. The medium shares a
region's rate among the catalogued clouds centred in its box, by molecular mass; a longitude past 360°
continues from 0°. Every other cloud's rate is seeded.

## Local clouds (ADR 0002, ADR 0003)

`local_clouds.json` holds the smallest catalogued structures near Sol. Positions are heliocentric
Galactic Cartesian (pc); masses are hydrogen only.

* **Warm clouds:** Linsky, J. L., Redfield, S., Ryder, D. & Chasan-Taber, A. 2022, AJ,
  "Inhomogeneity within Local Interstellar Clouds", doi:10.3847/1538-3881/ac816b, arXiv:2204.02428,
  **CC BY 4.0**, Table 6: the neutral hydrogen column toward 37 stars within 10 pc and the clouds in
  front of each. At their mean n(H I) = 0.10 cm⁻³ the LIC is the sphere holding the Sun whose chords
  best match the LIC path lengths (Nelder–Mead; a sight line without the LIC asks for a chord of
  zero), and each neighbour is a sphere about its paths, which start where the LIC ends (radius
  capped so the Sun stays outside). AD Leo (log N = 18.47 at 5 pc, by far the densest path) is left
  out of the fit. The 2008 and 2019 tables (no stated licence) are not used. The file also lists the
  37 sight lines, which the scorecard checks the medium's columns against.
* **Bok globules:** Launhardt, R. et al. 2010, ApJS 188, 139, "Looking into the hearts of Bok
  globules", arXiv:1004.0869 (arXiv licence), Table 2: positions (B1950, converted to Galactic with
  the IAU 1958 pole) and distances from the references there, 32 globules (Clemens & Barvainis 1988
  numbering). Only these numbers are used. Each takes Table 1's typical mass (16 M☉ of gas, 11.8 M☉
  hydrogen) and size (0.45 pc across), and joins the catalogued molecular clouds. VizieR's copy of
  Clemens & Barvainis 1988 could not be reached; their catalogue has no distances in any case.
* **Loop I:** the North Polar Spur's shell as a Sco–Cen superbubble: centre (l, b) = (329°, 17.5°),
  angular radius 58°, rim 125 pc away, so 236 pc to the centre and a radius of 200 pc, with the
  inner 80% emptied. The centre and radius are the radio loop's (Berkhuijsen, Haslam & Salter 1971,
  A&A 14, 252); the rim's distance is between Panopoulou et al. 2021's starlight-polarisation
  distances (doi:10.3847/1538-4357/ac273f) and inside Das et al. 2020's 140 pc
  (doi:10.1093/mnras/staa2702). The file records the far-edge debate (a Galactic-centre
  reading tied to the eROSITA and Fermi bubbles, Predehl et al. 2020).
* **Reproduce:** `cargo run --offline --release -p gx_stats -- reduce-local`. It fetches the arXiv
  sources of both papers with `curl` into the git-ignored `downloads/linsky2022/` and
  `downloads/launhardt2010/` folders if they are missing, parses the tables, and rewrites the file
  deterministically. Run by hand, never in CI.

## Sky bake constants

* **Band zero points** (`gx_sky::zero_flux_w_m2`): pivot wavelength, effective
  width and Vega zero point of the Generic/Bessell U B V R I, 2MASS J H Ks and
  SLOAN/SDSS u g r i z filters from the SVO Filter Profile Service (Rodrigo &
  Solano 2020, <https://svo2.cab.inta-csic.es/theory/fps/>). SDSS uses the AB
  zero point, 3631 Jy. These are a few published numbers per filter, written
  into the code.
* **Dust albedo and scattering asymmetry** (`gx_sky` outside view and scattered
  starlight): the albedo and ⟨cos θ⟩ columns at 35 wavelengths from 0.093 to
  5.6 µm, read from Draine's `kext_albedo_WD_MW_3.1_60_D03.all` (Draine 2003,
  ApJ 598, 1017; Weingartner & Draine 2001 grains, R_V = 3.1), from
  <https://www.astro.princeton.edu/~draine/dust/extcurvs/>. They are cited
  results, written into the code.
* **Downloads** for data preparation go to the git-ignored `downloads/` folder
  at the workspace root.

## Dust emission (#56, ADR 0003)

`dust_emission.json` is Galaxy Sim's own computed output: nothing in it is copied from a table. The
generator (`crates/gx_stats/src/dust_emission.rs`) rebuilds the Draine & Li 2007 (ApJ 657, 810)
Milky Way model MW3.1_60 from the published recipes and computes each grain's temperature
distribution in the starlight:

* **Grains**: Weingartner & Draine 2001 (ApJ 548, 296) size distribution for R_V = 3.1, b_C = 6.0
  ppm, case A, × 0.92 as DL07 renormalise it, with DL07's two log-normal PAH populations; 120 sizes
  from 3.5 Å to 3 µm.
* **Optics**: Draine's silicate and graphite absorption efficiencies, `suvSil_81.gz` and
  `Gra_81.gz` from <https://www.astro.princeton.edu/~draine/dust/diel/> (Draine 2003; Laor &
  Draine 1993; Weingartner & Draine 2001), with Li & Draine 2001's far-infrared silicate change. PAH
  cross-sections are Li & Draine 2001 eqs. 5–11 with DL07 Table 1's features. The ionised PAH share
  rises smoothly from 0.25 to 0.6 with size, a stand-in for Li & Draine 2001 Fig. 7.
* **Heating**: the Mathis, Mezger & Panagia 1983 solar-neighbourhood starlight (U = 1) plus the
  CMB; the temperature distribution uses Guhathakurta & Draine 1989's method with continuous
  cooling, and Draine & Li 2001's heat capacities. A grain whose equilibrium energy exceeds ten
  Lyman-limit photons is taken at its equilibrium temperature.
* **Dense gas**: grains of 100 Å and larger emit 1.75 times more efficiently in the far infrared
  (ramped in log λ from 20 to 100 µm), the middle of the 1.5–2 times dense gas needs (Planck Collaboration 2014 XI, Table 4,
  finds the dust opacity per H rising from diffuse into denser gas). They absorb the same power.

To reproduce, run `cargo run --release -p gx_stats -- prepare-dust-emission` (about a minute). It
downloads the two files into the git-ignored `downloads/draine/` folder if they are missing and
stops unless their SHA-256 matches (fbd1d6f1aad4c945f0ef3437cf0da39a99f1b00f105652a4e687bc03c2bf67c8
and da056be01a700e2f85ed526624ec32eca38965f1133d357e1c0aee3ac638c9d0, fetched 2026-12). It prints
DL07 Table 4's band emission at U = 1 for comparison: IRAC 8 µm × 0.99, MIPS 24 µm × 0.89, MIPS
70 µm × 0.75 and MIPS 160 µm × 1.04. Power per H at U = 1 is 4.38 × 10⁻³¹ W, and the 100 µm
emission per H is 0.58 MJy sr⁻¹ per 10²⁰ cm⁻² (DIRBE: 0.61).

Draine's files are not bundled. They carry no licence, and only the numbers our own code computes
from them are kept. Cite Draine & Li 2007, Weingartner & Draine 2001, Li & Draine 2001 and
Draine 2003 for the model and its optics.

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

## Inner-plane extinction and CO-dark gas (ADR 0010)

* **Extinction to 3 kpc:** Marshall et al. 2006 (A&A 453, 635), their table 1 from VizieR
  (J/A+A/453/635). Nothing is bundled but the medians of six sectors in `published_targets.json`.
  To reproduce: read every sight line with |b| < 2.5° at 3 kpc, by straight lines between its
  distance bins, and take the median of each 30° sector.
* **CO-dark gas:** Pineda et al. 2013 (A&A 554, A103), surface density read off their Fig. 21 and
  mass from Table 2, quoted.

## Radio and γ-ray surveys (#60, ADR 0003)

Nothing is bundled. The `non_visible_bands` rows in `published_targets.json` are region means of
five all-sky maps (regions in `gx_stats/src/non_visible.rs`, `PROFILES`). The maps stay in the
git-ignored `downloads/radio/` folder. To reproduce, run `cargo run --release -p gx_stats --
reduce-radio`. It downloads any missing file, checks its size, averages each region over HEALPix
pixel centres (it asserts that over 99% of a region's pixels are covered) and prints the rows as
JSON with their citations.

| File | Source | Size (bytes) |
|---|---|---|
| `NHI_HPX.fits` | HI4PI Collaboration 2016, A&A 594, A116, N_HI optically thin, via [LAMBDA](https://lambda.gsfc.nasa.gov/data/foregrounds/HI4PI/NHI_HPX.fits) | 603,993,600 |
| `lambda_wco_dht2001.fits` | Dame, Hartmann & Thaddeus 2001, ApJ 547, 792, W_CO, via [LAMBDA](https://lambda.gsfc.nasa.gov/data/foregrounds/dame_CO/lambda_wco_dht2001.fits) | 25,174,080 |
| `haslam408_dsds_Remazeilles2014.fits` | Haslam et al. 1982, reprocessed by Remazeilles et al. 2015, MNRAS 451, 4311, via [LAMBDA](https://lambda.gsfc.nasa.gov/data/foregrounds/haslam_2014/haslam408_dsds_Remazeilles2014.fits) | 12,594,240 |
| `wmap_band_iqumap_r9_9yr_K_v5.fits` | Bennett et al. 2013, ApJS 208, 20, WMAP 9-year K band, via [LAMBDA](https://lambda.gsfc.nasa.gov/data/map/dr5/skymaps/9yr/raw/wmap_band_iqumap_r9_9yr_K_v5.fits) | 100,676,160 |
| `gll_iem_v07.fits` | Fermi-LAT Galactic interstellar emission model for 4FGL, via the [Fermi SSC](https://fermi.gsfc.nasa.gov/ssc/data/analysis/software/aux/4fgl/gll_iem_v07.fits) | 464,817,600 |

* **Licences.** LAMBDA and the Fermi Science Support Center are NASA archives that release their
  products to the public. HI4PI is also published through CDS (J/A+A/594/A116) and should be
  credited to the HI4PI Collaboration. Only the derived region means are kept, with citations.
* **Haslam.** The 408 MHz map's gain is good to better than 10% and its zero level to ±3 K
  (Remazeilles et al. 2015, §2.1). The rows are therefore differences from the polar caps,
  |b| > 80°, which removes the offset. The ±25–30% tolerances cover the gain. WMAP's rows are
  measured from the caps for the same reason, and its thermodynamic temperatures are converted to
  Rayleigh–Jeans at 22.8 GHz (× 0.9867).
* **Fermi.** The emission model is the LAT team's fit to the diffuse emission without point
  sources. The rows integrate E² dN/dE in ln E, weighted by cos b. The bubble rows quote Ackermann
  et al. 2014, ApJ 793, 64 (Table 2 and the abstract) and Su, Slatyer & Finkbeiner 2010.
* **Shock-line table (licence check for the remnant lines).** The MAPPINGS III shock library
  (Allen et al. 2008, ApJS 178, 20) and the 3MdB/3MdBs databases (Morisset et al. 2015;
  Alarie & Morisset 2019) state no licence, so neither can be bundled or used to derive a shipped
  table. The MAPPINGS V code is CC BY-SA 4.0 (github.com/mapping-code). The path for the
  remnants' shock lines (#52's remnants are in the radio continuum already) is to run it offline
  and ship our own table, with attribution and the same licence for the table. #58 instead computes
  the table with Cloudy (zlib licence), which carries no such condition: see Nebular lines.
* **Shapes quoted in code.** Casandjian 2015 (ApJ 806, 240, Table 1) gives the local γ-ray
  emissivity shape, scaled to Abdo et al. 2009's 1.63×10⁻²⁶ ph s⁻¹ sr⁻¹ H⁻¹ above 100 MeV.
  Blumenthal & Gould 1970 give the bremsstrahlung and inverse-Compton kernels; Draine 2011 eq. 10.9
  gives the free-free Gaunt factor. These are quoted as numbers and formulas.

## X-ray and ultraviolet sky (#59, ADR 0003)

Only `gx_sky` and the scorecard read these; nothing canonical depends on them (ADR 0005, ADR 0007).

### Hot-plasma table

`hot_plasma.json` (190 kB) is our own computed output. Run `cargo run --release -p gx_stats --
reduce-plasma` (3 minutes on 12 threads; each Cloudy run is kept in `downloads/cloudy/plasma/`).

* **Code:** Cloudy c25.00, downloaded and built as for the [nebular lines](#nebular-lines-adr-0003).
  Cloudy is under the **zlib licence**, which places no conditions on its output; the file credits it
  as its authors ask. AtomDB/APEC, the usual source, is not used and its licence was not checked.
* **Grid:** collisional ionisation equilibrium (`coronal equilibrium`), log T 5.0 to 8.5 in steps of
  0.1, metallicity 0.3 and 1 solar, per n_H².
* **Absorption:** Morrison & McCammon 1983 (ApJ 270, 119) cross-sections, for no gas in front and
  28 columns of 10¹⁹ to 10²⁴·⁴ cm⁻². They assume solar abundances whatever the column.
* **Bands:** 0.11–0.284, 0.44–1.21, 0.73–2.05 and 2–10 keV, and ROSAT's R1+R2, R4+R5 and R6+R7
  count rates through the PSPC-C on-axis response
  [`pspcc_gain1_256.rsp`](https://heasarc.gsfc.nasa.gov/FTP/caldb/data/rosat/pspc/cpf/matrices/pspcc_gain1_256.rsp)
  (NASA HEASARC CALDB, 748,800 bytes, SHA-256 b421bbad…33b1bd), kept in `downloads/xray/`.
* **Stars:** X-ray emissivity per unit mass from Sazonov et al. 2006 (A&A 450, 117,
  doi:10.1051/0004-6361:20054297), Table 4. **Extragalactic background:** Hickox & Markevitch 2006
  (ApJ 645, 95, doi:10.1086/504070). Quoted as numbers.

### GALEX colours

Extract <https://mist.science/BC_tables/v1/GALEX.txz> (1,068,116 bytes, SHA-256 c390b58e…a48766)
into `downloads/mist/galex` and run `cargo run --release -p gx_stats -- prepare-ultraviolet`.
Choi et al. 2016 (ApJ 823, 102) and Dotter 2016 (ApJS 222, 8); the same source and terms as
`mist_colours.bin.gz`. Band widths and pivots are from the SVO Filter Profile Service (Rodrigo &
Solano 2020).

### ROSAT and GALEX maps

Nothing is bundled but region means in `published_targets.json`. Run `cargo run --release -p
gx_stats -- reduce-xuv`; it downloads what is missing, checks sizes, and prints the rows as JSON
(regions in `gx_stats/src/non_visible_xuv.rs`, `PROFILES`).

| File | Source | Size (bytes) |
|---|---|---|
| `xray/RASS_SXRB_R{1,2,4,5,6,7}.fits` | ROSAT soft X-ray background, Snowden et al. 1997, ApJ 485, 125, doi:10.1086/304399, as HEALPix N_side 512 (NESTED, Galactic) from [Jodrell Bank](https://www.jb.man.ac.uk/research/cosmos/rosat/) | 25,176,960 each |
| `uv/hlsp_uv-bkgd_galex_map_allsky_{fuv,nuv}_v1_skymap.fits` | GALEX diffuse background, Murthy 2014, ApJS 213, 32, doi:10.1088/0067-0049/213/2/32, from [MAST](https://archive.stsci.edu/missions/hlsp/uv-bkgd/aitoff/) | 51,848,640 each |

* **ROSAT.** The authors removed point sources, particle background, scattered sunlight and the
  long-term enhancements. Pixels without an uncertainty are unobserved; pixels over 10 times the
  region's median (Scorpius X-1, the Crab, Cygnus X-2) are left out, in the model's mean as well.
  Charge exchange in the heliosphere belongs to the Solar System, not the Galaxy, so its survey average is
  taken off: 168 ± 57 in R1+R2 and 9 ± 9 in R4+R5 (Uprety et al. 2016, ApJ 829, 83, Table 4).
* **What that cut hides.** It barely moves the survey's means but moves the model's a lot, because
  the model's brightest supernova remnants are far too bright: at ¾ keV the outer plane is 130 with
  the cut and 1386 without. Three rows pass only because of it. `gx_stats reduce-xuv` prints the
  survey's uncut means and `scorecard non_visible_bands` the model's; both are in each row's note.
  Units are 10⁻⁶ s⁻¹ arcmin⁻², after the charge-exchange correction:

  | Row | Survey | Survey, uncut | Model | Model, uncut | Verdict |
  |---|---|---|---|---|---|
  | `rosat_r12_plane_inner` | 187 | 187 | 465 | 467 | outside either way |
  | `rosat_r12_plane_outer` | 290 | 290 | 548 | 597 | outside either way |
  | `rosat_r12_mid_inner` | 276 | 276 | 552 | 563 | outside either way |
  | `rosat_r12_mid_outer` | 331 | 331 | 644 | 644 | outside either way |
  | `rosat_r12_high` | 717 | 719 | 813 | 926 | passes either way |
  | `rosat_r45_plane_inner` | 230 | 234 | 383 | 601 | outside either way |
  | `rosat_r45_plane_outer` | 75.7 | 80.9 | 130 | 1386 | outside either way |
  | `rosat_r45_mid_inner` | 357 | 360 | 860 | 860 | outside either way |
  | `rosat_r45_mid_outer` | 96.4 | 96.7 | 112 | 155 | passes only with the cut |
  | `rosat_r45_high` | 127 | 128 | 215 | 222 | outside either way |
  | `rosat_r67_plane_inner` | 358 | 382 | 494 | 857 | outside either way |
  | `rosat_r67_plane_outer` | 109 | 117 | 113 | 1900 | passes only with the cut |
  | `rosat_r67_mid_inner` | 263 | 271 | 505 | 515 | outside either way |
  | `rosat_r67_mid_outer` | 120 | 121 | 131 | 166 | passes only with the cut |
  | `rosat_r67_high` | 131 | 132 | 176 | 176 | outside either way |
* **GALEX.** Catalogued sources are masked, and airglow and zodiacal light subtracted, by the
  author. Pixels at 1 or below are unobserved. GALEX avoided bright stars, so coverage is low near
  the plane (each row's note gives it); regions under 45% have no row.
* **Hard X-ray ridge.** Quoted from Revnivtsev et al. 2006 and 2009 and Valinia & Marshall 1998.
* **Licences.** The papers' maps come from public archives (MAST, and the ROSAT maps credited to
  the Max Planck Institute for Extraterrestrial Physics) and are not redistributed. Only the
  derived means are kept, with citations.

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

## Nebular lines (ADR 0003)

`nebular_lines.json` (264 kB) is our own computed output: two grids of Cloudy models, reduced to
the few numbers `gx_sky` interpolates. Only `gx_sky` reads it; nothing canonical depends on it
(ADR 0005, ADR 0007).

* **Code:** Cloudy c25.00 (Gunasekera, C. M. et al. 2025, arXiv:2508.01102),
  <https://data.nublado.org/cloudy_releases/c25/c25.00.tar.gz> (988,518,032 bytes, SHA-256
  12a4fac7…add5f3 when fetched on 2026-12-24). Cloudy is under the **zlib licence**, which places no
  conditions on its output; the file credits it as its authors ask ("calculations were performed
  with version 25.00 of Cloudy"). The shock grid is computed here because the published shock
  libraries cannot be bundled: MAPPINGS III and 3MdB state no licence, and MAPPINGS V's grids are
  CC BY-SA 4.0 (#60).
* **Atmospheres:** WM-basic O-star models (Pauldrach, Hoffmann & Lennon 2001, A&A 375, 161) from
  Cloudy's data server, <https://data.nublado.org/stars/wmbasic.ascii.gz> (SHA-256
  87089957…e65480), compiled by Cloudy itself.
* **H II grid:** constant density 100 cm⁻³, an expanding sphere with outer over inner radius 2
  (the medium's shell geometry), GASS10 abundances with ISM grains scaled together to the model's
  oxygen, around a log g = 4 WM-basic star. Axes: T_eff 30, 35, 40, 45, 50 kK × inner-face log U
  −4.5 to −1 in steps of 0.5 × 12 + log(O/H) 8.0, 8.25, 8.5, 8.75, 9.0, with N and S following O
  along Méndez-Delgado et al. 2022's gradients (8.86 − 0.044 R, 8.20 − 0.063 R and 7.20 − 0.035 R,
  R in kpc). Each model runs to the ionisation front (Cloudy's default 4000 K floor); its zones are
  binned by the share q of its recombinations reached from the inner face (bin edges 0.1, 0.2, …,
  0.8, 0.88, 0.94, 0.97, 0.985, 0.995, 1), keeping recombination-weighted H⁺/H, He⁺/He, O⁰/O,
  O⁺/O, O⁺⁺/O, N⁺/N, S⁺/S, S⁺⁺/S, T_e and q. Line emissivities are not stored: `gx_sky` computes
  them from PyNeb fits (`gx_sky/src/lines.rs`), so the table holds only ionisation and temperature.
* **Shock grid:** gas behind a strong shock (T_s = 3/16 μ m_H v²/k, μ = 0.6, density 4 cm⁻³ for
  1 cm⁻³ ahead) cooling isobarically and out of equilibrium from collisional equilibrium at T_s to
  1500 K (Cloudy's `coronal … init time` with `constant pressure reset`), GASS10 gas-phase
  abundances, background cosmic rays, for v = 50, 70, 100, 140, 200 and 300 km/s. Each keeps its
  cumulative intrinsic emission per gram (erg g⁻¹) in Hα, Hβ, [N II] λ6583, [S II] λλ6716, 6731,
  [O III] λ5007, [O I] λ6300, [O II] λ3727 and [S III] λ9531. There is no photoionising precursor,
  so the faster shocks' Hα is a lower bound.
* **Reproduce:** `cargo run --offline --release -p gx_stats -- reduce-nebular`. It downloads both
  files with `curl` into the git-ignored `downloads/cloudy/` folder if missing, builds Cloudy with
  `make`, compiles the atmospheres, runs the 206 models on up to 20 threads (about 20 minutes; the
  300 km/s shock is the longest) in `downloads/cloudy/runs/`, reusing any model whose output ends
  "Cloudy exited OK", and rewrites the table deterministically. Run by hand, never in CI.
* **Passbands:** the share of each line inside each broad band (`gx_sky/src/lines.rs`, `IN_BAND`)
  is the filter's transmission at the line over its peak, read from the SVO Filter Profile Service
  curves (Rodrigo & Solano 2020) of the bands in `Sky bake constants`; a few numbers per filter,
  written into the code.
