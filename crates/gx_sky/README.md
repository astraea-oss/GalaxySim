# Optical, near-IR and infrared sky bake

`gx_sky::bake(&Request)` accepts Galactocentric pc, a galaxy seed, an optional
observer system ID, a list of bands, a face width and a limiting V magnitude.
Use `own_system` when offset from the host. At a system's exact position all
co-located components are automatically skipped.

## Bands

Any of `gx_sky::BANDS` may be requested, each baked only when asked for:
Johnson–Cousins U B V R I and 2MASS J H Ks (Vega), and SDSS u g r i z (AB).
Requests take `SkyBand`s; every `Band` converts with `.into()`. **Line bands**
(`LineBand`: Hα, [N II] λλ6548,6583, [O III] λλ4959,5007, [S II] λλ6716,6731)
hold their lines alone, in W m⁻² sr⁻¹, as narrow-band filters see them. Stars
are not in them (`apparent` is infinite, flux zero). Outputs follow the
request's order. Other bands panic.

- **Cubes** store linear, band-integrated W m⁻² sr⁻¹. A zero-magnitude source
  gives `zero_flux_w_m2(band)`: the SVO Filter Profile Service zero point times
  c/λ_pivot² times the effective width (Generic/Bessell, 2MASS and SLOAN
  filters; 3631 Jy for SDSS). `zero_radiance(band)` is 0 mag/arcsec².
  V moved from Masana et al.'s 143.17 to SVO's 137.8 W m⁻² sr⁻¹ so every band shares
  one definition. Magnitudes are unchanged.
- **Stars.** V comes from the model's Gaia photometry (DR3 Table 5.9), as before.
  Every other band adds a MIST v1.2 colour, BC_V − BC_X at the star's Teff,
  log g and [Fe/H] (`data/mist_colours.bin.gz`, A_V = 0). Objects with a
  temperature but no Gaia photometry use M_bol − BC_X. `absolute_magnitude`
  exposes these.
- **Extinction** in each band is the medium's G23 law at the band's effective
  wavelength, scaled from the same A_V columns. A ray stops where its most
  transparent band reaches 18 mag, and each band stops contributing where it alone does,
  so K sees much deeper than V.
- **The magnitude limit is always Landolt V.** A star is resolved in every band
  or in none, so adding a band never moves a star between the list and the
  cubes. `ResolvedStar` carries per-band `flux_w_m2` and `apparent`, plus
  `apparent_v`.

Faces run +X, −X, +Y, −Y, +Z, −Z. On either X face, columns increase in Y and
rows increase in Z. Cycle these axes for Y and Z. Use `direction` and `index`
for the conversion. Draw resolved stars separately using their integrated flux.
The validity distance `validity_pc` estimates half a texel of parallax.
It uses the nearer of the closest explicit star (including faint halo
stars) and the start of diffuse emission. Outside the model cylinder
(35 kpc radius, 15 kpc half-height), the distance to that volume can
exceed the local field radius.
The radio, γ-ray and X-ray bakes carry their own `validity_pc`, from the nearest H II region,
remnant or cavity instead of the nearest star.

**Reflection nebulae** surround each young group and each field star brighter than apparent V = 6,
out to where its own light falls to the starlight grid's level, and are drawn in every band that
dust scatters. An observer inside one sees only the grid's level of it.

## Infrared bands

`SkyBand::Infrared(InfraredBand)` adds dust emission at 3.3 and 7.7 µm (PAH),
12, 24, 70, 100, 160, 250, 350 and 500 µm. Requests mix them freely with the
optical bands (`Request.bands: Vec<SkyBand>`; a `Band` converts with `.into()`).
Adding infrared bands leaves the optical cubes bit-identical. Every bake builds the
starlight grid if its seed has none yet; the 60 s budget covers the grid and a V bake.

- **Emission per H** comes from `data/dust_emission.json`, our own Draine & Li
  2007 MW3.1_60 dust physics against starlight intensity U
  (`emission_per_hydrogen`, `power_per_hydrogen`). Dense (molecular) gas uses
  the same power with 1.75× the big grains' far-infrared emissivity, so it
  emits colder. Each phase's dust counts as hydrogen at the table's
  dust-to-gas ratio, so the model's dust gradient shows.
- **The starlight grid** (`Starlight::of(seed)`, ~160 s of CPU time to build on
  eight threads and about 260 MB; the last two seeds used stay cached) bins the model's own stars into five bands from 912 Å to 10 µm.
  Its sources are the field luminosity functions plus every young group explicitly, with
  their ionising light reprocessed as Case B line light. It convolves them by
  FFT with a kernel dimmed by the medium's diffuse dust at the solar circle (not its molecular
  or CO-dark clouds, between which light leaks).
  The fine grid is 125 pc (±16 kpc × ±2 kpc) and the coarse grid 500 pc beyond it.
  U is the absorbed power relative to Mathis, Mezger & Panagia 1983, scaled
  to 1 at the Sun (`raw_solar_intensity` keeps the unscaled value, 1.40 for
  seed 42). Dipole
  terms give the field's direction (`anisotropy`). Young groups add point
  heating within tens of pc (U > 1 out to ~11 pc × (L/10⁵ L☉)^½) and warm dust
  drawn as extended sources. Molecular clouds shield their insides. The γ-ray
  bands' inverse Compton scattering reads the same grid (`radio::Emission::radiation_field`).
- **Stars** in infrared bands are photospheres: a blackbody at the star's
  Teff scaled to its Ks magnitude, in AB magnitudes on 3631 Jy × the band's
  frequency width.
- **Extinction** beyond the G23 law's 32 µm falls as λ⁻².

## Ultraviolet and X-rays

- **Ultraviolet** (`UltravioletBand::{Fuv, Nuv}`, GALEX) bands join a `Request` like any other.
  Starlight takes MIST's GALEX colours and G23 extinction, and dust scatters it from the starlight
  grid's two ultraviolet channels. Hydrogen's two-photon light, C IV, fluorescent H₂ and the ~300
  photon units of unexplained isotropic FUV light are not modelled.
- **X-rays** have their own bake, `xray::bake` (0.25, 0.75, 1.5 and 2–10 keV), and
  `xray::sight_lines` splits each direction into hot gas, remnants, stars and extragalactic
  background. Hot gas emits n_H² Λ(T) from `data/hot_plasma.json`, tabulated against the hydrogen
  in front, so cold clouds cast shadows. X-ray binaries, other galaxies' X-rays and the charge
  exchange of an observer's own heliosphere are not modelled.
  The brightest supernova remnants are far too bright, likely because they expand into smooth gas
  rather than their own surroundings. The ROSAT rows leave out whatever outshines 10 times its region's median,
  in survey and model alike; without that cut the outer plane at ¾ keV is 1386, not 130 (survey 81
  and 76, in 10⁻⁶ s⁻¹ arcmin⁻²). See [every row's uncut values](../../data/README.md#rosat-and-galex-maps).

## Sources

The bake evolves canonical field systems through 64 pc and young-group
members through 1 kpc. Resolved stars in these volumes carry a system ID
and component in `source`. A candidate gets its own medium column. Beyond
64 pc, group members already too faint in vacuum can share the group
centre's extinction. Objects without photometry are omitted.

Enumerating every distant field system would require generating even the
low-mass stars and companions. Instead, the bake uses model densities
and IMF-stratified stellar-grid luminosity functions. The thick disc, halo and
bulge each have one. The thin disc's ages depend on height (older stars sit
higher) and on radius through the generator's age tilt and iron gradient. Its
luminosity functions are therefore tabulated at 5, 6.5, 8.2, 10, 12 and 15 kpc
and 0, 150, 400, 1000 and 2500 pc above the stellar warp, and interpolated
bilinearly. Young light is split out of the thin disc, so within 1 kpc groups
replace only that contribution.

Each function's light is an expectation, so its sampling is built to keep the
noise down. A fifth of the mass draws are stratified in the IMF, two fifths
crowd just below the heaviest star still alive at the draw's age and [Fe/H], and
the rest are stratified in log mass from 0.5 to 120 M☉, all weighted back to the
IMF, because the turnoff, giants and massive stars carry most of the light and
the brightest giants (TP-AGB) span under 0.1 % of mass. Thin-disc nodes draw ages
only from their own window (younger or older than the young-group age),
stratified, from the generator's age density, and count each draw as 1/share
of a star. Between sampling seeds a node's light scatters by about 1 % in B and V
and 3–5 % in Ks (12–24 % without the evolved draws).

The distant bright tail is a visual approximation (`source = None`). Each fixed
100 pc Galactic cell uses its centre density. It also uses the nearest thin-disc
node, so it never depends on its neighbours. A seeded Poisson process orders
its stars from bright to faint, and a deeper request extends the same draws.
Changing the resolution leaves these positions alone.

The explicit tail extends to the fainter of V=6 and the requested limit
before extinction. The marcher integrates only the complementary faint
population behind the dust in front of each texel (see Dust).
Each explicit source goes through one final cut after extinction. A source
at or below the brightness threshold contributes its flux to the cubes.
Moving a naked-eye cut therefore transfers the same light between outputs.

## Dust

Every texel has its own column of dust, shell by shell along its line, in every
band `bake` makes (`src/veil.rs`, `src/paint.rs`). Asking `Medium::column` for each would take
hours, so the medium hands over its dust in parts (`Medium::dust_bodies` and the two queries
beside it) that add up to that column:

- **Clouds, complexes, globules, pillars' shadows and H II regions' gas** are drawn on the
  texels they cover. A cloud's clumps are opened until they are a texel across, and a clump left
  closed holds all the gas inside it, so an image of any size keeps the mass. Balls under 1.5 texels
  in radius are spread to that.
- **The smooth layers** come from a table of their density, along lines at most 0.45° apart.
- **The Local Bubble, Loop I and the warm clouds near Sol** are integrated along lines about 5 pc
  apart at their distance.

Faces under 256² are drawn at a multiple of their size of at least 256 and averaged, so a
coarse texel holds the light that gets through the gaps between clouds, not the light behind their mean
column. The starlight falling on the dust is taken from lines 1.4° apart (its own grid is 125 pc).

Against `Medium::column` averaged over the texel at 1024² (`cargo run --release -p gx_sky
--example dust_check -- error 42 sol 1024`), |error| of A_V, median and ninth decile, with the
32-cell grid of sight lines used before for comparison (that column measured on model 33, the others on 34):

| | Seed 42 | Seed 43 | 32-cell grid, seed 42 |
|---|---|---|---|
| Sol, whole sky, to 60 kpc | 0.3 %, 1.2 % | 0.3 %, 1.3 % | 0.9 %, 22 % |
| Sol, within 3° of the plane, to 60 kpc | 0.6 %, 7.0 % | 0.6 %, 8.5 % | 26 %, 204 % |
| Sol, through cloud centres within 3 kpc, to 3 kpc | 4.4 %, 26 % | 2.8 %, 22 % | 46 %, 72 % |
| Sol, through globules within 1.5 kpc, to 3 kpc | 5.6 %, 23 % | 6.4 %, 22 % | 27 %, 106 % |
| 30 kpc above the centre, disc within 12 kpc | 5.6 %, 29 % | 4.2 %, 20 % | 22 %, 79 % |
| 30 kpc away at 37° to the plane, the same | 5.6 %, 26 % | | 21 %, 64 % |

Smooth, hard-edged dark discs near the Galactic centre are the medium's own: compact seeded molecular clouds
2 kpc and more away with A_V of 9 and up, which `Medium::column` shows with the same outlines.

The reference is a mean of 16 lines, itself uncertain where clumps are smaller than a texel.

## Nebular lines

Nineteen lines (Hα to Brγ) are visual only (#58; ADR 0005, 0007), from three
emitters: the diffuse **warm ionised gas**, every **H II region**'s shell and
the halo its leaked light ionises, and radiative **supernova remnants**. Each
broad band carries the lines inside its passband at the filter's transmission
there, so R and r hold Hα and V holds [O III] and Hβ. Each line is reddened at
its own wavelength.

- **Ratios to Hα** are PyNeb fits (A T₄^b e^(−c/T₄), with [S II], [O II] and
  [N II] density factors) times abundance (Méndez-Delgado et al. 2022
  gradients) times ion fraction. Ion fractions and temperatures come from our
  own Cloudy grid (`data/nebular_lines.json`, see data/README.md). [O III] sits
  inside H II regions; [S II] and [N II] peak at the rims of radiation-bounded
  ones.
- **Diffuse gas** has its own column at every texel, drawn as the dust is. It is the
  medium's warm ionised gas less the H II regions', clumped by the medium's filling factor but no
  denser than thermal pressure balance allows (Wolfire et al. 2003). Its
  ionisation is a Cloudy model at log U = −3.25, its light softening with
  height (fitted to WHAM's [O III]).
- **H II regions, halos and remnants** are splatted as spheres, with their
  profiles across texels they resolve.
- The **Local Group** galaxies add their Hα to R, r and the Hα band.

## Other galaxies

`bake` adds the other galaxies to its cubes, and `other_galaxies(seed, observer, bands,
resolution)` returns them alone in three layers. Every layer is dimmed by the Milky Way's
dust on each texel's line, at the distance its light comes from, so a galaxy
between the observer and the Milky Way is not dimmed by dust behind it.

- **Local Group galaxies.** The LMC, SMC, Andromeda and Triangulum come from the medium's
  canonical Local Group line query, after their own dust. Directions are sampled on an
  adaptive grid. A cell splits when bilinear interpolation errs by more than 10 % (above
  27 V mag arcsec⁻²), when it could hold a galaxy and is coarser than a quarter of the
  galaxy's angular size, or when it holds a galaxy's centre. Below a texel it keeps
  splitting near a galaxy's core, so galaxies smaller than a texel keep their flux.
  Their light is given in U, B and V. Other bands take the local B − V and the mix of the
  bake's own young-disc, old-disc and bulge luminosity functions that has that colour.
- **Dwarfs.** Every other McConnachie 2012 galaxy with an absolute magnitude is drawn as an
  exponential of its half-light radius, ellipticity and position angle. The shape is a
  prolate body whose long axis lies on the sky as seen from the Sun. A galaxy with no
  radius takes one from its central surface brightness, or is drawn as a point. Colours
  are adopted by type: B − V 0.7 for spheroidals, 0.45 for irregulars and 0.6 for spirals.
- **Background galaxies and the extragalactic background light.** Galaxies are seeded on
  fixed equal-area sky cells from the r-band counts Driver et al. 2016 compiled, brightest
  first, down to about one galaxy per twenty texels (at most r = 20). A deeper request
  extends the same draws. Each galaxy has the spectrum of the integrated galaxy light
  (Driver et al. Table 2). The unseeded rest of that light is a uniform floor. Background
  galaxies sit at fixed directions and are points in the cubes. Only stars are resolved.

## Outside view

`gx_sky::face_on(seed, bands, pixel_pc, half_width_pc)` renders the galaxy
orthographically from the north Galactic pole, with and without dust. It
integrates the same luminosity functions through each column, without resolved
stars, against the medium's vertical columns. It also returns
`absorbed_fraction`, the share of stellar bolometric luminosity dust absorbs
over all directions. Each column is treated as a plane-parallel slab: light
escapes with ½[E₂(τ_up) + E₂(τ_down)] per wavelength, and dust absorbs
(1 − albedo) of what it removes. The albedo is Draine 2003's for R_V = 3.1, and
stellar spectra are blackbodies. Scattered light interacts again until dust absorbs it
or it escapes, and light shortward of 912 Å is not counted as absorbed.

## Limits

The statistical model cannot recover individual distant field stars.
A moving observer can still see changes at the 64 pc and 1 kpc handoffs.
Validity estimates parallax only. Deep cuts are expensive and change where
the explicit sample gives way to expected radiance. The medium's clouds are
balls of balls, and where one is opaque its round outline shows. From outside, the medium
has only weak dust lanes: most of the arms' dust is in separate clouds. Nebular
lines are missing from the face-on outside view, from remnants still in free
expansion or the Sedov phase (Balmer-dominated shocks), from the Magellanic
Stream, and from other Local Group lines than Hα. Background galaxies are points without shapes.
`face_on` has no infrared bands, and other galaxies are dark in them. PAH emission at 12 µm is about half DIRBE's
per H, and the grains run ~1 K warm against Planck (see the `medium`
scorecard's `ir_` rows).

## Review

Run from the workspace root.

```sh
cargo run --release -p gx_stats -- scorecard sky
cargo run --release -p gx_stats -- scorecard outside_view
cargo run --release -p gx_stats -- scorecard other_galaxies
cargo run --release -p gx_stats -- sky-postcards
cargo run --release -p gx_stats -- sky-budget
```

**`sky`** compares Sol at seed 42 (64² faces, B and V, resolved stars added back)
with the Gaia DR3 + Hipparcos targets of the #7 study. It samples on equal solid
angle and takes median texels, as the study took median HEALPix pixels.
These pass: plane and poles, plane/pole ratio, every latitude bin, nine of the
twelve longitude bins, north–south asymmetry, the Aquila Rift, the Coalsack, the
Ophiuchus split and integrated V.
These fail:

- Polar B − V is 0.68 against 0.78 (0.70–0.86). The colour rows repeat the study's own
  measurement: BP − RP of the *summed* light, put through Gaia's relations for single
  stars. Those are curved, so a mix of blue and red stars reads too red: the model's
  solar column has B − V 0.51 but reads 0.64. The rest is the stars' ages: see
  "Why the starlight is too blue" below.
- The plane toward l 330–60° is 0.3–0.6 mag too bright: l 30–60° and 330–360° miss their ranges by 0.22 and
  0.08 mag (pending), so the brightest sector is 330° (300° expected). CO-dark gas (Model 36, ADR 0010) took
  0.13–0.21 mag off, by filling the gaps between the clouds. Toward l 30–60° the median K_s extinction to
  3 kpc is now 0.35 mag against Marshall et al. 2006's 0.45 (0.27 before).

**`outside_view`** renders seed 42 face-on at 250 pc pixels over ±20 kpc.
These pass: M_V and M_Ks, the V scale length and the B/Ks ratio, face-on μ_B, μ_V and μ_I at
R₀, face-on V dimming at R₀ (0.097 mag vs 0.02–0.15, using Rybicki & Lightman effective optical
depth `τ_* = τ_ext √((1 − ω)(1 − ω g))` with Draine 2003 dust scattering), the Ks arm/interarm
ratio, the absorbed luminosity share, and the bulge/bar light share.
These fail: NUV − r is 2.55 against 3.60, U − V 0.60 against 1.11, B − V 0.60 against 0.80
(Bland-Hawthorn & Gerhard 2016 give 0.73), g − r 0.50 against 0.73
(Licquia et al. 2015: 0.68), and M_B is 0.10 mag beyond the bright end of its range: see
"Why the starlight is too blue".

### Why the starlight is too blue

The canonical thin disc formed too many stars in the last billion years
(`model::THIN_DISC_BURSTS`). Dust is not the cause: without any, the galaxy's
B − V is 0.585. Nor are the stellar tables: single-age solar populations have
B − V 0.50, 0.85 and 0.98 at 1, 5 and 10 Gyr, and the old components' colours are
those of their ages. Dust-free light by component:

| Component | V share | Ks share | U − V | B − V | V − Ks |
|---|---|---|---|---|---|
| Thin disc over 30 Myr | 0.59 | 0.47 | 0.54 | 0.51 | 2.3 |
| Young groups' ages | 0.06 | 0.05 | −0.67 | 0.05 | 2.3 |
| Thick disc | 0.16 | 0.20 | 1.03 | 0.83 | 2.8 |
| Halo | 0.03 | 0.02 | 0.70 | 0.69 | 2.2 |
| Bulge and bar | 0.16 | 0.27 | 1.37 | 0.95 | 3.1 |
| All | 1 | 1 | 0.56 | 0.585 | 2.6 |

- The bursts 0.53 and 2.57 Gyr ago add 275 % and 200 % to a flat rate. Their dates are
  Sysoliatina & Just 2021's and Mor et al. 2019's, but the former (arXiv:2102.09311) measure 30 % and
  55 % over a declining rate. The amplitudes are the model's own fit, made jointly
  with its steep mass function (slope 3.8 at 1.05–2 M☉) to the local census.
- The whole thin disc then forms 4.5 M☉/yr over 0.1–1 Gyr ago and 2.8 in the last 0.1 Gyr,
  against 1.65 ± 0.19 today (Bland-Hawthorn & Gerhard 2016). At the solar circle 0.1–1 Gyr ago
  it forms 5.4 M☉ pc⁻² Gyr⁻¹ against Mor's 2.4.
- The solar column holds 34.9 L☉ pc⁻² in B and 31.0 in V, against 25.6 and 24.4
  (Flynn et al. 2006, Table 5), at B − V 0.51 against 0.58.
- Changing only the history to a published one gives face-on B − V 0.75 (Sysoliatina & Just) or
  0.77 (Mor), U − V 0.86 or 0.94, g − r 0.64 or 0.66, and with Mor's the light's own polar B − V
  rises from 0.60 to 0.72.
- Heights matter less. A dwarfs' effective height is about 100 pc (2 z_d, Bovy 2017,
  arXiv:1704.05063) against the model's 137; using it moves the column by 0.02.

No published history can simply be dropped in: they raise the local white-dwarf density from 4.3 to
5.7–6.1 × 10⁻³ pc⁻³, about a third above the 40 pc census the model now matches, and thin out
A stars. The history, the mass function above 1 M☉ and the youngest heights need a joint refit
against white dwarfs, A–F stars, giants and the column's light.

**`other_galaxies`** measures Sol at seed 42 with 1024² faces. For the big four it
measures integrated V, B − V and the 25 B mag arcsec⁻² isophote's radius against RC3. It
compares rendered dwarf brightness with McConnachie V₀ plus the medium's A_V, and checks
the Stream's H I and total mass and its columns along Fox et al. 2014's sightlines. It
compares background counts at r = 14–26 and the high-latitude extragalactic light with
Driver et al. 2016. Every row passes. Triangulum's isophote is the closest call: 28′
against RC3's 35.4′, inside ±25 %.

See [reference terms](../../data/README.md#sky-scorecard-references-adr-0003).

The gallery in `reports/sky/index.html` uses fixed Sol seeds 42–61 and
two exterior views at seed 42 (V band). The log stretch belongs only to the
report. The timing in `reports/sky-budget.json` includes population synthesis
and excludes file output. Starlight grid and V-only 6 × 1024² bake together took 61.1 s
(29.95 + 31.1 s) on eight threads of an AMD Ryzen 9 7900X3D at a load of 5.0 at the start (model 34),
against budgets of 30 s each. **It does not fit: the bake is 1.1 s over, and so is the total against one minute.**
The grid has no margin either: young groups born in clouds (#64) make many more pillars to build.
A busier machine goes further over (68 s at a load of 14 to 16, v33). Dust at every texel is what the bake pays for:
the 32-cell dust grid it replaced took 25.6 s. Unresolved starlight, summed at every texel and shell,
takes half the bake's CPU time and is where to save; more than eight threads would also do it. All 29
bands of `bake` took 51.5 s after the grid, against 60 s. From 30 kpc above the centre a V bake takes
56 s, for which there is no budget. The radio, γ-ray and X-ray bakes march
every texel and would take hours at this size
(`gx_stats sky-budget --all-bands`).
Each extra band adds marcher work. A mid-range eight-core machine still needs
a fresh timing.
