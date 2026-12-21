# V-band sky bake

`gx_sky::bake(&Request)` accepts Galactocentric pc, a galaxy seed, an optional
observer system ID, `vec![Band::LandoltV]`, a face width and a limiting V
magnitude. Use `own_system` when offset from the host. At a system's exact
position all co-located components are automatically skipped.

The cube stores linear, band-integrated W m⁻² sr⁻¹. Faces run +X, −X, +Y, −Y,
+Z, −Z. On either X face, columns increase in Y and rows increase in Z.
Cycle these axes for Y and Z. Use `direction` and `index` for the conversion.
Draw resolved stars separately using their integrated flux in W m⁻².
The validity distance `validity_pc` estimates half a texel of parallax.
It uses the nearer of the closest explicit star (including faint halo
stars) and the start of diffuse emission. Outside the model cylinder
(35 kpc radius, 15 kpc half-height), the distance to that volume can
exceed the local field radius.

The bake evolves canonical field systems through 64 pc and young-group
members through 1 kpc. Resolved stars in these volumes carry a system ID
and component in `source`. A candidate gets its own medium column. Beyond
64 pc, group members already too faint in vacuum can share the group
centre's extinction. Objects without Gaia photometry are omitted.

Enumerating every distant field system would require generating even the
low-mass stars and companions. Instead, the bake uses model densities
and IMF-stratified stellar-grid luminosities. It splits young light out
of the thin disc so groups replace only that contribution within 1 kpc.
The distant bright tail is a visual approximation (`source = None`).
Each fixed 100 pc Galactic cell uses its centre density and a seeded
Poisson process ordered from bright to faint. A deeper request extends
the same draws. Changing the resolution leaves these positions alone.

The explicit tail extends to the fainter of V=6 and the requested limit
before extinction. The marcher integrates only the complementary faint
population, using cumulative medium columns on a 32-cell grid per face.
Each explicit source goes through one final cut after extinction. A source
at or below the brightness threshold contributes its flux to the cube.
Moving a naked-eye cut therefore transfers the same light between outputs.

The statistical model cannot recover individual distant field stars.
A moving observer can still see changes at the 64 pc and 1 kpc handoffs.
Validity estimates parallax only. Deep cuts are expensive and change where
the explicit sample gives way to expected radiance. Interpolation smooths
small features in interstellar dust.

## Review

Run from the workspace root.

```sh
cargo run --release -p gx_stats -- scorecard sky
cargo run --release -p gx_stats -- sky-postcards
cargo run --release -p gx_stats -- sky-budget
```

The scorecard adds resolved flux back for comparison to the integrated Gaia
DR3 + Hipparcos map. It measures equal-area medians from Sol at seed 42 and
tests 60° longitude windows spaced every 30°. The longitude row **fails** and the
command exits 1. The centre (21.30 mag/arcsec²) outshines the 300°
Carina–Centaurus window (21.71). Including actual nearby young groups
did not reverse the ordering. A check with twice the extinction grid resolution
also favoured the centre (21.30 versus 21.73). Increasing the cubemap
face width from 48 to 128 and 256 gave 21.38 versus 21.73 and 21.42
versus 21.76 respectively, with the same |b| < 5° selection.

The medium scorecard measures 1.60 mag of Ks extinction toward the
centre against 2.32–2.52 mag. Molecular clouds and inner gas zones
(#44, #45) are missing. Their effect on these V-band sectors remains
unmeasured, so the longitude check stays active for both `sky` and `all`.
See [reference terms](../../data/README.md#sky-scorecard-references-adr-0003).

The gallery in `reports/sky/index.html` uses fixed Sol seeds 42–61 and
two exterior views at seed 42. The log stretch belongs only to the report.
The timing in `reports/sky-budget.json` includes initial population synthesis
and excludes file output. The recorded release run used Linux on an AMD
Ryzen 9 7900X3D pinned with `taskset -c 0-7` to eight distinct physical cores.
The 30.38 s bake met the 60 s budget on this hardware. A
mid-range eight-core machine and later medium versions need fresh timings.
