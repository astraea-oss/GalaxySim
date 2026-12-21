# V-band sky bake

`gx_sky::bake(&Request)` accepts Galactocentric pc, a galaxy seed, an optional
observer system ID, `vec![Band::LandoltV]`, a face width and a limiting V
magnitude. Use `own_system` when offset from the host. At a system's exact
position all co-located components are automatically skipped.

The cube stores linear, band-integrated W m⁻² sr⁻¹. Faces run +X, −X, +Y, −Y,
+Z, −Z. On either X face, columns increase in Y and rows increase in Z.
Cycle these axes for Y and Z. Use `direction` and `index` for the conversion.
Draw resolved points separately using their integrated flux in W m⁻².
Refresh after moving `validity_pc`, a half-texel parallax estimate.

Within 16 pc the bake evolves real neighbourhood members and uses a medium
column to each. Beyond that it marches the four structured population densities
and interpolates cumulative V extinction from canonical line queries on a
32-cell grid per face. Each population uses one IMF-stratified luminosity
distribution from the stellar grid. The young population is represented
statistically. No separate young-group light is added there.

The faint side of each shell's extincted magnitude cut contributes its
expected radiance. The bright side alone supplies Poisson-sampled points.
These distant points have no canonical identities and may change between
resolutions, limits or observer positions. This first approximation smooths
small dust features and omits objects without Gaia photometry. Use naked-eye
limits for manageable point counts.

## Review

Run from the workspace root.

```sh
cargo run --release -p gx_stats -- scorecard sky
cargo run --release -p gx_stats -- sky-postcards
cargo run --release -p gx_stats -- sky-budget
```

The scorecard adds resolved flux back for comparison to the integrated Gaia
DR3 + Hipparcos map. It measures equal-area medians from Sol at seed 42 and
tests 60° longitude windows spaced every 30°. The brightest sector currently
centres on the Galactic centre. The Carina–Centaurus target stays visible
as pending until molecular clouds and the inner gas zones (#44, #45).

The gallery in `reports/sky/index.html` uses fixed Sol seeds 42–61 and
two exterior views at seed 42. The log stretch belongs only to the report.
The timing in `reports/sky-budget.json` includes initial population synthesis
and excludes file output. The recorded release run used Linux on an AMD
Ryzen 9 7900X3D pinned with `taskset -c 0-7` to eight distinct physical cores.
This measures the starting 60-second budget on available hardware. A
mid-range eight-core machine and later medium versions need fresh timings.
