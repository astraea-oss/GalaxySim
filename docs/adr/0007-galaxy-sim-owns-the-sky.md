# Galaxy Sim owns the sky's truth; the skybox is a bake of it

The sky SM2 shows is computed by Galaxy Sim, not painted in Godot. A visual-only `gx_sky` crate takes an observer position, the bands wanted, a resolution and a magnitude limit, and returns a sky bake (an HDR cubemap of diffuse light: unresolved stars, nebula emission and interstellar dust, in physical radiance), the list of resolved stars brighter than the limit, and a validity distance. The observer's own star system is left out because SM2 draws it from `gx_system`. SM2 caches the bake, re-bakes in the background once the player has moved past the validity distance, and owns every display choice: exposure, eye adaptation, and palettes from natural colour to representative colour. This is the same split as SM2's ADR-0001: Rust owns the truth, Godot draws it. The sky has to be right from any viewpoint, including outside the galaxy and inside a cloud, and it has to agree with the canonical medium SM2 may use for gameplay.

## Considered Options

- **Godot builds the sky from raw medium queries**: rejected. Rendering physics would live in SM2, away from the scorecard that checks it.
- **A sky painted or baked once from Sol**: rejected. It is wrong everywhere else, and the game reaches intergalactic distances.
- **Stars splatted into the bake**: rejected. Bright stars carry about 11% of the sky's light and would blur into pixels; the resolved-star list keeps them sharp, with the same magnitude limit on both sides so nothing is counted twice.
- **Display RGB from Galaxy Sim**: rejected. Physical bands stay checkable against published values, and the palette is a design choice that belongs to the game.

## Consequences

Bands are requested per bake. Galaxy Sim supports and scores UBVRI, Hα, [O III], [S II], J, H, K and mid/far-IR dust emission. The medium lives in `gx_galaxy` (canonical, `libm` only); the bake lives in `gx_sky`, so fast maths never reaches the canonical crates. Canonical medium queries (density at a point; column, extinction and reddening along a line) are offered alongside for gameplay and for dimming what SM2 draws itself.
