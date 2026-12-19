# The whole medium is canonical; the sky image is visual-only

Every part of the interstellar medium (all gas phases, interstellar dust, turbulent structure, columns and extinction) is canonical: computed with basic f64, `libm` or fixed-point maths and pinned by golden hashes on Linux and Windows. Young groups are seeded from molecular clouds and born in their dense structure, so at least that part had to be canonical. Making all of it canonical avoids a fragile boundary through the middle of the gas and lets SM2 build gameplay (sensors, scooping, drives) on any of it. The sky image baked from the medium and stars is visual-only: it may use fast maths, SIMD or a GPU, and is checked by scorecard tolerances and visual review, because nothing canonical depends on it.

## Considered Options

- **Only what star formation needs is canonical** (molecular clouds and their structure), with diffuse phases, dust and extinction visual-only: rejected. It splits one physical medium in two, and gameplay could not rely on extinction or diffuse gas.
- **The sky image is canonical too**: rejected. It would be slow (CPU `libm` only), and nothing needs it bit-identical.

## Consequences

The medium is an upstream stage of young groups only: retuning it changes young groups, their stars, H II regions and systems by design, while field stars of the thin and thick discs, the stellar halo and the bulge do not depend on it. Golden hashes are a regression alarm, not a contract (ADR 0006): a field-star hash changing in a medium-only change is worth investigating, not forbidden. The medium is a present-day static snapshot: it needs ~10⁴ years of in-universe time to change visibly at its 0.1 pc floor.
