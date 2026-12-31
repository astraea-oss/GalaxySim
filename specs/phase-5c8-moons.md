# Phase 5c.8: captured moons, regular moons and giant rings

Status: spec for implementation, 31 December 2026. Completes Phase 5c (`specs/phase-5c-conditions-not-percentages.md`) and resolves the open giant-ring gap from Phase 5c.4.

## Goal

Replace the remaining fixed-percentage moon rolls in `crates/gx_system/src/moons.rs` with physical conditions driven by each planet's circumplanetary disc, Hill sphere and local planetesimal belts:

| Replaced roll | Physical condition |
|---|---|
| `1–5` regular moons, `50%` resonant | Circumplanetary-disc growth & Type I migration to an inner magnetospheric cavity (Canup & Ward 2006; Batygin & Morbidelli 2020) |
| `25%` of ice giants capture a Triton | Binary-exchange capture rate from the outer planetesimal disc & Hill radius (Agnor & Hamilton 2006); capture disrupts existing regular moons |
| `30%` of rocky worlds capture 1–2 small moons | Poisson capture rate scaling with Hill-sphere cross-section × local planetesimal density, anchored to the Solar System (Mars vs Venus/Earth) |
| Bright rings on giants never forming (5c.4 gap) | Tidal disruption of icy planetesimals / Centaurs on close passes inside the Roche limit (Dones 1991; Hyodo et al. 2017) plus late icy-moon Roche crossing |

## Rules

All draws use `libm` and the planet's keyed `moons` RNG stream (preserving full cross-platform determinism).

### 1. Regular moons and resonant chains (Canup & Ward 2006; Batygin & Morbidelli 2020)

- **Circumplanetary disc (CPD) bounds:**
  - Inner magnetospheric cavity `r_cav`: drawn in `3.5–6.0 R_p` (anchored to Io at `5.9 R_J` and inner Saturnian/Uranian moons at `3–5 R_p`).
  - Outer CPD truncation `r_disc = min(0.35 R_Hill, outer_stability_limit)` (Quillen & Trilling 1998; Canup & Ward 2002).
  - If `r_disc <= 1.6 * r_cav`, no circumplanetary disc can host regular moons (e.g. hot Jupiters).
- **Mass budget:** universal `M_sat / M_p` scaling (Canup & Ward 2006): `10^(-3.70 ± 0.15)` for gas giants / sub-Saturns (`~2×10⁻⁴ M_p`) and `10^(-3.96 ± 0.15)` for ice giants (`~1.1×10⁻⁴ M_p`).
- **Growth, migration and resonant capture:**
  - Satellites grow and migrate inward by Type I migration until the CPD disperses. The number of large moons that survive emerges from packing outward from `r_cav` to `r_disc` until the mass budget is filled or `r_disc` is reached (capped at 6 large moons).
  - **Convergent migration & resonance:** when `r_disc / r_cav >= 6.0` (a wide, long-lived CPD around a giant beyond ~1 au), inward-migrating moons stall at `r_cav` and lock into first-order mean-motion resonances (`2:1`, `a_{i+1}/a_i = 2^(2/3) ≈ 1.587`, or `3:2`, `1.310`) with forced eccentricity `e ≈ 0.004–0.009` on the inner chain (driving Io/Europa-like tidal heating). Narrower discs (`r_disc / r_cav < 6.0`) or late-dispersing discs leave wider non-resonant spacings (`1.7–2.4×`) with low eccentricity (`0.0005–0.002`).
  - Composition is `"icy"` beyond `ICY_MOON_RP = 8.0 R_p` when the planet formed beyond the snow line, else `"rocky"`.

### 2. Triton-like binary-exchange captures (Agnor & Hamilton 2006)

- Eligible planets: ice giants (and cold sub-Saturns/giants below `50 M⊕`) that formed beyond the snow line (`a_birth > a_snow`).
- **Encounter rate `λ_triton`:** proportional to the planet's gravitational-focusing cross-section in its outer planetesimal disc during dispersal:
  - Scales with `(R_Hill / R_Hill,Neptune)` and the host's outer-disc planetesimal factor (boosted when the host has an outer belt, decaying weakly with `a_birth / 30 au`).
  - Anchored to Neptune (`17 M⊕`, `30 au`, `R_Hill ≈ 0.77 au`, outer belt present) giving `λ_triton = 0.30` (capture probability `1 - e^-0.30 ≈ 26%`, consistent with 1 of 2 Solar System ice giants).
- **Disruption of regular moons:** if a Triton-like capture occurs (`1 - exp(-λ_triton)`), the captured retrograde moon (`2.1×10⁻⁴ M_p`, icy, `10–20 R_p`, `e = 0`) clears all pre-existing regular moons (counted in `lost_moons`), reproducing Neptune's system.

### 3. Small captured moons on rocky worlds

- Eligible planets: non-giant worlds (`rocky`, `water-rich`, `gas dwarf` below giant threshold).
- **Expected count `λ_small`:** scales with `(R_Hill / R_Hill,Mars)²` times local planetesimal density `ρ_local`:
  - `ρ_local` sums the proximity contribution of the host's surviving belts (peaking when `a_p` lies within a factor of `2` of a belt's inner/outer edge, weighted by `sqrt(M_belt / M_asteroid_belt)`), plus a small baseline primordial residual.
  - Anchored to Mars (`0.107 M⊕`, `1.52 au`, adjacent to a `4×10⁻⁴ M⊕` asteroid belt): `λ_small ≈ 1.2` (Phobos & Deimos), while Venus/Mercury/beltless inner worlds have `λ_small ≪ 0.1`.
  - Draw `Poisson(λ_small)` (capped at 4) small moons (`10⁻⁹–10⁻⁷ M_p`, `2.5–7.0 R_p`, `"icy"` beyond snow line else `"rocky"`).

### 4. Bright rings on cold giants (5c.4 open item)

- In addition to rings from tidally migrated moons crossing the Roche limit (`< 0.4 Gyr`, Phase 5c.4):
- **Close-pass icy planetesimal / Centaur disruption (Dones 1991; Hyodo et al. 2017):**
  - Cold giants (`giant || ice_giant`, `T_eq < 150 K`) with a surviving outer planetesimal belt have a physical rate `λ_ring` of a large (`~100–200 km`) icy body passing inside the ice Roche limit within the last `RING_BRIGHT_GYR = 0.4 Gyr`, scaling with the gravitational-focusing cross-section `R_roche² (1 + v_esc² / v_orb²)` normalized to Saturn (`95 M⊕`, `9.5 au`, `R_p = 9.1 R⊕`) at `λ_ring,Saturn = 0.15` (so roughly 10–15% of cold belted giants host young bright rings, consistent with 1 of 4 Solar System giants; hot Jupiters and beltless giants have `λ_ring = 0`).

## Checks

- `gx_stats scorecard worlds` passes every existing row (`world_galilean`, `world_rings`, etc.).
- Solar System checks (unit tests):
  - Jupiter-like planet at `5.2 au`: forms a multi-moon resonant chain (3–5 moons, inner icy/rocky split, forced eccentricity).
  - Saturn-like planet at `9.5 au` with outer belt: non-zero bright-ring rate; hot Jupiter at `0.05 au`: zero bright rings and zero regular moons.
  - Neptune-like ice giant at `30 au` with outer belt: ~20–35% Triton capture rate; when captured, regular moons are cleared.
  - Mars-like world next to an asteroid belt captures small moons much more often than a beltless Venus-like world.
- Bump `MOON_MODEL_VERSION` from `3` to `4`, rebuild `data/interest_reference.json`, and record results in `specs/phase-5c-conditions-not-percentages.md`.
