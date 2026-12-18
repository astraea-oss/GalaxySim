# Interstellar medium: plan (draft for `/wayfinder`)

Status: draft briefing, 18 December 2026. It is the input for charting a wayfinder map, not a spec.
The map on the issue tracker becomes the source of truth once it exists; delete this file then.

## Why

SM2's skybox needs one source of truth. Today Galaxy Sim models stars, young groups and H II regions,
but nothing between the stars: no gas, no dust, no dimming or reddening of starlight. Without dust the
galaxy has no dark lanes, from Sol or from outside. Dust was planned only as one line in Phase 7
(rendering) and as a correction used when comparing with Gaia (Phase 2).

The interstellar medium is not a layer on top of the galaxy model; it is part of the galaxy, and in
reality it is the cause of the young stellar structure. Stars form from molecular gas, so the arms are
bright because the gas is dense there. Today the model works the other way round: young groups come
from a fitted star-formation-rate profile (Elia et al.) plus an arm boost and a central molecular zone
term, with no gas behind them. This plan makes gas and dust components of the same model as the stars,
sharing one bar, one set of arms, one warp and one flare, and derives star formation from the gas. The
sky is then derived from the sim, not painted.

Because the game is a sandbox that could reach intergalactic distances, the medium has to be right from
any viewpoint, including outside the Milky Way. That rules out a sky baked once from Sol.

## Destination

A `ready-for-agent` spec (via `/to-spec`) for extending the Galaxy Sim model with its **interstellar
medium** (gas and dust as components of the galaxy, driving star formation) and the **sky** query SM2
builds its skybox from, with every open decision on the way resolved in a wayfinder map.
The Godot skybox itself is SM2's own follow-on spec.

## Workflow (Matt Pocock skills, end to end)

| Step | Skill | Who runs it | Output |
|---|---|---|---|
| 0 | `/setup-matt-pocock-skills` in this repo | user | `CLAUDE.md` "Agent skills" block, `docs/agents/*` for `astraea-oss/GalaxySim` (today only SM2 is set up) |
| 1 | `/wayfinder` (chart), with this file as the loose idea | user starts it | map issue labelled `wayfinder:map` and its tickets; research tickets fire in parallel |
| 2 | `/wayfinder` (work), one ticket per session | user starts it | decisions; `GLOSSARY.md` terms and ADRs via `grilling` and `domain-modeling` |
| 3 | `/to-spec` | user | spec issue, `ready-for-agent`, test seams agreed |
| 4 | `/to-tickets` | user | tracer-bullet tickets with native blocking edges |
| 5 | `/implement-spec` | user | integration branch; each ticket built with `tdd` in its own worktree; `code-review` at the end |
| 6 | Phase gate (PLAN.md §5) | user signs off | scorecard group green or explained, sky postcards reviewed |
| 7 | SM2: `/to-spec` for the skybox | user, in SM2 | Godot sky layers that consume the sky query |

## Proposed shape (to be confirmed by the map)

These are starting positions for the grilling tickets, not decisions.

**The galaxy model gains its medium (engine-independent, deterministic).** No new model alongside the
old one: the existing one grows.

1. **Gas and dust are components of the galaxy**, alongside the thin disc, thick disc, halo and bulge.
   Asking for the density at a point returns stars and medium together, from the same structure:
   - atomic gas (H I): wide flat disc to ~20+ kpc that flares strongly outward; the H I warp is the
     warp the stellar disc already uses;
   - molecular gas (H₂): thin, concentrated in a 4–6 kpc ring, the central molecular zone and the arms,
     with the bar region largely cleared;
   - warm ionised gas: thick layer (~1–2 kpc scale height), fading into the hot halo gas;
   - dust: follows gas, with a dust-to-gas ratio set by the metallicity the model already assigns by radius.
2. **One set of arms.** The arm geometry the stars use defines the gas arms too. Gas arms have far
   stronger contrast than the old-star arms, and the dust lanes sit on their inner edge.
3. **Star formation comes from the gas.** The young-group formation rate is derived from molecular gas
   surface density (a star-formation law with a depletion time), replacing the fitted rate profile, arm
   boost and central term. The Elia et al. profile moves from input to scorecard check. Young groups
   and H II regions are then born inside molecular clouds.
4. **Discrete molecular clouds**: seeded per tile like the young groups, with a cloud mass function.
5. **Small-scale structure**: deterministic turbulent noise inside clouds and the diffuse medium, scored
   by its density distribution.
6. **Column and extinction**: integrate gas and dust along any line; convert to A_V, E(B−V) and per-band
   extinction with a standard law (R_V ≈ 3.1). Star records stay intrinsic; what an observer sees is
   intrinsic plus the column.

Point 3 changes existing output: young groups, nebulae and bright stars move, so golden hashes are
deliberately re-baselined and every existing scorecard check must stay in range. That is the main risk.

**Sky, in Galaxy Sim:** given an observer anywhere, march rays through starlight (densities, sectors and
bright stars), nebula emission and dust, and return physical HDR radiance per band as an
equirectangular or cubemap image. SM2 caches it and only re-bakes after moving far enough to see a
change. Godot only draws, the same split as SM2's ADR-0001.

**Candidate ADRs:** star formation is derived from the gas, not fitted; the medium is a continuous
function rather than a grid; Galaxy Sim owns the sky's truth and the skybox is a bake of it.

**Candidate glossary terms:** interstellar medium, gas phase, molecular cloud, dust lane, column,
extinction, reddening, sky layer.

## Accuracy: what it is scored against

A new `medium` scorecard group, each target with a value, a tolerance and a citation (exact values to be
confirmed by the research tickets):

| Check | Approximate target | Source to confirm |
|---|---|---|
| Total H I mass | ~8 × 10⁹ M☉, flaring scale height | Kalberla & Kerp 2009 |
| Total H₂ mass, ring at 4–6 kpc | ~1 × 10⁹ M☉ | Heyer & Dame 2015 |
| Dust-to-gas ratio near the Sun | ~1 : 100 by mass | standard; gradient with metallicity |
| Midplane extinction near the Sun | ~0.7–1 mag of A_V per kpc | Gaia / 3D dust map studies |
| Extinction to the Galactic centre | A_V ~ 30 mag | near-IR studies |
| High-latitude reddening | E(B−V) against Galactic latitude | Schlegel et al. 1998, Planck dust maps |
| Gas column per reddening | N_H / E(B−V) ≈ 5.8 × 10²¹ cm⁻² mag⁻¹ | Bohlin et al. 1978 (newer: Lenz et al. 2017) |
| Molecular cloud count and mass function | thousands of clouds; dN/dM power law | Miville-Deschênes et al. 2017, Rice et al. 2016 |
| Ionised gas column | pulsar dispersion measure × sin\|b\| | Gaensler et al. 2008, YMW16 |
| Local Bubble around the Sun | low-density cavity, ~100–300 pc | Lallement et al., Zucker et al. 2022 |
| 3D dust within ~1–3 kpc (statistics, not cloud by cloud) | | Green et al. 2019, Edenhofer et al. 2024 |
| Sky brightness of the Milky Way band | surface brightness by latitude | Leinert et al. 1998 integrated starlight |

Galaxy Sim's existing Gaia comparisons (PLAN.md §2) can then use this model's own extinction instead of
an outside correction, which tests the dust and the stars together.

## Draft map tickets

**Research (AFK, run in parallel with `/research`):**
- Where each gas phase is and how it is measured (H I, H₂/CO, warm ionised, hot).
- Dust distribution, extinction laws and the 3D and 2D dust maps to validate against.
- Molecular cloud populations and how star formation ties clouds to young groups.
- Observables for the sky itself: integrated starlight, Milky Way band brightness and colour.
- Prior art: how the Besançon model, Galaxia and Gaia Sky handle extinction and sky rendering.

**Grilling (HITL, each with `grilling` and `domain-modeling`):**
- What "matter" includes: gas and dust only, or also the dark matter halo and the hot halo gas?
- Procedural everywhere, or real 3D dust maps near Sol (the Local Bubble, nearby clouds)? This ties to
  Phase 8, the real data merge.
- Smallest structure the sim must define: is the sky enough, or can players fly into a nebula?
- Canonical or visual-only: does the medium affect gameplay (sensors, scooping, drives)? That decides
  whether it follows the libm determinism rules and golden hashes.
- Re-baselining: star formation derived from gas moves young groups, nebulae and bright stars. Which
  existing checks must hold exactly, which may shift within tolerance, and is it one model version or
  staged (gas first with the fitted rate kept, then the switch)?
- The seam SM2 consumes: raw medium queries, a baked sky image, or both (with `codebase-design`).

**Prototype (HITL, `/prototype`):** a throwaway Rust render of the sky from Sol and from outside the
galaxy, using the existing densities plus a simple dust disc, to judge both the look and the cost.

## Not yet specified (fog)

Other galaxies (LMC, SMC, M31 and a background population); emission line colours (Hα, [O III]);
reflection nebulae; supernova remnants; dust temperature and infrared emission; how the medium changes
over time.

## Out of scope

Godot skybox and shaders (SM2's own spec); volumetric rendering every frame; gameplay uses of the medium,
beyond deciding whether it is canonical.
