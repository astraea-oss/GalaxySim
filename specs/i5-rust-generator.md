# I5: the generator in Rust

Status: done 11 December 2026 (I5.1–I5.8; see Results). Python is retired. Decision (user, 11 December): **Rust replaces Python.** The Rust
generator must reproduce the published statistics (the scorecard and the phase reports), not Python's
individual systems; Python retires when the port is complete. Galaxy Sim stays independent of SM2.

## What moves

| Python (`prototype/galaxy_lab`) | Rust | Notes |
|---|---|---|
| `morphology.py`, `model.py`, `multiplicity.py`, `clusters.py`, `nebulae.py` | `gx_galaxy` | density model, cell sampler, ages and metallicity, IMF, multiples, young groups, H II regions |
| `stellar.py`, `photometry.py`, `cool_dwarfs.py` | `gx_galaxy::stellar` | MIST v1.2 lookup, white dwarf cooling, brown dwarfs, Gaia calibration |
| `sectors.py`, `inspection.py`, `navigation.py` | `gx_galaxy::sectors` (I5.7) | bright-star octree and map catalogue for the galaxy map |
| `planets.py`, `outer.py`, `belts.py` | `gx_system` | Phases 4a and 4b |
| `worlds.py`, `moons.py` | `gx_system` | Phase 4c |
| `histories.py`, `rogues.py` | `gx_system` | Phase 4d |
| `system_view.py`, `interest.py`, `flight_export.py` | `gx_system` | system record, interest (5a), `orbits v1` records |
| `scorecard.py` and the `*_benchmark.py` checks | `gx_stats` (binary) | scorecard JSON and page, interest calibration, region export |

Data tables move from `prototype/galaxy_lab/data` to `data/` at the repository root. Large tables (MIST,
220k rows) are packed once into compact binaries that the crates embed, so the game needs no files.

Not ported: the one-off research scripts (outer-disc experiments, age–height trial, calibration fits,
`prepare_*.py` catalogue importers) and the HTML report pages. Their published results stay in `reports/`
as the record of how the model was fitted; the living check is the Rust scorecard.

## Randomness

The Rust generator keeps Python's structure (per-cell, per-host and per-stage keyed streams, so retuning
one stage leaves the others alone) but not its random numbers:

- `gx_core::rng::Rng`: xoshiro256++ seeded from a 16-byte BLAKE2b key; `random`, `uniform`, `gauss`,
  `expovariate`, `lognormvariate`, `betavariate`, `randint`, `getrandbits`, Poisson.
- `gx_core::rng::draw(key, stage, index)`: one keyed uniform (Python's `random_value`).
- Keys: BLAKE2b over the galaxy seed, a stage name and the object's ID, with a personalisation per stage.
- Canonical maths uses `libm` only (PLAN.md §3), so a seed gives the same galaxy on every platform.

IDs keep Python's shape: `(cell x, y, z, population, index[, component])`, young-group members
`(tile x, y, group, population, −1 − index[, component])`, so record IDs look the same.

## How each stage is checked

1. **Formulas, point by point.** Deterministic functions (density, arms and warp, IMF and its inverse, the
   multiplicity keep table, stellar evolution lookups, mass–radius relations, habitable-zone limits, tidal
   formulas, trait rules) are compared with Python at fixed inputs. `prototype/galaxy_lab/golden_generator.py`
   writes the expected values once to `crates/*/tests/golden_*.json`; the Rust tests keep them after Python
   is removed. Tolerance: 1e-9 relative for pure arithmetic, 1e-5 where Rust stores tables in f32.
2. **Statistics, against the published values.** `gx_stats scorecard` measures every scorecard row with the
   same seeds, radii and definitions as Python and prints, per row: Python's Model 27 value, Rust's value,
   the seed-to-seed standard error and whether the difference is within **3 standard errors (at least 2%
   of the value)**. A stage is done when all its rows match. Rows outside their published range in Python
   are expected to stay outside in Rust; matching Python is the gate, not fixing the model.
3. **Outer-disc rows.** `tail_decline`, `total_mass_12kpc` and `along_across_12kpc` are recomputed in Rust.
   The three survey-fit rows (Gaia giant counts by region and height, thickness by age at 12 kpc) depend only
   on the density functions, which are identical point by point, so they carry over unchanged.

## Milestones

| | Stage | Gate |
|---|---|---|
| I5.1 | Galaxy stars: density, sampler, ages, metallicity, IMF, multiples, young groups, stellar evolution and photometry | formulas golden; 6 local census + 2 multiple-system rows |
| I5.2 | Planets (4a) | 12 planet rows |
| I5.3 | Outer planets and belts (4b) | 11 outer-system rows + 3 gameplay rows |
| I5.4 | Worlds, moons, rings (4c) | 8 world rows |
| I5.5 | Histories and rogue planets (4d) | 9 history rows |
| I5.6 | System record, interest (5a), `orbits v1` | Rust-calibrated interest table gives 1 in 100 / 1,000 / 10,000 tiers; trait rates match `reports/interest.json`; records load in `gx_field` |
| I5.7 | Game and tools on Rust | SM2 generates systems on demand (bundled region removed); galaxy chart over any distance; prototype galaxy map without Python; outer-disc rows |
| I5.8 | Python retired | `prototype/galaxy_lab` and its tests removed; README and PLAN updated |

## Consequences for SM2

Individual systems change: the M dwarf 4 ly from Sol will be a different star. Saves that name a generated
system (`travel_galaxy_system`) which no longer exists fall back to the home station, as they already do
for systems outside the bundled region. Sol is hand-made and unchanged.

## Results

| | Commit | Result |
|---|---|---|
| I5.1 | `8b9652a` | Density, arms, warp, IMF, multiples, stellar evolution golden against Python (stellar values within 6×10⁻⁷, from f32 tables). 8/8 census and multiple-system rows match. |
| I5.2 | `8d29d00` | 12/12 planet rows match (48 seeds against Python's 12). |
| I5.3 | `e3a9476` | 14/14 outer-system and gameplay rows match. Circumbinary planets (Python 1.01% on 8 seeds) checked over 300 seeds: 0.88% against Python's 0.78% over 60. |
| I5.4 | `3b6458b` | 8/8 world rows match. |
| I5.5 | `7232873` | 9/9 history and rogue rows match. 51 of 51 scorecard rows now match. |
| I5.6 | this commit | System record, history log, interest and `orbits v1` export in Rust. Rust's own table (54,721 systems, 3.9 s against Python's 20 s) gives 1.01% notable and 0.101% remarkable on 327,839 held-out systems. 71 of 72 trait rates match Python's table; metal-rich stars differ only because Python's seed 47 holds one metal-rich young association (without it Python has 3.42%, Rust 3.56%). A 25 ly region (164 systems) generates and loads in `gx_field` in 0.18 s; 50 ly has 1,228 systems (Python 1,259). |

| I5.7 | `ecc5a60`, `9ca4078`; SM2 `a5a9ef2` | SM2 generates the galaxy in Rust: 1,227 systems within 50 ly at start (0.9 s), and 25 ly around any system a ship reaches more than 15 ly from every charted region (new systems become jump destinations without disturbing the flight; recordings name their regions and replay exactly). The galaxy map runs on `GalaxyTools` (gx_gd) instead of Python; its overview is rebuilt by `just navigation` (36 s). The three outer-disc rows match: all 54 scorecard rows now do. |
| I5.8 | this commit | `prototype/galaxy_lab` and `prototype/tests` removed. The model description moved to `specs/generator-model.md`, Python's interest table to `data/reference/`; published reports stay in `reports/`. `just check` is Rust and Godot only. |

Commands: `just scorecard [group]` (about 4 minutes for all), `just interest`, `just navigation`, `gx_stats region RADIUS_LY OUTPUT`, `gx_stats map COMMAND …`.
