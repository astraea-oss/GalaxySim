"""Frozen values of the generator's deterministic formulas, for the Rust port (I5).

Each section writes inputs and Python's outputs to ``crates/<crate>/tests/golden_<name>.json``. The Rust
tests compare at a tolerance and keep these files after Python is retired, so regenerate only
deliberately, before the Python model is removed:

    python3 -m prototype.galaxy_lab.golden_generator
"""
import json
from math import cos, sin, tau
from pathlib import Path
from random import Random

from . import model, morphology, multiplicity, clusters

ROOT = Path(__file__).parents[2] / "crates"


def points(count, seed, radius_low, radius_high, height):
    rng = Random(seed)
    out = []
    for _ in range(count):
        r = rng.uniform(radius_low, radius_high)
        a = rng.uniform(0, tau)
        out.append((r * cos(a), r * sin(a), rng.uniform(-height, height)))
    return out


def galaxy():
    pts = points(300, 1, 0, 22000, 3000) + points(200, 2, 7500, 9000, 600) + points(60, 3, 0, 3000, 1500)
    cells = [tuple(int(v // model.CELL_PC) for v in p) for p in pts[::3]]
    structure_cells = [(int(x // 16), int(y // 16)) for x, y, _ in pts]
    plane = [(x, y) for x, y, _ in pts]
    masses = [10 ** (-2 + 4.3 * i / 199) for i in range(200)]
    return {
        "densities": [[list(p), list(model.densities(p))] for p in pts],
        "densities_smooth": [[list(p), list(model.densities(p, structured=False))] for p in pts[:100]],
        "cell_bounds": [[list(c), list(model.cell_density_bounds(tuple(a * 16 for a in c), tuple(a * 16 + 16 for a in c)))]
                        for c in cells],
        "disc_structure": [[list(c), list(morphology.disc_structure(*c, 16, model.SUN[0]))] for c in structure_cells],
        "arm_excess": [[x, y, morphology.arm_excess(x, y), morphology.arm_excess(x, y, morphology.GROUP_ARM_WIDTH)]
                       for x, y in plane],
        "arm_distance": [[x, y, morphology.arm_distance_squared(x, y),
                          morphology.arm_distance_squared(x, y, include_inferred=False)] for x, y in plane],
        "group_surface_density": [[x, y, clusters.group_surface_density(x, y)] for x, y in plane],
        "imf": [[m, model.imf_cdf(m)] for m in masses],
        "initial_mass": [[p / 1000, model.initial_mass(p / 1000)] for p in range(0, 1001, 7)],
        "primary_probability": [[m, multiplicity.primary_probability(m)] for m in masses],
        "mass_ratio_cdf": [[q / 20, m, multiplicity.mass_ratio_cdf(q / 20, m)] for q in range(21) for m in masses[::20]],
        "mardling_aarseth": [[q / 4, e / 10, multiplicity.mardling_aarseth_limit(q / 4, e / 10)]
                             for q in range(9) for e in range(10)],
        "radial": [[r, model.disk_equivalent_radius(r), *model.disk_flare_factors(r), model.thin_disc_iron_offset(r),
                    model.thin_disc_age_tilt(r)] for r in range(0, 25001, 125)],
        "birthrate": [[a / 10, model.thin_disc_birthrate(a / 10), model.thin_disc_scale_height(a / 10)] for a in range(0, 141)],
        "expected_systems_per_object": multiplicity.expected_systems_per_object(),
    }


def stars():
    from .stellar import load_grid

    grid = load_grid()
    rng = Random(11)
    out = []
    for index in range(3000):
        mass = 10 ** rng.uniform(-2, 2) if index % 3 else 10 ** rng.uniform(-1.3, 0.3)
        age = 10 ** rng.uniform(-3, 1.13)
        feh = rng.uniform(-2.6, 0.6) if index % 4 else rng.gauss(-0.05, 0.2)
        position = (rng.uniform(-9000, 9000), rng.uniform(-9000, 9000), rng.uniform(-500, 500))
        birth = model.Birth((0, 0, 0), 0, index, position, mass, age, feh)
        star = grid.evolve(birth)
        out.append([list(position), mass, age, feh, star.kind, star.mass, star.temperature, star.luminosity,
                    star.absolute_g, star.bp_rp, star.absolute_ks, star.phase])
    return out


def write(crate, name, data):
    path = ROOT / crate / "tests" / f"golden_{name}.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, allow_nan=False) + "\n", encoding="utf-8")
    print(path)


def main():
    write("gx_galaxy", "galaxy", galaxy())
    write("gx_galaxy", "stars", stars())


if __name__ == "__main__":
    main()
