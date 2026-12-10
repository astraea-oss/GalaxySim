"""Octree of estimated bolometric light and generated bright-star candidates."""
from argparse import ArgumentParser
from functools import lru_cache
from heapq import heappush, heapreplace
import json
from math import atan, cos, erf, exp, floor, hypot, isfinite, sqrt
from pathlib import Path
from random import Random

from .model import (
    BAR_HEIGHT_PC, BULGE_SCALES_PC, CELL_PC, POPULATIONS, YOUNG_GROUP_AGE_GYR, Birth,
    cell_births, initial_mass, sample_age, thin_disc_age_tilt, thin_disc_iron_offset,
)
from .nebulae import MASSIVE_BIRTH_MASS

LEAF_PC = 2000
ROOT_PC = 64000
ROOT_MIN = -ROOT_PC // 2
DEPTH = 5
HIGHEST_PER_SECTOR = 8
BRIGHT_LIMIT_LSUN = 100.0
MIN_BRIGHT_GROUP_MASS = 1300.0


def sector_key(point):
    return tuple(floor(axis / LEAF_PC) for axis in point)


def retain_bright(heap, record, limit=HIGHEST_PER_SECTOR):
    entry = record["luminosity"], record["id"], record
    if len(heap) < limit:
        heappush(heap, entry)
    elif entry[:2] > heap[0][:2]:
        heapreplace(heap, entry)


def brightest(heap):
    return [record for _, _, record in sorted(heap, reverse=True)]


def exponential_cdf(height, scale):
    return 0.5 * exp(height / scale) if height <= 0 else 1 - 0.5 * exp(-height / scale)


@lru_cache(maxsize=8192)
def halo_integral(lower, upper, scale):
    lower = max(-15000, lower)
    upper = min(15000, upper)
    if lower >= upper:
        return 0.0
    start, finish = atan(lower / scale), atan(upper / scale)
    step = (finish - start) / 8
    values = [cos(start + index * step)**0.8 for index in range(9)]
    return scale * step / 3 * (values[0] + values[-1] + 4 * sum(values[1::2]) + 2 * sum(values[2:-1:2]))


def light_in_column(column, luminosity, z0, z1):
    weights, thin, thick, halo, warp = column
    fractions = (
        exponential_cdf(z1 - warp, thin) - exponential_cdf(z0 - warp, thin),
        exponential_cdf(z1, thick) - exponential_cdf(z0, thick),
        halo_integral(z0, z1, halo) / halo_integral(-15000, 15000, halo),
        0.5 * (erf(z1 / (sqrt(2) * BULGE_SCALES_PC[2])) - erf(z0 / (sqrt(2) * BULGE_SCALES_PC[2]))),
        exponential_cdf(z1, BAR_HEIGHT_PC) - exponential_cdf(z0, BAR_HEIGHT_PC),
    )
    return sum(weight * fraction * light for weight, fraction, light in zip(weights, fractions, luminosity))


def mean_luminosity(grid, population, radius, samples=8192):
    """Population-synthesis estimate per object in the diffuse density law."""
    rng = Random(721)
    profile = POPULATIONS[population]
    thin = population == 0
    tilt = thin_disc_age_tilt(radius) if thin else 0.0
    iron = thin_disc_iron_offset(radius) if thin else 0.0
    total = 0.0
    for index in range(samples):
        # Approximate the column mix with ages drawn at representative heights.
        height = rng.expovariate(1 / 300) if thin else 0.0
        age = sample_age(population, height, b"sector light", index, age_tilt=tilt)
        if age >= YOUNG_GROUP_AGE_GYR:
            birth = Birth((0, 0, 0), population, index, (radius, 0, height),
                          initial_mass((index + rng.random()) / samples), age,
                          rng.gauss(profile.mean_feh + iron, profile.sigma_feh))
            total += grid.evolve(birth).luminosity or 0.0
    return total / samples


def young_light_per_mass(grid):
    """Return all-star and low-mass light per unit initial mass by age."""
    masses = [initial_mass((index + 0.5) / 4096) for index in range(4096)]
    mass_sum = sum(masses)
    result = []
    for myr in range(1, 32, 2):
        all_light = faint_light = 0.0
        for index, mass in enumerate(masses):
            birth = Birth((0, 0, 0), 0, index, (0, 0, 0), mass, myr / 1000, -0.05)
            light = grid.evolve(birth).luminosity or 0.0
            all_light += light
            if mass < MASSIVE_BIRTH_MASS:
                faint_light += light
        result.append((all_light / mass_sum, faint_light / mass_sum))
    return result


def diffuse_sector_light(grid, column_at, radius):
    fixed = [mean_luminosity(grid, population, 0) for population in (1, 2, 3)]
    thin = [mean_luminosity(grid, 0, kpc * 1000) for kpc in range(0, 23, 2)]
    limit = round(radius / LEAF_PC)
    result = {}
    for ix in range(-limit, limit):
        for iy in range(-limit, limit):
            columns = []
            for x_offset, y_offset in ((.25, .25), (.25, .75), (.75, .25), (.75, .75)):
                x, y = (ix + x_offset) * LEAF_PC, (iy + y_offset) * LEAF_PC
                radial = hypot(x, y)
                if radial < radius:
                    index = min(len(thin) - 2, floor(radial / 2000))
                    t = radial / 2000 - index
                    luminosity = (thin[index] * (1 - t) + thin[index + 1] * t, *fixed, fixed[-1])
                    columns.append((column_at(x, y), luminosity))
            for iz in range(-10, 10):
                lum = sum(light_in_column(column, luminosity, iz * LEAF_PC, (iz + 1) * LEAF_PC)
                          for column, luminosity in columns) * LEAF_PC**2 / 4
                if lum > 0:
                    result[ix, iy, iz] = lum
    return result


def diffuse_bright_candidates(seed, grid, column_at, radius, sectors):
    """Sample real generated cells in the disc and across the indexed volume."""
    limit = round(radius / LEAF_PC)
    rng = Random(seed ^ 0x4C756D696E6F7573)
    cells = set()
    for ix in range(-limit, limit):
        for iy in range(-limit, limit):
            for height_offset in (0, -500, 500):
                x = (ix + rng.uniform(0.14, 0.86)) * LEAF_PC
                y = (iy + rng.uniform(0.14, 0.86)) * LEAF_PC
                if hypot(x, y) >= radius:
                    continue
                warp = column_at(x, y)[-1]
                cells.add((floor(x / CELL_PC), floor(y / CELL_PC), floor((warp + height_offset) / CELL_PC)))
    for sector in sorted(sectors):
        for _ in range(2):
            point = tuple((axis + rng.random()) * LEAF_PC for axis in sector)
            if hypot(*point[:2]) < radius:
                cells.add(tuple(floor(axis / CELL_PC) for axis in point))
    for cell in sorted(cells):
        for birth in cell_births(seed, cell):
            if birth.initial_mass >= 0.8:
                star = grid.evolve(birth)
                if (star.luminosity or 0.0) >= BRIGHT_LIMIT_LSUN:
                    yield birth, star


def build_octree(light, candidates):
    """Encode [light, children] at branches and [light, star records] at leaves."""
    indexed = {key: [round(light.get(key, 0.0), 3), brightest(candidates.get(key, []))]
               for key in light.keys() | candidates.keys()}
    for _ in range(DEPTH - 1):
        parents = {}
        for key, node in indexed.items():
            parent_key = tuple(axis // 2 for axis in key)
            children = parents.setdefault(parent_key, [None] * 8)
            children[(key[0] % 2) | (key[1] % 2) << 1 | (key[2] % 2) << 2] = node
        indexed = {key: [round(sum(node[0] for node in children if node is not None), 3), children]
                   for key, children in parents.items()}
    # The signed cells straddle zero. The last subdivision combines the eight
    # root octants when the side length reaches the full map.
    octants = [None] * 8
    if any(any(not -1 <= axis <= 0 for axis in key) for key in indexed):
        raise ValueError("occupied sectors exceed the octree bounds")
    for key, node in indexed.items():
        ix, iy, iz = key
        octants[(ix + 1) | (iy + 1) << 1 | (iz + 1) << 2] = node
    return {"root_min_pc": ROOT_MIN, "root_size_pc": ROOT_PC, "leaf_size_pc": LEAF_PC,
            "root": [round(sum(node[0] for node in octants if node is not None), 3), octants]}


def sector_at(index, point):
    size = index["root_size_pc"]
    lower = [index["root_min_pc"]] * 3
    if not all(lo <= axis < lo + size for axis, lo in zip(point, lower)):
        return None
    node = index["root"]
    while node is not None and size > index["leaf_size_pc"]:
        size //= 2
        child = 0
        for axis in range(3):
            if point[axis] >= lower[axis] + size:
                lower[axis] += size
                child |= 1 << axis
        node = node[1][child]
    if node is None:
        return None
    return {"lower_pc": lower, "edge_pc": size, "estimated_luminosity_lsun": node[0], "bright_stars": node[1]}


def nearby_bright(index, point, radius):
    lower = (index["root_min_pc"],) * 3
    size = index["root_size_pc"]
    leaf_size = index["leaf_size_pc"]
    stack = [(index["root"], lower, size)]
    result = []
    while stack:
        node, low, edge = stack.pop()
        if node is None or hypot(*(max(lo - axis, axis - lo - edge, 0)
                                    for axis, lo in zip(point, low))) > radius:
            continue
        if edge == leaf_size:
            result.extend(star for star in node[1] if hypot(*(a - b for a, b in zip(star["pc"], point))) <= radius)
        else:
            half = edge // 2
            stack.extend((child, tuple(lo + half * ((i >> axis) & 1) for axis, lo in enumerate(low)), half)
                         for i, child in enumerate(node[1]))
    return sorted(result, key=lambda star: (star["luminosity"], star["id"]), reverse=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--map", type=Path, default=Path(__file__).resolve().parent.parent / "galaxy_map/galaxy_navigation.json")
    parser.add_argument("--point", type=float, nargs=3, required=True, metavar=("X", "Y", "Z"))
    parser.add_argument("--radius", type=float, help="Also query the indexed bright stars within this radius in pc.")
    args = parser.parse_args()
    if not all(isfinite(axis) for axis in args.point):
        parser.error("coordinates must be finite")
    if args.radius is not None and (not isfinite(args.radius) or args.radius <= 0):
        parser.error("radius must be finite and positive")
    data = json.loads(args.map.read_text(encoding="utf-8"))
    index = data["sector_index"]
    result = {"seed": data["seed"], "model_version": data["model_version"], "sector": sector_at(index, args.point)}
    if args.radius is not None:
        result["nearby_bright_stars"] = nearby_bright(index, args.point, args.radius)
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
