"""Inspect real generated objects in a spherical neighbourhood."""
from argparse import ArgumentParser
from collections import Counter
from heapq import heappush, heapreplace
import json
from math import floor, hypot, isfinite
from statistics import median

from .clusters import groups_in_sphere
from .model import CELL_PC, MODEL_VERSION, SUN, neighbourhood
from .morphology import disc_structure
from .nebulae import MAX_NEBULA_RADIUS_PC, can_host_nebula, emission_nebula, massive_members
from .sectors import HIGHEST_PER_SECTOR, brightest, retain_bright
from .stellar import KIND_ORDER, load_grid

MAX_MARKERS_PER_TYPE = 400


def group_record(group):
    return {
        "id": ":".join(map(str, group.id)),
        "kind": "Association" if group.association else "Compact cluster",
        "pc": [round(value, 5) for value in group.center_pc],
        "target_mass": round(group.target_mass, 3),
        "age_gyr": round(group.age_gyr, 6),
        "feh": round(group.feh, 3),
        "radius_pc": round(group.radius_pc, 3),
    }


def star_record(birth, star):
    return {
        "id": ":".join(map(str, birth.id)),
        "kind": star.kind,
        "pc": [round(value, 6) for value in birth.position_pc],
        "mass": round(star.mass, 5),
        "birth_mass": round(birth.initial_mass, 5),
        "age_gyr": round(birth.age_gyr, 6),
        "feh": round(birth.feh, 3),
        "temperature": round(star.temperature) if star.temperature is not None else None,
        "luminosity": star.luminosity,
        "absolute_g": star.absolute_g,
        "group_id": ":".join(map(str, birth.group_id)) if birth.group_id is not None else None,
    }


def region_data(seed, centre, radius):
    grid = load_grid()
    counts = Counter()
    marker_heaps = {kind: [] for kind in KIND_ORDER}
    ages = []
    total_mass = 0.0
    total_light = 0.0
    luminous = []
    for sequence, birth in enumerate(neighbourhood(seed, radius, centre)):
        star = grid.evolve(birth)
        counts[star.kind] += 1
        ages.append(birth.age_gyr)
        total_mass += star.mass
        light = star.luminosity or 0.0
        total_light += light
        if light > 0 and (len(luminous) < HIGHEST_PER_SECTOR or light >= luminous[0][0]):
            retain_bright(luminous, star_record(birth, star))
        distance = hypot(*(a - b for a, b in zip(birth.position_pc, centre)))
        heap = marker_heaps[star.kind]
        if len(heap) < MAX_MARKERS_PER_TYPE:
            heappush(heap, (-distance, sequence, birth, star))
        elif distance < -heap[0][0]:
            heapreplace(heap, (-distance, sequence, birth, star))
    markers = [star_record(birth, star) for kind in KIND_ORDER
               for _, _, birth, star in sorted(marker_heaps[kind], reverse=True)]
    groups = []
    nebulae = []
    for group in groups_in_sphere(seed, centre, radius + MAX_NEBULA_RADIUS_PC):
        distance = hypot(*(a - b for a, b in zip(group.center_pc, centre)))
        if distance <= radius:
            groups.append(group_record(group))
        if distance <= radius + group.radius_pc + MAX_NEBULA_RADIUS_PC and can_host_nebula(group):
            nebula = emission_nebula(group, massive_members(group, grid))
            if nebula and hypot(*(a - b for a, b in zip(nebula["pc"], centre))) <= radius + nebula["radius_pc"]:
                nebulae.append(nebula)
    return {"model_version": MODEL_VERSION, "seed": str(seed), "centre_pc": centre,
            "radius_pc": radius, "marker_limit_per_type": MAX_MARKERS_PER_TYPE,
            "counts": {kind: counts[kind] for kind in KIND_ORDER},
            "median_age_gyr": median(ages) if ages else None, "mass": total_mass,
            "stars": markers, "groups": groups, "nebulae": nebulae,
            "luminosity_lsun": total_light, "bright_stars": brightest(luminous)}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--centre", nargs=2, type=float, required=True)
    parser.add_argument("--height", type=float)
    parser.add_argument("--radius", type=float, default=10)
    args = parser.parse_args()
    x, y = args.centre
    if not 0 <= args.seed < 2**64:
        parser.error("seed must be an unsigned 64-bit integer")
    if not all(isfinite(value) for value in (x, y)) or hypot(x, y) > 22000:
        parser.error("coordinates must be within the map boundary")
    if not 0 < args.radius <= 20:
        parser.error("radius must be in (0, 20] pc")
    height = args.height
    if height is None:
        _, height = disc_structure(floor(x / CELL_PC), floor(y / CELL_PC), CELL_PC, SUN[0])
    elif not isfinite(height) or abs(height) > 20000:
        parser.error("height must be finite and within 20000 pc of the plane")
    print(json.dumps(region_data(args.seed, (x, y, height), args.radius),
                     separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
