"""Export overview samples and guides for the procedural galaxy's 3D map."""
from argparse import ArgumentParser
from base64 import b64encode
from collections import Counter, defaultdict
import json
from math import atan, cos, floor, hypot, log1p, pi, sqrt
from pathlib import Path
from random import Random
from tempfile import NamedTemporaryFile

from .model import (BAR_COS, BAR_HEIGHT_PC, BAR_SIN, BULGE_SCALES_PC, CELL_PC, DISCS,
                    HALO_CORE_PC, MODEL_VERSION, SUN, densities, disk_flare_factors, long_bar_profile)
from .morphology import BAR_HALF_LENGTH_PC, FAR_MASER_X, FAR_MASER_Y, disc_structure
from .inspection import group_record, star_record
from .morphology_report import map_arm_paths, map_groups
from .nebulae import can_host_nebula, emission_nebula, massive_members
from .sectors import (BRIGHT_LIMIT_LSUN, MIN_BRIGHT_GROUP_MASS, build_octree, diffuse_bright_candidates,
                      diffuse_sector_light, retain_bright, sector_key, young_light_per_mass)
from .stellar import load_grid

MAP_RADIUS_PC = 22000
SECTOR_SIZE_PC = 250
GRID_SIZE = 128
HALO_CUTOFF_PC = 15000
POPULATION_NAMES = ("Thin disc", "Thick disc", "Stellar halo", "Bulge", "Long bar")
DEFAULT_OUTPUT = Path(__file__).resolve().parent.parent / "galaxy_map" / "galaxy_navigation.json"


def halo_column_depth(scale):
    """Integrate the halo profile over the heights shown in the overview."""
    angle = atan(HALO_CUTOFF_PC / scale)
    intervals = 24
    step = angle / intervals
    # Substituting z = scale * tan(theta) leaves a smooth cos**0.8 integral.
    weighted = sum((4 if i % 2 else 2) * cos(i * step)**0.8 for i in range(1, intervals))
    return 2 * scale * step / 3 * (1 + cos(angle)**0.8 + weighted)


def column_components(x, y):
    radius = hypot(x, y)
    thin, thick, halo, central = densities((x, y, 0), structured=False)
    arm_factor, warp = disc_structure(floor(x / CELL_PC), floor(y / CELL_PC), CELL_PC, SUN[0])
    thin_flare, thick_flare = disk_flare_factors(radius)
    thin_scale, thick_scale = DISCS[0][1] * thin_flare, DISCS[1][1] * thick_flare
    halo_scale = 0.64 * hypot(radius, HALO_CORE_PC)
    bar = long_bar_profile(BAR_COS * x + BAR_SIN * y, -BAR_SIN * x + BAR_COS * y, 0)
    weights = (2 * thin * arm_factor * thin_scale, 2 * thick * thick_scale,
               halo * halo_column_depth(halo_scale),
               (central - bar) * BULGE_SCALES_PC[2] * sqrt(2 * pi), 2 * bar * BAR_HEIGHT_PC)
    return weights, thin_scale, thick_scale, halo_scale, warp


def sample_height(rng, component, column):
    _, thin_scale, thick_scale, halo_scale, warp = column
    if component == 0:
        return warp + rng.choice((-1, 1)) * rng.expovariate(1 / thin_scale)
    if component == 1:
        return rng.choice((-1, 1)) * rng.expovariate(1 / thick_scale)
    if component == 2:
        # This Student-t draw has the halo profile's vertical falloff at fixed R.
        while True:
            height = halo_scale * rng.gauss(0, 1) / sqrt(rng.gammavariate(0.9, 2))
            if abs(height) <= HALO_CUTOFF_PC:
                return height
    if component == 3:
        return rng.gauss(0, BULGE_SCALES_PC[2])
    return rng.choice((-1, 1)) * rng.expovariate(1 / BAR_HEIGHT_PC)


def navigation_data(seed):
    rng = Random(seed)
    step = 2 * MAP_RADIUS_PC / GRID_SIZE
    cells = []
    for row in range(GRID_SIZE):
        y = MAP_RADIUS_PC - (row + 0.5) * step
        for col in range(GRID_SIZE):
            x = -MAP_RADIUS_PC + (col + 0.5) * step
            radius = hypot(x, y)
            taper = min(1, max(0, (MAP_RADIUS_PC - radius) / 1200))
            column = column_components(x, y) if taper else None
            cells.append((x, y, sum(column[0]) * taper if column else 0, column))
    glow = b64encode(bytes(round(255 * min(1, log1p(weight) / log1p(800000)))
                           for _, _, weight, _ in cells)).decode("ascii")
    cloud = []
    population_counts = Counter()
    for x, y, _, column in rng.choices(cells, weights=[weight for _, _, weight, _ in cells], k=19000):
        x += rng.uniform(-0.5, 0.5) * step
        y += rng.uniform(-0.5, 0.5) * step
        if hypot(x, y) <= MAP_RADIUS_PC:
            weights = column[0]
            component = rng.choices(range(len(weights)), weights=weights)[0]
            cloud.append([round(x), round(y), round(sample_height(rng, component, column)), rng.randrange(4)])
            population_counts[POPULATION_NAMES[component]] += 1
    arms, continuations = map_arm_paths()
    groups, nebulae, index = sector_catalogue(seed)
    return {"model_version": MODEL_VERSION, "seed": str(seed), "sun_pc": SUN[:2], "sun_height_pc": SUN[2],
            "radius_pc": MAP_RADIUS_PC, "sector_pc": SECTOR_SIZE_PC,
            "grid_size": GRID_SIZE, "glow": glow, "cloud_dimensions": 3, "cloud_pc": cloud,
            "cloud_population_counts": dict(population_counts),
            "groups": groups, "nebulae": nebulae, "sector_index": index,
            "arms": arms, "continuations": continuations,
            "bar_pc": [[round(sign * BAR_HALF_LENGTH_PC * BAR_COS), round(sign * BAR_HALF_LENGTH_PC * BAR_SIN)]
                       for sign in (-1, 1)],
            "far_maser_pc": [round(FAR_MASER_X), round(FAR_MASER_Y)]}


def sector_catalogue(seed):
    grid = load_grid()
    light = diffuse_sector_light(grid, column_components, MAP_RADIUS_PC)
    young_light = young_light_per_mass(grid)
    bright = defaultdict(list)
    groups = []
    nebulae = []
    for group in map_groups(seed, MAP_RADIUS_PC, min_mass=0):
        indexed = group.target_mass >= MIN_BRIGHT_GROUP_MASS
        if indexed:
            groups.append(group_record(group))
        hosts_nebula = can_host_nebula(group)
        scanned = indexed or hosts_nebula
        members = tuple(massive_members(group, grid)) if scanned else ()
        if hosts_nebula and (nebula := emission_nebula(group, members)) is not None:
            nebulae.append(nebula)
        for birth, star in members:
            if (star.luminosity or 0.0) >= BRIGHT_LIMIT_LSUN:
                record = star_record(birth, star)
                retain_bright(bright[sector_key(record["pc"])], record)
        key = sector_key(group.center_pc)
        age_index = floor(group.age_gyr * 500)
        group_light = group.target_mass * young_light[age_index][int(scanned)]
        group_light += sum(star.luminosity or 0.0 for _, star in members)
        light[key] = light.get(key, 0.0) + group_light
    for birth, star in diffuse_bright_candidates(seed, grid, column_components, MAP_RADIUS_PC, light):
        record = star_record(birth, star)
        retain_bright(bright[sector_key(record["pc"])], record)
    return groups, nebulae, build_octree(light, bright)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    if not 0 <= args.seed < 2**64:
        parser.error("--seed must be an unsigned 64-bit integer")
    data = navigation_data(args.seed)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    file = NamedTemporaryFile(mode="w", encoding="utf-8", dir=args.output.parent,
                              prefix=".galaxy-navigation-", delete=False)
    temporary = Path(file.name)
    try:
        with file:
            json.dump(data, file, separators=(",", ":"))
            file.write("\n")
        temporary.replace(args.output)
    finally:
        temporary.unlink(missing_ok=True)
    print(f"{args.output} · Model {data['model_version']} · {len(data['groups']):,} young groups"
          f" · {len(data['nebulae']):,} nebulae")


if __name__ == "__main__":
    main()
