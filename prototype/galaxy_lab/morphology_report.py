"""Regional geometry and group checks for the stellar report."""
import json
from math import cos, floor, hypot, pi, radians, sin, sqrt, tau
from statistics import NormalDist, mean, median

from .clusters import (GROUP_TILE_PC, central_formation_rate, disc_formation_rate, group_surface_density,
                       groups_in_sphere, groups_in_tile)
from .model import BAR_COS, BAR_SIN, CELL_PC, SUN
from .morphology import (ARMS, BAR_HALF_LENGTH_PC, CONTINUATIONS, FAR_MASER_X, FAR_MASER_Y, PAIRED_ARM_PATHS, WARP_NODE,
                         arm_distance_squared, disc_structure, perseus, warp_amplitude)
from .stellar import DATA


def maser_positions():
    reference = json.loads((DATA / "maser_spiral_reference.json").read_text(encoding="utf-8"))
    return [maser_position(longitude, latitude, parallax) for longitude, latitude, parallax, _ in reference["sources"]]


def maser_position(longitude, latitude, parallax):
    angle = radians(longitude)
    projected = 1000 * cos(radians(latitude)) / parallax
    return SUN[0] - projected * cos(angle), projected * sin(angle)


def arm_width_metrics(positions):
    distances = [sqrt(arm_distance_squared(x, y, include_inferred=False)) for x, y in positions
                 if 3500 <= hypot(x, y) <= 14000 and hypot(x - SUN[0], y) <= 10000]
    return {"count": len(distances), "median_widths": median(distances) if distances else None,
            "fraction_in_one_width": mean(distance <= 1 for distance in distances) if distances else None}


def perseus_geometry():
    """Compare only named targets at their observed directions, with distance errors."""
    reference = json.loads((DATA / "maser_spiral_reference.json").read_text(encoding="utf-8"))
    samples = reference["perseus_parallaxes"]
    probabilities = NormalDist()
    offsets = [probabilities.inv_cdf((index + 0.5) / 9) for index in range(9)]
    ridge = tuple(perseus.path())
    targets = []
    for longitude, latitude, parallax, error in samples:
        distances = []
        for offset in offsets:
            x, y = maser_position(longitude, latitude, parallax + error * offset)
            distances.append(min(hypot(x - a, y - b) for a, b in ridge))
        targets.append((longitude, mean(distances)))
    bands = []
    for low, high in ((30, 50), (50, 80), (80, 150), (150, 245)):
        distances = [distance for longitude, distance in targets if low <= longitude < high]
        bands.append({"longitude_deg": [low, high], "targets": len(distances),
                      "distance_pc": median(distances) if distances else None})
    return {"source": reference["source"], "bands": bands}


def map_arm_paths():
    arms = [{"name": arm.name, "points_pc": [[round(x), round(y)] for x, y in arm.path()]}
            for arm in ARMS]
    continuations = [{"name": arm.name, "points_pc": [[round(x), round(y)] for x, y, _ in arm.path()]}
                     for arm in CONTINUATIONS]
    continuations.extend({"name": name, "points_pc": [[round(x), round(y)] for x, y, _ in points]}
                         for name, _, points in PAIRED_ARM_PATHS)
    return arms, continuations


def map_groups(seed, limit_pc, min_mass):
    """Return generated groups in a face-on map footprint."""
    tiles = range(floor(-limit_pc / GROUP_TILE_PC), floor(limit_pc / GROUP_TILE_PC) + 1)
    for tx in tiles:
        for ty in tiles:
            for group in groups_in_tile(seed, (tx, ty)):
                x, y, _ = group.center_pc
                if group.target_mass >= min_mass and hypot(x, y) <= limit_pc:
                    yield group


def group_centres(seed, limit_pc, min_mass=800):
    for group in map_groups(seed, limit_pc, min_mass):
        x, y, _ = group.center_pc
        yield [round(x), round(y), group.association]


def expected_arm_balance():
    """Integrate the young-group model in equal-angle sectors, independent of the seed."""
    bands = []
    for low, high in ((0, 4000), (4000, 8000), (8000, 12000), (12000, 16000)):
        sectors = [0.0] * 12
        for radial in range(low, high, 200):
            radius = radial + 100
            for index in range(120):
                angle = (index + 0.5) * tau / 120
                sectors[index // 10] += radius * group_surface_density(radius * cos(angle), radius * sin(angle))
        total = sum(sectors)
        bands.append({"radius_pc": [low, high], "far_fraction": sum(sectors[3:9]) / total,
                      "sector_fractions": [sector / total for sector in sectors]})
    return bands


def morphology_report(seed):
    arms, continuations = map_arm_paths()

    rings = []
    for radius in (5000, round(SUN[0]), 12000, 14000, 16000):
        values = []
        for step in range(720):
            theta = step * tau / 720
            x, y = radius * cos(theta), radius * sin(theta)
            values.append(disc_structure(floor(x / CELL_PC), floor(y / CELL_PC), CELL_PC, SUN[0])[0])
        rings.append({"radius_pc": radius, "mean_arm_factor": mean(values),
                      "peak_to_trough": max(values) / min(values), "warp_peak_pc": warp_amplitude(radius)})

    # Lada & Lada (2003) estimate the rate of embedded clusters within 2 kpc.
    local_checks = []
    for check_seed in (42, 43, 44):
        embedded = sum(not group.association and group.age_gyr < 0.003
                       and hypot(group.center_pc[0] - SUN[0], group.center_pc[1]) <= 2000
                       for group in groups_in_sphere(check_seed, SUN, 2100))
        local_checks.append(embedded / (4 * pi * 3))
    summary = {"rings": rings, "compact_cluster_rate": mean(local_checks),
               "compact_cluster_rate_reference": [2, 4]}

    centres = list(group_centres(seed, 16000))
    cut = []
    for radius in range(-16000, 16001, 100):
        x, y = radius * cos(WARP_NODE + pi / 2), radius * sin(WARP_NODE + pi / 2)
        _, height = disc_structure(floor(x / CELL_PC), floor(y / CELL_PC), CELL_PC, SUN[0])
        cut.append([radius, round(height, 2)])
    observed = maser_positions()
    summary["arm_alignment"] = {
        "masers": arm_width_metrics(observed),
        "groups": arm_width_metrics((x, y) for x, y, _ in centres),
    }
    summary["perseus_geometry"] = perseus_geometry()
    step_pc = 10
    annuli = [(r, (disc_formation_rate(r) + central_formation_rate(r)) * tau * r * step_pc / 1e6)
              for r in range(step_pc // 2, 30000, step_pc)]
    summary["formation_rate"] = {
        "total_msun_per_year": sum(rate for _, rate in annuli),
        "inner_dip_fraction": sum(rate for radius, rate in annuli if 1000 <= radius < 4000)
                              / sum(rate for _, rate in annuli),
        "reference_total_msun_per_year": [2.0, 0.7],
    }
    summary["far_side"] = {"groups": sum(x < 0 for x, _, _ in centres), "total": len(centres)}
    summary["arm_balance"] = expected_arm_balance()
    return summary, {"arms": arms, "continuations": continuations,
                     "group_centres": centres, "warp_cut_pc": cut,
                     "maser_centres": [[round(x), round(y)] for x, y in observed],
                     "far_maser_pc": [round(FAR_MASER_X), round(FAR_MASER_Y)],
                     "bar_pc": [[round(sign * BAR_HALF_LENGTH_PC * BAR_COS), round(sign * BAR_HALF_LENGTH_PC * BAR_SIN)]
                                for sign in (-1, 1)]}
