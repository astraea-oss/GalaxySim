"""Compare simulated outer-disc red-clump counts through GaiaUnlimited's survey window."""
from argparse import ArgumentParser
from bisect import bisect_right
from collections import defaultdict
from dataclasses import asdict, dataclass, replace
import gzip
import json
from math import atan2, cos, degrees, exp, floor, hypot, log, radians, sin, sqrt
from pathlib import Path
from random import Random
from statistics import mean, median

from .model import (BAR_ANGLE, DISCS, MODEL_VERSION, OUTER_DISK_EXTRA_SLOPE, POPULATIONS, SUN, Birth, OuterDiscProfile,
                    densities_from_bounds, disk_flare_factors, imf_cdf, initial_mass, sample_age,
                    thin_disc_age_tilt, thin_disc_iron_offset)
from .morphology import spiral_contrast, warp_amplitude, WARP_NODE
from .stellar import DATA, load_grid
from .structure_benchmark import is_red_clump

DATA_PATH = DATA / "outer_red_clump.json.gz"
RADIUS_BANDS = tuple(range(9, 14))
SECTOR_WIDTH = 30
MIN_COMPLETENESS = 0.60
ANCHOR_RADIUS = 9
HEIGHTS_PC = (0, 250, 550, 1000, 2000)


@dataclass(frozen=True)
class Trial:
    name: str
    outer_slope: float = OUTER_DISK_EXTRA_SLOPE
    arm_strength: float = 1.0
    arm_rotation: float = 0.0  # degrees
    warp_strength: float = 1.0
    warp_rotation: float = 0.0  # degrees


@dataclass(frozen=True)
class Cell:
    radius: float
    azimuth: float
    height: float
    model_angle: float
    distance: float
    observed: int
    completeness: tuple[float, float]
    destinations: tuple[tuple[int, float], ...]


def load_cells(path):
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        data = json.load(stream)
    nr, na, nz = data["shape"]
    start = data["radius_start_kpc"]
    solar = data["solar_radius_kpc"]
    offsets = [(-sqrt(3), 1 / 6), (0.0, 2 / 3), (sqrt(3), 1 / 6)]
    cells = []
    for index, (count, primary, alternate) in enumerate(data["cells"]):
        ir, remainder = divmod(index, na * nz)
        ia, iz = divmod(remainder, nz)
        radius = start + (ir + 0.5) / 4
        azimuth = (ia + 0.5) * 10
        angle = radians(azimuth)
        x, y = radius * cos(angle), radius * sin(angle)
        height = -2 + (iz + 0.5) / 4
        destinations = defaultdict(float)
        # Eight subcell points reduce bin-edge aliasing when scattering the
        # three Gaussian quadrature distances along the line of sight.
        for dr in (-0.0625, 0.0625):
            for da in (-2.5, 2.5):
                ax, ay = (radius + dr) * cos(radians(azimuth + da)), (radius + dr) * sin(radians(azimuth + da))
                for dz in (-0.0625, 0.0625):
                    for offset, weight in offsets:
                        stretch = 1 + offset * data["fractional_distance_error"]
                        rx, ry = (ax + solar) * stretch - solar, ay * stretch
                        ri = floor((hypot(rx, ry) - start) * 4)
                        ai = floor((degrees(atan2(ry, rx)) % 360) / 10)
                        zi = floor(((height + dz) * stretch + 2) * 4)
                        if 0 <= ri < nr and 0 <= zi < nz:
                            destinations[(ri * na + ai) * nz + zi] += weight / 8
        cells.append(Cell(radius, azimuth, height, atan2(y, -x), hypot(x + solar, y, height), count,
                          (primary, alternate), tuple(destinations.items())))
    return data, cells


def clump_fraction(grid, population_index, radius, height):
    """Importance-sample the birth masses that can evolve into red clump giants."""
    rng = Random(72)
    population = POPULATIONS[population_index]
    thin = population_index == 0
    tilt = thin_disc_age_tilt(radius) if thin else 0.0
    iron = thin_disc_iron_offset(radius) if thin else 0.0
    low = imf_cdf(0.65)
    span = imf_cdf(4.0) - low
    samples = 12288
    matches = 0
    for index in range(samples):
        age = sample_age(population_index, height, b"outer red clump", index, age_tilt=tilt)
        mass = initial_mass(low + span * (index + 0.5) / samples)
        feh = rng.gauss(population.mean_feh + iron, population.sigma_feh)
        birth = Birth((0, 0, 0), population_index, index, (radius, 0, height), mass, age, feh)
        matches += is_red_clump(grid.evolve(birth), feh)
    return span * matches / samples


def clump_number_fractions(cells):
    """Use the same age-at-height and stellar evolution as the generated disc."""
    grid = load_grid()
    fixed = tuple(clump_fraction(grid, population, 0, 0) for population in (1, 2))
    radii = sorted({cell.radius for cell in cells})
    thin = {radius: tuple(clump_fraction(grid, 0, radius * 1000, height) for height in HEIGHTS_PC)
            for radius in range(floor(radii[0]), floor(radii[-1]) + 2)}
    result = {}
    for radius in radii:
        lower = floor(radius)
        fraction = radius - lower
        weights = tuple(a * (1 - fraction) + b * fraction for a, b in zip(thin[lower], thin[lower + 1]))
        result[radius] = (weights, *fixed)
    return result


def intrinsic_counts(cells, fractions, trial, *, outer_disc=None):
    if outer_disc is None:
        outer_disc = OuterDiscProfile(slope=trial.outer_slope)
    arm_rotation = radians(trial.arm_rotation)
    warp_node = WARP_NODE + radians(trial.warp_rotation)
    cached = {}
    columns = {}
    for radius in fractions:
        pc = radius * 1000
        (thin, thick, halo, _) = densities_from_bounds(pc, 0, pc, 0, long_bar=False,
                                                       outer_disc=outer_disc)
        scales = [spec[1] * f / 1000 for spec, f in zip(DISCS, disk_flare_factors(pc, outer_disc=outer_disc))]
        columns[radius] = (thin, thick, halo), scales
    counts = []
    for cell in cells:
        radius, angle, z = cell.radius, cell.model_angle, cell.height
        key = (radius, angle)
        if key not in cached:
            arm = spiral_contrast(radius * 1000, angle - arm_rotation, SUN[0]) - 1
            warp = warp_amplitude(radius * 1000) * sin(angle - warp_node) / 1000
            cached[key] = 1 + trial.arm_strength * arm, trial.warp_strength * warp
        arms, warp = cached[key]
        (thin, thick, halo), (thin_height, thick_height) = columns[radius]
        weights, thick_fraction, halo_fraction = fractions[radius]
        depth = abs(z - warp)
        age_height = min(HEIGHTS_PC[-1], depth * DISCS[0][1] / thin_height)
        j = min(len(HEIGHTS_PC) - 2, bisect_right(HEIGHTS_PC, age_height) - 1)
        t = (age_height - HEIGHTS_PC[j]) / (HEIGHTS_PC[j + 1] - HEIGHTS_PC[j])
        thin_fraction = weights[j] * (1 - t) + weights[j + 1] * t
        disc = (thin * thin_fraction * arms * exp(-depth / thin_height) +
                thick * thick_fraction * exp(-abs(z) / thick_height))
        halo *= halo_fraction * (hypot(radius, 1) / hypot(radius, 1, z / 0.64))**2.8
        volume = radius * 0.25 * radians(10) * 0.25 * 1e9
        counts.append((disc + halo) * volume)
    return counts


def survey_expected(cells, intrinsic, mask):
    expected = [0.0] * len(cells)
    for cell, value in zip(cells, intrinsic):
        available = cell.distance > 0.7 and abs(cell.height) <= sqrt(3) / 2 * cell.distance
        selected = value * max(0.0, cell.completeness[mask]) if available else 0.0
        for destination, weight in cell.destinations:
            expected[destination] += selected * weight
    return expected


def in_survey_window(cell, mask, threshold, distance_limit):
    return (floor(cell.radius) in RADIUS_BANDS and cell.completeness[mask] >= threshold
            and cell.distance <= distance_limit and abs(cell.height) <= sqrt(3) / 2 * cell.distance)


def window_tallies(cells, expected, mask, threshold, distance_limit, *, height_at=None):
    totals = defaultdict(lambda: [0, 0.0, 0])
    coverage = defaultdict(int)
    for cell, prediction in zip(cells, expected):
        radius, sector = floor(cell.radius), int(cell.azimuth // SECTOR_WIDTH)
        if not in_survey_window(cell, mask, threshold, distance_limit):
            continue
        coverage[radius, sector] += 1
        height = cell.height if height_at is None else height_at(cell)
        height_band = floor(height * 2)
        row = totals[radius, sector, height_band]
        row[0] += cell.observed
        row[1] += prediction
        row[2] += 1
    observed, expected_anchor, _ = map(sum, zip(*(row for (r, _, _), row in totals.items()
                                                  if r == ANCHOR_RADIUS), strict=True))
    normalization = observed / expected_anchor
    sectors = defaultdict(lambda: [0, 0.0])
    by_height = []
    for (radius, sector, height), (observed, prediction, _) in totals.items():
        scaled = normalization * prediction
        sectors[radius, sector][0] += observed
        sectors[radius, sector][1] += scaled
        if observed >= 100:
            by_height.append((radius, sector, height, observed, scaled))
    return sectors, coverage, by_height


def tallies(cells, intrinsic, mask, threshold, distance_limit):
    return window_tallies(cells, survey_expected(cells, intrinsic, mask), mask, threshold, distance_limit)


def is_reserved(radius, sector):
    return radius in (11, 13) or sector % 2 == 1


def metrics(sectors, by_height):
    result = {}
    for reserved in (False, True):
        rows = [(radius, sector, n, m) for (radius, sector), (n, m) in sectors.items()
                if radius > ANCHOR_RADIUS and n >= 200 and is_reserved(radius, sector) == reserved]
        residuals = [log((m + 1) / (n + 1)) for _, _, n, m in rows]
        # Subtract the all-sector residual at that radius to isolate direction.
        ring_totals = defaultdict(lambda: [0, 0.0])
        for (radius, _), (n, m) in sectors.items():
            ring_totals[radius][0] += n
            ring_totals[radius][1] += m
        angular = [value - log((ring_totals[r][1] + 1) / (ring_totals[r][0] + 1))
                   for (r, _, _, _), value in zip(rows, residuals)]
        signs = [log((mz + 1) / (nz + 1)) - log((m + 1) / (n + 1))
                 for radius, sector, n, m in rows
                 for r, a, _, nz, mz in by_height if (r, a) == (radius, sector)]
        result["reserved" if reserved else "fit"] = {
            "sectors": len(rows), "fraction_low": mean(x < 0 for x in residuals),
            "median_ratio": exp(median(residuals)),
            "sector_log_rms": sqrt(mean(x*x for x in residuals)),
            "direction_log_rms": sqrt(mean(x*x for x in angular)),
            "vertical_log_rms": sqrt(mean(x*x for x in signs)),
        }
    return result


def trials():
    baseline = Trial(f"Model {MODEL_VERSION}")
    yield baseline
    yield replace(baseline, name="Model 24", outer_slope=0.227)
    for slope in (0.513, 0.0, -0.12, -0.24):
        if slope != baseline.outer_slope:
            yield replace(baseline, name=f"Outer-disc slope {slope:+.3f}", outer_slope=slope)
    for strength in (0.0, 0.5, 1.5):
        yield replace(baseline, name=f"Arm strength ×{strength:g}", arm_strength=strength)
    for angle in (-20, 20):
        yield replace(baseline, name=f"Arm rotation {angle:+}°", arm_rotation=angle)
    for strength in (0.0, 0.5, 1.5):
        yield replace(baseline, name=f"Warp strength ×{strength:g}", warp_strength=strength)
    for angle in (-20, 20):
        yield replace(baseline, name=f"Warp rotation {angle:+}°", warp_rotation=angle)


def summarize_sectors(sectors, coverage):
    return [{"radius_kpc": radius, "azimuth_paper_deg": [angle, angle + SECTOR_WIDTH],
             "observed": values[0], "predicted": round(values[1], 2),
             "covered_cells": coverage[radius, index], "reserved": is_reserved(radius, index)}
            for radius in RADIUS_BANDS for index, angle in enumerate(range(0, 360, SECTOR_WIDTH))
            for values in [sectors.get((radius, index), (None, 0.0))]]


def benchmark(path):
    source, cells = load_cells(path)
    fractions = clump_number_fractions(cells)
    result = []
    for trial in trials():
        intrinsic = intrinsic_counts(cells, fractions, trial)
        tests = []
        for name, mask, threshold, distance in (("main", 0, MIN_COMPLETENESS, 10), ("stricter", 0, 0.70, 8),
                                                ("alternate_grid", 1, MIN_COMPLETENESS, 10)):
            sectors, coverage, by_height = tallies(cells, intrinsic, mask, threshold, distance)
            tests.append({"test": name, **metrics(sectors, by_height)})
            if name == "main":
                direction_rows = summarize_sectors(sectors, coverage)
        result.append({"trial": asdict(trial), "scores": tests, "sectors": direction_rows})
    axes = {name: round((180 - degrees(BAR_ANGLE) - rotation) % 360, 2)
            for name, rotation in (("along, nearer", 0), ("across, farther", 90),
                                   ("along, farther", 180), ("across, nearer", 270))}
    return {"model_version": MODEL_VERSION, "anchor_radius_kpc": ANCHOR_RADIUS, "distance_limit_kpc": 10,
            "min_completeness": MIN_COMPLETENESS, "bar_directions_paper_deg": axes,
            "survey": {key: value for key, value in source.items() if key != "cells"},
            "results": result}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, default=DATA_PATH)
    parser.add_argument("--output", type=Path, default=Path("reports/outer-red-clump.json"))
    args = parser.parse_args()
    results = benchmark(args.reference)
    write_report(results, args.output)


def write_report(results, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(output)
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    page = output.with_suffix(".html")
    page.write_text(template.replace("<!-- RED_CLUMP_DATA -->", json.dumps(results, allow_nan=False)), encoding="utf-8")
    print(page)


if __name__ == "__main__":
    main()
