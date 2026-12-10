"""Fit an experimental outer disc to Chiu and test it against the other references."""
from argparse import ArgumentParser
from dataclasses import asdict, replace
from functools import lru_cache
import json
from math import expm1, log, sqrt
from pathlib import Path
from statistics import mean, median

from .model import (DEFAULT_OUTER_DISC, MODEL_VERSION, SOLAR_CALIBRATION_RADIUS_PC, SUN, OuterDiscProfile,
                    neighbourhood, smooth_radial_distance)
from .outer_red_clump import DATA_PATH, MIN_COMPLETENESS, Trial, clump_number_fractions, intrinsic_counts, load_cells
from .outer_red_clump import metrics, tallies
from .stellar import VISIBLE_STARS, load_grid
from .structure_benchmark import (OUTER_MASS_FIT_RADII, OUTER_REFERENCE_PATH, REFERENCE_PATH, REMNANTS,
                                  TRANSITION_REFERENCE_PATH, population_weights, ring_mass, surface_density,
                                  young_mass_fractions)

SAMPLE_RADII_PC = (9500, 12000, 14500)
NEIGHBOURHOOD_PC = 40
SEEDS = (42, 43, 44)
LIVING_STARS = VISIBLE_STARS - REMNANTS
GENTLE_BREAK_WIDTH_PC = 1500
BAR_END_FIT_RADII_PC = (5100, 5400)
RED_CLUMP_WINDOWS = (("Main", 0, MIN_COMPLETENESS, 10), ("Stricter", 0, 0.70, 8),
                     ("Alternate completeness", 1, MIN_COMPLETENESS, 10))


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def fit_profile(predict, targets):
    """Search two slopes around a fixed 11 kpc break with nested grids."""
    def loss(profile):
        return mean(log(predict(radius, "living_mass", profile) / reference) ** 2
                    for radius, reference in targets)

    best = OuterDiscProfile(slope=0.0, far_slope=0.0)
    for step in (0.2, 0.04, 0.008, 0.0016):
        near, far = best.slope, best.far_slope
        # A slope correction above -1 retains a declining diffuse disc.
        best = min((OuterDiscProfile(slope=near + i * step, far_slope=far + j * step)
                    for i in range(-5, 6) for j in range(-5, 6)
                    if near + i * step > -0.9 and far + j * step > -0.9), key=loss)
    return best


def log_curvature(points):
    """Log density above the line through the endpoints on a semilog plot."""
    start, first = points[0]
    end, last = points[-1]
    decline = log(last / first)
    return {r: log(value / first) - (r - start) / (end - start) * decline for r, value in points}


def average_declines(points):
    centre = len(points) // 2
    return [-expm1(log(b / a) / ((hi - lo) / 1000))
            for (lo, a), (hi, b) in ((points[0], points[centre]), (points[centre], points[-1]))]


def fit_gentle_profile(predict, chiu):
    """Match the bend after removing the overall density level and decline."""
    start, end = chiu[0][0], chiu[-1][0]
    template = replace(DEFAULT_OUTER_DISC, break_width_pc=GENTLE_BREAK_WIDTH_PC)
    outer_distance = smooth_radial_distance(end - SUN[0] - SOLAR_CALIBRATION_RADIUS_PC)
    break_distance = smooth_radial_distance(end - template.break_pc, template.break_width_pc)
    target = log_curvature(chiu)
    radii = (start, *sorted(OUTER_MASS_FIT_RADII), end)

    def profile(slope):
        # Keep the effective radius, and therefore the density, at the last
        # measured point fixed. The solar anchor is part of the generator.
        far_slope = slope + (DEFAULT_OUTER_DISC.slope - slope) * outer_distance / break_distance
        return replace(template, slope=slope, far_slope=far_slope)

    def loss(candidate):
        bend = log_curvature([(r, predict(r, "living_mass", candidate)) for r in radii])
        return mean((bend[r] - target[r]) ** 2 for r in OUTER_MASS_FIT_RADII)

    best = template
    for step in (0.1, 0.02, 0.004, 0.0008):
        slopes = [best.slope + i * step for i in range(-5, 6)]
        best = min((profile(slope) for slope in slopes if slope <= DEFAULT_OUTER_DISC.slope), key=loss)
    return best


def fit_lower_density_bend(predict, gentle, chiu, lian, imig):
    """Adjust the density decline without changing the size of the slope break."""
    def loss(profile):
        def error(points, attribute):
            return mean(log(predict(r, attribute, profile) / value) ** 2
                        for r, value in points if r in OUTER_MASS_FIT_RADII)

        # Give living-star mass and mass including remnants equal weight.
        living = error(chiu, "living_mass")
        total = mean(error(points, "total_mass") for points in (lian, imig))
        return mean((living, total))

    def profile(extra):
        return replace(gentle, slope=gentle.slope + extra, far_slope=gentle.far_slope + extra)

    best = 0.0
    for step in (0.05, 0.01, 0.002):
        best = min((best + step * i for i in range(-5, 6) if best + step * i >= 0),
                   key=lambda extra: loss(profile(extra)))
    return replace(profile(best), rejoin_outer_disc=True)


def bar_end_check(reference, directional_mass, predict, transitions):
    rows = [point for point in reference["points"] if point["radius_pc"] in BAR_END_FIT_RADII_PC]

    def loss(dip_scale):
        profile = replace(DEFAULT_OUTER_DISC, bar_end_dip_scale=dip_scale)
        return mean(log(value / point[axis]) ** 2 for point in rows for axis, value in
                    zip(("along", "across"), directional_mass(point["radius_pc"], profile), strict=True))

    fitted_scale = min((i / 100 for i in range(101)), key=loss)
    trial = replace(DEFAULT_OUTER_DISC, bar_end_dip_scale=fitted_scale)
    profiles = DEFAULT_OUTER_DISC, trial
    directions = [{"radius_pc": point["radius_pc"], "reference": [point["along"], point["across"]],
                   "simulation": [directional_mass(point["radius_pc"], p) for p in profiles]}
                  for point in rows]
    ring_radius = 5500
    ring_checks = {}
    for name, attribute in (("chiu", "living_mass"), ("lian", "total_mass")):
        estimate = transitions[name]
        value = next(value for r, value, _ in estimate["points"] if r == ring_radius)
        ring_checks[name] = {"source": estimate["source"], "reference": value,
                             "simulation": [predict(ring_radius, attribute, p) for p in profiles]}
    return {"dip_scale": fitted_scale, "source": reference["source"], "directions": directions,
            "ring": {"radius_pc": ring_radius, "studies": ring_checks}}


def mass_comparison(reference, points, attribute, predict, profiles):
    rows = [{"radius_pc": radius, "reference": value, "fit_radius": radius in OUTER_MASS_FIT_RADII,
             "simulation": [predict(radius, attribute, profile) for profile in profiles]}
            for radius, value in points]
    # Use the same interleaved radii for all studies when summarizing the fit.
    error = [median(abs(row["simulation"][index] / row["reference"] - 1) for row in rows
                    if not row["fit_radius"] and row["radius_pc"] != 12000)
             for index in range(len(profiles))]
    by_radius = {radius: value for radius, value in points}
    at_twelve = by_radius.get(12000)
    if at_twelve is None:
        at_twelve = sqrt(by_radius[11500] * by_radius[12500])
    return {"source": reference["source"], "points": rows, "median_error": error,
            "at_twelve_kpc": {"reference": at_twelve, "interpolated": 12000 not in by_radius,
                              "simulation": [predict(12000, attribute, profile) for profile in profiles]}}


def compare_clump_counts(profiles):
    source, cells = load_cells(DATA_PATH)
    fractions = clump_number_fractions(cells)
    predictions = [intrinsic_counts(cells, fractions, Trial("Outer disc"), outer_disc=profile)
                   for profile in profiles]
    rows = []
    for name, mask, threshold, distance_limit in RED_CLUMP_WINDOWS:
        scores = []
        for prediction in predictions:
            sectors, _, by_height = tallies(cells, prediction, mask, threshold, distance_limit)
            scores.append(metrics(sectors, by_height)["reserved"])
        rows.append({"window": name, "scores": scores})
    return {"survey": source["publication"], "windows": rows}


def sample_neighbourhoods(grid, profiles):
    def living_count(seed, centre, profile):
        return sum(grid.evolve(birth).kind in LIVING_STARS
                   for birth in neighbourhood(seed, NEIGHBOURHOOD_PC, centre, outer_disc=profile))

    rows = []
    for radius in (SUN[0], *SAMPLE_RADII_PC):
        centres = ((radius, 0, 0), (0, radius, 0), (-radius, 0, 0), (0, -radius, 0))
        if radius == SUN[0]:
            centres = (SUN,)
        counts = [[living_count(seed, centre, profile) for seed in SEEDS for centre in centres]
                  for profile in profiles]
        rows.append({"radius_pc": radius, "neighbourhoods": len(counts[0]),
                     "counts": counts, "mean_count": [mean(values) for values in counts]})
    return rows


def experiment():
    transitions = read_json(TRANSITION_REFERENCE_PATH)
    outer = read_json(OUTER_REFERENCE_PATH)
    chiu = [(radius, value) for radius, value, _ in transitions["chiu"]["points"] if radius >= 8500]
    lian = [(point["radius_pc"], point["reference"]) for point in outer["points"]]
    grid = load_grid()
    fixed = tuple(population_weights(grid, pop) for pop in (1, 2, 3))
    young = young_mass_fractions(grid)

    @lru_cache(maxsize=None)
    def weights_at(radius):
        return population_weights(grid, 0, radius), *fixed

    def predict(radius, attribute, profile):
        return ring_mass(radius, weights_at(radius), young, attribute, outer_disc=profile)

    def directional_mass(radius, profile):
        legacy_masses = tuple(population.legacy_mass for population in weights_at(radius))
        return surface_density(radius, legacy_masses, structured=True, outer_disc=profile)

    fitted = fit_profile(predict, [(radius, value) for radius, value in chiu if radius in OUTER_MASS_FIT_RADII])
    gentle = fit_gentle_profile(predict, chiu)
    lower_density = fit_lower_density_bend(predict, gentle, chiu, lian, outer["imig"]["points"])
    profiles = DEFAULT_OUTER_DISC, fitted, gentle, lower_density
    comparisons = {
        "chiu": mass_comparison(transitions["chiu"], chiu, "living_mass", predict, profiles),
        "lian": mass_comparison(outer, lian, "total_mass", predict, profiles),
        "imig": mass_comparison(outer["imig"], outer["imig"]["points"], "total_mass", predict, profiles),
    }
    bar = read_json(REFERENCE_PATH)
    outer_bar = next(point for point in bar["points"] if point["radius_pc"] == 12000)
    directions = [directional_mass(12000, profile) for profile in profiles]
    declines = [average_declines([(radius, predict(radius, "living_mass", p)) for radius, _ in chiu])
                for p in profiles]
    beyond = [{"radius_pc": r, "total_mass": [predict(r, "total_mass", p) for p in profiles]}
              for r in (16000, 18000, 20000)]
    return {"model_version": MODEL_VERSION, "profiles": [asdict(profile) for profile in profiles],
            "fit_radii_pc": sorted(OUTER_MASS_FIT_RADII), "mass": comparisons,
            "living_mass_decline_per_kpc": {"reference": average_declines(chiu), "simulation": declines},
            "outer_extrapolation": beyond,
            "bar_directions_at_twelve_kpc": {"source": bar["source"], "reference": outer_bar,
                                             "simulation": directions},
            "bar_end_trial": bar_end_check(bar, directional_mass, predict, transitions),
            "red_clump": compare_clump_counts(profiles),
            "sampling": {"sphere_radius_pc": NEIGHBOURHOOD_PC, "seeds": SEEDS,
                         "rows": sample_neighbourhoods(grid, profiles)}}


def write_report(result, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    html = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    page = output.with_suffix(".html")
    page.write_text(html.replace("<!-- EXPERIMENT_DATA -->", json.dumps(result, allow_nan=False)), encoding="utf-8")
    return page


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("reports/outer-disc-experiment.json"))
    args = parser.parse_args()
    print(write_report(experiment(), args.output))


if __name__ == "__main__":
    main()
