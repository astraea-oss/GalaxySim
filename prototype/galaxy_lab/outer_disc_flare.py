"""Test the outward thin-disc flare with the warp and radial profile fixed."""
from argparse import ArgumentParser
from collections import defaultdict
from dataclasses import replace
from math import expm1, floor, isclose, log, radians, sin, sqrt
from pathlib import Path
from statistics import mean
import json

from .model import DEFAULT_OUTER_DISC, MODEL_VERSION, neighbourhood
from .morphology import WARP_NODE, warp_amplitude
from .outer_disc_experiment import RED_CLUMP_WINDOWS, read_json
from .outer_disc_tail import compare_local_stars
from .outer_red_clump import (ANCHOR_RADIUS, DATA_PATH, SECTOR_WIDTH, Trial, clump_number_fractions, in_survey_window,
                             intrinsic_counts, is_reserved, load_cells, metrics, survey_expected, window_tallies)
from .stellar import load_grid
from .structure_benchmark import (REFERENCE_PATH, column_terms, population_weights, ring_mass, surface_density,
                                  young_mass_fractions)

LATITUDE_CUT_DEG = 10
COMPLETENESS_CUT = 0.80
COUNT_ERROR_TOLERANCE = 0.01


def height_above_warp(cell):
    warp = warp_amplitude(cell.radius * 1000) * sin(cell.model_angle - WARP_NODE) / 1000
    return cell.height - warp


def fit_flare(cells, fractions, main_window):
    # Fit the simulator's linear flare to GaiaUnlimited red-clump counts.
    # The live 0.178 slope comes from Xiang et al. (2018), a different tracer.
    _, mask, threshold, distance = main_window

    def loss(slope):
        profile = replace(DEFAULT_OUTER_DISC, thin_flare_slope=slope)
        expected = survey_expected(cells, intrinsic_counts(cells, fractions, Trial("Flare"), outer_disc=profile), mask)
        sectors, _, heights = window_tallies(cells, expected, mask, threshold, distance, height_at=height_above_warp)
        return metrics(sectors, heights)["fit"]["vertical_log_rms"]

    candidates = [i / 40 for i in range(41)] + [DEFAULT_OUTER_DISC.thin_flare_slope]
    best = min(candidates, key=loss)
    refined = [best + i / 400 for i in range(-10, 11) if 0 <= best + i / 400 <= 1]
    return replace(DEFAULT_OUTER_DISC, thin_flare_slope=min(refined + [best], key=loss))


def survey_splits(cells, expected, window, sectors):
    """Score height counts within a selection slice using the full-window sector totals."""
    _, mask, threshold, limit = window
    eligible = [(cell, count) for cell, count in zip(cells, expected, strict=True)
                if in_survey_window(cell, mask, threshold, limit)]
    normalization = sum(values[1] for values in sectors.values()) / sum(p for _, p in eligible)
    groups = defaultdict(lambda: [0, 0.0])
    latitude_cutoff = sin(radians(LATITUDE_CUT_DEG))
    for cell, count in eligible:
        radius, sector = floor(cell.radius), int(cell.azimuth // SECTOR_WIDTH)
        if radius <= ANCHOR_RADIUS or not is_reserved(radius, sector) or sectors[radius, sector][0] < 200:
            continue
        above = height_above_warp(cell)
        height_band = floor(above * 2)
        latitude = "Low latitude" if abs(cell.height) < cell.distance * latitude_cutoff else "High latitude"
        coverage = "Below 80% completeness" if cell.completeness[mask] < COMPLETENESS_CUT else "At least 80% completeness"
        for label in (latitude, coverage, "Height profile"):
            row = groups[label, radius, sector, height_band]
            row[0] += cell.observed
            row[1] += normalization * count
    residuals = defaultdict(list)
    height_profile = defaultdict(list)
    for (label, radius, sector, height), (observed, predicted) in groups.items():
        if observed < 100:
            continue
        n, m = sectors[radius, sector]
        residual = log((predicted + 1) / (observed + 1)) - log((m + 1) / (n + 1))
        if label == "Height profile":
            height_profile[height].append(residual)
        else:
            residuals[label].append(residual)
    scores = [{"label": label, "bins": len(values), "rms": sqrt(mean(x*x for x in values))}
              for label, values in residuals.items()]
    profile = {height: {"bins": len(values), "mean_log_ratio": mean(values)}
               for height, values in sorted(height_profile.items())}
    return scores, profile


def compare_window(cells, simulations, window):
    name, mask, threshold, distance = window
    expected = [survey_expected(cells, prediction, mask) for prediction in simulations]
    tallied = [window_tallies(cells, model, mask, threshold, distance, height_at=height_above_warp)
               for model in expected]
    scores = [metrics(sectors, heights)["reserved"] for sectors, _, heights in tallied]
    azimuths = sorted({sector for (radius, sector), (count, _) in tallied[0][0].items()
                       if radius > ANCHOR_RADIUS and count >= 200 and is_reserved(radius, sector)})
    jackknife = []
    for omitted in azimuths:
        checks = [metrics({key: value for key, value in sectors.items() if key[1] != omitted},
                          [row for row in heights if row[1] != omitted])["reserved"]["vertical_log_rms"]
                  for sectors, _, heights in tallied]
        jackknife.append({"omitted_sector_deg": omitted * SECTOR_WIDTH, "vertical_log_rms": checks})
    slices = [survey_splits(cells, predicted, window, tally[0])
              for predicted, tally in zip(expected, tallied, strict=True)]
    before, after = scores
    stable = all(expm1(after[key]) - expm1(before[key]) <= COUNT_ERROR_TOLERANCE
                 for key in ("sector_log_rms", "direction_log_rms"))
    return {"window": name, "scores": scores, "jackknife": jackknife,
            "splits": [rows for rows, _ in slices], "height_profiles": [heights for _, heights in slices],
            "vertical_improved": after["vertical_log_rms"] < before["vertical_log_rms"],
            "sector_and_direction_stable": stable}


def integrated_checks(profile):
    grid = load_grid()
    profiles = DEFAULT_OUTER_DISC, profile
    fixed = tuple(population_weights(grid, p) for p in (1, 2, 3))
    young = young_mass_fractions(grid)
    weights = {r: (population_weights(grid, 0, r), *fixed) for r in (12000, 13500, 14500)}

    def columns(r, model):
        thin, thick, halo, thin_h, thick_h, halo_h = column_terms(r, outer_disc=model)
        return thin * thin_h, thick * thick_h, halo * halo_h

    columns_match = all(isclose(a, b, rel_tol=1e-14) for r in range(500, 22001, 250)
                        for a, b in zip(*(columns(r, model) for model in profiles), strict=True))
    tail = []
    ratios = []
    for model in profiles:
        at_135, at_145 = (ring_mass(r, weights[r], young, "living_mass", outer_disc=model)
                          for r in (13500, 14500))
        tail.append(1 - at_145 / at_135)
        along, across = surface_density(12000, [w.legacy_mass for w in weights[12000]],
                                        structured=True, outer_disc=model)
        ratios.append(along / across)
    checks = read_json(REFERENCE_PATH)
    return {"columns_match": columns_match, "last_kpc_drop": tail, "along_across": ratios,
            "direction_source": checks["source"]}


def experiment():
    source, cells = load_cells(DATA_PATH)
    fractions = clump_number_fractions(cells)
    fitted = fit_flare(cells, fractions, RED_CLUMP_WINDOWS[0])
    profiles = DEFAULT_OUTER_DISC, fitted
    predicted = [intrinsic_counts(cells, fractions, Trial("Flare"), outer_disc=p) for p in profiles]
    windows = [compare_window(cells, predicted, window) for window in RED_CLUMP_WINDOWS]
    inner = (5000, 0, 0)
    return {"model_version": MODEL_VERSION, "slopes": [p.thin_flare_slope for p in profiles],
            "windows": windows, "survey": source["publication"], "solar": compare_local_stars(fitted),
            "inner_match": list(neighbourhood(42, 8, inner)) == list(neighbourhood(42, 8, inner, outer_disc=fitted)),
            "integrated_checks": integrated_checks(fitted), "count_error_tolerance": COUNT_ERROR_TOLERANCE}


def write_report(result, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    page = output.with_suffix(".html")
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    page.write_text(template.replace("<!-- FLARE_DATA -->", json.dumps(result, allow_nan=False)), encoding="utf-8")
    return page


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("reports/outer-disc-flare.json"))
    args = parser.parse_args()
    print(write_report(experiment(), args.output))


if __name__ == "__main__":
    main()
