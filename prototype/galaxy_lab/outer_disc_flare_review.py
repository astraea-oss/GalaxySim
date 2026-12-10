"""Check flare heights by age and isolate the near-plane effect of the warp."""
from argparse import ArgumentParser
from dataclasses import replace
import json
from math import log, sqrt
from pathlib import Path
from statistics import mean, median

from .model import DEFAULT_OUTER_DISC
from .outer_disc_experiment import RED_CLUMP_WINDOWS, read_json
from .outer_disc_flare import compare_window, height_above_warp
from .outer_red_clump import (ANCHOR_RADIUS, DATA_PATH, Trial, clump_number_fractions, intrinsic_counts,
                             is_reserved, load_cells, survey_expected, window_tallies)
from .vertical_benchmark import compare_age_heights


def asymmetry(sectors, heights, *, reserved):
    """Compare counts in the two half-kpc bins adjoining a fixed midplane."""
    below = {(r, s): (n, m) for r, s, z, n, m in heights if z == -1}
    ratios = []
    for r, s, z, n, m in heights:
        if (z != 0 or r <= ANCHOR_RADIUS or is_reserved(r, s) != reserved
                or (r, s) not in below or sectors[r, s][0] < 200):
            continue
        lower_n, lower_m = below[r, s]
        ratios.append(log((lower_m + 1) / (lower_n + 1)) - log((m + 1) / (n + 1)))
    return {"rms": sqrt(mean(x*x for x in ratios)), "signed_mean": mean(ratios), "pairs": len(ratios)}


def near_plane_score(cells, counts, window, *, reserved):
    _, mask, threshold, distance = window
    expected = survey_expected(cells, counts, mask)
    sectors, _, heights = window_tallies(cells, expected, mask, threshold, distance, height_at=height_above_warp)
    return asymmetry(sectors, heights, reserved=reserved)


def compare_warp(cells, fractions, profile):
    def predictions(strength):
        return intrinsic_counts(cells, fractions, Trial("Warp only", warp_strength=strength), outer_disc=profile)

    def error(strength):
        return near_plane_score(cells, predictions(strength), RED_CLUMP_WINDOWS[0], reserved=False)["rms"]

    best = min((i / 20 for i in range(41)), key=error)
    strength = min((best + i / 200 for i in range(-10, 11) if 0 <= best + i / 200 <= 2), key=error)
    simulations = predictions(1.0), predictions(strength)
    results = []
    for window in RED_CLUMP_WINDOWS:
        comparison = compare_window(cells, simulations, window)
        comparison["near_plane"] = [near_plane_score(cells, counts, window, reserved=True) for counts in simulations]
        results.append(comparison)
    return {"thin_flare_slope": profile.thin_flare_slope, "warp_strength": strength,
            "windows": results}


def age_check(before, after):
    regions = []
    for initial, fitted in zip(before["regions"], after["regions"], strict=True):
        bands = []
        for previous, trial in zip(initial["bands"], fitted["bands"], strict=True):
            bands.append({"ages": previous["age_gyr"], "reference": previous["reference_half_mass_height_pc"],
                          "models": [b["simulated_half_mass_height_pc"] for b in (previous, trial)]})
        errors = [median(abs(row["models"][index] / row["reference"] - 1) for row in bands)
                  for index in (0, 1)]
        regions.append({"name": initial["name"], "radius_pc": initial["radius_pc"],
                        "bands": bands, "median_error": errors})
    return {"source": before["source"], "regions": regions,
            "median_error": [r["median_height_error"] for r in (before, after)]}


def experiment(flare_results):
    fitted = replace(DEFAULT_OUTER_DISC, thin_flare_slope=flare_results["slopes"][1])
    age = age_check(compare_age_heights(), compare_age_heights(outer_disc=fitted))
    source, cells = load_cells(DATA_PATH)
    fractions = clump_number_fractions(cells)
    warp = [compare_warp(cells, fractions, p) for p in (DEFAULT_OUTER_DISC, fitted)]
    return {"live_model": flare_results["model_version"], "age": age, "warp": warp, "survey": source["publication"]}


def write_report(result, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    page = output.with_suffix(".html")
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    page.write_text(template.replace("<!-- REVIEW_DATA -->", json.dumps(result, allow_nan=False)), encoding="utf-8")
    return page


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--flare", type=Path, default=Path("reports/outer-disc-flare.json"))
    parser.add_argument("--output", type=Path, default=Path("reports/outer-disc-flare-review.json"))
    args = parser.parse_args()
    print(write_report(experiment(read_json(args.flare)), args.output))


if __name__ == "__main__":
    main()
