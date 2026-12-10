"""Fit the relative outer-disc profiles with 14.5 kpc held out."""
from argparse import ArgumentParser
from dataclasses import asdict
from functools import lru_cache
from itertools import product
import json
from math import log
from pathlib import Path
from statistics import mean

from .model import DEFAULT_OUTER_DISC, MODEL_VERSION, SUN, OuterDiscProfile, neighbourhood
from .outer_disc_experiment import NEIGHBOURHOOD_PC, SEEDS, compare_clump_counts, read_json
from .stellar import load_grid
from .structure_benchmark import (OUTER_REFERENCE_PATH, REFERENCE_PATH, TRANSITION_REFERENCE_PATH,
                                  population_weights, ring_mass, surface_density, young_mass_fractions)

ANCHOR_PC = 8500
LAST_FIT_PC = 13500
RESERVED_PC = 14500
FIT_RADII = range(9500, LAST_FIT_PC + 1, 1000)
WEIGHTS = {radius: 2 if radius == LAST_FIT_PC else 1 for radius in FIT_RADII}


def references():
    transition = read_json(TRANSITION_REFERENCE_PATH)
    outer = read_json(OUTER_REFERENCE_PATH)
    return {
        "Chiu": ("living_mass", {r: value for r, value, _ in transition["chiu"]["points"]}, transition["chiu"]["source"]),
        "Lian": ("total_mass", {row["radius_pc"]: row["reference"] for row in outer["points"]}, outer["source"]),
        "Imig": ("total_mass", dict(outer["imig"]["points"]), outer["imig"]["source"]),
    }


def fit_shape(predict, studies):
    targets = [(attribute, [log(points[r] / points[ANCHOR_PC]) for r in FIT_RADII])
               for attribute, points, _ in studies.values()]
    attributes = set(attribute for attribute, _ in targets)

    def loss(profile):
        simulated = {}
        for attr in attributes:
            anchor = predict(ANCHOR_PC, attr, profile)
            simulated[attr] = [log(predict(r, attr, profile) / anchor) for r in FIT_RADII]
        return mean(sum(WEIGHTS[r] * (value - target)**2
                        for r, value, target in zip(FIT_RADII, simulated[attr], points, strict=True))
                    / sum(WEIGHTS.values()) for attr, points in targets)

    def candidate_grid(near_slopes, far_slopes, breaks):
        return (OuterDiscProfile(slope=near, break_pc=bend, far_slope=far)
                for near, far, bend in product(near_slopes, far_slopes, breaks)
                if -0.9 <= near <= far and ANCHOR_PC <= bend < LAST_FIT_PC)

    best = min(candidate_grid([i / 5 for i in range(-4, 7)], [i / 5 for i in range(-4, 12)],
                              range(ANCHOR_PC, LAST_FIT_PC, 500)), key=loss)
    for step, distance in ((0.05, 125), (0.01, 25), (0.002, 5)):
        best = min(candidate_grid([best.slope + step * i for i in range(-4, 5)],
                                  [best.far_slope + step * i for i in range(-4, 5)],
                                  [best.break_pc + distance * i for i in range(-4, 5)]), key=loss)
    return best


def tail_reading(anchor, last_fit, reserved):
    return {"retained": reserved / anchor, "drop": 1 - reserved / last_fit, "density": reserved}


def compare_tail(predict, profiles, studies):
    rows = []
    radii = (ANCHOR_PC, LAST_FIT_PC, RESERVED_PC)
    for name, (attribute, points, source) in studies.items():
        actual = tail_reading(*(points[r] for r in radii))
        models = [tail_reading(*(predict(r, attribute, p) for r in radii)) for p in profiles]
        rows.append({"study": name, "mass": attribute, "source": source, "reference": actual, "models": models})
    return rows


def compare_local_stars(profile):
    counts = []
    for seed in SEEDS:
        current = list(neighbourhood(seed, NEIGHBOURHOOD_PC))
        trial = list(neighbourhood(seed, NEIGHBOURHOOD_PC, outer_disc=profile))
        counts.append({"seed": seed, "objects": len(current), "identical": current == trial})
    return counts


def experiment():
    studies = references()
    grid = load_grid()
    fixed = tuple(population_weights(grid, pop) for pop in (1, 2, 3))
    young = young_mass_fractions(grid)

    @lru_cache(maxsize=None)
    def weights_at(radius):
        return population_weights(grid, 0, radius), *fixed

    def predict(radius, attribute, profile):
        return ring_mass(radius, weights_at(radius), young, attribute, outer_disc=profile)

    fitted = fit_shape(predict, studies)
    profiles = DEFAULT_OUTER_DISC, fitted
    port = read_json(REFERENCE_PATH)
    reference = next(point for point in port["points"] if point["radius_pc"] == 12000)
    masses = tuple(w.legacy_mass for w in weights_at(12000))
    directions = [surface_density(12000, masses, structured=True, outer_disc=p) for p in profiles]
    far = [{"radius_pc": r, "total": [predict(r, "total_mass", p) for p in profiles]}
           for r in range(16000, 20001, 500)]
    return {"model_version": MODEL_VERSION, "profile": asdict(fitted), "fit_radii_pc": list(FIT_RADII),
            "anchor_pc": ANCHOR_PC, "held_out_pc": RESERVED_PC, "weights": WEIGHTS,
            "tail": compare_tail(predict, profiles, studies), "red_clump": compare_clump_counts(profiles),
            "directions": {"source": port["source"], "reference": reference["along"] / reference["across"],
                           "models": [along / across for along, across in directions]},
            "far": far, "solar": compare_local_stars(fitted)}


def write_report(result, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    page = output.with_suffix(".html")
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    page.write_text(template.replace("<!-- TAIL_DATA -->", json.dumps(result, allow_nan=False)), encoding="utf-8")
    return page


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("reports/outer-disc-tail.json"))
    args = parser.parse_args()
    print(write_report(experiment(), args.output))


if __name__ == "__main__":
    main()
