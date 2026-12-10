"""Trial a refitted thin-disc age–height relation against Imig et al. (2025) and the local census.

The fit uses only the three thin-disc age groups at the solar radius (2–4, 4–6 and 6–8 Gyr).
The inner and outer regions and the two oldest groups are held out. The local census checks
from the scorecard are measured for both relations with the same seeds.
"""
from argparse import ArgumentParser
from dataclasses import asdict
import json
from math import log
from pathlib import Path
from statistics import median

from .model import MODEL_VERSION, WHITE_DWARF_AGE_HEIGHT, AgeHeightRelation, neighbourhood
from .scorecard import CENSUS_SEEDS, METRICS, local_metrics
from .stellar import VISIBLE_STARS, load_grid
from .vertical_benchmark import compare_age_heights

FIT_REGION = "Solar neighbourhood"
FIT_BANDS = ([2, 4], [4, 6], [6, 8])
COARSE_BIRTH_PC = range(40, 301, 20)
COARSE_SLOPE = range(0, 61, 5)
# Living stars within 20 pc by birth mass, Kirkpatrick et al. (2024) Table 4 as reduced for the main report.
LIVING_BANDS = ((1.0, 1.5, 144), (1.5, 2.0, 24), (2.0, 4.0, 11))


def solar_fit_error(result):
    region = next(region for region in result["regions"] if region["name"] == FIT_REGION)
    rows = [band for band in region["bands"] if band["age_gyr"] in FIT_BANDS]
    return sum(log(band["simulated_half_mass_height_pc"] / band["reference_half_mass_height_pc"]) ** 2
               for band in rows) / len(rows)


def fit_relation(grid):
    def loss(birth, slope):
        return solar_fit_error(compare_age_heights(age_height=AgeHeightRelation(birth, slope), grid=grid))

    _, birth, slope = min((loss(b, k), b, k) for b in COARSE_BIRTH_PC for k in COARSE_SLOPE)
    fine = [(loss(b, k), b, k) for b in range(birth - 18, birth + 19, 2) for k in
            [slope + step / 2 for step in range(-8, 9)] if b > 0 and k >= 0]
    _, birth, slope = min(fine)
    return AgeHeightRelation(float(birth), float(slope))


def band_rows(before, after):
    rows = []
    for old, new in zip(before["regions"], after["regions"], strict=True):
        for a, b in zip(old["bands"], new["bands"], strict=True):
            reference = a["reference_half_mass_height_pc"]
            rows.append({"region": old["name"], "age_gyr": a["age_gyr"], "reference_pc": reference,
                         "fit": old["name"] == FIT_REGION and a["age_gyr"] in FIT_BANDS,
                         "current_pc": a["simulated_half_mass_height_pc"],
                         "trial_pc": b["simulated_half_mass_height_pc"],
                         "current_error": a["simulated_half_mass_height_pc"] / reference - 1,
                         "trial_error": b["simulated_half_mass_height_pc"] / reference - 1})
    return rows


def census_rows(current, trial):
    rows = []
    for key, _, label, unit, reference, accepted, source, _ in METRICS:
        if key not in current:
            continue
        inside = (lambda value: None if accepted is None else accepted[0] <= value <= accepted[1])
        rows.append({"key": key, "label": label, "unit": unit, "reference": reference, "accepted": accepted,
                     "source": source, "current": current[key], "trial": trial[key],
                     "current_inside": inside(current[key]), "trial_inside": inside(trial[key])})
    return rows


def living_intermediate(grid, **generator):
    counts = [0] * len(LIVING_BANDS)
    for seed in CENSUS_SEEDS:
        for birth in neighbourhood(seed, 20, **generator):
            for index, (lower, upper, _) in enumerate(LIVING_BANDS):
                if lower <= birth.initial_mass < upper:
                    star = grid.evolve(birth)
                    counts[index] += star.kind in VISIBLE_STARS and star.kind != "White dwarf"
    return [count / len(CENSUS_SEEDS) for count in counts]


def experiment():
    grid = load_grid()
    trial = fit_relation(grid)
    # "Current" is the white-dwarf relation used through Model 26; Model 27 adopted the fit.
    previous = WHITE_DWARF_AGE_HEIGHT
    before = compare_age_heights(age_height=previous, grid=grid)
    after = compare_age_heights(age_height=trial, grid=grid)
    rows = band_rows(before, after)
    held_out = [row for row in rows if not row["fit"]]
    return {
        "model_version": MODEL_VERSION,
        "source": before["source"],
        "relations": {"current": asdict(previous), "trial": asdict(trial)},
        "bands": rows,
        "median_error": {"current": before["median_height_error"], "trial": after["median_height_error"]},
        "held_out_median_error": {key: median(abs(row[f"{key}_error"]) for row in held_out)
                                  for key in ("current", "trial")},
        "census": census_rows(local_metrics(grid, age_height=previous), local_metrics(grid, age_height=trial)),
        "living_20pc": [{"birth_mass": [lower, upper], "census": census, "current": current, "trial": new}
                        for (lower, upper, census), current, new in zip(
                            LIVING_BANDS, living_intermediate(grid, age_height=previous),
                            living_intermediate(grid, age_height=trial))],
    }


def write_report(result, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    page = output.with_suffix(".html")
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    page.write_text(template.replace("<!-- AGE_HEIGHT_DATA -->", json.dumps(result, allow_nan=False)), encoding="utf-8")
    return page


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("reports/age-height-trial.json"))
    args = parser.parse_args()
    print(write_report(experiment(), args.output))


if __name__ == "__main__":
    main()
