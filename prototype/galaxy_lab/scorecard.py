"""One fixed scorecard per model version, with each published reference range alongside.

Run ``python3 -m prototype.galaxy_lab.scorecard --record`` after a model change. Local census
metrics are measured from the generator with fixed seeds. Outer-disc metrics are measured
with the structure benchmark code. Versions recorded before Model 27 read them from reports.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import json
from math import exp, hypot
from pathlib import Path
from statistics import mean, median

from .model import HYDROGEN_LIMIT, MODEL_VERSION, SUN, neighbourhood
from .photometry import DATA
from .report import CNS5_M_DWARFS, CNS5_STARS, CNS5_WHITE_DWARFS, GAIA_WHITE_DWARFS_40PC, count_census_star
from .stellar import VISIBLE_STARS, load_grid
from .vertical_benchmark import compare_age_heights

HISTORY_PATH = DATA / "scorecard_history.json"
REPORTS = Path("reports")
CENSUS_SEEDS = tuple(range(42, 66))
WHITE_DWARF_SEEDS = (42, 43, 44)
KIRKPATRICK = "https://exoplanetarchive.ipac.caltech.edu/docs/20pcCensus.html"
CNS5 = "https://doi.org/10.1051/0004-6361/202244250"

# Each metric: key, group, label, unit, reference value, accepted range, source, note.
# Ranges come from published spreads where studies disagree, or from the regression
# tolerances already used by the test suite where a single census is the reference.
METRICS = (
    ("stars_25pc", "Local census", "Stars within 25 pc", "count", CNS5_STARS,
     [0.9 * CNS5_STARS, 1.1 * CNS5_STARS], CNS5, "Median over 24 seeds; ±10% regression tolerance."),
    ("white_dwarf_share_25pc", "Local census", "White-dwarf share of stars within 25 pc", "percent",
     CNS5_WHITE_DWARFS / CNS5_STARS, [CNS5_WHITE_DWARFS / CNS5_STARS - 0.01, CNS5_WHITE_DWARFS / CNS5_STARS + 0.01],
     CNS5, "±1 point regression tolerance."),
    ("m_dwarf_share_25pc", "Local census", "M-dwarf candidate share within 25 pc", "percent",
     CNS5_M_DWARFS / CNS5_STARS, [CNS5_M_DWARFS / CNS5_STARS - 0.05, CNS5_M_DWARFS / CNS5_STARS + 0.05],
     CNS5, "Gaia-magnitude selection; ±5 points regression tolerance."),
    ("white_dwarfs_40pc", "Local census", "White dwarfs within 40 pc", "count", GAIA_WHITE_DWARFS_40PC[1],
     [0.88 * GAIA_WHITE_DWARFS_40PC[1], 1.12 * GAIA_WHITE_DWARFS_40PC[1]], "https://doi.org/10.1093/mnras/stad3773",
     "Mean over 3 seeds; reference includes candidates and missed objects."),
    ("brown_dwarfs_20pc", "Local census", "Brown dwarfs within 20 pc (0.025–0.075 M☉ at birth)", "count", 493.1,
     [0.9 * 493.1, 1.1 * 493.1], KIRKPATRICK, "Individual objects, including companions."),
    ("low_mass_stars_20pc", "Local census", "Low-mass stars within 20 pc (0.075–0.6 M☉ at birth)", "count", 2310.8,
     [0.9 * 2310.8, 1.1 * 2310.8], KIRKPATRICK, "Individual objects, including companions."),
    ("objects_per_stellar_system_20pc", "Multiple systems", "Objects per system with a star as primary, 20 pc",
     "ratio", 1.349, [1.349 * 0.95, 1.349 * 1.05], KIRKPATRICK,
     "Not set directly by the companion rates. ±5% tolerance."),
    ("multiple_share_sunlike_20pc", "Multiple systems", "Share of Sun-like primaries (0.6–1.05 M☉) with companions",
     "percent", 0.441, [0.39, 0.49], KIRKPATRICK, "Census rate is a generator input; this checks the implementation."),
    ("tail_decline", "Outer disc", "Living-star density lost from 13.5 to 14.5 kpc", "percent", None,
     [0.292, 0.396], "https://arxiv.org/html/2612.00209v1#S4.SS3",
     "Range spans Lian (29%), Imig (36%) and Chiu (40%) declines."),
    ("total_mass_12kpc", "Outer disc", "Stellar mass per area at 12 kpc, including remnants", "M☉/pc²", None,
     [5.20, 6.85], "https://arxiv.org/html/2507.17629v2", "Range spans Lian (5.20) and Imig (6.85)."),
    ("along_across_12kpc", "Outer disc", "Density along ÷ across the bar at 12 kpc", "ratio", 1.03,
     [0.95, 1.10], "https://arxiv.org/html/1608.07954#S9.F21", "Portail et al. (2017); range is a model choice."),
    ("giant_region_error", "Outer disc", "Gaia giant-count error by region", "percent", 0.0, None,
     "https://arxiv.org/html/2410.22036v3", "Held-out regions, main survey window. Lower is better."),
    ("giant_height_error", "Outer disc", "Gaia giant-count error by height", "percent", 0.0, None,
     "https://arxiv.org/html/2410.22036v3", "Held-out regions, main survey window. Lower is better."),
    ("age_height_error_12kpc", "Outer disc", "Median error in disc thickness by age at 12 kpc", "percent", 0.0, None,
     "https://doi.org/10.3847/1538-4357/adf723", "Imig et al. (2025) age groups. Lower is better."),
)


PLANET_CHECKS = ("hot_jupiters", "small_per_m_dwarf", "giants_2_8", "giants_8_32", "m_dwarf_habitable",
                 "m_dwarf_giants", "giant_metallicity_slope", "radius_valley", "hill_median", "outer_larger",
                 "binary_suppression", "stability_violations")


def planet_metrics():
    """Planet checks from the planet benchmark, with its own published ranges."""
    from .planet_benchmark import benchmark

    checks = {check["key"]: check for check in benchmark()["checks"]}
    return {f"planet_{key}": checks[key]["value"] for key in PLANET_CHECKS}, checks


OUTER_CHECKS = ("cassan_jupiters", "poleski", "seam_ratio", "shine", "gpies", "circumbinary", "debris_total",
                "debris_m", "binary_middle", "white_dwarf_reservoir", "kuiper_percentile")
GAMEPLAY_ROWS = (("game_belt", "Planet systems with an asteroid belt of any kind (≥ 10⁻⁴ M⊕)"),
                 ("outer", "Planet systems with a planet or belt beyond the snow line"),
                 ("belt_and_outer", "Planet systems with a belt and a separate outer object"))


def outer_metrics():
    """Outer-system checks and gameplay shares from the outer benchmark."""
    from .outer_benchmark import benchmark

    result = benchmark(variants=False)
    checks = {check["key"]: check for check in result["checks"]}
    values = {f"outer_{key}": checks[key]["value"] for key in OUTER_CHECKS}
    everyone = next(row for row in result["gameplay"] if row["group"] == "Systems with planets")
    values.update({f"gameplay_{key}": everyone[key] for key, _ in GAMEPLAY_ROWS})
    return values, checks


def record_outer(version=MODEL_VERSION):
    """Add the outer-system rows to an already recorded version."""
    history = json.loads(HISTORY_PATH.read_text(encoding="utf-8"))
    values, checks = outer_metrics()
    history["versions"][str(version)]["values"].update(values)
    history["outer_checks"] = [{key: checks[name][key] for key in ("key", "label", "unit", "accepted", "source", "note")}
                               for name in OUTER_CHECKS]
    HISTORY_PATH.write_text(json.dumps(history, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    return history


WORLD_CHECKS = ("bryson", "dc_conservative", "rocky_small", "rocky_large", "envelope_median", "galilean", "rings",
                "shoreline_fixtures")


def world_metrics():
    """World and moon checks from the worlds benchmark."""
    from .world_benchmark import benchmark

    checks = {check["key"]: check for check in benchmark(sensitivity=False)["checks"]}
    return {f"world_{key}": checks[key]["value"] for key in WORLD_CHECKS}, checks


def record_later(version=MODEL_VERSION):
    """Refresh every row that depends on planets (Phases 4a–4d) without re-measuring the galaxy."""
    history = json.loads(HISTORY_PATH.read_text(encoding="utf-8"))
    planets, checks = planet_metrics()
    history["versions"][str(version)]["values"].update(planets)
    history["planet_checks"] = [{key: checks[name][key] for key in ("key", "label", "unit", "accepted", "source",
                                                                    "note")} for name in PLANET_CHECKS]
    HISTORY_PATH.write_text(json.dumps(history, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    record_outer(version)
    record_worlds(version)
    return record_histories(version)


def record_worlds(version=MODEL_VERSION):
    """Add the world rows to an already recorded version."""
    history = json.loads(HISTORY_PATH.read_text(encoding="utf-8"))
    values, checks = world_metrics()
    history["versions"][str(version)]["values"].update(values)
    history["world_checks"] = [{key: checks[name][key] for key in ("key", "label", "unit", "accepted", "source", "note")}
                               for name in WORLD_CHECKS]
    HISTORY_PATH.write_text(json.dumps(history, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    return history


def world_rows(history):
    return tuple((f"world_{check['key']}", "Worlds and moons", check["label"],
                  {"number": "ratio"}.get(check["unit"], check["unit"]), None, check["accepted"], check["source"],
                  check["note"]) for check in history.get("world_checks", ()))


HISTORY_CHECKS = ("rogues_per_object", "rogue_slope", "hot_jupiter_neighbours", "warm_jupiter_neighbours",
                  "single_share", "single_rayleigh", "multi_rayleigh", "inner_overall", "inner_given_cold")


def history_metrics():
    from .history_benchmark import benchmark

    checks = {check["key"]: check for check in benchmark()["checks"]}
    return {f"history_{key}": checks[key]["value"] for key in HISTORY_CHECKS}, checks


def record_histories(version=MODEL_VERSION):
    history = json.loads(HISTORY_PATH.read_text(encoding="utf-8"))
    values, checks = history_metrics()
    history["versions"][str(version)]["values"].update(values)
    history["history_checks"] = [{key: checks[name][key] for key in ("key", "label", "unit", "accepted", "source",
                                                                     "note")} for name in HISTORY_CHECKS]
    HISTORY_PATH.write_text(json.dumps(history, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    return history


def history_rows(history):
    return tuple((f"history_{check['key']}", "Histories and rogue planets", check["label"],
                  {"number": "ratio"}.get(check["unit"], check["unit"]), None, check["accepted"], check["source"],
                  check["note"]) for check in history.get("history_checks", ()))


def outer_rows(history):
    rows = tuple((f"outer_{check['key']}", "Outer systems", check["label"],
                  {"number": "ratio"}.get(check["unit"], check["unit"]), None, check["accepted"], check["source"],
                  check["note"]) for check in history.get("outer_checks", ()))
    if not history.get("outer_checks"):
        return rows
    return rows + tuple((f"gameplay_{key}", "Gameplay targets", label, "percent", None, [1 / 3, 1.0], "",
                         "Design target from the game: more than a third of systems that have planets.")
                        for key, label in GAMEPLAY_ROWS)


def local_metrics(grid=None, **generator):
    """Measure the local census checks. Extra keyword arguments go to the generator."""
    grid = grid or load_grid()
    stars, white_dwarf_shares, m_shares = [], [], []
    brown_dwarfs, low_mass = [], []
    for seed in CENSUS_SEEDS:
        counts = Counter()
        bd = lm = 0
        for birth in neighbourhood(seed, 25, **generator):
            count_census_star(counts, grid.evolve(birth))
            if hypot(*(a - b for a, b in zip(birth.position_pc, SUN))) <= 20:
                bd += 0.025 <= birth.initial_mass < HYDROGEN_LIMIT
                lm += HYDROGEN_LIMIT <= birth.initial_mass < 0.60
        visible = sum(counts[kind] for kind in VISIBLE_STARS)
        stars.append(visible)
        white_dwarf_shares.append(counts["White dwarf"] / visible)
        m_shares.append(counts["Photometric M-dwarf candidate"] / visible)
        brown_dwarfs.append(bd)
        low_mass.append(lm)
    white_dwarfs = [sum(grid.evolve(birth).kind == "White dwarf" for birth in neighbourhood(seed, 40, **generator))
                    for seed in WHITE_DWARF_SEEDS]
    systems = defaultdict(lambda: [0, 0.0, 0])  # objects, primary mass, has companions
    for seed in CENSUS_SEEDS:
        for birth in neighbourhood(seed, 20, **generator):
            key = (seed, getattr(birth, "system_id", birth.id))
            row = systems[key]
            row[0] += 1
            if getattr(birth, "component", 0) == 0:
                row[1] = birth.initial_mass
    stellar = [row for row in systems.values() if row[1] >= HYDROGEN_LIMIT]
    sunlike = [row for row in stellar if 0.6 <= row[1] < 1.05]
    return {
        "stars_25pc": median(stars), "white_dwarf_share_25pc": mean(white_dwarf_shares),
        "m_dwarf_share_25pc": mean(m_shares), "white_dwarfs_40pc": mean(white_dwarfs),
        "brown_dwarfs_20pc": mean(brown_dwarfs), "low_mass_stars_20pc": mean(low_mass),
        "objects_per_stellar_system_20pc": sum(row[0] for row in stellar) / len(stellar),
        "multiple_share_sunlike_20pc": sum(row[0] > 1 for row in sunlike) / len(sunlike),
    }


def structure_metrics():
    """Measure the outer-disc checks for the current model with the benchmark code that defined them."""
    from .model import DEFAULT_OUTER_DISC
    from .outer_disc_experiment import RED_CLUMP_WINDOWS
    from .outer_disc_flare import height_above_warp, integrated_checks
    from .outer_red_clump import (DATA_PATH, Trial, clump_number_fractions, intrinsic_counts, load_cells, metrics,
                                  survey_expected, window_tallies)
    from .structure_benchmark import population_weights, ring_mass, young_mass_fractions

    grid = load_grid()
    checks = integrated_checks(DEFAULT_OUTER_DISC)
    weights = (population_weights(grid, 0, 12000), *(population_weights(grid, p) for p in (1, 2, 3)))
    values = {"tail_decline": checks["last_kpc_drop"][0], "along_across_12kpc": checks["along_across"][0],
              "total_mass_12kpc": ring_mass(12000, weights, young_mass_fractions(grid), "total_mass")}
    _, cells = load_cells(DATA_PATH)
    _, mask, threshold, distance = RED_CLUMP_WINDOWS[0]
    intrinsic = intrinsic_counts(cells, clump_number_fractions(cells), Trial("Flare"), outer_disc=DEFAULT_OUTER_DISC)
    sectors, _, heights = window_tallies(cells, survey_expected(cells, intrinsic, mask), mask, threshold, distance,
                                         height_at=height_above_warp)
    scores = metrics(sectors, heights)["reserved"]
    values["giant_region_error"] = exp(scores["sector_log_rms"]) - 1
    values["giant_height_error"] = exp(scores["vertical_log_rms"]) - 1
    outer = next(region for region in compare_age_heights()["regions"] if region["name"] == "Outer disc")
    values["age_height_error_12kpc"] = median(abs(band["simulated_half_mass_height_pc"]
                                                  / band["reference_half_mass_height_pc"] - 1)
                                              for band in outer["bands"])
    return values, {key: MODEL_VERSION for key in values}


def record(version=MODEL_VERSION, local=None):
    history = json.loads(HISTORY_PATH.read_text(encoding="utf-8")) if HISTORY_PATH.exists() else {"versions": {}}
    structure, measured = structure_metrics()
    planets, checks = planet_metrics()
    history["versions"][str(version)] = {"values": {**structure, **planets, **(local or local_metrics())},
                                        "structure_measured_on": measured}
    # Keep the planet check definitions with the history so the report can be redrawn without rerunning.
    history["planet_checks"] = [{key: checks[name][key] for key in ("key", "label", "unit", "accepted", "source", "note")}
                                for name in PLANET_CHECKS]
    worlds, world_checks = world_metrics()
    history["versions"][str(version)]["values"].update(worlds)
    history["world_checks"] = [{key: world_checks[name][key] for key in ("key", "label", "unit", "accepted", "source",
                                                                        "note")} for name in WORLD_CHECKS]
    outer, outer_checks = outer_metrics()
    history["versions"][str(version)]["values"].update(outer)
    history["outer_checks"] = [{key: outer_checks[name][key] for key in ("key", "label", "unit", "accepted", "source",
                                                                        "note")} for name in OUTER_CHECKS]
    HISTORY_PATH.write_text(json.dumps(history, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    return history


def planet_rows(history):
    return tuple((f"planet_{check['key']}", "Planets", check["label"], {"number": "ratio"}.get(check["unit"], check["unit"]),
                  None, check["accepted"], check["source"], check["note"]) for check in history.get("planet_checks", ()))


def scorecard(history):
    versions = sorted(history["versions"], key=int)
    rows = []
    for key, group, label, unit, reference, accepted, source, note in (METRICS + planet_rows(history)
                                                                         + outer_rows(history) + world_rows(history)
                                                                         + history_rows(history)):
        cells = []
        for version in versions:
            entry = history["versions"][version]
            value = entry["values"].get(key)
            measured = entry.get("structure_measured_on", {}).get(key)
            inside = None if value is None or accepted is None else accepted[0] <= value <= accepted[1]
            cells.append({"version": int(version), "value": value, "inside": inside,
                          "measured_on": measured if measured is not None and str(measured) != version else None})
        rows.append({"key": key, "group": group, "label": label, "unit": unit, "reference": reference,
                     "accepted": accepted, "source": source, "note": note, "cells": cells})
    return {"versions": [int(v) for v in versions], "rows": rows}


def write_report(card, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(card, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    page = output.with_suffix(".html")
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    page.write_text(template.replace("<!-- SCORECARD_DATA -->", json.dumps(card, allow_nan=False)), encoding="utf-8")
    return page


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="measure the current model and save it")
    parser.add_argument("--record-outer", action="store_true", help="add outer-system rows to the current version")
    parser.add_argument("--record-worlds", action="store_true", help="add world and moon rows to the current version")
    parser.add_argument("--record-later", action="store_true",
                        help="refresh planet, outer, world and history rows for the current version")
    parser.add_argument("--output", type=Path, default=REPORTS / "scorecard.json")
    args = parser.parse_args()
    if args.record:
        history = record()
    elif args.record_outer:
        history = record_outer()
    elif args.record_worlds:
        history = record_worlds()
    elif args.record_later:
        history = record_later()
    else:
        history = json.loads(HISTORY_PATH.read_text(encoding="utf-8"))
    print(write_report(scorecard(history), args.output))


if __name__ == "__main__":
    main()
