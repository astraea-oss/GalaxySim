"""Record a model version on the fixed nearby white-dwarf benchmark."""
from collections import Counter
from hashlib import blake2b
import json
from math import dist
from statistics import mean
from struct import pack

from .expansion import REMNANT_RANGE, count_remnant, expanded_reference
from .model import MODEL_VERSION, SUN, neighbourhood
from .stellar import DATA, cummings_white_dwarf_mass, load_grid

HISTORY_PATH = DATA / "remnant_history.json"
BENCHMARK_SEED = 42
BENCHMARK_TRIALS = 24
BENCHMARK_RADII = (20, 40)


def benchmark_shares(*, include_cummings_baseline=False):
    grid = load_grid()
    model_draws, baseline_draws = [], []
    inner, outer = BENCHMARK_RADII
    for i in range(BENCHMARK_TRIALS):
        key = blake2b(pack(">QQ", BENCHMARK_SEED, i), person=b"luminosity", digest_size=8)
        seed = int.from_bytes(key.digest(), "big")
        model, baseline = Counter(), Counter()
        for birth in neighbourhood(seed, outer):
            if birth.initial_mass < 0.6 or dist(birth.position_pc, SUN) <= inner:
                continue
            star = grid.evolve(birth)
            if star.kind == "White dwarf":
                count_remnant(model, star.mass)
                if include_cummings_baseline:
                    count_remnant(baseline, cummings_white_dwarf_mass(birth.initial_mass))
        model_draws.append(model)
        if include_cummings_baseline:
            baseline_draws.append(baseline)

    def shares(draws):
        return {key: mean(draw[key] / draw["total"] for draw in draws)
                for key in ("in_range", "above_range")}

    versions = [{"version": MODEL_VERSION, "shares": shares(model_draws)}]
    if include_cummings_baseline:
        versions.insert(0, {"version": 7, "shares": shares(baseline_draws)})
    return versions


def remnant_history():
    return json.loads(HISTORY_PATH.read_text(encoding="utf-8"))


def main():
    if HISTORY_PATH.exists():
        history = remnant_history()
    else:
        history = {"seed": BENCHMARK_SEED, "trials": BENCHMARK_TRIALS,
                   "radius_range_pc": BENCHMARK_RADII, "mass_range": REMNANT_RANGE,
                   "census": expanded_reference()["white_dwarf_shell"]["census"], "versions": []}
    if (history["seed"], history["trials"], tuple(history["radius_range_pc"]), tuple(history["mass_range"])) != (
            BENCHMARK_SEED, BENCHMARK_TRIALS, BENCHMARK_RADII, REMNANT_RANGE):
        raise ValueError("The remnant benchmark definition differs from the stored history")
    # Versions 7 and 8 share births and ages, so the old remnant rule
    # reproduces version 7 on the exact same realizations.
    add_baseline = not history["versions"] and MODEL_VERSION == 8
    versions = {row["version"]: row for row in history["versions"]}
    for row in benchmark_shares(include_cummings_baseline=add_baseline):
        version = row["version"]
        if version in versions and versions[version] != row:
            raise ValueError(f"Model {version} already has a different benchmark result")
        versions[version] = row
    history["versions"] = [versions[version] for version in sorted(versions)]
    HISTORY_PATH.write_text(json.dumps(history, indent=2) + "\n", encoding="utf-8")
    print(HISTORY_PATH)


if __name__ == "__main__":
    main()
