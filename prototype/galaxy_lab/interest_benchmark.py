"""Phase 5a report: trait frequencies, validation, regional interest and finds per 100 jumps."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import json
from math import dist, sqrt
from multiprocessing import Pool
from pathlib import Path
from random import Random
from statistics import median

from .clusters import groups_in_sphere
from .interest import (CALIBRATION_SEEDS, TIERS, TRAIT_LABELS, VALIDATION_SEEDS, collect, load_table, raw_score,
                       sample_systems, score)
from .model import SUN, neighbourhood
from .stellar import load_grid
from .system_view import system_record

REGION_RADIUS_PC = 20.0
JUMP_SHELL_PC = (2.0, 8.0)  # provisional jump range for the route model
ROUTES = 10
ARRIVALS = 100
REGIONS = (
    ("Inner disc", (5000.0, 0.0, SUN[2])),
    ("Solar neighbourhood", SUN),
    ("Outer disc", (12000.0, 0.0, SUN[2])),
    ("Thick disc, 1.5 kpc above the plane", (SUN[0], 0.0, 1500.0)),
)
REGION_SEED = 52  # held out from calibration
PROVISIONAL_RATES = [
    ("Large moon from a giant impact", "1 in 12 rocky planets that can keep one", "Elser et al. 2011: 1 in 12 (8%)"),
    ("Bright rings on cold giants", "1 in 4", "no measured range"),
    ("Second, warm belt at the snow line", "1 in 3 stars", "Ballering et al. 2013: 74 of 225 two-temperature discs"),
    ("Instability throws out a planet", "1 in 2 instabilities", "no measured range"),
    ("Dynamically hot planetary systems", "30%", "He, Ford & Ragozzine 2019"),
    ("Hot Jupiters that migrated through the disc", "5%", "WASP-47-like systems; no measured range"),
    ("Rogue planets that are unbound", "99%", "Sumi et al. 2023 do not separate very wide orbits"),
]


def tier_counts(levels):
    return {name: sum(level >= threshold for level in levels) for threshold, name in TIERS}


def _score_systems(args):
    """Interest of every system in a sphere: [(id, distance, interest, planets, reasons)]."""
    seed, centre, radius = args
    grid, table = load_grid(), load_table()
    rows = []
    for system_id, members in sorted(sample_systems(seed, radius, centre).items()):
        record = system_record(seed, members, grid)
        result = score(record, table)
        rows.append((record["id"], dist(record["pc"], centre), result["interest"], len(record["planets"]),
                     [r["label"] for r in result["reasons"]]))
    return rows


def association_centre(seed):
    groups = [g for g in groups_in_sphere(seed, SUN, 1500.0) if g.association]
    nearest = min(groups, key=lambda g: (dist(g.center_pc, SUN), g.id))
    return nearest


def _route(args):
    """One random route: each jump picks uniformly among unvisited systems 2–8 pc away."""
    name, start, route_index = args
    grid, table = load_grid(), load_table()
    rng = Random(f"route:{name}:{route_index}")
    here = start
    visited, arrivals, stranded = set(), [], False
    low, high = JUMP_SHELL_PC
    while len(arrivals) < ARRIVALS:
        systems = defaultdict(list)
        for birth in neighbourhood(REGION_SEED, high, here):
            if low <= dist(birth.position_pc, here) and birth.system_id not in visited:
                systems[birth.system_id].append(birth)
        if not systems:
            stranded = True
            break
        system_id = rng.choice(sorted(systems))
        members = sorted(systems[system_id], key=lambda b: b.component)
        visited.add(system_id)
        record = system_record(REGION_SEED, members, grid)
        result = score(record, table)
        arrivals.append((result["interest"], [r["label"] for r in result["reasons"]]))
        here = members[0].position_pc
    return name, route_index, arrivals, stranded


def route_summary(routes):
    finds = [sum(level >= 2 for level, _ in arrivals) for arrivals, _ in routes]
    remarkable = [sum(level >= 3 for level, _ in arrivals) for arrivals, _ in routes]
    reasons = Counter(reason[0] for arrivals, _ in routes for level, reason in arrivals if level >= 2 and reason)
    jumps = [len(arrivals) for arrivals, _ in routes]
    return {"routes": len(routes), "jumps": sum(jumps), "stranded": sum(stranded for _, stranded in routes),
            "notable_per_100": [round(100 * f / max(j, 1), 1) for f, j in zip(finds, jumps)],
            "median_notable_per_100": median(100 * f / max(j, 1) for f, j in zip(finds, jumps)),
            "chance_of_none": sum(f == 0 for f in finds) / len(finds),
            "remarkable_total": sum(remarkable), "top_reasons": reasons.most_common(8)}


def benchmark(processes=None):
    table = load_table()
    n = table["systems"]
    with Pool(processes) as pool:
        calibration = collect(CALIBRATION_SEEDS, table["sample"]["radius_pc"], processes=processes)
        association = association_centre(REGION_SEED)
        regions = list(REGIONS) + [("Nearest young association", association.center_pc)]
        jobs = [(seed, SUN, table["sample"]["radius_pc"]) for seed in VALIDATION_SEEDS]
        jobs += [(REGION_SEED, centre, REGION_RADIUS_PC) for _, centre in regions]
        scored = pool.map(_score_systems, jobs)
        route_jobs = [(name, centre, index) for name, centre in regions for index in range(ROUTES)]
        route_results = pool.map(_route, route_jobs)

    # Trait frequencies with binomial errors and the spread between calibration seeds.
    per_seed = {}
    for seed, rows in calibration.items():
        counts = Counter(key for _id, keys, extremes in rows for key in system_traits_from_row(keys, extremes, table))
        per_seed[seed] = (len(rows), counts)
    traits = []
    for key, count in sorted(table["counts"].items(), key=lambda kv: -kv[1]):
        p = count / n
        shares = [100 * counts[key] / size for size, counts in per_seed.values()]
        traits.append({"key": key, "label": TRAIT_LABELS[key], "count": count, "percent": 100 * p,
                       "error_percent": 100 * sqrt(p * (1 - p) / n), "scored": key in table["included"],
                       "seed_range_percent": [min(shares), max(shares)]})

    validation = []
    for seed, rows in zip(VALIDATION_SEEDS, scored[:len(VALIDATION_SEEDS)]):
        levels = [row[2] for row in rows]
        validation.append({"seed": seed, "systems": len(rows), **tier_counts(levels)})
    by_planets = defaultdict(list)
    for rows in scored[:len(VALIDATION_SEEDS)]:
        for _, _, level, planets, _ in rows:
            band = "no planets" if planets == 0 else "1–3 planets" if planets <= 3 else "4–7 planets" if planets <= 7 \
                else "8 or more"
            by_planets[band].append(level)
    planet_bands = [{"band": band, "systems": len(levels), **tier_counts(levels)}
                    for band, levels in sorted(by_planets.items(), key=lambda kv: ["no planets", "1–3 planets",
                                                                                   "4–7 planets", "8 or more"].index(kv[0]))]

    region_rows = []
    for (name, centre), rows in zip(regions, scored[len(VALIDATION_SEEDS):]):
        levels = [row[2] for row in rows]
        reasons = Counter(row[4][0] for row in rows if row[2] >= 2 and row[4])
        routes = [(arrivals, stranded) for route_name, _, arrivals, stranded in route_results if route_name == name]
        region_rows.append({"region": name, "centre_pc": list(centre), "systems": len(rows), **tier_counts(levels),
                            "notable_percent": 100 * tier_counts(levels)["notable"] / max(len(rows), 1),
                            "histogram": histogram(levels), "top_reasons": reasons.most_common(6),
                            "route": route_summary(routes)})

    top = top_systems(calibration, table)
    return {"reference_systems": n, "sample": table["sample"], "scored_traits": len(table["included"]),
            "extreme_cuts": table["cuts"], "traits": traits, "validation": validation, "by_planets": planet_bands,
            "regions": region_rows, "association_id": ":".join(map(str, association.id)),
            "jump_shell_pc": list(JUMP_SHELL_PC), "arrivals_per_route": ARRIVALS, "region_seed": REGION_SEED,
            "region_radius_pc": REGION_RADIUS_PC, "top_systems": top, "provisional_rates": PROVISIONAL_RATES}


def system_traits_from_row(keys, extremes, table):
    present = set(keys)
    for key, spec in table["cuts"].items():
        if key in extremes and (extremes[key] >= spec["cut"] if spec["side"] == "max" else extremes[key] <= spec["cut"]):
            present.add(key)
    return present


def histogram(levels):
    edges = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 99.0]
    counts = [sum(lo <= level < hi for level in levels) for lo, hi in zip(edges, edges[1:])]
    return {"edges": edges[:-1], "counts": counts}


def top_systems(calibration, table, count=20):
    scored = []
    for seed, rows in calibration.items():
        for system_id, keys, extremes in rows:
            raw = raw_score(system_traits_from_row(keys, extremes, table), table)[0]
            scored.append((raw, seed, system_id))
    best = sorted(scored, key=lambda row: (-row[0], row[1], row[2]))[:count]
    grid = load_grid()
    out = []
    for raw, seed, system_id in best:
        members = sample_systems(seed, table["sample"]["radius_pc"])[tuple(int(x) for x in system_id.split(":"))]
        record = system_record(seed, members, grid)
        result = score(record, table)
        out.append({"seed": seed, "id": system_id, "summary": record["summary"], "interest": result["interest"],
                    "tier": result["tier"], "reasons": [f"{r['label']}{' (' + ', '.join(r['where']) + ')' if r['where'] else ''}"
                                                        f" · {r['frequency']}" for r in result["reasons"]]})
    return out


def write_report(result, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    page = output.with_suffix(".html")
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    page.write_text(template.replace("<!-- INTEREST_DATA -->", json.dumps(result, allow_nan=False)), encoding="utf-8")
    return page


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("reports/interest.json"))
    args = parser.parse_args()
    print(write_report(benchmark(), args.output))


if __name__ == "__main__":
    main()
