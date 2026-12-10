"""Compare generated multiple systems within 20 pc with the Kirkpatrick et al. (2024) census."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import json
from math import log10
from pathlib import Path
from statistics import mean, median, quantiles

from .model import HYDROGEN_LIMIT, MODEL_VERSION, SUN, neighbourhood
from .multiplicity import MULTIPLICITY_EDGES, SystemPlan, triple_is_stable
from .photometry import DATA

RADIUS_PC = 20
SEEDS = tuple(range(42, 66))
REFERENCE_PATH = DATA / "multiplicity_reference.json"
# Duchêne & Kraus (2013), Table 1, log-normal peaks in separation.
SEPARATION_PEAKS_AU = (("Brown dwarfs", 0.01, 0.1, 4.5), ("M dwarfs", 0.1, 0.5, 5.3),
                       ("Solar type", 0.7, 1.3, 45.0))
SOURCES = {"census": "https://exoplanetarchive.ipac.caltech.edu/docs/20pcCensus.html",
           "duchene_kraus": "https://arxiv.org/abs/1303.3028",
           "raghavan": "https://arxiv.org/abs/1007.0414",
           "moe_di_stefano": "https://arxiv.org/abs/1606.05347"}


def bin_index(mass):
    return min(len(MULTIPLICITY_EDGES) - 2, max(0, sum(mass >= edge for edge in MULTIPLICITY_EDGES) - 1))


def systems_in(seed, radius=RADIUS_PC, center=SUN):
    """Group generated objects into systems, keyed by the primary's identifier."""
    systems = defaultdict(list)
    for birth in neighbourhood(seed, radius, center):
        systems[birth.system_id].append(birth)
    return systems


def tally(seed):
    counts = defaultdict(Counter)
    separations = defaultdict(list)
    unstable = triples = 0
    for members in systems_in(seed).values():
        primary = next(member for member in members if member.component == 0)
        size = len(members)
        row = counts[bin_index(primary.initial_mass)]
        row["systems"] += 1
        row["components"] += size
        row["single" if size == 1 else "binary" if size == 2 else "higher_order"] += 1
        inner = next((member.orbit for member in members if member.component == 1), None)
        if inner is not None:
            separations[primary.initial_mass].append(inner.semimajor_au)
        if size == 3:
            triples += 1
            plan_masses = tuple(member.initial_mass for member in sorted(members, key=lambda m: m.component))
            orbits = tuple(member.orbit for member in sorted(members, key=lambda m: m.component)[1:])
            unstable += not triple_is_stable(SystemPlan(plan_masses, orbits))
    return counts, separations, triples, unstable


def fractions(row):
    systems = row["systems"]
    if not systems:
        return None
    return {"multiple": (row["binary"] + row["higher_order"]) / systems,
            "higher_order": row["higher_order"] / systems,
            "components_per_system": row["components"] / systems}


def spread(values):
    if len(values) < 2:
        return [values[0], values[0]] if values else [None, None]
    levels = quantiles(values, n=40, method="inclusive")
    return [levels[0], levels[-1]]


def stellar_primary_ratio(bins):
    rows = [row for row in bins if row["primary_mass"][0] >= HYDROGEN_LIMIT]
    systems = sum(row["systems"] for row in rows)
    return sum(row["components"] for row in rows) / systems if systems else None


def benchmark(seeds=SEEDS):
    reference = json.loads(REFERENCE_PATH.read_text(encoding="utf-8"))
    per_seed = [tally(seed) for seed in seeds]
    bins = []
    for index, (lower, upper) in enumerate(zip(MULTIPLICITY_EDGES, MULTIPLICITY_EDGES[1:])):
        census = reference["bins"][index]
        rows = [counts[index] for counts, *_ in per_seed]
        draws = [fractions(row) for row in rows if row["systems"]]
        pooled = Counter()
        for row in rows:
            pooled.update(row)
        model = fractions(pooled)
        bins.append({
            "primary_mass": [lower, upper],
            "calibrated_to_census": lower >= HYDROGEN_LIMIT and upper <= 2.0,
            "census": {**census, **(fractions(census) or {})},
            "model": None if model is None else {
                **model, "systems": pooled["systems"] / len(seeds),
                "components": pooled["components"] / len(seeds),
                "multiple_range": spread([d["multiple"] for d in draws]),
                "higher_order_range": spread([d["higher_order"] for d in draws])},
        })
    model_bins = [{"primary_mass": row["primary_mass"], **(row["model"] or {"systems": 0, "components": 0})}
                  for row in bins]
    separations = defaultdict(list)
    for _, seps, _, _ in per_seed:
        for mass, values in seps.items():
            separations[mass].extend(values)
    orbit_rows = []
    for label, lower, upper, peak in SEPARATION_PEAKS_AU:
        values = sorted(a for mass, items in separations.items() if lower <= mass < upper for a in items)
        orbit_rows.append({"label": label, "primary_mass": [lower, upper], "published_peak_au": peak,
                           "binaries": len(values),
                           "median_au": 10 ** median(log10(a) for a in values) if values else None})
    triples = sum(item[2] for item in per_seed)
    unstable = sum(item[3] for item in per_seed)
    systems = [sum(row["systems"] for row in counts.values()) for counts, *_ in per_seed]
    objects = [sum(row["components"] for row in counts.values()) for counts, *_ in per_seed]
    return {
        "model_version": MODEL_VERSION, "radius_pc": RADIUS_PC, "seeds": list(seeds), "sources": SOURCES,
        "bins": bins,
        "totals": {"model_systems": mean(systems), "model_objects": mean(objects),
                   "census_systems": reference["systems"], "census_components": reference["components"],
                   "census_unassigned_systems": reference["unassigned_systems"],
                   "model_components_per_stellar_system": stellar_primary_ratio(model_bins),
                   "census_components_per_stellar_system": stellar_primary_ratio(reference["bins"])},
        "orbits": orbit_rows,
        "triples": {"count": triples, "unstable": unstable},
    }


def write_report(result, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    page = output.with_suffix(".html")
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    page.write_text(template.replace("<!-- SYSTEMS_DATA -->", json.dumps(result, allow_nan=False)), encoding="utf-8")
    return page


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("reports/multiple-systems.json"))
    args = parser.parse_args()
    print(write_report(benchmark(), args.output))


if __name__ == "__main__":
    main()
