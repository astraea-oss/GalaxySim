"""Score generated planets around generated stars against published occurrence rates.

Hosts come from the galaxy sampler around the Sun with benchmark seeds that the planet
calibration never used, so host mass, metallicity and companions come from the model.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import json
from math import cos, log, log10, pi, sqrt
from pathlib import Path
from statistics import mean, median

from .model import MODEL_VERSION, neighbourhood
from .planets import (EARTH_PER_JUPITER, calibration, companion_suppression, mutual_hill_spacing, planets_for_host,
                      stability_limits)
from .stellar import load_grid

SEEDS = tuple(range(42, 54))
RADIUS_PC = 25
FGK = frozenset(("F", "G", "K"))
HOT_JUPITER = (10.0, 0.3 * EARTH_PER_JUPITER)
SOURCES = {
    "wright": "https://arxiv.org/abs/1205.2273",
    "dressing": "https://arxiv.org/abs/1501.01623",
    "fulton2021": "https://arxiv.org/abs/2105.11584",
    "johnson": "https://arxiv.org/abs/1005.3084",
    "fulton2017": "https://arxiv.org/abs/1703.10375",
    "weiss": "https://arxiv.org/abs/1706.06204",
    "moe_kratter": "https://arxiv.org/abs/1912.01699",
    "holman_wiegert": "https://arxiv.org/abs/astro-ph/9809315",
    "bonfils": "https://arxiv.org/abs/1111.5019",
    "sag13": "https://arxiv.org/abs/1802.09602",
}


def minimum_mass(planet):
    return planet.minimum_mass_earth


def generated_hosts(seeds=SEEDS, radius=RADIUS_PC):
    grid = load_grid()
    for seed in seeds:
        systems = defaultdict(list)
        for birth in neighbourhood(seed, radius):
            systems[birth.system_id].append(birth)
        for members in systems.values():
            members = tuple(sorted(members, key=lambda b: b.component))
            for birth in members:
                star = grid.evolve(birth)
                yield seed, birth, members, star, grid


def benchmark(seeds=SEEDS):
    rows = []  # (birth, members, star, planets)
    record = Counter()
    for seed, birth, members, star, grid in generated_hosts(seeds):
        planets = planets_for_host(seed, birth, members, star, grid, record=record)
        rows.append((birth, members, star, planets))

    def share(hosts, test):
        hosts = list(hosts)
        return sum(1 for row in hosts if test(row[3])) / len(hosts), len(hosts)

    fgk = [row for row in rows if row[2].kind in FGK]
    m_dwarfs = [row for row in rows if row[2].kind == "M"]
    survey = [row for row in rows if 0.8 <= row[0].initial_mass < 1.5 and row[2].kind in FGK]

    hot_jupiters, fgk_count = share(fgk, lambda planets: any(
        p.period_days < HOT_JUPITER[0] and minimum_mass(p) > HOT_JUPITER[1] for p in planets))
    small_m = mean(sum(1 for p in planets if p.population == "small" and 1 <= p.radius_earth < 4
                       and p.period_days < 200) for *_, planets in m_dwarfs)
    giant_band = {band: mean(sum(1 for p in planets if p.population == "giant" and band[0] <= p.semimajor_au < band[1]
                                 and minimum_mass(p) >= 30) for *_, planets in survey) * 100
                  for band in ((2.0, 8.0), (8.0, 32.0))}
    # Rough conservative habitable zone (Earth-normalised flux 0.36–1.1) for 1–2 R⊕ planets.
    habitable_m = mean(sum(1 for p in planets if p.population == "small" and 1 <= p.radius_earth < 2
                           and star.luminosity and 0.36 <= star.luminosity / p.semimajor_au ** 2 <= 1.1)
                       for _, _, star, planets in m_dwarfs)
    m_giants, m_count = share(m_dwarfs, lambda planets: any(
        10 <= p.period_days < 100 and 100 <= minimum_mass(p) <= 1000 for p in planets))

    # Giant-host fraction against metallicity, Sun-like survey hosts.
    bins = defaultdict(lambda: [0, 0])
    for birth, _, star, planets in survey:
        key = round(birth.feh / 0.2) * 0.2
        bins[key][0] += 1
        # Johnson et al. (2010): giants inside 2.5 au detectable by RV (about M sin i ≥ 0.3 M_J).
        bins[key][1] += any(p.population == "giant" and p.semimajor_au < 2.5 and minimum_mass(p) >= 95 for p in planets)
    points = [(feh, hits / total) for feh, (total, hits) in sorted(bins.items()) if total >= 150 and hits > 0]
    xs, ys = [p[0] for p in points], [log10(p[1]) for p in points]
    slope = linear_slope(xs, ys) if len(points) >= 3 else None

    # Radius valley: occurrence per ln R at 1.5–2.0 against 1.0–1.5 and 2.0–3.0, P < 100 d, FGK.
    valley = Counter()
    for *_, planets in fgk:
        for p in planets:
            if p.population == "small" and p.period_days < 100:
                for name, (lo, hi) in (("below", (1.0, 1.5)), ("gap", (1.5, 2.0)), ("above", (2.0, 3.0))):
                    if lo <= p.radius_earth < hi:
                        valley[name] += 1 / log(hi / lo)
    valley_ratio = valley["gap"] / ((valley["below"] + valley["above"]) / 2)

    # Architecture of small-planet systems around FGK hosts, like the Kepler multis in Weiss et al.
    ratios, spacings, sizes = [], [], []
    for birth, _, star, planets in fgk:
        small = [p for p in planets if p.population == "small"]
        for a, b in zip(small, small[1:]):
            ratios.append(b.period_days / a.period_days)
            spacings.append(mutual_hill_spacing((a.mass_earth, a.semimajor_au), (b.mass_earth, b.semimajor_au),
                                                birth.initial_mass * 332946.0))
            sizes.append((log(a.radius_earth), log(b.radius_earth)))
    size_corr = correlation([s[0] for s in sizes], [s[1] for s in sizes])
    outer_larger = mean(1.0 if y > x else 0.0 for x, y in sizes)

    # Companion suppression for Sun-like primaries (singles count as unsuppressed).
    sunlike = [row for row in rows if row[0].component == 0 and 0.8 <= row[0].initial_mass < 1.2
               and row[2].kind in FGK]
    suppressed = mean(1 - companion_suppression(stability_limits(members)[0][1]) for _, members, _, _ in sunlike)

    # Stability ceiling violations.
    violations = 0
    for birth, members, star, planets in rows:
        limit = stability_limits(members)[birth.component][0]
        violations += sum(1 for p in planets if star.kind not in ("Evolved", "White dwarf")
                          and p.semimajor_au * (1 + p.eccentricity) > limit)

    white_dwarfs = [row for row in rows if row[2].kind == "White dwarf"]
    totals = Counter()
    for *_, planets in rows:
        for p in planets:
            totals[p.population] += 1
    checks = [
        check("hot_jupiters", "Hot Jupiters around FGK stars", hot_jupiters, [0.005, 0.012], "percent",
              "wright", f"Share of {fgk_count:,} F, G and K stars with P < 10 d and M sin i > 0.3 M_J. "
              "Kepler finds about 0.5%, radial-velocity surveys 1.2 ± 0.38%."),
        check("small_per_m_dwarf", "Small planets (1–4 R⊕, P < 200 d) per M dwarf", small_m, [2.3, 2.7], "number",
              "dressing", f"{len(m_dwarfs):,} M dwarfs, including those with companions."),
        check("giants_2_8", "Giants per 100 Sun-like stars, 2–8 au (calibrated)", giant_band[(2.0, 8.0)],
              [12.3, 16.1], "number", "fulton2021", "M sin i ≥ 30 M⊕; hosts 0.5–1.5 M☉."),
        check("giants_8_32", "Giants per 100 Sun-like stars, 8–32 au (not fitted)", giant_band[(8.0, 32.0)],
              [6.5, 11.9], "number", "fulton2021", "Held out: only the 2–8 au band sets the normalisation. F, G, K hosts of 0.8–1.5 M☉, M sin i."),
        check("m_dwarf_habitable", "Habitable-zone planets of 1–2 R⊕ per M dwarf", habitable_m, [0.16, 0.55],
              "number", "dressing", "Published conservative zone: 0.16 Earth-size + 0.12 super-Earths per M dwarf "
              "(about 0.28, with wide errors). The model uses a fixed flux band, so this is approximate."),
        check("m_dwarf_giants", "M dwarfs with a giant at 10–100 d", m_giants, [0.01, 0.05], "percent", "bonfils",
              "M sin i 100–1000 M⊕; published 2% (+3/−1)."),
        check("giant_metallicity_slope", "Giant-host fraction vs [Fe/H] (log slope)", slope, [0.9, 1.5], "number",
              "johnson", "F, G, K hosts of 0.8–1.5 M☉ with a giant (M sin i ≥ 0.3 M_J) inside 2.5 au, as in Johnson et al.; "
              "published f ∝ 10^(1.2 [Fe/H])."),
        check("radius_valley", "Occurrence at 1.5–2.0 R⊕ relative to neighbours, P < 100 d", valley_ratio,
              [0.0, 0.5], "ratio", "fulton2017", "Per ln R; published deficit is at least a factor of 2."),
        check("period_ratio_floor", "Adjacent period ratios below 1.2", sum(r < 1.2 for r in ratios), [0, 0], "count",
              "weiss", "A placement rule, reported to confirm it holds."),
        check("hill_median", "Median spacing of adjacent small planets around FGK stars (mutual Hill radii)", median(spacings),
              [15.0, 30.0], "number", "weiss", "About 20 is most common in Kepler multis; 10 is a placement floor."),
        check("size_correlation", "Correlation of adjacent planet sizes around FGK stars (log R)", size_corr, [0.2, 1.0], "number",
              "weiss", "Positive means neighbours are similar in size, as in Kepler multis."),
        check("outer_larger", "Adjacent pairs around FGK stars where the outer planet is larger", outer_larger, [0.55, 0.75],
              "percent", "weiss", "Published 65%. Not built in; a check of the period–size shape."),
        check("binary_suppression", "Sun-like primaries whose close planets a companion suppresses", suppressed,
              [0.28, 0.38], "percent", "moe_kratter", "Volume-limited target 33% ± 5%, derived by Moe & Kratter "
              "with 0.67 companions per Sun-like star; this model has about 0.58 from the 20-pc census."),
        check("stability_violations", "Planets beyond a binary's stability limit", violations, [0, 0], "count",
              "holman_wiegert", "Main-sequence hosts; evolved hosts have widened orbits."),
    ]
    return {
        "model_version": MODEL_VERSION, "seeds": list(seeds), "radius_pc": RADIUS_PC, "sources": SOURCES,
        "checks": checks,
        "population": {"hosts": len(rows), "small_planets": totals["small"], "giants": totals["giant"],
                       "white_dwarfs": len(white_dwarfs),
                       "white_dwarfs_with_planets": sum(1 for *_, planets in white_dwarfs if planets),
                       "pruning": dict(record)},
        "calibration_giant_rate": calibration()["giant_rate"],
    }


def linear_slope(xs, ys):
    mx, my = mean(xs), mean(ys)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)


def correlation(xs, ys):
    mx, my = mean(xs), mean(ys)
    covariance = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    return covariance / sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))


def check(key, label, value, accepted, unit, source, note):
    inside = None if value is None else accepted[0] <= value <= accepted[1]
    return {"key": key, "label": label, "value": value, "accepted": accepted, "unit": unit,
            "source": SOURCES[source], "note": note, "inside": inside}


def write_report(result, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    page = output.with_suffix(".html")
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    page.write_text(template.replace("<!-- PLANET_DATA -->", json.dumps(result, allow_nan=False)), encoding="utf-8")
    return page


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("reports/planet-population.json"))
    args = parser.parse_args()
    print(write_report(benchmark(), args.output))


if __name__ == "__main__":
    main()
