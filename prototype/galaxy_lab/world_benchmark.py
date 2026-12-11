"""Score Phase 4c worlds, moons and rings against Solar System and exoplanet data.

Hosts and planets come from the galaxy sampler and Phases 4a/4b on benchmark seeds. Checks
say whether they are implementation fixtures, calibration (data used to build a relation),
correlated cross-checks or held out.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import json
from math import pi, sqrt
from pathlib import Path
from statistics import median

from .model import MODEL_VERSION, neighbourhood
from .moons import MOON_MODEL_VERSION, migrate, system_worlds
from .outer import OUTER_MODEL_VERSION, system_bodies
from .planets import PLANET_MODEL_VERSION, Planet
from .stellar import load_grid
from .worlds import (EARTH_KG, EARTH_M, G, WORLD_MODEL_VERSION, YEAR_S, Host, derive, habitable_zone,
                     shoreline_probability, tidal_heat_flux)

SEEDS = tuple(range(42, 46))
RADIUS_PC = 25
FGK = frozenset(("F", "G", "K"))
# Kopparapu et al. (2013) limits, used by Dressing & Charbonneau (2015).
KOPPARAPU_2013 = {
    "recent_venus": (1.7753, 1.4316e-4, 2.9875e-9, -7.5702e-12, -1.1635e-15),
    "moist_greenhouse": (1.0140, 8.1774e-5, 1.7063e-9, -4.3241e-12, -6.6462e-16),
    "maximum_greenhouse": (0.3438, 5.8942e-5, 1.6558e-9, -3.0045e-12, -5.2983e-16),
    "early_mars": (0.3179, 5.4513e-5, 1.5313e-9, -2.7786e-12, -4.8997e-16),
}
# Rocky exoplanets with emission measurements: (mass M⊕, radius R⊕, flux F⊕, L★/L☉, has a thick atmosphere).
FIXTURES = {
    "LHS 3844 b": (2.37, 1.286, 73.7, 0.0029, False),
    "GJ 1132 b": (1.84, 1.19, 19.3, 0.00438, False),
    "TRAPPIST-1 b": (1.374, 1.116, 4.153, 0.000553, False),
    "TRAPPIST-1 c": (1.308, 1.097, 2.214, 0.000553, False),
    "GJ 367 b": (0.633, 0.699, 576.0, 0.029, False),
    "55 Cnc e": (8.8, 1.95, 2390.0, 0.57, True),
}
SOLAR_SYSTEM = {  # (mass M⊕, radius R⊕, flux F⊕, has an atmosphere)
    "Mercury": (0.0553, 0.383, 6.67, False), "Venus": (0.815, 0.949, 1.91, True), "Earth": (1.0, 1.0, 1.0, True),
    "Moon": (0.0123, 0.273, 1.0, False), "Mars": (0.107, 0.532, 0.43, True),
}
SOURCES = {
    "bryson": "https://arxiv.org/abs/2010.14812", "dressing": "https://arxiv.org/abs/1501.01623",
    "shoreline": "https://arxiv.org/abs/2507.02136", "lopez": "https://arxiv.org/abs/1311.0329",
    "thorngren": "https://arxiv.org/abs/1511.07854", "canup": "https://www2.boulder.swri.edu/~robin/canupward2006.pdf",
    "teachey": "https://arxiv.org/abs/1707.08563", "elser": "https://arxiv.org/abs/1105.4616",
    "aizawa": "https://doi.org/10.3847/1538-3881/aab9a1", "io": "https://www.nature.com/articles/nature08108",
    "moon": "https://doi.org/10.1016/j.icarus.2004.02.001",
    "rogers": "https://arxiv.org/abs/1407.4457",
}


def k13_limit(name, temperature):
    s0, a, b, c, d = KOPPARAPU_2013[name]
    t = min(7200.0, max(2600.0, temperature)) - 5780.0
    return s0 + a * t + b * t ** 2 + c * t ** 3 + d * t ** 4


def collect(seeds=SEEDS, radius=RADIUS_PC, **options):
    grid = load_grid()
    rows = []  # (seed, members, stars, components, planet, world, moons)
    stars_by_seed = []
    for seed in seeds:
        grouped = defaultdict(list)
        for birth in neighbourhood(seed, radius):
            grouped[birth.system_id].append(birth)
        for key in sorted(grouped):
            members = sorted(grouped[key], key=lambda b: b.component)
            if members[0].initial_mass < 0.075:
                continue
            stars = [grid.evolve(b) for b in members]
            stars_by_seed.append((seed, members, stars))
            for components, planets in system_worlds(seed, members, stars, system_bodies(seed, members, grid),
                                                     **options).items():
                for planet, world, moons in planets:
                    rows.append((seed, members, stars, components, planet, world, moons))
    return rows, stars_by_seed


def occurrence(rows, systems):
    """Radius-selected habitable-zone planets per eligible star, no composition filter."""
    by_star = defaultdict(list)
    for seed, members, stars, components, planet, world, moons in rows:
        if len(components) == 1:
            by_star[(seed, members[0].system_id, components[0])].append((planet, world))
    bryson, dc_cons, dc_opt = [0, 0], [0, 0], [0, 0]
    for seed, members, stars in systems:
        for birth, star in zip(members, stars):
            planets = by_star.get((seed, birth.system_id, birth.component), [])
            if star.kind in FGK and star.temperature and 4800 <= star.temperature <= 6300:
                bryson[0] += 1
                bryson[1] += sum(1 for p, w in planets if 0.5 <= p.radius_earth <= 1.5
                                 and habitable_zone(w.flux_earth, star.temperature) == "conservative")
            if star.kind == "M" and star.temperature and star.temperature < 4000:
                dc_cons[0] += 1
                dc_opt[0] += 1
                for p, w in planets:
                    if 1.0 <= p.radius_earth <= 1.5:
                        f = w.flux_earth
                        if k13_limit("maximum_greenhouse", star.temperature) <= f <= k13_limit("moist_greenhouse", star.temperature):
                            dc_cons[1] += 1
                        if k13_limit("early_mars", star.temperature) <= f <= k13_limit("recent_venus", star.temperature):
                            dc_opt[1] += 1
    share = lambda pair: pair[1] / pair[0] if pair[0] else None
    return {"bryson": share(bryson), "bryson_stars": bryson[0], "dc_conservative": share(dc_cons),
            "dc_optimistic": share(dc_opt), "m_dwarfs": dc_cons[0]}


def fixtures():
    out = {}
    for name, (m, r, f, lum, has) in FIXTURES.items():
        escape = sqrt(2 * G * m * EARTH_KG / (r * EARTH_M)) / 1000
        out[name] = {"probability": shoreline_probability(f, escape, lum), "observed_atmosphere": has}
    for name, (m, r, f, has) in SOLAR_SYSTEM.items():
        escape = sqrt(2 * G * m * EARTH_KG / (r * EARTH_M)) / 1000
        out[name] = {"probability": shoreline_probability(f, escape, 1.0), "observed_atmosphere": has}
    return out


def earth_moon_distance():
    mp, rp = EARTH_KG, EARTH_M
    corotation = (G * mp * (5 * 3600) ** 2 / (4 * pi ** 2)) ** (1 / 3)
    return migrate(4 * rp, 0.0123 * mp, mp, rp, corotation, 4.5e9 * YEAR_S, 100.0, 0.3) / rp


def benchmark(seeds=SEEDS, sensitivity=True):
    rows, systems = collect(seeds)
    occ = occurrence(rows, systems)
    fix = fixtures()
    worlds = [w for *_, w, _ in rows]
    planets = [p for *_, p, _, _ in rows]
    gas_dwarfs = [w.envelope_fraction for w in worlds if w.bulk == "gas dwarf" and w.envelope_fraction]
    jupiters = [w.heavy_elements_earth for p, w in zip(planets, worlds) if 0.8 * 317.83 <= p.mass_earth <= 1.2 * 317.83]
    giants = [(p, w, m) for *_, p, w, m in rows if w.bulk in ("gas giant", "sub-Saturn")]
    ratios = [sum(x.mass_earth for x in m.moons if x.origin == "regular") / p.mass_earth for p, w, m in giants
              if any(x.origin == "regular" for x in m.moons)]
    warm = [(p, w, m) for *_, p, w, m in rows if 0.1 <= p.semimajor_au <= 1.0 and p.radius_earth > 2]
    galilean = (sum(1 for p, w, m in warm
                    if sum(x.mass_earth for x in m.moons if x.origin == "regular") >= 1e-4 * p.mass_earth) / len(warm)
                if warm else None)
    rocky = [(p, w, m) for *_, p, w, m in rows if w.bulk in ("Earth-like rock", "iron-rich rock", "water-rich")]
    impact = sum(1 for p, w, m in rocky if any(x.origin == "impact" for x in m.moons)) / len(rocky)
    impact_formed = sum(1 for p, w, m in rocky if "impact" in m.formed) / len(rocky)
    short_giants = [(p, w, m) for p, w, m in giants if p.period_days < 50]
    wide_rings = (sum(1 for p, w, m in short_giants if m.ring_outer_rp and m.ring_outer_rp > 2) / len(short_giants)
                  if short_giants else 0.0)
    def rocky_share(low, high):
        sel = [w for p, w in zip(planets, worlds) if low <= p.radius_earth < high and p.population != "giant"]
        rocky_types = ("Earth-like rock", "iron-rich rock")
        return sum(w.bulk in rocky_types for w in sel) / len(sel) if sel else None

    calibration_hits = sum((v["probability"] >= 0.5) == v["observed_atmosphere"] for v in fix.values())
    checks = [
        check("bryson", "Rocky planets 0.5–1.5 R⊕ in the conservative habitable zone per Sun-like star (4800–6300 K)",
              occ["bryson"], [0.16, 1.50], "number", "bryson", "0.37 (+0.48/−0.21) to 0.60 (+0.90/−0.36), two "
              f"completeness extrapolations. Every planet counted, no composition filter; {occ['bryson_stars']} stars.",
              "held out (tests Phase 4a with the new limits)"),
        check("dc_conservative", "1–1.5 R⊕ planets per M dwarf, moist to maximum greenhouse (Kopparapu 2013)",
              occ["dc_conservative"], [0.09, 0.33], "number", "dressing", "0.16 (+0.17/−0.07).",
              "correlated cross-check (Phase 4a used this survey)"),
        check("dc_optimistic", "1–1.5 R⊕ planets per M dwarf, recent Venus to early Mars", occ["dc_optimistic"],
              [0.16, 0.42], "number", "dressing", "0.24 (+0.18/−0.08).", "correlated cross-check"),
        check("shoreline_fixtures", "Planets on the observed side of the 3D cosmic shoreline", calibration_hits,
              [len(fix), len(fix)], "count", "shoreline", "; ".join(f"{k} {100 * v['probability']:.0f}%"
                                                                     for k, v in fix.items()) + " chance of an atmosphere.",
              "calibration (the fit used these)"),
        check("rocky_small", "Planets of 1–1.5 R⊕ that come out rocky", rocky_share(1.0, 1.5), [0.6, 1.0], "percent",
              "rogers", "Rogers (2015): most planets below about 1.6 R⊕ are rocky.", "held out"),
        check("rocky_large", "Planets of 1.75–3 R⊕ that come out rocky", rocky_share(1.75, 3.0), [0.0, 0.1], "percent",
              "rogers", "Rogers (2015): most planets above 1.6 R⊕ are not rocky.", "held out"),
        check("envelope_median", "Median hydrogen envelope of gas dwarfs (fraction of mass)",
              median(gas_dwarfs) if gas_dwarfs else None, [0.003, 0.03], "percent", "lopez",
              "Lopez & Fortney find most Kepler sub-Neptunes at 0.1–10%, typically about 1%.", "diagnostic"),
        check("jupiter_heavy", "Jupiter-mass planets with 11–30 M⊕ of heavy elements (Juno-based range)",
              sum(11 <= z <= 30 for z in jupiters) / len(jupiters) if jupiters else None, [0.05, 0.5], "percent",
              "thorngren", "Thorngren et al. median 58 M⊕ with a factor 1.82 scatter; one Juno-constrained interior "
              "gives 11–30 M⊕. Inside the predictive scatter, not an exact match.", "sanity"),
        check("moon_ratio", "Median regular-moon mass relative to the giant planet", median(ratios) if ratios else None,
              [1.0e-4, 2.6e-4], "number", "canup", "Jupiter 2.1, Saturn 2.5, Uranus 1.1 × 10⁻⁴ (after losses).",
              "implementation"),
        check("galilean", "Planets above 2 R⊕ at 0.1–1 au keeping Galilean-like moon mass (≥ 10⁻⁴ of the planet)",
              galilean, [0.0, 0.38], "percent", "teachey", "Teachey et al. η < 0.38 (95%), best 0.16, for 284 Kepler "
              "candidates; selection matched only roughly.", "held out (approximate)"),
        check("impact_moons", "Rocky planets given a large impact moon at formation", impact_formed, [1 / 45, 1 / 4],
              "percent", "elser", "Elser et al. about 1 in 12 (scenarios 1 in 45 to 1 in 4).", "implementation"),
        check("impact_moons_kept", "Rocky planets still keeping that moon today", impact, None, "percent", "elser",
              "Most rocky planets orbit close in and are tidally locked to their star, so their moons spiral in "
              "(Barnes & O'Brien 2002).", "diagnostic"),
        check("rings", "Giants inside 50 days with rings beyond 2 planet radii", wide_rings, [0.0, 0.15], "percent",
              "aizawa", "Aizawa et al. under 15%.", "held out"),
        check("earth_moon", "Moon's distance after 4.5 Gyr from a 4 R⊕ birth orbit (Earth radii)",
              earth_moon_distance(), [40.0, 80.0], "number", "moon", "Today 60.3; Q = 100 and k₂ = 0.3 are priors.",
              "implementation"),
        check("io_heat", "Io's tidal heat flux (W m⁻²) with its measured k₂/Q", tidal_heat_flux(
            1.898e27, 1.8216e6, 4.217e8, 0.0041, 0.015), [1.5, 3.0], "number", "io", "Measured about 2.2.",
              "implementation"),
    ]
    result = {"model_version": MODEL_VERSION, "planet_model_version": PLANET_MODEL_VERSION,
              "outer_model_version": OUTER_MODEL_VERSION, "world_model_version": WORLD_MODEL_VERSION,
              "moon_model_version": MOON_MODEL_VERSION, "seeds": list(seeds), "radius_pc": RADIUS_PC,
              "sources": SOURCES, "checks": checks, "fixtures": fix, "summary": summary(rows)}
    if sensitivity:
        result["sensitivity"] = sensitivity_rows(rows)
    return result


def summary(rows):
    by_host = defaultdict(Counter)
    composition = defaultdict(Counter)
    moon_counts = defaultdict(list)
    rings = Counter()
    habitable_systems = set()
    for seed, members, stars, components, planet, world, moons in rows:
        kind = stars[components[0]].kind
        group = "F, G, K" if kind in FGK else "M dwarf" if kind == "M" else "white dwarf" if kind == "White dwarf" else "other"
        by_host[group][world.label] += 1
        population = "cold (mass-selected)" if planet.population == "cold" else "inner and giants"
        composition[population][world.composition_status] += 1
        moon_counts[world.bulk].append(len(moons.moons))
        rings[moons.rings] += 1
        if world.potentially_habitable:
            habitable_systems.add((seed, members[0].system_id))
    worlds = [w for *_, w, _ in rows]
    return {
        "planets": len(rows),
        "labels_by_host": {k: dict(v.most_common()) for k, v in by_host.items()},
        "composition_status": {k: dict(v) for k, v in composition.items()},
        "moons_per_planet": {k: sum(v) / len(v) for k, v in moon_counts.items()},
        "rings": dict(rings),
        "potentially_habitable": sum(w.potentially_habitable for w in worlds),
        "systems_with_habitable": len(habitable_systems),
        "tidally_locked": sum(w.spin == "tidally locked" for w in worlds) / len(worlds),
        "atmospheres": dict(Counter(w.atmosphere for w in worlds)),
    }


def sensitivity_rows(rows):
    """How many worlds change when uncertain priors change (rederived on the same planets)."""
    out = []
    sample = rows[: min(len(rows), 6000)]
    for name, water, q_scale in (("Water-rich prior even (0.5 inside and beyond the snow line)", (0.5, 0.5), 1.0),
                                 ("Planet tidal Q ten times higher", None, 10.0)):
        changed_label = lost_moons = kept_moons = 0
        from .moons import moons_for
        from .worlds import WATER_PRIOR, host_for
        for seed, members, stars, components, planet, world, moons in sample:
            host = host_for(components, members, stars)
            new = derive(seed, planet, host, water_prior=water or WATER_PRIOR)
            changed_label += new.label != world.label
            new_moons = moons_for(seed, planet, new, host, q_scale=q_scale)
            kept_moons += len(new_moons.moons)
            lost_moons += len(moons.moons)
        out.append({"variant": name, "label_changes": changed_label / len(sample),
                    "moons_relative": kept_moons / lost_moons if lost_moons else None})
    return out


def check(key, label, value, accepted, unit, source, note, status):
    inside = None if value is None or accepted is None else accepted[0] <= value <= accepted[1]
    return {"key": key, "label": label, "value": value, "accepted": accepted, "unit": unit,
            "source": SOURCES[source], "note": note, "status": status, "inside": inside}


def write_report(result, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    page = output.with_suffix(".html")
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    page.write_text(template.replace("<!-- WORLD_DATA -->", json.dumps(result, allow_nan=False)), encoding="utf-8")
    return page


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("reports/worlds.json"))
    args = parser.parse_args()
    print(write_report(benchmark(), args.output))


if __name__ == "__main__":
    main()
