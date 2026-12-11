"""Score Phase 4d: rogue planets, lonely hot Jupiters, eccentric single planets, giant
instabilities and belts, against microlensing, Kepler and debris-disc data."""
from argparse import ArgumentParser
from collections import Counter
import json
from math import cos, log, log10, pi, sin, sqrt
from pathlib import Path
from statistics import mean

from .histories import HISTORY_MODEL_VERSION, instabilities
from .model import MODEL_VERSION, neighbourhood
from .outer_benchmark import (FGK, all_belts, collect, debris_reference, detection_probability, stellar_hosts,
                              system_flux_ratio, wilson)
from .planets import EARTH_PER_JUPITER, PLANET_MODEL_VERSION
from .rogues import REFERENCE_MASS, ROGUE_MODEL_VERSION, ROGUE_UNBOUND_SHARE, neighbourhood_rogues, rogues_per_star

SEEDS = tuple(range(42, 46))
ROGUE_RADIUS_PC = 12
SOURCES = {
    "sumi": "https://arxiv.org/abs/2303.08280", "mroz": "https://arxiv.org/abs/1707.07634",
    "huang": "https://arxiv.org/abs/1601.05095", "mills": "https://arxiv.org/abs/1903.07186",
    "van_eylen": "https://arxiv.org/abs/1807.00549", "yelverton": "https://arxiv.org/abs/2005.03573",
    "meshkat": "https://arxiv.org/abs/1710.04185", "rosenthal": "https://arxiv.org/abs/2112.03399",
    "solar": "https://arxiv.org/abs/1811.05191", "lissauer": "https://arxiv.org/abs/1102.0543", "juric": "https://arxiv.org/abs/astro-ph/0703160",
}


def check(key, label, value, accepted, unit, source, note, status):
    inside = None if value is None or accepted is None else accepted[0] <= value <= accepted[1]
    return {"key": key, "label": label, "value": value, "accepted": accepted, "unit": unit,
            "source": SOURCES[source], "note": note, "status": status, "inside": inside}


def rogue_stats(seeds):
    reference = rogues = jupiters = 0
    total_mass = 0.0
    masses = []
    labels = Counter()
    for seed in seeds:
        reference += sum(1 for b in neighbourhood(seed, ROGUE_RADIUS_PC, structured=False)
                         if REFERENCE_MASS[0] <= b.initial_mass <= REFERENCE_MASS[1])
        for rogue in neighbourhood_rogues(seed, ROGUE_RADIUS_PC):
            rogues += 1
            labels[rogue.label] += 1
            masses.append(rogue.mass_earth)
            total_mass += rogue.mass_earth
            if 0.5 * EARTH_PER_JUPITER <= rogue.mass_earth < 2 * EARTH_PER_JUPITER:
                jupiters += 1
    above = [m for m in masses if 1.0 <= m < 3330.0]
    return {"reference_objects": reference, "rogues": rogues, "per_object": rogues / reference,
            "mass_per_object": total_mass / reference,
            "jupiter_per_dex": jupiters / reference / log10(4.0), "slope": slope_mle(above, 1.0, 3330.0),
            "labels": dict(labels)}


def slope_mle(values, low, high):
    if len(values) < 30:
        return None
    mean_log = mean(log(v) for v in values)
    lo, hi = 0.01, 4.0
    for _ in range(80):
        k = (lo + hi) / 2
        a, b = low ** -k, high ** -k
        expected = (a * log(low) - b * log(high)) / (a - b) + 1 / k  # E[ln M] for dN/d ln M ∝ M^-k
        lo, hi = (k, hi) if expected > mean_log else (lo, k)
    return (lo + hi) / 2


KEPLER_CDPP_6H = 60e-6  # provisional typical 6-hour noise for Kepler targets
KEPLER_YEARS = 4.0
DETECTION_SNR = 7.1  # Mills et al. (2019) cut


def transit_eccentricities(systems, views=100):
    """A Kepler-like survey of F, G, K hosts (0.5–2 R☉) seen from ``views`` random directions.

    Planets keep their mutual inclinations (offsets from their mean) and get a random argument of
    periapse ω. A planet transits when b = (a/R★)|cos i|(1 − e²)/(1 + e sin ω) < 1 + Rp/R★, and is
    detected when its four-year S/N, δ/CDPP₆ √(N_tr T/6 h), exceeds 7.1. Small planets: 1–6 R⊕,
    5–400 d. Reports the true eccentricities of detected planets by detected multiplicity, which is
    what the hierarchical fits of Mills et al. and Van Eylen et al. estimate.
    """
    from random import Random

    rng = Random("transit survey")
    singles, multis = [], []
    counts = Counter()
    for s in systems:
        for birth, star, entry in stellar_hosts(s):
            if star.kind not in FGK or not star.radius or not 0.5 < star.radius < 2.0:
                continue
            small = [p for p in entry.planets if 1.0 <= p.radius_earth < 6.0 and 5 < p.period_days < 400]
            if not small:
                continue
            r_star = star.radius / 215.032
            centre = mean(p.inclination_deg for p in entry.planets)
            for _ in range(views):
                plane = acos_uniform(rng)
                detected = []
                for p in small:
                    i = plane + (p.inclination_deg - centre) * pi / 180
                    omega = 2 * pi * rng.random()
                    e = p.eccentricity
                    k = p.radius_earth / (star.radius * 109.1)
                    b = p.semimajor_au / r_star * abs(cos(i)) * (1 - e * e) / (1 + e * sin(omega))
                    if b >= 1 + k:
                        continue
                    duration_h = (p.period_days * 24 / pi * r_star / p.semimajor_au * sqrt(max(0.0, (1 + k) ** 2 - b * b))
                                  * sqrt(1 - e * e) / (1 + e * sin(omega)))
                    transits = KEPLER_YEARS * 365.25 / p.period_days
                    snr = k * k / KEPLER_CDPP_6H * sqrt(transits * duration_h / 6)
                    if snr > DETECTION_SNR:
                        detected.append(e)
                counts[min(len(detected), 3)] += 1
                if len(detected) == 1:
                    singles.append(detected[0])
                elif len(detected) > 1:
                    multis.extend(detected)
    seen = counts[1] + counts[2] + counts[3]
    rayleigh = lambda es: sqrt(sum(e * e for e in es) / (2 * len(es))) if es else None
    half_normal = lambda es: sqrt(sum(e * e for e in es) / len(es)) if es else None
    return {"single_planets": len(singles), "multi_planets": len(multis),
            "single_mean": mean(singles) if singles else None, "multi_mean": mean(multis) if multis else None,
            "single_rayleigh": rayleigh(singles), "multi_rayleigh": rayleigh(multis),
            "single_half_normal": half_normal(singles), "multi_half_normal": half_normal(multis),
            "single_share": counts[1] / seen if seen else None}


def acos_uniform(rng):
    from math import acos
    return acos(2 * rng.random() - 1)


def jupiter_neighbours(systems):
    """Huang, Wu & Triaud (2016): 8–20 R⊕ giants around 4500–6500 K stars; a close companion has
    P < 50 d and R > 2 R⊕ (interior or exterior). Hot: P < 10 d; warm: 10–200 d."""
    hot, hot_with, warm, warm_with = 0, 0, 0, 0
    for s in systems:
        for birth, star, entry in stellar_hosts(s):
            if not star.temperature or not 4500 <= star.temperature <= 6500:
                continue
            for p in entry.planets:
                if p.population != "giant" or not 8 <= p.radius_earth <= 20:
                    continue
                close = any(q is not p and q.radius_earth > 2 and q.period_days < 50 for q in entry.planets)
                if p.period_days < 10:
                    hot += 1
                    hot_with += close
                elif p.period_days < 200:
                    warm += 1
                    warm_with += close
    return {"hot": hot, "hot_share": hot_with / hot if hot else None,
            "warm": warm, "warm_share": warm_with / warm if warm else None}


def debris_and_giants(systems):
    """DEBRIS-like detection chance for F, G, K systems with and without an RV giant."""
    noise = [sqrt(t["sigma_f100"] ** 2 + t["sigma_s100"] ** 2) / t["s100"] for t in debris_reference()["stars"]]
    groups = {"with": [], "without": []}
    wide = {"debris": [0, 0], "quiet": [0, 0]}
    for i, s in enumerate(systems):
        if s["primary_kind"] not in FGK:
            continue
        ratio, _ = system_flux_ratio(s)
        chance = mean(detection_probability(ratio, 1.0, noise[(i * 7 + j) % len(noise)]) for j in range(8))
        has_giant = any(p.population == "giant" and p.minimum_mass_earth >= 30 and p.semimajor_au < 10
                        for _, _, e in stellar_hosts(s) for p in e.planets)
        groups["with" if has_giant else "without"].append(chance)
        imaged = any(5 * EARTH_PER_JUPITER <= p.mass_earth <= 20 * EARTH_PER_JUPITER and 10 <= p.semimajor_au <= 1000
                     for _, _, e in stellar_hosts(s) for p in e.planets)
        key = "debris" if chance > 0.5 else "quiet"
        wide[key][0] += 1
        wide[key][1] += imaged
    rates = {k: mean(v) if v else None for k, v in groups.items()}
    return {"with": rates["with"], "without": rates["without"], "n_with": len(groups["with"]),
            "ratio": rates["with"] / rates["without"] if rates["without"] else None,
            "imaged_debris": wide["debris"][1] / wide["debris"][0] if wide["debris"][0] else None,
            "imaged_quiet": wide["quiet"][1] / wide["quiet"][0] if wide["quiet"][0] else None}


def cold_giant_correlation(systems):
    """Rosenthal et al. (2022) definitions, M sin i, F/G/K hosts of 0.8–1.5 M☉."""
    inner = lambda p: 0.023 <= p.semimajor_au <= 1 and 2 <= p.minimum_mass_earth <= 30
    cold = lambda p: 0.23 <= p.semimajor_au <= 10 and 30 <= p.minimum_mass_earth <= 6000
    # The California Legacy Survey is mostly F, G and K stars: match the Fulton calibration sample.
    hosts = [e for s in systems for birth, star, e in stellar_hosts(s) if star.kind in FGK
             and 0.8 <= birth.initial_mass < 1.5]
    with_cold = [e for e in hosts if any(cold(p) for p in e.planets)]
    p_inner = sum(any(inner(p) for p in e.planets) for e in hosts) / len(hosts)
    p_inner_given_cold = sum(any(inner(p) for p in e.planets) for e in with_cold) / len(with_cold) if with_cold else None
    return {"p_inner": p_inner, "p_inner_given_cold": p_inner_given_cold, "cold_hosts": len(with_cold)}


def history_effect(seeds):
    """Paired seeds with Phase 4d histories on and off: what changes in belts."""
    out = {}
    for name, flag in (("with history", True), ("without history", False)):
        systems, _ = collect(seeds, history=flag)
        belts = [b for s in systems for _, b in all_belts(s)]
        masses = sorted(b.mass_earth for b in belts)
        out[name] = {"belts": len(belts), "median_mass": masses[len(masses) // 2] if masses else None,
                     "large_bodies_mean": mean(b.large_bodies for b in belts) if belts else None,
                     "game_belts": sum(b.mass_earth >= 1e-4 for b in belts) / len(belts) if belts else None}
    return out


def belt_history(systems):
    """Instability share and Kuiper-belt standing among Sun-like systems with outer giants."""
    unstable = with_giants = 0
    kuiper = []
    for s in systems:
        events = instabilities(s["seed"], s["members"], s["bodies"])
        giants = any(p.population == "giant" for _, p in ((c, p) for c, e in s["bodies"].items() for p in e.planets))
        with_giants += giants
        unstable += bool(events)
        star = s["stars"][0]
        if star.kind == "G" and 0.9 <= s["members"][0].initial_mass < 1.1:
            for components, belt in all_belts(s):
                if 30 <= belt.radius_au < 50 and components in events:
                    kuiper.append(belt.mass_earth)
    return {"systems_with_giants": with_giants, "unstable": unstable,
            "unstable_share": unstable / with_giants if with_giants else None,
            "kuiper_percentile": sum(m < 0.02 for m in kuiper) / len(kuiper) if kuiper else None,
            "kuiper_belts": len(kuiper)}


def benchmark(seeds=SEEDS):
    systems, record = collect(seeds)
    rogue = rogue_stats(seeds)
    ecc = transit_eccentricities(systems)
    jup = jupiter_neighbours(systems)
    debris = debris_and_giants(systems)
    cold = cold_giant_correlation(systems)
    belts = belt_history(systems)
    effect = history_effect(seeds[:2])
    checks = [
        check("rogues_per_object", "Rogue planets per star, brown dwarf or white dwarf, 0.33 M⊕ to 0.01 M☉",
              rogue["per_object"], [8.0 * ROGUE_UNBOUND_SHARE, 44.0 * ROGUE_UNBOUND_SHARE], "number", "sumi",
              f"Sumi et al. 21 (+23/−13) per reference object, of which {100 * ROGUE_UNBOUND_SHARE:.0f}% are taken as "
              f"unbound; {rogue['rogues']:,} rogues, {rogue['reference_objects']:,} reference objects within "
              f"{ROGUE_RADIUS_PC} pc.", "implementation"),
        check("rogue_slope", "Rogue mass-function slope (dN/d log M ∝ M^−k)", rogue["slope"], [0.69, 1.43], "number",
              "sumi", "0.96 (+0.47/−0.27).", "implementation"),
        check("rogue_jupiters", "Rogues per dex near Jupiter's mass (0.5–2 M_J), per reference object",
              rogue["jupiter_per_dex"], None, "number", "mroz", "Context: Mróz et al. fit a delta function at 1 M_J, "
              "0.05 per main-sequence star (≤ 0.25 at 95%); not directly comparable without OGLE's efficiency.",
              "context"),
        check("hot_jupiter_neighbours", "Hot Jupiters (8–20 R⊕) with a close companion (P < 50 d, R > 2 R⊕)",
              jup["hot_share"], [0.0, wilson(0, 45)[1]], "percent", "huang",
              f"0 of 45 in Kepler (later timing work: at least 12 ± 6% under its own selection). {jup['hot']} hot "
              "Jupiters; the 5% disc-migration share is a model choice.", "implementation"),
        check("warm_jupiter_neighbours", "Warm Jupiters (10–200 d, 8–20 R⊕) with a close companion",
              jup["warm_share"], wilson(10, 27), "percent", "huang", f"10 of 27. {jup['warm']} warm Jupiters.",
              "held out (tests Phase 4a architecture)"),
        check("single_share", "Detected systems with one detected small planet", ecc["single_share"], [0.75, 0.9],
              "percent", "lissauer", "Kepler's first catalogue: 827 of 997 systems (83%). Approximate detection "
              "model (60 ppm noise, S/N > 7.1).", "held out (approximate)"),
        check("single_rayleigh", "Rayleigh scale of detected single small planets", ecc["single_rayleigh"],
              [0.159, 0.180], "number", "mills", "Mills et al. 0.167 (+0.013/−0.008).", "held out"),
        check("multi_rayleigh", "Rayleigh scale of small planets in detected multis", ecc["multi_rayleigh"],
              [0.0235, 0.0475], "number", "mills", "Mills et al. 0.0355 ± 0.012; the calm-system scale is taken from "
              "this value.", "calibration"),
        check("single_half_normal", "Half-normal scale of detected single small planets", ecc["single_half_normal"],
              [0.20, 0.44], "number", "van_eylen", "Van Eylen et al. 0.32 ± 0.06 (2σ range).", "held out"),
        check("multi_half_normal", "Half-normal scale of small planets in detected multis", ecc["multi_half_normal"],
              [0.043, 0.113], "number", "van_eylen", "Van Eylen et al. 0.083 (+0.015/−0.020) (2σ range); differs "
              "from Mills et al.", "held out"),
        check("debris_giants", "Detectable debris discs with vs without an RV giant (ratio)", debris["ratio"],
              [0.7, 3.1], "number", "yelverton", f"Yelverton et al.: 26/201 RV planet hosts vs 25/294 controls (ratio "
              f"1.5, wide uncertainty). Dust cannot test the large-body depletion. {debris['n_with']} F, G, K systems "
              "with a giant inside 10 au.", "context"),
        check("inner_overall", "F, G, K hosts (0.8–1.5 M☉) with an inner small planet (M sin i 2–30 M⊕, 0.023–1 au)",
              cold["p_inner"], [0.228, 0.334], "percent", "rosenthal", "Rosenthal et al. 27.6% (+5.8/−4.8).",
              "held out"),
        check("inner_given_cold", "Hosts of a cold giant with an inner small planet", cold["p_inner_given_cold"],
              [0.29, 0.59], "percent", "rosenthal", "Rosenthal et al. 42% (+17/−13); the model draws them "
              "independently, so any enhancement comes from shared host properties.", "held out"),
        check("imaged_debris", "Debris-disc systems with a 5–20 M_J giant at 10–1000 au", debris["imaged_debris"], None,
              "percent", "meshkat", f"Context: Meshkat et al. 6.3% vs 0.7%; the model's giants stop at 300 au and "
              f"18.9 M_J. Model {100 * (debris['imaged_quiet'] or 0):.2f}% around stars without detectable discs.",
              "context"),
        check("kuiper_unstable", "Kuiper belt's place among Sun-like belts at 30–50 au after a giant instability",
              belts["kuiper_percentile"], None, "percent", "solar", f"{belts['kuiper_belts']} belts. Only large bodies "
              "are depleted; the dust-fitted cascade alone is about 1 M⊕ at the median.", "diagnostic"),
    ]
    return {"model_version": MODEL_VERSION, "planet_model_version": PLANET_MODEL_VERSION,
            "history_model_version": HISTORY_MODEL_VERSION, "rogue_model_version": ROGUE_MODEL_VERSION,
            "seeds": list(seeds), "sources": SOURCES, "checks": checks, "rogues": rogue, "eccentricities": ecc,
            "jupiters": jup, "debris": debris, "cold_giants": cold, "belts": belts, "history_effect": effect,
            "placement": {k: v for k, v in record.items() if "depleted" in k or "hot_jupiter" in k}}


def write_report(result, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    page = output.with_suffix(".html")
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    page.write_text(template.replace("<!-- HISTORY_DATA -->", json.dumps(result, allow_nan=False)), encoding="utf-8")
    return page


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("reports/histories.json"))
    args = parser.parse_args()
    print(write_report(benchmark(), args.output))


if __name__ == "__main__":
    main()
