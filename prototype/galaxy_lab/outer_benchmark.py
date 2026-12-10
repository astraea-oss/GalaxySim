"""Score Phase 4b outer systems and belts against published surveys, plus the gameplay targets.

Hosts come from the galaxy sampler around the Sun on seeds that no planet calibration used.
Survey checks compare like with like where the survey's own selection can be reproduced
(the DEBRIS 100 µm forward model uses each observed star's photosphere and noise); other rows
compare intrinsic rates and say so.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import lru_cache
import json
from math import dist, erf, exp, log, log10, sqrt
from pathlib import Path
from random import Random
from statistics import NormalDist, mean

from .belts import (DEFAULT_SCENARIO, GAME_BELT_EARTH, MASS_SIGMA_DEX, Scenario, collision_time_myr, evolved_mass,
                    planck_ratio, sample_radius, snow_line_au)
from .model import MODEL_VERSION, SUN, neighbourhood
from .outer import (CIRCUMBINARY_MAX_AU, COLD_OUTER_SNOW, OUTER_MODEL_VERSION, SUZUKI, draw_projected_separation,
                    projection_factor, system_bodies)
from .planets import EARTH_PER_JUPITER, EARTH_PER_SUN, PLANET_MODEL_VERSION
from .photometry import DATA
from .stellar import load_grid

SEEDS = tuple(range(42, 50))
VARIANT_SEEDS = tuple(range(42, 45))
RADIUS_PC = 25
FGK = frozenset(("F", "G", "K"))
MICROLENS_HOSTS = (0.14, 1.0)  # Cassan et al. (2012) typical lens masses
DEBRIS_SAMPLES = 400
CB_SAMPLE_DAYS = 100.0  # Kepler eclipsing binaries are mostly shorter than this (approximate selection)
GAME_THRESHOLDS = (0.0, 1e-6, 1e-5, 1e-4, 1e-3)  # generated systems drawn per observed DEBRIS star
ASTEROID_BELT_EARTH = 4.0e-4
# Bodies above about 100 km are thought primordial and hold most of the belt's mass (Bottke et al.
# 2005; about 60% is in the four largest asteroids). A tenth is a rough estimate for the part
# below 100 km, the part the default cascade models.
ASTEROID_CASCADE_EARTH = 0.1 * ASTEROID_BELT_EARTH
KUIPER_BELT_EARTH = 0.020
SOURCES = {
    "suzuki": "https://arxiv.org/abs/1612.03939",
    "cassan": "https://arxiv.org/abs/1202.0903",
    "poleski": "https://arxiv.org/abs/2104.02079",
    "vigan": "https://arxiv.org/abs/2007.06573",
    "nielsen": "https://arxiv.org/abs/1904.05358",
    "armstrong": "https://arxiv.org/abs/1404.5617",
    "sibthorpe": "https://arxiv.org/abs/1803.00072",
    "yelverton": "https://arxiv.org/abs/1907.04800",
    "lestrade": "https://orca.cardiff.ac.uk/id/eprint/176897/",
    "matra": "https://arxiv.org/abs/1804.01094",
    "koester": "https://arxiv.org/abs/1404.2617",
    "wyatt": "https://arxiv.org/abs/astro-ph/0703608",
    "solar": "https://arxiv.org/abs/1811.05191",
    "bottke": "https://doi.org/10.1016/j.icarus.2004.10.026",
    "user": "",
}


# --- Collection ----------------------------------------------------------------------

def collect(seeds=SEEDS, radius=RADIUS_PC, **options):
    grid = load_grid()
    systems, record = [], Counter()
    for seed in seeds:
        grouped = defaultdict(list)
        for birth in neighbourhood(seed, radius):
            grouped[birth.system_id].append(birth)
        for key in sorted(grouped):
            members = sorted(grouped[key], key=lambda b: b.component)
            if members[0].initial_mass < 0.075:
                continue
            stars = [grid.evolve(birth) for birth in members]
            bodies = system_bodies(seed, members, grid, record=record, **options)
            rng = Random(f"projection:{seed}:{key}")
            orbit = members[1].orbit if len(members) > 1 else None
            systems.append({
                "seed": seed, "members": members, "stars": stars, "bodies": bodies,
                "distance_pc": dist(members[0].position_pc, SUN),
                "primary_kind": stars[0].kind,
                "binary_au": orbit.semimajor_au if orbit else None,
                "projected_au": [m.orbit.semimajor_au * projection_factor(rng.random(), rng.random())
                                 for m in members[1:]],
            })
    return systems, record


def host_mass(system, components):
    return sum(system["members"][c].initial_mass for c in components)


def stellar_hosts(system):
    """(birth, star, HostBodies) for each star's own orbit centre."""
    for birth, star in zip(system["members"], system["stars"]):
        yield birth, star, system["bodies"][(birth.component,)]


def all_planets(system):
    for components, entry in system["bodies"].items():
        for planet in entry.planets:
            yield components, planet


def all_belts(system):
    for components, entry in system["bodies"].items():
        for belt in entry.belts:
            yield components, belt


# --- Gameplay (definitions fixed before any result was examined) -----------------------

def gameplay_flags(system):
    """Asteroid analogue: a belt ≥ 10⁻⁴ M⊕ with part of it inside its host's formation snow line.
    Outer object: a planet beyond the snow line, or a belt ≥ 10⁻⁴ M⊕ centred beyond it, distinct
    from the asteroid analogue used."""
    asteroid, game_belts, outer = [], [], []
    for components, belt in all_belts(system):
        snow = snow_line_au(host_mass(system, components))
        if belt.mass_earth >= GAME_BELT_EARTH:
            game_belts.append(belt)
            if belt.inner_au / _widening(system, components) < snow:
                asteroid.append(belt)
            if belt.radius_au / _widening(system, components) > snow:
                outer.append(belt)
    for components, planet in all_planets(system):
        if planet.semimajor_au / _widening(system, components) > snow_line_au(host_mass(system, components)):
            outer.append(planet)
    joint_asteroid = any(any(o is not a for o in outer) for a in asteroid)
    joint_belt = any(any(o is not b for o in outer) for b in game_belts)
    return {"game_belt": bool(game_belts), "asteroid": bool(asteroid), "outer": bool(outer),
            "belt_and_outer": joint_belt, "asteroid_and_outer": joint_asteroid}


def _widening(system, components):
    initial = sum(system["members"][c].initial_mass for c in components)
    current = sum(system["stars"][c].mass if system["stars"][c].kind in ("Evolved", "White dwarf")
                  else system["members"][c].initial_mass for c in components)
    return initial / max(current, 1e-6)


def threshold_table(systems):
    """Share of all star systems by belt mass threshold (a game-design choice, not a survey check)."""
    rows = []
    for threshold in GAME_THRESHOLDS:
        any_belt = asteroid = joint = 0
        for system in systems:
            belts = [(c, b) for c, b in all_belts(system) if b.mass_earth >= threshold and b.mass_earth > 0]
            warm = [b for c, b in belts if b.inner_au / _widening(system, c) < snow_line_au(host_mass(system, c))]
            outer = [b for c, b in belts if b.radius_au / _widening(system, c) > snow_line_au(host_mass(system, c))]
            outer += [p for c, p in all_planets(system)
                      if p.semimajor_au / _widening(system, c) > snow_line_au(host_mass(system, c))]
            any_belt += bool(belts)
            asteroid += bool(warm)
            joint += any(any(o is not w for o in outer) for w in warm)
        rows.append({"threshold_earth": threshold, "belt": any_belt / len(systems), "asteroid": asteroid / len(systems),
                     "asteroid_and_outer": joint / len(systems)})
    return rows


def gameplay(systems):
    groups = {"All star systems": systems,
              "F, G and K primaries": [s for s in systems if s["primary_kind"] in FGK],
              "M-dwarf primaries": [s for s in systems if s["primary_kind"] == "M"],
              "White-dwarf primaries": [s for s in systems if s["primary_kind"] == "White dwarf"]}
    rows = []
    for name, members in groups.items():
        if not members:
            continue
        flags = [gameplay_flags(s) for s in members]
        rows.append({"group": name, "systems": len(members),
                     **{key: sum(f[key] for f in flags) / len(flags) for key in flags[0]}})
    return rows


# --- Microlensing and imaging --------------------------------------------------------

def microlensing(systems):
    hosts = [(birth, star, entry) for s in systems for birth, star, entry in stellar_hosts(s)
             if MICROLENS_HOSTS[0] <= birth.initial_mass < MICROLENS_HOSTS[1] and star.kind in ("M", "K", "G", "F")]
    count = len(hosts)
    bins = {"5_10": (5, 10), "10_30": (10, 30), "jupiters": (0.3 * EARTH_PER_JUPITER, 10 * EARTH_PER_JUPITER)}
    cassan = {key: sum(1 for *_, e in hosts for p in e.planets if lo <= p.mass_earth < hi
                       and 0.5 <= p.semimajor_au < 10) / count for key, (lo, hi) in bins.items()}
    rng = Random("poleski")
    poleski, slope_q = 0, []
    seam = Counter()
    for birth, _, entry in hosts:
        for p in entry.planets:
            q = p.mass_earth / (birth.initial_mass * EARTH_PER_SUN)
            s = draw_projected_separation(rng, p.semimajor_au, birth.initial_mass)
            if 2 < s < 6 and 1e-4 < q < 0.033:
                poleski += 1
            if 0.5 <= s <= 2 and SUZUKI["q_break"] <= q < 0.03:
                slope_q.append(q)
            if 0.5 <= p.semimajor_au < 10:
                if 20 <= p.mass_earth < 30:
                    seam["below"] += 1
                elif 30 <= p.mass_earth < 45:
                    seam["above"] += 1
    return {"hosts": count, "cassan": cassan, "poleski": poleski / count,
            "slope_above_break": power_law_index(slope_q, SUZUKI["q_break"], 0.03),
            "seam_ratio": (seam["above"] / log10(45 / 30)) / (seam["below"] / log10(30 / 20)) if seam["below"] else None}


def power_law_index(values, low, high):
    """Maximum-likelihood index k of dN/dlog q ∝ q^k on [low, high]."""
    if len(values) < 20:
        return None
    mean_log = mean(log(v) for v in values)
    lo, hi = -4.0, 4.0
    for _ in range(80):
        k = (lo + hi) / 2
        # E[ln q] for density ∝ q^(k-1) on [low, high]
        if abs(k) < 1e-9:
            expected = (log(low) + log(high)) / 2
        else:
            a, b = low ** k, high ** k
            expected = (b * log(high) - a * log(low)) / (b - a) - 1 / k
        if expected < mean_log:
            lo = k
        else:
            hi = k
    return (lo + hi) / 2


def imaging(systems):
    def share(test, hosts):
        return sum(1 for *_, e in hosts if any(test(p) for p in e.planets)) / len(hosts)

    fgk = [h for s in systems for h in stellar_hosts(s) if h[1].kind in FGK]
    below = [h for s in systems for h in stellar_hosts(s) if h[0].initial_mass < 1.5 and h[1].kind in FGK | {"M"}]
    window = lambda p: 2 * EARTH_PER_JUPITER <= p.mass_earth < 13 * EARTH_PER_JUPITER and 3 <= p.semimajor_au < 100
    wide = lambda p: 2 * EARTH_PER_JUPITER <= p.mass_earth < 13 * EARTH_PER_JUPITER and 10 <= p.semimajor_au < 100
    return {"shine_fgk": share(window, fgk), "shine_fgk_wide": share(wide, fgk), "gpies_below_1_5": share(window, below)}


def circumbinary(systems):
    pairs = [s for s in systems if s["binary_au"] is not None and s["members"][1].orbit.period_days < CB_SAMPLE_DAYS
             and s["stars"][0].kind in FGK | {"M"}]
    hits = sum(1 for s in pairs if any(6 <= p.radius_earth < 10 and p.period_days < 300
                                       for p in s["bodies"][(0, 1)].planets))
    return {"pairs": len(pairs), "share": hits / len(pairs) if pairs else None}


# --- Debris-disc forward models --------------------------------------------------------

@lru_cache(maxsize=1)
def debris_reference():
    return json.loads((DATA / "debris_reference.json").read_text(encoding="utf-8"))


def system_flux_ratio(system, wavelength_um=100.0):
    """Disc-to-photosphere flux density ratio for the whole system (blackbody stars and grains)."""
    stars = 0.0
    for star in system["stars"]:
        if star.luminosity and star.temperature:
            stars += star.luminosity * planck_ratio(wavelength_um, star.temperature)
    if stars <= 0:
        return 0.0, []
    discs, belts = 0.0, []
    for components, belt in all_belts(system):
        luminosity = sum(system["stars"][c].luminosity or 0.0 for c in components)
        if belt.temperature_k and belt.fractional_luminosity:
            flux = belt.fractional_luminosity * luminosity * planck_ratio(wavelength_um, belt.temperature_k)
            discs += flux
            belts.append((belt, luminosity, flux / stars))
    return discs / stars, belts


def detection_probability(ratio, photosphere, sigma):
    """P(χ > 3) with χ = (disc + noise) / σ."""
    if sigma <= 0:
        return 0.0
    return 0.5 * (1 + erf((ratio * photosphere / sigma - 3) / sqrt(2)))


def debris_forward(systems):
    reference = debris_reference()["stars"]
    pools = {kind: [s for s in systems if s["primary_kind"] == kind] for kind in "FGK"}
    ratios = {kind: [system_flux_ratio(s) for s in pool] for kind, pool in pools.items()}
    rng = Random("debris targets")
    expected, observed, totals = Counter(), Counter(), Counter()
    matra = []
    for target in reference:
        kind = target["class"]
        sigma = sqrt(target["sigma_f100"] ** 2 + target["sigma_s100"] ** 2)
        photosphere = target["s100"]
        totals[kind] += 1
        if (target["f100"] - photosphere) / sigma > 3:
            observed[kind] += 1
        pool = ratios[kind]
        for _ in range(DEBRIS_SAMPLES):
            ratio, belts = pool[rng.randrange(len(pool))]
            chance = detection_probability(ratio, photosphere, sigma)
            expected[kind] += chance / DEBRIS_SAMPLES
            if chance > 0.5 and belts:
                belt, luminosity, _ = max(belts, key=lambda item: item[2])
                matra.append((luminosity, belt.radius_au))
    result = {kind: {"stars": totals[kind], "observed": observed[kind], "expected": expected[kind]} for kind in "FGK"}
    slope = None
    if len(matra) > 30:
        xs = [log10(l) for l, _ in matra if l > 0]
        ys = [log10(r) for l, r in matra if l > 0]
        mx, my = mean(xs), mean(ys)
        slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    return result, slope


def noise_pool(kind_letter="K"):
    """(σ in mJy) of observed DEBRIS stars, used for samples without a per-star table."""
    return [sqrt(t["sigma_f100"] ** 2 + t["sigma_s100"] ** 2) for t in debris_reference()["stars"]
            if t["class"] == kind_letter]


def photosphere_mjy(star, distance_pc, wavelength_um=100.0):
    """Blackbody photosphere flux density at 100 µm in mJy."""
    if not star.luminosity or not star.temperature:
        return 0.0
    radius_m = star.radius * 6.957e8
    nu = 2.99792458e8 / (wavelength_um * 1e-6)
    x = 6.62607015e-34 * nu / (1.380649e-23 * star.temperature)
    b_nu = 2 * 6.62607015e-34 * nu ** 3 / 2.99792458e8 ** 2 / (exp(x) - 1)
    flux = 3.141592653589793 * b_nu * (radius_m / (distance_pc * 3.0857e16)) ** 2
    return flux / 1e-29


def m_dwarf_forward(systems, count=94):
    """Nearest ``count`` M-dwarf primaries per seed, DEBRIS-like 100 µm noise from the K sample."""
    sigmas = noise_pool("K")
    rng = Random("m dwarf debris")
    expected, targets = 0.0, 0
    by_seed = defaultdict(list)
    for s in systems:
        if s["primary_kind"] == "M":
            by_seed[s["seed"]].append(s)
    for seed, pool in by_seed.items():
        for s in sorted(pool, key=lambda item: item["distance_pc"])[:count]:
            photosphere = sum(photosphere_mjy(star, max(s["distance_pc"], 0.5)) for star in s["stars"])
            ratio, _ = system_flux_ratio(s)
            expected += detection_probability(ratio, photosphere, sigmas[rng.randrange(len(sigmas))])
            targets += 1
    return expected / targets if targets else None


def yelverton(systems):
    """Detectable discs in FGK binaries by projected separation, DEBRIS-like noise by class."""
    reference = [t for t in debris_reference()["stars"]]
    by_class = defaultdict(list)
    for t in reference:
        by_class[t["class"]].append(sqrt(t["sigma_f100"] ** 2 + t["sigma_s100"] ** 2) / t["s100"])
    rng = Random("yelverton")
    bins = {"below_25": (0, 25), "25_135": (25, 135), "above_135": (135, 1e9)}
    expected, totals = Counter(), Counter()
    for s in systems:
        if len(s["members"]) < 2 or s["primary_kind"] not in FGK:
            continue
        separation = s["projected_au"][0]
        name = next(key for key, (lo, hi) in bins.items() if lo <= separation < hi)
        ratio, _ = system_flux_ratio(s)
        noise = by_class[s["primary_kind"]][rng.randrange(len(by_class[s["primary_kind"]]))]
        totals[name] += 1
        expected[name] += detection_probability(ratio, 1.0, noise)
    return {name: {"systems": totals[name], "share": expected[name] / totals[name] if totals[name] else None}
            for name in bins}


def white_dwarf_reservoirs(systems):
    hosts = [(birth, star, entry) for s in systems for birth, star, entry in stellar_hosts(s)
             if star.kind == "White dwarf"]
    with_reservoir = sum(1 for *_, e in hosts if e.belts or e.planets)
    with_belt = sum(1 for *_, e in hosts if e.belts)
    return {"white_dwarfs": len(hosts), "reservoir": with_reservoir / len(hosts) if hosts else None,
            "belt": with_belt / len(hosts) if hosts else None}


# --- Solar System percentiles --------------------------------------------------------

def solar_percentiles(scenario=DEFAULT_SCENARIO, samples=200_000):
    """Where the asteroid and Kuiper belts sit among Sun-like belts at 4.6 Gyr, at similar radii.

    Uses the population draws alone (1 M☉, 4.6 Gyr, no planets or companions).
    """
    rng = Random("solar percentiles")
    asteroid, kuiper = [], []
    for _ in range(samples):
        radius = sample_radius(rng.random())
        mass = scenario.m_mid * 10 ** (MASS_SIGMA_DEX * rng.gauss(0, 1))
        now = evolved_mass(mass, radius, 0.5, 1.0, 4600.0, scenario)
        if 2.0 <= radius < 3.5:
            asteroid.append(now)
        elif 30.0 <= radius < 50.0:
            kuiper.append(now)
    pct = lambda value, values: sum(v < value for v in values) / len(values)
    return {"asteroid_percentile": pct(ASTEROID_BELT_EARTH, asteroid),
            "asteroid_cascade_percentile": pct(ASTEROID_CASCADE_EARTH, asteroid),
            "kuiper_percentile": pct(KUIPER_BELT_EARTH, kuiper),
            "asteroid_ceiling": max(asteroid), "kuiper_median": sorted(kuiper)[len(kuiper) // 2]}


# --- Report --------------------------------------------------------------------------

def check(key, label, value, accepted, unit, source, note, status):
    inside = None if value is None or accepted is None else accepted[0] <= value <= accepted[1]
    return {"key": key, "label": label, "value": value, "accepted": accepted, "unit": unit,
            "source": SOURCES[source], "note": note, "status": status, "inside": inside}


def wilson(successes, trials, z=1.96):
    if not trials:
        return None
    p = successes / trials
    centre = (p + z * z / (2 * trials)) / (1 + z * z / trials)
    half = z * sqrt(p * (1 - p) / trials + z * z / (4 * trials * trials)) / (1 + z * z / trials)
    return [max(0.0, centre - half), min(1.0, centre + half)]


def benchmark(seeds=SEEDS, variants=True):
    systems, record = collect(seeds)
    lens = microlensing(systems)
    image = imaging(systems)
    cb = circumbinary(systems)
    debris, matra_slope = debris_forward(systems)
    m_debris = m_dwarf_forward(systems)
    binaries = yelverton(systems)
    wd = white_dwarf_reservoirs(systems)
    solar = solar_percentiles()
    totals = {kind: sum(d[kind] for d in debris.values()) for kind in ("stars", "observed", "expected")}
    checks = [
        check("cassan_5_10", "Cold planets of 5–10 M⊕ at 0.5–10 au, per star", lens["cassan"]["5_10"], [0.25, 0.97],
              "number", "cassan", "Microlensing hosts 0.14–1 M☉, all planets counted. 0.62 (+0.35/−0.37).",
              "consistency (Suzuki's fit includes Cassan)"),
        check("cassan_10_30", "Cold planets of 10–30 M⊕ at 0.5–10 au, per star", lens["cassan"]["10_30"], [0.23, 0.74],
              "number", "cassan", "0.52 (+0.22/−0.29).", "consistency"),
        check("cassan_jupiters", "Giants of 0.3–10 Jupiter masses at 0.5–10 au, per star", lens["cassan"]["jupiters"],
              [0.08, 0.23], "number", "cassan", "0.17 (+0.06/−0.09). Tests the Phase 4a giants around low-mass hosts.",
              "held out"),
        check("poleski", "Wide-orbit planets, 2–6 Einstein radii, mass ratio 10⁻⁴–0.033, per star", lens["poleski"],
              [0.8, 2.3], "number", "poleski", "1.4 (+0.9/−0.6) from five planets; projected with a random lens geometry.",
              "held out"),
        check("suzuki_slope", "Mass-ratio slope above the break (0.5–2 Einstein radii)", lens["slope_above_break"],
              [-1.06, -0.80], "number", "suzuki", "−0.93 ± 0.13. Above the break most planets come from the Phase 4a "
              "giant mass function, so this tests the seam between the two populations.", "seam check"),
        check("seam_ratio", "Planets just above vs just below 30 M⊕ (per dex, 0.5–10 au)", lens["seam_ratio"], [0.5, 2.0],
              "number", "suzuki", "1 means no jump where Phase 4a giants take over from cold planets.", "seam check"),
        check("shine", "F, G, K stars with a 2–13 Jupiter-mass planet at 10–100 au", image["shine_fgk_wide"],
              [0.002, 0.019], "percent", "vigan", "SHINE 0.7% (0.3–2.9%) at 3–100 au under its uniform-in-log comparison "
              f"model, which puts two thirds of it (0.46%, 0.2–1.9%) at 10–100 au, where SHINE is most complete. "
              f"Intrinsic model rate; at 3–100 au the model has {100 * image['shine_fgk']:.1f}%.", "held out"),
        check("gpies", "Stars below 1.5 M☉ with a 2–13 Jupiter-mass planet at 3–100 au", image["gpies_below_1_5"],
              [0.0, 0.069], "percent", "nielsen", "GPIES: none in 177 stars, 95% upper limit 6.9%.", "held out"),
        check("circumbinary", "Binaries under 100 days with a 6–10 R⊕ circumbinary planet inside 300 days", cb["share"],
              [0.035, 0.28], "percent", "armstrong", "10% (+18/−6.5, 95%) from Kepler eclipsing binaries, coplanar case. "
              "Rates for circumbinary planets are provisional in this model.", "held out"),
        check("debris_total", "DEBRIS F, G, K stars with a 100 µm excess (χ > 3)",
              totals["expected"] / totals["stars"], wilson(totals["observed"], totals["stars"]), "percent", "sibthorpe",
              f"Forward model of each of the {totals['stars']} observed stars' photosphere and noise; observed "
              f"{totals['observed']}/{totals['stars']} at 100 µm alone (47/275 with all bands).",
              "reproduction (fitted data)"),
    ]
    for kind in "FGK":
        d = debris[kind]
        checks.append(check(f"debris_{kind.lower()}", f"DEBRIS {kind} stars with a 100 µm excess", d["expected"] / d["stars"],
                            wilson(d["observed"], d["stars"]), "percent", "sibthorpe",
                            f"Observed {d['observed']}/{d['stars']}.", "trend"))
    checks += [
        check("debris_m", "Nearest M dwarfs with a 100 µm excess", m_debris, [0.014, 0.048], "percent", "lestrade",
              "2/94 (2.1% +2.7/−0.7). DEBRIS-like noise; grains no smaller than 1 µm.", "held out"),
        check("binary_close", "Binaries closer than 25 au (projected) with a detectable disc",
              binaries["below_25"]["share"], [0.05, 0.12], "percent", "yelverton", "18/231 (8%).", "held out"),
        check("binary_middle", "Binaries 25–135 au apart with a detectable disc", binaries["25_135"]["share"],
              [0.0, 0.038], "percent", "yelverton", "0/78; 95% upper limit 3.8%.", "held out"),
        check("binary_wide", "Binaries wider than 135 au with a detectable disc", binaries["above_135"]["share"],
              [0.14, 0.27], "percent", "yelverton", "18/95 (19%).", "held out"),
        check("matra_slope", "Detectable belt radius vs stellar luminosity (log slope)", matra_slope, [0.11, 0.27],
              "number", "matra", "0.19 ± 0.04 for millimetre-resolved belts. Diagnostic: selection and the "
              "blackbody-to-true radius factor are not modelled.", "diagnostic"),
        check("white_dwarf_reservoir", "White dwarfs keeping a belt or planet", wd["reservoir"], [0.27, 1.0], "percent",
              "koester", "At least 27% of young DA white dwarfs are accreting; a surviving reservoir is a prerequisite.",
              "held out (one-sided)"),
        check("asteroid_percentile", "Asteroid belt's place among Sun-like belts at 2–3.5 au, 4.6 Gyr",
              solar["asteroid_percentile"], [0.05, 0.95], "percent", "solar",
              "Total mass 4×10⁻⁴ M⊕ against model belts of bodies up to 100 km; the real belt's mass is mostly in "
              "bodies larger than that.", "sanity"),
        check("asteroid_cascade_percentile", "Asteroid belt below 100 km (about 4×10⁻⁵ M⊕, rough) among the same belts",
              solar["asteroid_cascade_percentile"], [0.05, 0.95], "percent", "solar",
              "Like-for-like comparison with the modelled cascade; the 10% share is a rough estimate.", "diagnostic"),
        check("kuiper_percentile", "Kuiper belt's place among Sun-like belts at 30–50 au, 4.6 Gyr",
              solar["kuiper_percentile"], [0.05, 0.95], "percent", "solar", "About 0.02 M⊕.", "sanity"),
    ]
    play = gameplay(systems)
    result = {
        "model_version": MODEL_VERSION, "planet_model_version": PLANET_MODEL_VERSION,
        "outer_model_version": OUTER_MODEL_VERSION, "seeds": list(seeds), "radius_pc": RADIUS_PC,
        "scenario": {"d_c_km": DEFAULT_SCENARIO.d_c_km, "eccentricity": DEFAULT_SCENARIO.eccentricity,
                     "m_mid": DEFAULT_SCENARIO.m_mid, "q_d": DEFAULT_SCENARIO.q_d},
        "checks": checks, "gameplay": play, "thresholds": threshold_table(systems), "solar": solar,
        "population": population_summary(systems, record),
    }
    if variants:
        result["variants"] = variant_rows()
    return result


def population_summary(systems, record):
    planets = Counter(p.population for s in systems for _, p in all_planets(s))
    belts = [b for s in systems for _, b in all_belts(s)]
    return {"systems": len(systems), "planets": dict(planets), "belts": len(belts),
            "game_belts": sum(b.mass_earth >= GAME_BELT_EARTH for b in belts),
            "circumbinary_planets": sum(len(e.planets) for s in systems for k, e in s["bodies"].items() if len(k) > 1),
            "placement": dict(record)}


def variant_rows():
    rows = []
    baseline = None
    for name, options in (("Baseline (largest grinding bodies 100 km)", {}),
                          ("Largest grinding bodies 10 km", {"scenario": Scenario(10.0)}),
                          ("Largest grinding bodies 1000 km", {"scenario": Scenario(1000.0)}),
                          ("Plus inner belts inside giants", {"inner_belts": True}),
                          ("Belt birth mass ∝ star mass", {"belt_mass_index": 1.0}),
                          ("Cold planets out to 30 snow lines", {"cold_outer": 30.0})):
        systems, _ = collect(VARIANT_SEEDS, **options)
        totals = gameplay(systems)[0]
        debris, _ = debris_forward(systems)
        observed = sum(d["expected"] for d in debris.values()) / sum(d["stars"] for d in debris.values())
        rows.append({"variant": name, **{k: totals[k] for k in ("game_belt", "asteroid", "outer", "belt_and_outer",
                                                                "asteroid_and_outer")},
                     "debris_detectable": observed})
    return rows


def write_report(result, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    page = output.with_suffix(".html")
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    page.write_text(template.replace("<!-- OUTER_DATA -->", json.dumps(result, allow_nan=False)), encoding="utf-8")
    return page


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("reports/outer-systems.json"))
    parser.add_argument("--no-variants", action="store_true")
    args = parser.parse_args()
    print(write_report(benchmark(variants=not args.no_variants), args.output))


if __name__ == "__main__":
    main()
