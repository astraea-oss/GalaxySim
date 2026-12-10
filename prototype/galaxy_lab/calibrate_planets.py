"""Calibrate planet input rates so the final, pruned planets match the occurrence targets.

Small planets: per-period-bin weights are iterated on generated M dwarfs and on generated
F, G and K stars, companions included, until the surviving planets in each bin match the
SAG13 (scaled) target averaged over the same hosts. Survey rates count every target star,
so single stars end up with a higher rate than stars whose companions suppress planets. Giants: one rate is iterated on generated solar-neighbourhood hosts so that the mean
number of giants with 30 ≤ M sin i ≤ 6000 M⊕ at 2–8 au matches Fulton et al. (2021), counting
the fixed microlensing giants that replace part of the giants on hosts below 0.8 M☉.
Calibration uses seeds disjoint from the benchmark seeds.
"""
from bisect import bisect_right
import json
from math import acos, pi, sin
from random import Random

from .model import neighbourhood
from .planets import (CALIBRATION_MASSES, CALIBRATION_PATH, GIANT_TARGET, PERIOD_WEIGHT_EDGES, calibration,
                      planets_for_host, small_grid, small_period_limit, small_rate_scale)
from .stellar import load_grid

GIANT_HOST_SEEDS = tuple(range(9000, 9008))
# Fulton et al. (2021) use the California Legacy Survey, mostly F, G and K stars. Calibrating on
# 0.8–1.5 M☉ FGK hosts keeps the fit on the stars it describes and away from the low-mass hosts
# whose outer giants come from microlensing (which would otherwise dominate an IMF-weighted mix).
SURVEY_HOST_MASS = (0.8, 1.5)
SURVEY_KINDS = frozenset(("F", "G", "K"))


def bin_index(period):
    return min(len(PERIOD_WEIGHT_EDGES) - 2, max(0, bisect_right(PERIOD_WEIGHT_EDGES, period) - 1))


def small_targets(host_mass):
    grid = small_grid()
    targets = [0.0] * (len(PERIOD_WEIGHT_EDGES) - 1)
    for period, column in zip(grid["periods"], grid["cells"]):
        if period < small_period_limit(host_mass):
            targets[bin_index(period)] += small_rate_scale(host_mass) * sum(column)
    return targets


# Host classes for the small-planet weights: (calibration anchor, kinds, birth-mass range).
SMALL_CLASSES = (("0.6", frozenset(("M",)), (0.075, 0.6)), ("0.8", frozenset(("F", "G", "K")), (0.8, 1.4)))


def class_hosts(hosts, kinds, masses):
    return [host for host in hosts if host[3].kind in kinds and masses[0] <= host[1].initial_mass < masses[1]]


def measure_small(hosts, table, giant_rate):
    counts = [0.0] * (len(PERIOD_WEIGHT_EDGES) - 1)
    targets = [0.0] * (len(PERIOD_WEIGHT_EDGES) - 1)
    for seed, birth, members, star in hosts:
        for index, target in enumerate(small_targets(birth.initial_mass)):
            targets[index] += target
        for planet in planets_for_host(seed, birth, members, star, table=table, giant_rate=giant_rate):
            if planet.population == "small":
                counts[bin_index(planet.period_days)] += 1
    return [count / len(hosts) for count in counts], [target / len(hosts) for target in targets]


def generated_hosts(grid):
    hosts = []
    for seed in GIANT_HOST_SEEDS:
        systems = {}
        for birth in neighbourhood(seed, 25):
            systems.setdefault(birth.system_id, []).append(birth)
        for members in systems.values():
            for birth in members:
                if birth.initial_mass >= 0.075:
                    hosts.append((seed, birth, tuple(sorted(members, key=lambda b: b.component)),
                                  grid.evolve(birth)))
    return hosts


def survey_hosts(hosts):
    return [host for host in hosts if SURVEY_HOST_MASS[0] <= host[1].initial_mass < SURVEY_HOST_MASS[1]
            and host[3].kind in SURVEY_KINDS]


def measure_giants(hosts, table, giant_rate):
    """Phase 4a giants per survey host at 2–8 au with 30 ≤ M sin i ≤ 6000 M⊕."""
    low, high, _ = GIANT_TARGET
    total = 0
    for seed, birth, members, star in hosts:
        for planet in planets_for_host(seed, birth, members, star, table=table, giant_rate=giant_rate):
            if (planet.population == "giant" and low <= planet.semimajor_au < high
                    and 30.0 <= planet.minimum_mass_earth <= 6000.0):
                total += 1
    return total / len(hosts)


def microlensing_giants(hosts, samples=64):
    """Expected microlensing giants per survey host at 2–8 au with 30 ≤ M sin i ≤ 6000 M⊕.

    These replace part of the 4a giants on low-mass hosts and do not depend on the giant rate,
    so they are a fixed part of the assembled count (placement losses of about 3% ignored).
    """
    from .outer import COLD_MAX_EARTH, MICROLENSING_GIANT_Q_MAX, cold_rate, sample_q
    from .planets import EARTH_PER_SUN, m_to_fgk, microlensing_range_au

    low, high, _ = GIANT_TARGET
    rng = Random("calibration microlensing giants")
    total = 0.0
    for _, birth, _, _ in hosts:
        mass = birth.initial_mass
        weight = 1 - m_to_fgk(mass)
        g_low, g_high = microlensing_range_au(mass)
        a_low, a_high = max(low, g_low), min(high, g_high)
        q_low = COLD_MAX_EARTH / (mass * EARTH_PER_SUN)
        if weight <= 0 or a_high <= a_low or q_low >= MICROLENSING_GIANT_Q_MAX:
            continue
        expected = weight * cold_rate(mass, a_low, a_high, q_low, MICROLENSING_GIANT_Q_MAX)
        passing = 0
        for _ in range(samples):
            m = sample_q(rng, q_low, MICROLENSING_GIANT_Q_MAX) * mass * EARTH_PER_SUN
            projected = m * sin(acos(1 - 2 * rng.random()))
            passing += 30.0 <= projected <= 6000.0
        total += expected * passing / samples
    return total / len(hosts)


def calibrate(rounds=6, fresh=True):
    grid = load_grid()
    calibration.cache_clear()
    start = calibration() if not fresh else {"period_weights": {str(m): [1.0] * (len(PERIOD_WEIGHT_EDGES) - 1)
                                                                 for m in CALIBRATION_MASSES},
                                              "giant_rate": 1.0}
    table = {key: list(value) for key, value in start["period_weights"].items()}
    giant_rate = start["giant_rate"]
    every = generated_hosts(grid)
    hosts = survey_hosts(every)
    classes = [(key, class_hosts(every, kinds, masses)) for key, kinds, masses in SMALL_CLASSES]
    fixed = microlensing_giants(hosts)
    history = []
    for round_index in range(rounds):
        for key, members in classes:
            measured, targets = measure_small(members, table, giant_rate)
            table[key] = [w * (t / m if m > 0 and t > 0 else 1.0) for w, t, m in zip(table[key], targets, measured)]
        measured_giants = measure_giants(hosts, table, giant_rate)
        giant_rate *= (GIANT_TARGET[2] - fixed) / measured_giants
        history.append({"round": round_index, "giants_2_8_au": measured_giants + fixed,
                        "phase_4a_giants": measured_giants, "giant_rate": giant_rate})
    result = {"period_weights": table, "giant_rate": giant_rate, "survey_hosts": len(hosts),
              "microlensing_giants_2_8_au": fixed,
              "class_hosts": {key: len(members) for key, members in classes}, "seeds": list(GIANT_HOST_SEEDS),
              "history": history}
    CALIBRATION_PATH.write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")
    calibration.cache_clear()
    return result


def main():
    result = calibrate()
    print(json.dumps({k: v for k, v in result.items() if k != "period_weights"}, indent=1))


if __name__ == "__main__":
    main()
