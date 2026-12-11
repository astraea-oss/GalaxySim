"""Phase 4d: dynamical histories — giant-planet instabilities, belt depletion and a history log.

Present-day planets and belt dust come from surveys that already include past history, so
nothing here moves a planet or changes belt dust. Instabilities are assigned consistently with
the system's present giants, and only the large-body reservoir of belts (which no survey
measures) is depleted. The history log explains each system for players. See
specs/phase-4d-histories.md.
"""
from dataclasses import dataclass
from hashlib import blake2b
from math import log10
from random import Random
from struct import pack

from .planets import sample_giant_mass

HISTORY_MODEL_VERSION = 1

GIANT_EARTH = 30.0
ECCENTRIC_GIANT = 0.2  # Jurić & Tremaine (2008): scattering reproduces e > 0.2 giants
MULTI_GIANT_INSTABILITY = 0.5  # provisional, Nice-model-like share for calm multi-giant systems
INSTABILITY_MYR = (10.0, 1000.0)  # log-uniform (provisional)
DEPLETION = (10.0, 1000.0)  # log-uniform extra loss (90–99.9%) of large bodies beyond the giants (provisional)
EJECTION_SHARE = 0.5  # provisional share of instabilities that eject a planet


@dataclass(frozen=True, slots=True)
class Instability:
    host: tuple
    time_myr: float
    trigger: str  # "eccentric giant" or "several outer giants"
    depletion: float
    ejected_mass_earth: float | None
    edge_au: float  # belts with inner edge beyond this lost large bodies (current orbit of the innermost giant)


def history_key(seed, system_id, stream):
    return blake2b(pack(">Q", seed % 2**64) + repr(tuple(system_id)).encode(), person=stream,
                   digest_size=16).digest()


def instabilities(seed, members, bodies):
    """{host components: Instability} for hosts whose giants have already gone through an instability.

    Triggers (provisional; Jurić & Tremaine 2008 show scattering can produce a broad eccentricity
    distribution but do not calibrate these probabilities): a giant with e > 0.2 always counts as
    a past instability; two or more giants beyond the snow line without one get one with
    probability 0.5. The time is drawn log-uniform in 10 Myr–1 Gyr; if it is later than the
    system's age, nothing has happened yet. Ejection and bombardment are possible outcomes.
    """
    result = {}
    age_myr = members[0].age_gyr * 1000
    for components, entry in sorted(bodies.items()):
        giants = [p for p in entry.planets if p.population == "giant" and p.mass_earth >= GIANT_EARTH]
        if not giants:
            continue
        rng = Random(history_key(seed, (*members[0].system_id, *components), b"instability"))
        snow = 2.7 * sum(members[c].initial_mass for c in components)
        eccentric = any(p.eccentricity > ECCENTRIC_GIANT for p in giants)
        outer = [p for p in giants if p.semimajor_au > snow]
        draw = rng.random()
        if eccentric:
            trigger = "eccentric giant"
        elif len(outer) >= 2 and draw < MULTI_GIANT_INSTABILITY:
            trigger = "several outer giants"
        else:
            continue
        lo, hi = INSTABILITY_MYR
        time = 10 ** (log10(lo) + rng.random() * (log10(hi) - log10(lo)))
        d_lo, d_hi = DEPLETION
        depletion = 10 ** (log10(d_lo) + rng.random() * (log10(d_hi) - log10(d_lo)))
        ejected = None
        if rng.random() < EJECTION_SHARE:  # flavour: half a giant, half a smaller planet (1–30 M⊕)
            ejected = sample_giant_mass(rng.random()) if rng.random() < 0.5 else 10 ** (rng.random() * log10(30.0))
        if time > age_myr:
            continue  # not happened yet in this young system
        edge = min(p.semimajor_au for p in (outer or giants))
        result[components] = Instability(components, time, trigger, depletion, ejected, edge)
    return result


def main_sequence_myr(mass):
    """Rough main-sequence lifetime (10 Gyr M^-2.5), for log text only."""
    return 1e4 * mass ** -2.5


def system_log(seed, members, stars, bodies, worlds=None):
    """Ordered [(time in Myr or None, text)] describing how the system got its present form."""
    events = []
    age_myr = members[0].age_gyr * 1000
    rng = Random(history_key(seed, members[0].system_id, b"history log"))
    if len(members) > 1:
        events.append((0.0, f"Formed as a {'binary' if len(members) == 2 else 'triple'} star system"))
    for components, entry in sorted(bodies.items()):
        where = "" if len(members) == 1 else f" around star{'s' if len(components) > 1 else ''} " + " and ".join(
            str(c + 1) for c in components)
        hot = [p for p in entry.planets if p.population == "giant" and p.period_days < 10]
        if hot:
            lonely = not any(p.period_days < 50 and p not in hot for p in entry.planets)
            time = 10 ** rng.uniform(1, 3)
            text = ("A giant planet migrated inward on a stretched orbit, scattering its inner neighbours, and "
                    "settled as a hot Jupiter" if lonely else "A giant planet migrated inward through the disc and "
                    "settled as a hot Jupiter alongside its neighbours")
            events.append((min(time, age_myr), text + where))
    for components, event in instabilities(seed, members, bodies).items():
        where = "" if len(members) == 1 else f" around star{'s' if len(components) > 1 else ''} " + " and ".join(
            str(c + 1) for c in components)
        mass = event.ejected_mass_earth
        text = f"The giant planets{where} became unstable"
        if mass:
            size = "a Jupiter-mass" if mass > 95 else "a Neptune-mass" if mass > 10 else "a small"
            text += f" and threw {size} planet out of the system"
        text += f"; the outer belt lost about {100 * (1 - 1 / event.depletion):.1f}% of its large bodies"
        rocky = [p for p in bodies[components].planets if p.population != "giant" and p.semimajor_au < event.edge_au]
        if rocky:
            text += ", and the inner planets suffered a heavy bombardment"
        events.append((event.time_myr, text))
    if worlds:
        for components, rows in worlds.items():
            for planet, world, moons in rows:
                if any(m.origin == "impact" for m in moons.moons):
                    events.append((10 ** rng.uniform(1.3, 2.0), f"A giant impact gave a {world.label} its large moon"))
    for birth, star in zip(members, stars):
        if star.kind in ("Evolved", "White dwarf"):
            name = "The star" if len(members) == 1 else f"Star {birth.component + 1}"
            end = min(age_myr, main_sequence_myr(birth.initial_mass))
            if star.kind == "Evolved":
                events.append((end, f"{name} left the main sequence and began swelling into a giant, swallowing any "
                                    "planets that orbited too close"))
            else:
                events.append((end, f"{name} swelled into a giant, shed much of its mass and swallowed its closest "
                                    "planets; the survivors' orbits widened"))
            if star.kind == "White dwarf":
                belts = bodies.get((birth.component,))
                text = f"{name} became a white dwarf"
                if belts and belts.belts:
                    text += "; rubble from its surviving belt could still fall onto it"
                events.append((end * 1.02, text))
    events.sort(key=lambda item: item[0])
    return events
