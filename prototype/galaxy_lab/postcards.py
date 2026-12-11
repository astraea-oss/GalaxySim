"""Draw random systems near the Sun and describe their stars, planets and belts like a player would."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import json
from math import dist
from pathlib import Path
from random import Random

from .belts import describe_belt, mass_label, snow_line_au
from .model import MODEL_VERSION, SUN, neighbourhood
from .histories import HISTORY_MODEL_VERSION, system_log
from .moons import MOON_MODEL_VERSION, system_worlds
from .outer import OUTER_MODEL_VERSION, system_bodies
from .planets import EARTH_PER_JUPITER, PLANET_MODEL_VERSION
from .worlds import WORLD_MODEL_VERSION
from .stellar import load_grid

RADIUS_PC = 50
COUNT = 50
STAR_NAMES = {"O": "O star", "B": "B star", "A": "A star", "F": "F star", "G": "G star", "K": "K dwarf",
              "M": "M dwarf", "L": "ultracool dwarf", "Pre-main sequence": "young star", "Evolved": "giant star",
              "White dwarf": "white dwarf", "Brown dwarf": "brown dwarf", "Neutron star": "neutron star",
              "Black hole": "black hole", "Wolf–Rayet": "Wolf–Rayet star"}


def _join(parts):
    return ", ".join(parts[:-1]) + (" and " if len(parts) > 1 else "") + parts[-1]


def summary(stars, labels):
    names = [STAR_NAMES.get(star.kind, star.kind) for star in stars]
    head = names[0] if len(names) == 1 else " and ".join(names) if len(names) == 2 else f"triple: {', '.join(names)}"
    if not labels:
        return f"{head[0].upper()}{head[1:]} with no planets or belts"
    kinds = Counter(labels)
    parts = [f"{count} {kind}{'s' if count > 1 else ''}" if count > 1 else f"a{'n' if kind[0] in 'aeiou' else ''} {kind}"
             for kind, count in kinds.most_common()]
    return f"{head[0].upper()}{head[1:]} with {_join(parts)}"


def host_name(components, stars):
    if len(components) == 1:
        return f"star {components[0] + 1}" if len(stars) > 1 else ""
    return "around stars " + " and ".join(str(c + 1) for c in components)


def postcards(seed=42, radius=RADIUS_PC, count=COUNT):
    grid = load_grid()
    systems = defaultdict(list)
    for birth in neighbourhood(seed, radius):
        systems[birth.system_id].append(birth)
    candidates = sorted(key for key, members in systems.items()
                        if min(members, key=lambda b: b.component).initial_mass >= 0.075)
    chosen = Random(f"postcards:{seed}").sample(candidates, min(count, len(candidates)))
    cards = []
    for key in chosen:
        members = sorted(systems[key], key=lambda birth: birth.component)
        stars = [grid.evolve(birth) for birth in members]
        bodies = system_bodies(seed, members, grid)
        worlds = system_worlds(seed, members, stars, bodies)
        planets, belts, labels = [], [], []
        for components, entry in bodies.items():
            for planet, world, moons in worlds.get(components, []):
                label = world.label
                labels.append(label)
                planets.append({
                    "host": list(components), "host_name": host_name(components, stars), "description": label,
                    "population": planet.population,
                    "semimajor_au": planet.semimajor_au, "period_days": planet.period_days,
                    "mass_earth": planet.mass_earth, "radius_earth": planet.radius_earth,
                    "mass_jupiter": planet.mass_earth / EARTH_PER_JUPITER,
                    "eccentricity": planet.eccentricity, "equilibrium_k": world.equilibrium_k,
                    "surface_k": world.surface_temperature_k, "atmosphere": world.atmosphere,
                    "surface": world.surface, "water": world.water, "spin": world.spin, "day_hours": world.day_hours,
                    "bulk": world.bulk, "habitable": world.potentially_habitable,
                    "habitable_zone": world.habitable_zone == "conservative" and planet.population != "giant",
                    "moons": [{"origin": m.origin, "mass_earth": m.mass_earth, "radius_earth": m.radius_earth,
                               "distance_rp": m.distance_rp, "composition": m.composition,
                               "volcanic": m.tidal_heat_w_m2 > 1.0} for m in moons.moons],
                    "rings": moons.rings, "irregular_moons": moons.irregular_moons})
            for belt in entry.belts:
                label = describe_belt(belt)
                labels.append(label)
                belts.append({"host": list(components), "host_name": host_name(components, stars),
                              "description": label, "inner_au": belt.inner_au, "outer_au": belt.outer_au,
                              "mass_earth": belt.mass_earth, "mass_label": mass_label(belt.mass_earth),
                              "composition": belt.composition, "temperature_k": belt.temperature_k,
                              "game_belt": belt.is_game_belt})
        planets.sort(key=lambda p: (p["host"], p["semimajor_au"]))
        cards.append({
            "id": ":".join(map(str, key)),
            "distance_pc": dist(members[0].position_pc, SUN),
            "age_gyr": members[0].age_gyr, "feh": members[0].feh,
            "snow_line_au": snow_line_au(members[0].initial_mass),
            "stars": [{"component": b.component, "kind": s.kind, "name": STAR_NAMES.get(s.kind, s.kind),
                       "birth_mass": b.initial_mass, "mass": s.mass, "temperature": s.temperature,
                       "luminosity": s.luminosity,
                       "separation_au": b.orbit.semimajor_au if b.orbit else None}
                      for b, s in zip(members, stars)],
            "planets": planets, "belts": belts,
            "history": [{"myr": t, "text": text} for t, text in system_log(seed, members, stars, bodies, worlds)],
            "summary": summary(stars, labels),
        })
    cards.sort(key=lambda card: card["distance_pc"])
    return {"model_version": MODEL_VERSION, "planet_model_version": PLANET_MODEL_VERSION,
            "outer_model_version": OUTER_MODEL_VERSION, "world_model_version": WORLD_MODEL_VERSION,
            "moon_model_version": MOON_MODEL_VERSION, "history_model_version": HISTORY_MODEL_VERSION,
            "seed": seed, "radius_pc": radius,
            "systems_in_volume": len(candidates), "cards": cards}


def write_report(result, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    page = output.with_suffix(".html")
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    page.write_text(template.replace("<!-- POSTCARD_DATA -->", json.dumps(result, allow_nan=False)), encoding="utf-8")
    return page


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--output", type=Path, default=Path("reports/postcards.json"))
    args = parser.parse_args()
    print(write_report(postcards(args.seed), args.output))


if __name__ == "__main__":
    main()
