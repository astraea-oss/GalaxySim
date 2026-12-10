"""Draw random systems near the Sun and describe their stars and planets like a player would."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import json
from math import dist
from pathlib import Path
from random import Random

from .model import MODEL_VERSION, SUN, neighbourhood
from .planets import EARTH_PER_JUPITER, describe, planets_for_host
from .stellar import load_grid

RADIUS_PC = 50
COUNT = 50
# Rough conservative habitable zone in Earth-normalised flux (Kopparapu et al. 2013, Sun-like).
HABITABLE_FLUX = (0.36, 1.1)
STAR_NAMES = {"O": "O star", "B": "B star", "A": "A star", "F": "F star", "G": "G star", "K": "K dwarf",
              "M": "M dwarf", "L": "ultracool dwarf", "Pre-main sequence": "young star", "Evolved": "giant star",
              "White dwarf": "white dwarf", "Brown dwarf": "brown dwarf", "Neutron star": "neutron star",
              "Black hole": "black hole", "Wolf–Rayet": "Wolf–Rayet star"}


def in_habitable_zone(star, planet):
    if not star.luminosity or planet.population == "giant":
        return False
    flux = star.luminosity / planet.semimajor_au ** 2
    return HABITABLE_FLUX[0] <= flux <= HABITABLE_FLUX[1] and planet.radius_earth < 1.8


def summary(stars, planets):
    names = [STAR_NAMES.get(star.kind, star.kind) for star in stars]
    head = names[0] if len(names) == 1 else " and ".join(names) if len(names) == 2 else f"triple: {', '.join(names)}"
    if not planets:
        return f"{head[0].upper()}{head[1:]} with no planets"
    kinds = Counter(describe(planet) for planet in planets)
    parts = [f"{count} {kind}{'s' if count > 1 else ''}" if count > 1 else f"a {kind}" for kind, count in kinds.most_common()]
    text = ", ".join(parts[:-1]) + (" and " if len(parts) > 1 else "") + parts[-1]
    return f"{head[0].upper()}{head[1:]} with {text}"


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
        stars, bodies = [], []
        for birth in members:
            star = grid.evolve(birth)
            stars.append(star)
            for planet in planets_for_host(seed, birth, members, star, grid):
                bodies.append({
                    "host": birth.component, "description": describe(planet),
                    "semimajor_au": planet.semimajor_au, "period_days": planet.period_days,
                    "mass_earth": planet.mass_earth, "radius_earth": planet.radius_earth,
                    "mass_jupiter": planet.mass_earth / EARTH_PER_JUPITER,
                    "eccentricity": planet.eccentricity, "equilibrium_k": planet.equilibrium_k,
                    "habitable_zone": in_habitable_zone(star, planet), "_planet": planet})
        cards.append({
            "id": ":".join(map(str, key)),
            "distance_pc": dist(members[0].position_pc, SUN),
            "age_gyr": members[0].age_gyr, "feh": members[0].feh,
            "stars": [{"component": b.component, "kind": s.kind, "name": STAR_NAMES.get(s.kind, s.kind),
                       "birth_mass": b.initial_mass, "mass": s.mass, "temperature": s.temperature,
                       "luminosity": s.luminosity,
                       "separation_au": b.orbit.semimajor_au if b.orbit else None}
                      for b, s in zip(members, stars)],
            "planets": [{k: v for k, v in body.items() if k != "_planet"} for body in bodies],
            "summary": summary(stars, [body["_planet"] for body in bodies]),
        })
    cards.sort(key=lambda card: card["distance_pc"])
    return {"model_version": MODEL_VERSION, "seed": seed, "radius_pc": radius, "systems_in_volume": len(candidates),
            "cards": cards}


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
