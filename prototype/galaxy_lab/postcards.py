"""Draw random systems near the Sun and describe their stars, planets and belts like a player would."""
from argparse import ArgumentParser
from collections import defaultdict
import json
from pathlib import Path
from random import Random

from .model import MODEL_VERSION, neighbourhood
from .stellar import load_grid
from .system_view import STAR_NAMES, host_name, interest_of, interest_table, summary, system_record, versions  # noqa: F401 (re-exported)

RADIUS_PC = 50
COUNT = 50


def postcards(seed=42, radius=RADIUS_PC, count=COUNT):
    """A random sample of systems with a hydrogen-burning primary, each built by system_record."""
    grid = load_grid()
    systems = defaultdict(list)
    for birth in neighbourhood(seed, radius):
        systems[birth.system_id].append(birth)
    candidates = sorted(key for key, members in systems.items()
                        if min(members, key=lambda b: b.component).initial_mass >= 0.075)
    chosen = Random(f"postcards:{seed}").sample(candidates, min(count, len(candidates)))
    table, problem = interest_table()
    cards = []
    for key in chosen:
        card = system_record(seed, systems[key], grid)
        card["interest"] = interest_of(card, table, problem)
        cards.append(card)
    cards.sort(key=lambda card: card["distance_pc"])
    return {"model_version": MODEL_VERSION, "versions": versions(), "seed": seed, "radius_pc": radius,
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
