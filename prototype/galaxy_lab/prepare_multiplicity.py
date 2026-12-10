"""Reduce Kirkpatrick et al. (2024) Table 4 to system multiplicity by primary birth mass."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import csv
from hashlib import file_digest
import json
from pathlib import Path

from .multiplicity import MULTIPLICITY_EDGES
from .photometry import DATA
from .prepare_data import CENSUS_URL

OUTPUT = DATA / "multiplicity_reference.json"
SUBSTELLAR_TYPES = ("L", "T", "Y")


def adopted_mass(row):
    try:
        value = float(row["AdoptedInitialMass (Msun)"])
    except ValueError:
        return None
    return value if value > 0 else None


def leaves(rows):
    """Components are rows with no deeper SystemHierarchy entry below them."""
    labels = [row["SystemHierarchy"].strip() for row in rows]
    return [row for row, label in zip(rows, labels)
            if not any(other.startswith(label + ".") for other in labels)]


def reduce_table(path):
    with open(path, newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    systems = defaultdict(list)
    for row in rows:
        systems[row["SystemHierarchy"].strip().split(".")[0]].append(row)
    tallies = defaultdict(Counter)
    unassigned = 0
    for members in systems.values():
        components = leaves(members)
        size = sum(int(row["#CompsOnThisRow"] or 1) for row in components)
        masses = [mass for mass in map(adopted_mass, components) if mass is not None]
        if masses:
            primary = max(masses)
        elif any((row["SpecTypeNIR"] or row["SpecTypeOpt"]).strip()[:1] in SUBSTELLAR_TYPES
                 for row in components):
            primary = MULTIPLICITY_EDGES[0]  # brown-dwarf primary without an adopted mass
        else:
            unassigned += 1
            continue
        index = min(len(MULTIPLICITY_EDGES) - 2,
                    max(0, sum(primary >= edge for edge in MULTIPLICITY_EDGES) - 1))
        tally = tallies[index]
        tally["systems"] += 1
        tally["components"] += size
        tally["single" if size == 1 else "binary" if size == 2 else "higher_order"] += 1
    bins = []
    for index, (lower, upper) in enumerate(zip(MULTIPLICITY_EDGES, MULTIPLICITY_EDGES[1:])):
        tally = tallies[index]
        bins.append({"primary_mass": [lower, upper], **{key: tally[key] for key in
                     ("systems", "components", "single", "binary", "higher_order")}})
    return {"source": CENSUS_URL, "radius_pc": 20, "systems": len(systems),
            "components": sum(tally["components"] for tally in tallies.values()),
            "unassigned_systems": unassigned, "bins": bins}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("table4", type=Path, help="Kirkpatrick2024_20pcCensus_Table4_Parameters.csv")
    args = parser.parse_args()
    expected = json.loads((DATA / "sources.json").read_text(encoding="utf-8"))[CENSUS_URL]
    with open(args.table4, "rb") as stream:
        actual = file_digest(stream, "sha256").hexdigest()
    if actual != expected:
        raise SystemExit(f"{args.table4} has SHA-256 {actual}, expected {expected}")
    OUTPUT.write_text(json.dumps(reduce_table(args.table4), indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
