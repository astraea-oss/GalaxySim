"""Record comparable populations in three equal-sized Galactic regions."""
from bisect import bisect_right
from collections import Counter
import json

from .cool_dwarfs import luminosity_reference
from .model import MODEL_VERSION, SUN, neighbourhood
from .stellar import DATA, VISIBLE_STARS, load_grid

HISTORY_PATH = DATA / "regional_history.json"
REGIONAL_SEED = 42
REGIONAL_RADIUS_PC = 100
REGIONS = (
    ("Inner disc", (5000.0, 0.0, SUN[2])),
    ("Solar neighbourhood", SUN),
    ("Outer disc", (12000.0, 0.0, SUN[2])),
)
MASS_SCALE_MAX = 120000


def comparison_definition():
    bands = [row["range"] for row in luminosity_reference()["initial_mass_20pc"]
             if "kirkpatrick_living" in row]
    return {"seed": REGIONAL_SEED, "radius_pc": REGIONAL_RADIUS_PC, "mass_scale_max": MASS_SCALE_MAX,
            "mass_bands": bands, "regions": [{"name": name, "center_pc": list(center)}
                                           for name, center in REGIONS]}


def region_population(seed, radius, center, bands, grid, *, regional):
    edges = [lo for lo, _ in bands] + [bands[-1][1]]
    masses, kinds = Counter(), Counter()
    thin_count = 0
    age_sum, feh_sum = 0.0, 0.0
    for birth in neighbourhood(seed, radius, center, regional=regional):
        masses[bisect_right(edges, birth.initial_mass) - 1] += 1
        star = grid.evolve(birth)
        kinds[star.kind] += 1
        if birth.population == 0 and star.kind in VISIBLE_STARS and star.kind != "White dwarf":
            thin_count += 1
            age_sum += birth.age_gyr
            feh_sum += birth.feh
    white_dwarfs = kinds["White dwarf"]
    mean_feh = feh_sum / thin_count if thin_count else None
    return {"total": kinds.total(), "living_stars": sum(kinds[kind] for kind in VISIBLE_STARS) - white_dwarfs,
            "white_dwarfs": white_dwarfs, "birth_mass_counts": [masses[i] for i in range(len(bands))],
            "thin_disc_mean_age_gyr": age_sum / thin_count if thin_count else None,
            "thin_disc_mean_feh": mean_feh,
            "thin_disc_iron_ratio": 10**mean_feh if mean_feh is not None else None}


def regional_history():
    if HISTORY_PATH.exists():
        return json.loads(HISTORY_PATH.read_text(encoding="utf-8"))
    return None


def main():
    definition = comparison_definition()
    history = regional_history() or {"comparison": definition, "versions": []}
    if history["comparison"] != definition:
        raise ValueError("The saved regional comparison uses a different definition")
    grid = load_grid()
    versions = {entry["version"]: entry for entry in history["versions"]}
    # Model 8 used the same spatial and stellar physics with uniform thin-disc
    # age and iron distributions across radii.
    runs = [(8, False)] if not versions and MODEL_VERSION == 9 else []
    runs.append((MODEL_VERSION, True))
    for version, regional in runs:
        regions = []
        for name, center in REGIONS:
            print(f"Model {version} · {name}", flush=True)
            regions.append(region_population(REGIONAL_SEED, REGIONAL_RADIUS_PC, center,
                                             definition["mass_bands"], grid, regional=regional))
        entry = {"version": version, "regions": regions}
        if version in versions and versions[version] != entry:
            raise ValueError(f"Model {version} already has a different regional comparison")
        versions[version] = entry
    history["versions"] = [versions[version] for version in sorted(versions)]
    HISTORY_PATH.write_text(json.dumps(history, indent=2) + "\n", encoding="utf-8")
    print(HISTORY_PATH)


if __name__ == "__main__":
    main()
