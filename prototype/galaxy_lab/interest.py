"""Phase 5a: how unusual a system is, calibrated against the solar neighbourhood.

Traits are yes/no facts read from a Phase 4e system record. Nested or equivalent traits share a
family; each family contributes the surprisal −log₁₀ f of its strongest trait among those rarer than
1 in 10 in the reference sample, and the raw score adds them rarest first with weights 1, 0.1, 0.01, … Interest is the empirical rarity of that raw score:
I = −log₁₀(share of reference systems scoring at least as high). Nothing here changes a generated
value. See specs/phase-5-interest.md.

    python3 -m prototype.galaxy_lab.interest calibrate     # writes data/interest_reference.json
"""
from argparse import ArgumentParser
from bisect import bisect_left
from collections import Counter, defaultdict
from dataclasses import dataclass
from hashlib import sha256
import json
from math import log10
from multiprocessing import Pool
from pathlib import Path
from typing import Callable

from .model import SUN, neighbourhood
from .stellar import load_grid
from .system_view import system_record, versions

INTEREST_SCHEMA_VERSION = 1
SCORER_VERSION = 2
DECAY = 0.1  # the k-th rarest distinct find counts DECAY**k (scorer 2; a plain sum rewarded many mild traits)
DATA = Path(__file__).with_name("data")
TABLE_PATH = DATA / "interest_reference.json"
INCLUDE_BELOW = 0.1  # traits at least this common add nothing
EXTREME_QUANTILE = 0.999
CALIBRATION_SEEDS = tuple(range(42, 52))
VALIDATION_SEEDS = (52, 53, 54)
CALIBRATION_RADIUS_PC = 25.0
TIERS = ((4.0, "exceptional"), (3.0, "remarkable"), (2.0, "notable"))
REMNANTS = ("White dwarf", "Neutron star", "Black hole", "Brown dwarf")
AIR = ("thin", "substantial")
WATER_FAMILY = "liquid water"


class StaleTable(RuntimeError):
    """The reference table was built by other generator, schema or scorer versions."""


@dataclass(frozen=True)
class Trait:
    key: str
    family: str
    label: str
    find: Callable  # record -> list of where-strings ("" for the whole system); empty when absent
    planet: bool = False  # a planet badge


# --- Predicates ------------------------------------------------------------------------------

def _named(record, star):
    return f"star {star['letter']}" if len(record["stars"]) > 1 else ""


def _stars(test):
    return lambda r: [_named(r, s) for s in r["stars"] if test(s)]


def _system(test):
    return lambda r: [""] if test(r) else []


def _planets(test):
    return lambda r: [p["designation"] for p in r["planets"] if test(p, r)]


def _giant(p):
    return p["population"] == "giant"


def _lonely(p, r):
    return _giant(p) and p["period_days"] < 10 and not any(
        q is not p and q["host"] == p["host"] and q["period_days"] < 50 for q in r["planets"])


def _star_kind(r, components):
    return [r["stars"][c]["kind"] for c in components]


def _two_belts(r):
    hosts = Counter(tuple(b["host"]) for b in r["belts"] if b["game_belt"])
    return any(count >= 2 for count in hosts.values())


def _moons(test):
    return _planets(lambda p, r: any(test(m, p) for m in p["moons"]))


def _earth_analogue(p, r):
    return p["bulk"] == "Earth-like rock" and 0.8 <= p["radius_earth"] <= 1.25 and p["potentially_habitable"]


def _locked_temperate(p, r):
    return p["description"] == "temperate world" and p["spin"] == "tidally locked"


WORLD_LABELS = ("lava world", "desert world", "hothouse world", "frozen water world", "water world", "frozen world",
                "hot airless rock", "airless rock", "hot gas dwarf", "gas dwarf", "ice giant", "sub-Saturn",
                "gas giant")

TRAITS = [
    # Stars
    Trait("star_o", "O star", "O star", _stars(lambda s: s["kind"] == "O")),
    Trait("star_b", "B star", "B star", _stars(lambda s: s["kind"] == "B")),
    Trait("star_a", "A star", "A star", _stars(lambda s: s["kind"] == "A")),
    Trait("star_wolf_rayet", "Wolf–Rayet star", "Wolf–Rayet star", _stars(lambda s: s["kind"] == "Wolf–Rayet")),
    Trait("star_giant", "giant star", "giant star", _stars(lambda s: s["kind"] == "Evolved")),
    Trait("star_young", "young star", "young star still contracting", _stars(lambda s: s["kind"] == "Pre-main sequence")),
    Trait("star_white_dwarf", "white dwarf", "white dwarf", _stars(lambda s: s["kind"] == "White dwarf")),
    Trait("star_neutron", "neutron star", "neutron star", _stars(lambda s: s["kind"] == "Neutron star")),
    Trait("star_black_hole", "black hole", "black hole", _stars(lambda s: s["kind"] == "Black hole")),
    Trait("binary", "multiplicity", "binary star", _system(lambda r: len(r["stars"]) == 2)),
    Trait("triple", "multiplicity", "triple star", _system(lambda r: len(r["stars"]) == 3)),
    Trait("close_binary", "close binary", "stars orbiting each other in under 10 days",
          _stars(lambda s: s["orbit"] is not None and s["orbit"]["period_days"] < 10)),
    Trait("eccentric_binary", "eccentric binary", "stars on a very stretched orbit (e > 0.8)",
          _stars(lambda s: s["orbit"] is not None and s["orbit"]["eccentricity"] > 0.8)),
    Trait("white_dwarf_companion", "white dwarf companion", "white dwarf with a living companion star",
          _system(lambda r: any(s["kind"] == "White dwarf" for s in r["stars"])
                  and any(s["kind"] not in REMNANTS for s in r["stars"]))),
    Trait("metal_poor", "metallicity", "metal-poor stars (iron below a third of the Sun's)",
          _system(lambda r: r["feh"] < -0.5)),
    Trait("metal_rich", "metallicity", "metal-rich stars (iron twice the Sun's)", _system(lambda r: r["feh"] > 0.3)),
    Trait("very_old", "very old", "older than 10 billion years", _system(lambda r: r["age_gyr"] > 10)),
    # Architecture
    Trait("planets_8", "many planets", "8 or more planets", _system(lambda r: len(r["planets"]) >= 8)),
    Trait("planets_12", "many planets", "12 or more planets", _system(lambda r: len(r["planets"]) >= 12)),
    Trait("hot_jupiter", "hot giant", "hot Jupiter (giant on an orbit under 10 days)",
          _planets(lambda p, r: _giant(p) and p["period_days"] < 10), planet=True),
    Trait("lonely_hot_jupiter", "hot giant", "lonely hot Jupiter (no other planet within 50 days)",
          _planets(_lonely), planet=True),
    Trait("warm_jupiter", "warm giant", "warm Jupiter (giant on a 10–200 day orbit)",
          _planets(lambda p, r: _giant(p) and 10 <= p["period_days"] < 200), planet=True),
    Trait("giant_10", "wide giant", "giant planet beyond 10 au",
          _planets(lambda p, r: p["mass_earth"] >= 30 and p["semimajor_au"] > 10), planet=True),
    Trait("giant_30", "wide giant", "giant planet beyond 30 au",
          _planets(lambda p, r: p["mass_earth"] >= 30 and p["semimajor_au"] > 30), planet=True),
    Trait("both_stars", "both stars", "planets around both stars of a binary",
          _system(lambda r: any(p["host"] == [0] for p in r["planets"]) and any(p["host"] == [1] for p in r["planets"]))),
    Trait("circumbinary", "circumbinary", "planets orbiting two stars at once",
          _planets(lambda p, r: len(p["host"]) >= 2), planet=True),
    Trait("white_dwarf_planets", "white dwarf planets", "planets that survived their star becoming a white dwarf",
          _planets(lambda p, r: len(p["host"]) == 1 and r["stars"][p["host"][0]]["kind"] == "White dwarf"), planet=True),
    Trait("two_belts", "two belts", "two asteroid belts around one star (Solar-like layout)", _system(_two_belts)),
    Trait("dwarf_planets", "dwarf planets", "belt with surviving dwarf planets",
          _system(lambda r: any(b["dwarf_planets"] for b in r["belts"]))),
    Trait("massive_belt", "massive belt", "belt heavier than a tenth of Earth",
          _system(lambda r: any(b["mass_earth"] > 0.1 for b in r["belts"]))),
    Trait("ejection", "ejection", "a planet was thrown out of the system",
          _system(lambda r: any(e["ejected_mass_earth"] is not None for e in r["instabilities"]))),
    Trait("ejected_giant", "ejection", "a giant planet was thrown out of the system",
          _system(lambda r: any((e["ejected_mass_earth"] or 0) >= 95 for e in r["instabilities"]))),
    # Worlds
    *[Trait("world_" + label.replace(" ", "_").replace("-", "_"), "world " + label, label,
            _planets(lambda p, r, label=label: p["description"] == label), planet=True) for label in WORLD_LABELS],
    Trait("world_hot_jupiter_label", "hot giant", "scorching giant (hot Jupiter)",
          _planets(lambda p, r: p["description"] == "hot Jupiter"), planet=True),
    Trait("ocean_world", WATER_FAMILY, "ocean world", _planets(lambda p, r: p["description"] == "ocean world"), planet=True),
    Trait("temperate_world", WATER_FAMILY, "temperate world with land and seas",
          _planets(lambda p, r: p["description"] == "temperate world"), planet=True),
    Trait("potentially_habitable", WATER_FAMILY, "potentially habitable world",
          _planets(lambda p, r: p["potentially_habitable"]), planet=True),
    Trait("two_habitable", WATER_FAMILY, "two or more potentially habitable worlds",
          _system(lambda r: sum(p["potentially_habitable"] for p in r["planets"]) >= 2)),
    Trait("earth_analogue", WATER_FAMILY, "Earth-sized rocky world with possible liquid water",
          _planets(_earth_analogue), planet=True),
    Trait("locked_temperate", WATER_FAMILY, "tidally locked temperate world", _planets(_locked_temperate), planet=True),
    Trait("ultra_short", "ultra-short orbit", "planet with a year under one day",
          _planets(lambda p, r: p["period_days"] < 1), planet=True),
    Trait("eccentric_planet", "eccentric planet", "planet on a very stretched orbit (e > 0.5)",
          _planets(lambda p, r: p["eccentricity"] > 0.5), planet=True),
    Trait("iron_world", "iron world", "iron-rich world",
          _planets(lambda p, r: p["bulk"] == "iron-rich rock" and p["composition_status"] == "resolved"), planet=True),
    Trait("deuterium", "deuterium", "planet heavier than 13 Jupiters (deuterium-burning mass)",
          _planets(lambda p, r: p["mass_jupiter"] >= 13), planet=True),
    Trait("bright_rings", "rings", "bright rings", _planets(lambda p, r: p["rings"] == "bright"), planet=True),
    Trait("ringed_hz_giant", "rings", "ringed giant in the habitable zone",
          _planets(lambda p, r: _giant(p) and p["habitable_zone"] == "conservative" and p["rings"] != "none"),
          planet=True),
    Trait("many_moons", "many moons", "planet with 4 or more large moons",
          _planets(lambda p, r: len(p["moons"]) >= 4), planet=True),
    Trait("impact_moon", "impact moon", "large moon from a giant impact (Moon-like)",
          _moons(lambda m, p: m["origin"] == "impact"), planet=True),
    Trait("volcanic_moon", "heated moon", "volcanic moon", _moons(lambda m, p: m["volcanic"]), planet=True),
    Trait("heated_icy_moon", "heated moon", "tidally heated icy moon",
          _moons(lambda m, p: m["volcanic"] and m["composition"] == "icy"), planet=True),
    Trait("retrograde_moon", "retrograde moon", "captured moon orbiting backwards",
          _moons(lambda m, p: m["origin"] == "captured retrograde"), planet=True),
    Trait("big_moon", "big moon", "moon larger than Mars", _moons(lambda m, p: m["radius_earth"] > 0.53), planet=True),
    Trait("hz_giant_moon", "habitable-zone moon", "large moon of a giant in the habitable zone",
          _moons(lambda m, p: _giant(p) and p["habitable_zone"] == "conservative" and m["radius_earth"] >= 0.3),
          planet=True),
]

# Extremes: (key, family, label, side, value of one body or None, where). One value per eligible system.
EXTREMES = [
    ("hottest_surface", "hottest surface", "one of the hottest surfaces", "max",
     lambda r: [(p["surface_k"], p["designation"]) for p in r["planets"] if p["surface_k"] is not None]),
    ("coldest_air", "coldest air", "one of the coldest worlds with air", "min",
     lambda r: [(p["surface_k"], p["designation"]) for p in r["planets"]
                if p["surface_k"] is not None and p["atmosphere"] in AIR]),
    ("longest_day", "longest day", "one of the longest days", "max",
     lambda r: [(p["day_hours"], p["designation"]) for p in r["planets"] if p["day_hours"] is not None]),
    ("densest", "densest", "one of the densest planets", "max",
     lambda r: [(p["density_g_cm3"], p["designation"]) for p in r["planets"] if p["composition_status"] == "resolved"]),
    ("least_dense", "least dense", "one of the least dense planets", "min",
     lambda r: [(p["density_g_cm3"], p["designation"]) for p in r["planets"]]),
    ("heaviest_belt", "massive belt", "one of the heaviest belts", "max",
     lambda r: [(b["mass_earth"], "") for b in r["belts"]]),
    ("widest_orbit", "wide giant", "one of the widest planetary orbits", "max",
     lambda r: [(p["semimajor_au"], p["designation"]) for p in r["planets"]]),
]
TRAIT_LABELS = {t.key: t.label for t in TRAITS} | {key: label for key, _, label, _, _ in EXTREMES}
TRAIT_FAMILIES = {t.key: t.family for t in TRAITS} | {key: family for key, family, _, _, _ in EXTREMES}
PLANET_TRAITS = {t.key for t in TRAITS if t.planet} | {key for key, *_ in EXTREMES if key != "heaviest_belt"}


def extreme_value(record, side, values):
    rows = values(record)
    if not rows:
        return None
    return (max if side == "max" else min)(rows, key=lambda row: row[0])


def system_traits(record, cuts=None):
    """{trait key: [where…]} for every trait the record has; extremes need the table's cuts."""
    found = {}
    for trait in TRAITS:
        where = trait.find(record)
        if where:
            found[trait.key] = sorted(set(where))
    for key, _, _, side, values in EXTREMES:
        if cuts is None or key not in cuts:
            continue
        best = extreme_value(record, side, values)
        if best is not None and (best[0] >= cuts[key]["cut"] if side == "max" else best[0] <= cuts[key]["cut"]):
            found[key] = [best[1]]
    return found


# --- Table and score --------------------------------------------------------------------------

def table_identity():
    return {"generator": versions(), "schema": INTEREST_SCHEMA_VERSION, "scorer": SCORER_VERSION}


def load_table(path=TABLE_PATH):
    table = json.loads(Path(path).read_text(encoding="utf-8"))
    check_table(table)
    return table


def check_table(table):
    if table.get("identity") != table_identity():
        raise StaleTable("the interest reference was built by other generator, schema or scorer versions; "
                         "run python3 -m prototype.galaxy_lab.interest calibrate")
    expected = fingerprint(table)
    if table.get("fingerprint") != expected:
        raise StaleTable("the interest reference does not match its fingerprint")


def fingerprint(table):
    content = {key: table[key] for key in ("identity", "sample", "systems", "counts", "included", "cuts",
                                            "exceedance")}
    return sha256(json.dumps(content, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def weight(table, key):
    count, n = table["counts"].get(key, 0), table["systems"]
    return -log10(count / n) if count else log10(n)


def raw_score(traits, table):
    best = {}
    for key in traits:
        if key in table["included"] or table["counts"].get(key, 0) == 0:
            family = TRAIT_FAMILIES[key]
            w = weight(table, key)
            if w > best.get(family, (0.0, None))[0]:
                best[family] = (w, key)
    ordered = sorted(best.values(), key=lambda item: (-item[0], item[1]))
    return round(sum(w * DECAY ** rank for rank, (w, _) in enumerate(ordered)), 6), ordered


def interest_from_raw(raw, table):
    """(I, above_reference): exact inclusive exceedance against the reference raw scores."""
    if raw <= 0:
        return 0.0, False
    scores = [row[0] for row in table["exceedance"]]
    index = bisect_left(scores, raw - 5e-7)
    n = table["systems"]
    if index == len(scores):
        return log10(n), True
    return -log10(table["exceedance"][index][1] / n), False


def tier(interest):
    for threshold, name in TIERS:
        if interest >= threshold:
            return name
    return ""


def frequency_text(table, key):
    count, n = table["counts"].get(key, 0), table["systems"]
    if not count:
        return f"unseen in {n:,} reference systems"
    one_in = n / count
    return f"1 in {one_in:,.0f} systems" if one_in >= 10 else f"{100 * count / n:.0f}% of systems"


def score(record, table):
    traits = system_traits(record, table["cuts"])
    raw, contributions = raw_score(traits, table)
    interest, above = interest_from_raw(raw, table)
    reasons = [{"trait": key, "label": TRAIT_LABELS[key], "frequency": frequency_text(table, key),
                "where": [w for w in traits[key] if w]} for _, key in contributions[:3]]
    badges = defaultdict(list)
    for key, where in traits.items():
        if key in PLANET_TRAITS and (key in table["included"] or not table["counts"].get(key)):
            for designation in where:
                if designation:
                    badges[designation].append(TRAIT_LABELS[key])
    return {"raw": raw, "interest": round(interest, 3), "tier": tier(interest), "above_reference": above,
            "reference_systems": table["systems"], "reasons": reasons, "badges": dict(badges),
            "traits": sorted(traits)}


def rarity_text(result):
    if result["above_reference"]:
        return f"more unusual than all {result['reference_systems']:,} reference systems"
    if result["interest"] <= 0:
        return "an ordinary system"
    if result["interest"] < 1:
        return f"more unusual than {100 * (1 - 10 ** -result['interest']):.0f}% of systems near the Sun"
    return f"about 1 in {10 ** result['interest']:,.0f} systems near the Sun are this unusual"


# --- Calibration ------------------------------------------------------------------------------

def sample_systems(seed, radius=CALIBRATION_RADIUS_PC, centre=SUN):
    systems = defaultdict(list)
    for birth in neighbourhood(seed, radius, centre):
        systems[birth.system_id].append(birth)
    return systems


def _seed_rows(args):
    """Per system: (id, trait keys without extremes, {extreme: value}) for one seed's sphere."""
    seed, radius, centre = args
    grid = load_grid()
    rows = []
    for system_id, members in sorted(sample_systems(seed, radius, centre).items()):
        record = system_record(seed, members, grid)
        extremes = {}
        for key, _, _, side, values in EXTREMES:
            best = extreme_value(record, side, values)
            if best is not None:
                extremes[key] = best[0]
        rows.append((":".join(map(str, system_id)), sorted(system_traits(record)), extremes))
    return seed, rows


def collect(seeds, radius=CALIBRATION_RADIUS_PC, centre=SUN, processes=None):
    with Pool(processes) as pool:
        return dict(pool.map(_seed_rows, [(seed, radius, centre) for seed in seeds]))


def _quantile(values, q):
    ordered = sorted(values)
    return ordered[min(len(ordered) - 1, int(q * len(ordered)))]


def build_table(rows_by_seed, sample):
    rows = [row for seed in sorted(rows_by_seed) for row in rows_by_seed[seed]]
    n = len(rows)
    cuts = {}
    for key, _, _, side, _ in EXTREMES:
        values = [extremes[key] for _, _, extremes in rows if key in extremes]
        if values:
            cut = _quantile(values, EXTREME_QUANTILE if side == "max" else 1 - EXTREME_QUANTILE)
            cuts[key] = {"cut": cut, "side": side, "eligible": len(values)}
    traits_per_system = []
    counts = Counter()
    for _, keys, extremes in rows:
        present = set(keys)
        for key, spec in cuts.items():
            if key in extremes and (extremes[key] >= spec["cut"] if spec["side"] == "max" else extremes[key] <= spec["cut"]):
                present.add(key)
        traits_per_system.append(present)
        counts.update(present)
    table = {"identity": table_identity(), "sample": sample, "systems": n,
             "counts": {key: counts[key] for key in sorted(TRAIT_LABELS)},
             "included": sorted(key for key in TRAIT_LABELS if counts[key] / n < INCLUDE_BELOW),
             "cuts": cuts}
    raws = sorted(raw_score(present, table)[0] for present in traits_per_system)
    exceedance = []
    for index, value in enumerate(raws):
        if value > 0 and (not exceedance or exceedance[-1][0] != value):
            exceedance.append([value, n - index])
    table["exceedance"] = exceedance
    table["fingerprint"] = fingerprint(table)
    return table


def calibrate(seeds=CALIBRATION_SEEDS, radius=CALIBRATION_RADIUS_PC, path=TABLE_PATH):
    rows = collect(seeds, radius)
    sample = {"seeds": list(seeds), "radius_pc": radius, "centre_pc": list(SUN),
              "per_seed": {str(seed): len(rows[seed]) for seed in seeds}}
    table = build_table(rows, sample)
    path.write_text(json.dumps(table, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    return table


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=["calibrate"])
    args = parser.parse_args()
    if args.command == "calibrate":
        table = calibrate()
        notable = sum(1 for raw, count in table["exceedance"])
        print(f"{table['systems']} reference systems, {len(table['included'])} scored traits, "
              f"{notable} distinct raw scores → {TABLE_PATH}")


if __name__ == "__main__":
    main()
