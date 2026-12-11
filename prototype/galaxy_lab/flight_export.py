"""Phase 6.2: export generated systems for the Rust flight simulation (schema "orbits v1").

Python owns the elements (from `system_view.system_record`); Rust owns positions at ticks. This module
also mirrors the Rust Kepler composition so the two can be checked against each other.

    python3 -m prototype.galaxy_lab.flight_export pack --system-id 509:-1:0:0:302 --pc 8156.415522 -3.031944 15.193068 \\
        --output /tmp/pack.json
    python3 -m prototype.galaxy_lab.flight_export region --radius-ly 20 --output /tmp/region.json
    python3 -m prototype.galaxy_lab.flight_export agreement      # crates/gx_field/tests/agreement.json
"""
from argparse import ArgumentParser
from collections import defaultdict
import json
from math import atan2, cos, dist, floor, pi, sin, sqrt
from pathlib import Path

from .model import neighbourhood
from .stellar import load_grid
from .system_view import STAR_NAMES, find_members, parse_system_id, system_record

SCHEMA = "orbits v1"
PACK_SCHEMA = "flight pack v1"
G = 6.67430e-11
C = 299_792_458.0
GM_SUN = 1.3271244e20
M_SUN = GM_SUN / G
M_EARTH = 3.986004e14 / G
R_SUN = 6.957e8
R_EARTH = 6.371e6  # mean radius: generated planet radii are in mean Earth radii
AU = 149_597_870_700.0
DAY = 86_400.0
YEAR = 365.25 * DAY
PC = AU * 648_000 / pi
LY = C * YEAR
ROMAN = ("I", "II", "III", "IV", "V", "VI", "VII", "VIII")
REMNANT_RADIUS_RSUN = {"White dwarf": 0.0126, "Neutron star": 12e3 / R_SUN, "Brown dwarf": 0.1}
AGREEMENT = Path(__file__).parents[2] / "crates" / "gx_field" / "tests" / "agreement.json"


def star_radius_m(star):
    if star["radius_rsun"]:
        return star["radius_rsun"] * R_SUN
    if star["kind"] == "Black hole":
        return 2 * G * star["mass"] * M_SUN / C ** 2
    return REMNANT_RADIUS_RSUN.get(star["kind"], 0.1) * R_SUN


def system_name(record):
    return f"{record['summary'].split(' with ')[0]} ({record['id']})"


def flight_record(record):
    """A Phase 4e system record as an orbits v1 flight system (SI units)."""
    stars, planets, moons = [], [], []
    multiple = len(record["stars"]) > 1
    for star in record["stars"]:
        entry = {"id": star["letter"], "name": f"{star['name']} {star['letter']}" if multiple else star["name"],
                 "mass_kg": star["mass"] * M_SUN, "radius_m": star_radius_m(star)}
        orbit = star["orbit"]
        if orbit:
            expected = [0] if star["component"] == 1 else [0, 1]
            if orbit["host"] != expected:
                raise ValueError(f"unsupported stellar hierarchy {orbit['host']} for star {star['letter']}")
            entry["elements"] = {"a_m": orbit["semimajor_au"] * AU, "e": orbit["eccentricity"],
                                 **orbit["elements"], "period_s": orbit["period_days"] * DAY}
        stars.append(entry)
    for planet in record["planets"]:
        radius = planet["radius_earth"] * R_EARTH
        planets.append({"id": planet["designation"], "name": planet["designation"], "host": planet["host"],
                        "mass_kg": planet["mass_earth"] * M_EARTH, "radius_m": radius,
                        "elements": {"a_m": planet["semimajor_au"] * AU, "e": planet["eccentricity"], **planet["orbit"],
                                     "period_s": planet["period_days"] * DAY}})
        for moon in planet["moons"]:
            moon_id = f"{planet['designation']} {ROMAN[moon['index']] if moon['index'] < len(ROMAN) else moon['index'] + 1}"
            moons.append({"id": moon_id, "name": moon_id, "planet": planet["designation"],
                          "mass_kg": moon["mass_earth"] * M_EARTH, "radius_m": moon["radius_earth"] * R_EARTH,
                          "elements": {"a_m": moon["distance_rp"] * radius, "e": moon["eccentricity"], **moon["orbit"],
                                       "period_s": moon["period_hours"] * 3600.0}})
    return {"schema": SCHEMA, "id": record["id"], "name": system_name(record), "position_pc": record["pc"],
            "stars": stars, "planets": planets, "moons": moons, "stability": "stable"}


def flight_pack(seed, system_id, pc, radius_ly=35.0, grid=None):
    """The start system plus every system within `radius_ly`, as jump destinations."""
    grid = grid or load_grid()
    start = system_record(seed, find_members(seed, system_id, pc), grid)
    systems = defaultdict(list)
    for birth in neighbourhood(seed, radius_ly * LY / PC, tuple(pc)):
        systems[birth.system_id].append(birth)
    records = [flight_record(start)]
    for key in sorted(systems):
        if ":".join(map(str, key)) != start["id"]:
            records.append(flight_record(system_record(seed, systems[key], grid)))
    return {"schema": PACK_SCHEMA, "seed": seed, "start": start["id"], "systems": records}


def region_pack(seed, radius_ly, grid=None):
    """Real Sol (`sol_system`) plus every generated system within `radius_ly` of it: the bundled game region."""
    from .model import SUN
    from .sol_system import sol_record

    from .system_view import interest_of, interest_table

    grid = grid or load_grid()
    table, problem = interest_table()
    systems = defaultdict(list)
    for birth in neighbourhood(seed, radius_ly * LY / PC, SUN):
        systems[birth.system_id].append(birth)
    sol = sol_record()
    sol["about"] = {"summary": "The Sun with eight planets", "interest": None, "rarity": "home", "reasons": []}
    records = [sol]
    for key in sorted(systems):
        record = system_record(seed, systems[key], grid)
        flight = with_looks(flight_record(record), record)
        flight["about"] = about(record, interest_of(record, table, problem))
        records.append(flight)
    return {"schema": PACK_SCHEMA, "seed": seed, "start": "sol", "radius_ly": radius_ly, "systems": records}


def with_looks(flight, record):
    """Add what each body looks like (extra "look" fields, ignored by the flight simulation): star type and
    temperature; planet class, surface, climate, temperature and rings; moon make-up."""
    for entry, star in zip(flight["stars"], record["stars"]):
        entry["look"] = {"kind": star["kind"], "temperature_k": star["temperature"], "luminosity_lsun": star["luminosity"]}
    planets = {planet["designation"]: planet for planet in record["planets"]}
    for entry in flight["planets"]:
        planet = planets[entry["id"]]
        entry["look"] = {"class": planet["description"], "surface": planet["surface"], "climate": planet["climate"],
                         "temperature_k": planet["surface_k"] or planet["equilibrium_k"], "atmosphere": planet["atmosphere"],
                         "water": planet["water"], "rings": planet["rings"], "ring_outer_rp": planet["ring_outer_rp"]}
    moons = {}
    for planet in record["planets"]:
        for moon in planet["moons"]:
            index = moon["index"]
            moons[f"{planet['designation']} {ROMAN[index] if index < len(ROMAN) else index + 1}"] = moon
    for entry in flight["moons"]:
        moon = moons[entry["id"]]
        entry["look"] = {"composition": moon["composition"], "volcanic": moon["volcanic"]}
    return flight


def about(record, interest):
    """What a navigation screen shows for a system: its summary and why it is notable (extra pack field)."""
    if "error" in interest:
        return {"summary": record["summary"], "interest": None, "rarity": interest["error"], "reasons": []}
    reasons = []
    for reason in interest["reasons"]:
        where = ", ".join(reason["where"][:2])
        reasons.append(f"{reason['label']} ({reason['frequency']}{'; ' + where if where else ''})")
    return {"summary": record["summary"], "interest": round(interest["interest"], 3), "rarity": interest["rarity"],
            "reasons": reasons}


# --- Mirror of the Rust Kepler composition (gx_field) ------------------------------------------

def _eccentric_anomaly(mean, e):
    m = mean - 2 * pi * floor(mean / (2 * pi))
    big_e = m if e < 0.8 else pi
    for _ in range(50):
        step = (big_e - e * sin(big_e) - m) / (1 - e * cos(big_e))
        big_e -= step
        if abs(step) < 1e-14:
            return big_e
    lo, hi = 0.0, 2 * pi
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if mid - e * sin(mid) < m else (lo, mid)
    return 0.5 * (lo + hi)


def orbit_position(el, t):
    big_e = _eccentric_anomaly(el["m0"] + 2 * pi / el["period_s"] * t, el["e"])
    x = el["a_m"] * (cos(big_e) - el["e"])
    y = el["a_m"] * sqrt(max(0.0, 1 - el["e"] ** 2)) * sin(big_e)
    so, co, sw, cw, si, ci = sin(el["node"]), cos(el["node"]), sin(el["peri"]), cos(el["peri"]), sin(el["i"]), cos(el["i"])
    return [(co * cw - so * sw * ci) * x + (-co * sw - so * cw * ci) * y,
            (so * cw + co * sw * ci) * x + (-so * sw + co * cw * ci) * y,
            (sw * si) * x + (cw * si) * y]


def positions(system, t):
    """Barycentric positions (m) of stars, planets, moons in that order, as gx_field composes them."""
    stars = system["stars"]
    out = [[0.0, 0.0, 0.0] for _ in stars]
    if len(stars) >= 2:
        rel = orbit_position(stars[1]["elements"], t)
        f = stars[1]["mass_kg"] / (stars[0]["mass_kg"] + stars[1]["mass_kg"])
        out[0] = [-r * f for r in rel]
        out[1] = [r * (1 - f) for r in rel]
    if len(stars) == 3:
        rel = orbit_position(stars[2]["elements"], t)
        m_ab = stars[0]["mass_kg"] + stars[1]["mass_kg"]
        f = stars[2]["mass_kg"] / (m_ab + stars[2]["mass_kg"])
        for k in range(2):
            out[k] = [a - r * f for a, r in zip(out[k], rel)]
        out[2] = [r * (1 - f) for r in rel]
    planet_at = {}
    for planet in system["planets"]:
        mass = sum(stars[c]["mass_kg"] for c in planet["host"])
        host = [sum(stars[c]["mass_kg"] * out[c][k] for c in planet["host"]) / mass for k in range(3)]
        position = [h + r for h, r in zip(host, orbit_position(planet["elements"], t))]
        planet_at[planet["id"]] = position
        out.append(position)
    for moon in system["moons"]:
        out.append([p + r for p, r in zip(planet_at[moon["planet"]], orbit_position(moon["elements"], t))])
    return out


def agreement_corpus(seed=42, radius_pc=25.0, grid=None):
    """Generated systems covering the cases the flight model must handle, with Python positions."""
    grid = grid or load_grid()
    systems = defaultdict(list)
    for birth in neighbourhood(seed, radius_pc):
        systems[birth.system_id].append(birth)
    wanted = {"M dwarf": lambda r: r["stars"][0]["kind"] == "M" and len(r["planets"]) >= 3,
              "giant star": lambda r: any(s["kind"] == "Evolved" for s in r["stars"]) and r["planets"],
              "white dwarf": lambda r: any(s["kind"] == "White dwarf" for s in r["stars"]) and r["planets"],
              "triple": lambda r: len(r["stars"]) == 3 and r["planets"],
              "circumbinary": lambda r: any(len(p["host"]) == 2 for p in r["planets"]),
              "retrograde moon": lambda r: any(m["origin"] == "captured retrograde" for p in r["planets"] for m in p["moons"]),
              "eccentric binary": lambda r: any(s["orbit"] and s["orbit"]["eccentricity"] > 0.8 for s in r["stars"]),
              "busy": lambda r: len(r["planets"]) >= 12}
    found = {}
    for key in sorted(systems):
        if len(found) == len(wanted):
            break
        record = system_record(seed, systems[key], grid)
        for case, test in wanted.items():
            if case not in found and test(record):
                found[case] = record
    cases = []
    for case, record in found.items():
        system = flight_record(record)
        cases.append({"case": case, "system": system,
                      "positions": {"0": positions(system, 0.0), str(YEAR): positions(system, YEAR)}})
    return {"seed": seed, "cases": cases}


def main():
    parser = ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    pack_cmd = commands.add_parser("pack", help="a flight pack: one system and its neighbours")
    pack_cmd.add_argument("--seed", type=int, default=42)
    pack_cmd.add_argument("--system-id", required=True)
    pack_cmd.add_argument("--pc", nargs=3, type=float, required=True)
    pack_cmd.add_argument("--radius-ly", type=float, default=35.0)
    pack_cmd.add_argument("--output", type=Path)
    region_cmd = commands.add_parser("region", help="the game region: real Sol plus generated systems around it")
    region_cmd.add_argument("--seed", type=int, default=42)
    region_cmd.add_argument("--radius-ly", type=float, default=20.0)
    region_cmd.add_argument("--output", type=Path, required=True)
    commands.add_parser("agreement", help="write the Python/Rust position agreement corpus")
    commands.add_parser("corpus-packs", help="write 15 ly flight packs around each agreement case (Rust tests)")
    args = parser.parse_args()
    if args.command == "pack":
        try:
            result = flight_pack(args.seed, parse_system_id(args.system_id), args.pc, args.radius_ly)
        except (LookupError, ValueError) as error:
            result = {"error": str(error)}
        text = json.dumps(result, separators=(",", ":"), allow_nan=False)
        if args.output:
            args.output.write_text(text, encoding="utf-8")
            print(json.dumps({"path": str(args.output), "systems": len(result.get("systems", []))}))
        else:
            print(text)
    elif args.command == "region":
        pack = region_pack(args.seed, args.radius_ly)
        args.output.write_text(json.dumps(pack, separators=(",", ":"), allow_nan=False) + "\n", encoding="utf-8")
        print(json.dumps({"path": str(args.output), "systems": len(pack["systems"])}))
    elif args.command == "corpus-packs":
        out = Path(__file__).parents[2] / "crates" / "gx_sim" / "fixtures" / "generated"
        out.mkdir(exist_ok=True)
        corpus = json.loads(AGREEMENT.read_text(encoding="utf-8"))
        grid = load_grid()
        for case in corpus["cases"]:
            system = case["system"]
            pack = flight_pack(corpus["seed"], parse_system_id(system["id"]), system["position_pc"], 15.0, grid)
            name = case["case"].replace(" ", "_") + ".json"
            (out / name).write_text(json.dumps(pack, separators=(",", ":"), allow_nan=False) + "\n", encoding="utf-8")
            print(out / name, len(pack["systems"]))
    else:
        corpus = agreement_corpus()
        AGREEMENT.write_text(json.dumps(corpus, allow_nan=False) + "\n", encoding="utf-8")
        print(AGREEMENT, [c["case"] for c in corpus["cases"]])


if __name__ == "__main__":
    main()
