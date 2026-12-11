"""Phase 4e: one generated system as a record for the map and the postcards, and a region planet survey.

`system_record` is the only place a system card is built: postcards.py and the Godot map both use it,
so they cannot disagree. Orbit orientations and positions along orbits come from a separate display
stream and are visual only. See specs/phase-4e-system-view.md.

    python3 -m prototype.galaxy_lab.system_view record --seed 42 --system-id 510:0:1:0:131 --pc X Y Z
    python3 -m prototype.galaxy_lab.system_view survey --seed 42 --centre X Y --height Z --radius 10
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import blake2b
from heapq import heappush, heapreplace
import json
from math import degrees, dist, floor, hypot, isfinite, pi, radians, sqrt
from string import ascii_lowercase
from struct import pack

from .belts import describe_belt, mass_label, snow_line_au
from .histories import HISTORY_MODEL_VERSION, instabilities, system_log
from .inspection import star_record
from .model import CELL_PC, MODEL_VERSION, SUN, neighbourhood
from .moons import MOON_MODEL_VERSION, system_worlds
from .morphology import disc_structure
from .outer import OUTER_MODEL_VERSION, dynamical_hosts, system_bodies
from .planets import EARTH_PER_JUPITER, PLANET_MODEL_VERSION
from .rogues import ROGUE_MODEL_VERSION, neighbourhood_rogues
from .stellar import load_grid
from .worlds import WORLD_MODEL_VERSION, host_for, hz_limit

SYSTEM_VIEW_VERSION = 2
ORBIT_STREAM = b"orbits v1"  # canonical orbit orientation and phase at epoch t = 0 (map and flight)
LOOKUP_RADIUS_PC = 0.01
MARKER_LIMIT = 400
LETTERS = "ABC"
HZ_EDGES = ("recent_venus", "runaway_greenhouse", "maximum_greenhouse", "early_mars")
STAR_NAMES = {"O": "O star", "B": "B star", "A": "A star", "F": "F star", "G": "G star", "K": "K dwarf",
              "M": "M dwarf", "L": "ultracool dwarf", "Pre-main sequence": "young star", "Evolved": "giant star",
              "White dwarf": "white dwarf", "Brown dwarf": "brown dwarf", "Neutron star": "neutron star",
              "Black hole": "black hole", "Wolf–Rayet": "Wolf–Rayet star"}


def versions():
    return {"model": MODEL_VERSION, "planets": PLANET_MODEL_VERSION, "outer": OUTER_MODEL_VERSION,
            "worlds": WORLD_MODEL_VERSION, "moons": MOON_MODEL_VERSION, "histories": HISTORY_MODEL_VERSION,
            "rogues": ROGUE_MODEL_VERSION, "system_view": SYSTEM_VIEW_VERSION}


# --- Names ---------------------------------------------------------------------------------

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
    """Postcard wording: '' for a single star, 'star 2', or 'around stars 1 and 2'."""
    if len(components) == 1:
        return f"star {components[0] + 1}" if len(stars) > 1 else ""
    return "around stars " + " and ".join(str(c + 1) for c in components)


def host_letters(components, size):
    return "" if size == 1 else "".join(LETTERS[c] for c in components)


def host_label(components, size):
    if size == 1:
        return "Star"
    if len(components) == 1:
        return f"Star {LETTERS[components[0]]}"
    return "Stars " + _join([LETTERS[c] for c in components])


def designation(letters, index):
    """Game designation, assigned outward from the host: b, c, d … (A b, AB c in multiple systems)."""
    suffix = ascii_lowercase[index + 1] if index < 25 else str(index + 1)
    return f"{letters} {suffix}" if letters else suffix


# --- Lookup --------------------------------------------------------------------------------

def parse_system_id(text):
    """System ID from a marker ID: a companion's ID appends its component to the five-part system ID."""
    parts = [int(part) for part in str(text).split(":")]
    if len(parts) not in (5, 6):
        raise ValueError(f"not a star or system ID: {text}")
    return tuple(parts[:5])


def find_members(seed, system_id, pc):
    """Every member of a system, regenerated around its catalogue position and sorted by component."""
    members = sorted((birth for birth in neighbourhood(seed, LOOKUP_RADIUS_PC, tuple(pc))
                      if birth.system_id == tuple(system_id)), key=lambda birth: birth.component)
    if not members:
        raise LookupError(f"no system {':'.join(map(str, system_id))} near {pc}")
    if [b.component for b in members] != list(range(members[0].system_size)):
        raise LookupError(f"system {':'.join(map(str, system_id))} is incomplete")
    return members


def orbit_fraction(seed, key, purpose):
    """Uniform [0, 1) draw of the canonical orbits v1 stream: the first 53 bits of BLAKE2b(seed, (key, purpose))."""
    digest = blake2b(pack(">Q", seed % 2**64) + repr((key, purpose)).encode(), person=ORBIT_STREAM, digest_size=16).digest()
    return (int.from_bytes(digest[:8], "big") >> 11) / 2.0 ** 53


def orbit_angle(seed, key, purpose):
    return 2 * pi * orbit_fraction(seed, key, purpose)


def _display(node, peri, m0):
    """Top-down map angles from canonical elements: longitude of periapsis and mean anomaly at epoch."""
    return {"periapse_deg": round(degrees(node + peri) % 360, 6), "mean_anomaly_deg": round(degrees(m0) % 360, 6)}


# --- Records -------------------------------------------------------------------------------

def _rounded(value, digits=6):
    return None if value is None else float(f"{value:.{digits}g}")


def habitable_zone_au(host):
    """Circular-orbit radii of the four Kopparapu (2014) edges for a world-generator host, or None."""
    if not host.luminosity or host.temperature is None:
        return None
    radii = [sqrt(host.luminosity / hz_limit(edge, host.temperature)) for edge in HZ_EDGES]
    return {"optimistic_inner": radii[0], "conservative_inner": radii[1],
            "conservative_outer": radii[2], "optimistic_outer": radii[3]}


def _planet(seed, planet, world, moons, components, stars, letters, order, host_node, host_median):
    """Planet card plus canonical orbits v1 elements: one node per host, inclination as the offset from the
    host's median generated inclination, seeded periapse and mean anomaly. Moons orbit in the planet's
    orbital plane (zero obliquity); captured retrograde moons run backwards in it."""
    key = (tuple(planet.host_id), planet.index)
    offset = planet.inclination_deg - host_median
    node = host_node + (pi if offset < 0 else 0.0)
    inclination = radians(abs(offset))
    peri, m0 = orbit_angle(seed, key, "peri"), orbit_angle(seed, key, "m0")
    moon_rows = []
    for k, m in enumerate(moons.moons):
        moon_key = (key, "moon", k)
        retrograde = m.origin == "captured retrograde"
        moon_rows.append({"index": k, "origin": m.origin, "mass_earth": m.mass_earth, "radius_earth": m.radius_earth,
                          "distance_rp": m.distance_rp, "period_hours": m.period_hours, "eccentricity": m.eccentricity,
                          "composition": m.composition, "volcanic": m.tidal_heat_w_m2 > 1.0, "locked": m.locked,
                          "orbit": {"i": inclination + (pi if retrograde else 0.0), "node": node,
                                    "peri": orbit_angle(seed, moon_key, "peri"), "m0": orbit_angle(seed, moon_key, "m0")}})
    return {
        "host": list(components), "host_name": host_name(components, stars),
        "designation": designation(letters, order), "description": world.label,
        "population": planet.population, "semimajor_au": planet.semimajor_au, "period_days": planet.period_days,
        "mass_earth": planet.mass_earth, "radius_earth": planet.radius_earth,
        "mass_jupiter": planet.mass_earth / EARTH_PER_JUPITER, "eccentricity": planet.eccentricity,
        "inclination_to_view_deg": planet.inclination_deg,
        "equilibrium_k": world.equilibrium_k, "surface_k": world.surface_temperature_k,
        "atmosphere": world.atmosphere, "surface": world.surface, "water": world.water, "climate": world.climate,
        "spin": world.spin, "day_hours": world.day_hours, "bulk": world.bulk,
        "composition_status": world.composition_status,
        "density_g_cm3": world.density_g_cm3, "gravity_m_s2": world.gravity_m_s2, "flux_earth": world.flux_earth,
        "habitable_zone": world.habitable_zone,
        "in_habitable_zone": world.habitable_zone == "conservative" and planet.population != "giant",
        "potentially_habitable": world.potentially_habitable,
        "moons": moon_rows,
        "rings": moons.rings, "ring_outer_rp": moons.ring_outer_rp, "irregular_moons": moons.irregular_moons,
        "index": planet.index, "host_id": list(planet.host_id),
        "orbit": {"i": inclination, "node": node, "peri": peri, "m0": m0},
        "display": _display(node, peri, m0),
    }


def _belt(belt, components, stars):
    return {"host": list(components), "host_name": host_name(components, stars), "description": describe_belt(belt),
            "kind": belt.kind, "inner_au": belt.inner_au, "outer_au": belt.outer_au, "mass_earth": belt.mass_earth,
            "mass_label": mass_label(belt.mass_earth), "composition": belt.composition,
            "temperature_k": belt.temperature_k, "game_belt": belt.is_game_belt,
            "largest_body_km": belt.largest_body_km, "large_bodies": belt.large_bodies,
            "dwarf_planets": belt.has_dwarf_planets}


def system_record(seed, members, grid):
    """Everything the map and the postcards show for one system (members sorted by component)."""
    members = sorted(members, key=lambda birth: birth.component)
    size = len(members)
    stars = [grid.evolve(birth) for birth in members]
    bodies = system_bodies(seed, members, grid)
    worlds = system_worlds(seed, members, stars, bodies)
    planets, belts, labels, hosts = [], [], [], []
    limits = {host.components: host.allowed for host in dynamical_hosts(members)}
    for components, entry in bodies.items():
        letters = host_letters(components, size)
        rows = sorted(worlds.get(components, []), key=lambda row: row[0].semimajor_au)
        if rows:
            tilts = sorted(row[0].inclination_deg for row in rows)
            middle = len(tilts) // 2
            host_median = tilts[middle] if len(tilts) % 2 else 0.5 * (tilts[middle - 1] + tilts[middle])
            host_node = orbit_angle(seed, tuple(rows[0][0].host_id), "node")
        for order, (planet, world, moons) in enumerate(rows):
            labels.append(world.label)
            planets.append(_planet(seed, planet, world, moons, components, stars, letters, order, host_node, host_median))
        for belt in entry.belts:
            labels.append(describe_belt(belt))
            belts.append(_belt(belt, components, stars))
        host = host_for(components, members, stars)
        floor_au, ceiling_au = limits[components]
        hosts.append({
            "components": list(components), "letters": letters, "label": host_label(components, size),
            "planets": len(rows), "belts": len(entry.belts),
            "luminosity": host.luminosity, "temperature": host.temperature, "flags": list(host.flags),
            "habitable_zone_au": habitable_zone_au(host),
            "snow_line_au": host.snow_line_au,  # formation snow line, birth frame
            "placement_limits_au": [floor_au, ceiling_au if isfinite(ceiling_au) else None],  # birth frame
            "widening": host.widening})
    planets.sort(key=lambda p: (p["host"], p["semimajor_au"]))
    star_rows = []
    for birth, star in zip(members, stars):
        orbit = None
        if birth.orbit is not None:
            key = (tuple(birth.system_id), "star", birth.component)
            peri, m0 = orbit_angle(seed, key, "peri"), orbit_angle(seed, key, "m0")
            orbit = {"host": list(birth.orbit.host), "semimajor_au": birth.orbit.semimajor_au,
                     "eccentricity": birth.orbit.eccentricity, "period_days": birth.orbit.period_days,
                     "elements": {"i": 0.0, "node": 0.0, "peri": peri, "m0": m0},  # coplanar stellar hierarchy
                     "display": _display(0.0, peri, m0)}
        star_rows.append({
            "component": birth.component, "letter": LETTERS[birth.component], "id": ":".join(map(str, birth.id)),
            "kind": star.kind, "name": STAR_NAMES.get(star.kind, star.kind),
            "birth_mass": birth.initial_mass, "mass": star.mass, "temperature": star.temperature,
            "luminosity": star.luminosity, "radius_rsun": star.radius,
            "separation_au": birth.orbit.semimajor_au if birth.orbit else None, "orbit": orbit})
    lead = members[0]
    return {
        "id": ":".join(map(str, lead.system_id)), "pc": list(lead.position_pc),
        "distance_pc": dist(lead.position_pc, SUN), "age_gyr": lead.age_gyr, "feh": lead.feh,
        "snow_line_au": snow_line_au(lead.initial_mass),
        "stars": star_rows, "hosts": hosts, "planets": planets, "belts": belts,
        "history": [{"myr": t, "text": text} for t, text in system_log(seed, members, stars, bodies, worlds)],
        "instabilities": [{"host": list(event.host), "time_myr": event.time_myr, "trigger": event.trigger,
                           "ejected_mass_earth": event.ejected_mass_earth}
                          for event in instabilities(seed, members, bodies).values()],
        "summary": summary(stars, labels),
    }


def interest_table():
    """The Phase 5a reference table, or None with the reason when it is missing or stale."""
    from .interest import StaleTable, load_table
    try:
        return load_table(), None
    except (OSError, ValueError, StaleTable) as error:
        return None, str(error)


def interest_of(record, table, problem=None):
    from .interest import rarity_text, score
    if table is None:
        return {"error": problem or "no interest reference"}
    result = score(record, table)
    result["rarity"] = rarity_text(result)
    return result


def open_system(seed, system_id, pc, grid=None):
    record = system_record(seed, find_members(seed, system_id, pc), grid or load_grid())
    table, problem = interest_table()
    return {"versions": versions(), "seed": str(seed), **record, "interest": interest_of(record, table, problem)}


# --- Region survey ------------------------------------------------------------------------

def rogue_record(rogue):
    return {"id": ":".join(map(str, rogue.id)), "kind": "Rogue planet", "rogue": True, "label": rogue.label,
            "pc": [round(value, 6) for value in rogue.position_pc], "mass_earth": rogue.mass_earth,
            "radius_earth": rogue.radius_earth, "temperature_k": rogue.temperature_k,
            "age_gyr": rogue.age_gyr, "feh": rogue.feh}


def _keep_nearest(heap, distance, key, item, limit=MARKER_LIMIT):
    entry = (-distance, tuple(-ord(c) for c in key), item)  # max-heap on distance, stable tie-break on ID
    if len(heap) < limit:
        heappush(heap, entry)
    elif entry > heap[0]:
        heapreplace(heap, entry)


def region_survey(seed, centre, radius, grid=None):
    """Planet statistics and interest for every system in a sphere, plus its rogue planets.

    Every system gets its full record (moons, rings and instabilities included), so the survey scores
    exactly what the system view shows.
    """
    grid = grid or load_grid()
    table, problem = interest_table()
    systems = defaultdict(list)
    for birth in neighbourhood(seed, radius, centre):
        systems[birth.system_id].append(birth)
    by_system, nearest, notable = {}, [], []
    totals = Counter()
    for system_id in sorted(systems):
        members = sorted(systems[system_id], key=lambda birth: birth.component)
        record = system_record(seed, members, grid)
        key = record["id"]
        planets, belts = record["planets"], record["belts"]
        hz_worlds = sum(p["in_habitable_zone"] for p in planets)
        interest = interest_of(record, table, problem)
        level = interest.get("interest", 0.0)
        reason = interest["reasons"][0]["label"] if interest.get("reasons") else ""
        by_system[key] = [len(planets), len(belts), int(hz_worlds > 0), record["summary"], level,
                          interest.get("tier", ""), reason]
        totals["systems"] += 1
        totals["planets"] += len(planets)
        totals["with_planets"] += bool(planets)
        totals["with_belts"] += bool(belts)
        totals["with_game_belts"] += any(b["game_belt"] for b in belts)
        totals["with_hz_world"] += hz_worlds > 0
        totals["with_potentially_habitable"] += any(p["potentially_habitable"] for p in planets)
        totals["notable"] += level >= 2
        totals["remarkable"] += level >= 3
        lead = members[0]
        marker = star_record(lead, grid.evolve(lead))
        marker.update(system_id=key, planets=len(planets), belts=len(belts), hz_worlds=hz_worlds,
                      summary=record["summary"], system_size=len(members), interest=level,
                      tier=interest.get("tier", ""), rarity=interest.get("rarity", ""),
                      reasons=[f"{r['label']} · {r['frequency']}" for r in interest.get("reasons", [])])
        if planets:
            _keep_nearest(nearest, dist(lead.position_pc, centre), key, marker)
        if level >= 2:
            notable.append((-level, key, marker))
    rogues, rogue_count, rogue_mass = [], 0, Counter()
    for rogue in neighbourhood_rogues(seed, radius, centre):
        rogue_count += 1
        rogue_mass[rogue.label] += 1
        record = rogue_record(rogue)
        _keep_nearest(rogues, dist(rogue.position_pc, centre), record["id"], record)
    return {"versions": versions(), "seed": str(seed), "centre_pc": list(centre), "radius_pc": radius,
            "marker_limit": MARKER_LIMIT, "totals": dict(totals), "by_system": by_system,
            "interest_problem": problem,
            "planetary_systems": [item for *_, item in sorted(nearest, reverse=True)],
            "notable_systems": [marker for *_, marker in sorted(notable)[:MARKER_LIMIT]],
            "rogue_count": rogue_count, "rogue_kinds": dict(rogue_mass),
            "rogues": [item for *_, item in sorted(rogues, reverse=True)]}


def main():
    parser = ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    record = commands.add_parser("record", help="one system's full record")
    record.add_argument("--seed", type=int, default=42)
    record.add_argument("--system-id", required=True, help="star or system ID, e.g. 510:0:1:0:131")
    record.add_argument("--pc", nargs=3, type=float, required=True, help="the star's catalogue position in pc")
    survey = commands.add_parser("survey", help="planet statistics and rogues in a sphere")
    survey.add_argument("--seed", type=int, default=42)
    survey.add_argument("--centre", nargs=2, type=float, required=True)
    survey.add_argument("--height", type=float)
    survey.add_argument("--radius", type=float, default=10)
    args = parser.parse_args()
    if not 0 <= args.seed < 2**64:
        parser.error("seed must be an unsigned 64-bit integer")
    if args.command == "record":
        if not all(isfinite(value) for value in args.pc):
            parser.error("position must be finite")
        try:
            result = open_system(args.seed, parse_system_id(args.system_id), args.pc)
        except (LookupError, ValueError) as error:
            result = {"error": str(error)}
    else:
        x, y = args.centre
        if not all(isfinite(value) for value in (x, y)) or hypot(x, y) > 22000:
            parser.error("coordinates must be within the map boundary")
        if not 0 < args.radius <= 20:
            parser.error("radius must be in (0, 20] pc")
        height = args.height
        if height is None:
            _, height = disc_structure(floor(x / CELL_PC), floor(y / CELL_PC), CELL_PC, SUN[0])
        result = region_survey(args.seed, (x, y, height), args.radius)
    print(json.dumps(result, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
