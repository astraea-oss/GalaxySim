"""The real Solar System as an `orbits v1` record (integration I1).

Planets and dwarf planets use approximate J2000 heliocentric elements (JPL "Keplerian elements for
approximate positions", ecliptic and equinox of J2000; Ceres and Eris from their osculating elements).
Moons are the set the SM2 game shows. Most moon orbits are given relative to their planet's equator
(using the IAU pole of each planet) and converted to the ecliptic; the Moon, Nereid and Caliban use
ecliptic-like elements directly. Moon phases are spread deterministically rather than matched to a
date. Time t = 0 is J2000.

    python3 -m prototype.galaxy_lab.sol_system          # writes data/sol_orbits_v1.json
"""
import json
from math import asin, atan2, cos, pi, radians, sin, sqrt
from pathlib import Path

from .flight_export import AU, G, GM_SUN, M_SUN, SCHEMA
from .model import SUN

OUTPUT = Path(__file__).parent / "data" / "sol_orbits_v1.json"
OBLIQUITY = radians(23.43928)
KM = 1000.0

# name: a (au), e, i, mean longitude L, longitude of perihelion, longitude of node (deg); mass kg; mean radius km
PLANETS = {
    "Mercury": (0.38709927, 0.20563593, 7.00497902, 252.25032350, 77.45779628, 48.33076593, 3.3011e23, 2439.7),
    "Venus": (0.72333566, 0.00677672, 3.39467605, 181.97909950, 131.60246718, 76.67984255, 4.8675e24, 6051.8),
    "Earth": (1.00000261, 0.01671123, 0.0, 100.46457166, 102.93768193, 0.0, 5.97237e24, 6371.0),
    "Mars": (1.52371034, 0.09339410, 1.84969142, -4.55343205, -23.94362959, 49.55953891, 6.4171e23, 3389.5),
    "Jupiter": (5.20288700, 0.04838624, 1.30439695, 34.39644051, 14.72847983, 100.47390909, 1.8982e27, 69911.0),
    "Saturn": (9.53667594, 0.05386179, 2.48599187, 49.95424423, 92.59887831, 113.66242448, 5.6834e26, 58232.0),
    "Uranus": (19.18916464, 0.04725744, 0.77263783, 313.23810451, 170.95427630, 74.01692503, 8.6810e25, 25362.0),
    "Neptune": (30.06992276, 0.00859048, 1.77004347, -55.12002969, 44.96476227, 131.78422574, 1.02413e26, 24622.0),
}
# name: a (au), e, i, node, argument of perihelion, mean anomaly (deg); mass kg; radius km
DWARF_PLANETS = {
    "Ceres": (2.7675, 0.0758, 10.594, 80.305, 73.597, 6.0, 9.3835e20, 469.7),
    "Pluto": (39.48211675, 0.24882730, 17.14001206, 110.30393684, 224.06891629 - 110.30393684,
              238.92903833 - 224.06891629, 1.303e22, 1188.3),
    "Eris": (67.864, 0.4361, 44.040, 35.951, 151.639, 205.0, 1.6466e22, 1163.0),
}
# IAU north pole (right ascension, declination, deg, equatorial J2000). Uranus rotates retrograde about its
# IAU north pole, so its moons (which orbit with the rotation) are measured from the opposite pole.
POLES = {"Mars": (317.68143, 52.88650), "Jupiter": (268.056595, 64.495303), "Saturn": (40.589, 83.537),
         "Uranus": (257.311, -15.175), "Neptune": (299.36, 43.46)}
# planet: [(moon, a km, e, inclination deg, mean anomaly deg, mass kg, radius km)]; inclination relative
# to the planet's equator unless the moon is listed in ECLIPTIC_MOONS (then elements are ecliptic).
MOONS = {
    "Earth": [("Moon", 384_400.0, 0.0549, 5.145, 135.27, 7.342e22, 1737.4)],
    "Mars": [("Deimos", 23_463.0, 0.0003, 1.8, 219.0, 1.4762e15, 6.2)],
    "Jupiter": [("Io", 421_700.0, 0.0041, 0.04, 23.0, 8.9319e22, 1821.6),
                ("Europa", 671_100.0, 0.009, 0.47, 119.0, 4.7998e22, 1560.8),
                ("Ganymede", 1_070_400.0, 0.0013, 0.2, 211.0, 1.4819e23, 2634.1),
                ("Callisto", 1_882_700.0, 0.0074, 0.2, 309.0, 1.0759e23, 2410.3)],
    "Saturn": [("Pan", 133_584.0, 0.0, 0.0, 19.0, 4.95e15, 14.0),
               ("Mimas", 185_539.0, 0.0196, 1.6, 77.0, 3.7493e19, 198.2),
               ("Enceladus", 238_042.0, 0.0047, 0.0, 128.0, 1.0802e20, 252.1),
               ("Tethys", 294_672.0, 0.0001, 1.1, 181.0, 6.1745e20, 531.1),
               ("Dione", 377_415.0, 0.0022, 0.0, 234.0, 1.0955e21, 561.4),
               ("Rhea", 527_108.0, 0.001, 0.35, 287.0, 2.3065e21, 763.8),
               ("Titan", 1_221_870.0, 0.0288, 0.35, 335.0, 1.3452e23, 2574.7),
               ("Iapetus", 3_560_820.0, 0.0286, 15.5, 41.0, 1.8056e21, 734.5)],
    "Uranus": [("Puck", 86_004.0, 0.0001, 0.3, 25.0, 2.9e18, 81.0),
               ("Miranda", 129_390.0, 0.0013, 4.3, 93.0, 6.59e19, 235.8),
               ("Ariel", 191_020.0, 0.0012, 0.3, 149.0, 1.353e21, 578.9),
               ("Umbriel", 266_300.0, 0.0039, 0.1, 207.0, 1.172e21, 584.7),
               ("Titania", 435_910.0, 0.0011, 0.1, 269.0, 3.527e21, 788.4),
               ("Oberon", 583_520.0, 0.0014, 0.1, 331.0, 3.014e21, 761.4),
               ("Caliban", 7_231_000.0, 0.16, 140.9, 52.0, 7.4e17, 36.0)],
    "Neptune": [("Despina", 52_526.0, 0.0002, 0.2, 34.0, 2.1e18, 75.0),
                ("Galatea", 61_953.0, 0.0001, 0.1, 89.0, 2.12e18, 88.0),
                ("Larissa", 73_548.0, 0.0014, 0.2, 146.0, 4.2e18, 97.0),
                ("Proteus", 117_647.0, 0.0005, 0.1, 203.0, 4.4e19, 210.0),
                ("Triton", 354_759.0, 0.000016, 157.0, 261.0, 2.14e22, 1353.4),
                ("Nereid", 5_513_400.0, 0.7507, 7.2, 318.0, 3.1e19, 170.0)],
}
RETROGRADE_ROTATORS = {"Uranus"}
ECLIPTIC_MOONS = {"Moon": (125.08, 318.15), "Nereid": (0.0, 0.0), "Caliban": (0.0, 0.0)}  # node, peri (deg)


# What the bodies look like (the same "look" vocabulary as the region pack, plus real colours as "tint").
PLANET_LOOKS = {
    "Mercury": {"class": "airless rock", "tint": [0.55, 0.52, 0.50]},
    "Venus": {"class": "hothouse world", "tint": [0.93, 0.86, 0.66]},
    "Earth": {"class": "temperate world", "surface": "land and seas", "water": "liquid possible"},
    "Mars": {"class": "airless rock", "atmosphere": "thin", "tint": [0.77, 0.42, 0.25]},
    "Jupiter": {"class": "gas giant", "rings": "faint", "ring_outer_rp": 1.8, "tint": [0.84, 0.74, 0.60],
                "tint2": [0.62, 0.45, 0.33]},
    "Saturn": {"class": "gas giant", "rings": "bright", "ring_outer_rp": 2.27, "tint": [0.90, 0.82, 0.62],
               "tint2": [0.76, 0.66, 0.46]},
    "Uranus": {"class": "ice giant", "rings": "faint", "ring_outer_rp": 2.0, "tint": [0.66, 0.86, 0.90]},
    "Neptune": {"class": "ice giant", "rings": "faint", "ring_outer_rp": 2.5, "tint": [0.30, 0.46, 0.86]},
    "Ceres": {"class": "airless rock", "tint": [0.45, 0.44, 0.42]},
    "Pluto": {"class": "frozen world", "tint": [0.86, 0.76, 0.64]},
    "Eris": {"class": "frozen world", "tint": [0.92, 0.92, 0.90]},
}
MOON_TINTS = {"Moon": [0.62, 0.61, 0.59], "Io": [0.93, 0.83, 0.42], "Europa": [0.88, 0.84, 0.76],
              "Ganymede": [0.60, 0.57, 0.52], "Callisto": [0.42, 0.38, 0.33], "Titan": [0.86, 0.62, 0.30],
              "Enceladus": [0.96, 0.96, 0.98], "Triton": [0.85, 0.80, 0.78], "Deimos": [0.50, 0.45, 0.40],
              "Iapetus": [0.55, 0.50, 0.42]}
ROCKY_MOONS = {"Moon", "Io", "Deimos"}


def planet_look(name):
    look = {"surface": "", "climate": "", "atmosphere": "", "water": "", "rings": "none", "ring_outer_rp": None}
    look.update(PLANET_LOOKS[name])
    return look


def moon_look(name):
    look = {"composition": "rocky" if name in ROCKY_MOONS else "icy", "volcanic": name == "Io"}
    if name in MOON_TINTS:
        look["tint"] = MOON_TINTS[name]
    if name == "Titan":
        look["atmosphere"] = "substantial"
    return look


def _wrap(angle):
    return angle % (2 * pi)


def _vec(ra, dec):
    return (cos(dec) * cos(ra), cos(dec) * sin(ra), sin(dec))


def _ecliptic_pole(name):
    """The planet's north pole as an ecliptic unit vector."""
    ra, dec = (radians(v) for v in POLES[name])
    x, y, z = _vec(ra, dec)
    if name in RETROGRADE_ROTATORS:
        x, y, z = -x, -y, -z
    return (x, y * cos(OBLIQUITY) + z * sin(OBLIQUITY), -y * sin(OBLIQUITY) + z * cos(OBLIQUITY))


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _unit(v):
    n = sqrt(sum(c * c for c in v))
    return tuple(c / n for c in v)


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def equatorial_to_ecliptic(pole, i, node, peri):
    """Elements (i, node, peri) measured from a planet's equator -> ecliptic (i, node, peri)."""
    z = pole
    x = _unit(_cross((0.0, 0.0, 1.0), z))  # ascending node of the equator on the ecliptic
    y = _cross(z, x)

    def to_ecliptic(v):
        return tuple(v[0] * x[k] + v[1] * y[k] + v[2] * z[k] for k in range(3))

    # Orbit normal and periapsis direction in the equatorial frame.
    normal = (sin(i) * sin(node), -sin(i) * cos(node), cos(i))
    n_eq = (cos(node), sin(node), 0.0)
    m_eq = _cross(normal, n_eq)
    periapsis = tuple(cos(peri) * a + sin(peri) * b for a, b in zip(n_eq, m_eq))
    h, p = to_ecliptic(normal), to_ecliptic(periapsis)
    inclination = atan2(sqrt(h[0] ** 2 + h[1] ** 2), h[2])
    line = _cross((0.0, 0.0, 1.0), h)
    if sqrt(_dot(line, line)) < 1e-12:
        line = (1.0, 0.0, 0.0)
    line = _unit(line)
    ecl_node = atan2(line[1], line[0])
    other = _cross(h, line)
    ecl_peri = atan2(_dot(p, other), _dot(p, line))
    return inclination, _wrap(ecl_node), _wrap(ecl_peri)


def _elements(a_m, e, i, node, peri, m0, gm):
    return {"a_m": a_m, "e": e, "i": i, "node": _wrap(node), "peri": _wrap(peri), "m0": _wrap(m0),
            "period_s": 2 * pi * sqrt(a_m ** 3 / gm)}


def sol_record():
    planets, moons = [], []
    masses = {}
    for name, (a, e, i, mean_long, long_peri, node, mass, radius) in PLANETS.items():
        i, node, long_peri, mean_long = (radians(v) for v in (i, node, long_peri, mean_long))
        planets.append({"id": name, "name": name, "host": [0], "mass_kg": mass, "radius_m": radius * KM,
                        "elements": _elements(a * AU, e, i, node, long_peri - node, mean_long - long_peri,
                                              GM_SUN + G * mass), "look": planet_look(name)})
        masses[name] = mass
    for name, (a, e, i, node, peri, mean, mass, radius) in DWARF_PLANETS.items():
        planets.append({"id": name, "name": name, "class": "dwarf planet", "host": [0], "mass_kg": mass,
                        "radius_m": radius * KM,
                        "elements": _elements(a * AU, e, radians(i), radians(node), radians(peri), radians(mean),
                                              GM_SUN + G * mass), "look": planet_look(name)})
    for planet, entries in MOONS.items():
        for name, a_km, e, inc, mean, mass, radius in entries:
            if name in ECLIPTIC_MOONS:
                node, peri = (radians(v) for v in ECLIPTIC_MOONS[name])
                i = radians(inc)
            else:
                i, node, peri = equatorial_to_ecliptic(_ecliptic_pole(planet), radians(inc), 0.0, 0.0)
            moons.append({"id": name, "name": name, "planet": planet, "mass_kg": mass, "radius_m": radius * KM,
                          "elements": _elements(a_km * KM, e, i, node, peri, radians(mean),
                                                G * (masses[planet] + mass)), "look": moon_look(name)})
    return {"schema": SCHEMA, "id": "sol", "name": "Sol", "position_pc": list(SUN),
            "stars": [{"id": "A", "name": "Sun", "mass_kg": M_SUN, "radius_m": 696_340.0 * KM,
                       "look": {"kind": "G", "temperature_k": 5772.0, "luminosity_lsun": 1.0}}],
            "planets": planets, "moons": moons, "stability": "stable"}


def main():
    OUTPUT.write_text(json.dumps(sol_record(), indent=1, allow_nan=False) + "\n", encoding="utf-8")
    print(OUTPUT)


if __name__ == "__main__":
    main()
