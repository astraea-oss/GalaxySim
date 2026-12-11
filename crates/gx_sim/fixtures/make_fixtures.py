"""Hand-written flight fixtures (Phase 6.1). Run from the repository root to regenerate:

    python3 crates/gx_sim/fixtures/make_fixtures.py
"""
import json
from math import pi, sqrt
from pathlib import Path

G = 6.67430e-11
GM_SUN = 1.3271244e20
M_SUN = GM_SUN / G
AU = 149_597_870_700.0
DAY = 86_400.0
YEAR = 365.25 * DAY
R_SUN = 6.957e8
PC = AU * 648_000 / pi
LY = 299_792_458.0 * YEAR
HERE = Path(__file__).parent
SOL_PC = [8178.0, 0.0, 20.0]


def elements(a, e=0.0, i=0.0, node=0.0, peri=0.0, m0=0.0, period=None, gm=None):
    period = period or 2 * pi * sqrt(a ** 3 / gm)
    return {"a_m": a, "e": e, "i": i, "node": node, "peri": peri, "m0": m0, "period_s": period}


def offset_pc(ly, direction):
    return [SOL_PC[k] + ly * LY / PC * direction[k] for k in range(3)]


def neighbour():
    """A red dwarf 4.24 light years away with one close planet."""
    mass = 0.122 * M_SUN
    return {"schema": "orbits v1", "id": "fixture:red-dwarf", "name": "Red dwarf", "position_pc": offset_pc(4.24, [0.6, 0.8, 0.0]),
            "stars": [{"id": "A", "name": "Red dwarf", "mass_kg": mass, "radius_m": 0.154 * R_SUN}],
            "planets": [{"id": "b", "name": "Red dwarf b", "host": [0], "mass_kg": 1.07 * 5.972e24, "radius_m": 1.1 * 6.371e6,
                         "elements": elements(0.0485 * AU, 0.02, 0.0, 0.0, 0.3, 1.0, period=11.186 * DAY)}]}


def sol_like():
    earth = elements(AU, 0.0167, 0.0, 0.0, 1.796, 0.0, period=YEAR)
    jupiter = elements(5.2 * AU, 0.0489, 0.0228, 1.753, 4.78, 2.0, period=11.862 * YEAR)
    moon = elements(384_400e3, 0.0549, 0.0898, 0.0, 0.0, 1.0, period=27.321661 * DAY)
    return {"schema": "orbits v1", "id": "fixture:sol-like", "name": "Sun-like star", "position_pc": SOL_PC,
            "stars": [{"id": "A", "name": "Sun-like star", "mass_kg": M_SUN, "radius_m": R_SUN}],
            "planets": [{"id": "b", "name": "Earth-like planet", "host": [0], "mass_kg": 5.972e24, "radius_m": 6.371e6, "elements": earth},
                        {"id": "c", "name": "Jupiter-like planet", "host": [0], "mass_kg": 1.898e27, "radius_m": 6.9911e7, "elements": jupiter}],
            "moons": [{"id": "b I", "name": "Moon", "planet": "b", "mass_kg": 7.342e22, "radius_m": 1.7374e6, "elements": moon}]}


def binary():
    a = AU
    period = 2 * pi * sqrt(a ** 3 / (2 * GM_SUN))
    return {"schema": "orbits v1", "id": "fixture:binary", "name": "Equal binary", "position_pc": SOL_PC,
            "stars": [{"id": "A", "name": "Star A", "mass_kg": M_SUN, "radius_m": R_SUN},
                      {"id": "B", "name": "Star B", "mass_kg": M_SUN, "radius_m": R_SUN,
                       "elements": elements(a, period=period)}]}


def main():
    packs = {"sol_pack.json": {"schema": "flight pack v1", "seed": 42, "start": "fixture:sol-like", "systems": [sol_like(), neighbour()]},
             "binary_pack.json": {"schema": "flight pack v1", "seed": 42, "start": "fixture:binary", "systems": [binary(), neighbour()]}}
    for name, pack in packs.items():
        (HERE / name).write_text(json.dumps(pack, indent=1) + "\n", encoding="utf-8")
        print(HERE / name)


if __name__ == "__main__":
    main()
