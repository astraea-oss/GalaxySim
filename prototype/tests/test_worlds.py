import unittest
from collections import defaultdict
from math import pi, sqrt

from prototype.galaxy_lab.model import neighbourhood
from prototype.galaxy_lab.moons import migrate, system_worlds
from prototype.galaxy_lab.outer import system_bodies
from prototype.galaxy_lab.stellar import load_grid
from prototype.galaxy_lab.worlds import (EARTH_KG, EARTH_M, G, SHORELINE, YEAR_S, hz_limit, seager_radius,
                                         shoreline_probability, tidal_heat_flux, zeng_radius)


class WorldRelationTests(unittest.TestCase):
    def test_earth_fixture(self):
        self.assertAlmostEqual(EARTH_KG / (4 / 3 * pi * EARTH_M ** 3) / 1000, 5.51, places=2)
        self.assertAlmostEqual(G * EARTH_KG / EARTH_M ** 2, 9.82, places=2)
        self.assertAlmostEqual(sqrt(2 * G * EARTH_KG / EARTH_M) / 1000, 11.18, delta=0.01)
        self.assertAlmostEqual(zeng_radius(1.0, 0.33), 1.0, delta=0.01)
        self.assertAlmostEqual(seager_radius(1.0, "iron"), 0.79, delta=0.02)

    def test_shoreline_probability_width_is_in_dex(self):
        s50 = 10 ** SHORELINE["log_s0"]  # Earth's escape speed around a Sun-like star
        self.assertAlmostEqual(shoreline_probability(1.77 * s50, 11.18, 1.0), 0.27, delta=0.01)
        self.assertAlmostEqual(shoreline_probability(s50, 11.18, 1.0), 0.5, places=6)

    def test_solar_habitable_zone(self):
        self.assertAlmostEqual(1 / sqrt(hz_limit("runaway_greenhouse", 5780)), 0.950, delta=0.002)
        self.assertAlmostEqual(1 / sqrt(hz_limit("maximum_greenhouse", 5780)), 1.676, delta=0.002)

    def test_io_heat_flux(self):
        self.assertAlmostEqual(tidal_heat_flux(1.898e27, 1.8216e6, 4.217e8, 0.0041, 0.015), 2.2, delta=0.3)

    def test_moon_migrates_outward_from_a_fast_spinning_earth(self):
        corotation = (G * EARTH_KG * (5 * 3600) ** 2 / (4 * pi ** 2)) ** (1 / 3)
        distance = migrate(4 * EARTH_M, 0.0123 * EARTH_KG, EARTH_KG, EARTH_M, corotation, 4.5e9 * YEAR_S, 100.0, 0.3)
        self.assertTrue(40 < distance / EARTH_M < 80)


class WorldGenerationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.grid = load_grid()
        grouped = defaultdict(list)
        for birth in neighbourhood(42, 10):
            grouped[birth.system_id].append(birth)
        cls.systems = [sorted(m, key=lambda b: b.component) for m in grouped.values()
                       if min(b.initial_mass for b in m) >= 0.0 and sorted(m, key=lambda b: b.component)[0].initial_mass >= 0.075]

    def test_worlds_are_deterministic_and_leave_planets_unchanged(self):
        checked = 0
        for members in self.systems[:200]:
            stars = [self.grid.evolve(b) for b in members]
            bodies = system_bodies(42, members, self.grid)
            first = system_worlds(42, members, stars, bodies)
            self.assertEqual(repr(first), repr(system_worlds(42, members, stars, bodies)))
            for components, rows in first.items():
                self.assertEqual([p for p, _, _ in rows], bodies[components].planets)
                checked += len(rows)
        self.assertGreater(checked, 50)

    def test_moons_lie_inside_their_stability_limits(self):
        checked = 0
        for members in self.systems[:300]:
            stars = [self.grid.evolve(b) for b in members]
            for rows in system_worlds(42, members, stars, system_bodies(42, members, self.grid)).values():
                for planet, world, moons in rows:
                    for moon in moons.moons:
                        self.assertGreater(moon.distance_rp, 1.0)
                        self.assertLessEqual(moon.distance_rp, moons.stable_rp[1] * 1.9 + 1e-9)  # retrograde limit ≈ 1.9× prograde
                        checked += 1
        self.assertGreater(checked, 10)


if __name__ == "__main__":
    unittest.main()
