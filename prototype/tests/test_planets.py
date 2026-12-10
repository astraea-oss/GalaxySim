import unittest
from collections import defaultdict

from prototype.galaxy_lab.model import neighbourhood
from prototype.galaxy_lab.planet_benchmark import benchmark
from prototype.galaxy_lab.planets import (MIN_HILL_SPACING, MIN_PERIOD_RATIO, SAG13, SAG13_BREAK_EARTH,
                                          mean_radius, mutual_hill_spacing, planets_for_host, planets_for_system,
                                          stability_limits)
from prototype.galaxy_lab.stellar import load_grid


def systems(seed, radius):
    grouped = defaultdict(list)
    for birth in neighbourhood(seed, radius):
        grouped[birth.system_id].append(birth)
    return [sorted(members, key=lambda b: b.component) for members in grouped.values()]


class PlanetGenerationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.grid = load_grid()
        cls.systems = systems(42, 15)

    def test_sag13_uses_periods_in_years(self):
        # Kopparapu et al. (2018) Table 3: warm super-Earths (1.0–1.75 R⊕, 1.12–0.30 Earth flux,
        # L = 0.95 L☉, M = 0.965 M☉) have a baseline occurrence of 0.21.
        gamma, alpha, beta = SAG13[0]
        periods = [((0.95 / flux) ** 0.5) ** 1.5 / 0.965 ** 0.5 for flux in (1.12, 0.30)]
        radius_term = (1.75 ** alpha - 1.0) / alpha
        period_term = (periods[1] ** beta - periods[0] ** beta) / beta
        self.assertAlmostEqual(gamma * radius_term * period_term, 0.21, delta=0.02)
        self.assertEqual(SAG13_BREAK_EARTH, 3.4)

    def test_chen_kipping_puts_30_earth_masses_near_6_earth_radii(self):
        self.assertAlmostEqual(mean_radius(30.0), 6.0, delta=0.15)

    def test_planets_are_deterministic_and_seeded(self):
        members = next(m for m in self.systems if len(m) == 1 and m[0].initial_mass > 0.5)
        star = self.grid.evolve(members[0])
        first = planets_for_host(42, members[0], members, star, self.grid)
        self.assertEqual(first, planets_for_host(42, members[0], members, star, self.grid))
        changed = [planets_for_host(seed, members[0], members, star, self.grid) for seed in range(43, 53)]
        self.assertTrue(any(planets != first for planets in changed))

    def test_planets_never_change_the_stars(self):
        before = list(neighbourhood(42, 8))
        grouped = defaultdict(list)
        for birth in before:
            grouped[birth.system_id].append(birth)
        for members in grouped.values():
            planets_for_system(42, members, self.grid)
        self.assertEqual(before, list(neighbourhood(42, 8)))

    def test_orbits_respect_spacing_and_binary_stability(self):
        checked = 0
        for members in self.systems:
            limits = stability_limits(members)
            for birth in members:
                star = self.grid.evolve(birth)
                planets = planets_for_host(42, birth, members, star, self.grid)
                if star.kind not in ("Evolved", "White dwarf"):
                    for planet in planets:
                        self.assertLessEqual(planet.semimajor_au * (1 + planet.eccentricity),
                                             limits[birth.component][0] + 1e-9)
                small = [p for p in planets if p.population == "small"]
                for inner, outer in zip(small, small[1:]):
                    checked += 1
                    self.assertGreaterEqual(outer.period_days / inner.period_days, MIN_PERIOD_RATIO - 1e-9)
                    if star.kind not in ("Evolved", "White dwarf"):
                        spacing = mutual_hill_spacing((inner.mass_earth, inner.semimajor_au),
                                                      (outer.mass_earth, outer.semimajor_au),
                                                      birth.initial_mass * 332946.0)
                        self.assertGreaterEqual(spacing, MIN_HILL_SPACING - 1e-9)
        self.assertGreater(checked, 100)

    def test_brown_dwarfs_and_compact_remnants_have_no_planets(self):
        for members in self.systems:
            for birth in members:
                star = self.grid.evolve(birth)
                if star.kind in ("Brown dwarf", "Neutron star", "Black hole"):
                    self.assertEqual(planets_for_host(42, birth, members, star, self.grid), [])


class PlanetSurveyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.checks = {check["key"]: check for check in benchmark()["checks"]}

    def test_calibrated_and_held_out_rates_match_surveys(self):
        for key in ("hot_jupiters", "giants_2_8", "giant_metallicity_slope", "radius_valley",
                    "m_dwarf_habitable", "outer_larger", "period_ratio_floor", "stability_violations"):
            with self.subTest(key):
                self.assertTrue(self.checks[key]["inside"], self.checks[key])

    def test_known_gaps_stay_close(self):
        # Open items recorded in the spec; these guard against them getting worse.
        self.assertGreater(self.checks["small_per_m_dwarf"]["value"], 2.0)
        self.assertGreater(self.checks["hill_median"]["value"], 13.0)
        self.assertGreater(self.checks["binary_suppression"]["value"], 0.15)
        # With M sin i projection the 8–32 au band sits just under Fulton's lower bound (6.5).
        self.assertGreater(self.checks["giants_8_32"]["value"], 5.5)


if __name__ == "__main__":
    unittest.main()
