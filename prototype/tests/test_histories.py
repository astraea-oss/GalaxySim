import unittest
from collections import defaultdict
from math import log

from prototype.galaxy_lab.histories import instabilities, system_log
from prototype.galaxy_lab.model import neighbourhood
from prototype.galaxy_lab.outer import system_bodies
from prototype.galaxy_lab.rogues import (ROGUE_MASS_EARTH, SUMI, internal_temperature, neighbourhood_rogues,
                                         rogues_per_star)
from prototype.galaxy_lab.stellar import load_grid


class RogueTests(unittest.TestCase):
    def test_sumi_integrals(self):
        # Sumi et al. (2023) central law over 0.33–3330 M⊕: 21.04 objects and 74.3 M⊕ per reference object.
        self.assertAlmostEqual(rogues_per_star(unbound_only=False), 21.04, delta=0.02)
        a, m0, k = SUMI["normalisation"], SUMI["pivot_earth"], SUMI["slope"]
        low, high = ROGUE_MASS_EARTH
        mass = a * m0 ** k * (high ** (1 - k) - low ** (1 - k)) / ((1 - k) * log(10))
        self.assertAlmostEqual(mass, 74.3, delta=0.3)

    def test_internal_temperatures(self):
        self.assertAlmostEqual(internal_temperature(1.0, 4.5), 35.5, delta=0.5)
        self.assertAlmostEqual(internal_temperature(317.83, 4.5), 107.0, delta=0.5)

    def test_rogues_are_stable_across_queries(self):
        small = {r.id: r for r in neighbourhood_rogues(42, 5)}
        large = {r.id: r for r in neighbourhood_rogues(42, 8)}
        self.assertTrue(small)
        for key, rogue in small.items():
            self.assertEqual(large[key], rogue)


class HistoryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.grid = load_grid()
        grouped = defaultdict(list)
        for birth in neighbourhood(42, 14):
            grouped[birth.system_id].append(birth)
        cls.systems = [sorted(m, key=lambda b: b.component) for m in grouped.values()]
        cls.systems = [m for m in cls.systems if m[0].initial_mass >= 0.075]

    def test_events_happen_within_the_age_and_logs_are_ordered(self):
        seen = 0
        for members in self.systems[:600]:
            bodies = system_bodies(42, members, self.grid)
            for event in instabilities(42, members, bodies).values():
                self.assertLessEqual(event.time_myr, members[0].age_gyr * 1000)
                seen += 1
            stars = [self.grid.evolve(b) for b in members]
            log_ = system_log(42, members, stars, bodies)
            self.assertEqual(log_, sorted(log_, key=lambda item: item[0]))
        self.assertGreater(seen, 5)

    def test_hot_jupiters_are_mostly_lonely(self):
        hot = lonely = 0
        for members in self.systems:
            for entry in system_bodies(42, members, self.grid).values():
                giants = [p for p in entry.planets if p.population == "giant" and p.period_days < 10]
                if giants:
                    hot += 1
                    lonely += not any(p.period_days < 50 and p not in giants for p in entry.planets)
        if hot:
            self.assertGreaterEqual(lonely / hot, 0.8)


if __name__ == "__main__":
    unittest.main()
