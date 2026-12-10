import math
import unittest
from bisect import bisect_right
from collections import Counter, defaultdict
from hashlib import blake2b
from struct import pack

from prototype.galaxy_lab.clusters import groups_in_sphere, member_births
from prototype.galaxy_lab.model import SUN, initial_mass, neighbourhood
from prototype.galaxy_lab.multiplicity import (MULTIPLICITY_EDGES, expected_systems_per_object, multiplicity,
                                               primary_probability, system_plan, triple_is_stable)
from prototype.galaxy_lab.systems_benchmark import benchmark


class SystemAssemblyTests(unittest.TestCase):
    def test_regrouping_preserves_the_individual_mass_distribution(self):
        edges = (0.01, 0.025, 0.075, 0.15, 0.3, 0.6, 1.05, 2.0, 120.0)
        before, after = Counter(), Counter()
        draws = 200_000
        for index in range(draws):
            key = blake2b(pack(">Q", index), digest_size=16).digest()
            mass = initial_mass(int.from_bytes(blake2b(key, digest_size=8).digest(), "big") * 2.0**-64)
            before[bisect_right(edges, mass) - 1] += 1
            plan = system_plan(mass, key, index)
            for component in () if plan is None else plan.masses:
                after[bisect_right(edges, component) - 1] += 1
        for band in range(len(edges) - 1):
            with self.subTest(band=edges[band:band + 2]):
                tolerance = 4 * math.sqrt(before[band]) + 0.01 * before[band]
                self.assertAlmostEqual(after[band], before[band], delta=tolerance)
        self.assertAlmostEqual(sum(after.values()) / draws, 1, delta=0.01)

    def test_keep_probability_is_a_probability_and_systems_are_fewer_than_objects(self):
        for mass in (0.011, 0.05, 0.1, 0.3, 1.0, 3.0, 20.0, 119.0):
            self.assertTrue(0 < primary_probability(mass) <= 1, mass)
        self.assertLess(expected_systems_per_object(), 0.8)
        for lower, upper in zip(MULTIPLICITY_EDGES, MULTIPLICITY_EDGES[1:]):
            multiple, higher = multiplicity(math.sqrt(lower * upper))
            self.assertLessEqual(higher, multiple)

    def test_companions_are_coeval_colocated_and_lighter(self):
        systems = defaultdict(list)
        births = list(neighbourhood(42, 15))
        self.assertEqual(len({birth.id for birth in births}), len(births))
        for birth in births:
            systems[birth.system_id].append(birth)
        sizes = Counter(len(members) for members in systems.values())
        self.assertTrue(sizes[2] and sizes[3])
        for members in systems.values():
            primary = members[0]
            self.assertEqual(primary.component, 0)
            self.assertEqual([m.component for m in members], list(range(len(members))))
            for member in members:
                self.assertEqual(member.system_size, len(members))
                self.assertEqual((member.position_pc, member.age_gyr, member.feh, member.population),
                                 (primary.position_pc, primary.age_gyr, primary.feh, primary.population))
                self.assertLessEqual(member.initial_mass, primary.initial_mass)
            if len(members) > 1:
                self.assertEqual(members[1].orbit.host, (0,))
            if len(members) == 3:
                self.assertEqual(members[2].orbit.host, (0, 1))
                self.assertGreater(members[2].orbit.semimajor_au, members[1].orbit.semimajor_au)

    def test_cropping_never_splits_a_system(self):
        inner = tuple(neighbourhood(42, 8))
        outer = tuple(item for item in neighbourhood(42, 16) if math.dist(item.position_pc, SUN) <= 8)
        self.assertEqual(inner, outer)

    def test_young_group_members_form_coeval_systems_and_respect_the_mass_floor(self):
        group = next(groups_in_sphere(42, SUN, 400))
        members = list(member_births(group))
        self.assertTrue(any(member.component for member in members))
        self.assertEqual({member.age_gyr for member in members}, {group.age_gyr})
        heavy = list(member_births(group, minimum_mass=1.0))
        self.assertTrue(all(member.initial_mass >= 1.0 for member in heavy))

    def test_triples_pass_the_stability_limit(self):
        checked = 0
        for index in range(20_000):
            key = blake2b(pack(">Q", index), person=b"triples", digest_size=16).digest()
            plan = system_plan(0.9, key, index)
            if plan is not None and plan.size == 3:
                checked += 1
                self.assertTrue(triple_is_stable(plan))
        self.assertGreater(checked, 500)


class CensusComparisonTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = benchmark()

    def test_objects_per_stellar_system_match_the_20pc_census(self):
        totals = self.result["totals"]
        self.assertAlmostEqual(totals["model_components_per_stellar_system"]
                               / totals["census_components_per_stellar_system"], 1, delta=0.05)

    def test_calibrated_multiplicity_falls_within_the_seed_range(self):
        for row in self.result["bins"]:
            if not row["calibrated_to_census"]:
                continue
            with self.subTest(primary_mass=row["primary_mass"]):
                low, high = row["model"]["multiple_range"]
                self.assertLessEqual(low, row["census"]["multiple"])
                self.assertGreaterEqual(high, row["census"]["multiple"])

    def test_inner_orbit_sizes_follow_the_published_peaks(self):
        for row in self.result["orbits"]:
            with self.subTest(row["label"]):
                self.assertLess(abs(math.log10(row["median_au"] / row["published_peak_au"])), 0.3)
        self.assertEqual(self.result["triples"]["unstable"], 0)


if __name__ == "__main__":
    unittest.main()
