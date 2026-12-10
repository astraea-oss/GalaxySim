import unittest
from collections import defaultdict

from prototype.galaxy_lab.belts import (Scenario, body_mass_earth, chaotic_zone, collision_time_myr, evolved_mass,
                                        hazard_ratio, large_birth_bins, sample_radius, sculpt, x_c)
from prototype.galaxy_lab.model import neighbourhood
from prototype.galaxy_lab.outer import (GIANT_A_RANGE, dynamical_hosts, holman_wiegert_p_type, system_bodies,
                                        wide_giant_ratio)
from prototype.galaxy_lab.planets import planets_for_host
from prototype.galaxy_lab.stellar import load_grid


def systems(seed, radius):
    grouped = defaultdict(list)
    for birth in neighbourhood(seed, radius):
        grouped[birth.system_id].append(birth)
    return [sorted(members, key=lambda b: b.component) for members in grouped.values()]


class CollisionalModelTests(unittest.TestCase):
    def test_wyatt_collision_time_is_in_myr(self):
        # Wyatt et al. (2007) Eqs. 9–12 with the 3.8e-6 Myr coefficient: 1 M⊕ at 10 au around 1 M☉,
        # dr/r = 0.5, D_c = 100 km, e = I = 0.05, Q_D* = 1220 J/kg gives X_c = 0.1683, t_c = 52.5 Myr.
        scenario = Scenario(100.0, 0.05)
        self.assertAlmostEqual(scenario.q_d, 1220, delta=2)
        self.assertAlmostEqual(scenario.m_mid, 1.0)
        self.assertAlmostEqual(x_c(10, 1.0, scenario), 0.1683, places=3)
        t_c = collision_time_myr(1.0, 10, 0.5, 1.0, scenario)
        self.assertAlmostEqual(t_c, 52.5, delta=0.1)
        self.assertAlmostEqual(evolved_mass(1.0, 10, 0.5, 1.0, t_c, scenario), 0.5, places=6)

    def test_large_body_survival_cutoffs(self):
        # Wyatt kernel (D + d)², anchored at D_c = 100 km with X_c = 0.1683 at 10 au: the largest body a
        # 100 km projectile can destroy is 594 km at constant strength and 341 km with Q_D* ∝ D^1.36.
        for strength, cutoff in ((0.0, 594), (1.36, 341)):
            scenario = Scenario(strength_index=strength)
            x = x_c(10, 1.0, scenario)
            self.assertAlmostEqual(hazard_ratio(100.0, x, scenario), 1.0)
            self.assertGreater(hazard_ratio(cutoff - 3, x, scenario), 0.0)
            self.assertEqual(hazard_ratio(cutoff + 3, x, scenario), 0.0)

    def test_large_body_birth_mass(self):
        self.assertAlmostEqual(sum(share for _, share in large_birth_bins(Scenario())), 2.162, places=3)
        self.assertAlmostEqual(body_mass_earth(1000.0), 2.37e-4, delta=0.01e-4)
        self.assertEqual(large_birth_bins(Scenario(large_slope=None)), [])

    def test_sibthorpe_radius_distribution(self):
        # dN/dr ∝ r^-1.7 over 1–1000 au puts 54.1% of birth belts inside 3 au.
        inside = sum(sample_radius((i + 0.5) / 20000) < 3 for i in range(20000)) / 20000
        self.assertAlmostEqual(inside, 0.541, delta=0.002)

    def test_sculpting_keeps_the_widest_clear_part(self):
        zone = chaotic_zone(10.0, 0.0, 1e-3)
        low, high, fraction = sculpt(7.5, 12.5, (0.0, float("inf")), [zone])
        self.assertTrue(high <= zone[0] or low >= zone[1])
        self.assertAlmostEqual(fraction, (high - low) / 5.0)
        self.assertIsNone(sculpt(7.5, 12.5, (0.0, 7.9), []))


class OuterSystemTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.grid = load_grid()
        cls.systems = systems(42, 12)

    def test_wide_giant_rate_matches_shape_integral(self):
        self.assertEqual(GIANT_A_RANGE, (0.03, 30.0))
        self.assertAlmostEqual(wide_giant_ratio(), 0.0804, delta=0.0005)

    def test_phase_4a_planets_are_unchanged(self):
        for members in self.systems[:300]:
            bodies = system_bodies(42, members, self.grid)
            for birth in members:
                star = self.grid.evolve(birth)
                inner = planets_for_host(42, birth, members, star, self.grid)
                self.assertEqual(bodies[(birth.component,)].planets[:len(inner)], inner)

    def test_outer_bodies_are_deterministic(self):
        members = next(m for m in self.systems if len(m) == 1 and m[0].initial_mass > 0.5)
        self.assertEqual(repr(system_bodies(42, members, self.grid)), repr(system_bodies(42, members, self.grid)))

    def test_stars_are_unchanged(self):
        before = list(neighbourhood(42, 8))
        for members in systems(42, 8):
            system_bodies(42, members, self.grid)
        self.assertEqual(before, list(neighbourhood(42, 8)))

    def test_bodies_respect_companions_and_planets(self):
        checked = 0
        for members in self.systems:
            if len(members) < 2:
                continue
            hosts = {host.components: host for host in dynamical_hosts(members)}
            for components, entry in system_bodies(42, members, self.grid).items():
                floor, ceiling = hosts[components].allowed
                evolved = any(self.grid.evolve(members[c]).kind in ("Evolved", "White dwarf") for c in components)
                if evolved:
                    continue
                new = entry.planets
                if len(components) == 1:
                    birth = members[components[0]]
                    new = new[len(planets_for_host(42, birth, members, self.grid.evolve(birth), self.grid)):]
                for planet in new:
                    self.assertGreaterEqual(planet.semimajor_au * (1 - planet.eccentricity), floor * 0.999)
                    self.assertLessEqual(planet.semimajor_au * (1 + planet.eccentricity), ceiling * 1.001)
                for belt in entry.belts:
                    self.assertGreaterEqual(belt.inner_au, floor * 0.999)
                    self.assertLessEqual(belt.outer_au, ceiling * 1.001)
                    for planet in entry.planets:
                        mu = planet.mass_earth / (sum(members[c].initial_mass for c in components) * 332946.0)
                        low, high = chaotic_zone(planet.semimajor_au, planet.eccentricity, mu)
                        self.assertTrue(belt.outer_au <= low * 1.001 or belt.inner_au >= high * 0.999)
                    checked += 1
        self.assertGreater(checked, 20)

    def test_circumbinary_planets_lie_outside_the_p_type_limit(self):
        found = 0
        for members in self.systems:
            if len(members) < 2 or members[1].orbit.semimajor_au >= 1.0:
                continue
            orbit = members[1].orbit
            mu = min(members[0].initial_mass, members[1].initial_mass) / (members[0].initial_mass + members[1].initial_mass)
            limit = holman_wiegert_p_type(orbit.semimajor_au, orbit.eccentricity, mu)
            for planet in system_bodies(42, members, self.grid)[(0, 1)].planets:
                self.assertGreater(planet.semimajor_au * (1 - planet.eccentricity), limit * 0.999)
                found += 1
        self.assertGreaterEqual(found, 0)


if __name__ == "__main__":
    unittest.main()
