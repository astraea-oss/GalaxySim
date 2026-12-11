from collections import defaultdict
import json
from math import exp, hypot
from random import Random
import unittest

from prototype.galaxy_lab.clusters import groups_in_sphere, member_births
from prototype.galaxy_lab.inspection import region_data
from prototype.galaxy_lab.model import (CELL_PC, DEFAULT_OUTER_DISC, INNER_DISK_TRANSITION_PC, OUTER_DISC_REJOIN_PC,
                                        SUN, OuterDiscProfile, cell_density_bounds, densities, disk_equivalent_radius,
                                        disk_flare_factors, neighbourhood)
from prototype.galaxy_lab.navigation import DEFAULT_OUTPUT
from prototype.galaxy_lab.outer_disc_experiment import fit_gentle_profile, log_curvature
from prototype.galaxy_lab.outer_disc_flare_review import asymmetry
from prototype.galaxy_lab.outer_disc_tail import ANCHOR_PC, FIT_RADII, RESERVED_PC, fit_shape
from prototype.galaxy_lab.outer_red_clump import Cell, tallies
from prototype.galaxy_lab.nebulae import MASSIVE_BIRTH_MASS, emission_nebula, massive_members
from prototype.galaxy_lab.scutum_benchmark import scutum_comparison
from prototype.galaxy_lab.sectors import build_octree, nearby_bright, retain_bright, sector_at
from prototype.galaxy_lab.stellar import Star, load_grid
from prototype.galaxy_lab.structure_benchmark import is_red_clump


class GalaxyFeatures(unittest.TestCase):
    def test_red_clump_applies_selection_before_distance_migration(self):
        cells = [
            Cell(9.125, 175, 0.125, 0, 2, 400, (0.8, 0.8), ((0, 1.0),)),
            Cell(11.125, 155, 0.125, 0, 4, 200, (0.8, 0.8), ((1, 1.0),)),
            Cell(11.125, 45, 0.125, 0, 12, 300, (0.9, 0.9), ((2, 1.0),)),
            Cell(10.875, 155, 0.125, 0, 4, 100, (0.2, 0.2), ((1, 1.0),)),
        ]
        sectors, coverage, _ = tallies(cells, [500, 200, 300, 100], 0, 0.6, 10)
        self.assertEqual(sectors[9, 5], [400, 400])
        self.assertEqual(sectors[11, 5], [200, 180])
        self.assertEqual(coverage[11, 5], 1)
        self.assertNotIn((11, 1), sectors)

    def test_disc_transition_preserves_valid_cell_bounds(self):
        start, end = (int(value) for value in INNER_DISK_TRANSITION_PC)
        radii = range(start - 2 * CELL_PC, end + 2 * CELL_PC)
        self.assertTrue(all(disk_equivalent_radius(r) <= disk_equivalent_radius(r + 1) for r in radii))
        rng = Random(23)
        for radius in range(start - CELL_PC, end + CELL_PC, 7 * CELL_PC):
            for sign in (-1, 1):
                lower = (sign * radius, 4 * CELL_PC, -CELL_PC)
                upper = tuple(axis + CELL_PC for axis in lower)
                bounds = cell_density_bounds(lower, upper)
                for _ in range(15):
                    point = tuple(rng.uniform(a, b) for a, b in zip(lower, upper))
                    for density, bound in zip(densities(point), bounds):
                        self.assertLessEqual(density, bound * (1 + 1e-12))

    def test_outer_disc_trial_preserves_solar_sample_and_cell_bounds(self):
        profile = OuterDiscProfile(slope=-0.55, far_slope=0.65, break_width_pc=1500)
        self.assertEqual(list(neighbourhood(42, 10)), list(neighbourhood(42, 10, outer_disc=profile)))
        self.assertGreater(densities((10000, 0, 0), outer_disc=profile)[0], densities((10000, 0, 0))[0])
        rng = Random(26)
        for boundary in (SUN[0] + 200, profile.break_pc, 14500):
            for sign in (-1, 1):
                for radius in range(int(boundary) - 2 * CELL_PC, int(boundary) + 2 * CELL_PC, CELL_PC):
                    lower = (sign * radius, 4 * CELL_PC, -CELL_PC)
                    upper = tuple(value + CELL_PC for value in lower)
                    bounds = cell_density_bounds(lower, upper, outer_disc=profile)
                    for _ in range(12):
                        point = tuple(rng.uniform(a, b) for a, b in zip(lower, upper))
                        for density, bound in zip(densities(point, outer_disc=profile), bounds):
                            self.assertLessEqual(density, bound * (1 + 1e-12))

    def test_gentle_outer_disc_fit_targets_curvature_at_fixed_edge_density(self):
        radii = range(8500, 14501, 1000)
        reference = list(zip(radii, (26.99, 18.71, 13.25, 9.36, 6.22, 3.86, 2.33), strict=True))

        def predict(radius, _, profile):
            return exp((SUN[0] - disk_equivalent_radius(radius, outer_disc=profile)) / 2600)

        trial = fit_gentle_profile(predict, reference)
        self.assertAlmostEqual(predict(14500, None, trial), predict(14500, None, DEFAULT_OUTER_DISC))
        mid = 11500
        target = log_curvature(reference)[mid]
        baseline = log_curvature([(r, predict(r, None, DEFAULT_OUTER_DISC)) for r in radii])[mid]
        fitted = log_curvature([(r, predict(r, None, trial)) for r in radii])[mid]
        self.assertLess(abs(fitted - target), abs(baseline - target))

    def test_lower_density_disc_rejoins_with_continuous_slope(self):
        profile = OuterDiscProfile(slope=0.045, far_slope=0.66, break_width_pc=1500, rejoin_outer_disc=True)
        start, end = OUTER_DISC_REJOIN_PC
        self.assertEqual(disk_equivalent_radius(end, outer_disc=profile), disk_equivalent_radius(end))
        self.assertEqual(disk_equivalent_radius(24000, outer_disc=profile), disk_equivalent_radius(24000))
        self.assertEqual(disk_equivalent_radius(5400, outer_disc=profile), disk_equivalent_radius(5400))
        radii = range(int(start) - 16, int(end) + 16)
        effective = [disk_equivalent_radius(r, outer_disc=profile) for r in radii]
        self.assertTrue(all(a < b for a, b in zip(effective, effective[1:])))
        for boundary in (start, end):
            samples = [disk_equivalent_radius(boundary + x, outer_disc=profile) for x in (-0.01, 0, 0.01)]
            self.assertAlmostEqual(samples[1] - samples[0], samples[2] - samples[1], places=7)

    def test_outer_disc_shape_fit_withholds_the_last_radius(self):
        target = OuterDiscProfile(slope=0.14, far_slope=0.54, break_pc=12000)
        radii = (ANCHOR_PC, *FIT_RADII)

        def predict(radius, _, profile):
            self.assertIn(radius, radii)
            return exp((SUN[0] - disk_equivalent_radius(radius, outer_disc=profile)) / 2600)

        measurements = {r: 2 * predict(r, None, target) for r in radii}
        self.assertNotIn(RESERVED_PC, measurements)
        fitted = fit_shape(predict, {"Reference": ("living_mass", measurements, "")})
        anchor = measurements[ANCHOR_PC]

        def error(profile):
            simulated_anchor = predict(ANCHOR_PC, None, profile)
            return sum((predict(r, None, profile) / simulated_anchor - measurements[r] / anchor)**2
                       for r in FIT_RADII)

        self.assertLess(error(fitted), error(DEFAULT_OUTER_DISC) / 10)

    def test_outer_flare_changes_only_the_thin_disc_height_at_fixed_column(self):
        profile = OuterDiscProfile(thin_flare_slope=0.285)
        at_sun = (SUN[0], 0, 25)
        self.assertEqual(densities(at_sun), densities(at_sun, outer_disc=profile))
        radius = 13000
        live_flare, live_thick = disk_flare_factors(radius)
        test_flare, test_thick = disk_flare_factors(radius, outer_disc=profile)
        self.assertGreater(test_flare, live_flare)
        self.assertEqual(live_thick, test_thick)
        self.assertEqual(disk_flare_factors(16000, outer_disc=profile), (test_flare, test_thick))
        midplane = (radius, 0, 0)
        live = densities(midplane, structured=False)
        test = densities(midplane, structured=False, outer_disc=profile)
        self.assertEqual(live[1:], test[1:])
        self.assertAlmostEqual(live[0] * live_flare, test[0] * test_flare)
        above = (radius, 0, 1100)
        self.assertGreater(densities(above, structured=False, outer_disc=profile)[0],
                           densities(above, structured=False)[0])

    def test_warp_asymmetry_uses_paired_bins_from_the_requested_split(self):
        sectors = {(11, 5): (400, 400), (13, 6): (300, 600), (10, 6): (400, 400)}
        heights = [(11, 5, -1, 200, 200), (11, 5, 0, 200, 200), (13, 6, -1, 300, 600),
                   (10, 6, -1, 200, 275), (10, 6, 0, 200, 125)]
        score = asymmetry(sectors, heights, reserved=True)
        self.assertEqual(score, {"rms": 0.0, "signed_mean": 0.0, "pairs": 1})
        score = asymmetry(sectors, heights, reserved=False)
        self.assertEqual(score["pairs"], 1)
        self.assertGreater(score["signed_mean"], 0)

    def test_red_clump_tracer_uses_helium_burning_phase(self):
        clump = Star("Evolved", 1.5, temperature=4800, absolute_ks=-1.6, phase=3)
        first_ascent = Star("Evolved", 1.5, temperature=4800, absolute_ks=-1.6, phase=2)
        bright_giant = Star("Evolved", 1.5, temperature=4800, absolute_ks=-3.1, phase=3)
        self.assertTrue(is_red_clump(clump, 0.0))
        self.assertFalse(is_red_clump(first_ascent, 0.0))
        self.assertFalse(is_red_clump(bright_giant, 0.0))

    def test_scutum_has_two_geometric_anchors_and_a_reserved_check(self):
        parallax, reserved, echo = scutum_comparison()
        self.assertLess(parallax["planar_offset_pc"]["model22"], 1)
        self.assertLess(echo["planar_offset_pc"]["model22"], 1)
        self.assertEqual(echo["sightline_crossings_pc"]["model21"], [])
        self.assertLess(reserved["planar_offset_pc"]["model22"], 1500)
        self.assertLess(reserved["planar_offset_pc"]["model22"], reserved["planar_offset_pc"]["model21"])

    def test_sector_queries_respect_signed_edges_and_luminosity(self):
        candidates = defaultdict(list)
        first = {"id": "first", "pc": [-1, 1, 1], "luminosity": 500}
        second = {"id": "second", "pc": [1, 1, 1], "luminosity": 600}
        retain_bright(candidates[-1, 0, 0], first)
        retain_bright(candidates[0, 0, 0], second)
        index = build_octree({(-1, 0, 0): 11.5, (0, 0, 0): 7.5, (15, 15, 15): 1}, candidates)
        self.assertEqual(index["root"][0], 20)
        self.assertEqual(sector_at(index, (-1, 1, 1))["estimated_luminosity_lsun"], 11.5)
        self.assertEqual(sector_at(index, (0, 1, 1))["bright_stars"], [second])
        self.assertEqual(sector_at(index, (31999, 31999, 31999))["lower_pc"], [30000] * 3)
        self.assertIsNone(sector_at(index, (32000, 31999, 31999)))
        self.assertEqual(nearby_bright(index, (0, 1, 1), 1), [second, first])
        self.assertEqual(nearby_bright(index, (-1, 1, 1), 1), [first])

    @unittest.skip("the map overview is generated by the Rust generator since I5.7 (gx_stats map navigation)")
    def test_exported_objects_match_the_local_generator(self):
        data = json.loads(DEFAULT_OUTPUT.read_text(encoding="utf-8"))
        seed = int(data["seed"])
        nebula = min(data["nebulae"], key=lambda item: hypot(*(a - b for a, b in zip(item["pc"], (8178, 0, 20)))))
        local = region_data(seed, tuple(nebula["pc"]), 2)
        self.assertIn(nebula, local["nebulae"])
        grid = load_grid()
        group = next(group for group in groups_in_sphere(seed, tuple(nebula["pc"]), 2)
                     if ":".join(map(str, group.id)) == nebula["group_id"])
        sample = tuple(massive_members(group, grid))
        self.assertEqual([birth for birth, _ in sample], [birth for birth in member_births(group)
                                                         if birth.initial_mass >= MASSIVE_BIRTH_MASS])
        self.assertEqual(emission_nebula(group, sample), nebula)
        self.assertIsNone(emission_nebula(group, ()))
        sector = sector_at(data["sector_index"], (8178, 0, 20))
        star = sector["bright_stars"][0]
        region = region_data(seed, tuple(star["pc"]), 1)
        self.assertIn(star, region["bright_stars"])
        self.assertGreaterEqual(region["luminosity_lsun"], star["luminosity"])
