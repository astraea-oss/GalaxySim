from dataclasses import replace
import math
from random import Random
from statistics import mean, median, variance
import unittest

from prototype.galaxy_lab.model import (
    BAR_COS, BAR_TAPER_END_PC, BAR_SIN, CELL_PC, DISCS, HYDROGEN_LIMIT, IMF_EDGES, Birth, SUN,
    THICK_TO_THIN_MEAN_MASS, THIN_DENSITY, YOUNG_GROUP_AGE_GYR,
    cell_births, cell_density_bounds,
    densities, disk_equivalent_radius, disk_flare_factors, imf_cdf, initial_mass, neighbourhood,
    poisson, sample_age, thin_disc_age_tilt,
    thin_disc_iron_offset,
)
from prototype.galaxy_lab.calibrate_gaia import compare_photometry
from prototype.galaxy_lab.bridge_benchmark import bridge_comparison
from prototype.galaxy_lab.clusters import disc_formation_rate, group_surface_density, groups_in_sphere, member_births
from prototype.galaxy_lab.expansion import ExpandedPopulation
from prototype.galaxy_lab.photometry import mann_ks
from prototype.galaxy_lab.morphology import (
    arm_distance_squared, disc_structure, perseus, perseus_ridge_weight, spiral_contrast, stellar_arm_phase,
    warp_amplitude,
)
from prototype.galaxy_lab.morphology_report import expected_arm_balance
from prototype.galaxy_lab.regional_benchmark import comparison_definition, regional_history
from prototype.galaxy_lab.report import CNS5_STARS, build_report, density_map, reference_census
from prototype.galaxy_lab.stellar import VISIBLE_STARS, Star, load_grid
from prototype.galaxy_lab.structure_benchmark import density_baseline


class SamplingTests(unittest.TestCase):
    def test_imf_inverse_and_endpoints(self):
        self.assertEqual(initial_mass(0), IMF_EDGES[0])
        self.assertEqual(initial_mass(1), IMF_EDGES[-1])
        for probability in (0.0001, 0.05, 0.2, 0.5, 0.98, 0.9999):
            with self.subTest(probability=probability):
                self.assertAlmostEqual(imf_cdf(initial_mass(probability)), probability, places=12)
        self.assertAlmostEqual(imf_cdf(HYDROGEN_LIMIT), 0.21, delta=0.01)

    def test_thin_disk_age_is_conditioned_on_height(self):
        key = b"cohort test"
        plane = [sample_age(0, 0, key, i) for i in range(1500)]
        above = [sample_age(0, 350, key, i) for i in range(1500)]
        for age in plane + above:
            self.assertTrue(0.001 <= age <= 10)
        self.assertLess(mean(plane), 5)
        self.assertGreater(mean(above), mean(plane) + 0.8)

    def test_thin_disc_radial_gradients_preserve_the_solar_control(self):
        self.assertEqual(tuple(neighbourhood(42, 10)), tuple(neighbourhood(42, 10, regional=False)))
        radii = (5000, SUN[0], 12000)
        inner_iron, solar_iron, outer_iron = map(thin_disc_iron_offset, radii)
        self.assertGreater(inner_iron, solar_iron)
        self.assertGreater(solar_iron, outer_iron)
        inner_age, solar_age, outer_age = (
            mean(sample_age(0, SUN[2], b"regional test", i, age_tilt=thin_disc_age_tilt(radius))
                 for i in range(2000))
            for radius in radii
        )
        self.assertGreater(inner_age, solar_age)
        self.assertGreater(solar_age, outer_age)

    def test_regional_chart_keeps_its_saved_comparison_definition(self):
        definition = comparison_definition()
        self.assertEqual(definition["mass_bands"], [[0.6, 0.8], [0.8, 1.0], [1.0, 1.5],
                                                    [1.5, 2.0], [2.0, 4.0], [4.0, 8.0]])
        self.assertEqual(definition, regional_history()["comparison"])

    def test_poisson_mean_and_variance(self):
        rng = Random(172)
        samples = [poisson(15, rng) for _ in range(5000)]
        self.assertAlmostEqual(mean(samples), 15, delta=0.25)
        self.assertAlmostEqual(variance(samples), 15, delta=1.0)
        self.assertEqual(poisson(0, rng), 0)

    def test_query_radius_preserves_existing_objects(self):
        inner = tuple(neighbourhood(42, 10))
        outer = neighbourhood(42, 20)
        cropped = tuple(item for item in outer if math.dist(item.position_pc, SUN) <= 10)
        self.assertEqual(inner, cropped)
        self.assertEqual(len({item.id for item in inner}), len(inner))
        self.assertNotEqual(inner, tuple(neighbourhood(43, 10)))

    def test_negative_cell_boundary(self):
        cell = (-512, -1, 0)
        births = tuple(cell_births(42, cell))
        self.assertTrue(births)
        for birth in births:
            for cell_axis, coordinate in zip(cell, birth.position_pc):
                self.assertEqual(math.floor(coordinate / CELL_PC), cell_axis)

    def test_density_profiles(self):
        midplane = densities((SUN[0], 0, 0))
        self.assertAlmostEqual(densities((SUN[0], 0, 300))[0] / midplane[0], math.exp(-1))
        self.assertAlmostEqual(densities((SUN[0], 0, 900))[1] / midplane[1], math.exp(-1))
        self.assertAlmostEqual(densities((SUN[0] + 100, 0, 0))[0] / midplane[0], math.exp(-100 / 2600))
        self.assertLess(densities((SUN[0] + 2600, 0, 0))[0] / midplane[0], math.exp(-1))
        self.assertAlmostEqual(midplane[1] / midplane[0], 0.12)
        self.assertGreater(densities((0, 0, 0))[3], densities((8000, 0, 0))[3])
        self.assertEqual(densities((200, 300, -200)), densities((200, 300, 200)))

    def test_density_upper_bound_covers_cell(self):
        rng = Random(42)
        for lower in ((-30, -3, -15), (100, 234, 320), (-6234, 135, -5), (8170, -14, 20),
                      (3552, 1808, -8), (4448, 2256, -8), (5600, 2848, -8), (-5616, -2864, -8),
                      (5248, 0, -8), (7952, 0, 312), (8384, 0, 892), (11992, 0, 1016)):
            upper = tuple(axis + CELL_PC for axis in lower)
            bounds = cell_density_bounds(lower, upper)
            for _ in range(100):
                position = tuple(rng.uniform(lo, hi) for lo, hi in zip(lower, upper))
                for value, bound in zip(densities(position), bounds):
                    self.assertLessEqual(value, bound * (1 + 1e-12))

    def test_flare_and_age_mix_keep_the_weighted_disk_column(self):
        ratios = []
        for radius in (5000.0, SUN[0], 12000.0):
            thin, thick = densities((radius, 0, 0), structured=False)[:2]
            flares = disk_flare_factors(radius)
            effective = disk_equivalent_radius(radius)
            current = [density * spec[1] * flare * mass
                       for density, spec, flare, mass in zip((thin, thick), DISCS, flares,
                                                            (1, THICK_TO_THIN_MEAN_MASS))]
            baseline = sum(THIN_DENSITY * weight * height * mass * math.exp((SUN[0] - effective) / radius_scale)
                           for (radius_scale, height, weight), mass in zip(DISCS, (1, THICK_TO_THIN_MEAN_MASS)))
            self.assertAlmostEqual(sum(current) / baseline, 1)
            ratios.append(current[1] / sum(current))
            for i, ((_, height, _), flare, density) in enumerate(zip(DISCS, flares, (thin, thick))):
                elevated = densities((radius, 0, height * flare), structured=False)[i]
                self.assertAlmostEqual(elevated / density, math.exp(-1))
        self.assertGreater(ratios[0], ratios[1])
        self.assertGreater(ratios[1], ratios[2])

    def test_long_bar_changes_density_along_its_axis_inside_the_taper(self):
        along = (4000 * BAR_COS, 4000 * BAR_SIN, 0)
        across = (-4000 * BAR_SIN, 4000 * BAR_COS, 0)
        before, after = densities(along, long_bar=False), densities(along)
        self.assertEqual(before[:3], after[:3])
        self.assertGreater(sum(after), 2 * sum(before))
        self.assertEqual(densities(across), densities(across, long_bar=False))
        for radius in (BAR_TAPER_END_PC + CELL_PC, SUN[0]):
            position = (radius * BAR_COS, radius * BAR_SIN, 0)
            self.assertEqual(densities(position), densities(position, long_bar=False))

    def test_spiral_ridges_preserve_azimuth_average_and_warp_translates_thin_disc(self):
        for radius in (5000, 7800, 8178, 8500, 12000, 14000):
            samples = [spiral_contrast(radius, step * math.tau / 720, SUN[0]) for step in range(720)]
            self.assertAlmostEqual(mean(samples), 1, delta=0.0001)
        x, y = 2000, 14000
        arms, warp = disc_structure(x // CELL_PC, y // CELL_PC, CELL_PC, SUN[0])
        self.assertGreater(warp, 500)
        self.assertAlmostEqual(warp_amplitude(14000), 701.52)
        flat = densities((x, y, 100), structured=False)[0]
        self.assertAlmostEqual(densities((x, y, 100 + warp))[0], flat * arms)
        lower = (x // CELL_PC * CELL_PC, y, math.floor(warp / CELL_PC) * CELL_PC)
        upper = tuple(k + CELL_PC for k in lower)
        bound = cell_density_bounds(lower, upper)
        for i in range(8):
            point = tuple(k + (i + 0.5) * CELL_PC / 8 for k in lower)
            self.assertTrue(all(value <= limit for value, limit in zip(densities(point), bound)))

    def test_stellar_spiral_enhances_both_arms_and_protects_solar_calibration(self):
        radius = 10000
        phase = stellar_arm_phase(radius)
        crest = spiral_contrast(radius, phase, SUN[0])
        self.assertAlmostEqual(crest, spiral_contrast(radius, phase + math.pi, SUN[0]))
        self.assertGreater(crest, spiral_contrast(radius, phase + math.pi / 2, SUN[0]))
        self.assertEqual(spiral_contrast(SUN[0], 0, SUN[0]), 1.0)

    def test_group_members_are_coeval_and_consistent_across_sphere_queries(self):
        group = next(group for group in groups_in_sphere(42, (5000, 0, 0), 100)
                     if group.target_mass > 150)
        expected = tuple(member_births(group))
        self.assertGreater(len(expected), 30)
        self.assertTrue(all(birth.group_id == group.id and birth.age_gyr == group.age_gyr for birth in expected))
        self.assertEqual(len({birth.id for birth in expected}), len(expected))
        for radius in (2, 6):
            actual = tuple(birth for birth in neighbourhood(42, radius, group.center_pc)
                           if birth.group_id == group.id)
            self.assertEqual(actual, tuple(birth for birth in expected
                                           if math.dist(birth.position_pc, group.center_pc) <= radius))

    def test_primary_arm_pairing_closes_the_far_side_gap_in_expected_density(self):
        band = next(row for row in expected_arm_balance() if row["radius_pc"] == [8000, 12000])
        self.assertAlmostEqual(band["far_fraction"], 0.5, delta=0.05)
        self.assertGreater(band["sector_fractions"][5], 0.75 * band["sector_fractions"][11])

    def test_perseus_lull_reduces_group_formation_without_removing_the_ridge(self):
        def crest(degrees):
            radius = perseus.radius_at(degrees)
            angle = math.radians(degrees)
            return radius * math.cos(angle), radius * math.sin(angle)

        quiet, active = crest(46), crest(25)
        self.assertLess(perseus_ridge_weight(*quiet), 1.0)
        self.assertEqual(perseus_ridge_weight(*active), 1.0)
        self.assertEqual(perseus_ridge_weight(*(-coordinate for coordinate in quiet)), 1.0)
        self.assertLess(arm_distance_squared(*quiet, include_inferred=False), 0.001)
        self.assertLess(
            group_surface_density(*quiet) / disc_formation_rate(math.hypot(*quiet)),
            0.8 * group_surface_density(*active) / disc_formation_rate(math.hypot(*active)),
        )

    def test_far_sagittarius_fits_the_reserved_targets_in_both_distance_checks(self):
        result = bridge_comparison()
        for key, count in (("combined", 7), ("parallax_only", 4)):
            with self.subTest(distance_check=key):
                self.assertEqual(len(result[key]["targets"]), count)
                distances = result[key]["typical_distance_pc"]
                self.assertLess(distances["model21"], distances["model20"])
                self.assertLess(distances["model21"], distances["no_continuation"])

    def test_outer_disk_fit_preserves_the_halo_and_bulge_grids(self):
        baseline = density_baseline(11)
        for plane, vertical in enumerate(baseline["extent_y"]):
            current = density_map(vertical, bool(plane))
            saved = baseline["density"][plane]
            self.assertEqual(current[3:], saved[3:])
            for component in (0, 1, 2):
                self.assertNotEqual(current[component], saved[component])

    def test_expanded_population_uses_nested_radii_and_disjoint_remnant_shell(self):
        counts = ExpandedPopulation(200, [(0.6, 0.8), (0.8, 1.0), (1.0, 1.5),
                                         (1.5, 2.0), (2.0, 4.0), (4.0, 8.0)])
        counts.count(20, 3, Star("White dwarf", 0.75))
        counts.count(40, 3, Star("White dwarf", 0.75))
        counts.count(40.01, 3, Star("White dwarf", 0.75))
        counts.count(100, 4, Star("White dwarf", 0.899))
        counts.count(200, 4, Star("White dwarf", 0.899))
        summary = counts.summary()
        self.assertEqual([row["radius_pc"] for row in summary["regions"]], [40, 100, 200])
        self.assertEqual([row["counts"][4:] for row in summary["regions"]], [[2, 0], [3, 1], [3, 2]])
        shell = summary["white_dwarf_shell"]
        self.assertEqual(shell["model"], {"total": 1, "in_range": 1, "above_range": 0})
        self.assertEqual(shell["census"]["in_range"], 338)


class EvolutionTests(unittest.TestCase):
    def test_young_hot_stars_use_the_group_stream(self):
        group = next(group for group in groups_in_sphere(42, (5000, 0, 0), 200)
                     if group.target_mass > 1000 and group.age_gyr < 0.010)
        young = [birth for birth in neighbourhood(42, group.radius_pc, group.center_pc)
                 if birth.age_gyr < YOUNG_GROUP_AGE_GYR]
        self.assertTrue(all(birth.group_id for birth in young))
        hot = [birth for birth in young if self.grid.evolve(birth).kind in ("O", "B")]
        self.assertTrue(hot)
        self.assertTrue(all(birth.group_id for birth in hot))

    @classmethod
    def setUpClass(cls):
        cls.grid = load_grid()

    def star(self, mass, age, feh=0):
        return self.grid.evolve(Birth((0, 0, 0), 0, 0, SUN, mass, age, feh))

    def test_solar_track(self):
        sun = self.star(1, 4.6)
        self.assertEqual(sun.kind, "G")
        self.assertAlmostEqual(sun.temperature, 5772, delta=200)
        self.assertAlmostEqual(sun.radius, 1.0, delta=0.1)
        self.assertAlmostEqual(sun.mass, 1.0, delta=0.001)

    def test_substellar_boundary_and_low_mass_extension(self):
        self.assertEqual(self.star(0.074, 5).kind, "Brown dwarf")
        dwarf = self.star(0.085, 8)
        self.assertEqual(dwarf.kind, "M")
        self.assertEqual(dwarf.mass, 0.085)
        self.assertLess(dwarf.luminosity, self.star(0.1, 8).luminosity)

    def test_old_late_dwarfs_approach_dynamical_infrared_brightness(self):
        birth = Birth((0, 0, 0), 0, 0, SUN, 0.076, 5, 0)
        before = self.grid.evolve(birth, faint_calibration=False)
        after = self.grid.evolve(birth)
        reference = mann_ks(birth.initial_mass)
        self.assertLess(after.absolute_ks - reference, (before.absolute_ks - reference) / 2)
        self.assertLess(after.absolute_g, before.absolute_g)
        for field in ("mass", "temperature", "luminosity", "radius"):
            self.assertEqual(getattr(before, field), getattr(after, field))
        young = replace(birth, age_gyr=0.5)
        self.assertEqual(self.grid.evolve(young), self.grid.evolve(young, faint_calibration=False))

    def test_evolution_and_white_dwarf_cooling(self):
        self.assertEqual(self.star(3, 0.1).kind, "B")
        white_dwarf = self.star(3, 1)
        colder = self.star(3, 5)
        self.assertEqual(white_dwarf.kind, "White dwarf")
        self.assertLess(colder.temperature, white_dwarf.temperature)
        self.assertGreater(colder.absolute_g, white_dwarf.absolute_g)
        self.assertAlmostEqual(white_dwarf.mass, colder.mass)
        self.assertEqual(self.star(9, 1).kind, "Neutron star")
        self.assertEqual(self.star(70, 1).kind, "Black hole")

    def test_white_dwarf_mass_varies_by_birth_and_persists_through_cooling(self):
        births = [Birth((0, 0, 0), 0, i, (SUN[0], 0, i / 20), 5, 5, 0)
                  for i in range(256)]
        masses = [self.grid.evolve(birth).mass for birth in births]
        cooled = [self.grid.evolve(replace(birth, age_gyr=8)).mass for birth in births]
        self.assertEqual(masses, cooled)
        self.assertAlmostEqual(mean(masses), 0.875, delta=0.01)
        self.assertGreater(variance(masses), 0.001)
        self.assertTrue(all(0.49 <= mass <= self.grid.wd_masses[-1] for mass in masses))

    def test_dwarf_photometry_interpolates_metallicity(self):
        birth = Birth((0, 0, 0), 0, 0, SUN, 0.3, 6, 0)
        low, high, middle = [self.grid.evolve(replace(birth, feh=feh), calibrated=False)
                             for feh in (-0.25, 0, -0.125)]
        self.assertAlmostEqual(middle.absolute_g, (low.absolute_g + high.absolute_g) / 2)
        self.assertAlmostEqual(middle.bp_rp, (low.bp_rp + high.bp_rp) / 2)

    def test_finite_population_across_supported_tracks(self):
        for feh in (*self.grid.metallicities, -2.5, -0.125):
            for age in (0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 6, 10, 13.5):
                for mass in (0.075, 0.09, 0.1, 0.2, 0.4, 0.6, 0.8, 1, 1.1, 1.3, 2,
                             3, 4, 8, 12, 24, 26, 40, 70, 120):
                    with self.subTest(feh=feh, age=age, mass=mass):
                        star = self.star(mass, age, feh)
                        self.assertGreater(star.mass, 0)
                        self.assertLessEqual(star.mass, mass)
                        if star.absolute_g is not None:
                            for reading in (star.absolute_g, star.bp_rp, star.temperature,
                                            star.luminosity, star.radius):
                                self.assertTrue(math.isfinite(reading))

    def test_report_contains_uncertainty_and_observations(self):
        rows = reference_census(42, 40, self.grid)
        for row in rows:
            self.assertLess(row["low"], row["mean"])
            self.assertLess(row["mean"], row["high"])
        self.assertEqual(len(density_map(16, False)), 5)

    def test_saved_remnant_comparison_uses_one_reference_across_versions(self):
        from prototype.galaxy_lab.remnant_benchmark import remnant_history

        history = remnant_history()
        self.assertEqual((history["seed"], history["trials"]), (42, 24))
        self.assertEqual(history["radius_range_pc"], [20, 40])
        self.assertEqual(history["mass_range"], [0.649, 0.899])
        self.assertEqual(history["census"]["total"], 912)
        versions = {entry["version"]: entry["shares"] for entry in history["versions"]}
        self.assertLess(versions[8]["above_range"], versions[7]["above_range"])
        self.assertEqual(len(density_map(4, True)), 5)

    def test_calibrated_population_agrees_across_seeds(self):
        for seed in (42, 31, 123214):
            with self.subTest(seed=seed):
                summary, _ = build_report(seed, 40, 80)
                for row in summary["comparison"]:
                    self.assertTrue(row["inside"], row["label"])
                cns = summary["census_25pc"]
                self.assertAlmostEqual(cns["wd_fraction"], cns["reference_wd_fraction"],
                                       delta=0.01)
                self.assertAlmostEqual(cns["m_fraction"],
                                       cns["reference_gaia_magnitude_m_fraction"], delta=0.05)
                gaia = summary["census_40pc"]
                self.assertAlmostEqual(gaia["white_dwarfs"] / gaia["possible_white_dwarfs"],
                                       1, delta=0.12)
                remnant_shell = summary["expanded_population"]["white_dwarf_shell"]
                for key in ("in_range", "above_range"):
                    before, after, reference = (remnant_shell[name][key] / remnant_shell[name]["total"]
                                                for name in ("previous", "model", "census"))
                    self.assertLess(abs(after - reference), abs(before - reference))
                width = next(row for row in summary["photometry"]["sequence_width"]
                             if row["g_range"][0] == 12)
                before, after, observed = (width[key] for key in ("ridge_only", "calibrated", "holdout"))
                self.assertLess(after["iqr"], before["iqr"] * 0.75)
                self.assertAlmostEqual(after["median"], observed["median"], delta=0.12)
                regions = summary["photometry"]["marked_regions"]
                old, new, catalog = (regions[k] for k in ("previous_model", "model", "catalogue"))
                self.assertLess(new["upper_wing"], old["upper_wing"] / 2)
                self.assertLess(new["lower_wing"], old["lower_wing"] / 2)
                tail = ("tail_14_15", "tail_15_16", "tail_16_18")
                self.assertLess(sum(abs(new[k] - catalog[k]) for k in tail),
                                sum(abs(old[k] - catalog[k]) for k in tail))
                self.assertLess(sum(abs(new[k] - catalog[k]) for k in tail),
                                sum(abs(regions["v5_model"][k] - catalog[k]) for k in tail))
                luminosity = summary["luminosity"]
                ks = next(row for row in luminosity["ks_20pc"] if row["range"] == [8.5, 9.5])
                self.assertEqual((ks["cns5"], ks["kirkpatrick"]), (249, 226))
                population = summary["population_20pc"]
                brown_dwarfs = population["brown_dwarfs"]
                self.assertEqual(brown_dwarfs["range"], [0.025, HYDROGEN_LIMIT])
                self.assertAlmostEqual(brown_dwarfs["kirkpatrick"], 493.1)
                for group in (brown_dwarfs, population["low_mass_stars"]):
                    self.assertAlmostEqual(group["model"] / group["kirkpatrick"], 1, delta=0.10)
                living = population["living_near_solar_mass"]
                self.assertEqual(living["kirkpatrick"], 296)
                self.assertAlmostEqual(living["model"] / living["kirkpatrick"], 1, delta=0.12)

    def test_typical_star_count_within_25_pc_matches_local_census(self):
        # A nearby association can put hundreds of coeval stars into a single
        # draw. Require the same agreement for a typical generated volume.
        counts = [sum(self.grid.evolve(birth).kind in VISIBLE_STARS
                      for birth in neighbourhood(seed, 25)) for seed in range(42, 66)]
        self.assertAlmostEqual(median(counts) / CNS5_STARS, 1, delta=0.10)

    def test_gaia_calibration_leaves_stellar_properties_and_ks_intact(self):
        birth = Birth((0, 0, 0), 0, 0, SUN, 0.3, 6, 0)
        raw = self.grid.evolve(birth, calibrated=False)
        corrected = self.grid.evolve(birth)
        for field in ("kind", "mass", "temperature", "radius", "luminosity", "absolute_ks"):
            self.assertEqual(getattr(raw, field), getattr(corrected, field))
        self.assertGreater(corrected.absolute_g, raw.absolute_g)
        self.assertGreater(corrected.bp_rp, raw.bp_rp)

    def test_brown_dwarfs_keep_cooling_outside_the_baraffe_grid(self):
        young = self.star(0.04, 0.15)
        older = self.star(0.04, 8)
        warmer_old_dwarf = self.star(0.065, 8)
        self.assertEqual(older.kind, "Brown dwarf")
        self.assertLess(older.temperature, young.temperature)
        self.assertGreater(older.absolute_ks, young.absolute_ks)
        self.assertGreater(older.absolute_ks, warmer_old_dwarf.absolute_ks)
        self.assertIsNone(older.absolute_g)

    def test_gaia_calibration_reduces_holdout_residuals(self):
        result = compare_photometry(20, 42)
        self.assertEqual(len(result["optical_holdout"]), 10)
        for band in ("g", "bp_rp"):
            raw = mean(abs(row["raw_" + band]) for row in result["optical_holdout"])
            corrected = mean(abs(row["calibrated_" + band]) for row in result["optical_holdout"])
            self.assertLess(corrected, raw / 2)
        self.assertTrue(all(abs(row["median_ks_offset"]) < 0.15 for row in result["dynamical_ks"]))


if __name__ == "__main__":
    unittest.main()
