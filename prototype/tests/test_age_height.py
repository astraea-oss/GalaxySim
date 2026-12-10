import json
import unittest

from prototype.galaxy_lab.model import DEFAULT_AGE_HEIGHT, WHITE_DWARF_AGE_HEIGHT, AgeHeightRelation, neighbourhood
from prototype.galaxy_lab.vertical_benchmark import RESULT_PATH, compare_age_heights


class AgeHeightRelationTests(unittest.TestCase):
    def test_default_relation_reproduces_the_saved_vertical_comparison(self):
        saved = json.loads(RESULT_PATH.read_text(encoding="utf-8"))
        result = compare_age_heights()
        self.assertAlmostEqual(result["median_height_error"], saved["median_height_error"], places=12)

    def test_explicit_default_matches_the_generator_default(self):
        self.assertEqual(list(neighbourhood(42, 6)), list(neighbourhood(42, 6, age_height=DEFAULT_AGE_HEIGHT)))

    def test_relation_changes_ages_but_not_positions(self):
        self.assertEqual(DEFAULT_AGE_HEIGHT, AgeHeightRelation(122.0, 37.0, 7.0))
        trial = WHITE_DWARF_AGE_HEIGHT
        current, changed = list(neighbourhood(42, 6)), list(neighbourhood(42, 6, age_height=trial))
        self.assertEqual([b.position_pc for b in current], [b.position_pc for b in changed])
        self.assertNotEqual([b.age_gyr for b in current], [b.age_gyr for b in changed])

    def test_relation_rejects_nonphysical_values(self):
        with self.assertRaises(ValueError):
            AgeHeightRelation(0.0, 10.0)
        with self.assertRaises(ValueError):
            AgeHeightRelation(65.0, -1.0)


if __name__ == "__main__":
    unittest.main()
