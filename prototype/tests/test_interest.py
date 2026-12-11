"""Phase 5a: trait detection, exact rarity lookup, stale tables and agreement across outputs."""
import copy
from math import log10
import unittest

from prototype.galaxy_lab.interest import (DECAY, StaleTable, build_table, check_table, interest_from_raw,
                                           load_table, raw_score, score, system_traits, tier)
from prototype.galaxy_lab.stellar import load_grid
from prototype.galaxy_lab.system_view import find_members, open_system, region_survey, system_record

SEED = 42
CIRCUMBINARY = ((509, -1, 0, 0, 302), (8156.415522, -3.031944, 15.193068))
WHITE_DWARF = ((509, -1, 0, 0, 400), (8156.801469, -7.775217, 12.519657))
TRIPLE = ((511, -1, 0, 1, 16), (8179.422194, -1.169783, 15.071904))


def synthetic_table(rows):
    """A reference table from hand-made rows of (id, trait keys, extremes)."""
    return build_table({0: rows}, {"synthetic": True})


def planet(designation, **fields):
    base = {"designation": designation, "host": [0], "population": "small", "period_days": 100.0, "mass_earth": 1.0,
            "mass_jupiter": 0.003, "semimajor_au": 0.4, "eccentricity": 0.0, "description": "frozen world",
            "potentially_habitable": False, "bulk": "Earth-like rock", "radius_earth": 1.0, "spin": "free",
            "composition_status": "resolved", "rings": "none", "habitable_zone": "outer", "moons": [],
            "surface_k": None, "atmosphere": "none", "day_hours": 20.0, "density_g_cm3": 5.5}
    return base | fields


def record(planets=(), stars=None, **fields):
    base = {"stars": stars or [{"letter": "A", "kind": "G", "orbit": None}], "planets": list(planets), "belts": [],
            "instabilities": [], "feh": 0.0, "age_gyr": 4.0}
    return base | fields


class TraitTest(unittest.TestCase):
    def test_generated_fixtures(self):
        grid = load_grid()
        traits = system_traits(system_record(SEED, find_members(SEED, *CIRCUMBINARY), grid))
        self.assertIn("circumbinary", traits)
        self.assertTrue(all(where.startswith("AB ") for where in traits["circumbinary"]))
        traits = system_traits(system_record(SEED, find_members(SEED, *WHITE_DWARF), grid))
        self.assertIn("star_white_dwarf", traits)
        self.assertIn("white_dwarf_planets", traits)
        self.assertIn("triple", system_traits(system_record(SEED, find_members(SEED, *TRIPLE), grid)))

    def test_lonely_hot_jupiter(self):
        hot = planet("b", population="giant", period_days=3.0, mass_earth=300, mass_jupiter=0.94)
        alone = system_traits(record([hot, planet("c", period_days=120.0)]))
        self.assertIn("hot_jupiter", alone)
        self.assertIn("lonely_hot_jupiter", alone)
        crowded = system_traits(record([hot, planet("c", period_days=20.0)]))
        self.assertIn("hot_jupiter", crowded)
        self.assertNotIn("lonely_hot_jupiter", crowded)

    def test_moon_in_habitable_zone_needs_a_giant_parent(self):
        moon = {"origin": "regular", "radius_earth": 0.4, "volcanic": False, "composition": "icy"}
        giant = planet("b", population="giant", habitable_zone="conservative", moons=[moon], mass_earth=300)
        self.assertIn("hz_giant_moon", system_traits(record([giant])))
        rocky = planet("b", habitable_zone="conservative", moons=[moon])
        self.assertNotIn("hz_giant_moon", system_traits(record([rocky])))


class ScoreTest(unittest.TestCase):
    def rows(self):
        # 1,000 systems: 900 with nothing, 50 'binary'-like (5%), 40 with a rare trait (4%), 10 with both rare traits.
        rows = [(f"s{i}", [], {}) for i in range(900)]
        rows += [(f"t{i}", ["triple"], {}) for i in range(50)]
        rows += [(f"w{i}", ["star_white_dwarf"], {}) for i in range(40)]
        rows += [(f"x{i}", ["star_white_dwarf", "star_giant"], {}) for i in range(10)]
        return rows

    def test_exact_ranks_ties_and_zero(self):
        table = synthetic_table(self.rows())
        self.assertEqual(interest_from_raw(0.0, table), (0.0, False))
        w_triple = -log10(50 / 1000)
        raw_triple = raw_score({"triple"}, table)[0]
        self.assertAlmostEqual(raw_triple, round(w_triple, 6))
        # 100 systems score at least the triple's raw score (50 triples, 50 white dwarfs and pairs above it).
        self.assertAlmostEqual(interest_from_raw(raw_triple, table)[0], -log10(100 / 1000))
        # Every tied system gets the same interest.
        levels = {interest_from_raw(raw_score({"star_white_dwarf"}, table)[0], table)[0] for _ in range(3)}
        self.assertEqual(len(levels), 1)

    def test_families_count_once_and_decay(self):
        table = synthetic_table(self.rows())
        both = raw_score({"star_white_dwarf", "star_giant"}, table)
        w_wd, w_giant = -log10(50 / 1000), -log10(10 / 1000)
        self.assertAlmostEqual(both[0], round(w_giant + DECAY * w_wd, 6))
        # binary and triple share a family: only the stronger one counts, never both.
        pair = raw_score({"binary", "triple"}, table)[0]
        self.assertAlmostEqual(pair, max(raw_score({"binary"}, table)[0], raw_score({"triple"}, table)[0]))

    def test_unseen_and_above_maximum(self):
        table = synthetic_table(self.rows())
        raw, _ = raw_score({"star_black_hole"}, table)
        self.assertAlmostEqual(raw, round(log10(1000), 6))  # unseen: weighted as 1 in N
        level, above = interest_from_raw(raw, table)
        self.assertTrue(above)
        self.assertAlmostEqual(level, log10(1000))

    def test_interest_is_monotonic(self):
        table = load_table()
        raws = [row[0] for row in table["exceedance"]]
        levels = [interest_from_raw(raw, table)[0] for raw in raws]
        self.assertEqual(levels, sorted(levels))
        self.assertEqual(tier(2.0), "notable")
        self.assertEqual(tier(1.99), "")

    def test_stale_tables_are_refused(self):
        table = load_table()
        changed = copy.deepcopy(table)
        changed["identity"]["scorer"] += 1
        with self.assertRaises(StaleTable):
            check_table(changed)
        changed = copy.deepcopy(table)
        changed["cuts"]["hottest_surface"]["cut"] += 1.0  # a calibration input changed without a refit
        with self.assertRaises(StaleTable):
            check_table(changed)


class AgreementTest(unittest.TestCase):
    def test_survey_record_and_score_agree(self):
        centre, radius = (8178.0, 0.0, 20.0), 3.0
        survey = region_survey(SEED, centre, radius)
        table = load_table()
        grid = load_grid()
        for key, row in list(survey["by_system"].items())[:25]:
            system_id = tuple(int(x) for x in key.split(":"))
            marker = next(m for m in survey["planetary_systems"] + survey["notable_systems"]
                          if m["system_id"] == key) if row[0] else None
            pc = marker["pc"] if marker else None
            if pc is None:
                continue
            opened = open_system(SEED, system_id, pc, grid)
            self.assertAlmostEqual(opened["interest"]["interest"], row[4])
            self.assertEqual(opened["interest"]["interest"],
                             score(system_record(SEED, find_members(SEED, system_id, pc), grid), table)["interest"])


if __name__ == "__main__":
    unittest.main()
