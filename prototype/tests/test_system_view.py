"""Phase 4e: system records for the map and postcards, and the region planet survey."""
import json
from math import dist
from pathlib import Path
import unittest

from prototype.galaxy_lab.model import neighbourhood
from prototype.galaxy_lab.postcards import postcards
from prototype.galaxy_lab.rogues import neighbourhood_rogues
from prototype.galaxy_lab.stellar import load_grid
from prototype.galaxy_lab.system_view import (find_members, open_system, parse_system_id, region_survey,
                                              system_overview, system_record)

SEED = 42
FIXTURE = Path(__file__).parent / "fixtures" / "postcards_seed42_12.json"
# Fixed systems near Sol (seed 42): a cluster member, a white dwarf with surviving planets, planets around a pair.
GROUPED = ((42, 0, 21, 0, -85), (8196.454344, 4.045692, 4.919861))
WHITE_DWARF = ((509, -1, 0, 0, 400), (8156.801469, -7.775217, 12.519657))
CIRCUMBINARY = ((509, -1, 0, 0, 302), (8156.415522, -3.031944, 15.193068))
RENAMED = {"habitable": "potentially_habitable", "habitable_zone": "in_habitable_zone"}


class SystemRecordTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.grid = load_grid()

    def test_postcards_match_the_pre_refactor_output(self):
        old = json.loads(FIXTURE.read_text(encoding="utf-8"))
        new = postcards(SEED, count=12)
        self.assertEqual(len(old["cards"]), len(new["cards"]))
        for before, after in zip(old["cards"], new["cards"]):
            for key, value in before.items():
                if key == "planets":
                    for p_old, p_new in zip(value, after[key], strict=True):
                        for field, old_value in p_old.items():
                            new_value = p_new[RENAMED.get(field, field)]
                            if field == "moons":  # moons gained fields (period), the old ones are unchanged
                                new_value = [{k: moon[k] for k in old} for old, moon in zip(old_value, new_value)]
                            self.assertEqual(old_value, new_value, (before["id"], field))
                elif key in ("belts", "stars"):
                    for row_old, row_new in zip(value, after[key], strict=True):
                        self.assertEqual(row_old, {field: row_new[field] for field in row_old})
                else:
                    self.assertEqual(value, after[key], key)

    def test_record_is_deterministic_and_serialisable(self):
        system_id, pc = CIRCUMBINARY
        first = json.dumps(open_system(SEED, system_id, pc, self.grid), allow_nan=False)
        self.assertEqual(first, json.dumps(open_system(SEED, system_id, pc, self.grid), allow_nan=False))

    def test_every_star_opens_the_same_system(self):
        system_id, pc = CIRCUMBINARY
        members = find_members(SEED, system_id, pc)
        self.assertGreaterEqual(len(members), 2)
        records = {json.dumps(open_system(SEED, parse_system_id(":".join(map(str, b.id))), pc, self.grid))
                   for b in members}
        self.assertEqual(len(records), 1)

    def test_fixture_systems(self):
        grouped = open_system(SEED, *GROUPED, self.grid)
        self.assertEqual(grouped["id"], ":".join(map(str, GROUPED[0])))
        white_dwarf = open_system(SEED, *WHITE_DWARF, self.grid)
        self.assertEqual(white_dwarf["stars"][0]["kind"], "White dwarf")
        self.assertTrue(any(p["host"] == [0] for p in white_dwarf["planets"]))
        shared = open_system(SEED, *CIRCUMBINARY, self.grid)
        pair = next(h for h in shared["hosts"] if h["components"] == [0, 1])
        self.assertGreater(pair["planets"], 0)
        self.assertTrue(all(p["designation"].startswith("AB ") for p in shared["planets"] if p["host"] == [0, 1]))
        self.assertTrue(any("circumbinary" in flag for flag in pair["flags"]))

    def test_designations_run_outward(self):
        record = open_system(SEED, *CIRCUMBINARY, self.grid)
        for host in record["hosts"]:
            planets = [p for p in record["planets"] if p["host"] == host["components"]]
            self.assertEqual([p["semimajor_au"] for p in planets], sorted(p["semimajor_au"] for p in planets))
            self.assertEqual(len({p["designation"] for p in planets}), len(planets))

    def test_habitable_zone_band_matches_world_classes(self):
        checked = 0
        for card in postcards(SEED, count=60)["cards"]:
            zones = {tuple(h["components"]): h["habitable_zone_au"] for h in card["hosts"]}
            for planet in card["planets"]:
                zone = zones[tuple(planet["host"])]
                if planet["eccentricity"] < 0.05 and zone:  # orbit-averaged flux differs by under 0.13%
                    a = planet["semimajor_au"]
                    inside = zone["conservative_inner"] * 1.01 < a < zone["conservative_outer"] * 0.99
                    outside = a < zone["conservative_inner"] * 0.99 or a > zone["conservative_outer"] * 1.01
                    if inside:
                        self.assertEqual(planet["habitable_zone"], "conservative")
                    elif outside:
                        self.assertNotEqual(planet["habitable_zone"], "conservative")
                    checked += inside or outside
        self.assertGreater(checked, 20)

    def test_unbounded_limits_are_null(self):
        record = open_system(SEED, *CIRCUMBINARY, self.grid)
        self.assertIsNone(record["hosts"][0]["placement_limits_au"][1] if len(record["stars"]) == 1 else
                          next(h for h in record["hosts"] if len(h["components"]) == len(record["stars"]))
                          ["placement_limits_au"][1])


class RegionSurveyTest(unittest.TestCase):
    def test_survey_counts_match_records(self):
        grid = load_grid()
        centre, radius = (8178.0, 0.0, 20.0), 4.0
        survey = region_survey(SEED, centre, radius, grid)
        self.assertEqual(json.loads(json.dumps(survey, allow_nan=False)), survey)
        systems = {}
        for birth in neighbourhood(SEED, radius, centre):
            systems.setdefault(birth.system_id, []).append(birth)
        self.assertEqual(survey["totals"]["systems"], len(systems))
        with_planets = 0
        for system_id, members in systems.items():
            key = ":".join(map(str, system_id))
            record = system_record(SEED, members, grid)
            counts = survey["by_system"][key]
            self.assertEqual(counts[0], len(record["planets"]))
            self.assertEqual(counts[1], len(record["belts"]))
            self.assertEqual(counts[2], int(any(p["in_habitable_zone"] for p in record["planets"])))
            self.assertEqual(counts[3], record["summary"])
            with_planets += bool(record["planets"])
        self.assertEqual(survey["totals"]["with_planets"], with_planets)
        listed = survey["planetary_systems"]
        self.assertEqual(len(listed), min(with_planets, survey["marker_limit"]))
        distances = [dist(item["pc"], centre) for item in listed]
        self.assertEqual(distances, sorted(distances))

    def test_rogues_match_the_population(self):
        centre, radius = (8178.0, 0.0, 20.0), 3.0
        survey = region_survey(SEED, centre, radius)
        rogues = list(neighbourhood_rogues(SEED, radius, centre))
        self.assertEqual(survey["rogue_count"], len(rogues))
        nearest = sorted(rogues, key=lambda r: (dist(r.position_pc, centre), ":".join(map(str, r.id))))
        self.assertEqual([r["id"] for r in survey["rogues"]],
                         [":".join(map(str, r.id)) for r in nearest[:survey["marker_limit"]]])

    def test_overview_matches_record_for_a_rich_system(self):
        grid = load_grid()
        members = find_members(SEED, *CIRCUMBINARY)
        overview = system_overview(SEED, members, grid)
        record = system_record(SEED, members, grid)
        self.assertEqual(overview["summary"], record["summary"])
        self.assertEqual(overview["planets"], len(record["planets"]))


if __name__ == "__main__":
    unittest.main()
