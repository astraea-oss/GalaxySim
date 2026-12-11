"""Phase 6.2: the flight export, its agreement corpus and the map's canonical orbit angles."""
import json
from math import degrees, isclose
import unittest

from prototype.galaxy_lab.flight_export import AGREEMENT, AU, YEAR, agreement_corpus, flight_pack, flight_record, positions
from prototype.galaxy_lab.stellar import load_grid
from prototype.galaxy_lab.system_view import find_members, system_record

SEED = 42
CIRCUMBINARY = ((509, -1, 0, 0, 302), (8156.415522, -3.031944, 15.193068))


class FlightExportTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.grid = load_grid()

    def test_agreement_corpus_is_reproduced(self):
        stored = json.loads(AGREEMENT.read_text(encoding="utf-8"))
        self.assertEqual(json.loads(json.dumps(agreement_corpus(grid=self.grid))), stored)
        self.assertEqual(len(stored["cases"]), 8)

    def test_map_angles_come_from_the_flight_elements(self):
        record = system_record(SEED, find_members(SEED, *CIRCUMBINARY), self.grid)
        flight = flight_record(record)
        for planet, exported in zip(record["planets"], flight["planets"]):
            el = exported["elements"]
            self.assertAlmostEqual(planet["display"]["periapse_deg"], degrees(el["node"] + el["peri"]) % 360, places=5)
            self.assertAlmostEqual(planet["display"]["mean_anomaly_deg"], degrees(el["m0"]) % 360, places=5)
            self.assertAlmostEqual(el["a_m"], planet["semimajor_au"] * AU)
        star = record["stars"][1]
        self.assertAlmostEqual(star["orbit"]["display"]["periapse_deg"],
                               degrees(flight["stars"][1]["elements"]["peri"]) % 360, places=5)

    def test_binary_split_and_periodicity(self):
        record = system_record(SEED, find_members(SEED, *CIRCUMBINARY), self.grid)
        system = flight_record(record)
        p = positions(system, 0.0)
        a, b = system["stars"][0]["mass_kg"], system["stars"][1]["mass_kg"]
        barycentre = [(a * p[0][k] + b * p[1][k]) / (a + b) for k in range(3)]
        self.assertLess(max(abs(x) for x in barycentre), 1e-3)
        period = system["stars"][1]["elements"]["period_s"]
        later = positions(system, period)
        self.assertTrue(isclose(later[1][0], p[1][0], rel_tol=1e-9, abs_tol=1.0))

    def test_pack_contents(self):
        system_id, pc = CIRCUMBINARY
        pack = flight_pack(SEED, system_id, pc, radius_ly=10.0, grid=self.grid)
        self.assertEqual(pack["systems"][0]["id"], ":".join(map(str, system_id)))
        ids = [s["id"] for s in pack["systems"]]
        self.assertEqual(len(ids), len(set(ids)))
        self.assertTrue(all(s["schema"] == "orbits v1" for s in pack["systems"]))
        self.assertGreater(len(ids), 1)
        self.assertGreater(YEAR, 3e7)


if __name__ == "__main__":
    unittest.main()
