"""Integration I1: the real Solar System record and the game region pack."""
from math import degrees
import unittest

from prototype.galaxy_lab.flight_export import region_pack
from prototype.galaxy_lab.sol_system import OUTPUT, sol_record
import json


class SolSystemTest(unittest.TestCase):
    def test_stored_record_is_current(self):
        self.assertEqual(json.loads(OUTPUT.read_text(encoding="utf-8")), json.loads(json.dumps(sol_record())))

    def test_bodies_and_orbits(self):
        record = sol_record()
        self.assertEqual([p["name"] for p in record["planets"][:8]],
                         ["Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"])
        self.assertEqual({p["name"] for p in record["planets"] if p.get("class") == "dwarf planet"},
                         {"Ceres", "Pluto", "Eris"})
        moons = {m["name"]: m for m in record["moons"]}
        self.assertAlmostEqual(degrees(moons["Moon"]["elements"]["i"]), 5.145)
        self.assertGreater(degrees(moons["Titan"]["elements"]["i"]), 25)  # Saturn's tilted equator
        self.assertGreater(degrees(moons["Triton"]["elements"]["i"]), 90)  # retrograde
        earth = record["planets"][2]["elements"]
        self.assertAlmostEqual(earth["period_s"] / 86400 / 365.25, 1.0, places=3)

    def test_region_pack_starts_at_sol(self):
        pack = region_pack(42, 6.0)
        self.assertEqual(pack["start"], "sol")
        self.assertEqual(pack["systems"][0]["name"], "Sol")
        self.assertGreater(len(pack["systems"]), 1)
        self.assertEqual(len({s["id"] for s in pack["systems"]}), len(pack["systems"]))
        # Every body says what it looks like (extra field for the game's rendering).
        for system in pack["systems"]:
            self.assertTrue(all("temperature_k" in star["look"] for star in system["stars"]))
            self.assertTrue(all("class" in planet["look"] for planet in system["planets"]))
            self.assertTrue(all("composition" in moon["look"] for moon in system.get("moons", [])))


if __name__ == "__main__":
    unittest.main()
