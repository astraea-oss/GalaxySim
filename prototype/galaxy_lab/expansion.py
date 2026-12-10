"""Track the same birth-mass bands through larger, nested simulation volumes."""
from bisect import bisect_left, bisect_right
from collections import Counter
from functools import lru_cache
import json
from math import pi

from .stellar import DATA, VISIBLE_STARS, cummings_white_dwarf_mass

# Remnant masses at the 2 and 4 solar-mass birth boundaries in the
# Cummings et al. single-star relation.
REMNANT_RANGE = (0.649, 0.899)
HOT_WHITE_DWARF_K = 6000
NORTH_CAP_SIN_LATITUDE = 0.5


@lru_cache(maxsize=1)
def expanded_reference():
    return json.loads((DATA / "expanded_reference.json").read_text(encoding="utf-8"))


def count_remnant(counts, mass):
    low, high = REMNANT_RANGE
    counts["total"] += 1
    if low <= mass < high:
        counts["in_range"] += 1
    elif mass >= high:
        counts["above_range"] += 1


def remnant_summary(counts):
    return {key: counts[key] for key in ("total", "in_range", "above_range")}


class ExpandedPopulation:
    def __init__(self, radius, bands):
        self.radii = tuple(sorted({r for r in (40, 100, radius) if r <= radius}))
        self.bands = bands
        self.edges = [lo for lo, _ in bands] + [bands[-1][1]]
        self.birth_counts = Counter()
        self.white_dwarfs = Counter()
        self.previous_white_dwarfs = Counter()
        self.hot_white_dwarfs = Counter()
        self.previous_hot_white_dwarfs = Counter()
        self.masses = Counter()

    def count(self, distance, birth_mass, star):
        band = bisect_right(self.edges, birth_mass) - 1
        if 0 <= band < len(self.bands):
            shell = bisect_left(self.radii, distance)
            self.birth_counts[shell, band] += 1
        if distance <= 100 and star.kind in VISIBLE_STARS:
            if star.kind == "White dwarf":
                self.masses["white_dwarfs"] += star.mass
            elif star.mass > 0.20:
                self.masses["living_above_0p2"] += star.mass
        if 20 < distance <= 40 and star.kind == "White dwarf":
            count_remnant(self.white_dwarfs, star.mass)
            count_remnant(self.previous_white_dwarfs, cummings_white_dwarf_mass(birth_mass))

    def count_hot_white_dwarfs(self, star, previous):
        if star.temperature >= HOT_WHITE_DWARF_K:
            count_remnant(self.hot_white_dwarfs, star.mass)
        if previous.temperature >= HOT_WHITE_DWARF_K:
            count_remnant(self.previous_hot_white_dwarfs, previous.mass)

    def summary(self):
        totals = Counter()
        regions = []
        for shell, radius in enumerate(self.radii):
            for i in range(len(self.bands)):
                totals[i] += self.birth_counts[shell, i]
            regions.append({"radius_pc": radius, "counts": [totals[i] for i in range(len(self.bands))]})

        reference = expanded_reference()
        shell = {**reference["white_dwarf_shell"], "model": remnant_summary(self.white_dwarfs),
                 "previous": remnant_summary(self.previous_white_dwarfs)}
        density = None
        hot = None
        if 100 in self.radii:
            volume = 4 * pi * 100**3 / 3
            density = {key: {**estimate, "model": self.masses[key] / volume}
                       for key, estimate in reference["mass_density_100pc"].items()}
            if "hot_white_dwarfs_40_100pc" in reference:
                hot = {**reference["hot_white_dwarfs_40_100pc"],
                       "model": remnant_summary(self.hot_white_dwarfs),
                       "previous": remnant_summary(self.previous_hot_white_dwarfs)}
        return {"bands": self.bands, "regions": regions,
                "white_dwarf_shell": shell, "hot_white_dwarfs_40_100pc": hot,
                "mass_density_100pc": density}
