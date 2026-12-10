"""Local Gaia passband calibration and independent near-infrared diagnostics."""

from bisect import bisect_right
import csv
from dataclasses import dataclass
from functools import lru_cache
import gzip
from hashlib import blake2b
import json
from pathlib import Path
from statistics import median

DATA = Path(__file__).with_name("data")
KS_BIN_STARTS = tuple(4.5 + 0.5 * index for index in range(10))
DWARF_KINDS = frozenset(("K", "M", "L", "Pre-main sequence"))
# Mann et al. (2019), Table 6, preferred fifth-order fit without metallicity.
MANN_COEFFICIENTS = (-0.642, -0.208, -0.000843, 0.00787, 0.000142, -0.000213)


@dataclass(frozen=True, slots=True)
class Photometry:
    ks: float
    g: float
    color: float


def catalogue_holdout(row):
    identity = (row["SystemCode"] or row["DefaultName"]).strip().encode()
    return blake2b(identity, digest_size=8).digest()[0] < 85


def observed_dwarfs(radius=20, *, holdout):
    with gzip.open(DATA / "observed_cmd.csv.gz", "rt", newline="") as table:
        return [
            Photometry(float(row["absolute_ks"]), float(row["absolute_g"]), float(row["bp_rp"]))
            for row in csv.DictReader(table)
            if row["single_km"] == "1" and row["absolute_ks"]
            and (row["holdout"] == "1") == holdout and float(row["distance_pc"]) <= radius
        ]


def median_colors(points, ks_lo):
    band = [point for point in points if ks_lo <= point.ks < ks_lo + 0.5]
    if len(band) < 5:
        return None
    return len(band), median(point.g - point.ks for point in band), median(point.color for point in band)


def mann_ks(mass):
    """Invert the dynamical mass–Ks relation over 0.075–0.67 solar masses."""
    if not 0.075 <= mass <= 0.67:
        raise ValueError("Mass is outside the diagnostic range")
    lo, hi = 4.5, 11.0
    for _ in range(32):
        middle = (lo + hi) / 2
        x = middle - 7.5
        log_mass = 0.0
        for coefficient in reversed(MANN_COEFFICIENTS):
            log_mass = log_mass * x + coefficient
        if 10**log_mass > mass:
            lo = middle
        else:
            hi = middle
    return (lo + hi) / 2


@lru_cache(maxsize=1)
def calibration():
    return json.loads((DATA / "gaia_correction.json").read_text(encoding="utf-8"))


def interpolated_offsets(ks, knots):
    upper = bisect_right(knots, ks, key=lambda knot: knot[0])
    if upper == 0 or upper == len(knots):
        return 0.0, 0.0
    left, right = knots[upper - 1], knots[upper]
    weight = (ks - left[0]) / (right[0] - left[0])
    return tuple(a + (b - a) * weight for a, b in zip(left[1:], right[1:]))


def metallicity_offsets(ks, feh, response_knots):
    delta_g, delta_color = interpolated_offsets(ks, response_knots)
    return delta_g * (feh + 0.05), delta_color * (feh + 0.05)


def gaia_offsets(ks, feh, *, metallicity=True):
    """Return changes to G and BP−RP without altering Ks or physical properties."""
    metal_weight = max(0.0, min(1.0, (feh + 0.8) / 0.2, (0.6 - feh) / 0.2))
    if not 4.25 < ks < 9.75 or not metal_weight:
        return 0.0, 0.0
    config = calibration()
    if not metallicity:
        g, color = interpolated_offsets(ks, config["ridge_only_knots"])
        return g * metal_weight, color * metal_weight
    g, color = interpolated_offsets(ks, config["knots"])
    dg, dc = metallicity_offsets(ks, feh, config["metallicity_response_knots"])
    return (g + dg) * metal_weight, (color + dc) * metal_weight
