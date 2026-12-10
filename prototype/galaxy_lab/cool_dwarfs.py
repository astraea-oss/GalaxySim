"""Low-mass track extension and Gaia rendering for cool and metal-poor dwarfs."""
from bisect import bisect_left, bisect_right
from collections import defaultdict
from functools import lru_cache
from hashlib import blake2b
import json
from math import cos, log, log10, sqrt, tau

from .model import HYDROGEN_LIMIT
from .photometry import DATA, interpolated_offsets, mann_ks


def unit(value):
    return max(0.0, min(1.0, value))


@lru_cache(maxsize=1)
def extension_data():
    return json.loads((DATA / "cool_dwarfs.json").read_text(encoding="utf-8"))


@lru_cache(maxsize=1)
def luminosity_reference():
    return json.loads((DATA / "luminosity_reference.json").read_text(encoding="utf-8"))


def interpolate(value, axis, rows):
    upper = bisect_right(axis, value)
    if upper == 0:
        return rows[0]
    if upper == len(axis):
        return rows[-1]
    lower = upper - 1
    scale = (value - axis[lower]) / (axis[upper] - axis[lower])
    return tuple(a + (b - a) * scale for a, b in zip(rows[lower], rows[upper]))


@lru_cache(maxsize=2)
def cooling_grid(track):
    curves = defaultdict(list)
    for age, mass, *values in extension_data()[track]:
        curves[log10(age)].append((mass, values))
    return {age: tuple(zip(*sorted(values))) for age, values in sorted(curves.items())}


def sample_cooling(track, mass, age, *, require_mass_coverage):
    curves = cooling_grid(track)
    ages = tuple(curves)
    log_age = log10(age)
    upper = min(len(ages) - 1, bisect_left(ages, log_age))
    lower = upper if log_age >= ages[upper] else max(0, upper - 1)
    active_ages = ages[lower:upper+1]
    if require_mass_coverage and any(not curves[t][0][0] <= mass <= curves[t][0][-1]
                                     for t in active_ages):
        return None
    rows = [interpolate(mass, *curves[t]) for t in active_ages]
    return interpolate(log_age, active_ages, rows)


def empirical_faint_photometry(ks):
    nodes = extension_data()["faint_knots"]
    offset, color, _ = interpolate(ks, tuple(row[0] for row in nodes), [r[1:] for r in nodes])
    return ks + offset, color


@lru_cache(maxsize=1)
def late_dwarf_ks_offsets():
    """Anchor old, near-solar late dwarfs to the dynamical mass–Ks relation."""
    knots = [(0.070, 0.0)]
    for mass in (HYDROGEN_LIMIT, 0.078, 0.080, 0.084, 0.088, 0.095):
        track_ks = sample_cooling("tracks", mass, 5.0, require_mass_coverage=True)[2]
        # The relation has few dynamical anchors this close to the burning limit.
        knots.append((mass, 0.65 * (mann_ks(mass) - track_ks)))
    knots.append((0.10, 0.0))
    return knots


def low_mass_sample(mass, age, feh, calibrated, *, faint_calibration=True):
    log_t, log_l, ks, g, bp_rp = sample_cooling("tracks", mass, age, require_mass_coverage=False)
    if calibrated:
        if faint_calibration and 0.070 < mass < 0.10:
            delta_ks, = interpolated_offsets(mass, late_dwarf_ks_offsets())
            # Keep the early cooling and fade out away from the local calibration sample.
            age_weight = unit((age-1)/2)
            metal_weight = unit((0.65-abs(feh))/0.35)
            warm_weight = unit((log_t-log10(1950))/(log10(2000)-log10(1950)))
            ks += delta_ks * age_weight * metal_weight * warm_weight
        reference_g, color = empirical_faint_photometry(ks)
        weight = unit((ks-8.5)/0.75) * unit((13.5-ks)/0.75) * unit((feh+0.9)/0.45)
        g += (reference_g - g) * weight
        bp_rp += (color - bp_rp) * weight
    return log_t, log_l, ks, g, bp_rp


def brown_dwarf_sample(mass, age, feh, calibrated, *, faint_calibration=True):
    warm = sample_cooling("tracks", mass, age, require_mass_coverage=True)
    if warm is not None and warm[0] >= log10(1800):
        return low_mass_sample(mass, age, feh, calibrated, faint_calibration=faint_calibration)
    log_t, log_l, ks = sample_cooling("sonora", mass, age, require_mass_coverage=False)
    faint_limit = 13.25 if faint_calibration else 12.75
    if calibrated and 8.75 <= ks <= faint_limit:
        g, color = empirical_faint_photometry(ks)
        if ks > 12.75:
            color = None
    else:
        g, color = None, None
    return log_t, log_l, ks, g, color


def apply_subdwarf_scale(ks, feh, g, color):
    weight = unit((-0.55-feh)/0.40) * unit((ks-4.3)/0.5) * unit((9-ks)/0.5)
    if not weight:
        return g, color
    x = ks - 6.5
    # The spectroscopic scale is [M/H]. Use the model's scaled-solar [Fe/H]
    # as a proxy and clamp to the range in the comparison sample.
    z = max(-2.45, feh) + 1
    terms = (1, x, x*x, z, x*z)
    relative_g, reference_color = [
        sum(coefficient * term for coefficient, term in zip(row, terms))
        for row in extension_data()["subdwarf_fit"]["coefficients"]
    ]
    return g + (ks+relative_g-g)*weight, color + (reference_color-color)*weight


def observed_color(birth, star, distance, *, stellar_coverage=True):
    """Catalogue-like BP−RP for faint objects, or None when blue data are absent."""
    color = star.bp_rp
    ks = star.absolute_ks
    if color is None or ks is None:
        return color
    mass = birth.initial_mass
    if stellar_coverage and HYDROGEN_LIMIT <= mass < 0.67:
        nodes = [(HYDROGEN_LIMIT, 1.0), *luminosity_reference()["cmd_coverage"], (0.67, 1.0)]
        coverage, = interpolate(mass, tuple(row[0] for row in nodes), [r[1:] for r in nodes])
        key = blake2b(repr(birth.id).encode(), digest_size=8, person=b"Gaia coverage").digest()
        if int.from_bytes(key, "big") / 2**64 >= coverage:
            return None
    if ks < 8.5 or mass >= 0.14:
        return color
    apparent_g = star.absolute_g + 5 * log10(distance) - 5
    if ks > 13.1 or apparent_g > 20.7:
        return None
    nodes = extension_data()["faint_scatter"]
    sigma, fraction = interpolate(ks, tuple(row[0] for row in nodes), [r[1:] for r in nodes])
    value = blake2b(repr(birth.position_pc).encode(), digest_size=12, person=b"cool Gaia BP").digest()
    u, v, keep = [(int.from_bytes(value[i:i+4], "big") + 0.5) / 2**32 for i in (0,4,8)]
    if not (stellar_coverage and mass >= HYDROGEN_LIMIT) and keep >= fraction:
        return None
    # Fit the observed residual scatter. At the faint end it includes blue-band
    # measurement scatter and belongs only in the mock catalogue.
    return color + unit((ks-8.5)/1.0) * sigma * sqrt(-2*log(u)) * cos(tau*v)
