"""Seeded planetary systems drawn from completeness-corrected occurrence rates.

Planets are a separate stream keyed by the galaxy seed and each host's ``Birth.id``. They
never change the stars. See ``specs/phase-4a-planets.md`` for the sources and the choices
marked provisional.
"""
from bisect import bisect_right
from dataclasses import dataclass, replace
from functools import lru_cache
from hashlib import blake2b
import json
from math import acos, cos, exp, isfinite, log, pi, sin, sqrt
from random import Random
from statistics import NormalDist
from struct import pack

from .photometry import DATA

# Version of the planet stream. Planets never change stars, so this is separate from MODEL_VERSION.
PLANET_MODEL_VERSION = 3  # 2: M sin i, microlensing giants for M dwarfs; 3: lonely hot Jupiters, hot singles
EARTH_PER_JUPITER = 317.83
EARTH_PER_SUN = 332946.0
DAYS_PER_YEAR = 365.25
CALIBRATION_PATH = DATA / "planet_calibration.json"
NORMAL = NormalDist()

# --- Small planets -------------------------------------------------------------------
# SAG13 baseline (Kopparapu et al. 2018, Eq. 4): d²N/(d ln R d ln P) = Γ R^α P^β with R in
# Earth radii and P in years, broken at 3.4 R⊕.
SAG13_BREAK_EARTH = 3.4
SAG13 = ((0.38, -0.19, 0.26), (0.73, -1.18, 0.59))
SMALL_RADIUS = (0.67, 6.0)
SMALL_PERIOD_DAYS = (0.5, 640.0)
# Below 10 days occurrence falls steeply. Provisional: multiply by (P/10 d)^2.
SHORT_PERIOD_DAYS = 10.0
SHORT_PERIOD_SLOPE = 2.0
# Radius valley (Fulton et al. 2017): density factor 0.4 at 1.5–2.0 R⊕ for P < 100 d, with
# the removed density moved to 1.0–1.5 and 2.0–3.0 R⊕ in the same period column.
VALLEY = (1.5, 2.0, 100.0, 0.4)
VALLEY_BELOW, VALLEY_ABOVE = (1.0, 1.5), (2.0, 3.0)
# Dressing & Charbonneau (2015): 2.5 planets of 1–4 R⊕ with P < 200 d per M dwarf.
M_DWARF_TARGET = (1.0, 4.0, 200.0, 2.5)
GRID_RADIUS_BINS = 48
GRID_PERIOD_BINS = 72
# Provisional architecture parameters. The share of hosts with an inner small-planet
# system and the outer period limit move from M-dwarf to FGK values between 0.6 and 0.8 M☉.
# M-dwarf small planets stop at 200 d, the edge of the Dressing & Charbonneau (2015) range.
SYSTEM_FRACTION = (0.8, 0.5)
SMALL_PERIOD_LIMIT_DAYS = (200.0, 640.0)
SIZE_CORRELATION = 0.5
MIN_PERIOD_RATIO = 1.2
MIN_HILL_SPACING = 10.0
GIANT_CLEARANCE_HILL = 8.0
# Rayleigh scale for small planets in calm systems: Mills et al. (2019) multis, 0.0355 ± 0.012.
SMALL_ECCENTRICITY_SIGMA = 0.0355
# Phase 4d: dynamically hot systems (and intrinsic singles) use a larger Rayleigh scale. Detected Kepler
# singles have Rayleigh scale 0.167 (Mills et al.) or half-normal 0.32 (Van Eylen et al. 2019, mean 0.255);
# detected singles mix hot and calm systems, so the hot scale sits above them (provisional).
SINGLE_ECCENTRICITY_SIGMA = 0.25
SINGLE_ECCENTRICITY_CAP = 0.8
MIN_PERICENTRE_STELLAR_RADII = 2.0  # no orbit grazes the star (provisional tidal-disruption margin)
TIDAL_CIRCULAR_DAYS = 10.0  # closer orbits are tidally circularised (provisional)
HOT_SYSTEM_SHARE = 0.3  # He, Ford & Ragozzine (2019) high-inclination population (provisional)
HOT_MUTUAL_INCLINATION_DEG = 10.0  # provisional
# Phase 4d: lonely hot Jupiters (Huang, Wu & Triaud 2016).
HOT_JUPITER_DAYS = 10.0
LONELY_WITHIN_DAYS = 50.0
DISC_MIGRATION_SHARE = 0.05  # provisional: WASP-47-like systems keep their neighbours
MUTUAL_INCLINATION_SIGMA_DEG = 1.5
# Weiss et al. (2018): the outer planet of an adjacent pair is larger in about 65% of Kepler
# pairs (not corrected for detection efficiency). Provisional: when the inner planet is
# larger, swap the pair's sizes with this probability. Sizes and periods keep their marginals.
OUTER_LARGER_SWAP = 0.3

# --- Giant planets -------------------------------------------------------------------
# Fulton et al. (2021) Eq. 5 shape in d ln a, Table 1 parameters.
GIANT_SHAPE = (-0.86, 3.6, 1.59)
GIANT_A_RANGE = (0.03, 30.0)
GIANT_MASS = (30.0, 900.0, 6000.0)  # flat in ln M to 900 M⊕, then dN/d ln M ∝ M^-1
GIANT_TARGET = (2.0, 8.0, 0.141)  # 14.1 per 100 stars in M sin i ≥ 30 M⊕ at 2–8 au
GIANT_METALLICITY_SLOPE = 1.2  # Johnson et al. (2010)
# Provisional: Kipping (2013) beta distribution for giant eccentricities.
GIANT_ECCENTRICITY_BETA = (0.867, 3.03)

# --- Chen & Kipping (2017) mass–radius relation --------------------------------------
TERRAN_TO_NEPTUNIAN = 2.04
NEPTUNIAN_TO_JOVIAN = 0.414 * EARTH_PER_JUPITER
JOVIAN_TO_STELLAR = 0.080 * EARTH_PER_SUN
SLOPES = (0.2790, 0.589, -0.044)
DISPERSION = (0.0403, 0.146, 0.0737)
GIANT_MIN_EARTH = 30.0

# --- Binaries ------------------------------------------------------------------------
# Moe & Kratter (2021): S-type planets fully suppressed inside 1 au, 15% of the single-star
# rate at 10 au and unaffected beyond 200 au. Interpolated linearly in log separation.
SUPPRESSION_POINTS = ((1.0, 0.0), (10.0, 0.15), (200.0, 1.0))
NO_PLANET_KINDS = frozenset(("Brown dwarf", "Neutron star", "Black hole", "Wolf–Rayet"))
EVOLVED_KINDS = frozenset(("Evolved", "White dwarf"))


@dataclass(frozen=True, slots=True)
class Planet:
    host_id: tuple
    index: int
    population: str  # "small" or "giant"
    mass_earth: float
    radius_earth: float
    semimajor_au: float
    period_days: float
    eccentricity: float
    inclination_deg: float  # to the line of sight, isotropic for the system
    equilibrium_k: float | None = None

    @property
    def minimum_mass_earth(self):
        """Radial-velocity M sin i; inclination is to the line of sight (isotropic, cos i uniform)."""
        return self.mass_earth * abs(sin(self.inclination_deg * pi / 180))


# --- Mass–radius ---------------------------------------------------------------------

def _radius_at_breaks():
    r1 = TERRAN_TO_NEPTUNIAN ** SLOPES[0]
    r2 = r1 * (NEPTUNIAN_TO_JOVIAN / TERRAN_TO_NEPTUNIAN) ** SLOPES[1]
    return r1, r2


R_TERRAN_BREAK, R_JOVIAN_BREAK = _radius_at_breaks()


def mean_radius(mass_earth):
    if mass_earth <= TERRAN_TO_NEPTUNIAN:
        return mass_earth ** SLOPES[0]
    if mass_earth <= NEPTUNIAN_TO_JOVIAN:
        return R_TERRAN_BREAK * (mass_earth / TERRAN_TO_NEPTUNIAN) ** SLOPES[1]
    return R_JOVIAN_BREAK * (mass_earth / NEPTUNIAN_TO_JOVIAN) ** SLOPES[2]


def regime(mass_earth):
    return 0 if mass_earth <= TERRAN_TO_NEPTUNIAN else 1 if mass_earth <= NEPTUNIAN_TO_JOVIAN else 2


def mean_mass_for_radius(radius_earth):
    """Invert the monotonic Terran and Neptunian branches."""
    if radius_earth <= R_TERRAN_BREAK:
        return radius_earth ** (1 / SLOPES[0])
    return TERRAN_TO_NEPTUNIAN * (radius_earth / R_TERRAN_BREAK) ** (1 / SLOPES[1])


# --- Small-planet occurrence grid ----------------------------------------------------

def sag13(radius_earth, period_days):
    gamma, alpha, beta = SAG13[radius_earth >= SAG13_BREAK_EARTH]
    period = max(period_days, SHORT_PERIOD_DAYS)
    density = gamma * radius_earth ** alpha * (period / DAYS_PER_YEAR) ** beta
    if period_days < SHORT_PERIOD_DAYS:
        density *= (period_days / SHORT_PERIOD_DAYS) ** SHORT_PERIOD_SLOPE
    return density


@lru_cache(maxsize=1)
def small_grid():
    """Cell centres and expected planets per cell for a Sun-like host, valley applied."""
    ln_r = [log(SMALL_RADIUS[0]) + (log(SMALL_RADIUS[1]) - log(SMALL_RADIUS[0])) * (i + 0.5) / GRID_RADIUS_BINS
            for i in range(GRID_RADIUS_BINS)]
    ln_p = [log(SMALL_PERIOD_DAYS[0]) + (log(SMALL_PERIOD_DAYS[1]) - log(SMALL_PERIOD_DAYS[0])) * (j + 0.5)
            / GRID_PERIOD_BINS for j in range(GRID_PERIOD_BINS)]
    d_r = (log(SMALL_RADIUS[1]) - log(SMALL_RADIUS[0])) / GRID_RADIUS_BINS
    d_p = (log(SMALL_PERIOD_DAYS[1]) - log(SMALL_PERIOD_DAYS[0])) / GRID_PERIOD_BINS
    radii = [exp(x) for x in ln_r]
    periods = [exp(y) for y in ln_p]
    cells = [[sag13(r, p) * d_r * d_p for r in radii] for p in periods]
    low, high, period_limit, factor = VALLEY
    for column, period in zip(cells, periods):
        if period >= period_limit:
            continue
        removed = 0.0
        for i, radius in enumerate(radii):
            if low <= radius < high:
                removed += column[i] * (1 - factor)
                column[i] *= factor
        for lower, upper in (VALLEY_BELOW, VALLEY_ABOVE):
            targets = [i for i, radius in enumerate(radii) if lower <= radius < upper]
            weight = sum(column[i] for i in targets)
            for i in targets:
                column[i] += removed / 2 * column[i] / weight
    return {"radii": radii, "periods": periods, "d_ln_r": d_r, "d_ln_p": d_p, "cells": cells}


def grid_rate(grid, radius_range, period_max, period_min=0.0):
    return sum(cell for period, column in zip(grid["periods"], grid["cells"]) if period_min <= period < period_max
               for radius, cell in zip(grid["radii"], column) if radius_range[0] <= radius < radius_range[1])


@lru_cache(maxsize=1)
def m_dwarf_scale():
    low, high, period_max, target = M_DWARF_TARGET
    return target / grid_rate(small_grid(), (low, high), period_max)


def m_to_fgk(host_mass):
    """0 for M dwarfs (≤ 0.6 M☉), 1 for FGK (≥ 0.8 M☉), log-interpolated between."""
    return min(1.0, max(0.0, log(host_mass / 0.6) / log(0.8 / 0.6)))


def system_fraction(host_mass):
    t = m_to_fgk(host_mass)
    return SYSTEM_FRACTION[0] + t * (SYSTEM_FRACTION[1] - SYSTEM_FRACTION[0])


def small_period_limit(host_mass):
    t = m_to_fgk(host_mass)
    low, high = SMALL_PERIOD_LIMIT_DAYS
    return exp(log(low) + t * (log(high) - log(low)))


def small_rate_scale(host_mass):
    """Host-mass scaling of the small-planet rate relative to SAG13 (FGK)."""
    if host_mass <= 0.6:
        return m_dwarf_scale()
    if host_mass < 0.8:
        t = log(host_mass / 0.6) / log(0.8 / 0.6)
        return exp((1 - t) * log(m_dwarf_scale()))
    if host_mass <= 1.4:
        return 1.0
    if host_mass <= 2.0:
        return 1.0 - 0.5 * (host_mass - 1.4) / 0.6  # provisional taper
    if host_mass <= 3.0:
        return 0.5 * (3.0 - host_mass)  # provisional: none above 3 M☉
    return 0.0


def giant_host_weight(host_mass, feh):
    """Johnson et al. (2010) f ∝ M★ 10^(1.2[Fe/H]); provisional taper above 2 M☉."""
    mass_term = host_mass if host_mass <= 2.0 else max(0.0, 2.0 * (3.0 - host_mass))
    return mass_term * 10 ** (GIANT_METALLICITY_SLOPE * feh)


# --- Calibration ---------------------------------------------------------------------

PERIOD_WEIGHT_EDGES = (0.5, 2.0, 5.0, 10.0, 20.0, 40.0, 80.0, 160.0, 320.0, 640.0)
# Weights are calibrated on generated M dwarfs and FGK stars (companions included) and
# applied below 0.6 M☉ and above 0.8 M☉ respectively, log-interpolated between.
CALIBRATION_MASSES = (0.6, 0.8)


@lru_cache(maxsize=1)
def calibration():
    if CALIBRATION_PATH.exists():
        return json.loads(CALIBRATION_PATH.read_text(encoding="utf-8"))
    return {"period_weights": {str(m): [1.0] * (len(PERIOD_WEIGHT_EDGES) - 1) for m in CALIBRATION_MASSES},
            "giant_rate": 0.141 / giant_shape_fraction(*GIANT_TARGET[:2])}


def period_weights(host_mass, table=None):
    table = table or calibration()["period_weights"]
    low, high = (table[str(m)] for m in CALIBRATION_MASSES)
    t = min(1.0, max(0.0, log(host_mass / CALIBRATION_MASSES[0]) / log(CALIBRATION_MASSES[1] / CALIBRATION_MASSES[0])))
    return [exp((1 - t) * log(a) + t * log(b)) for a, b in zip(low, high)]


@lru_cache(maxsize=1)
def column_totals():
    return tuple(sum(column) for column in small_grid()["cells"])


@lru_cache(maxsize=1)
def column_cumulative():
    """Per period column, the cumulative radius weights for inverse sampling."""
    result = []
    for column in small_grid()["cells"]:
        running, total, cumulative = 0.0, sum(column), []
        for cell in column:
            running += cell
            cumulative.append(running / total)
        result.append(tuple(cumulative))
    return tuple(result)


def weighted_columns(host_mass, table=None):
    if table is None:
        return _weighted_columns_cached(round(host_mass, 3))
    return _weighted_columns(host_mass, table)


@lru_cache(maxsize=4096)
def _weighted_columns_cached(host_mass):
    return tuple(_weighted_columns(host_mass, None))


def _weighted_columns(host_mass, table):
    grid = small_grid()
    weights = period_weights(host_mass, table)
    scale = small_rate_scale(host_mass)
    limit = small_period_limit(host_mass)
    columns = []
    for period, total in zip(grid["periods"], column_totals()):
        index = min(len(weights) - 1, max(0, bisect_right(PERIOD_WEIGHT_EDGES, period) - 1))
        columns.append(scale * weights[index] * total if period < limit else 0.0)
    return columns


# --- Giant distribution --------------------------------------------------------------

def giant_density(a_au):
    beta, a0, gamma = GIANT_SHAPE
    return a_au ** beta * (1 - exp(-(a_au / a0) ** gamma))


@lru_cache(maxsize=1)
def giant_a_table():
    steps = 600
    low, high = log(GIANT_A_RANGE[0]), log(GIANT_A_RANGE[1])
    edges = [low + (high - low) * i / steps for i in range(steps + 1)]
    weights = [giant_density(exp((a + b) / 2)) * (b - a) for a, b in zip(edges, edges[1:])]
    total = sum(weights)
    cumulative, running = [], 0.0
    for weight in weights:
        running += weight
        cumulative.append(running / total)
    return edges, cumulative, total


def giant_shape_fraction(a_low, a_high):
    edges, _, total = giant_a_table()
    inside = sum(giant_density(exp((a + b) / 2)) * (b - a) for a, b in zip(edges, edges[1:])
                 if a_low <= exp((a + b) / 2) < a_high)
    return inside / total


def sample_giant_a(u):
    edges, cumulative, _ = giant_a_table()
    index = min(len(cumulative) - 1, bisect_right(cumulative, u))
    lower = cumulative[index - 1] if index else 0.0
    t = (u - lower) / max(cumulative[index] - lower, 1e-300)
    return exp(edges[index] + t * (edges[index + 1] - edges[index]))


def sample_giant_mass(u):
    low, knee, high = GIANT_MASS
    flat = log(knee / low)
    tail = 1 - knee / high  # ∫ (M/knee)^-1 d ln M from knee to high = 1 - knee/high
    x = u * (flat + tail)
    if x < flat:
        return low * exp(x)
    return knee / (1 - (x - flat))


# --- Binary constraints --------------------------------------------------------------

def suppression(separation_au):
    points = SUPPRESSION_POINTS
    if separation_au <= points[0][0]:
        return 0.0
    if separation_au >= points[-1][0]:
        return 1.0
    for (a0, s0), (a1, s1) in zip(points, points[1:]):
        if separation_au < a1:
            return s0 + (s1 - s0) * log(separation_au / a0) / log(a1 / a0)
    return 1.0


def holman_wiegert_s_type(binary_au, eccentricity, mu):
    """Critical semimajor axis for a planet around one star (Holman & Wiegert 1999, Eq. 1)."""
    mu = min(0.9, max(0.1, mu))
    e = min(0.8, eccentricity)
    factor = (0.464 - 0.380 * mu - 0.631 * e + 0.586 * mu * e + 0.150 * e * e - 0.198 * mu * e * e)
    return max(0.0, factor) * binary_au


def stability_limits(members):
    """Return {component: (outer stable semimajor axis in au, companion separations in au)}."""
    ordered = sorted(members, key=lambda birth: birth.component)
    if len(ordered) == 1:
        return {0: (float("inf"), ())}
    masses = [birth.initial_mass for birth in ordered]
    inner = ordered[1].orbit
    outer = ordered[2].orbit if len(ordered) == 3 else None
    limits = {}
    for component in (0, 1):
        other = masses[1 - component]
        mu = other / (other + masses[component])
        separations = (inner.semimajor_au,) if outer is None else (inner.semimajor_au, outer.semimajor_au)
        limits[component] = (holman_wiegert_s_type(inner.semimajor_au, inner.eccentricity, mu), separations)
    if outer is not None:
        pair = masses[0] + masses[1]
        limits[2] = (holman_wiegert_s_type(outer.semimajor_au, outer.eccentricity, pair / (pair + masses[2])),
                     (outer.semimajor_au,))
    return limits


def companion_suppression(separations):
    """Moe & Kratter suppression applied for every companion of the host."""
    keep = 1.0
    for separation in separations:
        keep *= suppression(separation)
    return keep


# --- Evolved hosts -------------------------------------------------------------------

def mass_loss_history(grid, birth, star, samples=48):
    """Largest past radius (au) and current widening factor for an evolved host."""
    from .stellar import bracket

    if star.kind == "White dwarf":
        # Sample up to just before the end of the pre-remnant track, as evolve() interpolates it.
        lo, hi, weight = bracket(grid.metallicities, birth.feh)
        end_low, end_high = grid.tracks[lo].end_age(birth.initial_mass), grid.tracks[hi].end_age(birth.initial_mass)
        end_gyr = 10 ** (end_low + weight * (end_high - end_low) - 9.0)
        latest = min(birth.age_gyr, end_gyr * 0.9995)
    else:
        latest = birth.age_gyr
    largest = 0.0
    for i in range(1, samples + 1):
        age = latest * (i / samples) ** 0.25  # concentrate samples near the late phases
        past = grid.evolve(replace(birth, age_gyr=age))
        if past.kind in ("White dwarf", "Neutron star", "Black hole"):
            continue
        radius = past.radius
        if radius:
            largest = max(largest, radius / 215.032)
    return largest, birth.initial_mass / max(star.mass, 1e-6)


# --- Generation ----------------------------------------------------------------------

def host_key(seed, host_id):
    return blake2b(pack(">Q", seed % 2**64) + repr(tuple(host_id)).encode(), person=b"planets",
                   digest_size=16).digest()


def host_suppressed(seed, host, members):
    """Whether companions suppressed this host's planet-forming disc (the first draw of its stream)."""
    _, separations = stability_limits(members)[host.component]
    return Random(host_key(seed, host.id)).random() >= companion_suppression(separations)


def mutual_hill_spacing(inner, outer, star_mass_earth):
    mass = (inner[0] + outer[0]) / (3 * star_mass_earth)
    hill = mass ** (1 / 3) * (inner[1] + outer[1]) / 2
    return (outer[1] - inner[1]) / hill


def poisson(mean, rng):
    if mean <= 0:
        return 0
    limit, product, count = exp(-mean), rng.random(), 0
    while product > limit:
        product *= rng.random()
        count += 1
    return count


def _sample_column(columns, u):
    total = sum(columns)
    running = 0.0
    for index, weight in enumerate(columns):
        running += weight
        if u * total < running:
            return index
    return len(columns) - 1


MAX_PLACEMENT_ATTEMPTS = 24


def _compatible(candidate, placed, star_mass_earth):
    """Period ratio and mutual Hill spacing against the nearest placed neighbours."""
    for other in placed:
        inner, outer = sorted((candidate, other), key=lambda planet: planet[1])
        if outer[1] / inner[1] < MIN_PERIOD_RATIO:
            return False
        if mutual_hill_spacing((inner[2], inner[3]), (outer[2], outer[3]), star_mass_earth) < MIN_HILL_SPACING:
            return False
    return True


def draw_small(rng, host_mass, table=None, record=None):
    """Place the host's inner small planets as (radius, period, mass, semimajor axis), ordered outward.

    Each planet is drawn from the occurrence grid. A draw that would sit too close to an
    already placed planet is redrawn, so the planet count is kept; only planets that find no
    room after MAX_PLACEMENT_ATTEMPTS are dropped.
    """
    columns = weighted_columns(host_mass, table)
    expected = sum(columns)
    if expected <= 0:
        return []
    fraction = min(system_fraction(host_mass), expected)
    if rng.random() >= fraction:
        return []
    count = 1 + poisson(expected / fraction - 1, rng)
    grid = small_grid()
    star_mass_earth = host_mass * EARTH_PER_SUN
    shared = rng.gauss(0, 1)
    placed = []
    for _ in range(count):
        z = sqrt(SIZE_CORRELATION) * shared + sqrt(1 - SIZE_CORRELATION) * rng.gauss(0, 1)
        size_u = NORMAL.cdf(z)
        for _attempt in range(MAX_PLACEMENT_ATTEMPTS):
            j = _sample_column(columns, rng.random())
            period = exp(log(grid["periods"][j]) + (rng.random() - 0.5) * grid["d_ln_p"])
            i = min(GRID_RADIUS_BINS - 1, bisect_right(column_cumulative()[j], size_u))
            radius = exp(log(grid["radii"][i]) + (rng.random() - 0.5) * grid["d_ln_r"])
            mass = small_mass(radius, rng)
            candidate = (radius, period, mass, (host_mass * (period / DAYS_PER_YEAR) ** 2) ** (1 / 3))
            if _compatible(candidate, placed, star_mass_earth):
                placed.append(candidate)
                break
        else:
            if record is not None:
                record["spacing_drops"] = record.get("spacing_drops", 0) + 1
    placed.sort(key=lambda planet: planet[1])
    # Outer-larger tendency: swap an adjacent pair's sizes when the result still fits.
    for i in range(len(placed) - 1):
        inner, outer = placed[i], placed[i + 1]
        if inner[0] > outer[0] and rng.random() < OUTER_LARGER_SWAP:
            swapped_inner = (outer[0], inner[1], outer[2], inner[3])
            swapped_outer = (inner[0], outer[1], inner[2], outer[3])
            others = placed[:i] + placed[i + 2:]
            if (_compatible(swapped_inner, others + [swapped_outer], star_mass_earth)
                    and _compatible(swapped_outer, others, star_mass_earth)):
                placed[i], placed[i + 1] = swapped_inner, swapped_outer
    return placed


def small_mass(radius, rng):
    mean = mean_mass_for_radius(radius)
    sigma = DISPERSION[regime(mean)] / SLOPES[regime(mean)]
    for _ in range(8):
        mass = mean * exp(rng.gauss(0, sigma))
        if mass < GIANT_MIN_EARTH:
            return mass
    return min(mean, GIANT_MIN_EARTH * 0.999)


def giant_radius(mass, rng):
    return mean_radius(mass) * exp(rng.gauss(0, DISPERSION[regime(mass)]))


def draw_giants(rng, host_mass, feh, giant_rate=None):
    rate = (giant_rate if giant_rate is not None else calibration()["giant_rate"]) * giant_host_weight(host_mass, feh)
    giants = []
    for _ in range(poisson(rate, rng)):
        a = sample_giant_a(rng.random())
        mass = sample_giant_mass(rng.random())
        giants.append((mass, a))
    return giants


# Around M dwarfs, giants between the small-planet period limit and 10 formation snow lines
# (2.7 au M★/M☉) come from the microlensing mass-ratio function in outer.py instead. Between
# 0.6 and 0.8 M☉ a 4a giant there is kept with probability m_to_fgk(M★).
MICROLENSING_OUTER_SNOW = 10.0


def microlensing_range_au(host_mass):
    inner = (host_mass * (small_period_limit(host_mass) / DAYS_PER_YEAR) ** 2) ** (1 / 3)
    return inner, MICROLENSING_OUTER_SNOW * 2.7 * host_mass


def keep_rv_giants(seed, host, giants):
    keep = m_to_fgk(host.initial_mass)
    if keep >= 1:
        return giants
    low, high = microlensing_range_au(host.initial_mass)
    rng = Random(blake2b(host_key(seed, host.id), person=b"rv giants", digest_size=16).digest())
    return [(mass, a) for mass, a in giants if not (low <= a < high) or rng.random() < keep]


def beta_sample(rng, a, b):
    return rng.betavariate(a, b)


def planets_for_host(seed, host, members, star, grid=None, *, table=None, giant_rate=None,
                     apply_binaries=True, record=None):
    """Planets for one stellar component, ordered outward.

    ``members`` are all components of the host's system. ``star`` is the host's evolved state.
    ``record`` collects diagnostic counts when given.
    """
    if star.kind in NO_PLANET_KINDS or host.initial_mass < 0.075:
        return []
    rng = Random(host_key(seed, host.id))
    host_mass = host.initial_mass
    star_mass_earth = host_mass * EARTH_PER_SUN
    limits = stability_limits(members) if apply_binaries else {host.component: (float("inf"), ())}
    outer_limit, separations = limits[host.component]
    keep_fraction = companion_suppression(separations)
    suppressed = rng.random() >= keep_fraction

    small = draw_small(rng, host_mass, table, record)
    giants = keep_rv_giants(seed, host, draw_giants(rng, host_mass, host.feh, giant_rate))
    if suppressed:
        if record is not None:
            record["suppressed_systems"] = record.get("suppressed_systems", 0) + 1
        return []

    # Orbits in au from formation-epoch periods around the birth mass.
    def axis(period_days):
        return (host_mass * (period_days / DAYS_PER_YEAR) ** 2) ** (1 / 3)

    kept = []
    # Dynamically hot systems (He, Ford & Ragozzine 2019: about 30% of systems; Van Eylen et al. 2019
    # σ_e = 0.32 for singles): stretched, tilted orbits that never cross their neighbours. Drawn on a
    # separate stream so the main draws are unchanged; orbits inside 10 days stay tidally circular.
    hot_rng = Random(blake2b(host_key(seed, host.id), person=b"hot systems", digest_size=16).digest())
    hot = hot_rng.random() < HOT_SYSTEM_SHARE or len(small) == 1
    axes = sorted(a for _, _, _, a in small)
    stellar_radius_au = ((star.radius or 1.0) if star.kind not in EVOLVED_KINDS else host_mass ** 0.8) / 215.032
    for radius, period, mass, a in small:
        u = rng.random()
        if hot and period >= TIDAL_CIRCULAR_DAYS:
            neighbours = [b for b in axes if b != a]
            cap = min([SINGLE_ECCENTRICITY_CAP, 1 - MIN_PERICENTRE_STELLAR_RADII * stellar_radius_au / a]
                      + [0.9 * abs(b - a) / (a + b) for b in neighbours])
            e = max(0.0, min(cap, SINGLE_ECCENTRICITY_SIGMA * sqrt(-2 * log(1 - u))))
        else:
            e = min(0.3, SMALL_ECCENTRICITY_SIGMA * sqrt(-2 * log(1 - u)))  # Rayleigh
        kept.append(["small", mass, radius, a, period, e])
    for mass, a in sorted(giants, key=lambda item: item[1]):
        period = DAYS_PER_YEAR * sqrt(a ** 3 / host_mass)
        e = beta_sample(rng, *GIANT_ECCENTRICITY_BETA)
        kept.append(["giant", mass, giant_radius(mass, rng), a, period, e])
    kept.sort(key=lambda planet: planet[3])

    # Giants clear nearby small planets and must not cross each other.
    giants_kept = []
    for planet in [p for p in kept if p[0] == "giant"]:
        clash = any(not _separated(other, planet, star_mass_earth) for other in giants_kept)
        if clash:
            if record is not None:
                record["giant_drops"] = record.get("giant_drops", 0) + 1
            continue
        giants_kept.append(planet)
    final = []
    for planet in kept:
        if planet[0] == "giant":
            if any(planet is giant for giant in giants_kept):
                final.append(planet)
            continue
        near = any(mutual_hill_spacing(*sorted(((planet[1], planet[3]), (giant[1], giant[3])), key=lambda x: x[1]),
                                       star_mass_earth) < GIANT_CLEARANCE_HILL
                   or _crosses(planet, giant) for giant in giants_kept)
        if near:
            if record is not None:
                record["cleared_by_giants"] = record.get("cleared_by_giants", 0) + 1
            continue
        final.append(planet)

    # Lonely hot Jupiters: high-eccentricity migration clears planets inside 50 days
    # (Huang, Wu & Triaud 2016); a small share arrived by disc migration and keep them.
    if any(p[0] == "giant" and p[4] < HOT_JUPITER_DAYS for p in final):
        hj_rng = Random(blake2b(host_key(seed, host.id), person=b"hot jupiters", digest_size=16).digest())
        if hj_rng.random() >= DISC_MIGRATION_SHARE:
            before = len(final)
            final = [p for p in final if (p[0] == "giant" and p[4] < HOT_JUPITER_DAYS) or p[4] >= LONELY_WITHIN_DAYS]
            if record is not None:
                record["hot_jupiter_cleared"] = record.get("hot_jupiter_cleared", 0) + before - len(final)

    # Binary stability ceiling (Holman & Wiegert) on apocentre.
    if apply_binaries and outer_limit != float("inf"):
        before = len(final)
        final = [p for p in final if p[3] * (1 + p[5]) <= outer_limit]
        if record is not None:
            record["stability_drops"] = record.get("stability_drops", 0) + before - len(final)

    # Evolved hosts: engulfment inside the largest past radius, then adiabatic widening.
    if star.kind in EVOLVED_KINDS and final and grid is not None:
        largest, widening = mass_loss_history(grid, host, star)
        survivors = [p for p in final if p[3] * (1 - p[5]) > 2 * largest]  # provisional tidal margin
        if record is not None:
            record["engulfed"] = record.get("engulfed", 0) + len(final) - len(survivors)
        final = [[p[0], p[1], p[2], p[3] * widening, 0.0, p[5]] for p in survivors]
    current_mass = max(star.mass, 1e-6) if star.kind in EVOLVED_KINDS else host_mass

    inclination = acos(1 - 2 * rng.random()) * 180 / pi
    planets = []
    for index, (population, mass, radius, a, _, e) in enumerate(sorted(final, key=lambda p: p[3])):
        period = DAYS_PER_YEAR * sqrt(a ** 3 / current_mass)
        offset = rng.gauss(0, MUTUAL_INCLINATION_SIGMA_DEG)
        if hot and population == "small":
            offset *= HOT_MUTUAL_INCLINATION_DEG / MUTUAL_INCLINATION_SIGMA_DEG
        planets.append(Planet(tuple(host.id), index, population, mass, radius, a, period, e,
                              inclination + offset, equilibrium_temperature(star, a)))
    return planets


def _crosses(inner, outer):
    first, second = sorted((inner, outer), key=lambda planet: planet[3])
    return first[3] * (1 + first[5]) >= second[3] * (1 - second[5])


def _separated(first, second, star_mass_earth):
    a, b = sorted((first, second), key=lambda planet: planet[3])
    return (mutual_hill_spacing((a[1], a[3]), (b[1], b[3]), star_mass_earth) >= GIANT_CLEARANCE_HILL
            and not _crosses(a, b))


def equilibrium_temperature(star, a_au, albedo=0.3):
    """Planet equilibrium temperature in kelvin (provisional single Bond albedo)."""
    if not star.luminosity or not isfinite(star.luminosity) or a_au <= 0:
        return None
    return 278.6 * star.luminosity ** 0.25 * a_au ** -0.5 * (1 - albedo) ** 0.25


def planets_for_system(seed, members, grid, *, table=None, giant_rate=None, record=None):
    """Planets for every component of one generated system, keyed by host ``Birth.id``."""
    members = sorted(members, key=lambda birth: birth.component)
    result = {}
    for birth in members:
        star = grid.evolve(birth)
        result[birth.id] = planets_for_host(seed, birth, members, star, grid, table=table,
                                            giant_rate=giant_rate, record=record)
    return result


def describe(planet, snow_au=None):
    """Short plain-language class used by postcards.

    Beyond the formation snow line (``snow_au``), planets below giant mass are labelled icy.
    This is a game label: microlensing measures mass ratios, not composition.
    """
    t = planet.equilibrium_k
    climate = ("unknown" if t is None else "scorching" if t > 1000 else "hot" if t > 500 else "warm" if t > 320
               else "temperate" if t >= 200 else "cold")
    icy = snow_au is not None and planet.semimajor_au > snow_au and planet.population != "giant"
    if planet.population == "giant":
        size = "gas giant" if planet.mass_earth >= 0.3 * EARTH_PER_JUPITER else "sub-Saturn"
    elif planet.radius_earth < 1.5:
        size = "icy world" if icy else "rocky planet"
    elif planet.radius_earth < 4.0:
        size = "icy sub-Neptune" if icy else "sub-Neptune"
    else:
        size = "ice giant" if icy else "Neptune-like planet"
    return f"{climate} {size}"
