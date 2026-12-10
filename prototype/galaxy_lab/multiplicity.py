"""Group individually sampled objects into seeded binary and triple systems.

The spatial sampler draws individual objects whose birth-mass distribution is
calibrated against census counts that already include companions. Systems are
formed without adding objects on average. Each sampled object is kept as a
system primary with probability ``primary_probability(mass)``. A kept primary
receives coeval companions at its position. The keep probability is solved so
that kept primaries plus their companions reproduce the original individual
birth-mass distribution in expectation.
"""
from bisect import bisect_right
from dataclasses import dataclass
from functools import lru_cache
from hashlib import blake2b
from math import cos, exp, log, log10, sqrt, tau
from struct import pack

# Primary birth-mass bins for the multiplicity frequency (MF) and the fraction
# of systems with three or more components. 0.075–2 M☉ uses the 20-pc census of
# Kirkpatrick et al. (2024), Table 4, grouped by SystemHierarchy, with each
# system binned by the largest adopted initial mass among its components.
# Brown-dwarf primaries and primaries above 2 M☉ use Duchêne & Kraus (2013),
# Table 1, because the 20-pc census is incomplete for close brown-dwarf pairs
# and for companions of white dwarfs. Quadruples are folded into triples.
MULTIPLICITY_EDGES = (0.01, 0.075, 0.15, 0.30, 0.60, 1.05, 2.0, 8.0, 120.0)
MULTIPLE_FRACTION = (0.22, 0.180, 0.215, 0.283, 0.441, 0.474, 0.65, 0.80)
HIGHER_ORDER_FRACTION = (0.019, 0.012, 0.029, 0.045, 0.137, 0.118, 0.35, 0.50)

# Duchêne & Kraus (2013), Table 1: power-law mass-ratio exponent gamma in
# f(q) ∝ q^gamma. The gaps between their mass ranges take the nearer range.
MASS_RATIO_EDGES = (0.01, 0.1, 0.6, 1.4, 8.0, 120.0)
MASS_RATIO_GAMMA = (4.2, 0.4, 0.3, -0.5, -0.1)
MIN_MASS_RATIO = 0.1
MIN_COMPANION_MASS = 0.01

# Orbital periods in log10(days). Log-normal peaks from Duchêne & Kraus (2013),
# Table 1, given as separations are converted with each system's total mass.
# Solar-type stars use the Raghavan et al. (2010) peak of about 300 years
# (log P ≈ 5.03) with the Duchêne & Kraus width. Their intermediate- and
# high-mass forms are bimodal or peaked plus flat, with no widths published;
# the widths below are provisional model choices.
LOG_P_RANGE = (-0.3, 8.0)
AU_PER_PC = 206264.806
DAYS_PER_YEAR = 365.25


@dataclass(frozen=True, slots=True)
class PeriodMode:
    weight: float
    peak_au: float | None = None
    log_p_mean: float | None = None
    sigma: float | None = None
    flat: tuple[float, float] | None = None


PERIOD_EDGES = (0.01, 0.1, 0.6, 1.5, 8.0, 120.0)
PERIOD_MODES = (
    (PeriodMode(1.0, peak_au=4.5, sigma=0.5),),
    (PeriodMode(1.0, peak_au=5.3, sigma=1.3),),
    (PeriodMode(1.0, log_p_mean=5.03, sigma=2.3),),
    (PeriodMode(0.5, log_p_mean=1.0, sigma=0.5), PeriodMode(0.5, peak_au=350.0, sigma=1.0)),
    (PeriodMode(0.5, log_p_mean=0.7, sigma=0.3), PeriodMode(0.5, flat=(0.3, 7.0))),
)
SOLVER_BINS = 480
MAX_ORBIT_ATTEMPTS = 16


@dataclass(frozen=True, slots=True)
class Orbit:
    """Orbit of one component, or of an inner pair, about its host."""
    host: tuple[int, ...]
    period_days: float
    semimajor_au: float
    eccentricity: float


@dataclass(frozen=True, slots=True)
class SystemPlan:
    masses: tuple[float, ...]
    orbits: tuple[Orbit, ...]  # orbits[k - 1] belongs to component k

    @property
    def size(self):
        return len(self.masses)


def _bin(edges, mass):
    return min(len(edges) - 2, max(0, bisect_right(edges, mass) - 1))


def multiplicity(mass):
    index = _bin(MULTIPLICITY_EDGES, mass)
    return MULTIPLE_FRACTION[index], HIGHER_ORDER_FRACTION[index]


def companions_per_primary(mass):
    multiple, higher = multiplicity(mass)
    return multiple + higher


def mass_ratio_bounds(mass):
    return max(MIN_MASS_RATIO, MIN_COMPANION_MASS / mass), 1.0


def mass_ratio_cdf(q, mass):
    lower, _ = mass_ratio_bounds(mass)
    if q <= lower:
        return 0.0
    if q >= 1.0:
        return 1.0
    gamma = MASS_RATIO_GAMMA[_bin(MASS_RATIO_EDGES, mass)]
    if gamma == -1:
        return log(q / lower) / -log(lower)
    exponent = gamma + 1
    return (q ** exponent - lower ** exponent) / (1 - lower ** exponent)


def sample_mass_ratio(mass, u):
    lower, _ = mass_ratio_bounds(mass)
    if lower >= 1.0:
        return 1.0
    gamma = MASS_RATIO_GAMMA[_bin(MASS_RATIO_EDGES, mass)]
    if gamma == -1:
        return lower * exp(u * -log(lower))
    exponent = gamma + 1
    return (lower ** exponent + u * (1 - lower ** exponent)) ** (1 / exponent)


@lru_cache(maxsize=1)
def _keep_table():
    """Solve the primary keep probability per log-mass bin, from high mass down.

    Companions are always lighter than their primary, so the companion density in a
    bin depends only on kept primaries at equal or higher mass. Twins can land in
    their primary's own bin; that term is solved in closed form.
    """
    from .model import IMF_EDGES, imf_cdf

    low, high = log10(IMF_EDGES[0]), log10(IMF_EDGES[-1])
    edges = [10 ** (low + (high - low) * i / SOLVER_BINS) for i in range(SOLVER_BINS + 1)]
    edges[0], edges[-1] = IMF_EDGES[0], IMF_EDGES[-1]
    objects = [imf_cdf(b) - imf_cdf(a) for a, b in zip(edges, edges[1:])]
    incoming = [0.0] * SOLVER_BINS
    keep = [1.0] * SOLVER_BINS
    for j in range(SOLVER_BINS - 1, -1, -1):
        if objects[j] <= 0:
            continue
        centre = sqrt(edges[j] * edges[j + 1])
        rate = companions_per_primary(centre)
        shares = []
        for i in range(j + 1):
            share = (mass_ratio_cdf(min(1.0, edges[i + 1] / centre), centre)
                     - mass_ratio_cdf(edges[i] / centre, centre))
            shares.append(share)
        self_share = rate * shares[j]
        kept = (objects[j] - incoming[j]) / (1 + self_share)
        if kept < 0:
            raise ValueError(f"companions exceed the sampled objects near {centre:.3g} M☉")
        keep[j] = kept / objects[j]
        for i in range(j):
            incoming[i] += kept * rate * shares[i]
    return tuple(edges), tuple(keep)


def primary_probability(mass):
    edges, keep = _keep_table()
    return keep[_bin(edges, mass)]


def expected_systems_per_object():
    from .model import IMF_EDGES, imf_cdf

    edges, keep = _keep_table()
    return sum((imf_cdf(b) - imf_cdf(a)) * p for a, b, p in zip(edges, edges[1:], keep)) / (
        imf_cdf(IMF_EDGES[-1]) - imf_cdf(IMF_EDGES[0]))


def _uniform(key, stage, index):
    digest = blake2b(pack(">Q", index) + b"system:" + stage, key=key, digest_size=8).digest()
    return (int.from_bytes(digest, "big") >> 11) * 2.0 ** -53


def _normal(key, stage, index):
    u = 1.0 - _uniform(key, stage + b":u", index)
    v = _uniform(key, stage + b":v", index)
    return sqrt(-2 * log(u)) * cos(tau * v)


def _radius_au(mass):
    # Rough zero-age main-sequence radius, only used to avoid contact orbits.
    radius_solar = max(0.1, mass ** 0.8 if mass < 1 else mass ** 0.57)
    return radius_solar / 215.03


def _log_period(primary_mass, total_mass, key, stage, index):
    modes = PERIOD_MODES[_bin(PERIOD_EDGES, primary_mass)]
    pick = _uniform(key, stage + b":mode", index)
    for mode in modes:
        if pick < mode.weight:
            break
        pick -= mode.weight
    if mode.flat is not None:
        lo, hi = mode.flat
        value = lo + (hi - lo) * _uniform(key, stage + b":flat", index)
    else:
        mean = mode.log_p_mean
        if mean is None:
            mean = log10(DAYS_PER_YEAR * sqrt(mode.peak_au ** 3 / total_mass))
        value = mean + mode.sigma * _normal(key, stage, index)
    return min(LOG_P_RANGE[1], max(LOG_P_RANGE[0], value))


def semimajor_au(period_days, total_mass):
    return (total_mass * (period_days / DAYS_PER_YEAR) ** 2) ** (1 / 3)


def _eccentricity(period_days, key, stage, index):
    # Moe & Di Stefano (2017): small eccentricities below 20 days and a thermal
    # distribution at long periods. Their upper envelope limits short periods.
    if period_days <= 2.0:
        return 0.0
    limit = 1 - (period_days / 2.0) ** (-2 / 3)
    if period_days < 20.0:
        limit = min(limit, 0.4)
    limit = min(limit, 0.95)
    return limit * sqrt(_uniform(key, stage + b":e", index))


def _pair_orbit(host, primary_mass, masses, key, stage, index):
    total = sum(masses)
    contact = 2 * sum(_radius_au(m) for m in masses)
    for attempt in range(MAX_ORBIT_ATTEMPTS):
        tag = stage + pack(">B", attempt)
        period = 10 ** _log_period(primary_mass, total, key, tag, index)
        eccentricity = _eccentricity(period, key, tag, index)
        axis = semimajor_au(period, total)
        if axis * (1 - eccentricity) > contact:
            return Orbit(host, period, axis, eccentricity)
    axis = contact * 1.05
    period = DAYS_PER_YEAR * sqrt(axis ** 3 / total)
    return Orbit(host, period, axis, 0.0)


def mardling_aarseth_limit(outer_mass_ratio, outer_eccentricity):
    """Minimum outer/inner semimajor-axis ratio for a stable coplanar triple."""
    return (2.8 * (1 + outer_mass_ratio) ** 0.4 * (1 + outer_eccentricity) ** 0.4
            * (1 - outer_eccentricity) ** -1.2)


def system_plan(mass, key, index):
    """Return the system for a primary, or None if this object is absorbed as a companion slot."""
    if _uniform(key, b"keep", index) >= primary_probability(mass):
        return None
    multiple, higher = multiplicity(mass)
    draw = _uniform(key, b"order", index)
    size = 3 if draw < higher else 2 if draw < multiple else 1
    if size == 1:
        return SystemPlan((mass,), ())
    masses = [mass]
    for component in range(1, size):
        q = sample_mass_ratio(mass, _uniform(key, b"q" + pack(">B", component), index))
        masses.append(max(MIN_COMPANION_MASS, q * mass))
    inner = _pair_orbit((0,), mass, masses[:2], key, b"inner", index)
    if size == 2:
        return SystemPlan(tuple(masses), (inner,))
    outer_ratio = masses[2] / (masses[0] + masses[1])
    for attempt in range(MAX_ORBIT_ATTEMPTS):
        outer = _pair_orbit((0, 1), mass, masses, key, b"outer" + pack(">B", attempt), index)
        if outer.semimajor_au >= inner.semimajor_au * mardling_aarseth_limit(outer_ratio, outer.eccentricity):
            break
    else:
        axis = 1.05 * inner.semimajor_au * mardling_aarseth_limit(outer_ratio, outer.eccentricity)
        outer = Orbit((0, 1), DAYS_PER_YEAR * sqrt(axis ** 3 / sum(masses)), axis, outer.eccentricity)
    return SystemPlan(tuple(masses), (inner, outer))


def triple_is_stable(plan):
    if plan.size < 3:
        return True
    inner, outer = plan.orbits
    ratio = plan.masses[2] / (plan.masses[0] + plan.masses[1])
    return outer.semimajor_au >= inner.semimajor_au * mardling_aarseth_limit(ratio, outer.eccentricity)
