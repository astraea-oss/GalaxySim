"""Phase 4b: outer planetary systems, wide giants, circumbinary bodies and planetesimal belts.

Everything here comes from seeded streams separate from Phase 4a, keyed by host and galaxy
seed, so every 4a planet keeps its orbit and properties. New planets are placed around the
frozen 4a planets in the birth frame (before any stellar mass loss), then evolved hosts
engulf and widen them with the same rule as 4a.

Cold planets (M < 30 M⊕, periods beyond the 4a small-planet limit) follow the Suzuki et al.
(2016) microlensing mass-ratio function in its measured coordinates. An intrinsic power law
in a maps to the same power law in projected separation s = r⊥ / R_E, so the intrinsic
normalisation is the published A divided by the mean projection-and-lens-geometry factor
E[(R_E / R_E,ref · a / r⊥)^m]. R_E,ref = 3.5 au (M★/M☉)^½ is the Einstein radius for a lens
at 5.5 kpc and a source at 8 kpc; lens distances are spread over 4–7 kpc (provisional).
Hosts of any mass use the same rate in q and a / R_E,ref, with no extra host-mass factor.

Wide giants (30–300 au) continue the 4a Fulton et al. (2021) shape with the 4a
normalisation. Circumbinary planets orbit pairs closer than 1 au (provisional rates, see
the spec).
"""
from dataclasses import dataclass, field
from functools import lru_cache
from hashlib import blake2b
from math import acos, cos, exp, inf, log, pi, sin, sqrt
from random import Random
from struct import pack

from . import planets as p4a
from .belts import (DEFAULT_SCENARIO, belt_key, build_belt, chaotic_zone, draw_main_belt, sample_initial_mass, sculpt,
                    snow_line_au)
from .planets import (DAYS_PER_YEAR, EARTH_PER_SUN, EVOLVED_KINDS, GIANT_A_RANGE, GIANT_CLEARANCE_HILL,
                      GIANT_METALLICITY_SLOPE,
                      GIANT_ECCENTRICITY_BETA, MAX_PLACEMENT_ATTEMPTS, MIN_HILL_SPACING, MIN_PERIOD_RATIO,
                      MUTUAL_INCLINATION_SIGMA_DEG, NO_PLANET_KINDS, SMALL_ECCENTRICITY_SIGMA, Planet,
                      calibration, draw_giants, draw_small, giant_density, giant_host_weight, giant_radius,
                      holman_wiegert_s_type, host_suppressed, m_to_fgk, mass_loss_history, microlensing_range_au,
                      mutual_hill_spacing, poisson, sample_giant_mass, small_period_limit, stability_limits)

OUTER_MODEL_VERSION = 1

# Suzuki et al. (2016), Table 4, combined fit with the break fixed: planets per star per dex².
SUZUKI = {"A": 0.61, "q_break": 1.7e-4, "n": -0.93, "p": 0.6, "m": 0.49}
COLD_Q_MIN = 3e-6  # about 1 M⊕ around the Sun; below q = 1e-5 the rate is an extrapolation
COLD_MAX_EARTH = 30.0  # cold planets are below 30 M⊕; above it they are giants
# Around M dwarfs the same function continues above 30 M⊕ as giants, up to a generation cut at
# q = 0.02 (Poleski's counting window reaches 0.033 ≈ 17 M_J; Zhang 2025 finds a deficit near
# q ≈ 0.02–0.05). Weighted by 1 − m_to_fgk(M★): all of it at ≤ 0.6 M☉, none at ≥ 0.8 M☉.
MICROLENSING_GIANT_Q_MAX = 0.02
COLD_OUTER_SNOW = 10.0  # baseline outer limit in formation snow-line units (provisional)
COLD_ECCENTRICITY_SIGMA = 0.05  # provisional
EINSTEIN_REF_AU = 3.5  # R_E for 1 M☉, D_L = 5.5 kpc, D_S = 8 kpc
LENS_DISTANCE_KPC = (4.0, 7.0)
SOURCE_DISTANCE_KPC = 8.0
SCHWARZSCHILD_4GM_AU = 3.948e-8  # 4GM☉/c² in au
KPC_AU = 2.06265e8

WIDE_GIANT_RANGE = (30.0, 300.0)
CIRCUMBINARY_MAX_AU = 1.0
# Same small-planet rate as single stars: Armstrong et al. (2014) find circumbinary planets
# common, with only the largest (> 10 R⊕) rarer than around single stars.
CIRCUMBINARY_SMALL_FRACTION = 1.0
CAVITY_EDGE = (1.1, 1.5)  # parking range in units of the critical circumbinary semimajor axis
WARM_BELT_PROBABILITY = 1 / 3  # provisional birth probability (see _place_belts)


# --- Lens geometry ---------------------------------------------------------------------

def einstein_radius_au(lens_mass, lens_kpc, source_kpc=SOURCE_DISTANCE_KPC):
    return sqrt(SCHWARZSCHILD_4GM_AU * lens_mass * lens_kpc * (1 - lens_kpc / source_kpc) * KPC_AU)


def projection_factor(u_cos_i, u_phase):
    """r⊥ / a for a circular orbit seen at a random orientation and phase."""
    phase = 2 * pi * u_phase
    return sqrt(cos(phase) ** 2 + (u_cos_i * sin(phase)) ** 2)


@lru_cache(maxsize=None)
def geometry_factor(m=SUZUKI["m"], samples=200_000):
    """E[(h / g)^m]: h = R_E / R_E,ref from the lens-distance spread, g = r⊥ / a."""
    rng = Random(b"microlensing geometry")
    total = 0.0
    for _ in range(samples):
        lens = LENS_DISTANCE_KPC[0] + rng.random() * (LENS_DISTANCE_KPC[1] - LENS_DISTANCE_KPC[0])
        h = einstein_radius_au(1.0, lens) / EINSTEIN_REF_AU
        g = max(projection_factor(rng.random(), rng.random()), 1e-6)
        total += (h / g) ** m
    return total / samples


def einstein_scale_au(host_mass):
    return EINSTEIN_REF_AU * sqrt(host_mass)


def draw_projected_separation(rng, a_au, host_mass):
    """Projected separation in Einstein radii for one random lens geometry."""
    lens = LENS_DISTANCE_KPC[0] + rng.random() * (LENS_DISTANCE_KPC[1] - LENS_DISTANCE_KPC[0])
    return a_au * projection_factor(rng.random(), rng.random()) / einstein_radius_au(host_mass, lens)


# --- Cold-planet occurrence --------------------------------------------------------------

def _q_segments(q_low, q_high):
    """[(low, high, exponent)] of the broken power law in q / q_break."""
    q_break = SUZUKI["q_break"]
    segments = []
    if q_low < q_break:
        segments.append((q_low, min(q_high, q_break), SUZUKI["p"]))
    if q_high > q_break:
        segments.append((max(q_low, q_break), q_high, SUZUKI["n"]))
    return [s for s in segments if s[1] > s[0]]


def _power_integral(low, high, exponent):
    """∫ x^k d log10 x."""
    if abs(exponent) < 1e-12:
        return (log(high) - log(low)) / log(10)
    return (high ** exponent - low ** exponent) / (exponent * log(10))


def cold_rate(host_mass, a_low, a_high, q_low=COLD_Q_MIN, q_high=None):
    """Expected cold planets per host in [a_low, a_high] au and [q_low, q_high]."""
    if q_high is None:
        q_high = COLD_MAX_EARTH / (host_mass * EARTH_PER_SUN)
    if a_high <= a_low or q_high <= q_low:
        return 0.0
    q_break, m = SUZUKI["q_break"], SUZUKI["m"]
    q_part = sum(_power_integral(lo / q_break, hi / q_break, k) for lo, hi, k in _q_segments(q_low, q_high))
    scale = einstein_scale_au(host_mass)
    a_part = _power_integral(a_low / scale, a_high / scale, m)
    return SUZUKI["A"] / geometry_factor() * q_part * a_part


def sample_q(rng, q_low, q_high):
    q_break = SUZUKI["q_break"]
    segments = _q_segments(q_low, q_high)
    weights = [_power_integral(lo / q_break, hi / q_break, k) for lo, hi, k in segments]
    u = rng.random() * sum(weights)
    for (lo, hi, k), weight in zip(segments, weights):
        if u <= weight:
            x0, x1 = (lo / q_break) ** k, (hi / q_break) ** k
            return q_break * (x0 + rng.random() * (x1 - x0)) ** (1 / k)
        u -= weight
    return q_high


def sample_power_a(rng, a_low, a_high, m=SUZUKI["m"]):
    y0, y1 = a_low ** m, a_high ** m
    return (y0 + rng.random() * (y1 - y0)) ** (1 / m)


def period_axis(host_mass, period_days):
    return (host_mass * (period_days / DAYS_PER_YEAR) ** 2) ** (1 / 3)


# --- Wide giants -----------------------------------------------------------------------

def _shape_integral(low, high, steps=2000):
    ln_low, ln_high = log(low), log(high)
    width = (ln_high - ln_low) / steps
    return sum(giant_density(exp(ln_low + (i + 0.5) * width)) * width for i in range(steps))


@lru_cache(maxsize=1)
def wide_giant_ratio():
    """Expected wide (30–300 au) giants relative to the 4a giants (0.03–30 au), same host."""
    return _shape_integral(*WIDE_GIANT_RANGE) / _shape_integral(*GIANT_A_RANGE)


def sample_wide_a(rng, low, high, steps=400):
    ln_low, ln_high = log(low), log(high)
    width = (ln_high - ln_low) / steps
    weights = [giant_density(exp(ln_low + (i + 0.5) * width)) for i in range(steps)]
    u = rng.random() * sum(weights)
    for i, weight in enumerate(weights):
        if u <= weight:
            return exp(ln_low + (i + rng.random()) * width)
        u -= weight
    return high


# --- Placement -------------------------------------------------------------------------

@dataclass
class Body:
    population: str  # "small", "giant", "cold"
    mass: float  # M⊕
    radius: float  # R⊕
    a: float  # au, birth frame
    e: float
    frozen: bool = False  # a 4a planet
    source: object = None  # the 4a Planet


def _crosses(inner, outer):
    first, second = sorted((inner, outer), key=lambda body: body.a)
    return first.a * (1 + first.e) >= second.a * (1 - second.e)


def fits(candidate, placed, star_mass_earth, allowed):
    """4a spacing rules plus the host's dynamical range on pericentre and apocentre."""
    if candidate.a * (1 - candidate.e) < allowed[0] or candidate.a * (1 + candidate.e) > allowed[1]:
        return False
    for other in placed:
        inner, outer = sorted((candidate, other), key=lambda body: body.a)
        if (outer.a / inner.a) ** 1.5 < MIN_PERIOD_RATIO:
            return False
        spacing = mutual_hill_spacing((inner.mass, inner.a), (outer.mass, outer.a), star_mass_earth)
        giant = inner.population == "giant" or outer.population == "giant"
        if spacing < (GIANT_CLEARANCE_HILL if giant else MIN_HILL_SPACING) or _crosses(inner, outer):
            return False
    return True


def place(rng, candidates, placed, host_mass, allowed, redraw, record, label):
    """Insert candidate bodies, redrawing a body's orbit up to MAX_PLACEMENT_ATTEMPTS times."""
    star_mass_earth = host_mass * EARTH_PER_SUN
    for body in candidates:
        _count(record, f"{label}_proposed")
        for _attempt in range(MAX_PLACEMENT_ATTEMPTS):
            if fits(body, placed, star_mass_earth, allowed):
                placed.append(body)
                _count(record, f"{label}_placed")
                break
            body.a = redraw(rng)
        else:
            _count(record, f"{label}_dropped")


def _count(record, key, amount=1):
    if record is not None:
        record[key] = record.get(key, 0) + amount


def rayleigh(rng, sigma, cap=0.3):
    return min(cap, sigma * sqrt(-2 * log(1 - rng.random())))


def outer_key(seed, host_id, stream):
    return blake2b(pack(">Q", seed % 2**64) + repr(tuple(host_id)).encode(), person=stream,
                   digest_size=16).digest()


def cold_candidates(rng, host_mass, a_low, a_high, record=None):
    q_high = COLD_MAX_EARTH / (host_mass * EARTH_PER_SUN)
    count = poisson(cold_rate(host_mass, a_low, a_high, COLD_Q_MIN, q_high), rng)
    bodies = []
    for _ in range(count):
        q = sample_q(rng, COLD_Q_MIN, q_high)
        mass = q * host_mass * EARTH_PER_SUN
        bodies.append(Body("cold", mass, giant_radius(mass, rng), sample_power_a(rng, a_low, a_high),
                           rayleigh(rng, COLD_ECCENTRICITY_SIGMA)))
    return bodies


def microlensing_giant_candidates(rng, host_mass, a_low, a_high, weight, feh=0.0):
    """Suzuki giants above 30 M⊕, with the Johnson et al. (2010) metallicity factor 10^(1.2 [Fe/H]).

    The factor averages close to 1 over local stars, so the microlensing normalisation is kept.
    """
    q_low = COLD_MAX_EARTH / (host_mass * EARTH_PER_SUN)
    if weight <= 0 or q_low >= MICROLENSING_GIANT_Q_MAX:
        return []
    bodies = []
    rate = weight * 10 ** (GIANT_METALLICITY_SLOPE * feh) * cold_rate(host_mass, a_low, a_high, q_low,
                                                                       MICROLENSING_GIANT_Q_MAX)
    for _ in range(poisson(rate, rng)):
        mass = sample_q(rng, q_low, MICROLENSING_GIANT_Q_MAX) * host_mass * EARTH_PER_SUN
        bodies.append(Body("giant", mass, giant_radius(mass, rng), sample_power_a(rng, a_low, a_high),
                           rng.betavariate(*GIANT_ECCENTRICITY_BETA)))
    return bodies


def wide_candidates(rng, host_mass, feh, a_high):
    low, high = WIDE_GIANT_RANGE[0], min(WIDE_GIANT_RANGE[1], a_high)
    if high <= low:
        return [], (low, high)
    fraction = _shape_integral(low, high) / _shape_integral(*WIDE_GIANT_RANGE)
    rate = calibration()["giant_rate"] * giant_host_weight(host_mass, feh) * wide_giant_ratio() * fraction
    bodies = []
    for _ in range(poisson(rate, rng)):
        mass = sample_giant_mass(rng.random())
        bodies.append(Body("giant", mass, giant_radius(mass, rng), sample_wide_a(rng, low, high),
                           rng.betavariate(*GIANT_ECCENTRICITY_BETA)))
    return bodies, (low, high)


def add_outer_planets(rng, placed, host_mass, feh, primary_mass, allowed, cold_outer, record, prefix="",
                      microlensing_giants=False):
    """Wide giants first (rarer, more massive), then microlensing giants, then cold planets."""
    snow = snow_line_au(host_mass)
    wide, (w_low, w_high) = wide_candidates(rng, host_mass, feh, allowed[1])
    place(rng, wide, placed, host_mass, allowed, lambda r: sample_wide_a(r, w_low, w_high), record,
          prefix + "wide_giant")
    a_low = max(period_axis(host_mass, small_period_limit(primary_mass)), allowed[0])
    a_high = min(cold_outer * snow, allowed[1])
    if microlensing_giants:
        g_low, g_high = microlensing_range_au(host_mass)
        g_low, g_high = max(g_low, allowed[0]), min(g_high, allowed[1])
        if g_high > g_low:
            weight = 1 - m_to_fgk(host_mass)
            place(rng, microlensing_giant_candidates(rng, host_mass, g_low, g_high, weight, feh), placed, host_mass,
                  allowed, lambda r: sample_power_a(r, g_low, g_high), record, prefix + "microlensing_giant")
    if a_high > a_low:
        place(rng, cold_candidates(rng, host_mass, a_low, a_high, record), placed, host_mass, allowed,
              lambda r: sample_power_a(r, a_low, a_high), record, prefix + "cold")


# --- Hosts -----------------------------------------------------------------------------

def holman_wiegert_p_type(binary_au, eccentricity, mu):
    """Critical circumbinary semimajor axis (Holman & Wiegert 1999, Eq. 3)."""
    mu = min(0.5, max(0.1, mu))
    e = min(0.7, eccentricity)
    return binary_au * (1.60 + 5.10 * e - 2.22 * e * e + 4.12 * mu - 4.27 * e * mu - 5.09 * mu * mu
                        + 4.61 * e * e * mu * mu)


@dataclass
class Host:
    components: tuple
    allowed: tuple  # (floor, ceiling) in au around this host
    birth_mass: float
    lead: object  # Birth of the lowest component
    shared: bool = False
    floor_evolved: float = 0.0  # 2× the largest past stellar radius, birth frame
    widening: float = 1.0  # adiabatic orbit widening from stellar mass loss


def dynamical_hosts(members):
    """Every orbit centre in the system: each star, a close or inner pair, the whole triple."""
    ordered = sorted(members, key=lambda birth: birth.component)
    masses = [birth.initial_mass for birth in ordered]
    limits = stability_limits(ordered)
    hosts = [Host((birth.component,), (0.0, limits[birth.component][0]), birth.initial_mass, birth)
             for birth in ordered]
    if len(ordered) >= 2:
        inner = ordered[1].orbit
        pair_mass = masses[0] + masses[1]
        floor = holman_wiegert_p_type(inner.semimajor_au, inner.eccentricity, min(masses[:2]) / pair_mass)
        ceiling = inf
        if len(ordered) == 3:
            outer = ordered[2].orbit
            ceiling = holman_wiegert_s_type(outer.semimajor_au, outer.eccentricity, masses[2] / sum(masses))
        hosts.append(Host((0, 1), (floor, ceiling), pair_mass, ordered[0], True))
    if len(ordered) == 3:
        outer = ordered[2].orbit
        mu = min(masses[2], masses[0] + masses[1]) / sum(masses)
        hosts.append(Host((0, 1, 2), (holman_wiegert_p_type(outer.semimajor_au, outer.eccentricity, mu), inf),
                          sum(masses), ordered[0], True))
    return hosts


def _eligible(birth, star):
    return star.kind not in NO_PLANET_KINDS and birth.initial_mass >= 0.075


@dataclass
class HostBodies:
    host: tuple
    planets: list = field(default_factory=list)
    belts: list = field(default_factory=list)


_HISTORY = {}


def past_radius_and_widening(grid, birth, star):
    key = (id(grid), birth)
    if key not in _HISTORY:
        if len(_HISTORY) > 50_000:
            _HISTORY.clear()
        _HISTORY[key] = mass_loss_history(grid, birth, star)
    return _HISTORY[key]


def _to_planets(host_id, bodies, start_index, luminosity, current_mass, widening, plane, rng):
    planets = []
    for offset, body in enumerate(sorted(bodies, key=lambda b: b.a)):
        a = body.a * widening
        period = DAYS_PER_YEAR * sqrt(a ** 3 / current_mass)
        temperature = (278.6 * luminosity ** 0.25 * a ** -0.5 * 0.7 ** 0.25) if luminosity else None
        tilt = plane + rng.gauss(0, MUTUAL_INCLINATION_SIGMA_DEG)
        planets.append(Planet(tuple(host_id), start_index + offset, body.population, body.mass, body.radius, a,
                              period, body.e, tilt, temperature))
    return planets


def system_bodies(seed, members, grid, *, scenario=DEFAULT_SCENARIO, cold_outer=COLD_OUTER_SNOW,
                  warm_belt_probability=WARM_BELT_PROBABILITY, radius_factor=1.0, belt_mass_index=0.0, history=True,
                  record=None):
    """Planets and belts for every orbit centre of one system, keyed by component tuple."""
    ordered = sorted(members, key=lambda birth: birth.component)
    stars = {birth.component: grid.evolve(birth) for birth in ordered}
    hosts = dynamical_hosts(ordered)
    result = {}
    birth_frame = {}  # host components -> placed Body list (birth frame)

    # Circumstellar hosts: frozen 4a planets plus new outer planets.
    for host in hosts[:len(ordered)]:
        birth = host.lead
        star = stars[birth.component]
        entry = HostBodies(host.components)
        result[host.components] = entry
        if not _eligible(birth, star):
            birth_frame[host.components] = []
            continue
        final_4a = p4a.planets_for_host(seed, birth, ordered, star, grid)
        frozen = [Body(p.population, p.mass_earth, p.radius_earth, p.semimajor_au, p.eccentricity, True, p)
                  for p in p4a.planets_for_host(seed, birth, ordered, star, None)]
        placed = list(frozen)
        rng = Random(outer_key(seed, birth.id, b"outer planets"))
        if not host_suppressed(seed, birth, ordered):
            add_outer_planets(rng, placed, birth.initial_mass, birth.feh, birth.initial_mass, host.allowed,
                              cold_outer, record, microlensing_giants=True)
        new = [body for body in placed if not body.frozen]
        widening, floor = 1.0, 0.0
        if star.kind in EVOLVED_KINDS:
            largest, widening = past_radius_and_widening(grid, birth, star)
            floor = 2 * largest
            survivors = [body for body in new if body.a * (1 - body.e) > floor]
            _count(record, "outer_engulfed", len(new) - len(survivors))
            new = survivors
        current_mass = max(star.mass, 1e-6) if star.kind in EVOLVED_KINDS else birth.initial_mass
        plane = final_4a[0].inclination_deg if final_4a else acos(1 - 2 * rng.random()) * 180 / pi
        entry.planets = final_4a + _to_planets(birth.id, new, len(final_4a), star.luminosity, current_mass,
                                               widening, plane, rng)
        birth_frame[host.components] = [body for body in placed if body.frozen or body in new]
        host.floor_evolved, host.widening = floor, widening

    # Shared hosts: circumbinary planets around close pairs.
    for host in hosts[len(ordered):]:
        entry = HostBodies(host.components)
        result[host.components] = entry
        components = [stars[c] for c in host.components]
        births = [b for b in ordered if b.component in host.components]
        placed = []
        if (host.components == (0, 1) and ordered[1].orbit.semimajor_au < CIRCUMBINARY_MAX_AU
                and _eligible(host.lead, stars[0]) and all(s.kind not in NO_PLANET_KINDS for s in components)):
            placed = circumbinary_planets(seed, host, ordered, record, cold_outer)
        widening, floor = _shared_evolution(grid, births, components)
        survivors = [body for body in placed if body.a * (1 - body.e) > floor]
        current_mass = sum(max(s.mass, 1e-6) if s.kind in EVOLVED_KINDS else b.initial_mass
                           for s, b in zip(components, births))
        luminosity = sum(s.luminosity or 0.0 for s in components)
        rng = Random(outer_key(seed, host.lead.id, b"cb plane"))
        plane = acos(1 - 2 * rng.random()) * 180 / pi
        host_id = (*host.lead.system_id, "+".join(map(str, host.components)))
        entry.planets = _to_planets(host_id, survivors, 0, luminosity, current_mass, widening, plane, rng)
        birth_frame[host.components] = survivors
        host.floor_evolved, host.widening = floor, widening

    events = None
    if history:  # Phase 4d: giant instabilities, worked out from the planets before belts are built
        from .histories import instabilities
        events = instabilities(seed, ordered, result)
    _place_belts(seed, ordered, stars, hosts, birth_frame, result, scenario, warm_belt_probability, radius_factor,
                 belt_mass_index, record, events)
    return result


def _shared_evolution(grid, births, stars):
    largest, initial, current = 0.0, 0.0, 0.0
    for birth, star in zip(births, stars):
        initial += birth.initial_mass
        if star.kind in EVOLVED_KINDS:
            past, _ = past_radius_and_widening(grid, birth, star)
            largest = max(largest, past)
            current += max(star.mass, 1e-6)
        else:
            current += birth.initial_mass
    return initial / current, 2 * largest


def circumbinary_planets(seed, host, ordered, record, cold_outer):
    """Planets around a close pair: single-star draws scaled to the pair, outside the P-type limit.

    Planets drawn inside the stability limit are not lost: migrating circumbinary planets stall
    at the edge of the binary's cleared cavity, which is why the Kepler circumbinary planets sit
    at about 1.1–1.5 times the critical semimajor axis (Welsh et al. 2014; Pierens & Nelson 2013).
    Those draws are parked there on near-circular orbits.
    """
    rng = Random(outer_key(seed, host.lead.id, b"circumbinary"))
    primary = ordered[0]
    pair_mass = host.birth_mass
    placed = []
    small = [Body("small", mass, radius, period_axis(pair_mass, period), rayleigh(rng, SMALL_ECCENTRICITY_SIGMA))
             for radius, period, mass, _ in draw_small(rng, primary.initial_mass)
             if rng.random() < CIRCUMBINARY_SMALL_FRACTION]
    giants = [Body("giant", mass, giant_radius(mass, rng), a, rng.betavariate(*GIANT_ECCENTRICITY_BETA))
              for mass, a in draw_giants(rng, pair_mass, primary.feh)]
    floor = host.allowed[0]
    park = lambda r: floor * (CAVITY_EDGE[0] + r.random() * (CAVITY_EDGE[1] - CAVITY_EDGE[0]))
    star_mass_earth = pair_mass * EARTH_PER_SUN
    for body in sorted(giants, key=lambda b: -b.mass) + small:
        _count(record, f"circumbinary_{body.population}_proposed")
        parked = body.a * (1 - body.e) < floor * CAVITY_EDGE[0]
        if parked:
            body.a, body.e = park(rng), rayleigh(rng, SMALL_ECCENTRICITY_SIGMA)
            _count(record, f"circumbinary_{body.population}_parked")
        for _attempt in range(MAX_PLACEMENT_ATTEMPTS if parked else 1):
            if fits(body, placed, star_mass_earth, host.allowed):
                placed.append(body)
                _count(record, f"circumbinary_{body.population}_placed")
                break
            body.a = park(rng)
    add_outer_planets(rng, placed, pair_mass, primary.feh, primary.initial_mass, host.allowed, cold_outer,
                      record, "circumbinary_")
    return placed


def _place_belt(seed, birth, kind, annulus, initial, hosts, stars, birth_frame, result, taken, age_myr, scenario,
                record, events=None):
    """Put one reservoir drawn by ``birth`` on the orbit centre where most of it survives.

    ``annulus(host)`` gives the birth-frame inner and outer radius around that host. A shared
    pair or triple takes one reservoir of each kind, drawn from its lead star. After sculpting
    and choosing the host, a surviving annulus that overlaps a belt already on that host is
    suppressed as a duplicate of it (the first belt keeps its mass and edges).
    """
    options = []
    for host in hosts:
        if birth.component not in host.components or (host.components, kind) in taken:
            continue
        if host.shared and (host.lead.component != birth.component
                            or any(stars[c].kind in NO_PLANET_KINDS for c in host.components)):
            continue
        inner, outer = annulus(host)
        allowed = (max(host.allowed[0], host.floor_evolved), host.allowed[1])
        blocked = [chaotic_zone(body.a, body.e, body.mass / (host.birth_mass * EARTH_PER_SUN))
                   for body in birth_frame.get(host.components, [])]
        shaped = sculpt(inner, outer, allowed, blocked)
        if shaped:
            options.append((shaped[2], host, shaped))
    if not options:
        _count(record, f"{kind}_belts_removed")
        return
    _, host, (low, high, fraction) = max(options, key=lambda item: item[0])
    if any(b.inner_au / host.widening < high and b.outer_au / host.widening > low
           for b in result[host.components].belts):
        _count(record, f"{kind}_belts_duplicate")
        return
    if host.shared:
        taken.add((host.components, kind))
    _count(record, f"{kind}_belts_kept")
    event = (events or {}).get(host.components)
    extra_loss = event.depletion if event and low >= event.edge_au / host.widening else 1.0
    if extra_loss > 1:
        _count(record, "belts_depleted")
    result[host.components].belts.append(_belt(seed, host, kind, low, high, initial * fraction, stars, None,
                                               age_myr, scenario, extra_loss))


def _place_belts(seed, ordered, stars, hosts, birth_frame, result, scenario, warm_belt_probability, radius_factor,
                 belt_mass_index, record, events=None):
    age_myr = ordered[0].age_gyr * 1000
    taken = set()
    eligible = [birth for birth in ordered if _eligible(birth, stars[birth.component])]
    for birth in eligible:
        radius, initial = draw_main_belt(seed, birth.id, scenario, radius_factor)
        initial *= birth.initial_mass ** belt_mass_index  # sensitivity option; the published fit has none
        _place_belt(seed, birth, "main", lambda host: (0.75 * radius, 1.25 * radius), initial, hosts, stars,
                    birth_frame, result, taken, age_myr, scenario, record, events)
    # Second, warm belts centred on the formation snow line, drawn independently for a share of
    # stars. Motivation, not measurement: two-component discs are 74 of 225 Spitzer excess sources
    # (32.9%) or 74 of 174 with cold dust (42.5%) in Ballering et al. (2013); warm components
    # track the primordial snow line (Ballering et al. 2017, 3.68 au (M★/M☉)^1.08, 0.16 dex).
    # The birth probability, its use for M dwarfs and the reuse of the main-belt mass
    # distribution are assumptions.
    for birth in eligible:
        rng = Random(belt_key(seed, birth.id, b"warm belts"))
        if rng.random() >= warm_belt_probability:
            continue
        initial = sample_initial_mass(rng, scenario) * birth.initial_mass ** belt_mass_index
        snow = lambda host: snow_line_au(host.birth_mass)
        _place_belt(seed, birth, "warm", lambda host: (0.75 * snow(host), 1.25 * snow(host)), initial, hosts, stars,
                    birth_frame, result, taken, age_myr, scenario, record, events)


def _host_luminosity(host, stars):
    return sum(stars[c].luminosity or 0.0 for c in host.components)


def _belt(seed, host, kind, low, high, initial, stars, ordered, age_myr, scenario, extra_loss=1.0):
    rng = Random(belt_key(seed, (*host.lead.id, *host.components, kind), b"large bodies"))
    return build_belt(host.components, kind, low, high, initial, birth_mass=host.birth_mass,
                      luminosity=_host_luminosity(host, stars), age_myr=age_myr, scenario=scenario,
                      snow=snow_line_au(host.birth_mass), widening=host.widening, rng=rng, extra_loss=extra_loss)
