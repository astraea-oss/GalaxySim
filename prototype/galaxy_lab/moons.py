"""Phase 4c: moons and rings for every planet.

Moons are born on an orbit and migrated by the planet's tides to the system age (Barnes &
O'Brien 2002, Eq. 7): outward outside the planet's corotation radius, inward inside it, and
always inward for retrograde moons. A moon is lost if it reaches the Roche limit or the
stability limit (Domingos et al. 2006). Rates marked "game" are gameplay choices, not
measurements. Sources and review changes are in specs/phase-4c-worlds.md.
"""
from dataclasses import dataclass
from math import exp, log, log10, pi, sqrt
from random import Random

from .worlds import AU_M, EARTH_KG, EARTH_M, G, SUN_KG, TIDES, YEAR_S, tidal_heat_flux, world_key

MOON_MODEL_VERSION = 1

# Canup & Ward (2006): regular-satellite mass ratios 2.1, 2.5 and 1.1 × 10⁻⁴ (Jupiter, Saturn, Uranus).
GIANT_MOON_RATIO = (log10(2.0e-4), 0.15)  # log10 mean and scatter (dex) for gas giants and sub-Saturns
ICE_GIANT_MOON_RATIO = (log10(1.1e-4), 0.15)
LARGE_MOON_COUNT = (1, 5)  # Saturn 1, Jupiter and Uranus 4 above 10⁻⁵ of the planet (game range)
FIRST_MOON_RP = (4.0, 8.0)  # birth orbit of the innermost regular moon, planet radii (game)
MOON_SPACING = (1.5, 2.5)  # successive orbit ratios (Galilean 1.6–1.8; game)
ICY_MOON_RP = 8.0  # regular moons born beyond this are icy if the planet formed beyond the snow line
DENSITY = {"rocky": 3300.0, "icy": 1900.0, "ice": 900.0}
IMPACT_MOON_PROBABILITY = 1 / 12  # Elser et al. (2011); scenarios 1/45 to 1/4
IMPACT_MOON_RATIO = (1e-3, 3e-2)  # log-uniform; Moon/Earth is 0.0123
IMPACT_MOON_RP = (3.0, 5.0)
# A moon-forming impact leaves the planet spinning fast (Earth about 5 h; Canup 2004), which puts
# the new moon outside corotation so it migrates outward. Used for impact moons' migration.
POST_IMPACT_SPIN_HOURS = (3.0, 7.0)
CAPTURED_SMALL_PROBABILITY = 0.3  # game: Phobos/Deimos-like captured moons
TRITON_PROBABILITY = 0.25  # game: large retrograde captured moon around ice giants
TRITON_RATIO = 2.1e-4
BRIGHT_RING_PROBABILITY = 0.25  # game: one of four Solar System giants
MOON_K2_Q = {"rocky": 0.015, "icy": 0.005}  # Io's measured k2/Q = 0.015 (Lainey et al. 2009); icy game value
FORCED_E = 0.004  # Io-like forced eccentricity in a resonance chain (game: half of systems with ≥3 moons)


@dataclass(frozen=True, slots=True)
class Moon:
    index: int
    origin: str  # regular, impact, captured, captured retrograde
    mass_earth: float
    radius_earth: float
    distance_rp: float  # current semimajor axis in planet radii
    period_hours: float
    eccentricity: float
    composition: str
    locked: bool
    tidal_heat_w_m2: float
    temperature_k: float | None


@dataclass(frozen=True, slots=True)
class MoonSystem:
    moons: tuple
    rings: str  # none, faint, bright
    ring_outer_rp: float | None
    irregular_moons: int
    lost_moons: int
    stable_rp: tuple  # (inner, outer) prograde limits in planet radii
    formed: tuple = ()  # origins of every moon drawn at formation, kept or lost


def roche_rp(planet_density, moon_density):
    return 2.44 * (planet_density / moon_density) ** (1 / 3)


def hill_m(planet_mass_kg, star_mass_kg, a_m):
    return a_m * (planet_mass_kg / (3 * star_mass_kg)) ** (1 / 3)


def stability_limit(hill, e_planet, e_moon, retrograde=False):
    if retrograde:
        return 0.9309 * (1 - 1.0764 * e_planet - 0.9812 * e_moon) * hill
    return 0.4895 * (1 - 1.0305 * e_planet - 0.2738 * e_moon) * hill


def migrate(a_birth_m, moon_kg, planet_kg, planet_r_m, corotation_m, age_s, q, k2, retrograde=False):
    """Barnes & O'Brien (2002) Eq. 7 integrated over the age; None if the moon falls in."""
    rate = 39 * k2 * moon_kg * planet_r_m ** 5 / (2 * q) * sqrt(G / planet_kg) * age_s
    outward = not retrograde and a_birth_m > corotation_m
    x = a_birth_m ** 6.5 + (rate if outward else -rate)
    if x <= 0:
        return None
    return x ** (1 / 6.5)  # crossing corotation is not modelled (each moon migrates one way)


def moons_for(seed, planet, world, host, *, q_scale=1.0):
    """Moons and rings of one planet. ``host`` is the worlds.Host of its orbit centre."""
    rng = Random(world_key(seed, planet.host_id, planet.index, b"moons"))
    mp = planet.mass_earth * EARTH_KG
    rp = planet.radius_earth * EARTH_M
    rho_p = mp / (4 / 3 * pi * rp ** 3)
    a_p = planet.semimajor_au * AU_M
    star_kg = max(host.mass, 1e-6) * SUN_KG
    hill = hill_m(mp, star_kg, a_p)
    giant = world.bulk in ("gas giant", "sub-Saturn")
    ice_giant = world.bulk == "ice giant"
    kind = "giant" if (giant or ice_giant) else "rocky"
    q, k2 = TIDES[kind][0] * q_scale, TIDES[kind][1]
    spin_s = world.spin_hours * 3600
    corotation = (G * mp * spin_s ** 2 / (4 * pi ** 2)) ** (1 / 3)
    age_s = host.age_gyr * 1e9 * YEAR_S
    formed_beyond_snow = planet.semimajor_au / host.widening > host.snow_line_au
    outer_limit = stability_limit(hill, planet.eccentricity, 0.0)
    stable = (roche_rp(rho_p, DENSITY["rocky"]), outer_limit / rp)

    births = []  # (origin, mass kg, birth a m, composition, retrograde, eccentricity)
    impact_spin = None
    if giant or ice_giant:
        mean, scatter = ICE_GIANT_MOON_RATIO if ice_giant else GIANT_MOON_RATIO
        budget = mp * 10 ** rng.gauss(mean, scatter)
        count = rng.randint(*LARGE_MOON_COUNT)
        weights = [exp(rng.gauss(0, 0.7)) for _ in range(count)]
        a = rng.uniform(*FIRST_MOON_RP) * rp
        resonant = count >= 3 and rng.random() < 0.5
        for i, w in enumerate(weights):
            composition = "icy" if formed_beyond_snow and a / rp > ICY_MOON_RP else "rocky"
            e = FORCED_E if (resonant and i == 0) else rng.uniform(0.0005, 0.002)
            births.append(("regular", budget * w / sum(weights), a, composition, False, e))
            a *= rng.uniform(*MOON_SPACING)
        if ice_giant and rng.random() < TRITON_PROBABILITY:
            births.append(("captured retrograde", mp * TRITON_RATIO, rng.uniform(10, 20) * rp, "icy", True, 0.0))
    else:
        if world.bulk in ("Earth-like rock", "iron-rich rock", "water-rich") and rng.random() < IMPACT_MOON_PROBABILITY:
            lo, hi = IMPACT_MOON_RATIO
            ratio = 10 ** (log10(lo) + rng.random() * (log10(hi) - log10(lo)))
            births.append(("impact", mp * ratio, rng.uniform(*IMPACT_MOON_RP) * rp, "rocky", False, 0.01))
            impact_spin = rng.uniform(*POST_IMPACT_SPIN_HOURS) * 3600
        if rng.random() < CAPTURED_SMALL_PROBABILITY:
            for _ in range(rng.randint(1, 2)):
                births.append(("captured", mp * 10 ** rng.uniform(-9, -7), rng.uniform(2.5, 7) * rp, "icy", False,
                               rng.uniform(0.0, 0.02)))

    moons, lost = [], 0
    for origin, mass, a_birth, composition, retrograde, e in births:
        rho_m = DENSITY[composition]
        roche = roche_rp(rho_p, rho_m) * rp
        limit = stability_limit(hill, planet.eccentricity, e, retrograde)
        if a_birth < max(roche, 1.05 * rp) or a_birth > limit:
            lost += 1
            continue
        co = corotation
        if origin == "impact" and impact_spin and world.spin != "tidally locked":
            co = (G * mp * impact_spin ** 2 / (4 * pi ** 2)) ** (1 / 3)
        a_now = migrate(a_birth, mass, mp, rp, co, age_s, q, k2, retrograde)
        if a_now is None or a_now < max(roche, rp) or a_now > limit:
            lost += 1
            continue
        radius = (3 * mass / (4 * pi * rho_m)) ** (1 / 3)
        period = 2 * pi * sqrt(a_now ** 3 / (G * (mp + mass))) / 3600
        # Moon despinning under the planet's tides (rocky priors); almost always locked.
        mq, mk2, inertia, _ = TIDES["rocky"]
        omega0 = 2 * pi / (12 * 3600)
        n = 2 * pi / (period * 3600)
        torque = 1.5 * (mk2 / mq) * G * mp ** 2 * radius ** 5 / a_now ** 6
        locked = inertia * mass * radius ** 2 * abs(omega0 - n) / torque < age_s
        heat = tidal_heat_flux(mp, radius, a_now, e, MOON_K2_Q[composition]) if locked else 0.0
        moons.append(Moon(len(moons), origin, mass / EARTH_KG, radius / EARTH_M, a_now / rp, period, e, composition,
                          locked, heat, world.equilibrium_k))

    irregular = 0
    if (giant or ice_giant) and stability_limit(hill, planet.eccentricity, 0.0, True) / rp > 100:
        irregular = _poisson(rng, 30.0 if giant else 10.0)  # game counts
    rings, ring_outer = "none", None
    if giant or ice_giant:
        ice_roche = roche_rp(rho_p, DENSITY["ice"])
        bright = (formed_beyond_snow and (world.equilibrium_k or 1e9) < 150
                  and rng.random() < BRIGHT_RING_PROBABILITY)
        rings = "bright" if bright else "faint"
        ring_outer = min(ice_roche, 2.3) if bright else min(ice_roche, 1.8)
    return MoonSystem(tuple(moons), rings, ring_outer, irregular, lost, stable, tuple(b[0] for b in births))


def _poisson(rng, mean):
    limit, product, count = exp(-mean), rng.random(), 0
    while product > limit:
        product *= rng.random()
        count += 1
    return count


def system_worlds(seed, members, stars, bodies, *, q_scale=1.0, water_prior=None):
    """{host components: [(planet, World, MoonSystem)]} for a system from outer.system_bodies."""
    from .worlds import WATER_PRIOR, derive, host_for

    result = {}
    for components, entry in bodies.items():
        if not entry.planets:
            continue
        host = host_for(components, members, stars)
        rows = []
        for planet in entry.planets:
            world = derive(seed, planet, host, water_prior=water_prior or WATER_PRIOR)
            rows.append((planet, world, moons_for(seed, planet, world, host, q_scale=q_scale)))
        result[components] = rows
    return result
