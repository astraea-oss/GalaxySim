"""Phase 4d: rogue (free-floating) planets between the stars.

Mass function from Sumi et al. (2023), MOA-II: dN/d log M = 2.18 (M/8 M⊕)^-0.96 per dex per
reference object, where Sumi's reference population is main-sequence stars, brown dwarfs and white
dwarfs (initial masses up to 8 M☉). Their 21 objects per reference object include very wide bound
planets as well as unbound ones; ROGUE_UNBOUND_SHARE keeps the unbound part (provisional; the
model's own bound planets beyond 10 au are reported alongside). Generation stops at 0.01 M☉
(3,330 M⊕), where the stellar sampler's brown dwarfs begin: 21.04 objects and 74.3 M⊕ per
reference object over 0.33–3,330 M⊕.

Each reference object (birth mass 0.01–8 M☉) seeds its own rogues, scattered uniformly through its
16 pc cell, so rogues follow the stellar density without moving any star. Assumed throughout the
Galaxy with the same rate (Sumi measured a bulge-direction lens population; provisional), sharing
the ages and metallicities of the objects that seed them. Members of young clusters seed none.
"""
from dataclasses import dataclass
from hashlib import blake2b
from itertools import product
from math import exp, floor, hypot, log, sqrt
from random import Random
from struct import pack

from .model import CELL_PC, SUN, cell_births
from .planets import EARTH_PER_JUPITER, giant_radius, mean_radius

ROGUE_MODEL_VERSION = 1
SUMI = {"normalisation": 2.18, "pivot_earth": 8.0, "slope": 0.96}
ROGUE_MASS_EARTH = (0.33, 3330.0)
STEFAN_BOLTZMANN = 5.670374e-8
EARTH_INTERNAL_FLUX = 0.09  # W m⁻²
JUPITER_INTERNAL_K = 107.0  # Jupiter's 7.49 W m⁻² internal flux (Li et al. 2018) as an effective temperature
ROGUE_UNBOUND_SHARE = 0.99  # provisional
REFERENCE_MASS = (0.01, 8.0)  # M☉: brown dwarfs, main-sequence stars and white-dwarf progenitors
AGE_RANGE_GYR = (0.1, 13.8)


@dataclass(frozen=True, slots=True)
class Rogue:
    id: tuple
    position_pc: tuple
    mass_earth: float
    radius_earth: float
    temperature_k: float  # intrinsic effective temperature from internal heat (no star)
    age_gyr: float
    feh: float

    @property
    def label(self):
        if self.mass_earth >= 95:
            return "rogue gas giant"
        if self.mass_earth >= 10:
            return "rogue ice giant"
        return "frozen rogue world"


def rogues_per_star(unbound_only=True):
    """Expected rogues per reference object over the generated mass range (Sumi et al. 2023)."""
    a, m0, k = SUMI["normalisation"], SUMI["pivot_earth"], SUMI["slope"]
    low, high = ROGUE_MASS_EARTH
    total = a * m0 ** k * (low ** -k - high ** -k) / (k * log(10))
    return total * (ROGUE_UNBOUND_SHARE if unbound_only else 1.0)


def sample_mass(u):
    k = SUMI["slope"]
    low, high = ROGUE_MASS_EARTH
    x = low ** -k - u * (low ** -k - high ** -k)
    return x ** (-1 / k)


def internal_temperature(mass_earth, age_gyr):
    """Intrinsic effective temperature from internal heat alone (provisional scalings, ages 0.1–13.8 Gyr).

    T = (F_int / σ)^¼: 35.5 K for Earth's 0.09 W m⁻², 107 K for Jupiter. A rocky surface under an
    insulating atmosphere could be warmer; giants have no single surface temperature.
    """
    age = min(AGE_RANGE_GYR[1], max(age_gyr, AGE_RANGE_GYR[0]))
    if mass_earth >= 30:
        return JUPITER_INTERNAL_K * (mass_earth / EARTH_PER_JUPITER) ** 0.4 * (age / 4.5) ** -0.3
    flux = EARTH_INTERNAL_FLUX * mass_earth ** 0.5 * (age / 4.5) ** -0.5
    return (flux / STEFAN_BOLTZMANN) ** 0.25


def poisson(mean, rng):
    if mean > 500:
        return max(0, round(rng.gauss(mean, sqrt(mean))))
    limit, product_, count = exp(-mean), rng.random(), 0
    while product_ > limit:
        product_ *= rng.random()
        count += 1
    return count


def rogues_of(seed, birth):
    """The rogues seeded by one star, scattered through its cell."""
    if not REFERENCE_MASS[0] <= birth.initial_mass <= REFERENCE_MASS[1]:
        return []
    rng = Random(blake2b(pack(">Q", seed % 2**64) + repr(tuple(birth.id)).encode(), person=b"rogues",
                         digest_size=16).digest())
    cell = tuple(floor(axis / CELL_PC) for axis in birth.position_pc)
    out = []
    for index in range(poisson(rogues_per_star(), rng)):
        mass = sample_mass(rng.random())
        position = tuple(axis * CELL_PC + rng.random() * CELL_PC for axis in cell)
        radius = giant_radius(mass, rng) if mass >= 2 else mean_radius(mass)
        out.append(Rogue((*birth.id, "rogue", index), position, mass, radius,
                         internal_temperature(mass, birth.age_gyr), birth.age_gyr, birth.feh))
    return out


def neighbourhood_rogues(seed, radius_pc, center=SUN):
    """Rogues within ``radius_pc`` of ``center``: every star in each overlapping cell seeds its own."""
    ranges = [range(floor((axis - radius_pc) / CELL_PC), floor((axis + radius_pc) / CELL_PC) + 1) for axis in center]
    for cell in product(*ranges):
        lower = tuple(axis * CELL_PC for axis in cell)
        nearest = [min(max(c, lo), lo + CELL_PC) - c for c, lo in zip(center, lower)]
        if hypot(*nearest) > radius_pc:
            continue
        for birth in cell_births(seed, cell):
            for rogue in rogues_of(seed, birth):
                if hypot(*(a - b for a, b in zip(rogue.position_pc, center))) <= radius_pc:
                    yield rogue


