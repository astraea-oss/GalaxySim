"""Place procedural H II regions around generated massive young stars."""
from math import exp, pi
from random import Random

from .clusters import member_births

MAX_NEBULA_RADIUS_PC = 30.0
MAX_IONIZING_AGE_GYR = 0.008
NEBULA_MIN_GROUP_MASS = 350.0
MASSIVE_BIRTH_MASS = 8.0
PARSEC_CM = 3.085677581e18
SOLAR_LUMINOSITY_ERG_S = 3.828e33
BOLTZMANN_ERG_K = 1.380649e-16
HYDROGEN_IONIZATION_ERG = 13.6 * 1.602176634e-12
CASE_B_RECOMBINATION_CM3_S = 2.6e-13


def massive_members(group, grid):
    for birth in member_births(group, minimum_mass=MASSIVE_BIRTH_MASS):
        yield birth, grid.evolve(birth)


def can_host_nebula(group):
    return group.age_gyr < MAX_IONIZING_AGE_GYR and group.target_mass >= NEBULA_MIN_GROUP_MASS


def ionizing_photons(star):
    if not star.luminosity or not star.temperature or star.temperature < 30000:
        return 0.0
    thermal_energy = BOLTZMANN_ERG_K * star.temperature
    x = HYDROGEN_IONIZATION_ERG / thermal_energy
    # First eight terms of the blackbody photon integral above the hydrogen threshold.
    integral = sum(exp(-n * x) * (x*x / n + 2*x / n**2 + 2 / n**3) for n in range(1, 9))
    return 15 / pi**4 * star.luminosity * SOLAR_LUMINOSITY_ERG_S / thermal_energy * integral


def emission_nebula(group, members):
    """Return a finite H II region centred at the ionizing stars' photon centroid."""
    if not can_host_nebula(group):
        return None
    sources = [(birth, photons) for birth, star in members if (photons := ionizing_photons(star)) > 0]
    if not sources:
        return None
    total = sum(photons for _, photons in sources)
    point = [round(sum(birth.position_pc[axis] * photons for birth, photons in sources) / total, 5)
             for axis in range(3)]
    rng = Random(group.member_seed ^ 0x4879696F6E697A65)
    density = min(900.0, max(30.0, rng.lognormvariate(5.7, 0.75)))
    initial_radius = (3 * total / (4 * pi * CASE_B_RECOMBINATION_CM3_S * density**2))**(1 / 3) / PARSEC_CM
    # Pressure-driven expansion in a uniform medium. Cap the coherence
    # length where the simple gas model ceases to represent a single region.
    age_myr = group.age_gyr * 1000
    radius = initial_radius * (1 + 7 * 10.2 * age_myr / (4 * initial_radius))**(4 / 7)
    source_id = ":".join(map(str, group.id))
    return {"id": "hii:" + source_id, "kind": "Emission nebula", "pc": point,
            "group_id": source_id, "radius_pc": round(min(MAX_NEBULA_RADIUS_PC, radius), 3),
            "age_gyr": group.age_gyr, "ionizing_stars": len(sources),
            "ionizing_photons_per_s": total}
