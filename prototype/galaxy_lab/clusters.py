"""Deterministic young clusters and associations in independent planar tiles."""
from dataclasses import dataclass
from hashlib import blake2b
from itertools import product
from math import cos, erf, exp, expm1, floor, hypot, log, log1p, pi, sin, sqrt, tau
from random import Random
from struct import pack

from .model import (CELL_PC, IMF_EDGES, POPULATIONS, SUN, YOUNG_GROUP_AGE_GYR, Birth, system_members,
                    disk_flare_factors, initial_mass, min_abs, poisson, thin_disc_iron_offset)
from .morphology import (ARM_TILE_PC, ARM_TILES, GROUP_ARM_SHARE, GROUP_ARM_WIDTH, MIN_ARM_RING_MEAN,
                         arm_excess, disc_structure, smoothstep)

GROUP_TILE_PC = 192
GROUP_MIN_MASS = 50.0
GROUP_MAX_MASS = 20000.0
GROUP_MEAN_MASS = log(GROUP_MAX_MASS / GROUP_MIN_MASS) / (1 / GROUP_MIN_MASS - 1 / GROUP_MAX_MASS)
MIN_GROUP_AGE_GYR = 0.001
FORMATION_WINDOW = (YOUNG_GROUP_AGE_GYR - MIN_GROUP_AGE_GYR) * 1000
ASSOCIATION_EXPANSION_PC_PER_MYR = 1.0
GROUP_MAX_RADIUS_PC = 18 * (GROUP_MAX_MASS / 300)**0.15 + 4 * ASSOCIATION_EXPANSION_PC_PER_MYR * FORMATION_WINDOW
CMZ_RADIUS_KPC = 0.18
CMZ_WIDTH_KPC = 0.07
CMZ_SFR = 0.09
CMZ_AREA = tau * (CMZ_WIDTH_KPC**2 * exp(-0.5 * (CMZ_RADIUS_KPC / CMZ_WIDTH_KPC)**2)
                  + CMZ_RADIUS_KPC * CMZ_WIDTH_KPC * sqrt(pi / 2)
                  * (1 + erf(CMZ_RADIUS_KPC / (sqrt(2) * CMZ_WIDTH_KPC))))


@dataclass(frozen=True, slots=True)
class YoungGroup:
    id: tuple[int, int, int]
    member_seed: int
    center_pc: tuple[float, float, float]
    target_mass: float
    age_gyr: float
    feh: float
    radius_pc: float
    association: bool


def disc_formation_rate(radius):
    """Elia et al. Fig. 6, in solar masses per year per square kpc."""
    kpc = radius / 1000
    inner_dip = 0.12 + 0.88 * smoothstep((kpc - 1) / 4)
    return inner_dip * 10**(-0.30 - 0.28 * max(5.0, kpc))


def central_formation_rate(radius):
    return CMZ_SFR / CMZ_AREA * exp(-0.5 * ((radius / 1000 - CMZ_RADIUS_KPC) / CMZ_WIDTH_KPC)**2)


def group_surface_density(x, y):
    radius = hypot(x, y)
    arm_boost = 1 + GROUP_ARM_SHARE * arm_excess(x, y, GROUP_ARM_WIDTH)
    return (disc_formation_rate(radius) * arm_boost + central_formation_rate(radius)) * FORMATION_WINDOW / GROUP_MEAN_MASS


def group_density_bound(x, y):
    u, v = x + GROUP_TILE_PC, y + GROUP_TILE_PC
    low = hypot(min_abs(x, u), min_abs(y, v))
    high = hypot(max(abs(x), abs(u)), max(abs(y), abs(v)))
    overlaps_arm = any((ix, iy) in ARM_TILES
                       for ix in range(floor(x / ARM_TILE_PC), floor(u / ARM_TILE_PC) + 1)
                       for iy in range(floor(y / ARM_TILE_PC), floor(v / ARM_TILE_PC) + 1))
    boost = 1 + GROUP_ARM_SHARE / MIN_ARM_RING_MEAN if overlaps_arm else 1
    disc = disc_formation_rate(min(high, max(low, 5000.0)))
    centre = central_formation_rate(min(high, max(low, 1000 * CMZ_RADIUS_KPC)))
    return (disc * boost + centre) * FORMATION_WINDOW / GROUP_MEAN_MASS


def groups_in_tile(seed, tile):
    key = blake2b(pack(">Qqq", seed, *tile), digest_size=16, person=b"young groups").digest()
    rng = Random(key)
    x0, y0 = (axis * GROUP_TILE_PC for axis in tile)
    bound = group_density_bound(x0, y0)
    count = poisson(bound * GROUP_TILE_PC**2, rng)
    for index in range(count):
        x, y = x0 + rng.random() * GROUP_TILE_PC, y0 + rng.random() * GROUP_TILE_PC
        if rng.random() * bound >= group_surface_density(x, y):
            continue
        radius = hypot(x, y)
        _, warp = disc_structure(floor(x / CELL_PC), floor(y / CELL_PC), CELL_PC, SUN[0])
        height_scale = 70 * disk_flare_factors(radius)[0]
        height = -height_scale * log1p(rng.random() * expm1(-450 / height_scale))
        z = warp + (-height if rng.random() < 0.5 else height)
        target_mass = 1 / (1 / GROUP_MIN_MASS - rng.random() * (1 / GROUP_MIN_MASS - 1 / GROUP_MAX_MASS))
        age = MIN_GROUP_AGE_GYR + rng.random() * (YOUNG_GROUP_AGE_GYR - MIN_GROUP_AGE_GYR)
        chemistry = POPULATIONS[0]
        feh = rng.gauss(chemistry.mean_feh + thin_disc_iron_offset(radius), chemistry.sigma_feh)
        association = age >= 0.010 or rng.random() < 0.65
        extent = (18 if association else 4) * (target_mass / 300)**0.15
        if association:
            # The truncation radius is four Plummer scale radii. Use a scale
            # growth of about 1 km/s, in the range of observed motions of
            # young associations (Wright et al. 2024).
            extent += 4 * ASSOCIATION_EXPANSION_PC_PER_MYR * (age - MIN_GROUP_AGE_GYR) * 1000
        yield YoungGroup((*tile, index), rng.getrandbits(64), (x, y, z), target_mass, age, feh, extent, association)


def groups_in_sphere(seed, center, radius):
    margin = radius + GROUP_MAX_RADIUS_PC
    tiles = [range(floor((axis - margin) / GROUP_TILE_PC), floor((axis + margin) / GROUP_TILE_PC) + 1)
             for axis in center[:2]]
    for tile in product(*tiles):
        for group in groups_in_tile(seed, tile):
            if hypot(*(a - b for a, b in zip(group.center_pc, center))) <= radius + group.radius_pc:
                yield group


def member_births(group, *, minimum_mass=0.0):
    rng = Random(group.member_seed)
    member_key = blake2b(pack(">Q", group.member_seed % 2**64), person=b"group systems", digest_size=16).digest()
    remaining = group.target_mass
    index = 0
    while True:
        mass = initial_mass(rng.random())
        if mass > remaining and (index == 0 or mass / 2 > remaining):
            if index == 0:
                continue
            return
        # Sample a Plummer sphere truncated at four scale radii.
        radial_draw = rng.random() * (16 / 17)**1.5
        cosine = rng.uniform(-1, 1)
        angle = rng.random() * tau
        if mass >= minimum_mass:
            distance = group.radius_pc * sqrt(radial_draw**(2 / 3) / (1 - radial_draw**(2 / 3))) / 4
            planar = distance * sqrt(1 - cosine**2)
            offset = (planar * cos(angle), planar * sin(angle), distance * cosine)
            position = tuple(axis + delta for axis, delta in zip(group.center_pc, offset))
            cell = tuple(floor(axis / CELL_PC) for axis in position)
            members = system_members(Birth(cell, 0, index, position, mass, group.age_gyr, group.feh, group.id),
                                     member_key, index)
            yield from (member for member in members if member.initial_mass >= minimum_mass)
        remaining -= mass
        index += 1
        if remaining < IMF_EDGES[0]:
            return


def main():
    from argparse import ArgumentParser
    from dataclasses import asdict
    import json
    from math import isfinite

    parser = ArgumentParser(description="List young star groups intersecting a sphere")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--center", type=float, nargs=3, default=SUN, metavar=("X", "Y", "Z"))
    parser.add_argument("--radius", type=float, default=100, help="Query radius in parsecs")
    args = parser.parse_args()
    if not 0 <= args.seed < 2**64:
        parser.error("--seed must be an unsigned 64-bit integer")
    if not 0 < args.radius <= 1000 or not all(isfinite(value) for value in args.center):
        parser.error("provide finite coordinates and a radius in (0, 1000] pc")
    groups = [asdict(group) for group in groups_in_sphere(args.seed, args.center, args.radius)]
    print(json.dumps(groups, indent=2))


if __name__ == "__main__":
    main()
