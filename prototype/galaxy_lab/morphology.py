"""Milky Way stellar arms, young-group ridges and the present-day thin-disc warp."""
from dataclasses import dataclass
from functools import lru_cache
from math import acos, atan2, ceil, cos, degrees, exp, floor, hypot, log, pi, radians, sin, sqrt, tan, tau


BAR_ANGLE = radians(27.0)
BAR_HALF_LENGTH_PC = 5000.0
SOLAR_RADIUS_PC = 8178.0
# Drimmel & Spergel (2001), section V.2, K-band two-arm fit. The phase is
# anchored to the ends of the model bar, with a taper where they join.
STELLAR_ARM_PITCH = radians(15.6)
STELLAR_ARM_AMPLITUDE = 0.20
STELLAR_ARM_FULL_STRENGTH_PC = (8000.0, 12000.0)
STELLAR_ARM_OUTER_LIMIT_PC = 18500.0
SOLAR_SPIRAL_GUARD_PC = 225.0
SOLAR_SPIRAL_TAPER_PC = 625.0


@dataclass(frozen=True, slots=True)
class SpiralArm:
    name: str
    radius_pc: float
    azimuth_deg: float
    pitch_deg: float
    width_pc: float
    azimuth_limits_deg: tuple[float, float]

    def radius_at(self, angle_deg):
        return self.radius_pc * exp(-radians(angle_deg - self.azimuth_deg) * tan(radians(self.pitch_deg)))

    def path(self):
        low, high = self.azimuth_limits_deg
        steps = ceil((high - low) * 4)
        for index in range(steps + 1):
            angle_deg = low + (high - low) * index / steps
            angle = radians(angle_deg)
            radius = self.radius_at(angle_deg)
            yield radius * cos(angle), radius * sin(angle)


# Lin et al. (2026), Table 3, “New”, young Cepheids. The azimuths are
# unwrapped fitted intervals, rather than radii used to extrapolate a curve.
ARMS = (
    SpiralArm("Norma", 5560, -2.4, 14.86, 360, (-118, 146)),
    SpiralArm("Perseus", 6060, 165.8, 9.48, 630, (-35, 374)),
    SpiralArm("Centaurus", 5310, -41.4, 12.52, 170, (-93, 1)),
    SpiralArm("Sagittarius", 6170, 49.3, 2.00, 440, (20, 89)),
    SpiralArm("Carina", 8100, -29.1, 18.09, 440, (-95, 22)),
    SpiralArm("Local", 7770, 24.5, 13.56, 380, (-38, 57)),
    SpiralArm("Outer", 11270, 63.2, 5.33, 690, (4, 101)),
)


@dataclass(frozen=True, slots=True)
class ArmContinuation:
    name: str
    start: tuple[float, float, float]
    end: tuple[float, float, float]
    width_pc: float
    taper_start_deg: float = 0
    taper_end_deg: float = 0

    def path(self):
        """Interpolate log radius with the tangent of each adjoining segment."""
        start_angle, start_radius, start_pitch = self.start
        end_angle, end_radius, end_pitch = self.end
        span = end_angle - start_angle
        start_log, end_log = log(start_radius), log(end_radius)
        start_slope = -radians(span) * tan(radians(start_pitch))
        end_slope = -radians(span) * tan(radians(end_pitch))
        steps = ceil(span * 4)
        for index in range(steps + 1):
            t = index / steps
            angle = radians(start_angle + span * t)
            blend = t * t * (3 - 2 * t)
            radius = exp((1 - blend) * start_log + blend * end_log
                         + t * (1 - t) * ((1 - t) * start_slope - t * end_slope))
            weight = 1.0
            if self.taper_start_deg:
                weight *= smoothstep(span * t / self.taper_start_deg)
            if self.taper_end_deg:
                weight *= smoothstep(span * (1 - t) / self.taper_end_deg)
            yield radius * cos(angle), radius * sin(angle), weight


def arm_knot(arm, angle, *, wrap=0):
    return angle + wrap, arm.radius_at(angle), arm.pitch_deg


def far_sagittarius_knot(angle):
    # Bian et al. (2024), Table 3, the shallow-pitch side of the kink.
    return angle, 6060 * exp(-radians(angle - 22) * tan(radians(1.7))), 1.7


def sightline_knot(longitude, latitude, distance_pc, pitch):
    planar = distance_pc * cos(radians(latitude))
    longitude = radians(longitude)
    x, y = SOLAR_RADIUS_PC - planar * cos(longitude), planar * sin(longitude)
    return degrees(atan2(y, x)), hypot(x, y), pitch


# The far-side Scutum–Centaurus parallax (Sanna et al. 2017) is at l=7.47°,
# d=20.4 kpc. The width, joining path and the other outer tails are inferred.
FAR_MASER_X = SOLAR_RADIUS_PC - 20400 * cos(radians(7.47))
FAR_MASER_Y = 20400 * sin(radians(7.47))
FAR_SCUTUM_KNOT = (degrees(atan2(FAR_MASER_Y, FAR_MASER_X)), hypot(FAR_MASER_X, FAR_MASER_Y), 15)
# Vaia et al. (2026), §4.4, dust echo at l≈53°, b≈4.3°, d=19.0 kpc.
# The intervening bend and slopes are inferred. The EAVN maser is a check.
OUTER_SCUTUM_ECHO = sightline_knot(53, 4.3, 19000, 20)
OUTER_SCUTUM_BEND = (125, 13900, 10)
norma, perseus, centaurus, sagittarius, carina, _, outer = ARMS
FAR_SAGITTARIUS = (
    ArmContinuation("Far Sagittarius", arm_knot(sagittarius, 89), far_sagittarius_knot(104), 440),
    ArmContinuation("Far Sagittarius", far_sagittarius_knot(104), far_sagittarius_knot(181), 440, taper_end_deg=24),
)
CONTINUATIONS = (
    ArmContinuation("Norma", arm_knot(norma, -197), arm_knot(norma, -118), 410, taper_start_deg=24),
    ArmContinuation("Carina", (-148, 15600, 12), arm_knot(carina, -95), 500, taper_start_deg=26),
    ArmContinuation("Outer", arm_knot(outer, -78), arm_knot(outer, 4), 690, taper_start_deg=25),
    ArmContinuation("Outer", arm_knot(outer, 101), (158, 9750, 8), 690, taper_end_deg=23),
    *FAR_SAGITTARIUS,
    ArmContinuation("Far Scutum–Centaurus", (93, 16400, 20), OUTER_SCUTUM_ECHO, 470, taper_start_deg=9),
    ArmContinuation("Far Scutum–Centaurus", OUTER_SCUTUM_ECHO, OUTER_SCUTUM_BEND, 470),
    ArmContinuation("Far Scutum–Centaurus", OUTER_SCUTUM_BEND, FAR_SCUTUM_KNOT, 470),
    ArmContinuation("Far Scutum–Centaurus", FAR_SCUTUM_KNOT, arm_knot(centaurus, -93, wrap=360), 380),
)
ARM_TILE_PC = 1000
RING_SAMPLE_PC = 40
GROUP_ARM_WIDTH = 0.72
GROUP_ARM_SHARE = 0.72
MIN_ARM_RING_MEAN = 0.10
ARM_DIPOLE_REDUCTION = 0.65
MIN_GROUP_INTERARM_FACTOR = 0.15

WARP_START_PC = 9260.0
WARP_NODE = radians(17.4)
WARP_SLOPE = 0.148
WARP_LIMIT_PC = 20000.0


def warp_amplitude(radius):
    """Peak thin-disc displacement from the linear Cepheid fit of Chen et al. (2019)."""
    return WARP_SLOPE * max(0.0, min(radius, WARP_LIMIT_PC) - WARP_START_PC)


def smoothstep(fraction):
    t = min(1.0, max(0.0, fraction))
    return t * t * (3 - 2 * t)


def perseus_ridge_weight(x, y):
    """Reduce the young ridge only in the gas-supported Perseus lull."""
    if x <= 0 or y <= 0:
        return 1.0
    longitude = degrees(atan2(y, SOLAR_RADIUS_PC - x))
    # Zhang et al. (2013) find weak CO at 64–76°. Sakai et al. (2022)
    # review independent tracers for the broader 50–80° lull. The
    # depth is a moderate model choice without a measured group rate.
    lull = smoothstep((longitude - 50) / (64 - 50)) * smoothstep((80 - longitude) / (80 - 76))
    return 1 - 0.30 * lull


def arm_segments_by_tile(ridges):
    tiles = {}
    for width_pc, points in ridges:
        points = tuple(points)
        # Keep roughly 100 pc between indexed vertices. The maximum sagitta
        # error over that distance is much smaller than the arm width.
        reduced = [points[0]]
        for point in points[1:-1]:
            if hypot(point[0] - reduced[-1][0], point[1] - reduced[-1][1]) >= 100:
                reduced.append(point)
        reduced.append(points[-1])
        margin = 4 * width_pc
        for (x, y, start_weight), (u, v, end_weight) in zip(reduced, reduced[1:]):
            dx, dy = u - x, v - y
            weight = (start_weight + end_weight) / 2
            penalty = -2 * log(weight)
            segment = (x, y, dx, dy, 1 / (dx * dx + dy * dy), 1 / (width_pc**2), penalty)
            for ix in range(floor((min(x, u) - margin) / ARM_TILE_PC),
                            floor((max(x, u) + margin) / ARM_TILE_PC) + 1):
                for iy in range(floor((min(y, v) - margin) / ARM_TILE_PC),
                                floor((max(y, v) + margin) / ARM_TILE_PC) + 1):
                    tiles.setdefault((ix, iy), []).append(segment)
    return tiles


FITTED_ARM_TILES = arm_segments_by_tile((arm.width_pc, ((x, y, 1) for x, y in arm.path())) for arm in ARMS)
INFERRED_ARM_TILES = arm_segments_by_tile((arm.width_pc, arm.path()) for arm in CONTINUATIONS)
BASE_ARM_TILES = {tile: FITTED_ARM_TILES.get(tile, []) + INFERRED_ARM_TILES.get(tile, [])
                  for tile in FITTED_ARM_TILES.keys() | INFERRED_ARM_TILES.keys()}


def ridge_distance_squared(x, y, tiles):
    nearest = 16.0
    for x0, y0, dx, dy, inverse_length, inverse_width, penalty in tiles.get(
            (floor(x / ARM_TILE_PC), floor(y / ARM_TILE_PC)), ()):
        u, v = x - x0, y - y0
        fraction = max(0.0, min(1.0, (u * dx + v * dy) * inverse_length))
        distance = ((u - fraction * dx)**2 + (v - fraction * dy)**2) * inverse_width
        nearest = min(nearest, distance + penalty)
    return nearest


def paired_arm_paths():
    """Use the opposing primary arm as a prior where existing ridge support is sparse."""
    sources = [(arm.name, arm.width_pc, ((x, y, 1) for x, y in arm.path())) for arm in (norma, perseus)]
    sources.extend((arm.name, arm.width_pc, arm.path()) for arm in CONTINUATIONS if arm.name == "Norma")
    for name, width, points in sources:
        span = []
        for x, y, strength in points:
            x, y = -x, -y
            radius = hypot(x, y)
            separation = ridge_distance_squared(x, y, BASE_ARM_TILES)**0.5
            # Taper at overlap, in the central region and at the outer reach.
            weight = (0.9 * strength * smoothstep((radius - 3100) / 1200)
                      * smoothstep((16800 - radius) / 2100) * smoothstep((separation - 0.8) / 1.6))
            if weight > 0.005:
                span.append((x, y, weight))
            else:
                if len(span) > 1:
                    yield f"Opposing {name} continuation", 1.35 * width, tuple(span)
                span = []
        if len(span) > 1:
            yield f"Opposing {name} continuation", 1.35 * width, tuple(span)


PAIRED_ARM_PATHS = tuple(paired_arm_paths())
PAIRED_ARM_TILES = arm_segments_by_tile((width, points) for _, width, points in PAIRED_ARM_PATHS)
FORMATION_ARM_TILES = arm_segments_by_tile(
    (arm.width_pc, ((x, y, perseus_ridge_weight(x, y) if arm is perseus else 1.0) for x, y in arm.path()))
    for arm in ARMS
)
ARM_TILES = {tile: FORMATION_ARM_TILES.get(tile, []) + INFERRED_ARM_TILES.get(tile, []) + PAIRED_ARM_TILES.get(tile, [])
             for tile in BASE_ARM_TILES.keys() | PAIRED_ARM_TILES.keys()}


def arm_distance_squared(x, y, *, include_inferred=True):
    """Squared arm distance in width units, including the taper of free ends."""
    return ridge_distance_squared(x, y, ARM_TILES if include_inferred else FITTED_ARM_TILES)


def arm_signal(x, y, width):
    distance = arm_distance_squared(x, y)
    return exp(-0.5 * distance / width**2) if distance < 16 else 0.0


@lru_cache(maxsize=1024)
def ring_arm_moments(ring, width):
    radius = ring * RING_SAMPLE_PC
    mean = dipole_x = dipole_y = 0.0
    for index in range(240):
        angle = index * tau / 240
        x, y = cos(angle), sin(angle)
        signal = arm_signal(radius * x, radius * y, width)
        mean += signal
        dipole_x += signal * x
        dipole_y += signal * y
    mean /= 240
    dipole_x /= 120
    dipole_y /= 120
    magnitude = hypot(dipole_x, dipole_y)
    # Suppress only part of the one-sided (m=1) term. Keep an interarm floor
    # and zero angular mean without penalizing real branches and clumps.
    damping = min(ARM_DIPOLE_REDUCTION, 0.8 * mean / magnitude) if magnitude else 0.0
    normalization = max(MIN_ARM_RING_MEAN, mean,
                        GROUP_ARM_SHARE * (mean + damping * magnitude) / (1 - MIN_GROUP_INTERARM_FACTOR))
    return mean, damping * dipole_x, damping * dipole_y, normalization


def arm_excess(x, y, width=1.0):
    radius = hypot(x, y)
    # No fitted arm enters this radial range. Short-circuit distant queries
    # before populating the ring cache.
    if radius > 20000 or radius < 1400:
        return 0.0
    mean, dipole_x, dipole_y, normalization = ring_arm_moments(round(radius / RING_SAMPLE_PC), width)
    dipole = (dipole_x * x + dipole_y * y) / radius
    return (arm_signal(x, y, width) - mean - dipole) / normalization


def stellar_arm_phase(radius):
    """Azimuth of the crest continuing from the positive end of the bar."""
    return BAR_ANGLE - log(radius / BAR_HALF_LENGTH_PC) / tan(STELLAR_ARM_PITCH)


def solar_spiral_taper(distance):
    return smoothstep((distance - SOLAR_SPIRAL_GUARD_PC) /
                      (SOLAR_SPIRAL_TAPER_PC - SOLAR_SPIRAL_GUARD_PC))


@lru_cache(maxsize=2048)
def masked_spiral_mean(radius, solar_x):
    """Mean of cos(2 azimuth) with the solar volume down-weighted."""
    if abs(radius - solar_x) >= SOLAR_SPIRAL_TAPER_PC:
        return 0.0
    # Integrate only the half of the masked arc at positive azimuth. Its
    # reflection contributes equally to the cosine and cancels the sine.
    product = 2 * radius * solar_x
    limit = acos(1 - (SOLAR_SPIRAL_TAPER_PC**2 - (radius - solar_x)**2) / product)
    chord_scale = sqrt(2 * product)
    step = limit / 32
    weight = moment = 0.0
    for index in range(32):
        azimuth = (index + 0.5) * step
        distance = hypot(radius - solar_x, chord_scale * sin(azimuth / 2))
        missing = 1 - solar_spiral_taper(distance)
        weight += missing
        moment += missing * cos(2 * azimuth)
    return -moment * step / (pi - weight * step)


def spiral_contrast(radius, azimuth, solar_x):
    """Broad two-arm redistribution of thin-disc stars with unit ring mean."""
    if radius <= BAR_HALF_LENGTH_PC or radius >= STELLAR_ARM_OUTER_LIMIT_PC:
        return 1.0
    distance = hypot(radius * cos(azimuth) - solar_x, radius * sin(azimuth))
    if distance <= SOLAR_SPIRAL_GUARD_PC:
        return 1.0
    low, high = STELLAR_ARM_FULL_STRENGTH_PC
    amplitude = STELLAR_ARM_AMPLITUDE * smoothstep((radius - BAR_HALF_LENGTH_PC) / (low - BAR_HALF_LENGTH_PC))
    amplitude *= smoothstep((STELLAR_ARM_OUTER_LIMIT_PC - radius) / (STELLAR_ARM_OUTER_LIMIT_PC - high))
    phase = stellar_arm_phase(radius)
    correction = masked_spiral_mean(round(radius), solar_x) * cos(2 * phase)
    return 1 + amplitude * solar_spiral_taper(distance) * (cos(2 * (azimuth - phase)) - correction)


@lru_cache(maxsize=32768)
def disc_structure(cell_x, cell_y, cell_pc, solar_x):
    """Evaluate the smooth structure once for each vertical column of sampling cells."""
    x, y = (cell_x + 0.5) * cell_pc, (cell_y + 0.5) * cell_pc
    radius = hypot(x, y)
    azimuth = atan2(y, x)
    warp = warp_amplitude(radius) * sin(azimuth - WARP_NODE)
    return spiral_contrast(radius, azimuth, solar_x), warp
