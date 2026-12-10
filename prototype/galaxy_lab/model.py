"""Seeded spatial sampling and stellar birth properties. All distances are in pc."""
from dataclasses import dataclass, replace
from hashlib import blake2b
from itertools import product
from math import ceil, copysign, cos, exp, expm1, floor, hypot, isfinite, log, sin, sqrt, tau
from random import Random
from struct import pack

from .morphology import BAR_ANGLE, SOLAR_RADIUS_PC, disc_structure
from .multiplicity import Orbit, system_plan

SUN = (SOLAR_RADIUS_PC, 0.0, 20.0)
CELL_PC = 16
HYDROGEN_LIMIT = 0.075
MODEL_VERSION = 27
CELL_LAYOUT_VERSION = 1
YOUNG_GROUP_AGE_GYR = 0.030

# Effective local IMF. Keep the Kirkpatrick et al. (2024) low-mass form below
# 0.75 M☉. Fit the higher segments jointly to birth masses, living stars and
# the white-dwarf density using the single-star tracks.
IMF_EDGES = (0.01, 0.05, 0.22, 0.55, 0.75, 1.05, 2.0, 120.0)
IMF_SLOPES = (0.60, 0.25, 1.30, 2.30, 1.20, 3.80, 2.30)


def power_integral(lower, upper, slope):
    exponent = 1.0 - slope
    return log(upper / lower) if exponent == 0 else (upper ** exponent - lower ** exponent) / exponent


def imf_segments():
    scale = 1.0
    for index, slope in enumerate(IMF_SLOPES):
        lower, upper = IMF_EDGES[index:index + 2]
        if index:
            scale *= lower ** (slope - IMF_SLOPES[index - 1])
        yield lower, upper, slope, scale


IMF_SEGMENTS = tuple(imf_segments())
IMF_AREA = sum(scale * power_integral(lo, hi, slope) for lo, hi, slope, scale in IMF_SEGMENTS)


def imf_cdf(mass):
    area = 0.0
    for lower, upper, slope, scale in IMF_SEGMENTS:
        if mass <= lower:
            break
        area += scale * power_integral(lower, min(mass, upper), slope)
    return min(1.0, area / IMF_AREA)


def initial_mass(probability):
    if not 0 <= probability <= 1:
        raise ValueError("IMF probability must be in [0, 1]")
    if probability == 1:
        return IMF_EDGES[-1]
    area = probability * IMF_AREA
    for lower, upper, slope, scale in IMF_SEGMENTS:
        span = scale * power_integral(lower, upper, slope)
        if area < span:
            exponent = 1.0 - slope
            mass = (lower ** exponent + exponent * area / scale) ** (1.0 / exponent)
            return min(upper, max(lower, mass))
        area -= span
    return IMF_EDGES[-1]


# Anchor the total at the previously calibrated density of low-mass stars.
# This lets the higher mass rates change independently.
SOLAR_LOW_MASS_DENSITY = 0.0670
SOLAR_DENSITY = SOLAR_LOW_MASS_DENSITY / (imf_cdf(0.60) - imf_cdf(HYDROGEN_LIMIT))

# Lookback time (Gyr), width (Gyr), and amplitude above the constant floor.
# Use the timing from Mor et al. (2019) and Sysoliatina & Just (2021).
THIN_DISC_BURSTS = ((2.57, 1.25, 2.0), (0.53, 0.35, 2.75))
MAX_BIRTHRATE = 1.0 + sum(amplitude for _, _, amplitude in THIN_DISC_BURSTS)
SOLAR_CALIBRATION_RADIUS_PC = 200


@dataclass(frozen=True, slots=True)
class Population:
    name: str
    low_age: float
    high_age: float
    mean_feh: float
    sigma_feh: float


POPULATIONS = (
    Population("Thin disc", 0.001, 10.0, -0.05, 0.20),
    Population("Thick disc", 8.0, 12.0, -0.60, 0.25),
    Population("Stellar halo", 10.0, 13.5, -1.60, 0.40),
    Population("Bulge", 8.0, 13.0, -0.05, 0.35),
)

# Jurić et al. (2008). Normalize thin, thick and halo together at the solar height.
DISCS = ((2600.0, 300.0, 1.0), (3600.0, 900.0, 0.12))
HALO_CORE_PC = 1000.0
BAR_COS, BAR_SIN = cos(BAR_ANGLE), sin(BAR_ANGLE)
BULGE_DENSITY = 6.65
BULGE_SCALES_PC = (775.0, 614.0, 450.0)
BULGE_PLANE_EXPONENT = 1.73
BAR_TAPER_END_PC = 6300.0
BAR_INNER_SCALE_PC = 1516.0
BAR_RADIAL_SCALE_PC = 1191.0
BAR_WIDTH_PC = 626.0
BAR_HEIGHT_PC = 180.0
# Fit the inner stellar surface densities and the long bar mass in Portail et al. (2017).
LONG_BAR_DENSITY = 50.45
INNER_DISK_BREAK_PC = 5250.0
INNER_DISK_EQUIVALENT_RADIUS_PC = 3391.0
# Refit the decline around the bar end to the ring-averaged Lian and Chiu profiles.
INNER_DISK_TRANSITION_PC = (4800.0, 7200.0)
INNER_DISK_TRANSITION_MAX_PC = 900.0
# Red-clump counts through the GaiaUnlimited survey window favour a gentler
# decline within the range tested against the published outer mass profiles.
OUTER_DISK_EXTRA_SLOPE = 0.12
OUTER_DISK_TRANSITION_PC = 250.0
OUTER_DISC_REJOIN_PC = (14500.0, 22000.0)
# Keep sampling bounds for cells touching the calibrated solar sphere on the old density law.
DISK_CALIBRATION_RADIUS_PC = SOLAR_CALIBRATION_RADIUS_PC + sqrt(2) * CELL_PC
THIN_DISC_FLARE_PER_KPC = 0.178
# Mean surviving mass per object in the thick and thin disc tracks is about 0.303 and 0.327 M☉.
THICK_TO_THIN_MEAN_MASS = 0.303 / 0.327


@dataclass(frozen=True, slots=True)
class OuterDiscProfile:
    slope: float = OUTER_DISK_EXTRA_SLOPE
    break_pc: float = 11000.0
    far_slope: float | None = None
    break_width_pc: float = OUTER_DISK_TRANSITION_PC
    bar_end_dip_scale: float = 1.0
    rejoin_outer_disc: bool = False
    thin_flare_slope: float = THIN_DISC_FLARE_PER_KPC

    def __post_init__(self):
        # Cell rejection sampling bounds depend on a nondecreasing effective radius.
        slopes = (self.slope,) if self.far_slope is None else (self.slope, self.far_slope)
        if any(not isfinite(slope) or slope <= -1 for slope in slopes):
            raise ValueError("Outer-disc slope corrections must be finite and greater than -1")
        if self.far_slope is not None and (
                not isfinite(self.break_pc) or self.break_pc < SUN[0] + SOLAR_CALIBRATION_RADIUS_PC):
            raise ValueError("The outer-disc break must be at or beyond the solar calibration")
        if not isfinite(self.break_width_pc) or self.break_width_pc <= 0:
            raise ValueError("The outer-disc break width must be finite and positive")
        if not 0 <= self.bar_end_dip_scale <= 1:
            raise ValueError("The disc transition at the bar end must lie between its smooth and calibrated forms")
        if not isfinite(self.thin_flare_slope) or self.thin_flare_slope < 0:
            raise ValueError("The outward thin-disc flare must be finite and nonnegative")
        if self.rejoin_outer_disc:
            start, end = OUTER_DISC_REJOIN_PC
            # The Bezier control points of the joining cubic must remain ordered
            # so the effective radius still increases through the join.
            start_radius, start_slope = outer_disc_radius_and_slope(start, self)
            end_radius, end_slope = outer_disc_radius_and_slope(end, DEFAULT_OUTER_DISC)
            if (min(start_slope, end_slope) < 0
                    or (start_slope + end_slope) * (end - start) > 3 * (end_radius - start_radius)):
                raise ValueError("The outer-disc profile cannot rejoin the default with a declining density")


DEFAULT_OUTER_DISC = OuterDiscProfile()


def smooth_radial_distance(distance, width=OUTER_DISK_TRANSITION_PC):
    return distance + width * expm1(-distance / width)


def outer_disc_radius_and_slope(radius, profile):
    distance = radius - SUN[0] - SOLAR_CALIBRATION_RADIUS_PC
    effective = radius + profile.slope * smooth_radial_distance(distance)
    slope = 1 - profile.slope * expm1(-distance / OUTER_DISK_TRANSITION_PC)
    if profile.far_slope is not None and radius > profile.break_pc:
        offset = radius - profile.break_pc
        adjustment = profile.far_slope - profile.slope
        effective += adjustment * smooth_radial_distance(offset, profile.break_width_pc)
        slope -= adjustment * expm1(-offset / profile.break_width_pc)
    return effective, slope


def rejoined_disc_radius(radius, profile):
    start, end = OUTER_DISC_REJOIN_PC
    if radius >= end:
        return outer_disc_radius_and_slope(radius, DEFAULT_OUTER_DISC)[0]
    start_radius, start_slope = outer_disc_radius_and_slope(start, profile)
    end_radius, end_slope = outer_disc_radius_and_slope(end, DEFAULT_OUTER_DISC)
    width = end - start
    t = (radius - start) / width
    return ((1 - t)**2 * ((1 + 2 * t) * start_radius + t * width * start_slope)
            + t**2 * ((3 - 2 * t) * end_radius - (1 - t) * width * end_slope))


def disk_equivalent_radius(radius, *, outer_disc=DEFAULT_OUTER_DISC):
    """Join the inner and outer profiles smoothly to the solar calibration."""
    outer_distance = radius - (SUN[0] + SOLAR_CALIBRATION_RADIUS_PC)
    if outer_distance > 0:
        if outer_disc.rejoin_outer_disc and radius > OUTER_DISC_REJOIN_PC[0]:
            return rejoined_disc_radius(radius, outer_disc)
        return outer_disc_radius_and_slope(radius, outer_disc)[0]
    anchor = SUN[0] - SOLAR_CALIBRATION_RADIUS_PC
    if radius >= anchor:
        return radius
    transition_start, transition_end = INNER_DISK_TRANSITION_PC
    if radius <= transition_start:
        return INNER_DISK_EQUIVALENT_RADIUS_PC
    span = anchor - INNER_DISK_BREAK_PC
    fraction = max(0.0, radius - INNER_DISK_BREAK_PC) / span
    # Cubic Hermite interpolation with slopes zero at the break and one at the anchor.
    effective = (INNER_DISK_EQUIVALENT_RADIUS_PC
                 + fraction**2 * ((anchor - INNER_DISK_EQUIVALENT_RADIUS_PC) * (3 - 2 * fraction)
                                  + span * (fraction - 1)))
    if radius < transition_end:
        t = (radius - transition_start) / (transition_end - transition_start)
        # C1 at both ends, with the strongest adjustment just beyond the bar.
        effective += outer_disc.bar_end_dip_scale * INNER_DISK_TRANSITION_MAX_PC * t**2 * (1 - t)**3 / (0.4**2 * 0.6**3)
    return effective


def disk_profile(radius, height, radial_scale, vertical_scale):
    return exp((SUN[0] - radius) / radial_scale - height / vertical_scale)


def disk_flare_factors(radius, *, outer_disc=DEFAULT_OUTER_DISC):
    """Stretch the vertical profiles at fixed disc columns beyond the solar control."""
    offset = radius_from_calibration(radius, 5000.0, 13000.0, guard_pc=DISK_CALIBRATION_RADIUS_PC)
    # Xiang et al. (2018) gives the outward thin-disc slope. Use a weaker
    # continuation inward and a conservative thick-disc slope.
    thin_slope = 0.085 if offset < 0 else outer_disc.thin_flare_slope
    return (1 + thin_slope * offset, 1 + 0.060 * offset)


def thick_disc_log_odds_shift(radius):
    offset = radius_from_calibration(radius, 5000.0, 14000.0, guard_pc=DISK_CALIBRATION_RADIUS_PC)
    return -(0.46 if offset < 0 else 0.55) * offset


def disk_weight_factors(radial, disk_radius, radial_upper, *, outer_disc=DEFAULT_OUTER_DISC):
    """Redistribute the stellar column toward the old disc inward and the young disc outward."""
    shift = thick_disc_log_odds_shift(radial)
    upper_shift = shift if radial_upper is None else thick_disc_log_odds_shift(radial_upper)
    if shift == upper_shift == 0:
        return 1.0, 1.0
    (rd1, zd1, w1), (rd2, zd2, w2) = DISCS
    thin = w1 * zd1 * exp((SUN[0] - disk_radius) / rd1)
    thick = w2 * zd2 * exp((SUN[0] - disk_radius) / rd2) * THICK_TO_THIN_MEAN_MASS
    if not thin or not thick:
        return 1.0, 1.0
    odds = thick / thin
    outer = disk_radius if radial_upper is None else disk_equivalent_radius(radial_upper, outer_disc=outer_disc)
    # The original odds increase with radius while the adjustment decreases.
    # Take opposite ends of the interval to bound each new fraction from above.
    min_odds = odds * exp(upper_shift)
    max_odds = odds * exp(shift + (outer - disk_radius) * (1 / rd1 - 1 / rd2))
    return ((1 + odds) / (1 + min_odds),
            (1 + 1 / odds) / (1 + 1 / max_odds))


def halo_profile(radius, height):
    return (hypot(SUN[0], HALO_CORE_PC) / hypot(radius, height / 0.64, HALO_CORE_PC)) ** 2.8


def bulge_profile(major, minor, height):
    length, width, depth = BULGE_SCALES_PC
    plane = (abs(major) / length)**BULGE_PLANE_EXPONENT + (abs(minor) / width)**BULGE_PLANE_EXPONENT
    return BULGE_DENSITY * exp(-0.5 * (plane + (height / depth)**2))


def long_bar_profile(major, minor, height, *, outer_major=None):
    """Flattened bar tapered at the ends and suppressed inside the bulge."""
    distance = abs(major)
    along = distance / BAR_TAPER_END_PC
    if along >= 1:
        return 0.0
    inner = distance if outer_major is None else outer_major
    inner_taper = -expm1(-0.5 * (inner / BAR_INNER_SCALE_PC)**2)
    outer_taper = (1 - along**8)**2
    return (LONG_BAR_DENSITY * inner_taper * outer_taper
            * exp(-distance / BAR_RADIAL_SCALE_PC - 0.5 * (minor / BAR_WIDTH_PC)**2 - height / BAR_HEIGHT_PC))


THIN_DENSITY = SOLAR_DENSITY / (
    sum(weight * disk_profile(SUN[0], SUN[2], rd, zd) for rd, zd, weight in DISCS)
    + 0.005 * halo_profile(SUN[0], SUN[2])
)


def densities_from_bounds(radial, height, major, minor, *,
                          long_bar=True, outer_major=None, radial_upper=None, thin_height=None, arms=1.0,
                          outer_disc=DEFAULT_OUTER_DISC):
    disk_radius = disk_equivalent_radius(radial, outer_disc=outer_disc)
    lower_flare = disk_flare_factors(radial, outer_disc=outer_disc)
    upper_flare = lower_flare if radial_upper is None else disk_flare_factors(radial_upper, outer_disc=outer_disc)
    mix = disk_weight_factors(radial, disk_radius, radial_upper, outer_disc=outer_disc)
    disc_densities = []
    if thin_height is None:
        thin_height = height
    for (rd, zd, weight), low, high, adjustment, z in zip(
            DISCS, lower_flare, upper_flare, mix, (thin_height, height)):
        # exp(-height/(zd * f))/f peaks at f = height/zd. Bound it
        # separately from the decreasing radial profile when sampling a cell.
        flare = min(high, max(low, z / zd))
        disc_densities.append(THIN_DENSITY * weight * disk_profile(disk_radius, z / flare, rd, zd) / flare
                              * adjustment)
    thin, thick = disc_densities
    bulge = bulge_profile(major, minor, height)
    if long_bar:
        bulge += long_bar_profile(major, minor, height, outer_major=outer_major)
    return (thin * arms, thick, THIN_DENSITY * 0.005 * halo_profile(radial, height), bulge)


def densities(position, *, long_bar=True, structured=True, outer_disc=DEFAULT_OUTER_DISC):
    x, y, z = position
    major = BAR_COS * x + BAR_SIN * y
    minor = -BAR_SIN * x + BAR_COS * y
    arms, warp = disc_structure(floor(x / CELL_PC), floor(y / CELL_PC), CELL_PC, SUN[0]) if structured else (1.0, 0.0)
    return densities_from_bounds(hypot(x, y), abs(z), major, minor, long_bar=long_bar,
                                 thin_height=abs(z - warp), arms=arms, outer_disc=outer_disc)


def min_abs(low, high):
    return max(low, -high, 0.0)


def cell_density_bounds(lower, upper, *, structured=True, outer_disc=DEFAULT_OUTER_DISC):
    """Bound density using the extrema of each factor over the cell."""
    x, y, z = lower
    X, Y, Z = upper
    radius = hypot(min_abs(x, X), min_abs(y, Y))
    outer_radius = hypot(max(abs(x), abs(X)), max(abs(y), abs(Y)))
    major_lo = BAR_COS * x + BAR_SIN * y
    major_hi = BAR_COS * X + BAR_SIN * Y
    major = min_abs(major_lo, major_hi)
    minor = min_abs(-BAR_SIN * X + BAR_COS * y, -BAR_SIN * x + BAR_COS * Y)
    # The bar's inner taper increases with distance along the axis while
    # its outer taper decreases, so bound them at opposite ends of the interval.
    arms = warp_low = warp_high = 0.0
    if structured:
        x0, y0 = floor(x / CELL_PC), floor(y / CELL_PC)
        x1, y1 = ceil(X / CELL_PC) - 1, ceil(Y / CELL_PC) - 1
        arms, warp_low = disc_structure(x0, y0, CELL_PC, SUN[0])
        warp_high = warp_low
        if x1 != x0 or y1 != y0:
            for cx, cy in product(range(x0, x1 + 1), range(y0, y1 + 1)):
                boost, warp = disc_structure(cx, cy, CELL_PC, SUN[0])
                arms = max(arms, boost)
                warp_low, warp_high = min(warp_low, warp), max(warp_high, warp)
    else:
        arms = 1.0
    return densities_from_bounds(radius, min_abs(z, Z), major, minor,
                                 outer_major=max(abs(major_lo), abs(major_hi)), radial_upper=outer_radius,
                                 thin_height=min_abs(z - warp_high, Z - warp_low), arms=arms, outer_disc=outer_disc)


def random_value(key, stage, index):
    sample = blake2b(pack(">Q", index) + stage, key=key, digest_size=8).digest()
    return (int.from_bytes(sample, "big") >> 11) * 2.0**-53


@dataclass(frozen=True, slots=True)
class AgeHeightRelation:
    """Thin-disc cohort scale height: birth height plus a linear rise that saturates."""
    birth_pc: float = 65.0
    slope_pc_per_gyr: float = 10.71
    saturation_gyr: float = 7.0

    def __post_init__(self):
        if not (self.birth_pc > 0 and self.slope_pc_per_gyr >= 0 and self.saturation_gyr > 0):
            raise ValueError("The age–height relation needs a positive birth height and nonnegative slope")


# Model 27 fits the 2–4, 4–6 and 6–8 Gyr half-mass heights at the solar radius in
# Imig et al. (2025). The earlier white-dwarf relation of Cukanovaite et al. and
# Roberts et al. (65 pc at birth plus 10.71 pc per Gyr) is the class default.
DEFAULT_AGE_HEIGHT = AgeHeightRelation(122.0, 37.0, 7.0)
WHITE_DWARF_AGE_HEIGHT = AgeHeightRelation()


def thin_disc_scale_height(age_gyr, relation=DEFAULT_AGE_HEIGHT):
    return relation.birth_pc + relation.slope_pc_per_gyr * min(age_gyr, relation.saturation_gyr)


def thin_disc_birthrate(age_gyr):
    return 1.0 + sum(amplitude * exp(-0.5 * ((age_gyr - center) / width)**2)
                     for center, width, amplitude in THIN_DISC_BURSTS)


def radius_from_calibration(radius_pc, inner_pc, outer_pc, *, guard_pc=SOLAR_CALIBRATION_RADIUS_PC):
    """Signed radial change in kpc beyond the calibrated solar neighbourhood."""
    offset = min(outer_pc, max(inner_pc, radius_pc)) - SUN[0]
    return copysign(max(0.0, abs(offset) - guard_pc), offset) / 1000


def thin_disc_iron_offset(radius_pc):
    """Approximate the radial Fe/H gradient and its flattening inside 6 kpc."""
    disc_offset = radius_from_calibration(radius_pc, 6000, 15000)
    inner_offset = max(0.0, 6000 - max(3000, radius_pc)) / 1000
    return -0.070 * disc_offset + 0.035 * inner_offset


def thin_disc_age_tilt(radius_pc):
    """Give more weight to old stars inward and younger stars farther out."""
    offset = radius_from_calibration(radius_pc, 5000, 12000)
    return -0.012 * offset - 0.023 * max(0, offset)


def sample_age(population, height, key, index, *, age_tilt=0.0, age_height=DEFAULT_AGE_HEIGHT):
    profile = POPULATIONS[population]
    age_span = profile.high_age - profile.low_age
    if population != 0:
        return profile.low_age + age_span * random_value(key, b"age", index)

    # Condition formation per unit area on height with the normalized vertical
    # profile exp(-|z|/h)/h. The peak bounds that factor over the supported ages.
    min_height = thin_disc_scale_height(profile.low_age, age_height)
    max_height = thin_disc_scale_height(profile.high_age, age_height)
    peak = min(max_height, max(min_height, height))
    peak_log_weight = -height / peak - log(peak)
    tilt_peak = profile.high_age if age_tilt > 0 else profile.low_age
    attempt = 0
    while True:
        suffix = pack(">Q", attempt)
        age = profile.low_age + age_span * random_value(key, b"age:" + suffix, index)
        scale = thin_disc_scale_height(age, age_height)
        log_weight = -height / scale - log(scale) + age_tilt * (age - tilt_peak)
        acceptance = exp(log_weight - peak_log_weight) * thin_disc_birthrate(age) / MAX_BIRTHRATE
        if random_value(key, b"age-accept:" + suffix, index) < acceptance:
            return age
        attempt += 1


def poisson(mean, rng):
    # Count unit-rate exponential arrivals in a time interval of length mean.
    count = 0
    arrival = rng.expovariate(1)
    while arrival < mean:
        count += 1
        arrival += rng.expovariate(1)
    return count


@dataclass(frozen=True, slots=True)
class Birth:
    cell: tuple[int, int, int]
    population: int
    index: int
    position_pc: tuple[float, float, float]
    initial_mass: float
    age_gyr: float
    feh: float
    group_id: tuple[int, int, int] | None = None
    component: int = 0
    system_size: int = 1
    orbit: Orbit | None = None

    @property
    def system_id(self):
        if self.group_id is not None:
            return (*self.group_id, self.population, -1 - self.index)
        return (*self.cell, self.population, self.index)

    @property
    def id(self):
        # Primaries keep their Model 25 identifiers. Companions append their component number.
        return self.system_id if self.component == 0 else (*self.system_id, self.component)


def system_members(birth, key, index):
    """Expand a sampled object into its coeval system, or nothing if it is a companion slot."""
    plan = system_plan(birth.initial_mass, key, index)
    if plan is None:
        return ()
    if plan.size == 1:
        return (birth,)
    members = [replace(birth, system_size=plan.size)]
    for component, (mass, orbit) in enumerate(zip(plan.masses[1:], plan.orbits), start=1):
        members.append(replace(birth, initial_mass=mass, component=component, system_size=plan.size,
                               orbit=orbit))
    return tuple(members)


def cell_births(seed, cell, center=None, radius_pc=None, *, regional=True, structured=True,
                outer_disc=DEFAULT_OUTER_DISC, age_height=DEFAULT_AGE_HEIGHT):
    """Generate a fixed cell. An optional sphere crops its output without changing IDs."""
    lower = tuple(axis * CELL_PC for axis in cell)
    upper = tuple(axis + CELL_PC for axis in lower)
    _, warp = disc_structure(*cell[:2], CELL_PC, SUN[0]) if structured else (1.0, 0.0)
    bounds = cell_density_bounds(lower, upper, structured=structured, outer_disc=outer_disc)
    for population, bound in enumerate(bounds):
        key = blake2b(pack(">QQqqqB", CELL_LAYOUT_VERSION, seed, *cell, population),
                      digest_size=16).digest()
        rng = Random(key)
        count = poisson(bound * CELL_PC**3, rng)
        profile = POPULATIONS[population]
        for index in range(count):
            position = tuple(axis + rng.random() * CELL_PC for axis in lower)
            threshold = bound * rng.random()
            if center is not None and hypot(*(a - b for a, b in zip(position, center))) > radius_pc:
                continue
            if threshold >= densities(position, structured=structured, outer_disc=outer_disc)[population]:
                continue
            age_tilt, iron_offset = 0.0, 0.0
            height = abs(position[2])
            if population == 0:
                radius = hypot(position[0], position[1])
                height = abs(position[2] - warp) / disk_flare_factors(radius, outer_disc=outer_disc)[0]
                if regional:
                    age_tilt = thin_disc_age_tilt(radius)
                    iron_offset = thin_disc_iron_offset(radius)
            age = sample_age(population, height, key, index, age_tilt=age_tilt, age_height=age_height)
            mass = initial_mass(random_value(key, b"mass", index))
            if structured and age < YOUNG_GROUP_AGE_GYR:
                continue
            metal_u = 1.0 - random_value(key, b"metallicity", index)
            metal_v = random_value(key, b"metallicity-angle", index)
            normal = sqrt(-2 * log(metal_u)) * cos(tau * metal_v)
            feh = profile.mean_feh + profile.sigma_feh * normal + iron_offset
            yield from system_members(Birth(cell, population, index, position, mass, age, feh), key, index)


def neighbourhood(seed, radius_pc, center=SUN, *, regional=True, structured=True, outer_disc=DEFAULT_OUTER_DISC,
                  age_height=DEFAULT_AGE_HEIGHT):
    if not 0 <= seed < 2**64:
        raise ValueError("seed must be an unsigned 64-bit integer")
    if not 0 < radius_pc <= 1000:
        raise ValueError("radius must be in (0, 1000] pc")
    ranges = [range(floor((axis - radius_pc) / CELL_PC),
                    floor((axis + radius_pc) / CELL_PC) + 1) for axis in center]
    for cell in product(*ranges):
        lower = tuple(axis * CELL_PC for axis in cell)
        minimum = [min_abs(lo - axis, lo + CELL_PC - axis) for lo, axis in zip(lower, center)]
        if hypot(*minimum) <= radius_pc:
            yield from cell_births(seed, cell, center, radius_pc, regional=regional, structured=structured,
                                   outer_disc=outer_disc, age_height=age_height)
    if structured:
        from .clusters import groups_in_sphere, member_births

        for group in groups_in_sphere(seed, center, radius_pc):
            yield from (birth for birth in member_births(group) if hypot(
                *(a - b for a, b in zip(birth.position_pc, center))) <= radius_pc)
