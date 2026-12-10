"""Stellar properties from MIST v1.2 and Montréal white dwarf cooling tables."""
from bisect import bisect_left, bisect_right
from collections import defaultdict
import csv
from dataclasses import dataclass
from functools import lru_cache
import gzip
from hashlib import blake2b
from math import log10, sqrt
from pathlib import Path
from statistics import NormalDist
from struct import pack

from .cool_dwarfs import apply_subdwarf_scale, brown_dwarf_sample, low_mass_sample, unit
from .model import HYDROGEN_LIMIT
from .photometry import DWARF_KINDS, gaia_offsets

DATA = Path(__file__).with_name("data")
SOLAR_TEMPERATURE = 5772.0

# Hollands et al. (2024), Table 2 Fit 2, from 1 to 6 solar masses. Outside
# that range use the low/high anchors from Miller et al. (2026), Table 4.
WD_BIRTH_MASSES = (0.84, 1.00, 1.25, 1.50, 2.00, 2.50, 3.00, 3.50, 4.00, 5.00, 6.00, 8.39)
WD_REMNANT_MASSES = (0.520, 0.551, 0.594, 0.613, 0.631, 0.657, 0.711, 0.760, 0.835, 0.875, 0.912, 1.280)
WD_MASS_SPREAD = NormalDist(0.0, 0.045)


def bracket(grid, value):
    """Return the neighbouring indices and an interpolation weight, clamped at the ends."""
    upper = bisect_right(grid, value)
    if upper == 0:
        return 0, 0, 0.0
    if upper == len(grid):
        return upper - 1, upper - 1, 0.0
    lower = upper - 1
    return lower, upper, (value - grid[lower]) / (grid[upper] - grid[lower])


def blend(left, right, weight):
    return tuple(a + (b - a) * weight for a, b in zip(left, right))


def blend_phase(left, right, weight):
    if left is None or right is None:
        return left if left is not None else right
    if left[-1] != right[-1]:
        return left if weight < 0.5 else right
    return (*blend(left[:-1], right[:-1], weight), left[-1])


@dataclass(frozen=True, slots=True)
class Isochrone:
    masses: tuple
    properties: tuple  # current mass, log T, log L, G, BP−RP, Ks and MIST phase

    def sample(self, mass):
        if mass > self.masses[-1]:
            return None
        if mass < self.masses[0]:
            # The MIST grid starts at 0.10 M☉. Extend its low-mass tangent in log M.
            lower, upper = 0, bisect_left(self.masses, self.masses[0] * 1.1)
            weight = log10(mass / self.masses[lower]) / log10(self.masses[upper] / self.masses[lower])
        else:
            lower, upper, weight = bracket(self.masses, mass)
        return blend_phase(self.properties[lower], self.properties[upper], weight)


@dataclass(frozen=True, slots=True)
class Tracks:
    ages: tuple
    isochrones: tuple
    end_masses: tuple
    end_ages: tuple

    @classmethod
    def from_rows(cls, grouped):
        ages = tuple(sorted(grouped))
        isochrones = tuple(
            Isochrone(tuple(row[0] for row in grouped[age]), tuple(row[1:] for row in grouped[age]))
            for age in ages
        )
        # Ignore variations in the upper grid ceiling before the physical turnoff.
        # After that point, monotonically falling terminal masses give a death clock.
        end_masses, end_ages = [], []
        for age, track in zip(ages, isochrones):
            terminal_mass = track.masses[-1]
            if age >= 6.0 and (not end_masses or -terminal_mass > end_masses[-1]):
                end_masses.append(-terminal_mass)
                end_ages.append(age)
        return cls(ages, isochrones, tuple(end_masses), tuple(end_ages))

    def end_age(self, mass):
        lower, upper, weight = bracket(self.end_masses, -mass)
        return self.end_ages[lower] + weight * (self.end_ages[upper] - self.end_ages[lower])

    def sample(self, mass, log_age):
        lower, upper, weight = bracket(self.ages, log_age)
        return blend_phase(self.isochrones[lower].sample(mass),
                           self.isochrones[upper].sample(mass), weight)


@dataclass(frozen=True, slots=True)
class Star:
    kind: str
    mass: float
    temperature: float | None = None
    luminosity: float | None = None
    absolute_g: float | None = None
    bp_rp: float | None = None
    absolute_ks: float | None = None
    phase: float | None = None

    @property
    def radius(self):
        if self.temperature and self.luminosity:
            return sqrt(self.luminosity) * (SOLAR_TEMPERATURE / self.temperature)**2
        return None


KIND_ORDER = ("O", "B", "A", "F", "G", "K", "M", "L", "Pre-main sequence", "Evolved",
              "Wolf–Rayet", "White dwarf", "Brown dwarf", "Neutron star", "Black hole")
VISIBLE_STARS = frozenset(KIND_ORDER[:-3])


def spectral_kind(temperature, phase):
    if phase < 0:
        return "Pre-main sequence"
    if phase == 9:
        return "Wolf–Rayet"
    if phase > 0:
        return "Evolved"
    for minimum, kind in ((32000, "O"), (10000, "B"), (7500, "A"), (6000, "F"),
                          (5300, "G"), (3870, "K"), (2350, "M")):
        if temperature >= minimum:
            return kind
    return "L"


def cummings_white_dwarf_mass(mass):
    # Cummings et al. (2018), MIST-based piecewise initial–final mass fit.
    if mass <= 2.85:
        return 0.489 + 0.080 * mass
    if mass <= 3.60:
        return 0.184 + 0.187 * mass
    return 0.471 + 0.107 * mass


def white_dwarf_mass(mass):
    lower, upper, weight = bracket(WD_BIRTH_MASSES, mass)
    low_mass, high_mass = WD_REMNANT_MASSES[lower], WD_REMNANT_MASSES[upper]
    return low_mass + weight * (high_mass - low_mass)


def sample_white_dwarf_mass(birth, cooling_grid_max):
    mean = white_dwarf_mass(birth.initial_mass)
    key = blake2b(pack(">ddd", *birth.position_pc), person=b"wd mass scatter", digest_size=8).digest()
    uniform = ((int.from_bytes(key, "big") >> 12) + 0.5) * 2.0**-52
    # Sample the spread within the single-star mass range and cooling coverage.
    low = WD_MASS_SPREAD.cdf(0.49 - mean)
    high = WD_MASS_SPREAD.cdf(min(birth.initial_mass, cooling_grid_max) - mean)
    return mean + WD_MASS_SPREAD.inv_cdf(low + uniform * (high - low))


@dataclass(frozen=True, slots=True)
class StellarGrid:
    metallicities: tuple
    tracks: tuple
    wd_masses: tuple
    cooling_ages: tuple
    cooling_values: tuple

    def cooling(self, mass, age):
        lower, upper, mass_weight = bracket(self.wd_masses, mass)
        readings = []
        for index in (lower, upper):
            lo, hi, age_weight = bracket(self.cooling_ages[index], age)
            values = self.cooling_values[index]
            readings.append(blend(values[lo], values[hi], age_weight))
        return blend(*readings, mass_weight)

    def evolve(self, birth, *, calibrated=True, metallicity_calibration=True, extended=True,
               faint_calibration=True, remnant_calibration=True):
        mass = birth.initial_mass
        if mass < HYDROGEN_LIMIT:
            if extended:
                log_t, log_l, ks, g, color = brown_dwarf_sample(
                    mass, birth.age_gyr, birth.feh, calibrated, faint_calibration=faint_calibration)
                return Star("Brown dwarf", mass, 10**log_t, 10**log_l, g, color, ks)
            return Star("Brown dwarf", mass)
        lo, hi, metal_weight = bracket(self.metallicities, birth.feh)
        low_tracks, high_tracks = self.tracks[lo], self.tracks[hi]
        log_age = 9.0 + log10(birth.age_gyr)
        low_end, high_end = low_tracks.end_age(mass), high_tracks.end_age(mass)
        end = low_end + metal_weight * (high_end - low_end)
        if log_age >= end:
            if mass >= 25.0:
                return Star("Black hole", mass * 0.2)
            if mass >= 8.0:
                return Star("Neutron star", 1.4)
            final_mass = (sample_white_dwarf_mass(birth, self.wd_masses[-1]) if remnant_calibration
                          else cummings_white_dwarf_mass(mass))
            cooling_age = birth.age_gyr - 10.0 ** (end - 9.0)
            log_t, log_l, g, color = self.cooling(final_mass, cooling_age)
            return Star("White dwarf", final_mass, 10**log_t, 10**log_l, g, color)
        properties = blend_phase(low_tracks.sample(mass, log_age),
                                 high_tracks.sample(mass, log_age), metal_weight)
        if properties is None:
            raise ValueError(f"Missing pre-remnant track at {mass=} and {log_age=}")
        current_mass, log_t, log_l, g, color, ks, phase = properties
        temperature = 10**log_t
        kind = spectral_kind(temperature, phase)
        if calibrated and kind in DWARF_KINDS:
            delta_g, delta_color = gaia_offsets(ks, birth.feh, metallicity=metallicity_calibration)
            g += delta_g
            color += delta_color
        if extended and mass < 0.13:
            low = low_mass_sample(mass, birth.age_gyr, birth.feh, calibrated,
                                  faint_calibration=faint_calibration)
            log_t, log_l, ks, g, color = blend(
                (log_t, log_l, ks, g, color), low, unit((0.13-mass)/0.03))
            temperature = 10**log_t
            kind = spectral_kind(temperature, phase)
        if extended and calibrated and kind in DWARF_KINDS:
            g, color = apply_subdwarf_scale(ks, birth.feh, g, color)
        return Star(kind, mass if mass < 0.1 else min(mass, current_mass),
                    temperature, 10**log_l, g, color, ks, phase)


@lru_cache(maxsize=1)
def load_grid():
    grouped = defaultdict(lambda: defaultdict(list))
    with gzip.open(DATA / "mist.csv.gz", "rt", newline="") as table:
        rows = csv.reader(table)
        next(rows)
        for row in rows:
            feh, age, *properties = map(float, row)
            grouped[feh][age].append(tuple(properties))
    metallicities = tuple(sorted(grouped))
    tracks = tuple(Tracks.from_rows(grouped[feh]) for feh in metallicities)

    cooling = defaultdict(list)
    with gzip.open(DATA / "white_dwarfs.csv.gz", "rt", newline="") as table:
        rows = csv.reader(table)
        next(rows)
        for row in rows:
            mass, age, *values = map(float, row)
            cooling[mass].append((age, *values))
    masses = tuple(sorted(cooling))
    curves = tuple(sorted(cooling[mass]) for mass in masses)
    return StellarGrid(metallicities, tracks, masses,
                       tuple(tuple(row[0] for row in curve) for curve in curves),
                       tuple(tuple(row[1:] for row in curve) for curve in curves))
