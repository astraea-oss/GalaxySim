"""Planetesimal belts: the Sibthorpe et al. (2018) population evolved with Wyatt et al. (2007).

Every eligible host is born with one main planetesimal belt (Sibthorpe et al. 2018, §4):
log-normal initial mass (σ = 1.14 dex), radius dN/dr ∝ r^-1.7 between 1 and 1000 au,
full width dr = r/2, ρ = 2700 kg m⁻³, e = I and q = 11/6 (dN/dD ∝ D^-3.5).

Mass decays by steady-state collisional grinding (Wyatt et al. 2007, Eqs. 9–12):
M(t) = M(0) / (1 + t / t_c(0)). The printed coefficient 3.8 in Eq. 9 gives years, so
``collision_time_myr`` uses 3.8×10⁻⁶ for Myr (Marino et al. 2020 note the same correction).

The population fit constrains A = D_c^½ Q_D*^⅚ e^-5/3 = 5.5×10⁵ and B = M_mid D_c^-½ =
0.1 M⊕ km^-½ but leaves the cascade's top size D_c free. A ``Scenario`` fixes D_c and e and
solves M_mid and Q_D* from A and B.

Belt radii are the model's radii, as in Sibthorpe et al., who treat them as blackbody
radii and use the same r for the dynamics. Resolved cold belts are typically larger than
their blackbody radii (Pawellek & Krivov 2015); ``radius_factor`` is a sensitivity option.
"""
from dataclasses import dataclass
from hashlib import blake2b
from math import exp, inf, pi, sqrt
from random import Random
from struct import pack

AU_M = 1.495978707e11
EARTH_KG = 5.9722e24
RHO = 2700.0
SIZE_INDEX = 11 / 6
RADIUS_RANGE_AU = (1.0, 1000.0)
RADIUS_GAMMA = -1.7  # dN/dr ∝ r^γ
WIDTH_RATIO = 0.5  # full width dr / r
MASS_SIGMA_DEX = 1.14
FIT_A = 5.5e5  # D_c^½ Q_D*^⅚ e^-5/3 (km^½ J^⅚ kg^-⅚)
FIT_B = 0.1  # M_mid D_c^-½ (M⊕ km^-½)
MIN_RETAINED = 0.1  # a sculpted belt keeping less than this fraction of its width is removed
GAME_BELT_EARTH = 1e-4  # gameplay threshold: a quarter of the asteroid belt's mass
DWARF_PLANET_KM = 400.0
DUST_FLOOR_UM = 1.0  # provisional minimum grain size around M dwarfs, where blow-out fails
M_DWARF_MASS = 0.6


@dataclass(frozen=True, slots=True)
class Scenario:
    d_c_km: float = 100.0
    eccentricity: float = 0.05

    @property
    def m_mid(self):
        return FIT_B * sqrt(self.d_c_km)

    @property
    def q_d(self):
        return (FIT_A * self.eccentricity ** (5 / 3) / sqrt(self.d_c_km)) ** (6 / 5)


DEFAULT_SCENARIO = Scenario()


@dataclass(frozen=True, slots=True)
class Belt:
    host: tuple  # component numbers the belt orbits, e.g. (0,) or (0, 1)
    kind: str  # "main" or "inner"
    inner_au: float
    outer_au: float
    initial_mass_earth: float
    mass_earth: float
    fractional_luminosity: float
    temperature_k: float | None
    largest_body_km: float
    composition: str  # "rocky", "mixed" or "icy" against the formation snow line

    @property
    def radius_au(self):
        return (self.inner_au + self.outer_au) / 2

    @property
    def width_ratio(self):
        return (self.outer_au - self.inner_au) / self.radius_au

    @property
    def is_game_belt(self):
        return self.mass_earth >= GAME_BELT_EARTH

    @property
    def has_dwarf_planets(self):
        # One body of size D_c needs the cascade to hold at least that much mass.
        body = RHO * pi / 6 * (self.largest_body_km * 1e3) ** 3 / EARTH_KG
        return self.largest_body_km >= DWARF_PLANET_KM and self.mass_earth >= body


# --- Wyatt et al. (2007) collisional evolution -----------------------------------------

def x_c(r_au, star_mass, scenario):
    """Eq. 11 with e = I: smallest planetesimal able to destroy one of size D_c, over D_c."""
    e = scenario.eccentricity
    return 1.3e-3 * (scenario.q_d * r_au / (star_mass * 2.25 * e * e)) ** (1 / 3)


def g_factor(x, q=SIZE_INDEX):
    """Eq. 10."""
    return ((x ** (5 - 3 * q) - 1) + (6 * q - 10) / (3 * q - 4) * (x ** (4 - 3 * q) - 1)
            + (3 * q - 5) / (3 * q - 3) * (x ** (3 - 3 * q) - 1))


def collision_time_myr(mass_earth, r_au, width_ratio, star_mass, scenario):
    """Eq. 9 in Myr (coefficient 3.8×10⁻⁶), with q = 11/6 and e = I."""
    x = x_c(r_au, star_mass, scenario)
    if x >= 1 or mass_earth <= 0:
        return inf  # no projectile in the cascade can destroy the largest bodies
    return (3.8e-6 * RHO * r_au ** 3.5 * width_ratio * scenario.d_c_km / (sqrt(star_mass) * mass_earth)
            * 8 / (9 * g_factor(x)))


def evolved_mass(initial_mass, r_au, width_ratio, star_mass, age_myr, scenario):
    """Eq. 12."""
    t_c = collision_time_myr(initial_mass, r_au, width_ratio, star_mass, scenario)
    return initial_mass if t_c == inf else initial_mass / (1 + age_myr / t_c)


def blowout_um(luminosity, star_mass):
    """Eq. 5, diameter in µm."""
    return 0.8 * (luminosity / star_mass) * (2700 / RHO)


def smallest_grain_um(luminosity, star_mass):
    size = blowout_um(luminosity, star_mass)
    return max(size, DUST_FLOOR_UM) if star_mass < M_DWARF_MASS else size


def cross_section_au2(mass_earth, d_min_um, d_c_km):
    """Total cross-section of a q = 11/6 cascade from d_min to D_c holding ``mass_earth``."""
    d_min, d_max = d_min_um * 1e-6, d_c_km * 1e3
    # n(D) = K D^-3.5: M = ρπK/3 (√D_max − √D_min), σ = πK/2 (1/√D_min − 1/√D_max)
    k = mass_earth * EARTH_KG * 3 / (RHO * pi * (sqrt(d_max) - sqrt(d_min)))
    return pi * k / 2 * (1 / sqrt(d_min) - 1 / sqrt(d_max)) / AU_M ** 2


def fractional_luminosity(mass_earth, r_au, luminosity, star_mass, scenario):
    """Eq. 4: f = σ / (4π r²)."""
    if not luminosity or mass_earth <= 0:
        return 0.0
    d_min = smallest_grain_um(luminosity, star_mass)
    return cross_section_au2(mass_earth, d_min, scenario.d_c_km) / (4 * pi * r_au ** 2)


def dust_temperature(r_au, luminosity):
    """Eq. 7, blackbody grains."""
    return 278.3 * luminosity ** 0.25 / sqrt(r_au) if luminosity and luminosity > 0 else None


def planck_ratio(wavelength_um, temperature):
    """B_ν(T) / T⁴ up to a constant, for flux-ratio calculations."""
    x = 14387.77 / (wavelength_um * temperature)
    if x > 700:
        return 0.0
    return 1 / ((exp(x) - 1) * temperature ** 4)


def flux_ratio(f, dust_k, star_k, wavelength_um=100.0):
    """Disc-to-photosphere flux density ratio for blackbody dust with fractional luminosity f."""
    if not f or not dust_k or not star_k:
        return 0.0
    return f * planck_ratio(wavelength_um, dust_k) / planck_ratio(wavelength_um, star_k)


# --- Population draws ----------------------------------------------------------------

def belt_key(seed, host_id, stream=b"belts"):
    return blake2b(pack(">Q", seed % 2**64) + repr(tuple(host_id)).encode(), person=stream,
                   digest_size=16).digest()


def sample_radius(u):
    low, high = RADIUS_RANGE_AU
    k = RADIUS_GAMMA + 1  # −0.7
    return (low ** k + u * (high ** k - low ** k)) ** (1 / k)


def sample_initial_mass(rng, scenario):
    return scenario.m_mid * 10 ** (MASS_SIGMA_DEX * rng.gauss(0, 1))


def draw_main_belt(seed, host_id, scenario=DEFAULT_SCENARIO, radius_factor=1.0):
    """(radius in au, initial mass in M⊕) of the host's birth belt."""
    rng = Random(belt_key(seed, host_id))
    radius = sample_radius(rng.random()) * radius_factor
    return radius, sample_initial_mass(rng, scenario)


def snow_line_au(star_mass):
    """Formation snow line, the microlensing convention 2.7 au (M★/M☉)."""
    return 2.7 * star_mass


def composition(inner, outer, snow):
    return "rocky" if outer <= snow else "icy" if inner >= snow else "mixed"


# --- Sculpting -----------------------------------------------------------------------

def chaotic_zone(a_au, eccentricity, mass_ratio):
    """Radial range a planet clears: its radial excursion plus the chaotic-zone half width.

    Wisdom (1980) Δa = 1.3 μ^(2/7) a for near-circular orbits; Mustill & Wyatt (2012)
    Δa = 1.8 e^(1/5) μ^(1/5) a once e exceeds about 0.21 μ^(3/7).
    """
    width = 1.3 * mass_ratio ** (2 / 7)
    if eccentricity > 0.21 * mass_ratio ** (3 / 7):
        width = max(width, 1.8 * eccentricity ** 0.2 * mass_ratio ** 0.2)
    width *= a_au
    return a_au * (1 - eccentricity) - width, a_au * (1 + eccentricity) + width


def free_segments(interval, blocked):
    segments = [interval]
    for low, high in blocked:
        next_segments = []
        for a, b in segments:
            if high <= a or low >= b:
                next_segments.append((a, b))
                continue
            if low > a:
                next_segments.append((a, low))
            if high < b:
                next_segments.append((high, b))
        segments = next_segments
    return segments


def sculpt(inner, outer, allowed, blocked):
    """Widest part of [inner, outer] inside ``allowed`` and clear of ``blocked`` zones.

    Mass per unit radius is taken as uniform across the belt, so the retained mass fraction
    is the retained width fraction. Returns (inner, outer, fraction) or None.
    """
    low, high = max(inner, allowed[0]), min(outer, allowed[1])
    if high <= low:
        return None
    segments = free_segments((low, high), blocked)
    if not segments:
        return None
    a, b = max(segments, key=lambda s: s[1] - s[0])
    fraction = (b - a) / (outer - inner)
    if fraction < MIN_RETAINED:
        return None
    return a, b, fraction


def build_belt(host, kind, inner, outer, initial_mass, *, birth_mass, luminosity, age_myr, scenario, snow,
               widening=1.0):
    """Evolve a sculpted annulus and package it. Grinding uses the birth mass of the host."""
    radius = (inner + outer) / 2
    width = (outer - inner) / radius
    mass = evolved_mass(initial_mass, radius, width, birth_mass, age_myr, scenario)
    inner_now, outer_now = inner * widening, outer * widening
    radius_now = radius * widening
    return Belt(host, kind, inner_now, outer_now, initial_mass, mass,
                fractional_luminosity(mass, radius_now, luminosity, birth_mass / widening, scenario),
                dust_temperature(radius_now, luminosity), scenario.d_c_km,
                composition(inner, outer, snow))


def describe_belt(belt):
    if belt.composition == "rocky":
        name = "asteroid belt"
    elif belt.composition == "mixed":
        name = "asteroid belt (rocky and icy)"
    else:
        name = "Kuiper belt"
    if not belt.is_game_belt:
        name = "sparse " + name
    return name


def mass_label(mass_earth):
    """Mass relative to the asteroid belt (4.0×10⁻⁴ M⊕)."""
    ratio = mass_earth / 4.0e-4
    return f"{ratio:.2g}× asteroid belt" if ratio < 100 else f"{mass_earth:.2g} M⊕"
