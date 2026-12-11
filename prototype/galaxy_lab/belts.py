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
from math import exp, inf, log, pi, sqrt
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


# Large bodies above the cascade (Phase 4b.2). Their birth size distribution continues the
# cascade's dN/dD ∝ D^-3.5 from D_c to LARGE_D_MAX_KM by default; 5.5 approximates the steep
# main-belt distribution above about 100 km (Bottke et al. 2005). None means cascade only.
LARGE_D_MAX_KM = 1000.0
LARGE_BINS = 12
# Solids budget for a belt annulus: a multiple of the minimum-mass solar nebula, Σ = 7.1 g cm⁻²
# (r/au)^-1.5 in rock, ×4.2 beyond the snow line (Hayashi 1981), scaled with stellar mass.
MMSN_ROCK = 7.1
MMSN_ICE_FACTOR = 4.2
BUDGET_MMSN = 10.0  # provisional upper end of disc solids
AU_CM = 1.495978707e13
EARTH_G = 5.9722e27


@dataclass(frozen=True, slots=True)
class Scenario:
    d_c_km: float = 100.0
    eccentricity: float = 0.05
    large_slope: float | None = 3.5
    strength_index: float = 1.36  # Q_D* ∝ D^b above D_c, anchored at the fitted Q_D* (Benz & Asphaug 1999 gravity regime)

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
    kind: str  # "main" (Sibthorpe population) or "warm" (second belt at the snow line)
    inner_au: float
    outer_au: float
    initial_mass_earth: float  # cascade at birth, after sculpting
    mass_earth: float  # cascade plus surviving large bodies
    fractional_luminosity: float  # from the cascade only
    temperature_k: float | None
    largest_body_km: float
    composition: str  # "rocky", "mixed" or "icy" against the formation snow line
    cascade_mass_earth: float = 0.0
    large_mass_earth: float = 0.0
    large_bodies: int = 0  # surviving bodies larger than D_c
    over_budget: bool = False  # the fitted cascade alone exceeds the solids budget
    self_limited: bool = False  # large bodies grind among themselves within the age (decay applied)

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
        return self.largest_body_km >= DWARF_PLANET_KM and self.large_bodies > 0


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


# --- Large bodies --------------------------------------------------------------------

def _kernel_integral(target, low, high):
    """∫ (D + d)² d^-3.5 dd from low to high (km), the Wyatt Eq. 10 collision kernel."""
    if high <= low:
        return 0.0
    f = lambda d: -target ** 2 / 2.5 * d ** -2.5 - 2 * target / 1.5 * d ** -1.5 - 2 * d ** -0.5
    return f(high) - f(low)


def disruption_ratio(diameter, x_cascade, scenario):
    """X(D): smallest disruptive projectile over target size, anchored at D_c."""
    return x_cascade * (diameter / scenario.d_c_km) ** (scenario.strength_index / 3)


def hazard_ratio(diameter, x_cascade, scenario):
    """φ(D) = I(D) / I(D_c): disruption rate of a size-D body relative to the cascade's top bodies."""
    d_c = scenario.d_c_km
    reference = _kernel_integral(d_c, x_cascade * d_c, d_c)
    if reference <= 0:
        return 0.0
    return _kernel_integral(diameter, disruption_ratio(diameter, x_cascade, scenario) * diameter, d_c) / reference


def large_birth_bins(scenario):
    """[(diameter km, birth mass per unit cascade birth mass)] for log bins from D_c to D_max."""
    if scenario.large_slope is None:
        return []
    d_c, slope = scenario.d_c_km, scenario.large_slope
    edges = [d_c * (LARGE_D_MAX_KM / d_c) ** (i / LARGE_BINS) for i in range(LARGE_BINS + 1)]
    bins = []
    for low, high in zip(edges, edges[1:]):
        k = 4 - slope  # ∫ D^(3 - s) dD
        integral = log(high / low) if abs(k) < 1e-9 else (high ** k - low ** k) / k
        bins.append((sqrt(low * high), d_c ** (slope - 3.5) * integral / (2 * sqrt(d_c))))
    return bins


def body_mass_earth(diameter_km):
    return RHO * pi / 6 * (diameter_km * 1e3) ** 3 / EARTH_KG


def solids_budget_earth(inner, outer, star_mass, snow):
    """BUDGET_MMSN × minimum-mass solar nebula solids in the annulus (birth frame)."""
    steps, total = 40, 0.0
    width = (outer - inner) / steps
    for i in range(steps):
        r = inner + (i + 0.5) * width
        sigma = MMSN_ROCK * r ** -1.5 * (MMSN_ICE_FACTOR if r > snow else 1.0) * star_mass
        total += 2 * pi * r * width * AU_CM ** 2 * sigma
    return BUDGET_MMSN * total / EARTH_G


def _poisson_count(mean, rng):
    if mean <= 0:
        return 0
    if mean > 500:
        return max(0, round(rng.gauss(mean, sqrt(mean))))
    limit, product, count = exp(-mean), rng.random(), 0
    while product > limit:
        product *= rng.random()
        count += 1
    return count


def large_bodies(initial_cascade, budget, radius, width, birth_mass, age_myr, scenario, rng, extra_loss=1.0):
    """Surviving large bodies: (mass in M⊕, count, largest km, self-limited flag).

    ``extra_loss`` (≥ 1) is an additional depletion from a giant-planet instability (Phase 4d),
    applied once to every size bin before the bodies are drawn.
    """
    bins = large_birth_bins(scenario)
    if not bins or initial_cascade <= 0:
        return 0.0, 0, 0.0, False
    birth_total = initial_cascade * sum(share for _, share in bins)
    scale = min(1.0, max(0.0, budget - initial_cascade) / birth_total) if birth_total > 0 else 0.0
    x = x_c(radius, birth_mass, scenario)
    t_c0 = collision_time_myr(initial_cascade, radius, width, birth_mass, scenario)
    decay = 0.0 if t_c0 == inf else log(1 + age_myr / t_c0)
    # The large bodies also collide among themselves: treat them as a second cascade with its top
    # at D_max (strength scaled by strength_index) and decay them with Wyatt Eq. 12.
    q_top = scenario.q_d * (LARGE_D_MAX_KM / scenario.d_c_km) ** scenario.strength_index
    x_top = 1.3e-3 * (q_top * radius / (birth_mass * 2.25 * scenario.eccentricity ** 2)) ** (1 / 3)
    self_decay, limited = 1.0, False
    if x_top < 1 and birth_total * scale > 0:
        t_self = (3.8e-6 * RHO * radius ** 3.5 * width * LARGE_D_MAX_KM / (sqrt(birth_mass) * birth_total * scale)
                  * 8 / (9 * g_factor(x_top)))
        self_decay, limited = 1 / (1 + age_myr / t_self), t_self < age_myr
    mass, count, largest = 0.0, 0, 0.0
    for diameter, share in bins:
        survive = exp(-hazard_ratio(diameter, x, scenario) * decay) if x < 1 else 1.0
        expected = initial_cascade * share * scale * survive * self_decay / body_mass_earth(diameter) / extra_loss
        n = _poisson_count(expected, rng)
        if n:
            mass += n * body_mass_earth(diameter)
            count += n
            largest = diameter
    return mass, count, largest, limited


def build_belt(host, kind, inner, outer, initial_mass, *, birth_mass, luminosity, age_myr, scenario, snow,
               widening=1.0, rng=None, extra_loss=1.0):
    """Evolve a sculpted annulus and package it. Grinding uses the birth mass of the host."""
    radius = (inner + outer) / 2
    width = (outer - inner) / radius
    cascade = evolved_mass(initial_mass, radius, width, birth_mass, age_myr, scenario)
    budget = solids_budget_earth(inner, outer, birth_mass, snow)
    large, count, largest, limited = large_bodies(initial_mass, budget, radius, width, birth_mass, age_myr,
                                                  scenario, rng or Random(0), extra_loss)
    inner_now, outer_now = inner * widening, outer * widening
    radius_now = radius * widening
    return Belt(host, kind, inner_now, outer_now, initial_mass, cascade + large,
                fractional_luminosity(cascade, radius_now, luminosity, birth_mass / widening, scenario),
                dust_temperature(radius_now, luminosity), largest or scenario.d_c_km,
                composition(inner, outer, snow), cascade, large, count, initial_mass > budget, limited)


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
