"""Phase 4c: what each planet is like — bulk composition, atmosphere, climate, water and spin.

Properties are derived from the frozen Phase 4a/4b planets (mass, radius, orbit) and their host.
Random draws (game priors and probabilistic outcomes) come from a separate seeded stream keyed by
the galaxy seed and the planet's host id and index. Sources and review changes are in
specs/phase-4c-worlds.md. Every World carries one bulk type plus separate atmosphere, surface
and spin fields.
"""
from dataclasses import dataclass, field
from hashlib import blake2b
from math import exp, log, log10, pi, sqrt
from random import Random
from struct import pack

WORLD_MODEL_VERSION = 1

G = 6.674e-11
EARTH_KG = 5.9722e24
EARTH_M = 6.371e6
SUN_KG = 1.98847e30
AU_M = 1.495978707e11
YEAR_S = 3.15576e7
K_B = 1.380649e-23
M_H = 1.6735e-27
JUPITER_EARTH = 317.83
SOLAR_TEFF = 5780.0

# --- Interior relations -----------------------------------------------------------------

# Zeng et al. (2016): R = (1.07 − 0.21 CMF) M^(1/3.7), calibrated for 1–8 M⊕ and CMF 0–0.4.
ZENG_RANGE = (1.0, 8.0)
ZENG_CMF_MAX = 0.4
# Seager et al. (2007) mass–radius fits: log10 Rs = k1 + (1/3) log10 Ms − k2 Ms^k3, with
# M = M1 Ms and R = R1 Rs (M⊕, R⊕). Used outside Zeng's range and for pure iron and water.
SEAGER = {
    "iron": (5.80, 2.52, -0.209594, 0.0804, 0.394),
    "rock": (10.55, 3.90, -0.209490, 0.0804, 0.394),
    "water": (5.52, 4.43, -0.209396, 0.0807, 0.375),
}
EARTH_CMF = 0.33
ROCKY_TOLERANCE = 0.03  # a radius under 3% above pure rock is within scatter: rocky
MIN_ENVELOPE = 1e-4  # smallest Lopez & Fortney envelope (0.01%); below it the planet is treated as rocky
WATER_CAP = 0.5  # game prior: most water-rich interior allowed
WATER_PRIOR = (0.1, 0.8)  # P(water-rich rather than H/He) formed inside / beyond the snow line (game prior)

# Lopez & Fortney (2014), 50× solar opacity: R_env = 2.06 R⊕ M^-0.21 (f/0.05)^0.59 F^0.044 (t/5 Gyr)^-0.18
LOPEZ_FORTNEY = (2.06, -0.21, 0.59, 0.044, -0.18)
LF_GRID = {"mass": (1.0, 20.0), "flux": (0.1, 1000.0), "age": (0.1, 10.0), "f_env": (1e-4, 0.20)}
MEAN_MOLECULAR_H2 = 2.35

# Thorngren et al. (2016): M_Z = 57.9 (M/M_J)^0.61 M⊕, intrinsic scatter a factor 1.82 (1σ).
THORNGREN = (57.9, 0.61, 1.82)

# Berta-Thompson et al. (2026) 3D cosmic shoreline, baseline fit.
SHORELINE = {"log_s0": 2.62, "v_index": 5.90, "l_index": 1.17, "width_dex": 0.247, "v_earth": 11.18}

# Kopparapu et al. (2014), 1 M⊕: (S0, a, b, c, d) in T' = T_eff − 5780 K, valid 2600–7200 K.
HZ_LIMITS = {
    "recent_venus": (1.776, 2.136e-4, 2.533e-8, -1.332e-11, -3.097e-15),
    "runaway_greenhouse": (1.107, 1.332e-4, 1.58e-8, -8.308e-12, -1.931e-15),
    "maximum_greenhouse": (0.356, 6.171e-5, 1.698e-9, -3.198e-12, -5.575e-16),
    "early_mars": (0.320, 5.547e-5, 1.526e-9, -2.874e-12, -5.011e-16),
}
HZ_TEFF_RANGE = (2600.0, 7200.0)

# Game priors (provisional): Bond albedo and grey optical depth by state.
ALBEDO = {"airless": 0.1, "thin": 0.2, "temperate": 0.3, "hothouse": 0.75, "frozen": 0.6, "gas giant": 0.5,
          "hot gas giant": 0.1, "gas dwarf": 0.3}
OPTICAL_DEPTH = {"airless": 0.0, "thin": 0.1, "temperate": 0.84, "frozen": 0.84, "hothouse": 140.0}
TRIPLE_POINT_PA = 611.7
LAVA_K = 1500.0  # composition-dependent melting proxy, substellar temperature
DELIVERED_WATER = (1e-5, 1e-3)  # log-uniform delivered water mass fraction, dry-formed rocky planets
THIN_ATMOSPHERE_MASS = 0.3  # game prior: retained atmospheres below this mass (M⊕) are thin

# Tidal priors (provisional): (Q, k2, I/MR², initial spin range in hours).
TIDES = {"rocky": (100.0, 0.3, 0.33, (10.0, 40.0)), "giant": (1e5, 0.5, 0.25, (9.0, 18.0))}
EARTH_HEAT_FLUX = 0.09  # W m⁻²
IO_HEAT_FLUX = 1.0  # threshold for "volcanic like Io" (Io itself is about 2.2 W m⁻²)


def seager_radius(mass_earth, material):
    m1, r1, k1, k2, k3 = SEAGER[material]
    ms = mass_earth / m1
    return r1 * 10 ** (k1 + log10(ms) / 3 - k2 * ms ** k3)


def zeng_radius(mass_earth, cmf):
    return (1.07 - 0.21 * cmf) * mass_earth ** (1 / 3.7)


def rock_radius(mass_earth):
    """Pure-silicate radius: Zeng CMF = 0 inside 1–8 M⊕, Seager silicate rescaled to match outside."""
    clamped = min(ZENG_RANGE[1], max(ZENG_RANGE[0], mass_earth))
    scale = zeng_radius(clamped, 0.0) / seager_radius(clamped, "rock")
    if ZENG_RANGE[0] <= mass_earth <= ZENG_RANGE[1]:
        return zeng_radius(mass_earth, 0.0)
    return seager_radius(mass_earth, "rock") * scale


def earthlike_radius(mass_earth):
    clamped = min(ZENG_RANGE[1], max(ZENG_RANGE[0], mass_earth))
    return rock_radius(mass_earth) * zeng_radius(clamped, EARTH_CMF) / zeng_radius(clamped, 0.0)


def water_core_radius(mass_earth, water_fraction):
    """Earth-like rock plus water, log-interpolated towards pure water (provisional)."""
    rock, water = earthlike_radius(mass_earth), seager_radius(mass_earth, "water")
    return rock ** (1 - water_fraction) * water ** water_fraction


def lopez_fortney_radius(mass_earth, f_env, flux, age_gyr, temperature, core_radius_fn):
    """Total transit radius (R⊕) of a core plus H/He envelope: R_core + R_env + R_atm."""
    a, b, c, d, e = LOPEZ_FORTNEY
    core = core_radius_fn(mass_earth * (1 - f_env))
    envelope = a * mass_earth ** b * (f_env / 0.05) ** c * max(flux, 1e-3) ** d * (max(age_gyr, 0.01) / 5) ** e
    radius = core + envelope
    gravity = G * mass_earth * EARTH_KG / (radius * EARTH_M) ** 2
    scale_height = K_B * max(temperature, 50.0) / (MEAN_MOLECULAR_H2 * M_H * gravity)
    return radius + 9 * scale_height / EARTH_M


def solve_envelope(mass_earth, radius, flux, age_gyr, temperature, core_radius_fn):
    """Envelope mass fraction reproducing ``radius``, or None if none in 1e-5–0.5 does."""
    low, high = 1e-5, 0.5
    radius_at = lambda f: lopez_fortney_radius(mass_earth, f, flux, age_gyr, temperature, core_radius_fn)
    if radius_at(low) > radius or radius_at(high) < radius:
        return None
    for _ in range(60):
        mid = sqrt(low * high)
        if radius_at(mid) < radius:
            low = mid
        else:
            high = mid
    return sqrt(low * high)


def solve_cmf(mass_earth, radius):
    """Core-mass fraction from Zeng et al. (2016) inside its range; None outside it."""
    if not ZENG_RANGE[0] <= mass_earth <= ZENG_RANGE[1]:
        return None
    cmf = (1.07 - radius / mass_earth ** (1 / 3.7)) / 0.21
    return cmf if 0.0 <= cmf <= ZENG_CMF_MAX else None


# --- Records -----------------------------------------------------------------------------

@dataclass(frozen=True, slots=True)
class World:
    host_id: tuple
    index: int
    bulk: str  # Earth-like rock, iron-rich rock, water-rich, gas dwarf, ice giant, sub-Saturn, gas giant
    composition_status: str  # resolved, outside model grid, denser than pure iron, unresolved
    core_mass_fraction: float | None
    water_fraction: float | None
    envelope_fraction: float | None
    heavy_elements_earth: float | None  # giants: total heavy-element mass (Thorngren et al. 2016)
    density_g_cm3: float
    gravity_m_s2: float
    escape_km_s: float
    flux_earth: float  # orbit-averaged incident bolometric flux, Earth units
    atmosphere: str  # none, thin, substantial, hydrogen envelope
    atmosphere_probability: float | None  # 3D cosmic shoreline (rocky and water worlds)
    habitable_zone: str  # inner (too hot), conservative, optimistic, outer (too cold), undefined
    climate: str  # airless, hothouse, temperate, frozen, magma ocean, gas
    surface: str
    surface_temperature_k: float | None
    equilibrium_k: float | None
    water: str  # none, liquid possible, ice, steam, deep (water-rich interior), unknown
    spin: str  # tidally locked or free
    spin_hours: float  # sidereal rotation period
    day_hours: float | None
    tidal_heat_w_m2: float
    flags: tuple = ()

    @property
    def potentially_habitable(self):
        return (self.bulk in ("Earth-like rock", "iron-rich rock", "water-rich")
                and self.atmosphere == "substantial" and self.habitable_zone == "conservative"
                and self.water == "liquid possible")

    @property
    def label(self):
        return world_label(self)


def world_key(seed, host_id, index, stream=b"worlds"):
    return blake2b(pack(">Q", seed % 2**64) + repr((tuple(host_id), index)).encode(), person=stream,
                   digest_size=16).digest()


@dataclass
class Host:
    """What a world needs from its host: current and birth masses, luminosity, temperature, age."""
    mass: float  # current, M☉
    birth_mass: float
    luminosity: float | None  # L☉
    temperature: float | None  # K (luminosity-weighted for pairs)
    age_gyr: float
    kind: str
    flags: tuple = ()

    @property
    def widening(self):
        return self.birth_mass / max(self.mass, 1e-6)

    @property
    def snow_line_au(self):
        return 2.7 * self.birth_mass


def host_for(components, members, stars):
    births = [members[c] for c in components]
    hosts = [stars[c] for c in components]
    birth_mass = sum(b.initial_mass for b in births)
    current = sum(s.mass if s.kind in ("Evolved", "White dwarf", "Neutron star", "Black hole") else b.initial_mass
                  for s, b in zip(hosts, births))
    lum = sum(s.luminosity or 0.0 for s in hosts)
    temps = [(s.luminosity or 0.0, s.temperature) for s in hosts if s.temperature]
    temperature = (sum(l * t for l, t in temps) / sum(l for l, _ in temps)) if temps and lum > 0 else None
    flags = []
    if len(components) > 1:
        flags.append("circumbinary host: summed light")
    kind = hosts[0].kind
    if kind in ("Evolved", "White dwarf"):
        flags.append("evolved host")
    if temperature is None or not HZ_TEFF_RANGE[0] <= temperature <= HZ_TEFF_RANGE[1]:
        flags.append("host outside habitable-zone fits")
    return Host(current, birth_mass, lum or None, temperature, births[0].age_gyr, kind, tuple(flags))


# --- Derivation ---------------------------------------------------------------------------

def hz_limit(name, temperature):
    s0, a, b, c, d = HZ_LIMITS[name]
    t = min(HZ_TEFF_RANGE[1], max(HZ_TEFF_RANGE[0], temperature)) - SOLAR_TEFF
    return s0 + a * t + b * t ** 2 + c * t ** 3 + d * t ** 4


def habitable_zone(flux, temperature):
    if temperature is None or flux is None:
        return "undefined"
    if flux > hz_limit("recent_venus", temperature):
        return "inner"
    if flux > hz_limit("runaway_greenhouse", temperature):
        return "optimistic"
    if flux >= hz_limit("maximum_greenhouse", temperature):
        return "conservative"
    if flux >= hz_limit("early_mars", temperature):
        return "optimistic"
    return "outer"


def shoreline_probability(flux, escape_km_s, luminosity):
    s = SHORELINE
    s50 = 10 ** s["log_s0"] * (escape_km_s / s["v_earth"]) ** s["v_index"] * max(luminosity, 1e-6) ** s["l_index"]
    x = log10(max(flux, 1e-12) / s50) / s["width_dex"]
    return 1 / (1 + exp(min(700.0, x)))


def equilibrium(luminosity, flux_au_term, albedo):
    """T_eq from orbit-averaged flux (Earth units)."""
    return 278.6 * (flux_au_term ** 0.25) * (1 - albedo) ** 0.25 if flux_au_term > 0 else None


def despin_years(mass_earth, radius_earth, a_au, host_mass_sun, spin_hours, kind, age_gyr):
    q, k2, inertia, _ = TIDES[kind]
    m, r = mass_earth * EARTH_KG, radius_earth * EARTH_M
    a = a_au * AU_M
    mh = host_mass_sun * SUN_KG
    omega0 = 2 * pi / (spin_hours * 3600)
    n = sqrt(G * (mh + m) / a ** 3)
    torque = 1.5 * (k2 / q) * G * mh ** 2 * r ** 5 / a ** 6
    return inertia * m * r ** 2 * abs(omega0 - n) / torque / YEAR_S


def tidal_heat_flux(mass_host_kg, radius_m, a_m, eccentricity, k2_over_q):
    """(21/2)(k2/Q) G M_h² R⁵ n e² / a⁶ divided by 4πR² (W m⁻²); synchronous, low e."""
    n = sqrt(G * mass_host_kg / a_m ** 3)
    power = 10.5 * k2_over_q * G * mass_host_kg ** 2 * radius_m ** 5 * n * eccentricity ** 2 / a_m ** 6
    return power / (4 * pi * radius_m ** 2)


def derive(seed, planet, host, *, water_prior=WATER_PRIOR):
    rng = Random(world_key(seed, planet.host_id, planet.index))
    flags = list(host.flags)
    m, r = planet.mass_earth, planet.radius_earth
    a, e = planet.semimajor_au, planet.eccentricity
    flux = (host.luminosity or 0.0) / a ** 2 / sqrt(max(1 - e * e, 1e-6))
    birth_a = a / host.widening
    beyond_snow = birth_a > host.snow_line_au
    age = host.age_gyr
    density = m * EARTH_KG / (4 / 3 * pi * (r * EARTH_M) ** 3) / 1000
    gravity = G * m * EARTH_KG / (r * EARTH_M) ** 2
    escape = sqrt(2 * G * m * EARTH_KG / (r * EARTH_M)) / 1000
    t_eq_ref = equilibrium(host.luminosity, flux, 0.3) or 50.0

    cmf = water = f_env = heavy = None
    status = "resolved"
    if planet.population == "giant" or m >= 30:
        base, index, scatter = THORNGREN
        heavy = base * (m / JUPITER_EARTH) ** index * scatter ** rng.gauss(0, 1)
        heavy = min(max(heavy, 0.01 * m), 0.95 * m)
        bulk = "gas giant" if m >= 95 else "sub-Saturn"
        if m >= 13 * JUPITER_EARTH:
            flags.append("above the deuterium-burning limit")
    else:
        r_iron, r_rock = seager_radius(m, "iron"), rock_radius(m)
        r_water_cap = water_core_radius(m, WATER_CAP)
        choose_water = rng.random() < water_prior[1 if beyond_snow else 0]
        if r < r_iron:
            bulk, status, cmf = "iron-rich rock", "denser than pure iron", 1.0
        elif r <= r_rock * (1 + ROCKY_TOLERANCE):
            cmf = solve_cmf(m, r)
            if cmf is not None:
                bulk = "Earth-like rock" if cmf <= 0.4 else "iron-rich rock"
            else:
                # Outside Zeng's calibration: place it between pure iron and pure rock.
                cmf = max(0.0, min(1.0, (r_rock - r) / (r_rock - r_iron)))
                bulk = "Earth-like rock" if cmf <= 0.4 else "iron-rich rock"
                status = "outside model grid"
        elif r <= r_water_cap and choose_water:
            low, high = 0.0, WATER_CAP
            for _ in range(50):
                mid = (low + high) / 2
                low, high = (mid, high) if water_core_radius(m, mid) < r else (low, mid)
            water, bulk = (low + high) / 2, "water-rich"
        else:
            core = (lambda mc: water_core_radius(mc, WATER_CAP)) if (beyond_snow and choose_water) else earthlike_radius
            f_env = solve_envelope(m, r, flux, age, t_eq_ref, core)
            if beyond_snow and choose_water:
                water = WATER_CAP
            if f_env is not None and f_env < MIN_ENVELOPE:
                # Below the smallest modelled envelope: no evidence for primordial gas.
                f_env, water = None, water if beyond_snow and choose_water else None
                bulk = "water-rich" if water else "Earth-like rock"
                cmf = None if water else EARTH_CMF
                status = "rocky within scatter"
            elif f_env is None:
                bulk, status = "gas dwarf", "unresolved"
            else:
                bulk = "ice giant" if beyond_snow and m >= 10 else "gas dwarf"
                grid = LF_GRID
                outside = (not grid["mass"][0] <= m <= grid["mass"][1] or not grid["flux"][0] <= flux <= grid["flux"][1]
                           or not grid["age"][0] <= age <= grid["age"][1] or f_env > grid["f_env"][1])
                if outside or 20 < m < 30:
                    status = "outside model grid"

    # Atmosphere.
    probability = None
    if bulk in ("gas giant", "sub-Saturn", "gas dwarf", "ice giant"):
        atmosphere = "hydrogen envelope"
    else:
        probability = shoreline_probability(flux, escape, host.luminosity or 0.0)
        kept = rng.random() < probability
        atmosphere = ("thin" if m < THIN_ATMOSPHERE_MASS else "substantial") if kept else "none"
    zone = habitable_zone(flux, host.temperature) if host.temperature else "undefined"

    # Climate, surface temperature and water.
    if atmosphere == "hydrogen envelope":
        state = "hot gas giant" if bulk in ("gas giant", "sub-Saturn") and t_eq_ref > 1000 else (
            "gas giant" if bulk in ("gas giant", "sub-Saturn") else "gas dwarf")
        albedo = ALBEDO[state]
        t_eq = equilibrium(host.luminosity, flux, albedo)
        climate, surface, t_surface, water_state = "gas", "no solid surface", None, "unknown"
    else:
        if atmosphere == "none":
            state = "airless"
        elif atmosphere == "thin":
            state = "thin"
        elif zone == "inner" or (host.temperature and flux > hz_limit("runaway_greenhouse", host.temperature)):
            state = "hothouse"
        elif zone == "outer" or (host.temperature and flux < hz_limit("maximum_greenhouse", host.temperature)):
            state = "frozen"
        else:
            state = "temperate"
        albedo = ALBEDO[state]
        t_eq = equilibrium(host.luminosity, flux, albedo)
        t_surface = t_eq * (1 + 0.75 * OPTICAL_DEPTH[state]) ** 0.25 if t_eq else None
        substellar = sqrt(2) * t_eq if t_eq else 0.0
        if water is not None:
            inventory = water
        else:
            lo, hi = DELIVERED_WATER
            inventory = 10 ** (log10(lo) + rng.random() * (log10(hi) - log10(lo)))
        if state in ("airless", "thin") and substellar > LAVA_K:
            climate, surface = "magma ocean", "lava"
            flags.append("magma ocean (shoreline baseline excludes it)")
            water_state = "none"
        else:
            climate = state if state != "thin" else ("frozen" if (t_surface or 0) < 273 else "thin-aired")
            if t_surface is None:
                water_state = "unknown"
            elif atmosphere == "substantial" and 273 <= t_surface < 373 and state == "temperate":
                water_state = "liquid possible"
            elif t_surface < 273:
                water_state = "ice"
            elif state == "hothouse" and atmosphere == "substantial":
                water_state = "steam"
            else:
                water_state = "none"
            if water_state in ("liquid possible", "ice", "steam") and inventory < 1e-5:
                water_state = "none"
            surface = surface_name(bulk, state, water_state, water)
    t_eq_final = t_eq

    # Spin and tides.
    kind = "giant" if atmosphere == "hydrogen envelope" and m >= 10 else "rocky"
    spin_range = TIDES[kind][3]
    spin_hours = exp(log(spin_range[0]) + rng.random() * (log(spin_range[1]) - log(spin_range[0])))
    host_mass = max(host.mass, 1e-6)
    locked = despin_years(m, r, a, host_mass, spin_hours, kind, age) < age * 1e9
    orbit_hours = planet.period_days * 24
    day = solar_day(orbit_hours, orbit_hours if locked else spin_hours)
    q, k2 = TIDES[kind][0], TIDES[kind][1]
    heat = tidal_heat_flux(host_mass * SUN_KG, r * EARTH_M, a * AU_M, e, k2 / q) if locked else 0.0

    return World(tuple(planet.host_id), planet.index, bulk, status, cmf, water, f_env, heavy, density, gravity, escape,
                 flux, atmosphere, probability, zone, climate, surface, t_surface, t_eq_final, water_state,
                 "tidally locked" if locked else "free", orbit_hours if locked else spin_hours, day, heat,
                 tuple(flags))


def solar_day(orbit_hours, spin_hours):
    """Length of a solar day in hours; None for a synchronous rotator (one face to the star)."""
    if abs(orbit_hours - spin_hours) < 1e-9:
        return None
    return abs(1 / (1 / spin_hours - 1 / orbit_hours))


def surface_name(bulk, state, water_state, water_fraction):
    if state == "airless":
        return "bare rock"
    if water_state == "liquid possible":
        return "global ocean" if water_fraction and water_fraction > 0.01 else "land and seas"
    if water_state == "ice":
        return "ice shell" if water_fraction else "frozen rock and ice"
    if state == "hothouse":
        return "scorched rock under clouds"
    return "desert"


def world_label(world):
    if world.bulk in ("gas giant", "sub-Saturn"):
        hot = (world.equilibrium_k or 0) > 1000
        return ("hot " if hot else "") + ("Jupiter" if hot and world.bulk == "gas giant" else world.bulk)
    if world.bulk == "ice giant":
        return "ice giant"
    if world.bulk == "gas dwarf":
        warm = (world.equilibrium_k or 0) > 500
        return ("hot " if warm else "") + "gas dwarf"
    if world.climate == "magma ocean":
        return "lava world"
    names = {
        "global ocean": "ocean world", "land and seas": "temperate world", "ice shell": "frozen water world",
        "frozen rock and ice": "frozen world", "scorched rock under clouds": "hothouse world",
        "desert": "desert world", "bare rock": "airless rock",
    }
    name = names.get(world.surface, world.surface)
    if world.bulk == "water-rich" and name not in ("ocean world", "frozen water world"):
        name = "water world"
    if name == "airless rock" and (world.equilibrium_k or 0) > 600:
        name = "hot airless rock"
    return name
