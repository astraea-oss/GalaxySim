"""Compare the simulated inner galaxy with published stellar mass profiles."""
import gzip
import json
from argparse import ArgumentParser
from dataclasses import dataclass
from functools import lru_cache
from math import cos, exp, floor, pi, radians, sin, sqrt, tau
from pathlib import Path
from random import Random
from statistics import mean, median

from .clusters import FORMATION_WINDOW, central_formation_rate, disc_formation_rate
from .model import (BAR_COS, BAR_HEIGHT_PC, BAR_SIN, BAR_TAPER_END_PC, BAR_WIDTH_PC, BULGE_SCALES_PC,
                    CELL_PC, DEFAULT_OUTER_DISC, DISCS, MODEL_VERSION, POPULATIONS, SUN, YOUNG_GROUP_AGE_GYR, Birth,
                    bulge_profile, densities, disk_flare_factors, halo_profile, initial_mass, long_bar_profile,
                    sample_age, thin_disc_age_tilt, thin_disc_iron_offset)
from .stellar import DATA, load_grid
from .morphology import disc_structure

HISTORY_PATH = DATA / "structure_history.json"
REFERENCE_PATH = DATA / "bar_surface_density_reference.json"
OUTER_REFERENCE_PATH = DATA / "outer_surface_density_reference.json"
TRANSITION_REFERENCE_PATH = DATA / "disc_transition_reference.json"
OUTER_MASS_FIT_RADII = frozenset((9500, 11500, 13500))
REMNANTS = frozenset(("White dwarf", "Neutron star", "Black hole"))


def structure_comparison():
    return json.loads(HISTORY_PATH.read_text(encoding="utf-8"))


def density_baseline(version=9):
    with gzip.open(DATA / f"density_model_{version}.json.gz", "rt", encoding="utf-8") as snapshot:
        return json.load(snapshot)


@dataclass(frozen=True)
class PopulationWeights:
    legacy_mass: float
    total_mass: float
    living_mass: float
    clump_count: float


def population_weights(grid, population_index, radius=0):
    # Sample across birth masses and evolve the population at this radius.
    rng = Random(42)
    population = POPULATIONS[population_index]
    thin_disc = population_index == 0
    age_tilt = thin_disc_age_tilt(radius) if thin_disc else 0
    iron_offset = thin_disc_iron_offset(radius) if thin_disc else 0
    samples = 32768
    legacy_mass = total = living = clump = 0.0
    for index in range(samples):
        height = rng.expovariate(1 / DISCS[0][1]) if thin_disc else 0
        birth = Birth((0, 0, 0), population_index, index, (radius, 0, height),
                      initial_mass((index + 0.5) / samples),
                      sample_age(population_index, height, b"bar stellar mass", index, age_tilt=age_tilt),
                      rng.gauss(population.mean_feh + iron_offset, population.sigma_feh))
        star = grid.evolve(birth)
        if star.kind == "Brown dwarf":
            continue
        legacy_mass += star.mass
        if birth.age_gyr < YOUNG_GROUP_AGE_GYR:
            continue  # In the structured galaxy these objects form in groups.
        total += star.mass
        if birth.initial_mass >= 0.1 and star.kind not in REMNANTS:
            living += star.mass
        if is_red_clump(star, birth.feh):
            clump += 1
    return PopulationWeights(*(x / samples for x in (legacy_mass, total, living, clump)))


def mean_stellar_mass(grid, population_index, radius=0):
    return population_weights(grid, population_index, radius).legacy_mass


def is_red_clump(star, iron):
    # MIST phase 3 is core helium burning. The near-infrared luminosity
    # and temperature keep the proxy in Wu et al.'s red-clump region.
    if star.phase != 3 or not -1.0 <= iron <= 0.5 or not 4100 <= star.temperature <= 5300:
        return False
    clump_ks = ((-0.137 * iron + 0.139) * iron + 0.062) * iron - 1.614
    return abs(star.absolute_ks - clump_ks) < 0.4


@lru_cache(maxsize=128)
def column_terms(radius, *, outer_disc=DEFAULT_OUTER_DISC):
    """Vertical integrals in parsecs and midplane count densities."""
    thin, thick, halo, _ = densities((radius, 0, 0), long_bar=False, structured=False, outer_disc=outer_disc)
    thin_flare, thick_flare = disk_flare_factors(radius, outer_disc=outer_disc)
    thin_height, thick_height = DISCS[0][1] * thin_flare, DISCS[1][1] * thick_flare
    halo_step = 50
    halo_depth = 2 * halo_step * sum(halo_profile(radius, z + halo_step / 2)
                                      for z in range(0, 80000, halo_step))
    return (thin, thick, halo, thin_height, thick_height, halo_depth / halo_profile(radius, 0))


def ring_coordinates(radius, steps, lower=0.0, upper=tau):
    for index in range(steps):
        angle = lower + (upper - lower) * (index + 0.5) / steps
        yield radius * cos(angle), radius * sin(angle)


def planar_column(x, y, thin, thick, halo, central, *, structured):
    major, minor = BAR_COS * x + BAR_SIN * y, -BAR_SIN * x + BAR_COS * y
    arms = disc_structure(floor(x / CELL_PC), floor(y / CELL_PC), CELL_PC, SUN[0])[0] if structured else 1.0
    centre = sqrt(2 * pi) * BULGE_SCALES_PC[2] * bulge_profile(major, minor, 0)
    centre += 2 * BAR_HEIGHT_PC * long_bar_profile(major, minor, 0)
    return thin * arms + thick + halo + central * centre


def surface_density(radius, mean_masses, *, structured=False, outer_disc=DEFAULT_OUTER_DISC):
    """Integrate through the disc and return stellar mass per square parsec on both axes."""
    thin_mass, thick_mass, halo_mean_mass, bulge_mean_mass = mean_masses
    thin, thick, halo, h_thin, h_thick, h_halo = column_terms(radius, outer_disc=outer_disc)
    columns = (2 * thin * h_thin * thin_mass, 2 * thick * h_thick * thick_mass,
               halo * h_halo * halo_mean_mass, bulge_mean_mass)
    axes = ((BAR_COS * radius, BAR_SIN * radius), (-BAR_SIN * radius, BAR_COS * radius))
    return tuple(mean(planar_column(sign * x, sign * y, *columns, structured=structured) for sign in (-1, 1))
                 for x, y in axes)


def ring_mass(radius, weights, young_weights, attribute, *, outer_disc=DEFAULT_OUTER_DISC):
    thin, thick, halo, h_thin, h_thick, h_halo = column_terms(radius, outer_disc=outer_disc)
    a, b, c, d = (getattr(w, attribute) for w in weights)
    columns = (2 * thin * h_thin * a, 2 * thick * h_thick * b, halo * h_halo * c, d)
    diffuse = mean(planar_column(x, y, *columns, structured=True) for x, y in ring_coordinates(radius, 240))
    recent_mass = FORMATION_WINDOW * (central_formation_rate(radius) + disc_formation_rate(radius))
    return diffuse + recent_mass * young_weights[attribute]


def young_mass_fractions(grid):
    masses = [initial_mass((index + 0.5) / 2048) for index in range(2048)]
    total = living = 0.0
    for age in (0.005, 0.015, 0.025):
        for index, mass in enumerate(masses):
            star = grid.evolve(Birth((0, 0, 0), 0, index, SUN, mass, age, -0.05))
            if star.kind != "Brown dwarf":
                total += star.mass
            if mass >= 0.1 and star.kind not in REMNANTS:
                living += star.mass
    return {"total_mass": total / (3 * sum(masses)), "living_mass": living / (3 * sum(masses))}


def median_error(rows):
    return median(abs(row["simulation"][axis] / row["reference"][axis] - 1)
                  for row in rows for axis in ("along", "across"))


def outer_density_profile(weights_at, young_weights, bar_profile):
    reference = json.loads(OUTER_REFERENCE_PATH.read_text(encoding="utf-8"))
    points = []
    for point in reference["points"]:
        radius = point["radius_pc"]
        current = ring_mass(radius, weights_at(radius), young_weights, "total_mass")
        points.append({**point, "simulation": current})
    reserved = [p for p in points if p["held_out"]]
    # The outer study publishes 11.5 and 12.5 kpc. Interpolate in its log-density space.
    by_radius = {p["radius_pc"]: p["reference"] for p in points}
    older = next(p for p in bar_profile if p["radius_pc"] == 12000)
    imig = reference["imig"]
    imig_points = [{"radius_pc": radius, "reference": value, "held_out": radius not in OUTER_MASS_FIT_RADII,
                    "simulation": ring_mass(radius, weights_at(radius), young_weights, "total_mass")}
                   for radius, value in imig["points"]]
    return {
        "version": MODEL_VERSION, "source": reference["source"], "method": reference["method"],
        "erratum": reference["erratum"],
        "points": points,
        "held_out_median_error": median(abs(p["simulation"] / p["reference"] - 1) for p in reserved),
        "imig": {**imig, "points": imig_points},
        "at_twelve_kpc": {
            "simulation": ring_mass(12000, weights_at(12000), young_weights, "total_mass"),
            "older_estimate": mean(older["reference"].values()),
            "gaia_normalized_estimate": sqrt(by_radius[11500] * by_radius[12500]),
            "imig_estimate": next(p["reference"] for p in imig_points if p["radius_pc"] == 12000),
        },
    }


def red_clump_profile(reference, weights_at):
    # Compare with intrinsic columns in the six published directions. Their
    # extinction cut and completeness/distance corrections are already in
    # the published points. Compare mirrored footprints at the same radius.
    sectors = reference["sectors_deg"]
    including, excluding = reference["including_plane"], reference["excluding_plane"]
    rows = []
    for index, measurements in enumerate(zip(*including, strict=True)):
        radius = measurements[0][0]
        thin, thick, halo, h_thin, h_thick, h_halo = column_terms(radius)
        a, b, c, d = (w.clump_count for w in weights_at(radius))
        columns = (2 * thin * h_thin * a, 2 * thick * h_thick * b, halo * h_halo * c, d)
        simulation = [mean(planar_column(x, y, *columns, structured=True)
                           for x, y in ring_coordinates(radius, 32, radians(lo), radians(hi)))
                      for lo, hi in sectors]
        for left, right in ((0, 5), (1, 4), (2, 3)):
            _, left_log, left_err = measurements[left]
            _, right_log, right_err = measurements[right]
            above_left, above_right = (excluding[s][index][1] for s in (left, right))
            log_error = sqrt(left_err**2 + right_err**2)
            rows.append({"radius_pc": radius, "negative_sector_deg": sectors[left], "positive_sector_deg": sectors[right],
                         "simulation": simulation[left] / simulation[right],
                         "reference": exp(left_log - right_log),
                         "plotted_error_interval": [exp(left_log - right_log - log_error), exp(left_log - right_log + log_error)],
                         "reference_without_midplane": exp(above_left - above_right)})
    return {"source": reference["source"], "points": rows, "sectors_deg": sectors}


def disc_transition(weights_at, young_weights):
    reference = json.loads(TRANSITION_REFERENCE_PATH.read_text(encoding="utf-8"))
    result = {}
    for name, mass_type in (("lian", "total_mass"), ("chiu", "living_mass")):
        profile = reference[name]
        points = [{"radius_pc": radius, "reference": value, "fit": fit or radius in OUTER_MASS_FIT_RADII,
                   "simulation": ring_mass(radius, weights_at(radius), young_weights, mass_type)}
                  for radius, value, fit in profile["points"]]
        result[name] = {**profile, "points": points}
    result["wu"] = red_clump_profile(reference["wu"], weights_at)
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HISTORY_PATH)
    args = parser.parse_args()
    history = structure_comparison()
    reference = json.loads(REFERENCE_PATH.read_text(encoding="utf-8"))
    grid = load_grid()
    fixed = tuple(population_weights(grid, population) for population in (1, 2, 3))

    @lru_cache(maxsize=None)
    def weights_at(radius):
        return (population_weights(grid, 0, radius), *fixed)

    def legacy_mass(radius):
        return tuple(population.legacy_mass for population in weights_at(radius))

    young_weights = young_mass_fractions(grid)
    rows = []
    for point in reference["points"]:
        radius = point["radius_pc"]
        along, across = surface_density(radius, legacy_mass(radius), structured=True)
        rows.append({"radius_pc": radius, "held_out": point["held_out"],
                     "reference": {"along": point["along"], "across": point["across"]},
                     "simulation": {"along": along, "across": across}})

    fit_radius = BAR_TAPER_END_PC
    radius = history["surface_density_check"]["radius_pc"]
    along, across = surface_density(radius, legacy_mass(radius), structured=True)
    solar_radius = SUN[0]
    solar_column, _ = surface_density(solar_radius, legacy_mass(solar_radius))
    steps = 10000
    step = BAR_TAPER_END_PC / steps
    major_integral = 2 * step * sum(long_bar_profile((index + 0.5) * step, 0, 0)
                                    for index in range(steps))
    long_bar_mass = fixed[-1].legacy_mass * major_integral * sqrt(2 * pi) * BAR_WIDTH_PC * 2 * BAR_HEIGHT_PC
    outer_reference = json.loads(OUTER_REFERENCE_PATH.read_text(encoding="utf-8"))
    history["surface_density_profile"] = {
        "version": MODEL_VERSION, "fit_limit_pc": fit_radius,
        "source": reference["source"], "method": reference["method"],
        "points": rows,
        "held_out_median_error": median_error(row for row in rows if row["held_out"] and row["radius_pc"] <= fit_radius),
        "outer_median_error": median_error(row for row in rows if row["radius_pc"] > fit_radius),
        "two_kpc_ratio": along / across, "long_bar_mass_msun": long_bar_mass,
        "solar_column": {"simulation": solar_column, "reference": outer_reference["solar_normalization"],
                         "systematic_uncertainty": 2.813,
                         "source": outer_reference["erratum"]},
    }
    history["outer_disk_profile"] = outer_density_profile(weights_at, young_weights, rows)
    history["disc_transition"] = disc_transition(weights_at, young_weights)
    args.output.write_text(json.dumps(history, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(args.output)


if __name__ == "__main__":
    main()
