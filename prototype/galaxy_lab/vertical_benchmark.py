"""Compare disc age cohorts with published height profiles at the three fixed radii."""
import json
from math import exp
from random import Random
from statistics import median

from .model import (DEFAULT_AGE_HEIGHT, DEFAULT_OUTER_DISC, DISCS, MODEL_VERSION, POPULATIONS, Birth, densities,
                    disk_flare_factors, initial_mass, thin_disc_age_tilt,
                    thin_disc_birthrate, thin_disc_iron_offset, thin_disc_scale_height)
from .regional_benchmark import REGIONS
from .stellar import DATA, load_grid

REFERENCE_PATH = DATA / "vertical_reference.json"
RESULT_PATH = DATA / "vertical_comparison.json"
HEIGHT_STEP_PC = 10
HEIGHTS_PC = range(HEIGHT_STEP_PC // 2, 10000, HEIGHT_STEP_PC)
AGE_STEP_GYR = 0.05


def vertical_comparison():
    if RESULT_PATH.exists():
        return json.loads(RESULT_PATH.read_text(encoding="utf-8"))
    return None


_COHORT_MASSES = {}


def cohort_masses(grid, population, radius):
    """Mean surviving mass per object on a midpoint grid in age, excluding brown dwarfs."""
    key = (id(grid), population, radius)
    if key not in _COHORT_MASSES:
        _COHORT_MASSES[key] = _cohort_masses(grid, population, radius)
    return _COHORT_MASSES[key]


def _cohort_masses(grid, population, radius):
    rng = Random(42)
    properties = POPULATIONS[population]
    thin = population == 0
    rows = []
    feh = properties.mean_feh + (thin_disc_iron_offset(radius) if thin else 0.0)
    samples = 256
    masses = [initial_mass((i + 0.5) / samples) for i in range(samples)]
    metals = [rng.gauss(feh, properties.sigma_feh) for _ in masses]
    age_count = round((properties.high_age - properties.low_age) / AGE_STEP_GYR)
    for draw in range(age_count):
        age = properties.low_age + (draw + 0.5) * AGE_STEP_GYR
        mass = 0.0
        for i, birth_mass in enumerate(masses):
            star = grid.evolve(Birth((0, 0, 0), population, i, (radius, 0, 0),
                                     birth_mass, age, metals[i]))
            if star.kind != "Brown dwarf":
                mass += star.mass
        rows.append((age, mass / samples))
    return tuple(rows)


def age_samples(grid, population, radius, age_height=DEFAULT_AGE_HEIGHT):
    """Midpoint quadrature in age with deterministic mass and metallicity samples."""
    thin = population == 0
    tilt = thin_disc_age_tilt(radius) if thin else 0.0
    for age, mass in cohort_masses(grid, population, radius):
        scale = thin_disc_scale_height(age, age_height) if thin else 0.0
        weight = thin_disc_birthrate(age) * exp(tilt * age) / scale if thin else 1.0
        yield age, scale, weight, mass


def age_profile_at_radius(grid, radius, bands, *, outer_disc=DEFAULT_OUTER_DISC, age_height=DEFAULT_AGE_HEIGHT):
    # Unstretch the central densities to obtain the original disc columns.
    # Evaluate each age conditional at the corresponding unstretched height.
    scales = disk_flare_factors(radius, outer_disc=outer_disc)
    central = densities((radius, 0, 0), structured=False, outer_disc=outer_disc)[:2]
    indexed = [[(next((i for i, (lo, hi) in enumerate(bands) if lo <= age < hi), -1),
                 scale, weight, mass)
                for age, scale, weight, mass in age_samples(grid, population, radius, age_height)]
               for population in range(2)]
    profiles = [[] for _ in bands]
    for height in HEIGHTS_PC:
        by_band = [0.0] * len(bands)
        for population, samples in enumerate(indexed):
            unstretched = height / scales[population]
            weights = [weight * exp(-unstretched / scale) if population == 0 else weight
                       for _, scale, weight, _ in samples]
            density = central[population] * exp(-unstretched / DISCS[population][1]) / sum(weights)
            for (band, _, _, mass), weight in zip(samples, weights):
                if band >= 0:
                    by_band[band] += density * weight * mass
        for profile, density in zip(profiles, by_band):
            profile.append(density)
    return profiles


def half_mass_height(profile):
    half = sum(profile) / 2
    below = 0.0
    for height, density in zip(HEIGHTS_PC, profile):
        if below + density >= half:
            return height - HEIGHT_STEP_PC / 2 + HEIGHT_STEP_PC * (half - below) / density
        below += density
    raise ValueError("Empty vertical profile")


def older_mass_share(bands, key):
    return sum(band[key] for band in bands if band["age_gyr"][0] >= 8) / sum(band[key] for band in bands)


def compare_age_heights(*, outer_disc=DEFAULT_OUTER_DISC, age_height=DEFAULT_AGE_HEIGHT, grid=None):
    reference = json.loads(REFERENCE_PATH.read_text(encoding="utf-8"))
    grid = grid or load_grid()
    regions = []
    for (name, _), row in zip(REGIONS, reference["regions"], strict=True):
        radius = row["radius_pc"]
        bands = [item["age_gyr"] for item in row["bands"]]
        profiles = age_profile_at_radius(grid, radius, bands, outer_disc=outer_disc, age_height=age_height)
        age_bands = [
            {"age_gyr": observed["age_gyr"],
             "reference_half_mass_height_pc": observed["half_mass_height_pc"],
             "simulated_half_mass_height_pc": half_mass_height(profile),
             "reference_column_msun_pc2": observed["column_mass_msun_pc2"],
             "simulated_column_msun_pc2": sum(profile) * 2 * HEIGHT_STEP_PC}
            for observed, profile in zip(row["bands"], profiles, strict=True)
        ]
        regions.append({
            "name": name, "radius_pc": radius, "bands": age_bands,
            "old_mass_share": {
                "simulation": older_mass_share(age_bands, "simulated_column_msun_pc2"),
                "reference": older_mass_share(age_bands, "reference_column_msun_pc2"),
            },
        })
    error = median(abs(band["simulated_half_mass_height_pc"] / band["reference_half_mass_height_pc"] - 1)
                   for region in regions for band in region["bands"])
    return {"version": MODEL_VERSION, "source": reference["source"],
            "source_data": reference["source_data"], "regions": regions,
            "median_height_error": error}


def main():
    result = compare_age_heights()
    RESULT_PATH.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(RESULT_PATH)


if __name__ == "__main__":
    main()
