"""Generate a deterministic galaxy demonstration and machine-readable population statistics."""
from base64 import b64encode
from bisect import bisect_right
from collections import Counter
import csv
import gzip
from hashlib import blake2b, sha256
import json
from math import hypot, log10, pi
from pathlib import Path
from statistics import mean, quantiles
from struct import pack

from .calibrate_gaia import as_photometry, compare_photometry, compare_width
from .cool_dwarfs import extension_data, luminosity_reference, observed_color
from .expansion import ExpandedPopulation, NORTH_CAP_SIN_LATITUDE
from .model import HYDROGEN_LIMIT, MODEL_VERSION, POPULATIONS, SUN, densities, neighbourhood
from .morphology_report import morphology_report
from .photometry import DWARF_KINDS, calibration, observed_dwarfs
from .regional_benchmark import regional_history
from .remnant_benchmark import remnant_history
from .stellar import DATA, KIND_ORDER, VISIBLE_STARS, load_grid
from .structure_benchmark import density_baseline, structure_comparison
from .vertical_benchmark import vertical_comparison

MAP_SIDE = 112
MAP_X = 16.0  # kpc
MAP_LIMITS = (-5.0, 1.0)  # log10 bodies/pc³

# CNS5 §5.6 and O'Brien et al. (2024) §3.4.
CNS5_STARS = 5230
CNS5_M_DWARFS = 3760
CNS5_WHITE_DWARFS = 264
GAIA_WHITE_DWARFS_40PC = (1076, 1124)  # confirmed Gaia members, expanded possible count
V1_WD_FRACTION_SEED_42 = 446 / 5132


def count_census_star(counts, star):
    counts[star.kind] += 1
    if (star.kind in ("O", "B", "A", "F", "G", "K", "M", "L", "Pre-main sequence")
            and 8.16 <= star.absolute_g <= 16.60):
        counts["Photometric M-dwarf candidate"] += 1
        if star.kind != "Pre-main sequence":
            counts["Main-sequence M-dwarf candidate"] += 1


def census_counts(counts):
    stars = sum(counts[kind] for kind in VISIBLE_STARS)
    return {"stars": stars, "m_fraction": counts["Photometric M-dwarf candidate"] / stars,
            "main_sequence_magnitude_m_fraction": counts["Main-sequence M-dwarf candidate"] / stars,
            "strict_main_sequence_m_fraction": counts["M"] / stars,
            "wd_fraction": counts["White dwarf"] / stars,
            "bd_per_star": counts["Brown dwarf"] / stars}


def reference_census(seed, trials, grid):
    """Independent seeds in the same volume measure realization-to-realization scatter."""
    draws = []
    for index in range(trials):
        key = blake2b(pack(">QQ", seed, index), person=b"10pc census", digest_size=8).digest()
        trial_seed = int.from_bytes(key, "big")
        counts = Counter()
        for birth in neighbourhood(trial_seed, 10):
            count_census_star(counts, grid.evolve(birth))
        draws.append(census_counts(counts))

    benchmarks = (
        ("stars", "Stars within 10 pc", 378, "RECONS 10-pc census", False),
        ("m_fraction", "M-dwarf share (photometric proxy)", 283 / 378, "RECONS 10-pc census", True),
        ("wd_fraction", "White dwarf share", 21 / 378, "RECONS 10-pc census", True),
    )
    comparison = []
    for key, label, observed, source, fraction in benchmarks:
        values = [row[key] for row in draws]
        # Interpolate empirical quantiles within the observed range of draws.
        levels = quantiles(values, n=40, method="inclusive")
        low, high = levels[0], levels[-1]
        comparison.append(dict(key=key, label=label, observed=observed, source=source,
                               mean=mean(values), low=low, high=high, percent=fraction,
                               inside=low <= observed <= high))
    return comparison


def density_map(vertical_extent, edge_on):
    values = [bytearray() for _ in range(5)]
    low, high = MAP_LIMITS
    for row in range(MAP_SIDE):
        vertical = 1000 * vertical_extent * (1 - (2 * row + 1) / MAP_SIDE)
        for column in range(MAP_SIDE):
            x = 1000 * MAP_X * ((2 * column + 1) / MAP_SIDE - 1)
            position = (x, 0.0, vertical) if edge_on else (x, vertical, 0.0)
            components = densities(position)
            for buffer, density in zip(values, (sum(components), *components)):
                value = log10(density) if density > 0 else low
                buffer.append(round(255 * min(1.0, max(0.0, (value - low) / (high - low)))))
    return [b64encode(buffer).decode("ascii") for buffer in values]


def observed_cmd(radius, *, holdout_only=False):
    with gzip.open(DATA / "observed_cmd.csv.gz", "rt", newline="") as table:
        rows = csv.DictReader(table)
        return [[float(row["bp_rp"]), float(row["absolute_g"])] for row in rows
                if float(row["distance_pc"]) <= radius
                and (not holdout_only or row["holdout"] == "1")]


def marked_regions(points):
    """Count the red-box bins and the strips traced in the annotated diagram."""
    result = Counter()
    for color, g, *_ in points:
        if 3.51 <= color <= 5.68 and 14.06 <= g <= 18:
            result["tail_14_15" if g < 15 else "tail_15_16" if g < 16 else "tail_16_18"] += 1
        if 7.92 <= g <= 12.03 and abs(color - (0.336 + 0.135 * g)) < 0.249:
            result["upper_wing"] += 1
        if 1.94 <= color <= 3.46 and abs(g - (9.165 + 1.562 * color)) < 1.05:
            result["lower_wing"] += 1
    return {key: result[key] for key in ("upper_wing", "lower_wing", "tail_14_15",
                                         "tail_15_16", "tail_16_18")}


def cmd_point(star, color=None):
    return [round(star.bp_rp if color is None else color, 4),
            round(star.absolute_g, 4), star.kind == "White dwarf"]


def local_population_comparisons(seed, grid):
    """Compare individual objects by mass and use photometry to check brightness."""
    reference = luminosity_reference()
    seeds = [int.from_bytes(blake2b(pack(">QQ", seed, i), person=b"luminosity",
                                   digest_size=8).digest(), "big") for i in range(8)]
    g_edges, ks_edges = reference["g_bins"], reference["ks_bins"]
    mass_counts = reference["initial_mass_20pc"]
    mass_edges = [row["range"][0] for row in mass_counts] + [mass_counts[-1]["range"][1]]
    counts = Counter()
    for trial_seed in seeds:
        for birth in neighbourhood(trial_seed, 25):
            distance = hypot(*(a - b for a, b in zip(birth.position_pc, SUN)))
            star = grid.evolve(birth)
            if distance <= 20:
                index = bisect_right(mass_edges, birth.initial_mass) - 1
                counts["mass", index] += 1
                if star.kind in VISIBLE_STARS and star.kind != "White dwarf":
                    counts["living", index] += 1
            if star.kind not in DWARF_KINDS and star.kind != "Brown dwarf":
                continue
            before = (grid.evolve(birth, faint_calibration=False)
                      if birth.initial_mass < 0.1 else star)
            for model, item in (("before", before), ("model", star)):
                if item.absolute_g is not None:
                    index = bisect_right(g_edges, item.absolute_g) - 1
                    counts[model, "g", 25, index] += 1
                    if distance <= 20:
                        counts[model, "g", 20, index] += 1
                if distance <= 20 and item.absolute_ks is not None:
                    index = bisect_right(ks_edges, item.absolute_ks) - 1
                    counts[model, "ks", 20, index] += 1
    result = {"trials": len(seeds), "missing_ks_near_0p1_msun": reference["missing_ks_near_0p1_msun"]}
    result["initial_mass_20pc"] = [{**row, "model": counts["mass", i] / len(seeds)}
                                   for i, row in enumerate(mass_counts)]
    for i, row in enumerate(result["initial_mass_20pc"]):
        if "kirkpatrick_living" in row:
            row["living"] = counts["living", i] / len(seeds)
    for band, radius, edges in (("g", 20, g_edges), ("g", 25, g_edges), ("ks", 20, ks_edges)):
        key = f"{band}_{radius}pc"
        result[key] = [
            {"range": [lo, hi], "before": counts["before", band, radius, i] / len(seeds),
             "model": counts["model", band, radius, i] / len(seeds),
             "cns5": reference[key + "_cns5"][i]}
            for i, (lo, hi) in enumerate(zip(edges, edges[1:]))
        ]
    for row, count in zip(result["ks_20pc"], reference["ks_20pc_kirkpatrick"]):
        row["kirkpatrick"] = count
    mass_rows = result["initial_mass_20pc"]
    population = {"radius_pc": 20, "trials": len(seeds), "by_mass": mass_rows,
                  "below_reference_mass": counts["mass", -1] / len(seeds)}
    for key, minimum, maximum in (
        ("brown_dwarfs", mass_edges[0], HYDROGEN_LIMIT),
        ("low_mass_stars", HYDROGEN_LIMIT, 0.60),
    ):
        selected = [row for row in mass_rows if minimum <= row["range"][0] < maximum]
        population[key] = {
            "range": [minimum, maximum],
            "model": sum(row["model"] for row in selected),
            "kirkpatrick": round(sum(row["kirkpatrick"] for row in selected), 1),
        }
    solar_mass_bands = [row for row in mass_rows if 0.8 <= row["range"][0] < 1.5]
    population["living_near_solar_mass"] = {
        "range": [0.8, 1.5],
        "model": sum(row["living"] for row in solar_mass_bands),
        "kirkpatrick": sum(row["kirkpatrick_living"] for row in solar_mass_bands),
    }
    return population, result


def build_report(seed, radius, trials, catalogue=None):
    grid = load_grid()
    counts, local_10, local_25, components = Counter(), Counter(), Counter(), Counter()
    cmd, intrinsic_cmd, v5_cmd, previous_cmd, ridge_cmd, raw_cmd = [], [], [], [], [], []
    ridge_dwarfs, corrected_dwarfs = [], []
    cmd_radius = min(radius, 20.0)
    gx, gy, gz = SUN
    digest = sha256()
    wd_40 = 0
    expanded = None
    if radius >= 40:
        bands = [row["range"] for row in luminosity_reference()["initial_mass_20pc"]
                 if "kirkpatrick_living" in row]
        expanded = ExpandedPopulation(radius, bands)
    csv_stream = catalogue.open("x", newline="", encoding="utf-8") if catalogue else None
    writer = csv.writer(csv_stream) if csv_stream else None
    try:
        if writer:
            writer.writerow(("cell_x", "cell_y", "cell_z", "component_id", "index", "x_pc", "y_pc",
                             "z_pc", "initial_mass_msun", "age_gyr", "feh", "kind", "mass_msun",
                             "teff_k", "luminosity_lsun", "absolute_g", "bp_rp", "absolute_ks", "young_group"))
        for birth in neighbourhood(seed, radius):
            star = grid.evolve(birth)
            counts[star.kind] += 1
            components[POPULATIONS[birth.population].name] += 1
            x, y, z = birth.position_pc
            distance = hypot(x - gx, y - gy, z - gz)
            if expanded is not None:
                expanded.count(distance, birth.initial_mass, star)
                if (radius >= 100 and star.kind == "White dwarf" and 40 < distance <= 100
                        and z - gz > NORTH_CAP_SIN_LATITUDE * distance):
                    expanded.count_hot_white_dwarfs(star, grid.evolve(birth, remnant_calibration=False))
            if distance <= 10:
                count_census_star(local_10, star)
            if distance <= 25:
                count_census_star(local_25, star)
            if distance <= 40 and star.kind == "White dwarf":
                wd_40 += 1
            if distance <= cmd_radius:
                color = observed_color(birth, star, distance)
                if color is not None:
                    cmd.append(cmd_point(star, color))
                if star.bp_rp is not None:
                    intrinsic_cmd.append(cmd_point(star))
                v5 = grid.evolve(birth, faint_calibration=False) if birth.initial_mass < 0.1 else star
                old_color = observed_color(birth, v5, distance, stellar_coverage=False)
                if old_color is not None:
                    v5_cmd.append(cmd_point(v5, old_color))
                previous = grid.evolve(birth, extended=False)
                if previous.absolute_g is not None:
                    previous_cmd.append(cmd_point(previous))
                    raw = grid.evolve(birth, calibrated=False, extended=False)
                    raw_cmd.append(cmd_point(raw))
                    ridge = grid.evolve(birth, metallicity_calibration=False, extended=False)
                    ridge_cmd.append(cmd_point(ridge))
                if star.kind in DWARF_KINDS and previous.kind in DWARF_KINDS:
                    ridge_dwarfs.append(as_photometry(ridge))
                    corrected_dwarfs.append(as_photometry(star))
            row = (*birth.id, *birth.position_pc, birth.initial_mass, birth.age_gyr,
                   birth.feh, star.kind, star.mass, star.temperature, star.luminosity,
                   star.absolute_g, star.bp_rp, star.absolute_ks)
            digest.update((json.dumps(row, separators=(",", ":"), allow_nan=False) + "\n").encode())
            if writer:
                writer.writerow((*row, "" if birth.group_id is None else ":".join(map(str, birth.group_id))))
    finally:
        if csv_stream:
            csv_stream.close()

    census_25 = None
    if radius >= 25:
        census_25 = census_counts(local_25)
        census_25["reference_stars"] = CNS5_STARS
        census_25["reference_gaia_magnitude_m_fraction"] = CNS5_M_DWARFS / CNS5_STARS
        census_25["reference_wd_fraction"] = CNS5_WHITE_DWARFS / CNS5_STARS
        if seed == 42:
            census_25["baseline_v1_wd_fraction"] = V1_WD_FRACTION_SEED_42
    census_40 = None
    if radius >= 40:
        census_40 = {"white_dwarfs": wd_40, "white_dwarfs_per_pc3": wd_40 / (4 * pi * 40**3 / 3),
                     "confirmed_gaia_white_dwarfs": GAIA_WHITE_DWARFS_40PC[0],
                     "possible_white_dwarfs": GAIA_WHITE_DWARFS_40PC[1]}
    photometry = compare_photometry(cmd_radius, seed)
    photometry["sequence_width"] = compare_width(ridge_dwarfs, corrected_dwarfs,
                                                  observed_dwarfs(cmd_radius, holdout=True))
    photometry["metallicity_response"] = calibration()["observed_response"]
    all_observed = observed_cmd(cmd_radius)
    photometry["marked_regions"] = {
        "previous_model": marked_regions(previous_cmd), "model": marked_regions(cmd),
        "v5_model": marked_regions(v5_cmd), "intrinsic_model": marked_regions(intrinsic_cmd),
        "catalogue": marked_regions(all_observed),
        "catalogue_holdout": marked_regions(observed_cmd(cmd_radius, holdout_only=True)),
    }
    photometry["subdwarf_validation"] = extension_data()["subdwarf_fit"]
    population, luminosity = local_population_comparisons(seed, grid) if radius >= 25 else (None, None)
    expansion = None
    if expanded is not None:
        expansion = expanded.summary()
        expansion["white_dwarf_benchmark"] = remnant_history()
    morphology, structure_map = morphology_report(seed)
    summary = {
        "version": MODEL_VERSION, "seed": str(seed), "radius_pc": radius, "trials": trials,
        "total": counts.total(), "objects_per_pc3": counts.total() / (4 * pi * radius**3 / 3),
        "catalogue_sha256": digest.hexdigest(),
        "sun_pc": SUN, "kinds": {kind: counts[kind] for kind in KIND_ORDER},
        "components": dict(components), "census_10pc": census_counts(local_10) if radius >= 10 else None,
        "census_25pc": census_25,
        "census_40pc": census_40,
        "comparison": reference_census(seed, trials, grid),
        "population_20pc": population, "photometry": photometry, "luminosity": luminosity,
        "expanded_population": expansion,
        "regional_comparison": regional_history(),
        "structure_comparison": structure_comparison(),
        "vertical_comparison": vertical_comparison(),
        "morphology": morphology,
    }
    visual = {
        "summary": summary, "grid_size": MAP_SIDE, "extent_x": MAP_X, "extent_y": (MAP_X, 4),
        "log_limits": MAP_LIMITS,
        "density": [density_map(MAP_X, False), density_map(4, True)],
        "density_history": {version: density_baseline(version) for version in range(9, MODEL_VERSION)},
        "structure_map": structure_map,
        "cmd_radius": cmd_radius, "model_cmd": cmd, "ridge_cmd": ridge_cmd, "raw_cmd": raw_cmd,
        "previous_cmd": previous_cmd, "observed_cmd": all_observed,
        "v5_cmd": v5_cmd, "intrinsic_cmd": intrinsic_cmd,
    }
    return summary, visual


def write_report(summary, visual, output):
    output.mkdir(parents=True, exist_ok=True)
    template = Path(__file__).with_name("report.html").read_text(encoding="utf-8")
    data = json.dumps(visual, separators=(",", ":"), ensure_ascii=False, allow_nan=False)
    (output / "stellar-population.html").write_text(
        template.replace("<!-- GALAXY_DATA -->", data), encoding="utf-8")
    (output / "stellar-population.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
