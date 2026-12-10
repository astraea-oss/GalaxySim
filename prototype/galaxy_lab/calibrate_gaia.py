"""Rebuild the local Gaia correction from training stars in the bundled census subset."""
import json
from statistics import median, quantiles

from .metallicity_sample import observed_response, response
from .model import neighbourhood
from .photometry import (
    DATA, DWARF_KINDS, KS_BIN_STARTS, Photometry, interpolated_offsets, mann_ks,
    median_colors, metallicity_offsets, observed_dwarfs,
)
from .stellar import load_grid

FIT_SEEDS = (301, 6839, 89237, 354188)


def model_dwarfs(radius, seeds, *, calibrated, metallicity_calibration=True):
    grid = load_grid()
    for seed in seeds:
        for birth in neighbourhood(seed, radius):
            if birth.initial_mass < 0.10 or not -0.6 <= birth.feh <= 0.4:
                continue
            star = grid.evolve(birth, calibrated=calibrated, extended=False,
                               metallicity_calibration=metallicity_calibration)
            if star.kind in DWARF_KINDS:
                yield birth, star


def as_photometry(star):
    return Photometry(star.absolute_ks, star.absolute_g, star.bp_rp)


def ridge_knots(model, catalogued):
    knots = [[4.25, 0.0, 0.0]]
    for start in KS_BIN_STARTS:
        predicted = median_colors(model, start)
        observed = median_colors(catalogued, start)
        if predicted is None or observed is None:
            raise ValueError(f"Too few training stars at Ks={start}")
        knots.append([start + 0.25, round(observed[1] - predicted[1], 5),
                      round(observed[2] - predicted[2], 5)])
    knots.append([9.75, 0.0, 0.0])
    return knots


def fit_correction():
    model = [(birth.feh, as_photometry(star))
             for birth, star in model_dwarfs(20, FIT_SEEDS, calibrated=False)]
    catalogued = observed_dwarfs(holdout=False)
    original = ridge_knots([point for _, point in model], catalogued)
    observed = observed_response()
    measured_slopes = observed["apogee_fit"]["slopes"]
    simulated_slopes = []
    response_knots = [[5.25, 0, 0]]
    for node in (5.75, 6.25, 6.75, 7.25, 7.75, 8.25, 8.75, 9.0):
        rows = []
        for feh, point in model:
            if abs(point.ks - node) < 0.5:
                dg, dc = interpolated_offsets(point.ks, original)
                rows.append((point.ks, feh, point.g + dg - point.ks, point.color + dc))
        predicted = response(rows, quadratic=False)
        simulated_slopes.append({"ks": node, "count": len(rows), "slopes": predicted})
        # Damp excess sensitivity. At bright magnitudes the model can have a
        # shallower response than the fit averaged over the full observed range.
        fade = min(1.0, (9.5 - node) / 1.0)
        response_knots.append([node, *(round(fade * min(0.0, obs - sim), 5)
                                       for obs, sim in zip(measured_slopes, predicted))])
    response_knots.append([9.5, 0, 0])
    adjusted = []
    for feh, point in model:
        dg, dc = metallicity_offsets(point.ks, feh, response_knots)
        adjusted.append(Photometry(point.ks, point.g + dg, point.color + dc))
    return {"fit_seeds": FIT_SEEDS, "training_catalogue_stars": len(catalogued),
            "knots": ridge_knots(adjusted, catalogued), "ridge_only_knots": original,
            "metallicity_response_knots": response_knots,
            "observed_response": observed, "simulated_response_before": simulated_slopes}


def color_spread(points, g_lower):
    values = [p.color for p in points if g_lower <= p.g < g_lower + 0.5 and p.color > 1.5]
    if len(values) < 5:
        return None
    low, mid, high = quantiles(values, n=4, method="inclusive")
    return {"count": len(values), "median": mid, "iqr": high - low}


def compare_width(ridge_only, corrected, observed):
    rows = []
    for lower in range(9, 16):
        groups = {label: color_spread(points, lower) for label, points in (
            ("ridge_only", ridge_only), ("calibrated", corrected), ("holdout", observed))}
        if all(group is not None for group in groups.values()):
            rows.append({"g_range": [lower, lower + 0.5], **groups})
    return rows


def compare_photometry(radius, seed):
    raw_stars = [star for _, star in model_dwarfs(radius, (seed,), calibrated=False)]
    raw = [as_photometry(star) for star in raw_stars]
    corrected = [as_photometry(star) for _, star in model_dwarfs(radius, (seed,), calibrated=True)]
    observed = observed_dwarfs(radius, holdout=True)
    optical = []
    for start in KS_BIN_STARTS:
        original, adjusted, measured = (median_colors(points, start)
                                        for points in (raw, corrected, observed))
        if any(result is None for result in (original, adjusted, measured)):
            continue
        optical.append({
            "ks_range": [start, start + 0.5],
            "model_count": original[0], "holdout_count": measured[0],
            "raw_g": original[1] - measured[1], "calibrated_g": adjusted[1] - measured[1],
            "raw_bp_rp": original[2] - measured[2], "calibrated_bp_rp": adjusted[2] - measured[2],
        })
    infrared = []
    edges = (0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.67)
    for lo, hi in zip(edges, edges[1:]):
        errors = [star.absolute_ks - mann_ks(star.mass) for star in raw_stars if lo <= star.mass < hi]
        if len(errors) >= 5:
            infrared.append({"mass_range": [lo, hi], "count": len(errors),
                             "median_ks_offset": median(errors)})
    return {"radius_pc": radius, "optical_holdout": optical, "dynamical_ks": infrared}


if __name__ == "__main__":
    (DATA / "gaia_correction.json").write_text(json.dumps(fit_correction(), indent=2) + "\n",
                                               encoding="utf-8")
