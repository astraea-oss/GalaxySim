//! Supernova remnant and superbubble rows: the supernova rate, the remnants a radio survey would
//! catalogue from Sol, their sizes and surface brightnesses, and the hot volume they open.

use crate::score::{Estimate, Row};
use gx_core::Rng;
use gx_galaxy::medium::{Medium, Remnant, RemnantKind};
use gx_galaxy::model::SUN;
use libm::{cos, exp, log, log10, sin, sqrt};
use std::f64::consts::{PI, TAU};

/// Green 2015's completeness limit: 1 GHz surface brightness (W m⁻² Hz⁻¹ sr⁻¹).
const SIGMA_LIMIT: f64 = 1e-20;
/// Below this angular diameter (arcmin) catalogued remnants fall off sharply (Green 2015).
const MIN_SIZE_ARCMIN: f64 = 4.0;
/// Mid-plane points sampled around the solar neighbourhood for the hot volume share.
const HOT_SHARE_POINTS: usize = 20_000;
const HOT_SHARE_RADII_PC: (f64, f64) = (7000.0, 10_000.0);

fn angular_diameter_arcmin(r: &Remnant) -> f64 {
    let d = sqrt((0..3).map(|i| (r.centre_pc[i] - SUN[i]) * (r.centre_pc[i] - SUN[i])).sum::<f64>());
    2.0 * r.radius_pc / d * 180.0 * 60.0 / PI
}

/// A survey's view: remnants above Green's surface-brightness limit and larger than 4′.
fn catalogue_like(r: &Remnant) -> bool {
    r.radio_surface_brightness >= SIGMA_LIMIT && angular_diameter_arcmin(r) >= MIN_SIZE_ARCMIN
}

/// Reduced major axis slope of y on x (the geometric mean of the two least-squares slopes), which
/// treats both axes alike.
fn reduced_major_axis_slope(points: &[(f64, f64)]) -> f64 {
    let n = points.len() as f64;
    let mx = points.iter().map(|p| p.0).sum::<f64>() / n;
    let my = points.iter().map(|p| p.1).sum::<f64>() / n;
    let sxy: f64 = points.iter().map(|p| (p.0 - mx) * (p.1 - my)).sum();
    let sxx: f64 = points.iter().map(|p| (p.0 - mx) * (p.0 - mx)).sum();
    let syy: f64 = points.iter().map(|p| (p.1 - my) * (p.1 - my)).sum();
    sqrt(syy / sxx).copysign(sxy)
}

/// Share of mid-plane points at 7–10 kpc inside a supernova remnant or superbubble.
fn hot_volume_share(medium: &Medium) -> f64 {
    let mut rng = Rng::from_seed(7);
    let inside = (0..HOT_SHARE_POINTS)
        .filter(|_| {
            let (lo, hi) = HOT_SHARE_RADII_PC;
            // Uniform in area across the annulus.
            let radius = sqrt(lo * lo + (hi * hi - lo * lo) * rng.random());
            let azimuth = TAU * rng.random();
            let (x, y) = (radius * cos(azimuth), radius * sin(azimuth));
            medium.sample([x, y, medium.midplane_pc(x, y)], 0.0).remnant.is_some()
        })
        .count();
    inside as f64 / HOT_SHARE_POINTS as f64
}

/// Median [S II] λλ6716,6731/Hα of the radiative remnants' shocks (the shock grid of #58).
fn sii_halpha(medium: &Medium) -> f64 {
    let mut ratios: Vec<f64> = gx_sky::remnant_sii_halpha(medium).into_iter().map(|r| r.1).collect();
    ratios.sort_by(f64::total_cmp);
    ratios[ratios.len() / 2]
}

pub fn rows(medium: &Medium) -> Vec<Row> {
    let exact = |key: &str, label: &str, value: f64| Row::new(key, label, Estimate::Value(value, 0.0), 1);
    let counts = medium.supernova_counts(1e5);
    let remnants: Vec<Remnant> = medium.remnants().filter(|r| r.kind == RemnantKind::SupernovaRemnant).collect();
    // The survey rows test the model's own remnants, before the catalogue replaces those a survey
    // would have found.
    let derived: Vec<Remnant> = remnants.iter().copied().filter(|r| !r.catalogued).chain(medium.replaced_remnants()).collect();
    let surveyed: Vec<&Remnant> = derived.iter().filter(|r| catalogue_like(r)).collect();
    let log_diameters: Vec<f64> = surveyed.iter().map(|r| log(2.0 * r.radius_pc)).collect();
    let sigma_d: Vec<(f64, f64)> = surveyed.iter().map(|r| (log10(2.0 * r.radius_pc), log10(r.radio_surface_brightness))).collect();
    vec![
        exact("snr_rate_per_century", "Galactic supernova rate (per century)", (counts.collapse + counts.thermonuclear) as f64 / 1000.0),
        exact("snr_collapse_to_thermonuclear", "Core-collapse to Type Ia supernova ratio", counts.collapse as f64 / counts.thermonuclear as f64),
        exact("snr_count_total", "Supernova remnants in the Galaxy", remnants.len() as f64),
        exact("snr_count_catalogue", "Remnants with Σ₁GHz ≥ 10⁻²⁰ W m⁻² Hz⁻¹ sr⁻¹ and ≥ 4′ from Sol", surveyed.len() as f64),
        exact(
            "snr_diameter_geomean",
            "Geometric mean diameter of remnants above Green's limits (pc)",
            exp(log_diameters.iter().sum::<f64>() / log_diameters.len() as f64),
        ),
        exact("snr_sigma_d_slope", "Σ–D slope β (Σ ∝ D^−β) of remnants above Green's limits", -reduced_major_axis_slope(&sigma_d)),
        exact("snr_sii_halpha", "Optical [S II]/Hα of remnant shocks, median radiative remnant", sii_halpha(medium)),
        exact("snr_hot_volume_share", "Mid-plane volume inside remnants and superbubbles, R 7–10 kpc", hot_volume_share(medium)),
    ]
}
