//! Medium rows: what the interstellar medium's query interface returns, measured the way observers
//! measure the Milky Way, against the committed published targets.

use crate::score::{Estimate, Row};
use gx_core::units::{M_SUN, PC};
use gx_galaxy::medium::{HYDROGEN_MASS_KG, Medium, Phase};
use gx_galaxy::morphology::SOLAR_RADIUS_PC;
use libm::{cos, sin};
use std::f64::consts::TAU;

/// The galaxy seed the medium is measured at (the smooth components do not depend on it).
const SEED: u64 = 42;
/// Vertical columns run from −Z to +Z (pc), far past the flared extraplanar layer at 35 kpc.
const COLUMN_HALF_HEIGHT_PC: f64 = 400_000.0;
/// The atomic disc's mass is counted inside this radius (KK09, NS16: R < 30–35 kpc).
const MASS_RADIUS_PC: f64 = 35_000.0;
const RING_STEP_PC: f64 = 500.0;
/// Gas this many half widths from the mid-plane counts as extraplanar: a Gaussian layer has 0.2% of
/// its mid-plane density there, so what remains is the thick extraplanar layer.
const EXTRAPLANAR_HALF_WIDTHS: f64 = 3.0;
const AZIMUTHS: usize = 4;
const GAUSS_4: [(f64, f64); 4] = [
    (-0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
    (-0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
    (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
    (0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
];

/// M☉ pc⁻² of hydrogen in a column of 1 hydrogen nucleus per cm².
fn solar_masses_per_pc2(column_cm2: f64) -> f64 {
    column_cm2 * HYDROGEN_MASS_KG * (PC * 100.0) * (PC * 100.0) / M_SUN
}

fn ring_points(radius: f64) -> impl Iterator<Item = (f64, f64)> {
    (0..AZIMUTHS).map(move |i| {
        let angle = TAU * (i as f64 + 0.5) / AZIMUTHS as f64;
        (radius * cos(angle), radius * sin(angle))
    })
}

fn ring_mean(radius: f64, f: impl Fn(f64, f64) -> f64) -> f64 {
    ring_points(radius).map(|(x, y)| f(x, y)).sum::<f64>() / AZIMUTHS as f64
}

/// Height (pc) above (x, y) where the total density falls to half its mid-plane value.
fn half_width_half_maximum(medium: &Medium, x: f64, y: f64) -> f64 {
    let density = |z: f64| medium.sample([x, y, z], 0.0).density.total();
    let half = 0.5 * density(0.0);
    let (mut low, mut high) = (0.0, COLUMN_HALF_HEIGHT_PC);
    for _ in 0..100 {
        let mid = 0.5 * (low + high);
        if density(mid) > half { low = mid } else { high = mid }
    }
    0.5 * (low + high)
}

/// Surface densities (M☉ pc⁻²) above (x, y): [all atomic gas, cold atomic gas, gas more than three
/// half widths from the mid-plane].
fn columns(medium: &Medium, x: f64, y: f64) -> [f64; 3] {
    let z = COLUMN_HALF_HEIGHT_PC;
    let full = medium.column([x, y, -z], [x, y, z]);
    let edge = EXTRAPLANAR_HALF_WIDTHS * half_width_half_maximum(medium, x, y);
    let above = medium.column([x, y, edge], [x, y, z]).hydrogen;
    let below = medium.column([x, y, -z], [x, y, -edge]).hydrogen;
    [full.hydrogen, full.phase[Phase::ColdAtomic], above + below].map(solar_masses_per_pc2)
}

/// ∫ 2πR f(R) dR from the centre to `outer` (pc²·f).
fn disc_integral<const N: usize>(outer: f64, f: impl Fn(f64) -> [f64; N]) -> [f64; N] {
    let rings = libm::ceil(outer / RING_STEP_PC) as usize;
    let step = outer / rings as f64;
    let mut sum = [0.0; N];
    for k in 0..rings {
        let mid = step * (k as f64 + 0.5);
        for (u, w) in GAUSS_4 {
            let radius = mid + 0.5 * step * u;
            let weight = 0.5 * step * w * TAU * radius;
            for (s, v) in sum.iter_mut().zip(f(radius)) {
                *s += weight * v;
            }
        }
    }
    sum
}

/// Least-squares exponential scale length (kpc) of the surface density between two radii.
fn outer_scale_length(medium: &Medium, from_pc: f64, to_pc: f64) -> f64 {
    let points: Vec<(f64, f64)> = (0..=16)
        .map(|i| {
            let radius = from_pc + (to_pc - from_pc) * i as f64 / 16.0;
            (radius / 1000.0, libm::log(ring_mean(radius, |x, y| columns(medium, x, y)[0])))
        })
        .collect();
    let n = points.len() as f64;
    let (mx, my) = (points.iter().map(|p| p.0).sum::<f64>() / n, points.iter().map(|p| p.1).sum::<f64>() / n);
    let slope = points.iter().map(|p| (p.0 - mx) * (p.1 - my)).sum::<f64>() / points.iter().map(|p| (p.0 - mx) * (p.0 - mx)).sum::<f64>();
    -1.0 / slope
}

pub fn rows() -> Vec<Row> {
    let medium = Medium::new(SEED);
    let ring_columns = |radius: f64| {
        let mut mean = [0.0; 3];
        for (x, y) in ring_points(radius) {
            for (m, v) in mean.iter_mut().zip(columns(&medium, x, y)) {
                *m += v / AZIMUTHS as f64;
            }
        }
        mean
    };
    let [mass, cold, extraplanar] = disc_integral(MASS_RADIUS_PC, ring_columns);
    let r0 = SOLAR_RADIUS_PC;
    let hwhm = |radius: f64| ring_mean(radius, |x, y| half_width_half_maximum(&medium, x, y));
    let exact = |key: &str, label: &str, value: f64| Row::new(key, label, Estimate::Value(value, 0.0), 1);
    vec![
        exact("atomic_mass", "Atomic hydrogen mass inside 35 kpc (M☉, hydrogen only)", mass),
        exact("atomic_surface_density_solar", "Atomic surface density at R₀ (M☉ pc⁻², hydrogen only)", ring_columns(r0)[0]),
        exact("atomic_outer_scale_length", "Atomic surface-density scale length, 14–30 kpc (kpc)", outer_scale_length(&medium, 14_000.0, 30_000.0)),
        exact(
            "atomic_midplane_density_solar",
            "Atomic mid-plane density at R₀ (H cm⁻³)",
            ring_mean(r0, |x, y| medium.sample([x, y, 0.0], 0.0).density.total()),
        ),
        exact("atomic_hwhm_solar", "Atomic layer half width at half maximum at R₀ (pc)", hwhm(r0)),
        exact("atomic_hwhm_15kpc", "Atomic layer half width at half maximum at 15 kpc (pc)", hwhm(15_000.0)),
        exact("atomic_hwhm_25kpc", "Atomic layer half width at half maximum at 25 kpc (pc)", hwhm(25_000.0)),
        exact("atomic_cold_fraction", "Share of atomic mass in cold atomic gas", cold / mass),
        exact("atomic_extraplanar_fraction", "Share of atomic mass beyond three half widths from the mid-plane", extraplanar / mass),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::score::compare;
    use serde_json::{Value, json};

    fn targets() -> Value {
        serde_json::from_str(include_str!("../../../data/published_targets.json")).unwrap()
    }

    #[test]
    fn every_medium_row_is_inside_its_published_range() {
        let rows = rows();
        let keys: Vec<&str> = rows.iter().map(|r| r.key.as_str()).collect();
        for key in [
            "atomic_mass",
            "atomic_surface_density_solar",
            "atomic_outer_scale_length",
            "atomic_midplane_density_solar",
            "atomic_hwhm_solar",
            "atomic_hwhm_15kpc",
            "atomic_hwhm_25kpc",
            "atomic_cold_fraction",
            "atomic_extraplanar_fraction",
        ] {
            assert!(keys.contains(&key), "{key} missing from medium rows: {keys:?}");
        }
        let (out, all) = compare(&rows, &json!({"rows": []}), &targets());
        for row in &out {
            assert!(row["citation"].is_string(), "{} has no published target", row["key"]);
        }
        assert!(all, "{out:#?}");
    }
}
