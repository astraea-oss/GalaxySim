//! Medium rows: what the interstellar medium's query interface returns, measured the way observers
//! measure the Milky Way, against the committed published targets.

use crate::score::{Estimate, Row};
use gx_core::quadrature::GAUSS_LEGENDRE_4;
use gx_core::units::{PC_CM, hydrogen_cm2_to_solar_mass_pc2};
use gx_galaxy::medium::{Medium, Phase};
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
/// The extraplanar layer is measured as the exponential tail of the sampled vertical profile between
/// these heights, in local half widths: there the disc's own exponentials (KK09 scale heights 150
/// and 400 pc) are below 10⁻⁵ of the layer, so the tail is the layer alone.
const TAIL_HALF_WIDTHS: (f64, f64) = (50.0, 70.0);
const AZIMUTHS: usize = 4;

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

/// Surface densities (M☉ pc⁻², hydrogen) through the disc at one place.
#[derive(Clone, Copy, Default)]
struct Columns {
    /// All atomic gas, from the line query.
    atomic: f64,
    /// Cold atomic gas, from the line query.
    cold: f64,
    /// The extraplanar layer: its exponential tail, fitted to point queries far from the mid-plane
    /// and extrapolated to it, integrated over both sides.
    extraplanar: f64,
}

impl Columns {
    fn measure(medium: &Medium, x: f64, y: f64) -> Columns {
        let z = COLUMN_HALF_HEIGHT_PC;
        let full = medium.column([x, y, -z], [x, y, z]);
        let hwhm = half_width_half_maximum(medium, x, y);
        let (z1, z2) = (TAIL_HALF_WIDTHS.0 * hwhm, TAIL_HALF_WIDTHS.1 * hwhm);
        let density = |z: f64| 0.5 * (medium.sample([x, y, z], 0.0).density.total() + medium.sample([x, y, -z], 0.0).density.total());
        let (n1, n2) = (density(z1), density(z2));
        let scale_height = (z2 - z1) / libm::log(n1 / n2);
        let midplane = n1 * libm::exp(z1 / scale_height);
        Columns {
            atomic: hydrogen_cm2_to_solar_mass_pc2(full.hydrogen),
            cold: hydrogen_cm2_to_solar_mass_pc2(full.phase[Phase::ColdAtomic]),
            extraplanar: hydrogen_cm2_to_solar_mass_pc2(2.0 * midplane * scale_height * PC_CM),
        }
    }

    fn add_scaled(&mut self, other: Columns, weight: f64) {
        self.atomic += weight * other.atomic;
        self.cold += weight * other.cold;
        self.extraplanar += weight * other.extraplanar;
    }
}

/// The mean columns around a ring.
fn ring_columns(medium: &Medium, radius: f64) -> Columns {
    let mut mean = Columns::default();
    for (x, y) in ring_points(radius) {
        mean.add_scaled(Columns::measure(medium, x, y), 1.0 / AZIMUTHS as f64);
    }
    mean
}

/// ∫ 2πR c(R) dR from the centre to `outer` (M☉).
fn disc_integral(outer: f64, c: impl Fn(f64) -> Columns) -> Columns {
    let rings = libm::ceil(outer / RING_STEP_PC) as usize;
    let step = outer / rings as f64;
    let mut sum = Columns::default();
    for k in 0..rings {
        let mid = step * (k as f64 + 0.5);
        for (u, w) in GAUSS_LEGENDRE_4 {
            let radius = mid + 0.5 * step * u;
            sum.add_scaled(c(radius), 0.5 * step * w * TAU * radius);
        }
    }
    sum
}

/// Least-squares exponential scale length (kpc) of the surface density between two radii.
fn outer_scale_length(medium: &Medium, from_pc: f64, to_pc: f64) -> f64 {
    let points: Vec<(f64, f64)> = (0..=16)
        .map(|i| {
            let radius = from_pc + (to_pc - from_pc) * i as f64 / 16.0;
            (radius / 1000.0, libm::log(ring_columns(medium, radius).atomic))
        })
        .collect();
    let n = points.len() as f64;
    let (mx, my) = (points.iter().map(|p| p.0).sum::<f64>() / n, points.iter().map(|p| p.1).sum::<f64>() / n);
    let slope = points.iter().map(|p| (p.0 - mx) * (p.1 - my)).sum::<f64>() / points.iter().map(|p| (p.0 - mx) * (p.0 - mx)).sum::<f64>();
    -1.0 / slope
}

pub fn rows() -> Vec<Row> {
    let medium = Medium::new(SEED);
    let disc = disc_integral(MASS_RADIUS_PC, |radius| ring_columns(&medium, radius));
    let r0 = SOLAR_RADIUS_PC;
    let hwhm = |radius: f64| ring_mean(radius, |x, y| half_width_half_maximum(&medium, x, y));
    let exact = |key: &str, label: &str, value: f64| Row::new(key, label, Estimate::Value(value, 0.0), 1);
    vec![
        exact("atomic_mass", "Atomic hydrogen mass inside 35 kpc (M☉, hydrogen only)", disc.atomic),
        exact("atomic_surface_density_solar", "Atomic surface density at R₀ (M☉ pc⁻², hydrogen only)", ring_columns(&medium, r0).atomic),
        exact("atomic_outer_scale_length", "Atomic surface-density scale length, 14–30 kpc (kpc)", outer_scale_length(&medium, 14_000.0, 30_000.0)),
        exact(
            "atomic_midplane_density_solar",
            "Atomic mid-plane density at R₀ (H cm⁻³)",
            ring_mean(r0, |x, y| medium.sample([x, y, 0.0], 0.0).density.total()),
        ),
        exact("atomic_hwhm_solar", "Atomic layer half width at half maximum at R₀ (pc)", hwhm(r0)),
        exact("atomic_hwhm_15kpc", "Atomic layer half width at half maximum at 15 kpc (pc)", hwhm(15_000.0)),
        exact("atomic_hwhm_25kpc", "Atomic layer half width at half maximum at 25 kpc (pc)", hwhm(25_000.0)),
        exact("atomic_cold_fraction", "Share of atomic mass in cold atomic gas", disc.cold / disc.atomic),
        exact("atomic_extraplanar_fraction", "Share of atomic mass in the extraplanar layer", disc.extraplanar / disc.atomic),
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
