//! Medium rows for the **Galactic magnetic field**, **cosmic rays** and the **Fermi** and
//! **eROSITA bubbles** (#53), measured through the medium's public queries the way observers
//! measure them.

use super::{atomic_sum, from_sun};
use crate::score::{Estimate, Row};
use gx_core::quadrature::GAUSS_LEGENDRE_8;
use gx_core::units::PC_CM;
use gx_galaxy::medium::{CosmicRays, Medium, Phase};
use gx_galaxy::model::SUN;
use libm::{cos, exp, log, pow, sin, sqrt};
use std::f64::consts::TAU;

/// The kpc-scale neighbourhood the local field is averaged over: a disc of this radius (pc) at the
/// Sun's height, sampled every `LOCAL_STEP_PC`.
const LOCAL_RADIUS_PC: f64 = 1000.0;
const LOCAL_STEP_PC: f64 = 100.0;
/// Rotation measure constant: RM = 0.812 ∫ n_e B∥ dl (rad m⁻², cm⁻³, µG, pc), B∥ toward the observer.
const RM_CONSTANT: f64 = 0.812;
/// Polar caps (Mao et al. 2010): |b| > 77°, each averaged over this many sight lines.
const CAP_EDGE_DEG: f64 = 77.0;
const CAP_SIGHTLINES: usize = 256;
/// Galaxy seeds the caps are averaged over: a cap is only ~500 pc wide where the warm ionised gas is, so
/// it holds a few of its complexes (#46), and one seed's half-difference scatters by ±0.24 rad m⁻².
const CAP_SEEDS: std::ops::Range<u64> = super::SEED..super::SEED + 8;
/// Sight-line panels (pc): dense near the disc, out past the warm ionised and hot layers.
const SIGHTLINE_PANELS_PC: [f64; 9] = [0.0, 250.0, 500.0, 1000.0, 2000.0, 4000.0, 8000.0, 14_000.0, 25_000.0];

/// RMS over the neighbourhood of a field quantity.
fn local_rms(medium: &Medium, f: impl Fn(&gx_galaxy::medium::MagneticField) -> f64) -> f64 {
    let steps = (LOCAL_RADIUS_PC / LOCAL_STEP_PC) as i32;
    let (mut sum, mut count) = (0.0, 0.0);
    for i in -steps..=steps {
        for j in -steps..=steps {
            let (dx, dy) = (i as f64 * LOCAL_STEP_PC, j as f64 * LOCAL_STEP_PC);
            if dx * dx + dy * dy > LOCAL_RADIUS_PC * LOCAL_RADIUS_PC {
                continue;
            }
            let value = f(&medium.magnetic_field([SUN[0] + dx, SUN[1] + dy, SUN[2]]));
            sum += value * value;
            count += 1.0;
        }
    }
    sqrt(sum / count)
}

/// Unit vector from the Sun toward Galactic longitude and latitude (degrees).
fn direction(longitude: f64, latitude: f64) -> [f64; 3] {
    let p = from_sun(longitude, latitude, 1.0);
    [p[0] - SUN[0], p[1] - SUN[1], p[2] - SUN[2]]
}

/// Mean rotation measure (rad m⁻²) of extragalactic sources over a polar cap (b > 77° north, or
/// below −77° south): [`CAP_SIGHTLINES`] directions spread evenly over the cap, as Mao et al. average
/// their sources. The free electrons are the warm ionised gas's (YMW16's n_e as the medium defines
/// it), the electrons UF23 fitted its field with: the hot phases' electrons, which UF23 did not
/// count, would add 160%.
///
/// Each step takes its electrons from the line query, which integrates the gas's structure (#46)
/// exactly, and the coherent field, smooth on these scales, at its middle.
fn polar_cap_rm(medium: &Medium, north: bool) -> f64 {
    let sign = if north { 1.0 } else { -1.0 };
    let golden = std::f64::consts::PI * (3.0 - sqrt(5.0));
    let edge = sin(CAP_EDGE_DEG.to_radians());
    let sightlines = super::par_map((0..CAP_SIGHTLINES).collect(), |&k| {
        let sin_b = edge + (1.0 - edge) * (k as f64 + 0.5) / CAP_SIGHTLINES as f64;
        let (l, b) = ((golden * k as f64).to_degrees(), sign * libm::asin(sin_b).to_degrees());
        let n = direction(l, b);
        let (mut rm, mut near) = (0.0, 0.0);
        while near < SIGHTLINE_PANELS_PC[SIGHTLINE_PANELS_PC.len() - 1] {
            let far = (near + 100.0_f64).max(1.15 * near);
            let field = medium.magnetic_field(from_sun(l, b, 0.5 * (near + far))).coherent;
            let electrons = medium.column(from_sun(l, b, near), from_sun(l, b, far)).phase[Phase::WarmIonised] / PC_CM;
            rm -= RM_CONSTANT * electrons * (field[0] * n[0] + field[1] * n[1] + field[2] * n[2]);
            near = far;
        }
        rm
    });
    sightlines.iter().sum::<f64>() / CAP_SIGHTLINES as f64
}

/// Synchrotron function F(x) = x ∫_x^∞ K_{5/3}(t) dt, Aharonian, Kelner & Prosekin 2010 (PRD 82,
/// 043002) eq. D7, accurate to 0.2%.
fn synchrotron_kernel(x: f64) -> f64 {
    let (x13, x23) = (pow(x, 1.0 / 3.0), pow(x, 2.0 / 3.0));
    let x43 = x23 * x23;
    2.15 * x13 * pow(1.0 + 3.06 * x, 1.0 / 6.0) * (1.0 + 0.884 * x23 + 0.471 * x43) / (1.0 + 1.64 * x23 + 0.974 * x43) * exp(-x)
}

/// Synchrotron emissivity (arbitrary units, the same at every frequency) at `nu_hz` of the
/// electrons and positrons at a point in a field whose mean square across the sight line is
/// `b_perp_sq` (µG²): ∫ n(E) B⊥ F(ν/ν_c) dE with ν_c = 16.08 MHz (B⊥/µG)(E/GeV)².
fn synchrotron_emissivity(cr: &CosmicRays, b_perp_sq: f64, frequencies: &[f64]) -> Vec<f64> {
    let b = sqrt(b_perp_sq);
    let mut out = vec![0.0; frequencies.len()];
    if b == 0.0 {
        return out;
    }
    // ln E from 0.1 to 1000 GeV.
    let (lo, hi) = (log(0.1), log(1000.0));
    let panels = 6;
    let step = (hi - lo) / panels as f64;
    for k in 0..panels {
        for (u, w) in GAUSS_LEGENDRE_8 {
            let e = exp(lo + step * (k as f64 + 0.5 + 0.5 * u));
            let leptons = cr.electron_intensity(e) + cr.positron_intensity(e);
            let nu_c = 16.08e6 * b * e * e;
            for (slot, nu) in out.iter_mut().zip(frequencies) {
                *slot += 0.5 * step * w * e * leptons * b * synchrotron_kernel(nu / nu_c);
            }
        }
    }
    out
}

/// Brightness-temperature spectral index β (T ∝ ν^−β) of the high-latitude synchrotron sky between
/// two frequencies (Hz): intensities integrated along sight lines at |b| = 45° and 70° every 60° of
/// longitude and at the poles, averaged over the sky they stand for.
fn synchrotron_index(medium: &Medium, frequencies: [f64; 2]) -> f64 {
    let mut total = [0.0; 2];
    for (latitude, longitudes) in [(90.0, vec![0.0]), (70.0, (0..6).map(|k| 30.0 + 60.0 * k as f64).collect()), (45.0, (0..6).map(|k| 30.0 + 60.0 * k as f64).collect::<Vec<_>>())] {
        for sign in [1.0, -1.0] {
            for &l in &longitudes {
                let n = direction(l, sign * latitude);
                let mut intensity = [0.0; 2];
                for pair in SIGHTLINE_PANELS_PC.windows(2) {
                    let (mid, half) = (0.5 * (pair[0] + pair[1]), 0.5 * (pair[1] - pair[0]));
                    for (u, w) in GAUSS_LEGENDRE_8 {
                        let p = from_sun(l, sign * latitude, mid + half * u);
                        let field = medium.magnetic_field(p);
                        let j = synchrotron_emissivity(&medium.cosmic_rays(p), field.perpendicular_sq(n), &frequencies);
                        for i in 0..2 {
                            intensity[i] += half * w * j[i];
                        }
                    }
                }
                let weight = cos(latitude.to_radians()).max(0.1) / longitudes.len() as f64;
                for i in 0..2 {
                    total[i] += weight * intensity[i];
                }
            }
        }
    }
    let temperature = |i: usize| total[i] / (frequencies[i] * frequencies[i]);
    log(temperature(0) / temperature(1)) / log(frequencies[1] / frequencies[0])
}

/// Atomic surface density (H cm⁻²) through the disc at (x, y): the gas weight of a ring's γ rays.
fn atomic_column(medium: &Medium, x: f64, y: f64) -> f64 {
    atomic_sum(medium.column([x, y, -20_000.0], [x, y, 20_000.0]).phase)
}

/// Gas-weighted mean proton intensity at 10 and 100 GeV on the mid-plane over a ring of radii
/// [from, to] (kpc): what the γ-ray emissivity per H atom of a Galactocentric ring measures.
fn ring_protons(medium: &Medium, from_kpc: f64, to_kpc: f64) -> [f64; 2] {
    let radii = ((to_kpc - from_kpc) / 0.5) as usize;
    let mut sum = [0.0; 2];
    let mut weights = 0.0;
    for i in 0..radii {
        let r = 1000.0 * (from_kpc + 0.5 * (i as f64 + 0.5));
        for k in 0..8 {
            let a = TAU * (k as f64 + 0.5) / 8.0;
            let (x, y) = (r * cos(a), r * sin(a));
            let weight = r * atomic_column(medium, x, y);
            let cr = medium.cosmic_rays([x, y, medium.midplane_pc(x, y)]);
            sum[0] += weight * cr.proton_intensity(10.0);
            sum[1] += weight * cr.proton_intensity(100.0);
            weights += weight;
        }
    }
    [sum[0] / weights, sum[1] / weights]
}

fn proton_index(j: [f64; 2]) -> f64 {
    log(j[0] / j[1]) / log(10.0)
}

/// Galactic latitude (degrees) at which a sight line from the Sun toward `longitude` stops crossing
/// the Fermi bubbles (template ≥ ½), searched by bisection between `inside` and `outside`.
fn bubble_edge(crosses: impl Fn(f64) -> bool, mut inside: f64, mut outside: f64) -> f64 {
    assert!(crosses(inside) && !crosses(outside));
    for _ in 0..30 {
        let mid = 0.5 * (inside + outside);
        if crosses(mid) {
            inside = mid;
        } else {
            outside = mid;
        }
    }
    0.5 * (inside + outside)
}

fn crosses_fermi_bubble(medium: &Medium, longitude: f64, latitude: f64) -> bool {
    (1..=500).any(|k| medium.cosmic_rays(from_sun(longitude, latitude, 40.0 * k as f64)).fermi_bubbles() >= 0.5)
}

/// Height (kpc) above the Galactic centre where the hot halo gas on the axis is half shocked: its
/// temperature midway between the unperturbed halo's (sampled at 40 kpc, where the bubbles are
/// gone) and its warmest on the axis.
fn erosita_height(medium: &Medium) -> f64 {
    let t = |z: f64| medium.sample([0.0, 0.0, z], 0.0).temperature[Phase::HotHalo];
    let halo = t(40_000.0);
    let (mut z_peak, mut t_peak) = (0.0, 0.0);
    for k in 0..=200 {
        let z = 100.0 * k as f64;
        if t(z) > t_peak {
            (z_peak, t_peak) = (z, t(z));
        }
    }
    let target = 0.5 * (halo + t_peak);
    let (mut lo, mut hi) = (z_peak, 40_000.0);
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        if t(mid) > target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi) / 1000.0
}

/// Temperature (keV) of hot halo gas where the eROSITA shell peaks: 3.5 kpc from the northern
/// bubble's centre (7 kpc above the Galactic centre), in the plane perpendicular to the axis.
fn erosita_shell_temperature(medium: &Medium) -> f64 {
    medium.sample([3500.0, 0.0, 7000.0], 0.0).temperature[Phase::HotHalo] * 8.617_333e-8
}

pub fn rows(medium: &Medium) -> Vec<Row> {
    let exact = |key: &str, label: &str, value: f64| Row::new(key, label, Estimate::Value(value, 0.0), 1);
    let sun = medium.cosmic_rays(SUN);
    let caps: Vec<(f64, f64)> = CAP_SEEDS
        .map(|seed| {
            let medium = if seed == super::SEED { medium.clone() } else { Medium::new(seed) };
            (polar_cap_rm(&medium, true), polar_cap_rm(&medium, false))
        })
        .collect();
    let cap_row = |key: &str, label: &str, half: fn(&(f64, f64)) -> f64| Row::new(key, label, Estimate::Mean(caps.iter().map(half).collect()), 1);
    let local_ring = ring_protons(medium, 8.0, 12.0);
    let inner_ring = ring_protons(medium, 6.0, 8.0);
    let outer_ring = ring_protons(medium, 12.0, 25.0);
    let fermi_latitude = bubble_edge(|b| crosses_fermi_bubble(medium, 0.0, b), 30.0, 80.0);
    let fermi_longitude = (15..=40)
        .step_by(5)
        .map(|b| bubble_edge(|l| crosses_fermi_bubble(medium, l, b as f64), 0.0, 45.0))
        .fold(0.0, f64::max);
    vec![
        exact("field_local_total", "Total magnetic field strength, rms over 1 kpc around the Sun (µG)", local_rms(medium, |f| f.total_rms())),
        exact(
            "field_local_regular",
            "Regular (coherent) magnetic field, rms over 1 kpc around the Sun (µG)",
            local_rms(medium, |f| sqrt(f.coherent.iter().map(|c| c * c).sum())),
        ),
        cap_row("field_rm_polar_antisymmetric", "Polar-cap rotation measures, half of south minus north, |b| > 77° (rad m⁻²)", |(north, south)| 0.5 * (south - north)),
        cap_row("field_rm_polar_symmetric", "Polar-cap rotation measures, mean of north and south, |b| > 77° (rad m⁻²)", |(north, south)| 0.5 * (south + north))
            .pending("follow-up: north–south asymmetric local field"),
        exact(
            "field_synchrotron_index_high",
            "High-latitude synchrotron temperature spectral index, 2.3–33 GHz",
            synchrotron_index(medium, [2.3e9, 33.0e9]),
        ),
        exact("field_synchrotron_index", "High-latitude synchrotron temperature spectral index, 0.408–7.5 GHz", synchrotron_index(medium, [0.408e9, 7.5e9]))
            .pending("follow-up: radio index vs local electron spectrum"),
        exact("cr_local_protons_10gev", "Local proton intensity at 10 GeV (m⁻² s⁻¹ sr⁻¹ GeV⁻¹)", sun.proton_intensity(10.0)),
        exact("cr_local_electrons_10gev", "Local electron intensity at 10 GeV (m⁻² s⁻¹ sr⁻¹ GeV⁻¹)", sun.electron_intensity(10.0)),
        exact(
            "cr_local_electron_index_high",
            "Local electron spectral index, 100–500 GeV",
            -log(sun.electron_intensity(500.0) / sun.electron_intensity(100.0)) / log(5.0),
        ),
        exact(
            "cr_local_proton_index_tev",
            "Local proton spectral index, 1–5 TeV",
            -log(sun.proton_intensity(5000.0) / sun.proton_intensity(1000.0)) / log(5.0),
        ),
        exact("cr_proton_ring_6_8kpc", "Cosmic-ray proton density in the 6–8 kpc ring over the 8–12 kpc ring (10 GeV, gas-weighted)", inner_ring[0] / local_ring[0]),
        exact("cr_proton_ring_12_25kpc", "Cosmic-ray proton density in the 12–25 kpc ring over the 8–12 kpc ring (10 GeV, gas-weighted)", outer_ring[0] / local_ring[0]),
        exact("cr_proton_index_outer", "Proton index, 10–100 GeV, 12–25 kpc ring minus 8–12 kpc ring", proton_index(outer_ring) - proton_index(local_ring)),
        exact("cr_proton_index_inner", "Proton index, 10–100 GeV, 6–8 kpc ring minus 8–12 kpc ring", proton_index(inner_ring) - proton_index(local_ring)),
        exact("fermi_bubble_latitude", "Fermi bubbles' latitude extent toward ℓ = 0 (deg)", fermi_latitude),
        exact("fermi_bubble_longitude", "Fermi bubbles' longitude half-width (deg)", fermi_longitude),
        exact("erosita_bubble_height", "eROSITA bubbles' height above the Galactic centre (kpc)", erosita_height(medium)),
        exact("erosita_shell_temperature", "eROSITA bubble shell temperature (keV)", erosita_shell_temperature(medium)),
    ]
}

/// Keys of the rows above, for the range test.
#[cfg(test)]
pub const KEYS: [&str; 18] = [
    "field_local_total",
    "field_local_regular",
    "field_rm_polar_antisymmetric",
    "field_rm_polar_symmetric",
    "field_synchrotron_index_high",
    "field_synchrotron_index",
    "cr_local_protons_10gev",
    "cr_local_electrons_10gev",
    "cr_local_electron_index_high",
    "cr_local_proton_index_tev",
    "cr_proton_ring_6_8kpc",
    "cr_proton_ring_12_25kpc",
    "cr_proton_index_outer",
    "cr_proton_index_inner",
    "fermi_bubble_latitude",
    "fermi_bubble_longitude",
    "erosita_bubble_height",
    "erosita_shell_temperature",
];

#[cfg(test)]
mod tests {
    use super::*;

    /// F(x) = x ∫_x^∞ K_{5/3}(t) dt with K_ν(t) = ∫₀^∞ e^{−t cosh u} cosh(νu) du, by brute force.
    fn exact_kernel(x: f64) -> f64 {
        let k53 = |t: f64| {
            let mut sum = 0.0;
            let n = 4000;
            let top = 12.0;
            for i in 0..n {
                let u = top * (i as f64 + 0.5) / n as f64;
                sum += exp(-t * libm::cosh(u)) * libm::cosh(5.0 / 3.0 * u) * top / n as f64;
            }
            sum
        };
        let n = 4000;
        let top = x + 40.0;
        let mut sum = 0.0;
        for i in 0..n {
            // t = x + (top − x) v², denser near x.
            let v = (i as f64 + 0.5) / n as f64;
            let t = x + (top - x) * v * v;
            sum += k53(t) * 2.0 * (top - x) * v / n as f64;
        }
        x * sum
    }

    #[test]
    fn the_synchrotron_kernel_approximation_is_accurate() {
        for x in [0.01, 0.1, 0.3, 1.0, 3.0, 10.0] {
            let (got, want) = (synchrotron_kernel(x), exact_kernel(x));
            assert!((got / want - 1.0).abs() < 0.005, "F({x}) = {got} vs {want}");
        }
    }
}
