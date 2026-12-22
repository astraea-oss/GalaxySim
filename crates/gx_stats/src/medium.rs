//! Medium rows: what the interstellar medium's query interface returns, measured the way observers
//! measure the Milky Way, against the committed published targets.

use crate::score::{Estimate, Row};
use gx_core::quadrature::GAUSS_LEGENDRE_4;
use gx_core::units::{HYDROGEN_MASS, PC_CM, hydrogen_cm2_to_solar_mass_pc2};
use gx_galaxy::extinction::Band;
use gx_galaxy::medium::{Medium, Phase};
use gx_galaxy::model::SUN;
use gx_galaxy::morphology::{SOLAR_RADIUS_PC, spiral_contrast};
use libm::{asin, cos, hypot, log10, sin, sqrt};
use std::f64::consts::{PI, TAU};

/// The galaxy seed the medium is measured at.
const SEED: u64 = 42;
/// Vertical columns run from −Z to +Z (pc), far past the flared extraplanar layer at 35 kpc.
const COLUMN_HALF_HEIGHT_PC: f64 = 400_000.0;
/// Search half-range (pc) and coarse step (pc) for locating the local mid-plane density peak.
const MIDPLANE_SEARCH_LIMIT_PC: f64 = 6500.0;
const MIDPLANE_SEARCH_STEP_PC: f64 = 250.0;
const MIDPLANE_GOLDEN_STEPS: usize = 45;
/// The atomic disc's mass is counted inside this radius (KK09, NS16: R < 30–35 kpc).
const MASS_RADIUS_PC: f64 = 35_000.0;
const RING_STEP_PC: f64 = 500.0;
/// The extraplanar layer is measured as the exponential tail of the sampled vertical profile between
/// these heights, in local half widths: there the disc's own exponentials (KK09 scale heights 150
/// and 400 pc) are below 10⁻⁵ of the layer, so the tail is the layer alone.
const TAIL_HALF_WIDTHS: (f64, f64) = (50.0, 70.0);
const AZIMUTHS: usize = 4;
/// Azimuthal samples around a ring for Fourier decomposition of the gas warp (m=1) and scalloping (m=10, 15).
const WARP_AZIMUTHS: usize = 72;
const CORRUGATION_AZIMUTHS: usize = 16;

/// Evenly spaced points around a galactocentric ring of `radius_pc`, returning `(phi, x, y)` where
/// `phi = atan2(y, -x)` is the Levine+06 galactocentric azimuth.
fn ring_points(radius_pc: f64, count: usize) -> impl Iterator<Item = (f64, f64, f64)> {
    (0..count).map(move |i| {
        let phi = TAU * (i as f64 + 0.5) / count as f64;
        (phi, -radius_pc * cos(phi), radius_pc * sin(phi))
    })
}

fn ring_mean(radius: f64, f: impl Fn(f64, f64) -> f64) -> f64 {
    ring_points(radius, AZIMUTHS).map(|(_, x, y)| f(x, y)).sum::<f64>() / AZIMUTHS as f64
}

/// Local mid-plane height (pc) above `(x, y)`, found purely from `Medium::sample` as the height
/// where the total atomic density peaks.
fn midplane_height(medium: &Medium, x: f64, y: f64) -> f64 {
    let density = |z: f64| medium.sample([x, y, z], 0.0).density.total();
    let steps = (2.0 * MIDPLANE_SEARCH_LIMIT_PC / MIDPLANE_SEARCH_STEP_PC) as usize;
    let (mut best_z, mut best_n) = (0.0, f64::MIN);
    for k in 0..=steps {
        let z = -MIDPLANE_SEARCH_LIMIT_PC + MIDPLANE_SEARCH_STEP_PC * k as f64;
        let n = density(z);
        if n > best_n {
            (best_z, best_n) = (z, n);
        }
    }
    // Golden-section search around the coarse maximum.
    let inv_phi = 0.5 * (sqrt(5.0) - 1.0);
    let (mut a, mut b) = (best_z - MIDPLANE_SEARCH_STEP_PC, best_z + MIDPLANE_SEARCH_STEP_PC);
    let mut c = b - inv_phi * (b - a);
    let mut d = a + inv_phi * (b - a);
    let (mut fc, mut fd) = (density(c), density(d));
    for _ in 0..MIDPLANE_GOLDEN_STEPS {
        if fc > fd {
            b = d;
            d = c;
            fd = fc;
            c = b - inv_phi * (b - a);
            fc = density(c);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + inv_phi * (b - a);
            fd = density(d);
        }
    }
    0.5 * (a + b)
}

/// Height (pc) above the local mid-plane `z0` at `(x, y)` where the total density falls to half its
/// mid-plane value.
fn half_width_half_maximum(medium: &Medium, x: f64, y: f64, z0: f64) -> f64 {
    let density = |dz: f64| medium.sample([x, y, z0 + dz], 0.0).density.total();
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
        let z0 = midplane_height(medium, x, y);
        let z = COLUMN_HALF_HEIGHT_PC;
        let full = medium.column([x, y, -z], [x, y, z]);
        let hwhm = half_width_half_maximum(medium, x, y, z0);
        let (z1, z2) = (TAIL_HALF_WIDTHS.0 * hwhm, TAIL_HALF_WIDTHS.1 * hwhm);
        let density = |dz: f64| 0.5 * (medium.sample([x, y, z0 + dz], 0.0).density.total() + medium.sample([x, y, z0 - dz], 0.0).density.total());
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
    for (_, x, y) in ring_points(radius, AZIMUTHS) {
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

/// Least-squares slope of y against x.
fn least_squares_slope(points: &[(f64, f64)]) -> f64 {
    let n = points.len() as f64;
    let (mx, my) = (points.iter().map(|p| p.0).sum::<f64>() / n, points.iter().map(|p| p.1).sum::<f64>() / n);
    points.iter().map(|p| (p.0 - mx) * (p.1 - my)).sum::<f64>() / points.iter().map(|p| (p.0 - mx) * (p.0 - mx)).sum::<f64>()
}

/// Least-squares exponential scale length (kpc) of the surface density between two radii.
fn outer_scale_length(medium: &Medium, from_pc: f64, to_pc: f64) -> f64 {
    let points: Vec<(f64, f64)> = (0..=16)
        .map(|i| {
            let radius = from_pc + (to_pc - from_pc) * i as f64 / 16.0;
            (radius / 1000.0, libm::log(ring_columns(medium, radius).atomic))
        })
        .collect();
    -1.0 / least_squares_slope(&points)
}

/// Gas-to-dust mass ratio (gas including helium, ×1.36) at a point: every phase's gas over every
/// phase's dust, the phases mixed by mass as the point query returns them.
fn gas_to_dust(medium: &Medium, at: [f64; 3]) -> f64 {
    let s = medium.sample(at, 0.0);
    s.density.total() * 1.36 * HYDROGEN_MASS * 1000.0 / s.dust.total()
}

/// Least-squares d log₁₀ γ / dR (dex/kpc) of the mid-plane gas-to-dust ratio between two radii, each
/// radius the ratio of the ring's mean gas to its mean dust.
fn gas_to_dust_gradient(medium: &Medium, from_pc: f64, to_pc: f64) -> f64 {
    let ring_ratio = |radius: f64| {
        let (mut gas, mut dust) = (0.0, 0.0);
        for (_, x, y) in ring_points(radius, AZIMUTHS) {
            let z0 = midplane_height(medium, x, y);
            let s = medium.sample([x, y, z0], 0.0);
            gas += s.density.total();
            dust += s.dust.total();
        }
        gas * 1.36 * HYDROGEN_MASS * 1000.0 / dust
    };
    let points: Vec<(f64, f64)> = (0..=20)
        .map(|i| {
            let radius = from_pc + (to_pc - from_pc) * i as f64 / 20.0;
            (radius / 1000.0, log10(ring_ratio(radius)))
        })
        .collect();
    least_squares_slope(&points)
}

/// A point `distance_pc` from the Sun toward Galactic longitude and latitude (degrees).
fn from_sun(longitude: f64, latitude: f64, distance_pc: f64) -> [f64; 3] {
    let (l, b) = (longitude.to_radians(), latitude.to_radians());
    [SUN[0] - distance_pc * cos(l) * cos(b), distance_pc * sin(l) * cos(b), SUN[2] + distance_pc * sin(b)]
}

/// Mid-plane V extinction per kpc near the Sun: the median over eight longitudes of the extinction
/// gained between 0.5 and 2 kpc at b = 0, beyond the Local Bubble (#49) and the catalogued medium.
fn midplane_extinction(medium: &Medium) -> f64 {
    let mut rates: Vec<f64> = (0..8)
        .map(|k| {
            let l = 45.0 * k as f64;
            let av = |d: f64| medium.column(SUN, from_sun(l, 0.0, d)).extinction(Band::LandoltV);
            (av(2000.0) - av(500.0)) / 1.5
        })
        .collect();
    rates.sort_by(f64::total_cmp);
    0.5 * (rates[3] + rates[4])
}

/// Mean E(B−V) from the Sun to 100 kpc toward the north and south Galactic poles.
fn polar_reddening(medium: &Medium) -> f64 {
    let pole = |sign: f64| medium.column(SUN, [SUN[0], SUN[1], SUN[2] + sign * 100_000.0]).reddening;
    0.5 * (pole(1.0) + pole(-1.0))
}

/// Lenz, Hensley & Doré 2017's measurement: over sight lines from the Sun with N_HI < 4×10²⁰ cm⁻²,
/// the least-squares fit E(B−V) = α N_HI + β, reported as 1/α. The sky is sampled by a Fibonacci
/// lattice of 3072 directions (≈ HEALPix N_side 16); only |b| > 30° can fall below the threshold.
fn low_column_hydrogen_per_reddening(medium: &Medium) -> f64 {
    const DIRECTIONS: usize = 3072;
    let golden = PI * (3.0 - sqrt(5.0));
    let mut pairs = Vec::new();
    for k in 0..DIRECTIONS {
        let sin_b = 1.0 - (2.0 * k as f64 + 1.0) / DIRECTIONS as f64;
        if sin_b.abs() < 0.5 {
            continue;
        }
        let (l, b) = ((golden * k as f64).to_degrees(), asin(sin_b).to_degrees());
        let column = medium.column(SUN, from_sun(l, b, 100_000.0));
        let atomic = column.phase[Phase::ColdAtomic] + column.phase[Phase::WarmAtomic];
        if atomic < 4e20 {
            pairs.push((atomic, column.reddening));
        }
    }
    if pairs.len() < 3 {
        return f64::NAN;
    }
    1.0 / least_squares_slope(&pairs)
}

/// Bohlin, Savage & Drake 1978 and Shull, Danforth & Anderson 2021's measurement: the mean N_H/E(B−V)
/// toward stars at |b| < 10° and 0.5–3 kpc with E(B−V) > 0.1 and N_H of 1–5×10²¹ cm⁻².
fn reddened_hydrogen_per_reddening(medium: &Medium) -> f64 {
    let mut ratios = Vec::new();
    for il in 0..24 {
        for b in [-7.5, -2.5, 2.5, 7.5] {
            for id in 1..=6 {
                let column = medium.column(SUN, from_sun(15.0 * il as f64, b, 500.0 * id as f64));
                if column.reddening > 0.1 && (1e21..=5e21).contains(&column.hydrogen) {
                    ratios.push(column.hydrogen / column.reddening);
                }
            }
        }
    }
    ratios.iter().sum::<f64>() / ratios.len() as f64
}

/// How far (pc) the dust lanes lie radially inside the gas arm ridge: at eight azimuths, each crest
/// of the arms' contrast between 8.6 and 11.4 kpc (where the arms are at full strength) against the
/// peak of dust per hydrogen, each relative to its mean over the four azimuths 90° apart (which
/// removes the radial gradient and keeps the two-armed pattern), averaged.
///
/// A proxy: the gas is still axisymmetric, so the ridge is the stellar arms' geometry (which the gas
/// arms will share, #37), not a ridge sampled from the gas, and the lane is dust per H, not dust. It
/// checks where the lane sits against that geometry but cannot see a missing or displaced gas ridge.
/// Once gas has its own arms, compare the ridge of sampled gas density with the ridge of sampled
/// dust density instead.
fn dust_lane_offset(medium: &Medium) -> f64 {
    let quadrants = |azimuth: f64, f: &dyn Fn(f64, f64) -> f64, radius: f64| {
        let value = |k: usize| f(radius, azimuth + 0.5 * PI * k as f64);
        value(0) / ((0..4).map(value).sum::<f64>() / 4.0)
    };
    let arms = |radius: f64, azimuth: f64| spiral_contrast(radius, azimuth, SOLAR_RADIUS_PC);
    let dust_per_hydrogen = |radius: f64, azimuth: f64| {
        let (x, y) = (radius * cos(azimuth), radius * sin(azimuth));
        let s = medium.sample([x, y, midplane_height(medium, x, y)], 0.0);
        s.dust.total() / s.density.total()
    };
    let peak = |azimuth: f64, f: &dyn Fn(f64, f64) -> f64, from: f64, to: f64| {
        let (mut best, mut at) = (f64::MIN, from);
        let mut radius = from;
        while radius <= to {
            let value = quadrants(azimuth, f, radius);
            if value > best {
                (best, at) = (value, radius);
            }
            radius += 1.0;
        }
        at
    };
    let mut offsets = Vec::new();
    for k in 0..8 {
        let azimuth = PI / 8.0 + PI / 4.0 * k as f64;
        let crest = peak(azimuth, &arms, 8000.0, 12000.0);
        if !(8600.0..=11400.0).contains(&crest) {
            continue;
        }
        offsets.push(crest - peak(azimuth, &dust_per_hydrogen, crest - 800.0, crest + 200.0));
    }
    offsets.iter().sum::<f64>() / offsets.len() as f64
}

/// Mid-plane heights (pc) sampled evenly in azimuth around a ring of radius `radius_pc`.
fn ring_midplane(medium: &Medium, radius_pc: f64) -> Vec<(f64, f64)> {
    ring_points(radius_pc, WARP_AZIMUTHS).map(|(phi, x, y)| (phi, midplane_height(medium, x, y))).collect()
}

/// Fourier amplitude (pc) of azimuthal mode `m` (m ≥ 1) from evenly spaced `(phi, z)` samples.
fn fourier_amplitude(samples: &[(f64, f64)], m: usize) -> f64 {
    let n = samples.len() as f64;
    let m = m as f64;
    let (mut c, mut s) = (0.0, 0.0);
    for &(phi, z) in samples {
        c += z * cos(m * phi);
        s += z * sin(m * phi);
    }
    2.0 * hypot(c, s) / n
}

/// Linear coefficient `k₁` (pc/kpc) of the Levine+06 Table 1 quadratic
/// `W₁(R) = k₀ + k₁ (R − 10) + k₂ (R − 10)²` fitted by ordinary least squares to the Fourier
/// `m = 1` amplitude of the sampled mid-plane height over 11–29 kpc.
fn gas_warp_m1_slope(medium: &Medium) -> f64 {
    let mut s = [0.0_f64; 5]; // sum of x^0 .. x^4
    let mut t = [0.0_f64; 3]; // sum of y * x^0 .. y * x^2
    for r_kpc in [11.0, 13.0, 15.0, 17.0, 19.0, 21.0, 23.0, 25.0, 27.0, 29.0] {
        let x = r_kpc - 10.0;
        let y = fourier_amplitude(&ring_midplane(medium, r_kpc * 1000.0), 1);
        let mut xp = 1.0;
        for power in 0..5 {
            s[power] += xp;
            if power < 3 {
                t[power] += y * xp;
            }
            xp *= x;
        }
    }
    // Solve the 3×3 symmetric normal equations for [k₀, k₁, k₂] via Gaussian elimination.
    let mut m = [[s[0], s[1], s[2], t[0]], [s[1], s[2], s[3], t[1]], [s[2], s[3], s[4], t[2]]];
    for col in 0..3 {
        let pivot = m[col][col];
        for row in (col + 1)..3 {
            let factor = m[row][col] / pivot;
            for k in col..4 {
                m[row][k] -= factor * m[col][k];
            }
        }
    }
    let k2 = m[2][3] / m[2][2];
    (m[1][3] - m[1][2] * k2) / m[1][1]
}

/// Minimum mid-plane height (pc) in the southern gas warp across 14–28 kpc (where the Levine+06
/// southern warp dips below the plane before rising back toward it at larger radii).
fn gas_warp_south_minimum(medium: &Medium, ring_25kpc: &[(f64, f64)]) -> f64 {
    let mut min_z = ring_25kpc.iter().map(|&(_, z)| z).fold(f64::MAX, f64::min);
    for r_kpc in [14.0, 15.5, 17.0, 19.0, 22.0, 28.0] {
        let ring_min = ring_midplane(medium, r_kpc * 1000.0).into_iter().map(|(_, z)| z).fold(f64::MAX, f64::min);
        min_z = min_z.min(ring_min);
    }
    min_z
}

/// RMS mid-plane displacement (pc) from inner-disc corrugations over 3–9 kpc (inside the warp onset).
fn inner_corrugation_rms(medium: &Medium) -> f64 {
    let (mut sum_sq, mut count) = (0.0, 0usize);
    for r_kpc in [3.0, 5.0, 7.0, 9.0] {
        for (_, x, y) in ring_points(r_kpc * 1000.0, CORRUGATION_AZIMUTHS) {
            let z = midplane_height(medium, x, y);
            sum_sq += z * z;
            count += 1;
        }
    }
    sqrt(sum_sq / count as f64)
}

pub fn rows() -> Vec<Row> {
    let medium = Medium::new(SEED);
    let disc = disc_integral(MASS_RADIUS_PC, |radius| ring_columns(&medium, radius));
    let r0 = SOLAR_RADIUS_PC;
    let hwhm = |radius: f64| ring_mean(radius, |x, y| half_width_half_maximum(&medium, x, y, midplane_height(&medium, x, y)));
    let ring_25kpc = ring_midplane(&medium, 25_000.0);
    let warp_north_max = ring_25kpc.iter().map(|&(_, z)| z).fold(f64::MIN, f64::max);
    let warp_south_min = gas_warp_south_minimum(&medium, &ring_25kpc);
    let exact = |key: &str, label: &str, value: f64| Row::new(key, label, Estimate::Value(value, 0.0), 1);
    vec![
        exact("atomic_mass", "Atomic hydrogen mass inside 35 kpc (M☉, hydrogen only)", disc.atomic),
        exact("atomic_surface_density_solar", "Atomic surface density at R₀ (M☉ pc⁻², hydrogen only)", ring_columns(&medium, r0).atomic),
        exact("atomic_outer_scale_length", "Atomic surface-density scale length, 14–30 kpc (kpc)", outer_scale_length(&medium, 14_000.0, 30_000.0)),
        exact(
            "atomic_midplane_density_solar",
            "Atomic mid-plane density at R₀ (H cm⁻³)",
            ring_mean(r0, |x, y| medium.sample([x, y, midplane_height(&medium, x, y)], 0.0).density.total()),
        ),
        exact("atomic_hwhm_solar", "Atomic layer half width at half maximum at R₀ (pc)", hwhm(r0)),
        exact("atomic_hwhm_15kpc", "Atomic layer half width at half maximum at 15 kpc (pc)", hwhm(15_000.0)),
        exact("atomic_hwhm_25kpc", "Atomic layer half width at half maximum at 25 kpc (pc)", hwhm(25_000.0)),
        exact("atomic_warp_m1_slope", "Atomic gas warp m=1 linear slope k₁, 11–29 kpc (pc/kpc)", gas_warp_m1_slope(&medium)),
        exact("atomic_warp_north_max", "Atomic gas warp northern maximum at 25 kpc (pc)", warp_north_max),
        exact("atomic_warp_south_min", "Atomic gas warp southern minimum, 14–28 kpc (pc)", warp_south_min),
        exact("atomic_scalloping_m10_amplitude", "Outer atomic gas scalloping m=10 amplitude at 25 kpc (pc)", fourier_amplitude(&ring_25kpc, 10)),
        exact("atomic_scalloping_m15_amplitude", "Outer atomic gas scalloping m=15 amplitude at 25 kpc (pc)", fourier_amplitude(&ring_25kpc, 15)),
        exact("atomic_corrugation_rms", "Inner atomic gas mid-plane corrugation RMS, 3–9 kpc (pc)", inner_corrugation_rms(&medium)),
        exact("atomic_cold_fraction", "Share of atomic mass in cold atomic gas", disc.cold / disc.atomic),
        exact("atomic_extraplanar_fraction", "Share of atomic mass in the extraplanar layer", disc.extraplanar / disc.atomic),
        exact("dust_gas_to_dust_solar", "Gas-to-dust mass ratio at the Sun, all phases mixed by mass", gas_to_dust(&medium, SUN)),
        exact("dust_gas_to_dust_gradient", "Radial gradient of log gas-to-dust ratio, 5–15 kpc (dex/kpc)", gas_to_dust_gradient(&medium, 5000.0, 15_000.0)),
        exact("dust_lane_offset", "Dust lane inside the arm ridge (pc; proxy: stellar arms vs dust per H)", dust_lane_offset(&medium)),
        exact("dust_midplane_extinction_solar", "Mid-plane V extinction 0.5–2 kpc from the Sun (mag/kpc)", midplane_extinction(&medium)),
        exact("dust_gc_extinction_ks", "Ks extinction toward the Galactic centre (mag)", medium.column(SUN, [0.0, 0.0, 0.0]).extinction(Band::TwoMassKs))
            .pending("#44 molecular clouds, #45 central molecular zone"),
        exact("dust_polar_reddening", "E(B−V) toward the Galactic poles (mag)", polar_reddening(&medium)).pending("#49 Local Bubble"),
        exact("dust_hydrogen_per_reddening_low_column", "N_HI/E(B−V) below N_HI 4×10²⁰ cm⁻² (cm⁻² mag⁻¹)", low_column_hydrogen_per_reddening(&medium))
            .pending("#49 Local Bubble"),
        exact("dust_hydrogen_per_reddening_reddened", "N_H/E(B−V) on reddened disc sight lines (cm⁻² mag⁻¹)", reddened_hydrogen_per_reddening(&medium))
            .pending("#44 molecular clouds"),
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
            "atomic_warp_m1_slope",
            "atomic_warp_north_max",
            "atomic_warp_south_min",
            "atomic_scalloping_m10_amplitude",
            "atomic_scalloping_m15_amplitude",
            "atomic_corrugation_rms",
            "atomic_cold_fraction",
            "atomic_extraplanar_fraction",
            "dust_gas_to_dust_solar",
            "dust_gas_to_dust_gradient",
            "dust_lane_offset",
            "dust_midplane_extinction_solar",
            "dust_gc_extinction_ks",
            "dust_polar_reddening",
            "dust_hydrogen_per_reddening_low_column",
            "dust_hydrogen_per_reddening_reddened",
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
