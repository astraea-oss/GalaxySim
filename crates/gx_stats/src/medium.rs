//! Medium rows: what the interstellar medium's query interface returns, measured the way observers
//! measure the Milky Way, against the committed published targets.

use crate::score::{Estimate, Row};
use gx_core::quadrature::GAUSS_LEGENDRE_4;
use gx_core::units::{HYDROGEN_CM2_PER_SOLAR_MASS_PC2, HYDROGEN_MASS, PC_CM, hydrogen_cm2_to_solar_mass_pc2};
use gx_galaxy::extinction::Band;
use gx_galaxy::medium::{Cloud, Medium, PerPhase, Phase};
use gx_galaxy::model::SUN;
use gx_galaxy::morphology::{SOLAR_RADIUS_PC, spiral_contrast, stellar_arm_phase};
use libm::{asin, atan2, cos, exp, hypot, log, log10, sin, sqrt};
use std::f64::consts::{PI, TAU};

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

fn atomic_sum(values: PerPhase) -> f64 {
    values[Phase::ColdAtomic] + values[Phase::WarmAtomic]
}

/// Height (pc) above (x, y) where the atomic gas density falls to half its mid-plane value.
fn half_width_half_maximum(medium: &Medium, x: f64, y: f64) -> f64 {
    let density = |z: f64| atomic_sum(medium.sample([x, y, z], 0.0).density);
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
        let density = |z: f64| 0.5 * (atomic_sum(medium.sample([x, y, z], 0.0).density) + atomic_sum(medium.sample([x, y, -z], 0.0).density));
        let (n1, n2) = (density(z1), density(z2));
        let scale_height = (z2 - z1) / libm::log(n1 / n2);
        let midplane = n1 * libm::exp(z1 / scale_height);
        Columns {
            atomic: hydrogen_cm2_to_solar_mass_pc2(atomic_sum(full.phase)),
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
/// radius the ratio of the ring's mean gas to its mean dust over 64 azimuths (dense enough that
/// discrete molecular clouds do not bias a ring).
fn gas_to_dust_gradient(medium: &Medium, from_pc: f64, to_pc: f64) -> f64 {
    const RING_AZIMUTHS: usize = 64;
    let ring_ratio = |radius: f64| {
        let (mut gas, mut dust) = (0.0, 0.0);
        for i in 0..RING_AZIMUTHS {
            let angle = TAU * (i as f64 + 0.5) / RING_AZIMUTHS as f64;
            let s = medium.sample([radius * cos(angle), radius * sin(angle), 0.0], 0.0);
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
        let s = medium.sample([radius * cos(azimuth), radius * sin(azimuth), 0.0], 0.0);
        atomic_sum(s.dust) / atomic_sum(s.density)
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

/// Mass floor (M☉, hydrogen only) defining the giant molecular cloud count row (holds >95% of
/// molecular gas mass, matching Miville-Deschênes, Murray & Lee 2017's 8,107-cloud census).
const MOLECULAR_COUNT_FLOOR_SOLAR: f64 = 8_000.0;

/// Total molecular hydrogen mass (M☉, hydrogen only) measured through `Medium::sample` over a cube
/// enclosing the entire molecular disc.
fn molecular_total_mass(medium: &Medium) -> f64 {
    const BOX_PC: f64 = 60_000.0;
    let mean_n_h = medium.sample([0.0, 0.0, 0.0], BOX_PC).density[Phase::Molecular];
    mean_n_h * (BOX_PC * BOX_PC * BOX_PC) / (HYDROGEN_CM2_PER_SOLAR_MASS_PC2 / PC_CM)
}

/// Azimuthally averaged molecular surface density (M☉ pc⁻², hydrogen only) in `[r_lo, r_hi]` (pc).
fn molecular_annulus_surface_density(clouds: &[Cloud], r_lo: f64, r_hi: f64) -> f64 {
    let mass: f64 = clouds
        .iter()
        .filter(|c| {
            let r = hypot(c.center_pc[0], c.center_pc[1]);
            r >= r_lo && r < r_hi
        })
        .map(|c| c.mass_solar)
        .sum();
    mass / (PI * (r_hi * r_hi - r_lo * r_lo))
}

/// Peak azimuthally averaged molecular surface density in 1-kpc annuli across the molecular ring
/// (4–5 and 5–6 kpc, matching Nakanishi & Sofue 2006 Table 1).
fn molecular_ring_peak(clouds: &[Cloud]) -> f64 {
    let inner = molecular_annulus_surface_density(clouds, 4000.0, 5000.0);
    let outer = molecular_annulus_surface_density(clouds, 5000.0, 6000.0);
    inner.max(outer)
}

/// Exponential scale length (kpc) of the molecular surface density across 1-kpc annuli in
/// `[from_kpc, to_kpc]`.
fn molecular_scale_length(clouds: &[Cloud], from_kpc: usize, to_kpc: usize) -> f64 {
    let points: Vec<(f64, f64)> = (from_kpc..to_kpc)
        .filter_map(|k| {
            let sigma = molecular_annulus_surface_density(clouds, k as f64 * 1000.0, (k + 1) as f64 * 1000.0);
            (sigma > 0.0).then(|| (k as f64 + 0.5, log(sigma)))
        })
        .collect();
    -1.0 / least_squares_slope(&points)
}

/// Full width at half maximum (pc) of the actual molecular gas vertical density profile (including
/// finite cloud radii) integrated over the annulus `[r_lo, r_hi]` (pc), measured through
/// `Medium::sample` on a 4×4 Gauss–Legendre grid across each cloud's footprint. Each sample is
/// counted only when `sample.cloud == Some(cloud.id)` so overlapping clouds are never double-counted.
fn molecular_fwhm(medium: &Medium, clouds: &[Cloud], r_lo: f64, r_hi: f64) -> f64 {
    const Z_STEP_PC: f64 = 4.0;
    const Z_STEPS: usize = 75; // 0..300 pc

    let mut profile = [0.0_f64; Z_STEPS + 1];
    for c in clouds {
        let r_gal = hypot(c.center_pc[0], c.center_pc[1]);
        if r_gal < r_lo || r_gal >= r_hi {
            continue;
        }
        let rad = c.radius_pc;
        let zc = c.center_pc[2];
        let z_min_idx = (((zc.abs() - rad).max(0.0) / Z_STEP_PC).floor() as usize).min(Z_STEPS);
        let z_max_idx = (((zc.abs() + rad) / Z_STEP_PC).ceil() as usize).min(Z_STEPS);
        let area_scale = rad * rad;
        for iz in z_min_idx..=z_max_idx {
            let z = iz as f64 * Z_STEP_PC;
            let mut slice = 0.0;
            for (ux, wx) in GAUSS_LEGENDRE_4 {
                let x = c.center_pc[0] + rad * ux;
                for (uy, wy) in GAUSS_LEGENDRE_4 {
                    let y = c.center_pc[1] + rad * uy;
                    let w = wx * wy * area_scale;
                    if iz == 0 {
                        let s = medium.sample([x, y, 0.0], 0.0);
                        if s.cloud == Some(c.id) {
                            slice += w * s.density[Phase::Molecular];
                        }
                    } else {
                        for sgn in [-1.0, 1.0] {
                            let s = medium.sample([x, y, sgn * z], 0.0);
                            if s.cloud == Some(c.id) {
                                slice += 0.5 * w * s.density[Phase::Molecular];
                            }
                        }
                    }
                }
            }
            profile[iz] += slice;
        }
    }
    let peak = profile[0];
    if peak <= 0.0 {
        return f64::NAN;
    }
    let half = 0.5 * peak;
    for iz in 0..Z_STEPS {
        if profile[iz] >= half && profile[iz + 1] <= half {
            let frac = (profile[iz] - half) / (profile[iz] - profile[iz + 1]).max(1e-300);
            return 2.0 * (iz as f64 + frac) * Z_STEP_PC;
        }
    }
    f64::NAN
}

/// Arm-to-inter-arm molecular mass ratio over 5–12 kpc (where the broad two-armed log spiral is at
/// full strength): total cloud mass on the arm half (`cos(2 Δφ) > 0`) over inter-arm half (`≤ 0`).
fn molecular_arm_contrast(clouds: &[Cloud]) -> f64 {
    let (mut arm, mut inter) = (0.0, 0.0);
    for c in clouds {
        let r = hypot(c.center_pc[0], c.center_pc[1]);
        if !(5000.0..=12_000.0).contains(&r) {
            continue;
        }
        let phi = atan2(c.center_pc[1], c.center_pc[0]);
        if cos(2.0 * (phi - stellar_arm_phase(r))) > 0.0 {
            arm += c.mass_solar;
        } else {
            inter += c.mass_solar;
        }
    }
    arm / inter
}

/// Least-squares power-law slope `γ` of `dN/dM ∝ M^γ` in equal logarithmic mass bins over `[m_lo, m_hi]`.
fn mass_function_slope(masses: &[f64], m_lo: f64, m_hi: f64, bins: usize) -> f64 {
    let (ln_lo, ln_hi) = (log(m_lo), log(m_hi));
    let step = (ln_hi - ln_lo) / bins as f64;
    let mut counts = vec![0usize; bins];
    for &m in masses {
        if m >= m_lo && m < m_hi {
            let idx = (((log(m) - ln_lo) / step) as usize).min(bins - 1);
            counts[idx] += 1;
        }
    }
    let points: Vec<(f64, f64)> = counts
        .iter()
        .enumerate()
        .filter_map(|(i, &n)| {
            if n == 0 {
                return None;
            }
            let a = exp(ln_lo + i as f64 * step);
            let b = exp(ln_lo + (i + 1) as f64 * step);
            let mid = ln_lo + (i as f64 + 0.5) * step;
            Some((mid, log(n as f64 / (b - a))))
        })
        .collect();
    least_squares_slope(&points)
}

/// Log-log least-squares fit of `M = A R^β` across all clouds; returns `(β, A)`.
fn size_mass_fit(clouds: &[Cloud]) -> (f64, f64) {
    let points: Vec<(f64, f64)> = clouds.iter().map(|c| (log(c.radius_pc), log(c.mass_solar))).collect();
    let n = points.len() as f64;
    let (mx, my) = (
        points.iter().map(|p| p.0).sum::<f64>() / n,
        points.iter().map(|p| p.1).sum::<f64>() / n,
    );
    let beta = least_squares_slope(&points);
    let norm = exp(my - beta * mx);
    (beta, norm)
}

/// Mass-weighted vertical centroid (pc) of molecular clouds at `14 kpc` toward `l = 90°`
/// (`R ∈ [13, 15] kpc`, within `±20°` of `atan2(sqrt(14² − R₀²), R₀)`).
fn molecular_centroid_14kpc(clouds: &[Cloud]) -> f64 {
    let target_phi = atan2(sqrt(14_000.0 * 14_000.0 - SOLAR_RADIUS_PC * SOLAR_RADIUS_PC), SOLAR_RADIUS_PC);
    let half_wedge = 20.0_f64.to_radians();
    let (mut mz, mut m) = (0.0, 0.0);
    for c in clouds {
        let r = hypot(c.center_pc[0], c.center_pc[1]);
        if !(13_000.0..=15_000.0).contains(&r) {
            continue;
        }
        let mut dphi = atan2(c.center_pc[1], c.center_pc[0]) - target_phi;
        while dphi > PI {
            dphi -= TAU;
        }
        while dphi < -PI {
            dphi += TAU;
        }
        if dphi.abs() <= half_wedge {
            mz += c.mass_solar * c.center_pc[2];
            m += c.mass_solar;
        }
    }
    if m > 0.0 { mz / m } else { 0.0 }
}

pub fn rows() -> Vec<Row> {
    let medium = Medium::new(SEED);
    let clouds: Vec<Cloud> = medium.clouds().collect();
    let inner_masses: Vec<f64> = clouds
        .iter()
        .filter(|c| hypot(c.center_pc[0], c.center_pc[1]) < SOLAR_RADIUS_PC)
        .map(|c| c.mass_solar)
        .collect();
    let outer_masses: Vec<f64> = clouds
        .iter()
        .filter(|c| hypot(c.center_pc[0], c.center_pc[1]) >= SOLAR_RADIUS_PC)
        .map(|c| c.mass_solar)
        .collect();
    let gmc_count = clouds.iter().filter(|c| c.mass_solar >= MOLECULAR_COUNT_FLOOR_SOLAR).count() as f64;
    let inner_max = inner_masses.iter().copied().fold(0.0_f64, f64::max);
    let (size_mass_beta, size_mass_norm) = size_mass_fit(&clouds);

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
            ring_mean(r0, |x, y| atomic_sum(medium.sample([x, y, 0.0], 0.0).density)),
        ),
        exact("atomic_hwhm_solar", "Atomic layer half width at half maximum at R₀ (pc)", hwhm(r0)),
        exact("atomic_hwhm_15kpc", "Atomic layer half width at half maximum at 15 kpc (pc)", hwhm(15_000.0)),
        exact("atomic_hwhm_25kpc", "Atomic layer half width at half maximum at 25 kpc (pc)", hwhm(25_000.0)),
        exact("atomic_cold_fraction", "Share of atomic mass in cold atomic gas", disc.cold / disc.atomic),
        exact("atomic_extraplanar_fraction", "Share of atomic mass in the extraplanar layer", disc.extraplanar / disc.atomic),
        exact("dust_gas_to_dust_solar", "Gas-to-dust mass ratio at the Sun, all phases mixed by mass", gas_to_dust(&medium, SUN)),
        exact("dust_gas_to_dust_gradient", "Radial gradient of log gas-to-dust ratio, 5–15 kpc (dex/kpc)", gas_to_dust_gradient(&medium, 5000.0, 15_000.0)),
        exact("dust_lane_offset", "Dust lane inside the arm ridge (pc; proxy: stellar arms vs atomic dust per H)", dust_lane_offset(&medium)),
        exact("dust_midplane_extinction_solar", "Mid-plane V extinction 0.5–2 kpc from the Sun (mag/kpc)", midplane_extinction(&medium)),
        exact("dust_gc_extinction_ks", "Ks extinction toward the Galactic centre (mag)", medium.column(SUN, [0.0, 0.0, 0.0]).extinction(Band::TwoMassKs))
            .pending("#45 central molecular zone"),
        exact("dust_polar_reddening", "E(B−V) toward the Galactic poles (mag)", polar_reddening(&medium)).pending("#49 Local Bubble"),
        exact("dust_hydrogen_per_reddening_low_column", "N_HI/E(B−V) below N_HI 4×10²⁰ cm⁻² (cm⁻² mag⁻¹)", low_column_hydrogen_per_reddening(&medium))
            .pending("#49 Local Bubble"),
        exact("dust_hydrogen_per_reddening_reddened", "N_H/E(B−V) on reddened disc sight lines (cm⁻² mag⁻¹)", reddened_hydrogen_per_reddening(&medium))
            .pending("#46 turbulent structure, #48 catalogued clouds, #49 Local Bubble"),
        exact("molecular_mass", "Molecular hydrogen mass (M☉, hydrogen only)", molecular_total_mass(&medium)),
        exact("molecular_scale_length", "Molecular surface-density scale length, 5–17 kpc (kpc)", molecular_scale_length(&clouds, 5, 17)),
        exact("molecular_ring_peak_surface_density", "Molecular-ring peak surface density, 4–6 kpc (M☉ pc⁻², hydrogen only)", molecular_ring_peak(&clouds)),
        exact("molecular_fwhm_solar", "Molecular layer full width at half maximum at R₀ (pc)", molecular_fwhm(&medium, &clouds, r0 - 1000.0, r0 + 1000.0)),
        exact("molecular_fwhm_outer", "Molecular layer full width at half maximum, 12–15 kpc (pc)", molecular_fwhm(&medium, &clouds, 12_000.0, 15_000.0)),
        exact("molecular_arm_contrast", "Molecular arm-to-inter-arm mass ratio, 5–12 kpc", molecular_arm_contrast(&clouds)),
        exact("molecular_cloud_count", "Molecular cloud count above 8,000 M☉ (holding >95% of molecular mass)", gmc_count),
        exact("molecular_mass_slope_inner", "Inner-disc molecular cloud mass-function slope (R < R₀, 10⁵–5×10⁶ M☉)", mass_function_slope(&inner_masses, 1.0e5, 5.0e6, 8)),
        exact("molecular_mass_max_inner", "Inner-disc molecular cloud upper truncation mass (M☉)", inner_max),
        exact("molecular_mass_slope_outer", "Outer-disc molecular cloud mass-function slope (R ≥ R₀, 2×10⁴–6×10⁵ M☉)", mass_function_slope(&outer_masses, 2.0e4, 6.0e5, 8)),
        exact("molecular_size_mass_exponent", "Molecular cloud size–mass exponent β in M = A R^β", size_mass_beta),
        exact("molecular_size_mass_norm", "Molecular cloud size–mass normalisation A at R = 1 pc (M☉)", size_mass_norm),
        exact("molecular_centroid_14kpc", "Molecular gas vertical centroid at 14 kpc toward l = 90° (pc)", molecular_centroid_14kpc(&clouds))
            .pending("#41 gas warp"),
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
            "dust_gas_to_dust_solar",
            "dust_gas_to_dust_gradient",
            "dust_lane_offset",
            "dust_midplane_extinction_solar",
            "dust_gc_extinction_ks",
            "dust_polar_reddening",
            "dust_hydrogen_per_reddening_low_column",
            "dust_hydrogen_per_reddening_reddened",
            "molecular_mass",
            "molecular_scale_length",
            "molecular_ring_peak_surface_density",
            "molecular_fwhm_solar",
            "molecular_fwhm_outer",
            "molecular_arm_contrast",
            "molecular_cloud_count",
            "molecular_mass_slope_inner",
            "molecular_mass_max_inner",
            "molecular_mass_slope_outer",
            "molecular_size_mass_exponent",
            "molecular_size_mass_norm",
            "molecular_centroid_14kpc",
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
