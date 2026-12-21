//! Seeded **molecular clouds** (ADR 0001): discrete spheres of **molecular gas** and the
//! **interstellar dust** they carry, seeded per planar tile from the molecular surface density.
//!
//! Callers never see tiles or seeding; this module is private to `medium`. Every canonical value
//! uses only basic `f64` arithmetic and `libm` (ADR 0005).

use super::{DUST_PER_HYDROGEN, Phase, dust_metallicity_scale, soft_min_with_power};
use crate::model::min_abs;
use crate::morphology::{self, SOLAR_RADIUS_PC};
use gx_core::Rng;
use gx_core::quadrature::GAUSS_LEGENDRE_8;
use gx_core::units::{HYDROGEN_CM2_PER_SOLAR_MASS_PC2, PC_CM};
use libm::{asin, atan2, cos, exp, floor, hypot, pow, sqrt};
use std::f64::consts::PI;

/// Identity of a discrete **molecular cloud**.
///
/// Extensible for **catalogued** molecular clouds added in later tickets (ADR 0002).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
#[non_exhaustive]
pub enum CloudId {
    /// A **seeded** molecular cloud generated from the galaxy seed in planar tile `tile`.
    Seeded { tile: [i32; 2], index: u32 },
}

/// Public summary of one **molecular cloud**.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct Cloud {
    pub id: CloudId,
    pub center_pc: [f64; 3],
    pub radius_pc: f64,
    /// Molecular hydrogen mass (M☉, hydrogen only).
    pub mass_solar: f64,
}

/// Planar tile size (pc) for independent seeded molecular cloud generation.
const CLOUD_TILE_PC: f64 = 500.0;
/// Outer cutoff radius (pc) for disc molecular cloud seeding (beyond 25 kpc, Σ < 3×10⁻⁴ M☉ pc⁻²).
const CLOUD_DISC_RADIUS_PC: f64 = 25_000.0;
/// Number of tiles from the origin along each axis (`-50..50` covers `[-25_000, +25_000] pc`).
const GRID_HALF_TILES: i32 = (CLOUD_DISC_RADIUS_PC / CLOUD_TILE_PC) as i32;
const GRID_SIDE: usize = (2 * GRID_HALF_TILES) as usize;

/// Molecular surface-density profile (seeding rate only, ADR 0001):
/// Miville-Deschênes, Murray & Lee 2017 exponential `83 exp(−R / 2.0 kpc)` joined smoothly to an
/// inner depression that peaks at the **molecular ring** (`4.6–4.7 M☉ pc⁻²` near `5 kpc`,
/// Nakanishi & Sofue 2006).
const MOLECULAR_EXP_NORM: f64 = 83.0;
const MOLECULAR_SCALE_LENGTH_PC: f64 = 2000.0;
const MOLECULAR_INNER_BASE: f64 = 3.0;
const MOLECULAR_RING_PLATEAU: f64 = 4.7;
const MOLECULAR_RING_RISE_PC: f64 = 3600.0;
const MOLECULAR_RING_SOFT_MIN_POWER: f64 = 10.0;
/// Radius (pc) near the peak of `molecular_surface_density_radial`, used only for Poisson thinning bounds.
const MOLECULAR_RING_PEAK_APPROX_PC: f64 = 5120.0;

/// Broad two-armed log-spiral modulation of molecular cloud seeding (Colombo et al. 2022:
/// arm-to-inter-arm mass ratio ≈ 1.5). `1 + A cos(2 Δφ)` gives arm-half/inter-arm-half mean ratio
/// `(1 + 2A/π) / (1 − 2A/π) = 1.49` at `A = 0.31`, with exact unit ring mean.
const MOLECULAR_ARM_AMPLITUDE: f64 = 0.31;
const MOLECULAR_ARM_START_PC: f64 = 3500.0;
const MOLECULAR_ARM_FULL_LOW_PC: f64 = 5000.0;
const MOLECULAR_ARM_FULL_HIGH_PC: f64 = 12_000.0;
const MOLECULAR_ARM_END_PC: f64 = 18_500.0;

/// Continuous broken power-law mass distribution `dN/dM`:
/// - Below `MASS_TURNOVER_SOLAR`: flattened low-mass tail (`γ_low = −0.7`) down to **Bok globule**
///   masses (`0.5 M☉`, diameter ~0.3 pc).
/// - Above `MASS_TURNOVER_SOLAR`: Rice et al. 2016 slopes (`−1.6` inner truncated at `10⁷ M☉`,
///   `−2.2` outer truncated at `1.5 × 10⁶ M☉`).
const MASS_MIN_SOLAR: f64 = 0.5;
const MASS_TURNOVER_SOLAR: f64 = 10_000.0;
const MASS_LOW_SLOPE: f64 = -0.7;
const MASS_INNER_SLOPE: f64 = -1.6;
const MASS_INNER_MAX_SOLAR: f64 = 1.0e7;
const MASS_OUTER_SLOPE: f64 = -2.2;
const MASS_OUTER_MAX_SOLAR: f64 = 1.5e6;

/// Size–mass relation `M = 36.7 R^2.2` (Miville-Deschênes, Murray & Lee 2017), with modest
/// zero-mean lognormal radius scatter clamped to `±0.30` so every cloud radius stays under one tile.
const SIZE_MASS_NORM: f64 = 36.7;
const SIZE_MASS_EXPONENT: f64 = 2.2;
const RADIUS_LOG_SCATTER: f64 = 0.10;
const RADIUS_LOG_SCATTER_CLAMP: f64 = 0.30;

/// Vertical dispersion of cloud centres (pc), flaring smoothly from the inner disc through `R₀`
/// (measured gas FWHM ~120 pc including finite cloud radii) to the outer disc (~180 pc).
const CENTER_SIGMA_Z_BASE_PC: f64 = 24.0;
const CENTER_SIGMA_Z_FLARE_PC: f64 = 18.0;
const CENTER_SIGMA_Z_CAP_RADIUS_PC: f64 = 15_000.0;
const CENTER_SIGMA_Z_MAX_SIGMAS: f64 = 5.0;

/// Hydrogen nuclei in `1 M☉` divided by `1 pc³` (units: `cm⁻³ pc³` per `M☉`).
const HYDROGEN_CM3_PC3_PER_SOLAR_MASS: f64 = HYDROGEN_CM2_PER_SOLAR_MASS_PC2 / PC_CM;

/// Height (pc) of the warped gas mid-plane at galactocentric `(x, y)`.
///
/// Flat (`0.0`) until #41 implements the Levine, Blitz & Heiles 2006 **gas warp** and mid-plane
/// ripples. Gas must never share the Chen 2019 **stellar warp** in [`morphology`].
pub(super) fn gas_midplane_z(_x: f64, _y: f64) -> f64 {
    0.0
}

/// Smooth C^∞ ramp from 0 at `t ≤ 0` to 1 at `t ≥ 1`.
fn smooth_ramp(t: f64) -> f64 {
    if t <= 0.0 {
        return 0.0;
    }
    if t >= 1.0 {
        return 1.0;
    }
    let (rise, fall) = (exp(-1.0 / t), exp(-1.0 / (1.0 - t)));
    rise / (rise + fall)
}

/// Axisymmetric molecular hydrogen surface density (M☉ pc⁻², hydrogen only) used solely as the
/// cloud seeding rate (ADR 0001).
fn molecular_surface_density_radial(radius: f64) -> f64 {
    if radius >= CLOUD_DISC_RADIUS_PC {
        return 0.0;
    }
    let outer = MOLECULAR_EXP_NORM * exp(-radius / MOLECULAR_SCALE_LENGTH_PC);
    let x = radius / MOLECULAR_RING_RISE_PC;
    let x2 = x * x;
    let inner = MOLECULAR_INNER_BASE + (MOLECULAR_RING_PLATEAU - MOLECULAR_INNER_BASE) * (1.0 - exp(-x2 * x2));
    soft_min_with_power(inner, outer, MOLECULAR_RING_SOFT_MIN_POWER)
}

/// Broad two-armed log-spiral contrast for molecular cloud seeding, with exact unit ring mean.
fn molecular_arm_contrast(radius: f64, azimuth: f64) -> f64 {
    if radius <= MOLECULAR_ARM_START_PC || radius >= MOLECULAR_ARM_END_PC {
        return 1.0;
    }
    let mut strength = MOLECULAR_ARM_AMPLITUDE
        * smooth_ramp((radius - MOLECULAR_ARM_START_PC) / (MOLECULAR_ARM_FULL_LOW_PC - MOLECULAR_ARM_START_PC));
    strength *= smooth_ramp((MOLECULAR_ARM_END_PC - radius) / (MOLECULAR_ARM_END_PC - MOLECULAR_ARM_FULL_HIGH_PC));
    let phase = morphology::stellar_arm_phase(radius);
    1.0 + strength * cos(2.0 * (azimuth - phase))
}

/// Parameters of one broken power-law mass distribution on `[MASS_MIN_SOLAR, m_max]`.
#[derive(Clone, Copy)]
struct MassLaw {
    high_slope: f64,
    m_max: f64,
    low_weight: f64,
    total_weight: f64,
    mean_mass: f64,
}

impl MassLaw {
    fn new(high_slope: f64, m_max: f64) -> MassLaw {
        let low_weight = power_integral(MASS_MIN_SOLAR, MASS_TURNOVER_SOLAR, MASS_LOW_SLOPE);
        let high_weight = power_integral(MASS_TURNOVER_SOLAR, m_max, high_slope);
        let low_mass = power_integral(MASS_MIN_SOLAR, MASS_TURNOVER_SOLAR, MASS_LOW_SLOPE + 1.0) * MASS_TURNOVER_SOLAR;
        let high_mass = power_integral(MASS_TURNOVER_SOLAR, m_max, high_slope + 1.0) * MASS_TURNOVER_SOLAR;
        let total_weight = low_weight + high_weight;
        MassLaw {
            high_slope,
            m_max,
            low_weight,
            total_weight,
            mean_mass: (low_mass + high_mass) / total_weight,
        }
    }

    fn sample(&self, u01: f64) -> f64 {
        let u = u01 * self.total_weight;
        if u < self.low_weight {
            let p = MASS_LOW_SLOPE + 1.0;
            let a = pow(MASS_MIN_SOLAR / MASS_TURNOVER_SOLAR, p);
            let b = a + u * p / MASS_TURNOVER_SOLAR;
            (MASS_TURNOVER_SOLAR * pow(b.max(0.0), 1.0 / p)).clamp(MASS_MIN_SOLAR, MASS_TURNOVER_SOLAR)
        } else {
            let u2 = u - self.low_weight;
            let p = self.high_slope + 1.0;
            let b = 1.0 + u2 * p / MASS_TURNOVER_SOLAR;
            (MASS_TURNOVER_SOLAR * pow(b.max(0.0), 1.0 / p)).clamp(MASS_TURNOVER_SOLAR, self.m_max)
        }
    }
}

/// `∫_a^b (M / M_turn)^g dM` for `g ≠ −1`.
fn power_integral(a: f64, b: f64, g: f64) -> f64 {
    let p = g + 1.0;
    MASS_TURNOVER_SOLAR / p * (pow(b / MASS_TURNOVER_SOLAR, p) - pow(a / MASS_TURNOVER_SOLAR, p))
}

fn cloud_center_sigma_z(radius: f64) -> f64 {
    let r = radius.min(CENTER_SIGMA_Z_CAP_RADIUS_PC) / SOLAR_RADIUS_PC;
    CENTER_SIGMA_Z_BASE_PC + CENTER_SIGMA_Z_FLARE_PC * r * r
}

/// Internal representation of one seeded molecular cloud.
///
/// Density profile: `ρ(r) = central_n_h · (1 − r²/R²)²` for `r < R`, `0` for `r ≥ R`, where
/// `∫ ρ dV = (32/105) π R³ central_n_h = total_h_vol`.
#[derive(Clone, Copy, Debug)]
pub(super) struct CloudRecord {
    pub id: CloudId,
    pub center_pc: [f64; 3],
    pub radius_pc: f64,
    pub inv_r2: f64,
    pub mass_solar: f64,
    /// Central hydrogen nuclei density (cm⁻³).
    pub central_n_h: f64,
    /// Volume integral `∫ n_H dV` (cm⁻³ pc³).
    pub total_h_vol: f64,
    /// Dust per H relative to fully depleted gas at R₀ (already includes radial metallicity scale).
    pub dust_per_h: f64,
}

impl CloudRecord {
    pub fn summary(&self) -> Cloud {
        Cloud {
            id: self.id,
            center_pc: self.center_pc,
            radius_pc: self.radius_pc,
            mass_solar: self.mass_solar,
        }
    }

    /// Local molecular hydrogen density (cm⁻³) at `p`, or `0.0` outside the cloud.
    #[inline]
    pub fn density_at(&self, p: [f64; 3]) -> f64 {
        let dx = p[0] - self.center_pc[0];
        let dy = p[1] - self.center_pc[1];
        let dz = p[2] - self.center_pc[2];
        let u2 = (dx * dx + dy * dy + dz * dz) * self.inv_r2;
        if u2 >= 1.0 {
            return 0.0;
        }
        let w = 1.0 - u2;
        self.central_n_h * w * w
    }

    /// Exact closed-form chord integral `∫ n_H ds` (cm⁻³ pc) along the line segment
    /// `from + s * dir` for `s ∈ [0, length]` (`dir` unit length).
    #[inline]
    pub fn chord_integral(&self, from: [f64; 3], dir: [f64; 3], length: f64) -> f64 {
        let ocx = self.center_pc[0] - from[0];
        let ocy = self.center_pc[1] - from[1];
        let ocz = self.center_pc[2] - from[2];
        let s_mid = ocx * dir[0] + ocy * dir[1] + ocz * dir[2];
        if s_mid + self.radius_pc <= 0.0 || s_mid - self.radius_pc >= length {
            return 0.0;
        }
        // Perpendicular offset computed from closest point to avoid cancellation on long rays.
        let px = from[0] + s_mid * dir[0] - self.center_pc[0];
        let py = from[1] + s_mid * dir[1] - self.center_pc[1];
        let pz = from[2] + s_mid * dir[2] - self.center_pc[2];
        let b2 = px * px + py * py + pz * pz;
        let r2 = self.radius_pc * self.radius_pc;
        if b2 >= r2 {
            return 0.0;
        }
        let half_chord = sqrt(r2 - b2);
        let q_lo = (-s_mid).max(-half_chord);
        let q_hi = (length - s_mid).min(half_chord);
        if q_lo >= q_hi {
            return 0.0;
        }
        let a = 1.0 - b2 * self.inv_r2;
        self.central_n_h * (chord_antideriv(q_hi, a, self.inv_r2) - chord_antideriv(q_lo, a, self.inv_r2))
    }

    /// Volume integral `∫ n_H dV` (cm⁻³ pc³) over the axis-aligned box `[x0, x1] × [y0, y1] × [z0, z1]`.
    ///
    /// Exact `O(1)` total mass when the cloud is fully contained; analytic `z`-antiderivative plus
    /// exact-breakpoint adaptive 8-point Gauss–Legendre in `x` and `y` when partially overlapping.
    pub fn box_integral(&self, x0: f64, x1: f64, y0: f64, y1: f64, z0: f64, z1: f64) -> f64 {
        let r = self.radius_pc;
        let ax = (x0 - self.center_pc[0]).max(-r);
        let bx = (x1 - self.center_pc[0]).min(r);
        let ay = (y0 - self.center_pc[1]).max(-r);
        let by = (y1 - self.center_pc[1]).min(r);
        let az = (z0 - self.center_pc[2]).max(-r);
        let bz = (z1 - self.center_pc[2]).min(r);
        if ax >= bx || ay >= by || az >= bz {
            return 0.0;
        }
        if ax <= -r && bx >= r && ay <= -r && by >= r && az <= -r && bz >= r {
            return self.total_h_vol;
        }

        let r2 = r * r;
        let inv_r2 = self.inv_r2;
        let eps = 1e-15 * r;

        let mut xbreaks = [0.0_f64; 18];
        let mut nx = 2usize;
        xbreaks[0] = ax;
        xbreaks[1] = bx;
        let mut push_x = |v: f64| {
            if v > ax + eps && v < bx - eps {
                xbreaks[nx] = v;
                nx += 1;
            }
        };
        for v in [ay, by, az, bz] {
            let rem = r2 - v * v;
            if rem > 0.0 {
                let xk = sqrt(rem);
                push_x(-xk);
                push_x(xk);
            }
        }
        for y in [ay, by] {
            for z in [az, bz] {
                let rem = r2 - y * y - z * z;
                if rem > 0.0 {
                    let xk = sqrt(rem);
                    push_x(-xk);
                    push_x(xk);
                }
            }
        }
        xbreaks[..nx].sort_by(f64::total_cmp);

        let sphere_scale = (8.0 / 15.0) * inv_r2 * inv_r2;

        let y_int = |dx: f64| -> f64 {
            let rem_x = r2 - dx * dx;
            if rem_x <= 0.0 {
                return 0.0;
            }
            let c = sqrt(rem_x);
            let a0 = rem_x * inv_r2;
            let ylo = ay.max(-c);
            let yhi = by.min(c);
            if ylo >= yhi {
                return 0.0;
            }
            let mut ybreaks = [0.0_f64; 6];
            let mut ny = 2usize;
            ybreaks[0] = ylo;
            ybreaks[1] = yhi;
            for z in [az, bz] {
                let rem_z = rem_x - z * z;
                if rem_z > 0.0 {
                    let yk = sqrt(rem_z);
                    if -yk > ylo + eps && -yk < yhi - eps {
                        ybreaks[ny] = -yk;
                        ny += 1;
                    }
                    if yk > ylo + eps && yk < yhi - eps {
                        ybreaks[ny] = yk;
                        ny += 1;
                    }
                }
            }
            ybreaks[..ny].sort_by(f64::total_cmp);

            let mut total_y = 0.0;
            for pair in ybreaks[..ny].windows(2) {
                let (ya, yb) = (pair[0], pair[1]);
                if yb <= ya + eps {
                    continue;
                }
                let ym = 0.5 * (ya + yb);
                let s_max = sqrt((rem_x - ym * ym).max(0.0));
                if az >= s_max || bz <= -s_max {
                    continue;
                }
                let hi = if bz < s_max {
                    int_const_z(yb, bz, a0, inv_r2) - int_const_z(ya, bz, a0, inv_r2)
                } else {
                    sphere_scale * (int_cos6(yb, c) - int_cos6(ya, c))
                };
                let lo = if az > -s_max {
                    int_const_z(yb, az, a0, inv_r2) - int_const_z(ya, az, a0, inv_r2)
                } else {
                    -sphere_scale * (int_cos6(yb, c) - int_cos6(ya, c))
                };
                total_y += hi - lo;
            }
            total_y
        };

        let mut total_x = 0.0;
        for pair in xbreaks[..nx].windows(2) {
            let (xa, xb) = (pair[0], pair[1]);
            if xb - xa <= eps {
                continue;
            }
            total_x += integrate_gl8(&y_int, xa, xb, 1e-11);
        }
        self.central_n_h * total_x
    }
}

/// Exact antiderivative `∫ (c² − y²)^(5/2) dy`.
#[inline]
fn int_cos6(y: f64, c: f64) -> f64 {
    let s = (y / c).clamp(-1.0, 1.0);
    let t2 = (1.0 - s * s).max(0.0);
    let t = sqrt(t2);
    let h = (5.0 / 16.0) * asin(s) + s * t * (5.0 / 16.0 + t2 * (5.0 / 24.0 + t2 * (1.0 / 6.0)));
    let c2 = c * c;
    c2 * c2 * c2 * h
}

/// Exact antiderivative `∫ chord_antideriv(z, a0 − y²/R², 1/R²) dy` for constant `z`.
#[inline]
fn int_const_z(y: f64, z: f64, a0: f64, inv_r2: f64) -> f64 {
    let u2 = z * z * inv_r2;
    let c0 = a0 * a0 - (2.0 / 3.0) * a0 * u2 + 0.2 * u2 * u2;
    let c2 = (-2.0 * a0 + (2.0 / 3.0) * u2) * inv_r2;
    let c4 = inv_r2 * inv_r2;
    let y2 = y * y;
    z * y * (c0 + y2 * (c2 / 3.0 + y2 * (c4 * 0.2)))
}

fn gl8_1d(f: &impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let mid = 0.5 * (a + b);
    let half = 0.5 * (b - a);
    let mut sum = 0.0;
    for (u, w) in GAUSS_LEGENDRE_8 {
        sum += w * f(mid + half * u);
    }
    half * sum
}

fn integrate_gl8(f: &impl Fn(f64) -> f64, a: f64, b: f64, tol: f64) -> f64 {
    let whole = gl8_1d(f, a, b);
    let abs_floor = (tol * whole.abs()).max(1e-300);
    adaptive_gl8(f, a, b, whole, tol, abs_floor, 0)
}

fn adaptive_gl8(f: &impl Fn(f64) -> f64, a: f64, b: f64, whole: f64, tol: f64, abs_floor: f64, depth: u32) -> f64 {
    let mid = 0.5 * (a + b);
    let left = gl8_1d(f, a, mid);
    let right = gl8_1d(f, mid, b);
    let halves = left + right;
    if depth >= 8 || (halves - whole).abs() <= (tol * halves.abs()).max(abs_floor) {
        return halves;
    }
    adaptive_gl8(f, a, mid, left, tol, 0.5 * abs_floor, depth + 1)
        + adaptive_gl8(f, mid, b, right, tol, 0.5 * abs_floor, depth + 1)
}

/// Antiderivative `∫ (a − q²/R²)² dq = q (a² − (2/3) a q²/R² + (1/5) q⁴/R⁴)`.
#[inline]
pub(super) fn chord_antideriv(q: f64, a: f64, inv_r2: f64) -> f64 {
    let u2 = q * q * inv_r2;
    q * (a * a - (2.0 / 3.0) * a * u2 + 0.2 * u2 * u2)
}

#[derive(Clone, Copy, Debug, Default)]
struct TileRange {
    start: u32,
    len: u32,
    max_radius: f32,
    min_z: f32,
    max_z: f32,
}

/// Dense spatial index over all seeded molecular clouds for one galaxy seed.
#[derive(Debug)]
pub(super) struct CloudIndex {
    clouds: Vec<CloudRecord>,
    tiles: Vec<TileRange>,
    global_max_radius: f64,
    global_min_z: f64,
    global_max_z: f64,
}

impl CloudIndex {
    pub fn build(seed: u64) -> CloudIndex {
        let inner_law = MassLaw::new(MASS_INNER_SLOPE, MASS_INNER_MAX_SOLAR);
        let outer_law = MassLaw::new(MASS_OUTER_SLOPE, MASS_OUTER_MAX_SOLAR);
        let min_mean_mass = inner_law.mean_mass.min(outer_law.mean_mass);

        let mut clouds = Vec::with_capacity(32_000);
        let mut tiles = vec![TileRange::default(); GRID_SIDE * GRID_SIDE];
        let mut global_max_radius = 0.0_f64;
        let mut global_min_z = f64::INFINITY;
        let mut global_max_z = f64::NEG_INFINITY;

        for tx in -GRID_HALF_TILES..GRID_HALF_TILES {
            let x0 = tx as f64 * CLOUD_TILE_PC;
            for ty in -GRID_HALF_TILES..GRID_HALF_TILES {
                let y0 = ty as f64 * CLOUD_TILE_PC;
                let r_min = hypot(min_abs(x0, x0 + CLOUD_TILE_PC), min_abs(y0, y0 + CLOUD_TILE_PC));
                if r_min >= CLOUD_DISC_RADIUS_PC {
                    continue;
                }
                let r_max = hypot(x0.abs().max((x0 + CLOUD_TILE_PC).abs()), y0.abs().max((y0 + CLOUD_TILE_PC).abs()));

                let r_peak = MOLECULAR_RING_PEAK_APPROX_PC.clamp(r_min, r_max);
                let sigma_max = molecular_surface_density_radial(r_min)
                    .max(molecular_surface_density_radial(r_max))
                    .max(molecular_surface_density_radial(r_peak));
                if sigma_max <= 0.0 {
                    continue;
                }
                let arm_max = if r_max <= MOLECULAR_ARM_START_PC || r_min >= MOLECULAR_ARM_END_PC {
                    1.0
                } else {
                    1.0 + MOLECULAR_ARM_AMPLITUDE
                };
                let mean_mass_min = if r_max < SOLAR_RADIUS_PC {
                    inner_law.mean_mass
                } else if r_min >= SOLAR_RADIUS_PC {
                    outer_law.mean_mass
                } else {
                    min_mean_mass
                };
                let bound = 1.02 * sigma_max * arm_max / mean_mass_min;

                let mut rng = Rng::keyed(seed, b"molecular clouds", &[tx as i64, ty as i64]);
                let candidates = rng.poisson(bound * CLOUD_TILE_PC * CLOUD_TILE_PC);
                let start = clouds.len() as u32;
                let mut tile_max_radius = 0.0_f64;
                let mut tile_min_z = f64::INFINITY;
                let mut tile_max_z = f64::NEG_INFINITY;

                for index in 0..candidates {
                    let x = x0 + rng.random() * CLOUD_TILE_PC;
                    let y = y0 + rng.random() * CLOUD_TILE_PC;
                    let radius = hypot(x, y);
                    let law = if radius < SOLAR_RADIUS_PC { &inner_law } else { &outer_law };
                    let rate = molecular_surface_density_radial(radius)
                        * molecular_arm_contrast(radius, atan2(y, x))
                        / law.mean_mass;
                    debug_assert!(rate <= bound, "thinning bound exceeded at ({x}, {y}): {rate} > {bound}");
                    if rng.random() * bound >= rate {
                        continue;
                    }

                    let mass_solar = law.sample(rng.random());
                    let scatter = rng
                        .gauss(0.0, RADIUS_LOG_SCATTER)
                        .clamp(-RADIUS_LOG_SCATTER_CLAMP, RADIUS_LOG_SCATTER_CLAMP);
                    let radius_pc = pow(mass_solar / SIZE_MASS_NORM, 1.0 / SIZE_MASS_EXPONENT) * exp(scatter);
                    let sigma_z = cloud_center_sigma_z(radius);
                    let dz = rng
                        .gauss(0.0, sigma_z)
                        .clamp(-CENTER_SIGMA_Z_MAX_SIGMAS * sigma_z, CENTER_SIGMA_Z_MAX_SIGMAS * sigma_z);
                    let z = gas_midplane_z(x, y) + dz;

                    let total_h_vol = mass_solar * HYDROGEN_CM3_PC3_PER_SOLAR_MASS;
                    let r3 = radius_pc * radius_pc * radius_pc;
                    let central_n_h = total_h_vol * (105.0 / (32.0 * PI * r3));
                    let dust_per_h = DUST_PER_HYDROGEN[Phase::Molecular as usize] * dust_metallicity_scale(radius);

                    tile_max_radius = tile_max_radius.max(radius_pc);
                    tile_min_z = tile_min_z.min(z - radius_pc);
                    tile_max_z = tile_max_z.max(z + radius_pc);

                    clouds.push(CloudRecord {
                        id: CloudId::Seeded { tile: [tx, ty], index: index as u32 },
                        center_pc: [x, y, z],
                        radius_pc,
                        inv_r2: 1.0 / (radius_pc * radius_pc),
                        mass_solar,
                        central_n_h,
                        total_h_vol,
                        dust_per_h,
                    });
                }

                let len = clouds.len() as u32 - start;
                if len > 0 {
                    global_max_radius = global_max_radius.max(tile_max_radius);
                    global_min_z = global_min_z.min(tile_min_z);
                    global_max_z = global_max_z.max(tile_max_z);
                    tiles[tile_slot(tx, ty)] = TileRange {
                        start,
                        len,
                        max_radius: tile_max_radius as f32,
                        min_z: tile_min_z as f32,
                        max_z: tile_max_z as f32,
                    };
                }
            }
        }

        CloudIndex {
            clouds,
            tiles,
            global_max_radius,
            global_min_z,
            global_max_z,
        }
    }

    /// Look up one cloud by its [`CloudId`].
    pub fn cloud(&self, id: CloudId) -> Option<Cloud> {
        match id {
            CloudId::Seeded { tile: [tx, ty], index } => {
                if !in_grid(tx, ty) {
                    return None;
                }
                let range = self.tiles[tile_slot(tx, ty)];
                let slice = &self.clouds[range.start as usize..(range.start + range.len) as usize];
                slice
                    .binary_search_by_key(&index, |c| match c.id {
                        CloudId::Seeded { index, .. } => index,
                    })
                    .ok()
                    .map(|pos| slice[pos].summary())
            }
        }
    }

    /// Every seeded molecular cloud in canonical `(tile_x, tile_y, index)` order.
    pub fn clouds(&self) -> impl Iterator<Item = Cloud> + '_ {
        self.clouds.iter().map(CloudRecord::summary)
    }

    /// Molecular hydrogen density (cm⁻³), dust equivalent (depleted H cm⁻³ at R₀), and containing
    /// cloud identity at a point. When clouds overlap, reports the cloud with the highest local
    /// density at `p`, breaking ties by smallest [`CloudId`].
    pub fn point(&self, p: [f64; 3]) -> (f64, f64, Option<CloudId>) {
        if self.clouds.is_empty() || p[2] < self.global_min_z || p[2] > self.global_max_z {
            return (0.0, 0.0, None);
        }
        let margin = self.global_max_radius;
        let (tx_lo, tx_hi) = tile_range(p[0] - margin, p[0] + margin);
        let (ty_lo, ty_hi) = tile_range(p[1] - margin, p[1] + margin);
        if tx_lo > tx_hi || ty_lo > ty_hi {
            return (0.0, 0.0, None);
        }

        let (mut gas, mut dust) = (0.0, 0.0);
        let mut best: Option<(f64, CloudId)> = None;

        for tx in tx_lo..=tx_hi {
            let x0 = tx as f64 * CLOUD_TILE_PC;
            let dx_tile = point_interval_distance(p[0], x0, x0 + CLOUD_TILE_PC);
            for ty in ty_lo..=ty_hi {
                let tile = self.tiles[tile_slot(tx, ty)];
                if tile.len == 0 || p[2] < tile.min_z as f64 || p[2] > tile.max_z as f64 {
                    continue;
                }
                let y0 = ty as f64 * CLOUD_TILE_PC;
                let dy_tile = point_interval_distance(p[1], y0, y0 + CLOUD_TILE_PC);
                let r_tile = tile.max_radius as f64;
                if dx_tile * dx_tile + dy_tile * dy_tile > r_tile * r_tile {
                    continue;
                }
                let slice = &self.clouds[tile.start as usize..(tile.start + tile.len) as usize];
                for c in slice {
                    let n_h = c.density_at(p);
                    if n_h > 0.0 {
                        gas += n_h;
                        dust += n_h * c.dust_per_h;
                        let better = match best {
                            None => true,
                            Some((best_n, best_id)) => n_h > best_n || (n_h == best_n && c.id < best_id),
                        };
                        if better {
                            best = Some((n_h, c.id));
                        }
                    }
                }
            }
        }
        (gas, dust, best.map(|(_, id)| id))
    }

    /// Molecular hydrogen and dust-equivalent line integral (cm⁻³ pc) along `from → to`, summed in
    /// canonical `(tile_x, tile_y, index)` order.
    pub fn column(&self, from: [f64; 3], to: [f64; 3], length: f64) -> (f64, f64) {
        if self.clouds.is_empty() || length <= 0.0 {
            return (0.0, 0.0);
        }
        let z_min = from[2].min(to[2]);
        let z_max = from[2].max(to[2]);
        if z_min > self.global_max_z || z_max < self.global_min_z {
            return (0.0, 0.0);
        }

        let (x0, y0, z0) = (from[0], from[1], from[2]);
        let (dx, dy, dz) = (to[0] - x0, to[1] - y0, to[2] - z0);
        let dir = [dx / length, dy / length, dz / length];
        let margin = self.global_max_radius;

        let (tx_lo, tx_hi) = tile_range(x0.min(to[0]) - margin, x0.max(to[0]) + margin);
        if tx_lo > tx_hi {
            return (0.0, 0.0);
        }

        let (mut gas, mut dust) = (0.0, 0.0);

        for tx in tx_lo..=tx_hi {
            let col_x0 = tx as f64 * CLOUD_TILE_PC;
            let col_x1 = col_x0 + CLOUD_TILE_PC;
            let Some((t_col_lo, t_col_hi)) = slab_interval(x0, dx, col_x0 - margin, col_x1 + margin, 0.0, 1.0) else {
                continue;
            };
            let ya = y0 + t_col_lo * dy;
            let yb = y0 + t_col_hi * dy;
            let (ty_lo, ty_hi) = tile_range(ya.min(yb) - margin, ya.max(yb) + margin);
            if ty_lo > ty_hi {
                continue;
            }
            for ty in ty_lo..=ty_hi {
                let tile = self.tiles[tile_slot(tx, ty)];
                if tile.len == 0 {
                    continue;
                }
                let r_tile = tile.max_radius as f64;
                let Some((t0, t1)) = slab_interval(x0, dx, col_x0 - r_tile, col_x1 + r_tile, t_col_lo, t_col_hi) else {
                    continue;
                };
                let row_y0 = ty as f64 * CLOUD_TILE_PC;
                let row_y1 = row_y0 + CLOUD_TILE_PC;
                let Some((t0, t1)) = slab_interval(y0, dy, row_y0 - r_tile, row_y1 + r_tile, t0, t1) else {
                    continue;
                };
                let za = z0 + t0 * dz;
                let zb = z0 + t1 * dz;
                if za.min(zb) > tile.max_z as f64 || za.max(zb) < tile.min_z as f64 {
                    continue;
                }
                let slice = &self.clouds[tile.start as usize..(tile.start + tile.len) as usize];
                for c in slice {
                    let h = c.chord_integral(from, dir, length);
                    if h > 0.0 {
                        gas += h;
                        dust += h * c.dust_per_h;
                    }
                }
            }
        }
        (gas, dust)
    }

    /// Mean molecular hydrogen density (cm⁻³) and dust equivalent (depleted H cm⁻³ at R₀) over the
    /// axis-aligned cube of side `scale_pc` centred on `centre_pc`, summed in canonical
    /// `(tile_x, tile_y, index)` order.
    pub fn cube_mean(&self, centre_pc: [f64; 3], scale_pc: f64) -> (f64, f64) {
        if self.clouds.is_empty() || scale_pc <= 0.0 {
            return (0.0, 0.0);
        }
        let half = 0.5 * scale_pc;
        let (x0, x1) = (centre_pc[0] - half, centre_pc[0] + half);
        let (y0, y1) = (centre_pc[1] - half, centre_pc[1] + half);
        let (z0, z1) = (centre_pc[2] - half, centre_pc[2] + half);
        if z1 <= self.global_min_z || z0 >= self.global_max_z {
            return (0.0, 0.0);
        }

        let margin = self.global_max_radius;
        let (tx_lo, tx_hi) = tile_range(x0 - margin, x1 + margin);
        let (ty_lo, ty_hi) = tile_range(y0 - margin, y1 + margin);
        if tx_lo > tx_hi || ty_lo > ty_hi {
            return (0.0, 0.0);
        }

        let (mut gas_vol, mut dust_vol) = (0.0, 0.0);
        for tx in tx_lo..=tx_hi {
            let col_x0 = tx as f64 * CLOUD_TILE_PC;
            let col_x1 = col_x0 + CLOUD_TILE_PC;
            for ty in ty_lo..=ty_hi {
                let tile = self.tiles[tile_slot(tx, ty)];
                if tile.len == 0 || z1 <= tile.min_z as f64 || z0 >= tile.max_z as f64 {
                    continue;
                }
                let r_tile = tile.max_radius as f64;
                if x1 <= col_x0 - r_tile || x0 >= col_x1 + r_tile {
                    continue;
                }
                let row_y0 = ty as f64 * CLOUD_TILE_PC;
                let row_y1 = row_y0 + CLOUD_TILE_PC;
                if y1 <= row_y0 - r_tile || y0 >= row_y1 + r_tile {
                    continue;
                }
                let slice = &self.clouds[tile.start as usize..(tile.start + tile.len) as usize];
                for c in slice {
                    let r = c.radius_pc;
                    if x1 <= c.center_pc[0] - r
                        || x0 >= c.center_pc[0] + r
                        || y1 <= c.center_pc[1] - r
                        || y0 >= c.center_pc[1] + r
                        || z1 <= c.center_pc[2] - r
                        || z0 >= c.center_pc[2] + r
                    {
                        continue;
                    }
                    let vol = c.box_integral(x0, x1, y0, y1, z0, z1);
                    if vol > 0.0 {
                        gas_vol += vol;
                        dust_vol += vol * c.dust_per_h;
                    }
                }
            }
        }
        let inv_vol = 1.0 / (scale_pc * scale_pc * scale_pc);
        (gas_vol * inv_vol, dust_vol * inv_vol)
    }
}

#[inline]
fn in_grid(tx: i32, ty: i32) -> bool {
    (-GRID_HALF_TILES..GRID_HALF_TILES).contains(&tx) && (-GRID_HALF_TILES..GRID_HALF_TILES).contains(&ty)
}

#[inline]
fn tile_slot(tx: i32, ty: i32) -> usize {
    ((tx + GRID_HALF_TILES) as usize) * GRID_SIDE + (ty + GRID_HALF_TILES) as usize
}

#[inline]
fn tile_range(lo: f64, hi: f64) -> (i32, i32) {
    let t_lo = (floor(lo / CLOUD_TILE_PC) as i32).max(-GRID_HALF_TILES);
    let t_hi = (floor(hi / CLOUD_TILE_PC) as i32).min(GRID_HALF_TILES - 1);
    (t_lo, t_hi)
}

#[inline]
fn point_interval_distance(x: f64, lo: f64, hi: f64) -> f64 {
    if x < lo {
        lo - x
    } else if x > hi {
        x - hi
    } else {
        0.0
    }
}

/// Intersect `t ∈ [t_lo, t_hi]` with the slab `p0 + t * dp ∈ [lo, hi]`.
#[inline]
fn slab_interval(p0: f64, dp: f64, lo: f64, hi: f64, t_lo: f64, t_hi: f64) -> Option<(f64, f64)> {
    if dp == 0.0 {
        return if p0 >= lo && p0 <= hi { Some((t_lo, t_hi)) } else { None };
    }
    let inv = 1.0 / dp;
    let a = (lo - p0) * inv;
    let b = (hi - p0) * inv;
    let lo_t = a.min(b).max(t_lo);
    let hi_t = a.max(b).min(t_hi);
    if lo_t <= hi_t { Some((lo_t, hi_t)) } else { None }
}
