//! **H II regions** in the medium: each region's ionised bubble and the halo of warm ionised gas
//! its leaking light ionises, as discrete objects with exact point, box and chord integrals so that
//! the medium stays scale consistent (ADR 0004).
//!
//! The regions are those of [`crate::nebulae`]: one per young group younger than 8 Myr, at least
//! 350 M☉, with stars hot enough to ionise, centred on its stars' ionising-photon centroid. Groups are born
//! in the medium's molecular clouds and the regions are downstream of both (ADR 0008). Callers never see tiles or
//! bodies; this module is private to `medium`. Every canonical value uses only basic `f64`
//! arithmetic and `libm` (ADR 0005).

use super::clouds::CloudIndex;
use super::rims::{IonisedRim, Rims};
use super::{DUST_PER_HYDROGEN, Phase, dust_metallicity_scale};
use crate::clusters::{GROUP_TILE_PC, YoungGroup, groups_in_tile};
use crate::nebulae::{can_host_nebula, ionizing_photons, massive_members, parent_cloud_density};
use crate::stellar::StellarGrid;
use gx_core::Rng;
use gx_core::quadrature::GAUSS_LEGENDRE_8;
use gx_core::rng::key;
use gx_core::units::{HYDROGEN_MASS, M_SUN, PC_CM};
use libm::{cbrt, floor, hypot, pow, sqrt};
use std::f64::consts::PI;

/// Opaque canonical identity of an **H II region**: its young group's tile and index.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct HiiRegionId(u64);

impl HiiRegionId {
    const TILE_BITS: u32 = 16;
    const TILE_MASK: u64 = (1 << Self::TILE_BITS) - 1;
    const TILE_BIAS: i64 = 1 << (Self::TILE_BITS - 1);

    fn new(group: [i64; 3]) -> HiiRegionId {
        let (ux, uy) = ((group[0] + Self::TILE_BIAS) as u64, (group[1] + Self::TILE_BIAS) as u64);
        debug_assert!(ux <= Self::TILE_MASK && uy <= Self::TILE_MASK && (0..1 << 32).contains(&group[2]), "group {group:?} out of id range");
        HiiRegionId((ux << 48) | (uy << 32) | group[2] as u64)
    }

    /// The young group's id (tile x, tile y, index in tile), as in [`YoungGroup::id`].
    pub fn group_id(self) -> [i64; 3] {
        let tx = ((self.0 >> 48) & Self::TILE_MASK) as i64 - Self::TILE_BIAS;
        let ty = ((self.0 >> 32) & Self::TILE_MASK) as i64 - Self::TILE_BIAS;
        [tx, ty, (self.0 & 0xffff_ffff) as i64]
    }

    /// Canonical 64-bit representation for logging and serialisation.
    pub fn as_u64(self) -> u64 {
        self.0
    }
}

impl std::fmt::Display for HiiRegionId {
    /// The galaxy map's nebula id, `hii:x:y:index`.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let [x, y, index] = self.group_id();
        write!(f, "hii:{x}:{y}:{index}")
    }
}

/// Public summary of one **H II region** in the medium.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct HiiRegion {
    pub id: HiiRegionId,
    /// The ionising stars' photon centroid (galactocentric pc), the bubble's centre.
    pub centre_pc: [f64; 3],
    /// Outer radius of the bubble (pc): the ionised shell's outer edge.
    pub radius_pc: f64,
    /// Inner radius of the ionised shell (pc); inside it lies the stars' cavity.
    pub shell_inner_radius_pc: f64,
    /// Age of the young group (Myr).
    pub age_myr: f64,
    /// Hydrogen-ionising photons per second of its stars, Q(H⁰).
    pub ionising_photons_per_s: f64,
    /// Hydrogen density (cm⁻³) of the parent clump the bubble was blown into.
    pub parent_density: f64,
    /// Hydrogen mass (M☉) of the parent clump.
    pub parent_mass_solar: f64,
    /// Radius (pc) at which the turbulent pressure of the parent clump stalls the expansion.
    pub stall_radius_pc: f64,
    /// Peak hydrogen density of the ionised shell (cm⁻³).
    pub shell_density: f64,
    /// Fraction of the ionising photons that leak out of the region (its **leak fraction**).
    pub leak_fraction: f64,
    /// Whether the region is radiation bounded: a neutral wall stops its light, and the wall's
    /// photoevaporating skin is an **ionised rim**. Density-bounded (leaky) regions have ionised
    /// their whole parent clump, so they have no ionisation front and no [S II] rim.
    pub ionised_rim: bool,
    /// Radius (pc) and hydrogen mass (M☉) of the halo of warm ionised gas its leaked light ionises.
    pub halo_radius_pc: f64,
    pub halo_mass_solar: f64,
    /// Effective temperature (K) of the ionising stars, weighted by their ionising photons: the
    /// hardness of the light, which sets how much of the gas is doubly ionised.
    pub ionising_temperature_k: f64,
}

/// Case B recombination coefficient at 10⁴ K (cm³ s⁻¹; Storey & Hummer 1995, as quoted by Kewley et
/// al. 2019 §1.3), the value [`crate::nebulae`] uses.
pub(super) const CASE_B_RECOMBINATION_CM3_S: f64 = 2.6e-13;
/// 1 km/s in pc/Myr.
pub(crate) const KM_S_PC_MYR: f64 = 1.022_712;
/// Sound speed of ionised gas (km/s): c_i = 11.4 km/s (Bertoldi 1989, as adopted by Morgan et al.
/// 2004, A&A 426, 535, eq. 3), i.e. ~10⁴ K gas with singly ionised helium.
pub(super) const IONISED_SOUND_SPEED_KM_S: f64 = 11.4;
/// Thermal sound speed of 15 K molecular gas (μ = 2.33), km/s.
const MOLECULAR_SOUND_SPEED_KM_S: f64 = 0.23;
/// Size–linewidth relation of molecular clouds: σ_v = 0.72 S^0.5 km/s, S in pc (Solomon et al.
/// 1987, ApJ 319, 730).
const LINEWIDTH_NORM_KM_S: f64 = 0.72;
/// Star-formation efficiency of the embedded cluster's parent clump, ε = M★/(M★ + M_gas): 10–30%
/// (Lada & Lada 2003, ARA&A 41, 57, §5), drawn log-uniformly per region.
const STAR_FORMATION_EFFICIENCY: (f64, f64) = (0.10, 0.30);
/// Gas mass per hydrogen mass, the medium's ×1.36.
const GAS_PER_HYDROGEN: f64 = 1.36;
/// Shell thickness over bubble radius, drawn uniformly per region (#37: 0.25–0.4). It is the width
/// of the ring as seen, the shell profile's full width at half maximum.
const SHELL_THICKNESS: (f64, f64) = (0.25, 0.40);
/// The shell profile ((u − u_in)(u_out − u))² is at half its peak where u − u_mid = ±w (u_out − u_in)/2,
/// w = √(1 − 1/√2).
const SHELL_HALF_MAXIMUM_WIDTH: f64 = 0.541_196_100_146_197;
/// Young groups are enumerated out to this radius (pc). The clouds they are born
/// in end at 25 kpc.
const HII_DISC_RADIUS_PC: f64 = 30_000.0;
/// Bertoldi 1989's thickness of an ionised boundary layer as a fraction of the lit surface's
/// radius of curvature: 0.1–0.2, 0.2 as Thompson, Urquhart & White 2004 (A&A 415, 627) and Morgan
/// et al. 2004 adopt.
pub(super) const RIM_THICKNESS_FRACTION: f64 = 0.2;
/// Hydrogen atoms per M☉.
pub(super) const HYDROGEN_PER_SOLAR_MASS: f64 = M_SUN / HYDROGEN_MASS;
pub(super) const PC3_CM3: f64 = PC_CM * PC_CM * PC_CM;

/// Hydrogen density (cm⁻³) of the **ionised rim** on a lit surface: the photoevaporating ionised
/// boundary layer whose recombinations absorb the incident ionising flux Φ (photons cm⁻² s⁻¹),
/// Φ = η α_B n² r_c with η = 0.2 and r_c (pc) the surface's radius of curvature (Bertoldi 1989,
/// ApJ 346, 735; in the form of Thompson et al. 2004 eq. 2 and Lefloch et al. 1997 eq. 6). Pillars
/// and globules use it on their lit faces; a bubble's wall uses it through its shell.
pub fn ionised_rim_density(flux_cm2_s: f64, curvature_pc: f64) -> f64 {
    sqrt(flux_cm2_s / (RIM_THICKNESS_FRACTION * CASE_B_RECOMBINATION_CM3_S * curvature_pc * PC_CM))
}

/// A body of gas whose hydrogen density is a polynomial in u = r² (pc²) on u_lo ≤ u < u_hi around
/// its centre and zero elsewhere: a region's shell or its halo.
#[derive(Clone, Copy, Debug)]
pub(super) struct Body {
    region: u32,
    /// A region's bubble (its shell), rather than the halo of its leaked light.
    bubble: bool,
    centre: [f64; 3],
    u_lo: f64,
    u_hi: f64,
    r_hi: f64,
    /// Density (cm⁻³) = Σ coef[k] u^k.
    coef: [f64; 5],
    /// ∫ n dV (cm⁻³ pc³).
    total: f64,
    /// Interstellar dust per H relative to fully depleted gas at R₀.
    dust_per_h: f64,
}

/// Coefficients of P(t) = Σ c_k (a + t)^k as a polynomial in t.
pub(super) fn shifted(c: [f64; 5], a: f64) -> [f64; 5] {
    const BINOMIAL: [[f64; 5]; 5] =
        [[1.0, 0.0, 0.0, 0.0, 0.0], [1.0, 1.0, 0.0, 0.0, 0.0], [1.0, 2.0, 1.0, 0.0, 0.0], [1.0, 3.0, 3.0, 1.0, 0.0], [1.0, 4.0, 6.0, 4.0, 1.0]];
    let mut out = [0.0; 5];
    for (k, &ck) in c.iter().enumerate() {
        let mut power = 1.0; // a^(k − j), built from j = k down
        for j in (0..=k).rev() {
            out[j] += ck * BINOMIAL[k][j] * power;
            power *= a;
        }
    }
    out
}

/// ∫₀^q Σ d_j s^(2j) ds.
pub(super) fn even_antiderivative(d: [f64; 5], q: f64) -> f64 {
    let q2 = q * q;
    q * (d[0] + q2 * (d[1] / 3.0 + q2 * (d[2] / 5.0 + q2 * (d[3] / 7.0 + q2 * d[4] / 9.0))))
}

/// ∫ Σ d_j s^(2j) ds over [lo, hi] ∩ ({|s| ≥ s_in} ∩ {|s| < s_out}).
fn even_integral(d: [f64; 5], lo: f64, hi: f64, s_in: f64, s_out: f64) -> f64 {
    let mut sum = 0.0;
    for (a, b) in [(-s_out, -s_in), (s_in, s_out)] {
        let (a, b) = (a.max(lo), b.min(hi));
        if b > a {
            sum += even_antiderivative(d, b) - even_antiderivative(d, a);
        }
    }
    sum
}

impl Body {
    fn new(region: u32, bubble: bool, centre: [f64; 3], r_lo: f64, r_hi: f64, coef: [f64; 5], phase: Phase) -> Body {
        let mut body = Body {
            region,
            bubble,
            centre,
            u_lo: r_lo * r_lo,
            u_hi: r_hi * r_hi,
            r_hi,
            coef,
            total: 0.0,
            dust_per_h: DUST_PER_HYDROGEN[phase as usize] * dust_metallicity_scale(hypot(centre[0], centre[1])),
        };
        body.total = 4.0 * PI * radial_moment(r_lo, r_hi, |r| body.poly(r * r) * r * r);
        body
    }

    pub fn bound(&self) -> ([f64; 3], f64) {
        (self.centre, self.r_hi)
    }

    /// Dust-equivalent hydrogen along a line (cm⁻³ pc) and in all (cm⁻³ pc³).
    pub fn dust_chord(&self, from: [f64; 3], dir: [f64; 3], length: f64) -> f64 {
        self.chord(from, dir, length) * self.dust_per_h
    }

    pub fn dust_total(&self) -> f64 {
        self.total * self.dust_per_h
    }

    fn poly(&self, u: f64) -> f64 {
        let c = &self.coef;
        c[0] + u * (c[1] + u * (c[2] + u * (c[3] + u * c[4])))
    }

    fn contains(&self, p: [f64; 3]) -> bool {
        let d = [p[0] - self.centre[0], p[1] - self.centre[1], p[2] - self.centre[2]];
        d[0] * d[0] + d[1] * d[1] + d[2] * d[2] < self.u_hi
    }

    fn density_at(&self, p: [f64; 3]) -> f64 {
        let d = [p[0] - self.centre[0], p[1] - self.centre[1], p[2] - self.centre[2]];
        let u = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
        if u >= self.u_lo && u < self.u_hi { self.poly(u) } else { 0.0 }
    }

    /// Exact ∫ n ds (cm⁻³ pc) along `from + s dir`, s ∈ [0, length], `dir` of unit length.
    fn chord(&self, from: [f64; 3], dir: [f64; 3], length: f64) -> f64 {
        let oc = [self.centre[0] - from[0], self.centre[1] - from[1], self.centre[2] - from[2]];
        let s_mid = oc[0] * dir[0] + oc[1] * dir[1] + oc[2] * dir[2];
        if s_mid + self.r_hi <= 0.0 || s_mid - self.r_hi >= length {
            return 0.0;
        }
        let p = [from[0] + s_mid * dir[0] - self.centre[0], from[1] + s_mid * dir[1] - self.centre[1], from[2] + s_mid * dir[2] - self.centre[2]];
        let b2 = p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
        if b2 >= self.u_hi {
            return 0.0;
        }
        let d = shifted(self.coef, b2);
        even_integral(d, -s_mid, length - s_mid, sqrt((self.u_lo - b2).max(0.0)), sqrt(self.u_hi - b2))
    }

    /// ∫ n dz (cm⁻³ pc) over z ∈ [z0, z1] (relative to the centre) at squared planar offset ρ².
    fn column_z(&self, rho2: f64, z0: f64, z1: f64) -> f64 {
        if rho2 >= self.u_hi {
            return 0.0;
        }
        let d = shifted(self.coef, rho2);
        even_integral(d, z0, z1, sqrt((self.u_lo - rho2).max(0.0)), sqrt(self.u_hi - rho2))
    }

    /// ∫ n dV (cm⁻³ pc³) over an axis-aligned box: exact in z, adaptive Gauss–Legendre in y and
    /// x between every point where the integrand's support or the box changes its form.
    fn box_integral(&self, lo: [f64; 3], hi: [f64; 3]) -> f64 {
        let r = self.r_hi;
        let a = [0, 1, 2].map(|k| (lo[k] - self.centre[k]).max(-r));
        let b = [0, 1, 2].map(|k| (hi[k] - self.centre[k]).min(r));
        if (0..3).any(|k| a[k] >= b[k]) {
            return 0.0;
        }
        if (0..3).all(|k| a[k] <= -r && b[k] >= r) {
            return self.total;
        }
        let radii = [self.u_lo, self.u_hi];
        let planes = |a: f64, b: f64| -> Vec<f64> {
            let mut v = vec![a, b];
            if a < 0.0 && b > 0.0 {
                v.push(0.0);
            }
            v
        };
        let z_planes = planes(a[2], b[2]);
        let y_planes = planes(a[1], b[1]);
        let tolerance = 1e-13 * self.total.abs();
        let column_y = |x: f64| -> f64 {
            let mut breaks = vec![a[1], b[1]];
            for &u in &radii {
                for &z in &z_planes {
                    let rem = u - x * x - z * z;
                    if rem > 0.0 {
                        breaks.extend([-sqrt(rem), sqrt(rem)]);
                    }
                }
            }
            integrate_pieces(&|y: f64| self.column_z(x * x + y * y, a[2], b[2]), a[1], b[1], breaks, tolerance / (b[0] - a[0]))
        };
        let mut breaks = vec![a[0], b[0]];
        for &u in &radii {
            for &y in &y_planes {
                for &z in &z_planes {
                    let rem = u - y * y - z * z;
                    if rem > 0.0 {
                        breaks.extend([-sqrt(rem), sqrt(rem)]);
                    }
                }
            }
        }
        integrate_pieces(&column_y, a[0], b[0], breaks, tolerance)
    }
}

/// ∫ f over [lo, hi] with r² weight already in f, by 8-point Gauss–Legendre on eight panels: exact
/// for the polynomials (degree ≤ 18) the bodies use, to rounding.
pub(super) fn radial_moment(lo: f64, hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    const PANELS: usize = 8;
    let step = (hi - lo) / PANELS as f64;
    (0..PANELS).map(|k| gauss_8(&f, lo + step * k as f64, lo + step * (k + 1) as f64)).sum()
}

fn gauss_8(f: &impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
    half * GAUSS_LEGENDRE_8.iter().map(|&(u, w)| w * f(mid + half * u)).sum::<f64>()
}

/// ∫ f over [lo, hi], split at `breaks` (any order, any outside [lo, hi] ignored), each piece by
/// adaptive Gauss–Legendre to an absolute tolerance shared in proportion to its width.
pub(super) fn integrate_pieces(f: &impl Fn(f64) -> f64, lo: f64, hi: f64, mut breaks: Vec<f64>, tolerance: f64) -> f64 {
    breaks.retain(|&t| t >= lo && t <= hi);
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    let width = hi - lo;
    breaks
        .windows(2)
        .filter(|w| w[1] > w[0])
        .map(|w| {
            let whole = gauss_8(f, w[0], w[1]);
            adaptive_8(f, w[0], w[1], whole, (tolerance * (w[1] - w[0]) / width).max(f64::MIN_POSITIVE), 0)
        })
        .sum()
}

fn adaptive_8(f: &impl Fn(f64) -> f64, a: f64, b: f64, whole: f64, tolerance: f64, depth: u32) -> f64 {
    let mid = 0.5 * (a + b);
    let (left, right) = (gauss_8(f, a, mid), gauss_8(f, mid, b));
    if depth >= 30 || (left + right - whole).abs() <= tolerance {
        return left + right;
    }
    adaptive_8(f, a, mid, left, 0.5 * tolerance, depth + 1) + adaptive_8(f, mid, b, right, 0.5 * tolerance, depth + 1)
}

/// Full width at half maximum (pc) in r of the shell profile on [r_in, r_out].
fn shell_seen_width(r_in: f64, r_out: f64) -> f64 {
    let (a, b) = (r_in * r_in, r_out * r_out);
    let (mid, half) = (0.5 * (a + b), 0.5 * (b - a) * SHELL_HALF_MAXIMUM_WIDTH);
    sqrt(mid + half) - sqrt(mid - half)
}

/// Inner edge (pc) of the shell profile whose seen width is `thickness` × `radius`, by bisection (the
/// width falls as the inner edge rises). A profile reaching the centre is 0.399 R wide, the most it
/// can be; thicker draws keep that.
fn shell_inner_radius(radius: f64, thickness: f64) -> f64 {
    let (mut lo, mut hi) = (0.0, radius);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if shell_seen_width(mid, radius) > thickness * radius { lo = mid } else { hi = mid }
    }
    0.5 * (lo + hi)
}

/// The shell's shape: ((u − u_in)(u_out − u))² normalised to a peak of 1, as coefficients in u.
pub(super) fn shell_shape(r_in: f64, r_out: f64) -> [f64; 5] {
    let (a, b) = (r_in * r_in, r_out * r_out);
    let peak = pow(0.5 * (b - a), 4.0);
    // (u − a)(b − u) = −ab + (a + b) u − u².
    let p = [-a * b, a + b, -1.0];
    [p[0] * p[0], 2.0 * p[0] * p[1], p[1] * p[1] + 2.0 * p[0] * p[2], 2.0 * p[1] * p[2], p[2] * p[2]].map(|c| c / peak)
}

fn scaled(c: [f64; 5], factor: f64) -> [f64; 5] {
    c.map(|v| v * factor)
}

/// Bubble radius (pc) after `age` Myr in a parent clump of Strömgren radius `stromgren` (pc), for
/// ionised and turbulent speeds `c_i`, `c_o` (pc/Myr): the Hosokawa & Inutsuka 2006 expansion
/// R_HI = R_St (1 + (7/4) √(4/3) c_i t / R_St)^{4/7} (Bisbas et al. 2015, MNRAS 453, 1324, eq. 13),
/// joined by a smooth minimum to the radius where the clump's turbulent pressure stalls it,
/// R_stag = R_St (8/3)^{2/3} (c_i/c_o)^{4/3} (their eq. 17, the stagnation radius of the same
/// equation of motion, their eq. 11, with c_o the clump's turbulent and thermal speed).
fn expansion_radius(stromgren: f64, c_i: f64, c_o: f64, age: f64) -> (f64, f64) {
    let front = Front::new(stromgren, c_i, c_o);
    (front.radius_pc(age), front.stall)
}

/// The expansion law of one ionisation front.
#[derive(Clone, Copy, Debug)]
pub(super) struct Front {
    stromgren: f64,
    c_i: f64,
    stall: f64,
}

impl Front {
    fn new(stromgren: f64, c_i: f64, c_o: f64) -> Front {
        Front { stromgren, c_i, stall: stromgren * pow(8.0 / 3.0, 2.0 / 3.0) * pow(c_i / c_o, 4.0 / 3.0) }
    }

    /// Its radius (pc) `age` Myr after the stars lit up.
    pub fn radius_pc(&self, age: f64) -> f64 {
        let expanding = self.stromgren * pow(1.0 + 1.75 * sqrt(4.0 / 3.0) * self.c_i * age / self.stromgren, 4.0 / 7.0);
        // The smooth minimum (a⁻⁴ + b⁻⁴)^(−1/4), which has no kink where turbulence takes over.
        let (low, high) = if expanding < self.stall { (expanding, self.stall) } else { (self.stall, expanding) };
        let ratio = (low / high) * (low / high);
        low / sqrt(sqrt(1.0 + ratio * ratio))
    }

    /// The age (Myr) at which it reaches `radius` pc, [`Front::radius_pc`] solved for its argument: none
    /// before the stars light up, and never at the stall radius.
    fn age_myr(&self, radius: f64) -> f64 {
        if radius >= self.stall {
            return f64::INFINITY;
        }
        let ratio = (radius / self.stall) * (radius / self.stall);
        let expanding = radius / sqrt(sqrt(1.0 - ratio * ratio));
        let growth = pow(expanding / self.stromgren, 7.0 / 4.0) - 1.0;
        (growth * self.stromgren / (1.75 * sqrt(4.0 / 3.0) * self.c_i)).max(0.0)
    }
}

impl HiiRegion {
    /// Radius (pc) of the ionisation front `age` Myr after the stars lit up: the expansion law that
    /// gives [`HiiRegion::radius_pc`] at the region's own age.
    pub fn front_radius_pc(&self, age_myr: f64) -> f64 {
        self.front().radius_pc(age_myr)
    }

    pub(super) fn front(&self) -> Front {
        let n0 = self.parent_density;
        let parent_radius = cbrt(3.0 * self.parent_mass_solar * HYDROGEN_PER_SOLAR_MASS / (4.0 * PI * n0)) / PC_CM;
        Front::new(stromgren_radius(self.ionising_photons_per_s, n0), IONISED_SOUND_SPEED_KM_S * KM_S_PC_MYR, clump_speed(parent_radius))
    }

    /// Age (Myr) at which the front passed `radius` (pc), at most the region's own age.
    pub(super) fn front_age_myr(&self, radius: f64) -> f64 {
        self.front().age_myr(radius).min(self.age_myr)
    }

    /// Ionising flux (photons cm⁻² s⁻¹) at `distance` (pc) from the stars inside the bubble: their light
    /// less what the ionised shell on this side absorbs.
    pub fn ionising_flux(&self, distance_pc: f64) -> f64 {
        let shape = shell_shape(self.shell_inner_radius_pc, self.radius_pc);
        let recombinations = |outer: f64| {
            radial_moment(self.shell_inner_radius_pc, outer, |r| {
                let u = r * r;
                let n = shape[0] + u * (shape[1] + u * (shape[2] + u * (shape[3] + u * shape[4])));
                n * n * u
            })
        };
        let outer = distance_pc.clamp(self.shell_inner_radius_pc, self.radius_pc);
        let absorbed = (1.0 - self.leak_fraction) * recombinations(outer) / recombinations(self.radius_pc);
        self.ionising_photons_per_s * (1.0 - absorbed).max(0.0) / (4.0 * PI * distance_pc * distance_pc * PC_CM * PC_CM)
    }
}

/// Strömgren radius (pc) of `q` ionising photons per second in hydrogen of density `n0`.
fn stromgren_radius(q: f64, n0: f64) -> f64 {
    cbrt(3.0 * q / (4.0 * PI * CASE_B_RECOMBINATION_CM3_S * n0 * n0)) / PC_CM
}

/// Turbulent and thermal speed (pc/Myr) of a parent clump of this radius (pc).
fn clump_speed(radius_pc: f64) -> f64 {
    let sigma = LINEWIDTH_NORM_KM_S * sqrt(radius_pc);
    sqrt(sigma * sigma + MOLECULAR_SOUND_SPEED_KM_S * MOLECULAR_SOUND_SPEED_KM_S) * KM_S_PC_MYR
}

/// One region before its halo: what the expansion and leakage give.
struct Draft {
    region: HiiRegion,
    /// Hydrogen-ionising photons per second that leak out.
    leaked: f64,
}

/// Warm ionised gas at a region's centre before ionising leakage reshapes it: the whole layer's
/// density, its spiral-arm share (both cm⁻³) and its filling factor.
#[derive(Clone, Copy, Debug)]
pub(super) struct WarmIonisedAt {
    pub total: f64,
    pub arms: f64,
    pub filling: f64,
}

/// The bubble of the young group's H II region, if it has one (see the module doc of
/// `medium.rs` for the physics and its sources).
fn draft(group: &YoungGroup, grid: &StellarGrid) -> Option<Draft> {
    if !can_host_nebula(group) {
        return None;
    }
    let members = massive_members(group, grid);
    let sources: Vec<([f64; 3], f64)> = members.iter().map(|(b, s)| (b.position_pc, ionizing_photons(s))).filter(|s| s.1 > 0.0).collect();
    if sources.is_empty() {
        return None;
    }
    let q: f64 = sources.iter().map(|s| s.1).sum();
    let ionising_temperature_k =
        members.iter().map(|(_, s)| ionizing_photons(s) * s.temperature.unwrap_or(0.0)).sum::<f64>() / q;
    let centre = [0, 1, 2].map(|k| sources.iter().map(|(p, w)| p[k] * w).sum::<f64>() / q);
    let n0 = parent_cloud_density(group);
    let mut rng = Rng::from_key(key(group.member_seed, b"hii region", &[]));
    let (e_lo, e_hi) = STAR_FORMATION_EFFICIENCY;
    let efficiency = rng.uniform(e_lo, e_hi);
    let thickness = rng.uniform(SHELL_THICKNESS.0, SHELL_THICKNESS.1);

    // The parent clump: the gas left beside the stars, at the ambient density.
    let parent_mass = group.target_mass * (1.0 - efficiency) / efficiency / GAS_PER_HYDROGEN;
    let parent_atoms = parent_mass * HYDROGEN_PER_SOLAR_MASS;
    let parent_radius = cbrt(3.0 * parent_atoms / (4.0 * PI * n0)) / PC_CM;

    // Strömgren radius, Hosokawa–Inutsuka expansion and the turbulent stall.
    let alpha = CASE_B_RECOMBINATION_CM3_S;
    let stromgren = stromgren_radius(q, n0);
    let c_i = IONISED_SOUND_SPEED_KM_S * KM_S_PC_MYR;
    let age = group.age_gyr * 1000.0;
    let c_o = clump_speed(parent_radius);
    let (radius, stall) = expansion_radius(stromgren, c_i, c_o, age);
    let inner = shell_inner_radius(radius, thickness);

    // The ionised shell: radiation bounded if the gas swept up can absorb every photon, else
    // density bounded with the whole parent clump ionised and the rest of the light leaking.
    let shape = shell_shape(inner, radius);
    let shape_at = |r: f64| {
        let u = r * r;
        shape[0] + u * (shape[1] + u * (shape[2] + u * (shape[3] + u * shape[4])))
    };
    let j1 = 4.0 * PI * radial_moment(inner, radius, |r| shape_at(r) * r * r) * PC3_CM3;
    let j2 = 4.0 * PI * radial_moment(inner, radius, |r| shape_at(r) * shape_at(r) * r * r) * PC3_CM3;
    let swept = n0 * 4.0 / 3.0 * PI * radius * radius * radius * PC3_CM3;
    let available = parent_atoms.min(swept);
    let bounded = sqrt(q / (alpha * j2));
    let (peak, leak) = if bounded * j1 <= available { (bounded, 0.0) } else {
        let peak = available / j1;
        (peak, 1.0 - peak * peak * alpha * j2 / q)
    };
    Some(Draft {
        region: HiiRegion {
            id: HiiRegionId::new(group.id),
            centre_pc: centre,
            radius_pc: radius,
            shell_inner_radius_pc: inner,
            age_myr: age,
            ionising_photons_per_s: q,
            parent_density: n0,
            parent_mass_solar: parent_mass,
            stall_radius_pc: stall,
            shell_density: peak,
            leak_fraction: leak,
            ionised_rim: leak == 0.0,
            halo_radius_pc: 0.0,
            halo_mass_solar: 0.0,
            ionising_temperature_k,
        },
        leaked: leak * q,
    })
}

/// Every H II region of one galaxy seed, with its shell and halo bodies sorted by centre x.
#[derive(Debug)]
pub(super) struct HiiIndex {
    regions: Vec<HiiRegion>,
    bodies: Vec<Body>,
    max_radius: f64,
    /// The rims leaked light raises on molecular clouds.
    cloud_rims: Rims,
    /// Share of the spiral-arm warm ionised gas left in the smooth arms: the rest is reshaped into
    /// the regions' halos.
    pub arm_scale: f64,
}

/// What H II regions hold at a point.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct HiiGas {
    pub gas: f64,
    pub dust: f64,
}

impl HiiGas {
    pub fn scaled(self, factor: f64) -> HiiGas {
        HiiGas { gas: self.gas * factor, dust: self.dust * factor }
    }

    pub fn add(self, other: HiiGas) -> HiiGas {
        HiiGas { gas: self.gas + other.gas, dust: self.dust + other.dust }
    }
}

/// The **ionised rims** a region's leaked light raises on the **molecular clouds** inside its halo of
/// `radius` pc, their hydrogen (M☉), and the share of the light they stop. The light reaching a cloud is
/// what the clouds and the halo's (1 − r²/R²)² gas nearer the stars have left of it, and a rim's
/// recombinations never exceed the light its cloud stops. A rim no denser than the `ambient` warm
/// ionised gas around it (cm⁻³) is not a rim: nothing would flow off the cloud. A cloud around the stars
/// themselves, or one their bubble has reached, has no face for leaked light: its rims are on its
/// **pillars** and **globules**.
fn cloud_rims(draft: &Draft, radius: f64, ambient: f64, clouds: &CloudIndex) -> (Vec<IonisedRim>, f64, f64) {
    let region = &draft.region;
    let mut lit: Vec<(f64, [f64; 3], f64)> = clouds
        .clouds_within(region.centre_pc, radius)
        .iter()
        .filter(|c| c.mass_solar > 0.0)
        .map(|c| {
            let to: [f64; 3] = std::array::from_fn(|i| region.centre_pc[i] - c.centre_pc[i]);
            (sqrt(to[0] * to[0] + to[1] * to[1] + to[2] * to[2]), c.centre_pc, c.radius_pc)
        })
        .filter(|&(distance, _, size)| distance - size > region.radius_pc && distance - size < radius)
        .collect();
    lit.sort_by(|a, b| (a.0 - a.2).total_cmp(&(b.0 - b.2)));
    let (mut rims, mut mass, mut stopped) = (Vec::new(), 0.0, 0.0);
    for (distance, centre, size) in lit {
        let face = distance - size;
        let x = face / radius;
        let x2 = x * x;
        let absorbed = x * x2 * (35.0 - 42.0 * x2 + 15.0 * x2 * x2) / 8.0;
        let light = draft.leaked * (1.0 - absorbed) * (1.0 - stopped);
        // The share of the sky the cloud covers from the stars.
        let sine = size / distance;
        let covered = 0.5 * (1.0 - sqrt(1.0 - sine * sine));
        // A rim fading as (1 + cos θ)/2 absorbs its peak flux over 4π/3 r².
        let area = |r: f64| 4.0 * PI * r * r * PC_CM * PC_CM;
        let flux = (light / area(face)).min(light * covered / (area(size) / 3.0));
        let toward: [f64; 3] = std::array::from_fn(|i| (region.centre_pc[i] - centre[i]) / distance);
        let rim = IonisedRim::new(centre, size, toward, flux, region.ionising_temperature_k);
        if rim.density <= ambient {
            continue;
        }
        mass += rim.mass_solar();
        stopped += covered * (1.0 - absorbed) * (1.0 - stopped);
        rims.push(rim);
    }
    (rims, mass, stopped)
}

impl HiiIndex {
    /// Every region in canonical order (young-group tile, then index), from young groups out to 30
    /// kpc, built on parallel threads (one row of tiles each; the result does not depend on how
    /// many). `warm_ionised` gives the warm ionised gas at a point before leakage reshapes it, and
    /// `arm_mass_solar` the hydrogen mass of the spiral-arm warm ionised gas.
    pub fn build(seed: u64, warm_ionised: impl Fn([f64; 3]) -> WarmIonisedAt + Sync, arm_mass_solar: f64, clouds: &CloudIndex) -> HiiIndex {
        let grid = StellarGrid::get();
        let half = floor(HII_DISC_RADIUS_PC / GROUP_TILE_PC) as i64 + 1;
        let rows: Vec<i64> = (-half..half).collect();
        let workers = std::thread::available_parallelism().map_or(4, |n| n.get()).min(16);
        let mut drafts: Vec<(i64, Vec<Draft>)> = std::thread::scope(|scope| {
            let handles: Vec<_> = (0..workers)
                .map(|worker| {
                    let rows = &rows;
                    scope.spawn(move || {
                        rows.iter()
                            .skip(worker)
                            .step_by(workers)
                            .map(|&tx| {
                                let mut row = Vec::new();
                                for ty in -half..half {
                                    let (x, y) = ((tx as f64 + 0.5) * GROUP_TILE_PC, (ty as f64 + 0.5) * GROUP_TILE_PC);
                                    if hypot(x, y) > HII_DISC_RADIUS_PC + GROUP_TILE_PC {
                                        continue;
                                    }
                                    row.extend(groups_in_tile(seed, [tx, ty]).iter().filter_map(|g| draft(g, grid)));
                                }
                                (tx, row)
                            })
                            .collect::<Vec<_>>()
                    })
                })
                .collect();
            handles.into_iter().flat_map(|h| h.join().expect("H II region worker panicked")).collect()
        });
        drafts.sort_by_key(|row| row.0);
        let mut drafts: Vec<Draft> = drafts.into_iter().flat_map(|row| row.1).collect();

        // Leaked light ionises a Strömgren volume of the clumped warm ionised gas around each region:
        // clouds of density n_c = n/f hold Q m_H/(α_B n_c) of hydrogen, spread through a sphere at the
        // layer's mean density n. Only the arm share n_arm/n of it is laid down as the halo: that is
        // the spiral-arm gas the light reshapes, the rest staying in the thick disc and ring.
        let alpha = CASE_B_RECOMBINATION_CM3_S;
        let wanted: Vec<(f64, f64, f64)> = drafts
            .iter()
            .map(|d| {
                let wim = warm_ionised(d.region.centre_pc);
                if d.leaked <= 0.0 || wim.arms <= 0.0 {
                    return (0.0, 0.0, 0.0);
                }
                let mass = d.leaked * wim.filling * wim.arms / (alpha * wim.total * wim.total) / HYDROGEN_PER_SOLAR_MASS;
                (mass, wim.arms, wim.total / wim.filling)
            })
            .collect();
        // Clouds in the light's way stop their share of it, which boils an ionised rim off each of
        // them instead: gas of the same layer, whose mass YMW16 measured with the rims in it.
        let halo_radius = |mass: f64, density: f64| cbrt(3.0 * mass * HYDROGEN_PER_SOLAR_MASS / (4.0 * PI * density * PC3_CM3));
        let mut cloud_rims_found = Vec::new();
        let mut rim_mass = 0.0;
        let wanted: Vec<(f64, f64)> = drafts
            .iter()
            .zip(wanted)
            .map(|(d, (mass, density, ambient))| {
                if mass <= 0.0 {
                    return (mass, density);
                }
                let (rims, skins, stopped) = cloud_rims(d, halo_radius(mass, density), ambient, clouds);
                cloud_rims_found.extend(rims);
                rim_mass += skins;
                (mass * (1.0 - stopped), density)
            })
            .collect();
        let total: f64 = wanted.iter().map(|w| w.0).sum();
        let arm_mass_solar_left = arm_mass_solar - rim_mass;
        assert!(arm_mass_solar_left > 0.0, "ionised rims hold more than the spiral arms' warm ionised gas");
        // If the regions could ionise more than the arms hold, every halo shrinks in proportion and
        // the arms are wholly reshaped.
        let share = if total > arm_mass_solar_left { arm_mass_solar_left / total } else { 1.0 };
        let arm_scale = 1.0 - (total * share + rim_mass) / arm_mass_solar;

        let mut bodies = Vec::with_capacity(2 * drafts.len());
        for (index, (d, &(mass, density))) in drafts.iter_mut().zip(&wanted).enumerate() {
            let r = &mut d.region;
            let shell = scaled(shell_shape(r.shell_inner_radius_pc, r.radius_pc), r.shell_density);
            bodies.push(Body::new(index as u32, true, r.centre_pc, r.shell_inner_radius_pc, r.radius_pc, shell, Phase::WarmIonised));
            if mass > 0.0 {
                let mass = mass * share;
                // A (1 − r²/R²)² ball holds 8/105 × 4π R³ of its central density: mean density n_arm.
                let radius = halo_radius(mass, density);
                let central = density * 105.0 / 32.0 * 4.0 / 3.0;
                let u = radius * radius;
                r.halo_radius_pc = radius;
                r.halo_mass_solar = mass;
                bodies.push(Body::new(index as u32, false, r.centre_pc, 0.0, radius, [central, -2.0 * central / u, central / (u * u), 0.0, 0.0], Phase::WarmIonised));
            }
        }
        bodies.sort_by(|a, b| a.centre[0].total_cmp(&b.centre[0]).then(a.region.cmp(&b.region)));
        let max_radius = bodies.iter().map(|b| b.r_hi).fold(0.0, f64::max);
        HiiIndex { regions: drafts.into_iter().map(|d| d.region).collect(), bodies, max_radius, cloud_rims: Rims::new(cloud_rims_found), arm_scale }
    }

    /// Hydrogen (M☉) the halo bodies hold, from their own integrals.
    #[cfg(test)]
    pub fn halo_hydrogen_solar(&self) -> f64 {
        self.bodies.iter().filter(|b| !b.bubble).map(|b| b.total).sum::<f64>() * PC3_CM3 / HYDROGEN_PER_SOLAR_MASS
    }

    pub fn regions(&self) -> &[HiiRegion] {
        &self.regions
    }

    pub fn region(&self, id: HiiRegionId) -> Option<HiiRegion> {
        self.regions.binary_search_by_key(&id, |r| r.id).ok().map(|k| self.regions[k])
    }

    /// Bodies whose centre x lies within `reach` of [x_lo, x_hi].
    fn near(&self, x_lo: f64, x_hi: f64) -> &[Body] {
        let start = self.bodies.partition_point(|b| b.centre[0] < x_lo - self.max_radius);
        let end = self.bodies.partition_point(|b| b.centre[0] <= x_hi + self.max_radius);
        &self.bodies[start..end.max(start)]
    }

    /// The gas at a point, and the region whose bubble holds it (the first in canonical order).
    pub fn point(&self, p: [f64; 3]) -> (HiiGas, Option<HiiRegionId>) {
        let mut out = HiiGas::default();
        let mut inside: Option<u32> = None;
        for b in self.near(p[0], p[0]) {
            let n = b.density_at(p);
            out.gas += n;
            out.dust += n * b.dust_per_h;
            // Only bubbles carry identity; a bubble holds its cavity as well as its shell.
            if b.bubble && b.contains(p) {
                inside = Some(inside.map_or(b.region, |k| k.min(b.region)));
            }
        }
        (out.add(self.cloud_rims.point(p)), inside.map(|k| self.regions[k as usize].id))
    }

    /// Mean gas over the cube of side `scale` centred on `centre`.
    pub fn cube_mean(&self, centre: [f64; 3], scale: f64) -> HiiGas {
        let half = 0.5 * scale;
        let lo = centre.map(|c| c - half);
        let hi = centre.map(|c| c + half);
        let volume = scale * scale * scale;
        let mut out = HiiGas::default();
        for b in self.near(lo[0], hi[0]) {
            let n = b.box_integral(lo, hi) / volume;
            out.gas += n;
            out.dust += n * b.dust_per_h;
        }
        out.add(self.cloud_rims.box_integral(lo, hi).scaled(1.0 / volume))
    }

    /// Column (cm⁻³ pc) along the segment.
    pub fn column(&self, from: [f64; 3], to: [f64; 3], length: f64) -> HiiGas {
        let mut out = HiiGas::default();
        if length <= 0.0 {
            return out;
        }
        let dir = [0, 1, 2].map(|k| (to[k] - from[k]) / length);
        for b in self.near(from[0].min(to[0]), from[0].max(to[0])) {
            let n = b.chord(from, dir, length);
            out.gas += n;
            out.dust += n * b.dust_per_h;
        }
        out.add(self.cloud_rims.column(from, dir, length))
    }

    pub fn bodies(&self) -> impl Iterator<Item = &Body> {
        self.bodies.iter()
    }

    pub fn cloud_rims(&self) -> &Rims {
        &self.cloud_rims
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn shell(r_in: f64, r_out: f64) -> Body {
        Body::new(0, true, [10.0, -4.0, 2.0], r_in, r_out, scaled(shell_shape(r_in, r_out), 30.0), Phase::WarmIonised)
    }

    #[test]
    fn a_shell_s_chord_is_the_integral_of_its_points() {
        let b = shell(6.0, 9.0);
        for (from, to) in [([0.0, -4.0, 2.0], [20.0, -4.0, 2.0]), ([3.0, -9.0, 0.0], [12.0, 1.0, 5.0]), ([10.0, -4.0, 2.0], [10.0, 6.0, 2.5])] {
            let length = sqrt((0..3).map(|k| (to[k] - from[k]) * (to[k] - from[k])).sum::<f64>());
            let dir = [0, 1, 2].map(|k| (to[k] - from[k]) / length);
            let n = 200_000;
            let h = length / n as f64;
            let simpson: f64 = (0..=n)
                .map(|i| {
                    let s = h * i as f64;
                    let w = if i == 0 || i == n { 1.0 } else if i % 2 == 1 { 4.0 } else { 2.0 };
                    w * b.density_at([0, 1, 2].map(|k| from[k] + s * dir[k]))
                })
                .sum::<f64>()
                * h
                / 3.0;
            let exact = b.chord(from, dir, length);
            assert!((exact - simpson).abs() <= 1e-8 * exact.abs().max(1.0), "{from:?}→{to:?}: {exact} vs {simpson}");
        }
    }

    #[test]
    fn a_shell_s_boxes_add_up_to_its_total() {
        let b = shell(6.0, 9.0);
        let c = b.centre;
        // Eight octant boxes split at an off-centre point add up to the whole body.
        let split = [c[0] + 1.3, c[1] - 2.1, c[2] + 0.4];
        let mut sum = 0.0;
        for corner in 0..8 {
            let lo = [0, 1, 2].map(|k| if corner >> k & 1 == 1 { split[k] } else { c[k] - 20.0 });
            let hi = [0, 1, 2].map(|k| if corner >> k & 1 == 1 { c[k] + 20.0 } else { split[k] });
            sum += b.box_integral(lo, hi);
        }
        assert!((sum / b.total - 1.0).abs() < 1e-11, "{sum} vs {}", b.total);
        // And a slab's integral is the integral of its z-columns.
        let slab = b.box_integral([c[0] - 20.0, c[1] - 20.0, c[2] - 1.0], [c[0] + 20.0, c[1] + 20.0, c[2] + 3.0]);
        let mut columns = 0.0;
        let n = 800;
        let h = 18.0 / n as f64;
        for i in 0..n {
            for j in 0..n {
                let (x, y) = (-9.0 + h * (i as f64 + 0.5), -9.0 + h * (j as f64 + 0.5));
                columns += b.column_z(x * x + y * y, -1.0, 3.0) * h * h;
            }
        }
        assert!((slab / columns - 1.0).abs() < 1e-4, "{slab} vs {columns}");
    }

    #[test]
    fn bubbles_follow_hosokawa_and_inutsuka_until_turbulence_stalls_them() {
        let (stromgren, c_i) = (0.8, 11.4 * KM_S_PC_MYR);
        let quiet = 0.01 * KM_S_PC_MYR;
        for age in [0.1, 1.0, 5.0] {
            let exact = stromgren * pow(1.0 + 1.75 * sqrt(4.0 / 3.0) * c_i * age / stromgren, 4.0 / 7.0);
            let (r, _) = expansion_radius(stromgren, c_i, quiet, age);
            assert!((r / exact - 1.0).abs() < 1e-6, "{age} Myr: {r} vs {exact}");
        }
        // Bisbas et al. 2015 eq. 17: R_St (8/3)^{2/3} (c_i/c_o)^{4/3}.
        let c_o = 3.0 * KM_S_PC_MYR;
        let (r, stall) = expansion_radius(stromgren, c_i, c_o, 100.0);
        assert!((stall / (stromgren * 1.922_999 * pow(11.4 / 3.0, 4.0 / 3.0)) - 1.0).abs() < 1e-5);
        assert!(r <= stall && r > 0.95 * stall, "{r} vs {stall}");
    }

    #[test]
    fn the_seen_shell_is_the_profile_s_half_maximum_width() {
        for thickness in [0.25, 0.3, 0.35, 0.39] {
            let radius = 12.0;
            let r_in = shell_inner_radius(radius, thickness);
            let b = Body::new(0, true, [0.0; 3], r_in, radius, shell_shape(r_in, radius), Phase::WarmIonised);
            let n = 200_000;
            let half: Vec<f64> = (0..=n).map(|k| r_in + (radius - r_in) * k as f64 / n as f64).filter(|&r| b.poly(r * r) >= 0.5).collect();
            let seen = half[half.len() - 1] - half[0];
            assert!((seen / (thickness * radius) - 1.0).abs() < 1e-3, "{thickness}: {seen}");
        }
        assert!((shell_seen_width(0.0, 1.0) - 0.399).abs() < 1e-3);
    }

    #[test]
    fn the_rim_density_absorbs_the_incident_flux_in_a_layer_of_a_fifth_of_the_curvature() {
        let (flux, curvature) = (8.4e8, 0.5);
        let n = ionised_rim_density(flux, curvature);
        let absorbed = RIM_THICKNESS_FRACTION * curvature * PC_CM * n * n * CASE_B_RECOMBINATION_CM3_S;
        assert!((absorbed / flux - 1.0).abs() < 1e-12);
    }
}
