//! The **inner gas zones** of the bar region (#45): the **central molecular zone**, the tilted,
//! holed x₁ disc, the 1.3–3 kpc depression, the two **bar lanes** and the near and far 3-kpc arms,
//! each at its measured radius and mass and aligned to the bar's 27° ([`BAR_ANGLE`]), never scaled
//! to the bar's length. The **molecular ring** is the disc profile's own peak (`clouds.rs`).
//!
//! The module holds geometry and numbers only; `clouds.rs` seeds each zone's **molecular clouds**
//! (ADR 0001: molecular gas lives only in clouds) and `medium.rs` adds the zones' smooth atomic and
//! ionised gas. Every function is basic `f64` arithmetic and `libm` (ADR 0005).
//!
//! Lengths quoted with R₀ = 8.5 kpc (Ferrière, Gillard & Jean 2007, A&A 467, 611, "F07",
//! arXiv:astro-ph/0702532; Dame & Thaddeus 2008) are rescaled to the model's R₀ = 8.178 kpc, and
//! their masses by R₀² (F07 §1: distances scale as R₀, masses as R₀²).

use super::{COLD_SHARE, PerPhase, logistic, sech2_mean};
use gx_core::quadrature::GAUSS_LEGENDRE_8;
use gx_core::units::{HYDROGEN_CM2_PER_SOLAR_MASS_PC2, PC_CM};
use crate::morphology::{BAR_ANGLE, SOLAR_RADIUS_PC};
use libm::{acos, atan2, cos, erfc, exp, hypot, pow, sin, sqrt};
use std::f64::consts::{PI, SQRT_2, TAU};
use std::sync::OnceLock;

/// F07's lengths and masses at the model's R₀.
const LENGTH_SCALE: f64 = SOLAR_RADIUS_PC / 8500.0;
const MASS_SCALE: f64 = LENGTH_SCALE * LENGTH_SCALE;

/// The axisymmetric disc is cleared inside the depression's inner edge, where the x₁ disc and the
/// central molecular zone take over: its molecular seeding rate and its atomic surface density are
/// multiplied by 1 − e^{−(R/1.15 kpc)⁸}, 0.93 at 1.3 kpc (the depression's inner edge, F07 Table 4,
/// after Sanders et al. 1984) and 0.28 at 1 kpc.
const CLEARING_RADIUS_PC: f64 = 1150.0;

/// Share of the axisymmetric disc left at radius R (pc).
pub(super) fn clearing(radius: f64) -> f64 {
    let x = radius / CLEARING_RADIUS_PC;
    let x2 = x * x;
    -libm::expm1(-(x2 * x2) * (x2 * x2))
}

/// ∫ₐᵇ e^{−t²} dt without cancellation in either tail.
fn gauss_integral(a: f64, b: f64) -> f64 {
    const HALF_SQRT_PI: f64 = 0.886_226_925_452_758;
    if a >= 0.0 {
        HALF_SQRT_PI * (erfc(a) - erfc(b))
    } else if b <= 0.0 {
        HALF_SQRT_PI * (erfc(-b) - erfc(-a))
    } else {
        HALF_SQRT_PI * (2.0 - erfc(b) - erfc(-a))
    }
}

/// Mean over heights [low, high] of a unit-column Gaussian layer of standard deviation σ about `centre`.
fn gaussian_mean(low: f64, high: f64, centre: f64, sigma: f64) -> f64 {
    let width = high - low;
    if width <= 1e-6 * sigma {
        let u = (0.5 * (low + high) - centre) / sigma;
        return exp(-0.5 * u * u) / (sqrt(TAU) * sigma);
    }
    let s = SQRT_2 * sigma;
    gauss_integral((low - centre) / s, (high - centre) / s) / (sqrt(PI) * width)
}

/// 8-point Gauss–Legendre integral of f over [a, b] on `panels` equal panels.
fn integrate(f: impl Fn(f64) -> f64, a: f64, b: f64, panels: usize) -> f64 {
    let step = (b - a) / panels as f64;
    let mut sum = 0.0;
    for k in 0..panels {
        let mid = a + step * (k as f64 + 0.5);
        for (u, w) in GAUSS_LEGENDRE_8 {
            sum += w * 0.5 * step * f(mid + 0.5 * step * u);
        }
    }
    sum
}

// ------------------------------------------------------------------------------------------------
// Central molecular zone

/// The **central molecular zone**: ring-like, R ≃ 100–200 pc (Henshaw et al. 2023, PPVII,
/// arXiv:2203.11223, §2.2.3; its 3D shape is uncertain, §2.1.3), so its face-on profile is a ring
/// of F07 eq. 16's form, e^{−((ϖ − 150 pc)/54.6 pc)⁴}, at half maximum at 100 and 200 pc. Roughly
/// three quarters of its emission lies at positive longitude (Henshaw §2.1.3), carried here by an
/// m = 1 modulation 1 + (π/4) sin φ toward +y (l > 0), which puts exactly ¾ of the ring at y > 0.
const CMZ_RING_RADIUS_PC: f64 = 150.0;
const CMZ_RING_WIDTH_PC: f64 = 54.6;
const CMZ_ASYMMETRY: f64 = PI / 4.0;
/// Molecular hydrogen within R ≃ 300 pc: 2–6×10⁷ M☉ (Henshaw §2.1.3, after Dahmen et al. 1998 and
/// F07); the model holds the range's geometric middle, named clouds included.
pub(super) const CMZ_MOLECULAR_MASS: f64 = 3.5e7;
/// Atomic hydrogen: F07 §4.1's 1.7×10⁶ M☉, in a layer three times thicker than the molecular one
/// (F07 eqs. 17 and 19: H_c = 18 pc, H'_c = 54 pc, Gaussian e^{−(z/H)²}).
const CMZ_ATOMIC_MASS: f64 = 1.7e6 * MASS_SCALE;
const CMZ_MOLECULAR_SIGMA_PC: f64 = 18.0 * LENGTH_SCALE / SQRT_2;
const CMZ_ATOMIC_SIGMA_PC: f64 = 54.0 * LENGTH_SCALE / SQRT_2;
const CMZ_EXTENT_PC: f64 = CMZ_RING_RADIUS_PC + 3.0 * CMZ_RING_WIDTH_PC;

/// Face-on shape of the central molecular zone, with its lopsidedness (peak 1 + π/4).
fn cmz_shape(x: f64, y: f64) -> f64 {
    let r = hypot(x, y);
    if r == 0.0 {
        return 0.0;
    }
    let u = (r - CMZ_RING_RADIUS_PC) / CMZ_RING_WIDTH_PC;
    let u2 = u * u;
    exp(-u2 * u2) * (1.0 + CMZ_ASYMMETRY * y / r)
}

/// ∫ cmz_shape dA (pc²): the lopsided term averages out around the ring.
fn cmz_area() -> f64 {
    static AREA: OnceLock<f64> = OnceLock::new();
    *AREA.get_or_init(|| {
        integrate(
            |r| {
                let u = (r - CMZ_RING_RADIUS_PC) / CMZ_RING_WIDTH_PC;
                TAU * r * exp(-u * u * u * u)
            },
            0.0,
            CMZ_EXTENT_PC + CMZ_RING_WIDTH_PC,
            64,
        )
    })
}

/// Molecular hydrogen surface density (M☉ pc⁻²) of the central molecular zone, named clouds included.
pub(super) fn cmz_surface_density(x: f64, y: f64) -> f64 {
    CMZ_MOLECULAR_MASS / cmz_area() * cmz_shape(x, y)
}

/// The sim's **seeded** central molecular zone clouds follow a size–mass relation M = A R^2.2, the
/// exponent of the disc's (Miville-Deschênes, Murray & Lee 2017), with A the geometric mean of the
/// named clouds' M/R^2.2 (≈ 7100 M☉ pc^−2.2, hydrogen; Kauffmann et al. 2017 Table 1). At a given
/// mass they are about 10× smaller and 1000× denser than disc clouds; the dense clouds of the zone
/// have mean densities of ~10⁴ H₂ cm⁻³ (Henshaw §5.1.1.1; Kauffmann et al. 2017: 0.9–1.8×10⁴).
pub(super) fn cmz_size_mass_norm() -> f64 {
    let sum: f64 = NAMED_CLOUDS.iter().map(|c| libm::log(c.hydrogen_mass() / pow(c.radius_pc, 2.2))).sum();
    exp(sum / NAMED_CLOUDS.len() as f64)
}

/// Seeded clouds of the central molecular zone stay below Sgr B2, its most massive cloud: masses
/// run from 10⁴–10⁵ M☉ in the dust ridge and the 20 and 50 km/s clouds to > 10⁶ M☉ only in Sgr B2
/// (Henshaw §5.1.1.1).
pub(super) const CMZ_CLOUD_MAX_MASS: f64 = 1.0e6;

/// Molecular gas in the central molecular zone is 50–100 K (Henshaw Table 2, after Krieger et al.
/// 2017), against 10–20 K in the disc.
pub(super) const CMZ_MOLECULAR_TEMPERATURE: f64 = 75.0;

/// Velocity dispersion (km/s) of a molecular cloud of radius R (pc): σ = σ₁₀ (R / 10 pc)^b with
/// σ₁₀ = 12 km/s and b = 0.7 in the central molecular zone, 3 km/s and 0.5 elsewhere (Henshaw
/// Table 2, after Shetty et al. 2012 and Heyer & Dame 2015): its gas is 4× more turbulent at 10 pc.
pub(super) fn velocity_dispersion(radius_pc: f64, central: bool) -> f64 {
    let (sigma_10, slope) = if central { (12.0, 0.7) } else { (3.0, 0.5) };
    sigma_10 * pow(radius_pc / 10.0, slope)
}

/// A named cloud of the central molecular zone (ADR 0002 amendment): Kauffmann et al. 2017 (A&A
/// 603, A89, arXiv:1610.03499) Table 1 position, radius and mass above N(H₂) = 9×10²² cm⁻² (gas mass
/// at 2.8 m_H per H₂), and its galactocentric radius from Kruijssen, Dale & Longmore 2015 (MNRAS
/// 447, 1059, arXiv:1412.0664) Table 2 (for Sgr B2, its §5's 38 pc in front of Sgr A*). Each lies in
/// front of Sgr A* (on the near side of the orbit, Streams 1 and 2, K15 §3.2, after Molinari et al.
/// 2011), offset from it on the sky as measured.
#[derive(Clone, Copy, Debug)]
pub(super) struct NamedCloud {
    pub name: &'static str,
    longitude_deg: f64,
    latitude_deg: f64,
    pub radius_pc: f64,
    gas_mass_solar: f64,
    /// Galactocentric radius (pc), or for Sgr B2 its line-of-sight depth in front of Sgr A*.
    depth: Depth,
}

#[derive(Clone, Copy, Debug)]
enum Depth {
    Radius(f64),
    InFront(f64),
}

/// Sgr A* (Reid & Brunthaler 2004, ApJ 616, 872): the model's Galactic centre.
const SGR_A_STAR_DEG: (f64, f64) = (359.9442 - 360.0, -0.0462);

pub(super) const NAMED_CLOUDS: [NamedCloud; 5] = [
    NamedCloud { name: "Sgr C", longitude_deg: 359.45 - 360.0, latitude_deg: -0.11, radius_pc: 1.7, gas_mass_solar: 2.5e4, depth: Depth::Radius(94.0) },
    NamedCloud { name: "20 km/s cloud", longitude_deg: 359.87 - 360.0, latitude_deg: -0.08, radius_pc: 5.1, gas_mass_solar: 33.9e4, depth: Depth::Radius(67.0) },
    NamedCloud { name: "50 km/s cloud", longitude_deg: 359.98 - 360.0, latitude_deg: -0.07, radius_pc: 2.7, gas_mass_solar: 6.5e4, depth: Depth::Radius(62.0) },
    NamedCloud { name: "the Brick", longitude_deg: 0.25, latitude_deg: 0.02, radius_pc: 2.8, gas_mass_solar: 9.3e4, depth: Depth::Radius(77.0) },
    NamedCloud { name: "Sgr B2", longitude_deg: 0.66, latitude_deg: -0.04, radius_pc: 7.1, gas_mass_solar: 136.5e4, depth: Depth::InFront(38.0) },
];

impl NamedCloud {
    /// Hydrogen mass (M☉): 2 of the 2.8 m_H per H₂.
    pub fn hydrogen_mass(&self) -> f64 {
        self.gas_mass_solar * (2.0 / 2.8)
    }

    /// Galactocentric centre (pc): the sky offset from Sgr A* at the Sun's distance, and the depth
    /// toward the Sun (+x) that gives the cloud its galactocentric radius.
    pub fn centre_pc(&self) -> [f64; 3] {
        let per_degree = SOLAR_RADIUS_PC * PI / 180.0;
        let y = (self.longitude_deg - SGR_A_STAR_DEG.0) * per_degree;
        let z = (self.latitude_deg - SGR_A_STAR_DEG.1) * per_degree;
        let x = match self.depth {
            Depth::InFront(depth) => depth,
            Depth::Radius(radius) => sqrt((radius * radius - y * y - z * z).max(0.0)),
        };
        [x, y, z]
    }
}

fn named_hydrogen_mass() -> f64 {
    NAMED_CLOUDS.iter().map(NamedCloud::hydrogen_mass).sum()
}

// ------------------------------------------------------------------------------------------------
// The tilted, holed x₁ disc

/// F07 §4.2: an elliptical disc on x₁ orbits, 3.2 kpc long with axis ratio 3.1 and a hole of half
/// its size, tilted by α = 13.5° about the x-axis and inclined by β = 20° (after Liszt & Burton
/// 1980), face-on profile e^{−((√(X² + (3.1Y)²) − X_d)/L_d)⁴} with X_d = 1.2 kpc, L_d = 438 pc, and
/// Gaussian layers e^{−(Z/H)²} of H = 42 pc (molecular) and 120 pc (atomic) about its own plane.
/// Its major axis lies along the bar (27°), not at F07's 48.5° (their fit to Liszt & Burton's
/// projected gas, steeper than any star-count bar angle). It holds 3.4×10⁷ M☉ of H₂ and 3.5×10⁶ M☉ of
/// H I (F07, the Galactic-bulge disc of Sanders et al. 1984 less the central molecular zone; uncertain
/// by about 2 either way, F07 §4.2). The profile is evaluated at the foot of each vertical on the
/// tilted plane, so heights integrate exactly.
const X1_TILT: f64 = 13.5 * (PI / 180.0);
const X1_INCLINATION: f64 = 20.0 * (PI / 180.0);
const X1_AXIS_RATIO: f64 = 3.1;
const X1_RING_PC: f64 = 1200.0 * LENGTH_SCALE;
const X1_WIDTH_PC: f64 = 438.0 * LENGTH_SCALE;
const X1_MOLECULAR_MASS: f64 = 3.4e7 * MASS_SCALE;
const X1_ATOMIC_MASS: f64 = 3.5e6 * MASS_SCALE;
const X1_MOLECULAR_HEIGHT_PC: f64 = 42.0 * LENGTH_SCALE;
const X1_ATOMIC_HEIGHT_PC: f64 = 120.0 * LENGTH_SCALE;
const X1_EXTENT_PC: f64 = X1_RING_PC + 2.0 * X1_WIDTH_PC;

/// The x₁ disc's frame (F07 eq. 20 with θ_d = the bar angle).
struct X1Frame {
    x: [f64; 3],
    y: [f64; 3],
    z: [f64; 3],
}

fn x1_frame() -> &'static X1Frame {
    static FRAME: OnceLock<X1Frame> = OnceLock::new();
    FRAME.get_or_init(|| {
        let (sa, ca) = (sin(X1_TILT), cos(X1_TILT));
        let (sb, cb) = (sin(X1_INCLINATION), cos(X1_INCLINATION));
        let (st, ct) = (sin(BAR_ANGLE), cos(BAR_ANGLE));
        X1Frame {
            x: [cb * ct, -(sa * sb * ct - ca * st), -(ca * sb * ct + sa * st)],
            y: [-cb * st, sa * sb * st + ca * ct, ca * sb * st - sa * ct],
            z: [sb, sa * cb, ca * cb],
        }
    })
}

/// Height (pc) of the x₁ disc's plane above (x, y).
pub(super) fn x1_plane_height(x: f64, y: f64) -> f64 {
    let n = x1_frame().z;
    -(n[0] * x + n[1] * y) / n[2]
}

/// Standard deviation in z (pc) of a Gaussian layer e^{−(Z/H)²} about the tilted plane.
fn x1_sigma_z(height_pc: f64) -> f64 {
    height_pc / (SQRT_2 * x1_frame().z[2])
}

fn x1_shape(x: f64, y: f64) -> f64 {
    let f = x1_frame();
    let z = x1_plane_height(x, y);
    let big_x = f.x[0] * x + f.x[1] * y + f.x[2] * z;
    let big_y = f.y[0] * x + f.y[1] * y + f.y[2] * z;
    let u = (hypot(big_x, X1_AXIS_RATIO * big_y) - X1_RING_PC) / X1_WIDTH_PC;
    let u2 = u * u;
    exp(-u2 * u2)
}

/// ∫ x1_shape dA (pc²) over the face-on plane.
fn x1_area() -> f64 {
    static AREA: OnceLock<f64> = OnceLock::new();
    *AREA.get_or_init(|| integrate(|x| integrate(|y| x1_shape(x, y), -X1_EXTENT_PC, X1_EXTENT_PC, 48), -X1_EXTENT_PC, X1_EXTENT_PC, 48))
}

// ------------------------------------------------------------------------------------------------
// Bar lanes

/// The two **bar lanes** (Sormani & Barnes 2019, MNRAS 484, 1213, arXiv:1901.00867, "SB19"): straight
/// segments on the bar's leading edges, from the bar's major axis at R ≈ 3 kpc, where gas starts to
/// plunge (SB19 §2.3), to its minor axis at the outer edge of the central molecular zone (200 pc). The
/// bar turns counter-clockwise in the model's frame (the Sun moves toward +y), so the leading edges
/// face +minor at the near end: the near lane runs at l > 0 and the far lane, its mirror through the
/// centre, at l < 0, as observed. They are static: their gas is the inflow, ~1 M☉/yr of hydrogen
/// (1.4 M☉/yr of gas), within SB19's 2.7 (+1.5/−1.7) M☉/yr of gas (an upper limit, SB19 §4.1.4; half
/// or more of it overshoots the central molecular zone, Henshaw §2.1.3 after Hatchfield et al. 2021),
/// times the 15.7 Myr the lanes' far ends take to reach it (SB19 Fig. 1), split 1.2 : 1.5 near to far
/// (SB19 §3). Each lane also carries ~10⁶ M☉ of H I (SB19 §2.2, the near lane; the far lane alike).
/// Across, the lanes are Gaussian, σ = 75 pc wide (a model choice: the lanes are narrow features of
/// the x₁ flow and SB19 treat them as lines), and as thick as the x₁ disc's layers.
pub(super) const BAR_LANE_INFLOW: f64 = 1.0;
/// Time (yr) from the lanes' far ends to the central molecular zone (SB19 Fig. 1).
pub(super) const BAR_LANE_TRANSIT_YR: f64 = 15.7e6;
const BAR_LANE_NEAR_SHARE: f64 = 1.2 / 2.7;
const BAR_LANE_START_PC: f64 = 3000.0;
const BAR_LANE_END_PC: f64 = 200.0;
const BAR_LANE_ATOMIC_MASS: f64 = 1.0e6;
const BAR_LANE_WIDTH_PC: f64 = 75.0;
/// Lanes and arcs end over this length (pc), logistically.
const END_TAPER_PC: f64 = 50.0;

/// A straight lane from `start` to `end` on the mid-plane.
#[derive(Clone, Copy)]
struct Lane {
    start: [f64; 2],
    end: [f64; 2],
}

fn lane(near: bool) -> &'static Lane {
    static LANES: OnceLock<[Lane; 2]> = OnceLock::new();
    let lanes = LANES.get_or_init(|| {
        [1.0, -1.0].map(|s| {
            let (sb, cb) = (sin(BAR_ANGLE), cos(BAR_ANGLE));
            Lane { start: [s * BAR_LANE_START_PC * cb, s * BAR_LANE_START_PC * sb], end: [-s * BAR_LANE_END_PC * sb, s * BAR_LANE_END_PC * cb] }
        })
    });
    &lanes[usize::from(!near)]
}

impl Lane {
    fn length(&self) -> f64 {
        hypot(self.end[0] - self.start[0], self.end[1] - self.start[1])
    }

    /// Mass per unit area (per M☉ per pc of lane) at (x, y): Gaussian across, tapered at the ends.
    fn profile(&self, x: f64, y: f64, width: f64) -> f64 {
        let length = self.length();
        let (ux, uy) = ((self.end[0] - self.start[0]) / length, (self.end[1] - self.start[1]) / length);
        let (dx, dy) = (x - self.start[0], y - self.start[1]);
        let along = dx * ux + dy * uy;
        let across = -dx * uy + dy * ux;
        let ends = logistic(along / END_TAPER_PC) * logistic((length - along) / END_TAPER_PC);
        exp(-0.5 * (across / width) * (across / width)) / (sqrt(TAU) * width) * ends / length
    }

    /// The box the lane's gas lies in.
    fn gas_bounds(&self) -> [f64; 4] {
        self.bounds(5.0 * BAR_LANE_WIDTH_PC + 10.0 * END_TAPER_PC)
    }

    fn bounds(&self, margin: f64) -> [f64; 4] {
        [self.start[0].min(self.end[0]) - margin, self.start[0].max(self.end[0]) + margin, self.start[1].min(self.end[1]) - margin, self.start[1].max(self.end[1]) + margin]
    }
}

/// Molecular hydrogen (M☉) in the near or far lane.
pub(super) fn bar_lane_molecular_mass(near: bool) -> f64 {
    let share = if near { BAR_LANE_NEAR_SHARE } else { 1.0 - BAR_LANE_NEAR_SHARE };
    BAR_LANE_INFLOW * BAR_LANE_TRANSIT_YR * share
}

// ------------------------------------------------------------------------------------------------
// The 3-kpc arms

/// The near and far 3-kpc arms (Dame & Thaddeus 2008, ApJ 683, L143, arXiv:0807.1752, Table 1):
/// arcs of a ring of radius 3.3 kpc (tangent at l = ±23°), with H₂ 4.8 and 3.8×10⁶ M☉ per kpc and
/// H I 1.6 and 0.9×10⁶ M☉ per kpc (near, far), vertical FWHM 101 and 105 pc (H₂) and 138 and 109 pc
/// (H I). Each arc runs from its tangent point across the Sun–centre line to the bar's end on the
/// other side (where the arms attach to the bar), the far arm the mirror of the near one through
/// the centre; that span is a model choice (Dame & Thaddeus trace them over ~20° of longitude). Their
/// radial cross-section is taken as wide as they are thick.
const ARM_RADIUS_PC: f64 = 3300.0 * LENGTH_SCALE;
/// (H₂ per pc, H I per pc, H₂ σ, H I σ) for (near, far): masses per length scale as R₀.
const ARM_NEAR: (f64, f64, f64, f64) = (4.8e3 * LENGTH_SCALE, 1.6e3 * LENGTH_SCALE, 101.0 * LENGTH_SCALE / 2.3548, 138.0 * LENGTH_SCALE / 2.3548);
const ARM_FAR: (f64, f64, f64, f64) = (3.8e3 * LENGTH_SCALE, 0.9e3 * LENGTH_SCALE, 105.0 * LENGTH_SCALE / 2.3548, 109.0 * LENGTH_SCALE / 2.3548);

/// Azimuth span of the near arm: from its tangent point (y < 0) to the bar's near end.
fn arm_span() -> (f64, f64) {
    static TANGENT: OnceLock<f64> = OnceLock::new();
    (-*TANGENT.get_or_init(|| acos(ARM_RADIUS_PC / SOLAR_RADIUS_PC)), BAR_ANGLE)
}

fn arm_parameters(near: bool) -> (f64, f64, f64, f64) {
    if near { ARM_NEAR } else { ARM_FAR }
}

/// Arc length (pc) of either arm.
fn arm_length() -> f64 {
    let (a, b) = arm_span();
    ARM_RADIUS_PC * (b - a)
}

/// Mass per unit area per M☉ per pc of arm at (x, y): Gaussian in radius, tapered at the ends.
fn arm_profile(x: f64, y: f64, near: bool, width: f64) -> f64 {
    let (a, b) = arm_span();
    let mid = 0.5 * (a + b) + if near { 0.0 } else { PI };
    let r = hypot(x, y);
    let mut phi = atan2(y, x) - mid;
    while phi > PI {
        phi -= TAU;
    }
    while phi <= -PI {
        phi += TAU;
    }
    let length = arm_length();
    let along = ARM_RADIUS_PC * phi + 0.5 * length;
    let ends = logistic(along / END_TAPER_PC) * logistic((length - along) / END_TAPER_PC);
    let u = (r - ARM_RADIUS_PC) / width;
    exp(-0.5 * u * u) / (sqrt(TAU) * width) * ends
}

/// Molecular hydrogen (M☉) in the near or far arm.
#[cfg(test)]
fn arm_molecular_mass(near: bool) -> f64 {
    arm_parameters(near).0 * arm_length()
}

// ------------------------------------------------------------------------------------------------
// Zones whose molecular clouds are seeded

/// A zone of the bar region whose **molecular clouds** are seeded from its own surface density
/// (per-zone seeding), rather than from the disc's.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Zone {
    CentralMolecularZone = 1,
    X1Disc = 2,
    NearBarLane = 3,
    FarBarLane = 4,
    NearArm = 5,
    FarArm = 6,
}

impl Zone {
    pub(super) const ALL: [Zone; 6] = [Zone::CentralMolecularZone, Zone::X1Disc, Zone::NearBarLane, Zone::FarBarLane, Zone::NearArm, Zone::FarArm];

    /// Whether the zone is the **central molecular zone**, whose clouds are denser and more turbulent.
    pub fn central(self) -> bool {
        self == Zone::CentralMolecularZone
    }

    /// Seeded molecular hydrogen surface density (M☉ pc⁻²) at (x, y).
    pub(super) fn surface_density(self, x: f64, y: f64) -> f64 {
        match self {
            Zone::CentralMolecularZone => (CMZ_MOLECULAR_MASS - named_hydrogen_mass()) / cmz_area() * cmz_shape(x, y),
            Zone::X1Disc => X1_MOLECULAR_MASS / x1_area() * x1_shape(x, y),
            Zone::NearBarLane | Zone::FarBarLane => {
                let near = self == Zone::NearBarLane;
                bar_lane_molecular_mass(near) * lane(near).profile(x, y, BAR_LANE_WIDTH_PC)
            }
            Zone::NearArm | Zone::FarArm => {
                let near = self == Zone::NearArm;
                let (line_mass, _, sigma, _) = arm_parameters(near);
                line_mass * arm_profile(x, y, near, sigma)
            }
        }
    }

    /// An upper bound on [`Zone::surface_density`].
    pub(super) fn surface_density_bound(self) -> f64 {
        let peak = match self {
            Zone::CentralMolecularZone => (CMZ_MOLECULAR_MASS - named_hydrogen_mass()) / cmz_area() * (1.0 + CMZ_ASYMMETRY),
            Zone::X1Disc => X1_MOLECULAR_MASS / x1_area(),
            Zone::NearBarLane | Zone::FarBarLane => {
                let near = self == Zone::NearBarLane;
                bar_lane_molecular_mass(near) / (lane(near).length() * sqrt(TAU) * BAR_LANE_WIDTH_PC)
            }
            Zone::NearArm | Zone::FarArm => {
                let (line_mass, _, sigma, _) = arm_parameters(self == Zone::NearArm);
                line_mass / (sqrt(TAU) * sigma)
            }
        };
        1.001 * peak
    }

    /// Face-on bounding box `[x_min, x_max, y_min, y_max]` (pc) outside which the zone is empty.
    pub(super) fn bounds(self) -> [f64; 4] {
        match self {
            Zone::CentralMolecularZone => [-CMZ_EXTENT_PC, CMZ_EXTENT_PC, -CMZ_EXTENT_PC, CMZ_EXTENT_PC],
            Zone::X1Disc => [-X1_EXTENT_PC, X1_EXTENT_PC, -X1_EXTENT_PC, X1_EXTENT_PC],
            Zone::NearBarLane | Zone::FarBarLane => lane(self == Zone::NearBarLane).gas_bounds(),
            Zone::NearArm | Zone::FarArm => {
                let r = ARM_RADIUS_PC + 300.0;
                [-r, r, -r, r]
            }
        }
    }

    /// Mean height (pc) and standard deviation (pc) of cloud centres above (x, y), given the gas
    /// mid-plane there.
    pub(super) fn centre_height(self, x: f64, y: f64, midplane_pc: f64) -> (f64, f64) {
        match self {
            Zone::CentralMolecularZone => (midplane_pc, CMZ_MOLECULAR_SIGMA_PC),
            Zone::X1Disc => (x1_plane_height(x, y), x1_sigma_z(X1_MOLECULAR_HEIGHT_PC)),
            Zone::NearBarLane | Zone::FarBarLane => (midplane_pc, X1_MOLECULAR_HEIGHT_PC / SQRT_2),
            Zone::NearArm | Zone::FarArm => (midplane_pc, arm_parameters(self == Zone::NearArm).2),
        }
    }
}

// ------------------------------------------------------------------------------------------------
// Smooth gas of the zones

/// A structure of the bar region's smooth gas: cube averages integrate each only where it lies.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum SmoothPart {
    /// The central molecular zone's and x₁ disc's atomic gas and the Galactic-centre ionised disc.
    Core,
    NearLane,
    FarLane,
    /// The two 3-kpc arms.
    Arms,
}

/// Where a [`SmoothPart`] lies: 0 outside `square` (`[x_min, x_max, y_min, y_max]`) or the galactocentric
/// radii `radii`; radii at which its profile turns, and the length (pc) over which it varies.
pub(super) struct Extent {
    pub square: [f64; 4],
    pub radii: [f64; 2],
    pub breaks: &'static [f64],
    pub scale_pc: f64,
}

impl SmoothPart {
    pub(super) const ALL: [SmoothPart; 4] = [SmoothPart::Core, SmoothPart::NearLane, SmoothPart::FarLane, SmoothPart::Arms];

    pub(super) fn extent(self) -> Extent {
        match self {
            SmoothPart::Core => {
                let r = X1_EXTENT_PC;
                Extent { square: [-r, r, -r, r], radii: [0.0, SQRT_2 * r], breaks: &[75.0, 150.0, 230.0, 320.0, 600.0, 1000.0, 1500.0, 2000.0], scale_pc: 200.0 }
            }
            SmoothPart::NearLane | SmoothPart::FarLane => {
                Extent { square: lane(self == SmoothPart::NearLane).gas_bounds(), radii: [0.0, f64::INFINITY], breaks: &[200.0, 500.0, 1000.0, 1700.0, 2400.0, 3000.0], scale_pc: 100.0 }
            }
            SmoothPart::Arms => {
                let reach = ARM_REACH_SIGMA * ARM_NEAR.3.max(ARM_FAR.3);
                let r = ARM_RADIUS_PC + reach;
                Extent { square: [-r, r, -r, r], radii: [ARM_RADIUS_PC - reach, r], breaks: &[3000.0, 3175.0, 3350.0], scale_pc: 500.0 }
            }
        }
    }

    /// Hydrogen density (cm⁻³) of the part's gas in each phase above (x, y), averaged over heights
    /// [low, high] (pc above the Galactic plane).
    pub(super) fn gas(self, x: f64, y: f64, low: f64, high: f64, midplane_pc: f64) -> PerPhase {
        let (atomic, ionised) = match self {
            SmoothPart::Core => (
                central_zone_atomic(x, y, low, high, midplane_pc) + x1_atomic(x, y, low, high),
                warm_ionised_mean(x, y, low - midplane_pc, high - midplane_pc),
            ),
            SmoothPart::NearLane => (lane_atomic(true, x, y, low, high, midplane_pc), 0.0),
            SmoothPart::FarLane => (lane_atomic(false, x, y, low, high, midplane_pc), 0.0),
            SmoothPart::Arms => {
                let r = hypot(x, y);
                (arm_atomic(true, r, x, y, low, high, midplane_pc) + arm_atomic(false, r, x, y, low, high, midplane_pc), 0.0)
            }
        };
        split_phases(atomic * HYDROGEN_CM2_PER_SOLAR_MASS_PC2 / PC_CM, ionised)
    }
}

/// The bar region's gas by phase, its atomic gas split like the disc's.
fn split_phases(atomic: f64, ionised: f64) -> PerPhase {
    PerPhase([COLD_SHARE * atomic, (1.0 - COLD_SHARE) * atomic, 0.0, ionised, 0.0, 0.0, 0.0])
}

/// Density (H cm⁻³) of each phase of the bar region's own smooth gas above (x, y): every
/// [`SmoothPart`]'s, averaged over heights [low, high] (pc above the Galactic plane).
pub(super) fn smooth_gas(x: f64, y: f64, low: f64, high: f64, midplane_pc: f64) -> PerPhase {
    split_phases(atomic_mean(x, y, low, high, midplane_pc), warm_ionised_mean(x, y, low - midplane_pc, high - midplane_pc))
}

/// A 3-kpc arm's atomic gas ends this many σ from its radius.
const ARM_REACH_SIGMA: f64 = 8.0;

// Each structure's atomic hydrogen (M☉ pc⁻³) above (x, y), averaged over heights [low, high].

fn central_zone_atomic(x: f64, y: f64, low: f64, high: f64, midplane_pc: f64) -> f64 {
    if x.abs() < CMZ_EXTENT_PC && y.abs() < CMZ_EXTENT_PC {
        CMZ_ATOMIC_MASS / cmz_area() * cmz_shape(x, y) * gaussian_mean(low, high, midplane_pc, CMZ_ATOMIC_SIGMA_PC)
    } else {
        0.0
    }
}

fn x1_atomic(x: f64, y: f64, low: f64, high: f64) -> f64 {
    if x.abs() < X1_EXTENT_PC && y.abs() < X1_EXTENT_PC {
        X1_ATOMIC_MASS / x1_area() * x1_shape(x, y) * gaussian_mean(low, high, x1_plane_height(x, y), x1_sigma_z(X1_ATOMIC_HEIGHT_PC))
    } else {
        0.0
    }
}

fn lane_atomic(near: bool, x: f64, y: f64, low: f64, high: f64, midplane_pc: f64) -> f64 {
    let l = lane(near);
    let b = l.gas_bounds();
    if x > b[0] && x < b[1] && y > b[2] && y < b[3] {
        BAR_LANE_ATOMIC_MASS * l.profile(x, y, BAR_LANE_WIDTH_PC) * gaussian_mean(low, high, midplane_pc, X1_ATOMIC_HEIGHT_PC / SQRT_2)
    } else {
        0.0
    }
}

fn arm_atomic(near: bool, r: f64, x: f64, y: f64, low: f64, high: f64, midplane_pc: f64) -> f64 {
    let (_, line_mass, _, sigma) = arm_parameters(near);
    if (r - ARM_RADIUS_PC).abs() < ARM_REACH_SIGMA * sigma {
        line_mass * arm_profile(x, y, near, sigma) * gaussian_mean(low, high, midplane_pc, sigma)
    } else {
        0.0
    }
}

/// Atomic hydrogen density (H cm⁻³) of the zones above (x, y), averaged over heights [low, high]
/// (pc above the Galactic plane), the flat layers centred on the gas mid-plane.
fn atomic_mean(x: f64, y: f64, low: f64, high: f64, midplane_pc: f64) -> f64 {
    let r = hypot(x, y);
    let mut density = central_zone_atomic(x, y, low, high, midplane_pc) + x1_atomic(x, y, low, high); // M☉ pc⁻³
    for near in [true, false] {
        density += lane_atomic(near, x, y, low, high, midplane_pc);
        density += arm_atomic(near, r, x, y, low, high, midplane_pc);
    }
    density * HYDROGEN_CM2_PER_SOLAR_MASS_PC2 / PC_CM
}

/// YMW16's Galactic-centre disc of ionised gas (Yao, Manchester & Wang 2017, ApJ 835, 29, eqs.
/// 13–14): n_GC0 e^{−(R_GC/A_GC)²} sech²((z − z_GC)/H_GC) with n_GC0 = 6.2 cm⁻³, A_GC = 160 pc, H_GC =
/// 35 pc, centred 50 pc toward l = 90° (their +x, the model's +y) and 7 pc below the plane, after the
/// CO of Oka et al. 2012; about 9×10⁵ M☉. Warm ionised gas, at heights [low, high] from the mid-plane.
const GC_IONISED_DENSITY: f64 = 6.2;
const GC_IONISED_RADIUS_PC: f64 = 160.0;
const GC_IONISED_HEIGHT_PC: f64 = 35.0;
const GC_IONISED_CENTRE_PC: (f64, f64) = (50.0, -7.0);

fn warm_ionised_mean(x: f64, y: f64, low: f64, high: f64) -> f64 {
    let r = hypot(x, y - GC_IONISED_CENTRE_PC.0) / GC_IONISED_RADIUS_PC;
    if r > 8.0 {
        return 0.0;
    }
    let z0 = GC_IONISED_CENTRE_PC.1;
    GC_IONISED_DENSITY * exp(-r * r) * sech2_mean(low - z0, high - z0, GC_IONISED_HEIGHT_PC)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// ∫ f dA over a square by 8-point Gauss–Legendre on panels.
    fn area_integral(f: impl Fn(f64, f64) -> f64, bounds: [f64; 4], panels: usize) -> f64 {
        integrate(|x| integrate(|y| f(x, y), bounds[2], bounds[3], panels), bounds[0], bounds[1], panels)
    }

    #[test]
    fn each_zone_holds_its_measured_molecular_mass() {
        let expected = [
            (Zone::CentralMolecularZone, CMZ_MOLECULAR_MASS - named_hydrogen_mass()),
            (Zone::X1Disc, X1_MOLECULAR_MASS),
            (Zone::NearBarLane, bar_lane_molecular_mass(true)),
            (Zone::FarBarLane, bar_lane_molecular_mass(false)),
            (Zone::NearArm, arm_molecular_mass(true)),
            (Zone::FarArm, arm_molecular_mass(false)),
        ];
        for (zone, mass) in expected {
            let got = area_integral(|x, y| zone.surface_density(x, y), zone.bounds(), 160);
            assert!((got / mass - 1.0).abs() < 2e-3, "{zone:?}: {got:e} against {mass:e}");
        }
    }

    #[test]
    fn zone_bounds_hold_their_surface_densities() {
        for zone in Zone::ALL {
            let b = zone.bounds();
            let bound = zone.surface_density_bound();
            for i in 0..=200 {
                for j in 0..=200 {
                    let (x, y) = (b[0] + (b[1] - b[0]) * i as f64 / 200.0, b[2] + (b[3] - b[2]) * j as f64 / 200.0);
                    assert!(zone.surface_density(x, y) <= bound, "{zone:?} at ({x}, {y})");
                }
            }
            // Just outside the box the zone is empty.
            for (x, y) in [(b[0] - 1.0, 0.5 * (b[2] + b[3])), (b[1] + 1.0, 0.5 * (b[2] + b[3])), (0.5 * (b[0] + b[1]), b[2] - 1.0), (0.5 * (b[0] + b[1]), b[3] + 1.0)] {
                assert!(zone.surface_density(x, y) < 1e-6 * bound, "{zone:?} outside its box at ({x}, {y})");
            }
        }
    }

    #[test]
    fn three_quarters_of_the_central_molecular_zone_lies_at_positive_longitude() {
        let b = Zone::CentralMolecularZone.bounds();
        let total = area_integral(cmz_shape, b, 128);
        let positive = area_integral(cmz_shape, [b[0], b[1], 0.0, b[3]], 128);
        assert!((positive / total - 0.75).abs() < 1e-3, "{}", positive / total);
    }

    #[test]
    fn the_x1_disc_is_aligned_to_the_bar_and_holed() {
        let (c, s) = (cos(BAR_ANGLE), sin(BAR_ANGLE));
        let along = |d: f64| x1_shape(d * c, d * s);
        let across = |d: f64| x1_shape(-d * s, d * c);
        assert!(along(0.0) < 1e-10, "hole");
        assert!((along(X1_RING_PC) - 1.0).abs() < 0.05, "ring along the bar: {}", along(X1_RING_PC));
        assert!(along(X1_RING_PC) > 100.0 * across(X1_RING_PC), "elongated along the bar");
        // Holed: at half maximum near F07's hole (0.8 kpc) and outer edge (1.6 kpc), a little closer
        // in face-on than in the tilted plane.
        assert!(along(0.6e3) < 0.5 && along(0.9e3) > 0.5, "hole edge");
        assert!(along(1.3e3) > 0.5 && along(1.5e3) < 0.5, "outer edge");
    }

    #[test]
    fn the_bar_lanes_run_on_the_leading_edges_at_their_own_longitudes() {
        for near in [true, false] {
            let l = lane(near);
            let sign = if near { 1.0 } else { -1.0 };
            for t in [0.0, 0.25, 0.5, 0.75, 1.0] {
                let (x, y) = (l.start[0] + t * (l.end[0] - l.start[0]), l.start[1] + t * (l.end[1] - l.start[1]));
                // Near lane at y > 0 (l > 0), far lane at y < 0.
                assert!(sign * y > 0.0, "near={near} t={t}: ({x}, {y})");
                // On the bar's leading (+minor at the near end) side.
                let minor = -sin(BAR_ANGLE) * x + cos(BAR_ANGLE) * y;
                assert!(sign * minor >= -1e-9, "near={near} t={t}: minor {minor}");
            }
        }
    }

    #[test]
    fn named_clouds_lie_in_front_of_sgr_a_star_at_their_orbital_radii() {
        for c in NAMED_CLOUDS {
            let p = c.centre_pc();
            assert!(p[0] > 0.0, "{} in front", c.name);
            let r = sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
            assert!(r > 50.0 && r < 120.0, "{}: {r}", c.name);
        }
        let norm = cmz_size_mass_norm();
        assert!((6000.0..8500.0).contains(&norm), "{norm}");
    }

    #[test]
    fn gaussian_mean_integrates_to_one() {
        let sigma = 30.0;
        let total = gaussian_mean(-1e4, 1e4, 12.0, sigma) * 2e4;
        assert!((total - 1.0).abs() < 1e-12);
        let left = gaussian_mean(-1e4, 12.0, 12.0, sigma) * (12.0 + 1e4);
        assert!((left - 0.5).abs() < 1e-12);
        // A narrow interval reduces to the density.
        let point = gaussian_mean(40.0, 40.0, 12.0, sigma);
        let narrow = gaussian_mean(40.0 - 1e-3, 40.0 + 1e-3, 12.0, sigma);
        assert!((point / narrow - 1.0).abs() < 1e-8);
    }
}
