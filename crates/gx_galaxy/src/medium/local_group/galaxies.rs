//! The four **Local Group galaxies** modelled in 3D: the Large and Small Magellanic Clouds,
//! Andromeda and the Triangulum Galaxy. They are diffuse only: smooth stellar light in Landolt U, B
//! and V, atomic, molecular and ionised gas, the interstellar dust in it, and Hα from **seeded** H II
//! regions, a few named giant ones and diffuse ionised gas. There are no star records.
//!
//! **Light.** Each galaxy's light as seen from the Sun is RC3's (de Vaucouleurs et al. 1991) total
//! B magnitude and colours (B_T, (B−V)_T, (U−B)_T) less RC3's Galactic extinction A_g (through the
//! model's own extinction law), at the model's distance; the medium applies Galactic extinction
//! itself. The intrinsic light, before the galaxy's own dust, is that brightened by the model's own
//! internal attenuation of the total, measured from the model ([`INTERNAL_ATTENUATION`]), rather than
//! by RC3's statistical internal correction (0.67 mag in B for Andromeda, against the model's 0.33),
//! so the dust and the light agree. Luminosities are in
//! units of a source of absolute magnitude 0 in each band ("L₀"), so a column of L₀ pc⁻² has
//! surface brightness 21.572 − 2.5 log₁₀ Σ mag arcsec⁻².
//!
//! - Bulges and bars have their own colours; the disc takes the rest of each band. Bulges are an
//!   old population, B−V 0.95 and U−B 0.45 (adopted, typical of early-type galaxies in RC3); bars
//!   have the galaxy's mean colours.
//! - **Colour gradient**: disc scale lengths fall towards redder bands, so discs are bluer outside
//!   (de Jong 1996, A&A 313, 377): the U and B scale lengths are 1.16 and 1.08 × the V one
//!   (adopted), B−V falling 0.08 mag per V scale length.
//!
//! **Shapes** are exponential: discs in radius (sech² in height), bars and spheroids in
//! ellipsoidal radius; rings are Gaussian in radius. Orientations come from published inclinations
//! and position angles of the line of nodes, with the near side given; a bar or an intrinsically
//! elongated disc is placed at the in-plane angle that projects onto its position angle on the sky.
//!
//! **Dust** follows the atomic and molecular gas at the galaxy's measured dust mass (Triangulum's
//! from the medium's Z^1.4 dust-to-gas scaling at Z = 0.5). Its extinction per gram, and its law, are
//! the Galaxy's (`crate::extinction`).
//!
//! **Hα**: the total is Kennicutt & Evans 2012's (ARA&A 50, 531, Table 1) L_Hα = SFR × 10^41.27
//! erg s⁻¹ for the galaxy's star formation rate. 40% is diffuse ionised gas (Kennicutt et al. 1995
//! find 35% and 41% in the LMC and SMC; Thilker et al. 2002 ~40% in M33; Walterbos & Braun 1994
//! ~40% in M31); the rest is in H II regions: the named giants below at their positions in the
//! disc, and **seeded** regions placed like the molecular gas, with luminosities from dN/dL ∝ L⁻²
//! (Kennicutt, Edgar & Hodge 1989, ApJ 337, 761) from 10³⁷ erg s⁻¹ up, until the budget is spent.
//! Each region is a Gaussian with σ = R_S/√5 (the same mean square radius as a uniform sphere of
//! the Strömgren radius R_S at n = 10 cm⁻³, case B, T = 10⁴ K).
//!
//! **Ionised gas** is a thick layer (scale height 1 kpc) holding a quarter of the atomic mass, the
//! Galaxy's own ratio (warm ionised 2×10⁹ to atomic 8×10⁹ M☉, #37); adopted for all four.

use super::SkyBasis;
use super::super::{DEPLETED_DUST_PER_HYDROGEN_G, DEPLETED_HYDROGEN_PER_REDDENING, GAS_PER_HYDROGEN, GAS_TO_DUST_LOCAL};
use crate::extinction::{Band, R_V, relative_extinction};
use crate::model::SUN;
use gx_core::Rng;
use gx_core::quadrature::GAUSS_LEGENDRE_5;
use gx_core::units::{HYDROGEN_CM2_PER_SOLAR_MASS_PC2, HYDROGEN_MASS, PC_CM};
use libm::{cos, erf, exp, log, pow, sin, sqrt};
use std::f64::consts::{PI, SQRT_2};

/// One of the four Local Group galaxies modelled in 3D.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum LocalGroupGalaxy {
    LargeMagellanicCloud,
    SmallMagellanicCloud,
    Andromeda,
    Triangulum,
}

/// The bands the Local Group galaxies' starlight is given in.
pub const STARLIGHT_BANDS: [Band; 3] = [Band::LandoltU, Band::LandoltB, Band::LandoltV];
const BANDS: usize = 3;

impl LocalGroupGalaxy {
    pub const ALL: [LocalGroupGalaxy; 4] =
        [LocalGroupGalaxy::LargeMagellanicCloud, LocalGroupGalaxy::SmallMagellanicCloud, LocalGroupGalaxy::Andromeda, LocalGroupGalaxy::Triangulum];

    /// J2000 right ascension and declination of the centre (degrees) and distance (pc).
    pub(super) fn centre(self) -> (f64, f64, f64) {
        match self {
            // RC3 centre; Pietrzyński et al. 2019 (Nature 567, 200): 49.59 ± 0.54 kpc.
            LocalGroupGalaxy::LargeMagellanicCloud => (80.894_6, -69.756_1, 49_590.0),
            // RC3 centre; Graczyk et al. 2020 (ApJ 904, 13): 62.44 ± 0.94 kpc.
            LocalGroupGalaxy::SmallMagellanicCloud => (13.158_8, -72.800_3, 62_440.0),
            // RC3 centre; Li et al. 2021 (ApJ 920, 84): 761 ± 11 kpc.
            LocalGroupGalaxy::Andromeda => (10.684_8, 41.269_0, 761_000.0),
            // RC3 centre; McConnachie 2012 (from McConnachie et al. 2005): 809 ± 24 kpc.
            LocalGroupGalaxy::Triangulum => (23.462_1, 30.660_3, 809_000.0),
        }
    }

    /// The galaxy's name in McConnachie 2012.
    pub(super) fn catalogue_name(self) -> &'static str {
        match self {
            LocalGroupGalaxy::LargeMagellanicCloud => "LMC",
            LocalGroupGalaxy::SmallMagellanicCloud => "SMC",
            LocalGroupGalaxy::Andromeda => "Andromeda",
            LocalGroupGalaxy::Triangulum => "Triangulum",
        }
    }
}

/// A unit-mass density profile in a galaxy's own frame (pc; z along the disc normal).
#[derive(Clone, Copy, Debug)]
enum Shape {
    /// Exponential in radius (scale length; in-plane axis ratio along `angle` from the line of
    /// nodes), sech² in height.
    Disc { scale_length: f64, scale_height: f64, axis_ratio: f64, angle: f64 },
    /// Gaussian in radius about `radius`, sech² in height.
    Ring { radius: f64, width: f64, scale_height: f64 },
    /// Exponential in ellipsoidal radius with these scale lengths along x, y, z, the x axis turned
    /// by `angle` in the plane.
    Ellipsoid { axes: [f64; 3], angle: f64 },
}

/// sech²(u), without overflow.
fn sech2(u: f64) -> f64 {
    let e = exp(-2.0 * u.abs());
    4.0 * e / ((1.0 + e) * (1.0 + e))
}

fn turn(q: [f64; 3], angle: f64) -> [f64; 3] {
    let (s, c) = (sin(angle), cos(angle));
    [c * q[0] + s * q[1], -s * q[0] + c * q[1], q[2]]
}

fn unturn(q: [f64; 3], angle: f64) -> [f64; 3] {
    turn(q, -angle)
}

/// Lengths (in e-folds or σ) beyond which a profile counts as empty.
const REACH_EFOLDS: f64 = 15.0;
const REACH_SIGMA: f64 = 7.0;

impl Shape {
    fn disc(scale_length: f64, scale_height: f64) -> Shape {
        Shape::Disc { scale_length, scale_height, axis_ratio: 1.0, angle: 0.0 }
    }

    /// Density per pc³ for unit mass at `q`.
    fn density(&self, q: [f64; 3]) -> f64 {
        match *self {
            Shape::Disc { scale_length, scale_height, axis_ratio, angle } => {
                let t = turn(q, angle);
                let r = sqrt(t[0] * t[0] + (t[1] / axis_ratio) * (t[1] / axis_ratio));
                exp(-r / scale_length) * sech2(q[2] / scale_height) / (4.0 * PI * scale_length * scale_length * axis_ratio * scale_height)
            }
            Shape::Ring { radius, width, scale_height } => {
                let r = sqrt(q[0] * q[0] + q[1] * q[1]);
                let w2 = width * width;
                let norm = 2.0 * PI * (w2 * exp(-0.5 * radius * radius / w2) + radius * width * sqrt(0.5 * PI) * (1.0 + erf(radius / (SQRT_2 * width))));
                exp(-0.5 * (r - radius) * (r - radius) / w2) / norm * sech2(q[2] / scale_height) / (2.0 * scale_height)
            }
            Shape::Ellipsoid { axes, angle } => {
                let t = turn(q, angle);
                let m = sqrt((0..3).map(|k| (t[k] / axes[k]) * (t[k] / axes[k])).sum());
                exp(-m) / (8.0 * PI * axes[0] * axes[1] * axes[2])
            }
        }
    }

    /// Distance from the centre beyond which the profile is negligible.
    fn reach(&self) -> f64 {
        match *self {
            Shape::Disc { scale_length, .. } => REACH_EFOLDS * scale_length,
            Shape::Ring { radius, width, scale_height } => (radius + REACH_SIGMA * width).max(REACH_EFOLDS * scale_height),
            Shape::Ellipsoid { axes, .. } => REACH_EFOLDS * axes.iter().cloned().fold(0.0, f64::max),
        }
    }

    /// The shortest length the profile changes over.
    fn thinnest(&self) -> f64 {
        match *self {
            Shape::Disc { scale_length, scale_height, axis_ratio, .. } => scale_height.min(scale_length * axis_ratio),
            Shape::Ring { width, scale_height, .. } => width.min(scale_height),
            Shape::Ellipsoid { axes, .. } => axes.iter().cloned().fold(f64::INFINITY, f64::min),
        }
    }

    /// A random point drawn from the profile.
    fn draw(&self, rng: &mut Rng) -> [f64; 3] {
        let height = |rng: &mut Rng, h: f64| {
            let v = rng.uniform(-1.0, 1.0).clamp(-1.0 + 1e-12, 1.0 - 1e-12);
            0.5 * h * log((1.0 + v) / (1.0 - v))
        };
        match *self {
            Shape::Disc { scale_length, scale_height, axis_ratio, angle } => {
                let r = scale_length * rng.gammavariate(2.0);
                let theta = rng.uniform(0.0, 2.0 * PI);
                unturn([r * cos(theta), axis_ratio * r * sin(theta), height(rng, scale_height)], angle)
            }
            Shape::Ring { radius, width, scale_height } => {
                let r = loop {
                    let r = rng.gauss(radius, width);
                    // Weighted by R for the area: accept in proportion to r / (radius + 7 width).
                    if r > 0.0 && rng.random() * (radius + REACH_SIGMA * width) < r {
                        break r;
                    }
                };
                let theta = rng.uniform(0.0, 2.0 * PI);
                [r * cos(theta), r * sin(theta), height(rng, scale_height)]
            }
            Shape::Ellipsoid { axes, angle } => {
                let m = rng.gammavariate(3.0);
                let z = rng.uniform(-1.0, 1.0);
                let phi = rng.uniform(0.0, 2.0 * PI);
                let s = sqrt(1.0 - z * z);
                unturn([axes[0] * m * s * cos(phi), axes[1] * m * s * sin(phi), axes[2] * m * z], angle)
            }
        }
    }
}

/// A profile holding an amount: a hydrogen mass (M☉), a luminosity (L₀) or an Hα power (erg s⁻¹).
#[derive(Clone, Copy, Debug)]
struct Component {
    shape: Shape,
    amount: f64,
}

/// Stellar light with its own profile in each band.
#[derive(Clone, Copy, Debug)]
struct Stars {
    shapes: [Shape; BANDS],
    light: [f64; BANDS],
}

/// One H II region: a Gaussian of Hα.
#[derive(Clone, Copy, Debug)]
struct Region {
    centre: [f64; 3],
    sigma: f64,
    luminosity: f64,
}

impl Region {
    /// Hα power per cm³ at `p`.
    fn point(&self, p: [f64; 3]) -> f64 {
        let r2: f64 = (0..3).map(|k| (p[k] - self.centre[k]) * (p[k] - self.centre[k])).sum();
        let s2 = self.sigma * self.sigma;
        if r2 > (REACH_SIGMA * REACH_SIGMA) * s2 {
            return 0.0;
        }
        self.luminosity / pow(2.0 * PI * s2, 1.5) * exp(-0.5 * r2 / s2) / (PC_CM * PC_CM * PC_CM)
    }

    /// Hα power per cm² along the segment from `a` (unit direction `u`, `length` pc), and the
    /// distance along it of the point nearest the centre.
    fn column(&self, a: [f64; 3], u: [f64; 3], length: f64) -> (f64, f64) {
        let t0: f64 = (0..3).map(|k| (self.centre[k] - a[k]) * u[k]).sum();
        let foot: [f64; 3] = std::array::from_fn(|k| a[k] + t0 * u[k]);
        let rho2: f64 = (0..3).map(|k| (foot[k] - self.centre[k]) * (foot[k] - self.centre[k])).sum();
        let s2 = self.sigma * self.sigma;
        if rho2 > (REACH_SIGMA * REACH_SIGMA) * s2 || t0 < -REACH_SIGMA * self.sigma || t0 > length + REACH_SIGMA * self.sigma {
            return (0.0, t0);
        }
        let scale = 1.0 / (SQRT_2 * self.sigma);
        let along = 0.5 * (erf((length - t0) * scale) - erf(-t0 * scale));
        (self.luminosity / (2.0 * PI * s2) * exp(-0.5 * rho2 / s2) * along / (PC_CM * PC_CM), t0)
    }
}

/// Densities at a point: atomic, molecular and ionised hydrogen (cm⁻³), dust (g cm⁻³), starlight
/// in each band (L₀ pc⁻³) and diffuse Hα (erg s⁻¹ cm⁻³).
pub(super) type Values = [f64; VALUES];
pub(super) const VALUES: usize = 8;
pub(super) const DUST: usize = 3;
pub(super) const LIGHT: usize = 4;
pub(super) const H_ALPHA: usize = 7;

/// Length (pc → the quantity's own unit) by which a line integral of each value is multiplied.
const COLUMN_UNIT: Values = [PC_CM, PC_CM, PC_CM, PC_CM, 1.0, 1.0, 1.0, PC_CM];

/// One galaxy modelled in 3D.
#[derive(Debug)]
pub(super) struct GalaxyModel {
    pub which: LocalGroupGalaxy,
    pub centre: [f64; 3],
    /// The galaxy's x, y and z axes (z along the disc normal) in the galactocentric frame.
    axes: [[f64; 3]; 3],
    pub reach: f64,
    stars: Vec<Stars>,
    atomic: Vec<Component>,
    molecular: Vec<Component>,
    ionised: Vec<Component>,
    /// Grams of dust per hydrogen nucleus of atomic and molecular gas.
    dust_per_hydrogen_g: f64,
    diffuse_h_alpha: Component,
    regions: Vec<Region>,
    /// The thinnest profile, which sets the shortest line panel.
    thinnest: f64,
    /// Each value at the centre, the scale for "negligible".
    peak: Values,
}

/// Grams of hydrogen nucleus per M☉ of hydrogen: M☉ → hydrogen nuclei is H_PER_SOLAR_MASS.
const HYDROGEN_G: f64 = HYDROGEN_MASS * 1000.0;

/// Extinction (mag) per gram of dust per cm² in each band and in Hα.
fn extinction_per_gram() -> [f64; BANDS + 1] {
    let reddening_per_gram = 1.0 / (DEPLETED_DUST_PER_HYDROGEN_G * DEPLETED_HYDROGEN_PER_REDDENING);
    [
        STARLIGHT_BANDS[0].extinction_per_reddening() * reddening_per_gram,
        STARLIGHT_BANDS[1].extinction_per_reddening() * reddening_per_gram,
        STARLIGHT_BANDS[2].extinction_per_reddening() * reddening_per_gram,
        R_V * relative_extinction(H_ALPHA_UM, R_V) * reddening_per_gram,
    ]
}

/// Reddening E(B−V) per gram of dust per cm².
pub(super) fn reddening_per_gram() -> f64 {
    1.0 / (DEPLETED_DUST_PER_HYDROGEN_G * DEPLETED_HYDROGEN_PER_REDDENING)
}

const H_ALPHA_UM: f64 = 0.656_28;
const MAG_PER_TAU: f64 = 1.085_736_204_758_129_6;

impl GalaxyModel {
    fn local(&self, p: [f64; 3]) -> [f64; 3] {
        let d: [f64; 3] = std::array::from_fn(|k| p[k] - self.centre[k]);
        self.axes.map(|axis| axis[0] * d[0] + axis[1] * d[1] + axis[2] * d[2])
    }

    fn within(&self, p: [f64; 3]) -> bool {
        (0..3).map(|k| (p[k] - self.centre[k]) * (p[k] - self.centre[k])).sum::<f64>() < self.reach * self.reach
    }

    /// Smooth densities at `p` (no H II regions).
    pub(super) fn values(&self, p: [f64; 3]) -> Values {
        let mut v = [0.0; VALUES];
        if !self.within(p) {
            return v;
        }
        let q = self.local(p);
        let gas = |components: &[Component]| components.iter().map(|c| c.amount * c.shape.density(q)).sum::<f64>() * HYDROGEN_CM2_PER_SOLAR_MASS_PC2 / PC_CM;
        v[0] = gas(&self.atomic);
        v[1] = gas(&self.molecular);
        v[2] = gas(&self.ionised);
        v[DUST] = (v[0] + v[1]) * self.dust_per_hydrogen_g;
        for stars in &self.stars {
            for band in 0..BANDS {
                v[LIGHT + band] += stars.light[band] * stars.shapes[band].density(q);
            }
        }
        v[H_ALPHA] = self.diffuse_h_alpha.amount * self.diffuse_h_alpha.shape.density(q) / (PC_CM * PC_CM * PC_CM);
        v
    }

    /// Hα of the H II regions at `p` (erg s⁻¹ cm⁻³).
    pub(super) fn region_h_alpha(&self, p: [f64; 3]) -> f64 {
        if !self.within(p) {
            return 0.0;
        }
        self.regions.iter().map(|r| r.point(p)).sum()
    }
}

/// Line integrals through a set of galaxies, seen from the line's first point.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct LineIntegral {
    pub values: Values,
    /// Starlight in each band and Hα (diffuse plus regions) after the galaxies' own dust.
    pub attenuated_light: [f64; BANDS],
    pub h_alpha: f64,
    pub attenuated_h_alpha: f64,
}

/// Half of a settled panel: its ends (pc along the line) and the densities at its five
/// Gauss–Legendre nodes.
#[derive(Clone, Copy, Debug)]
struct Half {
    a: f64,
    b: f64,
    nodes: [Values; 5],
}

impl Half {
    fn new(f: &impl Fn(f64) -> Values, a: f64, b: f64) -> Half {
        let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
        Half { a, b, nodes: GAUSS_LEGENDRE_5.map(|(x, _)| f(mid + half * x)) }
    }

    fn sum(&self) -> Values {
        let half = 0.5 * (self.b - self.a);
        std::array::from_fn(|k| (0..5).map(|i| GAUSS_LEGENDRE_5[i].1 * half * self.nodes[i][k]).sum())
    }

    /// ∫ dust from the half's start to `t`, through the polynomial through its five nodes.
    fn dust_to(&self, t: f64) -> f64 {
        let x = (2.0 * (t - self.a) / (self.b - self.a) - 1.0).clamp(-1.0, 1.0);
        let weights = cumulative_weights(x);
        0.5 * (self.b - self.a) * (0..5).map(|j| weights[j] * self.nodes[j][DUST]).sum::<f64>()
    }
}

/// ∫₋₁ˣ L_j for the Lagrange basis L_j on the five Gauss–Legendre nodes.
fn cumulative_weights(x: f64) -> [f64; 5] {
    let nodes = GAUSS_LEGENDRE_5.map(|(n, _)| n);
    std::array::from_fn(|j| {
        // Coefficients of L_j(x) = Π_{m≠j} (x − x_m)/(x_j − x_m), lowest power first.
        let mut poly = [0.0; 5];
        poly[0] = 1.0;
        for (degree, m) in (0..5).filter(|&m| m != j).enumerate() {
            let scale = 1.0 / (nodes[j] - nodes[m]);
            for d in (0..=degree + 1).rev() {
                let shifted = if d > 0 { poly[d - 1] } else { 0.0 };
                poly[d] = (shifted - nodes[m] * poly[d]) * scale;
            }
        }
        let antiderivative = |x: f64| (0..5).rev().fold(0.0, |acc, d| acc * x + poly[d] / (d + 1) as f64) * x;
        antiderivative(x) - antiderivative(-1.0)
    })
}

const LINE_TOLERANCE: f64 = 1e-9;
/// A panel whose integral is below this fraction of (peak × length) is not refined further.
const LINE_FLOOR: f64 = 1e-12;
const LINE_MAX_DEPTH: u32 = 30;
/// Largest dust optical depth (B) of a settled half-panel, so attenuation is resolved within it.
const PANEL_TAU: f64 = 0.05;
/// Panels are at least twice the thinnest profile and at most this fraction of the distance from
/// the nearest galaxy centre.
const PANEL_GROWTH: f64 = 0.1;

/// Integrate the smooth densities of `models` along the line from `from` (unit `u`, `length` pc),
/// with each galaxy's H II regions and the attenuation by the galaxies' dust.
pub(super) fn line_integral(models: &[&GalaxyModel], from: [f64; 3], u: [f64; 3], length: f64) -> LineIntegral {
    let at = |t: f64| -> [f64; 3] { std::array::from_fn(|k| from[k] + t * u[k]) };
    let f = |t: f64| {
        let p = at(t);
        let mut v = [0.0; VALUES];
        for m in models {
            let w = m.values(p);
            for k in 0..VALUES {
                v[k] += w[k];
            }
        }
        v
    };
    // The stretches of the line inside each galaxy's reach, merged; breaks at closest approaches.
    let mut stretches: Vec<(f64, f64)> = Vec::new();
    let mut breaks: Vec<f64> = Vec::new();
    for m in models {
        let c: [f64; 3] = std::array::from_fn(|k| m.centre[k] - from[k]);
        let t0: f64 = (0..3).map(|k| c[k] * u[k]).sum();
        let rho2 = (0..3).map(|k| c[k] * c[k]).sum::<f64>() - t0 * t0;
        let half2 = m.reach * m.reach - rho2;
        if half2 <= 0.0 {
            continue;
        }
        let half = sqrt(half2);
        let (a, b) = ((t0 - half).max(0.0), (t0 + half).min(length));
        if a < b {
            stretches.push((a, b));
            if (a..=b).contains(&t0) {
                breaks.push(t0);
            }
        }
    }
    stretches.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut merged: Vec<(f64, f64)> = Vec::new();
    for (a, b) in stretches {
        match merged.last_mut() {
            Some(last) if a <= last.1 => last.1 = last.1.max(b),
            _ => merged.push((a, b)),
        }
    }
    let thinnest = models.iter().map(|m| m.thinnest).fold(f64::INFINITY, f64::min);
    let mut peak = [0.0_f64; VALUES];
    for m in models {
        for k in 0..VALUES {
            peak[k] = peak[k].max(m.peak[k]);
        }
    }
    let kappa = extinction_per_gram().map(|a| a / MAG_PER_TAU);
    // Panel ends: from each stretch's start, steps growing with the distance to the nearest centre.
    let mut halves: Vec<Half> = Vec::new();
    for (a, b) in merged {
        let mut ends = vec![a];
        let mut t = a;
        while t < b {
            let p = at(t);
            let nearest = models.iter().map(|m| sqrt((0..3).map(|k| (p[k] - m.centre[k]) * (p[k] - m.centre[k])).sum::<f64>())).fold(f64::INFINITY, f64::min);
            t = (t + (2.0 * thinnest).max(PANEL_GROWTH * nearest)).min(b);
            ends.push(t);
        }
        ends.extend(breaks.iter().copied().filter(|&x| x > a && x < b));
        ends.sort_by(f64::total_cmp);
        ends.dedup();
        for pair in ends.windows(2) {
            let whole = Half::new(&f, pair[0], pair[1]).sum();
            refine(&f, pair[0], pair[1], whole, &peak, kappa[1], 0, &mut halves);
        }
    }
    // Attenuated light: through each half-panel in order, the optical depth from `from` at each node.
    let mut out = LineIntegral::default();
    let mut tau = [0.0; BANDS + 1];
    let mut starts = Vec::with_capacity(halves.len());
    let node_weights: [[f64; 5]; 5] = std::array::from_fn(|i| cumulative_weights(GAUSS_LEGENDRE_5[i].0));
    for h in &halves {
        starts.push(tau);
        let width = 0.5 * (h.b - h.a);
        for i in 0..5 {
            let dust = width * (0..5).map(|j| node_weights[i][j] * h.nodes[j][DUST]).sum::<f64>() * PC_CM;
            let w = GAUSS_LEGENDRE_5[i].1 * width;
            for band in 0..BANDS {
                out.attenuated_light[band] += w * h.nodes[i][LIGHT + band] * exp(-(tau[band] + kappa[band] * dust));
            }
            out.attenuated_h_alpha += w * h.nodes[i][H_ALPHA] * PC_CM * exp(-(tau[BANDS] + kappa[BANDS] * dust));
        }
        let sum = h.sum();
        for k in 0..VALUES {
            out.values[k] += sum[k] * COLUMN_UNIT[k];
        }
        for (band, t) in tau.iter_mut().enumerate() {
            *t += kappa[band] * sum[DUST] * PC_CM;
        }
    }
    out.h_alpha = out.values[H_ALPHA];
    // H II regions: exact columns, dimmed by the dust in front of their nearest point.
    let tau_h_alpha_at = |t: f64| -> f64 {
        let i = halves.partition_point(|h| h.b <= t);
        match halves.get(i) {
            Some(h) if t >= h.a => starts[i][BANDS] + kappa[BANDS] * h.dust_to(t) * PC_CM,
            _ if i > 0 => starts[i - 1][BANDS] + kappa[BANDS] * halves[i - 1].sum()[DUST] * PC_CM,
            _ => 0.0,
        }
    };
    for m in models {
        for region in &m.regions {
            let (column, t0) = region.column(from, u, length);
            if column > 0.0 {
                out.h_alpha += column;
                out.attenuated_h_alpha += column * exp(-tau_h_alpha_at(t0.clamp(0.0, length)));
            }
        }
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn refine(f: &impl Fn(f64) -> Values, a: f64, b: f64, whole: Values, peak: &Values, kappa_b: f64, depth: u32, out: &mut Vec<Half>) {
    let mid = 0.5 * (a + b);
    let (left, right) = (Half::new(f, a, mid), Half::new(f, mid, b));
    let (ls, rs) = (left.sum(), right.sum());
    let halves: Values = std::array::from_fn(|k| ls[k] + rs[k]);
    let settled = (0..VALUES).all(|k| (halves[k] - whole[k]).abs() <= (LINE_TOLERANCE * halves[k].abs()).max(LINE_FLOOR * peak[k] * (b - a)));
    let thin = kappa_b * ls[DUST].max(rs[DUST]) * PC_CM <= PANEL_TAU;
    if depth >= LINE_MAX_DEPTH || (settled && thin) {
        out.push(left);
        out.push(right);
        return;
    }
    refine(f, a, mid, ls, peak, kappa_b, depth + 1, out);
    refine(f, mid, b, rs, peak, kappa_b, depth + 1, out);
}

// ---------------------------------------------------------------------------------------------
// Building the four galaxies from published numbers.

/// The model's own attenuation (mag) of each galaxy's total U, B and V light by its dust, seen from
/// the Sun: measured by integrating the line query over the galaxy without and with its dust (the
/// test `the_four_galaxies_have_their_published_brightness_colour_and_size` prints it). Re-measure
/// when a galaxy's dust, gas or shape changes.
pub(super) const INTERNAL_ATTENUATION: [[f64; BANDS]; 4] = [
    [0.0535, 0.0469, 0.0374],
    [0.0090, 0.0075, 0.0057],
    [0.373, 0.333, 0.2645],
    [0.127, 0.1127, 0.0909],
];

/// Intrinsic light (L₀) in U, B and V at `distance` (pc) from RC3's observed totals (B_T,
/// (B−V)_T, (U−B)_T, A_g) and the galaxy's internal attenuation.
fn light(rc3: (f64, f64, f64, f64), internal: [f64; BANDS], distance: f64) -> [f64; BANDS] {
    let (b_t, b_minus_v, u_minus_b, a_g) = rc3;
    let reddening = a_g / Band::LandoltB.extinction_per_reddening();
    let observed = [b_t + u_minus_b, b_t, b_t - b_minus_v];
    let modulus = 5.0 * libm::log10(distance) - 5.0;
    std::array::from_fn(|k| pow(10.0, -0.4 * (observed[k] - reddening * STARLIGHT_BANDS[k].extinction_per_reddening() - modulus - internal[k])))
}

/// Disc scale length in U, B and V relative to V (de Jong 1996; adopted).
const DISC_SCALE_BY_BAND: [f64; BANDS] = [1.16, 1.08, 1.0];
/// An old population's colours (B−V, U−B).
const OLD_COLOURS: (f64, f64) = (0.95, 0.45);
const DIFFUSE_H_ALPHA_SHARE: f64 = 0.4;
const IONISED_PER_ATOMIC: f64 = 0.25;
const IONISED_SCALE_HEIGHT_PC: f64 = 1000.0;
/// Kennicutt & Evans 2012: L_Hα (erg s⁻¹) per M☉ yr⁻¹.
const H_ALPHA_PER_SFR: f64 = 1.862_087e41;
/// Case B: Hα photons' power per ionising photon (erg), and α_B (cm³ s⁻¹), at 10⁴ K.
const H_ALPHA_PER_IONISING_PHOTON: f64 = 1.37e-12;
const CASE_B_RECOMBINATION: f64 = 2.59e-13;
const REGION_DENSITY: f64 = 10.0;
const REGION_LUMINOSITY_RANGE: (f64, f64) = (1e37, 3e39);

/// σ (pc) of an H II region of Hα power `luminosity` (erg s⁻¹).
fn region_sigma(luminosity: f64) -> f64 {
    let photons = luminosity / H_ALPHA_PER_IONISING_PHOTON;
    let radius_cm = libm::cbrt(3.0 * photons / (4.0 * PI * REGION_DENSITY * REGION_DENSITY * CASE_B_RECOMBINATION));
    radius_cm / PC_CM / sqrt(5.0)
}

/// Published numbers for one galaxy.
struct Recipe {
    orientation: Orientation,
    /// RC3 B_T, (B−V)_T, (U−B)_T and the Galactic extinction A_g in B.
    rc3: (f64, f64, f64, f64),
    /// V-band shares, shapes and colours (None: the galaxy's mean) of bulges and bars.
    others: Vec<Spheroid>,
    /// The disc's V profile, scaled by band for the colour gradient; None for no disc.
    disc: Option<Shape>,
    atomic: Vec<Component>,
    molecular: Vec<Component>,
    ionised_shape: Shape,
    /// Dust mass (M☉).
    dust: f64,
    /// Star formation rate (M☉ yr⁻¹).
    sfr: f64,
    /// Named H II regions: J2000 (α, δ) in degrees and Hα power (erg s⁻¹).
    named: Vec<(f64, f64, f64)>,
}

/// A bulge or bar: its share of the V light, its shape and its (B−V, U−B), or None for the
/// galaxy's mean colours.
type Spheroid = (f64, Shape, Option<(f64, f64)>);

/// How a galaxy's frame sits on the sky.
enum Orientation {
    /// A disc: position angle of the line of nodes, inclination, position angle of the near side
    /// (all degrees).
    Disc { nodes: f64, inclination: f64, near: f64 },
    /// A body elongated along the line of sight: its x axis on the sky at position angle `sky`,
    /// its z axis (the longest) tilted `tilt` from the line of sight towards +x (+x end nearer).
    Elongated { sky: f64, tilt: f64 },
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

impl Orientation {
    fn axes(&self, sky: &SkyBasis) -> [[f64; 3]; 3] {
        let toward_us = sky.toward.map(|x| -x);
        match *self {
            Orientation::Disc { nodes, inclination, near } => {
                let (si, ci) = (sin(inclination.to_radians()), cos(inclination.to_radians()));
                let x = sky.on_sky(nodes);
                let v = sky.on_sky(near);
                let y: [f64; 3] = std::array::from_fn(|k| ci * v[k] + si * toward_us[k]);
                [x, y, cross(x, y)]
            }
            Orientation::Elongated { sky: pa, tilt } => {
                let (st, ct) = (sin(tilt.to_radians()), cos(tilt.to_radians()));
                let e1 = sky.on_sky(pa);
                let z: [f64; 3] = std::array::from_fn(|k| ct * toward_us[k] + st * e1[k]);
                let x: [f64; 3] = std::array::from_fn(|k| ct * e1[k] - st * toward_us[k]);
                [x, sky.on_sky(pa + 90.0), z]
            }
        }
    }

    /// In-plane angle from the galaxy's x axis of a direction seen at position angle `pa` on the sky.
    fn in_plane(&self, pa: f64) -> f64 {
        match *self {
            Orientation::Disc { nodes, inclination, near } => {
                let delta = (pa - nodes).to_radians();
                // The near side's direction on the sky relative to the line of nodes + 90°.
                let side = sin((near - nodes).to_radians()).signum();
                libm::atan2(side * sin(delta) / cos(inclination.to_radians()), cos(delta))
            }
            Orientation::Elongated { sky, .. } => (pa - sky).to_radians(),
        }
    }
}

fn recipe(which: LocalGroupGalaxy) -> Recipe {
    match which {
        // Geometry: van der Marel & Cioni 2001 (AJ 122, 1807): i = 34.7°, line of nodes PA 122.5°,
        // the NE side nearest; disc scale length 1.3–1.5 kpc and intrinsic ellipticity 0.31 with
        // the outer star counts at PA 189.3° (van der Marel 2001, AJ 122, 1827). The disc is thick
        // (V/σ ≈ 2.9, van der Marel et al. 2002): scale height 0.4 kpc, adopted. Bar along PA 120°
        // (de Vaucouleurs & Freeman 1972), ~3 kpc long, 15% of the light (adopted). Atomic gas
        // 4.41×10⁸ M☉ at 50 kpc (Brüns et al. 2005), molecular 5×10⁷ (Fukui et al. 2008, ApJS 178,
        // 56), dust 7.3×10⁵ (Gordon et al. 2014, ApJ 797, 85); SFR 0.2 M☉ yr⁻¹ (Harris &
        // Zaritsky 2009, AJ 138, 1243). 30 Doradus: 10⁵² ionising photons s⁻¹ (Doran et al.
        // 2013, A&A 558, A134), 60% kept (Pellegrini et al. 2012: ≥ 42% escape luminosity-weighted).
        LocalGroupGalaxy::LargeMagellanicCloud => {
            let orientation = Orientation::Disc { nodes: 122.5, inclination: 34.7, near: 32.5 };
            let disc_angle = orientation.in_plane(189.3);
            let bar_angle = orientation.in_plane(120.0);
            Recipe {
                rc3: (0.91, 0.51, 0.00, 0.27),
                others: vec![(0.15, Shape::Ellipsoid { axes: [700.0, 250.0, 250.0], angle: bar_angle }, None)],
                disc: Some(Shape::Disc { scale_length: 1400.0, scale_height: 400.0, axis_ratio: 0.69, angle: disc_angle }),
                atomic: vec![Component { shape: Shape::disc(2000.0, 180.0), amount: 4.41e8 * (49.59 / 50.0) * (49.59 / 50.0) }],
                molecular: vec![Component { shape: Shape::disc(1400.0, 80.0), amount: 5.0e7 }],
                ionised_shape: Shape::disc(1400.0, IONISED_SCALE_HEIGHT_PC),
                dust: 7.3e5,
                sfr: 0.2,
                named: vec![(84.676, -69.101, 1.0e52 * H_ALPHA_PER_IONISING_PHOTON * 0.6)],
                orientation,
            }
        }
        // An elongated body seen nearly end-on: Graczyk et al. 2020 find its eclipsing binaries
        // spread over 10 kpc in depth, the NE nearer; Subramanian & Subramaniam 2012 (ApJ 744,
        // 128) fit axes 1 : 1.33 : 1.61, the longest near the line of sight. On the sky its
        // shape is RC3's (axis ratio 0.59 at PA 45°). The body (70%) has those axis ratios with
        // the longest tilted 20° from the line of sight (adopted); the bar (30%, adopted) lies
        // along PA 45°. Atomic gas 4.02×10⁸ M☉ at 60 kpc (Brüns et al. 2005), molecular 3×10⁷
        // (Leroy et al. 2007, ApJ 658, 1027, from dust), dust 8.3×10⁴ (Gordon et al. 2014); SFR
        // 0.05 M☉ yr⁻¹ (Wilke et al. 2004, adopted). NGC 346: L_Hα ≈ 5×10³⁸ erg s⁻¹ (adopted).
        LocalGroupGalaxy::SmallMagellanicCloud => Recipe {
            orientation: Orientation::Elongated { sky: 45.0, tilt: 20.0 },
            rc3: (2.70, 0.45, -0.20, 0.18),
            others: vec![
                (0.7, Shape::Ellipsoid { axes: [680.0, 510.0, 820.0], angle: 0.0 }, None),
                (0.3, Shape::Ellipsoid { axes: [880.0, 280.0, 480.0], angle: 0.0 }, None),
            ],
            disc: None,
            atomic: vec![Component { shape: Shape::Ellipsoid { axes: [1600.0, 1300.0, 1800.0], angle: 0.0 }, amount: 4.02e8 * (62.44 / 60.0) * (62.44 / 60.0) }],
            molecular: vec![Component { shape: Shape::Ellipsoid { axes: [700.0, 500.0, 800.0], angle: 0.0 }, amount: 3.0e7 }],
            ionised_shape: Shape::Ellipsoid { axes: [2400.0, 2000.0, 2700.0], angle: 0.0 },
            dust: 8.3e4,
            sfr: 0.05,
            named: vec![(14.771, -72.176, 5.0e38)],
        },
        // Walterbos & Kennicutt 1987 (A&AS 69, 311): i = 77°, PA 38°, the NW side nearest. Disc
        // scale length 5.3 kpc (Courteau et al. 2011, ApJ 739, 20), scale height 0.4 kpc
        // (adopted); bulge 30% of V with R_e ≈ 1 kpc (Courteau et al.), flattening 0.8; boxy bar
        // 5% of V along PA ~50° (Beaton et al. 2007; adopted share). Atomic gas ~5×10⁹ M☉ (4.2
        // Chemin et al. 2009 to 5.2 Braun et al. 2009 ×10⁹) in a ring peaking near 11 kpc;
        // molecular 3.6×10⁸ M☉ in the 10 kpc ring, from 3 to 16 kpc (Nieten et al. 2006, A&A
        // 453, 459); dust 5.4×10⁷ M☉ (Draine et al. 2014, ApJ 780, 172); SFR 0.25 M☉ yr⁻¹
        // (Ford et al. 2013; Tabatabaei & Berkhuijsen 2010: 0.27–0.38).
        LocalGroupGalaxy::Andromeda => {
            let orientation = Orientation::Disc { nodes: 38.0, inclination: 77.0, near: 308.0 };
            let bar_angle = orientation.in_plane(50.0);
            Recipe {
                rc3: (4.36, 0.92, 0.50, 0.33),
                others: vec![
                    (0.30, Shape::Ellipsoid { axes: [550.0, 550.0, 440.0], angle: 0.0 }, Some(OLD_COLOURS)),
                    (0.05, Shape::Ellipsoid { axes: [1500.0, 600.0, 500.0], angle: bar_angle }, Some(OLD_COLOURS)),
                ],
                disc: Some(Shape::disc(5300.0, 400.0)),
                atomic: vec![Component { shape: Shape::Ring { radius: 11_000.0, width: 4000.0, scale_height: 300.0 }, amount: 5.0e9 }],
                molecular: vec![Component { shape: Shape::Ring { radius: 10_000.0, width: 2500.0, scale_height: 100.0 }, amount: 3.6e8 }],
                ionised_shape: Shape::disc(8000.0, IONISED_SCALE_HEIGHT_PC),
                dust: 5.4e7,
                sfr: 0.25,
                named: Vec::new(),
                orientation,
            }
        }
        // Regan & Vogel 1994 (ApJ 434, 536): i = 56°, PA 23° (RC3's too); the near side is
        // taken to the WNW (assumed). Disc scale length 1.8 kpc (adopted, between Regan & Vogel's
        // K band 1.4 and Kent 1987's r band 2.3 kpc at 809 kpc), scale height 0.2 kpc (adopted);
        // nucleus 3% and small bar 2% of V (adopted). Atomic gas 1.4×10⁹ M☉ (Putman et al. 2009,
        // ApJ 703, 1486), flat and extended; molecular 3×10⁸ (Druard et al. 2014, A&A 567, A118);
        // dust from Z^1.4 at Z = 0.5; SFR 0.3 M☉ yr⁻¹ (0.2 Kang et al. 2012 to 0.45 Verley et
        // al. 2009). NGC 604 and NGC 595: L_Hα ≈ 4.5×10³⁹ and 1.5×10³⁹ erg s⁻¹ (adopted).
        LocalGroupGalaxy::Triangulum => {
            let orientation = Orientation::Disc { nodes: 23.0, inclination: 56.0, near: 293.0 };
            let bar_angle = orientation.in_plane(15.0);
            let atomic = 1.4e9;
            let molecular = 3.0e8;
            Recipe {
                rc3: (6.27, 0.55, -0.10, 0.19),
                others: vec![
                    (0.03, Shape::Ellipsoid { axes: [150.0, 150.0, 120.0], angle: 0.0 }, Some(OLD_COLOURS)),
                    (0.02, Shape::Ellipsoid { axes: [400.0, 150.0, 150.0], angle: bar_angle }, None),
                ],
                disc: Some(Shape::disc(1800.0, 200.0)),
                atomic: vec![Component { shape: Shape::disc(7000.0, 250.0), amount: atomic }],
                molecular: vec![Component { shape: Shape::disc(2500.0, 100.0), amount: molecular }],
                ionised_shape: Shape::disc(3000.0, IONISED_SCALE_HEIGHT_PC),
                dust: (atomic + molecular) * GAS_PER_HYDROGEN / GAS_TO_DUST_LOCAL * pow(0.5, 1.4),
                sfr: 0.3,
                named: vec![(23.643, 30.787, 4.5e39), (23.388, 30.692, 1.5e39)],
                orientation,
            }
        }
    }
}

impl GalaxyModel {
    pub(super) fn new(which: LocalGroupGalaxy, galaxy_seed: u64) -> GalaxyModel {
        let r = recipe(which);
        let (ra, dec, distance) = which.centre();
        let sky = SkyBasis::new(ra, dec);
        let centre = sky.at(distance);
        let axes = r.orientation.axes(&sky);
        let total = light(r.rc3, INTERNAL_ATTENUATION[which as usize], distance);
        let (b_minus_v, u_minus_b) = (-2.5 * libm::log10(total[1] / total[2]), -2.5 * libm::log10(total[0] / total[1]));
        let v_total = total[2];
        let mut stars = Vec::new();
        let mut rest = total;
        for &(share, shape, colours) in &r.others {
            let (bv, ub) = colours.unwrap_or((b_minus_v, u_minus_b));
            let v = share * v_total;
            let l = [v * pow(10.0, -0.4 * (bv + ub)), v * pow(10.0, -0.4 * bv), v];
            for band in 0..BANDS {
                rest[band] -= l[band];
            }
            stars.push(Stars { shapes: [shape; BANDS], light: l });
        }
        if let Some(Shape::Disc { scale_length, scale_height, axis_ratio, angle }) = r.disc {
            let shapes = DISC_SCALE_BY_BAND.map(|f| Shape::Disc { scale_length: scale_length * f, scale_height, axis_ratio, angle });
            stars.push(Stars { shapes, light: rest });
        }
        let hydrogen: f64 = r.atomic.iter().chain(&r.molecular).map(|c| c.amount).sum();
        let ionised = vec![Component { shape: r.ionised_shape, amount: IONISED_PER_ATOMIC * r.atomic.iter().map(|c| c.amount).sum::<f64>() }];
        let h_alpha = r.sfr * H_ALPHA_PER_SFR;
        // H II regions: the named ones in the disc (or at the centre's distance), then seeded ones.
        let mut regions = Vec::new();
        for &(ra, dec, luminosity) in &r.named {
            let s = SkyBasis::new(ra, dec);
            let offset: [f64; 3] = std::array::from_fn(|k| centre[k] - SUN[k]);
            let t = match r.orientation {
                Orientation::Disc { .. } => {
                    let normal = axes[2];
                    (0..3).map(|k| offset[k] * normal[k]).sum::<f64>() / (0..3).map(|k| s.toward[k] * normal[k]).sum::<f64>()
                }
                Orientation::Elongated { .. } => (0..3).map(|k| offset[k] * s.toward[k]).sum(),
            };
            regions.push(Region { centre: s.at(t), sigma: region_sigma(luminosity), luminosity });
        }
        let named: f64 = r.named.iter().map(|n| n.2).sum();
        let mut budget = (1.0 - DIFFUSE_H_ALPHA_SHARE) * h_alpha - named;
        let mut rng = Rng::keyed(galaxy_seed, b"local_group_h_ii", &[which as i64]);
        let tracer_total: f64 = r.molecular.iter().map(|c| c.amount).sum();
        let (low, high) = REGION_LUMINOSITY_RANGE;
        while budget > 0.0 {
            let u = rng.random();
            let mut luminosity = 1.0 / (1.0 / low - u * (1.0 / low - 1.0 / high));
            if luminosity > budget {
                luminosity = budget;
            }
            budget -= luminosity;
            let mut pick = rng.random() * tracer_total;
            let tracer = r.molecular.iter().find(|c| {
                pick -= c.amount;
                pick <= 0.0
            });
            let q = tracer.unwrap_or(&r.molecular[0]).shape.draw(&mut rng);
            let p: [f64; 3] = std::array::from_fn(|k| centre[k] + (0..3).map(|i| axes[i][k] * q[i]).sum::<f64>());
            regions.push(Region { centre: p, sigma: region_sigma(luminosity), luminosity });
        }
        let all_shapes = stars.iter().flat_map(|s| s.shapes).chain(r.atomic.iter().chain(&r.molecular).chain(&ionised).map(|c| c.shape));
        let (reach, thinnest) = all_shapes.fold((0.0_f64, f64::INFINITY), |(reach, thin), s| (reach.max(s.reach()), thin.min(s.thinnest())));
        let mut model = GalaxyModel {
            which,
            centre,
            axes,
            reach,
            stars,
            dust_per_hydrogen_g: r.dust / hydrogen * HYDROGEN_G,
            atomic: r.atomic,
            molecular: r.molecular,
            ionised,
            diffuse_h_alpha: Component { shape: r.ionised_shape, amount: DIFFUSE_H_ALPHA_SHARE * h_alpha },
            regions,
            thinnest,
            peak: [0.0; VALUES],
        };
        // "Negligible" is judged against the largest value near the centre.
        let mut peak = [0.0_f64; VALUES];
        for (axis, step) in (0..3).flat_map(|axis| (0..8).map(move |step| (axis, step))) {
            let probe: [f64; 3] = std::array::from_fn(|i| centre[i] + axes[axis][i] * thinnest * step as f64);
            let v = model.values(probe);
            for i in 0..VALUES {
                peak[i] = peak[i].max(v[i]);
            }
        }
        model.peak = peak;
        model
    }
}
