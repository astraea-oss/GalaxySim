//! The **interstellar medium**: one scale-consistent continuous function of position (ADR 0004),
//! canonical (ADR 0005), asked through two queries:
//!
//! - [`Medium::sample`]: the mean density of each **gas phase** over a cube of a chosen size;
//! - [`Medium::column`]: the column of each phase, and of hydrogen, along a straight line.
//!
//! Callers never see how the medium is built. Today it holds **cold atomic gas** and **warm atomic
//! gas** as smooth axisymmetric components with a flat mid-plane; later phases, interstellar dust,
//! structure and discrete objects join behind the same two queries.
//!
//! Positions are galactocentric parsecs (the frame of `model::SUN`). Densities count hydrogen nuclei
//! (cm⁻³) and columns count hydrogen nuclei per cm²; masses derived from them are hydrogen only, with
//! helium an explicit ×1.36 for whoever needs it.
//!
//! Atomic gas (Kalberla & Kerp 2009, ARA&A 47, 27, "KK09"; the sources are gathered in
//! `research/gas-phases.md` on branch `research/gas-phases`). Formulas KK09 quote with R₀ = 8.5 kpc
//! are evaluated at the model's R₀ = 8.178 kpc.
//! - Surface density 10 − 9·e^{−(R/1.65 kpc)²} M☉ pc⁻²: about 1 at the centre, rising to a plateau
//!   of 10 by 3.5 kpc (the flat-topped profile of Ferrière 2001, Rev. Mod. Phys. 73, 1031, Fig. 1;
//!   ~1 at the centre to ~10 near 10 kpc in Miville-Deschênes, Murray & Lee 2017, ApJ 834, 57,
//!   §4.2.1; saturation at ~10 for R ≲ 12.5 kpc in KK09 §3.1.3), then 30·e^{−(R−R₀)/3.75 kpc}
//!   where that is smaller (KK09 §3.1.3; Kalberla & Dedes 2008, A&A 487, 951), i.e. beyond
//!   12.3 kpc, joined by a smooth minimum. The rise is a Gaussian rather than a ramp and the join is
//!   smooth so that cube means nest (ADR 0004). About 8.4×10⁹ M☉ inside 35 kpc.
//! - The layer flares by e^{(R−R₀)/9.8 kpc}, KK09 §3.1.4's flare of the half width at half maximum,
//!   softened on the axis and held flat beyond 35 kpc where the fit ends.
//! - By mass, 28% of atomic gas is cold, 20% thermally unstable and 52% warm (Murray et al. 2018,
//!   ApJS 238, 14; arXiv:1806.06065). The six gas phases have no unstable phase, so unstable gas
//!   (250–1000 K) counts as warm atomic gas. The cold share is the same at every radius: Dickey et
//!   al. 2009 (ApJ 693, 1250) find the ratio of 21 cm absorption to emission roughly constant out to
//!   25 kpc, and KK09 §5.2 conclude the cold-to-warm mixture is constant throughout the Galaxy. It
//!   varies with height only, because the cold layer is thinner.
//! - Vertically, at R₀, cold atomic gas (28%) is a two-sided exponential of scale height 150 pc and
//!   the warm disc (62%) one of 400 pc: KK09 §3.2.2's scale heights (exponential per KK09 §5.1,
//!   from Kalberla 2003). KK09 §3.2.2 also give mid-plane densities of 0.3 and 0.1 cm⁻³ for the two,
//!   which imply about half the mass cold and only ~4 M☉ pc⁻² in all; that contradicts both
//!   Murray+18's measured 28% and KK09's own §3.1.3 surface density (Σ = 10, fixed by #37), so the
//!   model keeps the scale heights and drops those densities. The layer's half width at half maximum
//!   then comes out at 160 pc at R₀, against KK09 §3.1.4's 150 pc.
//! - The other 10% of atomic gas (the anomalous or extraplanar share, KK09 §3.1; Kalberla & Dedes
//!   2008) is a warm extraplanar layer, exponential with scale height 1.6 kpc at R₀ (Marasco &
//!   Fraternali 2011, A&A 525, A134; arXiv:1010.3563), who measure this layer directly from its
//!   lagging kinematics. KK09 §3.2.2's faint 4 kpc component (0.001 cm⁻³, about 5% of the column) is
//!   a hydrostatic fit to all high-latitude emission, not the extraplanar layer itself, so it is not
//!   used. KK09 §3.1 note that much of this layer is cold and clumpy; the model counts it as warm
//!   until structure arrives.
//! - Every component flares by the same factor, so the shape is the same at every radius.

use crate::morphology::SOLAR_RADIUS_PC;
use gx_core::quadrature::{GAUSS_LEGENDRE_5, GAUSS_LEGENDRE_8};
use gx_core::units::{HYDROGEN_CM2_PER_SOLAR_MASS_PC2, PC_CM};
use libm::{exp, hypot, sqrt};
use std::ops::{Add, Index, Mul};

/// A **gas phase** the medium holds. Molecular, warm ionised, hot disc and hot halo gas join later.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Phase {
    ColdAtomic,
    WarmAtomic,
}

impl Phase {
    pub const ALL: [Phase; PHASES] = [Phase::ColdAtomic, Phase::WarmAtomic];
}

const PHASES: usize = 2;

/// One value for each gas phase.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PerPhase([f64; PHASES]);

impl PerPhase {
    /// The sum over every phase.
    pub fn total(&self) -> f64 {
        self.0.iter().sum()
    }

    /// Each phase with its value, in the order of [`Phase::ALL`].
    pub fn iter(&self) -> impl Iterator<Item = (Phase, f64)> + '_ {
        Phase::ALL.into_iter().zip(self.0)
    }

    fn add_scaled(&mut self, other: PerPhase, weight: f64) {
        for (a, b) in self.0.iter_mut().zip(other.0) {
            *a += weight * b;
        }
    }

    fn scaled(mut self, weight: f64) -> PerPhase {
        for a in &mut self.0 {
            *a *= weight;
        }
        self
    }
}

impl Add for PerPhase {
    type Output = PerPhase;
    fn add(mut self, other: PerPhase) -> PerPhase {
        self.add_scaled(other, 1.0);
        self
    }
}

impl Mul<f64> for PerPhase {
    type Output = PerPhase;
    fn mul(self, weight: f64) -> PerPhase {
        self.scaled(weight)
    }
}

impl Index<Phase> for PerPhase {
    type Output = f64;
    fn index(&self, phase: Phase) -> &f64 {
        &self.0[phase as usize]
    }
}

/// What the medium is like, averaged over a cube.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct Sample {
    /// Hydrogen nuclei per cm³ in each phase.
    pub density: PerPhase,
}

/// What lies along a line.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct Column {
    /// Hydrogen nuclei per cm² in each phase.
    pub phase: PerPhase,
    /// Hydrogen nuclei per cm² in all phases (N_H).
    pub hydrogen: f64,
}

/// The interstellar medium of one galaxy seed.
#[derive(Clone, Copy, Debug)]
pub struct Medium {
    /// Seeds the structure that later tickets add; the smooth components do not depend on it.
    #[allow(dead_code)]
    seed: u64,
}

const ATOMIC_CENTRE_SURFACE_DENSITY: f64 = 1.0;
/// The inner rise reaches 99% of the plateau by 3.5 kpc: 10 − 9·e^{−(R/1.65 kpc)²}.
const ATOMIC_INNER_RISE_PC: f64 = 1650.0;
const ATOMIC_PLATEAU_SURFACE_DENSITY: f64 = 10.0;
const ATOMIC_OUTER_SURFACE_DENSITY_AT_R0: f64 = 30.0;
const ATOMIC_OUTER_SCALE_LENGTH_PC: f64 = 3750.0;
const ATOMIC_FLARE_SCALE_LENGTH_PC: f64 = 9800.0;
const ATOMIC_FLARE_LIMIT_PC: f64 = 35000.0;
const ATOMIC_FLARE_CORE_PC: f64 = 1000.0;
const SOFT_MIN_POWER: f64 = 20.0;
const COLD_SHARE: f64 = 0.28;
const EXTRAPLANAR_SHARE: f64 = 0.10;
const WARM_DISC_SHARE: f64 = 1.0 - COLD_SHARE - EXTRAPLANAR_SHARE;
const COLD_SCALE_HEIGHT_PC: f64 = 150.0;
const WARM_SCALE_HEIGHT_PC: f64 = 400.0;
const EXTRAPLANAR_SCALE_HEIGHT_PC: f64 = 1600.0;

/// Atomic surface density (M☉ pc⁻², hydrogen) at a galactocentric radius.
fn atomic_surface_density(radius: f64) -> f64 {
    let x = radius / ATOMIC_INNER_RISE_PC;
    let rise = ATOMIC_PLATEAU_SURFACE_DENSITY - ATOMIC_CENTRE_SURFACE_DENSITY;
    let inner = ATOMIC_PLATEAU_SURFACE_DENSITY - rise * exp(-x * x);
    let outer = ATOMIC_OUTER_SURFACE_DENSITY_AT_R0 * exp(-(radius - SOLAR_RADIUS_PC) / ATOMIC_OUTER_SCALE_LENGTH_PC);
    soft_min(inner, outer)
}

/// A smooth minimum of two positive values: (a⁻ᵏ + b⁻ᵏ)^(−1/k). It is within 3.5% of min(a, b) where
/// the two are equal and within 0.1% once they differ by a factor 1.5, and has no kink, so cube
/// averages stay consistent across the change of regime (ADR 0004).
fn soft_min(a: f64, b: f64) -> f64 {
    let (low, high) = if a < b { (a, b) } else { (b, a) };
    low * libm::pow(1.0 + libm::pow(low / high, SOFT_MIN_POWER), -1.0 / SOFT_MIN_POWER)
}

/// The flare is a function of hypot(R, 1 kpc) rather than R, so the layer has no cusp on the axis;
/// it differs from KK09's e^{(R−R₀)/9.8 kpc} by under 1% outside 5 kpc and is exactly 1 at R₀.
fn atomic_flare(radius: f64) -> f64 {
    let soft = |r: f64| hypot(soft_min(r, ATOMIC_FLARE_LIMIT_PC), ATOMIC_FLARE_CORE_PC);
    exp((soft(radius) - soft(SOLAR_RADIUS_PC)) / ATOMIC_FLARE_SCALE_LENGTH_PC)
}

/// Mean over [low, high] of a unit-mass two-sided exponential of scale height h.
fn exponential_mean(low: f64, high: f64, h: f64) -> f64 {
    let width = high - low;
    if width <= 1e-6 * h {
        return exp(-(0.5 * (low + high)).abs() / h) / (2.0 * h);
    }
    let mass = if low >= 0.0 {
        0.5 * (exp(-low / h) - exp(-high / h))
    } else if high <= 0.0 {
        0.5 * (exp(high / h) - exp(low / h))
    } else {
        1.0 - 0.5 * exp(-high / h) - 0.5 * exp(low / h)
    };
    mass / width
}

/// Density of each phase (cm⁻³) at radius R averaged over heights [low, high].
fn vertical_mean(radius: f64, low: f64, high: f64) -> PerPhase {
    let column = atomic_surface_density(radius) * HYDROGEN_CM2_PER_SOLAR_MASS_PC2 / PC_CM;
    let flare = atomic_flare(radius);
    let cold = COLD_SHARE * exponential_mean(low, high, COLD_SCALE_HEIGHT_PC * flare);
    let warm = WARM_DISC_SHARE * exponential_mean(low, high, WARM_SCALE_HEIGHT_PC * flare)
        + EXTRAPLANAR_SHARE * exponential_mean(low, high, EXTRAPLANAR_SCALE_HEIGHT_PC * flare);
    PerPhase([column * cold, column * warm])
}

fn point(p: [f64; 3]) -> PerPhase {
    vertical_mean(hypot(p[0], p[1]), p[2], p[2])
}

/// Horizontal quadrature: a cube's square is first cut into a power-of-two grid of squares no wider
/// than this (pc), the same squares its eight half-size cubes cut theirs into, so no square is wide
/// enough for its quadrature points to miss the disc.
const SAMPLE_GRID_PC: f64 = 51_200.0;
/// Each square is then halved until an 8×8-point Gauss–Legendre rule on it agrees with the same rule
/// on its four quarters to this fraction of the cube's mean density (or of the square's own, where
/// that is larger), phase by phase. The quarters' estimate, which is kept, is far closer still.
const SAMPLE_TOLERANCE: f64 = 1e-10;
const SAMPLE_MAX_DEPTH: u32 = 24;
/// Line panels start at most this long (pc) and split until two halves agree to this fraction.
const LINE_PANEL_PC: f64 = 2000.0;
const LINE_TOLERANCE: f64 = 1e-11;
/// A panel whose column is below this (cm⁻³ pc) is not refined further.
const LINE_FLOOR: f64 = 1e-12;
const LINE_MAX_DEPTH: u32 = 40;

impl Medium {
    pub fn new(galaxy_seed: u64) -> Medium {
        Medium { seed: galaxy_seed }
    }

    /// Mean density of each phase over the axis-aligned cube of side `scale_pc` centred on
    /// `centre_pc` (a point when the scale is 0). The mean over a cube equals the mean of the means
    /// over its eight half-size cubes at every scale: exactly in height, where the profiles are
    /// integrated analytically, and to well within 10⁻⁹ across, where adaptive quadrature holds every
    /// cube to the same tolerance of its own mean.
    pub fn sample(&self, centre_pc: [f64; 3], scale_pc: f64) -> Sample {
        let half = 0.5 * scale_pc.max(0.0);
        if half == 0.0 {
            return Sample { density: point(centre_pc) };
        }
        let (low, high) = (centre_pc[2] - half, centre_pc[2] + half);
        let f = |x: f64, y: f64| vertical_mean(hypot(x, y), low, high);
        let mut grid = 1;
        while scale_pc / grid as f64 > SAMPLE_GRID_PC {
            grid *= 2;
        }
        let side = scale_pc / grid as f64;
        let squares: Vec<Square> = (0..grid * grid)
            .map(|k| Square::new(&f, centre_pc[0] - half + side * (k / grid) as f64, centre_pc[1] - half + side * (k % grid) as f64, side))
            .collect();
        let weight = 1.0 / (grid * grid) as f64;
        let rough = squares.iter().fold(PerPhase::default(), |sum, square| sum + square.fine * weight);
        let density = squares.into_iter().fold(PerPhase::default(), |sum, square| sum + square.refine(&f, rough, 0) * weight);
        Sample { density }
    }

    /// Column of each phase, and of hydrogen, along the straight line between two points: the
    /// integral of the point densities along it.
    pub fn column(&self, from_pc: [f64; 3], to_pc: [f64; 3]) -> Column {
        let d = [to_pc[0] - from_pc[0], to_pc[1] - from_pc[1], to_pc[2] - from_pc[2]];
        let length = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        let mut column = PerPhase::default();
        if length > 0.0 {
            let at = |t: f64| point([from_pc[0] + t * d[0], from_pc[1] + t * d[1], from_pc[2] + t * d[2]]);
            // Break where the line crosses the mid-plane and where it passes closest to the axis.
            let mut breaks = vec![0.0, 1.0];
            if d[2] != 0.0 {
                breaks.push(-from_pc[2] / d[2]);
            }
            let planar = d[0] * d[0] + d[1] * d[1];
            if planar > 0.0 {
                breaks.push(-(from_pc[0] * d[0] + from_pc[1] * d[1]) / planar);
            }
            breaks.retain(|t| (0.0..=1.0).contains(t));
            breaks.sort_by(f64::total_cmp);
            breaks.dedup();
            for pair in breaks.windows(2) {
                let (a, b) = (pair[0], pair[1]);
                let panels = libm::ceil((b - a) * length / LINE_PANEL_PC).max(1.0) as usize;
                for k in 0..panels {
                    let (t0, t1) = (a + (b - a) * k as f64 / panels as f64, a + (b - a) * (k + 1) as f64 / panels as f64);
                    let whole = gauss_panel(&at, t0, t1);
                    column.add_scaled(adaptive(&at, t0, t1, whole, length, 0), length * PC_CM);
                }
            }
        }
        Column { phase: column, hydrogen: column.total() }
    }
}

/// One horizontal square of a cube with the 8×8-point Gauss–Legendre mean of the density over it
/// (`coarse`) and over each of its quarters.
struct Square {
    x: f64,
    y: f64,
    side: f64,
    coarse: PerPhase,
    quarters: [PerPhase; 4],
    /// The mean of the quarters.
    fine: PerPhase,
}

impl Square {
    fn new(f: &impl Fn(f64, f64) -> PerPhase, x: f64, y: f64, side: f64) -> Square {
        Square::with_coarse(f, x, y, side, gauss_square(f, x, y, side))
    }

    fn with_coarse(f: &impl Fn(f64, f64) -> PerPhase, x: f64, y: f64, side: f64, coarse: PerPhase) -> Square {
        let h = 0.5 * side;
        let quarters = [(0.0, 0.0), (h, 0.0), (0.0, h), (h, h)].map(|(dx, dy)| gauss_square(f, x + dx, y + dy, h));
        let fine = quarters.iter().fold(PerPhase::default(), |sum, &q| sum + q * 0.25);
        Square { x, y, side, coarse, quarters, fine }
    }

    /// The mean density over the square, to `SAMPLE_TOLERANCE` of `scale` in every phase. The
    /// result depends only on the square, the density and `scale`, so a cube's estimate is the
    /// mean of its half-size cubes' estimates to within twice the tolerance.
    fn refine(&self, f: &impl Fn(f64, f64) -> PerPhase, scale: PerPhase, depth: u32) -> PerPhase {
        let settled = self.coarse.iter().zip(self.fine.iter()).zip(scale.iter()).all(|(((_, c), (_, q)), (_, s))| (q - c).abs() <= SAMPLE_TOLERANCE * s.max(q.abs()) || q == c);
        if settled || depth >= SAMPLE_MAX_DEPTH {
            return self.fine;
        }
        let h = 0.5 * self.side;
        [(0.0, 0.0), (h, 0.0), (0.0, h), (h, h)].iter().zip(self.quarters).fold(PerPhase::default(), |sum, (&(dx, dy), coarse)| {
            sum + Square::with_coarse(f, self.x + dx, self.y + dy, h, coarse).refine(f, scale, depth + 1) * 0.25
        })
    }
}

/// 8×8-point Gauss–Legendre mean of f over the square with corner (x, y).
fn gauss_square(f: &impl Fn(f64, f64) -> PerPhase, x: f64, y: f64, side: f64) -> PerPhase {
    let h = 0.5 * side;
    let mut sum = PerPhase::default();
    for (u, wu) in GAUSS_LEGENDRE_8 {
        for (v, wv) in GAUSS_LEGENDRE_8 {
            sum.add_scaled(f(x + h * (1.0 + u), y + h * (1.0 + v)), 0.25 * wu * wv);
        }
    }
    sum
}

fn gauss_panel(f: &impl Fn(f64) -> PerPhase, a: f64, b: f64) -> PerPhase {
    let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
    let mut sum = PerPhase::default();
    for (x, w) in GAUSS_LEGENDRE_5 {
        sum.add_scaled(f(mid + half * x), w * half);
    }
    sum
}

/// ∫ f dt over [a, b] given the one-panel estimate, splitting until the halves agree.
fn adaptive(f: &impl Fn(f64) -> PerPhase, a: f64, b: f64, whole: PerPhase, length: f64, depth: u32) -> PerPhase {
    let mid = 0.5 * (a + b);
    let (left, right) = (gauss_panel(f, a, mid), gauss_panel(f, mid, b));
    let mut halves = left;
    halves.add_scaled(right, 1.0);
    let (coarse, fine) = (whole.total() * length, halves.total() * length);
    if depth >= LINE_MAX_DEPTH || (fine - coarse).abs() <= (LINE_TOLERANCE * fine.abs()).max(LINE_FLOOR * (b - a) * length) {
        return halves;
    }
    let mut sum = adaptive(f, a, mid, left, length, depth + 1);
    sum.add_scaled(adaptive(f, mid, b, right, length, depth + 1), 1.0);
    sum
}
