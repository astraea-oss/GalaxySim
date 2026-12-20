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
//! Atomic gas (Kalberla & Kerp 2009, ARA&A 47, 27, "KK09"):
//! - surface density 10 − 9·e^{−(R/1.65 kpc)²} M☉ pc⁻², ~1 at the centre and a plateau of 10 from
//!   3.5 kpc (Ferrière 2001 Fig. 1; Miville-Deschênes et al. 2017 §4.2.1), then 30·e^{−(R−R₀)/3.75 kpc}
//!   where that is smaller (KK09 §3.1.3), i.e. beyond 12.3 kpc, joined by a smooth minimum; about
//!   8.4×10⁹ M☉ inside 35 kpc;
//! - the layer's half width at half maximum flares as 0.15 kpc·e^{(R−R₀)/9.8 kpc} (KK09 §3.1.4),
//!   softened on the axis and held flat beyond 35 kpc where the fit ends;
//! - by mass 28% cold, 20% thermally unstable and 52% warm (Murray et al. 2018, ApJS 238, 14;
//!   arXiv:1806.06065). The six-phase model has no unstable phase, so unstable gas (250–1000 K) is
//!   counted as warm atomic gas;
//! - vertically, cold gas (28% of the mass) is a Gaussian of σ 87.5 pc at R₀ and the warm disc (62%)
//!   a Gaussian 400/150 times wider (KK09 §3.2 cold and warm scale heights); the other 10% (KK09;
//!   Kalberla & Dedes 2008) is warm extraplanar gas, an exponential of scale height 1.6 kpc at R₀ (Marasco &
//!   Fraternali 2011, A&A 525, A134; arXiv:1010.3563). σ 87.5 pc makes the whole layer's HWHM 150 pc
//!   at R₀. Every component flares by the same factor, so the shape is the same at every radius.

use crate::morphology::SOLAR_RADIUS_PC;
use gx_core::units::{M_SUN, PC};
use libm::{erf, erfc, exp, hypot, sqrt};
use std::ops::Index;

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
    pub fn total(&self) -> f64 {
        self.0.iter().sum()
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

const PC_CM: f64 = PC * 100.0;
/// Mean mass of a hydrogen atom (1.00794 u), kg.
pub const HYDROGEN_MASS_KG: f64 = 1.673_557_5e-27;
/// Hydrogen nuclei per cm² in a column of 1 M☉ pc⁻².
const SOLAR_MASS_PER_PC2_CM2: f64 = M_SUN / HYDROGEN_MASS_KG / (PC_CM * PC_CM);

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
const COLD_SIGMA_PC: f64 = 87.4745;
const WARM_SIGMA_PC: f64 = COLD_SIGMA_PC * (400.0 / 150.0);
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

/// Mean over [low, high] of a unit-mass Gaussian of width σ centred on z = 0.
fn gaussian_mean(low: f64, high: f64, sigma: f64) -> f64 {
    let width = high - low;
    if width <= 1e-6 * sigma {
        let z = 0.5 * (low + high) / sigma;
        return exp(-0.5 * z * z) / (sqrt(2.0 * std::f64::consts::PI) * sigma);
    }
    let (a, b) = (low / (sigma * std::f64::consts::SQRT_2), high / (sigma * std::f64::consts::SQRT_2));
    let mass = if a >= 0.0 {
        0.5 * (erfc(a) - erfc(b))
    } else if b <= 0.0 {
        0.5 * (erfc(-b) - erfc(-a))
    } else {
        0.5 * (erf(b) - erf(a))
    };
    mass / width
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
    let column = atomic_surface_density(radius) * SOLAR_MASS_PER_PC2_CM2 / PC_CM;
    let flare = atomic_flare(radius);
    let cold = COLD_SHARE * gaussian_mean(low, high, COLD_SIGMA_PC * flare);
    let warm = WARM_DISC_SHARE * gaussian_mean(low, high, WARM_SIGMA_PC * flare)
        + EXTRAPLANAR_SHARE * exponential_mean(low, high, EXTRAPLANAR_SCALE_HEIGHT_PC * flare);
    PerPhase([column * cold, column * warm])
}

fn point(p: [f64; 3]) -> PerPhase {
    vertical_mean(hypot(p[0], p[1]), p[2], p[2])
}

/// Gauss–Legendre nodes and weights on [−1, 1].
const GAUSS_4: [(f64, f64); 4] = [
    (-0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
    (-0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
    (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
    (0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
];
const GAUSS_5: [(f64, f64); 5] = [
    (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
    (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (0.0, 0.568_888_888_888_888_9),
    (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (0.906_179_845_938_664, 0.236_926_885_056_189_1),
];

/// Horizontal quadrature cells are at most this wide (pc) and number a power of two per side, so a
/// cube's cells are exactly the union of its eight half-size cubes' cells.
const SAMPLE_CELL_PC: f64 = 100.0;
const SAMPLE_MAX_CELLS: usize = 256;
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
    /// over its eight half-size cubes.
    pub fn sample(&self, centre_pc: [f64; 3], scale_pc: f64) -> Sample {
        let half = 0.5 * scale_pc.max(0.0);
        if half == 0.0 {
            return Sample { density: point(centre_pc) };
        }
        let (low, high) = (centre_pc[2] - half, centre_pc[2] + half);
        let mut cells = 1;
        while cells < SAMPLE_MAX_CELLS && scale_pc / cells as f64 > SAMPLE_CELL_PC {
            cells *= 2;
        }
        let side = scale_pc / cells as f64;
        let mut density = PerPhase::default();
        for i in 0..cells {
            let x0 = centre_pc[0] - half + side * (i as f64 + 0.5);
            for j in 0..cells {
                let y0 = centre_pc[1] - half + side * (j as f64 + 0.5);
                for (u, wu) in GAUSS_4 {
                    for (v, wv) in GAUSS_4 {
                        let radius = hypot(x0 + 0.5 * side * u, y0 + 0.5 * side * v);
                        density.add_scaled(vertical_mean(radius, low, high), 0.25 * wu * wv);
                    }
                }
            }
        }
        Sample { density: density.scaled(1.0 / (cells * cells) as f64) }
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

fn gauss_panel(f: &impl Fn(f64) -> PerPhase, a: f64, b: f64) -> PerPhase {
    let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
    let mut sum = PerPhase::default();
    for (x, w) in GAUSS_5 {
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
