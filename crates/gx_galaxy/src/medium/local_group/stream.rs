//! The **Magellanic Stream** (`GLOSSARY.md`): the trailing Stream, the Magellanic Bridge and the
//! Leading Arm, as **warm atomic gas** and ionised gas along their measured path.
//!
//! Each part is a chain of isotropic Gaussian beads, spaced at most half the narrowest width apart
//! so the chain is a smooth tube (ripple below 10⁻¹⁵). A Gaussian's density at a point, its mean
//! over a cube and its column along a line are all closed forms, so every query is exact and the
//! cube means nest exactly (ADR 0004). Beads are cut off beyond 8σ (a share of 10⁻¹⁴ of their gas).
//!
//! **Masses** (hydrogen only, at 55 kpc as the sources quote them):
//! - **Atomic**: Brüns et al. 2005 (A&A 432, 45, Table 3): Stream I–IV plus the Interface Region
//!   2.74×10⁸ M☉, Bridge 1.84×10⁸, Leading Arm I–III 3.0×10⁷; 4.87×10⁸ in all.
//! - **Ionised**: Fox et al. 2014 (ApJ 787, 147, §5): 9.5×10⁸ M☉ on the 21 cm-bright sightlines
//!   and 5.5×10⁸ off them, 2.0×10⁹ with the atomic gas; the Stream alone 1.0×10⁹ with its atomic
//!   gas, so 7.3×10⁸ ionised. The other 7.7×10⁸ (Bridge, Leading Arm and the LMC's halo) is shared
//!   between the Bridge and the Leading Arm in proportion to their atomic gas. Each part's ionised
//!   gas is a core as wide as its atomic gas holding the on-sightline share (9.5 of 15) and an
//!   envelope 12° wide (σ) holding the rest, which covers Fox's ~11 000 deg² cross-section.
//!
//! **Path**, in the Magellanic Stream coordinates (L_MS, B_MS) of Nidever, Majewski & Butler
//! Burton 2008 (ApJ 679, 432; pole at (l, b) = (188.5°, −7.5°)), at 55 kpc as Fox et al. assume
//! (tidal models put the tip at 100–150 kpc; the masses would grow as d², §5):
//! - the Stream along B_MS = 0 from L_MS = −5° to −140° (Nidever et al. 2010, ApJ 723, 1618: at
//!   least 140° long), its atomic gas per degree falling as e^{L_MS/19.3°} (their fit to the column
//!   integrated across the Stream) and its ionised gas even along it (Fox et al. find the ionised
//!   column on the Stream barely depends on the atomic column);
//! - the Bridge straight from the SMC to the LMC, at their distances, from 2 kpc out of the SMC's
//!   centre to 4 kpc short of the LMC's, roughly where Brüns et al. 2005 divide the Bridge's gas
//!   from the Clouds' (adopted), so it does not double the Clouds' own gas;
//! - the Leading Arm, about even in column along it (Nidever et al. 2010, §4), through the
//!   on-Arm sightlines of Fox et al. 2014 Table 1 at (L_MS, B_MS) = (54.7°, −11.1°),
//!   (77.9°, 22.2°) and (88.4°, 24.8°).
//!
//! **Widths** (σ): 2.5° for the Stream and Leading Arm, which puts the Stream's 21 cm columns on
//! Fox et al.'s sightlines (Brüns et al.'s cross-section, 2 701 deg² above ~2×10¹⁸ cm⁻², over
//! ~200°), and 1.5° for the narrower Bridge.
//!
//! **Interstellar dust**: the dust per H of warm atomic gas scaled by Z^1.4, as the
//! medium's own gas-to-dust ratio goes (Z^−1.4), which also gives the measured ratios of the LMC and SMC
//! (Roman-Duval et al. 2014: ×2.7 and ×9 the Galaxy's at Z = 0.5 and 0.2); ionised gas carries a
//! third of that (West, Gaensler & Miville-Deschênes 2023). Metallicity is 0.1 solar for the
//! Stream (Fox et al. 2013, ApJ 772, 110) and the Bridge (Lehner et al. 2008, ApJ 678, 219), and
//! 0.3 for the Leading Arm (0.2–0.4: Lu et al. 1998; Sembach et al. 2001).

use super::super::{DUST_PER_HYDROGEN, Phase};
use super::{SkyBasis, galaxies::LocalGroupGalaxy};
use crate::model::SUN;
use gx_core::units::{HYDROGEN_CM2_PER_SOLAR_MASS_PC2, PC_CM};
use libm::{cos, erf, erfc, exp, pow, sin, sqrt};
use std::f64::consts::{PI, SQRT_2};

/// A part of the **Magellanic Stream** (`GLOSSARY.md`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum StreamPart {
    Stream,
    Bridge,
    LeadingArm,
}

impl StreamPart {
    pub const ALL: [StreamPart; 3] = [StreamPart::Stream, StreamPart::Bridge, StreamPart::LeadingArm];
}

/// Gas and the interstellar dust it carries (dust in H nuclei of fully depleted gas at R₀, like
/// the medium's own quadratures), as densities (cm⁻³) or columns (cm⁻²).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(in crate::medium) struct StreamGas {
    pub atomic: f64,
    pub ionised: f64,
    pub atomic_dust: f64,
    pub ionised_dust: f64,
}

/// Galactic unit vectors of the Magellanic Stream axes (rows: L_MS = 0, L_MS = 90°, the pole).
/// The pole is Nidever et al. 2008's; the zero of L_MS is fitted to the 69 (l, b, L_MS, B_MS)
/// pairs of Fox et al. 2014 Table 1 (largest residual 0.01°).
const MAGELLANIC_AXES: [[f64; 3]; 3] = [
    [0.194_138_863_4, -0.821_612_726_9, -0.535_968_869_1],
    [-0.028_696_893_4, -0.550_886_759_8, 0.834_086_486_0],
    [-0.980_554_225_9, -0.146_547_960_8, -0.130_526_262_2],
];

const STREAM_DISTANCE_PC: f64 = 55_000.0;
const STREAM_LENGTH_DEG: (f64, f64) = (-5.0, -140.0);
const STREAM_DECLINE_DEG: f64 = 19.3;
const STREAM_ATOMIC: f64 = 2.74e8;
const STREAM_IONISED: f64 = 7.3e8;
const BRIDGE_ATOMIC: f64 = 1.84e8;
const LEADING_ARM_ATOMIC: f64 = 3.0e7;
/// Fox et al. 2014's ionised gas outside the Stream, shared by the Bridge and the Leading Arm.
const OTHER_IONISED: f64 = 1.5e9 - STREAM_IONISED;
/// The on-sightline share of the ionised gas (Fox et al. 2014: 9.5 of 9.5 + 5.5 × 10⁸ M☉).
const IONISED_CORE_SHARE: f64 = 9.5 / 15.0;
const ENVELOPE_WIDTH_DEG: f64 = 12.0;
const STREAM_WIDTH_DEG: f64 = 2.5;
const BRIDGE_WIDTH_DEG: f64 = 1.5;
/// The Bridge starts this far (pc) from the SMC's centre and ends this far from the LMC's.
const BRIDGE_TRIM_PC: (f64, f64) = (2000.0, 4000.0);
/// Leading Arm path nodes (L_MS, B_MS) in degrees, from the LMC through Fox et al.'s sightlines.
const LEADING_ARM_PATH: [(f64, f64); 6] = [(5.0, -3.0), (25.0, -10.0), (54.7, -11.1), (68.0, 5.0), (77.9, 22.2), (88.4, 24.8)];
const STREAM_METALLICITY: f64 = 0.1;
const BRIDGE_METALLICITY: f64 = 0.1;
const LEADING_ARM_METALLICITY: f64 = 0.3;
const DUST_METALLICITY_POWER: f64 = 1.4;
const IONISED_DUST_SHARE: f64 = 1.0 / 3.0;
/// Beads are spaced at most this fraction of the narrowest width.
const BEAD_SPACING: f64 = 0.5;
/// Beads contribute nothing beyond this many σ.
const CUTOFF_SIGMA: f64 = 8.0;

/// One Gaussian: centre (pc), width σ (pc) and hydrogen mass (M☉).
#[derive(Clone, Copy, Debug)]
struct Gaussian {
    centre: [f64; 3],
    sigma: f64,
    mass: f64,
}

/// ½[erf(b) − erf(a)] without cancellation in the tails.
fn erf_half_difference(a: f64, b: f64) -> f64 {
    0.5 * if a >= 0.0 {
        erfc(a) - erfc(b)
    } else if b <= 0.0 {
        erfc(-b) - erfc(-a)
    } else {
        erf(b) - erf(a)
    }
}

fn distance2(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|k| (a[k] - b[k]) * (a[k] - b[k])).sum()
}

impl Gaussian {
    fn cutoff2(&self) -> f64 {
        (CUTOFF_SIGMA * self.sigma) * (CUTOFF_SIGMA * self.sigma)
    }

    /// Hydrogen nuclei per cm³ at `p`.
    fn point(&self, p: [f64; 3]) -> f64 {
        let r2 = distance2(p, self.centre);
        if r2 > self.cutoff2() {
            return 0.0;
        }
        let s2 = self.sigma * self.sigma;
        self.mass * HYDROGEN_CM2_PER_SOLAR_MASS_PC2 / (pow(2.0 * PI * s2, 1.5) * PC_CM) * exp(-0.5 * r2 / s2)
    }

    /// Mean hydrogen nuclei per cm³ over the cube of side `side` centred on `c`.
    fn cube(&self, c: [f64; 3], side: f64) -> f64 {
        let half = 0.5 * side;
        let nearest: [f64; 3] = std::array::from_fn(|k| self.centre[k].clamp(c[k] - half, c[k] + half));
        if distance2(nearest, self.centre) > self.cutoff2() {
            return 0.0;
        }
        let scale = 1.0 / (SQRT_2 * self.sigma);
        let fraction: f64 = (0..3).map(|k| erf_half_difference((c[k] - half - self.centre[k]) * scale, (c[k] + half - self.centre[k]) * scale)).product();
        self.mass * HYDROGEN_CM2_PER_SOLAR_MASS_PC2 * fraction / (side * side * side * PC_CM)
    }

    /// Hydrogen nuclei per cm² along the segment from `a` with unit direction `u` and `length` pc.
    fn column(&self, a: [f64; 3], u: [f64; 3], length: f64) -> f64 {
        let t0 = (0..3).map(|k| (self.centre[k] - a[k]) * u[k]).sum::<f64>();
        let closest: [f64; 3] = std::array::from_fn(|k| a[k] + t0.clamp(0.0, length) * u[k]);
        if distance2(closest, self.centre) > self.cutoff2() {
            return 0.0;
        }
        let foot: [f64; 3] = std::array::from_fn(|k| a[k] + t0 * u[k]);
        let (rho2, s2) = (distance2(foot, self.centre), self.sigma * self.sigma);
        let scale = 1.0 / (SQRT_2 * self.sigma);
        self.mass * HYDROGEN_CM2_PER_SOLAR_MASS_PC2 / (2.0 * PI * s2) * exp(-0.5 * rho2 / s2) * erf_half_difference(-t0 * scale, (length - t0) * scale)
    }
}

/// One bead: the atomic gas, the ionised core and the ionised envelope around one path point.
#[derive(Clone, Copy, Debug)]
struct Bead {
    atomic: Gaussian,
    core: Gaussian,
    envelope: Gaussian,
    /// Dust per H of the bead's atomic gas, in units of fully depleted gas at R₀.
    dust_per_hydrogen: f64,
}

impl Bead {
    fn gas(&self, f: impl Fn(&Gaussian) -> f64) -> StreamGas {
        let (atomic, ionised) = (f(&self.atomic), f(&self.core) + f(&self.envelope));
        StreamGas { atomic, ionised, atomic_dust: atomic * self.dust_per_hydrogen, ionised_dust: ionised * self.dust_per_hydrogen * IONISED_DUST_SHARE }
    }
}

impl std::ops::AddAssign for StreamGas {
    fn add_assign(&mut self, other: StreamGas) {
        self.atomic += other.atomic;
        self.ionised += other.ionised;
        self.atomic_dust += other.atomic_dust;
        self.ionised_dust += other.ionised_dust;
    }
}

/// Unit vector in the galactocentric frame towards Magellanic Stream coordinates (degrees).
fn magellanic_direction(l_ms: f64, b_ms: f64) -> [f64; 3] {
    let (l, b) = (l_ms.to_radians(), b_ms.to_radians());
    let m = [cos(b) * cos(l), cos(b) * sin(l), sin(b)];
    let g: [f64; 3] = std::array::from_fn(|k| (0..3).map(|i| MAGELLANIC_AXES[i][k] * m[i]).sum());
    [-g[0], g[1], g[2]]
}

fn from_sun(direction: [f64; 3], distance: f64) -> [f64; 3] {
    std::array::from_fn(|k| SUN[k] + distance * direction[k])
}

/// The Magellanic Stream: its beads, and each part's range of beads.
#[derive(Debug)]
pub(in crate::medium) struct MagellanicStream {
    beads: Vec<Bead>,
    parts: [(StreamPart, std::ops::Range<usize>); 3],
}

/// A path through 3D: points at even steps, each with the relative weight of gas there.
struct Path {
    points: Vec<[f64; 3]>,
    weights: Vec<f64>,
}

impl Path {
    /// Even steps no longer than `step` pc along a polyline of `nodes`, weighted by `weight(s)`
    /// at arc length s (pc).
    fn polyline(nodes: &[[f64; 3]], step: f64, weight: impl Fn(f64) -> f64) -> Path {
        let lengths: Vec<f64> = nodes.windows(2).map(|w| sqrt(distance2(w[0], w[1]))).collect();
        let total: f64 = lengths.iter().sum();
        let n = libm::ceil(total / step).max(1.0) as usize;
        let mut points = Vec::with_capacity(n + 1);
        let mut weights = Vec::with_capacity(n + 1);
        for i in 0..=n {
            let mut s = total * i as f64 / n as f64;
            let arc = s;
            let mut k = 0;
            while k + 1 < lengths.len() && s > lengths[k] {
                s -= lengths[k];
                k += 1;
            }
            let t = if lengths[k] > 0.0 { (s / lengths[k]).min(1.0) } else { 0.0 };
            points.push(std::array::from_fn(|j| nodes[k][j] + t * (nodes[k + 1][j] - nodes[k][j])));
            // Trapezoid weights so a constant weight spreads gas evenly along the path.
            let end = if i == 0 || i == n { 0.5 } else { 1.0 };
            weights.push(end * weight(arc));
        }
        Path { points, weights }
    }
}

impl MagellanicStream {
    /// Built from the centres and distances of the two Clouds.
    pub(in crate::medium) fn new(lmc: [f64; 3], smc: [f64; 3]) -> MagellanicStream {
        let deg = STREAM_DISTANCE_PC * PI / 180.0;
        let mut beads = Vec::new();
        let mut add = |path: Path, sigma: f64, atomic: f64, ionised: f64, metallicity: f64| {
            let start = beads.len();
            let total: f64 = path.weights.iter().sum();
            let even = 1.0 / path.points.len() as f64;
            let dust_per_hydrogen = DUST_PER_HYDROGEN[Phase::WarmAtomic as usize] * pow(metallicity, DUST_METALLICITY_POWER);
            for (point, weight) in path.points.into_iter().zip(path.weights) {
                let gaussian = |sigma: f64, mass: f64| Gaussian { centre: point, sigma, mass };
                beads.push(Bead {
                    atomic: gaussian(sigma, atomic * weight / total),
                    core: gaussian(sigma, ionised * IONISED_CORE_SHARE * even),
                    envelope: gaussian(ENVELOPE_WIDTH_DEG * deg, ionised * (1.0 - IONISED_CORE_SHARE) * even),
                    dust_per_hydrogen,
                });
            }
            start..beads.len()
        };
        let stream_nodes: Vec<[f64; 3]> = (0..=27)
            .map(|k| {
                let l = STREAM_LENGTH_DEG.0 + (STREAM_LENGTH_DEG.1 - STREAM_LENGTH_DEG.0) * k as f64 / 27.0;
                from_sun(magellanic_direction(l, 0.0), STREAM_DISTANCE_PC)
            })
            .collect();
        let stream_step = BEAD_SPACING * STREAM_WIDTH_DEG * deg;
        let stream = Path::polyline(&stream_nodes, stream_step, |arc| exp(-(arc / deg) / STREAM_DECLINE_DEG));
        let stream_range = add(stream, STREAM_WIDTH_DEG * deg, STREAM_ATOMIC, STREAM_IONISED, STREAM_METALLICITY);
        let other_atomic = BRIDGE_ATOMIC + LEADING_ARM_ATOMIC;
        let span = sqrt(distance2(smc, lmc));
        let along = |d: f64| -> [f64; 3] { std::array::from_fn(|k| smc[k] + (lmc[k] - smc[k]) * d / span) };
        let bridge_ends = [along(BRIDGE_TRIM_PC.0), along(span - BRIDGE_TRIM_PC.1)];
        let bridge = Path::polyline(&bridge_ends, BEAD_SPACING * BRIDGE_WIDTH_DEG * deg, |_| 1.0);
        let bridge_range = add(bridge, BRIDGE_WIDTH_DEG * deg, BRIDGE_ATOMIC, OTHER_IONISED * BRIDGE_ATOMIC / other_atomic, BRIDGE_METALLICITY);
        let arm_nodes: Vec<[f64; 3]> = LEADING_ARM_PATH.iter().map(|&(l, b)| from_sun(magellanic_direction(l, b), STREAM_DISTANCE_PC)).collect();
        let arm = Path::polyline(&arm_nodes, stream_step, |_| 1.0);
        let arm_range = add(arm, STREAM_WIDTH_DEG * deg, LEADING_ARM_ATOMIC, OTHER_IONISED * LEADING_ARM_ATOMIC / other_atomic, LEADING_ARM_METALLICITY);
        MagellanicStream { beads, parts: [(StreamPart::Stream, stream_range), (StreamPart::Bridge, bridge_range), (StreamPart::LeadingArm, arm_range)] }
    }

    /// Built at the catalogued centres of the Clouds.
    pub(in crate::medium) fn at_the_clouds() -> MagellanicStream {
        let centre = |g: LocalGroupGalaxy| {
            let (ra, dec, d) = g.centre();
            SkyBasis::new(ra, dec).at(d)
        };
        MagellanicStream::new(centre(LocalGroupGalaxy::LargeMagellanicCloud), centre(LocalGroupGalaxy::SmallMagellanicCloud))
    }

    fn sum(&self, f: impl Fn(&Gaussian) -> f64) -> StreamGas {
        let mut gas = StreamGas::default();
        for bead in &self.beads {
            gas += bead.gas(&f);
        }
        gas
    }

    pub(in crate::medium) fn point(&self, p: [f64; 3]) -> StreamGas {
        self.sum(|g| g.point(p))
    }

    pub(in crate::medium) fn cube(&self, centre: [f64; 3], side: f64) -> StreamGas {
        if side <= 0.0 {
            return self.point(centre);
        }
        self.sum(|g| g.cube(centre, side))
    }

    pub(in crate::medium) fn column(&self, from: [f64; 3], to: [f64; 3]) -> StreamGas {
        let length = sqrt(distance2(from, to));
        if length == 0.0 {
            return StreamGas::default();
        }
        let u: [f64; 3] = std::array::from_fn(|k| (to[k] - from[k]) / length);
        self.sum(|g| g.column(from, u, length))
    }

    /// Hydrogen mass (M☉) of each part's atomic and ionised gas.
    pub(in crate::medium) fn masses(&self, part: StreamPart) -> (f64, f64) {
        let range = self.parts.iter().find(|(p, _)| *p == part).map(|(_, r)| r.clone()).unwrap_or(0..0);
        self.beads[range].iter().fold((0.0, 0.0), |(a, i), b| (a + b.atomic.mass, i + b.core.mass + b.envelope.mass))
    }
}
