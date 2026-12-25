//! **Globules** (#51): the small dark clouds of every kind, and the **Bok globules** among them.
//!
//! **Cometary globules** and **globulettes** are what **H II regions** leave of filaments (see
//! `clouds::pillars`). **Bok globules** are the small end of the **molecular cloud** population, but far
//! more numerous than its mass function gives: Clemens, Yun & Heyer 1991 (ApJS 75, 877) infer about
//! 3.2×10⁵ within 15 kpc of the centre (1.6–6.5×10⁵) and 3.5×10⁶ M☉ in all, where the cloud surveys
//! behind [`super::clouds`]' mass function see only the few thousand largest clouds. They are therefore
//! seeded here on their own, following the clouds' surface density and height, and the clouds hand over
//! their share of the molecular gas ([`mass_share`]).
//!
//! Their masses spread lognormally between Clemens et al.'s 0.6 and 200 M☉ about their mean of 11 M☉,
//! and their mean density is Clemens et al.'s 10³ H₂ cm⁻³ (both as quoted by Garnett et al. 1999,
//! arXiv:astro-ph/9902165). Each is one smooth sphere: they are quiescent, and smaller than the clumps
//! into which clouds split. The known globules near Sol (ADR 0002, `data/local_clouds.json`) each stand
//! in for the seeded one nearest them, and none is seeded where a catalogue of clouds would have seen it.
//! Only numbers are used, so ADR 0003 is unaffected.

use super::clouds::{self, GasDust, MolecularCloudId, PrestellarCoreId};
use super::hii::HiiRegionId;
use gx_core::Rng;
use gx_core::rng::key;
use libm::{cbrt, exp, floor, sqrt};
use std::f64::consts::PI;

/// The kind of a **globule**.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum GlobuleKind {
    /// Cut loose from its cloud by an **H II region**.
    Cometary,
    /// A tiny scrap floating inside an **H II region**.
    Globulette,
    /// Isolated, far from hot stars.
    Bok,
}

/// Opaque canonical identity of a **globule**.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct GlobuleId {
    kind: GlobuleKind,
    /// The H II region, the tile of a seeded Bok globule, or a known one's cloud.
    place: u64,
    /// Its number there, from 1; 0 for a known Bok globule.
    index: u32,
}

impl GlobuleId {
    pub(super) fn cometary(region: HiiRegionId, index: u32) -> GlobuleId {
        GlobuleId { kind: GlobuleKind::Cometary, place: region.as_u64(), index: index + 1 }
    }

    pub(super) fn globulette(region: HiiRegionId, index: u32) -> GlobuleId {
        GlobuleId { kind: GlobuleKind::Globulette, place: region.as_u64(), index: index + 1 }
    }

    fn known(cloud: MolecularCloudId) -> GlobuleId {
        GlobuleId { kind: GlobuleKind::Bok, place: cloud.as_u64(), index: 0 }
    }

    pub fn kind(self) -> GlobuleKind {
        self.kind
    }
}

impl std::fmt::Display for GlobuleId {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let kind = match self.kind {
            GlobuleKind::Cometary => "cometary",
            GlobuleKind::Globulette => "globulette",
            GlobuleKind::Bok => "bok",
        };
        write!(f, "{kind}:{:016x}:{}", self.place, self.index)
    }
}

/// One **globule**.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct Globule {
    pub id: GlobuleId,
    /// Its centre (galactocentric pc), or a **cometary globule**'s head.
    pub centre_pc: [f64; 3],
    /// Radius (pc): where a **Bok globule**'s or **globulette**'s density reaches zero, and half the full
    /// width at half maximum of the column across a **cometary globule**.
    pub radius_pc: f64,
    /// The end of a **cometary globule**'s tail.
    pub tail_pc: Option<[f64; 3]>,
    /// Mass (M☉), helium included, without a **prestellar core** in its head.
    pub mass_solar: f64,
    /// The **H II region** it is in.
    pub hii_region: Option<HiiRegionId>,
    /// The **prestellar core** at a **cometary globule**'s head, if the clump that made it is one.
    pub core: Option<PrestellarCoreId>,
    /// The **molecular cloud** that is a known **Bok globule**, near Sol.
    pub molecular_cloud: Option<MolecularCloudId>,
}

impl Globule {
    pub(super) fn cometary(id: GlobuleId, region: HiiRegionId, head: [f64; 3], radius_pc: f64, tail: [f64; 3], mass_solar: f64, core: Option<PrestellarCoreId>) -> Globule {
        Globule { id, centre_pc: head, radius_pc, tail_pc: Some(tail), mass_solar, hii_region: Some(region), core, molecular_cloud: None }
    }

    pub(super) fn globulette(id: GlobuleId, region: HiiRegionId, centre_pc: [f64; 3], radius_pc: f64, mass_solar: f64) -> Globule {
        Globule { id, centre_pc, radius_pc, tail_pc: None, mass_solar, hii_region: Some(region), core: None, molecular_cloud: None }
    }

    /// Length (pc) of a **cometary globule**'s tail, from its head; 0 for the others.
    pub fn tail_length_pc(&self) -> f64 {
        self.tail_pc.map_or(0.0, |t| {
            let d = [t[0] - self.centre_pc[0], t[1] - self.centre_pc[1], t[2] - self.centre_pc[2]];
            sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2])
        })
    }
}

/// Globules within 15 kpc of the centre (Clemens, Yun & Heyer 1991).
const COUNT: f64 = 3.2e5;
const COUNT_RADIUS_PC: f64 = 15_000.0;
/// Masses (M☉, helium included): a lognormal of this mean between these ends, three scatters either side
/// of its middle.
const MEAN_SOLAR: f64 = 11.0;
const RANGE_SOLAR: (f64, f64) = (0.6, 200.0);
const SCATTER: f64 = 0.968;
/// Mean density: 10³ H₂ cm⁻³.
const DENSITY: f64 = 2000.0;

/// Tiles (pc across) the globules are seeded and found by.
const TILE_PC: f64 = 100.0;
const HALF_TILES: i32 = (clouds::CLOUD_DISC_RADIUS_PC / TILE_PC) as i32;
const SIDE: usize = 2 * HALF_TILES as usize;

/// Globules per M☉ of the molecular surface density that seeds the clouds.
fn per_solar_mass() -> f64 {
    // Midpoint rule over rings: exact enough for a mean set to two digits.
    const RINGS: usize = 3000;
    let step = COUNT_RADIUS_PC / RINGS as f64;
    let mass: f64 = (0..RINGS)
        .map(|k| {
            let radius = step * (k as f64 + 0.5);
            2.0 * PI * radius * step * clouds::molecular_surface_density_radial(radius)
        })
        .sum();
    COUNT / mass
}

/// Share of the disc's molecular gas in seeded Bok globules, which the clouds hand over.
pub(super) fn mass_share() -> f64 {
    per_solar_mass() * MEAN_SOLAR / clouds::TOTAL_PER_HYDROGEN
}

/// One seeded Bok globule: density n (1 − r²/R²)².
#[derive(Clone, Copy, Debug)]
struct Bok {
    centre: [f64; 3],
    radius: f64,
    /// Its number in its tile's draws.
    index: u32,
}

impl Bok {
    /// Central density: 105/32 × 4/3 of the mean, for every globule.
    const CENTRAL: f64 = DENSITY * 105.0 / 24.0;

    fn new(centre: [f64; 3], mass_solar: f64, index: u32) -> Bok {
        let volume = mass_solar / clouds::TOTAL_PER_HYDROGEN * clouds::HYDROGEN_CM3_PC3_PER_SOLAR_MASS / DENSITY;
        Bok { centre, radius: cbrt(volume * 3.0 / (4.0 * PI)), index }
    }

    fn total(&self) -> f64 {
        DENSITY * 4.0 / 3.0 * PI * self.radius * self.radius * self.radius
    }

    fn mass_solar(&self) -> f64 {
        self.total() / clouds::HYDROGEN_CM3_PC3_PER_SOLAR_MASS * clouds::TOTAL_PER_HYDROGEN
    }
}

/// Every seeded Bok globule of one galaxy seed, by tile.
#[derive(Debug)]
pub(super) struct BokIndex {
    globules: Vec<Bok>,
    /// Where each tile's globules start, and the end.
    starts: Vec<u32>,
    max_radius: f64,
    z_range: (f64, f64),
    /// The known globules, as globules.
    known: Vec<Globule>,
}

/// One seeded globule, to be drawn (see [`super::pieces`]).
#[derive(Clone, Copy)]
pub(super) struct BokBody<'a>(&'a Bok);

impl BokBody<'_> {
    pub fn bound(&self) -> ([f64; 3], f64) {
        (self.0.centre, self.0.radius)
    }

    /// Its dust-equivalent hydrogen (cm⁻³ pc³).
    pub fn dust_total(&self) -> f64 {
        self.0.total() * BokIndex::dust(self.0.centre)
    }
}

impl BokIndex {
    pub fn bodies(&self) -> impl Iterator<Item = BokBody<'_>> {
        self.globules.iter().map(BokBody)
    }

    /// `known` are the catalogued Bok globules: cloud, centre, radius (pc) and hydrogen mass (M☉).
    pub fn build(seed: u64, known: &[(MolecularCloudId, [f64; 3], f64, f64)], midplane_pc: impl Fn(f64, f64) -> f64) -> BokIndex {
        let rate = per_solar_mass();
        let median = MEAN_SOLAR * exp(-0.5 * SCATTER * SCATTER);
        let mut globules: Vec<Bok> = Vec::with_capacity(COUNT as usize * 11 / 10);
        let mut starts = Vec::with_capacity(SIDE * SIDE + 1);
        for tx in -HALF_TILES..HALF_TILES {
            for ty in -HALF_TILES..HALF_TILES {
                starts.push(globules.len() as u32);
                let corner = [tx as f64 * TILE_PC, ty as f64 * TILE_PC];
                let bound = rate * clouds::seeding_bound(corner, TILE_PC);
                if bound <= 0.0 {
                    continue;
                }
                let mut rng = Rng::from_key(key(seed, b"bok globules", &[tx as i64, ty as i64]));
                for index in 0..rng.poisson(bound * TILE_PC * TILE_PC) {
                    let (x, y) = (corner[0] + rng.random() * TILE_PC, corner[1] + rng.random() * TILE_PC);
                    if rng.random() * bound >= rate * clouds::seeding_surface_density(x, y) {
                        continue;
                    }
                    let mass = loop {
                        let m = median * exp(rng.gauss(0.0, SCATTER));
                        if (RANGE_SOLAR.0..=RANGE_SOLAR.1).contains(&m) {
                            break m;
                        }
                    };
                    let centre = [x, y, midplane_pc(x, y) + clouds::centre_offset(&mut rng, x, y)];
                    if clouds::unseeded_near_sol(centre, mass / clouds::TOTAL_PER_HYDROGEN) {
                        continue;
                    }
                    globules.push(Bok::new(centre, mass, index as u32));
                }
            }
        }
        starts.push(globules.len() as u32);
        let mut index = BokIndex { globules, starts, max_radius: 0.0, z_range: (0.0, 0.0), known: Vec::new() };
        for &(cloud, centre_pc, radius_pc, hydrogen) in known {
            index.replace_nearest(centre_pc);
            index.known.push(Globule {
                id: GlobuleId::known(cloud),
                centre_pc,
                radius_pc,
                tail_pc: None,
                mass_solar: hydrogen * clouds::TOTAL_PER_HYDROGEN,
                hii_region: None,
                core: None,
                molecular_cloud: Some(cloud),
            });
        }
        index.max_radius = index.globules.iter().map(|g| g.radius).fold(0.0, f64::max);
        index.z_range = index.globules.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), g| (lo.min(g.centre[2] - g.radius), hi.max(g.centre[2] + g.radius)));
        index
    }

    /// Drops the seeded globule nearest a known one.
    fn replace_nearest(&mut self, p: [f64; 3]) {
        let away = |g: &Bok| {
            let d = [g.centre[0] - p[0], g.centre[1] - p[1], g.centre[2] - p[2]];
            d[0] * d[0] + d[1] * d[1] + d[2] * d[2]
        };
        if let Some(k) = (0..self.globules.len()).min_by(|&a, &b| away(&self.globules[a]).total_cmp(&away(&self.globules[b]))) {
            self.globules.remove(k);
            self.starts.iter_mut().filter(|s| **s > k as u32).for_each(|s| *s -= 1);
        }
    }

    /// The tile a coordinate falls in, clamped to the grid.
    fn tile(v: f64) -> i32 {
        (floor(v / TILE_PC) as i32).clamp(-HALF_TILES, HALF_TILES - 1)
    }

    /// The globules of the tiles `ty` spans in column `tx`.
    fn run(&self, tx: i32, ty: (i32, i32)) -> &[Bok] {
        let slot = |ty: i32| (tx + HALF_TILES) as usize * SIDE + (ty + HALF_TILES) as usize;
        &self.globules[self.starts[slot(ty.0)] as usize..self.starts[slot(ty.1) + 1] as usize]
    }

    fn dust(centre: [f64; 3]) -> f64 {
        super::DUST_PER_HYDROGEN[super::Phase::Molecular as usize] * super::dust_metallicity_scale(libm::hypot(centre[0], centre[1]))
    }

    pub fn point(&self, p: [f64; 3]) -> (GasDust, Option<GlobuleId>) {
        let mut out = (GasDust::default(), None);
        if p[2] <= self.z_range.0 || p[2] >= self.z_range.1 {
            return out;
        }
        let r = self.max_radius;
        for tx in Self::tile(p[0] - r)..=Self::tile(p[0] + r) {
            for g in self.run(tx, (Self::tile(p[1] - r), Self::tile(p[1] + r))) {
                let d = [p[0] - g.centre[0], p[1] - g.centre[1], p[2] - g.centre[2]];
                let w = 1.0 - (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) / (g.radius * g.radius);
                if w > 0.0 {
                    out.0.add_scaled(Bok::CENTRAL * w * w, Self::dust(g.centre));
                    out.1 = out.1.or(Some(self.id(tx, g)));
                }
            }
        }
        out
    }

    fn id(&self, tx: i32, g: &Bok) -> GlobuleId {
        let ty = Self::tile(g.centre[1]);
        GlobuleId { kind: GlobuleKind::Bok, place: ((tx + HALF_TILES) as u64) << 32 | (ty + HALF_TILES) as u64, index: g.index + 1 }
    }

    /// ∫ n_H ds (cm⁻³ pc) along the line.
    pub fn column(&self, from: [f64; 3], dir: [f64; 3], length: f64) -> GasDust {
        let mut out = GasDust::default();
        let r = self.max_radius;
        // The stretch of the line within the globules' layer.
        let (mut s0, mut s1) = (0.0_f64, length);
        if dir[2] != 0.0 {
            let (a, b) = ((self.z_range.0 - from[2]) / dir[2], (self.z_range.1 - from[2]) / dir[2]);
            s0 = s0.max(a.min(b));
            s1 = s1.min(a.max(b));
        } else if from[2] <= self.z_range.0 || from[2] >= self.z_range.1 {
            return out;
        }
        if s1 <= s0 {
            return out;
        }
        let x = |s: f64| from[0] + s * dir[0];
        for tx in Self::tile(x(s0).min(x(s1)) - r)..=Self::tile(x(s0).max(x(s1)) + r) {
            let (mut a, mut b) = (s0, s1);
            if dir[0] != 0.0 {
                let (u, v) = ((tx as f64 * TILE_PC - r - from[0]) / dir[0], ((tx + 1) as f64 * TILE_PC + r - from[0]) / dir[0]);
                a = a.max(u.min(v));
                b = b.min(u.max(v));
            }
            if b < a {
                continue;
            }
            let (ya, yb) = (from[1] + a * dir[1], from[1] + b * dir[1]);
            for g in self.run(tx, (Self::tile(ya.min(yb) - r), Self::tile(ya.max(yb) + r))) {
                let d: [f64; 3] = std::array::from_fn(|i| g.centre[i] - from[i]);
                let middle = d[0] * dir[0] + d[1] * dir[1] + d[2] * dir[2];
                let off: [f64; 3] = std::array::from_fn(|i| middle * dir[i] - d[i]);
                let w = 1.0 - (off[0] * off[0] + off[1] * off[1] + off[2] * off[2]) / (g.radius * g.radius);
                if w <= 0.0 {
                    continue;
                }
                let half = sqrt(w) * g.radius;
                let (lo, hi) = ((-middle).max(-half), (length - middle).min(half));
                if hi > lo {
                    let inv = 1.0 / (g.radius * g.radius);
                    out.add_scaled(Bok::CENTRAL * (clouds::chord_antideriv(hi, w, inv) - clouds::chord_antideriv(lo, w, inv)), Self::dust(g.centre));
                }
            }
        }
        out
    }

    /// ∫ n_H dV (cm⁻³ pc³) over the box.
    pub fn box_integral(&self, lo: [f64; 3], hi: [f64; 3]) -> GasDust {
        let mut out = GasDust::default();
        if hi[2] <= self.z_range.0 || lo[2] >= self.z_range.1 {
            return out;
        }
        let r = self.max_radius;
        for tx in Self::tile(lo[0] - r)..=Self::tile(hi[0] + r) {
            for g in self.run(tx, (Self::tile(lo[1] - r), Self::tile(hi[1] + r))) {
                let (c, r) = (g.centre, g.radius);
                if (0..3).any(|k| c[k] + r <= lo[k] || c[k] - r >= hi[k]) {
                    continue;
                }
                let whole = (0..3).all(|k| c[k] - r >= lo[k] && c[k] + r <= hi[k]);
                out.add_scaled(if whole { g.total() } else { clouds::sphere_in_box(c, r, g.total(), lo, hi) }, Self::dust(c));
            }
        }
        out
    }

    /// The known globule that is this cloud, if it is one.
    pub fn known(&self, cloud: MolecularCloudId) -> Option<GlobuleId> {
        self.known.iter().find(|g| g.molecular_cloud == Some(cloud)).map(|g| g.id)
    }

    /// Every Bok globule: the seeded in canonical order, then the known.
    pub fn globules(&self) -> impl Iterator<Item = Globule> + '_ {
        (0..SIDE * SIDE)
            .flat_map(move |slot| {
                let tx = (slot / SIDE) as i32 - HALF_TILES;
                self.globules[self.starts[slot] as usize..self.starts[slot + 1] as usize].iter().map(move |g| Globule {
                    id: self.id(tx, g),
                    centre_pc: g.centre,
                    radius_pc: g.radius,
                    tail_pc: None,
                    mass_solar: g.mass_solar(),
                    hii_region: None,
                    core: None,
                    molecular_cloud: None,
                })
            })
            .chain(self.known.iter().copied())
    }
}
