//! **Pillars**, **cometary globules** and **globulettes** (#51): what an **H II region**'s ionisation
//! front leaves of the **filaments** and **prestellar cores** it has overrun.
//!
//! Nothing is placed. Every **prestellar core** inside a bubble is a clump the front met, and so is the
//! point nearest the stars of a filament that has none there. Each follows the same history from the
//! moment the front passed it (the region's own expansion law, run backwards):
//!
//! - **Its shadow** holds the filament's gas on either side of it, as far as halfway to the next clump
//!   and no farther than the shock the front drives can have pushed it, v = c_i √(2 n_i/n). The shadow
//!   runs straight away from the stars from the clump to the front, so its length is the front's radius
//!   now less the clump's distance.
//! - **Its density** is where magnetic pressure balances the ionised gas boiling off it, B²/8π = 2 ρ_i
//!   c_i² (thermal and recoil pressure at a D-critical front), with B = 5 µG (n_H/300 cm⁻³)^0.65, the mean
//!   of Crutcher et al. 2010 (ApJ 725, 466). The field supports the pillars of M16 (Pattle et al. 2018,
//!   ApJ 860, L6). Its mass, length and density give its width.
//! - **It boils off** ρ_i c_i per unit area: from its head at the ionised rim's density in direct light,
//!   and from its sides in the diffuse light of the nebula, a tenth of the direct (Pavlakis et al. 2001,
//!   as quoted by Cerqueira et al. 2006, arXiv:astro-ph/0605625).
//! - While it reaches the wall it is a **pillar**. Once its sides have lost its mass per unit length its
//!   neck has gone, and once the front has left the cloud behind there is no wall: either way it is cut
//!   loose, a **cometary globule** whose tail keeps the length it had.
//! - One that has boiled away altogether leaves nothing; one still shorter than it is wide is a dimple in
//!   the wall; and one narrower than the medium's 0.02 pc floor (ADR 0004) is not resolved. Their
//!   filaments stay as they were.
//!
//! **Globulettes** are the scraps of clumps, strung along where the filaments of a region's pillars and
//! globules were.
//!
//! The gas is the filament's own. A filament's beads that went into a shadow are taken off its crest, and
//! the same mass is laid down as the shadow's column, its **ionised rim** and the globulettes. What has
//! boiled off joined the wall at the foot of the shadow: the medium's ionised shells are made of parent
//! clump gas outside the **molecular clouds**, so the gas the front took from a cloud is counted in the
//! cloud's wall instead. Each is a sum of spheres, integrated exactly (ADR 0004).
//!
//! A region's bubble does not otherwise clear the cloud it was born in: only filaments and cores feel the
//! front, and the turbulent gas between them stays.

use super::filaments::{FilamentId, PrestellarCoreId, Thread};
use super::hierarchy::{mix, next_state, uniform_of};
use super::hierarchy::sphere_box;
use super::{Ball, Bounds3, CloudIndex, CloudRecord, GasDust, HYDROGEN_CM3_PC3_PER_SOLAR_MASS};
use crate::medium::Phase;
use crate::medium::globules::{Globule, GlobuleId};
use crate::medium::hii::{HiiRegion, HiiRegionId, IONISED_SOUND_SPEED_KM_S, KM_S_PC_MYR, ionised_rim_density};
use crate::medium::rims::{Bounded, IonisedRim, Rims, Boxed};
use gx_core::units::{AU, GAS_PER_HYDROGEN, HYDROGEN_MASS, M_SUN, PC, PC_CM};
use libm::{cos, exp, log, pow, sqrt};
use std::collections::HashMap;
use std::f64::consts::{PI, TAU};
use std::sync::{Arc, Mutex};

/// Diffuse ionising flux on surfaces the stars do not see, over the direct flux.
const DIFFUSE_SHARE: f64 = 0.1;
/// The medium's structure floor inside molecular clouds (pc, ADR 0004).
const FLOOR_PC: f64 = 0.02;
/// The magnetic field of dense gas: B = 5 µG (n_H / 300 cm⁻³)^0.65 (Crutcher et al. 2010: the most
/// probable upper limit is 10 µG with that power, and fields are spread evenly below it).
const FIELD_GAUSS: f64 = 5.0e-6;
const FIELD_DENSITY: f64 = 300.0;
const FIELD_POWER: f64 = 0.65;

/// Half width at half maximum, in column, of a row of close `(1 − r²/R²)²` spheres, in units of R: the
/// column falls as (1 − b²/R²)³.
const HALF_WIDTH: f64 = 0.454_202;
/// The row's cross-section: ∫ n dA = n_axis π R² / 3.5.
const ROW_AREA: f64 = PI / 3.5;
/// Spheres of a shadow per radius along it.
const SPHERES_PER_RADIUS: f64 = 2.0;
/// Steps of a clump's history since the front passed it, and of the search along a crest for where it
/// leaves the bubble.
const HISTORY_STEPS: usize = 64;
const CREST_STEPS: usize = 64;

/// **Globulettes** per region with any pillar or globule: 778 in 27 regions (Grenman, Elfgren & Weber
/// 2018, arXiv:1801.01355).
const GLOBULETTES_PER_REGION: f64 = 778.0 / 27.0;
/// Their radii: lognormal, its most common value 2.5 kAU (Gahm et al. 2007, AJ 133, 1795, as quoted by
/// Grenman & Gahm 2014, arXiv:1404.2255: "most … < 10 kAU with size distributions that peak at ~2.5
/// kAU"), between 1 and 10 kAU (0.005–0.05 pc), with the scatter in ln r of the 71 globulettes of the
/// Carina Nebula wider than 1 kAU in the latter's table (0.61).
const GLOBULETTE_PEAK_AU: f64 = 2500.0;
const GLOBULETTE_SCATTER: f64 = 0.6;
const GLOBULETTE_RANGE_AU: (f64, f64) = (1000.0, 10_000.0);
/// Their mean density (g cm⁻³) in the Rosette Nebula (Gahm et al. 2007, as quoted by Grenman & Gahm).
const GLOBULETTE_DENSITY: f64 = 6.2e-20;
/// Globulettes lie within this distance (pc) of the filaments they came from.
const GLOBULETTE_STRAY_PC: f64 = 0.3;

/// Opaque canonical identity of a **pillar**.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct PillarId {
    region: HiiRegionId,
    index: u32,
}

impl PillarId {
    /// The **H II region** whose stars carved it.
    pub fn hii_region(self) -> HiiRegionId {
        self.region
    }
}

impl std::fmt::Display for PillarId {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "pillar:{}:{}", self.region, self.index)
    }
}

/// One **pillar**: gas shadowed by a dense clump, from its tip to the wall of the bubble.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct Pillar {
    pub id: PillarId,
    /// Its tip, toward the stars, and its foot on the bubble's wall (galactocentric pc).
    pub tip_pc: [f64; 3],
    pub foot_pc: [f64; 3],
    pub length_pc: f64,
    /// Full width at half maximum (pc) of the column density across it.
    pub width_pc: f64,
    /// Mass (M☉), helium included, without its **prestellar core** or the gas at its foot.
    pub mass_solar: f64,
    /// Hydrogen density (cm⁻³) on its axis.
    pub density: f64,
    /// Time (Myr) since the ionisation front passed its tip.
    pub exposed_myr: f64,
    /// Peak hydrogen density (cm⁻³) of the **ionised rim** on its tip, and the ionising photons per cm²
    /// per second that light it.
    pub rim_density: f64,
    pub ionising_flux: f64,
    /// The **prestellar core** at its tip, if the clump that made it is one, and the filament it was on.
    pub core: Option<PrestellarCoreId>,
    pub filament: FilamentId,
}

/// The gas one clump kept in its shadow, taken from its filament.
#[derive(Debug)]
pub(in crate::medium) struct Shadow {
    pillar: Option<PillarId>,
    globule: Option<GlobuleId>,
    /// The filament, shared by its shadows, and the stretch of its crest whose gas it holds.
    thread: Arc<Thread>,
    stretch: (f64, f64),
    tip: [f64; 3],
    away: [f64; 3],
    /// Spheres in a row from the tip, `step` pc apart.
    spheres: u32,
    step: f64,
    /// Radius (pc) of each and the gas in it (cm⁻³ pc³).
    row: (f64, f64),
    /// Where the gas at its foot is, its radius and how much.
    foot: ([f64; 3], f64, f64),
    /// ∫ n_H dV (cm⁻³ pc³) it adds to the molecular gas: what became its rim, negative.
    net: f64,
    bound: ([f64; 3], f64),
}

fn sphere(gas: &CloudRecord, centre_pc: [f64; 3], radius_pc: f64, total: f64) -> CloudRecord {
    CloudRecord {
        centre_pc,
        radius_pc,
        inv_r2: 1.0 / (radius_pc * radius_pc),
        total_h_vol: total,
        central_n_h: super::ball_central_density(total, radius_pc),
        ..*gas
    }
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2])
}

impl Shadow {
    fn row(&self) -> impl Iterator<Item = CloudRecord> + '_ {
        let first = self.first();
        (0..self.spheres).map(move |k| CloudRecord { centre_pc: self.at(k), ..first })
    }

    /// The sphere at its tip.
    fn first(&self) -> CloudRecord {
        sphere(&self.thread.gas, self.tip, self.row.0, self.row.1)
    }

    fn foot(&self) -> CloudRecord {
        sphere(&self.thread.gas, self.foot.0, self.foot.1, self.foot.2)
    }

    fn dust_per_h(&self) -> f64 {
        self.thread.gas.dust_per_h
    }

    /// The density (cm⁻³) of its row at `p`.
    fn row_density(&self, p: [f64; 3]) -> f64 {
        let along: f64 = (0..3).map(|i| (p[i] - self.tip[i]) * self.away[i]).sum();
        let k = |s: f64| (s / self.step).clamp(0.0, self.spheres as f64) as u32;
        let first = self.first();
        let near = k(along - first.radius_pc)..(k(along + first.radius_pc) + 1).min(self.spheres);
        near.map(|k| CloudRecord { centre_pc: self.at(k), ..first }.density_at(p)).sum()
    }

    fn at(&self, k: u32) -> [f64; 3] {
        std::array::from_fn(|i| self.tip[i] + self.step * k as f64 * self.away[i])
    }

    /// ∫ over the gas it added, less the gas it took from the filament.
    fn change(&self, integral: impl Fn(&CloudRecord) -> f64) -> f64 {
        let taken: f64 = self.thread.stretch(self.stretch.0, self.stretch.1).map(|s| integral(&s)).sum();
        self.row().map(|s| integral(&s)).sum::<f64>() + integral(&self.foot()) - taken
    }
}

impl Bounded for Shadow {
    fn bound(&self) -> ([f64; 3], f64) {
        self.bound
    }
}

/// A globulette, ready to be integrated.
#[derive(Debug)]
pub(in crate::medium) struct Scrap {
    id: GlobuleId,
    gas: CloudRecord,
}

impl Bounded for Scrap {
    fn bound(&self) -> ([f64; 3], f64) {
        (self.gas.centre_pc, self.gas.radius_pc)
    }
}

/// What the shadows change at a point.
#[derive(Clone, Copy, Debug, Default)]
pub(in crate::medium) struct ShadowPoint {
    pub gas: GasDust,
    pub pillar: Option<PillarId>,
    pub globule: Option<GlobuleId>,
    /// A filament whose gas went into a shadow, and how dense that gas was here (cm⁻³).
    pub taken: Option<(FilamentId, f64)>,
}

/// Conservative radial margin (pc) added to an H II region's radius so its bounding sphere
/// encloses every shadow foot, filament stretch bead, globulette and ionised rim it produces.
const REGION_BOUND_MARGIN_PC: f64 = 10.0;
const REGION_BOUND_SCALE: f64 = 1.5;

/// Maximum number of per-region pillar/shadow sets kept in memory at once.
const MAX_CACHED_REGIONS: usize = 512;

/// Batch size for parallel streaming across all regions (keeps peak RAM tiny while using all cores).
const STREAM_BATCH_SIZE: usize = 128;

/// Shadows, globulettes, ionised rims, pillars and globules belonging to one H II region.
#[derive(Debug)]
pub(in crate::medium) struct RegionShadows {
    pub shadows: Vec<Shadow>,
    pub scraps: Vec<Scrap>,
    pub rims: Rims,
    pub pillars: Vec<Pillar>,
    pub globules: Vec<Globule>,
}

#[derive(Clone, Copy, Debug)]
struct RegionEntry {
    index: usize,
    centre: [f64; 3],
    radius: f64,
}

impl Bounded for RegionEntry {
    fn bound(&self) -> ([f64; 3], f64) {
        (self.centre, self.radius)
    }
}

#[derive(Debug, Default)]
struct RegionCache {
    clock: u64,
    entries: HashMap<usize, (u64, Arc<RegionShadows>)>,
}

impl RegionCache {
    fn get(&mut self, index: usize) -> Option<Arc<RegionShadows>> {
        let entry = self.entries.get_mut(&index)?;
        self.clock += 1;
        entry.0 = self.clock;
        Some(Arc::clone(&entry.1))
    }

    fn insert(&mut self, index: usize, value: Arc<RegionShadows>) {
        if self.entries.len() >= MAX_CACHED_REGIONS && !self.entries.contains_key(&index) {
            let mut order: Vec<(u64, usize)> = self.entries.iter().map(|(&k, &(t, _))| (t, k)).collect();
            let evict = order.len() / 2;
            order.select_nth_unstable_by_key(evict, |&(t, _)| t);
            for &(_, k) in &order[..evict] {
                self.entries.remove(&k);
            }
        }
        self.clock += 1;
        self.entries.insert(index, (self.clock, value));
    }
}

/// Lazy per-region index of pillars, cometary globules, globulettes and their ionised rims.
///
/// Only the spatial tree over H II regions is kept permanently (~2 MB); each region's shadows are
/// built on demand and held in a bounded LRU cache so memory stays small even for large galaxies.
#[derive(Debug)]
pub(in crate::medium) struct ShadowIndex {
    regions: Boxed<RegionEntry>,
    cache: Mutex<RegionCache>,
}

pub(in crate::medium) fn region_bound(region: &HiiRegion) -> ([f64; 3], f64) {
    (region.centre_pc, region.radius_pc * REGION_BOUND_SCALE + REGION_BOUND_MARGIN_PC)
}

/// Hydrogen density (cm⁻³) whose magnetic field holds up the recoil of ionised gas of density `ionised`
/// boiling off.
fn supported_density(ionised: f64) -> f64 {
    let speed = IONISED_SOUND_SPEED_KM_S * 1.0e5;
    let pressure = 2.0 * ionised * HYDROGEN_MASS * 1.0e3 * GAS_PER_HYDROGEN * speed * speed;
    FIELD_DENSITY * pow(sqrt(8.0 * PI * pressure) / FIELD_GAUSS, 1.0 / FIELD_POWER)
}

/// Shadows in one ionising flux. The gas boiling off a row of radius r is n_i ∝ r^−½ dense, and the row
/// that holds up its recoil n ∝ n_i^(1/2·0.65).
struct Lit {
    /// The densities (cm⁻³) at a row of radius 1 pc.
    ionised: f64,
    density: f64,
}

/// Power of the radius that a row's density falls as.
const DENSITY_FALL: f64 = 0.25 / FIELD_POWER;

impl Lit {
    fn new(flux: f64) -> Lit {
        let ionised = ionised_rim_density(flux, HALF_WIDTH);
        Lit { ionised, density: supported_density(ionised) }
    }

    /// The radius (pc) of `gas` (∫ n_H dV, cm⁻³ pc³) spread over `length` pc, solved from a `guess` at it:
    /// gas = ROW_AREA n(r) r² (length + r).
    fn radius(&self, gas: f64, length: f64, guess: f64) -> f64 {
        let target = log(gas / (ROW_AREA * self.density));
        let mut radius = guess;
        // Newton's method in ln r, on a function all but straight in it.
        for _ in 0..32 {
            let miss = (2.0 - DENSITY_FALL) * log(radius) + log(length + radius) - target;
            let step = miss / (2.0 - DENSITY_FALL + radius / (length + radius));
            radius *= exp(-step);
            // What a step leaves is less than its square.
            if step.abs() < 1e-4 {
                break;
            }
        }
        radius
    }

    /// Hydrogen density (cm⁻³) of the gas boiling off the head of a row of this radius.
    fn ionised(&self, radius: f64) -> f64 {
        self.ionised / sqrt(radius)
    }

    /// Hydrogen density (cm⁻³) on the axis of a row of this radius.
    fn density(&self, radius: f64) -> f64 {
        self.density * pow(radius, -DENSITY_FALL)
    }
}

/// How a clump fared after the front passed it.
struct Fate {
    /// Radius (pc) of its row of spheres and hydrogen density (cm⁻³) on its axis.
    radius: f64,
    density: f64,
    /// ∫ n_H dV (cm⁻³ pc³) left in its shadow.
    gas: f64,
    length: f64,
    loose: bool,
}

/// The history of a clump `distance` pc from a region's stars, whose shadow held `gas` (cm⁻³ pc³) when
/// the front passed at `since` Myr; none if it has boiled away or worn narrower than the medium resolves. Its cloud ends `edge` pc behind it.
fn fate(region: &HiiRegion, distance: f64, edge: f64, since: f64, flux: f64, gas: f64) -> Option<Fate> {
    let step = (region.age_myr - since) / HISTORY_STEPS as f64;
    let speed = IONISED_SOUND_SPEED_KM_S * KM_S_PC_MYR;
    let front = region.front();
    let lit = Lit::new(flux);
    let (mut left, mut length, mut worn, mut loose, mut radius) = (gas, 0.0, 0.0, false, 0.2);
    for k in 0..HISTORY_STEPS {
        if !loose {
            length = (front.radius_pc(since + step * (k as f64 + 0.5)) - distance).clamp(0.0, edge);
            loose = length >= edge;
        }
        radius = lit.radius(left, length, radius);
        let curvature = HALF_WIDTH * radius;
        // A shadow only ever loses gas and lengthens, so it never widens again.
        if 2.0 * curvature < FLOOR_PC {
            return None;
        }
        let boiling = lit.ionised(radius) * speed;
        let side = 2.0 * PI * curvature * boiling * sqrt(DIFFUSE_SHARE);
        left -= step * (PI * curvature * curvature * boiling + side * length);
        worn += step * side;
        if left <= 0.0 {
            return None;
        }
        loose |= worn * length >= gas;
    }
    if !loose {
        length = (region.radius_pc - distance).min(edge);
        loose = length >= edge;
    }
    let radius = lit.radius(left, length, radius);
    Some(Fate { radius, density: lit.density(radius), gas: left, length, loose })
}

/// A clump the front met: where it is on its filament's crest, and its core.
struct Head {
    t: f64,
    centre: [f64; 3],
    core: Option<(PrestellarCoreId, f64)>,
}

fn heads(thread: &Thread, centre: [f64; 3], radius: f64) -> Vec<Head> {
    let mut heads: Vec<Head> = thread
        .cores
        .iter()
        .filter(|c| distance(c.centre_pc, centre) < radius)
        .map(|c| Head { t: thread.crest.position(c.centre_pc), centre: c.centre_pc, core: Some((c.id, c.mass_solar)) })
        .collect();
    if heads.is_empty() {
        let nearest = (0..=CREST_STEPS)
            .map(|k| {
                let t = 0.9 * (2.0 * k as f64 / CREST_STEPS as f64 - 1.0);
                (t, thread.crest.at(t))
            })
            .min_by(|a, b| distance(a.1, centre).total_cmp(&distance(b.1, centre)))
            .unwrap();
        if distance(nearest.1, centre) < radius {
            heads.push(Head { t: nearest.0, centre: nearest.1, core: None });
        }
    }
    heads.sort_by(|a, b| a.t.total_cmp(&b.t));
    heads
}

/// One region's shadows, as they are found.
struct Found {
    shadows: Vec<Shadow>,
    scraps: Vec<Scrap>,
    rims: Vec<IonisedRim>,
    pillars: Vec<Pillar>,
    globules: Vec<Globule>,
}

fn region_shadows(clouds: &CloudIndex, region: &HiiRegion) -> Found {
    let mut found = Found { shadows: Vec::new(), scraps: Vec::new(), rims: Vec::new(), pillars: Vec::new(), globules: Vec::new() };
    clouds.threads_within(region.centre_pc, region.radius_pc, &mut |cloud, thread| filament_shadows(region, cloud, thread, &mut found));
    scatter_globulettes(clouds.seed, region, &mut found);
    found
}

fn filament_shadows(region: &HiiRegion, cloud: &CloudRecord, thread: Thread, found: &mut Found) {
    let centre = region.centre_pc;
    let heads = heads(&thread, centre, region.radius_pc);
    let mut order: Vec<usize> = (0..heads.len()).collect();
    let mass = |k: usize| heads[k].core.map_or(0.0, |c| c.1);
    order.sort_by(|&a, &b| mass(b).total_cmp(&mass(a)).then(a.cmp(&b)));
    // The mean density within the filament's width, which holds about half its gas.
    let line = thread.line_mass / GAS_PER_HYDROGEN * HYDROGEN_CM3_PC3_PER_SOLAR_MASS;
    let dense = 0.5 * line / (0.25 * PI * thread.width * thread.width);
    let half_length = thread.crest.half_length;
    let mut axes: Vec<([f64; 3], f64)> = Vec::new();
    let mut smooth = None;
    for k in order {
        let head = &heads[k];
        let from_stars = distance(head.centre, centre);
        let away: [f64; 3] = std::array::from_fn(|i| (head.centre[i] - centre[i]) / from_stars);
        // In the shadow of a heavier clump of the same filament the front never saw it.
        let shaded = axes.iter().any(|(axis, d)| {
            let along: f64 = (0..3).map(|i| away[i] * axis[i]).sum();
            from_stars > *d && along > 0.0 && from_stars * sqrt((1.0 - along * along).max(0.0)) < thread.outer_radius()
        });
        if shaded {
            continue;
        }
        axes.push((away, from_stars));
        let since = region.front_age_myr(from_stars);
        let flux = region.ionising_flux(from_stars);
        if flux <= 0.0 {
            continue;
        }
        // The gas on either side: to halfway to the next clump, within the shock's reach, inside the bubble.
        let shock = IONISED_SOUND_SPEED_KM_S * KM_S_PC_MYR * sqrt(2.0 * ionised_rim_density(flux, 0.5 * thread.width) / dense);
        let reach = (shock * (region.age_myr - since) / half_length).min(2.0);
        let low = if k > 0 { 0.5 * (heads[k - 1].t + head.t) } else { -1.0 }.max(head.t - reach);
        let high = if k + 1 < heads.len() { 0.5 * (heads[k + 1].t + head.t) } else { 1.0 }.min(head.t + reach);
        let inside = |end: f64| {
            let at = |j: usize| head.t + (end - head.t) * j as f64 / CREST_STEPS as f64;
            (1..=CREST_STEPS).find(|&j| distance(thread.crest.at(at(j)), centre) >= region.radius_pc).map_or(end, |j| at(j - 1))
        };
        let stretch = (inside(low), inside(high));
        let taken: f64 = thread.stretch(stretch.0, stretch.1).map(|s| s.total_h_vol).sum();
        if taken <= 0.0 {
            continue;
        }
        // How far behind the clump its cloud's edge lies.
        let inward: [f64; 3] = std::array::from_fn(|i| cloud.centre_pc[i] - head.centre[i]);
        let middle: f64 = (0..3).map(|i| inward[i] * away[i]).sum();
        let across = distance(cloud.centre_pc, head.centre);
        let edge = middle + sqrt((cloud.radius_pc * cloud.radius_pc - across * across + middle * middle).max(0.0));
        let Some(fate) = fate(region, from_stars, edge, since, flux, taken) else { continue };
        let width = 2.0 * HALF_WIDTH * fate.radius;
        if width < FLOOR_PC || (!fate.loose && fate.length <= width) {
            continue;
        }
        let rim = IonisedRim::new(head.centre, HALF_WIDTH * fate.radius, away.map(|v| -v), flux, region.ionising_temperature_k);
        let skin = rim.mass_solar() * HYDROGEN_CM3_PC3_PER_SOLAR_MASS;
        let gas = fate.gas - skin;
        if gas <= 0.0 {
            continue;
        }
        let end = |s: f64| -> [f64; 3] { std::array::from_fn(|i| head.centre[i] + s * away[i]) };
        // Its base stays inside the wall: the row's spheres are centred along its length.
        let spheres = (SPHERES_PER_RADIUS * fate.length / fate.radius) as u32 + 2;
        let foot = taken - fate.gas;
        let foot_pc = end(region.radius_pc - from_stars);
        // As dense at its centre as the shadow: ∫ n dV = 32π/105 n R³.
        let foot_radius = libm::cbrt(foot * 105.0 / (32.0 * PI * fate.density)).max(0.5 * fate.radius);
        let index = found.shadows.len() as u32;
        let core = head.core.map(|c| c.0);
        let mass_solar = gas / HYDROGEN_CM3_PC3_PER_SOLAR_MASS * GAS_PER_HYDROGEN;
        let (mut pillar, mut globule) = (None, None);
        if fate.loose {
            let id = GlobuleId::cometary(region.id, index);
            found.globules.push(Globule::cometary(id, region.id, head.centre, 0.5 * width, end(fate.length), mass_solar, core));
            globule = Some(id);
        } else {
            let id = PillarId { region: region.id, index };
            found.pillars.push(Pillar {
                id,
                tip_pc: head.centre,
                foot_pc,
                length_pc: fate.length,
                width_pc: width,
                mass_solar,
                density: fate.density,
                exposed_myr: region.age_myr - since,
                rim_density: rim.density,
                ionising_flux: flux,
                core,
                filament: thread.id,
            });
            pillar = Some(id);
        }
        found.rims.push(rim);
        let middle = end(0.5 * fate.length);
        let mut span = (distance(middle, foot_pc) + foot_radius).max(0.5 * fate.length + fate.radius);
        for s in thread.stretch(stretch.0, stretch.1) {
            span = span.max(distance(middle, s.centre_pc) + s.radius_pc);
        }
        found.shadows.push(Shadow {
            pillar,
            globule,
            stretch,
            tip: head.centre,
            away,
            spheres,
            step: fate.length.max(1e-6) / (spheres - 1) as f64,
            row: (fate.radius, gas / spheres as f64),
            foot: (foot_pc, foot_radius, foot),
            net: -skin,
            bound: (middle, span),
            thread: smooth.get_or_insert_with(|| Arc::new(thread.smooth_copy())).clone(),
        });
    }
}

/// Globulettes along the filaments a region's shadows were taken from, their gas out of what boiled off.
fn scatter_globulettes(seed: u64, region: &HiiRegion, found: &mut Found) {
    if found.shadows.is_empty() {
        return;
    }
    let mut state = mix(mix(seed, region.id.as_u64()), 0x676c_6f62);
    let mut uniform = || {
        state = next_state(state);
        uniform_of(state)
    };
    let (mut count, mut product) = (0, 1.0);
    loop {
        product *= 1.0 - uniform();
        if product <= exp(-GLOBULETTES_PER_REGION) {
            break;
        }
        count += 1;
    }
    for index in 0..count {
        let host = (uniform() * found.shadows.len() as f64) as usize;
        let host = &mut found.shadows[host];
        // The peak of a lognormal in radius is its median times e^−σ².
        let median = GLOBULETTE_PEAK_AU * exp(GLOBULETTE_SCATTER * GLOBULETTE_SCATTER);
        let radius_au = loop {
            let r = median * exp(GLOBULETTE_SCATTER * sqrt(-2.0 * log(1.0 - uniform())) * cos(TAU * uniform()));
            if (GLOBULETTE_RANGE_AU.0..=GLOBULETTE_RANGE_AU.1).contains(&r) {
                break r;
            }
        };
        let radius_pc = radius_au * AU / PC;
        let cm = radius_pc * PC_CM;
        let mass_solar = GLOBULETTE_DENSITY * 4.0 / 3.0 * PI * cm * cm * cm / (M_SUN * 1.0e3);
        let gas = mass_solar / GAS_PER_HYDROGEN * HYDROGEN_CM3_PC3_PER_SOLAR_MASS;
        let t = host.stretch.0 + uniform() * (host.stretch.1 - host.stretch.0);
        let crest = host.thread.crest.at(t);
        let centre: [f64; 3] = std::array::from_fn(|i| crest[i] + GLOBULETTE_STRAY_PC * (2.0 * uniform() - 1.0));
        if gas > host.foot.2 || distance(centre, region.centre_pc) + radius_pc > region.radius_pc {
            continue;
        }
        host.foot.2 -= gas;
        host.net -= gas;
        let id = GlobuleId::globulette(region.id, index);
        found.scraps.push(Scrap { id, gas: sphere(&host.thread.gas, centre, radius_pc, gas) });
        found.globules.push(Globule::globulette(id, region.id, centre, radius_pc, mass_solar));
    }
}

/// What one shadow or globulette adds to the molecular gas, to be drawn piece by piece (see
/// `medium::pieces`).
#[derive(Clone, Copy)]
pub(in crate::medium) enum ShadowBody<'a> {
    Shadow(&'a Shadow),
    Scrap(&'a Scrap),
}

impl ShadowBody<'_> {
    pub fn bound(&self) -> ([f64; 3], f64) {
        match self {
            ShadowBody::Shadow(shadow) => shadow.bound(),
            ShadowBody::Scrap(scrap) => scrap.bound(),
        }
    }

    /// As [`super::CloudBody::draw`]; the gas a shadow took from its filament is negative.
    pub fn draw(&self, view: &impl Fn([f64; 3], f64) -> Option<f64>, visit: &mut impl FnMut(Ball)) {
        let (centre, radius) = self.bound();
        let Some(finest) = view(centre, radius) else { return };
        let mut molecular = |centre_pc, radius_pc, hydrogen, dust_per_h| visit(Ball { centre_pc, radius_pc, hydrogen, dust_per_h, phase: Phase::Molecular });
        match self {
            ShadowBody::Scrap(scrap) => molecular(centre, radius, scrap.gas.total_h_vol, scrap.gas.dust_per_h),
            ShadowBody::Shadow(s) if 0.5 * radius < finest => molecular(centre, radius, s.net, s.dust_per_h()),
            ShadowBody::Shadow(s) => {
                let mut ball = |b: &CloudRecord, sign: f64| molecular(b.centre_pc, b.radius_pc, sign * b.total_h_vol, s.dust_per_h());
                s.row().for_each(|b| ball(&b, 1.0));
                ball(&s.foot(), 1.0);
                s.thread.stretch(s.stretch.0, s.stretch.1).for_each(|b| ball(&b, -1.0));
            }
        }
    }
}

fn build_region_shadows(clouds: &CloudIndex, region: &HiiRegion) -> RegionShadows {
    let f = region_shadows(clouds, region);
    RegionShadows {
        shadows: f.shadows,
        scraps: f.scraps,
        rims: Rims::new(f.rims),
        pillars: f.pillars,
        globules: f.globules,
    }
}

impl RegionShadows {
    pub fn bodies(&self) -> impl Iterator<Item = ShadowBody<'_>> {
        self.shadows.iter().map(ShadowBody::Shadow).chain(self.scraps.iter().map(ShadowBody::Scrap))
    }

    fn point(&self, p: [f64; 3], out: &mut ShadowPoint) {
        for s in &self.shadows {
            let (c, r) = s.bound;
            let d = [p[0] - c[0], p[1] - c[1], p[2] - c[2]];
            if d[0] * d[0] + d[1] * d[1] + d[2] * d[2] >= r * r {
                continue;
            }
            let row = s.row_density(p);
            let taken = s.thread.stretch_density(s.stretch.0, s.stretch.1, p);
            out.gas.add_scaled(row + s.foot().density_at(p) - taken, s.dust_per_h());
            if row > 0.0 {
                out.pillar = out.pillar.or(s.pillar);
                out.globule = out.globule.or(s.globule);
            }
            if taken > 0.0 {
                let before = out.taken.filter(|t| t.0 == s.thread.id).map_or(0.0, |t| t.1);
                if before > 0.0 || out.taken.is_none_or(|t| taken > t.1) {
                    out.taken = Some((s.thread.id, before + taken));
                }
            }
        }
        for s in &self.scraps {
            let (c, r) = s.bound();
            let d = [p[0] - c[0], p[1] - c[1], p[2] - c[2]];
            if d[0] * d[0] + d[1] * d[1] + d[2] * d[2] < r * r {
                out.gas.add_scaled(s.gas.density_at(p), s.gas.dust_per_h);
                out.globule = Some(s.id);
            }
        }
    }

    fn column(&self, from: [f64; 3], dir: [f64; 3], length: f64, out: &mut GasDust) {
        for s in &self.shadows {
            let (c, r) = s.bound;
            let d = [c[0] - from[0], c[1] - from[1], c[2] - from[2]];
            let t = (d[0] * dir[0] + d[1] * dir[1] + d[2] * dir[2]).clamp(0.0, length);
            let off = [d[0] - t * dir[0], d[1] - t * dir[1], d[2] - t * dir[2]];
            if off[0] * off[0] + off[1] * off[1] + off[2] * off[2] < r * r {
                out.add_scaled(s.change(|sphere| sphere.chord_integral(from, dir, length)), s.dust_per_h());
            }
        }
        for s in &self.scraps {
            let (c, r) = s.bound();
            let d = [c[0] - from[0], c[1] - from[1], c[2] - from[2]];
            let t = (d[0] * dir[0] + d[1] * dir[1] + d[2] * dir[2]).clamp(0.0, length);
            let off = [d[0] - t * dir[0], d[1] - t * dir[1], d[2] - t * dir[2]];
            if off[0] * off[0] + off[1] * off[1] + off[2] * off[2] < r * r {
                out.add_scaled(s.gas.chord_integral(from, dir, length), s.gas.dust_per_h);
            }
        }
    }

    fn box_integral(&self, lo: [f64; 3], hi: [f64; 3], bounds: Bounds3, out: &mut GasDust) {
        for s in &self.shadows {
            let (c, r) = s.bound;
            if !(0..3).all(|k| c[k] + r > lo[k] && c[k] - r < hi[k]) {
                continue;
            }
            let whole = (0..3).all(|k| lo[k] <= c[k] - r && hi[k] >= c[k] + r);
            out.add_scaled(if whole { s.net } else { s.change(|sphere| sphere_box(sphere, bounds)) }, s.dust_per_h());
        }
        for s in &self.scraps {
            let (c, r) = s.bound();
            if (0..3).all(|k| c[k] + r > lo[k] && c[k] - r < hi[k]) {
                out.add_scaled(sphere_box(&s.gas, bounds), s.gas.dust_per_h);
            }
        }
    }
}

impl ShadowIndex {
    /// Build only the spatial tree over H II regions; each region's shadows are computed on demand.
    pub fn new(regions: &[HiiRegion]) -> ShadowIndex {
        let entries: Vec<RegionEntry> = regions
            .iter()
            .enumerate()
            .map(|(index, region)| {
                let (centre, radius) = region_bound(region);
                RegionEntry { index, centre, radius }
            })
            .collect();
        ShadowIndex { regions: Boxed::new(entries), cache: Mutex::new(RegionCache::default()) }
    }

    /// One region's shadows, cached in the bounded LRU.
    pub fn get(&self, region_index: usize, clouds: &CloudIndex, regions: &[HiiRegion]) -> Arc<RegionShadows> {
        if let Some(cached) = self.cache.lock().expect("shadow cache lock").get(region_index) {
            return cached;
        }
        let built = Arc::new(build_region_shadows(clouds, &regions[region_index]));
        self.cache.lock().expect("shadow cache lock").insert(region_index, Arc::clone(&built));
        built
    }

    /// Stream every region's shadows in canonical order, computed in small parallel batches so peak
    /// memory stays bounded without losing multi-core throughput.
    pub fn stream_regions<'a>(clouds: &'a CloudIndex, regions: &'a [HiiRegion]) -> impl Iterator<Item = RegionShadows> + 'a {
        let workers = std::thread::available_parallelism().map_or(4, |n| n.get()).min(16);
        let mut next = 0usize;
        let mut batch: std::vec::IntoIter<RegionShadows> = Vec::new().into_iter();
        std::iter::from_fn(move || loop {
            if let Some(item) = batch.next() {
                return Some(item);
            }
            if next >= regions.len() {
                return None;
            }
            let end = (next + STREAM_BATCH_SIZE).min(regions.len());
            let slice = &regions[next..end];
            next = end;
            let mut found: Vec<(usize, RegionShadows)> = std::thread::scope(|scope| {
                let handles: Vec<_> = (0..workers.min(slice.len()))
                    .map(|worker| {
                        scope.spawn(move || {
                            (worker..slice.len())
                                .step_by(workers.min(slice.len()))
                                .map(|k| (k, build_region_shadows(clouds, &slice[k])))
                                .collect::<Vec<_>>()
                        })
                    })
                    .collect();
                handles.into_iter().flat_map(|h| h.join().expect("pillar worker panicked")).collect()
            });
            found.sort_by_key(|f| f.0);
            batch = found.into_iter().map(|(_, rs)| rs).collect::<Vec<_>>().into_iter();
        })
    }

    pub fn pillar(&self, id: PillarId, clouds: &CloudIndex, regions: &[HiiRegion]) -> Option<Pillar> {
        let idx = regions.iter().position(|r| r.id == id.hii_region())?;
        self.get(idx, clouds, regions).pillars.iter().copied().find(|p| p.id == id)
    }

    pub fn point(&self, p: [f64; 3], clouds: &CloudIndex, regions: &[HiiRegion]) -> ShadowPoint {
        let mut out = ShadowPoint::default();
        for entry in self.regions.at(p) {
            self.get(entry.index, clouds, regions).point(p, &mut out);
        }
        out
    }

    pub fn rim_point(&self, p: [f64; 3], clouds: &CloudIndex, regions: &[HiiRegion]) -> GasDust {
        let mut out = GasDust::default();
        for entry in self.regions.at(p) {
            out = out.add(self.get(entry.index, clouds, regions).rims.point(p));
        }
        out
    }

    /// ∫ n_H ds (cm⁻³ pc) along the line.
    pub fn column(&self, from: [f64; 3], dir: [f64; 3], length: f64, clouds: &CloudIndex, regions: &[HiiRegion]) -> GasDust {
        let mut out = GasDust::default();
        for entry in self.regions.along(from, dir, length) {
            self.get(entry.index, clouds, regions).column(from, dir, length, &mut out);
        }
        out
    }

    pub fn rim_column(&self, from: [f64; 3], dir: [f64; 3], length: f64, clouds: &CloudIndex, regions: &[HiiRegion]) -> GasDust {
        let mut out = GasDust::default();
        for entry in self.regions.along(from, dir, length) {
            out = out.add(self.get(entry.index, clouds, regions).rims.column(from, dir, length));
        }
        out
    }

    /// ∫ n_H dV (cm⁻³ pc³) over the box.
    pub fn box_integral(&self, lo: [f64; 3], hi: [f64; 3], clouds: &CloudIndex, regions: &[HiiRegion]) -> GasDust {
        let bounds = Bounds3 { x: [lo[0], hi[0]], y: [lo[1], hi[1]], z: [lo[2], hi[2]] };
        let mut out = GasDust::default();
        for entry in self.regions.in_box(lo, hi) {
            self.get(entry.index, clouds, regions).box_integral(lo, hi, bounds, &mut out);
        }
        out
    }

    pub fn rim_box_integral(&self, lo: [f64; 3], hi: [f64; 3], clouds: &CloudIndex, regions: &[HiiRegion]) -> GasDust {
        let mut out = GasDust::default();
        for entry in self.regions.in_box(lo, hi) {
            out = out.add(self.get(entry.index, clouds, regions).rims.box_integral(lo, hi));
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shadows_rims_and_globulettes_hold_just_what_the_filaments_lost() {
        let medium = crate::medium::Medium::new(42);
        let regions = medium.hii_index().regions();
        let (mut shadow_count, mut scrap_count) = (0usize, 0usize);
        let (mut lost, mut scraps, mut rims) = (0.0, 0.0, 0.0);
        for (region, rs) in regions.iter().zip(ShadowIndex::stream_regions(medium.cloud_index(), regions)) {
            let (rc, rr) = region_bound(region);
            shadow_count += rs.shadows.len();
            scrap_count += rs.scraps.len();
            for s in &rs.shadows {
                let (sc, sr) = s.bound;
                assert!(distance(sc, rc) + sr <= rr, "shadow exceeds region bound: {} + {} > {}", distance(sc, rc), sr, rr);
                let change = s.change(|sphere| sphere.total_h_vol);
                assert!((change - s.net).abs() < 1e-9 * s.row().map(|r| r.total_h_vol).sum::<f64>().max(s.foot.2), "{change} against {}", s.net);
                assert!(s.foot.2 >= 0.0 && s.row.1 > 0.0);
                lost += s.net;
            }
            for s in &rs.scraps {
                let (sc, sr) = s.bound();
                assert!(distance(sc, rc) + sr <= rr, "scrap exceeds region bound");
                scraps += s.gas.total_h_vol;
            }
            for r in rs.rims.rims() {
                assert!(distance(r.centre_pc, rc) + r.outer_radius_pc <= rr, "rim exceeds region bound");
                rims += r.mass_solar() * HYDROGEN_CM3_PC3_PER_SOLAR_MASS;
            }
        }
        assert!(shadow_count > 0 && scrap_count > 0);
        assert!((lost + scraps + rims).abs() < 1e-9 * (scraps + rims), "{lost} lost, {scraps} in globulettes, {rims} in rims");
    }

    #[test]
    fn a_shadow_wears_through_as_its_region_ages() {
        let medium = crate::medium::Medium::new(42);
        let region = medium.hii_regions().find(|r| r.radius_pc > 5.0 && r.ionised_rim).unwrap();
        let distance = 0.5 * region.radius_pc;
        let (since, flux) = (region.front_age_myr(distance), region.ionising_flux(distance));
        let gas = |solar: f64| solar * HYDROGEN_CM3_PC3_PER_SOLAR_MASS;
        // A heavy clump keeps most of its gas and still reaches the wall; a cloud that ends close behind
        // it lets it go, with that short a tail; a crumb is gone.
        let heavy = fate(&region, distance, f64::INFINITY, since, flux, gas(1000.0)).expect("a pillar");
        assert!(!heavy.loose && heavy.gas > gas(500.0) && (heavy.length / (region.radius_pc - distance) - 1.0).abs() < 1e-6);
        let freed = fate(&region, distance, 0.2, since, flux, gas(1000.0)).expect("a globule");
        assert!(freed.loose && (freed.length - 0.2).abs() < 1e-12);
        assert!(fate(&region, distance, f64::INFINITY, since, flux, gas(1e-4)).is_none());
    }
}
