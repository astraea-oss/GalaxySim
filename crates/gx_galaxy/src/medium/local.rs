//! The **catalogued** medium nearest Sol (ADR 0002): the **Local Bubble** (its cavity and shell),
//! Loop I, and the **Local Interstellar Cloud** and its neighbours.
//!
//! - The Local Bubble comes from `data/local_bubble.json` (`gx_stats reduce-bubble`): per HEALPix
//!   N_side 32 direction from the Sun, the inner and outer edges of the shell that O'Neill et al.
//!   2024's method finds in the Edenhofer et al. 2024 dust map, and the hydrogen column of the
//!   shell's dust in excess of the smooth layers and **catalogued** clouds. Inside the inner edge
//!   (and always inside 69 pc, where the map has no data) the smooth phases keep only
//!   [`CAVITY_KEEP`] of their gas; between the edges the excess column is laid as cold atomic gas.
//! - Loop I is a superbubble around Sco–Cen (`data/local_clouds.json`): beyond the Local Bubble's
//!   wall, its interior is emptied the same way.
//! - The Local Interstellar Cloud and its neighbours are warm atomic clouds of uniform density
//!   (`data/local_clouds.json`).
//!
//! Every component is a cubic B-spline field on a lattice: the value at a point is
//! Σ c_ijk B(x/s − i) B(y/s − j) B(z/s − k) over the lattice nodes. A box mean is the same sum
//! with each B replaced by its exact integral over the box's side, so a cube's mean is the mean of
//! its eight halves to rounding (ADR 0004), and a line integral is exact because, between lattice
//! planes, the field along a line is a polynomial of degree 9 that a 5-point Gauss–Legendre rule
//! integrates exactly. The node values are cell means of the geometry, so mass is kept however thin
//! a shell is. The bubble lattice's spacing (10 pc) sets how sharp the cavity's edge is; the warm
//! clouds use 0.5 pc. Only basic `f64` and `libm` are used (ADR 0005).

use super::catalogue::{galactocentric, heliocentric};
use super::{Contents, DUST_PER_HYDROGEN, PHASES, PerPhase, Phase, dust_metallicity_scale};
use crate::model::SUN;
use gx_core::healpix;
use gx_core::quadrature::GAUSS_LEGENDRE_5;
use libm::{ceil, cos, floor, hypot, round, sin, sqrt};
use serde_json::Value;
use std::sync::OnceLock;

const BUBBLE_TABLE: &str = include_str!("../../../../data/local_bubble.json");
const CLOUD_TABLE: &str = include_str!("../../../../data/local_clouds.json");

/// A bubble the Sun's neighbourhood is carved by.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Bubble {
    /// The **Local Bubble**'s cavity, which holds the Sun.
    Local,
    /// The interior of Loop I, the superbubble of the Sco–Cen association (beyond the Local
    /// Bubble's wall).
    LoopI,
}

/// The share of each smooth phase's gas left inside a cavity. Atomic gas is swept into the walls;
/// 0.5% (≈ 0.004 cm⁻³ at the mid-plane near the Sun) stays as a floor, below the ~10⁻² cm⁻³ that
/// O'Neill et al. 2024 (§3.2) read for the interior from the dust map, which is the map's limit
/// rather than a measurement, and above the spline's own approximation error (≤ 0.1% of the smooth
/// density, where the exponential layers curve), so no density ever goes negative. Molecular gas
/// lives only in clouds, none seeded inside a cavity. Warm ionised gas keeps 0.48, YMW16's
/// Local Bubble factor J_LB (Yao, Manchester & Wang 2017, Table 2), the electron density pulsar
/// dispersion measures ask of the cavity. Hot gas is what fills the cavity and stays whole (hot
/// disc gas there already sits at the bubble's interior density; see `HOT_CAVITY_DENSITY`).
const CAVITY_KEEP: [f64; PHASES] = [0.005, 0.005, 1.0, 0.48, 1.0, 1.0, 1.0];
/// Bubble lattice spacing (pc) and the reach of its geometry from the Sun (pc).
const BUBBLE_SPACING_PC: f64 = 10.0;
/// Inside this distance the map has no data and the cavity is assumed (O'Neill et al. 2024 §3.2).
const MAP_INNER_PC: f64 = 69.0;
/// Warm-cloud lattice spacing (pc).
const WARM_SPACING_PC: f64 = 0.5;
/// Each node's cell is sampled at this many points per axis where the geometry crosses it.
const CELL_SAMPLES: usize = 4;

/// Cubic B-spline basis, support [−2, 2], unit integral.
#[inline]
fn spline(t: f64) -> f64 {
    let a = t.abs();
    if a >= 2.0 {
        0.0
    } else if a >= 1.0 {
        let u = 2.0 - a;
        u * u * u / 6.0
    } else {
        (4.0 - 6.0 * a * a + 3.0 * a * a * a) / 6.0
    }
}

/// ∫_{−2}^{t} B.
#[inline]
fn spline_integral(t: f64) -> f64 {
    if t <= -2.0 {
        0.0
    } else if t <= -1.0 {
        let u = 2.0 + t;
        u * u * u * u / 24.0
    } else if t <= 0.0 {
        0.5 + t * (2.0 / 3.0 - t * t * (1.0 / 3.0 + t / 8.0))
    } else if t <= 1.0 {
        0.5 + t * (2.0 / 3.0 - t * t * (1.0 / 3.0 - t / 8.0))
    } else if t < 2.0 {
        let u = 2.0 - t;
        1.0 - u * u * u * u / 24.0
    } else {
        1.0
    }
}

/// The nonzero nodes of one vertical column of a lattice.
#[derive(Clone, Copy, Debug)]
struct Span {
    k0: i64,
    len: u32,
    offset: u32,
}

/// A sparse cubic B-spline field of [`Contents`].
#[derive(Debug)]
struct Lattice {
    spacing: f64,
    i0: i64,
    j0: i64,
    nj: usize,
    ni: usize,
    spans: Vec<Option<Span>>,
    values: Vec<Contents>,
    /// World bounds (pc) outside which the field is 0.
    low: [f64; 3],
    high: [f64; 3],
    /// ∫ over all space (pc³ × value): each basis function integrates to spacing³.
    total: Contents,
}

impl Lattice {
    /// From (node index, value) pairs (any order; zero values may be left out).
    fn new(spacing: f64, mut nodes: Vec<([i64; 3], Contents)>) -> Lattice {
        nodes.sort_by(|a, b| a.0.cmp(&b.0));
        if nodes.is_empty() {
            return Lattice { spacing, i0: 0, j0: 0, nj: 0, ni: 0, spans: Vec::new(), values: Vec::new(), low: [0.0; 3], high: [0.0; 3], total: Contents::default() };
        }
        let (mut lo, mut hi) = ([i64::MAX; 3], [i64::MIN; 3]);
        for (n, _) in &nodes {
            for a in 0..3 {
                lo[a] = lo[a].min(n[a]);
                hi[a] = hi[a].max(n[a]);
            }
        }
        let (ni, nj) = ((hi[0] - lo[0] + 1) as usize, (hi[1] - lo[1] + 1) as usize);
        let mut spans = vec![None; ni * nj];
        let mut values = Vec::new();
        let mut start = 0;
        while start < nodes.len() {
            let [i, j, _] = nodes[start].0;
            let mut end = start;
            while end < nodes.len() && nodes[end].0[0] == i && nodes[end].0[1] == j {
                end += 1;
            }
            let (k0, k1) = (nodes[start].0[2], nodes[end - 1].0[2]);
            let offset = values.len() as u32;
            values.extend(std::iter::repeat_n(Contents::default(), (k1 - k0 + 1) as usize));
            for (n, v) in &nodes[start..end] {
                values[offset as usize + (n[2] - k0) as usize] = *v;
            }
            spans[(i - lo[0]) as usize * nj + (j - lo[1]) as usize] = Some(Span { k0, len: (k1 - k0 + 1) as u32, offset });
            start = end;
        }
        let low = [0, 1, 2].map(|a| (lo[a] - 2) as f64 * spacing);
        let high = [0, 1, 2].map(|a| (hi[a] + 2) as f64 * spacing);
        let mut total = Contents::default();
        for v in &values {
            total.add_scaled(*v, spacing * spacing * spacing);
        }
        Lattice { spacing, i0: lo[0], j0: lo[1], nj, ni, spans, values, low, high, total }
    }

    #[inline]
    fn column(&self, i: i64, j: i64) -> Option<(Span, &[Contents])> {
        let (di, dj) = (i - self.i0, j - self.j0);
        if di < 0 || dj < 0 || di as usize >= self.ni || dj as usize >= self.nj {
            return None;
        }
        let span = self.spans[di as usize * self.nj + dj as usize]?;
        Some((span, &self.values[span.offset as usize..(span.offset + span.len) as usize]))
    }

    fn inside(&self, p: [f64; 3]) -> bool {
        (0..3).all(|a| p[a] > self.low[a] && p[a] < self.high[a])
    }

    fn point(&self, p: [f64; 3]) -> Contents {
        let mut sum = Contents::default();
        if !self.inside(p) {
            return sum;
        }
        let u = p.map(|c| c / self.spacing);
        let base = u.map(|c| floor(c) as i64 - 1);
        let weights = [0, 1, 2].map(|a| [0, 1, 2, 3].map(|n| spline(u[a] - (base[a] + n) as f64)));
        for (a, wx) in weights[0].iter().enumerate() {
            for (b, wy) in weights[1].iter().enumerate() {
                let Some((span, values)) = self.column(base[0] + a as i64, base[1] + b as i64) else { continue };
                for (c, wz) in weights[2].iter().enumerate() {
                    let k = base[2] + c as i64 - span.k0;
                    if k >= 0 && (k as u32) < span.len {
                        sum.add_scaled(values[k as usize], wx * wy * wz);
                    }
                }
            }
        }
        sum
    }

    /// ∫ over the box [low, high] (pc³ × value).
    fn box_integral(&self, low: [f64; 3], high: [f64; 3]) -> Contents {
        let mut sum = Contents::default();
        if (0..3).any(|a| high[a] <= self.low[a] || low[a] >= self.high[a] || high[a] <= low[a]) {
            return sum;
        }
        if (0..3).all(|a| low[a] <= self.low[a] && high[a] >= self.high[a]) {
            return self.total;
        }
        let s = self.spacing;
        // Per axis: the lattice's nodes whose support meets the box, with the integral of their basis
        // over it (clipped to the lattice, so a box of any size costs at most the lattice's nodes).
        let axis = |a: usize| -> (i64, Vec<f64>) {
            let (node_lo, node_hi) = (round(self.low[a] / s) as i64 + 2, round(self.high[a] / s) as i64 - 2);
            let first = (floor(low[a] / s) as i64 - 1).max(node_lo);
            let last = (ceil(high[a] / s) as i64 + 1).min(node_hi);
            let w = (first..=last).map(|i| s * (spline_integral(high[a] / s - i as f64) - spline_integral(low[a] / s - i as f64))).collect();
            (first, w)
        };
        let ((fx, wx), (fy, wy), (fz, wz)) = (axis(0), axis(1), axis(2));
        for (a, &x) in wx.iter().enumerate() {
            if x == 0.0 {
                continue;
            }
            for (b, &y) in wy.iter().enumerate() {
                if y == 0.0 {
                    continue;
                }
                let Some((span, values)) = self.column(fx + a as i64, fy + b as i64) else { continue };
                let k_lo = (span.k0 - fz).max(0);
                let k_hi = (span.k0 + span.len as i64 - fz).min(wz.len() as i64);
                for k in k_lo..k_hi {
                    let z = wz[k as usize];
                    if z != 0.0 {
                        sum.add_scaled(values[(fz + k - span.k0) as usize], x * y * z);
                    }
                }
            }
        }
        sum
    }

    /// ∫ ds (pc × value) along the segment from `from` to `to`.
    fn line_integral(&self, from: [f64; 3], to: [f64; 3]) -> Contents {
        let mut sum = Contents::default();
        let d = [to[0] - from[0], to[1] - from[1], to[2] - from[2]];
        let length = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        if length == 0.0 || self.values.is_empty() {
            return sum;
        }
        // Clip to the lattice's bounds.
        let (mut t0, mut t1) = (0.0_f64, 1.0_f64);
        for a in 0..3 {
            if d[a] == 0.0 {
                if from[a] <= self.low[a] || from[a] >= self.high[a] {
                    return sum;
                }
            } else {
                let (ta, tb) = ((self.low[a] - from[a]) / d[a], (self.high[a] - from[a]) / d[a]);
                t0 = t0.max(ta.min(tb));
                t1 = t1.min(ta.max(tb));
            }
        }
        if t0 >= t1 {
            return sum;
        }
        // Break at every lattice plane crossed.
        let mut breaks = vec![t0, t1];
        for a in 0..3 {
            if d[a] == 0.0 {
                continue;
            }
            let (ua, ub) = ((from[a] + t0 * d[a]) / self.spacing, (from[a] + t1 * d[a]) / self.spacing);
            let (lo, hi) = (ua.min(ub), ua.max(ub));
            let mut n = floor(lo) + 1.0;
            while n < hi {
                breaks.push((n * self.spacing - from[a]) / d[a]);
                n += 1.0;
            }
        }
        breaks.sort_by(f64::total_cmp);
        for pair in breaks.windows(2) {
            let (a, b) = (pair[0], pair[1]);
            if b <= a {
                continue;
            }
            let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
            for (x, w) in GAUSS_LEGENDRE_5 {
                let t = mid + half * x;
                sum.add_scaled(self.point([from[0] + t * d[0], from[1] + t * d[1], from[2] + t * d[2]]), w * half * length);
            }
        }
        sum
    }
}

/// The Local Bubble's shell per direction (heliocentric).
#[derive(Debug)]
struct BubbleShell {
    nside: u32,
    inner: Vec<f64>,
    outer: Vec<f64>,
    /// Excess hydrogen column (cm⁻²) between the edges.
    column: Vec<f64>,
}

/// Loop I's sphere (heliocentric centre, pc).
#[derive(Debug)]
struct LoopI {
    centre: [f64; 3],
    interior_radius: f64,
}

/// One warm cloud of the Local Interstellar Cloud's family (heliocentric centre, pc).
#[derive(Debug)]
struct WarmCloud {
    name: String,
    centre: [f64; 3],
    radius: f64,
    /// Neutral hydrogen density (cm⁻³).
    density: f64,
}

#[derive(Debug)]
struct Geometry {
    shell: BubbleShell,
    loop_i: LoopI,
    warm: Vec<WarmCloud>,
    /// Bubble lattice nodes: cavity weight and shell hydrogen density (cm⁻³), both cell means.
    bubble_nodes: Vec<([i64; 3], f64, f64)>,
    warm_lattice: Lattice,
}

fn number(v: &Value, key: &str) -> f64 {
    v[key].as_f64().unwrap_or_else(|| panic!("local medium table: {key} is not a number"))
}

fn direction(l_deg: f64, b_deg: f64) -> [f64; 3] {
    let (l, b) = (l_deg.to_radians(), b_deg.to_radians());
    [cos(b) * cos(l), cos(b) * sin(l), sin(b)]
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2])
}

impl Geometry {
    fn parse(bubble: &str, clouds: &str) -> Geometry {
        let table: Value = serde_json::from_str(bubble).expect("local_bubble.json is valid JSON");
        let nside = table["nside"].as_u64().expect("nside") as u32;
        let pixels = table["pixels"].as_array().expect("pixels");
        assert_eq!(pixels.len() as u64, healpix::pixel_count(nside), "local_bubble.json pixel count");
        let column = |k: usize| -> Vec<f64> { pixels.iter().map(|p| p[k].as_f64().unwrap()).collect() };
        let shell = BubbleShell { nside, inner: column(0), outer: column(2), column: column(3) };

        let table: Value = serde_json::from_str(clouds).expect("local_clouds.json is valid JSON");
        let l = &table["loop_i"];
        let (distance_pc, angular_radius) = (number(l, "distance_pc"), number(l, "angular_radius_deg").to_radians());
        let radius = distance_pc * sin(angular_radius);
        let loop_i = LoopI {
            centre: direction(number(l, "l_deg"), number(l, "b_deg")).map(|c| c * distance_pc),
            interior_radius: radius * (1.0 - number(l, "shell_fraction")),
        };
        let warm = table["warm_clouds"]
            .as_array()
            .expect("warm_clouds")
            .iter()
            .map(|c| WarmCloud {
                name: c["name"].as_str().expect("name").to_string(),
                centre: [number(c, "x_pc"), number(c, "y_pc"), number(c, "z_pc")],
                radius: number(c, "radius_pc"),
                density: number(c, "density_cm3"),
            })
            .collect();
        let mut geometry = Geometry { shell, loop_i, warm, bubble_nodes: Vec::new(), warm_lattice: Lattice::new(WARM_SPACING_PC, Vec::new()) };
        geometry.bubble_nodes = geometry.bubble_nodes();
        geometry.warm_lattice = geometry.warm_lattice();
        geometry
    }

    fn get() -> &'static Geometry {
        static GEOMETRY: OnceLock<Geometry> = OnceLock::new();
        GEOMETRY.get_or_init(|| Geometry::parse(BUBBLE_TABLE, CLOUD_TABLE))
    }

    /// The shell's pixel toward heliocentric `h`, with `h`'s distance.
    fn pixel(&self, h: [f64; 3]) -> (usize, f64) {
        let r = sqrt(h[0] * h[0] + h[1] * h[1] + h[2] * h[2]);
        let p = if r > 0.0 { healpix::vec2pix_nest(self.shell.nside, h) as usize } else { 0 };
        (p, r)
    }

    /// The bubble whose emptied interior holds heliocentric `h`.
    fn bubble(&self, h: [f64; 3]) -> Option<Bubble> {
        let (p, r) = self.pixel(h);
        if r < MAP_INNER_PC.max(self.shell.inner[p]) {
            Some(Bubble::Local)
        } else if r > self.shell.outer[p] && distance(h, self.loop_i.centre) < self.loop_i.interior_radius {
            Some(Bubble::LoopI)
        } else {
            None
        }
    }

    /// Shell hydrogen density (cm⁻³) at heliocentric `h`: the excess column spread evenly between
    /// the edges.
    fn shell_density(&self, h: [f64; 3]) -> f64 {
        let (p, r) = self.pixel(h);
        let (inner, outer) = (self.shell.inner[p].max(MAP_INNER_PC), self.shell.outer[p]);
        if r < inner || r > outer || outer <= inner {
            return 0.0;
        }
        self.shell.column[p] / ((outer - inner) * gx_core::units::PC_CM)
    }

    /// Cell means of the cavity indicator and the shell density on the bubble lattice.
    fn bubble_nodes(&self) -> Vec<([i64; 3], f64, f64)> {
        let s = BUBBLE_SPACING_PC;
        let reach = self.shell.outer.iter().cloned().fold(MAP_INNER_PC, f64::max).max(distance([0.0; 3], self.loop_i.centre) + self.loop_i.interior_radius) + 2.0 * s;
        let lo = SUN.map(|c| floor((c - reach) / s) as i64);
        let hi = SUN.map(|c| ceil((c + reach) / s) as i64);
        let mut nodes = Vec::new();
        for i in lo[0]..=hi[0] {
            for j in lo[1]..=hi[1] {
                for k in lo[2]..=hi[2] {
                    let g = [i as f64 * s, j as f64 * s, k as f64 * s];
                    let h = heliocentric(g);
                    let (p, r) = self.pixel(h);
                    if r > reach {
                        continue;
                    }
                    let half_diagonal = 0.87 * s;
                    // Whole cells far from every edge take the centre's value.
                    let near = |edge: f64| (r - edge).abs() < half_diagonal;
                    let loop_gap = (distance(h, self.loop_i.centre) - self.loop_i.interior_radius).abs() < half_diagonal;
                    let (cavity, shell) = if near(self.shell.inner[p].max(MAP_INNER_PC)) || near(self.shell.outer[p]) || loop_gap || self.shell_density(h) > 0.0 {
                        let n = CELL_SAMPLES;
                        let (mut cavity, mut shell) = (0.0, 0.0);
                        for a in 0..n {
                            for b in 0..n {
                                for c in 0..n {
                                    let off = |m: usize| ((m as f64 + 0.5) / n as f64 - 0.5) * s;
                                    let q = [h[0] + off(a), h[1] + off(b), h[2] + off(c)];
                                    cavity += self.bubble(q).is_some() as u8 as f64;
                                    shell += self.shell_density(q);
                                }
                            }
                        }
                        let samples = (n * n * n) as f64;
                        (cavity / samples, shell / samples)
                    } else {
                        (self.bubble(h).is_some() as u8 as f64, 0.0)
                    };
                    if cavity > 0.0 || shell > 0.0 {
                        nodes.push(([i, j, k], cavity, shell));
                    }
                }
            }
        }
        nodes
    }

    /// The warm cloud holding heliocentric `h`.
    fn warm_cloud(&self, h: [f64; 3]) -> Option<&WarmCloud> {
        self.warm.iter().find(|c| distance(h, c.centre) < c.radius)
    }

    /// Cell means of the warm clouds' gas on the warm lattice. The clouds' union is filled once:
    /// where spheres overlap, a point belongs to the first that holds it (as [`Self::warm_cloud`]
    /// names it), so a sight line through an overlap counts its gas once, as Linsky et al. 2022's
    /// columns do.
    fn warm_lattice(&self) -> Lattice {
        let s = WARM_SPACING_PC;
        let dust_scale = dust_metallicity_scale(hypot(SUN[0], SUN[1]));
        let centres: Vec<[f64; 3]> = self.warm.iter().map(|c| galactocentric(c.centre)).collect();
        let mut indices = Vec::new();
        for (cloud, g) in self.warm.iter().zip(&centres) {
            let reach = cloud.radius + s;
            let lo = g.map(|c| floor((c - reach) / s) as i64);
            let hi = g.map(|c| ceil((c + reach) / s) as i64);
            for i in lo[0]..=hi[0] {
                for j in lo[1]..=hi[1] {
                    for k in lo[2]..=hi[2] {
                        indices.push([i, j, k]);
                    }
                }
            }
        }
        indices.sort();
        indices.dedup();
        let n = CELL_SAMPLES;
        let off = |m: usize| ((m as f64 + 0.5) / n as f64 - 0.5) * s;
        let nodes = indices
            .into_iter()
            .filter_map(|[i, j, k]| {
                let mut density = 0.0;
                for a in 0..n {
                    for b in 0..n {
                        for c in 0..n {
                            let q = [i as f64 * s + off(a), j as f64 * s + off(b), k as f64 * s + off(c)];
                            if let Some((cloud, _)) = self.warm.iter().zip(&centres).find(|(cloud, g)| distance(q, **g) < cloud.radius) {
                                density += cloud.density;
                            }
                        }
                    }
                }
                (density > 0.0).then(|| {
                    let density = density / (n * n * n) as f64;
                    let mut gas = PerPhase::default();
                    gas.0[Phase::WarmAtomic as usize] = density;
                    let mut dust = PerPhase::default();
                    dust.0[Phase::WarmAtomic as usize] = density * DUST_PER_HYDROGEN[Phase::WarmAtomic as usize] * dust_scale;
                    ([i, j, k], Contents { gas, dust })
                })
            })
            .collect();
        Lattice::new(s, nodes)
    }
}

/// The bubble whose emptied interior holds galactocentric `p`.
pub(super) fn bubble_at(p: [f64; 3]) -> Option<Bubble> {
    Geometry::get().bubble(heliocentric(p))
}

/// Name of the warm cloud of the Local Interstellar Cloud's family holding galactocentric `p`.
pub(super) fn warm_cloud_at(p: [f64; 3]) -> Option<&'static str> {
    Geometry::get().warm_cloud(heliocentric(p)).map(|c| c.name.as_str())
}

/// The local medium of one galaxy seed: the bubbles' carving of that seed's smooth layers, their
/// shells, and the warm clouds.
#[derive(Debug)]
pub(super) struct LocalMedium {
    bubble: Lattice,
}

impl LocalMedium {
    /// `smooth` gives the smooth layers' contents at a galactocentric point.
    pub fn build(smooth: impl Fn([f64; 3]) -> Contents) -> LocalMedium {
        let geometry = Geometry::get();
        let s = BUBBLE_SPACING_PC;
        let removed = PerPhase(std::array::from_fn(|k| 1.0 - CAVITY_KEEP[k]));
        let nodes = geometry
            .bubble_nodes
            .iter()
            .map(|&(n, cavity, shell)| {
                let g = n.map(|c| c as f64 * s);
                let mut value = Contents::default();
                if cavity > 0.0 {
                    let Contents { gas, dust } = smooth(g);
                    value.gas = PerPhase(std::array::from_fn(|k| -cavity * removed.0[k] * gas.0[k]));
                    value.dust = PerPhase(std::array::from_fn(|k| -cavity * removed.0[k] * dust.0[k]));
                }
                if shell > 0.0 {
                    let cold = Phase::ColdAtomic as usize;
                    value.gas.0[cold] += shell;
                    value.dust.0[cold] += shell * DUST_PER_HYDROGEN[cold] * dust_metallicity_scale(hypot(g[0], g[1]));
                }
                (n, value)
            })
            .collect();
        LocalMedium { bubble: Lattice::new(s, nodes) }
    }

    pub fn point(&self, p: [f64; 3]) -> Contents {
        self.bubble.point(p) + Geometry::get().warm_lattice.point(p)
    }

    /// Mean over the axis-aligned cube of side `scale_pc` centred on `centre` (positive scale).
    pub fn cube_mean(&self, centre: [f64; 3], scale_pc: f64) -> Contents {
        let half = 0.5 * scale_pc;
        let (low, high) = (centre.map(|c| c - half), centre.map(|c| c + half));
        let volume = scale_pc * scale_pc * scale_pc;
        (self.bubble.box_integral(low, high) + Geometry::get().warm_lattice.box_integral(low, high)) * (1.0 / volume)
    }

    /// ∫ ds (pc × density) along the segment.
    pub fn column(&self, from: [f64; 3], to: [f64; 3]) -> Contents {
        self.bubble.line_integral(from, to) + Geometry::get().warm_lattice.line_integral(from, to)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn unit(v: f64) -> Contents {
        let mut gas = PerPhase::default();
        gas.0[0] = v;
        Contents { gas, dust: PerPhase::default() }
    }

    #[test]
    fn the_basis_is_a_partition_of_unity_and_its_integral_is_its_antiderivative() {
        for k in 0..100 {
            let t = -3.0 + 0.0617 * k as f64;
            let sum: f64 = (-8..=8).map(|i| spline(t - i as f64)).sum();
            assert!((sum - 1.0).abs() < 1e-14, "{t}: {sum}");
            let (a, b) = (t - 1e-6, t + 1e-6);
            assert!(((spline_integral(b) - spline_integral(a)) / 2e-6 - spline(t)).abs() < 1e-6);
        }
        assert_eq!(spline_integral(-2.0), 0.0);
        assert_eq!(spline_integral(2.0), 1.0);
        assert!((spline_integral(0.0) - 0.5).abs() < 1e-15);
    }

    fn sample_lattice() -> Lattice {
        let mut nodes = Vec::new();
        for i in -3..=3 {
            for j in -2..=4 {
                for k in -1..=2 {
                    nodes.push(([i, j, k], unit(1.0 + 0.1 * (i * i) as f64 + 0.05 * (j * k) as f64)));
                }
            }
        }
        Lattice::new(2.0, nodes)
    }

    #[test]
    fn a_lattice_box_is_the_mean_of_its_halves_and_a_line_the_integral_of_points() {
        let lattice = sample_lattice();
        let (low, high) = ([-3.1, -1.7, -2.2], [4.3, 5.9, 3.3]);
        let whole = lattice.box_integral(low, high).gas.0[0];
        let mid = [0, 1, 2].map(|a| 0.5 * (low[a] + high[a]));
        let mut halves = 0.0;
        for c in 0..8 {
            let lo = [0, 1, 2].map(|a| if c >> a & 1 == 0 { low[a] } else { mid[a] });
            let hi = [0, 1, 2].map(|a| if c >> a & 1 == 0 { mid[a] } else { high[a] });
            halves += lattice.box_integral(lo, hi).gas.0[0];
        }
        assert!((whole - halves).abs() <= 1e-12 * whole.abs(), "{whole} vs {halves}");
        // The whole field integrates to Σ c s³.
        let total = lattice.box_integral([-100.0; 3], [100.0; 3]).gas.0[0];
        let expected: f64 = lattice.values.iter().map(|v| v.gas.0[0]).sum::<f64>() * 8.0;
        assert!((total - expected).abs() < 1e-9 * expected);
        // A line: exact against a fine midpoint rule.
        let (from, to) = ([-9.0, -4.0, -3.0], [8.0, 9.5, 5.0]);
        let exact = lattice.line_integral(from, to).gas.0[0];
        let n = 200_000;
        let length = distance(from, to);
        let mut riemann = 0.0;
        for m in 0..n {
            let t = (m as f64 + 0.5) / n as f64;
            riemann += lattice.point([0, 1, 2].map(|a| from[a] + t * (to[a] - from[a]))).gas.0[0] * length / n as f64;
        }
        assert!((exact - riemann).abs() < 1e-8 * exact, "{exact} vs {riemann}");
    }

    #[test]
    fn the_sun_sits_in_the_local_bubble_and_loop_i_lies_beyond_its_wall_toward_sco_cen() {
        let g = Geometry::get();
        assert_eq!(g.bubble([0.0; 3]), Some(Bubble::Local));
        assert_eq!(g.bubble([30.0, -20.0, 10.0]), Some(Bubble::Local));
        assert_eq!(g.bubble(g.loop_i.centre), Some(Bubble::LoopI));
        assert_eq!(g.bubble([0.0, 0.0, -2000.0]), None);
        assert!(g.bubble_nodes.len() > 10_000, "{} bubble nodes", g.bubble_nodes.len());
    }
}
