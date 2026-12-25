//! The interstellar dust in front of every texel, shell by shell, at the image's own resolution.
//!
//! The medium's dust comes in three parts ([`gx_galaxy::medium::DustBody`]), each drawn in the way
//! that keeps its detail for the least work. Together they are the dust of `Medium::column`.
//!
//! - **Discrete bodies** (molecular clouds, the diffuse phases' complexes, globules, pillars'
//!   shadows, H II regions' gas) are drawn analytically onto the texels they cover. A cloud's
//!   hierarchy of clumps is opened until its clumps are the size of a texel, and those hold all the
//!   gas inside them, so a texel sees the mean column over about its own area at any resolution and
//!   no dust is lost. A ball smaller than [`SMALLEST_TEXELS`] is spread over that radius for the same
//!   reason: sampled at texel centres it would be missed, or caught whole.
//! - **The smooth layers** are integrated along each sight line through a table of their density
//!   ([`SmoothDust`]). Where texels are finer than [`SMOOTH_RAD`] the sight lines pass through every
//!   few texels' corners and the texels between take the bilinear mean: the layers have no
//!   structure that small.
//! - **The rest near Sol** (the Local Bubble, Loop I and the warm clouds) varies over
//!   [`REST_DETAIL_PC`], so it is integrated along a lattice of sight lines about that far apart.
//!
//! The diffuse warm ionised gas, whose light the nebular lines carry, comes along the same way.
//!
//! Lattice sight lines on a face's edge are the same on both faces, and bodies are drawn from their
//! geometry alone, so nothing marks a cube edge or the border of a tile.
use crate::{Vec3, length, parallel, ray, uv};
use gx_core::PerSeed;
use gx_galaxy::{
    extinction::Band,
    medium::{DustBody, DustPiece, DustSphere, Medium},
    model,
};
use std::f64::consts::PI;
use std::sync::{Arc, OnceLock};

/// Texels per side of the square tiles a face is drawn in.
pub(crate) const TILE: usize = 32;
/// Smallest radius, in texels, a ball is drawn with: summed at texel centres, the column of one this
/// size keeps its total to about 5% wherever its centre falls between them.
const SMALLEST_TEXELS: f64 = 1.5;
/// Largest spacing (rad) of the sight lines through the smooth layers. The dust layer, some 200 pc
/// thick, spans four times as much at 8 kpc.
const SMOOTH_RAD: f64 = 0.0079;
/// Spacing (pc) of the sight lines through the bubbles and warm clouds near Sol, half the spacing of
/// the lattice the medium holds them on.
const REST_DETAIL_PC: f64 = 5.;
/// They all lie within this distance (pc) of Sol; from nearer than the first number, most of the
/// walls are about that far away.
const REST_REACH_PC: (f64, f64) = (200., 700.);

/// A rectangle of texels on one face, `columns` × `rows`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Tile {
    pub face: usize,
    pub columns: (usize, usize),
    pub rows: (usize, usize),
}

impl Tile {
    pub fn width(&self) -> usize {
        self.columns.1 - self.columns.0
    }
    pub fn len(&self) -> usize {
        self.width() * (self.rows.1 - self.rows.0)
    }
    /// The cube texel of the tile's texel t.
    pub fn texel(&self, t: usize, n: usize) -> usize {
        ((self.face * n) + self.rows.0 + t / self.width()) * n + self.columns.0 + t % self.width()
    }
    /// The tile's texel at a column and row of its face, if inside.
    pub fn find(&self, texel: usize, n: usize) -> Option<usize> {
        let (face, row, column) = (texel / n / n, texel / n % n, texel % n);
        let inside = face == self.face && (self.rows.0..self.rows.1).contains(&row) && (self.columns.0..self.columns.1).contains(&column);
        inside.then(|| (row - self.rows.0) * self.width() + column - self.columns.0)
    }
}

/// The smooth layers' dust and warm ionised gas on two lattices of columns, a fine one over the bar region.
/// Heights are from the gas mid-plane and bunch toward it, where the layers have their cusp.
struct SmoothDust {
    levels: [Columns; 2],
}

struct Columns {
    half_width_pc: f64,
    spacing_pc: f64,
    side: usize,
    midplane_pc: Vec<f32>,
    /// `2 HEIGHTS + 1` heights per column, from below to above.
    /// Each holds A_V per pc and ionised hydrogen (cm⁻³).
    layers: Vec<[f32; 2]>,
}

const HEIGHTS: usize = 40;
/// Height (pc) of the middle node: node k of [`HEIGHTS`] is at `HEIGHT_PC k / (HEIGHTS − k)`.
const HEIGHT_PC: f64 = 200.;

impl Columns {
    fn new(m: &Medium, half_width_pc: f64, spacing_pc: f64) -> Self {
        let side = (2. * half_width_pc / spacing_pc).round() as usize + 1;
        let heights: Vec<f64> = (0..=2 * HEIGHTS)
            .map(|k| {
                // The outermost node is at infinity; its neighbour's height serves.
                let j = (k as f64 - HEIGHTS as f64).clamp(1. - HEIGHTS as f64, HEIGHTS as f64 - 1.);
                HEIGHT_PC * j / (HEIGHTS as f64 - j.abs())
            })
            .collect();
        let per_reddening = Band::LandoltV.extinction_per_reddening();
        let mut columns: Vec<(f32, Vec<[f32; 2]>)> = vec![Default::default(); side * side];
        parallel(&mut columns, |i, column| {
            let at = |k: usize| k as f64 * spacing_pc - half_width_pc;
            let (x, y) = (at(i % side), at(i / side));
            let mut values = m.smooth_layers(x, y, &heights);
            values[0] = [0.; 2];
            values[2 * HEIGHTS] = [0.; 2];
            *column = (m.midplane_pc(x, y) as f32, values.iter().map(|[red, gas]| [(red * per_reddening) as f32, *gas as f32]).collect());
        });
        let midplane_pc = columns.iter().map(|c| c.0).collect();
        Self { half_width_pc, spacing_pc, side, midplane_pc, layers: columns.into_iter().flat_map(|c| c.1).collect() }
    }

    fn holds(&self, x: f64, y: f64) -> bool {
        x.abs() < self.half_width_pc && y.abs() < self.half_width_pc
    }

    /// The corners of the lattice cell around (x, y), and their weights there.
    fn corners(&self, x: f64, y: f64) -> [(usize, f64); 4] {
        let (u, v) = ((x + self.half_width_pc) / self.spacing_pc, (y + self.half_width_pc) / self.spacing_pc);
        let (i, j) = (u as usize, v as usize);
        let (u, v) = (u - i as f64, v - j as f64);
        let corner = j * self.side + i;
        [(corner, (1. - u) * (1. - v)), (corner + 1, u * (1. - v)), (corner + self.side, (1. - u) * v), (corner + self.side + 1, u * v)]
    }

    fn midplane(&self, corners: &[(usize, f64); 4]) -> f64 {
        corners.iter().map(|&(c, w)| w * f64::from(self.midplane_pc[c])).sum()
    }

    /// A_V per pc and ionised hydrogen (cm⁻³) at a point the lattice holds.
    fn at(&self, [x, y, z]: Vec3) -> [f64; 2] {
        let corners = self.corners(x, y);
        let height = z - self.midplane(&corners);
        let k = HEIGHTS as f64 * (1. + height / (HEIGHT_PC + height.abs()));
        let below = (k as usize).min(2 * HEIGHTS - 1);
        let up = k - below as f64;
        let mut sum = [0.; 2];
        for (c, w) in corners {
            let at = c * (2 * HEIGHTS + 1) + below;
            for (i, s) in sum.iter_mut().enumerate() {
                *s += w * (f64::from(self.layers[at][i]) * (1. - up) + f64::from(self.layers[at + 1][i]) * up);
            }
        }
        sum
    }
}

impl SmoothDust {
    fn of(m: &Medium, seed: u64) -> Arc<OnceLock<SmoothDust>> {
        static CACHE: PerSeed<OnceLock<SmoothDust>> = PerSeed::new(2);
        let slot = CACHE.get(seed, OnceLock::new);
        slot.get_or_init(|| SmoothDust { levels: [Columns::new(m, 4000., 40.), Columns::new(m, 32000., 200.)] });
        slot
    }

    fn at(&self, p: Vec3) -> [f64; 2] {
        self.levels.iter().find(|l| l.holds(p[0], p[1])).map_or([0.; 2], |l| l.at(p))
    }

    /// Height (pc) of a point above the gas mid-plane; outside the disc, above the plane.
    fn height(&self, p: Vec3) -> f64 {
        p[2] - self.levels.iter().find(|l| l.holds(p[0], p[1])).map_or(0., |l| l.midplane(&l.corners(p[0], p[1])))
    }

    /// A_V and ionised hydrogen (cm⁻³ pc) from `s0` to `s1` pc along a sight line.
    fn segment(&self, o: Vec3, d: Vec3, s0: f64, s1: f64) -> [f32; 2] {
        let ds = s1 - s0;
        let at = |s: f64| -> Vec3 { std::array::from_fn(|k| o[k] + s * d[k]) };
        let mid = at(0.5 * (s0 + s1));
        // Steps short against the layers' thickness near the plane, and against the arms everywhere.
        let rise = (ds * d[2]).abs();
        let above = (mid[2].abs() - 0.5 * rise - 500.).max(0.);
        let steps = (ds / 250.).max(rise / (40. + 0.3 * above)).ceil().clamp(1., 64.) as usize;
        let step = ds / steps as f64;
        let sum = (0..steps).map(|k| self.at(at(s0 + (k as f64 + 0.5) * step))).fold([0.; 2], |s, v| [s[0] + v[0], s[1] + v[1]]);
        sum.map(|v| (v * step) as f32)
    }
}

/// A_V and ionised hydrogen (cm⁻³ pc) of the medium near Sol that is neither a body nor smooth, per shell, on a lattice of sight
/// lines through every `step`-th texel corner.
struct Rest {
    step: usize,
    side: usize,
    /// Shells it reaches.
    shells: usize,
    /// Per face and lattice point: empty where the line misses it.
    layers: Vec<Vec<[f32; 2]>>,
}

impl Rest {
    fn new(m: &Medium, o: Vec3, n: usize, edges: &[f64]) -> Self {
        let to_sun: Vec3 = std::array::from_fn(|k| model::SUN[k] - o[k]);
        let away = length(to_sun);
        let wanted = REST_DETAIL_PC / away.max(REST_REACH_PC.0) * n as f64 / 2.;
        let step = (wanted.max(1.).ceil() as usize).next_power_of_two().min(TILE);
        let side = n.div_ceil(step) + 1;
        let shells = edges.partition_point(|&e| e < away + REST_REACH_PC.1).min(edges.len() - 1) + 1;
        let mut layers = vec![Vec::new(); 6 * side * side];
        parallel(&mut layers, |i, line| {
            let at = |k: usize| 2. * (k * step).min(n) as f64 / n as f64 - 1.;
            let d = ray(i / side / side, at(i % side), at(i / side % side));
            let along = (0..3).map(|k| to_sun[k] * d[k]).sum::<f64>();
            let nearest = length(std::array::from_fn(|k| to_sun[k] - along.max(0.) * d[k]));
            if nearest > REST_REACH_PC.1 {
                return;
            }
            let point = |s: f64| std::array::from_fn(|k| o[k] + s * d[k]);
            *line = (0..shells)
                .map(|k| {
                    let (s0, s1) = (if k == 0 { 0. } else { edges[k - 1] }, edges[k]);
                    if s1 < along - REST_REACH_PC.1 || s0 > along + REST_REACH_PC.1 {
                        return [0.; 2];
                    }
                    let [reddening, ionised] = m.remaining_layers(point(s0), point(s1));
                    [(reddening * Band::LandoltV.extinction_per_reddening()) as f32, ionised as f32]
                })
                .collect();
        });
        Self { step, side, shells, layers }
    }
}

/// Everything needed to draw the dust in front of any tile of an observer's sky.
pub(crate) struct Veil<'a> {
    observer: Vec3,
    n: usize,
    edges: &'a [f64],
    min_pc: f64,
    bodies: Vec<DustBody<'a>>,
    /// The bodies in view of each tile, by [`Veil::slot`].
    in_view: Vec<Vec<u32>>,
    tiles: usize,
    smooth: Arc<OnceLock<SmoothDust>>,
    rest: Rest,
}

/// The dust in front of one tile's texels, per shell: `av[shell * texels + t]` is the A_V the shell
/// adds, `molecular` the part of it in molecular gas, `ionised` the shell's diffuse warm ionised
/// hydrogen (cm⁻³ pc). The last two are empty unless asked for.
pub(crate) struct TileDust {
    pub av: Vec<f32>,
    pub molecular: Vec<f32>,
    pub ionised: Vec<f32>,
}

/// What a tile's dust is wanted with.
#[derive(Clone, Copy, Default)]
pub(crate) struct Wanted {
    pub molecular: bool,
    pub ionised: bool,
}

impl TileDust {
    /// A_V in front of `distance` pc at texel t of `texels`.
    pub fn av_to(&self, t: usize, texels: usize, edges: &[f64], distance: f64) -> f64 {
        let k = edges.partition_point(|&e| e <= distance);
        let whole: f64 = (0..k).map(|k| f64::from(self.av[k * texels + t])).sum();
        if k == edges.len() {
            return whole;
        }
        let from = if k == 0 { 0. } else { edges[k - 1] };
        whole + f64::from(self.av[k * texels + t]) * (distance - from) / (edges[k] - from)
    }
}

/// The part of a tile's face plane a ball's outline fits in: u and v from the lowest to the highest.
fn outline(c: Vec3, r: f64, face: usize) -> Option<[(f64, f64); 2]> {
    let axis = face / 2;
    let front = if face.is_multiple_of(2) { c[axis] } else { -c[axis] };
    let one = |across: f64| -> Option<(f64, f64)> {
        let d2 = front * front + across * across - r * r;
        if d2 <= 0. {
            return Some((f64::NEG_INFINITY, f64::INFINITY));
        }
        if front > r {
            // The tangents from the observer: (across − u front)² = r² (1 + u²).
            let (a, b, s) = (front * front - r * r, across * front, r * d2.sqrt());
            return Some(((b - s) / a, (b + s) / a));
        }
        let (toward, spread) = (across.atan2(front), (r / (d2 + r * r).sqrt()).asin());
        let half = 0.5 * PI;
        let tangent = |a: f64| if a <= -half { f64::NEG_INFINITY } else if a >= half { f64::INFINITY } else { a.tan() };
        // Behind the observer an outline can wrap past ±π.
        let reach = |lo: f64, hi: f64| (hi > -half && lo < half).then(|| (tangent(lo), tangent(hi)));
        [0., 2. * PI, -2. * PI].into_iter().filter_map(|turn| reach(toward - spread + turn, toward + spread + turn)).reduce(|a, b| (a.0.min(b.0), a.1.max(b.1)))
    };
    Some([one(c[(axis + 1) % 3])?, one(c[(axis + 2) % 3])?])
}

/// The texels [from, to) of a face whose centres lie in `span`.
fn covered(span: (f64, f64), n: usize) -> (usize, usize) {
    let at = |u: f64| ((u.clamp(-2., 2.) + 1.) * 0.5 * n as f64 - 0.5).ceil().clamp(0., n as f64) as usize;
    (at(span.0), at(span.1))
}

/// One tile being drawn.
struct Canvas<'a> {
    edges: &'a [f64],
    observer: Vec3,
    tile: Tile,
    n: usize,
    directions: &'a [Vec3],
    dust: TileDust,
}

impl Canvas<'_> {
    /// Calls `f` with every texel of the tile in the outline of a ball at `c` from the observer.
    fn over(&self, c: Vec3, r: f64, mut f: impl FnMut(std::ops::Range<usize>)) {
        let Some([u, v]) = outline(c, r, self.tile.face) else { return };
        let clip = |(a, b): (usize, usize), (lo, hi): (usize, usize)| (a.max(lo), b.min(hi));
        let (columns, rows) = (clip(covered(u, self.n), self.tile.columns), clip(covered(v, self.n), self.tile.rows));
        if columns.0 >= columns.1 {
            return;
        }
        for row in rows.0..rows.1 {
            let start = (row - self.tile.rows.0) * self.tile.width();
            f(start + columns.0 - self.tile.columns.0..start + columns.1 - self.tile.columns.0);
        }
    }

    fn shell_at(&self, s: f64) -> usize {
        self.edges.partition_point(|&e| e <= s).min(self.edges.len() - 1)
    }

    fn sphere(&mut self, ball: &DustSphere) {
        // The gas that goes with its dust, if it is wanted.
        if ball.molecular && !self.dust.molecular.is_empty() {
            let mut gas = std::mem::take(&mut self.dust.molecular);
            self.ball(ball, Some((&mut gas, 1.)));
            self.dust.molecular = gas;
        } else if ball.ionised != 0. && !self.dust.ionised.is_empty() {
            let mut gas = std::mem::take(&mut self.dust.ionised);
            let av = ball.reddening_pc2 * Band::LandoltV.extinction_per_reddening();
            self.ball(ball, Some((&mut gas, (ball.ionised / av) as f32)));
            self.dust.ionised = gas;
        } else {
            self.ball(ball, None);
        }
    }

    /// Draws a ball's dust, and gas of so much per A_V with it.
    fn ball(&mut self, ball: &DustSphere, mut gas: Option<(&mut [f32], f32)>) {
        let c: Vec3 = std::array::from_fn(|k| ball.centre_pc[k] - self.observer[k]);
        let distance = length(c);
        if distance - ball.radius_pc > *self.edges.last().unwrap() {
            return;
        }
        let texels = self.directions.len();
        let r = ball.radius_pc.max(SMALLEST_TEXELS * 2. / self.n as f64 * distance);
        let (inverse, square) = (1. / (r * r), distance * distance);
        let total = ball.reddening_pc2 * Band::LandoltV.extinction_per_reddening();
        let shell = self.shell_at(distance);
        let start = |k: usize| if k == 0 { 0. } else { self.edges[k - 1] };
        let mut runs: [Option<std::ops::Range<usize>>; TILE] = [const { None }; TILE];
        let mut count = 0;
        self.over(c, r, |run| {
            runs[count] = Some(run);
            count += 1;
        });
        // A ball thin against its shell goes in it whole; others are shared out along the line.
        if r < 0.25 * (self.edges[shell] - start(shell)) && distance > r {
            let peak = total * 3.5 / PI * inverse;
            for run in runs.into_iter().take(count).flatten() {
                let at = shell * texels;
                let directions = &self.directions[run.clone()];
                let add = |out: &mut [f32], peak: f64| {
                    for (o, d) in out.iter_mut().zip(directions) {
                        let along = c[0] * d[0] + c[1] * d[1] + c[2] * d[2];
                        let w = (1. - (square - along * along) * inverse).max(0.);
                        *o += (peak * w * w * w.sqrt()) as f32;
                    }
                };
                add(&mut self.dust.av[at + run.start..at + run.end], peak);
                if let Some((gas, per_av)) = &mut gas {
                    add(&mut gas[at + run.start..at + run.end], peak * f64::from(*per_av));
                }
            }
            return;
        }
        let central = gx_galaxy::medium::ball_central_density(total, r);
        for run in runs.into_iter().take(count).flatten() {
            for t in run {
                let d = self.directions[t];
                let along = c[0] * d[0] + c[1] * d[1] + c[2] * d[2];
                let w = 1. - (square - along * along) * inverse;
                if w <= 0. {
                    continue;
                }
                let half = w.sqrt() * r;
                // ∫ (w − q²/r²)² dq.
                let within = |s: f64| {
                    let q = (s - along).clamp(-half, half);
                    let x = q * q * inverse;
                    q * (w * w - x * (2. / 3. * w - 0.2 * x))
                };
                let mut k = self.shell_at((along - half).max(0.));
                let mut before = within(start(k));
                while k < self.edges.len() && start(k) < along + half {
                    let next = within(self.edges[k]);
                    let av = (central * (next - before)) as f32;
                    self.dust.av[k * texels + t] += av;
                    if let Some((gas, per_av)) = &mut gas {
                        gas[k * texels + t] += av * *per_av;
                    }
                    before = next;
                    k += 1;
                }
            }
        }
    }

    fn piece(&mut self, piece: DustPiece) {
        let shell = match piece {
            DustPiece::Sphere(ball) => return self.sphere(&ball),
            DustPiece::Shell(shell) => shell,
        };
        let (centre, r) = shell.bound();
        let c: Vec3 = std::array::from_fn(|k| centre[k] - self.observer[k]);
        let distance = length(c);
        if r < SMALLEST_TEXELS * 2. / self.n as f64 * distance {
            return self.sphere(&shell.as_sphere());
        }
        let (first, last) = (self.shell_at((distance - r).max(0.)), self.shell_at(distance + r));
        let mut runs = Vec::new();
        self.over(c, r, |run| runs.push(run));
        let texels = self.directions.len();
        for k in first..=last {
            let from = if k == 0 { 0. } else { self.edges[k - 1] };
            for t in runs.iter().cloned().flatten() {
                let d = self.directions[t];
                let start = std::array::from_fn(|i| self.observer[i] + from * d[i]);
                self.dust.av[k * texels + t] += (shell.reddening(start, d, self.edges[k] - from) * Band::LandoltV.extinction_per_reddening()) as f32;
            }
        }
    }
}

impl<'a> Veil<'a> {
    /// `edges` are the distances (pc) between the shells, the first starting at the observer; `n` is
    /// the texels per face edge.
    pub fn new(m: &'a Medium, seed: u64, observer: Vec3, n: usize, edges: &'a [f64]) -> Self {
        Self::new_range(m, seed, observer, n, edges, 0.)
    }

    /// Like [`Veil::new`], but skips all dust closer than `min_pc` (for distance-layer bakes).
    pub fn new_range(m: &'a Medium, seed: u64, observer: Vec3, n: usize, edges: &'a [f64], min_pc: f64) -> Self {
        let bodies = m.dust_bodies();
        let tiles = n.div_ceil(TILE);
        let farthest = *edges.last().unwrap();
        // Which tiles each body covers, in chunks of bodies.
        let mut found: Vec<Vec<(u32, u32)>> = vec![Vec::new(); bodies.len().div_ceil(1024)];
        parallel(&mut found, |chunk, out| {
            for (b, body) in bodies.iter().enumerate().skip(chunk * 1024).take(1024) {
                let (centre, radius) = body.bound();
                let c: Vec3 = std::array::from_fn(|k| centre[k] - observer[k]);
                let distance = length(c);
                if distance - radius > farthest || distance + radius < min_pc {
                    continue;
                }
                // The widest it is drawn: its own smallest pieces can be spread past its edge.
                let r = radius + SMALLEST_TEXELS * 2. / n as f64 * distance;
                for face in 0..6 {
                    let Some([u, v]) = outline(c, r, face) else { continue };
                    let (columns, rows) = (covered(u, n), covered(v, n));
                    if columns.0 >= columns.1 || rows.0 >= rows.1 {
                        continue;
                    }
                    for row in rows.0 / TILE..=(rows.1 - 1) / TILE {
                        for column in columns.0 / TILE..=(columns.1 - 1) / TILE {
                            out.push((((face * tiles + row) * tiles + column) as u32, b as u32));
                        }
                    }
                }
            }
        });
        let mut in_view = vec![Vec::new(); 6 * tiles * tiles];
        for (slot, body) in found.into_iter().flatten() {
            in_view[slot as usize].push(body);
        }
        Self { observer, n, edges, min_pc, bodies, in_view, tiles, smooth: SmoothDust::of(m, seed), rest: Rest::new(m, observer, n, edges) }
    }

    /// The dust in front of a tile, whose texels look along `directions`.
    pub fn tile(&self, tile: Tile, directions: &[Vec3], wanted: Wanted) -> TileDust {
        let cells = self.edges.len() * directions.len();
        let gas = |wanted: bool| vec![0.; if wanted { cells } else { 0 }];
        let dust = TileDust { av: vec![0.; cells], molecular: gas(wanted.molecular), ionised: gas(wanted.ionised) };
        let mut canvas = Canvas { edges: self.edges, observer: self.observer, tile, n: self.n, directions, dust };
        self.draw_bodies(&mut canvas);
        self.draw_smooth(&mut canvas);
        self.draw_rest(&mut canvas);
        // Where a wall's swept gas and the layer it left are sampled apart, their sum can dip below none.
        canvas.dust.av.iter_mut().chain(&mut canvas.dust.ionised).for_each(|v| *v = v.max(0.));
        canvas.dust.molecular.iter_mut().zip(&canvas.dust.av).for_each(|(m, a)| *m = m.clamp(0., *a));
        if self.min_pc > 0. {
            let texels = directions.len();
            for (k, &edge) in self.edges.iter().enumerate() {
                if edge <= self.min_pc {
                    canvas.dust.av[k * texels..(k + 1) * texels].fill(0.);
                    if !canvas.dust.molecular.is_empty() {
                        canvas.dust.molecular[k * texels..(k + 1) * texels].fill(0.);
                    }
                    if !canvas.dust.ionised.is_empty() {
                        canvas.dust.ionised[k * texels..(k + 1) * texels].fill(0.);
                    }
                }
            }
        }
        canvas.dust
    }

    /// Height (pc) of a point above the gas mid-plane.
    pub fn height(&self, p: Vec3) -> f64 {
        self.smooth.get().unwrap().height(p)
    }

    fn draw_bodies(&self, canvas: &mut Canvas) {
        let tile = canvas.tile;
        // The cone that holds the tile.
        let at = |k: usize| 2. * k as f64 / self.n as f64 - 1.;
        let corners = [(tile.columns.0, tile.rows.0), (tile.columns.1, tile.rows.0), (tile.columns.0, tile.rows.1), (tile.columns.1, tile.rows.1)].map(|(x, y)| ray(tile.face, at(x), at(y)));
        let axis = crate::unit(std::array::from_fn(|k| corners.iter().map(|c| c[k]).sum()));
        let cos = corners.iter().map(|c| (0..3).map(|k| c[k] * axis[k]).sum::<f64>()).fold(1., f64::min);
        let sin = (1. - cos * cos).sqrt();
        let texel = 2. / self.n as f64;
        let farthest = *self.edges.last().unwrap();
        let min_pc = self.min_pc;
        let view = |centre: Vec3, radius: f64| {
            let c: Vec3 = std::array::from_fn(|k| centre[k] - self.observer[k]);
            let square = c[0] * c[0] + c[1] * c[1] + c[2] * c[2];
            let along = c[0] * axis[0] + c[1] * axis[1] + c[2] * axis[2];
            let across = (square - along * along).max(0.).sqrt();
            let distance = square.sqrt();
            if distance + radius < min_pc || distance - radius > farthest {
                return None;
            }
            let reach = radius.max(SMALLEST_TEXELS * texel * distance);
            // How far the centre is outside the cone.
            (across * cos - along * sin < reach && along > -reach).then(|| (distance - radius).max(0.) * texel)
        };
        let (columns, rows) = (tile.columns.0 / TILE, tile.rows.0 / TILE);
        // Tiles need not start on the grid the bodies are listed by, and a body can be on several lists.
        let mut listed: Vec<u32> = Vec::new();
        for row in rows..=(tile.rows.1 - 1) / TILE {
            for column in columns..=(tile.columns.1 - 1) / TILE {
                listed.extend(&self.in_view[(tile.face * self.tiles + row) * self.tiles + column]);
            }
        }
        listed.sort_unstable();
        listed.dedup();
        for b in listed {
            self.bodies[b as usize].draw(&view, &mut |piece| canvas.piece(piece));
        }
    }

    fn draw_smooth(&self, canvas: &mut Canvas) {
        let smooth = self.smooth.get().unwrap();
        let texels = canvas.directions.len();
        let line = |d: Vec3, k: usize| smooth.segment(self.observer, d, if k == 0 { 0. } else { self.edges[k - 1] }, self.edges[k]);
        let mut step = TILE;
        while step > 1 && step as f64 * 2. / self.n as f64 > SMOOTH_RAD {
            step /= 2;
        }
        if step == 1 {
            for k in 0..self.edges.len() {
                for (t, (o, &d)) in canvas.dust.av[k * texels..].iter_mut().zip(canvas.directions).enumerate() {
                    let [av, ionised] = line(d, k);
                    *o += av;
                    if let Some(o) = canvas.dust.ionised.get_mut(k * texels + t) {
                        *o += ionised;
                    }
                }
            }
            return;
        }
        let lattice = Lattice::new(canvas.tile, step, self.n);
        let nodes: Vec<Vec3> = lattice.nodes().map(|(x, y)| ray(canvas.tile.face, x, y)).collect();
        for k in 0..self.edges.len() {
            let (av, ionised): (Vec<f32>, Vec<f32>) = nodes.iter().map(|&d| line(d, k).into()).unzip();
            lattice.add(&av, &mut canvas.dust.av[k * texels..(k + 1) * texels]);
            if !canvas.dust.ionised.is_empty() {
                lattice.add(&ionised, &mut canvas.dust.ionised[k * texels..(k + 1) * texels]);
            }
        }
    }

    fn draw_rest(&self, canvas: &mut Canvas) {
        let (rest, texels) = (&self.rest, canvas.directions.len());
        let lattice = Lattice::new(canvas.tile, rest.step, self.n);
        let lines: Vec<&[[f32; 2]]> = lattice.indices().map(|(x, y)| &rest.layers[(canvas.tile.face * rest.side + y) * rest.side + x][..]).collect();
        if lines.iter().all(|l| l.is_empty()) {
            return;
        }
        for k in 0..rest.shells {
            for (i, out) in [&mut canvas.dust.av, &mut canvas.dust.ionised].into_iter().enumerate() {
                let values: Vec<f32> = lines.iter().map(|l| l.get(k).map_or(0., |v| v[i])).collect();
                if !out.is_empty() && values.iter().any(|&v| v != 0.) {
                    lattice.add(&values, &mut out[k * texels..(k + 1) * texels]);
                }
            }
        }
    }
}

/// Points every `step` texel corners of a face, those around one tile.
pub(crate) struct Lattice {
    step: usize,
    n: usize,
    columns: (usize, usize),
    rows: (usize, usize),
    /// Per tile column and row, the lattice cell and the place in it.
    across: Vec<(usize, f32)>,
    down: Vec<(usize, f32)>,
}

impl Lattice {
    pub fn new(tile: Tile, step: usize, n: usize) -> Self {
        let span = |(from, to): (usize, usize)| (from / step, to.div_ceil(step));
        let (columns, rows) = (span(tile.columns), span(tile.rows));
        let places = |(from, to): (usize, usize), first: usize| {
            (from..to)
                .map(|i| {
                    let cell = i / step;
                    let width = ((cell + 1) * step).min(n) - cell * step;
                    (cell - first, (i as f32 + 0.5 - (cell * step) as f32) / width as f32)
                })
                .collect()
        };
        Self { step, n, columns, rows, across: places(tile.columns, columns.0), down: places(tile.rows, rows.0) }
    }

    /// Column and row of each point on the face's own lattice.
    pub fn indices(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        (self.rows.0..=self.rows.1).flat_map(|y| (self.columns.0..=self.columns.1).map(move |x| (x, y)))
    }

    /// u and v of each point.
    pub fn nodes(&self) -> impl Iterator<Item = (f64, f64)> + '_ {
        let at = |k: usize| 2. * (k * self.step).min(self.n) as f64 / self.n as f64 - 1.;
        self.indices().map(move |(x, y)| (at(x), at(y)))
    }

    /// Add the bilinear mean of the points' values to every texel.
    pub fn add(&self, values: &[f32], out: &mut [f32]) {
        let side = self.columns.1 - self.columns.0 + 1;
        for (row, &(y, v)) in out.chunks_mut(self.across.len()).zip(&self.down) {
            let (low, high) = (&values[y * side..], &values[(y + 1) * side..]);
            for (o, &(x, u)) in row.iter_mut().zip(&self.across) {
                *o += (low[x] * (1. - u) + low[x + 1] * u) * (1. - v) + (high[x] * (1. - u) + high[x + 1] * u) * v;
            }
        }
    }
}

/// The directions of a tile's texels.
pub(crate) fn directions(tile: Tile, n: usize) -> Vec<Vec3> {
    (tile.rows.0..tile.rows.1).flat_map(|row| (tile.columns.0..tile.columns.1).map(move |column| ray(tile.face, uv(column, n), uv(row, n)))).collect()
}

/// Every tile of a cube, each with the tile that mirrors it in the Galactic plane unless it is its own.
pub(crate) fn tiles(n: usize) -> Vec<(Tile, Option<Tile>)> {
    let pieces = |to: usize| (0..to.div_ceil(TILE)).map(move |k| (k * TILE, ((k + 1) * TILE).min(to)));
    let mirror = |(a, b): (usize, usize)| (n - b, n - a);
    // The faces whose u or v runs across the plane pair their two halves, a middle line alone.
    let half: Vec<((usize, usize), bool)> = pieces(n / 2).map(|p| (p, true)).chain((n % 2 == 1).then_some(((n / 2, n / 2 + 1), false))).collect();
    let mut out = Vec::new();
    for face in 0..4 {
        for along in pieces(n) {
            for &(across, paired) in &half {
                let make = |across| if face < 2 { Tile { face, columns: along, rows: across } } else { Tile { face, columns: across, rows: along } };
                out.push((make(across), paired.then(|| make(mirror(across)))));
            }
        }
    }
    for columns in pieces(n) {
        for rows in pieces(n) {
            out.push((Tile { face: 4, columns, rows }, Some(Tile { face: 5, columns, rows })));
        }
    }
    out
}

/// Transmission through `av` mag of V extinction in a band of `relative` extinction, none past
/// [`crate::OPAQUE`]: 10^(−0.4 av relative) to about 1 part in 10⁶, for the compiler to vectorise.
pub(crate) fn transmission(av: &[f32], relative: f64, out: &mut [f32]) {
    let k = (-0.4 * relative * std::f64::consts::LOG2_10) as f32;
    let opaque = (-0.4 * crate::OPAQUE * std::f64::consts::LOG2_10) as f32;
    // Adding 1.5 × 2²³ leaves the nearest whole number in the low bits.
    const ROUND: f32 = 12_582_912.;
    for (o, &av) in out.iter_mut().zip(av) {
        let x = av * k;
        let shown = if x < opaque { 0. } else { 1. };
        let x = if x < opaque { opaque } else { x };
        let rounded = x + ROUND;
        let y = (x - (rounded - ROUND)) * std::f32::consts::LN_2;
        let power = f32::from_bits((rounded.to_bits().wrapping_sub(ROUND.to_bits()).wrapping_add(127)) << 23);
        *o = shown * power * (1. + y * (1. + y * (0.5 + y * (1. / 6. + y * (1. / 24. + y * (1. / 120. + y / 720.))))));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn transmission_is_the_power_of_ten_it_stands_for() {
        let av: Vec<f32> = (0..4000).map(|k| k as f32 * 0.01).collect();
        for relative in [0.05, 1., 2.7] {
            let mut out = vec![0.; av.len()];
            transmission(&av, relative, &mut out);
            for (a, t) in av.iter().zip(out) {
                let exact = if f64::from(*a) * relative > crate::OPAQUE + 1e-4 { 0. } else { 10f64.powf(-0.4 * f64::from(*a) * relative) };
                assert!((f64::from(t) - exact).abs() <= 3e-6 * exact || (f64::from(*a) * relative - crate::OPAQUE).abs() < 1e-3, "{a} mag × {relative}: {t} against {exact}");
            }
        }
    }

    #[test]
    fn tiles_and_their_mirror_images_cover_every_texel_once() {
        for n in [1, 5, 33, 64, 100] {
            let mut seen = vec![0; 6 * n * n];
            for (a, b) in tiles(n) {
                let directions_a = directions(a, n);
                for tile in [Some(a), b].into_iter().flatten() {
                    for t in 0..tile.len() {
                        assert_eq!(tile.find(tile.texel(t, n), n), Some(t));
                        seen[tile.texel(t, n)] += 1;
                    }
                }
                if let Some(b) = b {
                    for (t, d) in directions_a.iter().enumerate() {
                        assert!(b.find(crate::mirrored(a.texel(t, n), n), n).is_some());
                        assert_eq!(d.len(), 3);
                    }
                }
            }
            assert!(seen.iter().all(|&s| s == 1), "n {n}");
        }
    }

    /// Every texel whose line meets a ball is inside its outline, wherever the ball is.
    #[test]
    fn an_outline_holds_every_line_that_meets_the_ball() {
        let n = 24;
        let mut rng = gx_core::rng::Rng::keyed(1, b"outline", &[0]);
        for _ in 0..3000 {
            let c: Vec3 = std::array::from_fn(|_| 4. * rng.random() - 2.);
            let r = 1.5 * rng.random() * rng.random();
            for face in 0..6 {
                let boxed = outline(c, r, face).map(|[u, v]| (covered(u, n), covered(v, n)));
                for j in 0..n {
                    for i in 0..n {
                        let d = ray(face, uv(i, n), uv(j, n));
                        let along = (0..3).map(|k| c[k] * d[k]).sum::<f64>();
                        let nearest = length(std::array::from_fn(|k| c[k] - along.max(0.) * d[k]));
                        if nearest < 0.999 * r {
                            let (u, v) = boxed.unwrap_or(((0, 0), (0, 0)));
                            assert!((u.0..u.1).contains(&i) && (v.0..v.1).contains(&j), "ball {c:?} of {r} on face {face}, texel {i}, {j}: {u:?} {v:?}");
                        }
                    }
                }
            }
        }
    }
}
