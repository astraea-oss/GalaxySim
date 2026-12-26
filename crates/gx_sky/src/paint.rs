//! Lights every texel tile by tile: starlight, dust-scattered starlight, dust emission and nebular
//! lines through the shells of a tile's dust ([`crate::veil`]), then the discrete sources among and
//! behind them, each dimmed by the dust in front of it on the texel's own sight line.
//!
//! Dust has structure down to the texel and is known there. What it is lit by has not: the starlight
//! grid's cells are 125 pc, so the light a unit of dust scatters or emits is evaluated on a coarser
//! lattice of sight lines ([`LIT_CELLS`]) and interpolated, before it meets the texel's own dust. The
//! diffuse ionised gas likewise takes its own density at the texel and the conditions it is in
//! ([`EmissionTable`]) from a lattice.
use crate::galaxies::Lights;
use crate::scatter::Scattering;
use crate::nebulae::EmissionTable;
use crate::veil::{Lattice, TILE, Tile, TileDust, Veil, Wanted, directions, tiles, transmission};
use crate::{
    Bands, CellStructures, DISC_RADIUS_PC, HALF_HEIGHT_PC, LUMINOSITY_FUNCTIONS, Request, Shells, Starlight, Vec3, dust::{DustState, dust_to_hydrogen_mass_ratio, emission_per_hydrogen},
    lines::{ALL_LINES, LINES}, luminosity_functions_along, mirrored, model, parallel_with, ray, ray_position,
};
use gx_galaxy::{extinction::Band, medium::Medium};
use std::sync::Mutex;

/// Cells per face edge, at least, of the lattice the starlight on the dust is evaluated on.
const LIT_CELLS: usize = 64;
/// Cells per face edge, at least, of the lattice the diffuse ionised gas's conditions, which change
/// over hundreds of parsecs of height, are evaluated on.
const LINE_CELLS: usize = 128;

/// The spacing in texels of a lattice of at least `cells` per edge.
fn lattice_step(n: usize, cells: usize) -> usize {
    let most = (n / cells).max(1);
    if most.is_power_of_two() { most } else { most.next_power_of_two() / 2 }
}

/// Light from a discrete source over the texels it covers, before the dust in front of it.
pub(crate) struct Glow {
    pub texel: u32,
    pub source: u32,
    /// How far along the texel's line it is (pc).
    pub distance: f32,
    /// Where on the source's profile, or how much of its light.
    pub at: f32,
}
pub(crate) enum GlowSource {
    /// Radiance per line (W m⁻² sr⁻¹) at positions 0, 1, 2 …, linear between.
    Lines(Vec<[f32; LINES]>),
    /// Output band and radiance (W m⁻² sr⁻¹) per unit of `at`; `scattered` if it is scattered starlight.
    Bands { radiance: Vec<(usize, f64)>, scattered: bool },
}
#[derive(Default)]
pub(crate) struct Glows {
    pub glows: Vec<Glow>,
    pub sources: Vec<GlowSource>,
}
impl Glows {
    pub fn add(&mut self, source: GlowSource, over: impl IntoIterator<Item = (usize, f64, f64)>) {
        let k = self.sources.len() as u32;
        self.sources.push(source);
        self.glows.extend(over.into_iter().map(|(texel, distance, at)| Glow { texel: texel as u32, source: k, distance: distance as f32, at: at as f32 }));
    }
}

/// Things at texels, found by tile.
struct ByTile {
    n: usize,
    items: Vec<Vec<u32>>,
}
impl ByTile {
    fn new(n: usize, texels: impl Iterator<Item = usize>) -> Self {
        let tiles = n.div_ceil(TILE);
        let mut items = vec![Vec::new(); 6 * tiles * tiles];
        for (k, i) in texels.enumerate() {
            items[(i / n / n * tiles + i / n % n / TILE) * tiles + i % n / TILE].push(k as u32);
        }
        Self { n, items }
    }
    /// The things in a tile whose texel `at` gives, with their place in it.
    fn within(&self, tile: Tile, at: impl Fn(u32) -> usize) -> impl Iterator<Item = (usize, usize)> {
        let tiles = self.n.div_ceil(TILE);
        let rows = tile.rows.0 / TILE..=(tile.rows.1 - 1) / TILE;
        rows.flat_map(move |row| (tile.columns.0 / TILE..=(tile.columns.1 - 1) / TILE).map(move |column| (tile.face * tiles + row) * tiles + column))
            .flat_map(|slot| self.items[slot].iter())
            .filter_map(move |&k| tile.find(at(k), self.n).map(|t| (t, k as usize)))
    }
}

pub(crate) struct Painter<'a> {
    request: &'a Request,
    n: usize,
    bands: &'a Bands,
    shells: &'a Shells,
    veil: &'a Veil<'a>,
    /// The unresolved flux per star of each shell and luminosity function.
    unresolved: &'a [Vec<f64>],
    starlight: &'a Starlight,
    scattering: Option<&'a Scattering>,
    lines: Option<EmissionTable>,
    glows: Glows,
    glows_by_tile: ByTile,
    lights: Lights,
    lights_by_tile: ByTile,
    /// First shell index marched (for distance-layer bakes; 0 for a full bake).
    start_shell: usize,
    /// Whether to include other galaxies and the extragalactic background floor.
    include_galaxies: bool,
    /// Hydrogen (m⁻²) whose dust, at the emission table's dust-to-gas ratio, gives 1 mag of A_V.
    hydrogen_per_av: f64,
}

/// A cube per requested band: all light, the scattered starlight in it, and the layer's dust
/// transmittance (0..=1) through the marched shells.
pub(crate) struct Painted {
    pub light: Vec<Vec<f64>>,
    pub scattered: Vec<Vec<f64>>,
    pub transmittance: Vec<Vec<f64>>,
}

/// One tile as it is painted.
struct Side {
    tile: Tile,
    directions: Vec<Vec3>,
    dust: TileDust,
    /// A_V in front of the current shell and behind it.
    av: Vec<f32>,
    /// Transmission per band, then per line, in front of the shell and behind it.
    before: Vec<Vec<f32>>,
    after: Vec<Vec<f32>>,
    light: Vec<Vec<f32>>,
    scattered: Vec<Vec<f32>>,
}

impl<'a> Painter<'a> {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        request: &'a Request,
        n: usize,
        m: &Medium,
        bands: &'a Bands,
        shells: &'a Shells,
        veil: &'a Veil<'a>,
        unresolved: &'a [Vec<f64>],
        (starlight, scattering): (&'a Starlight, Option<&'a Scattering>),
        glows: Glows,
        lights: Lights,
        start_shell: usize,
        include_galaxies: bool,
    ) -> Self {
        // The ratio is the same for any dust.
        let column = m.column(model::SUN, [0.; 3]);
        let grams_per_av = column.dust.total() / column.extinction(Band::LandoltV);
        Self {
            request,
            n,
            bands,
            shells,
            veil,
            unresolved,
            starlight,
            scattering,
            lines: bands.any_lines().then(|| EmissionTable::new(m, (0..LINES).filter(|&l| bands.line_weights.iter().any(|w| w[l] > 0.)).collect())),
            glows_by_tile: ByTile::new(n, glows.glows.iter().map(|g| g.texel as usize)),
            glows,
            lights_by_tile: ByTile::new(n, lights.lights.iter().map(|l| l.texel as usize)),
            lights,
            start_shell,
            include_galaxies,
            hydrogen_per_av: grams_per_av / (dust_to_hydrogen_mass_ratio() * 1.673_557_5e-24) * 1e4,
        }
    }

    pub fn paint(&self) -> Painted {
        let texels = 6 * self.n * self.n;
        let cubes = || vec![vec![0.; texels]; self.bands.slots.len()];
        let painted = Mutex::new(Painted { light: cubes(), scattered: cubes(), transmittance: cubes() });
        let mut tasks = tiles(self.n);
        parallel_with(&mut tasks, CellStructures::new, |structures, _, &mut (tile, mirror)| {
            let mut sides = vec![self.side(tile)];
            sides.extend(mirror.map(|m| self.side(m)));
            self.march(structures, &mut sides);
            let mut painted = painted.lock().unwrap();
            for side in sides {
                for t in 0..side.tile.len() {
                    let i = side.tile.texel(t, self.n);
                    for b in 0..side.light.len() {
                        painted.light[b][i] = f64::from(side.light[b][t]);
                        painted.scattered[b][i] = f64::from(side.scattered[b][t]);
                        painted.transmittance[b][i] = f64::from(side.before[b][t]);
                    }
                }
            }
        });
        painted.into_inner().unwrap()
    }

    fn side(&self, tile: Tile) -> Side {
        let directions = directions(tile, self.n);
        let (texels, nb) = (tile.len(), self.bands.slots.len());
        let channels = nb + self.lines.as_ref().map_or(0, |l| l.lines.len());
        Side {
            tile,
            dust: self.veil.tile(tile, &directions, Wanted { molecular: !self.bands.infrared.is_empty(), ionised: self.lines.is_some() }),
            directions,
            av: vec![0.; texels],
            before: vec![vec![1.; texels]; channels],
            after: vec![vec![1.; texels]; channels],
            light: vec![vec![0.; texels]; nb],
            scattered: vec![vec![0.; texels]; nb],
        }
    }

    fn march(&self, structures: &mut CellStructures, sides: &mut [Side]) {
        let edges = &self.shells.edges;
        // Each texel's place in the mirrored tile.
        let partner: Vec<usize> = match &sides[..] {
            [a, b] => (0..a.tile.len()).map(|t| b.tile.find(mirrored(a.tile.texel(t, self.n), self.n), self.n).unwrap()).collect(),
            _ => Vec::new(),
        };
        for k in self.start_shell..edges.len() {
            for side in sides.iter_mut() {
                self.dim(side, k);
                self.gas_and_dust(side, k);
            }
            if k > 0 {
                self.stars(structures, sides, &partner, k);
            }
            for side in sides.iter_mut() {
                std::mem::swap(&mut side.before, &mut side.after);
            }
            if sides.iter().all(|s| s.before.iter().flatten().all(|&t| t == 0.)) {
                break;
            }
        }
        for side in sides {
            self.sources(side);
            for (all, scattered) in side.light.iter_mut().zip(&side.scattered) {
                all.iter_mut().zip(scattered).for_each(|(a, s)| *a += s);
            }
        }
    }

    /// The dust of shell k in front of what lies behind it.
    fn dim(&self, side: &mut Side, k: usize) {
        let texels = side.av.len();
        for (av, within) in side.av.iter_mut().zip(&side.dust.av[k * texels..]) {
            *av += within;
        }
        let relative = self.bands.relative_extinction.iter().copied();
        let lines = self.lines.iter().flat_map(|l| l.lines.iter().map(|&i| ALL_LINES[i].extinction_per_av()));
        for (after, relative) in side.after.iter_mut().zip(relative.chain(lines)) {
            transmission(&side.av, relative, after);
        }
    }

    /// What shell k's dust scatters and emits, and its diffuse gas's lines.
    fn gas_and_dust(&self, side: &mut Side, k: usize) {
        let edges = &self.shells.edges;
        let (texels, face) = (side.av.len(), side.tile.face);
        let within = &side.dust.av[k * texels..(k + 1) * texels];
        let mut field = vec![0f32; texels];
        if within.iter().any(|&v| v > 0.) && (self.scattering.is_some() || !self.bands.infrared.is_empty()) {
            let lattice = Lattice::new(side.tile, lattice_step(self.n, LIT_CELLS), self.n);
            let from = if k == 0 { 0. } else { edges[k - 1] };
            let nodes: Vec<(Vec3, Vec3)> = lattice
                .nodes()
                .map(|(u, v)| {
                    let d = ray(face, u, v);
                    (d, ray_position(self.request.observer_pc, d, 0.5 * (from + edges[k])))
                })
                .collect();
            if let Some(scattering) = self.scattering {
                let sources: Vec<Vec<f32>> = nodes.iter().map(|&(d, mid)| scattering.source(self.starlight, mid, d)).collect();
                for (j, out) in scattering.outputs().enumerate() {
                    let (before, after) = (&side.before[out], &side.after[out]);
                    if before.iter().all(|&t| t == 0.) {
                        continue;
                    }
                    let values: Vec<f32> = sources.iter().map(|s| s[j]).collect();
                    field.fill(0.);
                    lattice.add(&values, &mut field);
                    for (((o, s), t0), t1) in side.scattered[out].iter_mut().zip(&field).zip(before).zip(after) {
                        *o += s * (t0 - t1);
                    }
                }
            }
            if !self.bands.infrared.is_empty() {
                let molecular = &side.dust.molecular[k * texels..(k + 1) * texels];
                let lit: Vec<(f64, f64)> = nodes
                    .iter()
                    .map(|&(_, mid)| {
                        let u = self.starlight.diffuse_intensity(mid);
                        (u, u * self.starlight.molecular_shielding(mid))
                    })
                    .collect();
                let mut dense = vec![0f32; texels];
                for &(out, band) in &self.bands.infrared {
                    let per_av = |u: f64, state| (self.hydrogen_per_av * emission_per_hydrogen(band, u, state) * band.log_width()) as f32;
                    field.fill(0.);
                    lattice.add(&lit.iter().map(|l| per_av(l.0, DustState::Diffuse)).collect::<Vec<_>>(), &mut field);
                    let shown = molecular.iter().any(|&m| m > 0.);
                    if shown {
                        dense.fill(0.);
                        lattice.add(&lit.iter().map(|l| per_av(l.1, DustState::Dense)).collect::<Vec<_>>(), &mut dense);
                    }
                    let (before, after, light) = (&side.before[out], &side.after[out], &mut side.light[out]);
                    for t in 0..texels {
                        *light.get_mut(t).unwrap() += (field[t] * (within[t] - molecular[t]) + dense[t] * molecular[t]) * 0.5 * (before[t] + after[t]);
                    }
                }
            }
        }
        if let Some(lines) = &self.lines {
            self.diffuse_lines(lines, side, k);
        }
    }

    /// The nebular lines of shell k's diffuse ionised gas.
    fn diffuse_lines(&self, table: &EmissionTable, side: &mut Side, k: usize) {
        let (texels, nb) = (side.av.len(), self.bands.slots.len());
        let gas = &side.dust.ionised[k * texels..(k + 1) * texels];
        let seen = |j: usize| side.before[nb + j].iter().any(|&t| t > 0.);
        if gas.iter().all(|&g| g <= 0.) || !(0..table.lines.len()).any(seen) {
            return;
        }
        let from = if k == 0 { 0. } else { self.shells.edges[k - 1] };
        let (deep, middle) = ((self.shells.edges[k] - from) as f32, 0.5 * (from + self.shells.edges[k]));
        let lattice = Lattice::new(side.tile, lattice_step(self.n, LINE_CELLS), self.n);
        let held = EmissionTable::VALUES + 3 * table.lines.len();
        let mut nodes = Vec::new();
        for (u, v) in lattice.nodes() {
            let p = ray_position(self.request.observer_pc, ray(side.tile.face, u, v), middle);
            nodes.resize(nodes.len() + held, 0.);
            let last = nodes.len() - held;
            table.at(self.veil.height(p), p[0].hypot(p[1]), &mut nodes[last..]);
        }
        let over_texels = |value: usize| {
            let values: Vec<f32> = nodes.iter().skip(value).step_by(held).copied().collect();
            let mut out = vec![0f32; texels];
            lattice.add(&values, &mut out);
            out
        };
        // Of each texel: its gas's emission measure in the shell, by the three temperatures.
        let mut measure = [const { Vec::new() }; 3].map(|_: Vec<f32>| vec![0f32; texels]);
        for (t, ((gas, filling), greatest)) in gas.iter().zip(over_texels(0)).zip(over_texels(1)).enumerate() {
            let (squared, weights) = table.clouds(gas / deep, filling, greatest);
            for (m, w) in measure.iter_mut().zip(weights) {
                m[t] = squared * deep * w;
            }
        }
        let mut light = vec![0f32; texels];
        for (j, &line) in table.lines.iter().enumerate().filter(|&(j, _)| seen(j)) {
            light.fill(0.);
            for (i, m) in measure.iter().enumerate() {
                light.iter_mut().zip(m).zip(over_texels(EmissionTable::VALUES + 3 * j + i)).for_each(|((l, m), e)| *l += m * e);
            }
            for ((l, t0), t1) in light.iter_mut().zip(&side.before[nb + j]).zip(&side.after[nb + j]) {
                *l *= 0.5 * (t0 + t1);
            }
            for (out, weights) in side.light.iter_mut().zip(&self.bands.line_weights) {
                let weight = weights[line] as f32;
                if weight > 0. {
                    out.iter_mut().zip(&light).for_each(|(o, l)| *o += weight * l);
                }
            }
        }
    }

    /// Unresolved starlight of the shell ending at edge k. Texels mirrored in the plane share every
    /// factor of the stellar densities that does not depend on height.
    fn stars(&self, structures: &mut CellStructures, sides: &mut [Side], partner: &[usize], k: usize) {
        let o = self.request.observer_pc;
        let (s0, s1) = (self.shells.edges[k - 1], self.shells.edges[k]);
        let (s, ds) = (0.5 * (s0 + s1), s1 - s0);
        let nb = self.bands.slots.len();
        let per_star = &self.unresolved[k - 1];
        let mut light = vec![0f64; nb];
        for t in 0..sides[0].directions.len() {
            let [x, y, _] = ray_position(o, sides[0].directions[t], s);
            if x * x + y * y > DISC_RADIUS_PC.powi(2) {
                continue;
            }
            let mut line = None;
            for (j, side) in sides.iter_mut().enumerate() {
                let t = if j == 0 { t } else { partner[t] };
                let z = ray_position(o, side.directions[t], s)[2];
                if z.abs() > HALF_HEIGHT_PC || side.before[..nb].iter().all(|b| b[t] == 0.) {
                    continue;
                }
                let (densities, functions) = line.get_or_insert_with(|| {
                    let structure = structures.at(x, y);
                    (model::VerticalLine::new(x, y, structure), luminosity_functions_along(x, y, structure.1))
                });
                let densities = densities.densities(z);
                light.fill(0.);
                for (f, weight) in functions(z) {
                    let density = weight * densities[LUMINOSITY_FUNCTIONS[f].component.population()];
                    if density == 0. {
                        continue;
                    }
                    for (l, p) in light.iter_mut().zip(&per_star[f * nb..(f + 1) * nb]) {
                        *l += density * p;
                    }
                }
                for (b, l) in light.iter().enumerate() {
                    // Inverse square cancels shell area. Fluxes are defined at 10 pc.
                    side.light[b][t] += (l * ds * 100.) as f32 * 0.5 * (side.before[b][t] + side.after[b][t]);
                }
            }
        }
    }

    /// The discrete sources and other galaxies.
    fn sources(&self, side: &mut Side) {
        let (texels, edges) = (side.av.len(), &self.shells.edges);
        for (t, k) in self.glows_by_tile.within(side.tile, |k| self.glows.glows[k as usize].texel as usize) {
            let glow = &self.glows.glows[k];
            let av = side.dust.av_to(t, texels, edges, f64::from(glow.distance));
            match &self.glows.sources[glow.source as usize] {
                GlowSource::Lines(profile) => {
                    let below = (glow.at as usize).min(profile.len() - 1);
                    let (a, b, u) = (&profile[below], &profile[(below + 1).min(profile.len() - 1)], glow.at - below as f32);
                    let per_line = std::array::from_fn(|l| f64::from(a[l] * (1. - u) + b[l] * u));
                    let mut values = vec![0.; side.light.len()];
                    self.bands.fold_lines(&per_line, av, &mut values);
                    side.light.iter_mut().zip(values).for_each(|(l, v)| l[t] += v as f32);
                }
                GlowSource::Bands { radiance, scattered } => {
                    let cubes = if *scattered { &mut side.scattered } else { &mut side.light };
                    for &(b, r) in radiance {
                        let mag = av * self.bands.relative_extinction[b];
                        if mag <= crate::OPAQUE {
                            cubes[b][t] += (r * f64::from(glow.at) * 10f64.powf(-0.4 * mag)) as f32;
                        }
                    }
                }
            }
        }
        if self.include_galaxies {
            let light = &mut side.light;
            paint_lights(self.bands, &self.lights, &self.lights_by_tile, side.tile, &side.dust, edges, |_, t, values| {
                light.iter_mut().zip(values).for_each(|(l, v)| l[t] += *v as f32);
            });
        }
    }
}

fn paint_lights(bands: &Bands, lights: &Lights, by_tile: &ByTile, tile: Tile, dust: &TileDust, edges: &[f64], mut out: impl FnMut(crate::galaxies::Layer, usize, &[f64])) {
    let texels = tile.len();
    for (t, k) in by_tile.within(tile, |k| lights.lights[k as usize].texel as usize) {
        let light = &lights.lights[k];
        light.through(bands, dust.av_to(t, texels, edges, light.distance), |values| out(light.layer, t, values));
    }
    for t in 0..texels {
        lights.floor.through(bands, dust.av_to(t, texels, edges, f64::INFINITY), |values| out(lights.floor.layer, t, values));
    }
}

/// Other galaxies alone behind the dust, a cube per band for each layer.
pub(crate) fn paint_galaxies(n: usize, bands: &Bands, shells: &Shells, veil: &Veil, lights: &Lights) -> [Vec<Vec<f64>>; 3] {
    let by_tile = ByTile::new(n, lights.lights.iter().map(|l| l.texel as usize));
    let layers = Mutex::new(std::array::from_fn(|_| vec![vec![0.; 6 * n * n]; bands.slots.len()]));
    each_tile(n, |tile| {
        let dust = veil.tile(tile, &directions(tile, n), Wanted::default());
        let mut found: Vec<(usize, usize, Vec<f64>)> = Vec::new();
        paint_lights(bands, lights, &by_tile, tile, &dust, &shells.edges, |layer, t, values| found.push((layer as usize, tile.texel(t, n), values.to_vec())));
        let mut layers = layers.lock().unwrap();
        for (layer, i, values) in found {
            let cubes: &mut Vec<Vec<f64>> = &mut layers[layer];
            cubes.iter_mut().zip(values).for_each(|(c, v)| c[i] += v);
        }
    });
    layers.into_inner().unwrap()
}

/// A_V in front of each distance (pc), a cube for each.
pub(crate) fn paint_extinction(n: usize, shells: &Shells, veil: &Veil, distances: &[f64]) -> Vec<Vec<f64>> {
    let cubes = Mutex::new(vec![vec![0.; 6 * n * n]; distances.len()]);
    each_tile(n, |tile| {
        let dust = veil.tile(tile, &directions(tile, n), Wanted::default());
        let av: Vec<Vec<f64>> = distances.iter().map(|&s| (0..tile.len()).map(|t| dust.av_to(t, tile.len(), &shells.edges, s)).collect()).collect();
        let mut cubes = cubes.lock().unwrap();
        for (cube, av) in cubes.iter_mut().zip(av) {
            av.into_iter().enumerate().for_each(|(t, v)| cube[tile.texel(t, n)] = v);
        }
    });
    cubes.into_inner().unwrap()
}

fn each_tile(n: usize, f: impl Fn(Tile) + Sync) {
    let all: Vec<Tile> = tiles(n).into_iter().flat_map(|(a, b)| std::iter::once(a).chain(b)).collect();
    crate::galaxies::queue(all.len(), |k| f(all[k]));
}
