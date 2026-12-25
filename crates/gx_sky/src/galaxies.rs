//! Other galaxies (#61), visual-only (ADR 0005, 0007): the Local Group galaxies modelled in 3D, the
//! catalogued dwarfs, seeded background galaxies and the extragalactic background light. Every
//! layer is dimmed by the Milky Way's dust through the bake's own extinction grid, at the distance
//! the light comes from, so the view is right from any observer.
//!
//! - **Local Group galaxies** (LMC, SMC, Andromeda, Triangulum): the canonical line query
//!   [`LocalGroup::column`], whose starlight already passed through each galaxy's own dust, sampled
//!   on an adaptive grid of directions refined to the texel near every galaxy and wherever bilinear
//!   interpolation errs by more than [`REFINE_TOLERANCE`]. Their light is in U, B and V; other bands
//!   follow from the local B − V ([`Spectra`]).
//! - **Catalogued dwarfs**: every other McConnachie 2012 galaxy with an absolute magnitude, an
//!   exponential profile of its half-light radius, ellipticity and position angle, made a prolate
//!   body whose long axis lies on the sky as seen from the Sun, so other observers see it projected.
//!   Their colours are adopted by morphology ([`adopted_colour`]); a dwarf without any size is a point.
//! - **Background galaxies**: seeded from the r-band counts Driver et al. 2016 compiled (Table 3,
//!   [`COUNTS`]) on fixed equal-area sky cells, brightest first, down to a limit set by the
//!   resolution. The rest of the integrated galaxy light (Driver et al. 2016 Table 2, [`IGL`]) is a
//!   uniform floor, so the two together keep the measured total and nothing is counted twice.
use crate::{Bands, ExtinctionGrid, LUMINOSITY_FUNCTIONS, Shells, WORKERS, direction, index, ray, solid_angle, thin_index};
use crate::photometry::{STARLIT, V, pivot_and_width, slot, zero_flux_w_m2, zero_radiance};
use gx_core::rng::Rng;
use gx_galaxy::{
    extinction::Band,
    medium::{CataloguedGalaxy, LocalGroup, LocalGroupGalaxy, STARLIGHT_BANDS, equatorial_direction},
};
use std::sync::{LazyLock, Mutex, atomic::{AtomicUsize, Ordering}};

type Vec3 = [f64; 3];

/// The other-galaxy layers alone, per requested band (band-integrated W m⁻² sr⁻¹), each after the
/// Milky Way's dust. [`bake`](crate::bake) adds all three to its cubes.
pub struct OtherGalaxies {
    pub resolution: usize,
    /// The LMC, SMC, Andromeda and Triangulum.
    pub local_group: Vec<Vec<f32>>,
    /// The other catalogued Local Group galaxies.
    pub dwarfs: Vec<Vec<f32>>,
    /// Seeded background galaxies plus the extragalactic background light.
    pub background: Vec<Vec<f32>>,
}

#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Layer {
    LocalGroup,
    Dwarfs,
    Background,
}

/// What the layers need from a bake: the observer, the requested bands and the dust in front.
pub(crate) struct View<'a> {
    pub seed: u64,
    pub observer: Vec3,
    pub n: usize,
    pub bands: &'a Bands,
    pub local_group: &'a LocalGroup,
    pub grid: &'a ExtinctionGrid,
    pub shells: &'a Shells,
}

impl View<'_> {
    /// Add `radiance` (W m⁻² sr⁻¹ in every starlit slot) from `distance` pc to
    /// texel i, through the Milky Way's dust in front of it.
    fn add(&self, i: usize, distance: f64, radiance: &[f64; STARLIT], out: &mut impl FnMut(Layer, usize, &[f64]), layer: Layer) {
        let av = self.grid.av_at(i, self.n, &self.shells.edges, distance);
        self.add_through(i, av, radiance, out, layer);
    }

    /// The same through a known A_V.
    fn add_through(&self, i: usize, av: f64, radiance: &[f64; STARLIT], out: &mut impl FnMut(Layer, usize, &[f64]), layer: Layer) {
        self.add_through_lines(i, av, radiance, &[0.; crate::lines::LINES], out, layer);
    }

    /// The same with line radiance per line (W m⁻² sr⁻¹) on top, each line at its own extinction.
    fn add_through_lines(&self, i: usize, av: f64, radiance: &[f64; STARLIT], lines: &[f64; crate::lines::LINES], out: &mut impl FnMut(Layer, usize, &[f64]), layer: Layer) {
        let mut values = [0.; 2 * STARLIT];
        let mut spill = Vec::new();
        let values: &mut [f64] = if self.bands.slots.len() <= values.len() {
            &mut values[..self.bands.slots.len()]
        } else {
            spill.resize(self.bands.slots.len(), 0.);
            &mut spill
        };
        for ((v, &k), r) in values.iter_mut().zip(&self.bands.slots).zip(&self.bands.relative_extinction) {
            // Other galaxies carry starlight in the ultraviolet to near-IR bands only: their dust
            // emission is not modelled, so infrared slots (past STARLIT) stay dark, and line bands hold
            // no starlight.
            if let Some(k) = k
                && av * r <= crate::OPAQUE
                && k < STARLIT
            {
                *v = radiance[k] * 10f64.powf(-0.4 * av * r);
            }
        }
        if lines.iter().any(|&x| x > 0.) {
            self.bands.fold_lines(lines, av, values);
        }
        let any = values.iter().any(|&v| v > 0.);
        if any {
            out(layer, i, values);
        }
    }
}

/// Render every layer, handing each texel's radiance per requested band to `out`.
pub(crate) fn render(view: &View, out: &mut impl FnMut(Layer, usize, &[f64])) {
    local_group(view, out);
    dwarfs(view, out);
    background(view, out);
}

/// The nearest distance (pc) from the observer to any galaxy's light, for the validity distance.
pub(crate) fn nearest(view: &View) -> f64 {
    let o = view.observer;
    let mut nearest = f64::INFINITY;
    for (g, radius) in LocalGroupGalaxy::ALL.into_iter().zip(LIGHT_RADIUS_PC) {
        nearest = nearest.min(distance(o, view.local_group.centre_pc(g)) - radius);
    }
    for d in Dwarf::all(view.local_group) {
        nearest = nearest.min(distance(o, d.centre) - 5. * d.scale_pc);
    }
    nearest.max(0.)
}

fn distance(a: Vec3, b: Vec3) -> f64 {
    (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt()
}

fn dot(a: Vec3, b: Vec3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn unit(d: Vec3) -> Vec3 {
    let l = dot(d, d).sqrt();
    d.map(|x| x / l)
}

fn angle(a: Vec3, b: Vec3) -> f64 {
    dot(a, b).clamp(-1., 1.).acos()
}

/// Run `task` for every index on [`WORKERS`] threads taking tasks in turn, so uneven tasks balance.
pub(crate) fn queue<R: Send>(tasks: usize, task: impl Fn(usize) -> R + Sync) -> Vec<R> {
    let next = AtomicUsize::new(0);
    let done = Mutex::new(Vec::with_capacity(tasks));
    std::thread::scope(|scope| {
        for _ in 0..WORKERS {
            scope.spawn(|| {
                loop {
                    let k = next.fetch_add(1, Ordering::Relaxed);
                    if k >= tasks {
                        break;
                    }
                    let r = task(k);
                    done.lock().unwrap().push((k, r));
                }
            });
        }
    });
    let mut done = done.into_inner().unwrap();
    done.sort_by_key(|(k, _)| *k);
    done.into_iter().map(|(_, r)| r).collect()
}

// ---------------------------------------------------------------------------------------------
// Colours beyond U, B and V.

/// Spectra (band flux over V flux, every band of [`BANDS`](crate::BANDS)) of stellar populations from the bake's
/// own luminosity functions, from blue to red: the young and old thin disc at the Sun and the
/// bulge. A galaxy of a given B − V takes the two-population mix with that B − V, so its R to Ks
/// and SDSS light comes from the same MIST colours as the Milky Way's.
struct Spectra {
    spectra: Vec<[f64; STARLIT]>,
}

static SPECTRA: LazyLock<Spectra> = LazyLock::new(|| {
    let solar = 2;
    let mut spectra: Vec<[f64; STARLIT]> = [thin_index(solar, 0, true), thin_index(solar, 0, false), 2]
        .into_iter()
        .map(|j| {
            let lf = &LUMINOSITY_FUNCTIONS[j];
            let total: [f64; STARLIT] = std::array::from_fn(|k| *lf.prefix(k).last().unwrap());
            total.map(|f| f / total[V])
        })
        .collect();
    spectra.sort_by(|a, b| a[1].total_cmp(&b[1]));
    Spectra { spectra }
});

const B: usize = 1;

impl Spectra {
    /// Flux in every band of [`BANDS`](crate::BANDS) per unit V flux for a population of colour `b_minus_v`.
    fn of(&self, b_minus_v: f64) -> [f64; STARLIT] {
        let zero_ratio = zero_flux_w_m2(Band::LandoltB).unwrap() / zero_flux_w_m2(Band::LandoltV).unwrap();
        let target = zero_ratio * 10f64.powf(-0.4 * b_minus_v);
        let s = &self.spectra;
        if target <= s[0][B] {
            return s[0];
        }
        for pair in s.windows(2) {
            if target <= pair[1][B] {
                let a = (target - pair[0][B]) / (pair[1][B] - pair[0][B]);
                return std::array::from_fn(|k| (1. - a) * pair[0][k] + a * pair[1][k]);
            }
        }
        s[s.len() - 1]
    }
}

/// Every band of [`BANDS`](crate::BANDS) from radiance in U, B and V: those three as given, the rest from V and
/// the local B − V.
fn full_spectrum(ubv: [f64; 3]) -> [f64; STARLIT] {
    let zero = |b| zero_flux_w_m2(b).unwrap();
    let b_minus_v = -2.5 * ((ubv[1] / zero(Band::LandoltB)) / (ubv[2] / zero(Band::LandoltV))).log10();
    let mut out = SPECTRA.of(b_minus_v).map(|r| r * ubv[2]);
    for (k, band) in STARLIGHT_BANDS.into_iter().enumerate() {
        out[slot(band).unwrap()] = ubv[k];
    }
    out
}

// ---------------------------------------------------------------------------------------------
// The four galaxies modelled in 3D.

/// Radius (pc) beyond which each galaxy's starlight is fainter than ~30 B mag arcsec⁻²: grid cells
/// that could hold it are refined until they are a quarter of its angular size, so no galaxy can
/// fall between samples.
const LIGHT_RADIUS_PC: [f64; 4] = [12_000., 7_000., 40_000., 14_000.];
/// Far end (pc) of every sight line: beyond Andromeda and Triangulum from anywhere in the Galaxy.
const FAR_PC: f64 = 2.0e6;
/// Relative error of bilinear interpolation (in V) above which a grid cell is split.
const REFINE_TOLERANCE: f64 = 0.1;
/// Radiance below which interpolation errors are ignored: 30 V mag arcsec⁻².
const FLOOR_MAG: f64 = 27.;
/// Grid cells per face edge at the start of refinement.
const TOP_CELLS: usize = 8;
/// Surface brightness (mag arcsec⁻²) of one L₀ pc⁻²: 2.5 log₁₀(206265² / 10²).
const MAG_PER_L0_PC2: f64 = 21.572;

struct Galaxy {
    centre: Vec3,
    radius: f64,
    /// Size (pc) of the smallest bright feature: grid cells near it are split until they resolve it.
    core: f64,
}

/// The smallest bright feature of each galaxy (pc): the LMC bar's short axes, the SMC bar's, the
/// projected thickness of Andromeda's bulge and inclined disc, and Triangulum's nucleus.
const CORE_PC: [f64; 4] = [250., 280., 300., 120.];
/// Halvings below a texel at most.
const SUBTEXEL_DEPTH: u32 = 5;

type Memo = std::collections::HashMap<(usize, usize), [f64; 4]>;

struct Refiner<'a> {
    view: &'a View<'a>,
    galaxies: Vec<Galaxy>,
    floor: f64,
}

impl Refiner<'_> {
    /// Direction through texel-lattice point (i, j) of a face: texel corners at integers.
    fn lattice(&self, face: usize, i: f64, j: f64) -> Vec3 {
        let n = self.view.n as f64;
        ray(face, 2. * i / n - 1., 2. * j / n - 1.)
    }

    fn node(&self, face: usize, i: usize, j: usize) -> Vec3 {
        self.lattice(face, i as f64, j as f64)
    }

    /// U, B and V radiance (W m⁻² sr⁻¹) of the four galaxies along a direction, after their own
    /// dust, and their Hα radiance.
    fn sample(&self, d: Vec3) -> [f64; 4] {
        let o = self.view.observer;
        let column = self.view.local_group.column(o, std::array::from_fn(|k| o[k] + FAR_PC * d[k]));
        std::array::from_fn(|k| {
            if k == 3 {
                // erg s⁻¹ cm⁻² over 4π sr, to W m⁻² sr⁻¹.
                column.attenuated_h_alpha / (4. * std::f64::consts::PI) * 1e-3
            } else {
                zero_radiance(STARLIGHT_BANDS[k]).unwrap() * column.attenuated_starlight[k] * 10f64.powf(-0.4 * MAG_PER_L0_PC2)
            }
        })
    }

    /// Whether a cell (its centre direction, angular radius and diagonal) must be split whatever
    /// its interpolation error: it holds a galaxy's centre, or could hold a galaxy's light and is
    /// coarse against that galaxy's angular size.
    fn forced(&self, centre: Vec3, radius: f64, diagonal: f64) -> bool {
        let o = self.view.observer;
        self.galaxies.iter().any(|g| {
            let r = distance(o, g.centre);
            let toward = unit(std::array::from_fn(|k| g.centre[k] - o[k]));
            let apart = angle(centre, toward);
            let size = if r <= g.radius { std::f64::consts::PI } else { (g.radius / r).asin() };
            apart <= radius || (apart <= radius + size && diagonal > size / 4.)
        })
    }

    /// Whether a cell must be split below the texel: it reaches a galaxy's core and is coarse against it.
    fn fine(&self, centre: Vec3, radius: f64, diagonal: f64) -> bool {
        let o = self.view.observer;
        self.galaxies.iter().any(|g| {
            let r = distance(o, g.centre);
            let toward = unit(std::array::from_fn(|k| g.centre[k] - o[k]));
            let core = if r <= g.core { std::f64::consts::PI } else { (g.core / r).asin() };
            angle(centre, toward) <= radius + 4. * core && diagonal > core
        })
    }

    /// Mean radiance over the square of side `size` texels from lattice point `at` of a face, from
    /// its corners: split while the centre disagrees with them or a galaxy's core is unresolved, so
    /// galaxies smaller than a texel keep their flux.
    /// `allowed` is the error (W m⁻² sr⁻¹) the whole texel may carry, or None to set it from the
    /// texel's centre; a sub-cell may carry its share by area.
    fn texel_mean(&self, face: usize, at: (f64, f64), size: f64, corners: [[f64; 4]; 4], depth: u32, allowed: Option<f64>) -> [f64; 4] {
        let point = |x: f64, y: f64| self.lattice(face, x, y);
        let (x, y) = at;
        let mid = self.sample(point(x + 0.5 * size, y + 0.5 * size));
        let mean: [f64; 4] = std::array::from_fn(|b| corners.iter().map(|c| c[b]).sum::<f64>() / 4.);
        let dirs = [point(x, y), point(x + size, y + size)];
        let diagonal = angle(dirs[0], dirs[1]);
        let centre = point(x + 0.5 * size, y + 0.5 * size);
        let allowed = allowed.unwrap_or(REFINE_TOLERANCE * mid[2].max(self.floor));
        let share = 0.25f64.powi(depth as i32);
        let split = depth < SUBTEXEL_DEPTH && ((mid[2] - mean[2]).abs() * share > allowed || self.fine(centre, 0.5 * diagonal, diagonal));
        if !split {
            return std::array::from_fn(|b| (mean[b] + 2. * mid[b]) / 3.);
        }
        let h = 0.5 * size;
        let edges = [point(x + h, y), point(x, y + h), point(x + size, y + h), point(x + h, y + size)].map(|d| self.sample(d));
        let [bottom, left, right, top] = edges;
        let children = [
            ((x, y), [corners[0], bottom, left, mid]),
            ((x + h, y), [bottom, corners[1], mid, right]),
            ((x, y + h), [left, mid, corners[2], top]),
            ((x + h, y + h), [mid, right, top, corners[3]]),
        ];
        let means = children.map(|(at, c)| self.texel_mean(face, at, h, c, depth + 1, Some(allowed)));
        std::array::from_fn(|b| means.iter().map(|m| m[b]).sum::<f64>() / 4.)
    }

    /// Refine the cell of texels [i0, i1) × [j0, j1) of a face whose lattice corners hold `corners`
    /// ((i0, j0), (i1, j0), (i0, j1), (i1, j1)), collecting nonzero texels.
    fn cell(&self, face: usize, (i0, i1): (usize, usize), (j0, j1): (usize, usize), memo: &mut Memo, out: &mut Vec<(usize, [f64; 4])>) {
        let corners = [(i0, j0), (i1, j0), (i0, j1), (i1, j1)].map(|(i, j)| self.at(face, i, j, memo));
        let n = self.view.n;
        if i1 - i0 == 1 && j1 - j0 == 1 {
            let value = self.texel_mean(face, (i0 as f64, j0 as f64), 1., corners, 0, None);
            if value[2] > 0. {
                out.push(((face * n + j0) * n + i0, value));
            }
            return;
        }
        let (im, jm) = ((i0 + i1) / 2, (j0 + j1) / 2);
        let dirs = [self.node(face, i0, j0), self.node(face, i1, j0), self.node(face, i0, j1), self.node(face, i1, j1)];
        let centre = unit(std::array::from_fn(|k| dirs.iter().map(|d| d[k]).sum::<f64>()));
        let radius = dirs.iter().map(|&d| angle(d, centre)).fold(0., f64::max);
        let diagonal = angle(dirs[0], dirs[3]);
        let mid = self.at(face, im, jm, memo);
        let (u, v) = ((im - i0) as f64 / (i1 - i0) as f64, (jm - j0) as f64 / (j1 - j0) as f64);
        let bilinear = |c: &[[f64; 4]; 4], b: usize| {
            (1. - u) * (1. - v) * c[0][b] + u * (1. - v) * c[1][b] + (1. - u) * v * c[2][b] + u * v * c[3][b]
        };
        let error = (mid[2] - bilinear(&corners, 2)).abs();
        if !self.forced(centre, radius, diagonal) && error <= REFINE_TOLERANCE * mid[2].max(self.floor) {
            for j in j0..j1 {
                for i in i0..i1 {
                    let x = (i as f64 + 0.5 - i0 as f64) / (i1 - i0) as f64;
                    let y = (j as f64 + 0.5 - j0 as f64) / (j1 - j0) as f64;
                    let value: [f64; 4] = std::array::from_fn(|b| {
                        (1. - x) * (1. - y) * corners[0][b] + x * (1. - y) * corners[1][b] + (1. - x) * y * corners[2][b] + x * y * corners[3][b]
                    });
                    if value[2] > 0. {
                        out.push(((face * n + j) * n + i, value));
                    }
                }
            }
            return;
        }
        let is: Vec<usize> = if i1 - i0 > 1 { vec![i0, im, i1] } else { vec![i0, i1] };
        let js: Vec<usize> = if j1 - j0 > 1 { vec![j0, jm, j1] } else { vec![j0, j1] };
        for jj in js.windows(2) {
            for ii in is.windows(2) {
                self.cell(face, (ii[0], ii[1]), (jj[0], jj[1]), memo, out);
            }
        }
    }

    /// The sample at lattice point (i, j) of a face, computed once per refinement task.
    fn at(&self, face: usize, i: usize, j: usize, memo: &mut Memo) -> [f64; 4] {
        *memo.entry((i, j)).or_insert_with(|| self.sample(self.node(face, i, j)))
    }
}

fn local_group(view: &View, out: &mut impl FnMut(Layer, usize, &[f64])) {
    let n = view.n;
    let refiner = Refiner {
        view,
        galaxies: LocalGroupGalaxy::ALL
            .into_iter()
            .zip(LIGHT_RADIUS_PC.into_iter().zip(CORE_PC))
            .map(|(g, (radius, core))| Galaxy { centre: view.local_group.centre_pc(g), radius, core })
            .collect(),
        floor: zero_radiance(Band::LandoltV).unwrap() * 10f64.powf(-0.4 * FLOOR_MAG),
    };
    let top = TOP_CELLS.min(n);
    let edge = |k: usize| k * n / top;
    let texels = queue(6 * top * top, |t| {
        let (face, a, b) = (t / (top * top), t % top, t / top % top);
        let (i0, i1, j0, j1) = (edge(a), edge(a + 1), edge(b), edge(b + 1));
        let mut texels = Vec::new();
        refiner.cell(face, (i0, i1), (j0, j1), &mut Memo::new(), &mut texels);
        texels
    });
    let o = view.observer;
    for (i, ubv) in texels.into_iter().flatten() {
        // Dim by the Milky Way's dust out to the galaxy the sight line passes closest to its light
        // radius, so a galaxy between the observer and the Milky Way is not dimmed by dust behind it.
        let d = direction(i, n);
        let along = refiner
            .galaxies
            .iter()
            .filter_map(|g| {
                let c: Vec3 = std::array::from_fn(|k| g.centre[k] - o[k]);
                let t = dot(c, d).max(0.);
                let miss = (dot(c, c) - t * t).max(0.).sqrt() / g.radius;
                (miss < 1.).then_some((miss, t))
            })
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map_or(FAR_PC, |(_, t)| t);
        let mut h_alpha = [0.; crate::lines::LINES];
        h_alpha[crate::lines::Line::HAlpha.index()] = ubv[3];
        let av = view.grid.av_at(i, view.n, &view.shells.edges, along);
        view.add_through_lines(i, av, &full_spectrum([ubv[0], ubv[1], ubv[2]]), &h_alpha, out, Layer::LocalGroup);
    }
}

// ---------------------------------------------------------------------------------------------
// Catalogued dwarfs.

/// A catalogued galaxy drawn as an exponential prolate body.
struct Dwarf {
    centre: Vec3,
    /// Absolute V magnitude and colour B − V.
    absolute_v: f64,
    b_minus_v: f64,
    /// Exponential scale length of the long axis (pc), its unit vector and the short-to-long ratio.
    scale_pc: f64,
    axis: Vec3,
    ratio: f64,
}

/// Adopted integrated B − V by morphology (McConnachie 2012 gives none): old metal-poor
/// spheroidal dwarfs ~0.7, star-forming irregulars ~0.45, spirals ~0.6.
fn adopted_colour(morphology: &str) -> f64 {
    if morphology.contains("Irr") {
        0.45
    } else if morphology.starts_with('S') {
        0.6
    } else {
        0.7
    }
}

/// Half-light radius of a projected exponential disc in scale lengths.
const HALF_LIGHT_SCALES: f64 = 1.678;

impl Dwarf {
    fn new(g: &CataloguedGalaxy) -> Option<Dwarf> {
        let absolute_v = g.absolute_v?;
        let ratio = (1. - g.ellipticity.unwrap_or(0.)).clamp(0.05, 1.);
        let arcmin_pc = g.distance_pc * (1f64 / 60.).to_radians();
        let scale_pc = match (g.half_light_pc, g.half_light_arcmin, g.central_surface_brightness_v, g.apparent_v) {
            (Some(pc), ..) => pc / HALF_LIGHT_SCALES,
            (None, Some(arcmin), ..) => arcmin * arcmin_pc / HALF_LIGHT_SCALES,
            // An exponential of central surface brightness μ₀ and total m has 2π a² q = 10^(0.4(μ₀ − m)) arcsec².
            (None, None, Some(mu), Some(m)) => (10f64.powf(0.4 * (mu - m)) / (2. * std::f64::consts::PI * ratio)).sqrt() / 60. * arcmin_pc,
            // No size at all: drawn as a point.
            _ => 0.,
        };
        // The long axis on the sky at the position angle (east of north) seen from the Sun.
        let at = |ra: f64, dec: f64| equatorial_direction(ra, dec);
        let toward = at(g.ra_deg, g.dec_deg);
        let step = 1e-3;
        let north = unit(std::array::from_fn(|k| at(g.ra_deg, g.dec_deg + step)[k] - toward[k]));
        let east = unit(std::array::from_fn(|k| {
            at(g.ra_deg + step / g.dec_deg.to_radians().cos().max(1e-6), g.dec_deg)[k] - toward[k]
        }));
        let pa = g.position_angle_deg.unwrap_or(0.).to_radians();
        Some(Dwarf {
            centre: g.position_pc,
            absolute_v,
            b_minus_v: adopted_colour(&g.morphology),
            scale_pc,
            axis: unit(std::array::from_fn(|k| pa.cos() * north[k] + pa.sin() * east[k])),
            ratio,
        })
    }

    fn all(lg: &LocalGroup) -> Vec<Dwarf> {
        lg.dwarfs().filter_map(Dwarf::new).collect()
    }
}

/// Texels within `radius` (rad) of direction `d` on a cube of edge `n`.
pub(crate) fn texels_near(d: Vec3, radius: f64, n: usize) -> Vec<usize> {
    if radius > 1. {
        return (0..6 * n * n).collect();
    }
    // Project a ring around the cone onto every face it reaches and walk the bounding boxes.
    let (a, b) = {
        let helper = if d[2].abs() < 0.9 { [0., 0., 1.] } else { [1., 0., 0.] };
        let a = unit([d[1] * helper[2] - d[2] * helper[1], d[2] * helper[0] - d[0] * helper[2], d[0] * helper[1] - d[1] * helper[0]]);
        let b = [d[1] * a[2] - d[2] * a[1], d[2] * a[0] - d[0] * a[2], d[0] * a[1] - d[1] * a[0]];
        (a, b)
    };
    let mut boxes = [(usize::MAX, 0usize, usize::MAX, 0usize); 6];
    let mut points = vec![d];
    for k in 0..32 {
        let phi = std::f64::consts::TAU * k as f64 / 32.;
        let (s, c) = (radius.sin(), radius.cos());
        points.push(std::array::from_fn(|m| c * d[m] + s * (phi.cos() * a[m] + phi.sin() * b[m])));
    }
    for p in points {
        for (face, boxed) in boxes.iter_mut().enumerate() {
            let axis = face / 2;
            let sign = if face % 2 == 0 { 1. } else { -1. };
            if p[axis] * sign <= 1e-9 {
                continue;
            }
            let u = p[(axis + 1) % 3] / (p[axis] * sign);
            let v = p[(axis + 2) % 3] / (p[axis] * sign);
            let pixel = |x: f64| (((x.clamp(-1., 1.) + 1.) * 0.5 * n as f64) as usize).min(n - 1);
            let (i, j) = (pixel(u), pixel(v));
            *boxed = (boxed.0.min(i), boxed.1.max(i), boxed.2.min(j), boxed.3.max(j));
        }
    }
    let mut out = Vec::new();
    for (face, &(i0, i1, j0, j1)) in boxes.iter().enumerate() {
        if i0 == usize::MAX {
            continue;
        }
        for j in j0.saturating_sub(1)..=(j1 + 1).min(n - 1) {
            for i in i0.saturating_sub(1)..=(i1 + 1).min(n - 1) {
                out.push((face * n + j) * n + i);
            }
        }
    }
    out
}

/// Exponential scale lengths a dwarf's light is drawn out to.
const DWARF_REACH: f64 = 8.;

fn dwarfs(view: &View, out: &mut impl FnMut(Layer, usize, &[f64])) {
    let n = view.n;
    let o = view.observer;
    for dwarf in Dwarf::all(view.local_group) {
        let r = distance(o, dwarf.centre);
        let w = unit(std::array::from_fn(|k| dwarf.centre[k] - o[k]));
        // The long axis seen from here: its projection on the sky and the apparent axis ratio.
        let along = dot(dwarf.axis, w);
        let sky_axis: Vec3 = std::array::from_fn(|k| dwarf.axis[k] - along * w[k]);
        let sin2 = dot(sky_axis, sky_axis);
        let major = dwarf.scale_pc * (sin2 + dwarf.ratio * dwarf.ratio * (1. - sin2)).sqrt();
        let minor = dwarf.scale_pc * dwarf.ratio;
        let x_axis = if sin2 > 1e-12 { unit(sky_axis) } else { unit([w[1], -w[0], 0.]) };
        let y_axis = [w[1] * x_axis[2] - w[2] * x_axis[1], w[2] * x_axis[0] - w[0] * x_axis[2], w[0] * x_axis[1] - w[1] * x_axis[0]];
        let reach = (DWARF_REACH * major / r).min(std::f64::consts::PI);
        let weights: Vec<(usize, f64)> = texels_near(w, reach, n)
            .into_iter()
            .filter_map(|i| {
                let d = direction(i, n);
                let c = dot(d, w);
                if c <= 0. {
                    return None;
                }
                // Offsets on the tangent plane at the galaxy (pc).
                let (x, y) = (dot(d, x_axis) / c * r, dot(d, y_axis) / c * r);
                let rho = ((x / major).powi(2) + (y / minor).powi(2)).sqrt();
                (rho < DWARF_REACH).then(|| (i, (-rho).exp() * solid_angle(i, n)))
            })
            .collect();
        let total: f64 = weights.iter().map(|w| w.1).sum();
        let apparent = dwarf.absolute_v + 5. * (r / 10.).log10();
        let flux = SPECTRA.of(dwarf.b_minus_v).map(|f| f * zero_flux_w_m2(Band::LandoltV).unwrap() * 10f64.powf(-0.4 * apparent));
        if total > 0. {
            for (i, weight) in weights {
                let radiance = flux.map(|f| f * weight / total / solid_angle(i, n));
                view.add(i, r, &radiance, out, Layer::Dwarfs);
            }
        } else {
            let i = index(w, n);
            view.add(i, r, &flux.map(|f| f / solid_angle(i, n)), out, Layer::Dwarfs);
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Background galaxies and the extragalactic background light.

/// Driver et al. 2016 (ApJ 827, 108) Table 2: integrated galaxy light λI_λ (nW m⁻² sr⁻¹) at each
/// band's pivot wavelength (µm), best fit, GALEX FUV and NUV, then u to K.
pub const IGL: [(f64, f64); 11] =
    [(0.1535, 1.45), (0.2301, 3.15), (0.356, 4.03), (0.470, 5.36), (0.618, 7.47), (0.749, 9.55), (0.895, 10.15), (1.021, 10.44), (1.252, 10.38), (1.643, 10.12), (2.150, 8.72)];

/// Differential r-band (AB) galaxy counts, log₁₀ N per 0.5 mag per deg² at bin centres, from the
/// Driver et al. 2016 Table 3 compilation: SDSS/GAMA (Wright et al. 2016) to r = 19, Subaru
/// (Andrews et al. 2016) from 20 to 24, HST F606W (Rafelski et al. 2015) from 25 to 30. r = 13 is
/// the mean of the sparse 12.5–13.5 bins; brighter counts follow the Euclidean slope 0.6.
/// Integrated, they give 7.35 nW m⁻² sr⁻¹ at r, within 2 % of Table 2's 7.47.
pub const COUNTS: [(f64, f64); 18] = [
    (13.0, -0.98),
    (14.0, -0.378),
    (15.0, 0.263),
    (16.0, 0.801),
    (17.0, 1.386),
    (18.0, 1.912),
    (19.0, 2.399),
    (20.0, 2.845),
    (21.0, 3.2245),
    (22.0, 3.562),
    (23.0, 3.9345),
    (24.0, 4.318),
    (25.0, 4.541),
    (26.0, 4.870),
    (27.0, 5.133),
    (28.0, 5.376),
    (29.0, 5.629),
    (30.0, 5.66),
];

/// log₁₀ of the differential counts per 0.5 mag per deg² at r.
pub fn log_counts(r: f64) -> f64 {
    let (m0, l0) = COUNTS[0];
    if r <= m0 {
        return l0 + 0.6 * (r - m0);
    }
    for pair in COUNTS.windows(2) {
        if r <= pair[1].0 {
            return pair[0].1 + (pair[1].1 - pair[0].1) * (r - pair[0].0) / (pair[1].0 - pair[0].0);
        }
    }
    f64::NEG_INFINITY
}

const COUNT_STEP: f64 = 0.005;
const COUNT_FROM: f64 = 0.;

/// Cumulative counts N(< r) per deg² on a fine grid from r = 0.
static CUMULATIVE: LazyLock<Vec<f64>> = LazyLock::new(|| {
    let mut c = vec![0.];
    let steps = ((COUNTS[COUNTS.len() - 1].0 - COUNT_FROM) / COUNT_STEP) as usize;
    for k in 0..steps {
        let r = COUNT_FROM + (k as f64 + 0.5) * COUNT_STEP;
        c.push(c[k] + 2. * 10f64.powf(log_counts(r)) * COUNT_STEP);
    }
    c
});

fn magnitude_at(cumulative: f64) -> Option<f64> {
    let c = &*CUMULATIVE;
    let k = c.partition_point(|&x| x <= cumulative);
    (k < c.len()).then(|| COUNT_FROM + COUNT_STEP * ((k - 1) as f64 + (cumulative - c[k - 1]) / (c[k] - c[k - 1])))
}

/// Equal-area sky cells for seeding: bands in sin(latitude) by bins in longitude.
pub const CELL_ROWS: usize = 256;
pub const CELL_COLUMNS: usize = 512;
const SQUARE_DEGREES: f64 = 41_252.961;
pub const CELL_DEG2: f64 = SQUARE_DEGREES / (CELL_ROWS * CELL_COLUMNS) as f64;

/// A seeded background galaxy: its direction (galactocentric frame) and r magnitude (AB).
pub struct BackgroundGalaxy {
    pub direction: Vec3,
    pub r: f64,
}

/// The background galaxies of sky cell `cell` (0 ≤ cell < CELL_ROWS × CELL_COLUMNS) brighter than r
/// = `limit`, brightest first. A deeper limit extends the same draws.
pub fn background_galaxies(seed: u64, cell: usize, limit: f64) -> Vec<BackgroundGalaxy> {
    let (row, column) = (cell / CELL_COLUMNS, cell % CELL_COLUMNS);
    let mut rng = Rng::keyed(seed, b"background galaxies", &[cell as i64]);
    let mut out = Vec::new();
    let mut cumulative = 0.;
    loop {
        cumulative += rng.expovariate(CELL_DEG2);
        let Some(r) = magnitude_at(cumulative).filter(|&r| r < limit) else {
            break;
        };
        let z = -1. + 2. * (row as f64 + rng.random()) / CELL_ROWS as f64;
        let l = std::f64::consts::TAU * (column as f64 + rng.random()) / CELL_COLUMNS as f64;
        let c = (1. - z * z).sqrt();
        out.push(BackgroundGalaxy { direction: [-c * l.cos(), c * l.sin(), z], r });
    }
    out
}

/// In-band radiance (W m⁻² sr⁻¹) of the integrated galaxy light in every starlit slot: λI_λ
/// interpolated in log wavelength (held flat beyond its ends), times width over pivot.
fn igl() -> [f64; STARLIT] {
    std::array::from_fn(|k| {
        let (pivot, width) = pivot_and_width(k);
        let um = pivot * 1e-4;
        let value = if um <= IGL[0].0 {
            IGL[0].1
        } else if um >= IGL[IGL.len() - 1].0 {
            IGL[IGL.len() - 1].1
        } else {
            let i = IGL.partition_point(|p| p.0 <= um);
            let (a, b) = (IGL[i - 1], IGL[i]);
            a.1 + (b.1 - a.1) * (um / a.0).ln() / (b.0 / a.0).ln()
        };
        value * 1e-9 * width / pivot
    })
}

/// The faintest r seeded at a resolution: about one galaxy per twenty texels, at most r = 20.
fn seeding_limit(n: usize) -> f64 {
    let texel_deg2 = SQUARE_DEGREES / (6 * n * n) as f64;
    magnitude_at(0.05 / texel_deg2).unwrap_or(30.).min(20.)
}

fn background(view: &View, out: &mut impl FnMut(Layer, usize, &[f64])) {
    let n = view.n;
    let total = igl();
    let r_slot = slot(Band::SdssR).unwrap();
    let per_r_flux = total.map(|x| x / total[r_slot]);
    let zero_r = zero_flux_w_m2(Band::SdssR).unwrap();
    let limit = seeding_limit(n);
    // The seeded galaxies' expected r radiance, taken out of the uniform floor.
    let seeded: f64 = {
        let sr_per_deg2 = (std::f64::consts::PI / 180.).powi(2);
        let steps = ((limit - COUNT_FROM) / COUNT_STEP) as usize;
        (0..steps)
            .map(|k| {
                let r = COUNT_FROM + (k as f64 + 0.5) * COUNT_STEP;
                2. * 10f64.powf(log_counts(r)) * COUNT_STEP / sr_per_deg2 * zero_r * 10f64.powf(-0.4 * r)
            })
            .sum()
    };
    let floor = per_r_flux.map(|x| x * (total[r_slot] - seeded).max(0.));
    let mut far = vec![0.; 6 * n * n];
    crate::parallel(&mut far, |i, av| *av = view.grid.av_at(i, n, &view.shells.edges, FAR_PC));
    for (i, &av) in far.iter().enumerate() {
        view.add_through(i, av, &floor, out, Layer::Background);
    }
    let galaxies = queue(CELL_ROWS * CELL_COLUMNS / 64, |block| {
        (block * 64..(block + 1) * 64).flat_map(|cell| background_galaxies(view.seed, cell, limit)).collect::<Vec<_>>()
    });
    for g in galaxies.into_iter().flatten() {
        let i = index(g.direction, n);
        let flux = zero_r * 10f64.powf(-0.4 * g.r) / solid_angle(i, n);
        view.add(i, FAR_PC, &per_r_flux.map(|x| x * flux), out, Layer::Background);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Integrated over all magnitudes the counts give Driver et al.'s r-band light.
    #[test]
    fn the_counts_hold_the_integrated_galaxy_light() {
        let sr_per_deg2 = (std::f64::consts::PI / 180.).powi(2);
        let nu = 299_792_458. / 0.618e-6;
        let light: f64 = (0..6000)
            .map(|k| {
                let r = (k as f64 + 0.5) * 0.005;
                2. * 10f64.powf(log_counts(r)) * 0.005 / sr_per_deg2 * 3631e-26 * 10f64.powf(-0.4 * r) * nu
            })
            .sum();
        assert!((light * 1e9 / 7.47 - 1.).abs() < 0.05, "{} nW m⁻² sr⁻¹", light * 1e9);
    }

    #[test]
    fn a_population_redder_in_b_minus_v_is_redder_in_v_minus_ks() {
        let ks = slot(Band::TwoMassKs).unwrap();
        assert!(SPECTRA.of(0.9)[ks] > SPECTRA.of(0.4)[ks]);
        let colour = |s: [f64; STARLIT]| -2.5 * (s[B] / s[V] * zero_flux_w_m2(Band::LandoltV).unwrap() / zero_flux_w_m2(Band::LandoltB).unwrap()).log10();
        for bv in [0.45, 0.6, 0.7] {
            assert!((colour(SPECTRA.of(bv)) - bv).abs() < 1e-9, "B − V {bv}");
        }
    }
}
