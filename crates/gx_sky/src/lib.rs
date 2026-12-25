//! Visual-only sky bake (ADR 0005, 0007): integrated starlight in the optical and near-IR bands of
//! [`BANDS`], starlight plus interstellar dust emission in the [`InfraredBand`]s, heated by the
//! [`Starlight`] grid, and the **nebular lines** of ionised gas, alone in the [`LineBand`]s and
//! inside every broad band whose passband holds them. The grid also lights the dust-scattered
//! starlight and line light of every band short of 5 µm (across the sky and in reflection nebulae,
//! `scatter.rs`). Positions are Galactocentric pc. Canonical nearby stars and a world-space
//! realization of the distant bright tail.
use gx_core::units::PC;
use gx_core::rng::Rng;
use gx_galaxy::{
    Birth, SystemId,
    clusters::{groups_in_sphere, member_births},
    extinction::Band,
    medium::Medium,
    model::{self, POPULATIONS},
    sampler::cell_births,
    stellar::StellarGrid,
};
use std::sync::LazyLock;
use paint::{GlowSource, Glows, Painter};
use scatter::Scattering;
use veil::Veil;

mod dust;
mod fft;
mod galaxies;
mod lines;
mod nebulae;
mod outside;
mod paint;
mod photometry;
mod scatter;
mod starlight;
mod ultraviolet;
mod veil;
pub use dust::{DustState, InfraredBand, dust_to_hydrogen_mass_ratio, emission_per_hydrogen, power_per_hydrogen};
pub mod radio;
pub mod xray;
pub use ultraviolet::UltravioletBand;
pub use galaxies::{BackgroundGalaxy, CELL_COLUMNS, CELL_DEG2, CELL_ROWS, COUNTS, IGL, OtherGalaxies, background_galaxies, log_counts};
pub use lines::LineBand;
pub use nebulae::{HiiLines, LineChecks, RimLines, WarmIonisedLines, hii_lines, line_checks, remnant_sii_halpha, rim_lines, warm_ionised_lines};
pub use outside::{FaceOn, face_on};
pub use starlight::{Starlight, YoungSource, point_heating_radius_pc};
pub use photometry::{BANDS, absolute_magnitude, frequency_width_hz, zero_flux_w_m2, zero_radiance};
use photometry::{SLOTS, V, absolute_magnitudes, sky_slot, slot_zero_flux};

type Vec3 = [f64; 3];
pub const WORKERS: usize = 8;
const FIELD_RADIUS_PC: f64 = 64.;
const GROUP_RADIUS: f64 = 1000.;
const DISC_RADIUS_PC: f64 = 35000.;
const HALF_HEIGHT_PC: f64 = 15000.;
/// Extinction (mag) in the most transparent requested band beyond which a ray stops.
const OPAQUE: f64 = 18.;
// Always realize the naked-eye tail so shallower cuts just redistribute flux.
const NAKED_EYE: f64 = 6.;

/// A band the bake can produce.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum SkyBand {
    /// Starlight in one of [`BANDS`], with the nebular lines inside its passband.
    Optical(Band),
    /// Stellar photospheres plus interstellar dust emission.
    Infrared(InfraredBand),
    /// Nebular line emission alone.
    Line(LineBand),
    /// Starlight in a GALEX band.
    Ultraviolet(UltravioletBand),
}
impl From<Band> for SkyBand {
    fn from(b: Band) -> Self {
        SkyBand::Optical(b)
    }
}
impl From<LineBand> for SkyBand {
    fn from(b: LineBand) -> Self {
        SkyBand::Line(b)
    }
}
impl From<UltravioletBand> for SkyBand {
    fn from(b: UltravioletBand) -> Self {
        SkyBand::Ultraviolet(b)
    }
}
impl From<InfraredBand> for SkyBand {
    fn from(b: InfraredBand) -> Self {
        SkyBand::Infrared(b)
    }
}
impl SkyBand {
    /// Extinction relative to A_V: G23 at the band's effective wavelength, and in the infrared at
    /// its nominal wavelength, falling as λ⁻² beyond G23's 32 µm; a line band's at its strongest line.
    pub fn extinction_per_av(self) -> f64 {
        match self {
            SkyBand::Optical(b) => b.extinction_per_reddening() / Band::LandoltV.extinction_per_reddening(),
            SkyBand::Infrared(b) => {
                let l = b.wavelength_um();
                let edge = gx_galaxy::extinction::WAVELENGTH_RANGE_UM.1;
                gx_galaxy::extinction::relative_extinction(l.min(edge), gx_galaxy::extinction::R_V) * (edge / l.max(edge)).powi(2)
            }
            SkyBand::Ultraviolet(b) => gx_galaxy::extinction::relative_extinction(b.wavelength_um(), gx_galaxy::extinction::R_V),
            SkyBand::Line(l) => l.lines()[l.lines().len() - 1].extinction_per_av(),
        }
    }
    /// Band-integrated flux (W m⁻²) of a zero-magnitude source: [`zero_flux_w_m2`] in the optical,
    /// 3631 Jy over the band (AB) in the infrared. Line bands have none.
    pub fn zero_flux_w_m2(self) -> f64 {
        slot_zero_flux(sky_slot(self).unwrap_or_else(|| panic!("{self:?} has no colour table; use one of gx_sky::BANDS")))
    }
}

pub struct Request {
    pub seed: u64,
    pub observer_pc: Vec3,
    /// Also exclude this system when the observer is displaced from its centre.
    pub own_system: Option<SystemId>,
    /// Any of [`BANDS`], [`UltravioletBand::ALL`], [`InfraredBand::ALL`] or [`LineBand::ALL`], each baked only when
    /// requested. Outputs follow this order.
    pub bands: Vec<SkyBand>,
    pub resolution: usize,
    /// Landolt V limit after extinction, whatever bands are requested: stars strictly brighter are
    /// resolved in every band, the rest join every cube.
    pub magnitude_limit: f64,
}

/// A resolved star after extinction, per requested band.
pub struct ResolvedStar {
    /// Canonical system and component, absent for distant field samples.
    pub source: Option<(SystemId, u8)>,
    pub direction: Vec3,
    /// Band-integrated flux (W/m²) in each requested band.
    pub flux_w_m2: Vec<f64>,
    /// Apparent magnitude in each requested band (Vega for U–Ks, AB for the rest;
    /// infinite in a line band).
    pub apparent: Vec<f64>,
    /// Apparent Landolt V, which selects resolved stars.
    pub apparent_v: f64,
}
pub struct Bake {
    pub resolution: usize,
    /// One cube per requested band of band-integrated W m⁻² sr⁻¹. Row major, faces +X,-X,+Y,-Y,+Z,-Z.
    /// See direction and index.
    pub diffuse_w_m2_sr: Vec<Vec<f32>>,
    /// The dust-scattered starlight in each cube of `diffuse_w_m2_sr` (already included there):
    /// across the sky and in reflection nebulae. Zero in bands beyond 5 µm.
    pub scattered_w_m2_sr: Vec<Vec<f32>>,
    pub resolved: Vec<ResolvedStar>,
    /// **Validity distance** (pc): how far the observer may move before the bake is out of date,
    /// estimated from parallax.
    pub validity_pc: f64,
}

impl Request {
    fn source_limit(&self) -> f64 {
        self.magnitude_limit.max(NAKED_EYE)
    }
}

impl Bake {
    /// Total radiance per requested band, including each resolved star once.
    pub fn into_integrated(self) -> Vec<Vec<f32>> {
        let mut total: Vec<Vec<f64>> =
            self.diffuse_w_m2_sr.into_iter().map(|c| c.into_iter().map(f64::from).collect()).collect();
        for source in self.resolved {
            source.add_to_cubes(&mut total, self.resolution);
        }
        total.into_iter().map(|c| c.into_iter().map(|v| v as f32).collect()).collect()
    }
}

impl ResolvedStar {
    fn add_to_cubes(&self, cubes: &mut [Vec<f64>], n: usize) {
        let i = index(self.direction, n);
        for (cube, flux) in cubes.iter_mut().zip(&self.flux_w_m2) {
            cube[i] += flux / solid_angle(i, n);
        }
    }
}

fn distance_modulus(pc: f64) -> f64 {
    5. * pc.log10() - 5.
}

fn length(vector: Vec3) -> f64 {
    vector.iter().map(|x| x * x).sum::<f64>().sqrt()
}

fn unit(d: Vec3) -> Vec3 {
    let length = length(d);
    d.map(|x| x / length)
}

fn ray(face: usize, u: f64, v: f64) -> Vec3 {
    let mut d = [0.; 3];
    let axis = face / 2;
    d[axis] = if face.is_multiple_of(2) { 1. } else { -1. };
    d[(axis + 1) % 3] = u;
    d[(axis + 2) % 3] = v;
    unit(d)
}

fn uv(i: usize, n: usize) -> f64 {
    (2 * i + 1) as f64 / n as f64 - 1.
}

/// Unit vector through the centre of flattened texel i on a cube with n texels per edge.
pub fn direction(i: usize, n: usize) -> Vec3 {
    ray(i / n / n, uv(i % n, n), uv(i / n % n, n))
}

/// Midpoint approximation to a texel's solid angle in sr.
pub fn solid_angle(i: usize, n: usize) -> f64 {
    let q = 1. + uv(i % n, n).powi(2) + uv(i / n % n, n).powi(2);
    4. / ((n * n) as f64 * q * q.sqrt())
}

/// Flattened texel containing the nonzero direction d.
pub fn index(d: Vec3, n: usize) -> usize {
    let axis = (0..3)
        .max_by(|&a, &b| d[a].abs().total_cmp(&d[b].abs()))
        .unwrap();
    let pixel = |k| (((d[k] / d[axis].abs() + 1.) * 0.5 * n as f64) as usize).min(n - 1);
    ((2 * axis + usize::from(d[axis] < 0.)) * n + pixel((axis + 2) % 3)) * n + pixel((axis + 1) % 3)
}

static ZERO_FLUX: LazyLock<[f64; SLOTS]> = LazyLock::new(|| std::array::from_fn(slot_zero_flux));

fn flux(m: f64, slot: usize) -> f64 {
    ZERO_FLUX[slot] * 10f64.powf(-0.4 * m)
}

/// The requested bands: their table slots (none for a line band, which holds no starlight),
/// extinction relative to V and the weight each nebular line carries into them.
struct Bands {
    slots: Vec<Option<usize>>,
    relative_extinction: Vec<f64>,
    line_weights: Vec<[f64; lines::LINES]>,
    /// Requested infrared bands with their output index.
    infrared: Vec<(usize, InfraredBand)>,
}
impl Bands {
    fn new(bands: &[SkyBand]) -> Self {
        let slots: Vec<Option<usize>> = bands
            .iter()
            .map(|&b| match b {
                SkyBand::Line(_) => None,
                b => Some(sky_slot(b).unwrap_or_else(|| panic!("{b:?} has no colour table; use one of gx_sky::BANDS"))),
            })
            .collect();
        let infrared = bands
            .iter()
            .enumerate()
            .filter_map(|(i, b)| if let SkyBand::Infrared(ir) = b { Some((i, *ir)) } else { None })
            .collect();
        let relative_extinction: Vec<f64> = bands.iter().map(|b| b.extinction_per_av()).collect();
        Self {
            slots,
            relative_extinction,
            line_weights: bands.iter().map(|&b| lines::weights(b)).collect(),
            infrared,
        }
    }
    /// Whether any requested band holds a nebular line.
    fn any_lines(&self) -> bool {
        self.line_weights.iter().any(|w| w.iter().any(|&x| x > 0.))
    }
    /// Radiance per requested band from radiance per line (W m⁻² sr⁻¹), each line dimmed by `av`.
    fn fold_lines(&self, per_line: &[f64; lines::LINES], av: f64, out: &mut [f64]) {
        for ((o, w), r) in out.iter_mut().zip(&self.line_weights).zip(&self.relative_extinction) {
            if av * r > OPAQUE {
                continue;
            }
            for ((&x, &weight), line) in per_line.iter().zip(w).zip(lines::ALL_LINES) {
                if weight > 0. && x > 0. {
                    *o += weight * x * 10f64.powf(-0.4 * av * line.extinction_per_av());
                }
            }
        }
    }
    fn star(&self, source: Option<(SystemId, u8)>, direction: Vec3, absolute: &[f64; SLOTS], modulus: f64, av: f64) -> ResolvedStar {
        let apparent: Vec<f64> = self
            .slots
            .iter()
            .zip(&self.relative_extinction)
            .map(|(k, r)| k.map_or(f64::INFINITY, |k| absolute[k] + modulus + av * r))
            .collect();
        ResolvedStar {
            source,
            direction,
            flux_w_m2: self.slots.iter().zip(&apparent).map(|(k, &m)| k.map_or(0., |k| flux(m, k))).collect(),
            apparent,
            apparent_v: absolute[V] + modulus + av,
        }
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Component {
    Thin,
    Thick,
    Halo,
    Bulge,
    YoungThin,
}

impl Component {
    // gx_galaxy uses the same indices for population profiles and densities.
    fn population(self) -> usize {
        match self {
            Self::Thin | Self::YoungThin => 0,
            Self::Thick => 1,
            Self::Halo => 2,
            Self::Bulge => 3,
        }
    }
}

struct LuminosityFunction {
    component: Component,
    // Draws behind the samples (some draws give no visible star), counting for the thin disc the draws
    // its age window stands for: light per star is a sample's light over this.
    draws: f64,
    // Absolute V sorted faint to bright, and each sample's magnitudes in every band.
    magnitudes: Vec<f64>,
    bands: Vec<[f32; SLOTS]>,
    // Each sample's bolometric luminosity (L☉) and temperature (K), for the outside view's energy budget.
    bolometric: Vec<[f32; 2]>,
    // Stars each sample stands for, in draws (importance weights of the mass draws).
    weights: Vec<f64>,
    // Total weight of the samples from the brightest down to each.
    from_bright: Vec<f64>,
    // Per band, built on first use. Prefix sums give the unresolved flux at 10 pc.
    prefix: [std::sync::OnceLock<Vec<f64>>; SLOTS],
    spectrum: std::sync::OnceLock<Vec<f64>>,
}
impl LuminosityFunction {
    fn absolute(&self, j: usize) -> [f64; SLOTS] {
        std::array::from_fn(|k| if k == V { self.magnitudes[j] } else { f64::from(self.bands[j][k]) })
    }
    fn prefix(&self, slot: usize) -> &[f64] {
        self.prefix[slot].get_or_init(|| {
            let mut prefix = vec![0.];
            for j in 0..self.magnitudes.len() {
                let m = if slot == V { self.magnitudes[j] } else { f64::from(self.bands[j][slot]) };
                prefix.push(prefix.last().unwrap() + self.weights[j] * flux(m, slot) / self.draws);
            }
            prefix
        })
    }
}
const SAMPLES: usize = 131072;
/// The thin disc's ages depend on height (older stars sit higher) and, through the generator's age
/// tilt and iron gradient, on radius. Its luminosity functions are tabulated on this grid of
/// Galactocentric radius and height above the warped mid-plane (pc), and interpolated between.
const THIN_RADII: [f64; 6] = [5000., 6500., model::SUN[0], 10000., 12000., 15000.];
const THIN_HEIGHTS: [f64; 5] = [0., 150., 400., 1000., 2500.];
const THIN_SAMPLES: usize = 65536;

/// Indices in [`LUMINOSITY_FUNCTIONS`]: thick disc, halo and bulge, then for each thin-disc node
/// its old and young functions.
fn thin_index(radius: usize, height: usize, young: bool) -> usize {
    3 + 2 * (radius * THIN_HEIGHTS.len() + height) + usize::from(young)
}

/// The thin disc's ages at a node within one age window (young: below the young-group age; old:
/// the rest): the window's share of all stars there, and its inverse cumulative distribution
/// tabulated from the generator's age density ([`model::thin_disc_age_weight`]).
struct AgeWindow {
    share: f64,
    ages: Vec<f64>,
    cumulative: Vec<f64>,
}
impl AgeWindow {
    fn new((radius, height): (f64, f64), young: bool) -> Self {
        const STEPS: usize = 8192;
        let profile = POPULATIONS[0];
        let tilt = model::thin_disc_age_tilt(radius);
        let integrate = |low: f64, high: f64| -> (Vec<f64>, Vec<f64>) {
            let ages: Vec<f64> = (0..=STEPS).map(|k| low + (high - low) * k as f64 / STEPS as f64).collect();
            let mut cumulative = vec![0.];
            for pair in ages.windows(2) {
                let w = |a: f64| model::thin_disc_age_weight(a, height, tilt);
                cumulative.push(cumulative.last().unwrap() + 0.5 * (w(pair[0]) + w(pair[1])) * (pair[1] - pair[0]));
            }
            (ages, cumulative)
        };
        let split = model::YOUNG_GROUP_AGE_GYR;
        let (younger, older) = (integrate(profile.low_age, split), integrate(split, profile.high_age));
        let (in_young, in_old) = (*younger.1.last().unwrap(), *older.1.last().unwrap());
        let (ages, cumulative) = if young { younger } else { older };
        let total = *cumulative.last().unwrap();
        Self {
            share: total / (in_young + in_old),
            ages,
            cumulative: cumulative.into_iter().map(|c| c / total).collect(),
        }
    }
    fn age(&self, u: f64) -> f64 {
        let i = self.cumulative.partition_point(|&c| c <= u).clamp(1, self.ages.len() - 1) - 1;
        let span = self.cumulative[i + 1] - self.cumulative[i];
        let t = if span > 0. { (u - self.cumulative[i]) / span } else { 0. };
        self.ages[i] + t * (self.ages[i + 1] - self.ages[i])
    }
}

/// Shares of the mass draws that follow the IMF and that sample evolved stars ([`EVOLVED_SPAN`]); the
/// rest are log-uniform over [`BRIGHT_MASSES`].
const IMF_DRAWS: f64 = 0.2;
const EVOLVED_DRAWS: f64 = 0.4;
/// Masses (M☉) the log-uniform draws cover: the turnoff, giants and massive stars, whose short
/// bright phases carry most of the light but too few IMF draws to sample them.
const BRIGHT_MASSES: (f64, f64) = (0.5, 120.);
/// The evolved draws: masses below the heaviest star still alive at the draw's age and [Fe/H], by a
/// share of it log-uniform over this span. The tip of the giant branches fits in the last 0.1% of
/// mass yet gives most of the near-infrared light: without these draws a thin-disc node's Ks light
/// varied by 12–24% between sampling seeds.
const EVOLVED_SPAN: (f64, f64) = (1e-6, 0.3);

/// The heaviest star (M☉, within [`BRIGHT_MASSES`]) of this birth's age and [Fe/H] that is not yet a
/// remnant.
fn heaviest_living(birth: &mut Birth) -> f64 {
    let (mut low, mut high) = BRIGHT_MASSES;
    let grid = StellarGrid::get();
    for _ in 0..32 {
        birth.initial_mass = (low * high).sqrt();
        if grid.pre_remnant_end_gyr(birth) > birth.age_gyr { low = birth.initial_mass } else { high = birth.initial_mass }
    }
    low
}

fn imf_density(mass: f64) -> f64 {
    let h = mass * 1e-6;
    (model::imf_cdf(mass + h) - model::imf_cdf(mass - h)) / (2. * h)
}

/// Mass and importance weight (stars it stands for, in draws) of stratified draw i of n: a share
/// [`IMF_DRAWS`] stratified in the IMF, a share [`EVOLVED_DRAWS`] just below `heaviest`
/// ([`EVOLVED_SPAN`]) and the rest stratified in log mass over [`BRIGHT_MASSES`], each weighted by
/// the IMF over the mixture's density, so weighted sums are IMF averages.
fn mass_draw(i: usize, n: usize, jitter: f64, heaviest: f64) -> (f64, f64) {
    let imf_draws = (IMF_DRAWS * n as f64) as usize;
    let evolved_draws = (EVOLVED_DRAWS * n as f64) as usize;
    let bright_draws = n - imf_draws - evolved_draws;
    let (low, high) = BRIGHT_MASSES;
    let (nearest, farthest) = EVOLVED_SPAN;
    let stratum = |k: usize, of: usize| (k as f64 + jitter) / of as f64;
    let mass = if i < imf_draws {
        model::initial_mass(stratum(i, imf_draws))
    } else if i < imf_draws + evolved_draws {
        heaviest * (1. - nearest * (farthest / nearest).powf(stratum(i - imf_draws, evolved_draws)))
    } else {
        low * (high / low).powf(stratum(i - imf_draws - evolved_draws, bright_draws))
    };
    let share = |draws: usize| draws as f64 / n as f64;
    let bright = if (low..=high).contains(&mass) { 1. / (mass * (high / low).ln()) } else { 0. };
    let below = heaviest - mass;
    let evolved = if (nearest..=farthest).contains(&(below / heaviest)) { 1. / (below * (farthest / nearest).ln()) } else { 0. };
    let imf = imf_density(mass);
    (mass, imf / (share(imf_draws) * imf + share(evolved_draws) * evolved + share(bright_draws) * bright))
}

/// A component's luminosity function. Masses are importance-sampled ([`mass_draw`]). Thin-disc nodes draw ages
/// from their own window only, stratified too (in shuffled order), and count each draw as 1/share
/// of a star: drawing ages from the whole history instead left the young function's light, and
/// much of the old one's blue light, to whether a handful of massive draws happened to come out
/// young, so it varied tens of times between nodes.
fn luminosity_function(component: Component, node: Option<(f64, f64)>, key: i64) -> LuminosityFunction {
    let p = component.population();
    let mut rng = Rng::keyed(721, b"sky luminosity", &[p as i64, key]);
    let profile = POPULATIONS[p];
    let draws = if node.is_some() { THIN_SAMPLES } else { SAMPLES };
    let iron = node.map_or(0., |(r, _)| model::thin_disc_iron_offset(r));
    let window = node.map(|n| AgeWindow::new(n, component == Component::YoungThin));
    let mut order: Vec<usize> = (0..draws).collect();
    for i in (1..draws).rev().filter(|_| window.is_some()) {
        order.swap(i, (rng.random() * (i + 1) as f64) as usize);
    }
    let mut samples = Vec::new();
    for i in 0..draws {
        let jitter = rng.random();
        let age_gyr = match &window {
            Some(w) => w.age((order[i] as f64 + rng.random()) / draws as f64),
            None => model::sample_age(p, 0., 0., |_, _| rng.random()),
        };
        let mut birth = Birth { population: p as u8, ..Birth::single(0., age_gyr, rng.gauss(profile.mean_feh, profile.sigma_feh) + iron) };
        let (mass, weight) = mass_draw(i, draws, jitter, heaviest_living(&mut birth));
        birth.initial_mass = mass;
        if let Some(m) = absolute_magnitudes(&birth) {
            samples.push((m, weight));
        }
    }
    samples.sort_by(|a, b| b.0.0[V].total_cmp(&a.0.0[V]));
    let weights: Vec<f64> = samples.iter().map(|s| s.1).collect();
    let samples: Vec<_> = samples.into_iter().map(|s| s.0).collect();
    let mut from_bright: Vec<f64> = weights.iter().rev().scan(0., |c, w| { *c += w; Some(*c) }).collect();
    from_bright.reverse();
    LuminosityFunction {
        component,
        draws: draws as f64 / window.map_or(1., |w| w.share),
        magnitudes: samples.iter().map(|m| m.0[V]).collect(),
        bands: samples.iter().map(|m| m.0.map(|v| v as f32)).collect(),
        bolometric: samples.iter().map(|m| [m.1 as f32, m.2 as f32]).collect(),
        weights,
        from_bright,
        prefix: Default::default(),
        spectrum: Default::default(),
    }
}

// Stratify the IMF as in gx_galaxy's sector light estimate. The thin disc
// uses a separate young component where we can enumerate actual groups.
static LUMINOSITY_FUNCTIONS: LazyLock<Vec<LuminosityFunction>> = LazyLock::new(|| {
    use Component::*;
    let mut specs: Vec<(Component, Option<(f64, f64)>, i64)> = vec![(Thick, None, 0), (Halo, None, 0), (Bulge, None, 0)];
    for (i, &r) in THIN_RADII.iter().enumerate() {
        for (j, &h) in THIN_HEIGHTS.iter().enumerate() {
            let key = (i * THIN_HEIGHTS.len() + j) as i64;
            specs.push((Thin, Some((r, h)), key));
            specs.push((YoungThin, Some((r, h)), key));
        }
    }
    let mut out: Vec<Option<LuminosityFunction>> = specs.iter().map(|_| None).collect();
    parallel(&mut out, |i, lf| {
        let (c, node, key) = specs[i];
        *lf = Some(luminosity_function(c, node, key));
    });
    out.into_iter().map(Option::unwrap).collect()
});

/// The interval of an ascending axis holding `x`, and how far along it `x` lies; held at the ends.
pub(crate) fn bracket(axis: &[f64], x: f64) -> (usize, f64) {
    let i = axis.partition_point(|&a| a <= x).clamp(1, axis.len() - 1) - 1;
    (i, ((x - axis[i]) / (axis[i + 1] - axis[i])).clamp(0., 1.))
}

/// Indices of the luminosity functions and their weights at a position: one each for the thick disc, halo and bulge,
/// and a bilinear blend of thin-disc nodes for the old and young thin disc.
fn luminosity_functions_at(pos: Vec3) -> [(usize, f64); 11] {
    luminosity_functions_along(pos[0], pos[1], model::cell_structure(pos[0], pos[1]).1)(pos[2])
}

/// [`luminosity_functions_at`] every height over (x, y), where the stellar warp is `warp`.
fn luminosity_functions_along(x: f64, y: f64, warp: f64) -> impl Fn(f64) -> [(usize, f64); 11] {
    let (i, u) = bracket(&THIN_RADII, x.hypot(y));
    move |z| {
        let (j, v) = bracket(&THIN_HEIGHTS, (z - warp).abs());
        let mut out = [(0, 1.); 11];
        out[1] = (1, 1.);
        out[2] = (2, 1.);
        let corners = [(0, 0, (1. - u) * (1. - v)), (1, 0, u * (1. - v)), (0, 1, (1. - u) * v), (1, 1, u * v)];
        for (k, (di, dj, w)) in corners.into_iter().enumerate() {
            out[3 + 2 * k] = (thin_index(i + di, j + dj, false), w);
            out[4 + 2 * k] = (thin_index(i + di, j + dj, true), w);
        }
        out
    }
}

fn ray_position(o: Vec3, d: Vec3, s: f64) -> Vec3 {
    std::array::from_fn(|k| o[k] + s * d[k])
}

fn extinction(m: &Medium, a: Vec3, b: Vec3) -> f64 {
    m.column(a, b).extinction(Band::LandoltV)
}

fn parallel<T: Send>(items: &mut [T], f: impl Fn(usize, &mut T) + Sync) {
    parallel_with(items, || (), |(), i, item| f(i, item));
}

/// Calls `f` with every item and its index on the bake's worker threads, each with its own `state`
/// (scratch or a cache: no result may depend on it). Workers take the next chunk as they finish one,
/// so uneven items do not leave them idle.
fn parallel_with<T: Send, S>(items: &mut [T], state: impl Fn() -> S + Sync, f: impl Fn(&mut S, usize, &mut T) + Sync) {
    if items.is_empty() {
        return;
    }
    let chunk = items.len().div_ceil(WORKERS * 32);
    let chunks = std::sync::Mutex::new(items.chunks_mut(chunk).enumerate());
    std::thread::scope(|scope| {
        for _ in 0..WORKERS {
            scope.spawn(|| {
                let mut state = state();
                loop {
                    let next = chunks.lock().unwrap().next();
                    let Some((k, part)) = next else { return };
                    for (i, item) in part.iter_mut().enumerate() {
                        f(&mut state, k * chunk + i, item)
                    }
                }
            });
        }
    });
}

/// [`model::cell_structure`], remembering the cells looked up last: neighbouring rays cross the same ones.
struct CellStructures(Vec<([i64; 2], (f64, f64))>);
impl CellStructures {
    const SLOTS_LOG2: u32 = 15;
    fn new() -> Self {
        Self(vec![([i64::MAX; 2], (0., 0.)); 1 << Self::SLOTS_LOG2])
    }
    fn at(&mut self, x: f64, y: f64) -> (f64, f64) {
        let cell = [x, y].map(|v| (v / model::CELL_PC).floor() as i64);
        let hash = (cell[0].wrapping_mul(0x9E37_79B9).wrapping_add(cell[1]) as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        let slot = &mut self.0[(hash >> (64 - Self::SLOTS_LOG2)) as usize];
        if slot.0 != cell {
            *slot = (cell, model::cell_structure(x, y));
        }
        slot.1
    }
}

struct Shells {
    /// Distances (pc) between them; the first shell starts at the observer.
    edges: Vec<f64>,
}
fn shells(observer: Vec3) -> Shells {
    let exterior_step = (observer[2].abs() > 5000.).then_some(100.);
    let distance = length(observer);
    let mut s = (distance - 40000.).max(FIELD_RADIUS_PC);
    let mut edges = vec![s];
    while s < distance + 40000. {
        // Keep short steps near the Galactic plane for exterior views.
        let step = exterior_step.unwrap_or_else(|| (s * 0.15).clamp(40., 500.));
        // Never integrate across the switch to statistical young light.
        s = if exterior_step.is_none() && s < GROUP_RADIUS {
            (s + step).min(GROUP_RADIUS)
        } else {
            s + step
        };
        edges.push(s);
    }
    Shells { edges }
}

/// Per shell, luminosity function and requested band: the unresolved flux per star at 10 pc
/// (the cut depends only on the shell's distance).
fn unresolved_light(r: &Request, bands: &Bands, shells: &Shells) -> Vec<Vec<f64>> {
    shells
        .edges
        .windows(2)
        .map(|pair| {
            let s = (pair[0] + pair[1]) * 0.5;
            let modulus = distance_modulus(s);
            LUMINOSITY_FUNCTIONS
                .iter()
                .flat_map(|lf| {
                    let skip = lf.component == Component::YoungThin && s <= GROUP_RADIUS;
                    let cut = lf.magnitudes.partition_point(|&v| v + modulus >= r.source_limit());
                    bands.slots.iter().map(move |&k| match k {
                        Some(k) if !skip => lf.prefix(k)[cut],
                        _ => 0.,
                    })
                })
                .collect()
        })
        .collect()
}

/// The texel whose ray mirrors texel i's in the Galactic plane.
fn mirrored(i: usize, n: usize) -> usize {
    let (face, row, column) = (i / n / n, i / n % n, i % n);
    match face / 2 {
        0 => (face * n + n - 1 - row) * n + column,
        1 => (face * n + row) * n + n - 1 - column,
        _ => ((face ^ 1) * n + row) * n + column,
    }
}

/// The texels within an angular radius of a direction, or the one holding it when that is smaller
/// than a texel, each with its share per sr of a flux spread evenly over them.
fn spread(n: usize, direction: Vec3, angular_radius: f64) -> Vec<(usize, f64)> {
    let texel = std::f64::consts::FRAC_PI_2 / n as f64;
    if angular_radius < texel {
        let i = index(direction, n);
        return vec![(i, 1. / solid_angle(i, n))];
    }
    let cap = angular_radius.min(std::f64::consts::PI).cos();
    if angular_radius > 4. * texel {
        // Too many texels for a few sampled directions to reach: light every one whose centre is inside.
        let mut inside = galaxies::texels_near(direction, angular_radius, n);
        inside.retain(|&i| self::direction(i, n).iter().zip(direction).map(|(a, b)| a * b).sum::<f64>() >= cap);
        let area: f64 = inside.iter().map(|&i| solid_angle(i, n)).sum();
        return inside.into_iter().map(|i| (i, 1. / area)).collect();
    }
    // Directions spread evenly over the cap (a Fibonacci spiral).
    let samples = 64;
    let helper = if direction[2].abs() < 0.9 { [0., 0., 1.] } else { [1., 0., 0.] };
    let cross = |a: Vec3, b: Vec3| [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    let e1 = unit(cross(direction, helper));
    let e2 = cross(direction, e1);
    let golden = std::f64::consts::PI * (3. - 5f64.sqrt());
    (0..samples)
        .map(|k| {
            let c = 1. - (1. - cap) * (k as f64 + 0.5) / samples as f64;
            let sn = (1. - c * c).max(0.).sqrt();
            let phi = golden * k as f64;
            let i = index(std::array::from_fn(|q| c * direction[q] + sn * (phi.cos() * e1[q] + phi.sin() * e2[q])), n);
            (i, 1. / samples as f64 / solid_angle(i, n))
        })
        .collect()
}

/// The warm dust each young group heats above the starlight grid's level, as extended sources.
fn add_warm_dust(o: Vec3, n: usize, bands: &Bands, starlight: &Starlight, glows: &mut Glows) {
    for s in starlight.young_sources() {
        let delta: Vec3 = std::array::from_fn(|k| s.centre_pc[k] - o[k]);
        let distance = length(delta);
        if distance < 1e-3 || s.warm_w_sr.iter().all(|&v| v <= 0.) {
            continue;
        }
        let radiance = bands.infrared.iter().map(|&(out, band)| (out, s.warm_w_sr[band.index()] / (distance * PC).powi(2) * band.log_width())).collect();
        let over = spread(n, unit(delta), (s.warm_radius_pc / distance).atan());
        glows.add(GlowSource::Bands { radiance, scattered: false }, over.into_iter().map(|(i, share)| (i, distance, share)));
    }
}

/// The reflection nebulae of the field's naked-eye stars, where each outshines the starlight grid. Young
/// stars' light is in their groups' nebulae.
#[allow(clippy::too_many_arguments)]
fn add_star_nebulae(o: Vec3, n: usize, bands: &Bands, m: &Medium, starlight: &Starlight, scattering: &Scattering, stars: &[Source], glows: &mut Glows) {
    let bright: Vec<&Source> = stars.iter().filter(|s| !s.young && s.star.apparent_v < NAKED_EYE).collect();
    let mut nebulae: Vec<Vec<scatter::StarNebula>> = Vec::new();
    nebulae.resize_with(bright.len(), Vec::new);
    parallel(&mut nebulae, |i, out| {
        let Source { distance_pc, star, av, .. } = bright[i];
        let centre = ray_position(o, star.direction, *distance_pc);
        let flux: Vec<f64> = star.flux_w_m2.iter().zip(&bands.relative_extinction).map(|(f, r)| f * 10f64.powf(0.4 * av * r)).collect();
        *out = scattering.star_nebulae(starlight, m, centre, *distance_pc, &flux);
    });
    for (Source { distance_pc, star, .. }, nebulae) in bright.iter().zip(nebulae) {
        for nebula in nebulae {
            let over = spread(n, star.direction, (nebula.radius_pc / distance_pc).atan());
            let radiance = vec![(nebula.band, nebula.flux_w_m2)];
            glows.add(GlowSource::Bands { radiance, scattered: true }, over.into_iter().map(|(i, share)| (i, *distance_pc, share)));
        }
    }
}

/// How far (pc) the diffuse light that sets the **validity distance** is from the observer. Inside the
/// Galaxy the light nearer than the field radius is smooth on that scale; outside, there is none before
/// the bounding cylinder.
fn nearest_diffuse_pc(o: Vec3) -> f64 {
    let radial_gap = (o[0].hypot(o[1]) - DISC_RADIUS_PC).max(0.);
    let vertical_gap = (o[2].abs() - HALF_HEIGHT_PC).max(0.);
    radial_gap.hypot(vertical_gap).max(FIELD_RADIUS_PC)
}

/// The **validity distance** of a bake whose closest light is `nearest` pc away: about half a
/// face-centre texel of parallax there.
fn validity_pc(nearest: f64, resolution: usize) -> f64 {
    nearest / resolution as f64
}

/// The same for the radio, γ-ray and X-ray skies, whose separate light is that of `bodies`: centres
/// and radii (pc).
fn validity_among(o: Vec3, bodies: impl Iterator<Item = (Vec3, f64)>, resolution: usize) -> f64 {
    let to = |centre: Vec3| length(std::array::from_fn(|k| centre[k] - o[k]));
    // From inside a body, its wall or gas is all around.
    let nearest = bodies.map(|(centre, radius)| (to(centre) - radius).max(1e-3)).fold(nearest_diffuse_pc(o), f64::min);
    validity_pc(nearest, resolution)
}

/// Least texels per face edge the sky is drawn with. Dust dims by the exponent of its column, so a
/// texel's light is the mean over the detail inside it, not what its mean column lets through: a
/// coarser request is drawn this fine and averaged.
const FINEST: usize = 256;

/// The resolution a request of `n` texels per edge is drawn at: a whole multiple of it.
fn drawn_at(n: usize) -> usize {
    n * FINEST.div_ceil(n)
}

/// A cube of `from` texels per edge averaged over solid angle to `n`, which divides it.
fn averaged(cube: Vec<f64>, from: usize, n: usize) -> Vec<f64> {
    if from == n {
        return cube;
    }
    let (k, mut out) = (from / n, vec![(0., 0.); 6 * n * n]);
    for (i, v) in cube.into_iter().enumerate() {
        let (face, row, column) = (i / from / from, i / from % from, i % from);
        let (sum, area) = &mut out[(face * n + row / k) * n + column / k];
        *sum += v * solid_angle(i, from);
        *area += solid_angle(i, from);
    }
    out.into_iter().map(|(sum, area)| sum / area).collect()
}

/// A_V (Landolt V) of the dust in front of each of `distances_pc`, as [`bake`] draws it: a cube for
/// each, to compare with the medium's own `column`.
pub fn extinction_cube(seed: u64, observer_pc: Vec3, resolution: usize, distances_pc: &[f64]) -> Vec<Vec<f32>> {
    let m = Medium::shared(seed);
    let (shells, n) = (shells(observer_pc), drawn_at(resolution));
    let veil = Veil::new(&m, seed, observer_pc, n, &shells.edges);
    let cubes = paint::paint_extinction(n, &shells, &veil, distances_pc);
    cubes.into_iter().map(|c| averaged(c, n, resolution).into_iter().map(|v| v as f32).collect()).collect()
}

/// Distance interval (pc) of a sky layer: `[near_pc, far_pc)`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DistanceRange {
    pub near_pc: f64,
    pub far_pc: f64,
}

impl DistanceRange {
    pub fn contains(self, distance_pc: f64) -> bool {
        distance_pc >= self.near_pc && distance_pc < self.far_pc
    }
}

/// Default four-layer split for travelling ships (up to 500 ly jumps):
/// - Near (`0 .. 64 pc` ≈ `0 .. 208 ly`): nearby stars and local dust; redone per jump.
/// - Inner-middle (`64 .. 1000 pc` ≈ `208 .. 3,260 ly`): nearby nebulae, clouds, young groups.
/// - Outer-middle (`1000 .. 3000 pc` ≈ `3,260 .. 9,780 ly`): arm dust & clouds; reused on short jumps.
/// - Far (`3000 .. ∞ pc` ≈ `> 9,780 ly`): Galactic centre, distant arms, other galaxies; sector-level.
pub const DEFAULT_LAYERS: [DistanceRange; 4] = [
    DistanceRange { near_pc: 0.0, far_pc: FIELD_RADIUS_PC },
    DistanceRange { near_pc: FIELD_RADIUS_PC, far_pc: GROUP_RADIUS },
    DistanceRange { near_pc: GROUP_RADIUS, far_pc: 3000.0 },
    DistanceRange { near_pc: 3000.0, far_pc: f64::INFINITY },
];

/// One distance layer of a sky bake, carrying both its diffuse radiance and its dust transmittance
/// so layers composite front-to-back as `L_total = L_near + T_near * L_far`.
pub struct LayerBake {
    pub resolution: usize,
    pub range: DistanceRange,
    /// Diffuse radiance (W m⁻² sr⁻¹) emitted within `range`, dimmed only by dust inside `range`.
    pub diffuse_w_m2_sr: Vec<Vec<f32>>,
    /// Dust transmittance (0..=1) through `range`, per requested band.
    pub transmittance: Vec<Vec<f32>>,
    /// Resolved stars strictly brighter than `magnitude_limit` lying in `range` (dimmed by total
    /// foreground dust from the observer so they can be drawn directly).
    pub resolved: Vec<ResolvedStar>,
    /// Parallax validity distance (pc) for this layer's closest content.
    pub validity_pc: f64,
}

/// Composite a front-to-back sequence of [`LayerBake`]s of matching resolution and band count into
/// total diffuse radiance per band: `L = L_0 + T_0 * (L_1 + T_1 * (...))`.
pub fn stack_layers(layers: &[&LayerBake]) -> Vec<Vec<f32>> {
    assert!(!layers.is_empty(), "at least one layer is required");
    let bands = layers[0].diffuse_w_m2_sr.len();
    let texels = layers[0].diffuse_w_m2_sr[0].len();
    let mut total = vec![vec![0f32; texels]; bands];
    let mut trans = vec![vec![1f32; texels]; bands];
    for layer in layers {
        assert_eq!(layer.diffuse_w_m2_sr.len(), bands);
        for b in 0..bands {
            for i in 0..texels {
                total[b][i] += trans[b][i] * layer.diffuse_w_m2_sr[b][i];
                trans[b][i] *= layer.transmittance[b][i];
            }
        }
    }
    total
}

/// Bake a single distance layer `[range.near_pc, range.far_pc)` of the sky, returning both its
/// diffuse radiance and its dust transmittance so layers can be cached and refreshed independently
/// as the observer travels.
pub fn bake_layer(r: &Request, range: DistanceRange) -> LayerBake {
    assert!(range.near_pc >= 0.0 && range.far_pc > range.near_pc, "invalid DistanceRange {range:?}");
    let bands = Bands::new(&r.bands);
    let n = r.resolution;
    assert!(n > 0 && r.magnitude_limit.is_finite() && r.observer_pc.iter().all(|v| v.is_finite()));
    let o = r.observer_pc;
    let m = Medium::shared(r.seed);
    let (shells, start_shell) = shells_for_range(o, range);
    let starlight = Starlight::of(r.seed);
    let drawn = drawn_at(n);
    let scattering = Scattering::new(&r.bands, &starlight);
    let include_galaxies = range.far_pc.is_infinite();
    let view = galaxies::View { seed: r.seed, observer: o, n: drawn, local_group: m.local_group() };
    let (veil, lights) = std::thread::scope(|scope| {
        if bands.any_lines() {
            scope.spawn(|| m.remnants().next());
        }
        let lights = if include_galaxies {
            galaxies::lights(&view)
        } else {
            galaxies::Lights { lights: Vec::new(), floor: galaxies::Light::empty() }
        };
        (Veil::new_range(&m, r.seed, o, drawn, &shells.edges, range.near_pc), lights)
    });
    let stars = sources(r, &bands, &m);
    let mut glows = Glows::default();
    if !bands.infrared.is_empty() {
        add_warm_dust(o, drawn, &bands, &starlight, &mut glows);
    }
    if let Some(s) = &scattering {
        s.nebulae(&starlight, o, |direction, radius, distance, radiance| {
            if range.contains(distance) {
                let over = spread(drawn, direction, radius);
                glows.add(GlowSource::Bands { radiance, scattered: true }, over.into_iter().map(|(i, share)| (i, distance, share)));
            }
        });
        add_star_nebulae(o, drawn, &bands, &m, &starlight, s, &stars, &mut glows);
    }
    let nebulae = if bands.any_lines() { nebulae::add_in_range(&m, o, drawn, range, &mut glows).max(1e-3) } else { f64::INFINITY };
    glows.glows.retain(|g| range.contains(f64::from(g.distance)));
    let unresolved = unresolved_light(r, &bands, &shells);
    let painter = Painter::new(
        r,
        drawn,
        &m,
        &bands,
        &shells,
        &veil,
        &unresolved,
        (&starlight, scattering.as_ref()),
        glows,
        lights,
        start_shell,
        include_galaxies,
    );
    let painted = painter.paint();
    let mut diffuse: Vec<Vec<f64>> = painted.light.into_iter().map(|c| averaged(c, drawn, n)).collect();
    let transmittance: Vec<Vec<f32>> = painted
        .transmittance
        .into_iter()
        .map(|c| averaged(c, drawn, n).into_iter().map(|v| v as f32).collect())
        .collect();
    let mut resolved = Vec::new();
    let mut nearest = range.near_pc.max(nearest_diffuse_pc(o));
    for Source { distance_pc, star, .. } in stars {
        if !range.contains(distance_pc) {
            continue;
        }
        nearest = nearest.min(distance_pc);
        if star.apparent_v < r.magnitude_limit {
            resolved.push(star);
        } else {
            star.add_to_cubes(&mut diffuse, n);
        }
    }
    if include_galaxies {
        nearest = nearest.min(galaxies::nearest(&view).max(range.near_pc.max(FIELD_RADIUS_PC)));
    }
    if range.contains(nebulae) {
        nearest = nearest.min(nebulae);
    }
    LayerBake {
        resolution: n,
        range,
        diffuse_w_m2_sr: diffuse.into_iter().map(|c| c.into_iter().map(|v| v as f32).collect()).collect(),
        transmittance,
        resolved,
        validity_pc: validity_pc(nearest.max(range.near_pc), n),
    }
}

fn shells_for_range(observer: Vec3, range: DistanceRange) -> (Shells, usize) {
    let mut edges = shells(observer).edges;
    if range.near_pc > 0.0 && !edges.iter().any(|&e| (e - range.near_pc).abs() < 1e-9) {
        let pos = edges.partition_point(|&e| e < range.near_pc);
        edges.insert(pos, range.near_pc);
    }
    if range.far_pc.is_finite() {
        if !edges.iter().any(|&e| (e - range.far_pc).abs() < 1e-9) {
            let pos = edges.partition_point(|&e| e < range.far_pc);
            edges.insert(pos, range.far_pc);
        }
        edges.retain(|&e| e <= range.far_pc + 1e-9);
    }
    let start_shell = edges.partition_point(|&e| e <= range.near_pc + 1e-9);
    (Shells { edges }, start_shell)
}

/// Bake the sky in the requested bands. Stars strictly brighter than the V cut are resolved.
/// The number of resolved stars grows rapidly for limits fainter than naked-eye V. The galaxy's
/// [`Starlight`] grid (built on first use, then shared by every bake of the seed) heats the
/// interstellar dust of the infrared bands and lights the scattered starlight of every band short
/// of 5 µm.
/// Panics on an optical band outside [`BANDS`].
pub fn bake(r: &Request) -> Bake {
    let bands = Bands::new(&r.bands);
    let n = r.resolution;
    assert!(n > 0 && r.magnitude_limit.is_finite() && r.observer_pc.iter().all(|v| v.is_finite()));
    let o = r.observer_pc;
    let m = Medium::shared(r.seed);
    let shells = shells(o);
    let starlight = Starlight::of(r.seed);
    let drawn = drawn_at(n);
    let scattering = Scattering::new(&r.bands, &starlight);
    // The dust, and what it is in front of.
    let view = galaxies::View { seed: r.seed, observer: o, n: drawn, local_group: m.local_group() };
    let (veil, lights) = std::thread::scope(|scope| {
        // The medium finds its remnants on first use, on one thread: start now, for the nebulae below.
        if bands.any_lines() {
            scope.spawn(|| m.remnants().next());
        }
        (Veil::new(&m, r.seed, o, drawn, &shells.edges), galaxies::lights(&view))
    });
    let stars = sources(r, &bands, &m);
    let mut glows = Glows::default();
    if !bands.infrared.is_empty() {
        add_warm_dust(o, drawn, &bands, &starlight, &mut glows);
    }
    if let Some(s) = &scattering {
        s.nebulae(&starlight, o, |direction, radius, distance, radiance| {
            let over = spread(drawn, direction, radius);
            glows.add(GlowSource::Bands { radiance, scattered: true }, over.into_iter().map(|(i, share)| (i, distance, share)));
        });
        add_star_nebulae(o, drawn, &bands, &m, &starlight, s, &stars, &mut glows);
    }
    let nebulae = if bands.any_lines() { nebulae::add(&m, o, drawn, &mut glows).max(1e-3) } else { f64::INFINITY };
    let unresolved = unresolved_light(r, &bands, &shells);
    let painter = Painter::new(r, drawn, &m, &bands, &shells, &veil, &unresolved, (&starlight, scattering.as_ref()), glows, lights, 0, true);
    let painted = painter.paint();
    let mut diffuse: Vec<Vec<f64>> = painted.light.into_iter().map(|c| averaged(c, drawn, n)).collect();
    let scattered = painted.scattered.into_iter().map(|c| averaged(c, drawn, n));
    let scattered: Vec<Vec<f32>> = scattered.map(|c| c.into_iter().map(|v| v as f32).collect()).collect();
    let mut resolved = Vec::new();
    let mut nearest = nearest_diffuse_pc(o);
    for Source { distance_pc, star, .. } in stars {
        nearest = nearest.min(distance_pc);
        if star.apparent_v < r.magnitude_limit {
            resolved.push(star);
        } else {
            star.add_to_cubes(&mut diffuse, n);
        }
    }
    nearest = nearest.min(galaxies::nearest(&view).max(FIELD_RADIUS_PC)).min(nebulae);
    Bake {
        resolution: n,
        diffuse_w_m2_sr: diffuse
            .into_iter()
            .map(|c| c.into_iter().map(|v| v as f32).collect())
            .collect(),
        scattered_w_m2_sr: scattered,
        resolved,
        validity_pc: validity_pc(nearest, n),
    }
}

/// The other galaxies alone, as [`bake`] adds them: the Local Group galaxies, the catalogued
/// dwarfs, and background galaxies with the extragalactic background light, each after the Milky
/// Way's dust between them and the observer. Panics on a band outside [`BANDS`].
pub fn other_galaxies(seed: u64, observer_pc: Vec3, bands: &[impl Into<SkyBand> + Copy], resolution: usize) -> OtherGalaxies {
    let n = drawn_at(resolution);
    let bands = Bands::new(&bands.iter().map(|&b| b.into()).collect::<Vec<SkyBand>>());
    let m = Medium::shared(seed);
    let shells = shells(observer_pc);
    let veil = Veil::new(&m, seed, observer_pc, n, &shells.edges);
    let lights = galaxies::lights(&galaxies::View { seed, observer: observer_pc, n, local_group: m.local_group() });
    let narrow = |c: Vec<Vec<f64>>| c.into_iter().map(|c| averaged(c, n, resolution).into_iter().map(|v| v as f32).collect()).collect();
    let [local_group, dwarfs, background] = paint::paint_galaxies(n, &bands, &shells, &veil, &lights).map(narrow);
    OtherGalaxies { resolution, local_group, dwarfs, background }
}

fn cells(o: Vec3, width: f64, radius: f64) -> Vec<[i64; 3]> {
    let range =
        |v: f64| ((v - radius) / width).floor() as i64..=((v + radius) / width).floor() as i64;
    let mut cells = Vec::new();
    for x in range(o[0]) {
        for y in range(o[1]) {
            for z in range(o[2]) {
                cells.push([x, y, z]);
            }
        }
    }
    cells
}

/// One star the bake places by itself.
struct Source {
    distance_pc: f64,
    star: ResolvedStar,
    /// A_V in front of it.
    av: f64,
    /// Whether it belongs to a **young group** or the young disc that stands for groups far away.
    young: bool,
}

fn sources(r: &Request, bands: &Bands, m: &Medium) -> Vec<Source> {
    let o = r.observer_pc;
    let mut output = vec![];
    let add_births = |births: Vec<Birth>, group_av: Option<f64>, out: &mut Vec<Source>| {
        for b in births {
            let s = b.distance_to(o);
            if s == 0. || s > GROUP_RADIUS || Some(b.system_id()) == r.own_system {
                continue;
            }
            if let Some((absolute, ..)) = absolute_magnitudes(&b) {
                let d = unit(std::array::from_fn(|k| b.position_pc[k] - o[k]));
                let modulus = distance_modulus(s);
                let apparent = absolute[V] + modulus;
                // Only share a column for group members too faint to resolve
                // even through vacuum. Candidates always get their own ray.
                let av = group_av
                    .filter(|_| apparent >= r.source_limit() && s > FIELD_RADIUS_PC)
                    .unwrap_or_else(|| extinction(m, o, b.position_pc));
                let source = Some((b.system_id(), b.component));
                out.push(Source { distance_pc: s, star: bands.star(source, d, &absolute, modulus, av), av, young: group_av.is_some() });
            }
        }
    };
    let local = cells(o, model::CELL_PC, FIELD_RADIUS_PC);
    let groups = groups_in_sphere(r.seed, o, GROUP_RADIUS);
    let mut batches: Vec<Vec<Source>> = Vec::new();
    batches.resize_with(local.len(), Vec::new);
    parallel(&mut batches, |i, out| {
        let mut births = vec![];
        cell_births(
            r.seed,
            local[i],
            Some((o, FIELD_RADIUS_PC)),
            true,
            &mut births,
        );
        add_births(births, None, out);
    });
    output.extend(batches.drain(..).flatten());
    batches.resize_with(groups.len(), Vec::new);
    parallel(&mut batches, |i, out| {
        let g = &groups[i];
        add_births(
            member_births(g, 0.),
            Some(extinction(m, o, g.center_pc)),
            out,
        );
    });
    output.extend(batches.drain(..).flatten());

    // Materialize the intrinsically bright tail before extinction.
    // Stars below the requested cut go back into the cube exactly once.
    let limit = r.source_limit();

    let reach = 10. * 10f64.powf((limit - *BRIGHTEST) / 5.);
    // Bound storage by a slab per X index even for deep requests.
    let range = |axis: f64, extent: f64| {
        ((axis - reach).max(-extent) / SAMPLE_CELL_PC).floor() as i64
            ..((axis + reach).min(extent) / SAMPLE_CELL_PC).ceil() as i64
    };
    let xs = range(o[0], DISC_RADIUS_PC);
    batches.resize_with(xs.clone().count(), Vec::new);
    parallel(&mut batches, |i, out| {
        for y in range(o[1], DISC_RADIUS_PC) {
            sample_cells(r, bands, m, [xs.start + i as i64, y], range(o[2], HALF_HEIGHT_PC), limit, out);
        }
    });
    output.extend(batches.into_iter().flatten());
    output
}

/// Absolute V of the brightest star of any luminosity function.
static BRIGHTEST: LazyLock<f64> =
    LazyLock::new(|| LUMINOSITY_FUNCTIONS.iter().filter_map(|lf| lf.magnitudes.last().copied()).fold(f64::INFINITY, f64::min));

const SAMPLE_CELL_PC: f64 = 100.;
/// The stars brighter than `limit` before extinction of the sampling cells `heights` over [x, y].
fn sample_cells(r: &Request, bands: &Bands, m: &Medium, [x, y]: [i64; 2], heights: std::ops::Range<i64>, limit: f64, out: &mut Vec<Source>) {
    let [cx, cy] = [x, y].map(|v| (v as f64 + 0.5) * SAMPLE_CELL_PC);
    if cx.hypot(cy) > DISC_RADIUS_PC {
        return;
    }
    // Most columns are too far away for any star to be bright enough.
    let mut line = None;
    for z in heights {
        sample_cell(r, bands, m, [x, y, z], limit, out, &mut |z| {
            let (densities, functions) = line.get_or_insert_with(|| {
                let structure = model::cell_structure(cx, cy);
                (model::VerticalLine::new(cx, cy, structure), luminosity_functions_along(cx, cy, structure.1))
            });
            (functions(z), densities.densities(z))
        });
    }
}

/// One cell's stars, given the luminosity functions with their weights and the densities at a height
/// over its centre.
fn sample_cell(
    r: &Request,
    bands: &Bands,
    m: &Medium,
    cell: [i64; 3],
    limit: f64,
    out: &mut Vec<Source>,
    line: &mut impl FnMut(f64) -> ([(usize, f64); 11], model::Densities),
) {
    let o = r.observer_pc;
    let center = cell.map(|v| (v as f64 + 0.5) * SAMPLE_CELL_PC);
    let closest = length(std::array::from_fn(|k| {
        ((center[k] - o[k]).abs() - SAMPLE_CELL_PC / 2.).max(0.)
    }))
    .max(FIELD_RADIUS_PC);
    let max_v = limit - distance_modulus(closest);
    if *BRIGHTEST >= max_v {
        return;
    }
    let (functions, densities) = line(center[2]);
    // The nearest thin-disc node supplies each draw, so a cell's stars never depend on its neighbours.
    let mut nearest: Vec<_> = functions.to_vec();
    let pick = (0..4).max_by(|&a, &b| nearest[3 + 2 * a].1.total_cmp(&nearest[3 + 2 * b].1)).unwrap();
    for k in 0..2 {
        nearest[3 + k] = (nearest[3 + 2 * pick + k].0, 1.);
    }
    nearest.truncate(5);
    for (lf, _) in nearest {
        let lf = &LUMINOSITY_FUNCTIONS[lf];
        let density = densities[lf.component.population()];
        if density <= 0. {
            continue;
        }

        if lf.magnitudes.last().is_none_or(|&m| m >= max_v) {
            continue;
        }
        let [x, y, z] = cell;
        let mut rng = Rng::keyed(r.seed, b"sky field", &[x, y, z, lf.component as i64]);
        // Poisson arrivals in order of luminosity rank. Extending
        // the faint end never changes the preceding draws.
        let rate = density * SAMPLE_CELL_PC.powi(3) / lf.draws;
        let mut rank = 0.;
        loop {
            rank += rng.expovariate(rate);
            // The sample whose weight, counted from the brightest, covers this arrival.
            let Some(j) = lf.from_bright.partition_point(|&c| c > rank).checked_sub(1) else {
                break;
            };
            let v = lf.magnitudes[j];
            if v >= max_v {
                break;
            }
            let pos = center.map(|c| c + SAMPLE_CELL_PC * (rng.random() - 0.5));
            let delta = std::array::from_fn(|k| pos[k] - o[k]);
            let s = length(delta);
            if s <= FIELD_RADIUS_PC || (lf.component == Component::YoungThin && s <= GROUP_RADIUS) {
                continue;
            }
            let modulus = distance_modulus(s);
            if v + modulus < limit {
                let av = extinction(m, o, pos);
                let star = bands.star(None, unit(delta), &lf.absolute(j), modulus, av);
                out.push(Source { distance_pc: s, star, av, young: lf.component == Component::YoungThin });
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A thin-disc luminosity function stands for every star around its node, so its light per star
    /// must not hinge on which few massive or evolved stars its draws happen to hit: two independent
    /// samplings of a node agree, to 10 % in U, B, V and Ks.
    #[test]
    fn thin_disc_light_per_star_does_not_depend_on_the_sampling_seed() {
        let bands = [(0, "U", 0.1), (1, "B", 0.1), (2, "V", 0.1), (7, "Ks", 0.1)];
        for node in [(model::SUN[0], 0.), (6500., 150.), (15000., 150.), (10000., 400.)] {
            for component in [Component::Thin, Component::YoungThin] {
                let (a, b) = (luminosity_function(component, Some(node), 1), luminosity_function(component, Some(node), 2));
                for (slot, name, tolerance) in bands {
                    let (la, lb) = (*a.prefix(slot).last().unwrap(), *b.prefix(slot).last().unwrap());
                    let young = component == Component::YoungThin;
                    assert!((la / lb - 1.).abs() < tolerance, "young {young} at {node:?}: {name} light per star {la:.3e} vs {lb:.3e}");
                }
            }
        }
    }

    #[test]
    fn a_wide_nebula_is_an_even_disc_that_keeps_its_flux() {
        let (n, radius) = (256, 8f64.to_radians());
        // Across a cube edge, where the texels of two faces meet.
        let d = unit([1., 0.95, 0.2]);
        let mut cube = vec![0.; 6 * n * n];
        spread(n, d, radius).into_iter().for_each(|(i, share)| cube[i] += 3. * share);
        let total: f64 = cube.iter().enumerate().map(|(i, v)| v * solid_angle(i, n)).sum();
        assert!((total - 3.).abs() < 1e-9, "{total}");
        let even = 3. / (std::f64::consts::TAU * (1. - radius.cos()));
        for (i, v) in cube.iter().enumerate() {
            let inside = direction(i, n).iter().zip(d).map(|(a, b)| a * b).sum::<f64>() >= radius.cos();
            assert!(if inside { (v / even - 1.).abs() < 0.01 } else { *v == 0. }, "texel {i}: {v} against {even}");
        }
    }

    #[test]
    fn a_texels_mirror_image_looks_the_same_way_across_the_plane() {
        for n in [1, 5, 8, 64] {
            for i in 0..6 * n * n {
                let (j, [x, y, z]) = (mirrored(i, n), direction(i, n));
                assert_eq!(mirrored(j, n), i);
                let d = direction(j, n);
                assert!((0..3).all(|k| (d[k] - [x, y, -z][k]).abs() < 1e-15), "n {n}, texel {i}");
                assert!(!n.is_power_of_two() || d == [x, y, -z], "n {n}, texel {i}");
            }
        }
    }

    /// The Hα sky glows along the Galactic plane, and broad R, whose passband holds Hα, carries at
    /// least its in-band share of the Hα band's light on every texel (each line at its own
    /// extinction, so the two agree texel by texel).
    #[test]
    fn line_bands_glow_along_the_plane_and_broad_r_holds_their_h_alpha() {
        let n = 16;
        let bands = vec![LineBand::HAlpha.into(), Band::LandoltR.into()];
        let sky = bake(&Request { seed: 42, observer_pc: model::SUN, own_system: None, bands, resolution: n, magnitude_limit: 6.0 });
        let (h_alpha, r) = (&sky.diffuse_w_m2_sr[0], &sky.diffuse_w_m2_sr[1]);
        let mean = |keep: &dyn Fn(f64) -> bool| {
            let v: Vec<f64> = (0..6 * n * n).filter(|&i| keep(direction(i, n)[2].abs())).map(|i| h_alpha[i] as f64).collect();
            v.iter().sum::<f64>() / v.len() as f64
        };
        let (plane, pole) = (mean(&|s| s < 0.1), mean(&|s| s > 0.8));
        assert!(pole > 0. && plane > 5. * pole, "Hα plane {plane:.3e} vs pole {pole:.3e} W m⁻² sr⁻¹");
        let share = lines::weights(Band::LandoltR.into())[lines::Line::HAlpha.index()];
        assert!(share > 0.5, "R passband's Hα weight {share}");
        for i in 0..6 * n * n {
            assert!(r[i] as f64 >= share * h_alpha[i] as f64 * (1. - 1e-5), "texel {i}: R {} below its Hα {}", r[i], h_alpha[i]);
        }
    }

    /// Deepening the magnitude limit walks into cells whose expected star count is all but zero
    /// (young stars kiloparsecs above the disc), where the walk's first arrival can lie beyond any
    /// integer: a bake at limit 11 once overflowed there. From the brightest limit to the faintest,
    /// a cell gives exactly the deepest limit's stars above it.
    #[test]
    fn a_cell_gives_the_same_stars_to_any_magnitude_limit() {
        let bands = Bands::new(&[Band::LandoltV.into()]);
        let m = Medium::shared(42);
        let mut total = 0;
        for (x, z) in [(82, 50), (82, 149), (0, 60), (0, 149), (-250, 20), (-349, 0), (-349, 149), (300, -150)] {
            let cell = |limit: f64| {
                let r = Request { seed: 42, observer_pc: model::SUN, own_system: None, bands: vec![Band::LandoltV.into()], resolution: 1, magnitude_limit: limit };
                let mut out = Vec::new();
                sample_cells(&r, &bands, &m, [x, 0], z..z + 1, limit, &mut out);
                out.into_iter().map(|s: Source| (s.distance_pc, s.star.direction, s.star.flux_w_m2, s.star.apparent_v)).collect::<Vec<_>>()
            };
            // Apparent V holds extinction; the cut in the walk is before it, so compare what both cuts keep.
            let deepest = cell(40.);
            total += deepest.len();
            for limit in [-30., 6., 10.9, 11., 11.1, 15., 21., 30.] {
                let bright: Vec<_> = cell(limit).into_iter().filter(|s| s.3 < limit).collect();
                let expected: Vec<_> = deepest.iter().filter(|s| s.3 < limit).cloned().collect();
                assert!(bright == expected, "cell x {x}, z {z} at limit {limit}: {} stars against {}", bright.len(), expected.len());
            }
        }
        assert!(total > 100, "{total} stars");
    }

    #[test]
    fn distance_layers_stack_to_match_full_bake() {
        let req = Request {
            seed: 42,
            observer_pc: model::SUN,
            own_system: None,
            bands: vec![Band::LandoltR.into(), Band::LandoltV.into(), Band::LandoltB.into()],
            resolution: 256,
            magnitude_limit: 6.5,
        };
        let t0 = std::time::Instant::now();
        let full = bake(&req);
        eprintln!("full 256x256 R/V/B bake: {:.2}s ({} resolved)", t0.elapsed().as_secs_f64(), full.resolved.len());

        let mut layers = Vec::new();
        for &range in &DEFAULT_LAYERS {
            let tl = std::time::Instant::now();
            let layer = bake_layer(&req, range);
            eprintln!(
                "layer [{:.0}, {:.0}) pc: {:.2}s ({} resolved, validity {:.4} pc)",
                range.near_pc,
                range.far_pc,
                tl.elapsed().as_secs_f64(),
                layer.resolved.len(),
                layer.validity_pc,
            );
            layers.push(layer);
        }
        let refs: Vec<&LayerBake> = layers.iter().collect();
        let stacked = stack_layers(&refs);

        let total_resolved: usize = layers.iter().map(|l| l.resolved.len()).sum();
        assert_eq!(total_resolved, full.resolved.len(), "resolved star count must match");

        for b in 0..3 {
            let mut sum_full = 0.0f64;
            let mut sum_diff = 0.0f64;
            for (&a, &c) in full.diffuse_w_m2_sr[b].iter().zip(&stacked[b]) {
                sum_full += f64::from(a);
                sum_diff += f64::from((a - c).abs());
            }
            let rel = sum_diff / sum_full.max(1e-30);
            eprintln!("band {b}: relative L1 diff = {:.4}%", rel * 100.0);
            assert!(rel < 0.02, "band {b} stacked layers diverge from full bake: {:.2}%", rel * 100.0);
        }
    }
}
