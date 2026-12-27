//! The **starlight grid**: the interstellar radiation field of one galaxy, built once from the
//! model's own stars and young groups (visual-only, ADR 0005 and 0007; nothing canonical reads it).
//! It heats the interstellar dust of the infrared bands, and cosmic-ray electrons scatter it to
//! γ rays (`radio`).
//!
//! - **Sources.** The model's stellar densities times the bake's luminosity functions (thick disc,
//!   halo, bulge and the thin disc's radius–height grid), each star a blackbody at its own
//!   temperature, split into five bands: 0.0912–0.20, 0.20–0.36, 0.36–0.63, 0.63–1.14 and 1.14–10
//!   µm. Young light comes from the explicit young groups instead (members above 1 M☉), as the
//!   bake does within 1 kpc. Whatever colour the population has, the grid carries it.
//! - **H II line light.** Light shortward of 912 Å ionises hydrogen around the star and comes back
//!   as lines (Case B; Osterbrock & Ferland 2006 §4): per recombination 0.68 Lyα photons
//!   (10.2 eV, first band), 0.32 two-photon decays (10.2 eV, split 45/45/10% over the first three
//!   bands), and the rest of the mean ionising photon energy as Balmer and forbidden optical lines
//!   (two thirds in the third band — Hβ, [O II], [O III] — and one third in the fourth — Hα,
//!   [N II], [S II]).
//! - **Hα channel.** The scattered light of the line bands needs Hα alone, as the bake's direct sky
//!   shines it: each H II region's shell and halo at its young group, and the diffuse warm ionised
//!   layer, which the regions' leaked light ionises up to kiloparsecs from the plane, cell by cell.
//! - **Propagation.** The energy density u = (1/c) Σ L e^{−τ}/(4πr²) is a convolution of the
//!   emissivity with an attenuated kernel, done by FFT with zero padding (so it is an exact
//!   linear convolution) on a 125 pc grid over ±16 kpc and ±2 kpc (Porter, Jóhannesson &
//!   Moskalenko 2017, ApJ 846, 67, use 125 pc for the GALPROP ISRF), plus a 500 pc grid over
//!   ±32 kpc and ±8 kpc for light from outside the fine box and for points beyond it. The kernel's
//!   optical depth is that of a dust slab: τ = κ_b min(r, H r/|Δz|), with the medium's own mid-plane
//!   extinction per pc and its effective dust half-thickness H measured at the solar circle, each
//!   band's G23 extinction at its central wavelength. Two fields come of it. The direct starlight,
//!   at the full extinction, lights the scattered-light bake, which adds every order of dust
//!   scattering back as its multiple-scattering boost (Mathis, Mezger & Panagia 1983's field
//!   matches direct starlight to ≲4% in the optical: Bianchi 2024, A&A 691, A330, against Gaia DR3
//!   and Hipparcos). The heating field, direct plus scattered, heats the dust and is what U measures.
//!   Its scattering is worked out order by order, with the transport correction for forward-peaked
//!   scattering: the share g of the scattered light counts as going straight on, so light is removed
//!   at κ(1 − ωg) and ωκ(1 − g) u of it shines again, isotropically, from the dust slab (|z| < H),
//!   propagated by the same kernel (ω and g from Draine 2003, ApJ 598, 1017). Two orders are
//!   convolved and the rest summed as a geometric series. Against a Monte Carlo solution of a dust
//!   slab with Henyey–Greenstein scattering this gives the mid-plane field 0–6% high in every band
//!   for half-thicknesses τ_V = 0.1–0.5, where direct light alone falls short by up to half.
//! - **Directional terms.** Three more kernels, r̂ e^{−τ}/(4πr²), give the net flux, and three,
//!   P_l(ẑ·r̂) e^{−τ}/(4πr²) for l = 2, 3 and 4, how the light crowds toward the plane; each cell
//!   stores the anisotropy F/(cu), the dipole of the local radiation, and the vertical Legendre
//!   moments ⟨P_l(Ω_z)⟩ (−½ at l = 2 for light all in the plane), per band.
//! - **Normalisation.** U is the dust heating rate Σ c u_b κ_b (κ_b the dust's MMP83-weighted
//!   absorption per H in each band, from the emission table) relative to that of Mathis, Mezger &
//!   Panagia 1983's field. One global factor sets U = 1 at the Sun; [`Starlight::raw_solar_intensity`]
//!   reports the model's own value before it.
//! - **Point heating.** Within 45 pc of a young group (the radius inside which a 125 pc cell
//!   averages 1/r²) its own light adds A (1/r² − 1/r_c²), A = Σ L_b κ_b / (4π H_MMP): U > 1 out to
//!   11 pc × (L/10⁵ L☉)^½ for a source with the local spectrum. The dust in that volume radiates
//!   the extra power warm; [`YoungSource::warm_w_sr`] is that excess per infrared band.
//! - **Self-shielding.** Inside a molecular cloud starlight falls as e^{−τ} from the surface; each
//!   cloud's volume-mean heating factor, from its mean column (uniform sphere of its mass and
//!   radius, the medium's N_H/E(B−V) of depleted gas), applies to its molecular gas. Scattering
//!   inside the cloud follows from the escape probability ([`shielded_heating`]).
use gx_core::units::PC_CM;
use crate::dust::{DustState, InfraredBand, TABLE, emission_per_hydrogen};
use crate::fft::{Complex, Extent, fft3};
use crate::lines::{LINES, Line};
use crate::nebulae::{Diffuse, region_luminosities};
use crate::{Component, LUMINOSITY_FUNCTIONS, LuminosityFunction, luminosity_functions_along, outside::planck_above, parallel, photometry};
use gx_core::PerSeed;
use gx_galaxy::{
    clusters::{GROUP_TILE_PC, YoungGroup, groups_in_tile, member_births},
    extinction::{R_V, relative_extinction},
    medium::{Medium, cloud_hydrogen_per_reddening},
    model::{self, SUN},
};
use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, LazyLock, Mutex, OnceLock};

type Vec3 = [f64; 3];
pub(crate) const BANDS: usize = 5;
/// The grid's channels: the five starlight bands, then the Hα line light alone (also inside the
/// fourth band), which the scattered light of the line bands needs.
pub(crate) const CHANNELS: usize = BANDS + 1;
pub(crate) const H_ALPHA: usize = BANDS;
/// Central wavelengths (µm) of the channels, for extinction and albedo.
pub(crate) const CENTRES_UM: [f64; CHANNELS] = [0.15, 0.27, 0.47, 0.84, 1.65, 0.6563];
const L_SUN: f64 = 3.828e33; // erg s⁻¹
const C_CM: f64 = 2.997_924_58e10;
const H_MASS: f64 = 1.673_557_5e-24;
/// erg cm⁻³ per L☉ pc⁻² of Σ L/(4πr²), divided by c.
const ENERGY_DENSITY: f64 = L_SUN / (PC_CM * PC_CM * C_CM);
/// Young members from this initial mass up are evolved one by one; lighter ones come from
/// [`light_per_mass`], the mean light per M☉ of a population of the group's age.
const EXPLICIT_MASS: f64 = 15.0;
const GROUP_REACH_PC: f64 = 25000.;

struct Layout {
    cell_pc: f64,
    n: [usize; 3],
    origin: Vec3,
}
impl Layout {
    fn len(&self) -> usize {
        self.n[0] * self.n[1] * self.n[2]
    }
    fn centre(&self, i: usize) -> Vec3 {
        let [nx, ny, _] = self.n;
        let c = [i % nx, i / nx % ny, i / nx / ny];
        std::array::from_fn(|k| self.origin[k] + (c[k] as f64 + 0.5) * self.cell_pc)
    }
    fn contains(&self, p: Vec3) -> bool {
        (0..3).all(|k| p[k] >= self.origin[k] && p[k] < self.origin[k] + self.n[k] as f64 * self.cell_pc)
    }
    fn cell(&self, p: Vec3) -> Option<usize> {
        if !self.contains(p) {
            return None;
        }
        let c: [usize; 3] = std::array::from_fn(|k| (((p[k] - self.origin[k]) / self.cell_pc) as usize).min(self.n[k] - 1));
        Some((c[2] * self.n[1] + c[1]) * self.n[0] + c[0])
    }
    /// Trilinear corners (index, weight) on cell centres, clamped at the edges.
    fn corners(&self, p: Vec3) -> [(usize, f64); 8] {
        let mut lo = [0usize; 3];
        let mut f = [0f64; 3];
        for k in 0..3 {
            let x = ((p[k] - self.origin[k]) / self.cell_pc - 0.5).clamp(0., (self.n[k] - 1) as f64);
            lo[k] = (x as usize).min(self.n[k].saturating_sub(2));
            f[k] = if self.n[k] > 1 { x - lo[k] as f64 } else { 0. };
        }
        std::array::from_fn(|c| {
            let d = [c & 1, c >> 1 & 1, c >> 2 & 1];
            let idx = ((lo[2] + d[2]) * self.n[1] + lo[1] + d[1]) * self.n[0] + lo[0] + d[0];
            let w = (0..3).map(|k| if d[k] == 1 { f[k] } else { 1. - f[k] }).product();
            (idx, w)
        })
    }
}

/// Directional moments of the radiation per band, each times the energy density: the flux over c
/// (x, y, z) and the vertical Legendre moments u⟨P_l(Ω_z)⟩ for l = 2, 3 and 4.
pub(crate) const MOMENTS: usize = 6;
pub(crate) type Moments = [[f64; MOMENTS]; CHANNELS];

/// Energy density per band (erg cm⁻³, normalised) and the directional moments over it per band
/// (the anisotropy F/(cu) and ⟨P_l(Ω_z)⟩), on one grid.
struct Field {
    layout: Layout,
    /// Direct starlight.
    u: Vec<[f32; CHANNELS]>,
    /// Direct plus scattered starlight, which heats the dust.
    heat: Vec<[f32; CHANNELS]>,
    moments: Vec<[[i8; MOMENTS]; CHANNELS]>,
}
impl Field {
    /// Energy density of the heating field per band.
    fn heat_at(&self, p: Vec3) -> [f64; CHANNELS] {
        let mut u = [0.; CHANNELS];
        for (i, w) in self.layout.corners(p) {
            for b in 0..CHANNELS {
                u[b] += w * f64::from(self.heat[i][b]);
            }
        }
        u
    }

    /// Energy density of the direct starlight and its directional moments per band.
    fn at(&self, p: Vec3) -> ([f64; CHANNELS], Moments) {
        let mut u = [0.; CHANNELS];
        let mut m = [[0.; MOMENTS]; CHANNELS];
        for (i, w) in self.layout.corners(p) {
            for b in 0..CHANNELS {
                let v = w * f64::from(self.u[i][b]);
                u[b] += v;
                for k in 0..MOMENTS {
                    m[b][k] += v * f64::from(self.moments[i][b][k]) / 127.;
                }
            }
        }
        (u, m)
    }
}

/// A young group as a light source.
#[derive(Clone, Debug)]
pub struct YoungSource {
    pub centre_pc: Vec3,
    /// Luminosity per starlight band (L☉), H II line light included.
    pub luminosity_lsun: [f64; BANDS],
    /// Hα luminosity (L☉) of its H II region: the shell and the halo its leaked light ionises.
    pub h_alpha_lsun: f64,
    /// Radius (pc) at which the group's own light alone gives U = 1.
    pub heating_radius_pc: f64,
    /// Infrared power radiated per sr by the dust it heats above the grid's level, per
    /// [`InfraredBand`] (W sr⁻¹, ⟨νL_ν⟩), and the emission-weighted radius (pc) of that dust.
    pub warm_w_sr: [f64; 10],
    pub warm_radius_pc: f64,
    /// Mean V extinction per pc (mag) of the medium within the point-heating radius around it.
    pub av_per_pc: f64,
}

/// The starlight grid of one galaxy seed. Build with [`Starlight::of`], which caches.
pub struct Starlight {
    fine: Field,
    coarse_outside: Field,
    coarse_all: Field,
    raw_solar: f64,
    /// The galaxy's luminosity in each nebular line (erg s⁻¹): H II regions, halos and diffuse layer.
    line_luminosity: [f64; LINES],
    sources: Vec<YoungSource>,
    /// Young sources by 64 pc hash cell, for point heating.
    hash: HashMap<[i64; 3], Vec<usize>>,
    /// Heating factor of molecular gas by fine cell (1 where no cloud centre lies).
    shielding: HashMap<usize, f32>,
    cloud_shielding: Vec<f64>,
}

const HASH_PC: f64 = 64.;
/// Radius (pc) inside which a 125 pc cell's mean 1/r² underestimates a point source:
/// 1/r_c² = ⟨1/r²⟩ over the cell (computed in `self_term`).
pub(crate) fn cell_radius_pc() -> f64 {
    static R: LazyLock<f64> = LazyLock::new(|| FINE_PC / (4. * std::f64::consts::PI * self_term()).sqrt());
    *R
}
/// What lies along the three chords of length 2 `radius` (pc) through `centre`, one along each axis.
pub(crate) fn chords(medium: &Medium, centre: [f64; 3], radius: f64) -> [gx_galaxy::medium::Column; 3] {
    std::array::from_fn(|k| {
        let (mut a, mut b) = (centre, centre);
        a[k] -= radius;
        b[k] += radius;
        medium.column(a, b)
    })
}
/// ∫ over a unit cube centred on the target of d³s / (4π s²), by 32³ midpoints.
fn self_term() -> f64 {
    let n = 32;
    let mut sum = 0.;
    for i in 0..n {
        for j in 0..n {
            for k in 0..n {
                let s = [i, j, k].map(|v| (v as f64 + 0.5) / n as f64 - 0.5);
                sum += 1. / (4. * std::f64::consts::PI * (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]));
            }
        }
    }
    sum / (n * n * n) as f64
}

const FINE_PC: f64 = 125.;
/// Kernels per band: the direct light's energy density and its [`MOMENTS`], then the heating field's
/// energy density.
const KERNELS: usize = MOMENTS + 2;
const HEATING: usize = KERNELS - 1;
/// Orders of scattering convolved one by one for the heating field; the rest are summed as a
/// geometric series.
const SCATTERING_ORDERS: usize = 2;
const COARSE_PC: f64 = 500.;
fn fine_layout() -> Layout {
    Layout { cell_pc: FINE_PC, n: [256, 256, 32], origin: [-16000., -16000., -2000.] }
}
fn coarse_layout() -> Layout {
    Layout { cell_pc: COARSE_PC, n: [128, 128, 32], origin: [-32000., -32000., -8000.] }
}

/// How many galaxy seeds' grids (about 260 MB each) stay in memory between uses.
const SEEDS_KEPT: usize = 2;

/// Radius (pc) at which a source of bolometric luminosity L (L☉) with the local (MMP83) spectrum
/// reaches U = 1 on its own: √(L / (4π c u_MMP)).
pub fn point_heating_radius_pc(luminosity_lsun: f64) -> f64 {
    let u: f64 = TABLE.starlight_energy_density.iter().sum();
    (luminosity_lsun * L_SUN / (4. * std::f64::consts::PI * C_CM * u)).sqrt() / PC_CM
}

fn heating(u: &[f64]) -> f64 {
    (0..BANDS).map(|b| C_CM * u[b] * TABLE.diffuse.absorption[b]).sum::<f64>() / TABLE.mmp_heating()
}

/// Mean ionising photon energy (in units of kT) of a blackbody above x₀ = hν₀/kT.
fn mean_ionising_energy(x0: f64) -> f64 {
    let (mut photons, mut energy) = (0., 0.);
    for n in 1..200 {
        let n = n as f64;
        let e = (-n * x0).exp();
        photons += e * (x0 * x0 / n + 2. * x0 / (n * n) + 2. / (n * n * n));
        energy += e * (x0.powi(3) / n + 3. * x0 * x0 / (n * n) + 6. * x0 / n.powi(3) + 6. / n.powi(4));
        if e < 1e-16 {
            break;
        }
    }
    energy / photons.max(1e-300)
}

/// A star's light (L☉) in the five starlight bands, its ionising light returned as H II lines. The Hα
/// channel stays empty: it is the medium's.
pub(crate) fn band_light(luminosity: f64, temperature: f64) -> [f64; CHANNELS] {
    const HC_K: f64 = 14387.77; // µm K
    let above = |lambda: f64| planck_above(HC_K / (lambda * temperature));
    let edges = &TABLE.starlight_bands_um;
    let mut out: [f64; CHANNELS] = std::array::from_fn(|b| if b < BANDS { luminosity * (above(edges[b].1) - above(edges[b].0)) } else { 0. });
    let ionising = luminosity * above(0.0912);
    if ionising > 0. {
        let kt_ev = 8.617_333e-5 * temperature;
        let mean = (kt_ev * mean_ionising_energy(HC_K / (0.0912 * temperature))).max(13.6);
        let per_ev = ionising / mean;
        let (lya, two) = (0.68 * 10.2, 0.32 * 10.2);
        let rest = mean - lya - two;
        out[0] += per_ev * (lya + 0.45 * two);
        out[1] += per_ev * 0.45 * two;
        out[2] += per_ev * (0.10 * two + rest * 2. / 3.);
        out[3] += per_ev * rest / 3.;
    }
    out
}

/// Mean light per draw of a luminosity function in each starlight band (L☉), each sample counted
/// with its importance weight.
pub(crate) fn light_per_draw(lf: &LuminosityFunction) -> [f64; CHANNELS] {
    let mut sum = [0.; CHANNELS];
    for (&[l, t], w) in lf.bolometric.iter().zip(&lf.weights) {
        let b = band_light(f64::from(l), f64::from(t));
        for k in 0..CHANNELS {
            sum[k] += w * b[k];
        }
    }
    sum.map(|v| v / lf.draws)
}

/// Mean band light per draw of each luminosity function (L☉), zero for the young thin disc.
fn function_light() -> Vec<[f64; CHANNELS]> {
    LUMINOSITY_FUNCTIONS
        .iter()
        .map(|lf| if lf.component == Component::YoungThin { [0.; CHANNELS] } else { light_per_draw(lf) })
        .collect()
}

/// Stellar emissivity (L☉ pc⁻³ per band) at every height over (x, y), without young stars.
fn emissivity(x: f64, y: f64, light: &[[f64; CHANNELS]]) -> impl Fn(f64) -> [f64; CHANNELS] {
    let structure = model::cell_structure(x, y);
    let line = model::VerticalLine::new(x, y, structure);
    let functions = luminosity_functions_along(x, y, structure.1);
    move |z| {
        let densities = line.densities(z);
        let mut out = [0.; CHANNELS];
        for (j, w) in functions(z) {
            let d = w * densities[LUMINOSITY_FUNCTIONS[j].component.population()];
            if d > 0. {
                for b in 0..CHANNELS {
                    out[b] += d * light[j][b];
                }
            }
        }
        out
    }
}

/// Mean emissivity of every cell of a layout that `wanted` (given its centre) accepts, by
/// Gauss–Legendre points per axis (`xy` across, `z` through); zero elsewhere.
fn cell_emissivities(layout: &Layout, xy: usize, z: usize, light: &[[f64; CHANNELS]], wanted: impl Fn(Vec3) -> bool + Sync) -> Vec<[f64; CHANNELS]> {
    let h = layout.cell_pc;
    let nodes = |n: usize| -> &'static [(f64, f64)] {
        static NODES: LazyLock<[Vec<(f64, f64)>; 3]> = LazyLock::new(|| {
            [
                vec![(0., 1.)],
                vec![(-0.5 / 3f64.sqrt(), 0.5), (0.5 / 3f64.sqrt(), 0.5)],
                vec![(-0.5 * 0.6f64.sqrt(), 5. / 18.), (0., 8. / 18.), (0.5 * 0.6f64.sqrt(), 5. / 18.)],
            ]
        });
        &NODES[n - 1]
    };
    // Column by column, so that every height over a node shares its place in the plane.
    let plane = layout.n[0] * layout.n[1];
    let mut columns = vec![Vec::new(); plane];
    parallel(&mut columns, |i, column: &mut Vec<[f64; CHANNELS]>| {
        *column = vec![[0.; CHANNELS]; layout.n[2]];
        let cells: Vec<(usize, Vec3)> = (0..layout.n[2]).map(|k| (k, layout.centre(k * plane + i))).filter(|&(_, c)| wanted(c)).collect();
        let Some(&(_, c)) = cells.first() else { return };
        for &(ox, wx) in nodes(xy) {
            for &(oy, wy) in nodes(xy) {
                let e = emissivity(c[0] + ox * h, c[1] + oy * h, light);
                for &(k, c) in &cells {
                    for &(oz, wz) in nodes(z) {
                        let e = e(c[2] + oz * h);
                        for b in 0..CHANNELS {
                            column[k][b] += wx * wy * wz * e[b];
                        }
                    }
                }
            }
        }
    });
    let mut out = vec![[0.; CHANNELS]; layout.len()];
    parallel(&mut out, |i, e| *e = columns[i % plane][i / plane]);
    out
}

/// A_V of a column without its clouds' dust, molecular and CO-dark: light leaks between clouds (the
/// molecular ones' own absorption is the self-shielding below). At the solar circle's mid-plane
/// (seed 42) CO-dark dust averages 0.66 mag kpc⁻¹ but dims the FUV by only as much as 0.26 of even
/// dust would, and molecular dust 0.87 by 0.06; within 1 kpc of Sol, where the light that lights
/// its sky comes from, there is no CO-dark dust outside the catalogued clouds. Leaving both out
/// thus dims the light too little away from Sol, by about a quarter of the attenuation.
fn diffuse_av(c: &gx_galaxy::medium::Column) -> f64 {
    let total = c.dust.total();
    if total <= 0. {
        return 0.;
    }
    let clouds = c.dust[gx_galaxy::medium::Phase::Molecular] + c.dust[gx_galaxy::medium::Phase::CoDark];
    c.extinction(gx_galaxy::extinction::Band::LandoltV) * (total - clouds) / total
}

/// Dust optics in one channel with the transport correction: the share of the extinction that removes
/// light when the forward share g of what is scattered goes straight on, 1 − ωg, and the share of
/// that which shines again isotropically, ω(1 − g)/(1 − ωg).
fn transport(channel: usize) -> (f64, f64) {
    let (albedo, g) = (crate::outside::albedo(CENTRES_UM[channel]), crate::outside::asymmetry(CENTRES_UM[channel]));
    let removed = 1. - albedo * g;
    (removed, albedo * (1. - g) / removed)
}

/// Optical depth per pc in each channel at the mid-plane: the full extinction for direct starlight
/// and the [`transport`] one for the heating field, with what the dust scatters again per pc.
struct Attenuation {
    direct: [f64; CHANNELS],
    heating: [f64; CHANNELS],
    scattered: [f64; CHANNELS],
}

/// Attenuation per pc (optical depth) in each band at the mid-plane, the dust half-thickness
/// H (pc), both from the medium's diffuse dust at the solar circle.
fn attenuation(m: &Medium) -> (Attenuation, f64) {
    let (mut along, mut length, mut vertical) = (0., 0., 0.);
    let count = 12;
    for k in 0..count {
        let phi = std::f64::consts::TAU * (k as f64 + 0.5) / count as f64;
        let (x, y) = (SUN[0] * phi.cos(), SUN[0] * phi.sin());
        let z = m.midplane_pc(x, y);
        let (tx, ty) = (-phi.sin(), phi.cos());
        let half = 1000.;
        along += diffuse_av(&m.column([x - tx * half, y - ty * half, z], [x + tx * half, y + ty * half, z]));
        length += 2. * half;
        vertical += diffuse_av(&m.column([x, y, z - 4000.], [x, y, z + 4000.]));
    }
    let av_per_pc = along / length;
    let thickness = vertical / count as f64 / (2. * av_per_pc);
    let tau_v = av_per_pc / 1.085_736;
    let direct = std::array::from_fn(|b| tau_v * relative_extinction(CENTRES_UM[b], R_V));
    let heating: [f64; CHANNELS] = std::array::from_fn(|b| direct[b] * transport(b).0);
    let scattered = std::array::from_fn(|b| heating[b] * transport(b).1);
    (Attenuation { direct, heating, scattered }, thickness)
}

/// Legendre polynomials P₂, P₃ and P₄.
pub(crate) fn vertical_legendre(mu: f64) -> [f64; 3] {
    let m2 = mu * mu;
    [0.5 * (3. * m2 - 1.), 0.5 * mu * (5. * m2 - 3.), 0.125 * ((35. * m2 - 30.) * m2 + 3.)]
}

/// Kernel values of a pair of channels, one packed complex value per kernel: the direct light's
/// isotropic, flux x, y, z and vertical P₂, P₃ and P₄, and the heating field's isotropic one.
type Kernels = [Complex; KERNELS];

/// Kernel values for a displacement (pc) from source to target, cell-averaged over the source
/// cell near the origin, times the cell volume. `kappa` holds the direct and heating attenuation of
/// each of the pair's channels.
fn kernels(d: Vec3, h: f64, kappa: [[f64; 2]; 2], thickness: f64) -> Kernels {
    let n = match reach(d, h) {
        0 => 24,
        1 => 6,
        2 => 4,
        _ => 1,
    };
    let mut out = [[0.; 2]; KERNELS];
    for i in 0..n {
        for j in 0..n {
            for k in 0..n {
                let o = [i, j, k].map(|v| ((v as f64 + 0.5) / n as f64 - 0.5) * h);
                let s = [d[0] - o[0], d[1] - o[1], d[2] - o[2]];
                let r2 = s[0] * s[0] + s[1] * s[1] + s[2] * s[2];
                let r = r2.sqrt();
                let path = if s[2].abs() * r > 0. { r.min(thickness * r / s[2].abs()) } else { r };
                let area = 4. * std::f64::consts::PI * r2;
                let mu = s[2] / r;
                let [p2, p3, p4] = vertical_legendre(mu);
                for (channel, [direct, heating]) in kappa.into_iter().enumerate() {
                    let v = (-direct * path).exp() / area;
                    let values = [v, v * s[0] / r, v * s[1] / r, v * mu, v * p2, v * p3, v * p4, (-heating * path).exp() / area];
                    for (o, v) in out.iter_mut().zip(values) {
                        o[channel] += v;
                    }
                }
            }
        }
    }
    let scale = h * h * h / (n * n * n) as f64;
    out.map(|v| v.map(|v| (v * scale) as f32))
}

/// Largest offset along any axis, in cells.
fn reach(d: Vec3, h: f64) -> i64 {
    d.iter().map(|v| (v / h).abs().round() as i64).max().unwrap()
}

/// Displacements up to this many cells along every axis have their kernels averaged over the cell.
const AVERAGED_REACH: usize = 2;

fn cmul(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}
fn conj(a: (f64, f64)) -> (f64, f64) {
    (a.0, -a.1)
}
fn c64(v: Complex) -> (f64, f64) {
    (f64::from(v[0]), f64::from(v[1]))
}

/// The transform of A ∗ K_a + i B ∗ K_b from those of the packed A + iB and K_a + iK_b, all real,
/// on a grid of `p` points: both unpack by symmetry.
fn multiply_packed(xs: &[Complex], ys: &[Complex], p: [usize; 3]) -> Vec<Complex> {
    let row = p[0];
    // Each row's mirror image, k → −k along y and z.
    let negative_row = |r: usize| {
        let (y, z) = (r % p[1], r / p[1]);
        (p[2] - z) % p[2] * p[1] + (p[1] - y) % p[1]
    };
    let mut z = vec![[0f32; 2]; xs.len()];
    let mut rows: Vec<&mut [Complex]> = z.chunks_mut(row).collect();
    parallel(&mut rows, |r, line| {
        let nr = negative_row(r);
        let (x_row, k_row) = (&xs[r * row..][..row], &ys[r * row..][..row]);
        let (x_mirror, k_mirror) = (&xs[nr * row..][..row], &ys[nr * row..][..row]);
        for (i, v) in line.iter_mut().enumerate() {
            let ni = (row - i) % row;
            // Unpack the lower of k and −k, whose combination is the other's conjugate pair.
            let lower = (r, i) <= (nr, ni);
            let ((xk, xn), (kk, kn)) = if lower { ((x_row[i], x_mirror[ni]), (k_row[i], k_mirror[ni])) } else { ((x_mirror[ni], x_row[i]), (k_mirror[ni], k_row[i])) };
            let unpack = |k: Complex, n: Complex| {
                let (k, n) = (c64(k), conj(c64(n)));
                ((0.5 * (k.0 + n.0), 0.5 * (k.1 + n.1)), (0.5 * (k.1 - n.1), -0.5 * (k.0 - n.0)))
            };
            let (mut a, mut b) = unpack(xk, xn);
            let (mut ka, mut kb) = unpack(kk, kn);
            if !lower {
                (a, b, ka, kb) = (conj(a), conj(b), conj(ka), conj(kb));
            }
            let (first, second) = (cmul(a, ka), cmul(b, kb));
            *v = [(first.0 - second.1) as f32, (first.1 + second.0) as f32];
        }
    });
    z
}

/// The transform of a pair of channels, given per cell of the layout, padded with zeros to twice its
/// size along every axis.
fn transform_padded(n: [usize; 3], value: impl Fn(usize) -> Complex + Sync) -> Vec<Complex> {
    let p = n.map(|n| 2 * n);
    let mut x = vec![[0f32; 2]; p.iter().product()];
    let mut rows: Vec<&mut [Complex]> = x.chunks_mut(p[0]).collect();
    parallel(&mut rows, |r, line| {
        let (y, z) = (r % p[1], r / p[1]);
        if y < n[1] && z < n[2] {
            for (x, v) in line[..n[0]].iter_mut().enumerate() {
                *v = value((z * n[1] + y) * n[0] + x);
            }
        }
    });
    fft3(&mut x, p, false, Extent::PaddedInput);
    x
}

/// Place of a layout's cell in the grid padded to twice its size.
fn padded([nx, ny, _]: [usize; 3], i: usize) -> usize {
    (i / nx / ny * 2 * ny + i / nx % ny) * 2 * nx + i % nx
}

/// Add every order of scattering to the heating field of a pair of channels. `kernel` is the
/// transform of its packed kernels, `light` the packed field without scattering, and `again` what the
/// dust of a cell scatters again per pc of a channel's light. Each order shines from where the last
/// one was scattered; beyond [`SCATTERING_ORDERS`] they fall by the last two orders' ratio.
fn add_scattering_orders(
    out: &mut [[[f32; KERNELS]; CHANNELS]],
    kernel: &[Complex],
    mut light: Vec<Complex>,
    pair: [usize; 2],
    n: [usize; 3],
    again: impl Fn(usize, usize) -> f64 + Sync,
) {
    let p = n.map(|n| 2 * n);
    let mut last = vec![[0f32; 2]; out.len()];
    for order in 1..=SCATTERING_ORDERS {
        let source = transform_padded(n, |i| {
            let u = light[padded(n, i)];
            std::array::from_fn(|c| (f64::from(u[c].max(0.)) * again(i, pair[c])) as f32)
        });
        light = multiply_packed(&source, kernel, p);
        drop(source);
        fft3(&mut light, p, true, Extent::PaddedOutput);
        let now = |i: usize| light[padded(n, i)].map(|v| v.max(0.));
        parallel(out, |i, o| {
            let (now, before) = (now(i), last[i]);
            for (c, &b) in pair.iter().enumerate() {
                let ratio = if order == SCATTERING_ORDERS && before[c] > 0. { (now[c] / before[c]).min(0.9) } else { 0. };
                o[b][HEATING] += now[c] / (1. - ratio);
            }
        });
        parallel(&mut last, |i, v| *v = now(i));
    }
}

/// Convolve each band's emissivity with its kernels, for each of several emissivities on the same
/// layout (sharing the kernels' transforms): returns per emissivity, cell and band the direct
/// light's [S, F_x, F_y, F_z, P₂, P₃, P₄] and the heating field's S, every order of scattering
/// included (L☉ pc⁻²).
fn propagate(layout: &Layout, sets: &[&[[f64; CHANNELS]]], attenuation: &Attenuation, thickness: f64) -> Vec<Vec<[[f32; KERNELS]; CHANNELS]>> {
    let [nx, ny, nz] = layout.n;
    let p = [2 * nx, 2 * ny, 2 * nz];
    let (row, plane) = (p[0], p[0] * p[1]);
    let total = plane * p[2];
    let h = layout.cell_pc;
    let mut outs = vec![vec![[[0f32; KERNELS]; CHANNELS]; layout.len()]; sets.len()];
    // Share of each layer of cells inside the dust slab.
    let slab: Vec<f32> = (0..nz)
        .map(|k| {
            let low = layout.origin[2] + k as f64 * h;
            (((low + h).min(thickness) - low.max(-thickness)).max(0.) / h) as f32
        })
        .collect();
    for pair in [[0, 1], [2, 3], [4, 5]] {
        let xs: Vec<Vec<Complex>> =
            sets.iter().map(|emissivity| transform_padded(layout.n, |i| pair.map(|b| emissivity[i][b] as f32))).collect();
        // Each kernel is even or odd along each axis, exactly so where it is not averaged over a
        // cell: one octant of displacements holds them all.
        let kappa = pair.map(|b| [attenuation.direct[b], attenuation.heating[b]]);
        let mut octant = vec![[[0f32; 2]; KERNELS]; layout.len()];
        parallel(&mut octant, |i, k| {
            let d = [i % nx, i / nx % ny, i / nx / ny];
            if d.iter().any(|&c| c > AVERAGED_REACH) {
                *k = kernels(d.map(|c| c as f64 * h), h, kappa, thickness);
            }
        });
        let signed = |c: usize, n: usize| if c < n { c as i64 } else { c as i64 - 2 * n as i64 };
        let side = 2 * AVERAGED_REACH + 1;
        let mut averaged = vec![[[0f32; 2]; KERNELS]; side * side * side];
        parallel(&mut averaged, |i, k| {
            let d = [i % side, i / side % side, i / side / side].map(|c| (c as i64 - AVERAGED_REACH as i64) as f64 * h);
            *k = kernels(d, h, kappa, thickness);
        });
        for t in 0..KERNELS {
            let mut transform = vec![[0f32; 2]; total];
            let mut rows: Vec<&mut [Complex]> = transform.chunks_mut(row).collect();
            parallel(&mut rows, |r, line| {
                let (iy, iz) = (r % p[1], r / p[1]);
                if iy == ny || iz == nz {
                    return;
                }
                let (dy, dz) = (signed(iy, ny), signed(iz, nz));
                let base = (dz.unsigned_abs() as usize * ny + dy.unsigned_abs() as usize) * nx;
                for (ix, v) in line.iter_mut().enumerate().filter(|&(ix, _)| ix != nx) {
                    let d = [signed(ix, nx), dy, dz];
                    if d.iter().all(|c| c.unsigned_abs() as usize <= AVERAGED_REACH) {
                        let c = d.map(|c| (c + AVERAGED_REACH as i64) as usize);
                        *v = averaged[(c[2] * side + c[1]) * side + c[0]][t];
                        continue;
                    }
                    let k = octant[base + d[0].unsigned_abs() as usize][t];
                    // The flux kernels 1–3 are odd along their own axis, and P₃ along z.
                    let odd = match t {
                        1..=3 => Some(t - 1),
                        5 => Some(2),
                        _ => None,
                    };
                    *v = if odd.is_some_and(|axis| d[axis] < 0) { k.map(|v| -v) } else { k };
                }
            });
            fft3(&mut transform, p, false, Extent::Whole);
            for (x, out) in xs.iter().zip(outs.iter_mut()) {
                let mut z = multiply_packed(x, &transform, p);
                fft3(&mut z, p, true, Extent::PaddedOutput);
                parallel(out, |i, o| {
                    let v = z[padded(layout.n, i)];
                    o[pair[0]][t] = v[0];
                    o[pair[1]][t] = v[1];
                });
                if t == HEATING {
                    add_scattering_orders(out, &transform, z, pair, layout.n, |i, b| f64::from(slab[i / nx / ny]) * attenuation.scattered[b]);
                }
            }
        }
    }
    outs
}

fn field(layout: Layout, convolved: &[[[f32; KERNELS]; CHANNELS]], scale: f64) -> Field {
    let u = convolved.iter().map(|c| std::array::from_fn(|b| (f64::from(c[b][0]).max(0.) * ENERGY_DENSITY * scale) as f32)).collect();
    let heat = convolved.iter().map(|c| std::array::from_fn(|b| (f64::from(c[b][HEATING]).max(0.) * ENERGY_DENSITY * scale) as f32)).collect();
    let moments = convolved
        .iter()
        .map(|c| {
            std::array::from_fn(|b| {
                let s = f64::from(c[b][0]);
                std::array::from_fn(|k| if s > 0. { (f64::from(c[b][k + 1]) / s * 127.).round().clamp(-127., 127.) as i8 } else { 0 })
            })
        })
        .collect();
    Field { layout, u, heat, moments }
}

/// Light per M☉ of primaries (L☉ per band) from stars below [`EXPLICIT_MASS`], for a population
/// of age (k + 0.5) Myr, k = 0..30: stratified IMF draws at solar iron, evolved on the stellar grid.
fn light_per_mass(age_gyr: f64) -> [f64; CHANNELS] {
    static TABLE_BY_AGE: LazyLock<Vec<[f64; CHANNELS]>> = LazyLock::new(|| {
        let draws = 8192;
        let mut rows = vec![[0.; CHANNELS]; 30];
        parallel(&mut rows, |k, row| {
            let age = (k as f64 + 0.5) * 1e-3;
            let mut mass = 0.;
            for i in 0..draws {
                let m = model::initial_mass((i as f64 + 0.5) / draws as f64);
                mass += m;
                if !(0.8..EXPLICIT_MASS).contains(&m) {
                    continue;
                }
                let birth = gx_galaxy::Birth::single(m, age, 0.);
                if let Some((_, l, t)) = photometry::absolute_magnitudes(&birth) {
                    let b = band_light(l, t);
                    for q in 0..CHANNELS {
                        row[q] += b[q];
                    }
                }
            }
            *row = row.map(|v| v / mass);
        });
        rows
    });
    let k = ((age_gyr * 1e3) as usize).min(29);
    TABLE_BY_AGE[k]
}

/// Every young group within reach, with its members' light per band.
fn young_groups(seed: u64) -> Vec<(YoungGroup, [f64; CHANNELS])> {
    let tiles = (GROUP_REACH_PC / GROUP_TILE_PC).ceil() as i64;
    // The groups' order fixes the order their light is summed in.
    let mut rows: Vec<i64> = (-tiles..tiles).collect();
    rows.sort_by_key(|&r| (r.rem_euclid(32), r));
    let mut per_row: Vec<Vec<(YoungGroup, [f64; CHANNELS])>> = vec![Vec::new(); rows.len()];
    parallel(&mut per_row, |r, out| {
        let tx = rows[r];
        for ty in -tiles..tiles {
            let (x, y) = ((tx as f64 + 0.5) * GROUP_TILE_PC, (ty as f64 + 0.5) * GROUP_TILE_PC);
            if x.hypot(y) > GROUP_REACH_PC {
                continue;
            }
            for g in groups_in_tile(seed, [tx, ty]) {
                let mut light = light_per_mass(g.age_gyr).map(|v| v * g.target_mass);
                for b in member_births(&g, EXPLICIT_MASS) {
                    if let Some((_, l, t)) = photometry::absolute_magnitudes(&b) {
                        let s = band_light(l, t);
                        for k in 0..CHANNELS {
                            light[k] += s[k];
                        }
                    }
                }
                if light.iter().any(|&v| v > 0.) {
                    out.push((g, light));
                }
            }
        }
    });
    per_row.into_iter().flatten().collect()
}

fn add_to(sum: &mut [f64; LINES], more: &[f64; LINES]) {
    for (a, b) in sum.iter_mut().zip(more) {
        *a += b;
    }
}

/// Add the diffuse warm ionised layer to the Hα emissivity (L☉ pc⁻³) of the cells `within` picks by
/// centre, and its luminosity in every line (erg s⁻¹) to `total`. Each cell takes the mean along the
/// vertical through its centre.
fn add_layer(diffuse: &Diffuse, layout: &Layout, emissivity: &mut [[f64; CHANNELS]], within: impl Fn(Vec3) -> bool + Sync, total: &mut [f64; LINES]) {
    let half = 0.5 * layout.cell_pc;
    let mut cells = vec![[0f32; LINES]; layout.len()];
    parallel(&mut cells, |i, out| {
        let c = layout.centre(i);
        if within(c) {
            let (a, b) = ([c[0], c[1], c[2] - half], [c[0], c[1], c[2] + half]);
            // W m⁻² sr⁻¹ along the cell to erg s⁻¹ pc⁻³.
            let scale = 4. * std::f64::consts::PI * 1e3 * PC_CM * PC_CM / layout.cell_pc;
            *out = diffuse.segment(&diffuse.medium.column(a, b), a, b).map(|v| (v * scale) as f32);
        }
    });
    for (e, l) in emissivity.iter_mut().zip(&cells) {
        let l = l.map(f64::from);
        e[H_ALPHA] += l[Line::HAlpha.index()] / L_SUN;
        add_to(total, &l.map(|v| v * layout.cell_pc.powi(3)));
    }
}

const STARLIGHT_CACHE_MAGIC: [u8; 8] = *b"GXSL0001";

static CACHE_DIR: Mutex<Option<PathBuf>> = Mutex::new(None);

impl Starlight {
    /// Set an optional directory where [`Starlight::of`] reads and writes per-seed binary caches
    /// (`starlight_seed<seed>.gxsl`). Passing `None` disables disk caching.
    pub fn set_cache_dir(dir: Option<PathBuf>) {
        *CACHE_DIR.lock().expect("starlight cache dir lock") = dir;
    }

    /// The starlight grid of a galaxy seed, loaded from disk cache if configured and present,
    /// otherwise built on first use (seconds). The last few seeds used stay in memory.
    pub fn of(seed: u64) -> Arc<Starlight> {
        static CACHE: PerSeed<OnceLock<Arc<Starlight>>> = PerSeed::new(SEEDS_KEPT);
        // One build per seed, even when several threads ask at once.
        CACHE
            .get(seed, OnceLock::new)
            .get_or_init(|| {
                let cache_path = CACHE_DIR
                    .lock()
                    .expect("starlight cache dir lock")
                    .as_ref()
                    .map(|dir| dir.join(format!("starlight_seed{seed}.gxsl")));
                if let Some(ref path) = cache_path {
                    if let Ok(loaded) = Starlight::load_cache(path, seed) {
                        return Arc::new(loaded);
                    }
                }
                let built = Starlight::build(seed);
                if let Some(ref path) = cache_path {
                    let _ = built.save_cache(path, seed);
                }
                Arc::new(built)
            })
            .clone()
    }

    fn save_cache(&self, path: &Path, seed: u64) -> Result<(), String> {
        if let Some(parent) = path.parent() {
            fs::create_dir_all(parent).map_err(|e| e.to_string())?;
        }
        let tmp = path.with_extension("gxsl.tmp");
        {
            let file = File::create(&tmp).map_err(|e| e.to_string())?;
            let mut w = BufWriter::new(file);
            w.write_all(&STARLIGHT_CACHE_MAGIC).map_err(|e| e.to_string())?;
            w.write_all(&seed.to_le_bytes()).map_err(|e| e.to_string())?;
            write_field(&mut w, &self.fine)?;
            write_field(&mut w, &self.coarse_outside)?;
            write_field(&mut w, &self.coarse_all)?;
            w.write_all(&self.raw_solar.to_le_bytes()).map_err(|e| e.to_string())?;
            for &v in &self.line_luminosity {
                w.write_all(&v.to_le_bytes()).map_err(|e| e.to_string())?;
            }
            w.write_all(&(self.sources.len() as u64).to_le_bytes()).map_err(|e| e.to_string())?;
            for s in &self.sources {
                for &v in &s.centre_pc {
                    w.write_all(&v.to_le_bytes()).map_err(|e| e.to_string())?;
                }
                for &v in &s.luminosity_lsun {
                    w.write_all(&v.to_le_bytes()).map_err(|e| e.to_string())?;
                }
                w.write_all(&s.h_alpha_lsun.to_le_bytes()).map_err(|e| e.to_string())?;
                w.write_all(&s.heating_radius_pc.to_le_bytes()).map_err(|e| e.to_string())?;
                for &v in &s.warm_w_sr {
                    w.write_all(&v.to_le_bytes()).map_err(|e| e.to_string())?;
                }
                w.write_all(&s.warm_radius_pc.to_le_bytes()).map_err(|e| e.to_string())?;
                w.write_all(&s.av_per_pc.to_le_bytes()).map_err(|e| e.to_string())?;
            }
            w.write_all(&(self.shielding.len() as u64).to_le_bytes()).map_err(|e| e.to_string())?;
            for (&k, &v) in &self.shielding {
                w.write_all(&(k as u64).to_le_bytes()).map_err(|e| e.to_string())?;
                w.write_all(&v.to_le_bytes()).map_err(|e| e.to_string())?;
            }
            w.write_all(&(self.cloud_shielding.len() as u64).to_le_bytes()).map_err(|e| e.to_string())?;
            for &v in &self.cloud_shielding {
                w.write_all(&v.to_le_bytes()).map_err(|e| e.to_string())?;
            }
            w.flush().map_err(|e| e.to_string())?;
        }
        fs::rename(&tmp, path).map_err(|e| e.to_string())?;
        Ok(())
    }

    fn load_cache(path: &Path, expected_seed: u64) -> Result<Starlight, String> {
        let file = File::open(path).map_err(|e| e.to_string())?;
        let mut r = BufReader::new(file);
        let mut magic = [0u8; 8];
        r.read_exact(&mut magic).map_err(|e| e.to_string())?;
        if magic != STARLIGHT_CACHE_MAGIC {
            return Err("bad starlight cache magic".into());
        }
        let seed = read_u64(&mut r)?;
        if seed != expected_seed {
            return Err("starlight cache seed mismatch".into());
        }
        let fine = read_field(&mut r)?;
        let coarse_outside = read_field(&mut r)?;
        let coarse_all = read_field(&mut r)?;
        let raw_solar = read_f64(&mut r)?;
        let mut line_luminosity = [0.0; LINES];
        for v in &mut line_luminosity {
            *v = read_f64(&mut r)?;
        }
        let source_count = read_u64(&mut r)? as usize;
        let mut sources = Vec::with_capacity(source_count);
        for _ in 0..source_count {
            let centre_pc = [read_f64(&mut r)?, read_f64(&mut r)?, read_f64(&mut r)?];
            let mut luminosity_lsun = [0.0; BANDS];
            for v in &mut luminosity_lsun {
                *v = read_f64(&mut r)?;
            }
            let h_alpha_lsun = read_f64(&mut r)?;
            let heating_radius_pc = read_f64(&mut r)?;
            let mut warm_w_sr = [0.0; 10];
            for v in &mut warm_w_sr {
                *v = read_f64(&mut r)?;
            }
            let warm_radius_pc = read_f64(&mut r)?;
            let av_per_pc = read_f64(&mut r)?;
            sources.push(YoungSource {
                centre_pc,
                luminosity_lsun,
                h_alpha_lsun,
                heating_radius_pc,
                warm_w_sr,
                warm_radius_pc,
                av_per_pc,
            });
        }
        let mut hash: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
        for (i, s) in sources.iter().enumerate() {
            hash.entry(s.centre_pc.map(|v| (v / HASH_PC).floor() as i64)).or_default().push(i);
        }
        let shield_count = read_u64(&mut r)? as usize;
        let mut shielding = HashMap::with_capacity(shield_count);
        for _ in 0..shield_count {
            let k = read_u64(&mut r)? as usize;
            let v = read_f32(&mut r)?;
            shielding.insert(k, v);
        }
        let cloud_count = read_u64(&mut r)? as usize;
        let mut cloud_shielding = Vec::with_capacity(cloud_count);
        for _ in 0..cloud_count {
            cloud_shielding.push(read_f64(&mut r)?);
        }
        Ok(Starlight {
            fine,
            coarse_outside,
            coarse_all,
            raw_solar,
            line_luminosity,
            sources,
            hash,
            shielding,
            cloud_shielding,
        })
    }

    fn build(seed: u64) -> Starlight {
        let medium = Medium::shared(seed);
        // The medium builds its remnants when first asked for them.
        medium.remnants().count();
        let light = function_light();
        let fine = fine_layout();
        let coarse = coarse_layout();
        let mut fine_emissivity = cell_emissivities(&fine, 1, 3, &light, |_| true);
        let mut coarse_outside = cell_emissivities(&coarse, 2, 3, &light, |c| !fine.contains(c));
        let mut groups = young_groups(seed);
        let (fine_volume, coarse_volume) = (FINE_PC.powi(3), COARSE_PC.powi(3));
        // The Hα channel: the diffuse layer's in every cell, then each H II region's at its group.
        let mut line_luminosity = [0.; LINES];
        let diffuse = Diffuse::new(&medium);
        add_layer(&diffuse, &fine, &mut fine_emissivity, |_| true, &mut line_luminosity);
        add_layer(&diffuse, &coarse, &mut coarse_outside, |c| !fine.contains(c), &mut line_luminosity);
        let regions = region_luminosities(&medium);
        for (_, l) in &regions {
            add_to(&mut line_luminosity, l);
        }
        let regions: HashMap<_, _> = regions.into_iter().collect();
        for (g, l) in &mut groups {
            l[H_ALPHA] = regions.get(&g.id).map_or(0., |r| r[Line::HAlpha.index()] / L_SUN);
        }
        for (g, l) in &groups {
            if let Some(i) = fine.cell(g.center_pc) {
                for b in 0..CHANNELS {
                    fine_emissivity[i][b] += l[b] / fine_volume;
                }
            } else if let Some(i) = coarse.cell(g.center_pc) {
                for b in 0..CHANNELS {
                    coarse_outside[i][b] += l[b] / coarse_volume;
                }
            }
        }
        // The coarse grid of every source: the fine box summed into it, plus the outside.
        let mut coarse_all = coarse_outside.clone();
        for (i, e) in fine_emissivity.iter().enumerate() {
            if let Some(j) = coarse.cell(fine.centre(i)) {
                for b in 0..CHANNELS {
                    coarse_all[j][b] += e[b] * fine_volume / coarse_volume;
                }
            }
        }
        let (kappa, thickness) = attenuation(&medium);
        let fine_field = propagate(&fine, &[&fine_emissivity], &kappa, thickness).pop().unwrap();
        drop(fine_emissivity);
        let mut coarse_fields = propagate(&coarse, &[&coarse_outside, &coarse_all], &kappa, thickness);
        let (all_field, outside_field) = (coarse_fields.pop().unwrap(), coarse_fields.pop().unwrap());
        let mut s = Starlight {
            fine: field(fine, &fine_field, 1.),
            coarse_outside: field(coarse_layout(), &outside_field, 1.),
            coarse_all: field(coarse_layout(), &all_field, 1.),
            raw_solar: 1.,
            line_luminosity,
            sources: Vec::new(),
            hash: HashMap::new(),
            shielding: HashMap::new(),
            cloud_shielding: Vec::new(),
        };
        let raw = heating(&s.diffuse_energy_density(SUN));
        for f in [&mut s.fine, &mut s.coarse_outside, &mut s.coarse_all] {
            for v in f.u.iter_mut().flatten().chain(f.heat.iter_mut().flatten()) {
                *v = (f64::from(*v) / raw) as f32;
            }
        }
        s.raw_solar = raw;
        s.add_young_sources(&medium, &groups);
        s.add_cloud_shielding(&medium);
        s
    }

    fn add_young_sources(&mut self, medium: &Medium, groups: &[(YoungGroup, [f64; CHANNELS])]) {
        let h_mmp = TABLE.mmp_heating();
        let r_c = cell_radius_pc();
        let mut sources: Vec<YoungSource> = groups
            .iter()
            .map(|(g, l)| {
                let a = (0..BANDS).map(|b| l[b] * L_SUN * TABLE.diffuse.absorption[b]).sum::<f64>() / (4. * std::f64::consts::PI * h_mmp);
                YoungSource { centre_pc: g.center_pc, luminosity_lsun: std::array::from_fn(|b| l[b]), h_alpha_lsun: l[H_ALPHA], heating_radius_pc: a.sqrt() / PC_CM, warm_w_sr: [0.; 10], warm_radius_pc: 0., av_per_pc: 0. }
            })
            .collect();
        let this = &*self;
        parallel(&mut sources, |_, s| {
            let c = s.centre_pc;
            // Dust around the group, as hydrogen at the local dust-to-gas ratio, from three chords.
            let (mut dust, mut av) = (0., 0.);
            for column in chords(medium, c, r_c) {
                dust += column.dust.total();
                av += column.extinction(gx_galaxy::extinction::Band::LandoltV);
            }
            s.av_per_pc = av / 3. / (2. * r_c);
            let n_h = dust / 3. / (2. * r_c * PC_CM) / (TABLE.diffuse.dust_mass_per_hydrogen_mass * H_MASS);
            let background = heating(&this.diffuse_energy_density(c));
            let total: f64 = s.luminosity_lsun.iter().sum();
            let kappa_heat = (0..BANDS).map(|b| s.luminosity_lsun[b] * TABLE.diffuse.absorption[b]).sum::<f64>() / total.max(1e-300);
            let a = (s.heating_radius_pc * PC_CM).powi(2);
            let (inner, outer) = (0.3f64, r_c);
            let steps = 16;
            let mut weighted_r = 0.;
            let mut sum_power = 0.;
            for j in 0..steps {
                let r_pc = inner * (outer / inner).powf((j as f64 + 0.5) / steps as f64);
                let dlnr = (outer / inner).ln() / steps as f64;
                let r = r_pc * PC_CM;
                let excess = a * (1. / (r * r) - 1. / (outer * outer * PC_CM * PC_CM)) * (-n_h * kappa_heat * r).exp();
                if excess <= 0. {
                    continue;
                }
                let volume = 4. * std::f64::consts::PI * r * r * r * dlnr * n_h;
                for band in InfraredBand::ALL {
                    let e = (emission_per_hydrogen(band, background + excess, DustState::Diffuse) - emission_per_hydrogen(band, background, DustState::Diffuse)) * volume;
                    s.warm_w_sr[band.index()] += e;
                    if band == InfraredBand::Far70 {
                        weighted_r += e * r_pc;
                        sum_power += e;
                    }
                }
            }
            s.warm_radius_pc = if sum_power > 0. { weighted_r / sum_power } else { 0. };
        });
        for (i, s) in sources.iter().enumerate() {
            self.hash.entry(s.centre_pc.map(|v| (v / HASH_PC).floor() as i64)).or_default().push(i);
        }
        self.sources = sources;
    }

    fn add_cloud_shielding(&mut self, medium: &Medium) {
        // Optical depth per magnitude of A_V in each band.
        let tau_per_av: [f64; BANDS] = std::array::from_fn(|b| {
            let l = CENTRES_UM[b];
            relative_extinction(l, R_V) / 1.085_736
        });
        let mut by_cell: HashMap<usize, (f64, f64)> = HashMap::new();
        for cloud in medium.molecular_clouds() {
            let c = cloud.centre_pc;
            let column = 3. * cloud.mass_solar * 1.989e33 / H_MASS / (4. * std::f64::consts::PI * (cloud.radius_pc * PC_CM).powi(2));
            let av = R_V * column / cloud_hydrogen_per_reddening(c[0], c[1]);
            let u = self.diffuse_energy_density(c);
            let mut heat = 0.;
            let mut shielded = 0.;
            for b in 0..BANDS {
                let w = u[b] * TABLE.diffuse.absorption[b];
                heat += w;
                shielded += w * shielded_heating(av * tau_per_av[b], b);
            }
            let factor = if heat > 0. { shielded / heat } else { 1. };
            self.cloud_shielding.push(factor);
            if let Some(i) = self.fine.layout.cell(c) {
                let e = by_cell.entry(i).or_insert((0., 0.));
                e.0 += cloud.mass_solar * factor;
                e.1 += cloud.mass_solar;
            }
        }
        self.shielding = by_cell.into_iter().map(|(i, (a, m))| (i, (a / m) as f32)).collect();
    }

    /// Energy density per starlight band (erg cm⁻³) of the diffuse field, direct plus scattered
    /// light, without point heating.
    pub fn diffuse_energy_density(&self, p: Vec3) -> [f64; BANDS] {
        let u = self.total(p);
        std::array::from_fn(|k| u[k])
    }

    /// Direct plus scattered light in every channel.
    fn total(&self, p: Vec3) -> [f64; CHANNELS] {
        if self.fine.layout.contains(p) {
            let (a, b) = (self.fine.heat_at(p), self.coarse_outside.heat_at(p));
            std::array::from_fn(|k| a[k] + b[k])
        } else {
            let (clamped, dimming) = self.beyond(p);
            self.coarse_all.heat_at(clamped).map(|v| v * dimming)
        }
    }

    /// A point beyond the fine grid clamped onto the coarse one, and the inverse-square dimming
    /// from there: beyond the coarse grid the galaxy is far enough to dim as the inverse square.
    fn beyond(&self, p: Vec3) -> (Vec3, f64) {
        let l = &self.coarse_all.layout;
        let clamped = std::array::from_fn(|k| p[k].clamp(l.origin[k], l.origin[k] + l.n[k] as f64 * l.cell_pc - 1e-6));
        let square = |v: Vec3| v.iter().map(|x| x * x).sum::<f64>();
        (clamped, square(clamped) / square(p))
    }

    fn diffuse(&self, p: Vec3) -> ([f64; CHANNELS], Moments) {
        if self.fine.layout.contains(p) {
            let (a, fa) = self.fine.at(p);
            let (b, fb) = self.coarse_outside.at(p);
            (std::array::from_fn(|k| a[k] + b[k]), std::array::from_fn(|k| std::array::from_fn(|q| fa[k][q] + fb[k][q])))
        } else {
            let (clamped, dimming) = self.beyond(p);
            let (u, f) = self.coarse_all.at(clamped);
            (u.map(|v| v * dimming), f.map(|b| b.map(|v| v * dimming)))
        }
    }

    /// The model's own direct diffuse starlight at a point, before normalisation: energy density
    /// per band (erg cm⁻³) and its directional moments (same units).
    pub(crate) fn raw_field(&self, p: Vec3) -> ([f64; CHANNELS], Moments) {
        let (u, f) = self.diffuse(p);
        (u.map(|v| v * self.raw_solar), f.map(|v| v.map(|x| x * self.raw_solar)))
    }

    /// The galaxy's luminosity in each nebular line (erg s⁻¹).
    pub(crate) fn line_luminosity(&self) -> &[f64; LINES] {
        &self.line_luminosity
    }

    /// Direct plus scattered light over the direct light alone in each channel at a point.
    pub(crate) fn scattering_boost(&self, p: Vec3) -> [f64; CHANNELS] {
        let (total, (direct, _)) = (self.total(p), self.diffuse(p));
        std::array::from_fn(|k| if direct[k] > 0. { (total[k] / direct[k]).max(1.) } else { 1. })
    }

    /// The model's own starlight heating at the Sun relative to MMP83's, before normalisation.
    pub fn raw_solar_intensity(&self) -> f64 {
        self.raw_solar
    }

    /// Starlight intensity U at a point (the dust heating rate relative to MMP83's field): the
    /// grid plus the point heating of nearby young groups. Self-shielding inside clouds is not
    /// included; see [`Starlight::molecular_shielding`].
    pub fn intensity(&self, p: Vec3) -> f64 {
        heating(&self.diffuse_energy_density(p)) + self.point_heating(p)
    }

    /// The diffuse grid's U at a point, without point heating.
    pub fn diffuse_intensity(&self, p: Vec3) -> f64 {
        heating(&self.diffuse_energy_density(p))
    }

    fn point_heating(&self, p: Vec3) -> f64 {
        let r_c = cell_radius_pc();
        let cell = p.map(|v| (v / HASH_PC).floor() as i64);
        let mut u = 0.;
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(list) = self.hash.get(&[cell[0] + dx, cell[1] + dy, cell[2] + dz]) {
                        for &i in list {
                            let s = &self.sources[i];
                            let r2 = (0..3).map(|k| (p[k] - s.centre_pc[k]).powi(2)).sum::<f64>().max(1e-4);
                            let a = s.heating_radius_pc * s.heating_radius_pc;
                            u += (a / r2 - a / (r_c * r_c)).max(0.);
                        }
                    }
                }
            }
        }
        u
    }

    /// Anisotropy F/(cu) of the diffuse starlight in a band (0–4, shortest first): the dipole of
    /// the radiation, pointing where the net flux goes.
    pub fn anisotropy(&self, p: Vec3, band: usize) -> [f64; 3] {
        let (u, f) = self.diffuse(p);
        if u[band] > 0. { std::array::from_fn(|k| f[band][k] / u[band]) } else { [0.; 3] }
    }

    /// Factor on U for molecular gas at a point: the mass-weighted volume-mean heating inside the
    /// clouds centred in its 125 pc cell (1 where none is).
    pub fn molecular_shielding(&self, p: Vec3) -> f64 {
        self.fine.layout.cell(p).and_then(|i| self.shielding.get(&i)).map_or(1., |&v| f64::from(v))
    }

    /// Each molecular cloud's heating factor, in the order of `Medium::molecular_clouds`.
    pub fn cloud_shielding(&self) -> &[f64] {
        &self.cloud_shielding
    }

    /// Every young group as a light source.
    pub fn young_sources(&self) -> &[YoungSource] {
        &self.sources
    }
}

/// Mean heating of the dust in a uniform sphere lit isotropically from outside, relative to
/// unshielded dust, for a centre-to-surface extinction depth `tau` in a channel. Light reaches the
/// dust as [`mean_escape`] of the [`transport`] depth, e; what it scatters is absorbed or scattered
/// again unless it escapes, with that same probability, so all orders together give
/// e/(1 − ω′(1 − e)) (Lucy et al. 1991's escape-probability sum, as Városi & Dwek 1999, ApJ 523, 265,
/// use it). A Monte Carlo sphere agrees to 6% at A_V ≤ 5.
fn shielded_heating(tau: f64, channel: usize) -> f64 {
    let (removed, again) = transport(channel);
    let e = mean_escape(tau * removed);
    e / (1. - again * (1. - e))
}

/// Volume-mean e^{−τ ℓ/R} inside a uniform sphere lit isotropically from outside, τ the
/// centre-to-surface optical depth.
fn mean_escape(tau: f64) -> f64 {
    if tau <= 0. {
        return 1.;
    }
    let gl = gx_core::quadrature::GAUSS_LEGENDRE_8;
    let mut sum = 0.;
    for (xr, wr) in gl {
        // Volume-uniform radius: r = u^{1/3}, u in (0, 1).
        let r = (0.5 * (xr + 1.)).cbrt();
        for (mu, wm) in gl {
            let l = -r * mu + (1. - r * r * (1. - mu * mu)).max(0.).sqrt();
            sum += 0.25 * wr * wm * (-tau * l).exp();
        }
    }
    sum
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clouds_heat_as_a_monte_carlo_sphere_does() {
        // 3×10⁵ photon packets from an isotropic field into a uniform sphere with Henyey–Greenstein
        // scattering: (channel, V extinction depth centre to surface, heating relative to unshielded dust).
        for (b, depth_v, monte_carlo) in [(0, 0.5, 0.583), (2, 0.5, 0.863), (2, 2., 0.564), (3, 2., 0.743), (4, 5., 0.709)] {
            // The packets' own optics: κ/κ_V, ω and g to three figures.
            let tau = depth_v * [2.7, 2., 1.2, 0.56, 0.19][b];
            let heating = shielded_heating(tau, b);
            assert!((heating / monte_carlo - 1.).abs() < 0.03, "channel {b} at τ_V {depth_v}: {heating} against {monte_carlo}");
        }
        assert_eq!(shielded_heating(0., 2), 1.);
    }

    #[test]
    fn scattering_orders_match_a_monte_carlo_slab() {
        // Light made evenly within a dust slab, in B; 1.5×10⁶ photon packets with Henyey–Greenstein
        // scattering give the slab's mean field, all orders over the direct light alone.
        let layout = Layout { cell_pc: 125., n: [64, 64, 4], origin: [-4000., -4000., -250.] };
        let mut light = vec![[0.; CHANNELS]; layout.len()];
        for (i, e) in light.iter_mut().enumerate() {
            if layout.centre(i)[2].abs() < 125. {
                *e = [1.; CHANNELS];
            }
        }
        let (removed, again) = transport(2);
        for (half_depth, monte_carlo) in [(0.25, 1.429), (0.5, 1.675)] {
            let k = half_depth / 125.;
            let a = Attenuation { direct: [k; CHANNELS], heating: [k * removed; CHANNELS], scattered: [k * removed * again; CHANNELS] };
            let out = propagate(&layout, &[&light], &a, 125.).pop().unwrap();
            let c = out[layout.cell([62.5, 62.5, 62.5]).unwrap()][2];
            let ratio = f64::from(c[HEATING] / c[0]);
            assert!((ratio / monte_carlo - 1.).abs() < 0.05, "half-depth {half_depth}: {ratio} against {monte_carlo}");
        }
    }

    #[test]
    fn starlight_cache_round_trip() {
        let make_field = |cell_pc: f64| Field {
            layout: Layout { cell_pc, n: [2, 2, 1], origin: [-cell_pc, -cell_pc, 0.] },
            u: vec![[1., 2., 3., 4., 5., 6.]; 4],
            heat: vec![[1.5, 2.5, 3.5, 4.5, 5.5, 6.5]; 4],
            moments: vec![[[1, -2, 3, -4, 5, -6]; CHANNELS]; 4],
        };
        let mut shielding = HashMap::new();
        shielding.insert(2usize, 0.75f32);
        let original = Starlight {
            fine: make_field(125.),
            coarse_outside: make_field(500.),
            coarse_all: make_field(500.),
            raw_solar: 1.42,
            line_luminosity: [42.; LINES],
            sources: vec![YoungSource {
                centre_pc: [10., 20., 30.],
                luminosity_lsun: [1., 2., 3., 4., 5.],
                h_alpha_lsun: 6.,
                heating_radius_pc: 12.5,
                warm_w_sr: [7.; 10],
                warm_radius_pc: 3.5,
                av_per_pc: 0.002,
            }],
            hash: HashMap::new(),
            shielding,
            cloud_shielding: vec![0.5, 0.8],
        };
        let path = std::env::temp_dir().join("gx_starlight_cache_roundtrip_test.gxsl");
        original.save_cache(&path, 42).expect("save starlight cache");
        let loaded = Starlight::load_cache(&path, 42).expect("load starlight cache");
        let _ = fs::remove_file(&path);

        assert_eq!(loaded.raw_solar, original.raw_solar);
        assert_eq!(loaded.line_luminosity, original.line_luminosity);
        assert_eq!(loaded.fine.u, original.fine.u);
        assert_eq!(loaded.fine.heat, original.fine.heat);
        assert_eq!(loaded.fine.moments, original.fine.moments);
        assert_eq!(loaded.sources.len(), 1);
        assert_eq!(loaded.sources[0].centre_pc, original.sources[0].centre_pc);
        assert_eq!(loaded.hash.len(), 1);
        assert_eq!(loaded.shielding.get(&2), Some(&0.75f32));
        assert_eq!(loaded.cloud_shielding, original.cloud_shielding);
    }
}

fn read_u64(r: &mut impl Read) -> Result<u64, String> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b).map_err(|e| e.to_string())?;
    Ok(u64::from_le_bytes(b))
}

fn read_f64(r: &mut impl Read) -> Result<f64, String> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b).map_err(|e| e.to_string())?;
    Ok(f64::from_le_bytes(b))
}

fn read_f32(r: &mut impl Read) -> Result<f32, String> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b).map_err(|e| e.to_string())?;
    Ok(f32::from_le_bytes(b))
}

fn write_field(w: &mut impl Write, f: &Field) -> Result<(), String> {
    w.write_all(&f.layout.cell_pc.to_le_bytes()).map_err(|e| e.to_string())?;
    for &n in &f.layout.n {
        w.write_all(&(n as u64).to_le_bytes()).map_err(|e| e.to_string())?;
    }
    for &o in &f.layout.origin {
        w.write_all(&o.to_le_bytes()).map_err(|e| e.to_string())?;
    }
    w.write_all(&(f.u.len() as u64).to_le_bytes()).map_err(|e| e.to_string())?;
    for cell in &f.u {
        for &v in cell {
            w.write_all(&v.to_le_bytes()).map_err(|e| e.to_string())?;
        }
    }
    for cell in &f.heat {
        for &v in cell {
            w.write_all(&v.to_le_bytes()).map_err(|e| e.to_string())?;
        }
    }
    for cell in &f.moments {
        for band in cell {
            let bytes: [u8; MOMENTS] = band.map(|v| v as u8);
            w.write_all(&bytes).map_err(|e| e.to_string())?;
        }
    }
    Ok(())
}

fn read_field(r: &mut impl Read) -> Result<Field, String> {
    let cell_pc = read_f64(r)?;
    let n = [read_u64(r)? as usize, read_u64(r)? as usize, read_u64(r)? as usize];
    let origin = [read_f64(r)?, read_f64(r)?, read_f64(r)?];
    let len = read_u64(r)? as usize;
    let mut read_channels = |count: usize| -> Result<Vec<[f32; CHANNELS]>, String> {
        let mut raw = vec![0u8; count * CHANNELS * 4];
        r.read_exact(&mut raw).map_err(|e| e.to_string())?;
        Ok(raw
            .chunks_exact(CHANNELS * 4)
            .map(|chunk| {
                std::array::from_fn(|k| {
                    let o = k * 4;
                    f32::from_le_bytes([chunk[o], chunk[o + 1], chunk[o + 2], chunk[o + 3]])
                })
            })
            .collect())
    };
    let u = read_channels(len)?;
    let heat = read_channels(len)?;
    let mut raw_m = vec![0u8; len * CHANNELS * MOMENTS];
    r.read_exact(&mut raw_m).map_err(|e| e.to_string())?;
    let moments: Vec<[[i8; MOMENTS]; CHANNELS]> = raw_m
        .chunks_exact(CHANNELS * MOMENTS)
        .map(|chunk| {
            std::array::from_fn(|b| {
                let bo = b * MOMENTS;
                std::array::from_fn(|k| chunk[bo + k] as i8)
            })
        })
        .collect();
    Ok(Field { layout: Layout { cell_pc, n, origin }, u, heat, moments })
}
