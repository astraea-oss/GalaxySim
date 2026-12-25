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
//!   and Hipparcos). The heating field, direct plus scattered, counts only half of the scattered
//!   light as removed (forward-peaked scattering, g ≈ 0.5; Draine 2003, ApJ 598, 1017, albedos); it
//!   heats the dust and is what U measures.
//! - **Directional terms.** Three more kernels, r̂ e^{−τ}/(4πr²), give the net flux, and a fourth,
//!   P₂(ẑ·r̂) e^{−τ}/(4πr²), how much the light crowds toward the plane; each cell stores the
//!   anisotropy F/(cu), the dipole of the local radiation, and ⟨P₂(Ω_z)⟩, its vertical
//!   quadrupole (−½ for light all in the plane), per band.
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
//!   radius, the medium's N_H/E(B−V) of depleted gas), applies to its molecular gas.
use crate::dust::{DustState, InfraredBand, TABLE, emission_per_hydrogen};
use crate::fft::{Complex, fft3};
use crate::{Component, LUMINOSITY_FUNCTIONS, LuminosityFunction, WORKERS, luminosity_functions_at, outside::planck_above, parallel, photometry};
use gx_core::PerSeed;
use gx_galaxy::{
    clusters::{GROUP_TILE_PC, YoungGroup, groups_in_tile, member_births},
    extinction::{R_V, relative_extinction},
    medium::{Medium, cloud_hydrogen_per_reddening},
    model::{self, SUN},
};
use std::collections::HashMap;
use std::sync::{Arc, LazyLock, OnceLock};

type Vec3 = [f64; 3];
pub(crate) const BANDS: usize = 5;
/// The grid's channels: the five starlight bands, then the Hα line light alone (also inside the
/// fourth band), which the scattered light of the line bands needs.
pub(crate) const CHANNELS: usize = BANDS + 1;
pub(crate) const H_ALPHA: usize = BANDS;
const EV_ERG: f64 = 1.602_176_634e-12;
/// Hα energy per recombination: 0.45 Hα photons of 1.889 eV (Case B at 10⁴ K; Osterbrock &
/// Ferland 2006 Table 4.4).
const H_ALPHA_ERG_PER_RECOMBINATION: f64 = 0.45 * 1.889 * EV_ERG;
/// Central wavelengths (µm) of the channels, for extinction and albedo.
pub(crate) const CENTRES_UM: [f64; CHANNELS] = [0.15, 0.27, 0.47, 0.84, 1.65, 0.6563];
const L_SUN: f64 = 3.828e33; // erg s⁻¹
const PC_CM: f64 = 3.085_677_581e18;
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
/// (x, y, z) and the vertical quadrupole u⟨P₂(Ω_z)⟩.
pub(crate) type Moments = [[f64; 4]; CHANNELS];

/// Energy density per band (erg cm⁻³, normalised) and the directional moments over it per band
/// (the anisotropy F/(cu) and ⟨P₂(Ω_z)⟩), on one grid.
struct Field {
    layout: Layout,
    /// Direct starlight.
    u: Vec<[f32; CHANNELS]>,
    /// Direct plus scattered starlight, which heats the dust.
    heat: Vec<[f32; BANDS]>,
    moments: Vec<[[i8; 4]; CHANNELS]>,
}
impl Field {
    /// Energy density of the heating field per band.
    fn heat_at(&self, p: Vec3) -> [f64; BANDS] {
        let mut u = [0.; BANDS];
        for (i, w) in self.layout.corners(p) {
            for b in 0..BANDS {
                u[b] += w * f64::from(self.heat[i][b]);
            }
        }
        u
    }

    /// Energy density of the direct starlight and its directional moments per band.
    fn at(&self, p: Vec3) -> ([f64; CHANNELS], Moments) {
        let mut u = [0.; CHANNELS];
        let mut m = [[0.; 4]; CHANNELS];
        for (i, w) in self.layout.corners(p) {
            for b in 0..CHANNELS {
                let v = w * f64::from(self.u[i][b]);
                u[b] += v;
                for k in 0..4 {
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
    /// Hα luminosity (L☉), Case B recombination of all its ionising light.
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
    /// V-band extinction optical depth through the disc at the solar circle (diffuse dust).
    vertical_tau_v: f64,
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
/// Kernels per band: the energy density, the three flux components and the vertical quadrupole.
const KERNELS: usize = 6;
const COARSE_PC: f64 = 500.;
fn fine_layout() -> Layout {
    Layout { cell_pc: FINE_PC, n: [256, 256, 32], origin: [-16000., -16000., -2000.] }
}
fn coarse_layout() -> Layout {
    Layout { cell_pc: COARSE_PC, n: [128, 128, 32], origin: [-32000., -32000., -8000.] }
}

/// How many galaxy seeds' grids (about 110 MB each) stay in memory between uses.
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

/// A star's light (L☉) in the five starlight bands, its ionising light returned as H II lines, and
/// the Hα among them ([`H_ALPHA_ERG_PER_RECOMBINATION`]).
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
        out[H_ALPHA] = per_ev * H_ALPHA_ERG_PER_RECOMBINATION / EV_ERG;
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

/// Stellar emissivity (L☉ pc⁻³ per band) at a point, without young stars.
fn emissivity(p: Vec3, light: &[[f64; CHANNELS]]) -> [f64; CHANNELS] {
    let densities = model::densities(p, true);
    let mut out = [0.; CHANNELS];
    for (j, w) in luminosity_functions_at(p) {
        let d = w * densities[LUMINOSITY_FUNCTIONS[j].component.population()];
        if d > 0. {
            for b in 0..CHANNELS {
                out[b] += d * light[j][b];
            }
        }
    }
    out
}

/// Cell mean emissivity: Gauss–Legendre points per axis (`xy` across, `z` through).
fn cell_emissivity(layout: &Layout, i: usize, xy: usize, z: usize, light: &[[f64; CHANNELS]]) -> [f64; CHANNELS] {
    let c = layout.centre(i);
    let h = layout.cell_pc;
    let nodes = |n: usize| -> Vec<(f64, f64)> {
        match n {
            1 => vec![(0., 1.)],
            2 => vec![(-0.5 / 3f64.sqrt(), 0.5), (0.5 / 3f64.sqrt(), 0.5)],
            _ => vec![(-0.5 * 0.6f64.sqrt(), 5. / 18.), (0., 8. / 18.), (0.5 * 0.6f64.sqrt(), 5. / 18.)],
        }
    };
    let mut out = [0.; CHANNELS];
    for &(ox, wx) in &nodes(xy) {
        for &(oy, wy) in &nodes(xy) {
            for &(oz, wz) in &nodes(z) {
                let e = emissivity([c[0] + ox * h, c[1] + oy * h, c[2] + oz * h], light);
                for b in 0..CHANNELS {
                    out[b] += wx * wy * wz * e[b];
                }
            }
        }
    }
    out
}

/// A_V of a column without its molecular clouds' dust: clouds cover little of the sky, so light
/// leaks between them (their own absorption is the self-shielding below).
fn diffuse_av(c: &gx_galaxy::medium::Column) -> f64 {
    let total = c.dust.total();
    if total <= 0. {
        return 0.;
    }
    c.extinction(gx_galaxy::extinction::Band::LandoltV) * (total - c.dust[gx_galaxy::medium::Phase::Molecular]) / total
}

/// Optical depth per pc in each channel at the mid-plane: the full extinction for direct
/// starlight, and with half the scattered light still counted as present for the heating field.
struct Attenuation {
    direct: [f64; CHANNELS],
    heating: [f64; CHANNELS],
}

/// Attenuation per pc (optical depth) in each band at the mid-plane, the dust half-thickness
/// H (pc), and the V-band extinction optical depth through the whole disc, all from the medium's
/// diffuse dust at the solar circle.
fn attenuation(m: &Medium) -> (Attenuation, f64, f64) {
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
    let heating = std::array::from_fn(|b| direct[b] * (1. - 0.5 * crate::outside::albedo(CENTRES_UM[b])));
    (Attenuation { direct, heating }, thickness, vertical / count as f64 / 1.085_736)
}

/// Kernel values for a displacement (pc) from source to target, cell-averaged over the source
/// cell near the origin: [isotropic, flux x, y, z, vertical quadrupole P₂] × cell volume.
fn kernel(d: Vec3, h: f64, kappa: f64, thickness: f64) -> [f64; 5] {
    let point = |s: Vec3| -> [f64; 5] {
        let r2 = s[0] * s[0] + s[1] * s[1] + s[2] * s[2];
        let r = r2.sqrt();
        let path = if s[2].abs() * r > 0. { r.min(thickness * r / s[2].abs()) } else { r };
        let v = (-kappa * path).exp() / (4. * std::f64::consts::PI * r2);
        let mu = s[2] / r;
        [v, v * s[0] / r, v * s[1] / r, v * mu, v * 0.5 * (3. * mu * mu - 1.)]
    };
    let reach = d.iter().map(|v| (v / h).abs().round() as i64).max().unwrap();
    let n = match reach {
        0 => 24,
        1 => 6,
        2 => 4,
        _ => 1,
    };
    let mut out = [0.; 5];
    for i in 0..n {
        for j in 0..n {
            for k in 0..n {
                let o = [i, j, k].map(|v| ((v as f64 + 0.5) / n as f64 - 0.5) * h);
                let v = point([d[0] - o[0], d[1] - o[1], d[2] - o[2]]);
                for q in 0..5 {
                    out[q] += v[q];
                }
            }
        }
    }
    let scale = h * h * h / (n * n * n) as f64;
    out.map(|v| v * scale)
}

#[derive(Clone, Copy)]
struct Shared<T>(*mut T);
unsafe impl<T> Send for Shared<T> {}
unsafe impl<T> Sync for Shared<T> {}

fn cmul(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}
fn conj(a: (f64, f64)) -> (f64, f64) {
    (a.0, -a.1)
}
fn c64(v: Complex) -> (f64, f64) {
    (f64::from(v[0]), f64::from(v[1]))
}

/// Convolve each band's emissivity with its kernels, for each of several emissivities on the same
/// layout (sharing the kernels' transforms): returns per emissivity, cell and band the direct
/// light's [S, F_x, F_y, F_z, P₂] and the heating field's S (L☉ pc⁻²).
fn propagate(layout: &Layout, sets: &[&[[f64; CHANNELS]]], attenuation: &Attenuation, thickness: f64) -> Vec<Vec<[[f32; KERNELS]; CHANNELS]>> {
    let [nx, ny, nz] = layout.n;
    let p = [2 * nx, 2 * ny, 2 * nz];
    let total = p[0] * p[1] * p[2];
    let h = layout.cell_pc;
    let mut outs = vec![vec![[[0f32; KERNELS]; CHANNELS]; layout.len()]; sets.len()];
    let pad_index = |x: usize, y: usize, z: usize| (z * p[1] + y) * p[0] + x;
    let negative = |i: usize| {
        let (x, y, z) = (i % p[0], i / p[0] % p[1], i / p[0] / p[1]);
        pad_index((p[0] - x) % p[0], (p[1] - y) % p[1], (p[2] - z) % p[2])
    };
    for pair in [(0, Some(1)), (2, Some(3)), (4, Some(5))] {
        let xs: Vec<Vec<Complex>> = sets
            .iter()
            .map(|emissivity| {
                let mut x = vec![[0f32; 2]; total];
                for i in 0..layout.len() {
                    let (cx, cy, cz) = (i % nx, i / nx % ny, i / nx / ny);
                    let a = emissivity[i][pair.0];
                    let b = pair.1.map_or(0., |k| emissivity[i][k]);
                    x[pad_index(cx, cy, cz)] = [a as f32, b as f32];
                }
                fft3(&mut x, p, false);
                x
            })
            .collect();
        for t in 0..KERNELS {
            let mut y = vec![[0f32; 2]; total];
            // The last kernel is the heating field's isotropic one.
            let (kappa, q) = if t == 5 { (&attenuation.heating, 0) } else { (&attenuation.direct, t) };
            let ka = kappa[pair.0];
            let kb = pair.1.map_or(ka, |k| kappa[k]);
            parallel(&mut y, |i, v| {
                let (ix, iy, iz) = (i % p[0], i / p[0] % p[1], i / p[0] / p[1]);
                let signed = |c: usize, n: usize| if c < n { c as i64 } else { c as i64 - 2 * n as i64 };
                let (dx, dy, dz) = (signed(ix, nx), signed(iy, ny), signed(iz, nz));
                if ix == nx || iy == ny || iz == nz {
                    return;
                }
                let d = [dx as f64 * h, dy as f64 * h, dz as f64 * h];
                let a = kernel(d, h, ka, thickness)[q];
                let b = if pair.1.is_some() { kernel(d, h, kb, thickness)[q] } else { 0. };
                *v = [a as f32, b as f32];
            });
            fft3(&mut y, p, false);
            for (x, out) in xs.iter().zip(outs.iter_mut()) {
                // Combine: Z(k) = Â K̂a + i B̂ K̂b, unpacking both packed transforms by symmetry.
                let mut z = vec![[0f32; 2]; total];
                let zs = Shared(z.as_mut_ptr());
                let (xs, ys) = (x, &y);
                let chunk = total.div_ceil(WORKERS);
                std::thread::scope(|scope| {
                    for w in 0..WORKERS {
                        scope.spawn(move || {
                            let zs = zs;
                            for k in w * chunk..((w + 1) * chunk).min(total) {
                                let nk = negative(k);
                                if nk < k {
                                    continue;
                                }
                                let (xk, xn) = (c64(xs[k]), c64(xs[nk]));
                                let (kk, kn) = (c64(ys[k]), c64(ys[nk]));
                                let half = |a: (f64, f64)| (0.5 * a.0, 0.5 * a.1);
                                let a_hat = half((xk.0 + conj(xn).0, xk.1 + conj(xn).1));
                                let b_hat = { let d = (xk.0 - conj(xn).0, xk.1 - conj(xn).1); (0.5 * d.1, -0.5 * d.0) };
                                let ka_hat = half((kk.0 + conj(kn).0, kk.1 + conj(kn).1));
                                let kb_hat = { let d = (kk.0 - conj(kn).0, kk.1 - conj(kn).1); (0.5 * d.1, -0.5 * d.0) };
                                let combine = |a: (f64, f64), ka: (f64, f64), b: (f64, f64), kb: (f64, f64)| {
                                    let first = cmul(a, ka);
                                    let second = cmul(b, kb);
                                    [(first.0 - second.1) as f32, (first.1 + second.0) as f32]
                                };
                                // SAFETY: each pair (k, −k) is written only by the thread owning min(k, −k).
                                unsafe {
                                    *zs.0.add(k) = combine(a_hat, ka_hat, b_hat, kb_hat);
                                    if nk != k {
                                        *zs.0.add(nk) = combine(conj(a_hat), conj(ka_hat), conj(b_hat), conj(kb_hat));
                                    }
                                }
                            }
                        });
                    }
                });
                fft3(&mut z, p, true);
                for (i, o) in out.iter_mut().enumerate() {
                    let (cx, cy, cz) = (i % nx, i / nx % ny, i / nx / ny);
                    let v = z[pad_index(cx, cy, cz)];
                    o[pair.0][t] = v[0];
                    if let Some(k) = pair.1 {
                        o[k][t] = v[1];
                    }
                }
            }
        }
    }
    outs
}

fn field(layout: Layout, convolved: &[[[f32; KERNELS]; CHANNELS]], scale: f64) -> Field {
    let u = convolved.iter().map(|c| std::array::from_fn(|b| (f64::from(c[b][0]).max(0.) * ENERGY_DENSITY * scale) as f32)).collect();
    let heat = convolved.iter().map(|c| std::array::from_fn(|b| (f64::from(c[b][5]).max(0.) * ENERGY_DENSITY * scale) as f32)).collect();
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
                let birth = gx_galaxy::Birth {
                    cell: [0; 3],
                    population: 0,
                    index: i as i64,
                    position_pc: SUN,
                    initial_mass: m,
                    age_gyr: age,
                    feh: 0.,
                    group_id: None,
                    component: 0,
                    system_size: 1,
                    orbit: None,
                    evolution: Default::default(),
                };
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
    // Interleaved, so every worker gets inner and outer rows alike.
    let mut rows: Vec<i64> = (-tiles..tiles).collect();
    rows.sort_by_key(|&r| (r.rem_euclid(WORKERS as i64 * 4), r));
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

impl Starlight {
    /// The starlight grid of a galaxy seed, built on first use (seconds). The last few seeds used
    /// stay in memory.
    pub fn of(seed: u64) -> Arc<Starlight> {
        static CACHE: PerSeed<OnceLock<Arc<Starlight>>> = PerSeed::new(SEEDS_KEPT);
        // One build per seed, even when several threads ask at once.
        CACHE.get(seed, OnceLock::new).get_or_init(|| Arc::new(Starlight::build(seed))).clone()
    }

    fn build(seed: u64) -> Starlight {
        let medium = Medium::shared(seed);
        let light = function_light();
        let fine = fine_layout();
        let coarse = coarse_layout();
        let mut fine_emissivity = vec![[0.; CHANNELS]; fine.len()];
        parallel(&mut fine_emissivity, |i, e| *e = cell_emissivity(&fine, i, 1, 3, &light));
        let mut coarse_outside = vec![[0.; CHANNELS]; coarse.len()];
        parallel(&mut coarse_outside, |i, e| {
            if !fine.contains(coarse.centre(i)) {
                *e = cell_emissivity(&coarse, i, 2, 3, &light);
            }
        });
        let mut groups = young_groups(seed);
        // The Hα channel carries the line light the medium's H II regions make: Case B of their
        // ionising photons, shared among the groups by their own ionising output.
        let medium_h_alpha = medium.hii_regions().map(|r| r.ionising_photons_per_s).sum::<f64>() * H_ALPHA_ERG_PER_RECOMBINATION / L_SUN;
        let grid_h_alpha: f64 = groups.iter().map(|(_, l)| l[H_ALPHA]).sum();
        if grid_h_alpha > 0. {
            for (_, l) in &mut groups {
                l[H_ALPHA] *= medium_h_alpha / grid_h_alpha;
            }
        }
        let (fine_volume, coarse_volume) = (FINE_PC.powi(3), COARSE_PC.powi(3));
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
        let (kappa, thickness, vertical_tau_v) = attenuation(&medium);
        let fine_field = propagate(&fine, &[&fine_emissivity], &kappa, thickness).pop().unwrap();
        drop(fine_emissivity);
        let mut coarse_fields = propagate(&coarse, &[&coarse_outside, &coarse_all], &kappa, thickness);
        let (all_field, outside_field) = (coarse_fields.pop().unwrap(), coarse_fields.pop().unwrap());
        let mut s = Starlight {
            fine: field(fine, &fine_field, 1.),
            coarse_outside: field(coarse_layout(), &outside_field, 1.),
            coarse_all: field(coarse_layout(), &all_field, 1.),
            raw_solar: 1.,
            vertical_tau_v,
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
            for k in 0..3 {
                let (mut a, mut b) = (c, c);
                a[k] -= r_c;
                b[k] += r_c;
                let column = medium.column(a, b);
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
            relative_extinction(l, R_V) * (1. - 0.5 * crate::outside::albedo(l)) / 1.085_736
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
                shielded += w * mean_escape(av * tau_per_av[b]);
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

    /// V-band extinction optical depth through the disc at the solar circle (diffuse dust).
    pub(crate) fn vertical_tau_v(&self) -> f64 {
        self.vertical_tau_v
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
