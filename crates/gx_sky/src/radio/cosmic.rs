//! What the cosmic rays emit: synchrotron in the field, and γ rays from pion decay, bremsstrahlung
//! and inverse Compton scattering.
//!
//! The medium's **cosmic rays** are separable (`gx_galaxy::medium::cosmic_rays`): each species'
//! intensity is its local spectrum times a planar factor of (x, y) and a vertical factor of the
//! height above the **gas warp** mid-plane, and the **Fermi bubbles** add electrons with their own
//! spectrum inside their template. A direct query costs ~35 µs per lepton energy, far too slow
//! for every step of every ray, so [`Leptons`] tabulates the planar factor on a 500 pc grid, the
//! vertical factor on the Sun's column every 50 pc, and the bubbles' spectrum once, all through
//! the medium's public queries. Positrons carry the smooth lepton factor (they have no bubble
//! term); a test checks the tables against direct queries.

use crate::starlight;
use gx_galaxy::medium::{CosmicRays, Medium, lis};
use gx_galaxy::model::SUN;
use libm::{exp, log, pow, sqrt};
use std::sync::{Arc, LazyLock, Mutex};

/// Lepton kinetic energies (GeV): 24 log-spaced from 30 MeV to 3 TeV.
pub(super) const LEPTON_ENERGIES: usize = 24;
const LEPTON_LOW_GEV: f64 = 0.03;
const LEPTON_HIGH_GEV: f64 = 3000.0;
/// Planar grid spacing and half-width (pc), and the radius beyond which no cosmic rays are left
/// (the medium truncates its halo at 30 kpc with a 2 kpc logistic edge).
const GRID_PC: f64 = 500.0;
const GRID_HALF_PC: f64 = 32_000.0;
const GRID_REACH_PC: f64 = 31_500.0;
/// Vertical table: every 50 pc up to the 6 kpc diffusion halo's edge.
const VERTICAL_STEP_PC: f64 = 50.0;
const VERTICAL_TOP_PC: f64 = 6000.0;
/// Proton energies (GeV) at which the spatial factor is read; the factor is interpolated in ln E.
const PROTON_ENERGIES: [f64; 4] = [1.0, 10.0, 100.0, 1000.0];
/// A point deep inside the northern **Fermi bubble**, where its spectrum is read.
const BUBBLE_PROBE_PC: [f64; 3] = [0.0, 0.0, 4000.0];

pub(super) fn lepton_energy(j: usize) -> f64 {
    LEPTON_LOW_GEV * pow(LEPTON_HIGH_GEV / LEPTON_LOW_GEV, j as f64 / (LEPTON_ENERGIES - 1) as f64)
}

/// Trapezoid weight in ln E: ∫ f dE ≈ Σ w_j E_j f(E_j).
pub(super) fn lepton_weight(j: usize) -> f64 {
    let step = log(LEPTON_HIGH_GEV / LEPTON_LOW_GEV) / (LEPTON_ENERGIES - 1) as f64;
    if j == 0 || j == LEPTON_ENERGIES - 1 { 0.5 * step } else { step }
}

/// Tabulated lepton intensities of one galaxy seed.
pub(super) struct Leptons {
    side: usize,
    /// Smooth lepton factor J/J_LIS at height 0 over the Sun's at its height, per grid node and energy.
    planar: Vec<[f32; LEPTON_ENERGIES]>,
    /// Vertical factor V(h)/V(h_⊙) on the Sun's column, per 50 pc of |h| and energy.
    vertical: Vec<[f32; LEPTON_ENERGIES]>,
    /// Electron intensity of a full-weight Fermi bubble (m⁻² s⁻¹ sr⁻¹ GeV⁻¹).
    bubble: [f64; LEPTON_ENERGIES],
}

/// Electron and positron intensities at a point (m⁻² s⁻¹ sr⁻¹ GeV⁻¹) on [`lepton_energy`].
#[derive(Clone, Copy, Debug)]
pub(super) struct LeptonSpectrum {
    pub electrons: [f64; LEPTON_ENERGIES],
    pub positrons: [f64; LEPTON_ENERGIES],
    /// The share of the electrons that is the Fermi bubbles' own.
    pub bubble_electrons: [f64; LEPTON_ENERGIES],
}

impl LeptonSpectrum {
    pub fn total(&self, j: usize) -> f64 {
        self.electrons[j] + self.positrons[j]
    }
}

static TABLES: LazyLock<Mutex<Vec<(u64, Arc<Leptons>)>>> = LazyLock::new(|| Mutex::new(Vec::new()));

impl Leptons {
    /// The tables of a seed, built once per process (about a second on eight threads).
    pub fn get(medium: &Medium, seed: u64) -> Arc<Leptons> {
        if let Some((_, t)) = TABLES.lock().unwrap().iter().find(|(s, _)| *s == seed) {
            return t.clone();
        }
        let built = Arc::new(Leptons::build(medium));
        let mut tables = TABLES.lock().unwrap();
        if tables.len() >= 4 {
            tables.remove(0);
        }
        tables.push((seed, built.clone()));
        built
    }

    fn build(medium: &Medium) -> Leptons {
        let side = (2.0 * GRID_HALF_PC / GRID_PC) as usize + 1;
        let node = |i: usize| -GRID_HALF_PC + GRID_PC * i as f64;
        let mut planar = vec![[0f32; LEPTON_ENERGIES]; side * side];
        crate::parallel(&mut planar, |k, out| {
            let (x, y) = (node(k % side), node(k / side));
            if x.hypot(y) > GRID_REACH_PC {
                return;
            }
            let cr = medium.cosmic_rays([x, y, medium.midplane_pc(x, y)]);
            for (j, slot) in out.iter_mut().enumerate() {
                let e = lepton_energy(j);
                *slot = (cr.positron_intensity(e) / lis::positron(e)) as f32;
            }
        });
        let sun_mid = medium.midplane_pc(SUN[0], SUN[1]);
        let rows = (VERTICAL_TOP_PC / VERTICAL_STEP_PC) as usize + 1;
        let mut vertical = vec![[0f32; LEPTON_ENERGIES]; rows];
        crate::parallel(&mut vertical, |k, out| {
            let cr = medium.cosmic_rays([SUN[0], SUN[1], sun_mid + VERTICAL_STEP_PC * k as f64]);
            for (j, slot) in out.iter_mut().enumerate() {
                let e = lepton_energy(j);
                *slot = (cr.positron_intensity(e) / lis::positron(e)) as f32;
            }
        });
        let mut tables = Leptons { side, planar, vertical, bubble: [0.0; LEPTON_ENERGIES] };
        // The planar node at height 0 is relative to the Sun at its own height; the vertical rows
        // are relative to the Sun too, so divide out the vertical factor at height 0.
        let at_zero = tables.vertical[0];
        for node in &mut tables.planar {
            for (v, z) in node.iter_mut().zip(at_zero) {
                if z > 0.0 {
                    *v /= z;
                }
            }
        }
        let probe = medium.cosmic_rays(BUBBLE_PROBE_PC);
        let weight = probe.fermi_bubbles();
        assert!(weight > 0.5, "the bubble probe lies inside the Fermi bubble template");
        let smooth = tables.smooth(BUBBLE_PROBE_PC, BUBBLE_PROBE_PC[2] - medium.midplane_pc(0.0, 0.0));
        for j in 0..LEPTON_ENERGIES {
            let e = lepton_energy(j);
            tables.bubble[j] = ((probe.electron_intensity(e) - lis::electron(e) * smooth[j]) / weight).max(0.0);
        }
        tables
    }

    /// Smooth lepton factor J/J_LIS at a point `height_pc` above the gas mid-plane.
    fn smooth(&self, p: [f64; 3], height_pc: f64) -> [f64; LEPTON_ENERGIES] {
        let mut out = [0.0; LEPTON_ENERGIES];
        let h = height_pc.abs() / VERTICAL_STEP_PC;
        let row = h as usize;
        if row + 1 >= self.vertical.len() {
            return out;
        }
        let fz = h - row as f64;
        let g = |v: f64| (v + GRID_HALF_PC) / GRID_PC;
        let (gx, gy) = (g(p[0]), g(p[1]));
        if gx < 0.0 || gy < 0.0 || gx >= (self.side - 1) as f64 || gy >= (self.side - 1) as f64 {
            return out;
        }
        let (ix, iy) = (gx as usize, gy as usize);
        let (fx, fy) = (gx - ix as f64, gy - iy as f64);
        for (j, slot) in out.iter_mut().enumerate() {
            let n = |i: usize, k: usize| f64::from(self.planar[k * self.side + i][j]);
            let planar = (1.0 - fy) * ((1.0 - fx) * n(ix, iy) + fx * n(ix + 1, iy)) + fy * ((1.0 - fx) * n(ix, iy + 1) + fx * n(ix + 1, iy + 1));
            let vertical = (1.0 - fz) * f64::from(self.vertical[row][j]) + fz * f64::from(self.vertical[row + 1][j]);
            *slot = planar * vertical;
        }
        out
    }

    /// Lepton intensities at `p`, `height_pc` above the gas mid-plane, with `cr` the medium's
    /// cosmic-ray query there (for the bubble template).
    pub fn at(&self, p: [f64; 3], height_pc: f64, cr: &CosmicRays) -> LeptonSpectrum {
        let smooth = self.smooth(p, height_pc);
        let weight = cr.fermi_bubbles();
        let mut s = LeptonSpectrum { electrons: [0.0; LEPTON_ENERGIES], positrons: [0.0; LEPTON_ENERGIES], bubble_electrons: [0.0; LEPTON_ENERGIES] };
        for j in 0..LEPTON_ENERGIES {
            let e = lepton_energy(j);
            s.bubble_electrons[j] = weight * self.bubble[j];
            s.electrons[j] = lis::electron(e) * smooth[j] + s.bubble_electrons[j];
            s.positrons[j] = lis::positron(e) * smooth[j];
        }
        s
    }
}

/// Proton intensity relative to the local spectrum, J_p(x, E)/J_LIS(E), read at a few energies
/// and interpolated in ln E (the medium's proton spectra harden inward smoothly).
#[derive(Clone, Copy, Debug)]
pub(super) struct ProtonRatio([f64; PROTON_ENERGIES.len()]);

impl ProtonRatio {
    pub fn new(cr: &CosmicRays) -> ProtonRatio {
        ProtonRatio(PROTON_ENERGIES.map(|e| cr.proton_intensity(e) / lis::proton(e)))
    }

    pub fn at(&self, e_gev: f64) -> f64 {
        let x = log(e_gev.clamp(PROTON_ENERGIES[0], PROTON_ENERGIES[PROTON_ENERGIES.len() - 1]) / PROTON_ENERGIES[0]) / log(10.0);
        let i = (x as usize).min(PROTON_ENERGIES.len() - 2);
        let f = x - i as f64;
        (1.0 - f) * self.0[i] + f * self.0[i + 1]
    }
}

// ---------------------------------------------------------------------------------------------
// Synchrotron

/// Synchrotron function F(x) = x ∫_x^∞ K_{5/3}(t) dt, Aharonian, Kelner & Prosekin 2010 (PRD 82,
/// 043002) eq. D7, accurate to 0.2% (the approximation #53's index rows use).
fn synchrotron_kernel(x: f64) -> f64 {
    let (x13, x23) = (pow(x, 1.0 / 3.0), pow(x, 2.0 / 3.0));
    let x43 = x23 * x23;
    2.15 * x13 * pow(1.0 + 3.06 * x, 1.0 / 6.0) * (1.0 + 0.884 * x23 + 0.471 * x43) / (1.0 + 1.64 * x23 + 0.974 * x43) * exp(-x)
}

const C_CM_S: f64 = 2.997_924_58e10;
/// Lepton number density per unit intensity: n(E) = 4π J / c, with J in m⁻² s⁻¹ sr⁻¹ GeV⁻¹ and n
/// in cm⁻³ GeV⁻¹ (relativistic leptons).
const DENSITY_PER_INTENSITY: f64 = 4.0 * std::f64::consts::PI * 1e-4 / C_CM_S;

/// Synchrotron emissivity (erg s⁻¹ cm⁻³ Hz⁻¹ sr⁻¹) at `nu_hz` of leptons in a field whose mean square
/// across the sight line is `b_perp_sq` (µG²): (1/4π) ∫ n(E) √3 e³ B⊥ F(ν/ν_c) / (m_e c²) dE with
/// ν_c = 16.08 MHz (B⊥/µG)(E/GeV)² (Rybicki & Lightman 1979 eq. 6.18, with B⊥ the rms field across
/// the line of sight, as #53's index rows take it).
pub(super) fn synchrotron(leptons: &LeptonSpectrum, b_perp_sq: f64, nu_hz: f64) -> f64 {
    // √3 e³/(m_e c²) in erg s⁻¹ Hz⁻¹ G⁻¹.
    const POWER_PER_GAUSS: f64 = 1.732_050_8 * 4.803_204_7e-10 * 4.803_204_7e-10 * 4.803_204_7e-10 / 8.187_105_8e-7;
    let b = sqrt(b_perp_sq);
    if b == 0.0 {
        return 0.0;
    }
    let mut sum = 0.0;
    for j in 0..LEPTON_ENERGIES {
        let e = lepton_energy(j);
        let nu_c = 16.08e6 * b * e * e;
        let x = nu_hz / nu_c;
        if x > 50.0 {
            continue;
        }
        sum += lepton_weight(j) * e * DENSITY_PER_INTENSITY * leptons.total(j) * POWER_PER_GAUSS * b * 1e-6 * synchrotron_kernel(x);
    }
    sum / (4.0 * std::f64::consts::PI)
}

// ---------------------------------------------------------------------------------------------
// γ rays

/// γ-ray energies (GeV) at which emissivities are computed: 25 log-spaced from 30 MeV to 1 TeV.
pub const GAMMA_ENERGIES: usize = 25;
const GAMMA_LOW_GEV: f64 = 0.03;
const GAMMA_HIGH_GEV: f64 = 1000.0;

pub fn gamma_energy(i: usize) -> f64 {
    GAMMA_LOW_GEV * pow(GAMMA_HIGH_GEV / GAMMA_LOW_GEV, i as f64 / (GAMMA_ENERGIES - 1) as f64)
}

/// Local H I γ-ray emissivity of Casandjian 2015 (ApJ 806, 240; arXiv:1506.00047), Table 1 column
/// (a): energy band (MeV) and E² q_HI (10⁻²⁴ MeV² s⁻¹ sr⁻¹ MeV⁻¹ per H atom), 10° < |b| < 70°.
const CASANDJIAN_2015: [(f64, f64, f64); 26] = [
    (50.0, 64.0, 0.47),
    (64.0, 82.0, 0.66),
    (82.0, 105.0, 0.82),
    (105.0, 134.0, 1.09),
    (134.0, 172.0, 1.36),
    (172.0, 220.0, 1.71),
    (220.0, 281.0, 1.99),
    (281.0, 360.0, 2.22),
    (360.0, 461.0, 2.37),
    (461.0, 589.0, 2.45),
    (589.0, 754.0, 2.46),
    (754.0, 965.0, 2.39),
    (965.0, 1235.0, 2.29),
    (1235.0, 1581.0, 2.12),
    (1581.0, 2024.0, 1.97),
    (2024.0, 2590.0, 1.70),
    (2590.0, 3314.0, 1.42),
    (3314.0, 4242.0, 1.20),
    (4242.0, 5429.0, 1.02),
    (5429.0, 6947.0, 0.83),
    (6947.0, 8891.0, 0.67),
    (8891.0, 11379.0, 0.55),
    (11379.0, 14563.0, 0.45),
    (14563.0, 18638.0, 0.36),
    (18638.0, 30527.0, 0.31),
    (30527.0, 50000.0, 0.20),
];

/// Integrated local emissivity above 100 MeV that anchors the scale: (1.63 ± 0.05) × 10⁻²⁶
/// ph s⁻¹ sr⁻¹ H⁻¹ (Abdo et al. 2009, ApJ 703, 1249).
pub const LOCAL_EMISSIVITY_ABOVE_100_MEV: f64 = 1.63e-26;

/// Casandjian's shape: E² q (GeV s⁻¹ sr⁻¹ per H, unnormalised) at `e_gev`, log-log interpolated
/// between band centres and extrapolated with the end slopes.
fn casandjian_e2q(e_gev: f64) -> f64 {
    let points: Vec<(f64, f64)> = CASANDJIAN_2015.iter().map(|&(lo, hi, v)| (log(sqrt(lo * hi) * 1e-3), log(v * 1e-27))).collect();
    let x = log(e_gev);
    let i = points.partition_point(|p| p.0 <= x).clamp(1, points.len() - 1) - 1;
    let (a, b) = (points[i], points[i + 1]);
    exp(a.1 + (b.1 - a.1) * (x - a.0) / (b.0 - a.0))
}

/// ∫_{lo}^{hi} f(E) dE in ln E with `n` panels of Gauss–Legendre 8.
fn integrate_log(lo: f64, hi: f64, panels: usize, f: impl Fn(f64) -> f64) -> f64 {
    let (a, b) = (log(lo), log(hi));
    let step = (b - a) / panels as f64;
    let mut sum = 0.0;
    for k in 0..panels {
        for (u, w) in gx_core::quadrature::GAUSS_LEGENDRE_8 {
            let e = exp(a + step * (k as f64 + 0.5 + 0.5 * u));
            sum += 0.5 * step * w * e * f(e);
        }
    }
    sum
}

/// Bremsstrahlung cross-section dσ/dk (cm² GeV⁻¹) of a lepton of total energy `e_total` emitting
/// a photon of energy `k` on a neutral atom, in the strong-screening limit (Blumenthal & Gould
/// 1970, Rev. Mod. Phys. 42, 237, eq. 3.83 with Table 2's φ₁(0), φ₂(0)).
fn bremsstrahlung_cross_section(e_total: f64, k: f64, phi: (f64, f64)) -> f64 {
    const ALPHA_R0_SQ: f64 = (1.0 / 137.035_999) * 2.817_940_3e-13 * 2.817_940_3e-13;
    if k >= e_total {
        return 0.0;
    }
    let rest = 1.0 - k / e_total;
    4.0 * ALPHA_R0_SQ / k * ((1.0 + rest * rest) * phi.0 / 4.0 - 2.0 / 3.0 * rest * phi.1 / 4.0)
}
/// φ₁(0), φ₂(0) for atomic hydrogen and helium (Blumenthal & Gould 1970, Table 2), and helium's
/// abundance by number relative to hydrogen.
const PHI_HYDROGEN: (f64, f64) = (45.79, 44.46);
const PHI_HELIUM: (f64, f64) = (134.60, 131.40);
const HELIUM_PER_HYDROGEN: f64 = 0.096;
const ELECTRON_MASS_GEV: f64 = 0.000_510_998_95;

/// Bremsstrahlung per H atom and its helium, per unit lepton intensity, on the lepton grid:
/// ∫ σ(E, k_i) dE over lepton bin j × 10⁻⁴ (cm² per m²), so that the emissivity per H atom (ph s⁻¹ sr⁻¹
/// GeV⁻¹) is Σ_j B_ij J_j with J in m⁻² s⁻¹ sr⁻¹ GeV⁻¹. The cross-section is integrated over each
/// lepton bin, so the cut-off at k = E is resolved.
static BREMSSTRAHLUNG: LazyLock<[[f64; LEPTON_ENERGIES]; GAMMA_ENERGIES]> = LazyLock::new(|| {
    let mut b = [[0.0; LEPTON_ENERGIES]; GAMMA_ENERGIES];
    let half = 0.5 * log(LEPTON_HIGH_GEV / LEPTON_LOW_GEV) / (LEPTON_ENERGIES - 1) as f64;
    for (i, row) in b.iter_mut().enumerate() {
        let k = gamma_energy(i);
        for (j, v) in row.iter_mut().enumerate() {
            let e = lepton_energy(j);
            let (lo, hi) = (if j == 0 { e } else { e * exp(-half) }, if j == LEPTON_ENERGIES - 1 { e } else { e * exp(half) });
            if hi <= lo {
                continue;
            }
            // ∫ σ dE over the bin, the intensity taken as its value at the bin centre.
            let integral = integrate_log(lo, hi, 4, |e| {
                let total = e + ELECTRON_MASS_GEV;
                bremsstrahlung_cross_section(total, k, PHI_HYDROGEN) + HELIUM_PER_HYDROGEN * bremsstrahlung_cross_section(total, k, PHI_HELIUM)
            });
            *v = integral * 1e-4;
        }
    }
    b
});

/// Bremsstrahlung emissivity per H atom (ph s⁻¹ sr⁻¹ GeV⁻¹) at γ energy index `i` of leptons with
/// intensities `j` on the lepton grid.
fn bremsstrahlung_per_hydrogen(i: usize, j: impl Fn(usize) -> f64) -> f64 {
    BREMSSTRAHLUNG[i].iter().enumerate().map(|(k, b)| b * j(k)).sum()
}

/// The anchored local emissivities per H atom (ph s⁻¹ sr⁻¹ GeV⁻¹) on [`gamma_energy`]: the total
/// is Casandjian's shape scaled to the anchor; bremsstrahlung is computed from the local lepton
/// spectra; pion decay is the rest.
///
/// With Bisschoff et al.'s local electrons and positrons, bremsstrahlung alone reaches
/// Casandjian's total below ~120 MeV and is 29% of it at 1 GeV, against the ~10–15% that fits to
/// the local emissivity find. Below 120 MeV pion decay is floored at zero, so the total there
/// exceeds the anchor's shape. It is the same tension as #53's: those electrons also give a
/// steeper radio spectrum (index 3.17) than Haslam to 1.4 GHz shows (2.76). The leptons are #53's
/// and are used as they are.
struct LocalEmissivity {
    pion: [f64; GAMMA_ENERGIES],
    bremsstrahlung: [f64; GAMMA_ENERGIES],
}

static LOCAL: LazyLock<LocalEmissivity> = LazyLock::new(|| {
    let raw = integrate_log(0.1, 1000.0, 40, |e| casandjian_e2q(e) / (e * e));
    let scale = LOCAL_EMISSIVITY_ABOVE_100_MEV / raw;
    let mut out = LocalEmissivity { pion: [0.0; GAMMA_ENERGIES], bremsstrahlung: [0.0; GAMMA_ENERGIES] };
    for i in 0..GAMMA_ENERGIES {
        let k = gamma_energy(i);
        let total = scale * casandjian_e2q(k) / (k * k);
        let brems = bremsstrahlung_per_hydrogen(i, |j| lis::electron(lepton_energy(j)) + lis::positron(lepton_energy(j)));
        out.bremsstrahlung[i] = brems;
        out.pion[i] = (total - brems).max(0.0);
    }
    out
});

const BOLTZMANN_GEV_K: f64 = 8.617_333e-14;
const R0_SQ_C: f64 = 2.817_940_3e-13 * 2.817_940_3e-13 * C_CM_S;
/// (8π / (hc)³) in cm⁻³ GeV⁻³: hc = 1.239_842e-13 GeV cm.
const PHOTON_STATES: f64 = 8.0 * std::f64::consts::PI / (1.239_842e-13 * 1.239_842e-13 * 1.239_842e-13);

/// Photons scattered per second per GeV to `e1` by one electron of Lorentz factor `gamma` in an
/// isotropic undiluted blackbody of temperature `t` (Blumenthal & Gould 1970 eq. 2.48, full
/// Klein–Nishina).
fn inverse_compton_kernel(gamma: f64, e1: f64, t: f64) -> f64 {
    let kt = BOLTZMANN_GEV_K * t;
    let electron = gamma * ELECTRON_MASS_GEV;
    if e1 >= electron {
        return 0.0;
    }
    let y = e1 / electron;
    integrate_log(1e-3 * kt, 40.0 * kt, 12, |eps| {
        let big = 4.0 * eps * gamma / ELECTRON_MASS_GEV;
        let q = y / (big * (1.0 - y));
        if !(1.0 / (4.0 * gamma * gamma)..=1.0).contains(&q) {
            return 0.0;
        }
        let f = 2.0 * q * log(q) + (1.0 + 2.0 * q) * (1.0 - q) + 0.5 * (big * q) * (big * q) * (1.0 - q) / (1.0 + big * q);
        let n = PHOTON_STATES * eps * eps / (exp(eps / kt) - 1.0);
        2.0 * std::f64::consts::PI * R0_SQ_C / (gamma * gamma) * n / eps * f
    })
}

/// Components of the interstellar radiation field: the microwave background, dust emission and the
/// starlight grid's bands.
pub(super) const RADIATION: usize = 2 + starlight::BANDS;
/// Radiation constant a (eV cm⁻³ K⁻⁴).
const RADIATION_CONSTANT: f64 = 4.722e-3;
/// Dust emission's blackbody temperature: puts the photons' mean energy where a 17.6 K modified
/// blackbody with β ≈ 1.8 puts it.
const DUST_TEMPERATURE_K: f64 = 25.0;
/// λT (µm K) of a photon with a blackbody's mean energy, 2.701 kT.
const MEAN_PHOTON_UM_K: f64 = 14_387.77 / 2.701;

/// Each component's blackbody temperature (K). A starlight band's is the one whose mean photon
/// energy is that of its central wavelength, 3200 K (near infrared) to 36 000 K (far ultraviolet):
/// its photons' energy sets the scattered energy, and where Klein–Nishina suppression starts.
fn radiation_temperature(component: usize) -> f64 {
    match component {
        0 => super::CMB_TEMPERATURE_K,
        1 => DUST_TEMPERATURE_K,
        c => MEAN_PHOTON_UM_K / starlight::CENTRES_UM[c - 2],
    }
}

/// Energy density (eV cm⁻³) of the microwave background.
pub(super) fn microwave_energy_density() -> f64 {
    RADIATION_CONSTANT * pow(super::CMB_TEMPERATURE_K, 4.0)
}

/// Inverse Compton kernels per field component (at 1 eV cm⁻³), γ energy and lepton energy.
static INVERSE_COMPTON: LazyLock<Vec<[[f64; LEPTON_ENERGIES]; GAMMA_ENERGIES]>> = LazyLock::new(|| {
    (0..RADIATION)
        .map(|c| {
            let t = radiation_temperature(c);
            let dilution = 1.0 / (RADIATION_CONSTANT * pow(t, 4.0));
            let mut k = [[0.0; LEPTON_ENERGIES]; GAMMA_ENERGIES];
            for (i, row) in k.iter_mut().enumerate() {
                for (j, v) in row.iter_mut().enumerate() {
                    let gamma = 1.0 + lepton_energy(j) / ELECTRON_MASS_GEV;
                    *v = dilution * inverse_compton_kernel(gamma, gamma_energy(i), t);
                }
            }
            k
        })
        .collect()
});

/// γ-ray emissivities (ph s⁻¹ cm⁻³ sr⁻¹ GeV⁻¹) of each process on [`gamma_energy`].
#[derive(Clone, Copy, Debug, Default)]
pub struct GammaEmissivity {
    pub pion_decay: [f64; GAMMA_ENERGIES],
    pub bremsstrahlung: [f64; GAMMA_ENERGIES],
    pub inverse_compton: [f64; GAMMA_ENERGIES],
    /// The share of inverse Compton scattering by the **Fermi bubbles**' own electrons.
    pub fermi_bubbles: [f64; GAMMA_ENERGIES],
}

impl GammaEmissivity {
    pub fn total(&self, i: usize) -> f64 {
        self.pion_decay[i] + self.bremsstrahlung[i] + self.inverse_compton[i]
    }
}

/// γ-ray emissivity at a point: `hydrogen` nuclei per cm³ of every phase, the leptons there, the
/// proton ratio, and the energy density (eV cm⁻³) of each component of the radiation field.
pub(super) fn gamma(hydrogen: f64, leptons: &LeptonSpectrum, protons: &ProtonRatio, radiation: &[f64; RADIATION]) -> GammaEmissivity {
    let local = &*LOCAL;
    let kernels = &*INVERSE_COMPTON;
    let mut out = GammaEmissivity::default();
    for i in 0..GAMMA_ENERGIES {
        let k = gamma_energy(i);
        // A pion-decay photon carries about a tenth of its parent proton's energy.
        out.pion_decay[i] = hydrogen * local.pion[i] * protons.at(10.0 * k);
        if hydrogen > 0.0 {
            out.bremsstrahlung[i] = hydrogen * bremsstrahlung_per_hydrogen(i, |j| leptons.total(j));
        }
        let mut ic = 0.0;
        let mut bubble = 0.0;
        for (density, kernel) in radiation.iter().zip(kernels) {
            for j in 0..LEPTON_ENERGIES {
                let n = lepton_weight(j) * lepton_energy(j) * DENSITY_PER_INTENSITY * density * kernel[i][j];
                ic += n * leptons.total(j);
                bubble += n * leptons.bubble_electrons[j];
            }
        }
        out.inverse_compton[i] = ic / (4.0 * std::f64::consts::PI);
        out.fermi_bubbles[i] = bubble / (4.0 * std::f64::consts::PI);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lepton_tables_reproduce_the_medium_s_own_queries() {
        let medium = Medium::new(42);
        let tables = Leptons::get(&medium, 42);
        let points = [SUN, [4000.0, 3000.0, 150.0], [-9000.0, 6000.0, -900.0], [12_000.0, -4000.0, 2500.0], [500.0, 300.0, 6000.0], [-2000.0, 1000.0, -5000.0], [18_000.0, 9000.0, 400.0]];
        for p in points {
            let cr = medium.cosmic_rays(p);
            let s = tables.at(p, p[2] - medium.midplane_pc(p[0], p[1]), &cr);
            for j in (0..LEPTON_ENERGIES).step_by(3) {
                let e = lepton_energy(j);
                for (got, want) in [(s.electrons[j], cr.electron_intensity(e)), (s.positrons[j], cr.positron_intensity(e))] {
                    let tolerance = 0.03 * want + 1e-6 * lis::electron(e);
                    assert!((got - want).abs() <= tolerance, "{p:?} at {e} GeV: {got} vs {want}");
                }
            }
        }
    }

    #[test]
    fn the_anchored_local_emissivity_integrates_to_abdo_2009_above_100_mev() {
        let local = &*LOCAL;
        // Trapezoid in ln E over the tabulated energies from 100 MeV.
        let mut sum = 0.0;
        for i in 0..GAMMA_ENERGIES - 1 {
            let (a, b) = (gamma_energy(i), gamma_energy(i + 1));
            if a < 0.1 - 1e-9 {
                continue;
            }
            let f = |k: usize| (local.pion[k] + local.bremsstrahlung[k]) * gamma_energy(k);
            sum += 0.5 * (f(i) + f(i + 1)) * log(b / a);
        }
        // The grid starts at 103 MeV, a hair above the anchor's 100 MeV.
        assert!((sum / LOCAL_EMISSIVITY_ABOVE_100_MEV - 1.0).abs() < 0.06, "{sum}");
    }

    #[test]
    fn pion_decay_dominates_the_local_emissivity_from_a_few_gev() {
        // Pion decay is ≳ 85% of the local γ-ray emissivity above a few GeV (Casandjian 2015 §VII:
        // gas γ rays from cosmic-ray nuclei dominate between 200 MeV and 10 GeV).
        let local = &*LOCAL;
        for i in 0..GAMMA_ENERGIES {
            let k = gamma_energy(i);
            let share = local.pion[i] / (local.bremsstrahlung[i] + local.pion[i]);
            if k > 3.0 {
                assert!(share > 0.85, "{k} GeV: pion share {share}");
            }
        }
    }

    #[test]
    fn every_radiation_component_scatters_the_thomson_power_of_its_energy_density() {
        // A 0.1 GeV electron, γ ≈ 197, loses (4/3) σ_T c γ² U to any field below Klein–Nishina
        // energies, whatever its spectrum (4γε/m_e c² ≤ 0.013 for far-ultraviolet photons).
        let gamma = 1.0 + 0.1 / ELECTRON_MASS_GEV;
        let thomson = 4.0 / 3.0 * 6.652_458_7e-25 * C_CM_S * gamma * gamma * 1e-9;
        for c in 0..RADIATION {
            let t = radiation_temperature(c);
            let power = integrate_log(1e-16, 0.09, 200, |e1| e1 * inverse_compton_kernel(gamma, e1, t)) / (RADIATION_CONSTANT * pow(t, 4.0));
            assert!((power / thomson - 1.0).abs() < 0.03, "component {c} at {t} K: {power} vs {thomson}");
        }
        assert!((microwave_energy_density() - 0.2606).abs() < 0.002);
    }

    #[test]
    fn microwave_background_inverse_compton_matches_the_thomson_limit() {
        // A 10 GeV electron on the CMB loses (4/3) σ_T c γ² U; the kernel's energy-weighted integral
        // must agree (Klein–Nishina corrections are ~1e-3 here).
        let gamma = 1.0 + 10.0 / ELECTRON_MASS_GEV;
        let power = integrate_log(1e-9, 10.0, 60, |e1| e1 * inverse_compton_kernel(gamma, e1, 2.7255));
        let u_gev_cm3 = 0.2606e-9;
        let thomson = 4.0 / 3.0 * 6.652_458_7e-25 * C_CM_S * gamma * gamma * u_gev_cm3;
        assert!((power / thomson - 1.0).abs() < 0.03, "{power} vs {thomson}");
    }
}
