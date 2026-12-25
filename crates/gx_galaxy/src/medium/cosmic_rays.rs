//! **Cosmic rays**: analytic, separable distributions of protons, electrons and positrons, with no
//! propagation code (research/magnetic-field-cosmic-rays.md §2, decision #35).
//!
//! The intensity of species i at kinetic energy E and position x is the local interstellar
//! spectrum times a spatial factor that is exactly 1 at the Sun:
//! J_i(x, E) = J_LIS,i(E) · F_i(R, φ; E) V_i(z′; E) / [F_i V_i]_Sun, with z′ the height above the
//! **gas warp** mid-plane (the sources and the diffusion halo follow the disc).
//!
//! - **Local spectra** (`lis`): the closed-form fits of Bisschoff, Potgieter & Aslam 2019 (ApJ 878,
//!   59, eqs. 12–14; arXiv:1902.10438) to Voyager 1 beyond the heliopause and PAMELA, valid from
//!   4 MeV to 100 GeV. Above that the proton spectrum hardens as AMS-02 measures (Aguilar et al.
//!   2015, PRL 114, 171103: Δγ = 0.133 at R₀ = 336 GV, smoothness s = 0.024), the electron spectrum
//!   hardens to index 3.18 above 42.1 GeV (AMS-02, Aguilar et al. 2019, PRL 122, 101101: 3.295 below,
//!   3.180 above) and softens by 0.83 above 914 GeV (DAMPE 2017, Nature 552, 63: 3.09 → 3.92).
//!   Positrons keep Bisschoff et al.'s fit; the AMS-02 positron excess above ~25 GeV is not added.
//! - **Diffusion halo**: half-height H = 6 kpc about the mid-plane (UF23's base cosmic-ray-electron
//!   model; UF23 needs H ≥ 2.9–3.5 kpc), free escape at |z′| = H. The diffusion coefficient
//!   D = D₀ (E/10 GeV)^δ with D₀/H = 0.046 kpc Myr⁻¹ (UF23 §4.2; UF26 §3) and δ = 0.5, the rigidity
//!   dependence that UF26's footnote implies (a 3 GeV escape time H²/2D of 0.12 Gyr).
//! - **Vertical profiles**: protons, which lose no energy on these scales, follow the steady state
//!   of a thin source with free escape, the tent 1 − |z′|/H. Electrons and positrons lose energy as
//!   b(E) = b₀E² (synchrotron and inverse Compton in the Thomson limit, b₀ = 1.018×10⁻¹⁶ U GeV⁻¹ s⁻¹
//!   for U in eV cm⁻³) and follow Syrovatskii's (1959, Sov. Astron. 3, 22) exact steady-state
//!   solution for a thin source injecting E^{−2.5} (Orlando & Strong 2013's z10LMPDE injection
//!   index, Planck 2016 XLII Table C.3), with the free-escape boundaries by images:
//!   N(z, E) ∝ ∫_E^∞ Q(E_s) G(z; λ(E, E_s)) dE_s, λ² = 4∫_E^{E_s} D/b dE.
//! - **Validation against published curves**: UF26 (§3, Fig. 7) find that their DRAGON electron
//!   densities at 3 GeV "closely resemble tent functions" for every halo height, escape mattering
//!   more than cooling there. The constant energy density U that cools electrons in the slab
//!   solution is calibrated to that: U = 0.45 eV cm⁻³ keeps the 3 GeV profile within 15% of the
//!   tent up to 3 kpc (17% at 4 kpc), as the tests check. U lies between the CMB alone (0.26) and
//!   the ~0.9 that a tent-weighted halo average of starlight, dust emission (0.85 at the mid-plane;
//!   Draine 2011, Physics of the Interstellar and Intergalactic Medium, Table 1.5; taken to fall
//!   off over 2 kpc) and this model's field would give: losses fall with height in DRAGON but are
//!   uniform in the slab solution, which therefore needs a lower mean to match. At TeV energies
//!   electrons stay within ~1 kpc of the disc. The research note's catastrophic-loss sinh profile
//!   was not adopted: at 3 GeV it falls 20–40% below the tent.
//! - **Sources**: on the sim's own star formation, molecular gas over its depletion time
//!   ([`clusters::disc_formation_rate`]) laid on the gas arms (ADR 0009) as
//!   the molecular clouds are ([`formation::arm_contrast`]). The central
//!   molecular zone's star formation is left out: Fermi measures a CR density there below the
//!   local one (Yang, Aharonian & Evoli 2016, PRD 93, 123007, arXiv:1602.04710 v1 Fig. 7), its
//!   cosmic rays leaving in the Galactic-centre outflow. Diffusion smooths the sources: in the plane by a
//!   Gaussian of width H/2 for protons, and for electrons by the smaller of that and half their loss
//!   length λ_max. Smoothing the azimuthally symmetric part is a 1D Bessel-kernel integral,
//!   tabulated once; so is the arms' contrast, smoothed by the same Gaussian over the plane.
//! - **The gradient problem**: diffusion from star formation alone falls far too steeply outward
//!   (Acero et al. 2016, ApJS 223, 26, §5.4): smoothed by 3 kpc, the measured rate puts the 12–25 kpc
//!   ring at a fifth of the local CR density, where Fermi measures about half. The spatial factor is
//!   therefore (1 − f) × the smoothed sources + f × e^{−(R − R⊙)/L}, both normalised at R⊙, with
//!   f = 0.88 and L = 12 kpc fitted to the CR density per Galactocentric ring of Yang et al. 2016
//!   (Fig. 7: the gas-weighted 6–8 and 12–25 kpc rings over the 8–12 kpc ring, 1.26 and 0.55 ±0.05
//!   dex; digitised from the figure's source in the arXiv e-print, `data/README.md`), and the whole
//!   is truncated at GALPROP's usual 30 kpc halo edge. That the floor dominates is the gradient
//!   problem itself: the cosmic rays are spread far more evenly than their sources.
//! - **Proton hardening inward**: the photon index above 2 GeV, which tracks the proton index, rises
//!   from 2.46 in the 4–6 kpc ring to 2.51 in the 6–8, 2.60 in the 8–12 and 2.81 in the 12–25 kpc
//!   ring (±0.05) and is flat inside 5 kpc (Yang et al. 2016, Fig. 6, digitised likewise), so the
//!   proton spectrum is tilted by (E/10 GeV)^{−Δ(R)} above a few GeV with Δ(R⊙) = 0 and
//!   dΔ/dR = 0.040 per kpc outside 5 kpc. The slope is fitted to the rings as Fermi weights them
//!   (by gas, which puts the 12–25 kpc ring's mean near 14 kpc, not at its 18.5 kpc midpoint): the
//!   gas-weighted 12–25 kpc ring is 0.205 softer than the 8–12 kpc ring at 10–100 GeV.
//! - **Fermi bubbles** add their own electrons (see `bubbles`).

use super::bubbles;
use super::formation;
use crate::clusters::disc_formation_rate;
use crate::morphology::SOLAR_RADIUS_PC;
use gx_core::quadrature::GAUSS_LEGENDRE_8;
use libm::{atan2, cos, exp, fabs, hypot, log, pow, sqrt};
use std::f64::consts::PI;
use std::sync::OnceLock;

/// Diffusion-halo half-height (kpc).
pub(super) const HALO_HALF_HEIGHT_KPC: f64 = 6.0;
/// D₀/H at 10 GeV (kpc Myr⁻¹) and the diffusion index.
const DIFFUSION_PER_HEIGHT: f64 = 0.046;
const DIFFUSION_INDEX: f64 = 0.5;
const DIFFUSION_PIVOT_GEV: f64 = 10.0;
/// Halo-averaged energy density cooling electrons (eV cm⁻³) and b₀ per eV cm⁻³ (GeV⁻¹ Myr⁻¹):
/// (4/3) σ_T c / (m_e c²)² = 1.0184×10⁻¹⁶ GeV⁻¹ s⁻¹ per eV cm⁻³, times 3.15576×10¹³ s Myr⁻¹.
const LOSS_ENERGY_DENSITY: f64 = 0.45;
const LOSS_RATE_PER_ENERGY_DENSITY: f64 = 1.0184e-16 * 3.155_76e13;
/// Electron injection index of the Syrovatskii source.
const ELECTRON_INJECTION_INDEX: f64 = 2.5;
/// The gradient floor: share f and scale length L (kpc).
const FLOOR_SHARE: f64 = 0.88;
const FLOOR_SCALE_KPC: f64 = 12.0;
/// Outer edge of the cosmic-ray halo (kpc) and its logistic width.
const HALO_RADIUS_KPC: f64 = 30.0;
const HALO_EDGE_KPC: f64 = 2.0;
/// Proton tilt: dΔ/dR (per kpc), the radius inside which it is flat (kpc), the softening (kpc),
/// and the energy (GeV) below which it fades.
const TILT_SLOPE_PER_KPC: f64 = 0.040;
const TILT_INNER_KPC: f64 = 5.0;
const TILT_SOFT_KPC: f64 = 0.5;
const TILT_ONSET_GEV: f64 = 2.0;

const PROTON_MASS_GEV: f64 = 0.938_272_088;
const ELECTRON_MASS_GEV: f64 = 0.000_510_998_95;
const SOLAR_RADIUS_KPC: f64 = SOLAR_RADIUS_PC / 1000.0;

/// Local interstellar spectra (m⁻² s⁻¹ sr⁻¹ GeV⁻¹, per nucleon for protons) at kinetic energy E (GeV).
pub mod lis {
    use super::{ELECTRON_MASS_GEV, PROTON_MASS_GEV};
    use libm::pow;

    fn inverse_beta_sq(e: f64, mass: f64) -> f64 {
        let gamma = 1.0 + e / mass;
        1.0 / (1.0 - 1.0 / (gamma * gamma))
    }

    /// Smooth AMS-style break factor [1 + (x/x_b)^{Δ/s}]^{±s}, 1 far below the break.
    fn smooth_break(x: f64, x_b: f64, change: f64, smoothness: f64) -> f64 {
        pow(1.0 + pow(x / x_b, change.abs() / smoothness), change.signum() * smoothness)
    }

    /// Protons: Bisschoff et al. 2019 eq. 14, hardened above 336 GV as AMS-02 measures.
    pub fn proton(e: f64) -> f64 {
        let x = (pow(e, 0.98) + pow(0.7, 0.98)) / (1.0 + pow(0.7, 0.98));
        let bisschoff = 2620.0 * inverse_beta_sq(e, PROTON_MASS_GEV) * pow(e, 1.1) * pow(x, -4.0) + 30.0 * e * e * pow((e + 8.0) / 9.0, -12.0);
        let rigidity = libm::sqrt(e * (e + 2.0 * PROTON_MASS_GEV));
        bisschoff * smooth_break(rigidity, 336.0, 0.133, 0.024)
    }

    /// Electrons: Bisschoff et al. 2019 eq. 12, hardened to index 3.18 above 42.1 GeV (AMS-02) and
    /// softened by 0.83 above 914 GeV (DAMPE).
    pub fn electron(e: f64) -> f64 {
        let bisschoff = 255.0 * inverse_beta_sq(e, ELECTRON_MASS_GEV) / e * pow((e + 0.63) / 1.63, -2.43) + 6.4 * e * e * pow((e + 15.0) / 16.0, -26.0);
        bisschoff * smooth_break(e, 42.1, 0.24, 0.05) * smooth_break(e, 914.0, -0.83, 0.1)
    }

    /// Positrons: Bisschoff et al. 2019 eq. 13.
    pub fn positron(e: f64) -> f64 {
        let x = (pow(e, 1.1) + pow(0.2, 1.1)) / (1.0 + pow(0.2, 1.1));
        25.0 * inverse_beta_sq(e, ELECTRON_MASS_GEV) * pow(e, 0.1) * pow(x, -3.31) + 23.0 * pow(e, 0.5) * pow((e + 2.2) / 3.2, -9.5)
    }
}

/// Exponentially scaled modified Bessel function e^{−x} I₀(x) for x ≥ 0 (Abramowitz & Stegun
/// 9.8.1–9.8.2, relative error below 2×10⁻⁷).
fn bessel_i0_scaled(x: f64) -> f64 {
    if x <= 3.75 {
        let t = x / 3.75;
        let t2 = t * t;
        let i0 = 1.0 + t2 * (3.515_622_9 + t2 * (3.089_942_4 + t2 * (1.206_749_2 + t2 * (0.265_973_2 + t2 * (0.036_076_8 + t2 * 0.004_581_3)))));
        exp(-x) * i0
    } else {
        let u = 3.75 / x;
        let poly = 0.398_942_28
            + u * (0.013_285_92 + u * (0.002_253_19 + u * (-0.001_575_65 + u * (0.009_162_81 + u * (-0.020_577_06 + u * (0.026_355_37 + u * (-0.016_476_33 + u * 0.003_923_77)))))));
        poly / sqrt(x)
    }
}

/// The table of smoothed axisymmetric sources: radii 0–40 kpc every 0.1 kpc, smoothing widths
/// log-spaced from 0.5 to 3 kpc.
const TABLE_RADII: usize = 401;
const TABLE_RADIUS_STEP_KPC: f64 = 0.1;
const TABLE_WIDTHS: usize = 13;
const TABLE_WIDTH_RANGE_KPC: (f64, f64) = (0.5, 3.0);
const SOURCE_PANEL_KPC: f64 = 0.25;
const SOURCE_OUTER_KPC: f64 = 40.0;

fn table_width(k: usize) -> f64 {
    let (lo, hi) = TABLE_WIDTH_RANGE_KPC;
    lo * exp(log(hi / lo) * k as f64 / (TABLE_WIDTHS - 1) as f64)
}

/// ∫ S(R′) R′/σ² e^{−(R−R′)²/2σ²} e^{−RR′/σ²} I₀(RR′/σ²) dR′: the azimuthally symmetric disc
/// formation rate (M☉ yr⁻¹ kpc⁻²) smoothed by a 2D Gaussian of width σ (kpc).
fn smoothed_sources(r: f64, sigma: f64) -> f64 {
    static RATES: OnceLock<Vec<[f64; 8]>> = OnceLock::new();
    let radius = |k: usize, u: f64| SOURCE_PANEL_KPC * (k as f64 + 0.5 + 0.5 * u);
    let rates = RATES.get_or_init(|| {
        let panels = (SOURCE_OUTER_KPC / SOURCE_PANEL_KPC) as usize;
        (0..panels).map(|k| GAUSS_LEGENDRE_8.map(|(u, _)| disc_formation_rate(radius(k, u) * 1000.0))).collect()
    });
    let s2 = sigma * sigma;
    let mut sum = 0.0;
    for (k, panel) in rates.iter().enumerate() {
        for ((u, w), rate) in GAUSS_LEGENDRE_8.into_iter().zip(panel) {
            let rp = radius(k, u);
            let d = r - rp;
            sum += 0.5 * SOURCE_PANEL_KPC * w * rate * rp / s2 * exp(-d * d / (2.0 * s2)) * bessel_i0_scaled(r * rp / s2);
        }
    }
    sum
}

fn source_table() -> &'static [[f64; TABLE_WIDTHS]] {
    static TABLE: OnceLock<Vec<[f64; TABLE_WIDTHS]>> = OnceLock::new();
    TABLE.get_or_init(|| (0..TABLE_RADII).map(|i| std::array::from_fn(|k| smoothed_sources(i as f64 * TABLE_RADIUS_STEP_KPC, table_width(k)))).collect())
}

/// Smoothed sources at radius `r` (kpc) for width `sigma` (kpc), bilinear in R and ln σ.
fn smoothed(r: f64, sigma: f64) -> f64 {
    let table = source_table();
    let (k, ts) = width_place(sigma);
    let x = (r / TABLE_RADIUS_STEP_KPC).clamp(0.0, (TABLE_RADII - 1) as f64);
    let i = (x as usize).min(TABLE_RADII - 2);
    let tx = x - i as f64;
    let at = |i: usize| table[i][k] * (1.0 - ts) + table[i][k + 1] * ts;
    at(i) * (1.0 - tx) + at(i + 1) * tx
}

/// The table of smoothed arms: a square about the centre with points every 0.25 kpc, out past the arms'
/// end at 18.5 kpc by four times the widest smoothing.
const ARM_STEP_KPC: f64 = 0.25;
const ARM_SIDE: usize = 249;
const ARM_REACH_KPC: f64 = 0.5 * ARM_STEP_KPC * (ARM_SIDE - 1) as f64;

/// The arms' excess over their ring's mean, smoothed by a Gaussian of each [`table_width`] (kpc).
fn arm_table() -> &'static [Vec<f64>] {
    static TABLE: OnceLock<Vec<Vec<f64>>> = OnceLock::new();
    TABLE.get_or_init(|| {
        let at = |i: usize| (i as f64 * ARM_STEP_KPC - ARM_REACH_KPC) * 1000.0;
        let arms: Vec<f64> = (0..ARM_SIDE * ARM_SIDE).map(|k| formation::arm_contrast(at(k % ARM_SIDE), at(k / ARM_SIDE)) - 1.0).collect();
        (0..TABLE_WIDTHS)
            .map(|k| {
                let sigma = table_width(k) / ARM_STEP_KPC;
                let reach = libm::ceil(4.0 * sigma) as i64;
                let mut kernel: Vec<f64> = (-reach..=reach).map(|i| exp(-0.5 * (i * i) as f64 / (sigma * sigma))).collect();
                let total: f64 = kernel.iter().sum();
                kernel.iter_mut().for_each(|w| *w /= total);
                // Along x, then along y; there are no arms beyond the square.
                let along = |field: &[f64], stride: usize| -> Vec<f64> {
                    (0..ARM_SIDE * ARM_SIDE)
                        .map(|cell| {
                            let i = (cell / stride % ARM_SIDE) as i64;
                            (-reach..=reach)
                                .zip(&kernel)
                                .filter(|(shift, _)| (0..ARM_SIDE as i64).contains(&(i + shift)))
                                .map(|(shift, w)| w * field[(cell as i64 + shift * stride as i64) as usize])
                                .sum()
                        })
                        .collect()
                };
                along(&along(&arms, 1), ARM_SIDE)
            })
            .collect()
    })
}

/// Smoothing width `sigma` (kpc) among the tables': the one below and the share of the next.
fn width_place(sigma: f64) -> (usize, f64) {
    let (lo, hi) = TABLE_WIDTH_RANGE_KPC;
    let s = (log(sigma.clamp(lo, hi) / lo) / log(hi / lo) * (TABLE_WIDTHS - 1) as f64).clamp(0.0, (TABLE_WIDTHS - 1) as f64);
    let k = (s as usize).min(TABLE_WIDTHS - 2);
    (k, s - k as f64)
}

/// The smoothed arms' excess at (x, y) kpc for width `sigma` (kpc), linear in each.
fn smoothed_arms(x: f64, y: f64, sigma: f64) -> f64 {
    let (u, v) = ((x + ARM_REACH_KPC) / ARM_STEP_KPC, (y + ARM_REACH_KPC) / ARM_STEP_KPC);
    let last = (ARM_SIDE - 1) as f64;
    if !(0.0..last).contains(&u) || !(0.0..last).contains(&v) {
        return 0.0;
    }
    let (i, j) = (u as usize, v as usize);
    let (s, t) = (u - i as f64, v - j as f64);
    let (k, share) = width_place(sigma);
    let at = |table: &[f64]| {
        let row = |j: usize| table[j * ARM_SIDE + i] * (1.0 - s) + table[j * ARM_SIDE + i + 1] * s;
        row(j) * (1.0 - t) + row(j + 1) * t
    };
    at(&arm_table()[k]) * (1.0 - share) + at(&arm_table()[k + 1]) * share
}

/// Where a cosmic-ray query sits: cylindrical radius and azimuth (kpc, rad) and height above the
/// gas mid-plane (kpc).
#[derive(Clone, Copy, Debug, PartialEq)]
struct Place {
    radius: f64,
    azimuth: f64,
    height: f64,
}

impl Place {
    fn new(p_pc: [f64; 3], midplane_pc: f64) -> Place {
        Place { radius: hypot(p_pc[0], p_pc[1]) * 1e-3, azimuth: atan2(p_pc[1], p_pc[0]), height: (p_pc[2] - midplane_pc) * 1e-3 }
    }

    /// The radial and azimuthal spatial factor for in-plane smoothing width σ (kpc), before
    /// normalisation at the Sun.
    fn planar(&self, sigma: f64) -> f64 {
        let r = self.radius;
        let arms = 1.0 + smoothed_arms(r * cos(self.azimuth), r * libm::sin(self.azimuth), sigma);
        let sources = smoothed(r, sigma) / smoothed(SOLAR_RADIUS_KPC, sigma) * arms;
        let floor = exp(-(r - SOLAR_RADIUS_KPC) / FLOOR_SCALE_KPC);
        let edge = 1.0 / (1.0 + exp((r - HALO_RADIUS_KPC) / HALO_EDGE_KPC));
        ((1.0 - FLOOR_SHARE) * sources + FLOOR_SHARE * floor) * edge
    }

    /// Δ(R) of the proton tilt.
    fn tilt(&self) -> f64 {
        let soft_max = |r: f64| 0.5 * (r + TILT_INNER_KPC + hypot(r - TILT_INNER_KPC, TILT_SOFT_KPC));
        TILT_SLOPE_PER_KPC * (soft_max(self.radius) - soft_max(SOLAR_RADIUS_KPC))
    }
}

/// Electron loss length λ_max (kpc): λ² = 4∫_E^∞ D/b dE = 4 D₀ E₀^{−δ} E^{δ−1} / (b₀ (1 − δ)).
fn loss_length(e: f64) -> f64 {
    let d0 = DIFFUSION_PER_HEIGHT * HALO_HALF_HEIGHT_KPC;
    let b0 = LOSS_RATE_PER_ENERGY_DENSITY * LOSS_ENERGY_DENSITY;
    sqrt(4.0 * d0 * pow(DIFFUSION_PIVOT_GEV, -DIFFUSION_INDEX) * pow(e, DIFFUSION_INDEX - 1.0) / (b0 * (1.0 - DIFFUSION_INDEX)))
}

/// In-plane smoothing width (kpc) for electrons of loss length λ_max.
fn electron_width(lambda_max: f64) -> f64 {
    let (loss, escape) = (0.5 * lambda_max, 0.5 * HALO_HALF_HEIGHT_KPC);
    1.0 / sqrt(1.0 / (loss * loss) + 1.0 / (escape * escape))
}

/// The slab Green's function for a thin source at z = 0 between absorbing walls at ±H, after
/// spreading to a Gaussian of 1/e half-width λ: images where λ < H, the cosine series otherwise.
fn slab_green(z: f64, lambda: f64) -> f64 {
    let h = HALO_HALF_HEIGHT_KPC;
    if lambda < h {
        let mut sum = 0.0;
        for n in -3_i32..=3 {
            let d = (z - 2.0 * n as f64 * h) / lambda;
            let sign = if n % 2 == 0 { 1.0 } else { -1.0 };
            sum += sign * exp(-d * d);
        }
        sum / (sqrt(PI) * lambda)
    } else {
        let mut sum = 0.0;
        for k in 0..8 {
            let q = (2 * k + 1) as f64 * PI / (2.0 * h);
            sum += cos(q * z) * exp(-0.25 * q * q * lambda * lambda);
        }
        sum / h
    }
}

/// Syrovatskii's vertical profile N(z) (unnormalised) for loss length λ_max: with λ = λ_max s,
/// ∫₀¹ (2/(1−δ)) s u^{γ−2} (1 − s²)^{δ/(1−δ)} G(z; λ_max s) ds, u = (1 − s²)^{1/(1−δ)}, on panels
/// that halve toward s = 0.
fn electron_vertical(z: f64, lambda_max: f64) -> f64 {
    if fabs(z) >= HALO_HALF_HEIGHT_KPC {
        return 0.0;
    }
    let delta = DIFFUSION_INDEX;
    let mut sum = 0.0;
    let mut hi = 1.0;
    for level in 0..10 {
        let lo = if level == 9 { 0.0 } else { 0.5 * hi };
        let (mid, half) = (0.5 * (lo + hi), 0.5 * (hi - lo));
        for (x, w) in GAUSS_LEGENDRE_8 {
            let s = mid + half * x;
            let rest = 1.0 - s * s;
            let u = pow(rest, 1.0 / (1.0 - delta));
            let weight = 2.0 / (1.0 - delta) * s * pow(u, ELECTRON_INJECTION_INDEX - 2.0) * pow(rest, delta / (1.0 - delta));
            sum += half * w * weight * slab_green(z, lambda_max * s);
        }
        hi = lo;
    }
    sum
}

/// Proton vertical profile: the tent 1 − |z|/H.
fn proton_vertical(z: f64) -> f64 {
    (1.0 - fabs(z) / HALO_HALF_HEIGHT_KPC).max(0.0)
}

/// **Cosmic rays** at a point: intensities of each species at any kinetic energy.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CosmicRays {
    here: Place,
    sun: Place,
    fermi_bubbles: f64,
}

impl CosmicRays {
    pub(super) fn new(p_pc: [f64; 3], midplane_pc: f64, sun_pc: [f64; 3], sun_midplane_pc: f64) -> CosmicRays {
        CosmicRays { here: Place::new(p_pc, midplane_pc), sun: Place::new(sun_pc, sun_midplane_pc), fermi_bubbles: bubbles::fermi_template(p_pc) }
    }

    /// Proton intensity (m⁻² s⁻¹ sr⁻¹ GeV⁻¹) at kinetic energy `e_gev`.
    pub fn proton_intensity(&self, e_gev: f64) -> f64 {
        let sigma = 0.5 * HALO_HALF_HEIGHT_KPC;
        let spatial = self.here.planar(sigma) * proton_vertical(self.here.height) / (self.sun.planar(sigma) * proton_vertical(self.sun.height));
        let onset = |e: f64| sqrt(1.0 + (e / TILT_ONSET_GEV) * (e / TILT_ONSET_GEV));
        let tilt = pow(onset(e_gev) / onset(DIFFUSION_PIVOT_GEV), -(self.here.tilt() - self.sun.tilt()));
        lis::proton(e_gev) * spatial * tilt
    }

    /// Electron intensity (m⁻² s⁻¹ sr⁻¹ GeV⁻¹) at kinetic energy `e_gev`, with the **Fermi
    /// bubbles**' electrons inside them.
    pub fn electron_intensity(&self, e_gev: f64) -> f64 {
        lis::electron(e_gev) * self.lepton_spatial(e_gev) + self.fermi_bubbles * bubbles::fermi_electron_intensity(e_gev)
    }

    /// Positron intensity (m⁻² s⁻¹ sr⁻¹ GeV⁻¹) at kinetic energy `e_gev`.
    pub fn positron_intensity(&self, e_gev: f64) -> f64 {
        lis::positron(e_gev) * self.lepton_spatial(e_gev)
    }

    /// Weight (0–1) of the **Fermi bubbles**' template here.
    pub fn fermi_bubbles(&self) -> f64 {
        self.fermi_bubbles
    }

    fn lepton_spatial(&self, e_gev: f64) -> f64 {
        let lambda = loss_length(e_gev);
        let sigma = electron_width(lambda);
        let here = self.here.planar(sigma) * electron_vertical(self.here.height, lambda);
        if here == 0.0 {
            return 0.0;
        }
        here / (self.sun.planar(sigma) * electron_vertical(self.sun.height, lambda))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bisschoff_spectra_match_the_research_note_values() {
        // research/magnetic-field-cosmic-rays.md §2.2: J_p = 3452, 26.1 at 1, 10 GeV; J_e = 261,
        // 0.274 at 1, 10 GeV.
        for (got, want) in [(lis::proton(1.0), 3452.0), (lis::proton(10.0), 26.1), (lis::electron(1.0), 261.0), (lis::electron(10.0), 0.274)] {
            assert!((got / want - 1.0).abs() < 0.01, "{got} vs {want}");
        }
    }

    #[test]
    fn scaled_bessel_matches_its_series() {
        for x in [0.0, 0.5, 2.0, 3.75, 5.0, 20.0] {
            let mut series = 0.0;
            let mut term = 1.0;
            for k in 0..200 {
                if k > 0 {
                    term *= (x / 2.0) * (x / 2.0) / (k as f64 * k as f64);
                }
                series += term;
            }
            let want = exp(-x) * series;
            assert!((bessel_i0_scaled(x) / want - 1.0).abs() < 3e-7, "I0e({x}): {} vs {want}", bessel_i0_scaled(x));
        }
    }

    #[test]
    fn the_slab_green_function_is_continuous_where_images_hand_over_to_the_series() {
        for z in [0.0, 1.0, 3.0, 5.5] {
            let h = HALO_HALF_HEIGHT_KPC;
            let (a, b) = (slab_green(z, h * (1.0 - 1e-12)), slab_green(z, h));
            assert!((a - b).abs() < 1e-9 * a.abs().max(1e-12), "z = {z}: {a} vs {b}");
        }
    }

    #[test]
    fn electrons_at_3_gev_follow_the_tent_of_uf26_s_dragon_models() {
        let lambda = loss_length(3.0);
        let mid = electron_vertical(0.0, lambda);
        for z in [0.5, 1.0, 2.0, 3.0, 4.0] {
            let ratio = electron_vertical(z, lambda) / mid;
            let tent = 1.0 - z / HALO_HALF_HEIGHT_KPC;
            let tolerance = if z <= 3.0 { 0.15 } else { 0.2 };
            assert!((ratio / tent - 1.0).abs() < tolerance, "z = {z} kpc: {ratio} vs tent {tent}");
        }
        // TeV electrons stay near the disc.
        let tev = loss_length(1000.0);
        assert!(electron_vertical(2.0, tev) / electron_vertical(0.0, tev) < 0.4);
    }

    #[test]
    fn the_syrovatskii_profile_matches_its_direct_energy_integral() {
        // N(z) ∝ ∫_E^∞ E_s^{−γ} G(z; λ(E, E_s)) dE_s, integrated directly in ln E_s.
        let e = 30.0;
        let lambda_max = loss_length(e);
        for z in [0.3, 1.5, 4.0] {
            let mut sum = 0.0;
            let (lo, hi) = (log(e), log(e) + 20.0);
            let panels = 4000;
            let step = (hi - lo) / panels as f64;
            for k in 0..panels {
                for (u, w) in GAUSS_LEGENDRE_8 {
                    let es = exp(lo + step * (k as f64 + 0.5 + 0.5 * u));
                    let lambda = lambda_max * sqrt(1.0 - pow(es / e, DIFFUSION_INDEX - 1.0));
                    sum += 0.5 * step * w * es * pow(es, -ELECTRON_INJECTION_INDEX) * slab_green(z, lambda);
                }
            }
            // The s-form drops the common factor E^{1−γ}.
            let direct = sum * pow(e, ELECTRON_INJECTION_INDEX - 1.0);
            let got = electron_vertical(z, lambda_max);
            assert!((got / direct - 1.0).abs() < 1e-3, "z = {z}: {got} vs {direct}");
        }
    }
}
