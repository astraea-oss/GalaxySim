//! `gx_stats prepare-dust-emission`: the hand-run generator of `data/dust_emission.json`, the
//! infrared emission per hydrogen nucleus of interstellar dust heated by starlight of intensity U
//! (ADR 0003: our own computation, so it ships; the inputs stay in `downloads/`).
//!
//! The physics is that of Draine & Li 2007 (ApJ 657, 810, arXiv:astro-ph/0608003, "DL07"), model
//! MW3.1_60 (q_PAH = 4.6%), recomputed here rather than copied (DL07's spectra carry no licence):
//! - **Grains**: amorphous silicate and carbonaceous grains with the Weingartner & Draine 2001
//!   (ApJ 548, 296, Table 1, R_V = 3.1, 10⁵ b_C = 6.0, case A) size distributions ×0.92 (Draine
//!   2003a, as DL07 §6), plus DL07 Table 2's two log-normal PAH populations holding b_C = 0.92 × 60
//!   ppm of carbon (75% at a₀ = 4 Å, σ = 0.4; 25% at 20 Å, σ = 0.55).
//! - **Cross-sections**: silicate and graphite spheres from Draine's Mie tables (`suvSil_81`,
//!   `Gra_81`: Laor & Draine 1993; graphite in the 1/3–2/3 approximation), with Li & Draine 2001
//!   (ApJ 554, 778, "LD01") eq. 1's far-IR silicate modification (β = 0.4 beyond 250 µm). PAHs per
//!   carbon atom from LD01 eqs. 5–11 with DL07 Table 1's Drude features and DL07 §3's ion
//!   near-IR continuum; carbonaceous grains blend PAH and graphite with DL07 eq. 8–9's weight.
//!   N_C = 460 (a/10 Å)³, H/C from DL07 eq. 7. PAHs are ionised with probability φ_ion(a), an
//!   approximation to LD01 Fig. 7's phase-weighted curve (0.25 at 3.5 Å rising to 0.6 by 100 Å).
//! - **Enthalpies**: Draine & Li 2001 (ApJ 551, 807) as LD01 eqs. 33–35: PAHs and graphite as
//!   two-dimensional Debye solids (Θ = 863 and 2504 K) plus C–H modes; silicates as 2-D and 3-D
//!   Debye solids (Θ = 500 and 1500 K), MgFeSiO₄ at 3.5 g cm⁻³.
//! - **Heating**: the Mathis, Mezger & Panagia 1983 (A&A 128, 212) solar-neighbourhood starlight
//!   (LD01 eq. 36; MMP83's ultraviolet 4πJ_λ = 38.57 λ^3.4172, 2.045×10⁻², 7.115×10⁻⁴ λ^−1.6678
//!   erg cm⁻² s⁻¹ µm⁻¹ over 0.0912–0.110–0.134–0.246 µm, plus diluted 7500, 4000 and 3000 K
//!   blackbodies) scaled by U, plus the cosmic microwave background (2.725 K). Grains whose
//!   vibrational energy at their steady temperature is under ten Lyman-limit photons take a
//!   temperature distribution from the Guhathakurta & Draine 1989 recursion with continuous
//!   cooling; larger grains sit at their steady temperature. Each grain's spectrum is scaled to
//!   radiate exactly what it absorbs.
//! - **Dense gas**: molecular clouds take the same grains with far-IR opacity ×1.75 beyond 100 µm
//!   (ramped in log λ from 20 µm) for grains above 100 Å, the 1.5–2× rise in τ/N_H from diffuse to
//!   dense gas (Planck 2014 XI, A&A 571, A11, Table 4; Planck 2011 XXV, A&A 536, A25), with the same
//!   ultraviolet and optical absorption, so the same power comes out colder.
//!
//! Bands are top-hats standing in for the survey filters (JWST F335M, MIRI F770W, IRAS 12, MIPS
//! 24, PACS 70/100/160, SPIRE 250/350/500). The table stores ⟨νj_ν⟩ = ∫_band j_ν dν / ln(λ₂/λ₁) per
//! H: the νj_ν a flat-νI_ν calibration (IRAS, DIRBE) would quote. It also stores, for the starlight
//! grid's five bands, the MMP83 energy density and the MMP83-weighted absorption cross-section per
//! H, so the grid can turn any starlight into the heating rate U measures.
use serde_json::{Value, json};
use std::io::Read;
use std::path::Path;
use std::process::Command;

const H: f64 = 6.626_070_15e-27; // erg s
const C: f64 = 2.997_924_58e10; // cm s⁻¹
const K: f64 = 1.380_649e-16; // erg K⁻¹
const AMU: f64 = 1.660_539e-24; // g
const M_C: f64 = 12.011 * AMU;
const M_H: f64 = 1.007_94 * AMU;
const UM: f64 = 1e-4; // cm
const ANGSTROM: f64 = 1e-8; // cm
const T_CMB: f64 = 2.725;
const LYMAN_UM: f64 = 0.0912;

/// Infrared bands: nominal wavelength and top-hat edges (µm).
pub const BANDS: [(f64, f64, f64); 10] = [
    (3.3, 3.177, 3.538),
    (7.7, 6.6, 8.8),
    (12., 8.0, 15.0),
    (24., 20.8, 26.1),
    (70., 60., 85.),
    (100., 85., 125.),
    (160., 125., 210.),
    (250., 210., 290.),
    (350., 290., 410.),
    (500., 410., 610.),
];
/// The starlight grid's bands (µm), edges on gx_sky's 48 log bins from the Lyman limit to 10 µm.
pub const STARLIGHT_BANDS: [(f64, f64); 5] = [(0.0912, 0.2003), (0.2003, 0.3594), (0.3594, 0.6253), (0.6253, 1.1388), (1.1388, 10.0)];

const WAVELENGTHS: usize = 2400;
const LONGEST_UM: f64 = 3000.;
fn wavelengths_um() -> Vec<f64> {
    (0..WAVELENGTHS).map(|k| LYMAN_UM * (LONGEST_UM / LYMAN_UM).powf(k as f64 / (WAVELENGTHS - 1) as f64)).collect()
}
fn intensities() -> Vec<f64> {
    (0..=35).map(|k| 10f64.powf(-2. + 0.2 * k as f64)).collect()
}

/// B_λ (erg s⁻¹ cm⁻² cm⁻¹ sr⁻¹) at λ in µm.
fn planck(lambda_um: f64, t: f64) -> f64 {
    let l = lambda_um * UM;
    let x = H * C / (l * K * t);
    if x > 700. {
        return 0.;
    }
    2. * H * C * C / l.powi(5) / x.exp_m1()
}

/// MMP83 starlight energy density u_λ (erg cm⁻³ per cm of wavelength) at λ in µm.
pub fn mmp83(lambda_um: f64) -> f64 {
    let l = lambda_um;
    // 4πJ_λ in erg cm⁻² s⁻¹ µm⁻¹, then per cm.
    let uv = if l < LYMAN_UM {
        0.
    } else if l < 0.110 {
        38.57 * l.powf(3.4172)
    } else if l < 0.134 {
        2.045e-2
    } else if l < 0.246 {
        7.115e-4 * l.powf(-1.6678)
    } else {
        0.
    } / UM;
    let stars: f64 = [(1e-14, 7500.), (1e-13, 4000.), (4e-13, 3000.)].iter().map(|&(w, t)| w * 4. * std::f64::consts::PI * planck(l, t)).sum();
    if l < LYMAN_UM { 0. } else { (uv + stars) / C }
}
fn cmb(lambda_um: f64) -> f64 {
    4. * std::f64::consts::PI * planck(lambda_um, T_CMB) / C
}

/// Draine's Q tables: Q_abs on (radius µm, wavelength µm), both ascending.
struct QTable {
    radii: Vec<f64>,
    wavelengths: Vec<f64>,
    q: Vec<Vec<f64>>, // [radius][wavelength]
}
impl QTable {
    fn read(path: &Path) -> QTable {
        let mut text = String::new();
        flate2::read::GzDecoder::new(std::fs::File::open(path).expect("open Q table")).read_to_string(&mut text).expect("read Q table");
        let lines: Vec<&str> = text.lines().collect();
        let count = |tag: &str| -> usize {
            let l = lines.iter().find(|l| l.contains(tag)).expect("table header");
            l.split_whitespace().next().unwrap().parse().unwrap()
        };
        let (nrad, nwav) = (count("NRAD"), count("NWAV"));
        let mut radii = Vec::new();
        let mut q = Vec::new();
        let mut wavelengths = Vec::new();
        let mut i = 0;
        while i < lines.len() {
            if lines[i].contains("= radius") {
                radii.push(lines[i].split_whitespace().next().unwrap().parse::<f64>().unwrap());
                let header = lines[i + 1];
                let column = if header.contains("Q_ext") { 2 } else { 1 };
                let mut row = Vec::new();
                let mut w = Vec::new();
                for line in &lines[i + 2..i + 2 + nwav] {
                    let v: Vec<f64> = line.split_whitespace().map(|s| s.parse().unwrap()).collect();
                    w.push(v[0]);
                    row.push(v[column]);
                }
                w.reverse();
                row.reverse();
                wavelengths = w;
                q.push(row);
                i += 2 + nwav;
            } else {
                i += 1;
            }
        }
        assert_eq!(radii.len(), nrad, "{}", path.display());
        QTable { radii, wavelengths, q }
    }
    /// Q_abs at radius a (µm) and wavelength λ (µm): bilinear in log a, log λ on log Q; Q ∝ a below
    /// the smallest radius (the Rayleigh limit).
    fn q_abs(&self, a: f64, lambda: f64) -> f64 {
        let (ia, fa, scale) = if a < self.radii[0] { (0, 0., a / self.radii[0]) } else { let (i, f) = bracket_log(&self.radii, a); (i, f, 1.) };
        let (iw, fw) = bracket_log(&self.wavelengths, lambda);
        let at = |r: usize, w: usize| self.q[r][w].max(1e-300).ln();
        let lo = at(ia, iw) * (1. - fw) + at(ia, iw + 1) * fw;
        let hi = at(ia + 1, iw) * (1. - fw) + at(ia + 1, iw + 1) * fw;
        (lo * (1. - fa) + hi * fa).exp() * scale
    }
}
fn bracket_log(axis: &[f64], x: f64) -> (usize, f64) {
    let i = axis.partition_point(|&a| a <= x).clamp(1, axis.len() - 1) - 1;
    (i, ((x.ln() - axis[i].ln()) / (axis[i + 1].ln() - axis[i].ln())).clamp(0., 1.))
}

/// DL07 Table 1: (λ_j µm, γ_j, σ_int neutral, σ_int ion (10⁻²⁰ cm/C), scales with H/C).
const DRUDE: [(f64, f64, f64, f64, bool); 30] = [
    (0.0722, 0.195, 7.97e7, 7.97e7, false),
    (0.2175, 0.217, 1.23e7, 1.23e7, false),
    (1.050, 0.055, 0., 2.0e4, false),
    (1.260, 0.11, 0., 0.078, false),
    (1.905, 0.09, 0., -146.5, false),
    (3.300, 0.012, 394., 89.4, true),
    (5.270, 0.034, 2.5, 20., false),
    (5.700, 0.035, 4., 32., false),
    (6.220, 0.030, 29.4, 235., false),
    (6.690, 0.070, 7.35, 59., false),
    (7.417, 0.126, 20.8, 181., false),
    (7.598, 0.044, 18.1, 163., false),
    (7.850, 0.053, 21.9, 197., false),
    (8.330, 0.052, 6.94, 48., true),
    (8.610, 0.039, 27.8, 194., true),
    (10.68, 0.020, 0.3, 0.3, true),
    (11.23, 0.012, 18.9, 17.7, true),
    (11.33, 0.032, 52., 49., true),
    (11.99, 0.045, 24.2, 20.5, true),
    (12.62, 0.042, 35., 31., true),
    (12.69, 0.013, 1.3, 1.3, true),
    (13.48, 0.040, 8.0, 8.0, true),
    (14.19, 0.025, 0.45, 0.45, false),
    (15.90, 0.020, 0.04, 0.04, false),
    (16.45, 0.014, 0.5, 0.5, false),
    (17.04, 0.065, 2.22, 2.22, false),
    (17.375, 0.012, 0.11, 0.11, false),
    (17.87, 0.016, 0.067, 0.067, false),
    (18.92, 0.10, 0.10, 0.17, false),
    (15., 0.8, 50., 50., false),
];

fn drude(j: usize, lambda_um: f64, ion: bool, h_per_c: f64) -> f64 {
    let (lj, g, neutral, ionised, per_h) = DRUDE[j];
    let sigma = if ion { ionised } else { neutral } * 1e-20 * if per_h { h_per_c } else { 1. };
    let d = lambda_um / lj - lj / lambda_um;
    2. / std::f64::consts::PI * g * lj * UM * sigma / (d * d + g * g)
}

fn carbon_atoms(a_cm: f64) -> f64 {
    460. * (a_cm / (10. * ANGSTROM)).powi(3)
}
fn h_per_c(nc: f64) -> f64 {
    if nc <= 25. {
        0.5
    } else if nc <= 100. {
        0.5 * (25. / nc).sqrt()
    } else {
        0.25
    }
}

/// PAH absorption per C atom (cm²), LD01 eqs. 5–11 with DL07's features.
fn pah_per_carbon(lambda_um: f64, nc: f64, ion: bool) -> f64 {
    let x = 1. / lambda_um;
    let hc = h_per_c(nc);
    if x > 15. {
        (126.0 - 6.4943 * x.min(17.25)) * 1e-18
    } else if x > 10. {
        drude(0, lambda_um, ion, hc) + (-3.0 + 1.35 * x) * 1e-18
    } else if x > 7.7 {
        (66.302 - 24.367 * x + 2.950 * x * x - 0.1057 * x * x * x) * 1e-18
    } else if x > 5.9 {
        let d = x - 5.9;
        drude(1, lambda_um, ion, hc) + (1.8687 + 0.1905 * x + 0.4175 * d * d + 0.04370 * d * d * d) * 1e-18
    } else if x > 3.3 {
        drude(1, lambda_um, ion, hc) + (1.8687 + 0.1905 * x) * 1e-18
    } else {
        let rings = if nc > 40. { 0.4 * nc } else { 0.3 * nc };
        let lc = if ion { 1. / (2.282 / rings.sqrt() + 0.889) } else { 1. / (3.804 / rings.sqrt() + 1.052) };
        let y = lc / lambda_um;
        let cutoff = (1e3 * (y - 1.).powi(3) / y).atan() / std::f64::consts::PI + 0.5;
        let mut c = 34.58 * 10f64.powf(-18. - 3.431 / x) * cutoff;
        for j in 2..DRUDE.len() {
            c += drude(j, lambda_um, ion, hc);
        }
        if ion {
            c += 3.5 * 10f64.powf(-19. - 1.45 / x) * (-0.1 * x * x).exp();
        }
        c.max(0.)
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Material {
    Silicate,
    Carbon { ion: bool },
}
const RHO_SILICATE: f64 = 3.5;
const RHO_CARBON: f64 = 2.2;
const SILICATE_ATOM_MASS: f64 = 172.23 / 7. * AMU; // MgFeSiO₄

struct Grain {
    material: Material,
    a_cm: f64,
    /// Absorption cross-section (cm²) on the wavelength grid.
    c_abs: Vec<f64>,
}

/// LD01 eq. 1: the far-IR silicate modification, applied to Q_abs (∝ ε₂ for small grains).
fn silicate_far_ir(lambda_um: f64) -> f64 {
    let beta = 0.4;
    if lambda_um <= 250. {
        1.
    } else if lambda_um <= 850. {
        1. + beta * (lambda_um / 250.).ln() * (lambda_um / 850.).ln() / (850f64 / 250.).ln()
    } else {
        (lambda_um.min(1e4) / 850.).powf(beta)
    }
}

/// Dense-gas far-IR opacity factor for big grains.
const DENSE_FACTOR: f64 = 1.75;
fn dense_far_ir(lambda_um: f64) -> f64 {
    let ramp = ((lambda_um / 20.).ln() / 5f64.ln()).clamp(0., 1.);
    1. + (DENSE_FACTOR - 1.) * ramp
}

fn grain(material: Material, a_cm: f64, wavelengths: &[f64], sil: &QTable, gra: &QTable, dense: bool) -> Grain {
    let a_um = a_cm / UM;
    let area = std::f64::consts::PI * a_cm * a_cm;
    let c_abs = wavelengths
        .iter()
        .map(|&l| {
            let c = match material {
                Material::Silicate => area * sil.q_abs(a_um, l) * silicate_far_ir(l),
                Material::Carbon { ion } => {
                    let graphite = area * gra.q_abs(a_um, l);
                    let xi = if a_cm <= 50. * ANGSTROM { 0.01 } else { 0.01 + 0.99 * (1. - (50. * ANGSTROM / a_cm).powi(3)) };
                    let nc = carbon_atoms(a_cm);
                    (1. - xi) * nc * pah_per_carbon(l, nc, ion) + xi * graphite
                }
            };
            if dense && a_cm >= 100. * ANGSTROM { c * dense_far_ir(l) } else { c }
        })
        .collect();
    Grain { material, a_cm, c_abs }
}

/// f_n(x) = (1/n) ∫₀¹ yⁿ/(e^{y/x} − 1) dy by 64-point Gauss–Legendre on 8 panels.
fn debye_f(n: i32, x: f64) -> f64 {
    if x <= 0. {
        return 0.;
    }
    let mut sum = 0.;
    let panels = 32;
    for p in 0..panels {
        let (a, b) = (p as f64 / panels as f64, (p + 1) as f64 / panels as f64);
        for (node, weight) in gx_core::quadrature::GAUSS_LEGENDRE_8 {
            let y = 0.5 * (a + b) + 0.5 * (b - a) * node;
            let e = y / x;
            let v = if e > 700. { 0. } else { y.powi(n) / e.exp_m1() };
            sum += 0.5 * (b - a) * weight * v;
        }
    }
    sum / n as f64
}

/// Vibrational energy (erg) at temperature T.
fn enthalpy(g: &Grain, t: f64) -> f64 {
    match g.material {
        Material::Silicate => {
            let atoms = 4. / 3. * std::f64::consts::PI * g.a_cm.powi(3) * RHO_SILICATE / SILICATE_ATOM_MASS;
            (atoms - 2.).max(1.) * (2. * K * 500. * debye_f(2, t / 500.) + K * 1500. * debye_f(3, t / 1500.))
        }
        Material::Carbon { .. } => {
            let nc = carbon_atoms(g.a_cm);
            let hc = if g.a_cm <= 50. * ANGSTROM { h_per_c(nc) } else { 0. };
            let modes: f64 = [886., 1161., 3030.]
                .iter()
                .map(|&wavenumber| {
                    let e = H * C * wavenumber;
                    let x = e / (K * t);
                    if x > 700. { 0. } else { e / x.exp_m1() }
                })
                .sum();
            hc * nc * modes + (nc - 2.).max(1.) * (K * 863. * debye_f(2, t / 863.) + 2. * K * 2504. * debye_f(2, t / 2504.))
        }
    }
}

/// Heating environment on the wavelength grid.
struct Field {
    lambda: Vec<f64>,
    /// ln λ step widths (trapezoid weights in ln λ).
    weight: Vec<f64>,
    /// u_λ λ (erg cm⁻³ per ln λ): starlight × U plus the CMB.
    u_ln: Vec<f64>,
}
impl Field {
    fn new(lambda: &[f64], u: f64) -> Field {
        let n = lambda.len();
        let step = (lambda[n - 1] / lambda[0]).ln() / (n - 1) as f64;
        let weight = (0..n).map(|i| if i == 0 || i == n - 1 { 0.5 * step } else { step }).collect();
        let u_ln = lambda.iter().map(|&l| (u * mmp83(l) + cmb(l)) * l * UM).collect();
        Field { lambda: lambda.to_vec(), weight, u_ln }
    }
}

fn absorbed(g: &Grain, f: &Field) -> f64 {
    (0..f.lambda.len()).map(|i| C * f.u_ln[i] * g.c_abs[i] * f.weight[i]).sum()
}
fn emitted(g: &Grain, f: &Field, t: f64) -> f64 {
    (0..f.lambda.len()).map(|i| 4. * std::f64::consts::PI * g.c_abs[i] * planck(f.lambda[i], t) * f.lambda[i] * UM * f.weight[i]).sum()
}
fn steady_temperature(g: &Grain, f: &Field) -> f64 {
    let target = absorbed(g, f);
    let (mut lo, mut hi) = (1f64, 3000f64);
    for _ in 0..80 {
        let mid = (lo * hi).sqrt();
        if emitted(g, f, mid) > target { hi = mid } else { lo = mid }
    }
    (lo * hi).sqrt()
}

const BINS: usize = 320;

/// Temperature distribution (temperatures, probabilities) for a stochastically heated grain on
/// a log grid over [t_lo, t_hi], Guhathakurta & Draine 1989 with continuous cooling.
fn distribution(g: &Grain, f: &Field, t_lo: f64, t_hi: f64) -> (Vec<f64>, Vec<f64>) {
    let t: Vec<f64> = (0..BINS).map(|j| t_lo * (t_hi / t_lo).powf(j as f64 / (BINS - 1) as f64)).collect();
    let e: Vec<f64> = t.iter().map(|&t| enthalpy(g, t)).collect();
    let width: Vec<f64> = (0..BINS)
        .map(|j| {
            let lo = if j == 0 { e[0] } else { 0.5 * (e[j - 1] + e[j]) };
            let hi = if j == BINS - 1 { e[j] } else { 0.5 * (e[j] + e[j + 1]) };
            (hi - lo).max(1e-300)
        })
        .collect();
    // Photon absorption rate per unit photon energy at energy ε (s⁻¹ erg⁻¹).
    let rate_ln: Vec<f64> = (0..f.lambda.len()).map(|i| C * f.u_ln[i] * g.c_abs[i] * f.lambda[i] * UM / (H * C)).collect();
    let (l0, step) = (f.lambda[0].ln(), (f.lambda[f.lambda.len() - 1] / f.lambda[0]).ln() / (f.lambda.len() - 1) as f64);
    let per_energy = |eps: f64| -> f64 {
        if eps <= 0. {
            return 0.;
        }
        let lambda_um = H * C / eps / UM;
        let x = (lambda_um.ln() - l0) / step;
        if x < 0. || x >= (f.lambda.len() - 1) as f64 {
            return 0.;
        }
        let i = x as usize;
        let r = rate_ln[i] + (x - i as f64) * (rate_ln[i + 1] - rate_ln[i]);
        r / eps
    };
    let cooling: Vec<f64> = t.iter().map(|&t| emitted(g, f, t)).collect();
    // A[f][i] upward, with the top bin taking every transition beyond it.
    let mut p = vec![0.; BINS];
    p[0] = 1.;
    // cumulative[i] = Σ_{k ≥ f} A_{k,i}; built from the top down for each f.
    let mut up = vec![vec![0.; BINS]; BINS];
    for i in 0..BINS {
        for fbin in i + 1..BINS {
            up[fbin][i] = per_energy(e[fbin] - e[i]) * width[fbin];
        }
        // Everything beyond the top: ∫ rate from e_top+width/2 upward, approximated by the
        // remaining absorption rate above that energy.
        let top = e[BINS - 1] + 0.5 * width[BINS - 1] - e[i];
        let beyond: f64 = (0..f.lambda.len())
            .filter(|&k| H * C / (f.lambda[k] * UM) > top)
            .map(|k| rate_ln[k] * f.weight[k])
            .sum();
        up[BINS - 1][i] += beyond;
    }
    let mut cumulative = vec![0.; BINS]; // for current f: Σ_{k≥f} up[k][i]
    for i in 0..BINS {
        cumulative[i] = (1..BINS).map(|k| up[k][i]).sum();
    }
    for fbin in 1..BINS {
        if fbin > 1 {
            for i in 0..BINS {
                cumulative[i] -= up[fbin - 1][i];
            }
        }
        let down = cooling[fbin] / (e[fbin] - e[fbin - 1]).max(1e-300);
        let inflow: f64 = (0..fbin).map(|i| cumulative[i] * p[i]).sum();
        p[fbin] = if down > 0. { inflow / down } else { 0. };
        let biggest = p[fbin];
        if biggest > 1e200 {
            for v in &mut p[..=fbin] {
                *v *= 1e-200;
            }
        }
    }
    let total: f64 = p.iter().sum();
    (t, p.into_iter().map(|v| v / total).collect())
}

/// One grain's emission per sr, λj_λ per ln λ on the grid (erg s⁻¹ sr⁻¹), scaled to its absorbed power.
fn grain_emission(g: &Grain, f: &Field) -> Vec<f64> {
    let t_eq = steady_temperature(g, f);
    let mut spectrum = vec![0.; f.lambda.len()];
    let lyman = H * C / (LYMAN_UM * UM);
    let content = enthalpy(g, t_eq);
    let add = |spectrum: &mut Vec<f64>, t: f64, p: f64| {
        for (i, s) in spectrum.iter_mut().enumerate() {
            *s += p * g.c_abs[i] * planck(f.lambda[i], t) * f.lambda[i] * UM;
        }
    };
    if content > 10. * lyman {
        add(&mut spectrum, t_eq, 1.);
    } else {
        // Find the top of the range: the energy after several photons on top of the steady content.
        let target = 3. * content + 4. * lyman;
        let (mut lo, mut hi) = (t_eq, 1e5f64);
        for _ in 0..80 {
            let mid = (lo * hi).sqrt();
            if enthalpy(g, mid) > target { hi = mid } else { lo = mid }
        }
        let mut t_hi = hi;
        let mut t_lo = 2.0f64;
        // Two passes: the second zooms onto the populated range.
        for pass in 0..2 {
            let (t, p) = distribution(g, f, t_lo, t_hi);
            let peak = p.iter().copied().fold(0., f64::max);
            let first = p.iter().position(|&v| v > 1e-14 * peak).unwrap_or(0);
            let last = p.iter().rposition(|&v| v > 1e-14 * peak).unwrap_or(BINS - 1);
            if pass == 1 {
                for (j, &pj) in p.iter().enumerate() {
                    if pj > 1e-16 * peak {
                        add(&mut spectrum, t[j], pj);
                    }
                }
            } else {
                t_lo = t[first.saturating_sub(2)].max(2.0);
                t_hi = t[(last + 2).min(BINS - 1)];
            }
        }
    }
    let radiated: f64 = spectrum.iter().zip(&f.weight).map(|(s, w)| 4. * std::f64::consts::PI * s * w).sum();
    let scale = absorbed(g, f) / radiated.max(1e-300);
    spectrum.iter().map(|s| s * scale).collect()
}

fn erf(x: f64) -> f64 {
    libm::erf(x)
}

/// Size distribution (1/n_H) dn/da (cm⁻¹ per H) for silicate and carbonaceous grains.
fn size_distribution(material: Material, a: f64) -> f64 {
    let a_min = 3.5 * ANGSTROM;
    if a < a_min {
        return 0.;
    }
    let f = |beta: f64, at: f64| if beta >= 0. { 1. + beta * a / at } else { 1. / (1. - beta * a / at) };
    let g = |at: f64, ac: f64| if a < at { 1. } else { (-((a - at) / ac).powi(3)).exp() };
    match material {
        Material::Silicate => {
            let (alpha, beta, at, ac, cs) = (-2.21, 0.300, 0.164 * UM, 0.1 * UM, 1.00e-13);
            0.92 * cs / a * (a / at).powf(alpha) * f(beta, at) * g(at, ac)
        }
        Material::Carbon { .. } => {
            let (alpha, beta, at, ac, cg) = (-1.54, -0.165, 0.0107 * UM, 0.428 * UM, 9.99e-12);
            let smooth = 0.92 * cg / a * (a / at).powf(alpha) * f(beta, at) * g(at, ac);
            let total_b = 0.92 * 60e-6;
            let lognormal: f64 = [(0.75, 4.0, 0.4), (0.25, 20.0, 0.55)]
                .iter()
                .map(|&(share, a0, sigma): &(f64, f64, f64)| {
                    let a0 = a0 * ANGSTROM;
                    let am = a0 * (3. * sigma * sigma).exp();
                    let x = (am / a_min).ln() / (sigma * std::f64::consts::SQRT_2);
                    let n0 = 3. / (2. * std::f64::consts::PI).powf(1.5) * (4.5 * sigma * sigma).exp() / (1. + erf(x)) * M_C
                        / (RHO_CARBON * am.powi(3) * sigma)
                        * share
                        * total_b;
                    n0 / a * (-(a / a0).ln().powi(2) / (2. * sigma * sigma)).exp()
                })
                .sum();
            smooth + lognormal
        }
    }
}

/// Probability that a PAH of radius a is charged (approximating LD01 Fig. 7's weighted curve).
fn ionised_fraction(a: f64) -> f64 {
    let s = ((a / (3.5 * ANGSTROM)).ln() / (100f64 / 3.5).ln()).clamp(0., 1.);
    0.25 + 0.35 * s * s * (3. - 2. * s)
}

const SIZES: usize = 120;
fn sizes() -> Vec<f64> {
    let (lo, hi) = (3.5 * ANGSTROM, 3. * UM);
    (0..SIZES).map(|k| lo * (hi / lo).powf(k as f64 / (SIZES - 1) as f64)).collect()
}

/// Every grain on the size grid with its weight per H (dn/d ln a × Δ ln a, × charge share).
fn mixture(wavelengths: &[f64], sil: &QTable, gra: &QTable, dense: bool) -> Vec<(Grain, f64)> {
    let a = sizes();
    let step = (a[SIZES - 1] / a[0]).ln() / (SIZES - 1) as f64;
    let mut out = Vec::new();
    for (k, &ak) in a.iter().enumerate() {
        let trapezoid = if k == 0 || k == SIZES - 1 { 0.5 * step } else { step };
        let w_sil = size_distribution(Material::Silicate, ak) * ak * trapezoid;
        out.push((grain(Material::Silicate, ak, wavelengths, sil, gra, dense), w_sil));
        let w_carb = size_distribution(Material::Carbon { ion: false }, ak) * ak * trapezoid;
        let phi = ionised_fraction(ak);
        out.push((grain(Material::Carbon { ion: false }, ak, wavelengths, sil, gra, dense), w_carb * (1. - phi)));
        out.push((grain(Material::Carbon { ion: true }, ak, wavelengths, sil, gra, dense), w_carb * phi));
    }
    out
}

fn dust_mass_per_h(mix: &[(Grain, f64)]) -> f64 {
    mix.iter()
        .map(|(g, w)| {
            let rho = if g.material == Material::Silicate { RHO_SILICATE } else { RHO_CARBON };
            w * 4. / 3. * std::f64::consts::PI * g.a_cm.powi(3) * rho
        })
        .sum::<f64>()
        / M_H
}

/// ⟨νj_ν⟩ per band from λj_λ per ln λ on the grid: ∫ j_ν dν / ln(λ₂/λ₁) = ∫ λj_λ d ln λ / ln(λ₂/λ₁).
fn band_means(lambda: &[f64], weight: &[f64], spectrum: &[f64]) -> Vec<f64> {
    BANDS
        .iter()
        .map(|&(_, lo, hi)| {
            let mut sum = 0.;
            let mut span = 0.;
            for i in 0..lambda.len() {
                if lambda[i] >= lo && lambda[i] < hi {
                    sum += spectrum[i] * weight[i];
                    span += weight[i];
                }
            }
            sum / span
        })
        .collect()
}

struct Variant {
    emission: Vec<Vec<f64>>, // [U][band] ⟨νj_ν⟩, erg s⁻¹ sr⁻¹ H⁻¹
    power: Vec<f64>,         // [U] erg s⁻¹ H⁻¹
    absorption: Vec<f64>,    // [starlight band] cm² H⁻¹, MMP83-weighted
    dust_mass_per_h: f64,
    spectrum_u1: Vec<f64>,
}

fn variant(lambda: &[f64], sil: &QTable, gra: &QTable, dense: bool) -> Variant {
    let mix = mixture(lambda, sil, gra, dense);
    let us = intensities();
    let mut results: Vec<(Vec<f64>, f64)> = vec![(Vec::new(), 0.); us.len()];
    std::thread::scope(|scope| {
        for (chunk, slots) in results.chunks_mut(3).enumerate() {
            let mix = &mix;
            let us = &us;
            scope.spawn(move || {
                for (j, slot) in slots.iter_mut().enumerate() {
                    let u = us[chunk * 3 + j];
                    let f = Field::new(lambda, u);
                    let mut total = vec![0.; lambda.len()];
                    let mut power = 0.;
                    for (g, w) in mix {
                        if *w <= 0. {
                            continue;
                        }
                        let s = grain_emission(g, &f);
                        for (t, v) in total.iter_mut().zip(&s) {
                            *t += w * v;
                        }
                        power += w * absorbed(g, &f);
                    }
                    *slot = (total, power);
                }
            });
        }
    });
    let f1 = Field::new(lambda, 1.);
    let absorption = STARLIGHT_BANDS
        .iter()
        .map(|&(lo, hi)| {
            let (mut num, mut den) = (0., 0.);
            for i in 0..lambda.len() {
                if lambda[i] >= lo && lambda[i] < hi {
                    let u = mmp83(lambda[i]) * lambda[i] * f1.weight[i];
                    let c: f64 = mix.iter().map(|(g, w)| w * g.c_abs[i]).sum();
                    num += u * c;
                    den += u;
                }
            }
            num / den
        })
        .collect();
    let unit = us.iter().position(|&u| (u - 1.).abs() < 1e-9).unwrap();
    Variant {
        emission: results.iter().map(|(s, _)| band_means(lambda, &f1.weight, s)).collect(),
        power: results.iter().map(|r| r.1).collect(),
        absorption,
        dust_mass_per_h: dust_mass_per_h(&mix),
        spectrum_u1: results[unit].0.clone(),
    }
}

struct Source {
    file: &'static str,
    sha256: &'static str,
}
const SOURCES: [Source; 2] = [
    Source { file: "suvSil_81.gz", sha256: "fbd1d6f1aad4c945f0ef3437cf0da39a99f1b00f105652a4e687bc03c2bf67c8" },
    Source { file: "Gra_81.gz", sha256: "da056be01a700e2f85ed526624ec32eca38965f1133d357e1c0aee3ac638c9d0" },
];
const SOURCE_URL: &str = "https://www.astro.princeton.edu/~draine/dust/diel/";

fn fetch(root: &Path) -> Vec<std::path::PathBuf> {
    let dir = root.join("downloads").join("draine");
    std::fs::create_dir_all(&dir).expect("create downloads folder");
    SOURCES
        .iter()
        .map(|s| {
            let path = dir.join(s.file);
            if !path.exists() {
                let url = format!("{SOURCE_URL}{}", s.file);
                eprintln!("downloading {url}");
                let status = Command::new("curl").args(["--fail", "--location", "--output"]).arg(&path).arg(&url).status().expect("run curl");
                assert!(status.success(), "download of {url} failed");
            }
            let out = Command::new("sha256sum").arg(&path).output().expect("run sha256sum");
            let digest = String::from_utf8_lossy(&out.stdout);
            assert!(digest.starts_with(s.sha256), "{} changed upstream (sha256 {}); check it before regenerating", path.display(), digest.trim());
            path
        })
        .collect()
}

/// DL07 Table 4 (U = 1, q_PAH = 4.58%), ⟨νj_ν⟩ in erg s⁻¹ sr⁻¹ H⁻¹, for the printed comparison only.
const DL07_U1: [(&str, f64, f64, f64); 4] = [("IRAC 8.0", 6.4, 9.3, 7.62e-26), ("MIPS 24", 20.8, 26.1, 2.11e-26), ("MIPS 70", 61., 80., 9.89e-26), ("MIPS 160", 140., 174., 1.94e-25)];

pub fn prepare(root: &Path) {
    let paths = fetch(root);
    let sil = QTable::read(&paths[0]);
    let gra = QTable::read(&paths[1]);
    let lambda = wavelengths_um();
    let step = (lambda[WAVELENGTHS - 1] / lambda[0]).ln() / (WAVELENGTHS - 1) as f64;
    let weight: Vec<f64> = (0..WAVELENGTHS).map(|i| if i == 0 || i == WAVELENGTHS - 1 { 0.5 * step } else { step }).collect();
    let starlight: Vec<f64> = STARLIGHT_BANDS
        .iter()
        .map(|&(lo, hi)| (0..WAVELENGTHS).filter(|&i| lambda[i] >= lo && lambda[i] < hi).map(|i| mmp83(lambda[i]) * lambda[i] * UM * weight[i]).sum())
        .collect();
    let total_8um: f64 = (0..WAVELENGTHS).filter(|&i| lambda[i] < 8.).map(|i| mmp83(lambda[i]) * lambda[i] * UM * weight[i]).sum();
    let habing: f64 = (0..WAVELENGTHS)
        .filter(|&i| (0.0912..0.2066).contains(&lambda[i]))
        .map(|i| mmp83(lambda[i]) * lambda[i] * UM * weight[i])
        .sum();
    eprintln!("MMP83: {total_8um:.3e} erg cm⁻³ below 8 µm (8.64e-13 expected); G₀ = {:.3} (1.14 expected)", habing / 5.29e-14);
    let diffuse = variant(&lambda, &sil, &gra, false);
    let dense = variant(&lambda, &sil, &gra, true);
    let unit = intensities().iter().position(|&u| (u - 1.).abs() < 1e-9).unwrap();
    eprintln!("dust mass per H {:.4} (DL07 0.0104); power per H at U=1 {:.3e} W (diffuse), {:.3e} W (dense)", diffuse.dust_mass_per_h, diffuse.power[unit] * 1e-7, dense.power[unit] * 1e-7);
    for (name, lo, hi, dl07) in DL07_U1 {
        let mut sum = 0.;
        let mut span = 0.;
        for i in 0..WAVELENGTHS {
            if lambda[i] >= lo && lambda[i] < hi {
                sum += diffuse.spectrum_u1[i] * weight[i];
                span += weight[i];
            }
        }
        eprintln!("  {name}: {:.3e} against DL07 {dl07:.2e} (×{:.2})", sum / span, sum / span / dl07);
    }
    for (b, &(l, ..)) in BANDS.iter().enumerate() {
        let nu = C / (l * UM);
        eprintln!("  {l:>5} µm: {:.3e} erg/s/sr/H = {:.4} MJy/sr per 10²⁰ H (dense ×{:.2})", diffuse.emission[unit][b], diffuse.emission[unit][b] / nu * 1e20 / 1e-17, dense.emission[unit][b] / diffuse.emission[unit][b]);
    }
    let block = |v: &Variant| -> Value {
        json!({
            "emission": v.emission.iter().map(|row| row.iter().map(|x| x * 1e-7).collect::<Vec<f64>>()).collect::<Vec<_>>(),
            "power": v.power.iter().map(|x| x * 1e-7).collect::<Vec<f64>>(),
            "absorption_cm2": v.absorption,
            "dust_mass_per_hydrogen_mass": v.dust_mass_per_h,
        })
    };
    let out = json!({
        "format": "gx dust emission v1",
        "description": "Infrared emission per hydrogen nucleus of interstellar dust heated by starlight of intensity U (MMP83 spectrum × U), from our own run of the Draine & Li 2007 MW3.1_60 dust physics. emission[U][band] is ⟨νj_ν⟩ = ∫_band j_ν dν / ln(λ₂/λ₁) in W sr⁻¹ H⁻¹; power[U] the total in W H⁻¹. absorption_cm2 is the MMP83-weighted absorption cross-section per H in each starlight band, starlight_energy_density the MMP83 energy density in each (erg cm⁻³). dense is molecular gas: far-IR opacity of grains above 100 Å ×1.75 beyond 100 µm.",
        "citation": "Computed by gx_stats prepare-dust-emission (crates/gx_stats/src/dust_emission.rs) following Draine & Li 2007 (ApJ 657, 810), Li & Draine 2001 (ApJ 554, 778), Weingartner & Draine 2001 (ApJ 548, 296), Draine & Li 2001 (ApJ 551, 807) and Mathis, Mezger & Panagia 1983 (A&A 128, 212), with Draine's silicate and graphite Mie tables (Laor & Draine 1993, ApJ 402, 441) as offline input.",
        "licence": "Galaxy Sim's own computed output, under the repository licence. No third-party data is reproduced.",
        "bands_um": BANDS.iter().map(|b| b.0).collect::<Vec<_>>(),
        "band_edges_um": BANDS.iter().map(|b| [b.1, b.2]).collect::<Vec<_>>(),
        "u": intensities(),
        "starlight_bands_um": STARLIGHT_BANDS.iter().map(|b| [b.0, b.1]).collect::<Vec<_>>(),
        "starlight_energy_density": starlight,
        "diffuse": block(&diffuse),
        "dense": block(&dense),
    });
    let path = root.join("data").join("dust_emission.json");
    std::fs::write(&path, serde_json::to_string_pretty(&out).unwrap() + "\n").expect("write table");
    eprintln!("wrote {}", path.display());
}
