//! The **Fermi bubbles** and **eROSITA bubbles**: hot-gas and cosmic-ray structures above and
//! below the Galactic centre, at their measured sizes, densities and temperatures (their origin is
//! not modelled). Both are axisymmetric about the Galactic rotation axis and unwarped.
//!
//! Their hot gas joins **hot halo gas**. So that cube means and columns stay exact at every scale
//! (ADR 0004), each bubble's gas is a sum of separable Gaussians, whose point value, cube mean and
//! line integral are all closed forms:
//! - **eROSITA bubbles** (Predehl et al. 2020, Nature 588, 227, Methods): two shells reaching ~14 kpc
//!   above and below the centre, kT ≈ 0.3 keV, electron density 0.002 cm⁻³ in a shell between 3 and
//!   7 kpc from each bubble's centre (so centred at ±7 kpc). Each is a difference of two spherical
//!   Gaussians, n₀(e^{−s²/a²} − e^{−s²/b²}) with a = 4.2 kpc and b = 3.05 kpc: it vanishes at the
//!   centre, peaks at s = 3.5 kpc and is above half its peak from 1.7 to 5.9 kpc. n₀ puts Predehl's
//!   shell mass in it (n_H = n_e/1.2 over the 3–7 kpc shell), which gives each bubble's own gas a
//!   thermal energy of 1.1×10⁵⁶ erg at 0.3 keV (Predehl: ≈1.3×10⁵⁶ erg each from this density;
//!   ≈8×10⁵⁵ erg for both from the shock jump). Gaussian tails are broader than the observed sharp
//!   edges, so a and b are set for the edge, not the shell: with the shock rule below, the hot halo
//!   gas on the axis is half shocked 14.9 kpc above the plane (Predehl: ~14 kpc); the 5.5 and
//!   4.0 kpc that put the peak mid-shell take the edge to 16.2 kpc. The shells add 2×10⁻⁵ H cm⁻³
//!   at the Sun, about 1% of the hot halo's density there.
//! - **Fermi bubbles** (Miller & Bregman 2016, ApJ 829, 9, §3.2 and §4.2, arXiv:1607.04906): a
//!   volume-filling ellipsoid centred at |z| = 5 kpc with semi-axes 3, 3 and 5 kpc and a 1 kpc shell
//!   around it; n_e = 8.2×10⁻⁴ cm⁻³ inside at log T = 6.60 and 1.0×10⁻³ cm⁻³ in the shell at log T =
//!   6.70. The two are nearly the same, so the gas is one ellipsoidal Gaussian per bubble (1/e
//!   semi-axes 4, 4 and 6 kpc, the shell's outer surface) holding the same mass, at log T = 6.65.
//!
//! Their cosmic rays and field use the sharp gamma-ray template instead, as the Fermi analyses do
//! (point queries need no exact cube means): the Miller & Bregman ellipsoid (centre ±5 kpc, semi-axes
//! 3, 3 and 5 kpc), uniform inside with a smooth edge one tenth of its ellipsoidal radius wide
//! (0.3–0.5 kpc; Ackermann et al. 2014, ApJ 793, 64, §6: an edge 3.4°, ~0.5 kpc, wide). Their
//! 5° tilt toward negative longitude is left out (a tilted Gaussian is not separable).
//! - Electrons: Ackermann et al. 2014 §7.1's benchmark inverse-Compton model, dN/dE ∝ E^{−2.17}
//!   e^{−E/1.25 TeV}, holding 1.0×10⁵² erg above 1 GeV in the two bubbles.
//! - Field: a random field of 8.4 µG inside (Ackermann et al. 2014 §7.1, from the microwave haze;
//!   5–20 µG allowed). UF23 masked the bubbles in its fit, so nothing is counted twice.

use gx_core::units::PC_CM;
use libm::{erf, erfc, exp, sqrt};
use std::f64::consts::PI;

/// A separable Gaussian n₀ e^{−Σ((x_i − μ_i)/a_i)²} (H cm⁻³; pc).
#[derive(Clone, Copy, Debug)]
struct Gaussian {
    amplitude: f64,
    centre: [f64; 3],
    scale: [f64; 3],
}

impl Gaussian {
    fn point(&self, p: [f64; 3]) -> f64 {
        let q: f64 = (0..3).map(|i| (p[i] - self.centre[i]) / self.scale[i]).map(|u| u * u).sum();
        self.amplitude * exp(-q)
    }

    /// Mean over the axis-aligned cube of side `2·half` centred on `c`.
    fn cube_mean(&self, c: [f64; 3], half: f64) -> f64 {
        let mut product = self.amplitude;
        for i in 0..3 {
            let a = self.scale[i];
            let lo = (c[i] - half - self.centre[i]) / a;
            let hi = (c[i] + half - self.centre[i]) / a;
            product *= 0.5 * sqrt(PI) * a * erf_difference(lo, hi) / (2.0 * half);
        }
        product
    }

    /// ∫ n dt (H cm⁻³ pc) along `from + t·d` for t ∈ [0, length], `d` a unit vector.
    fn line(&self, from: [f64; 3], d: [f64; 3], length: f64) -> f64 {
        let (mut a, mut b, mut c) = (0.0, 0.0, 0.0);
        for i in 0..3 {
            let s = self.scale[i];
            let u = (from[i] - self.centre[i]) / s;
            let v = d[i] / s;
            a += v * v;
            b += 2.0 * u * v;
            c += u * u;
        }
        // Q(t) = a t² + b t + c = a (t + b/2a)² + c − b²/4a.
        let shift = b / (2.0 * a);
        let floor = (c - b * shift / 2.0).max(0.0);
        let root = sqrt(a);
        self.amplitude * exp(-floor) * 0.5 * sqrt(PI) / root * erf_difference(root * shift, root * (length + shift))
    }
}

/// erf(hi) − erf(lo) for lo ≤ hi, without cancellation in either tail.
fn erf_difference(lo: f64, hi: f64) -> f64 {
    if lo >= 0.0 {
        erfc(lo) - erfc(hi)
    } else if hi <= 0.0 {
        erfc(-hi) - erfc(-lo)
    } else {
        erf(hi) - erf(lo)
    }
}

const KPC: f64 = 1000.0;
/// Hydrogen nuclei per free electron in fully ionised gas.
const HYDROGEN_PER_ELECTRON: f64 = 1.0 / 1.2;

/// eROSITA bubbles: centres at ±7 kpc, Gaussian scales a and b (kpc).
const EROSITA_CENTRE_KPC: f64 = 7.0;
const EROSITA_OUTER_KPC: f64 = 4.2;
const EROSITA_INNER_KPC: f64 = 3.05;
/// Predehl et al. 2020: n_e = 0.002 cm⁻³ between 3 and 7 kpc; kT ≈ 0.3 keV.
const EROSITA_SHELL_ELECTRONS: f64 = 0.002;
const EROSITA_SHELL_RADII_KPC: (f64, f64) = (3.0, 7.0);
/// 0.3 keV in K (k_B = 8.617 333×10⁻⁵ eV K⁻¹).
pub(super) const EROSITA_TEMPERATURE: f64 = 300.0 / 8.617_333e-5;
/// Mach numbers of the bubbles' shocks (see `compression_excess`).
const EROSITA_MACH: f64 = 1.5;
const FERMI_MACH: f64 = 2.3;

/// Fermi bubbles: Miller & Bregman 2016's ellipsoids (kpc) and densities (cm⁻³).
const FERMI_CENTRE_KPC: f64 = 5.0;
const FERMI_SEMI_AXES_KPC: (f64, f64) = (3.0, 5.0);
const FERMI_SHELL_SEMI_AXES_KPC: (f64, f64) = (4.0, 6.0);
const FERMI_INTERIOR_ELECTRONS: f64 = 8.2e-4;
const FERMI_SHELL_ELECTRONS: f64 = 1.0e-3;
/// log T = 6.65, between the interior's 6.60 and the shell's 6.70.
pub(super) const FERMI_TEMPERATURE: f64 = 4.466_835_9e6;
/// Template edge width, in units of the ellipsoidal radius: the template falls from 1 to 0 across
/// 0.95–1.05 of it.
const FERMI_EDGE: f64 = 0.1;
/// Ackermann et al. 2014: random field inside the bubbles (µG).
pub(super) const FERMI_FIELD_RMS: f64 = 8.4;
/// Ackermann et al. 2014 benchmark electrons: index 2.17, cutoff 1.25 TeV, 1.0×10⁵² erg above 1 GeV.
const FERMI_ELECTRON_INDEX: f64 = 2.17;
const FERMI_ELECTRON_CUTOFF_GEV: f64 = 1250.0;
const FERMI_ELECTRON_ENERGY_ERG: f64 = 1.0e52;
const ERG_PER_GEV: f64 = 1.602_176_634e-3;
/// Speed of light (m s⁻¹), for intensities.
const LIGHT_M_S: f64 = 299_792_458.0;

/// The gas of the bubbles: per-bubble Gaussians (north and south) for each kind.
struct BubbleGas {
    erosita: [Gaussian; 4],
    fermi: [Gaussian; 2],
}

fn gas() -> &'static BubbleGas {
    use std::sync::OnceLock;
    static GAS: OnceLock<BubbleGas> = OnceLock::new();
    GAS.get_or_init(|| {
        // eROSITA: n₀ π^{3/2} (a³ − b³) holds the 3–7 kpc shell at Predehl's density.
        let (r_in, r_out) = EROSITA_SHELL_RADII_KPC;
        let shell_kpc3 = 4.0 / 3.0 * PI * (r_out * r_out * r_out - r_in * r_in * r_in);
        let (a, b) = (EROSITA_OUTER_KPC, EROSITA_INNER_KPC);
        let n0 = EROSITA_SHELL_ELECTRONS * HYDROGEN_PER_ELECTRON * shell_kpc3 / (PI * sqrt(PI) * (a * a * a - b * b * b));
        let sphere = |sign: f64, scale: f64, amplitude: f64| Gaussian {
            amplitude,
            centre: [0.0, 0.0, sign * EROSITA_CENTRE_KPC * KPC],
            scale: [scale * KPC; 3],
        };
        let erosita = [sphere(1.0, a, n0), sphere(1.0, b, -n0), sphere(-1.0, a, n0), sphere(-1.0, b, -n0)];
        // Fermi: n_FB over the ellipsoid plus n_shell over the shell, as hydrogen.
        let (h, v) = FERMI_SEMI_AXES_KPC;
        let (hs, vs) = FERMI_SHELL_SEMI_AXES_KPC;
        let interior = 4.0 / 3.0 * PI * h * h * v;
        let shell = 4.0 / 3.0 * PI * hs * hs * vs - interior;
        let held = (FERMI_INTERIOR_ELECTRONS * interior + FERMI_SHELL_ELECTRONS * shell) * HYDROGEN_PER_ELECTRON;
        let n_fermi = held / (PI * sqrt(PI) * hs * hs * vs);
        let ellipsoid = |sign: f64| Gaussian {
            amplitude: n_fermi,
            centre: [0.0, 0.0, sign * FERMI_CENTRE_KPC * KPC],
            scale: [hs * KPC, hs * KPC, vs * KPC],
        };
        BubbleGas { erosita, fermi: [ellipsoid(1.0), ellipsoid(-1.0)] }
    })
}

/// Hydrogen density (cm⁻³) of the bubbles' hot gas, (Fermi, eROSITA).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(super) struct Gas {
    pub fermi: f64,
    pub erosita: f64,
}

impl Gas {
    pub fn total(&self) -> f64 {
        self.fermi + self.erosita
    }
}

fn sum(gaussians: &[Gaussian], f: impl Fn(&Gaussian) -> f64) -> f64 {
    gaussians.iter().map(f).sum::<f64>().max(0.0)
}

pub(super) fn point(p: [f64; 3]) -> Gas {
    let g = gas();
    Gas { fermi: sum(&g.fermi, |x| x.point(p)), erosita: sum(&g.erosita, |x| x.point(p)) }
}

/// Mean hydrogen density (cm⁻³) over the cube of side `scale_pc` centred on `c`.
pub(super) fn cube_mean(c: [f64; 3], scale_pc: f64) -> f64 {
    if scale_pc <= 0.0 {
        return point(c).total();
    }
    let g = gas();
    let half = 0.5 * scale_pc;
    g.fermi.iter().chain(&g.erosita).map(|x| x.cube_mean(c, half)).sum::<f64>().max(0.0)
}

/// Hydrogen column (cm⁻²) along the straight line between two points.
pub(super) fn column(from: [f64; 3], to: [f64; 3]) -> f64 {
    let d = [to[0] - from[0], to[1] - from[1], to[2] - from[2]];
    let length = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    if length == 0.0 {
        return 0.0;
    }
    let unit = d.map(|c| c / length);
    let g = gas();
    g.fermi.iter().chain(&g.erosita).map(|x| x.line(from, unit, length)).sum::<f64>().max(0.0) * PC_CM
}

/// The Fermi bubbles' cosmic-ray and field template at `p` (pc): 1 inside, 0 outside, with an edge
/// that is smooth (every derivative continuous) and compact, so the template is exactly 0 beyond it.
pub(super) fn fermi_template(p: [f64; 3]) -> f64 {
    let (h, v) = FERMI_SEMI_AXES_KPC;
    let (x, y, z) = (p[0] / KPC, p[1] / KPC, p[2] / KPC);
    let dz = z.abs() - FERMI_CENTRE_KPC;
    let q = sqrt((x * x + y * y) / (h * h) + dz * dz / (v * v));
    1.0 - crate::morphology::smooth_transition((q - 1.0 + 0.5 * FERMI_EDGE) / FERMI_EDGE)
}

/// Volume (cm³) of the two template ellipsoids.
fn fermi_volume_cm3() -> f64 {
    let (h, v) = FERMI_SEMI_AXES_KPC;
    let kpc_cm = KPC * PC_CM;
    2.0 * 4.0 / 3.0 * PI * h * h * v * kpc_cm * kpc_cm * kpc_cm
}

/// Number density per GeV (cm⁻³ GeV⁻¹) of the Fermi bubbles' electrons at kinetic energy `e_gev`,
/// inside the template.
fn fermi_electron_density(e_gev: f64) -> f64 {
    use std::sync::OnceLock;
    static NORM: OnceLock<f64> = OnceLock::new();
    let norm = *NORM.get_or_init(|| {
        // ∫₁^∞ E · E^{−n} e^{−E/E_c} dE, by Gauss–Legendre in ln E on panels to 100 E_c.
        let (lo, hi) = (0.0_f64, libm::log(100.0 * FERMI_ELECTRON_CUTOFF_GEV));
        let panels = 64;
        let step = (hi - lo) / panels as f64;
        let mut energy = 0.0;
        for k in 0..panels {
            for (u, w) in gx_core::quadrature::GAUSS_LEGENDRE_8 {
                let e = exp(lo + step * (k as f64 + 0.5 + 0.5 * u));
                energy += 0.5 * step * w * e * e * libm::pow(e, -FERMI_ELECTRON_INDEX) * exp(-e / FERMI_ELECTRON_CUTOFF_GEV);
            }
        }
        FERMI_ELECTRON_ENERGY_ERG / ERG_PER_GEV / fermi_volume_cm3() / energy
    });
    norm * libm::pow(e_gev, -FERMI_ELECTRON_INDEX) * exp(-e_gev / FERMI_ELECTRON_CUTOFF_GEV)
}

/// Intensity (m⁻² s⁻¹ sr⁻¹ GeV⁻¹) of the Fermi bubbles' electrons at full template weight:
/// c n / 4π for ultra-relativistic electrons.
pub(super) fn fermi_electron_intensity(e_gev: f64) -> f64 {
    LIGHT_M_S * 1e6 * fermi_electron_density(e_gev) / (4.0 * PI)
}

/// Density compression r − 1 of the shock each bubble drives into the halo, from the
/// Rankine–Hugoniot jump r = (γ + 1)M² / ((γ − 1)M² + 2) with γ = 5/3: Mach 1.5 for the eROSITA
/// bubbles (Predehl et al. 2020, from 0.2 keV outside to 0.3 keV inside) and 2.3 for the Fermi
/// bubbles (Miller & Bregman 2016: expansion at 490 km s⁻¹ into a 2×10⁶ K halo, sound speed
/// 214 km s⁻¹).
fn compression_excess(mach: f64) -> f64 {
    let m2 = mach * mach;
    (8.0 / 3.0) * m2 / ((2.0 / 3.0) * m2 + 2.0) - 1.0
}

/// Temperature (K) of hot halo gas where the smooth halo has density `halo` (cm⁻³) at temperature
/// `halo_temperature` and the bubbles add `bubble`. The bubbles' gas is the halo swept up and
/// shocked: where a bubble's excess reaches the compression its shock gives, (r − 1) n_halo, all
/// the hot halo gas there is at the bubble's temperature; where it is less, that share of it.
pub(super) fn halo_temperature(halo: f64, bubble: Gas, halo_temperature: f64) -> f64 {
    let share = |excess: f64, mach: f64| {
        if halo > 0.0 { (excess / (compression_excess(mach) * halo)).min(1.0) } else if excess > 0.0 { 1.0 } else { 0.0 }
    };
    let (mut fermi, mut erosita) = (share(bubble.fermi, FERMI_MACH), share(bubble.erosita, EROSITA_MACH));
    let total = fermi + erosita;
    if total > 1.0 {
        fermi /= total;
        erosita /= total;
    }
    halo_temperature + fermi * (FERMI_TEMPERATURE - halo_temperature) + erosita * (EROSITA_TEMPERATURE - halo_temperature)
}
