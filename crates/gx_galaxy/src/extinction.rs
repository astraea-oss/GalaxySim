//! The **extinction law**: how interstellar dust dims light with wavelength, and the photometric
//! **bands** the medium's line query reports extinction in.
//!
//! The law is Gordon et al. 2023 (ApJ 950, 86; arXiv:2304.01991, "G23"), R_V-dependent and valid from
//! 0.0912 to 32 µm for R_V 2.3–5.6. It has no tables: it is piecewise analytic (an FM90 ultraviolet
//! curve, an optical quartic with three Drude features, an infrared broken power law with two
//! silicate features, joined by smoothstep blends at 0.30–0.33 µm and 0.9–1.1 µm), so it ports to
//! basic f64 and `libm` and is canonical (ADR 0005). The coefficients are the paper's; the
//! evaluation order follows the reference implementation, `dust_extinction` 1.7 `G23.evaluate`
//! (BSD-3-Clause, © 2017–2024 Karl Gordon), which this port matches to ~1e-15 (tests/extinction.rs).
//!
//! Every band's extinction comes from G23 at the band's effective wavelength. The per-band
//! coefficients of Schlafly & Finkbeiner 2011 (ApJ 737, 103, Table 6) belong to a different law
//! (Fitzpatrick 1999) on the SFD reddening scale; they serve only as a cross-check of G23's band
//! ratios and of the reddening scale (tests), not as the source of any band.

use crate::morphology::smoothstep;
use libm::{exp, pow};

/// The R_V of the diffuse interstellar medium the medium uses everywhere (Cardelli et al. 1989;
/// G23's average curve). The Galactic-plane mean is 3.32 ± 0.18 (Schlafly et al. 2016, ApJ 821, 78),
/// so a later ticket may vary it.
pub const R_V: f64 = 3.1;

/// G23's normalisation: their a(x) + b(x)(1/R_V − 1/3.1) is 0.9854 at V.
const NORMALISATION: f64 = 0.9854;

/// A Drude profile in x = 1/λ (or in λ: the form is symmetric under the swap).
fn drude(x: f64, amplitude: f64, centre: f64, width: f64) -> f64 {
    let w = width / centre;
    let d = x / centre - centre / x;
    amplitude * w * w / (d * d + w * w)
}

/// A modified (asymmetric) Drude profile in λ, for the silicate features: a Drude profile whose
/// width falls through the feature.
fn modified_drude(lambda: f64, amplitude: f64, centre: f64, width: f64, asymmetry: f64) -> f64 {
    let gamma = 2.0 * width / (1.0 + exp(asymmetry * (lambda - centre)));
    drude(lambda, amplitude, centre, gamma)
}

// Infrared, λ > 1.1 µm: a broken power law (scale, α₁, α₂, break, blend width) and two silicates.
const IR_SCALE: f64 = 0.38526;
const IR_ALPHA_1: f64 = 1.68467;
const IR_ALPHA_2: f64 = 0.78791;
const IR_BREAK_UM: f64 = 4.30578;
const IR_BREAK_WIDTH_UM: f64 = 4.78338;
const SILICATE_10: (f64, f64, f64, f64) = (0.06652, 9.8434, 2.21205, -0.24703);
const SILICATE_20: (f64, f64, f64, f64) = (0.0267, 19.58294, 17.0, -0.27);
const IR_B: (f64, f64) = (-1.01251, 1.06099);

fn infrared_a(lambda: f64) -> f64 {
    let first = IR_SCALE * pow(lambda, -IR_ALPHA_1);
    let second = IR_SCALE * (pow(IR_BREAK_UM, -IR_ALPHA_1) / pow(IR_BREAK_UM, -IR_ALPHA_2)) * pow(lambda, -IR_ALPHA_2);
    let t = smoothstep((lambda - (IR_BREAK_UM - 0.5 * IR_BREAK_WIDTH_UM)) / IR_BREAK_WIDTH_UM);
    let (a1, c1, w1, s1) = SILICATE_10;
    let (a2, c2, w2, s2) = SILICATE_20;
    first * (1.0 - t) + second * t + modified_drude(lambda, a1, c1, w1, s1) + modified_drude(lambda, a2, c2, w2, s2)
}

fn infrared_b(x: f64) -> f64 {
    IR_B.0 * pow(x, IR_B.1)
}

// Optical, 0.33–0.9 µm: a quartic in x plus three Drude features (amplitude, x₀, width).
const OPTICAL_A: ([f64; 5], [(f64, f64, f64); 3]) =
    ([-0.35848, 0.7122, 0.08746, -0.05403, 0.00674], [(0.03893, 2.288, 0.243), (0.02965, 2.054, 0.179), (0.01747, 1.587, 0.243)]);
const OPTICAL_B: ([f64; 5], [(f64, f64, f64); 3]) =
    ([0.12354, -2.68335, 2.01901, -0.39299, 0.03355], [(0.18453, 2.288, 0.243), (0.19728, 2.054, 0.179), (0.1713, 1.587, 0.243)]);

fn optical(x: f64, (polynomial, features): ([f64; 5], [(f64, f64, f64); 3])) -> f64 {
    let mut value = 0.0;
    let mut power = 1.0;
    for c in polynomial {
        value += c * power;
        power *= x;
    }
    features.iter().fold(value, |sum, &(amplitude, centre, width)| sum + drude(x, amplitude, centre, width))
}

// Ultraviolet, λ < 0.3 µm: Fitzpatrick & Massa 1990 (C1, C2, C3 bump, C4 far-UV, x₀, γ).
const ULTRAVIOLET_A: [f64; 6] = [0.81297, 0.2775, 1.06295, 0.11303, 4.60, 0.99];
const ULTRAVIOLET_B: [f64; 6] = [-2.97868, 1.89808, 3.10334, 0.65484, 4.60, 0.99];
const FAR_UV_START: f64 = 5.9;

fn ultraviolet(x: f64, [c1, c2, c3, c4, centre, gamma]: [f64; 6]) -> f64 {
    let d = x * x - centre * centre;
    let mut value = c1 + c2 * x + c3 * x * x / (d * d + x * x * gamma * gamma);
    if x >= FAR_UV_START {
        let y = x - FAR_UV_START;
        value += c4 * (0.5392 * y * y + 0.05644 * y * y * y);
    }
    value
}

/// The shortest and longest wavelengths (µm) G23 is defined at.
pub const WAVELENGTH_RANGE_UM: (f64, f64) = (0.0912, 32.0);

/// A(λ)/A(V), the extinction at `wavelength_um` (µm) relative to V, for a given R_V (G23).
/// Panics outside 0.0912–32 µm, where G23 is not defined.
pub fn relative_extinction(wavelength_um: f64, r_v: f64) -> f64 {
    let (shortest, longest) = WAVELENGTH_RANGE_UM;
    assert!((shortest..=longest).contains(&wavelength_um), "G23 is defined at 0.0912–32 µm, not {wavelength_um} µm");
    let (lambda, x) = (wavelength_um, 1.0 / wavelength_um);
    let (a, b) = if lambda > 1.1 {
        (infrared_a(lambda), infrared_b(x))
    } else if lambda >= 0.9 {
        let t = smoothstep((lambda - 0.9) / 0.2);
        ((1.0 - t) * optical(x, OPTICAL_A) + t * infrared_a(lambda), (1.0 - t) * optical(x, OPTICAL_B) + t * infrared_b(x))
    } else if lambda > 0.33 {
        (optical(x, OPTICAL_A), optical(x, OPTICAL_B))
    } else if lambda >= 0.3 {
        let t = smoothstep((lambda - 0.3) / 0.03);
        (
            (1.0 - t) * ultraviolet(x, ULTRAVIOLET_A) + t * optical(x, OPTICAL_A),
            (1.0 - t) * ultraviolet(x, ULTRAVIOLET_B) + t * optical(x, OPTICAL_B),
        )
    } else {
        (ultraviolet(x, ULTRAVIOLET_A), ultraviolet(x, ULTRAVIOLET_B))
    };
    (a + b * (1.0 / r_v - 1.0 / 3.1)) / NORMALISATION
}

/// A photometric band the line query reports extinction in, at its effective wavelength.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Band {
    LandoltU,
    LandoltB,
    LandoltV,
    LandoltR,
    LandoltI,
    SdssU,
    SdssG,
    SdssR,
    SdssI,
    SdssZ,
    Ps1G,
    Ps1R,
    Ps1I,
    Ps1Z,
    Ps1Y,
    UkirtJ,
    UkirtH,
    UkirtK,
    UkirtLPrime,
    TwoMassJ,
    TwoMassH,
    TwoMassKs,
}

impl Band {
    pub const ALL: [Band; 22] = [
        Band::LandoltU,
        Band::LandoltB,
        Band::LandoltV,
        Band::LandoltR,
        Band::LandoltI,
        Band::SdssU,
        Band::SdssG,
        Band::SdssR,
        Band::SdssI,
        Band::SdssZ,
        Band::Ps1G,
        Band::Ps1R,
        Band::Ps1I,
        Band::Ps1Z,
        Band::Ps1Y,
        Band::UkirtJ,
        Band::UkirtH,
        Band::UkirtK,
        Band::UkirtLPrime,
        Band::TwoMassJ,
        Band::TwoMassH,
        Band::TwoMassKs,
    ];

    /// Effective wavelength (µm). Landolt, SDSS, Pan-STARRS1 and UKIRT: the throughput-weighted mean
    /// wavelength for a 7000 K source of Schlafly & Finkbeiner 2011, Table 6. 2MASS: the isophotal
    /// wavelengths of Cohen, Wheaton & Megeath 2003 (AJ 126, 1090). Gaia's broad bands depend on the
    /// source's colour and are left to the Gaia extinction ticket (#55).
    pub fn wavelength_um(self) -> f64 {
        match self {
            Band::LandoltU => 0.35082,
            Band::LandoltB => 0.43290,
            Band::LandoltV => 0.54217,
            Band::LandoltR => 0.64278,
            Band::LandoltI => 0.80484,
            Band::SdssU => 0.35868,
            Band::SdssG => 0.47167,
            Band::SdssR => 0.61651,
            Band::SdssI => 0.74759,
            Band::SdssZ => 0.89229,
            Band::Ps1G => 0.48767,
            Band::Ps1R => 0.62001,
            Band::Ps1I => 0.75208,
            Band::Ps1Z => 0.86653,
            Band::Ps1Y => 0.97063,
            Band::UkirtJ => 1.24829,
            Band::UkirtH => 1.65884,
            Band::UkirtK => 2.18977,
            Band::UkirtLPrime => 3.77725,
            Band::TwoMassJ => 1.235,
            Band::TwoMassH => 1.662,
            Band::TwoMassKs => 2.159,
        }
    }

    /// A_band / E(B−V) for the medium's dust: R_V · A(λ_eff)/A(V) under G23 at R_V = 3.1.
    pub fn extinction_per_reddening(self) -> f64 {
        R_V * relative_extinction(self.wavelength_um(), R_V)
    }
}
