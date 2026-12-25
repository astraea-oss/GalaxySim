//! **Nebular lines** (#58), visual-only (ADR 0005, 0007): what ionised gas emits in the recombination
//! and forbidden lines, from the medium's own densities and temperatures, the ionising stars of each
//! **H II region**, and our own photoionisation and shock grids (`data/nebular_lines.json`, written
//! by `gx_stats reduce-nebular` with Cloudy; see `data/README.md`).
//!
//! - **Hα** is recombination: 4πj = n_e n_p ε(T), with ε = 3.7466×10⁻²⁵ T₄^−1.0018 e^(−0.0590/T₄)
//!   erg cm³ s⁻¹, PyNeb 1.1.32's case B (Storey & Hummer 1995) fitted over 5000–15 000 K to 0.3%
//!   (Luridiana, Morisset & Shaw 2015, A&A 573, A42). The other hydrogen lines and He I λ5876 are
//!   PyNeb's case B ratios to Hα, the latter per He⁺/H⁺ with He/H = 0.0851 (GASS10).
//! - **Forbidden lines** are ratios to Hα per ionic abundance, A T₄^b e^(−c/T₄) (PyNeb fits at
//!   n_e = 10 cm⁻³, energy units; the four of `research/line-emission.md` §1.3 and the rest fitted the
//!   same way), times (X/H)(X^i/X)/(H⁺/H) and, for [S II], [O II] and [N II], the collisional
//!   de-excitation factor at the gas's electron density (PyNeb, 8000 K).
//! - **Abundances** follow Méndez-Delgado et al. 2022 (MNRAS 510, 4436): 12 + log(O/H) = 8.86 −
//!   0.044 R, N 8.20 − 0.063 R, S 7.20 − 0.035 R (R in kpc, t² = 0).
//! - **Ionic fractions** come from the Cloudy grid: per H II region model (ionising-star T_eff, log U
//!   at the inner face, O/H), recombination-weighted fractions and the electron temperature in bins
//!   of the share of recombinations reached from the inner face, so [O III] fills the inside and
//!   [S II], [N II] and [O I] peak at the ionisation front. Warm ionised gas takes a whole model's
//!   recombination-weighted fractions at its own ionisation parameter, with the medium's derived
//!   temperature.
//! - **Shocks** (radiative supernova remnants): the grid's time-integrated emission per gram of gas
//!   cooling behind a shock of the remnant's speed.
use crate::bracket;
use crate::photometry::BANDS;
use gx_galaxy::extinction::{Band, R_V, relative_extinction};
use std::sync::LazyLock;

/// A narrow band of pure line emission: no starlight or continuum, every listed line in full.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum LineBand {
    /// Hα λ6563 alone.
    HAlpha,
    /// [N II] λλ6548, 6583.
    NitrogenII,
    /// [O III] λλ4959, 5007.
    OxygenIII,
    /// [S II] λλ6716, 6731.
    SulphurII,
}

impl LineBand {
    pub const ALL: [LineBand; 4] = [LineBand::HAlpha, LineBand::NitrogenII, LineBand::OxygenIII, LineBand::SulphurII];

    pub(crate) fn lines(self) -> &'static [Line] {
        match self {
            LineBand::HAlpha => &[Line::HAlpha],
            LineBand::NitrogenII => &[Line::NII6548, Line::NII6583],
            LineBand::OxygenIII => &[Line::OIII4959, Line::OIII5007],
            LineBand::SulphurII => &[Line::SII6716, Line::SII6731],
        }
    }

    /// Wavelength (µm) of the band's strongest line.
    pub fn wavelength_um(self) -> f64 {
        let lines = self.lines();
        lines[lines.len() - 1].spec().wavelength_a * 1e-4
    }
}

/// The ions whose fractions the grid holds, in its column order.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Ion {
    HII,
    HeII,
    OI,
    OII,
    OIII,
    NII,
    SII,
    SIII,
}
pub(crate) const IONS: usize = 8;

/// Elements with a gradient: index into [`abundances`].
#[derive(Clone, Copy)]
enum Element {
    O,
    N,
    S,
}

/// How a line's emissivity relative to Hα is computed.
#[derive(Clone, Copy)]
enum Kind {
    /// A hydrogen line: ratio A T₄^b e^(−c/T₄) to Hα.
    Hydrogen,
    /// He I: the same per He⁺/H⁺ times He/H.
    Helium,
    /// A collisionally excited line of an ion of an element.
    Forbidden(Element, Ion),
}

pub(crate) struct LineSpec {
    pub wavelength_a: f64,
    kind: Kind,
    fit: (f64, f64, f64),
    /// Emissivity relative to its low-density value at n_e = 1, 10, 30, 100, 300, 10³, 3×10³, 10⁴,
    /// 3×10⁴, 10⁵ cm⁻³ (PyNeb, 8000 K), if it is density sensitive.
    density: Option<[f64; 10]>,
}

const DENSITY_NODES: [f64; 10] = [1., 10., 30., 100., 300., 1e3, 3e3, 1e4, 3e4, 1e5];
const S_II_6716: [f64; 10] = [1.0, 0.9950, 0.9841, 0.9482, 0.8628, 0.6744, 0.4478, 0.2280, 0.0991, 0.0336];
const S_II_6731: [f64; 10] = [1.0, 1.0029, 1.0090, 1.0283, 1.0677, 1.1058, 1.0013, 0.6459, 0.3099, 0.1094];
const O_II_3727: [f64; 10] = [1.0, 0.9977, 0.9928, 0.9763, 0.9351, 0.8285, 0.6462, 0.3757, 0.1724, 0.0597];
const N_II: [f64; 10] = [1.0, 0.9840, 0.9697, 0.9667, 0.9761, 0.9782, 0.9587, 0.8845, 0.7215, 0.4381];

/// Every line the bake emits.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Line {
    OII3727,
    HDelta,
    HGamma,
    HBeta,
    OIII4959,
    OIII5007,
    HeI5876,
    OI6300,
    OI6364,
    NII6548,
    HAlpha,
    NII6583,
    SII6716,
    SII6731,
    SIII9069,
    SIII9531,
    PaBeta,
    PaAlpha,
    BrGamma,
}

pub(crate) const LINES: usize = 19;
pub(crate) const ALL_LINES: [Line; LINES] = [
    Line::OII3727,
    Line::HDelta,
    Line::HGamma,
    Line::HBeta,
    Line::OIII4959,
    Line::OIII5007,
    Line::HeI5876,
    Line::OI6300,
    Line::OI6364,
    Line::NII6548,
    Line::HAlpha,
    Line::NII6583,
    Line::SII6716,
    Line::SII6731,
    Line::SIII9069,
    Line::SIII9531,
    Line::PaBeta,
    Line::PaAlpha,
    Line::BrGamma,
];

/// [O I] λ6364 is λ6300/3.13 and [S III] λ9531 is 2.47 × λ9069 (fixed by their transition
/// probabilities, PyNeb); the fits below are of each doublet's sum, split by these shares.
const O_I_6300_SHARE: f64 = 3.13 / 4.13;
const S_III_9531_SHARE: f64 = 2.47 / 3.47;

impl Line {
    pub(crate) fn index(self) -> usize {
        self as usize
    }

    pub(crate) fn spec(self) -> LineSpec {
        use Element::*;
        use Kind::*;
        let (wavelength_a, kind, fit, density) = match self {
            Line::OII3727 => (3727.4, Forbidden(O, Ion::OII), (4.1163e5, 0.6353, 3.7368), Some(O_II_3727)),
            Line::HDelta => (4101.7, Hydrogen, (9.4629e-2, 0.0642, 0.0465), None),
            Line::HGamma => (4340.5, Hydrogen, (1.7060e-1, 0.0575, 0.0432), None),
            Line::HBeta => (4861.3, Hydrogen, (3.6066e-1, 0.0406, 0.0330), None),
            Line::OIII4959 => (4958.9, Forbidden(O, Ion::OIII), (5.4733e4, 0.7170, 2.8085), None),
            Line::OIII5007 => (5006.8, Forbidden(O, Ion::OIII), (1.6332e5, 0.7170, 2.8085), None),
            Line::HeI5876 => (5875.6, Helium, (4.9193e-1, -0.1856, 0.0318), None),
            Line::OI6300 => (6300.3, Forbidden(O, Ion::OI), (3.2066e4 * O_I_6300_SHARE, 1.2324, 2.5904), None),
            Line::OI6364 => (6363.8, Forbidden(O, Ion::OI), (3.2066e4 * (1. - O_I_6300_SHARE), 1.2324, 2.5904), None),
            Line::NII6548 => (6548.0, Forbidden(N, Ion::NII), (4.8984e4, 0.5760, 2.1242), Some(N_II)),
            Line::HAlpha => (6562.8, Hydrogen, (1., 0., 0.), None),
            Line::NII6583 => (6583.4, Forbidden(N, Ion::NII), (1.4412e5, 0.5760, 2.1242), Some(N_II)),
            Line::SII6716 => (6716.4, Forbidden(S, Ion::SII), (6.7467e5, 0.4898, 2.0840), Some(S_II_6716)),
            Line::SII6731 => (6730.8, Forbidden(S, Ion::SII), (4.5852e5, 0.5350, 2.0641), Some(S_II_6731)),
            Line::SIII9069 => (9068.6, Forbidden(S, Ion::SIII), (3.2935e5 * (1. - S_III_9531_SHARE), 0.6772, 1.4206), None),
            Line::SIII9531 => (9530.6, Forbidden(S, Ion::SIII), (3.2935e5 * S_III_9531_SHARE, 0.6772, 1.4206), None),
            Line::PaBeta => (12818.1, Hydrogen, (5.9045e-2, -0.1358, 0.0347), None),
            Line::PaAlpha => (18751.0, Hydrogen, (1.1943e-1, -0.2048, 0.0085), None),
            Line::BrGamma => (21655.0, Hydrogen, (1.0152e-2, -0.2217, 0.0432), None),
        };
        LineSpec { wavelength_a, kind, fit, density }
    }

    /// Extinction relative to Landolt V's A_V (G23 at the line's wavelength).
    pub(crate) fn extinction_per_av(self) -> f64 {
        R_V * relative_extinction(self.spec().wavelength_a * 1e-4, R_V) / Band::LandoltV.extinction_per_reddening()
    }
}

/// He/H by number (GASS10, Cloudy's default solar set, as the grid uses).
const HELIUM: f64 = 0.0851;

/// 4πj_Hα / (n_e n_p) (erg cm³ s⁻¹), case B.
pub(crate) fn h_alpha_emissivity(temperature: f64) -> f64 {
    let t = temperature * 1e-4;
    3.7466e-25 * t.powf(-1.0018) * (-0.0590 / t).exp()
}

/// O, N and S per hydrogen nucleus at Galactocentric radius `radius_pc` (Méndez-Delgado et al. 2022).
pub(crate) fn abundances(radius_pc: f64) -> [f64; 3] {
    let r = radius_pc * 1e-3;
    GRADIENTS.map(|(a, b)| 10f64.powf(a + b * r - 12.))
}

pub(crate) const GRADIENTS: [(f64, f64); 3] = [(8.86, -0.044), (8.20, -0.063), (7.20, -0.035)];

/// 12 + log(O/H) at a radius.
pub(crate) fn oxygen(radius_pc: f64) -> f64 {
    GRADIENTS[0].0 + GRADIENTS[0].1 * radius_pc * 1e-3
}

/// The ionisation state of a parcel: fractions of [`Ion`] and the electron temperature (K).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct Ionisation {
    pub fractions: [f64; IONS],
    pub temperature: f64,
}

/// The interval of [`DENSITY_NODES`] holding a density, and how far along it in log density it lies.
fn density_place(electrons: f64) -> (usize, f64) {
    static LOGS: LazyLock<[f64; DENSITY_NODES.len()]> = LazyLock::new(|| DENSITY_NODES.map(f64::ln));
    let logs = &*LOGS;
    let x = electrons.max(DENSITY_NODES[0]).ln();
    let i = logs.partition_point(|&n| n <= x).clamp(1, logs.len() - 1) - 1;
    (i, ((x - logs[i]) / (logs[i + 1] - logs[i])).clamp(0., 1.))
}

/// Every line's emissivity relative to Hα (energy units) in gas of this ionisation, electron
/// density (cm⁻³) and abundances (O, N, S per H).
pub(crate) fn ratios(state: &Ionisation, electrons: f64, abundance: [f64; 3]) -> [f64; LINES] {
    quenched(thin_ratios(state, abundance), electrons)
}

/// [`ratios`] in the thinnest gas, where no collision quenches a line: all that depends on the state.
pub(crate) fn thin_ratios(state: &Ionisation, abundance: [f64; 3]) -> [f64; LINES] {
    let t = state.temperature.max(1000.) * 1e-4;
    let hydrogen = state.fractions[Ion::HII as usize].max(1e-6);
    ALL_LINES.map(|line| {
        let spec = line.spec();
        let (a, b, c) = spec.fit;
        let shape = a * t.powf(b) * (-c / t).exp();
        let per_ion = match spec.kind {
            Kind::Hydrogen => 1.,
            Kind::Helium => HELIUM * state.fractions[Ion::HeII as usize] / hydrogen,
            Kind::Forbidden(element, ion) => abundance[element as usize] * state.fractions[ion as usize] / hydrogen,
        };
        shape * per_ion
    })
}

/// [`thin_ratios`] at an electron density (cm⁻³).
pub(crate) fn quenched(thin: [f64; LINES], electrons: f64) -> [f64; LINES] {
    let (i, t) = density_place(electrons);
    std::array::from_fn(|k| thin[k] * ALL_LINES[k].spec().density.map_or(1., |d| d[i] + t * (d[i + 1] - d[i])))
}

// ---------------------------------------------------------------------------------------------
// The Cloudy grids.

pub(crate) struct Grids {
    temperatures: Vec<f64>,
    log_u: Vec<f64>,
    oxygen: Vec<f64>,
    /// Per model ([t][u][o] flattened): per recombination-share bin, the fractions, T_e and share.
    models: Vec<Vec<[f64; IONS + 2]>>,
    /// Shock speeds (km/s) and per speed each line's emission (erg per gram of gas swept up).
    speeds: Vec<f64>,
    shocks: Vec<[f64; LINES]>,
}

pub(crate) static GRIDS: LazyLock<Grids> = LazyLock::new(|| Grids::parse(include_str!("../../../data/nebular_lines.json")));

/// A model's bins, with the state of the nearest bin that has one (the later of two) in those no zone of
/// the model fell in. At low ionisation parameters a single thick zone can absorb the light of several
/// bins; the table leaves the rest at zero, temperature included. They keep their share of nothing.
fn filled(bins: Vec<[f64; IONS + 2]>) -> Vec<[f64; IONS + 2]> {
    let held: Vec<usize> = (0..bins.len()).filter(|&k| bins[k][IONS + 1] > 0.).collect();
    (0..bins.len())
        .map(|k| {
            let nearest = *held.iter().rev().min_by_key(|&&h| h.abs_diff(k)).expect("a model absorbs its light");
            let mut bin = bins[nearest];
            bin[IONS + 1] = bins[k][IONS + 1];
            bin
        })
        .collect()
}

impl Grids {
    fn parse(text: &str) -> Grids {
        let v: serde_json::Value = serde_json::from_str(text).expect("nebular line table");
        let floats = |x: &serde_json::Value| -> Vec<f64> { x.as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect() };
        let hii = &v["hii"];
        let models = hii["models"]
            .as_array()
            .unwrap()
            .iter()
            .map(|m| filled(m["bins"].as_array().unwrap().iter().map(|b| floats(b).try_into().unwrap()).collect()))
            .collect();
        let shock = v["shock"]["models"].as_array().unwrap();
        let speeds = shock.iter().map(|m| m["speed_km_s"].as_f64().unwrap()).collect();
        let shocks = shock.iter().map(|m| shock_lines(&m["log_erg_per_g"])).collect();
        Grids { temperatures: floats(&hii["temperature_k"]), log_u: floats(&hii["log_u"]), oxygen: floats(&hii["oxygen"]), models, speeds, shocks }
    }

    /// Bins of the model interpolated (trilinearly, clamped to the grid) to a star temperature, an
    /// ionisation parameter and 12 + log(O/H).
    pub(crate) fn hii(&self, temperature: f64, log_u: f64, oxygen: f64) -> Vec<[f64; IONS + 2]> {
        let (i, a) = bracket(&self.temperatures, temperature);
        let (j, b) = bracket(&self.log_u, log_u);
        let (k, c) = bracket(&self.oxygen, oxygen);
        let (nu, no) = (self.log_u.len(), self.oxygen.len());
        let bins = self.models[0].len();
        let mut out = vec![[0.; IONS + 2]; bins];
        for (di, wi) in [(0, 1. - a), (1, a)] {
            for (dj, wj) in [(0, 1. - b), (1, b)] {
                for (dk, wk) in [(0, 1. - c), (1, c)] {
                    let w = wi * wj * wk;
                    if w == 0. {
                        continue;
                    }
                    for (o, m) in out.iter_mut().zip(&self.models[((i + di) * nu + j + dj) * no + k + dk]) {
                        for (x, y) in o.iter_mut().zip(m) {
                            *x += w * y;
                        }
                    }
                }
            }
        }
        out
    }

    /// A whole model's recombination-weighted ionic fractions and temperature.
    pub(crate) fn whole(&self, temperature: f64, log_u: f64, oxygen: f64) -> Ionisation {
        let bins = self.hii(temperature, log_u, oxygen);
        let total: f64 = bins.iter().map(|b| b[IONS + 1]).sum();
        let mut state = Ionisation::default();
        for b in &bins {
            let w = b[IONS + 1] / total;
            for (f, x) in state.fractions.iter_mut().zip(b) {
                *f += w * x;
            }
            state.temperature += w * b[IONS];
        }
        state
    }

    /// Each line's emission (erg per gram swept up) of a radiative shock at `speed` km/s.
    pub(crate) fn shock(&self, speed: f64) -> [f64; LINES] {
        let (i, t) = bracket(&self.speeds, speed);
        let (a, b) = (&self.shocks[i], &self.shocks[i + 1]);
        std::array::from_fn(|k| if a[k] > 0. && b[k] > 0. { (a[k].ln() * (1. - t) + b[k].ln() * t).exp() } else { 0. })
    }
}

/// A shock model's lines from the Cloudy lines it kept: the doublets' partners follow from their
/// fixed ratios, the higher hydrogen lines from Hβ by case B (a fair stand-in for the collisional
/// excitation a cooling shock adds), He I and the infrared lines are left out.
fn shock_lines(log: &serde_json::Value) -> [f64; LINES] {
    let get = |k: &str| log[k].as_f64().map_or(0., |v| 10f64.powf(v));
    let mut out = [0.; LINES];
    let h_beta = get("h_beta");
    let case_b = |line: Line| line.spec().fit.0 / Line::HBeta.spec().fit.0 * h_beta;
    out[Line::HAlpha.index()] = get("h_alpha");
    out[Line::HBeta.index()] = h_beta;
    out[Line::HGamma.index()] = case_b(Line::HGamma);
    out[Line::HDelta.index()] = case_b(Line::HDelta);
    out[Line::NII6583.index()] = get("n_ii_6583");
    out[Line::NII6548.index()] = get("n_ii_6583") / 2.94;
    out[Line::SII6716.index()] = get("s_ii_6716");
    out[Line::SII6731.index()] = get("s_ii_6731");
    out[Line::OIII5007.index()] = get("o_iii_5007");
    out[Line::OIII4959.index()] = get("o_iii_5007") / 2.98;
    out[Line::OI6300.index()] = get("o_i_6300");
    out[Line::OI6364.index()] = get("o_i_6300") * (1. - O_I_6300_SHARE) / O_I_6300_SHARE;
    out[Line::OII3727.index()] = get("o_ii_3727");
    out[Line::SIII9531.index()] = get("s_iii_9531");
    out[Line::SIII9069.index()] = get("s_iii_9531") * (1. - S_III_9531_SHARE) / S_III_9531_SHARE;
    out
}

// ---------------------------------------------------------------------------------------------
// Lines inside the broad bands.

/// Each line's transmission relative to the filter's peak, for every band of [`BANDS`], in
/// [`ALL_LINES`] order: the SVO Filter Profile Service curves (Rodrigo & Solano 2020) the zero
/// points come from (Generic/Bessell, 2MASS, SLOAN/SDSS), read at the lines' air wavelengths. A
/// line of radiance I adds I × this to a band's band-integrated radiance, which is defined against
/// the peak through the effective width.
const IN_BAND: [[f64; LINES]; 13] = [
    [0.994, 0.05, 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.],
    [0.058, 0.978, 0.961, 0.467, 0.366, 0.319, 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.],
    [0., 0., 0., 0.112, 0.337, 0.48, 0.489, 0.135, 0.101, 0.035, 0.032, 0.028, 0.016, 0.016, 0., 0., 0., 0., 0.],
    [0., 0., 0., 0., 0., 0., 0.963, 0.93, 0.911, 0.836, 0.829, 0.818, 0.77, 0.762, 0., 0., 0., 0., 0.],
    [0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.068, 0., 0., 0., 0.],
    [0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.64, 0., 0.],
    [0.; LINES],
    [0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.907],
    [0.948, 0.002, 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.],
    [0.005, 0.55, 0.751, 0.95, 0.975, 0.986, 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.],
    [0., 0., 0., 0., 0., 0., 0.912, 0.994, 0.999, 0.994, 0.991, 0.986, 0.659, 0.591, 0., 0., 0., 0., 0.],
    [0., 0., 0., 0., 0., 0., 0., 0., 0., 0.001, 0.001, 0.001, 0.018, 0.025, 0., 0., 0., 0., 0.],
    [0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.656, 0.313, 0., 0., 0.],
];

/// Per line, the weight it carries into a requested band: the filter's relative transmission for a
/// broad band, 1 for a line in a line band, none in the infrared bands.
pub(crate) fn weights(band: crate::SkyBand) -> [f64; LINES] {
    match band {
        crate::SkyBand::Optical(b) => {
            let slot = BANDS.iter().position(|&x| x == b).expect("band with a colour table");
            IN_BAND[slot]
        }
        crate::SkyBand::Line(l) => {
            let mut w = [0.; LINES];
            for line in l.lines() {
                w[line.index()] = 1.;
            }
            w
        }
        // Every line here is longward of 3700 Å.
        crate::SkyBand::Ultraviolet(_) => [0.; LINES],
        // The infrared bands start at 3.3 µm, past every line here (Brγ is 2.17 µm).
        crate::SkyBand::Infrared(_) => [0.; LINES],
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_bin_of_every_h_ii_model_holds_a_state_and_its_own_share() {
        for model in &GRIDS.models {
            assert!((model.iter().map(|b| b[IONS + 1]).sum::<f64>() - 1.).abs() < 1e-4);
            assert!(model.iter().all(|b| b[IONS] > 1000. && b[Ion::HII as usize] > 0.), "{model:?}");
        }
    }

    /// Research L1: EM = 2.75 T₄^0.9 I_Hα(R) pc cm⁻⁶, to 3%.
    #[test]
    fn h_alpha_matches_the_wham_emission_measure_relation() {
        for t in [6000., 8000., 10_000., 12_000.] {
            // 1 pc cm⁻⁶ of emission measure, in rayleighs: 4πI / (10⁶ photons cm⁻² s⁻¹ sr⁻¹ × 4π).
            let photons = h_alpha_emissivity(t) * 3.0857e18 / (6.626e-27 * 2.998e10 / 6562.8e-8);
            let rayleigh = photons / 1e6;
            let expected = 1. / (2.75 * (t / 1e4).powf(0.9));
            assert!((rayleigh / expected - 1.).abs() < 0.03, "{t} K: {rayleigh} R per pc cm⁻⁶ against {expected}");
        }
    }

    /// Research §1.6's worked classical H II region: T₄ 0.70, S⁺/S 0.25, N⁺/N 0.8 at R = 8.2 kpc
    /// gives [S II] λ6716/Hα ≈ 0.06 and [N II] λ6583/Hα ≈ 0.22.
    #[test]
    fn the_worked_h_ii_region_ratios_come_back() {
        let mut state = Ionisation { temperature: 7000., ..Default::default() };
        state.fractions[Ion::HII as usize] = 1.;
        state.fractions[Ion::SII as usize] = 0.25;
        state.fractions[Ion::NII as usize] = 0.8;
        let r = ratios(&state, 1., abundances(8200.));
        assert!((r[Line::SII6716.index()] - 0.06).abs() < 0.01, "{}", r[Line::SII6716.index()]);
        assert!((r[Line::NII6583.index()] - 0.22).abs() < 0.03, "{}", r[Line::NII6583.index()]);
        // Fixed doublet ratios.
        assert!((r[Line::OIII5007.index()] - 2.98 * r[Line::OIII4959.index()]).abs() < 1e-12);
        assert!((r[Line::NII6583.index()] / r[Line::NII6548.index()] - 2.94).abs() < 0.01);
        assert!((r[Line::HAlpha.index()] - 1.).abs() < 1e-12);
    }

    /// Research L6: the [S II] doublet ratio falls from 1.45 at low density to ~0.45.
    #[test]
    fn the_s_ii_doublet_tracks_density() {
        let mut state = Ionisation { temperature: 9000., ..Default::default() };
        state.fractions[Ion::HII as usize] = 1.;
        state.fractions[Ion::SII as usize] = 0.5;
        let doublet = |n: f64| {
            let r = ratios(&state, n, abundances(8200.));
            r[Line::SII6716.index()] / r[Line::SII6731.index()]
        };
        assert!((doublet(1.) - 1.45).abs() < 0.05, "{}", doublet(1.));
        assert!((doublet(1e3) - 0.90).abs() < 0.06, "{}", doublet(1e3));
        assert!((doublet(1e4) - 0.52).abs() < 0.06, "{}", doublet(1e4));
    }

    /// Hα and the [N II] doublet sit in R and r, [O III] in V and g, and nothing optical in H.
    #[test]
    fn broad_bands_hold_the_lines_in_their_passbands() {
        let r = weights(crate::SkyBand::Optical(Band::LandoltR));
        assert!(r[Line::HAlpha.index()] > 0.8 && r[Line::NII6583.index()] > 0.8 && r[Line::OIII5007.index()] == 0.);
        let g = weights(crate::SkyBand::Optical(Band::SdssG));
        assert!(g[Line::OIII5007.index()] > 0.9 && g[Line::HAlpha.index()] == 0.);
        assert!(weights(crate::SkyBand::Optical(Band::TwoMassH)).iter().all(|&w| w == 0.));
        let s = weights(crate::SkyBand::Line(LineBand::SulphurII));
        assert_eq!(s.iter().sum::<f64>(), 2.);
    }
}
