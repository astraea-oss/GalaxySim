//! The Milky Way seen face-on from far outside (an orthographic view from the north Galactic pole),
//! with and without its interstellar dust, and the share of all starlight the dust absorbs.
use crate::{Bands, LuminosityFunction, luminosity_functions_at, model, parallel};
use gx_galaxy::{
    extinction::{Band, R_V, relative_extinction},
    medium::Medium,
};

const HALF_HEIGHT_PC: f64 = 15000.;
/// Segment edges above and below the dust mid-plane (pc): fine through the dust and young-star
/// layers, coarse in the halo.
fn offsets() -> Vec<f64> {
    let mut up: Vec<f64> = (0..20).map(|k| 20. * k as f64).collect();
    up.extend((4..15).map(|k| 100. * k as f64));
    up.extend([1500., 2000., 3000., 5000., 8000., HALF_HEIGHT_PC]);
    let mut all: Vec<f64> = up.iter().skip(1).rev().map(|z| -z).collect();
    all.extend(up);
    all
}

/// A face-on view: square pixels of `pixel_pc`, row-major in y then x, covering ±`half_width_pc`.
pub struct FaceOn {
    pub pixel_pc: f64,
    pub half_width_pc: f64,
    /// Pixels per side.
    pub width: usize,
    /// Radiance seen from the north per requested band (band-integrated W m⁻² sr⁻¹), with dust.
    pub radiance_w_m2_sr: Vec<Vec<f64>>,
    /// The same without interstellar dust.
    pub intrinsic_w_m2_sr: Vec<Vec<f64>>,
    /// Share of the stellar bolometric luminosity absorbed by dust, over all directions.
    pub absorbed_fraction: f64,
}

impl FaceOn {
    /// Galactocentric (x, y) of a pixel's centre.
    pub fn centre(&self, i: usize) -> (f64, f64) {
        let c = |k: usize| -self.half_width_pc + (k as f64 + 0.5) * self.pixel_pc;
        (c(i % self.width), c(i / self.width))
    }
    /// The pixel containing (x, y), if inside the view.
    pub fn index(&self, x: f64, y: f64) -> Option<usize> {
        let k = |v: f64| {
            let k = ((v + self.half_width_pc) / self.pixel_pc).floor();
            (0. ..self.width as f64).contains(&k).then_some(k as usize)
        };
        Some(k(y)? * self.width + k(x)?)
    }
}

/// Draine 2003 (ApJ 598, 1017) albedo and scattering asymmetry g = ⟨cos θ⟩ of Milky Way R_V = 3.1
/// dust (Weingartner & Draine 2001 grains), from `kext_albedo_WD_MW_3.1_60_D03.all`:
/// (wavelength µm, albedo, g).
const OPTICS: [(f64, f64, f64); 35] = [
    (0.0933, 0.246, 0.656), (0.1023, 0.285, 0.649), (0.110, 0.323, 0.659), (0.1202, 0.349, 0.675),
    (0.1288, 0.369, 0.680), (0.1413, 0.386, 0.677), (0.1549, 0.416, 0.659), (0.1698, 0.464, 0.636),
    (0.1862, 0.515, 0.601), (0.2042, 0.516, 0.571), (0.215, 0.503, 0.557), (0.2225, 0.512, 0.550),
    (0.2399, 0.557, 0.542), (0.2630, 0.589, 0.545), (0.2884, 0.604, 0.553), (0.3162, 0.620, 0.561),
    (0.3631, 0.643, 0.570), (0.4169, 0.660, 0.569), (0.470, 0.672, 0.560), (0.547, 0.677, 0.538),
    (0.6166, 0.676, 0.513), (0.6918, 0.669, 0.482), (0.802, 0.654, 0.438), (0.912, 0.636, 0.396),
    (1.0, 0.615, 0.363), (1.2023, 0.581, 0.294), (1.38, 0.555, 0.251), (1.65, 0.515, 0.205),
    (1.9055, 0.478, 0.169), (2.2387, 0.430, 0.124), (2.630, 0.378, 0.076), (3.162, 0.312, 0.025),
    (3.890, 0.234, -0.018), (4.75, 0.161, -0.042), (5.623, 0.106, -0.052),
];

/// Interpolate one column of [`OPTICS`] in log wavelength, clamped to the table's ends.
fn optics(lambda: f64, column: impl Fn(&(f64, f64, f64)) -> f64) -> f64 {
    let i = OPTICS.partition_point(|a| a.0 <= lambda).clamp(1, OPTICS.len() - 1) - 1;
    let (a, b) = (&OPTICS[i], &OPTICS[i + 1]);
    let t = ((lambda.ln() - a.0.ln()) / (b.0.ln() - a.0.ln())).clamp(0., 1.);
    column(a) + t * (column(b) - column(a))
}

/// Dust albedo at a wavelength (µm).
pub(crate) fn albedo(lambda: f64) -> f64 {
    optics(lambda, |r| r.1).clamp(0., 1.)
}

/// Scattering asymmetry g = ⟨cos θ⟩ at a wavelength (µm).
pub(crate) fn asymmetry(lambda: f64) -> f64 {
    optics(lambda, |r| r.2)
}

/// Effective face-on attenuation factor `τ_* / τ_ext = sqrt((1 − ω)(1 − ω g))` at `lambda` µm
/// (Rybicki & Lightman §1.7 with Draine 2003 albedo ω and asymmetry g), accounting for dust
/// scattering returning photons into the face-on beam.
pub(crate) fn effective_attenuation_factor(lambda: f64) -> f64 {
    let w = albedo(lambda);
    let g = asymmetry(lambda);
    ((1. - w) * (1. - w * g)).max(0.).sqrt()
}

/// Analytic boost of light by every order of dust scattering: light that interacts with dust
/// (with probability p before escaping) is scattered with probability ω, and the scattered light,
/// taken as isotropic, interacts again with the same probability, so the orders sum to
/// 1/(1 − ωp).
pub(crate) fn multiple_scattering_boost(albedo: f64, interact: f64) -> f64 {
    1. / (1. - albedo * interact.clamp(0., 1.))
}

/// Wavelength bins (µm) for the energy budget: the Lyman limit to 10 µm, log-spaced.
const BINS: usize = 48;
const SHORTEST: f64 = 0.0912;
const LONGEST: f64 = 10.;
fn bin_edge(k: usize) -> f64 {
    SHORTEST * (LONGEST / SHORTEST).powf(k as f64 / BINS as f64)
}

/// Fraction of a blackbody's power at wavelengths shorter than hc/(x k T), i.e. at x' > x.
pub(crate) fn planck_above(x: f64) -> f64 {
    let mut sum = 0.;
    for n in 1..200 {
        let n = n as f64;
        let term = (-n * x).exp() * (x * x * x / n + 3. * x * x / (n * n) + 6. * x / (n * n * n) + 6. / (n * n * n * n));
        sum += term;
        if term < 1e-12 * sum {
            break;
        }
    }
    sum * 15. / std::f64::consts::PI.powi(4)
}

impl LuminosityFunction {
    /// Mean luminosity per draw in each bin (L☉), with the total (including light outside the
    /// bins) last.
    fn spectrum(&self) -> &[f64] {
        let lf = self;
        lf.spectrum.get_or_init(|| {
            const HC_K: f64 = 14387.77; // µm K
            let mut out = vec![0.; BINS + 1];
            for (&[l, t], w) in lf.bolometric.iter().zip(&lf.weights) {
                let (l, t) = (w * f64::from(l), f64::from(t));
                let below = |lambda: f64| planck_above(HC_K / (lambda * t));
                let mut previous = below(bin_edge(0));
                for (k, o) in out.iter_mut().take(BINS).enumerate() {
                    let next = below(bin_edge(k + 1));
                    *o += l * (next - previous);
                    previous = next;
                }
                out[BINS] += l;
            }
            out.iter().map(|v| v / lf.draws).collect()
        })
    }
}

/// E₂(x) = ∫₁^∞ e^(−xt)/t² dt, the escape probability of isotropic light from depth x in a slab.
pub(crate) fn e2(x: f64) -> f64 {
    if x <= 0. {
        return 1.;
    }
    let e1 = if x < 1. {
        let mut sum = -std::f64::consts::EULER_GAMMA - x.ln();
        let (mut term, mut k) = (1., 1.);
        loop {
            term *= -x / k;
            let add = -term / k;
            sum += add;
            if add.abs() < 1e-16 {
                break;
            }
            k += 1.;
        }
        sum
    } else {
        // Continued fraction (modified Lentz).
        let mut b = x + 1.;
        let mut c = 1e300;
        let mut d = 1. / b;
        let mut h = d;
        for i in 1..200 {
            let a = -((i * i) as f64);
            b += 2.;
            d = 1. / (a * d + b);
            c = b + a / c;
            let delta = c * d;
            h *= delta;
            if (delta - 1.).abs() < 1e-15 {
                break;
            }
        }
        h * (-x).exp()
    };
    (-x).exp() - x * e1
}

/// The galaxy face-on in the requested bands (any of [`crate::BANDS`] or [`crate::UltravioletBand::ALL`]), pixels of `pixel_pc` over
/// ±`half_width_pc`. Light comes from the model's densities and luminosity functions (no resolved
/// stars: every star counts), dimmed by the medium's columns.
///
/// The absorbed share treats each column as a plane-parallel slab and follows the scattered light:
/// a star's light at each wavelength interacts with dust with probability
/// p = 1 − ½[E₂(τ_up) + E₂(τ_down)], dust absorbs the share 1 − ω of each interaction, and the
/// scattered rest, taken as isotropic, interacts again with the same probability
/// ([`multiple_scattering_boost`]). Stellar spectra are
/// blackbodies at each star's temperature; light shortward of the Lyman limit counts towards the
/// total but is not absorbed by dust.
pub fn face_on(seed: u64, bands: &[impl Into<crate::SkyBand> + Copy], pixel_pc: f64, half_width_pc: f64) -> FaceOn {
    let sky_bands: Vec<crate::SkyBand> = bands.iter().map(|&b| b.into()).collect();
    let bands = Bands::new(&sky_bands);
    let effective_attenuation: Vec<f64> = sky_bands
        .iter()
        .zip(&bands.relative_extinction)
        .map(|(&sb, &r)| {
            let lambda = match sb {
                crate::SkyBand::Optical(b) => b.wavelength_um(),
                crate::SkyBand::Ultraviolet(b) => b.wavelength_um(),
                crate::SkyBand::Infrared(b) => b.wavelength_um(),
                crate::SkyBand::Line(_) => 0.55,
            };
            r * effective_attenuation_factor(lambda)
        })
        .collect();
    let m = Medium::shared(seed);
    let width = (2. * half_width_pc / pixel_pc).round() as usize;
    let offsets = offsets();
    let lambdas: Vec<f64> = (0..BINS).map(|k| (bin_edge(k) * bin_edge(k + 1)).sqrt()).collect();
    let extinction: Vec<f64> = lambdas.iter().map(|&l| relative_extinction(l, R_V)).collect();
    let albedos: Vec<f64> = lambdas.iter().map(|&l| albedo(l)).collect();
    let mut warm: Vec<()> = vec![(); crate::LUMINOSITY_FUNCTIONS.len()];
    parallel(&mut warm, |i, _| {
        crate::LUMINOSITY_FUNCTIONS[i].spectrum();
    });
    let view = FaceOn {
        pixel_pc,
        half_width_pc,
        width,
        radiance_w_m2_sr: Vec::new(),
        intrinsic_w_m2_sr: Vec::new(),
        absorbed_fraction: 0.,
    };
    // Per pixel: attenuated and intrinsic radiance per band, absorbed and total luminosity.
    let mut pixels: Vec<(Vec<f64>, Vec<f64>, f64, f64)> = vec![Default::default(); width * width];
    parallel(&mut pixels, |i, out| {
        let (x, y) = view.centre(i);
        let nb = bands.slots.len();
        let (mut seen, mut intrinsic) = (vec![0.; nb], vec![0.; nb]);
        let (mut absorbed, mut total) = (0., 0.);
        if x.hypot(y) <= crate::DISC_RADIUS_PC {
            let z0 = m.midplane_pc(x, y);
            let edges: Vec<f64> = offsets.iter().map(|o| (z0 + o).clamp(-HALF_HEIGHT_PC, HALF_HEIGHT_PC)).collect();
            let columns: Vec<f64> = edges
                .windows(2)
                .map(|e| m.column([x, y, e[0]], [x, y, e[1]]).extinction(Band::LandoltV))
                .collect();
            // A_V above each edge, and below it.
            let mut above = vec![0.; edges.len()];
            for k in (0..columns.len()).rev() {
                above[k] = above[k + 1] + columns[k];
            }
            let total_av = above[0];
            for (k, e) in edges.windows(2).enumerate() {
                let ds = e[1] - e[0];
                if ds <= 0. {
                    continue;
                }
                let pos = [x, y, 0.5 * (e[0] + e[1])];
                let densities = model::densities(pos, true);
                let (over, within) = (above[k + 1], columns[k]);
                let under = total_av - above[k];
                for (lf, weight) in luminosity_functions_at(pos) {
                    let lf = &crate::LUMINOSITY_FUNCTIONS[lf];
                    let density = weight * densities[lf.component.population()];
                    if density <= 0. || lf.magnitudes.is_empty() {
                        continue;
                    }
                    for (b, (slot, r)) in bands.slots.iter().zip(&effective_attenuation).enumerate() {
                        let slot = slot.expect("the face-on view holds starlight only");
                        let light = 100. * density * ds * lf.prefix(slot).last().unwrap();
                        // Mean transmission of light emitted uniformly through the segment.
                        let (a, d) = (over * r, within * r);
                        let mixing = if d > 1e-9 { (1. - 10f64.powf(-0.4 * d)) / (0.4 * std::f64::consts::LN_10 * d) } else { 1. };
                        seen[b] += light * 10f64.powf(-0.4 * a) * mixing;
                        intrinsic[b] += light;
                    }
                    let spectrum = lf.spectrum();
                    total += density * ds * spectrum[BINS];
                    for j in 0..BINS {
                        let tau = |av: f64| (av + 0.5 * within) * extinction[j] / 1.085_736;
                        let interact = 1. - 0.5 * (e2(tau(over)) + e2(tau(under)));
                        let boost = multiple_scattering_boost(albedos[j], interact);
                        absorbed += density * ds * spectrum[j] * (1. - albedos[j]) * interact * boost;
                    }
                }
            }
        }
        *out = (seen, intrinsic, absorbed, total);
    });
    let nb = bands.slots.len();
    let (absorbed, total) = pixels.iter().fold((0., 0.), |(a, t), p| (a + p.2, t + p.3));
    FaceOn {
        radiance_w_m2_sr: (0..nb).map(|b| pixels.iter().map(|p| p.0[b]).collect()).collect(),
        intrinsic_w_m2_sr: (0..nb).map(|b| pixels.iter().map(|p| p.1[b]).collect()).collect(),
        absorbed_fraction: absorbed / total,
        ..view
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn effective_attenuation_matches_draine_optics() {
        // V band (~0.55 µm): ω ≈ 0.677, g ≈ 0.538 -> sqrt(0.323 * 0.636) ≈ 0.453.
        let v = effective_attenuation_factor(Band::LandoltV.wavelength_um());
        assert!((0.43..=0.48).contains(&v), "V effective attenuation factor {v:.4} out of range");
        // Ks band (~2.16 µm): lower albedo (~0.43) -> weaker scattering return, closer to pure extinction.
        let ks = effective_attenuation_factor(Band::TwoMassKs.wavelength_um());
        assert!(ks > v && (0.70..=0.78).contains(&ks), "Ks effective attenuation factor {ks:.4} out of range");
        // Mid-IR (5.6 µm): ω ≈ 0.106 -> near pure absorption (~0.95).
        let mir = effective_attenuation_factor(5.6);
        assert!(mir > 0.90 && mir <= 1.0, "5.6 µm effective attenuation factor {mir:.4} out of range");
    }
}
