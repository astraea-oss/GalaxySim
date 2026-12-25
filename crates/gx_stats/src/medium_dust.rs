//! Infrared emission of the medium's atomic-gas dust heated by its own starlight (#56): the
//! `medium` rows for dust temperature, power and DIRBE brightness per hydrogen atom.
//!
//! Every row divides the emission of the dust carried by atomic gas (cold and warm H I) by the
//! atomic hydrogen beside it, as the surveys correlate far-infrared maps with 21 cm columns:
//!
//! - Dust temperatures follow Planck Collaboration 2011 XXI: the emission per H I atom in
//!   Galactocentric rings, fitted with a modified blackbody of fixed β = 1.8 over 100–500 µm
//!   (Planck's own fit spans IRIS 100 µm and its 857, 545 and 353 GHz bands). Band values are
//!   I_ν = ⟨νI_ν⟩/ν at the band's nominal wavelength, the νI_ν = const convention both use. Their
//!   ring edges (R₀ = 8.5 kpc) are scaled to this model's solar radius.
//! - Power per H follows Planck Collaboration 2014 XI's dust radiance per H I atom at high
//!   latitude, and the DIRBE rows Arendt et al. 1998's emission per H I column (as tabulated by Li
//!   & Draine 2001, Table 4), both from Sol over |b| > 15°.
//!
//! Dust in atomic gas counts as the hydrogen the emission table assumes (its dust-to-gas ratio), so
//! the model's dust-to-gas gradient shows in these rows as it would in the sky.
use crate::score::{Estimate, Row};
use gx_core::units::HYDROGEN_MASS;
use gx_galaxy::medium::{Medium, Phase, Sample};
use gx_galaxy::model::SUN;
use gx_galaxy::morphology::SOLAR_RADIUS_PC;
use gx_sky::{DustState, InfraredBand, Starlight, dust_to_hydrogen_mass_ratio, emission_per_hydrogen, power_per_hydrogen};
use libm::{cos, exp, expm1, log, sin, sqrt};
use std::f64::consts::{PI, TAU};

/// Planck Collaboration 2011 XXI's Galactocentric ring edges (kpc, for R₀ = 8.5 kpc).
const PLANCK_R0_KPC: f64 = 8.5;
const INNER_RING_KPC: (f64, f64) = (1.5, 4.2);
const SOLAR_RING_KPC: (f64, f64) = (7.1, 9.8);
const OUTER_RING_KPC: (f64, f64) = (9.8, 25.0);

/// Bands of the temperature fit and its fixed emissivity index.
const FIT_BANDS: [InfraredBand; 5] = [InfraredBand::Far100, InfraredBand::Far160, InfraredBand::Submm250, InfraredBand::Submm350, InfraredBand::Submm500];
const BETA: f64 = 1.8;

const SPEED_OF_LIGHT_UM_HZ: f64 = 2.997_924_58e14;

/// Dust carried by atomic gas, as hydrogen at the emission table's dust-to-gas ratio, and the
/// atomic hydrogen itself (both cm⁻³).
fn atomic(s: &Sample, dust_per_h_g: f64) -> (f64, f64) {
    let dust = s.dust[Phase::ColdAtomic] + s.dust[Phase::WarmAtomic];
    (dust / dust_per_h_g, s.density[Phase::ColdAtomic] + s.density[Phase::WarmAtomic])
}

fn dust_per_hydrogen_g() -> f64 {
    dust_to_hydrogen_mass_ratio() * HYDROGEN_MASS * 1e3
}

/// Emission per atomic H (W sr⁻¹, ⟨νj_ν⟩ in each of `bands`) and dust power per atomic H (W),
/// pooled over weighted sample points.
#[derive(Default)]
struct PerAtom {
    emission: Vec<f64>,
    power: f64,
    hydrogen: f64,
}
impl PerAtom {
    fn new(bands: usize) -> Self {
        PerAtom { emission: vec![0.0; bands], ..Default::default() }
    }
    fn add(&mut self, starlight: &Starlight, bands: &[InfraredBand], p: [f64; 3], s: &Sample, weight: f64) {
        let (dust_h, atomic_h) = atomic(s, dust_per_hydrogen_g());
        self.hydrogen += weight * atomic_h;
        if dust_h <= 0.0 {
            return;
        }
        let u = starlight.intensity(p);
        for (e, &band) in self.emission.iter_mut().zip(bands) {
            *e += weight * dust_h * emission_per_hydrogen(band, u, DustState::Diffuse);
        }
        self.power += weight * dust_h * power_per_hydrogen(u, DustState::Diffuse);
    }
    fn merge(mut self, other: PerAtom) -> PerAtom {
        for (a, b) in self.emission.iter_mut().zip(&other.emission) {
            *a += b;
        }
        self.power += other.power;
        self.hydrogen += other.hydrogen;
        self
    }
    fn emission_per_atom(&self) -> Vec<f64> {
        self.emission.iter().map(|e| e / self.hydrogen).collect()
    }
}

/// Sums `item(i, acc)` over `0..n` on the sky crate's worker threads, each taking every
/// `WORKERS`-th index; partial sums merge in thread order, so the result is deterministic.
fn pooled(n: usize, bands: usize, item: impl Fn(usize, &mut PerAtom) + Sync) -> PerAtom {
    let workers = gx_sky::WORKERS.min(n).max(1);
    std::thread::scope(|scope| {
        let handles: Vec<_> = (0..workers)
            .map(|w| {
                let item = &item;
                scope.spawn(move || {
                    let mut acc = PerAtom::new(bands);
                    (w..n).step_by(workers).for_each(|i| item(i, &mut acc));
                    acc
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().expect("dust row worker")).fold(PerAtom::new(bands), PerAtom::merge)
    })
}

/// Emission spectrum per H I atom in a Galactocentric ring (Planck's edges, scaled to R₀), over
/// the gas layer's full height about the warped mid-plane.
fn ring_spectrum(medium: &Medium, starlight: &Starlight, ring_kpc: (f64, f64)) -> Vec<f64> {
    const RADII: usize = 12;
    const AZIMUTHS: usize = 48;
    const HEIGHTS: usize = 48;
    const HALF_HEIGHT_PC: f64 = 3000.0;
    let scale = SOLAR_RADIUS_PC / PLANCK_R0_KPC;
    let (lo, hi) = (ring_kpc.0 * scale, ring_kpc.1 * scale);
    let sum = pooled(RADII * AZIMUTHS, FIT_BANDS.len(), |n, acc| {
        let (i, j) = (n / AZIMUTHS, n % AZIMUTHS);
        // Equal-area annuli: uniform weights cover the ring's area.
        let r = sqrt(lo * lo + (i as f64 + 0.5) / RADII as f64 * (hi * hi - lo * lo));
        let phi = (j as f64 + 0.5) * TAU / AZIMUTHS as f64;
        let (x, y) = (r * cos(phi), r * sin(phi));
        let mid = medium.midplane_pc(x, y);
        for k in 0..HEIGHTS {
            let z = mid + ((k as f64 + 0.5) / HEIGHTS as f64 * 2.0 - 1.0) * HALF_HEIGHT_PC;
            let p = [x, y, z];
            acc.add(starlight, &FIT_BANDS, p, &medium.sample(p, 0.0), 1.0);
        }
    });
    sum.emission_per_atom()
}

/// ν^β B_ν(T) up to a constant, at wavelength λ (µm).
fn modified_blackbody(lambda_um: f64, t: f64) -> f64 {
    // hc/k = 14387.77 µm K.
    let nu = SPEED_OF_LIGHT_UM_HZ / lambda_um;
    let x = 14_387.77 / (lambda_um * t);
    exp((3.0 + BETA) * log(nu / 1e12)) / expm1(x)
}

/// Colour temperature (K) of a β = 1.8 modified blackbody fitted in log to the band intensities
/// I_ν = ⟨νI_ν⟩/ν at nominal wavelengths.
fn colour_temperature(spectrum: &[f64]) -> f64 {
    let misfit = |t: f64| {
        let r: Vec<f64> = FIT_BANDS
            .iter()
            .zip(spectrum)
            .map(|(b, &e)| {
                let lambda = b.wavelength_um();
                log(e * lambda / SPEED_OF_LIGHT_UM_HZ) - log(modified_blackbody(lambda, t))
            })
            .collect();
        let mean = r.iter().sum::<f64>() / r.len() as f64;
        r.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>()
    };
    // Golden-section search over a bracket wide enough for any interstellar dust.
    let (mut a, mut b) = (5.0, 60.0);
    let g = (sqrt(5.0) - 1.0) / 2.0;
    for _ in 0..80 {
        let (c, d) = (b - g * (b - a), a + g * (b - a));
        if misfit(c) < misfit(d) {
            b = d;
        } else {
            a = c;
        }
    }
    0.5 * (a + b)
}

/// Emission per atomic H in `bands` and power per atomic H, pooled over sightlines from Sol at
/// |b| > 15° through the whole gas layer (column-weighted, as a correlation slope weights them).
fn high_latitude(medium: &Medium, starlight: &Starlight, bands: &[InfraredBand]) -> PerAtom {
    const DIRECTIONS: usize = 800;
    const STOP_HEIGHT_PC: f64 = 4000.0;
    let min_sin_b = sin(15.0 * PI / 180.0);
    pooled(DIRECTIONS, bands.len(), |i, acc| {
        // Fibonacci sphere: equal solid angle per direction.
        let z = 1.0 - 2.0 * (i as f64 + 0.5) / DIRECTIONS as f64;
        if z.abs() < min_sin_b {
            return;
        }
        let a = i as f64 * PI * (3.0 - sqrt(5.0));
        let rho = sqrt(1.0 - z * z);
        let d = [rho * cos(a), rho * sin(a), z];
        let mut s = 0.0;
        while (s * z).abs() < STOP_HEIGHT_PC {
            // Fine steps through the Local Bubble's wall, then growing with distance.
            let ds = (0.03 * s).max(4.0);
            let at = s + 0.5 * ds;
            let p = [SUN[0] + at * d[0], SUN[1] + at * d[1], SUN[2] + at * d[2]];
            acc.add(starlight, bands, p, &medium.sample(p, 0.0), ds);
            s += ds;
        }
    })
}

/// I_ν in MJy sr⁻¹ per 10²⁰ H cm⁻² from ⟨νj_ν⟩ per H (W sr⁻¹) in a band.
fn mjy_sr_per_1e20(emission_w_sr: f64, band: InfraredBand) -> f64 {
    emission_w_sr * 1e20 * 1e4 / (SPEED_OF_LIGHT_UM_HZ / band.wavelength_um()) / 1e-20
}

/// The rows for one galaxy's medium and its starlight grid ([`Starlight::of`]).
pub fn rows(medium: &Medium, starlight: &Starlight) -> Vec<Row> {
    let temperature = |ring| colour_temperature(&ring_spectrum(medium, starlight, ring));
    let dirbe = [InfraredBand::Mid12, InfraredBand::Far100, InfraredBand::Submm250];
    let high = high_latitude(medium, starlight, &dirbe);
    let per_atom = high.emission_per_atom();
    let exact = |key: &str, label: &str, value: f64| Row::new(key, label, Estimate::Value(value, 0.0), 1);
    // DL07's grains reach a β = 1.8 colour temperature of 18.7 K at U = 1, about 1 K warmer than
    // Planck finds dust in H I at the solar circle: their far-infrared emissivity is too low for
    // their absorption (Planck Intermediate Results 2016 XXIX), so the solar and outer rings run
    // warm. They wait on dust with a higher far-infrared emissivity (THEMIS), not on tuning. The
    // same emissivity leaves DIRBE's 100 and 240 µm per H below their central values and Planck's
    // power per H above its own, all three inside their ranges.
    const EMISSIVITY: &str = "follow-up to #56: far-IR grain emissivity (THEMIS)";
    // One factor sets U = 1 at the Sun. The seed's own starlight there is 1.14 times the observed field
    // since its young groups come from the clouds, few of them near Sol (1.40 before), so the same factor
    // makes the field elsewhere 23% brighter.
    const SPARSE_NEAR_SOL: &str = "follow-up to #64: this galaxy happens to have few young groups near Sol, where U is set to 1, so its field elsewhere is 23% brighter than in v33; and far-IR grain emissivity (THEMIS)";
    vec![
        exact("ir_dust_temperature_inner", "Dust colour temperature in H I, 1.5–4.2 kpc ring (β = 1.8, 100–500 µm; K)", temperature(INNER_RING_KPC)).pending(SPARSE_NEAR_SOL),
        exact("ir_dust_temperature_solar", "Dust colour temperature in H I, 7.1–9.8 kpc ring (β = 1.8, 100–500 µm; K)", temperature(SOLAR_RING_KPC)).pending(EMISSIVITY),
        exact("ir_dust_temperature_outer", "Dust colour temperature in H I, 9.8–25 kpc ring (β = 1.8, 100–500 µm; K)", temperature(OUTER_RING_KPC)).pending(EMISSIVITY),
        exact("ir_dust_power_per_hydrogen", "Dust power per H I atom from Sol at |b| > 15° (10⁻³¹ W)", high.power / high.hydrogen / 1e-31)
            .pending("the draw of young groups near Sol: Model 34 was inside at seed 42 (3.9) but not at seed 43 (4.6)"),
        exact("ir_dirbe_12um_per_hydrogen", "12 µm emission per H I column from Sol at |b| > 15° (MJy sr⁻¹ per 10²⁰ cm⁻²)", mjy_sr_per_1e20(per_atom[0], dirbe[0]))
            .pending("follow-up to #56: PAH charge balance"),
        exact("ir_dirbe_100um_per_hydrogen", "100 µm emission per H I column from Sol at |b| > 15° (MJy sr⁻¹ per 10²⁰ cm⁻²)", mjy_sr_per_1e20(per_atom[1], dirbe[1])),
        exact("ir_dirbe_240um_per_hydrogen", "250 µm (DIRBE 240 µm) emission per H I column from Sol at |b| > 15° (MJy sr⁻¹ per 10²⁰ cm⁻²)", mjy_sr_per_1e20(per_atom[2], dirbe[2])),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn colour_temperature_recovers_a_modified_blackbody() {
        // Band values of an 18 K, β = 1.8 source in the νI_ν convention: ⟨νI_ν⟩ = ν I_ν.
        let spectrum: Vec<f64> = FIT_BANDS
            .iter()
            .map(|b| {
                let lambda = b.wavelength_um();
                modified_blackbody(lambda, 18.0) * SPEED_OF_LIGHT_UM_HZ / lambda
            })
            .collect();
        assert!((colour_temperature(&spectrum) - 18.0).abs() < 1e-3);
    }
}

