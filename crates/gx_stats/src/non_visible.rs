//! The `non_visible_bands` group (#60): the radio and γ-ray sky bake from Sol against HI4PI 21 cm,
//! Dame et al.'s CO, Haslam 408 MHz, WMAP's 22.8 GHz K band and Fermi's diffuse γ rays, as means
//! over regions of the sky; and the **Fermi bubbles**' γ-ray luminosity, intensity, spectrum and
//! extent against Ackermann et al. 2014.
//!
//! The survey values are region means reduced offline by `gx_stats reduce-radio`
//! ([`crate::reduce_radio`]) with the same [`PROFILES`] and kept only in
//! `data/published_targets.json` (ADR 0003). Haslam and WMAP carry zero levels the model has no
//! business matching (survey offsets, the extragalactic background; WMAP subtracts the
//! background's monopole and dipole), so their rows are differences from the polar caps.

use crate::score::{Estimate, Row};
use gx_galaxy::model::SUN;
use gx_sky::radio::{Emission, GAMMA_ENERGIES, RadioBand, RadioRequest, gamma_energy, sight_lines};

/// A region of the sky: Galactic longitude from `longitude.0` to `longitude.1` (degrees, either
/// may be negative or above 180) and |b| between `latitude.0` and `latitude.1`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Region {
    pub longitude: (f64, f64),
    pub latitude: (f64, f64),
}

impl Region {
    pub fn contains(&self, l_deg: f64, b_deg: f64) -> bool {
        let b = b_deg.abs();
        if b < self.latitude.0 || b > self.latitude.1 {
            return false;
        }
        let l = (l_deg - self.longitude.0).rem_euclid(360.0);
        l <= self.longitude.1 - self.longitude.0
    }
}

pub const PLANE_INNER: Region = Region { longitude: (-30.0, 30.0), latitude: (0.0, 5.0) };
pub const PLANE_OUTER: Region = Region { longitude: (150.0, 210.0), latitude: (0.0, 5.0) };
pub const CENTRE: Region = Region { longitude: (-5.0, 5.0), latitude: (0.0, 2.0) };
/// Away from the plane in the outer Galaxy, clear of Loop I and the Fermi bubbles.
pub const MID_OUTER: Region = Region { longitude: (90.0, 270.0), latitude: (10.0, 30.0) };
pub const HIGH: Region = Region { longitude: (0.0, 360.0), latitude: (50.0, 90.0) };
/// The polar caps that Haslam and WMAP rows are measured from.
pub const CAPS: Region = Region { longitude: (0.0, 360.0), latitude: (80.0, 90.0) };

/// What a row measures in a survey or in the model.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Survey {
    /// HI4PI N_HI (cm⁻²), optically thin.
    Hi4pi,
    /// Dame et al. 2001 W_CO (K km s⁻¹).
    Dame,
    /// Haslam 408 MHz brightness temperature above the caps (K).
    Haslam,
    /// WMAP K-band Rayleigh–Jeans brightness temperature above the caps (µK).
    Wmap,
    /// Fermi-LAT diffuse γ-ray energy intensity, 0.1–100 GeV (W m⁻² sr⁻¹).
    Fermi,
    /// Fermi-LAT diffuse photon index from the energy intensity per decade, 1–10 and 10–100 GeV.
    FermiIndex,
}

#[derive(Clone, Copy, Debug)]
pub enum Tolerance {
    Relative(f64),
    Absolute(f64),
}

pub struct Profile {
    pub key: &'static str,
    pub label: &'static str,
    pub survey: Survey,
    pub region: Region,
    pub tolerance: Tolerance,
}

/// Every survey row. Tolerances are model choices: ±25% in the plane and ±30% off it (as
/// research/magnetic-field-cosmic-rays.md §4.1 suggests for Haslam), ±35% for CO (X_CO's ±30%),
/// and ±0.1 in photon index.
pub const PROFILES: [Profile; 19] = [
    Profile { key: "hi21_plane_inner", label: "HI4PI N_HI, |l| < 30°, |b| < 5° (cm⁻²)", survey: Survey::Hi4pi, region: PLANE_INNER, tolerance: Tolerance::Relative(0.25) },
    Profile { key: "hi21_plane_outer", label: "HI4PI N_HI, 150° < l < 210°, |b| < 5° (cm⁻²)", survey: Survey::Hi4pi, region: PLANE_OUTER, tolerance: Tolerance::Relative(0.25) },
    Profile { key: "hi21_mid_outer", label: "HI4PI N_HI, 90° < l < 270°, 10° < |b| < 30° (cm⁻²)", survey: Survey::Hi4pi, region: MID_OUTER, tolerance: Tolerance::Relative(0.3) },
    Profile { key: "hi21_high", label: "HI4PI N_HI, |b| > 50° (cm⁻²)", survey: Survey::Hi4pi, region: HIGH, tolerance: Tolerance::Relative(0.3) },
    Profile { key: "co_plane_inner", label: "Dame CO W_CO, |l| < 30°, |b| < 5° (K km/s)", survey: Survey::Dame, region: PLANE_INNER, tolerance: Tolerance::Relative(0.35) },
    Profile { key: "co_plane_outer", label: "Dame CO W_CO, 150° < l < 210°, |b| < 5° (K km/s)", survey: Survey::Dame, region: PLANE_OUTER, tolerance: Tolerance::Relative(0.35) },
    Profile { key: "co_centre", label: "Dame CO W_CO, |l| < 5°, |b| < 2° (K km/s)", survey: Survey::Dame, region: CENTRE, tolerance: Tolerance::Relative(0.35) },
    Profile { key: "haslam_plane_inner", label: "Haslam 408 MHz, |l| < 30°, |b| < 5°, above |b| > 80° (K)", survey: Survey::Haslam, region: PLANE_INNER, tolerance: Tolerance::Relative(0.25) },
    Profile { key: "haslam_plane_outer", label: "Haslam 408 MHz, 150° < l < 210°, |b| < 5°, above |b| > 80° (K)", survey: Survey::Haslam, region: PLANE_OUTER, tolerance: Tolerance::Relative(0.25) },
    Profile { key: "haslam_mid_outer", label: "Haslam 408 MHz, 90° < l < 270°, 10° < |b| < 30°, above |b| > 80° (K)", survey: Survey::Haslam, region: MID_OUTER, tolerance: Tolerance::Relative(0.3) },
    Profile { key: "wmap23_plane_inner", label: "WMAP 22.8 GHz, |l| < 30°, |b| < 5°, above |b| > 80° (µK, Rayleigh–Jeans)", survey: Survey::Wmap, region: PLANE_INNER, tolerance: Tolerance::Relative(0.3) },
    Profile { key: "wmap23_plane_outer", label: "WMAP 22.8 GHz, 150° < l < 210°, |b| < 5°, above |b| > 80° (µK, Rayleigh–Jeans)", survey: Survey::Wmap, region: PLANE_OUTER, tolerance: Tolerance::Relative(0.3) },
    Profile { key: "wmap23_mid_outer", label: "WMAP 22.8 GHz, 90° < l < 270°, 10° < |b| < 30°, above |b| > 80° (µK, Rayleigh–Jeans)", survey: Survey::Wmap, region: MID_OUTER, tolerance: Tolerance::Relative(0.3) },
    Profile { key: "gamma_plane_inner", label: "Fermi diffuse γ rays 0.1–100 GeV, |l| < 30°, |b| < 5° (W m⁻² sr⁻¹)", survey: Survey::Fermi, region: PLANE_INNER, tolerance: Tolerance::Relative(0.3) },
    Profile { key: "gamma_plane_outer", label: "Fermi diffuse γ rays 0.1–100 GeV, 150° < l < 210°, |b| < 5° (W m⁻² sr⁻¹)", survey: Survey::Fermi, region: PLANE_OUTER, tolerance: Tolerance::Relative(0.3) },
    Profile { key: "gamma_mid_outer", label: "Fermi diffuse γ rays 0.1–100 GeV, 90° < l < 270°, 10° < |b| < 30° (W m⁻² sr⁻¹)", survey: Survey::Fermi, region: MID_OUTER, tolerance: Tolerance::Relative(0.3) },
    Profile { key: "gamma_high", label: "Fermi diffuse γ rays 0.1–100 GeV, |b| > 50° (W m⁻² sr⁻¹)", survey: Survey::Fermi, region: HIGH, tolerance: Tolerance::Relative(0.3) },
    Profile { key: "gamma_index_plane_inner", label: "Fermi diffuse photon index 1–100 GeV, |l| < 30°, |b| < 5°", survey: Survey::FermiIndex, region: PLANE_INNER, tolerance: Tolerance::Absolute(0.1) },
    Profile { key: "gamma_index_plane_outer", label: "Fermi diffuse photon index 1–100 GeV, 150° < l < 210°, |b| < 5°", survey: Survey::FermiIndex, region: PLANE_OUTER, tolerance: Tolerance::Absolute(0.1) },
];

/// Galactic (l, b) in degrees of a unit direction from the Sun.
#[cfg(test)]
pub fn galactic_of(d: [f64; 3]) -> (f64, f64) {
    (d[1].atan2(-d[0]).to_degrees(), d[2].clamp(-1.0, 1.0).asin().to_degrees())
}

/// Photon index from energy intensities per decade, 1–10 and 10–100 GeV: a power law dN/dE ∝ E^−Γ
/// puts 10^{2−Γ} times the energy in the higher decade.
pub fn photon_index(low_decade: f64, high_decade: f64) -> f64 {
    2.0 - (high_decade / low_decade).log10()
}

const BANDS: [RadioBand; 7] = [
    RadioBand::Hi21cm,
    RadioBand::CoJ10,
    RadioBand::Continuum408Mhz,
    RadioBand::Continuum23Ghz,
    RadioBand::GAMMA,
    RadioBand::Gamma { from_gev: 1.0, to_gev: 10.0 },
    RadioBand::Gamma { from_gev: 10.0, to_gev: 100.0 },
];

/// A region's sampling grid (Δl, Δb in degrees). The plane's emission peaks within a degree of
/// b = 0 (the molecular layer is ~0.7° thick at the far side of the inner Galaxy, the central
/// molecular zone ~0.4°), so cube texels of a degree undersample it: region means from a 64 cube
/// still rose by 5% (408 MHz) and 23% (23 GHz) from 64 to 96 texels a face.
fn spacing(region: &Region) -> (f64, f64) {
    match region.latitude {
        (_, top) if top <= 2.0 => (0.5, 0.125),
        (_, top) if top <= 5.0 => (1.0, 0.25),
        (bottom, _) if bottom >= 50.0 => (6.0, 2.0),
        _ => (2.0, 1.0),
    }
}

/// Beams (direction from the Sun, solid angle) on `region`'s grid, both hemispheres.
pub fn region_beams(region: &Region) -> Vec<([f64; 3], f64)> {
    let (dl, db) = spacing(region);
    let rows = ((region.latitude.1 - region.latitude.0) / db).round() as usize;
    let columns = ((region.longitude.1 - region.longitude.0) / dl).round() as usize;
    let mut beams = Vec::with_capacity(2 * rows * columns);
    for sign in [1.0, -1.0] {
        for row in 0..rows {
            let b = (sign * (region.latitude.0 + db * (row as f64 + 0.5))).to_radians();
            for column in 0..columns {
                let l = (region.longitude.0 + dl * (column as f64 + 0.5)).to_radians();
                let direction = [-b.cos() * l.cos(), b.cos() * l.sin(), b.sin()];
                beams.push((direction, dl.to_radians() * db.to_radians() * b.cos()));
            }
        }
    }
    beams
}

/// Every region the rows sample, with its beams' band values.
struct Sampled {
    regions: Vec<(Region, Vec<([f64; 3], f64)>, Vec<Vec<f64>>)>,
}

impl Sampled {
    fn new(seed: u64) -> Sampled {
        let mut regions: Vec<Region> = vec![CAPS];
        for p in &PROFILES {
            if !regions.contains(&p.region) {
                regions.push(p.region);
            }
        }
        let grids: Vec<Vec<([f64; 3], f64)>> = regions.iter().map(region_beams).collect();
        let all: Vec<([f64; 3], f64)> = grids.iter().flatten().copied().collect();
        let request = RadioRequest { seed, observer_pc: SUN, bands: BANDS.to_vec(), resolution: 0 };
        let mut values = sight_lines(&request, &all).into_iter();
        let regions = regions.into_iter().zip(grids).map(|(r, g)| {
            let v = values.by_ref().take(g.len()).collect();
            (r, g, v)
        });
        Sampled { regions: regions.collect() }
    }

    /// Solid-angle mean of `f` of band `band` over `region`.
    fn mean(&self, band: usize, region: &Region, f: &dyn Fn(f64) -> f64) -> f64 {
        let (_, beams, values) = self.regions.iter().find(|(r, _, _)| r == region).expect("region sampled");
        let (sum, weight) = beams.iter().zip(values).fold((0.0, 0.0), |(s, w), ((_, omega), v)| (s + omega * f(v[band]), w + omega));
        sum / weight
    }
}

/// The model's value of one profile (bands in [`BANDS`] order).
fn model_value(p: &Profile, sky: &Sampled) -> f64 {
    let mean = |band: usize, region: &Region, convert: &dyn Fn(f64) -> f64| sky.mean(band, region, convert);
    match p.survey {
        Survey::Hi4pi => mean(0, &p.region, &|v| RadioBand::Hi21cm.line_k_km_s(v).unwrap() * gx_sky::radio::HI_COLUMN_PER_K_KM_S),
        Survey::Dame => mean(1, &p.region, &|v| RadioBand::CoJ10.line_k_km_s(v).unwrap()),
        Survey::Haslam => {
            let t = |v: f64| RadioBand::Continuum408Mhz.brightness_temperature_k(v).unwrap();
            mean(2, &p.region, &t) - mean(2, &CAPS, &t)
        }
        Survey::Wmap => {
            let t = |v: f64| RadioBand::Continuum23Ghz.brightness_temperature_k(v).unwrap() * 1e6;
            mean(3, &p.region, &t) - mean(3, &CAPS, &t)
        }
        Survey::Fermi => mean(4, &p.region, &|v| v),
        Survey::FermiIndex => photon_index(mean(5, &p.region, &|v| v), mean(6, &p.region, &|v| v)),
    }
}

/// Map `f` over `items` on eight threads.
fn par_map<T: Sync, U: Send + Default + Clone>(items: &[T], f: impl Fn(&T) -> U + Sync) -> Vec<U> {
    let mut out = vec![U::default(); items.len()];
    let chunk = items.len().div_ceil(8).max(1);
    std::thread::scope(|scope| {
        for (inputs, outputs) in items.chunks(chunk).zip(out.chunks_mut(chunk)) {
            let f = &f;
            scope.spawn(move || {
                for (i, o) in inputs.iter().zip(outputs) {
                    *o = f(i);
                }
            });
        }
    });
    out
}

fn from_sun(l: f64, b: f64, s: f64) -> [f64; 3] {
    let (l, b) = (l.to_radians(), b.to_radians());
    [SUN[0] - s * l.cos() * b.cos(), s * l.sin() * b.cos(), SUN[2] + s * b.sin()]
}

const GEV_ERG: f64 = 1.602_176_634e-3;
const PC_CM: f64 = gx_core::units::PC_CM;

/// The bubbles' γ-ray intensity along a sight line from the Sun (ph cm⁻² s⁻¹ sr⁻¹ GeV⁻¹ on
/// [`gamma_energy`]), out to 20 kpc in 100 pc steps.
fn bubble_line(e: &Emission, l: f64, b: f64) -> [f64; GAMMA_ENERGIES] {
    let mut out = [0.0; GAMMA_ENERGIES];
    for k in 0..200 {
        let j = e.fermi_bubbles(from_sun(l, b, 100.0 * (k as f64 + 0.5)));
        for (o, v) in out.iter_mut().zip(j) {
            *o += v * 100.0 * PC_CM;
        }
    }
    out
}

/// Mean of E² I over the γ grid's energies between `lo` and `hi` GeV (GeV cm⁻² s⁻¹ sr⁻¹).
fn mean_e2(i: &[f64; GAMMA_ENERGIES], lo: f64, hi: f64) -> f64 {
    let picked: Vec<f64> = (0..GAMMA_ENERGIES).filter(|&k| (lo..=hi).contains(&gamma_energy(k))).map(|k| gamma_energy(k).powi(2) * i[k]).collect();
    picked.iter().sum::<f64>() / picked.len() as f64
}

/// ∫ E² I d ln E between two energies, trapezoid on the γ grid.
fn energy_flux(i: &[f64; GAMMA_ENERGIES], lo: f64, hi: f64) -> f64 {
    (0..GAMMA_ENERGIES - 1)
        .filter(|&k| gamma_energy(k) >= lo * 0.999 && gamma_energy(k + 1) <= hi * 1.001)
        .map(|k| {
            let (a, b) = (gamma_energy(k), gamma_energy(k + 1));
            0.5 * (a * a * i[k] + b * b * i[k + 1]) * (b / a).ln()
        })
        .sum()
}

/// The **Fermi bubbles** in γ rays, measured the way Ackermann et al. 2014 do: the bubbles' own
/// component (inverse Compton scattering by their electrons) over |b| > 10°.
struct Bubbles {
    luminosity_erg_s: f64,
    intensity_1_10: f64,
    index: f64,
    edge_latitude: f64,
}

fn bubbles(seed: u64) -> Bubbles {
    let e = Emission::new(seed);
    // Sight lines on a 2° grid toward the bubbles; those crossing the template (weight ≥ ½) count.
    let mut lines = Vec::new();
    for sign in [1.0, -1.0] {
        for li in -12..=12 {
            for bi in 0..25 {
                lines.push((2.0 * li as f64, sign * (11.0 + 2.0 * bi as f64)));
            }
        }
    }
    let crossing = |l: f64, b: f64| (1..=500).any(|k| e.medium().cosmic_rays(from_sun(l, b, 40.0 * k as f64)).fermi_bubbles() >= 0.5);
    let spectra: Vec<Option<[f64; GAMMA_ENERGIES]>> = par_map(&lines, |&(l, b)| crossing(l, b).then(|| bubble_line(&e, l, b)));
    let inside: Vec<&[f64; GAMMA_ENERGIES]> = spectra.iter().flatten().collect();
    let mean = |f: &dyn Fn(&[f64; GAMMA_ENERGIES]) -> f64| inside.iter().map(|s| f(s)).sum::<f64>() / inside.len() as f64;
    let intensity_1_10 = mean(&|s| mean_e2(s, 1.0, 10.0));
    let index = photon_index(mean(&|s| energy_flux(s, 1.0, 10.0)), mean(&|s| energy_flux(s, 10.0, 100.0)));
    // Luminosity: 4π ∫ ∫ E j dE dV over the bubbles where the Sun sees them at |b| > 10°, on a
    // 400 pc grid.
    let step = 400.0;
    let mut cells = Vec::new();
    for i in -20..20 {
        for j in -20..20 {
            for k in -45..45 {
                cells.push([step * (i as f64 + 0.5), step * (j as f64 + 0.5), step * (k as f64 + 0.5)]);
            }
        }
    }
    let power: Vec<f64> = par_map(&cells, |&p| {
        let d = [p[0] - SUN[0], p[1] - SUN[1], p[2] - SUN[2]];
        let latitude = (d[2] / (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()).asin().to_degrees();
        if latitude.abs() <= 10.0 {
            return 0.0;
        }
        let j = e.fermi_bubbles(p);
        4.0 * std::f64::consts::PI * energy_flux(&j, 0.1, 500.0) * GEV_ERG * (step * PC_CM).powi(3)
    });
    // Edge toward l = 0 in the north: where the 1–10 GeV intensity first falls below half its mean
    // over 20–40°.
    let latitudes: Vec<f64> = (0..=100).map(|k| 20.0 + 0.5 * k as f64).collect();
    let profile: Vec<f64> = par_map(&latitudes, |&b| mean_e2(&bubble_line(&e, 0.0, b), 1.0, 10.0));
    let reference = profile.iter().zip(&latitudes).filter(|(_, b)| **b <= 40.0).map(|(v, _)| v).sum::<f64>() / 41.0;
    let edge = latitudes.iter().zip(&profile).find(|(b, v)| **b > 40.0 && **v < 0.5 * reference).map_or(70.0, |(b, _)| *b);
    Bubbles { luminosity_erg_s: power.iter().sum(), intensity_1_10, index, edge_latitude: edge }
}

const ATOMIC_DISC: &str = "the medium's inner atomic disc and its atomic normalisation (needs an owner decision on atomic_mass): the smooth layer is 98% of the column, and the model is 1.4–1.7× HI4PI toward |l| < 30° at every |b| < 5°, not only where cold gas self-absorbs (b = 0), and 1.2–1.3× toward the anticentre; 76% of the inner column lies at R = 3–9 kpc, where the layer keeps the local 6.9 M☉ pc⁻² while Marasco et al. 2017 (A&A 607, A106, Table 1) fit 4.5 ± 1.1 ± 1.6 to LAB with opacity, but lowering it takes atomic_mass (6.85×10⁹) below its 6.8×10⁹ floor";
const SYNCHROTRON: &str = "#53's field and electrons, used as they are: the same emissivity tension as field_synchrotron_index (synchrotron is 90% of the plane's 408 MHz)";

/// Rows that trace to other work, and what they wait for.
const PENDING: [(&str, &str); 10] = [
    ("hi21_plane_inner", ATOMIC_DISC),
    ("hi21_plane_outer", ATOMIC_DISC),
    ("co_plane_outer", "the medium's molecular gas beyond the solar circle (follow-up): 3.7×10²⁰ H cm⁻² in clouds, 0.93 K km/s at the disc X_CO before its outward rise, against 2.6; 85% of it lies beyond 1.5 kpc, so the 1.9 kpc scale length beyond R₀ and whether the rise double-counts a constant-X_CO fit both need checking"),
    ("haslam_plane_inner", SYNCHROTRON),
    ("gamma_plane_inner", "the medium's atomic disc in the plane (follow-up): atomic gas is over half the hydrogen there, and at HI4PI's column with MPH15's opacity correction the row would fall ~20%, inside"),
    ("haslam_plane_outer", SYNCHROTRON),
    ("wmap23_plane_inner", "the medium's atomic disc in the plane (spinning dust follows its dust, 40% of the excess) and the smooth H II regions' share of free-free beyond 1 kpc (follow-up)"),
    ("wmap23_plane_outer", "the warm ionised gas's free-free toward the anticentre (follow-up to #42): running YMW16's arm gas over its full tracks raised this row from 1340 to 1820 µK, against 1190 ± 30%"),
    ("gamma_index_plane_inner", "#56's radiation-field grid for inverse Compton, and the inner Galaxy's harder cosmic-ray protons (Acero et al. 2016), which #53's spectrum lacks"),
    ("gamma_index_plane_outer", "#56's radiation-field grid for inverse Compton: the local emissivity alone (Casandjian 2015) is 2.75–2.8"),
];

pub fn rows() -> Vec<Row> {
    let started = std::time::Instant::now();
    let sky = Sampled::new(42);
    eprintln!("radio and γ-ray sight lines in {:.1} s", started.elapsed().as_secs_f64());
    let exact = |key: &str, label: &str, value: f64| Row::new(key, label, Estimate::Value(value, 0.0), 1);
    let mut rows: Vec<Row> = PROFILES
        .iter()
        .map(|p| {
            let row = exact(p.key, p.label, model_value(p, &sky));
            match PENDING.iter().find(|(key, _)| *key == p.key) {
                Some((_, waiting_for)) => row.pending(waiting_for),
                None => row,
            }
        })
        .collect();
    let b = bubbles(42);
    rows.extend([
        exact("fermi_bubble_gamma_luminosity", "Fermi bubbles' γ-ray luminosity, 0.1–500 GeV, |b| > 10° (erg/s)", b.luminosity_erg_s),
        exact("fermi_bubble_gamma_intensity", "Fermi bubbles' mean E² dN/dE at 1–10 GeV, |b| > 10° (GeV cm⁻² s⁻¹ sr⁻¹)", b.intensity_1_10),
        exact("fermi_bubble_gamma_index", "Fermi bubbles' photon index, 1–100 GeV", b.index),
        exact("fermi_bubble_gamma_latitude", "Fermi bubbles' γ-ray edge toward ℓ = 0, half the 20–40° intensity (deg)", b.edge_latitude),
    ]);
    rows
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn regions_wrap_in_longitude() {
        assert!(PLANE_INNER.contains(-10.0, 2.0) && PLANE_INNER.contains(350.0, -4.0) && PLANE_INNER.contains(29.0, 0.0));
        assert!(!PLANE_INNER.contains(31.0, 0.0) && !PLANE_INNER.contains(0.0, 6.0));
        assert!(PLANE_OUTER.contains(180.0, 0.0) && PLANE_OUTER.contains(-170.0, 1.0) && !PLANE_OUTER.contains(140.0, 0.0));
        assert!(HIGH.contains(123.0, -60.0) && !HIGH.contains(123.0, 40.0));
    }

    #[test]
    fn region_beams_tile_their_region() {
        // |b| > 50° covers 4π(1 − sin 50°) sr; the midpoint grid in b is good to a part in 10³.
        let high: f64 = region_beams(&HIGH).iter().map(|b| b.1).sum();
        let exact = 4.0 * std::f64::consts::PI * (1.0 - 50f64.to_radians().sin());
        assert!((high / exact - 1.0).abs() < 1e-3, "{high} vs {exact}");
        for region in [PLANE_INNER, PLANE_OUTER, CENTRE, MID_OUTER] {
            assert!(region_beams(&region).iter().all(|(d, _)| {
                let (l, b) = galactic_of(*d);
                region.contains(l, b)
            }));
        }
    }

    #[test]
    fn galactic_coordinates_follow_the_medium_rows_frame() {
        // from_sun puts l = 90° along +y and the centre along −x.
        let (l, b) = galactic_of([0.0, 1.0, 0.0]);
        assert!((l - 90.0).abs() < 1e-9 && b.abs() < 1e-9);
        let (l, _) = galactic_of([-1.0, 0.0, 0.0]);
        assert!(l.abs() < 1e-9);
    }
}
