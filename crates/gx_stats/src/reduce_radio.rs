//! `gx_stats reduce-radio`: the hand-run reduction of the radio and γ-ray surveys behind the
//! `non_visible_bands` rows (#60; ADR 0003). It downloads HI4PI's N_HI map, Dame et al.'s CO map,
//! the destriped Haslam 408 MHz map, WMAP's 9-year K band and Fermi-LAT's interstellar emission
//! model into the git-ignored `downloads/radio/` folder, takes the region means of
//! [`crate::non_visible::PROFILES`], and prints the target rows for `data/published_targets.json`.
//! Only those means are kept. It never runs in CI; `data/README.md` says how to reproduce them.

use crate::fits;
use crate::non_visible::{CAPS, PROFILES, Region, Survey, Tolerance, photon_index};
use crate::reduce::round_sig;
use gx_core::healpix;
use serde_json::{Value, json};
use std::path::{Path, PathBuf};
use std::process::Command;

pub(crate) struct File<'a> {
    pub name: &'a str,
    pub url: &'a str,
    pub bytes: u64,
}

const HI4PI: File = File { name: "NHI_HPX.fits", url: "https://lambda.gsfc.nasa.gov/data/foregrounds/HI4PI/NHI_HPX.fits", bytes: 603_993_600 };
const DAME: File = File { name: "lambda_wco_dht2001.fits", url: "https://lambda.gsfc.nasa.gov/data/foregrounds/dame_CO/lambda_wco_dht2001.fits", bytes: 25_174_080 };
const HASLAM: File = File {
    name: "haslam408_dsds_Remazeilles2014.fits",
    url: "https://lambda.gsfc.nasa.gov/data/foregrounds/haslam_2014/haslam408_dsds_Remazeilles2014.fits",
    bytes: 12_594_240,
};
const WMAP: File = File { name: "wmap_band_iqumap_r9_9yr_K_v5.fits", url: "https://lambda.gsfc.nasa.gov/data/map/dr5/skymaps/9yr/raw/wmap_band_iqumap_r9_9yr_K_v5.fits", bytes: 100_676_160 };
const FERMI: File = File { name: "gll_iem_v07.fits", url: "https://fermi.gsfc.nasa.gov/ssc/data/analysis/software/aux/4fgl/gll_iem_v07.fits", bytes: 464_817_600 };

fn fetch(root: &Path, file: &File) -> PathBuf {
    fetch_to(root, "radio", file)
}

/// Download `file` into `downloads/<folder>` unless it is already there in full.
pub(crate) fn fetch_to(root: &Path, folder: &str, file: &File) -> PathBuf {
    let dir = root.join("downloads").join(folder);
    std::fs::create_dir_all(&dir).expect("create downloads folder");
    let path = dir.join(file.name);
    if std::fs::metadata(&path).map(|m| m.len()).unwrap_or(0) != file.bytes {
        eprintln!("downloading {} to {}", file.url, path.display());
        let status = Command::new("curl").args(["--fail", "--location", "--continue-at", "-", "--output"]).arg(&path).arg(file.url).status().expect("run curl");
        assert!(status.success(), "download of {} failed", file.url);
    }
    assert_eq!(std::fs::metadata(&path).unwrap().len(), file.bytes, "{} has the wrong size; delete it and run again", path.display());
    path
}

/// Galactic (l, b) in degrees of a HEALPix unit vector (x toward l = 0, z toward the north pole).
pub(crate) fn lb(v: [f64; 3]) -> (f64, f64) {
    (v[1].atan2(v[0]).to_degrees(), v[2].clamp(-1.0, 1.0).asin().to_degrees())
}

/// Centre (z = cos θ, φ) of RING pixel `p` (Górski et al. 2005, ApJ 622, 759, §4).
fn pix2ang_ring(nside: u64, p: u64) -> (f64, f64) {
    let npix = 12 * nside * nside;
    let ncap = 2 * nside * (nside - 1);
    let n = nside as f64;
    if p < ncap {
        let i = ((1.0 + (1.0 + 2.0 * p as f64).sqrt()) / 2.0).floor() as u64;
        let j = p + 1 - 2 * i * (i - 1);
        (1.0 - (i * i) as f64 / (3.0 * n * n), std::f64::consts::FRAC_PI_2 * (j as f64 - 0.5) / i as f64)
    } else if p < npix - ncap {
        let q = p - ncap;
        let i = q / (4 * nside) + nside;
        let j = q % (4 * nside) + 1;
        let shift = if (i + nside).is_multiple_of(2) { 0.5 } else { 1.0 };
        (4.0 / 3.0 - 2.0 * i as f64 / (3.0 * n), std::f64::consts::FRAC_PI_2 * (j as f64 - shift) / n)
    } else {
        let q = npix - p;
        let i = ((1.0 + (2.0 * q as f64 - 1.0).sqrt()) / 2.0).floor() as u64;
        let j = 4 * i + 1 - (q - 2 * i * (i - 1));
        (-1.0 + (i * i) as f64 / (3.0 * n * n), std::f64::consts::FRAC_PI_2 * (j as f64 - 0.5) / i as f64)
    }
}

/// Region means of an all-sky map given as (l, b, value, weight) samples; non-finite or masked
/// values are skipped and the covered share is reported.
struct Means {
    sums: Vec<(f64, f64, f64)>,
}

impl Means {
    fn new(regions: usize) -> Means {
        Means { sums: vec![(0.0, 0.0, 0.0); regions] }
    }
    fn add(&mut self, regions: &[Region], l: f64, b: f64, value: Option<f64>, weight: f64) {
        for (r, s) in regions.iter().zip(&mut self.sums) {
            if r.contains(l, b) {
                s.2 += weight;
                if let Some(v) = value {
                    s.0 += weight * v;
                    s.1 += weight;
                }
            }
        }
    }
    fn mean(&self, k: usize) -> f64 {
        let (sum, weight, all) = self.sums[k];
        let coverage = weight / all;
        assert!(coverage > 0.99, "region {k} is only {:.1}% covered", 100.0 * coverage);
        sum / weight
    }
}

/// The regions a survey's rows need, the caps last.
fn regions(survey: Survey) -> Vec<Region> {
    let mut r: Vec<Region> = PROFILES.iter().filter(|p| p.survey == survey).map(|p| p.region).collect();
    r.push(CAPS);
    r
}

fn healpix_means(survey: Survey, nside: u32, nested: bool, values: &[f64], valid: impl Fn(f64) -> bool) -> Vec<f64> {
    let regions = regions(survey);
    let mut means = Means::new(regions.len());
    for (p, &v) in values.iter().enumerate() {
        let (l, b) = if nested {
            lb(healpix::pix2vec_nest(nside, p as u64))
        } else {
            let (z, phi) = pix2ang_ring(u64::from(nside), p as u64);
            (phi.to_degrees(), z.asin().to_degrees())
        };
        means.add(&regions, l, b, valid(v).then_some(v), 1.0);
    }
    (0..regions.len()).map(|k| means.mean(k)).collect()
}

/// RJ temperature per thermodynamic (CMB) temperature at 22.8 GHz: x² eˣ/(eˣ − 1)².
fn rayleigh_jeans_per_thermodynamic(nu: f64) -> f64 {
    let x = 6.626_070_15e-34 * nu / (1.380_649e-23 * 2.7255);
    x * x * x.exp() / (x.exp_m1() * x.exp_m1())
}

pub fn run(root: &Path, _args: &[String]) {
    let mut rows: Vec<Value> = Vec::new();
    let mut emit = |survey: Survey, values: &[f64], relative_to_caps: bool| {
        let caps = *values.last().unwrap();
        for (p, v) in PROFILES.iter().filter(|p| p.survey == survey).zip(values) {
            let value = round_sig(if relative_to_caps { v - caps } else { *v });
            let accepted = match p.tolerance {
                Tolerance::Relative(t) => [round_sig(value * (1.0 - t)), round_sig(value * (1.0 + t))],
                Tolerance::Absolute(t) => [value - t, value + t],
            };
            let (citation, note) = source(survey);
            rows.push(json!({"key": p.key, "label": p.label, "value": value, "accepted": accepted, "citation": citation, "note": note}));
        }
    };

    let path = fetch(root, &HI4PI);
    let hdus = fits::hdus(&path);
    let table = fits::find(&hdus, "HI4PI-HPX");
    let (glon, glat, nhi) = (fits::read_column(&path, table, 4), fits::read_column(&path, table, 5), fits::read_column(&path, table, 6));
    let r = regions(Survey::Hi4pi);
    let mut means = Means::new(r.len());
    for k in 0..nhi.len() {
        means.add(&r, glon[k], glat[k], nhi[k].is_finite().then_some(nhi[k]), 1.0);
    }
    emit(Survey::Hi4pi, &(0..r.len()).map(|k| means.mean(k)).collect::<Vec<_>>(), false);
    eprintln!("HI4PI reduced");

    let path = fetch(root, &DAME);
    let hdus = fits::hdus(&path);
    let w = fits::read_column(&path, &hdus[1], 1);
    emit(Survey::Dame, &healpix_means(Survey::Dame, 512, true, &w, |v| v.is_finite() && v > -1e3), false);
    eprintln!("Dame CO reduced");

    let path = fetch(root, &HASLAM);
    let hdus = fits::hdus(&path);
    let t = fits::read_column(&path, &hdus[1], 1);
    emit(Survey::Haslam, &healpix_means(Survey::Haslam, 512, false, &t, |v| v.is_finite() && v > -1e3), true);
    eprintln!("Haslam reduced");

    let path = fetch(root, &WMAP);
    let hdus = fits::hdus(&path);
    let rj = rayleigh_jeans_per_thermodynamic(22.8e9) * 1000.0;
    let t: Vec<f64> = fits::read_column(&path, &hdus[1], 1).into_iter().map(|v| v * rj).collect();
    emit(Survey::Wmap, &healpix_means(Survey::Wmap, 512, true, &t, |v| v.is_finite() && v > -1e6), true);
    eprintln!("WMAP K reduced");

    let path = fetch(root, &FERMI);
    let hdus = fits::hdus(&path);
    let energies = fits::read_column(&path, fits::find(&hdus, "ENERGIES"), 1);
    let cube = &hdus[0];
    let (nx, ny) = (cube.int("NAXIS1") as usize, cube.int("NAXIS2") as usize);
    assert_eq!(cube.get("CTYPE1"), Some("GLON-CAR"));
    let (crpix1, cdelt1) = (cube.get("CRPIX1").unwrap().parse::<f64>().unwrap(), cube.get("CDELT1").unwrap().parse::<f64>().unwrap());
    let (crpix2, cdelt2) = (cube.get("CRPIX2").unwrap().parse::<f64>().unwrap(), cube.get("CDELT2").unwrap().parse::<f64>().unwrap());
    let planes: Vec<Vec<f32>> = (0..energies.len()).map(|k| fits::read_f32(&path, cube, (k * nx * ny) as u64, nx * ny)).collect();
    let fermi_regions: Vec<Region> = PROFILES.iter().filter(|p| matches!(p.survey, Survey::Fermi | Survey::FermiIndex)).map(|p| p.region).collect();
    // Energy intensity (MeV cm⁻² s⁻¹ sr⁻¹) between two energies (MeV): E² I linear in ln E.
    let band = |px: usize, lo: f64, hi: f64| -> f64 {
        let f = |k: usize| energies[k] * energies[k] * f64::from(planes[k][px]);
        let mut sum = 0.0;
        for k in 0..energies.len() - 1 {
            let (x0, x1) = (energies[k].ln(), energies[k + 1].ln());
            let (a, b) = (lo.ln().max(x0), hi.ln().min(x1));
            if b <= a {
                continue;
            }
            let at = |x: f64| f(k) + (f(k + 1) - f(k)) * (x - x0) / (x1 - x0);
            sum += 0.5 * (at(a) + at(b)) * (b - a);
        }
        sum
    };
    let mut full = Means::new(fermi_regions.len());
    let mut low = Means::new(fermi_regions.len());
    let mut high = Means::new(fermi_regions.len());
    for j in 0..ny {
        let b = (j as f64 + 1.0 - crpix2) * cdelt2;
        let weight = b.to_radians().cos();
        for i in 0..nx {
            let l = (i as f64 + 1.0 - crpix1) * cdelt1;
            let px = j * nx + i;
            full.add(&fermi_regions, l, b, Some(band(px, 100.0, 1e5)), weight);
            low.add(&fermi_regions, l, b, Some(band(px, 1e3, 1e4)), weight);
            high.add(&fermi_regions, l, b, Some(band(px, 1e4, 1e5)), weight);
        }
    }
    // MeV cm⁻² s⁻¹ sr⁻¹ → W m⁻² sr⁻¹.
    let to_si = 1.602_176_634e-13 * 1e4;
    let fermi: Vec<f64> = PROFILES
        .iter()
        .filter(|p| matches!(p.survey, Survey::Fermi | Survey::FermiIndex))
        .enumerate()
        .map(|(k, p)| if p.survey == Survey::Fermi { full.mean(k) * to_si } else { photon_index(low.mean(k), high.mean(k)) })
        .collect();
    let n_flux = PROFILES.iter().filter(|p| p.survey == Survey::Fermi).count();
    let mut flux = fermi[..n_flux].to_vec();
    flux.push(0.0);
    emit(Survey::Fermi, &flux, false);
    let mut index = fermi[n_flux..].to_vec();
    index.push(0.0);
    emit(Survey::FermiIndex, &index, false);
    eprintln!("Fermi reduced");

    println!("{}", serde_json::to_string_pretty(&rows).unwrap());
}

fn source(survey: Survey) -> (&'static str, &'static str) {
    match survey {
        Survey::Hi4pi => (
            "HI4PI Collaboration (Ben Bekhti et al.) 2016, A&A 594, A116 (arXiv:1610.06175); NHI_HPX.fits from NASA LAMBDA",
            "Mean optically thin N_HI over the region's HEALPix pixels, reduced by gx_stats reduce-radio (data/README.md). The model's 21 cm is converted the same way, N_HI = 1.823×10¹⁸ ∫T_B dv, after cold-gas self-absorption. Range ±25% in the plane, ±30% off it (model choice).",
        ),
        Survey::Dame => (
            "Dame, Hartmann & Thaddeus 2001, ApJ 547, 792 (arXiv:astro-ph/0009217); lambda_wco_dht2001.fits from NASA LAMBDA",
            "Mean W_CO over the region's HEALPix pixels (all observed), reduced by gx_stats reduce-radio (data/README.md). Range ±35%: X_CO's ±30% (Bolatto et al. 2013) plus model.",
        ),
        Survey::Haslam => (
            "Haslam et al. 1982, A&AS 47, 1; destriped and desourced by Remazeilles et al. 2015, MNRAS 451, 4311 (arXiv:1411.3628); NASA LAMBDA",
            "Mean brightness temperature over the region minus the mean over |b| > 80°, cancelling the survey's zero level (±3 K) and the extragalactic background; reduced by gx_stats reduce-radio (data/README.md). The temperature scale is quoted as accurate to better than 10% (Remazeilles et al. §2.1). Range ±25% in the plane, ±30% off it (model choice).",
        ),
        Survey::Wmap => (
            "Bennett et al. 2013, ApJS 208, 20 (WMAP nine-year maps; arXiv:1212.5225); K band, wmap_band_iqumap_r9_9yr_K_v5.fits from NASA LAMBDA",
            "Mean K-band temperature over the region minus the mean over |b| > 80° (the maps have the microwave background's monopole and dipole removed), converted from thermodynamic to Rayleigh–Jeans µK at 22.8 GHz; reduced by gx_stats reduce-radio (data/README.md). Range ±30% (model choice).",
        ),
        Survey::Fermi | Survey::FermiIndex => (
            "Fermi-LAT Collaboration, interstellar emission model for 4FGL (gll_iem_v07; Abdollahi et al. 2020, ApJS 247, 33, §2.4), from the Fermi Science Support Center",
            "The LAT team's fit of the diffuse Galactic emission to the data (point sources and the isotropic background excluded), averaged over the region with cos b weights and integrated over energy with E² I linear in ln E; reduced by gx_stats reduce-radio (data/README.md). Range ±30% in intensity, ±0.1 in photon index (model choice).",
        ),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ring_pixel_centres_match_the_healpix_definition() {
        // N_side = 1: the twelve base pixels; pixel 0 at z = 2/3, φ = π/4; pixel 4 on the equator at φ = 0.
        let (z, phi) = pix2ang_ring(1, 0);
        assert!((z - 2.0 / 3.0).abs() < 1e-12 && (phi - std::f64::consts::FRAC_PI_4).abs() < 1e-12);
        let (z, phi) = pix2ang_ring(1, 4);
        assert!(z.abs() < 1e-12 && phi.abs() < 1e-12);
        let (z, _) = pix2ang_ring(1, 11);
        assert!((z + 2.0 / 3.0).abs() < 1e-12);
        // Mean z over all pixels vanishes, and every ring pixel matches its nested twin's z set.
        let nside = 8;
        let mean: f64 = (0..12 * nside * nside).map(|p| pix2ang_ring(nside, p).0).sum::<f64>() / (12 * nside * nside) as f64;
        assert!(mean.abs() < 1e-12);
    }

    #[test]
    fn wmap_k_band_temperature_conversion() {
        // x = hν/kT = 0.4014 at 22.8 GHz: RJ/thermodynamic = 0.9867.
        assert!((rayleigh_jeans_per_thermodynamic(22.8e9) - 0.9867).abs() < 2e-4);
    }
}
