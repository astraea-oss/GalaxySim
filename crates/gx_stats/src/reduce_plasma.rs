//! `gx_stats reduce-plasma`: the hand-run hot-plasma table behind the X-ray sky (#59, ADR 0003). It
//! runs Cloudy c25.00 (zlib licence; downloaded and built by [`crate::reduce_nebular`]) as a
//! collisionally ionised plasma at each temperature and at two metallicities, folds the spectra
//! through photoelectric absorption (Morrison & McCammon 1983, ApJ 270, 119, Table 2) and the
//! X-ray bands, and writes `data/hot_plasma.json`, which is our own computed output.
//!
//! Every quantity is tabulated against the hydrogen column in front of it, so absorption is folded
//! with the spectrum rather than taken at one energy. Channels 0–3 are the sky's bands, energy
//! between two edges; channels 4–6 are ROSAT PSPC count rates in Snowden et al. 1997's R1+R2, R4+R5
//! and R6+R7, folded with the on-axis response their maps are corrected to. The same folding is kept
//! for two stellar spectra and the extragalactic background. `data/README.md` says how to reproduce
//! it; it never runs in CI.

use crate::fits;
use crate::reduce::round_sig;
use crate::reduce_nebular::{cloudy, cloudy_run};
use serde_json::{Value, json};
use std::path::{Path, PathBuf};
use std::sync::Mutex;

const RESPONSE_URL: &str = "https://heasarc.gsfc.nasa.gov/FTP/caldb/data/rosat/pspc/cpf/matrices/pspcc_gain1_256.rsp";
const RESPONSE_BYTES: u64 = 748_800;

const METALLICITIES: [f64; 2] = [0.3, 1.0];
fn log_temperatures() -> Vec<f64> {
    (0..=35).map(|k| 5.0 + 0.1 * k as f64).collect()
}
/// Columns (H cm⁻²): none, then 10¹⁹ to 10²⁴·⁴ in steps of 0.2 dex.
fn columns() -> Vec<f64> {
    std::iter::once(0.0).chain((0..=27).map(|k| 10f64.powf(19.0 + 0.2 * k as f64))).collect()
}
/// Energy edges (keV) of the sky's bands: ROSAT's R1+R2, R4+R5 and R6+R7 at 10% of peak response
/// (Snowden et al. 1997, Table 1), and the hard band.
const EDGES: [(f64, f64); 4] = [(0.11, 0.284), (0.44, 1.21), (0.73, 2.05), (2.0, 10.0)];
/// PSPC channels of R1+R2, R4+R5 and R6+R7 (Snowden et al. 1997, Table 1).
const PSPC_CHANNELS: [(usize, usize); 3] = [(8, 41), (52, 90), (91, 201)];
const CHANNELS: usize = EDGES.len() + PSPC_CHANNELS.len();
const KEV_ERG: f64 = 1.602_176_634e-9;
const KEV_K: f64 = 1.160_451_8e7;

/// Morrison & McCammon 1983 Table 2: upper edge (keV), c₀, c₁, c₂ of σ E³ (10⁻²⁴ cm² per H).
const ABSORPTION: [(f64, f64, f64, f64); 14] = [
    (0.100, 17.3, 608.1, -2150.0),
    (0.284, 34.6, 267.9, -476.1),
    (0.400, 78.1, 18.8, 4.3),
    (0.532, 71.4, 66.8, -51.4),
    (0.707, 95.5, 145.8, -61.1),
    (0.867, 308.9, -380.6, 294.0),
    (1.303, 120.6, 169.3, -47.7),
    (1.840, 141.3, 146.8, -31.5),
    (2.471, 202.7, 104.7, -17.0),
    (3.210, 342.7, 18.7, 0.0),
    (4.038, 352.2, 18.7, 0.0),
    (7.111, 433.9, -2.4, 0.75),
    (8.331, 629.0, 30.9, 0.0),
    (10.00, 701.2, 25.2, 0.0),
];

/// Photoelectric cross-section per hydrogen atom of gas of solar composition (cm²).
fn cross_section(kev: f64) -> f64 {
    let row = ABSORPTION.iter().find(|r| kev <= r.0).unwrap_or(&ABSORPTION[ABSORPTION.len() - 1]);
    (row.1 + row.2 * kev + row.3 * kev * kev) / (kev * kev * kev) * 1e-24
}

/// Power per energy cell: (energy in keV, power in the cell). Units are the caller's.
type Spectrum = Vec<(f64, f64)>;

struct Response {
    /// Energy bin edges (keV) and effective area (cm²) into each ROSAT band.
    area: Vec<(f64, f64, [f64; 3])>,
}

impl Response {
    fn read(path: &Path) -> Response {
        let hdus = fits::hdus(path);
        let matrix = fits::find(&hdus, "SPECRESP MATRIX");
        let column = |k| fits::read_column(path, matrix, k);
        let (lo, hi, first, count, m) = (column(1), column(2), column(4), column(5), column(6));
        let width = m.len() / lo.len();
        let area = (0..lo.len())
            .map(|i| {
                let (f, n) = (first[i] as usize, count[i] as usize);
                let bands = PSPC_CHANNELS.map(|(a, b)| (0..n.min(width)).filter(|c| (a..=b).contains(&(f + c))).map(|c| m[i * width + c]).sum());
                (lo[i], hi[i], bands)
            })
            .collect();
        Response { area }
    }
    fn at(&self, kev: f64) -> [f64; 3] {
        let i = self.area.partition_point(|a| a.1 <= kev);
        self.area.get(i).filter(|a| a.0 <= kev).map_or([0.0; 3], |a| a.2)
    }
}

/// Every channel of a spectrum behind each column: energy in the sky's bands (the spectrum's units)
/// and PSPC counts (per erg of the spectrum's units, times cm²).
fn fold(spectrum: &Spectrum, response: &Response) -> Vec<[f64; CHANNELS]> {
    let cells: Vec<(f64, [f64; CHANNELS])> = spectrum
        .iter()
        .filter(|(e, _)| (0.05..=10.0).contains(e))
        .map(|&(e, power)| {
            let mut c = [0.0; CHANNELS];
            for (o, (lo, hi)) in c.iter_mut().zip(EDGES) {
                *o = if (lo..=hi).contains(&e) { power } else { 0.0 };
            }
            for (o, a) in c[EDGES.len()..].iter_mut().zip(response.at(e)) {
                *o = power / (e * KEV_ERG) * a;
            }
            (cross_section(e), c)
        })
        .collect();
    columns()
        .iter()
        .map(|nh| {
            let mut sum = [0.0; CHANNELS];
            for (sigma, c) in &cells {
                let t = (-nh * sigma).exp();
                for (s, v) in sum.iter_mut().zip(c) {
                    *s += t * v;
                }
            }
            sum
        })
        .collect()
}

fn energy(spectrum: &Spectrum, lo: f64, hi: f64) -> f64 {
    spectrum.iter().filter(|(e, _)| (lo..hi).contains(e)).map(|c| c.1).sum()
}

/// The plasma's emission per cell (erg cm³ s⁻¹ per n_H²) from Cloudy, at n_H = 1 cm⁻³.
fn plasma(exe: &Path, data: &Path, dir: &Path, log_t: f64, metallicity: f64) -> Spectrum {
    let name = format!("p{:03.0}_z{:03.0}", 100.0 * log_t, 100.0 * metallicity);
    let input = format!(
        "title {name}\ncoronal equilibrium {:.5e} K\nhden 0\nset dr 0\nstop zone 1\nabundances GASS10 no grains\n\
         metals {metallicity} linear\niterate to convergence\nprint last\nsave diffuse continuum \"{name}.dif\" units keV last\n",
        10f64.powf(log_t)
    );
    cloudy_run(exe, data, dir, &name, &input);
    let text = std::fs::read_to_string(dir.join(format!("{name}.dif"))).unwrap();
    let rows: Vec<(f64, f64)> = text
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let mut v = l.split_whitespace().map(|x| x.parse::<f64>().unwrap());
            (v.next().unwrap(), v.nth(2).unwrap())
        })
        .collect();
    // Cloudy gives 4πνj_ν at cell centres; each cell spans half-way (in log) to its neighbours.
    (1..rows.len() - 1).map(|i| (rows[i].0, rows[i].1 * 0.5 * (rows[i + 1].0 / rows[i - 1].0).ln())).collect()
}

/// Two plasmas mixed to give a power in 0.1–2.4 keV and one in 2–10 keV.
fn mixture(cool: &Spectrum, hot: &Spectrum, soft: f64, hard: f64) -> Spectrum {
    let (a, b) = (energy(cool, 0.1, 2.4), energy(hot, 0.1, 2.4));
    let (c, d) = (energy(cool, 2.0, 10.0), energy(hot, 2.0, 10.0));
    let det = a * d - b * c;
    let (x, y) = ((soft * d - b * hard) / det, (a * hard - soft * c) / det);
    assert!(x >= 0.0 && y >= 0.0, "no positive mixture: {x} {y}");
    cool.iter().zip(hot).map(|(p, q)| (p.0, x * p.1 + y * q.1)).collect()
}

fn response_path(root: &Path) -> PathBuf {
    let dir = root.join("downloads/xray");
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("pspcc_gain1_256.rsp");
    crate::reduce_nebular::download(RESPONSE_URL, &path);
    assert_eq!(std::fs::metadata(&path).unwrap().len(), RESPONSE_BYTES, "{} has the wrong size", path.display());
    path
}

pub fn run(root: &Path) {
    let response = Response::read(&response_path(root));
    let (exe, data) = cloudy(root);
    let dir = root.join("downloads/cloudy/plasma");
    std::fs::create_dir_all(&dir).unwrap();
    let log_t = log_temperatures();
    let jobs: Vec<(usize, usize)> = (0..METALLICITIES.len()).flat_map(|z| (0..log_t.len()).map(move |t| (z, t))).collect();
    let next = Mutex::new(jobs.iter());
    let spectra = Mutex::new(vec![vec![Spectrum::new(); log_t.len()]; METALLICITIES.len()]);
    std::thread::scope(|scope| {
        for _ in 0..12 {
            scope.spawn(|| {
                loop {
                    let Some(&(z, t)) = next.lock().unwrap().next() else { break };
                    let s = plasma(&exe, &data, &dir, log_t[t], METALLICITIES[z]);
                    spectra.lock().unwrap()[z][t] = s;
                }
            });
        }
    });
    let spectra = spectra.into_inner().unwrap();
    let solar = |kev: f64| {
        let x = (kev * KEV_K).log10();
        &spectra[1][log_t.iter().enumerate().min_by(|a, b| (a.1 - x).abs().total_cmp(&(b.1 - x).abs())).unwrap().0]
    };
    // Sazonov et al. 2006 Table 4 (erg s⁻¹ per M☉): active binaries 14×10²⁷ in 0.1–2.4 keV and
    // 2.0×10²⁷ in 2–10 keV; cataclysmic variables 1.1×10²⁷ in 2–10 keV; young stars 24 and 1.5.
    let binaries = mixture(solar(0.7), solar(4.0), 14e27, 2.0e27);
    let cv = solar(20.0);
    let cv_scale = 1.1e27 / energy(cv, 2.0, 10.0);
    let old: Spectrum = binaries.iter().zip(cv).map(|(a, b)| (a.0, a.1 + cv_scale * b.1)).collect();
    let young = mixture(solar(0.4), solar(2.0), 24e27, 1.5e27);
    for (name, s) in [("active binaries", &binaries), ("old stars", &old), ("young stars", &young)] {
        eprintln!("{name}: 0.1–2.4 keV {:.3e}, 2–10 keV {:.3e}, 3–20 keV {:.3e} erg/s/M☉", energy(s, 0.1, 2.4), energy(s, 2.0, 10.0), energy(s, 3.0, 20.0));
    }
    // Hickox & Markevitch 2006 (ApJ 645, 95): 10.9 E^−1.4 photons cm⁻² s⁻¹ sr⁻¹ keV⁻¹.
    let extragalactic: Spectrum = solar(1.0)
        .windows(3)
        .map(|w| (w[1].0, 10.9 * w[1].0.powf(-0.4) * KEV_ERG * w[1].0 * 0.5 * (w[2].0 / w[0].0).ln()))
        .collect();
    let rounded = |s: &Spectrum| -> Value { fold(s, &response).iter().map(|r| r.map(|v| if v < 1e-200 { 0.0 } else { round_sig(v) }).to_vec()).collect::<Vec<_>>().into() };
    let table = json!({
        "about": "Hot-plasma emission in X-ray bands behind photoelectric absorption (#59), written by gx_stats reduce-plasma; see data/README.md. Our own computed output; calculations were performed with version 25.00 of Cloudy.",
        "licence": "Project output. Cloudy is under the zlib licence, which places no conditions on its output.",
        "citations": [
            "Gunasekera et al. 2025, arXiv:2508.01102 (Cloudy c25.00)",
            "Morrison & McCammon 1983, ApJ 270, 119 (photoelectric absorption)",
            "Snowden et al. 1997, ApJ 485, 125 (ROSAT bands); PSPC-C on-axis response pspcc_gain1_256.rsp, NASA HEASARC CALDB",
            "Sazonov et al. 2006, A&A 450, 117, Table 4 (stellar X-ray emissivity per unit mass)",
            "Hickox & Markevitch 2006, ApJ 645, 95 (extragalactic X-ray background)",
        ],
        "channels": ["0.11-0.284 keV", "0.44-1.21 keV", "0.73-2.05 keV", "2-10 keV", "ROSAT R1+R2", "ROSAT R4+R5", "ROSAT R6+R7"],
        "units": "plasma: erg cm3 s-1 per n_H^2 (channels 0-3), counts cm5 s-1 per n_H^2 (4-6). stars: erg s-1, counts cm2 s-1, per solar mass. extragalactic: erg cm-2 s-1 sr-1, counts s-1 sr-1.",
        "log_temperature": log_t.iter().map(|t| round_sig(*t)).collect::<Vec<_>>(),
        "metallicity": METALLICITIES,
        "hydrogen_column": columns().iter().map(|c| round_sig(*c)).collect::<Vec<_>>(),
        "plasma": spectra.iter().map(|z| z.iter().map(rounded).collect::<Vec<_>>()).collect::<Vec<_>>(),
        "old_stars": rounded(&old),
        "young_stars": rounded(&young),
        "extragalactic": rounded(&extragalactic),
    });
    let path = root.join("data/hot_plasma.json");
    std::fs::write(&path, serde_json::to_string(&table).unwrap() + "\n").unwrap();
    eprintln!("wrote {}", path.display());
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Morrison & McCammon 1983: σE³ is continuous except at absorption edges, and at 1 keV the
    /// cross-section is 2.42×10⁻²² cm² per H.
    #[test]
    fn photoelectric_cross_section_matches_morrison_and_mccammon() {
        assert!((cross_section(1.0) / 2.422e-22 - 1.0).abs() < 1e-3);
        // Optical depth one at 1/4 keV needs ~2×10²⁰ cm⁻², at 5 keV ~3×10²³.
        assert!((1.5e20..3.0e20).contains(&(1.0 / cross_section(0.25))), "{:e}", 1.0 / cross_section(0.25));
        assert!((2.5e23..3.5e23).contains(&(1.0 / cross_section(5.0))));
    }
}
