//! `gx_stats reduce-nebular`: the hand-run photoionisation and shock grids behind the sky's
//! **nebular lines** (#58, ADR 0003). It downloads Cloudy (Gunasekera et al. 2025; zlib licence) and
//! the WM-basic O-star atmospheres (Pauldrach, Hoffmann & Lennon 2001) into the git-ignored
//! `downloads/cloudy/` folder, builds Cloudy, runs two grids and writes the small committed table
//! `data/nebular_lines.json`, which is our own computed output:
//!
//! - **H II regions**: a constant-density (100 cm⁻³) expanding sphere around a WM-basic dwarf of
//!   T_eff 30–50 kK, at inner-face ionisation parameter log U 10⁻⁴·⁵–10⁻¹ and 12 + log(O/H) 8.0–9.0
//!   (N and S following O along Méndez-Delgado et al. 2022's gradients), with ISM grains, run to the
//!   ionisation front. The inner radius is half the outer, the shell geometry of the medium's
//!   bubbles. Each model's zones are binned by the share of its recombinations reached from the
//!   inner face, q, and each bin keeps its recombination-weighted ionic fractions and temperature.
//! - **Shocks**: gas shocked to T_s = 3/16 μ m_H v² / k cooling isobarically and out of equilibrium
//!   (Cloudy's time-dependent cooling from collisional equilibrium at T_s) down to 1500 K, for shock
//!   speeds 50–300 km/s into 1 cm⁻³; each keeps its time-integrated line emission per gram.
//!
//! It never runs in CI; `data/README.md` says how to reproduce it.

use serde_json::{Value, json};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::Mutex;

const CLOUDY_URL: &str = "https://data.nublado.org/cloudy_releases/c25/c25.00.tar.gz";
const CLOUDY_DIR: &str = "c25.00";
const STARS_URL: &str = "https://data.nublado.org/stars/wmbasic.ascii.gz";

/// Grid axes of the H II region models.
pub const TEMPERATURES_K: [f64; 5] = [30_000.0, 35_000.0, 40_000.0, 45_000.0, 50_000.0];
pub const LOG_U: [f64; 8] = [-4.5, -4.0, -3.5, -3.0, -2.5, -2.0, -1.5, -1.0];
pub const OXYGEN: [f64; 5] = [8.0, 8.25, 8.5, 8.75, 9.0];
/// Upper edges of the recombination-share bins: finer toward the ionisation front, where the
/// low-ionisation lines peak.
pub const Q_EDGES: [f64; 14] = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.88, 0.94, 0.97, 0.985, 0.995, 1.0];
/// Shock speeds (km/s).
pub const SHOCK_SPEEDS: [f64; 6] = [50.0, 70.0, 100.0, 140.0, 200.0, 300.0];

/// Méndez-Delgado et al. 2022 (MNRAS 510, 4436), gradients with t² = 0: 12 + log(X/H) at
/// Galactocentric radius R (kpc).
pub const GRADIENTS: [(f64, f64); 3] = [(8.86, -0.044), (8.20, -0.063), (7.20, -0.035)];
/// GASS10 (Grevesse et al. 2010) solar oxygen, the default abundance set's.
const SOLAR_OXYGEN: f64 = 8.69;
/// Hydrogen density of the H II models (cm⁻³), and their outer over inner radius.
const MODEL_DENSITY: f64 = 100.0;
const RADIUS_RATIO: f64 = 2.0;
const CASE_B: f64 = 2.6e-13;
const LIGHT_CM_S: f64 = 2.997_924_58e10;

/// The lines whose Cloudy intensities are kept for cross-checks: label, wavelength.
const CHECK_LINES: [(&str, &str, &str); 9] = [
    ("h_alpha", "H  1", "6562.80A"),
    ("h_beta", "H  1", "4861.32A"),
    ("n_ii_6583", "N  2", "6583.45A"),
    ("s_ii_6716", "S  2", "6716.44A"),
    ("s_ii_6731", "S  2", "6730.82A"),
    ("o_iii_5007", "O  3", "5006.84A"),
    ("o_i_6300", "O  1", "6300.30A"),
    ("o_ii_3727", "Blnd", "3727.00A"),
    ("s_iii_9531", "S  3", "9530.62A"),
];

pub(crate) fn download(url: &str, path: &Path) {
    if path.exists() {
        return;
    }
    eprintln!("downloading {url} to {}", path.display());
    let status = Command::new("curl").args(["--fail", "--location", "--output"]).arg(path).arg(url).status().expect("run curl");
    assert!(status.success(), "download of {url} failed");
}

/// Download, unpack and build Cloudy and compile the atmospheres if needed; the executable.
pub(crate) fn cloudy(root: &Path) -> (PathBuf, PathBuf) {
    let dir = root.join("downloads/cloudy");
    std::fs::create_dir_all(&dir).unwrap();
    let archive = dir.join("c25.00.tar.gz");
    download(CLOUDY_URL, &archive);
    let home = dir.join(CLOUDY_DIR);
    if !home.exists() {
        assert!(Command::new("tar").arg("-xzf").arg(&archive).current_dir(&dir).status().unwrap().success());
    }
    let exe = home.join("source/cloudy.exe");
    if !exe.exists() {
        let jobs = std::thread::available_parallelism().map_or(4, |n| n.get()).to_string();
        assert!(Command::new("make").args(["-j", &jobs]).current_dir(home.join("source")).status().unwrap().success());
    }
    let data = home.join("data");
    if !data.join("wmbasic.idx").exists() {
        let gz = dir.join("wmbasic.ascii.gz");
        download(STARS_URL, &gz);
        let ascii = Command::new("gzip").arg("-dc").arg(&gz).output().unwrap().stdout;
        std::fs::write(data.join("wmbasic.ascii"), ascii).unwrap();
        cloudy_run(&exe, &data, &data, "compile", "compile stars \"wmbasic.ascii\"\n");
    }
    (exe, data)
}

/// Run one Cloudy input in `dir` (as `name.in`); its main output.
pub(crate) fn cloudy_run(exe: &Path, data: &Path, dir: &Path, name: &str, input: &str) -> String {
    let out = dir.join(format!("{name}.out"));
    if let Ok(text) = std::fs::read_to_string(&out)
        && text.contains("Cloudy exited OK")
    {
        return text;
    }
    std::fs::write(dir.join(format!("{name}.in")), input).unwrap();
    let status = Command::new(exe).args(["-r", name]).current_dir(dir).env("CLOUDY_DATA_PATH", data).status().unwrap();
    assert!(status.success(), "cloudy {name} failed");
    std::fs::read_to_string(out).unwrap()
}

/// 12 + log(X/H) for O, N and S at the radius where oxygen has the given value.
fn abundances(oxygen: f64) -> [f64; 3] {
    let radius = (GRADIENTS[0].0 - oxygen) / -GRADIENTS[0].1;
    GRADIENTS.map(|(a, b)| a + b * radius)
}

fn hii_input(teff: f64, log_u: f64, oxygen: f64, name: &str) -> String {
    let r_in = 3.0 * 10f64.powf(log_u) * LIGHT_CM_S / (MODEL_DENSITY * CASE_B * (RADIUS_RATIO.powi(3) - 1.0));
    let scale = oxygen - SOLAR_OXYGEN;
    let [o, n, s] = abundances(oxygen);
    format!(
        "title {name}\n\
         table star wmbasic {teff} 4.0 0.0\n\
         ionization parameter {log_u}\n\
         hden {:.4}\n\
         radius {:.4}\n\
         sphere\n\
         abundances GASS10\n\
         grains ISM\n\
         metals and grains {scale:.4} log\n\
         element abundance oxygen {:.4}\n\
         element abundance nitrogen {:.4}\n\
         element abundance sulphur {:.4}\n\
         save radius \"{name}.rad\" last\n\
         save physical conditions \"{name}.phy\" last\n\
         save element hydrogen \"{name}.H\" last\n\
         save element helium \"{name}.He\" last\n\
         save element oxygen \"{name}.O\" last\n\
         save element nitrogen \"{name}.N\" last\n\
         save element sulphur \"{name}.S\" last\n",
        MODEL_DENSITY.log10(),
        r_in.log10(),
        o - 12.0 - scale,
        n - 12.0 - scale,
        s - 12.0 - scale,
    )
}

fn shock_input(v: f64, name: &str) -> String {
    let t = 3.0 / 16.0 * 0.6 * 1.672_621_9e-24 * (v * 1e5).powi(2) / 1.380_649e-16;
    format!(
        "title {name}\n\
         coronal {t:.4e} K init time\n\
         hden {:.4} log\n\
         constant pressure reset\n\
         set dr 0\n\
         set nend 1\n\
         stop zone 1\n\
         iterate 600\n\
         stop time when temperature falls below 1500 K\n\
         cosmic rays background\n\
         abundances GASS10\n\
         print line cumulative\n",
        4f64.log10()
    )
}

/// Numeric columns of a Cloudy save file (comment lines skipped).
fn table(path: &Path) -> Vec<Vec<f64>> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .map(|l| l.split_whitespace().map(|v| v.parse().unwrap_or(0.0)).collect())
        .collect()
}

/// log intensity of each check line in the last table headed `heading` of an output.
fn lines(out: &str, heading: &str) -> Value {
    let start = out.rfind(heading).unwrap_or_else(|| panic!("no {heading}"));
    let block = &out[start..];
    let block = &block[..block[heading.len()..].find("line intensities").map_or(block.len(), |e| e + heading.len())];
    let mut map = serde_json::Map::new();
    for (key, label, wavelength) in CHECK_LINES {
        let needle = format!("{label}");
        let value = block.lines().find_map(|l| {
            let mut at = 0;
            while let Some(i) = l[at..].find(&needle) {
                let rest = &l[at + i + needle.len()..];
                let mut words = rest.split_whitespace();
                if words.next() == Some(wavelength) {
                    return words.next().and_then(|v| v.parse::<f64>().ok());
                }
                at += i + needle.len();
            }
            None
        });
        map.insert(key.into(), json!(value));
    }
    Value::Object(map)
}

/// The ionic fractions kept per bin, as (save-file element, column index after depth).
const IONS: [(&str, &str, usize); 8] = [
    ("h_ii", "H", 1),
    ("he_ii", "He", 1),
    ("o_i", "O", 0),
    ("o_ii", "O", 1),
    ("o_iii", "O", 2),
    ("n_ii", "N", 1),
    ("s_ii", "S", 1),
    ("s_iii", "S", 2),
];

/// Recombination-weighted ionic fractions and temperature in each bin of the recombination share.
fn hii_bins(dir: &Path, name: &str) -> Value {
    let rad = table(&dir.join(format!("{name}.rad")));
    let phy = table(&dir.join(format!("{name}.phy")));
    let element = |e: &str| table(&dir.join(format!("{name}.{e}")));
    let (h, he, o, n, s) = (element("H"), element("He"), element("O"), element("N"), element("S"));
    let zones = rad.len().min(phy.len());
    // Weight: n_e n_H dV in a sphere; recombinations add n_e n_p dV.
    let weight: Vec<f64> = (0..zones).map(|z| phy[z][3] * phy[z][2] * rad[z][1] * rad[z][1] * rad[z][3]).collect();
    let recombination: Vec<f64> = (0..zones).map(|z| weight[z] * h[z][2]).collect();
    let total: f64 = recombination.iter().sum();
    let mut bins = vec![[0f64; IONS.len() + 3]; Q_EDGES.len()];
    let mut cumulative = 0.0;
    for z in 0..zones {
        let q = (cumulative + 0.5 * recombination[z]) / total;
        cumulative += recombination[z];
        let b = Q_EDGES.iter().position(|&e| q <= e).unwrap_or(Q_EDGES.len() - 1);
        let source = |e: &str| match e {
            "H" => &h,
            "He" => &he,
            "O" => &o,
            "N" => &n,
            _ => &s,
        };
        for (k, (_, e, ion)) in IONS.iter().enumerate() {
            bins[b][k] += weight[z] * source(e)[z][1 + ion];
        }
        bins[b][IONS.len()] += weight[z];
        bins[b][IONS.len() + 1] += recombination[z] * phy[z][1];
        bins[b][IONS.len() + 2] += recombination[z];
    }
    let rows: Vec<Value> = bins
        .iter()
        .map(|b| {
            let w = b[IONS.len()].max(f64::MIN_POSITIVE);
            let mut row: Vec<f64> = IONS.iter().enumerate().map(|(k, _)| round(b[k] / w)).collect();
            row.push((b[IONS.len() + 1] / b[IONS.len() + 2].max(f64::MIN_POSITIVE)).round());
            row.push(round(b[IONS.len() + 2] / total));
            json!(row)
        })
        .collect();
    json!(rows)
}

fn round(x: f64) -> f64 {
    if x == 0.0 { 0.0 } else { let digits = 4 - x.abs().log10().floor() as i32; (x * 10f64.powi(digits)).round() / 10f64.powi(digits) }
}

/// Run `jobs` on every core.
fn parallel<T: Send>(jobs: Vec<Box<dyn FnOnce() -> T + Send>>) -> Vec<T> {
    let workers = std::thread::available_parallelism().map_or(4, |n| n.get()).min(20);
    let queue = Mutex::new(jobs.into_iter().enumerate().collect::<Vec<_>>());
    let results = Mutex::new(Vec::new());
    std::thread::scope(|scope| {
        for _ in 0..workers {
            scope.spawn(|| loop {
                let job = queue.lock().unwrap().pop();
                let Some((i, job)) = job else { break };
                let value = job();
                results.lock().unwrap().push((i, value));
            });
        }
    });
    let mut results = results.into_inner().unwrap();
    results.sort_by_key(|r| r.0);
    results.into_iter().map(|r| r.1).collect()
}

pub fn run(root: &Path) {
    let (exe, data) = cloudy(root);
    let dir = root.join("downloads/cloudy/runs");
    std::fs::create_dir_all(&dir).unwrap();
    let mut jobs: Vec<Box<dyn FnOnce() -> Value + Send>> = Vec::new();
    // Shocks first: they take longest.
    for &v in &SHOCK_SPEEDS {
        let (exe, data, dir) = (exe.clone(), data.clone(), dir.clone());
        jobs.push(Box::new(move || {
            let name = format!("shock_{v}");
            let out = cloudy_run(&exe, &data, &dir, &name, &shock_input(v, &name));
            json!({"speed_km_s": v, "log_erg_per_g": lines(&out, "Cumulative intrinsic line intensities")})
        }));
    }
    for &t in &TEMPERATURES_K {
        for &u in &LOG_U {
            for &o in &OXYGEN {
                let (exe, data, dir) = (exe.clone(), data.clone(), dir.clone());
                jobs.push(Box::new(move || {
                    let name = format!("hii_{t}_{u}_{o}");
                    let out = cloudy_run(&exe, &data, &dir, &name, &hii_input(t, u, o, &name));
                    assert!(out.contains("Calculation stopped because lowest Te reached"), "{name} did not reach its ionisation front");
                    json!({"bins": hii_bins(&dir, &name), "log_intensity": lines(&out, "Intrinsic line intensities")})
                }));
            }
        }
    }
    let mut results = parallel(jobs);
    let hii: Vec<Value> = results.split_off(SHOCK_SPEEDS.len());
    let table = json!({
        "source": "Our own Cloudy c25.00 runs (gx_stats reduce-nebular); see data/README.md, Nebular lines",
        "licence": "Computed output of Cloudy, which is under the zlib licence (data/README.md). Credit: calculations were performed with version 25.00 of Cloudy (Gunasekera et al. 2025, arXiv:2508.01102); WM-basic atmospheres of Pauldrach, Hoffmann & Lennon 2001 (A&A 375, 161)",
        "hii": {
            "temperature_k": TEMPERATURES_K,
            "log_u": LOG_U,
            "oxygen": OXYGEN,
            "q_edges": Q_EDGES,
            "columns": ["H+/H", "He+/He", "O0/O", "O+/O", "O++/O", "N+/N", "S+/S", "S++/S", "T_e (K)", "recombination share"],
            "density_cm3": MODEL_DENSITY,
            "radius_ratio": RADIUS_RATIO,
            "gradients": GRADIENTS,
            "models": hii,
        },
        "shock": {
            "preshock_density_cm3": 1.0,
            "stop_temperature_k": 1500.0,
            "models": results,
        },
    });
    let path = root.join("data/nebular_lines.json");
    std::fs::write(&path, serde_json::to_string(&table).unwrap() + "\n").unwrap();
    eprintln!("wrote {}", path.display());
}
