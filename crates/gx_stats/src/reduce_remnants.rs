//! `gx_stats reduce-remnants`: the hand-run reduction of the catalogued **supernova remnants**
//! (ADR 0002's supernova-remnant amendment, ADR 0003). It downloads Green's catalogue of Galactic
//! supernova remnants (2024 October version) and the LaTeX sources of Ranasinghe & Leahy's distance
//! table (2022) and evolutionary models (2020) into the git-ignored `downloads/` folder, joins them
//! on Galactic coordinates and writes the small committed table `data/catalogued_remnants.json`:
//! every remnant in Green's catalogue with a distance, with its type and age where they are
//! measured. Only numbers are used. It never runs in CI; `data/README.md` says how to reproduce it.

use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::Command;

struct Source {
    dir: &'static str,
    file: &'static str,
    url: &'static str,
}

const GREEN: Source = Source { dir: "green2024", file: "snrs.data.html", url: "https://www.mrao.cam.ac.uk/surveys/snrs/snrs.data.html" };
const DISTANCES: Source = Source { dir: "ranasinghe2022", file: "2209.04570v2.tar.gz", url: "https://arxiv.org/e-print/2209.04570v2" };
const MODELS: Source = Source { dir: "ranasinghe2020", file: "2003.08998v4.tar.gz", url: "https://arxiv.org/e-print/2003.08998v4" };

/// Green 2015 (MNRAS 454, 1517, §2): the catalogue is thought nearly complete above this 1 GHz
/// surface brightness (W m⁻² Hz⁻¹ sr⁻¹).
const SIGMA_LIMIT: f64 = 1e-20;
/// Green 2015 (§2.2): catalogued remnants fall off sharply below this angular size (arcmin).
const MIN_SIZE_ARCMIN: f64 = 4.0;
/// The epoch (year) at which historical ages are counted: the catalogue's version.
const EPOCH: f64 = 2024.0;

/// Historical and dated remnants: Green name, explosion year, type.
/// Green & Stephenson 2003 (historical supernovae); Cas A from its expansion (Fesen et al. 2006,
/// ApJ 645, 283: 1681 ± 19) and type IIb (Krause et al. 2008, Science 320, 1195); Tycho Ia (Krause
/// et al. 2008, Nature 456, 617); G1.9+0.3 about 1900 (Reynolds et al. 2008, ApJ 680, L41) and Ia
/// (Borkowski et al. 2013); Kepler Ia (Reynolds et al. 2007, ApJ 668, L135); SN 1006 Ia; the Crab
/// SN 1054, core collapse.
const DATED: [(&str, f64, &str); 6] = [
    ("G1.9+0.3", 1900.0, "Ia"),
    ("G4.5+6.8", 1604.0, "Ia"),
    ("G111.7-2.1", 1681.0, "CC"),
    ("G120.1+1.4", 1572.0, "Ia"),
    ("G184.6-5.8", 1054.0, "CC"),
    ("G327.6+14.6", 1006.0, "Ia"),
];

/// Distances (kpc) that replace Ranasinghe & Leahy 2022's: the Crab's 3.37 (+4.04/−0.97) kpc is a
/// Gaia parallax they themselves exclude from their analysis as an outlier (their §4); the
/// expansion parallax gives 2.0 ± 0.5 kpc (Trimble 1973, PASP 85, 579), the distance in common use.
const DISTANCE_OVERRIDES: [(&str, f64); 1] = [("G184.6-5.8", 2.0)];

fn download(root: &Path, source: &Source) -> PathBuf {
    let dir = root.join("downloads").join(source.dir);
    std::fs::create_dir_all(&dir).expect("create downloads folder");
    let path = dir.join(source.file);
    if !path.exists() {
        eprintln!("downloading {} to {}", source.url, path.display());
        let status = Command::new("curl")
            .args(["--fail", "--location", "--output"])
            .arg(&path)
            .arg(source.url)
            .status()
            .expect("run curl (the reduction downloads with curl)");
        assert!(status.success(), "download of {} failed", source.url);
    }
    path
}

/// The text of one file inside a gzipped tar archive (read with the system `tar`).
fn tar_member(archive: &Path, suffix: &str) -> String {
    let list = Command::new("tar").arg("-tzf").arg(archive).output().expect("run tar");
    let names = String::from_utf8(list.stdout).expect("tar listing");
    let name = names.lines().find(|n| n.ends_with(suffix)).unwrap_or_else(|| panic!("no {suffix} in {}", archive.display()));
    let out = Command::new("tar").arg("-xzOf").arg(archive).arg(name).output().expect("run tar");
    String::from_utf8_lossy(&out.stdout).into_owned()
}

/// Coordinates rounded to Green's 0.1° naming grid, as a join key.
fn key(l: f64, b: f64) -> (i64, i64) {
    ((l * 10.0).round() as i64, (b * 10.0).round() as i64)
}

fn green_name(l: f64, b: f64) -> String {
    format!("G{l:.1}{}{:.1}", if b < 0.0 { "-" } else { "+" }, b.abs())
}

/// A leading decimal number of a field like "100?", "0.6", "3.5x2.5".
fn leading_number(s: &str) -> Option<f64> {
    let end = s.find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == '+')).unwrap_or(s.len());
    s[..end].parse().ok()
}

#[derive(Clone, Debug)]
struct Green {
    l: f64,
    b: f64,
    major: f64,
    minor: f64,
    morphology: String,
    flux_jy: Option<f64>,
    spectral_index: Option<f64>,
    names: String,
}

impl Green {
    /// Mean 1 GHz surface brightness (W m⁻² Hz⁻¹ sr⁻¹) over the elliptical outline.
    fn surface_brightness(&self) -> Option<f64> {
        let arcmin = std::f64::consts::PI / (180.0 * 60.0);
        let solid_angle = std::f64::consts::PI / 4.0 * self.major * self.minor * arcmin * arcmin;
        self.flux_jy.map(|s| s * 1e-26 / solid_angle)
    }
}

fn parse_green(html: &str) -> Vec<Green> {
    let mut rows = Vec::new();
    let text = html.replace("&nbsp;", " ");
    for raw in text.lines() {
        let line: String = {
            // Strip HTML tags.
            let mut out = String::new();
            let mut inside = false;
            for c in raw.chars() {
                match c {
                    '<' => inside = true,
                    '>' => inside = false,
                    _ if !inside => out.push(c),
                    _ => {}
                }
            }
            out
        };
        let t: Vec<&str> = line.split_whitespace().collect();
        if t.len() < 11 {
            continue;
        }
        let (Ok(l), Ok(b)) = (t[0].parse::<f64>(), t[1].parse::<f64>()) else { continue };
        if !t[1].starts_with('+') && !t[1].starts_with('-') {
            continue;
        }
        let size = t[7];
        let (major, minor) = match size.split_once('x') {
            Some((a, c)) => (leading_number(a).unwrap(), leading_number(c).unwrap()),
            None => {
                let d = leading_number(size).unwrap_or_else(|| panic!("size {size}"));
                (d, d)
            }
        };
        rows.push(Green {
            l,
            b,
            major: major.max(minor),
            minor: major.min(minor),
            morphology: t[8].to_string(),
            flux_jy: leading_number(t[9]),
            spectral_index: if t[10].contains('?') || t[10] == "varies" { None } else { leading_number(t[10]) },
            names: t[11..].join(" "),
        });
    }
    rows
}

/// "G$5.7-0.1^\ddagger$" → (5.7, −0.1).
fn latex_name(field: &str) -> Option<(f64, f64)> {
    let cleaned: String = field.replace("\\ddagger", "").replace("\\dagger", "").chars().filter(|c| !matches!(c, '$' | '^' | ' ' | '{' | '}')).collect();
    let rest = cleaned.trim().strip_prefix('G')?;
    if rest.len() < 2 {
        return None;
    }
    let split = rest[1..].find(['+', '-'])? + 1;
    Some((rest[..split].parse().ok()?, rest[split..].parse().ok()?))
}

/// The value of a distance field ("8.34 $\pm$ 0.16", "$5.1^{+0.8}_{-0.7}$", "16.4"); None for
/// "\nodata" and for bounds ("$>2.3$", "$\geqslant$10").
fn latex_value(field: &str) -> Option<f64> {
    let f = field.trim();
    if f.contains("nodata") || f.contains('>') || f.contains("geq") || f.contains('<') || f.is_empty() {
        return None;
    }
    let start = f.find(|c: char| c.is_ascii_digit())?;
    leading_number(&f[start..])
}

fn table_rows(tex: &str, label: &str) -> Vec<Vec<String>> {
    let start = tex.find(label).unwrap_or_else(|| panic!("no table {label}"));
    let body = &tex[start..];
    let data = body.find("\\startdata").unwrap() + "\\startdata".len();
    let end = body.find("\\enddata").unwrap();
    body[data..end]
        .split("\\\\")
        .map(|row| row.lines().filter(|l| !l.trim_start().starts_with('%')).collect::<Vec<_>>().join(" "))
        .filter(|row| row.contains('&'))
        .map(|row| row.split('&').map(|c| c.trim().to_string()).collect())
        .collect()
}

pub fn run(root: &Path) {
    let green = parse_green(&std::fs::read_to_string(download(root, &GREEN)).expect("read Green catalogue"));
    assert_eq!(green.len(), 310, "Green 2024 October lists 310 remnants");
    let distances_tex = tar_member(&download(root, &DISTANCES), "RadialDist.tex");
    let models_tex = tar_member(&download(root, &MODELS), ".tex");

    // Ranasinghe & Leahy 2022 Table 1: revised distance where given, else the literature distance.
    let mut distance: BTreeMap<(i64, i64), f64> = BTreeMap::new();
    for row in table_rows(&distances_tex, "Galactic SNRs with reliable distances") {
        let Some((l, b)) = latex_name(&row[1]) else { continue };
        if let Some(d) = latex_value(&row[6]).or_else(|| latex_value(&row[2])) {
            distance.entry(key(l, b)).or_insert(d);
        }
    }
    for (name, d) in DISTANCE_OVERRIDES {
        let (l, b) = latex_name(name).unwrap();
        distance.insert(key(l, b), d);
    }
    // Ranasinghe & Leahy 2020 Tables 1 (type) and 2 (model age, standard s = 0, n = 7 model).
    let mut kind: BTreeMap<(i64, i64), String> = BTreeMap::new();
    for row in table_rows(&models_tex, "Observed Quantities of 43 SNRs") {
        if let Some((l, b)) = latex_name(&format!("G{}", row[0].trim_start_matches('G'))) {
            let t = row[1].trim().trim_end_matches('?');
            if t == "Ia" || t == "CC" {
                kind.insert(key(l, b), t.to_string());
            }
        }
    }
    let mut age: BTreeMap<(i64, i64), f64> = BTreeMap::new();
    for row in table_rows(&models_tex, "Standard (s=0, n=7 forward shock) Model Results") {
        if let (Some((l, b)), Some(a)) = (latex_name(&format!("G{}", row[0].trim_start_matches('G'))), leading_number(row[2].trim())) {
            age.insert(key(l, b), a);
        }
    }
    for (name, year, t) in DATED {
        let (l, b) = latex_name(name).unwrap();
        age.insert(key(l, b), EPOCH - year);
        kind.insert(key(l, b), t.to_string());
    }

    let mut rows = Vec::new();
    let mut matched_models = 0;
    for g in &green {
        let k = key(g.l, g.b);
        let Some(&d_kpc) = distance.get(&k) else { continue };
        if kind.contains_key(&k) || age.contains_key(&k) {
            matched_models += 1;
        }
        rows.push(json!([
            green_name(g.l, g.b),
            g.l,
            g.b,
            (d_kpc * 1000.0).round(),
            g.major,
            g.minor,
            g.morphology,
            g.flux_jy,
            g.spectral_index,
            kind.get(&k),
            age.get(&k).map(|a| a.round()),
            if g.names.is_empty() { Value::Null } else { Value::from(g.names.clone()) },
        ]));
    }
    let bright = green.iter().filter(|g| g.surface_brightness().is_some_and(|s| s >= SIGMA_LIMIT)).count();
    let resolved = green.iter().filter(|g| g.surface_brightness().is_some_and(|s| s >= SIGMA_LIMIT) && (g.major * g.minor).sqrt() >= MIN_SIZE_ARCMIN).count();
    eprintln!(
        "{} of {} remnants have distances ({} distance rows); {matched_models} with type or age; {bright} with Σ ≥ 1e-20 ({resolved} also ≥ 4′)",
        rows.len(),
        green.len(),
        distance.len()
    );
    let table = json!({
        "description": "Catalogued supernova remnants (ADR 0002): every remnant in Green's catalogue with a distance from Ranasinghe & Leahy 2022, with type and age where measured. Written by `gx_stats reduce-remnants`; see data/README.md.",
        "licence": "Numbers only (ADR 0003): positions, sizes, flux densities, distances, types and ages from the publications cited, used as facts.",
        "citation": [
            "Green, D. A. 2025, J. Astrophys. Astron. 46, 14; catalogue of Galactic supernova remnants, 2024 October version, https://www.mrao.cam.ac.uk/surveys/snrs/",
            "Ranasinghe, S. & Leahy, D. 2022, ApJ 940, 63 (arXiv:2209.04570v2), Table 1",
            "Ranasinghe, S. & Leahy, D. 2020 (arXiv:2003.08998v4), Tables 1 and 2",
            "Crab distance: Trimble 1973, PASP 85, 579. Historical ages and types: Green & Stephenson 2003; Fesen et al. 2006; Krause et al. 2008a,b; Reynolds et al. 2007, 2008; Borkowski et al. 2013"
        ],
        "epoch_year": EPOCH,
        "sigma_limit_w_m2_hz_sr": SIGMA_LIMIT,
        "green_remnants": green.len(),
        "green_remnants_above_sigma_limit": bright,
        "min_size_arcmin": MIN_SIZE_ARCMIN,
        "green_remnants_above_sigma_limit_and_min_size": resolved,
        "columns": ["name", "l_deg", "b_deg", "distance_pc", "major_arcmin", "minor_arcmin", "morphology", "flux_1ghz_jy", "spectral_index", "supernova_type", "age_yr", "other_names"],
        "remnants": rows,
    });
    let mut text = String::from("{\n");
    let obj = table.as_object().unwrap();
    let n = obj.len();
    for (i, (k, v)) in obj.iter().enumerate() {
        let sep = if i + 1 == n { "" } else { "," };
        if k == "remnants" {
            text.push_str("  \"remnants\": [\n");
            let list = v.as_array().unwrap();
            for (j, r) in list.iter().enumerate() {
                text.push_str(&format!("    {}{}\n", r, if j + 1 == list.len() { "" } else { "," }));
            }
            text.push_str(&format!("  ]{sep}\n"));
        } else {
            text.push_str(&format!("  {}: {}{sep}\n", Value::from(k.as_str()), v));
        }
    }
    text.push_str("}\n");
    let out = root.join("data/catalogued_remnants.json");
    std::fs::write(&out, text).expect("write data/catalogued_remnants.json");
    eprintln!("wrote {}", out.display());
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn latex_fields_parse() {
        assert_eq!(latex_name("G$5.7-0.1^\\ddagger$"), Some((5.7, -0.1)));
        assert_eq!(latex_name(" G$18.76-0.072^\\dagger$ "), Some((18.76, -0.072)));
        assert_eq!(latex_value("8.34 $\\pm$ 0.16"), Some(8.34));
        assert_eq!(latex_value("$5.1^{+0.8}_{-0.7}$"), Some(5.1));
        assert_eq!(latex_value("$>2.3$"), None);
        assert_eq!(latex_value("\\nodata"), None);
        assert_eq!(green_name(4.5, 6.8), "G4.5+6.8");
        assert_eq!(green_name(327.6, 14.6), "G327.6+14.6");
    }
}
