//! `gx_stats reduce-local`: the hand-run reduction of the smallest **catalogued** structures near
//! Sol (ADR 0002, ADR 0003) into `data/local_clouds.json`. It never runs in CI; `data/README.md`
//! says how to reproduce it.
//!
//! - **The Local Interstellar Cloud and its neighbours**, re-derived from Linsky et al. 2022 (AJ,
//!   doi:10.3847/1538-3881/ac816b; arXiv:2204.02428, CC BY 4.0), Table 6: the neutral hydrogen column of each warm cloud
//!   toward the 37 stars within 10 pc, which clouds lie in front of each, and whether the star sits
//!   inside a cloud (astrospheric absorption). With their mean density n(H I) = 0.10 cm⁻³, a column
//!   is a path length. The LIC holds the Sun, so it is fitted as a sphere whose chord from the Sun
//!   matches the LIC path toward every star where it is seen and is short where it is not. Each
//!   neighbour is one sphere around its paths, which start where the LIC ends (Linsky et al. find
//!   the space within 4 pc filled with clouds). The 2008 and 2019 tables (Redfield & Linsky;
//!   Linsky, Redfield & Tilipman), which state no licence, are not used.
//! - **Bok globules** with distances: Launhardt et al. 2010 (ApJS 188, 139; arXiv:1004.0869),
//!   Table 2 (names, B1950 positions and distances from the literature); only numbers are taken.
//!   Each globule gets the typical mass and size of their Table 1.
//! - **Loop I**: published numbers only (see [`LOOP_I`]).

use crate::reduce::{round, round_sig};
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::Command;

/// Linsky et al. 2022's mean neutral hydrogen density of the LIC and its neighbours (§3.11).
const WARM_DENSITY_CM3: f64 = 0.10;
const PC_CM: f64 = gx_core::units::PC_CM;

/// Typical Bok globule (Launhardt et al. 2010, Table 1: 5–50 M☉ and 0.2–1 pc): the geometric
/// middles, 16 M☉ of gas (11.8 M☉ of hydrogen at ×1.36) and 0.45 pc across.
const GLOBULE_HYDROGEN_SOLAR: f64 = 16.0 / 1.36;
const GLOBULE_RADIUS_PC: f64 = 0.225;

/// Loop I, the superbubble of the Sco–Cen association.
/// - Centre (l, b) = (329°, +17.5°) and angular radius 58° of the radio loop (Berkhuijsen, Haslam &
///   Salter 1971, A&A 14, 252).
/// - Its rim is near: dust on the North Polar Spur lies within 140 pc for b > 26° (Das et al. 2020,
///   MNRAS, doi:10.1093/mnras/staa2702, arXiv:2009.01320), and starlight polarisation puts the loop
///   at 112 ± 17 and 135 ± 20 pc at high latitude (Panopoulou, Dickinson & Readhead 2021, ApJ,
///   doi:10.3847/1538-4357/ac273f, arXiv:2106.14267). A sphere's rim lies at D cos θ from the Sun, so the rim
///   at 125 pc puts the centre at D = 236 pc and the radius at D sin θ = 200 pc.
/// - The shell's thickness is not measured; the interior is taken as the inner 80% of the radius.
const LOOP_I: (f64, f64, f64, f64, f64) = (329.0, 17.5, 58.0, 125.0, 0.2);

struct Download {
    dir: &'static str,
    url: &'static str,
}

const LINSKY: Download = Download { dir: "linsky2022", url: "https://arxiv.org/e-print/2204.02428v1" };
const LAUNHARDT: Download = Download { dir: "launhardt2010", url: "https://arxiv.org/e-print/1004.0869v1" };

/// Download an arXiv source bundle and unpack it; returns the folder.
fn fetch(root: &Path, d: &Download) -> PathBuf {
    let dir = root.join("downloads").join(d.dir);
    if !dir.join("source").exists() {
        std::fs::create_dir_all(&dir).expect("create downloads folder");
        eprintln!("downloading {} to {}", d.url, dir.display());
        let ok = Command::new("curl").args(["--fail", "--location", "--user-agent", "gx_stats", "--output"]).arg(dir.join("source")).arg(d.url).status().expect("run curl");
        assert!(ok.success(), "download of {} failed", d.url);
    }
    let unpacked = dir.join("unpacked");
    if !unpacked.exists() {
        std::fs::create_dir_all(&unpacked).unwrap();
        let ok = Command::new("tar").arg("xzf").arg(dir.join("source")).arg("-C").arg(&unpacked).status().expect("run tar");
        assert!(ok.success(), "unpack {}", dir.display());
    }
    unpacked
}

fn tex(dir: &Path, name_contains: &str) -> String {
    let path = std::fs::read_dir(dir)
        .unwrap()
        .filter_map(|e| e.ok().map(|e| e.path()))
        .find(|p| p.extension().is_some_and(|x| x == "tex") && p.file_name().unwrap().to_string_lossy().contains(name_contains))
        .unwrap_or_else(|| panic!("no .tex in {}", dir.display()));
    std::fs::read_to_string(path).unwrap()
}

/// LaTeX number: "--0.7", "-36.0", "08.6".
fn number(s: &str) -> f64 {
    let t = s.trim().replace("--", "-").replace('$', "");
    t.trim_end_matches('.').parse::<f64>().unwrap_or_else(|_| panic!("not a number: {s:?}"))
}

fn unit(l_deg: f64, b_deg: f64) -> [f64; 3] {
    let (l, b) = (l_deg.to_radians(), b_deg.to_radians());
    [b.cos() * l.cos(), b.cos() * l.sin(), b.sin()]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// One sight line of Linsky et al. 2022's Table 6.
#[derive(Debug)]
struct Sight {
    star: String,
    l_deg: f64,
    b_deg: f64,
    u: [f64; 3],
    distance: f64,
    /// (cloud, neutral hydrogen column cm⁻²).
    clouds: Vec<(String, f64)>,
}

fn cloud_name(raw: &str) -> String {
    let n = raw.trim().trim_matches(|c| c == '(' || c == ')' || c == '?').trim_matches(|c| c == '(' || c == ')').trim();
    match n {
        "Hya" => "Hyades".to_string(),
        other => other.to_string(),
    }
}

fn table6(text: &str) -> Vec<Sight> {
    let start = text.find("Fill factors for sight lines").expect("Table 6");
    let body = &text[start..];
    let data = &body[body.find("\\startdata").unwrap() + 10..body.find("\\enddata").unwrap()];
    let mut sights = Vec::new();
    for line in data.lines() {
        let line = line.trim().trim_end_matches("\\\\").trim();
        if line.is_empty() || line.starts_with('%') {
            continue;
        }
        let f: Vec<&str> = line.split('&').map(|s| s.trim()).collect();
        assert!(f.len() >= 10, "Table 6 row: {line}");
        let star = f[1].replace(['$', '\\', '~'], "").trim().to_string();
        let columns: Vec<f64> = f[6].split(',').map(|v| 10f64.powf(number(v))).collect();
        let names: Vec<String> = f[8].split(',').map(cloud_name).filter(|n| !n.is_empty()).collect();
        // A column per named cloud; where one column has two candidate clouds, the first is taken.
        let clouds = names.into_iter().zip(columns.iter().copied()).collect();
        let (l_deg, b_deg) = (number(f[2]), number(f[3]));
        sights.push(Sight { star, l_deg, b_deg, u: unit(l_deg, b_deg), distance: number(f[4]), clouds });
    }
    sights
}

/// Chord (pc) from the Sun along `u` to the surface of the sphere (centre c, radius r) holding it.
fn exit(u: [f64; 3], c: [f64; 3], r: f64) -> f64 {
    let uc = dot(u, c);
    uc + (uc * uc - dot(c, c) + r * r).max(0.0).sqrt()
}

/// Nelder–Mead minimisation (hand-run reduction only).
fn minimise(f: &dyn Fn(&[f64]) -> f64, start: &[f64], step: f64) -> Vec<f64> {
    let n = start.len();
    let mut simplex: Vec<Vec<f64>> = (0..=n)
        .map(|k| {
            let mut p = start.to_vec();
            if k > 0 {
                p[k - 1] += step;
            }
            p
        })
        .collect();
    for _ in 0..20_000 {
        simplex.sort_by(|a, b| f(a).total_cmp(&f(b)));
        let centroid: Vec<f64> = (0..n).map(|i| simplex[..n].iter().map(|p| p[i]).sum::<f64>() / n as f64).collect();
        let along = |t: f64| -> Vec<f64> { (0..n).map(|i| centroid[i] + t * (simplex[n][i] - centroid[i])).collect() };
        let reflected = along(-1.0);
        if f(&reflected) < f(&simplex[0]) {
            let expanded = along(-2.0);
            simplex[n] = if f(&expanded) < f(&reflected) { expanded } else { reflected };
        } else if f(&reflected) < f(&simplex[n - 1]) {
            simplex[n] = reflected;
        } else {
            let contracted = along(0.5);
            if f(&contracted) < f(&simplex[n]) {
                simplex[n] = contracted;
            } else {
                let best = simplex[0].clone();
                for p in simplex.iter_mut().skip(1) {
                    for i in 0..n {
                        p[i] = best[i] + 0.5 * (p[i] - best[i]);
                    }
                }
            }
        }
        if (f(&simplex[n]) - f(&simplex[0])).abs() < 1e-12 {
            break;
        }
    }
    simplex.sort_by(|a, b| f(a).total_cmp(&f(b)));
    simplex[0].clone()
}

/// LIC sphere: least squares on the path the LIC takes toward each star, min(chord, distance),
/// against N/n where the LIC is seen and 0 where it is not. AD Leo is left out (Linsky et al. 2022
/// §3.12: probably a shock, not one of the known clouds).
fn fit_lic(sights: &[Sight]) -> ([f64; 3], f64, f64) {
    let used: Vec<&Sight> = sights.iter().filter(|s| s.star != "AD Leo").collect();
    let observed = |s: &Sight| s.clouds.iter().find(|(n, _)| n == "LIC").map_or(0.0, |(_, column)| column / WARM_DENSITY_CM3 / PC_CM);
    let cost = |p: &[f64]| -> f64 {
        let (c, r) = ([p[0], p[1], p[2]], p[3]);
        if r <= dot(c, c).sqrt() {
            return 1e9 + dot(c, c);
        }
        used.iter().map(|s| (exit(s.u, c, r).min(s.distance) - observed(s)).powi(2)).sum()
    };
    let best = minimise(&cost, &[0.0, 0.0, 0.0, 3.0], 1.0);
    let rms = (cost(&best) / used.len() as f64).sqrt();
    ([best[0], best[1], best[2]], best[3], rms)
}

fn warm_clouds(sights: &[Sight]) -> Vec<Value> {
    let (c, r, rms) = fit_lic(sights);
    eprintln!("LIC: centre ({:.2}, {:.2}, {:.2}) pc, radius {:.2} pc, rms path residual {:.2} pc", c[0], c[1], c[2], r, rms);
    let mut out = vec![json!({"name": "LIC", "x_pc": round(c[0], 2), "y_pc": round(c[1], 2), "z_pc": round(c[2], 2), "radius_pc": round(r, 2), "density_cm3": WARM_DENSITY_CM3, "sight_lines": sights.iter().filter(|s| s.clouds.iter().any(|(n, _)| n == "LIC")).count()})];
    // Each neighbour: its path toward each star, from where the LIC ends (or ending at the star).
    let mut paths: BTreeMap<String, Vec<([f64; 3], [f64; 3], f64)>> = BTreeMap::new();
    for s in sights.iter().filter(|s| s.star != "AD Leo") {
        let mut start = exit(s.u, c, r).min(s.distance);
        for (name, column) in &s.clouds {
            if name == "LIC" || name == "unassigned" {
                continue;
            }
            let length = column / WARM_DENSITY_CM3 / PC_CM;
            let (a, b) = if start + length <= s.distance { (start, start + length) } else { ((s.distance - length).max(0.0), s.distance) };
            paths.entry(name.clone()).or_default().push((s.u.map(|x| x * a), s.u.map(|x| x * b), length));
            start = b.min(s.distance);
        }
    }
    for (name, list) in paths {
        let weight: f64 = list.iter().map(|p| p.2).sum();
        let mid = |p: &([f64; 3], [f64; 3], f64)| [0, 1, 2].map(|i| 0.5 * (p.0[i] + p.1[i]));
        let centre = [0, 1, 2].map(|i| list.iter().map(|p| mid(p)[i] * p.2).sum::<f64>() / weight);
        // Radius: the paths' half lengths and spread about the centre, kept off the Sun.
        let spread = list.iter().map(|p| {
            let m = mid(p);
            let d = [m[0] - centre[0], m[1] - centre[1], m[2] - centre[2]];
            (dot(d, d) + 0.25 * p.2 * p.2) * p.2
        });
        let radius = (spread.sum::<f64>() / weight).sqrt().min(0.95 * dot(centre, centre).sqrt());
        out.push(json!({"name": name, "x_pc": round(centre[0], 2), "y_pc": round(centre[1], 2), "z_pc": round(centre[2], 2), "radius_pc": round(radius, 2), "density_cm3": WARM_DENSITY_CM3, "sight_lines": list.len()}));
    }
    out
}

/// B1950 equatorial (degrees) to Galactic (degrees), with the IAU 1958 definition: north Galactic
/// pole at α = 192.25°, δ = 27.4°, and the north celestial pole at l = 123°.
fn galactic_from_b1950(ra: f64, dec: f64) -> (f64, f64) {
    let (a, d) = (ra.to_radians(), dec.to_radians());
    let (ap, dp) = (192.25f64.to_radians(), 27.4f64.to_radians());
    let sin_b = d.sin() * dp.sin() + d.cos() * dp.cos() * (a - ap).cos();
    let y = d.cos() * (a - ap).sin();
    let x = d.sin() * dp.cos() - d.cos() * dp.sin() * (a - ap).cos();
    let l = (123.0 - y.atan2(x).to_degrees()).rem_euclid(360.0);
    (l, sin_b.asin().to_degrees())
}

fn sexagesimal(s: &str) -> f64 {
    let t = s.replace("$", "").replace("\\phn", "");
    let sign = if t.trim_start().starts_with('-') { -1.0 } else { 1.0 };
    let parts: Vec<f64> = t.trim().trim_start_matches(['+', '-']).split(':').map(|p| p.parse::<f64>().unwrap()).collect();
    sign * (parts[0] + parts[1] / 60.0 + parts[2] / 3600.0)
}

fn globules(text: &str) -> Vec<Value> {
    let start = text.find("Coordinates and distances of the observed globules").expect("Table 2");
    let body = &text[start..];
    let data = &body[body.find("\\startdata").unwrap() + 10..body.find("\\enddata").unwrap()];
    let mut out = Vec::new();
    for line in data.lines() {
        let line = line.trim().trim_end_matches("\\\\").trim();
        if line.is_empty() || line.starts_with('%') {
            continue;
        }
        let f: Vec<&str> = line.split('&').map(|s| s.trim()).collect();
        let name = f[0].replace("\\,", " ");
        let ra = sexagesimal(f[3]) * 15.0;
        let dec = sexagesimal(&f[4].replace("$-$", "-").replace("$+$", "+"));
        let d: f64 = f[5].replace("\\phn", "").split('~').next().unwrap().trim().parse().unwrap();
        let (l, b) = galactic_from_b1950(ra, dec);
        let u = unit(l, b);
        out.push(json!({
            "name": name,
            "l_deg": round(l, 2), "b_deg": round(b, 2), "distance_pc": d,
            "x_pc": round(u[0] * d, 2), "y_pc": round(u[1] * d, 2), "z_pc": round(u[2] * d, 2),
            "radius_pc": GLOBULE_RADIUS_PC, "mass_solar": round(GLOBULE_HYDROGEN_SOLAR, 2),
        }));
    }
    out
}

pub fn run(root: &Path, _args: &[String]) {
    let sights = table6(&tex(&fetch(root, &LINSKY), ""));
    eprintln!("Linsky et al. 2022 Table 6: {} sight lines", sights.len());
    let warm = warm_clouds(&sights);
    let globules = globules(&tex(&fetch(root, &LAUNHARDT), "globmaps"));
    eprintln!("{} warm clouds, {} Bok globules", warm.len(), globules.len());
    let (l, b, theta, rim, shell) = LOOP_I;
    let distance = rim / theta.to_radians().cos();
    let table = json!({
        "description": "The smallest catalogued structures near Sol (ADR 0002), written by `gx_stats reduce-local` (see data/README.md). Positions are heliocentric Galactic Cartesian (pc; x toward l = 0, y toward l = 90°, z toward the north Galactic pole); masses are hydrogen only.",
        "warm_clouds_note": "The Local Interstellar Cloud and its neighbours, re-derived from Linsky et al. 2022 Table 6 (neutral hydrogen columns toward the 37 stars within 10 pc and the clouds in front of each) at their mean density n(H I) = 0.10 cm⁻³: the LIC is the sphere holding the Sun whose chords best match the LIC paths (and are short where no LIC is seen); each neighbour is one sphere about its paths, which start where the LIC ends. Each cloud is uniform warm atomic gas.",
        "warm_clouds_citation": "Linsky, J. L., Redfield, S., Ryder, D. & Chasan-Taber, A. 2022, AJ, \"Inhomogeneity within Local Interstellar Clouds\", doi:10.3847/1538-3881/ac816b, arXiv:2204.02428 (CC BY 4.0), Table 6",
        "warm_clouds": warm,
        "sight_lines_note": "Linsky et al. 2022 Table 6 as used for the fit: each star's direction, distance and total neutral hydrogen column (the sum over the clouds in front of it). The scorecard compares the medium's columns to these.",
        "sight_lines": sights.iter().map(|s| json!({"star": s.star, "l_deg": s.l_deg, "b_deg": s.b_deg, "distance_pc": s.distance, "hydrogen_cm2": round_sig(s.clouds.iter().map(|c| c.1).sum::<f64>())})).collect::<Vec<_>>(),
        "bok_globules_note": "Bok globules with distances from Launhardt et al. 2010 Table 2 (B1950 positions converted to Galactic; distances from the references there). Only numbers are used. Each globule takes the typical mass (16 M☉ of gas, 5–50 M☉) and size (0.45 pc across, 0.2–1 pc) of their Table 1, all molecular.",
        "bok_globules_citation": "Launhardt, R. et al. 2010, ApJS 188, 139, \"Looking into the hearts of Bok globules\", arXiv:1004.0869, Tables 1 and 2",
        "bok_globules": globules,
        "loop_i": {
            "l_deg": l, "b_deg": b, "angular_radius_deg": theta,
            "distance_pc": round(distance, 1),
            "radius_pc": round(distance * theta.to_radians().sin(), 1),
            "shell_fraction": shell,
            "note": "Loop I, the superbubble of the Sco–Cen association, as a sphere: the radio loop's centre and 58° radius (Berkhuijsen, Haslam & Salter 1971, A&A 14, 252), with its rim at 125 pc, between the starlight-polarisation distances of 112 ± 17 and 135 ± 20 pc (Panopoulou, Dickinson & Readhead 2021, ApJ, doi:10.3847/1538-4357/ac273f, arXiv:2106.14267) and inside the 140 pc within which Das et al. 2020 (MNRAS, doi:10.1093/mnras/staa2702, arXiv:2009.01320) find all the North Polar Spur's dust at b > 26°. The shell's thickness is not measured; the interior is the inner 80%. Beyond the Local Bubble's wall the medium empties the interior's smooth gas.",
            "far_edge_debate": "The North Polar Spur, Loop I's brightest arc, has also been read as a Galactic-centre structure several kpc away, the near edge of the eROSITA and Fermi bubbles (e.g. Predehl et al. 2020, Nature 588, 227, arXiv:2012.05840). Dust and starlight polarisation place it within ~100–200 pc at high latitude (Das et al. 2020; Panopoulou et al. 2021), which this table follows; at b < 11° Das et al. find the column within 700 pc, which does not rule out a distant component behind it. The eROSITA and Fermi bubbles join the medium separately (#53).",
        },
    });
    let text = serde_json::to_string_pretty(&table).unwrap() + "\n";
    let out = root.join("data/local_clouds.json");
    std::fs::write(&out, text).expect("write data/local_clouds.json");
    eprintln!("wrote {}", out.display());
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn b1950_to_galactic_puts_the_poles_and_centre_where_iau_1958_does() {
        let (_, b) = galactic_from_b1950(192.25, 27.4);
        assert!((b - 90.0).abs() < 1e-9);
        // The Galactic centre in B1950: α = 17h42m24s, δ = −28°55′ (IAU 1958).
        let (l, b) = galactic_from_b1950(265.6, -28.917);
        assert!((l.rem_euclid(360.0) - 0.0).abs() < 0.1 || (l - 360.0).abs() < 0.1, "{l}");
        assert!(b.abs() < 0.1, "{b}");
    }

    #[test]
    fn a_sphere_holding_the_sun_has_chords_that_reach_its_surface() {
        let (c, r) = ([1.0, 0.0, 0.0], 3.0);
        assert!((exit([1.0, 0.0, 0.0], c, r) - 4.0).abs() < 1e-12);
        assert!((exit([-1.0, 0.0, 0.0], c, r) - 2.0).abs() < 1e-12);
    }
}
