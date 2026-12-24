//! `gx_stats reduce-bubble`: the hand-run reduction of the **Local Bubble** shell (ADR 0002,
//! ADR 0003). It finds the shell in the Edenhofer et al. 2024 dust map (already downloaded by
//! `reduce-clouds` into the git-ignored `downloads/` folder) with O'Neill et al. 2024's published
//! method, measures the shell's dust in excess of the medium's smooth layers and **catalogued**
//! clouds, resamples it to HEALPix N_side 32 and writes the small committed table
//! `data/local_bubble.json`. It never runs in CI; `data/README.md` says how to reproduce it.
//!
//! O'Neill et al. 2024 (ApJ 973, 136, §2.2; arXiv:2403.04961) define the shell along each line of
//! sight from the Sun as the first significant peak of the differential extinction A′ (ZGR23 units
//! per pc), sampled at 1 pc from 69 to 650 pc and smoothed by a Gaussian of σ = 7 pc. A peak is
//! significant when its prominence P is at least 2.04×10⁻⁶ ZGR23/pc. Its inner and outer edges are
//! where A′ falls to A′_peak − P/2 before and after it; when that range would contain another,
//! lower significant peak, the edge moves to the minimum between the two. Their CC0 tables on
//! Harvard Dataverse (doi:10.7910/DVN/INB1RB) were not downloadable when this was written (the site
//! answers scripted clients with a bot challenge), so the shell is re-derived here from the same
//! map with the same method, and checked against their published statistics.

use crate::fits;
use crate::reduce::{self, EDENHOFER, EDENHOFER_AV_PER_E, RV, SMOOTH_SEED, round, round_sig};
use gx_core::healpix;
use gx_core::units::{HYDROGEN_MASS, M_SUN, PC_CM};
use gx_galaxy::medium::Medium;
use serde_json::{Value, json};
use std::path::Path;

/// O'Neill et al. 2024's line-of-sight sampling (pc), smoothing (pc) and minimum prominence
/// (ZGR23 pc⁻¹).
pub const DISTANCE_MIN_PC: f64 = 69.0;
pub const DISTANCE_MAX_PC: f64 = 650.0;
pub const SMOOTHING_PC: f64 = 7.0;
pub const PROMINENCE_MIN: f64 = 2.04e-6;
/// Their conversion of A′ to hydrogen density, n = 1653 cm⁻³ × A′ (their eq. 4 and appendix C),
/// and their ×1.37 from hydrogen to total mass, used only to compare with their shell mass.
const ONEILL_DENSITY_PER_AP: f64 = 1653.0;
const ONEILL_GAS_PER_HYDROGEN: f64 = 1.37;
/// The committed table's resolution.
pub const OUT_NSIDE: u32 = 32;

/// Gaussian smoothing with reflected ends (as scipy.ndimage.gaussian_filter1d), kernel to 4σ.
pub fn smooth(x: &[f64], sigma: f64) -> Vec<f64> {
    let radius = (4.0 * sigma).ceil() as isize;
    let kernel: Vec<f64> = (-radius..=radius).map(|k| (-0.5 * (k as f64 / sigma).powi(2)).exp()).collect();
    let norm: f64 = kernel.iter().sum();
    let n = x.len() as isize;
    let reflect = |mut i: isize| {
        loop {
            if i < 0 {
                i = -i - 1;
            } else if i >= n {
                i = 2 * n - i - 1;
            } else {
                return i as usize;
            }
        }
    };
    (0..n)
        .map(|i| kernel.iter().enumerate().map(|(k, w)| w * x[reflect(i + k as isize - radius)]).sum::<f64>() / norm)
        .collect()
}

/// Local maxima (the middle of a flat top) with their prominences, as scipy.signal.find_peaks.
pub fn peaks(x: &[f64]) -> Vec<(usize, f64)> {
    let n = x.len();
    let mut out = Vec::new();
    let mut i = 1;
    while i + 1 < n {
        if x[i - 1] < x[i] {
            let mut j = i;
            while j + 1 < n && x[j + 1] == x[i] {
                j += 1;
            }
            if j + 1 < n && x[j + 1] < x[i] {
                let p = (i + j) / 2;
                let mut left = x[p];
                let mut k = p;
                while k > 0 && x[k - 1] <= x[p] {
                    k -= 1;
                    left = left.min(x[k]);
                }
                let mut right = x[p];
                let mut k = p;
                while k + 1 < n && x[k + 1] <= x[p] {
                    k += 1;
                    right = right.min(x[k]);
                }
                out.push((p, x[p] - left.max(right)));
            }
            i = j + 1;
        } else {
            i += 1;
        }
    }
    out
}

/// The shell along one smoothed profile: fractional sample indices of the inner edge, the peak and
/// the outer edge, or `None` when no peak is significant.
pub fn shell(x: &[f64], prominence_min: f64) -> Option<(f64, usize, f64)> {
    let significant: Vec<(usize, f64)> = peaks(x).into_iter().filter(|&(_, p)| p >= prominence_min).collect();
    let &(peak, prominence) = significant.first()?;
    let level = x[peak] - 0.5 * prominence;
    let argmin = |a: usize, b: usize| (a..=b).min_by(|&i, &j| x[i].total_cmp(&x[j])).unwrap();
    // Inner edge: the first crossing of the level before the peak (the profile's start if none).
    let mut inner = 0.0;
    let mut k = peak;
    while k > 0 {
        if x[k - 1] <= level {
            inner = (k - 1) as f64 + (level - x[k - 1]) / (x[k] - x[k - 1]);
            break;
        }
        k -= 1;
    }
    let mut outer = (x.len() - 1) as f64;
    let mut k = peak;
    while k + 1 < x.len() {
        if x[k + 1] <= level {
            outer = k as f64 + (x[k] - level) / (x[k] - x[k + 1]);
            break;
        }
        k += 1;
    }
    // Another significant peak inside the half-prominence range: stop at the minimum between them.
    if let Some(&(next, _)) = significant.iter().find(|&&(q, _)| q > peak && (q as f64) < outer) {
        outer = argmin(peak, next) as f64;
    }
    Some((inner, peak, outer))
}

/// The samples' distances (pc) and the map shell holding each.
fn samples(edges: &[f64]) -> (Vec<f64>, Vec<usize>) {
    let count = (DISTANCE_MAX_PC - DISTANCE_MIN_PC) as usize + 1;
    let distances: Vec<f64> = (0..count).map(|k| DISTANCE_MIN_PC + k as f64).collect();
    let shells = distances.iter().map(|&d| edges.partition_point(|&e| e <= d).clamp(1, edges.len() - 1) - 1).collect();
    (distances, shells)
}

/// One catalogued cloud's sphere of gas, as the medium holds it: central density (cm⁻³) and
/// radius (pc) of the (1 − r²/R²)² profile, heliocentric centre (pc).
struct Sphere {
    centre: [f64; 3],
    radius: f64,
    central: f64,
}

impl Sphere {
    fn new(centre: [f64; 3], radius: f64, mass_solar: f64) -> Sphere {
        let hydrogen = mass_solar * M_SUN / HYDROGEN_MASS / PC_CM.powi(3);
        Sphere { centre, radius, central: hydrogen * 105.0 / (32.0 * std::f64::consts::PI * radius.powi(3)) }
    }

    /// ∫ n ds (cm⁻³ pc) along `s u` for s in [a, b] (u a unit vector from the Sun).
    fn chord(&self, u: [f64; 3], a: f64, b: f64) -> f64 {
        let s_mid = self.centre[0] * u[0] + self.centre[1] * u[1] + self.centre[2] * u[2];
        let c2 = self.centre.iter().map(|c| c * c).sum::<f64>();
        let b2 = (c2 - s_mid * s_mid).max(0.0);
        let r2 = self.radius * self.radius;
        if b2 >= r2 {
            return 0.0;
        }
        let half = (r2 - b2).sqrt();
        let (lo, hi) = ((a - s_mid).max(-half), (b - s_mid).min(half));
        if lo >= hi {
            return 0.0;
        }
        let w = 1.0 - b2 / r2;
        let f = |q: f64| {
            let u2 = q * q / r2;
            q * (w * w - (2.0 / 3.0) * w * u2 + 0.2 * u2 * u2)
        };
        self.central * (f(hi) - f(lo))
    }
}

/// Every catalogued cloud's molecular core and atomic envelope, from the committed table.
fn catalogued_spheres(root: &Path) -> Vec<Sphere> {
    let text = std::fs::read_to_string(root.join("data/catalogued_clouds.json")).expect("read data/catalogued_clouds.json");
    let table: Value = serde_json::from_str(&text).expect("catalogued_clouds.json");
    let columns: Vec<&str> = table["columns"].as_array().unwrap().iter().map(|c| c.as_str().unwrap()).collect();
    let col = |name: &str| columns.iter().position(|c| *c == name).unwrap();
    let (x, y, z, m, r, mm, mr) = (col("x_pc"), col("y_pc"), col("z_pc"), col("mass_solar"), col("radius_pc"), col("molecular_mass_solar"), col("molecular_radius_pc"));
    let mut spheres = Vec::new();
    for row in table["clouds"].as_array().unwrap() {
        let v = |k: usize| row[k].as_f64().unwrap();
        let centre = [v(x), v(y), v(z)];
        if v(mm) > 0.0 && v(mr) > 0.0 {
            spheres.push(Sphere::new(centre, v(mr), v(mm)));
        }
        if v(m) > v(mm) && v(r) > 0.0 {
            spheres.push(Sphere::new(centre, v(r), v(m) - v(mm)));
        }
    }
    spheres
}

/// The shell along one line of sight at the map's resolution.
#[derive(Clone, Copy, Default)]
struct Sight {
    found: bool,
    inner: f64,
    peak: f64,
    outer: f64,
    /// Hydrogen column (cm⁻²) of the shell's dust in excess of the smooth layers and catalogued clouds.
    excess_column: f64,
    /// O'Neill et al. 2024's shell mass on this sight line (M☉, with helium).
    oneill_mass: f64,
}

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    let n = v.len();
    if n == 0 {
        return f64::NAN;
    }
    if n % 2 == 1 { v[n / 2] } else { 0.5 * (v[n / 2 - 1] + v[n / 2]) }
}

pub fn run(root: &Path, _args: &[String]) {
    let path = reduce::download(root, &EDENHOFER);
    let hdus = fits::hdus(&path);
    let mean = fits::find(&hdus, "MEAN");
    let nside = mean.int("NSIDE") as u32;
    assert_eq!(mean.get("ORDERING"), Some("NEST"));
    let npix = mean.int("NAXIS1") as usize;
    let shells = mean.int("NAXIS2") as usize;
    let edges: Vec<f64> = fits::read_f32(&path, fits::find(&hdus, "RADIAL PIXEL BOUNDARIES"), 0, shells + 1).into_iter().map(f64::from).collect();
    eprintln!("Edenhofer 2024: N_side {nside}, {shells} shells from {:.1} to {:.1} pc", edges[0], edges[shells]);
    let raw = fits::read_f32(&path, mean, 0, npix * shells);
    let reddening: Vec<f32> = raw.iter().map(|&v| (v as f64 * EDENHOFER_AV_PER_E / RV) as f32).collect();
    let medium = Medium::new(SMOOTH_SEED);
    eprintln!("subtracting the smooth medium");
    let excess = reduce::subtract_smooth(nside, &edges, &reddening, &medium);
    drop(reddening);
    let spheres = catalogued_spheres(root);
    eprintln!("{} catalogued cloud spheres", spheres.len());

    let (distances, sample_shell) = samples(&edges);
    let pixel_area = healpix::pixel_area(nside);
    let threads = std::thread::available_parallelism().map_or(4, |n| n.get()).min(12);
    let chunk = npix.div_ceil(threads);
    let mut sights = vec![Sight::default(); npix];
    std::thread::scope(|scope| {
        for (k, out) in sights.chunks_mut(chunk).enumerate() {
            let (raw, excess, spheres, distances, sample_shell) = (&raw, &excess, &spheres, &distances, &sample_shell);
            scope.spawn(move || {
                for (j, sight) in out.iter_mut().enumerate() {
                    let p = k * chunk + j;
                    let u = healpix::pix2vec_nest(nside, p as u64);
                    let profile: Vec<f64> = sample_shell.iter().map(|&s| raw[s * npix + p] as f64).collect();
                    let Some((inner, peak, outer)) = shell(&smooth(&profile, SMOOTHING_PC), PROMINENCE_MIN) else {
                        continue;
                    };
                    let at = |i: f64| DISTANCE_MIN_PC + i;
                    let (d_in, d_out) = (at(inner), at(outer));
                    let mut excess_pc = 0.0;
                    let mut oneill = 0.0;
                    for (i, (&d, &s)) in distances.iter().zip(sample_shell).enumerate() {
                        // 1 pc samples whose centres fall inside the shell.
                        if (i as f64) < inner || (i as f64) > outer {
                            continue;
                        }
                        excess_pc += excess[s * npix + p] as f64;
                        oneill += ONEILL_DENSITY_PER_AP * profile[i] * d * d * pixel_area;
                    }
                    let clouds: f64 = spheres.iter().map(|c| c.chord(u, d_in, d_out)).sum();
                    *sight = Sight {
                        found: true,
                        inner: d_in,
                        peak: at(peak as f64),
                        outer: d_out,
                        excess_column: ((excess_pc - clouds) * PC_CM).max(0.0),
                        oneill_mass: oneill * PC_CM.powi(3) * HYDROGEN_MASS / M_SUN * ONEILL_GAS_PER_HYDROGEN,
                    };
                }
            });
        }
    });

    let found: Vec<&Sight> = sights.iter().filter(|s| s.found).collect();
    let summary = json!({
        "sight_lines_with_shell": found.len(),
        "sight_lines": npix,
        "inner_median_pc": round(median(found.iter().map(|s| s.inner).collect()), 1),
        "peak_median_pc": round(median(found.iter().map(|s| s.peak).collect()), 1),
        "outer_median_pc": round(median(found.iter().map(|s| s.outer).collect()), 1),
        "thickness_median_pc": round(median(found.iter().map(|s| s.outer - s.inner).collect()), 1),
        "oneill_mass_solar": round_sig(found.iter().map(|s| s.oneill_mass).sum()),
    });
    eprintln!("N_side {nside} shell: {summary}");

    // Resample to N_side 32: medians of the edges and the mean excess column of the 64 children.
    let ratio = healpix::pixel_count(nside) as usize / healpix::pixel_count(OUT_NSIDE) as usize;
    let mut rows = Vec::new();
    let mut empty = 0;
    for parent in 0..healpix::pixel_count(OUT_NSIDE) as usize {
        let children = &sights[parent * ratio..(parent + 1) * ratio];
        let with: Vec<&Sight> = children.iter().filter(|s| s.found).collect();
        if with.is_empty() {
            empty += 1;
            rows.push(json!([DISTANCE_MAX_PC, DISTANCE_MAX_PC, DISTANCE_MAX_PC, 0.0]));
            continue;
        }
        let column = children.iter().map(|s| s.excess_column).sum::<f64>() / ratio as f64;
        rows.push(json!([
            round(median(with.iter().map(|s| s.inner).collect()), 1),
            round(median(with.iter().map(|s| s.peak).collect()), 1),
            round(median(with.iter().map(|s| s.outer).collect()), 1),
            round_sig(column),
        ]));
    }
    eprintln!("{empty} N_side {OUT_NSIDE} pixels without a shell");

    let table = json!({
        "description": "The Local Bubble's shell near Sol (ADR 0002), written by `gx_stats reduce-bubble` (see data/README.md). One row per NESTED HEALPix pixel at N_side 32 in heliocentric Galactic coordinates: the median inner edge, peak and outer edge distances (pc) of the shell along the pixel's 64 Edenhofer 2024 sight lines, and their mean hydrogen column (cm⁻², hydrogen only, at the medium's N_H/E(B−V) of fully depleted gas) of the shell's dust in excess of the model's smooth layers and catalogued clouds. The medium empties its smooth layers inside the inner edge and lays the excess column between the edges.",
        "method": {
            "name": "O'Neill et al. 2024, §2.2: first significant peak of the differential extinction",
            "sampling_pc": [DISTANCE_MIN_PC, DISTANCE_MAX_PC, 1.0],
            "smoothing_sigma_pc": SMOOTHING_PC,
            "prominence_min_zgr23_per_pc": PROMINENCE_MIN,
            "edge_level": "peak minus half the prominence",
            "smooth_medium_subtracted": "Medium::smooth_reddening_per_pc, galaxy seed 42",
            "catalogued_clouds_subtracted": "data/catalogued_clouds.json, chord of each core and envelope",
        },
        "citation": "O'Neill, T. J. et al. 2024, ApJ 973, 136, \"The Local Bubble is a Local Chimney\" (method); Edenhofer, G. et al. 2024, A&A 685, A82 (map)",
        "source": {"doi": "10.5281/zenodo.10658339", "file": EDENHOFER.file, "md5": EDENHOFER.md5},
        "licence": "CC BY 4.0 (a reduced derivative of the Edenhofer et al. 2024 map; O'Neill et al. 2024's own tables are CC0, doi:10.7910/DVN/INB1RB)",
        "summary": summary,
        "nside": OUT_NSIDE,
        "ordering": "NESTED",
        "columns": ["inner_pc", "peak_pc", "outer_pc", "shell_hydrogen_cm2"],
        "pixels": rows,
    });
    let out = root.join("data/local_bubble.json");
    let mut text = String::from("{\n");
    let object = table.as_object().unwrap();
    for (i, (key, value)) in object.iter().enumerate() {
        let body = if key == "pixels" {
            let lines: Vec<String> = value.as_array().unwrap().iter().map(|r| format!("    {r}")).collect();
            format!("[\n{}\n  ]", lines.join(",\n"))
        } else {
            serde_json::to_string_pretty(value).unwrap().replace('\n', "\n  ")
        };
        text += &format!("  {}: {}{}\n", Value::String(key.clone()), body, if i + 1 < object.len() { "," } else { "" });
    }
    text += "}\n";
    std::fs::write(&out, text).expect("write data/local_bubble.json");
    eprintln!("wrote {}", out.display());
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn prominence_is_height_above_the_higher_base() {
        let x = [0.0, 1.0, 3.0, 1.0, 2.0, 5.0, 4.0, 0.5];
        let p = peaks(&x);
        assert_eq!(p, vec![(2, 2.0), (5, 4.5)]);
    }

    #[test]
    fn the_shell_is_the_first_significant_peak_with_half_prominence_edges() {
        // A small bump (not significant), then a peak of 10 over a floor of 2.
        let x: Vec<f64> = (0..60)
            .map(|i| {
                let d = i as f64;
                0.3 * (-((d - 8.0) / 2.0).powi(2)).exp() + 2.0 + 8.0 * (-((d - 30.0) / 5.0).powi(2)).exp()
            })
            .collect();
        let (inner, peak, outer) = shell(&x, 1.0).unwrap();
        assert_eq!(peak, 30);
        // Half prominence at 6: exp(−(Δ/5)²) = 0.5 → Δ = 4.163.
        assert!((inner - (30.0 - 4.163)).abs() < 0.05, "{inner}");
        assert!((outer - (30.0 + 4.163)).abs() < 0.05, "{outer}");
        assert!(shell(&x, 9.0).is_none());
    }

    #[test]
    fn smoothing_keeps_a_constant_and_its_mass() {
        let x = vec![3.0; 40];
        assert!(smooth(&x, 7.0).iter().all(|v| (v - 3.0).abs() < 1e-12));
        let mut spike = vec![0.0; 101];
        spike[50] = 1.0;
        let s = smooth(&spike, 7.0);
        assert!((s.iter().sum::<f64>() - 1.0).abs() < 1e-9);
    }

    #[test]
    fn a_sphere_chord_through_the_centre_matches_the_profile_integral() {
        let s = Sphere { centre: [100.0, 0.0, 0.0], radius: 10.0, central: 2.0 };
        // ∫_{-R}^{R} 2 (1 − q²/R²)² dq = 2 · 16R/15.
        assert!((s.chord([1.0, 0.0, 0.0], 0.0, 200.0) - 2.0 * 16.0 * 10.0 / 15.0).abs() < 1e-9);
        assert!((s.chord([1.0, 0.0, 0.0], 0.0, 100.0) - 2.0 * 8.0 * 10.0 / 15.0).abs() < 1e-9);
        assert_eq!(s.chord([0.0, 1.0, 0.0], 0.0, 200.0), 0.0);
    }
}
