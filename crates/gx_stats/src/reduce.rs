//! `gx_stats reduce-clouds`: the hand-run catalogue reduction (ADR 0002, ADR 0003). It downloads
//! the 3D dust maps into the git-ignored `downloads/` folder, segments them into clouds
//! ([`crate::segment`]) and writes the small committed table `data/catalogued_clouds.json`. It
//! never runs in CI; `data/README.md` says how to reproduce the table.

use crate::fits;
use crate::segment::{Cloud, Grid, Thresholds};
use gx_core::healpix;
use gx_galaxy::medium::{Medium, cloud_hydrogen_per_reddening};
use gx_galaxy::model::SUN;
use serde_json::{Value, json};
use std::path::{Path, PathBuf};
use std::process::Command;

/// One downloadable source file.
pub(crate) struct Source {
    dir: &'static str,
    pub(crate) file: &'static str,
    url: &'static str,
    bytes: u64,
    pub(crate) md5: &'static str,
}

pub(crate) const EDENHOFER: Source = Source {
    dir: "edenhofer2024",
    file: "mean_and_std_healpix.fits",
    url: "https://zenodo.org/api/records/10658339/files/mean_and_std_healpix.fits/content",
    bytes: 3_252_715_200,
    md5: "10c823a5fcf81b47b6e15530bcdf54dc",
};

/// The galaxy seed whose smooth medium is subtracted. The smooth atomic layers do not depend on the
/// seed except through the mid-plane ripples, which are confined to the inner and outer disc.
pub(crate) const SMOOTH_SEED: u64 = 42;

/// A_V per unit of Zhang, Green & Rix 2023's E (Edenhofer et al. 2024's display conversion).
pub(crate) const EDENHOFER_AV_PER_E: f64 = 2.8;
pub(crate) const RV: f64 = 3.1;

/// Edenhofer 2024 segmentation thresholds.
pub const EDENHOFER_THRESHOLDS: Thresholds = Thresholds {
    boundary_density_cm3: 5.0,
    level_factor: 2.0,
    max_levels: 8,
    // Measured Σ of segmented clouds in the smoothed map is 1–10 M☉ pc⁻² (Orion A's complex ≈ 8).
    sigma_min_solar_pc2: 2.0,
    // Four HEALPix N_side 256 pixels (≈ 4 beams of the map's 14′ resolution): 0.21 deg².
    omega_min_sr: 4.0 * 4.0 * std::f64::consts::PI / 786_432.0,
    // The atomic column saturates at Σ_HI ≈ 9 M☉ pc⁻² with helium (Bigiel et al. 2008), 6.6 hydrogen
    // only: 8.2×10²⁰ cm⁻², A_V ≈ 0.5 at the model's N_H/E(B−V). At A_V = 1 the map's smoothed
    // columns leave Taurus 11% molecular, against more than half from CO.
    molecular_av: 0.5,
    rv: RV,
};

pub(crate) fn download(root: &Path, source: &Source) -> PathBuf {
    let dir = root.join("downloads").join(source.dir);
    std::fs::create_dir_all(&dir).expect("create downloads folder");
    let path = dir.join(source.file);
    let have = std::fs::metadata(&path).map(|m| m.len()).unwrap_or(0);
    if have != source.bytes {
        eprintln!("downloading {} ({:.2} GB) to {}", source.url, source.bytes as f64 / 1e9, path.display());
        let status = Command::new("curl")
            .args(["--fail", "--location", "--continue-at", "-", "--output"])
            .arg(&path)
            .arg(source.url)
            .status()
            .expect("run curl (the reduction downloads with curl)");
        assert!(status.success(), "download of {} failed", source.url);
    }
    let have = std::fs::metadata(&path).map(|m| m.len()).unwrap_or(0);
    assert_eq!(have, source.bytes, "{} has the wrong size; delete it and run again", path.display());
    path
}

/// Heliocentric Galactic Cartesian (x toward l = 0) to the model's galactocentric frame.
fn galactocentric(h: [f64; 3]) -> [f64; 3] {
    [SUN[0] - h[0], SUN[1] + h[1], SUN[2] + h[2]]
}

fn hydrogen_per_reddening_helio(h: [f64; 3]) -> f64 {
    let g = galactocentric(h);
    cloud_hydrogen_per_reddening(g[0], g[1])
}

/// Load Edenhofer 2024 and subtract the smooth medium.
fn edenhofer_grid(path: &Path, medium: &Medium) -> Grid {
    let hdus = fits::hdus(path);
    let mean = fits::find(&hdus, "MEAN");
    let nside: u32 = mean.int("NSIDE") as u32;
    assert_eq!(mean.get("ORDERING"), Some("NEST"));
    let npix = mean.int("NAXIS1") as usize;
    let shells = mean.int("NAXIS2") as usize;
    assert_eq!(npix as u64, healpix::pixel_count(nside));
    let edges: Vec<f64> = fits::read_f32(path, fits::find(&hdus, "RADIAL PIXEL BOUNDARIES"), 0, shells + 1).into_iter().map(f64::from).collect();
    eprintln!("Edenhofer 2024: N_side {nside}, {shells} shells from {:.1} to {:.1} pc", edges[0], edges[shells]);
    let e_to_reddening = EDENHOFER_AV_PER_E / RV;
    let mut raw = fits::read_f32(path, mean, 0, npix * shells);
    for v in raw.iter_mut() {
        *v = (*v as f64 * e_to_reddening) as f32;
    }
    let excess = subtract_smooth(nside, &edges, &raw, medium);
    Grid::new(nside, edges, raw, excess, Box::new(hydrogen_per_reddening_helio))
}

/// Hydrogen density (cm⁻³) of the dust in excess of the smooth medium, voxel by voxel.
pub(crate) fn subtract_smooth(nside: u32, edges: &[f64], raw: &[f32], medium: &Medium) -> Vec<f32> {
    let npix = healpix::pixel_count(nside) as usize;
    let dirs: Vec<[f64; 3]> = (0..npix).map(|p| healpix::pix2vec_nest(nside, p as u64)).collect();
    let mut excess = vec![0.0f32; raw.len()];
    let threads = std::thread::available_parallelism().map_or(4, |n| n.get()).min(12);
    let chunk = npix.div_ceil(threads);
    std::thread::scope(|scope| {
        for (shell, (out, raw)) in excess.chunks_mut(npix).zip(raw.chunks(npix)).enumerate() {
            let r = 0.5 * (edges[shell] + edges[shell + 1]);
            let dirs = &dirs;
            let handles: Vec<_> = out
                .chunks_mut(chunk)
                .zip(raw.chunks(chunk))
                .enumerate()
                .map(|(k, (out, raw))| {
                    scope.spawn(move || {
                        for (j, (o, &e)) in out.iter_mut().zip(raw).enumerate() {
                            let h = dirs[k * chunk + j].map(|c| c * r);
                            let g = galactocentric(h);
                            let smooth = medium.smooth_reddening_per_pc(g);
                            *o = ((e as f64 - smooth) * cloud_hydrogen_per_reddening(g[0], g[1]) / gx_core::units::PC_CM) as f32;
                        }
                    })
                })
                .collect();
            for h in handles {
                h.join().unwrap();
            }
        }
    });
    excess
}

pub(crate) fn round(x: f64, digits: i32) -> f64 {
    let s = 10f64.powi(digits);
    (x * s).round() / s
}

/// Mass to three significant figures.
pub(crate) fn round_sig(x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    let digits = 2 - x.log10().floor() as i32;
    round(x, digits)
}

fn cloud_row(catalogue: usize, c: &Cloud) -> Value {
    json!([
        catalogue,
        round(c.centroid[0], 1),
        round(c.centroid[1], 1),
        round(c.centroid[2], 1),
        round_sig(c.mass),
        round(c.radius(), 2),
        round_sig(c.molecular_mass),
        round(c.molecular_radius(), 2),
    ])
}

fn thresholds_json(t: &Thresholds) -> Value {
    json!({
        "boundary_density_cm3": t.boundary_density_cm3,
        "level_factor": t.level_factor,
        "max_levels": t.max_levels,
        "sigma_min_solar_pc2": t.sigma_min_solar_pc2,
        "omega_min_sr": t.omega_min_sr,
        "omega_min_deg2": round(t.omega_min_sr * (180.0 / std::f64::consts::PI).powi(2), 4),
        "molecular_av": t.molecular_av,
    })
}

/// Print how the excess density is distributed (to choose thresholds by hand).
fn explore(grid: &Grid) {
    let mut counts = [0usize; 12];
    let mut mass = [0.0f64; 12];
    for (v, &n) in grid.excess.iter().enumerate() {
        if n <= 0.0 {
            continue;
        }
        let k = ((n as f64).log2().floor() as i64 + 4).clamp(0, 11) as usize;
        counts[k] += 1;
        mass[k] += n as f64 * grid.mass_per_density[v / grid.npix];
    }
    for k in 0..12 {
        eprintln!("excess n_H in [{:>7.3}, {:>7.3}): {:>10} voxels, {:>10.3e} M☉", 2f64.powi(k as i32 - 4), 2f64.powi(k as i32 - 3), counts[k], mass[k]);
    }
}

pub fn run(root: &Path, args: &[String]) {
    let medium = Medium::new(SMOOTH_SEED);
    let path = download(root, &EDENHOFER);
    let mut grid = edenhofer_grid(&path, &medium);
    if args.iter().any(|a| a == "--explore") {
        explore(&grid);
    }
    let mut t = EDENHOFER_THRESHOLDS;
    // Exploration only: the committed table uses the thresholds above.
    let flag = |name: &str| args.iter().position(|a| a == name).and_then(|i| args.get(i + 1)).and_then(|v| v.parse::<f64>().ok());
    if let Some(v) = flag("--boundary") {
        t.boundary_density_cm3 = v;
    }
    if let Some(v) = flag("--molecular-av") {
        t.molecular_av = v;
    }
    if let Some(v) = flag("--sigma-min") {
        t.sigma_min_solar_pc2 = v;
    }
    let (d_lo, d_hi) = (grid.edges[0], grid.edges[grid.shells()]);
    let mut clouds: Vec<Cloud> = grid.segment(&t).into_iter().filter(|c| c.distance >= d_lo && c.distance <= d_hi).collect();
    clouds.sort_by(|a, b| a.distance.total_cmp(&b.distance));
    let total: f64 = clouds.iter().map(|c| c.mass).sum();
    let molecular: f64 = clouds.iter().map(|c| c.molecular_mass).sum();
    eprintln!("Edenhofer 2024: {} clouds, {:.3e} M☉, {:.3e} M☉ molecular", clouds.len(), total, molecular);

    let rows: Vec<Value> = clouds.iter().map(|c| cloud_row(0, c)).collect();
    let table = json!({
        "description": "Catalogued clouds near Sol (ADR 0002): our own segmentation of 3D dust maps, written by `gx_stats reduce-clouds` (see data/README.md). Positions are heliocentric Galactic Cartesian (pc; x toward l = 0, y toward l = 90°, z toward the north Galactic pole). Masses are hydrogen only (M☉) of the dust in excess of the model's smooth atomic layers; radii are projected, d·sqrt(Ω/π). Molecular gas is the part behind more than molecular_av of extinction; the rest is the cloud's atomic envelope.",
        "conversion": {
            "av_per_zgr23_e": EDENHOFER_AV_PER_E,
            "rv": RV,
            "hydrogen_per_reddening_solar_cm2_mag": cloud_hydrogen_per_reddening(SUN[0], SUN[1]),
            "smooth_medium_subtracted": "Medium::smooth_reddening_per_pc, galaxy seed 42",
        },
        "catalogues": [
            {
                "name": "Edenhofer et al. 2024",
                "citation": "Edenhofer, G. et al. 2024, A&A 685, A82, \"A parsec-scale Galactic 3D dust map out to 1.25 kpc from the Sun\"",
                "doi": "10.5281/zenodo.10658339",
                "file": EDENHOFER.file,
                "md5": EDENHOFER.md5,
                "licence": "CC BY 4.0",
                "thresholds": thresholds_json(&t),
                "footprint": {"sky": "all", "distance_min_pc": round(d_lo, 2), "distance_max_pc": round(d_hi, 2)},
            },
        ],
        "columns": ["catalogue", "x_pc", "y_pc", "z_pc", "mass_solar", "radius_pc", "molecular_mass_solar", "molecular_radius_pc"],
        "clouds": rows,
    });
    let out = root.join("data/catalogued_clouds.json");
    let mut text = String::from("{\n");
    let object = table.as_object().unwrap();
    for (i, (key, value)) in object.iter().enumerate() {
        let body = if key == "clouds" {
            let lines: Vec<String> = value.as_array().unwrap().iter().map(|r| format!("    {r}")).collect();
            format!("[\n{}\n  ]", lines.join(",\n"))
        } else {
            serde_json::to_string_pretty(value).unwrap().replace('\n', "\n  ")
        };
        text += &format!("  {}: {}{}\n", Value::String(key.clone()), body, if i + 1 < object.len() { "," } else { "" });
    }
    text += "}\n";
    std::fs::write(&out, text).expect("write data/catalogued_clouds.json");
    eprintln!("wrote {}", out.display());
}
