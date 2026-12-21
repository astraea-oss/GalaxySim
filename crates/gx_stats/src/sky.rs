use crate::score::{Estimate, Row};
use gx_galaxy::{extinction::Band, model::SUN};
use gx_sky::{Request, V_ZERO_RADIANCE, bake, index};
use std::time::Instant;
fn request(seed: u64, resolution: usize, observer_pc: [f64; 3]) -> Request {
    Request {
        seed,
        resolution,
        observer_pc,
        bands: vec![Band::LandoltV],
        own_system: None,
        magnitude_limit: 6.,
    }
}

pub fn budget() {
    let start = Instant::now();
    let sky = bake(&request(42, 1024, SUN));
    let seconds = start.elapsed().as_secs_f64();
    let report = serde_json::json!({
        "seed":42, "observer_pc":SUN, "resolution":1024, "faces":6,
        "threads":gx_sky::WORKERS, "limit_v":6, "seconds":seconds, "budget_seconds":60,
        "within_budget":seconds<=60., "resolved":sky.resolved.len(), "validity_pc":sky.validity_pc
    });
    println!("{report}");
    std::fs::write(
        crate::root().join("reports/sky-budget.json"),
        serde_json::to_string_pretty(&report).unwrap() + "\n",
    )
    .unwrap();
}

fn galactic(l: f64, b: f64) -> [f64; 3] {
    [-b.cos() * l.cos(), b.cos() * l.sin(), b.sin()]
}

pub fn rows() -> Vec<Row> {
    let n = 48;
    let map = bake(&request(42, n, SUN)).into_integrated_v();
    // Equal solid angle samples (uniform in longitude and sin latitude).
    let median = |l0: i32, width: i32, sin_min: f64, sin_max: f64| {
        let mut values = Vec::new();
        for l in l0..l0 + width {
            for j in 0..100 {
                let b = (sin_min + (sin_max - sin_min) * (j as f64 + 0.5) / 100.).asin();
                for lat in [-b, b] {
                    values.push(map[index(galactic((l as f64 + 0.5).to_radians(), lat), n)]);
                }
            }
        }
        values.sort_by(f32::total_cmp);
        -2.5 * (values[values.len() / 2] as f64 / V_ZERO_RADIANCE).log10()
    };
    let plane = 5f64.to_radians().sin();
    let brightest = (0..12)
        .min_by(|a, b| {
            median(a * 30 - 30, 60, 0., plane).total_cmp(&median(b * 30 - 30, 60, 0., plane))
        })
        .unwrap();
    let row = |key, label, v| Row::new(key, label, Estimate::Value(v, 0.), 1);
    vec![
        row(
            "sky_plane_v",
            "Plane V (mag/arcsec²)",
            median(0, 360, 0., plane),
        ),
        row(
            "sky_poles_v",
            "Polar V (mag/arcsec²)",
            median(0, 360, 80f64.to_radians().sin(), 1.),
        ),
        row(
            "sky_brightest_l",
            "Brightest 60° sector centre (degrees)",
            (brightest * 30) as f64,
        ),
    ]
}

pub fn postcards() {
    let folder = crate::root().join("reports/sky");
    std::fs::create_dir_all(&folder).unwrap();
    let mut gallery = String::from(
        "<!doctype html><meta charset=utf-8><title>V-band sky</title><style>body{background:#121212;color:#eee;font:16px system-ui;margin:3rem auto;max-width:900px}img{width:100%}</style><h1>V-band integrated starlight</h1><p>Sol views centre on the Galactic centre with longitude increasing to the left. All use the same log stretch. Exterior views look at the centre from 30 kpc.</p>",
    );
    enum View {
        Sol,
        Exterior([f64; 3]),
    }
    for (name, seed, view) in (42..62)
        .map(|seed| (format!("Sol-{seed}"), seed, View::Sol))
        .chain([
            ("Face-on".into(), 42, View::Exterior([0., 0., 30000.])),
            ("Oblique".into(), 42, View::Exterior([24000., 0., 18000.])),
        ])
    {
        let (o, n, w, h) = match view {
            View::Sol => (SUN, 128, 512, 256),
            View::Exterior(o) => (o, 256, 320, 320),
        };
        let sky = bake(&request(seed, n, o));
        let (map, stars) = match view {
            View::Sol => (sky.diffuse_v_w_m2_sr, sky.resolved),
            View::Exterior(_) => (sky.into_integrated_v(), Vec::new()),
        };
        let mut pixels = Vec::new();
        for y in 0..h {
            for x in 0..w {
                let u = 2. * (x as f64 + 0.5) / w as f64 - 1.;
                let v = 1. - 2. * (y as f64 + 0.5) / h as f64;
                let d = if matches!(view, View::Sol) {
                    galactic(-u * std::f64::consts::PI, v * std::f64::consts::FRAC_PI_2)
                } else {
                    let (a, b) = (o[0] / 30000., o[2] / 30000.);
                    [-a - 0.7 * v * b, 0.7 * u, -b + 0.7 * v * a]
                };
                let radiance = map[index(d, n)];
                pixels.push(radiance);
            }
        }
        // Project points directly so the equirectangular projection does not
        // smear a cube texel across many columns at the poles.
        for star in stars {
            let [dx, dy, dz] = star.direction;
            let l = dy.atan2(-dx);
            let b = dz.asin();
            let x = (((0.5 - l / std::f64::consts::TAU) * w as f64) as u32) % w;
            let y = (((0.5 - b / std::f64::consts::PI) * h as f64) as u32).min(h - 1);
            let area = std::f64::consts::TAU * std::f64::consts::PI * b.cos() / (w * h) as f64;
            pixels[(y * w + x) as usize] += (star.flux_v_w_m2 / area) as f32;
        }
        let pixels: Vec<_> = pixels
            .into_iter()
            .map(|v| (42. * (v / 1e-8).ln_1p()).min(255.) as u8)
            .collect();
        let file = std::fs::File::create(folder.join(format!("{name}.png"))).unwrap();
        let encoder = png::Encoder::new(file, w, h);
        encoder
            .write_header()
            .unwrap()
            .write_image_data(&pixels)
            .unwrap();
        gallery.push_str(&format!(
            "<h2>{name}</h2><img src='{name}.png' alt='{name} V band'>"
        ));
        eprintln!("Wrote {name}");
    }
    std::fs::write(folder.join("index.html"), gallery).unwrap();
}

#[test]
fn sol_brightness_matches_and_longitude_counts_toward_the_verdict() {
    let targets =
        serde_json::from_str(include_str!("../../../data/published_targets.json")).unwrap();
    let (results, pass) = crate::score::compare(&rows(), &serde_json::json!({"rows":[]}), &targets);
    for key in ["sky_plane_v", "sky_poles_v", "sky_brightest_l"] {
        let measurement = results.iter().find(|row| row["key"] == key).unwrap();
        assert!(measurement["citation"].is_string());
        assert!(measurement["rust"].is_number());
        assert!(measurement.get("pending").is_none());
        if key == "sky_brightest_l" {
            assert_eq!(pass, measurement["rust"].as_f64() == Some(300.));
        } else {
            assert_eq!(measurement["inside"], true);
        }
    }
}
