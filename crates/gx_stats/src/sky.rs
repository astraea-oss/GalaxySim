use crate::score::{Estimate, Row};
use gx_galaxy::{extinction::Band, model::SUN};
use gx_sky::{Request, bake, index, solid_angle, zero_radiance};
use std::time::Instant;
fn request(seed: u64, resolution: usize, observer_pc: [f64; 3]) -> Request {
    Request {
        seed,
        resolution,
        observer_pc,
        bands: vec![Band::LandoltV.into()],
        own_system: None,
        magnitude_limit: 6.,
    }
}

/// Time a 6×1024² V bake from Sol: the starlight grid, built once per galaxy and shared by every
/// later bake of it, and the bake itself.
pub fn budget() {
    let start = Instant::now();
    gx_sky::Starlight::of(42);
    let grid_seconds = start.elapsed().as_secs_f64();
    let start = Instant::now();
    let sky = bake(&request(42, 1024, SUN));
    let bake_seconds = start.elapsed().as_secs_f64();
    let seconds = grid_seconds + bake_seconds;
    let report = serde_json::json!({
        "seed":42, "observer_pc":SUN, "resolution":1024, "faces":6,
        "threads":gx_sky::WORKERS, "limit_v":6, "seconds":seconds, "starlight_grid_seconds":grid_seconds,
        "bake_seconds":bake_seconds, "budget_seconds":60,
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

/// Integrated starlight in B and V from Sol (stars resolved by the bake added back, the dust-
/// scattered light taken out, as in the Gaia and Hipparcos star map), sampled in Galactic
/// coordinates on equal solid angle (uniform in longitude and sin latitude), and the scattered
/// light in V.
struct SolSky {
    n: usize,
    b: Vec<f32>,
    v: Vec<f32>,
    scattered_v: Vec<f32>,
}

/// Leinert et al. 1998 Table 2 via Nawar et al. 2010: S10(V) = 10^(−0.4(μ_V − 27.78)).
fn s10(mu_v: f64) -> f64 {
    10f64.powf(-0.4 * (mu_v - 27.78))
}

impl SolSky {
    fn new() -> Self {
        // About Gaia's HEALPix level-5 pixels (1.8°) at the face centre.
        let n = 64;
        let mut r = request(42, n, SUN);
        r.bands = vec![Band::LandoltB.into(), Band::LandoltV.into()];
        let sky = bake(&r);
        let scattered = sky.scattered_w_m2_sr.clone();
        let mut cubes = sky.into_integrated().into_iter().zip(&scattered).map(|(c, s)| c.iter().zip(s).map(|(a, b)| a - b).collect::<Vec<f32>>());
        let (b, v) = (cubes.next().unwrap(), cubes.next().unwrap());
        Self { n, b, v, scattered_v: scattered[1].clone() }
    }
    /// Texels sampled in longitude [l0, l1) and latitude [b0, b1] (degrees), each with its
    /// V surface brightness (mag/arcsec²) and B − V.
    fn region(&self, l0: f64, l1: f64, b0: f64, b1: f64) -> Vec<(f64, f64)> {
        let (zero_b, zero_v) = (zero_radiance(Band::LandoltB).unwrap(), zero_radiance(Band::LandoltV).unwrap());
        let (s0, s1) = (b0.to_radians().sin(), b1.to_radians().sin());
        let steps = ((l1 - l0) * 2.).round() as usize;
        let mut out = Vec::new();
        for i in 0..steps {
            let l = (l0 + (i as f64 + 0.5) * 0.5).to_radians();
            for j in 0..40 {
                let b = (s0 + (s1 - s0) * (j as f64 + 0.5) / 40.).asin();
                let t = index(galactic(l, b), self.n);
                let (fb, fv) = (self.b[t] as f64 / zero_b, self.v[t] as f64 / zero_v);
                out.push((-2.5 * fv.log10(), -2.5 * (fb / fv).log10()));
            }
        }
        out
    }
    /// Both hemispheres of |b| in [b0, b1].
    fn band(&self, l0: f64, l1: f64, b0: f64, b1: f64) -> Vec<(f64, f64)> {
        let mut out = self.region(l0, l1, b0, b1);
        out.extend(self.region(l0, l1, -b1, -b0));
        out
    }
    fn flux(&self, cube: &[f32]) -> f64 {
        cube.iter().enumerate().map(|(i, &r)| r as f64 * solid_angle(i, self.n)).sum()
    }
    /// Integrated V of the whole sky.
    fn total_v(&self) -> f64 {
        -2.5 * (self.flux(&self.v) / gx_sky::zero_flux_w_m2(Band::LandoltV).unwrap()).log10()
    }
}

fn median(mut values: Vec<f64>) -> f64 {
    values.sort_by(f64::total_cmp);
    values[values.len() / 2]
}
fn mu(samples: &[(f64, f64)]) -> f64 {
    median(samples.iter().map(|s| s.0).collect())
}
fn colour(samples: &[(f64, f64)]) -> f64 {
    median(samples.iter().map(|s| s.1).collect())
}
/// Surface brightness of the mean flux.
fn mean_mu(samples: &[(f64, f64)]) -> f64 {
    let flux = samples.iter().map(|s| 10f64.powf(-0.4 * s.0)).sum::<f64>() / samples.len() as f64;
    -2.5 * flux.log10()
}

/// The |b| bins of the Gaia DR3 + Hipparcos latitude profile (#7 §3.1).
pub const LATITUDE_BINS: [(u32, u32); 12] =
    [(0, 2), (2, 5), (5, 10), (10, 15), (15, 20), (20, 30), (30, 40), (40, 50), (50, 60), (60, 70), (70, 80), (80, 90)];

pub fn rows() -> Vec<Row> {
    let sky = SolSky::new();
    let row = |key: String, label: String, v: f64| Row::new(&key, &label, Estimate::Value(v, 0.), 1);
    let mut rows = Vec::new();
    let plane = sky.band(0., 360., 0., 5.);
    let poles = sky.band(0., 360., 80., 90.);
    rows.push(row("sky_plane_v".into(), "Median integrated V, |b| < 5° (mag/arcsec²)".into(), mu(&plane)));
    rows.push(row("sky_poles_v".into(), "Median integrated V, |b| > 80° (mag/arcsec²)".into(), mu(&poles)));
    rows.push(row(
        "sky_plane_pole_ratio".into(),
        "Plane/pole median V flux ratio".into(),
        10f64.powf(0.4 * (mu(&poles) - mu(&plane))),
    ));
    // Mean-flux I·sin|b| in each bin from 15° up, averaged over the bins (Melchior et al. 2007).
    let cosecant: Vec<f64> = LATITUDE_BINS[4..]
        .iter()
        .map(|&(lo, hi)| s10(mean_mu(&sky.band(0., 360., lo as f64, hi as f64))) * ((lo + hi) as f64 / 2.).to_radians().sin())
        .collect();
    rows.push(row(
        "sky_cosecant_s10".into(),
        "Cosecant law I·sin|b| at |b| > 15° (S10(V))".into(),
        cosecant.iter().sum::<f64>() / cosecant.len() as f64,
    )
    // A mean flux, led by bright nearby stars: the Local Bubble (#49) cleared their foreground dust
    // (polar E(B−V) 0.049 → 0.026 mag, still twice SFD's), which took it from 47.2 to 50.3 (49.6
    // now). Every median latitude bin stays inside its range, but all of them from 15° up are 0.10–0.27
    // mag brighter than Gaia's, which the excess dust had hidden.
    .pending("excess high-latitude starlight (follow-up to #49): at the top of its range with the Local Bubble's dust cleared, and median bins above 15° are 0.10–0.27 mag brighter than Gaia's"));
    for (lo, hi) in LATITUDE_BINS {
        rows.push(row(
            format!("sky_latitude_{lo:02}_{hi:02}"),
            format!("Median integrated V, |b| {lo}–{hi}° (mag/arcsec²)"),
            mu(&sky.band(0., 360., lo as f64, hi as f64)),
        ));
    }
    for l in (0..360).step_by(30) {
        let sector = row(
            format!("sky_longitude_{l:03}"),
            format!("Median integrated V, l {l}–{}°, |b| < 5° (mag/arcsec²)", l + 30),
            mu(&sky.band(l as f64, l as f64 + 30., 0., 5.)),
        );
        // Ten draws of the clouds with the same stars give 21.58 ± 0.07 (21.48–21.69). Giants' radii
        // before #47's follow-ups, which covered 33% of this sector rather than 21%, dimmed it by only
        // 0.05 ± 0.01 mag, so the miss is older; heights and the clumps' share do not matter.
        rows.push(if l == 30 {
            sector.pending("the plane's dust toward l 30–60° (follow-up): 0.6 mag brighter than Gaia's on average over ten draws of the clouds, whichever cloud size law is used")
        } else {
            sector
        });
    }
    // 60° windows every 30°, labelled by their centre.
    let window = |c: i32| mu(&sky.band((c - 30) as f64, (c + 30) as f64, 0., 5.));
    let centres = || (0..12).map(|k| k * 30);
    let brightest = centres().min_by(|a, b| window(*a).total_cmp(&window(*b))).unwrap();
    let faintest = centres().max_by(|a, b| window(*a).total_cmp(&window(*b))).unwrap();
    rows.push(row("sky_brightest_l".into(), "Centre of brightest 60° plane sector (deg)".into(), brightest as f64));
    rows.push(row("sky_faintest_l".into(), "Centre of faintest 60° plane sector (deg)".into(), faintest as f64));
    rows.push(row("sky_polar_bv".into(), "Median integrated B − V, |b| > 60°".into(), colour(&sky.band(0., 360., 60., 90.))));
    rows.push(row("sky_plane_bv".into(), "Median integrated B − V, |b| < 5°".into(), colour(&plane)));
    let inner = sky.band(-30., 30., 0., 5.);
    let anticentre = sky.band(150., 210., 0., 5.);
    rows.push(row(
        "sky_inner_anticentre_bv".into(),
        "Plane B − V, l 330–30° minus 150–210°".into(),
        colour(&inner) - colour(&anticentre),
    ));
    let south = sky.region(0., 360., -10., -2.);
    let north = sky.region(0., 360., 2., 10.);
    rows.push(row("sky_south_minus_north".into(), "South minus north median V, |b| 2–10° (mag)".into(), mu(&south) - mu(&north)));
    rows.push(row(
        "sky_aquila_rift".into(),
        "Aquila Rift: l 20–40°, b 0 to +5° minus b −6 to −1° (mag)".into(),
        mu(&sky.region(20., 40., 0., 5.)) - mu(&sky.region(20., 40., -6., -1.)),
    ));
    rows.push(row(
        "sky_ophiuchus_split".into(),
        "Ophiuchus: l 0–10°, b +2 to +8° minus l 350–10°, b −8 to −2° (mag)".into(),
        mu(&sky.region(0., 10., 2., 8.)) - mu(&sky.region(-10., 10., -8., -2.)),
    ));
    let flanks = [sky.region(290., 297., -3., 3.), sky.region(308., 315., -3., 3.)].concat();
    rows.push(row(
        "sky_coalsack".into(),
        "Coalsack: l 300–305°, |b| < 3° minus the flanks (mag)".into(),
        mu(&sky.region(300., 305., -3., 3.)) - mu(&flanks),
    )
    // Gaia's map: 21.60 inside, 20.90 (Carina) and 21.38 (Centaurus) beside it; the model 22.26, 21.63, 21.37.
    // The clouds behind it fall by chance: ten draws give 0.31 ± 0.25 (−0.09 to 0.79), and neither the
    // clouds' radii, heights nor clump share (#47 follow-ups) shifts that mean by more than 0.03 ± 0.04.
    .pending("where this galaxy's seeded clouds fall behind the catalogued Coalsack: 0.79 mag deep against 0.46, but 0.31 ± 0.25 over ten draws. Median A_V there is only 0.4 to 500 pc but 3.2 to 4 kpc (2.7–2.9 beside it)"));
    rows.push(row("sky_integrated_v".into(), "Integrated V of all starlight (mag)".into(), sky.total_v()));
    rows.push(row("sky_dgl_share".into(), "Diffuse galactic light / starlight".into(), sky.flux(&sky.scattered_v) / sky.flux(&sky.v)));
    rows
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
            View::Sol => (sky.diffuse_w_m2_sr.into_iter().next().unwrap(), sky.resolved),
            View::Exterior(_) => (sky.into_integrated().into_iter().next().unwrap(), Vec::new()),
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
            pixels[(y * w + x) as usize] += (star.flux_w_m2[0] / area) as f32;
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
fn every_sky_row_is_judged_and_the_brightness_profile_matches_gaia() {
    let targets = serde_json::from_str(include_str!("../../../data/published_targets.json")).unwrap();
    let measured = rows();
    let (results, _) = crate::score::compare(&measured, &serde_json::json!({"rows":[]}), &targets);
    assert_eq!(results.len(), measured.len(), "every row has a published target");
    let inside = |key: &str| results.iter().find(|row| row["key"] == key).unwrap()["inside"] == true;
    let mut profile: Vec<String> = LATITUDE_BINS.iter().map(|(lo, hi)| format!("sky_latitude_{lo:02}_{hi:02}")).collect();
    // sky_cosecant_s10 is pending on a follow-up to #49 (see `rows`), so it is reported, not asserted.
    profile.extend(["sky_plane_v", "sky_poles_v", "sky_plane_pole_ratio", "sky_integrated_v", "sky_dgl_share"].map(String::from));
    for key in profile {
        assert!(inside(&key), "{key}");
    }
    for row in &results {
        assert!(row["citation"].is_string() && row["rust"].is_number());
    }
}
