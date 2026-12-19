//! PROTOTYPE, throwaway (wayfinder ticket "Throwaway sky render from Sol and from outside", #16).
//! Not production code: no tests, no error handling, platform maths, visual-only.
//!
//! Question: using the existing stellar densities plus a simple interstellar dust disc, what does a
//! ray-marched sky look like from Sol and from outside the galaxy, and what does one bake cost?
//!
//! Three variants (switch in reports/prototype-sky/index.html with ?variant=A|B|C or the arrow keys):
//!   A  starlight only, no interstellar dust
//!   B  smooth exponential dust disc (follows the warp)
//!   C  dust disc with arm lanes on the inner edge of the young ridges, plus a Local Bubble cavity
//!
//! Run: cargo run --offline --release -p gx_galaxy --example prototype_sky

use gx_galaxy::model::{SUN, densities};
use gx_galaxy::morphology::{GROUP_ARM_WIDTH, arm_excess, warp_amplitude};
use std::f64::consts::PI;
use std::fs;
use std::io::Write;
use std::time::Instant;

const OUT: &str = "reports/prototype-sky";

// Per-object luminosity relative to the thin disc (V) and B/V luminosity ratio in solar units.
const REL_LV: [f64; 4] = [1.0, 0.55, 0.30, 0.70];
const LB_OVER_LV: [f64; 4] = [1.00, 0.83, 0.90, 0.72];

// Dust disc: A_V per kpc at the Sun's radius in the midplane, scale length and height.
const AV_PER_KPC_SUN: f64 = 0.8;
const DUST_SCALE_LENGTH: f64 = 3500.0;
const DUST_SCALE_HEIGHT: f64 = 100.0;
const DUST_OUTER_CUT: f64 = 20000.0;
const AB_OVER_AV: f64 = 1.32;
const WARP_NODE: f64 = 0.0; // the prototype ignores the real node; dust uses the same sin(azimuth) shape
const BUBBLE_CENTRE: [f64; 3] = [SUN[0] - 39.0, 7.0, SUN[2] - 18.0];
const BUBBLE_RADIUS: f64 = 165.0;

#[derive(Clone, Copy, PartialEq)]
enum Variant {
    A,
    B,
    C,
}

struct Ctx {
    lv_thin: f64,
    variant: Variant,
}

impl Ctx {
    /// (j_V, j_B) in L_sun per pc^3.
    fn emission(&self, p: [f64; 3]) -> (f64, f64) {
        let d = densities(p, true);
        let mut jv = 0.0;
        let mut jb = 0.0;
        for i in 0..4 {
            let l = d[i] * self.lv_thin * REL_LV[i];
            jv += l;
            jb += l * LB_OVER_LV[i];
        }
        (jv, jb)
    }

    /// A_V per pc.
    fn dust(&self, p: [f64; 3]) -> f64 {
        if self.variant == Variant::A {
            return 0.0;
        }
        let [x, y, z] = p;
        let r = x.hypot(y);
        if r > DUST_OUTER_CUT {
            return 0.0;
        }
        let warp = warp_amplitude(r) * (y.atan2(x) - WARP_NODE).sin();
        let norm = AV_PER_KPC_SUN / 1000.0 / (-(SUN[0]) / DUST_SCALE_LENGTH).exp();
        let mut a = norm * (-r / DUST_SCALE_LENGTH).exp() * (-((z - warp).abs()) / DUST_SCALE_HEIGHT).exp();
        if self.variant == Variant::C {
            // lane 300 pc inside the young ridge: sample the ridge 300 pc further out
            let s = (r + 300.0) / r.max(1.0);
            let excess = arm_excess(x * s, y * s, GROUP_ARM_WIDTH);
            a *= (1.0 + 0.9 * excess).max(0.15);
            let b = [x - BUBBLE_CENTRE[0], y - BUBBLE_CENTRE[1], z - BUBBLE_CENTRE[2]];
            let rb = (b[0] * b[0] + b[1] * b[1] + b[2] * b[2]).sqrt();
            if rb < BUBBLE_RADIUS {
                a *= 0.05;
            } else if rb < BUBBLE_RADIUS + 40.0 {
                a *= 3.0; // the wall
            }
        }
        a
    }

    /// March a ray; returns (Sigma_V, Sigma_B) in L_sun per pc^2 and the number of samples.
    fn march(&self, origin: [f64; 3], dir: [f64; 3], from_sol: bool) -> (f64, f64, u32) {
        let mut s = if from_sol { 0.5 } else { 0.0 };
        let (mut sv, mut sb, mut tau_v) = (0.0, 0.0, 0.0);
        let mut n = 0;
        let max_s = 80000.0;
        while s < max_s {
            let p = [origin[0] + dir[0] * s, origin[1] + dir[1] * s, origin[2] + dir[2] * s];
            let r = p[0].hypot(p[1]);
            // leave once outside the galaxy and moving away
            if !from_sol && (r > 30000.0 || p[2].abs() > 15000.0) {
                let outward = p[0] * dir[0] + p[1] * dir[1] + p[2] * dir[2] > 0.0;
                if outward && s > 0.0 {
                    break;
                }
            }
            if from_sol && (r > 30000.0 || p[2].abs() > 15000.0) {
                break;
            }
            let step = if from_sol {
                (s * 0.02).clamp(0.5, 250.0).min((p[2].abs() * 0.25).max(5.0).max(s * 0.004))
            } else {
                (p[2].abs() * 0.25).clamp(5.0, 300.0)
            };
            let (jv, jb) = self.emission(p);
            let a = self.dust(p);
            let att_v = 10f64.powf(-0.4 * tau_v);
            let att_b = 10f64.powf(-0.4 * tau_v * AB_OVER_AV);
            sv += jv * att_v * step;
            sb += jb * att_b * step;
            tau_v += a * step;
            s += step;
            n += 1;
            if tau_v > 25.0 {
                break;
            }
        }
        (sv, sb, n)
    }
}

fn mu_v(sigma_v: f64) -> f64 {
    4.83 + 21.572 - 2.5 * sigma_v.max(1e-12).log10()
}

fn colour(bv: f64) -> [f64; 3] {
    let stops = [(0.2, [0.75, 0.82, 1.0]), (0.65, [1.0, 0.96, 0.88]), (1.1, [1.0, 0.80, 0.55]), (1.8, [1.0, 0.55, 0.30])];
    if bv <= stops[0].0 {
        return stops[0].1;
    }
    for w in stops.windows(2) {
        if bv <= w[1].0 {
            let t = (bv - w[0].0) / (w[1].0 - w[0].0);
            return [0, 1, 2].map(|k| w[0].1[k] + t * (w[1].1[k] - w[0].1[k]));
        }
    }
    stops[3].1
}

fn pixel(sv: f64, sb: f64) -> [u8; 3] {
    let mu = mu_v(sv);
    let v = ((25.5 - mu) / 5.0).clamp(0.0, 1.0).powf(1.8);
    let bv = if sv > 0.0 && sb > 0.0 { 0.65 - 2.5 * (sb / sv).log10() } else { 0.65 };
    let c = colour(bv);
    c.map(|k| (255.0 * (k * v).clamp(0.0, 1.0)) as u8)
}

fn crc32(data: &[u8]) -> u32 {
    let mut c = 0xffff_ffffu32;
    for &b in data {
        c ^= b as u32;
        for _ in 0..8 {
            c = if c & 1 != 0 { 0xedb8_8320 ^ (c >> 1) } else { c >> 1 };
        }
    }
    !c
}

fn write_png(path: &str, w: usize, h: usize, rgb: &[u8]) {
    let mut raw = Vec::with_capacity((w * 3 + 1) * h);
    for row in 0..h {
        raw.push(0);
        raw.extend_from_slice(&rgb[row * w * 3..(row + 1) * w * 3]);
    }
    let mut z = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
    z.write_all(&raw).unwrap();
    let idat = z.finish().unwrap();
    let mut out = vec![0x89, b'P', b'N', b'G', 0x0d, 0x0a, 0x1a, 0x0a];
    let mut chunk = |kind: &[u8], body: &[u8]| {
        out.extend_from_slice(&(body.len() as u32).to_be_bytes());
        let mut c = kind.to_vec();
        c.extend_from_slice(body);
        out.extend_from_slice(&c);
        out.extend_from_slice(&crc32(&c).to_be_bytes());
    };
    let mut ihdr = Vec::new();
    ihdr.extend_from_slice(&(w as u32).to_be_bytes());
    ihdr.extend_from_slice(&(h as u32).to_be_bytes());
    ihdr.extend_from_slice(&[8, 2, 0, 0, 0]);
    chunk(b"IHDR", &ihdr);
    chunk(b"IDAT", &idat);
    chunk(b"IEND", &[]);
    fs::write(path, out).unwrap();
}

/// Render rows in parallel; f(x, y) -> (sv, sb, samples).
fn render(w: usize, h: usize, f: &(dyn Fn(usize, usize) -> (f64, f64, u32) + Sync)) -> (Vec<(f64, f64)>, u64, f64) {
    let start = Instant::now();
    let threads = std::thread::available_parallelism().map_or(8, |n| n.get());
    let mut rows: Vec<Vec<(f64, f64, u32)>> = vec![Vec::new(); h];
    std::thread::scope(|scope| {
        let chunks: Vec<_> = rows.chunks_mut(h.div_ceil(threads)).enumerate().collect();
        for (ci, chunk) in chunks {
            let base = ci * h.div_ceil(threads);
            scope.spawn(move || {
                for (i, row) in chunk.iter_mut().enumerate() {
                    *row = (0..w).map(|x| f(x, base + i)).collect();
                }
            });
        }
    });
    let secs = start.elapsed().as_secs_f64();
    let samples = rows.iter().flatten().map(|v| v.2 as u64).sum();
    (rows.into_iter().flatten().map(|v| (v.0, v.1)).collect(), samples, secs)
}

fn main() {
    fs::create_dir_all(OUT).unwrap();
    let lv_thin = 0.056 / densities(SUN, false)[0]; // local V luminosity density 0.056 L_sun/pc^3 (Flynn+2006)
    let mut stats = Vec::new();
    for (variant, key) in [(Variant::A, "A"), (Variant::B, "B"), (Variant::C, "C")] {
        let ctx = Ctx { lv_thin, variant };
        // 1. From Sol: equirectangular, Galactic coordinates, l = 0 at the centre, l increasing to the left
        let (w, h) = (1024, 512);
        let sol = |px: usize, py: usize| {
            let l = PI - (px as f64 + 0.5) / w as f64 * 2.0 * PI; // centre column = l 0
            let b = PI / 2.0 - (py as f64 + 0.5) / h as f64 * PI;
            let dir = [-b.cos() * l.cos(), b.cos() * l.sin(), b.sin()];
            ctx.march(SUN, dir, true)
        };
        let (img, samples, secs) = render(w, h, &sol);
        let rgb: Vec<u8> = img.iter().flat_map(|&(v, b)| pixel(v, b)).collect();
        write_png(&format!("{OUT}/sol_{key}.png"), w, h, &rgb);
        // statistics against the sky-observables research targets (plane 22.0, poles 24.1 mag/arcsec^2 V)
        let mut plane = Vec::new();
        let mut gc = Vec::new();
        let mut poles = Vec::new();
        for py in 0..h {
            let b = 90.0 - (py as f64 + 0.5) / h as f64 * 180.0;
            for px in 0..w {
                let l = 180.0 - (px as f64 + 0.5) / w as f64 * 360.0;
                let mu = mu_v(img[py * w + px].0);
                if b.abs() < 2.0 {
                    plane.push(mu);
                    if l.abs() < 5.0 {
                        gc.push(mu);
                    }
                }
                if b.abs() > 80.0 {
                    poles.push(mu);
                }
            }
        }
        let median = |v: &mut Vec<f64>| {
            v.sort_by(|a, b| a.partial_cmp(b).unwrap());
            v[v.len() / 2]
        };
        let sol_stats = (median(&mut plane), median(&mut gc), median(&mut poles), samples, secs, w * h);

        // 2. From outside: perspective cameras
        let cams: [(&str, [f64; 3], [f64; 3], f64); 2] = [
            ("faceon", [0.0, 0.0, 45000.0], [0.0, 0.0, 0.0], 50.0),
            ("oblique", [-30000.0, -38000.0, 12000.0], [0.0, 0.0, 0.0], 45.0),
        ];
        let mut cam_stats = Vec::new();
        for (name, eye, target, fov) in cams {
            let (w, h) = (640, 640);
            let f = norm(sub(target, eye));
            let right = norm(cross(f, [0.0, 0.0, 1.0]));
            let right = if right.iter().all(|v| v.is_finite()) { right } else { [1.0, 0.0, 0.0] };
            let up = cross(right, f);
            let t = (fov.to_radians() / 2.0).tan();
            let cam = |px: usize, py: usize| {
                let u = ((px as f64 + 0.5) / w as f64 * 2.0 - 1.0) * t;
                let v = (1.0 - (py as f64 + 0.5) / h as f64 * 2.0) * t;
                let d = norm([0, 1, 2].map(|k| f[k] + u * right[k] + v * up[k]));
                // jump to the galaxy's bounding sphere to save samples
                let tc = -dot(eye, d);
                let closest = [0, 1, 2].map(|k| eye[k] + d[k] * tc);
                let rr = 32000.0f64;
                let c2 = dot(closest, closest);
                if c2 > rr * rr {
                    return (0.0, 0.0, 0);
                }
                let half = (rr * rr - c2).sqrt();
                let start = [0, 1, 2].map(|k| eye[k] + d[k] * (tc - half).max(0.0));
                ctx.march(start, d, false)
            };
            let (img, samples, secs) = render(w, h, &cam);
            let rgb: Vec<u8> = img.iter().flat_map(|&(v, b)| pixel(v, b)).collect();
            write_png(&format!("{OUT}/{name}_{key}.png"), w, h, &rgb);
            cam_stats.push((name, samples, secs, w * h));
        }
        stats.push((key, sol_stats, cam_stats));
    }

    // timing per sample, for budget extrapolation
    let mut json = String::from("{\n");
    for (i, (key, s, cams)) in stats.iter().enumerate() {
        json += &format!(
            "  \"{key}\": {{\"sol\": {{\"plane_mu_v\": {:.2}, \"gc_mu_v\": {:.2}, \"pole_mu_v\": {:.2}, \"samples\": {}, \"seconds\": {:.2}, \"pixels\": {}}}, ",
            s.0, s.1, s.2, s.3, s.4, s.5
        );
        let parts: Vec<String> = cams.iter().map(|c| format!("\"{}\": {{\"samples\": {}, \"seconds\": {:.2}, \"pixels\": {}}}", c.0, c.1, c.2, c.3)).collect();
        json += &parts.join(", ");
        json += if i + 1 < stats.len() { "},\n" } else { "}\n" };
    }
    json += "}\n";
    fs::write(format!("{OUT}/stats.json"), &json).unwrap();
    println!("{json}");
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn norm(a: [f64; 3]) -> [f64; 3] {
    let l = dot(a, a).sqrt();
    [a[0] / l, a[1] / l, a[2] / l]
}
