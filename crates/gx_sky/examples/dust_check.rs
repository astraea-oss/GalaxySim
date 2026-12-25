//! `dust_check cube SEED sol|face-on|oblique N FILE [ha|far]`: the integrated sky cube as raw f32.
//! `dust_check extinction SEED sol|face-on|oblique N FILE`: A_V to 70 kpc, as raw f32.
//! `dust_check column SEED sol|face-on|oblique N FILE`: the same from `Medium::column` at texel centres.
//! `dust_check error SEED sol|face-on|oblique N`: the bake's A_V against `Medium::column`.
use gx_core::rng::Rng;
use gx_galaxy::{extinction::Band, medium::Medium, model::SUN};
use gx_sky::{InfraredBand, LineBand, Request, bake, direction, extinction_cube, index};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

type Vec3 = [f64; 3];

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (seed, n) = (a[1].parse().unwrap(), a[3].parse().unwrap());
    let o = match a[2].as_str() {
        "sol" => SUN,
        "face-on" => [0., 0., 30000.],
        "oblique" => [24000., 0., 18000.],
        other => panic!("{other}"),
    };
    if a[0] == "cube" {
        let band = match a.get(5).map(String::as_str) {
            Some("ha") => LineBand::HAlpha.into(),
            Some("far") => InfraredBand::Far100.into(),
            _ => Band::LandoltV.into(),
        };
        gx_sky::Starlight::of(seed);
        let t = Instant::now();
        let sky = bake(&Request { seed, observer_pc: o, own_system: None, bands: vec![band], resolution: n, magnitude_limit: 6. });
        eprintln!("bake {:.2} s", t.elapsed().as_secs_f64());
        let map = if a[2] == "sol" { sky.diffuse_w_m2_sr.into_iter().next().unwrap() } else { sky.into_integrated().remove(0) };
        std::fs::write(&a[4], map.iter().flat_map(|v| v.to_le_bytes()).collect::<Vec<u8>>()).unwrap();
    } else if a[0] == "extinction" {
        std::fs::write(&a[4], extinction_cube(seed, o, n, &[70000.])[0].iter().flat_map(|v| v.to_le_bytes()).collect::<Vec<u8>>()).unwrap();
    } else if a[0] == "column" {
        let m = Medium::shared(seed);
        let mut map = vec![0f32; 6 * n * n];
        std::thread::scope(|s| {
            for (c, chunk) in map.chunks_mut((6 * n * n).div_ceil(16)).enumerate() {
                let first = c * (6 * n * n).div_ceil(16);
                let m = &m;
                s.spawn(move || {
                    for (k, v) in chunk.iter_mut().enumerate() {
                        let d = direction(first + k, n);
                        *v = m.column(o, std::array::from_fn(|q| o[q] + 70000. * d[q])).extinction(Band::LandoltV) as f32;
                    }
                });
            }
        });
        std::fs::write(&a[4], map.iter().flat_map(|v| v.to_le_bytes()).collect::<Vec<u8>>()).unwrap();
    } else {
        errors(seed, o, n, a[2] == "sol");
    }
}

fn errors(seed: u64, o: Vec3, n: usize, sol: bool) {
    let m = Medium::shared(seed);
    let distances = if sol { vec![3000., 60000.] } else { vec![70000.] };
    let t = Instant::now();
    let cubes = extinction_cube(seed, o, n, &distances);
    eprintln!("extinction cube {:.2} s", t.elapsed().as_secs_f64());
    let mut rng = Rng::keyed(7, b"dust check", &[0]);
    let mut even = |z: f64| {
        let (z, phi) = (z * (2. * rng.random() - 1.), std::f64::consts::TAU * rng.random());
        let c = (1. - z * z).sqrt();
        [c * phi.cos(), c * phi.sin(), z]
    };
    let mut sets: Vec<(&str, Vec<Vec3>)> = Vec::new();
    let toward = |c: Vec3| {
        let d: Vec3 = std::array::from_fn(|k| c[k] - o[k]);
        let l = d.iter().map(|x| x * x).sum::<f64>().sqrt();
        (l, d.map(|x| x / l))
    };
    if sol {
        sets.push(("whole sky", (0..300).map(|_| even(1.)).collect()));
        sets.push(("|b| < 3°", (0..300).map(|_| even(0.0523)).collect()));
        let clouds: Vec<Vec3> = m.molecular_clouds().filter(|c| c.radius_pc > 0. && toward(c.centre_pc).0 < 3000.).map(|c| toward(c.centre_pc).1).collect();
        sets.push(("cloud centres within 3 kpc", clouds.iter().step_by(clouds.len() / 300 + 1).copied().collect()));
        let globules: Vec<Vec3> = m.globules().filter(|g| g.tail_pc.is_none() && toward(g.centre_pc).0 < 1500.).map(|g| toward(g.centre_pc).1).collect();
        sets.push(("globules within 1.5 kpc", globules.iter().step_by(globules.len() / 200 + 1).copied().collect()));
    } else {
        let on_disc = |r: f64, rng: &mut dyn FnMut(f64) -> Vec3| {
            let d = rng(1.);
            let (x, y) = (r * d[0], r * d[1]);
            toward([x, y, 0.]).1
        };
        sets.push(("disc within 12 kpc", (0..300).map(|_| on_disc(12000., &mut even)).collect()));
    }
    for (name, dirs) in sets {
        let next = AtomicUsize::new(0);
        let found = std::sync::Mutex::new(Vec::new());
        std::thread::scope(|s| {
            for _ in 0..8 {
                s.spawn(|| {
                    loop {
                        let k = next.fetch_add(1, Ordering::Relaxed);
                        let Some(&d) = dirs.get(k) else { return };
                        let i = index(d, n);
                        // The mean over the texel, from 4 × 4 lines through it.
                        let (face, row, col) = (i / n / n, i / n % n, i % n);
                        for (c, &distance) in distances.iter().enumerate() {
                            let (mut mean, mut light) = (0., 0.);
                            for q in 0..16 {
                                let j = (face * 4 * n + 4 * row + q / 4) * 4 * n + 4 * col + q % 4;
                                let d = direction(j, 4 * n);
                                let av = m.column(o, std::array::from_fn(|k| o[k] + distance * d[k])).extinction(Band::LandoltV);
                                mean += av / 16.;
                                light += 10f64.powf(-0.4 * av) / 16.;
                            }
                            found.lock().unwrap().push((c, mean, f64::from(cubes[c][i]), light));
                        }
                    }
                });
            }
        });
        let found = found.into_inner().unwrap();
        for (c, distance) in distances.iter().enumerate() {
            let rows: Vec<_> = found.iter().filter(|f| f.0 == c).collect();
            let mut relative: Vec<f64> = rows.iter().map(|f| (f.2 / f.1 - 1.).abs()).collect();
            let mut absolute: Vec<f64> = rows.iter().map(|f| (f.2 - f.1).abs()).collect();
            let mut dim: Vec<f64> = rows.iter().map(|f| (10f64.powf(-0.4 * f.2) - f.3).abs()).collect();
            for v in [&mut relative, &mut absolute, &mut dim] {
                v.sort_by(f64::total_cmp);
            }
            let at = |v: &[f64], q: f64| v[(q * (v.len() - 1) as f64) as usize];
            let (mean, baked) = rows.iter().fold((0., 0.), |s, f| (s.0 + f.1 / rows.len() as f64, s.1 + f.2 / rows.len() as f64));
            println!(
                "{name}, to {:.0} kpc: mean A_V {mean:.3}, bake {baked:.3}; |error| median {:.1}% 90th {:.1}%, {:.3} / {:.3} mag; transmission error median {:.4} 90th {:.4}",
                distance / 1000., 100. * at(&relative, 0.5), 100. * at(&relative, 0.9), at(&absolute, 0.5), at(&absolute, 0.9), at(&dim, 0.5), at(&dim, 0.9)
            );
        }
    }
}
