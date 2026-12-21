//! Visual-only integrated starlight (ADR 0005, 0007). Positions are Galactocentric pc.
//! Inside 16 pc we use individual systems. Beyond that, integrate a population
//! luminosity function, sampling its bright tail as visual-only points.
use gx_core::rng::Rng;
use gx_galaxy::{
    Birth, SystemId,
    extinction::Band,
    medium::Medium,
    model::{self, POPULATIONS},
    neighbourhood,
    stellar::StellarGrid,
};
use std::sync::LazyLock;

type Vec3 = [f64; 3];
pub const WORKERS: usize = 8;
const LOCAL: f64 = 16.0;
/// Masana et al. 2021 Table 2, W m^-2 sr^-1 for V = 0 mag/arcsec².
pub const V_ZERO_RADIANCE: f64 = 143.17;
const ZERO_FLUX: f64 = V_ZERO_RADIANCE / (206264.806 * 206264.806);

pub struct Request {
    pub seed: u64,
    pub observer_pc: Vec3,
    /// Also exclude this system when the observer is displaced from its centre.
    pub own_system: Option<SystemId>,
    pub bands: Vec<Band>,
    pub resolution: usize,
    pub magnitude_limit: f64,
}

/// Integrated V flux in W/m² and apparent magnitude, both after extinction.
pub struct ResolvedStar {
    pub direction: Vec3,
    pub flux_v_w_m2: f64,
    pub apparent_v: f64,
}
pub struct Bake {
    pub resolution: usize,
    /// Row major, faces +X,-X,+Y,-Y,+Z,-Z. See direction and index.
    pub diffuse_v_w_m2_sr: Vec<f32>,
    pub resolved: Vec<ResolvedStar>,
    /// Suggested displacement before refreshing the bake (pc).
    pub validity_pc: f64,
}

fn unit(d: Vec3) -> Vec3 {
    let length = d.iter().map(|x| x * x).sum::<f64>().sqrt();
    d.map(|x| x / length)
}

fn ray(face: usize, u: f64, v: f64) -> Vec3 {
    let mut d = [0.; 3];
    let axis = face / 2;
    d[axis] = if face.is_multiple_of(2) { 1. } else { -1. };
    d[(axis + 1) % 3] = u;
    d[(axis + 2) % 3] = v;
    unit(d)
}

fn uv(i: usize, n: usize) -> f64 {
    (2 * i + 1) as f64 / n as f64 - 1.
}

/// Unit vector through the centre of flattened texel i on a cube with n texels per edge.
pub fn direction(i: usize, n: usize) -> Vec3 {
    ray(i / n / n, uv(i % n, n), uv(i / n % n, n))
}

/// Midpoint approximation to a texel's solid angle in sr.
pub fn solid_angle(i: usize, n: usize) -> f64 {
    let q = 1. + uv(i % n, n).powi(2) + uv(i / n % n, n).powi(2);
    4. / ((n * n) as f64 * q * q.sqrt())
}

/// Flattened texel containing the nonzero direction d.
pub fn index(d: Vec3, n: usize) -> usize {
    let axis = (0..3).max_by(|&a, &b| d[a].abs().total_cmp(&d[b].abs())).unwrap();
    let pixel = |k| (((d[k] / d[axis].abs() + 1.) * 0.5 * n as f64) as usize).min(n - 1);
    ((2 * axis + usize::from(d[axis] < 0.)) * n + pixel((axis + 2) % 3)) * n + pixel((axis + 1) % 3)
}

// Approximate Johnson V from the model's Gaia photometry (DR3 Table 5.9).
fn absolute_v(b: &Birth) -> Option<f64> {
    let star = StellarGrid::get().evolve(b);
    let c = star.bp_rp?.clamp(-0.5, 5.);
    Some(star.absolute_g? + 0.02704 + c * (-0.01424 + c * (0.2156 - 0.01426 * c)))
}

fn flux(m: f64) -> f64 {
    ZERO_FLUX * 10f64.powf(-0.4 * m)
}

struct Population {
    // Sorted faint to bright. Prefix sums give the unresolved flux at 10 pc.
    magnitudes: Vec<f64>,
    prefix: Vec<f64>,
}
const SAMPLES: usize = 131072;
// Stratify the IMF as in gx_galaxy's sector light estimate. The thin disc
// here includes the youngest ages statistically, without a second group term.
static LIGHT: LazyLock<[Population; 4]> = LazyLock::new(|| {
    std::array::from_fn(|p| {
        let mut rng = Rng::keyed(721, b"sky luminosity", &[p as i64]);
        let profile = POPULATIONS[p];
        let mut magnitudes = Vec::new();
        for i in 0..SAMPLES {
            let height = rng.expovariate(1. / 300.);
            let age_gyr = model::sample_age(p, height, 0., |_, _| rng.random());
            let birth = Birth {
                cell: [0; 3],
                population: p as u8,
                index: i as i64,
                position_pc: model::SUN,
                initial_mass: model::initial_mass((i as f64 + rng.random()) / SAMPLES as f64),
                age_gyr,
                feh: rng.gauss(profile.mean_feh, profile.sigma_feh),
                group_id: None,
                component: 0,
                system_size: 1,
                orbit: None,
                evolution: Default::default(),
            };
            if let Some(m) = absolute_v(&birth) {
                magnitudes.push(m);
            }
        }
        magnitudes.sort_by(|a, b| b.total_cmp(a));
        let mut prefix = vec![0.];
        for &m in &magnitudes {
            prefix.push(prefix.last().unwrap() + flux(m) / SAMPLES as f64);
        }
        Population { magnitudes, prefix }
    })
});

fn at(o: Vec3, d: Vec3, s: f64) -> Vec3 {
    std::array::from_fn(|k| o[k] + s * d[k])
}

fn star(direction: Vec3, apparent_v: f64) -> ResolvedStar {
    ResolvedStar {
        direction,
        apparent_v,
        flux_v_w_m2: flux(apparent_v),
    }
}

fn extinction(m: &Medium, a: Vec3, b: Vec3) -> f64 {
    m.column(a, b).extinction(Band::LandoltV)
}

// Share line integrals across nearby rays. Sample the face edges too so both
// sides of a cube seam interpolate the same column.
const GRID: usize = 32;
fn parallel<T: Send>(items: &mut [T], f: impl Fn(usize, &mut T) + Sync) {
    let chunk = items.len().div_ceil(WORKERS);
    std::thread::scope(|scope| {
        for (k, part) in items.chunks_mut(chunk).enumerate() {
            let f = &f;
            scope.spawn(move || {
                for (i, item) in part.iter_mut().enumerate() {
                    f(k * chunk + i, item)
                }
            });
        }
    });
}
const EXTERIOR_STEP: f64 = 100.;
fn shells(observer: Vec3) -> Vec<f64> {
    let distance = observer.iter().map(|x| x * x).sum::<f64>().sqrt();
    let mut s = (distance - 40000.).max(LOCAL);
    let mut edges = vec![s];
    while s < distance + 40000. {
        // Keep short steps near the Galactic plane for exterior views.
        let step = if observer[2].abs() > 5000. {
            EXTERIOR_STEP
        } else {
            (s * 0.15).clamp(40., 500.)
        };
        s += step;
        edges.push(s);
    }
    edges
}

struct DustRay {
    direction: Vec3,
    av: Vec<f64>,
}

struct Dust {
    columns: Vec<DustRay>,
}
impl Dust {
    fn new(m: &Medium, o: Vec3, edges: &[f64]) -> Self {
        let mut columns: Vec<_> = (0..6 * (GRID + 1).pow(2))
            .map(|_| DustRay {
                direction: [0.; 3],
                av: Vec::new(),
            })
            .collect();
        parallel(&mut columns, |i, col| {
            let w = GRID + 1;
            let coord = |j: usize| 2. * j as f64 / GRID as f64 - 1.;
            let d = ray(i / w / w, coord(i % w), coord(i / w % w));
            col.direction = d;
            let mut last = o;
            let mut av = 0.;
            for &s in edges {
                let end = at(o, d, s);
                if av < 20. {
                    av += extinction(m, last, end);
                }
                col.av.push(av);
                last = end;
            }
        });
        Self { columns }
    }
    fn corners(&self, i: usize, n: usize) -> [(&DustRay, f64); 4] {
        let coord = |j| (uv(j, n) + 1.) * 0.5 * GRID as f64;
        let (x, y) = (coord(i % n), coord(i / n % n));
        let w = GRID + 1;
        let a = (i / n / n * w + y as usize) * w + x as usize;
        let (u, v) = (x.fract(), y.fract());
        [
            (&self.columns[a], (1. - u) * (1. - v)),
            (&self.columns[a + 1], u * (1. - v)),
            (&self.columns[a + w], (1. - u) * v),
            (&self.columns[a + w + 1], u * v),
        ]
    }
}

fn midpoint_extinction(
    corners: &[(&DustRay, f64); 4],
    observer_z: f64,
    dir_z: f64,
    start: f64,
    h: usize,
    s: f64,
) -> f64 {
    // For external views interpolate at the same height above the disc.
    // At equal distance even adjacent rays may lie on opposite sides of it.
    corners
        .iter()
        .map(|(c, w)| {
            let values = &c.av;
            let value = if observer_z.abs() > 5000. && dir_z * c.direction[2] > 0.01 {
                let x = ((s * dir_z / c.direction[2] - start) / EXTERIOR_STEP).clamp(0., (values.len() - 1) as f64);
                let a = x as usize;
                values[a] + x.fract() * (values[(a + 1).min(values.len() - 1)] - values[a])
            } else {
                (values[h] + values[h + 1]) * 0.5
            };
            w * value
        })
        .sum()
}

fn march(r: &Request, dust: &Dust, edges: &[f64], i: usize, rng: &mut Rng, stars: &mut Vec<ResolvedStar>) -> f32 {
    let n = r.resolution;
    let o = r.observer_pc;
    let d = direction(i, n);
    let area = solid_angle(i, n);
    let corners = dust.corners(i, n);
    let mut light = 0.;
    for (h, pair) in edges.windows(2).enumerate() {
        let s = (pair[0] + pair[1]) * 0.5;
        let ds = pair[1] - pair[0];
        let pos = at(o, d, s);
        if pos[2].abs() > 15000. || pos[0] * pos[0] + pos[1] * pos[1] > 35000f64.powi(2) {
            continue;
        }
        let av = midpoint_extinction(&corners, o[2], d[2], edges[0], h, s);
        if av > 18. {
            break;
        }
        let modulus = 5. * s.log10() - 5. + av;
        let transmission = 10f64.powf(-0.4 * av);
        for (density, lf) in model::densities(pos, true).into_iter().zip(LIGHT.iter()) {
            let cut = lf.magnitudes.partition_point(|&v| v + modulus >= r.magnitude_limit);
            // Inverse square cancels shell area. Fluxes are defined at 10 pc.
            light += density * ds * 100. * transmission * lf.prefix[cut];
            let bright = &lf.magnitudes[cut..];
            if !bright.is_empty() {
                let count = rng.poisson(density * ds * s * s * area * bright.len() as f64 / SAMPLES as f64);
                for _ in 0..count {
                    let v = bright[(rng.random() * bright.len() as f64) as usize];
                    let jitter = |rng: &mut Rng| (rng.random() * 2. - 1.) / n as f64;
                    stars.push(star(
                        ray(i / n / n, uv(i % n, n) + jitter(rng), uv(i / n % n, n) + jitter(rng)),
                        v + modulus,
                    ));
                }
            }
        }
    }

    light as f32
}

/// Bake Johnson V starlight. For now the band set must be exactly
/// `[Band::LandoltV]`. Stars strictly brighter than the cut are resolved.
/// The number of points grows rapidly for limits fainter than naked-eye V.
pub fn bake(r: &Request) -> Bake {
    assert!(
        matches!(r.bands.as_slice(), [Band::LandoltV]),
        "only Landolt V is supported"
    );
    let n = r.resolution;
    assert!(n > 0 && r.magnitude_limit.is_finite() && r.observer_pc.iter().all(|v| v.is_finite()));
    let o = r.observer_pc;
    let m = Medium::new(r.seed);
    let edges = shells(o);
    let dust = Dust::new(&m, o, &edges);
    let mut diffuse = vec![0f32; 6 * n * n];
    let mut points = [const { Vec::new() }; WORKERS];
    let chunk = diffuse.len().div_ceil(WORKERS);
    std::thread::scope(|scope| {
        for (k, (part, stars)) in diffuse.chunks_mut(chunk).zip(&mut points).enumerate() {
            let (dust, edges) = (&dust, &edges);
            scope.spawn(move || {
                let mut rng = Rng::keyed(r.seed, b"sky points", &[k as i64]);
                for (j, pixel) in part.iter_mut().enumerate() {
                    let i = k * chunk + j;
                    *pixel = march(r, dust, edges, i, &mut rng, stars);
                }
            });
        }
    });
    let mut resolved: Vec<_> = points.into_iter().flatten().collect();
    let mut nearest = LOCAL;
    for b in neighbourhood(r.seed, LOCAL, o) {
        let distance = b.distance_to(o);
        if distance == 0. || Some(b.system_id()) == r.own_system {
            continue;
        }
        let Some(v) = absolute_v(&b) else { continue };
        let d = unit(std::array::from_fn(|k| b.position_pc[k] - o[k]));
        let apparent = v + 5. * distance.log10() - 5. + extinction(&m, o, b.position_pc);
        nearest = nearest.min(distance);
        if apparent < r.magnitude_limit {
            resolved.push(star(d, apparent));
        } else {
            let i = index(d, n);
            diffuse[i] += (flux(apparent) / solid_angle(i, n)) as f32;
        }
    }
    // About half a face-centre texel of parallax at the closest source.
    Bake {
        resolution: n,
        diffuse_v_w_m2_sr: diffuse,
        resolved,
        validity_pc: nearest / n as f64,
    }
}
