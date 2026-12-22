//! Visual-only integrated starlight (ADR 0005, 0007). Positions are Galactocentric pc.
//! Canonical nearby stars and a world-space realization of the distant bright tail.
use gx_core::rng::Rng;
use gx_galaxy::{
    Birth, SystemId,
    clusters::{groups_in_sphere, member_births},
    extinction::Band,
    medium::Medium,
    model::{self, POPULATIONS},
    sampler::cell_births,
    stellar::StellarGrid,
};
use std::sync::LazyLock;

type Vec3 = [f64; 3];
pub const WORKERS: usize = 8;
const FIELD_RADIUS_PC: f64 = 64.;
const GROUP_RADIUS: f64 = 1000.;
const DISC_RADIUS_PC: f64 = 35000.;
const HALF_HEIGHT_PC: f64 = 15000.;
const OPAQUE_AV: f64 = 18.;
// Sample a little farther to interpolate columns straddling the opacity cut.
const COLUMN_LIMIT_AV: f64 = OPAQUE_AV + 2.;
// Always realize the naked-eye tail so shallower cuts just redistribute flux.
const NAKED_EYE: f64 = 6.;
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
    /// Canonical system and component, absent for distant field samples.
    pub source: Option<(SystemId, u8)>,
    pub direction: Vec3,
    pub flux_v_w_m2: f64,
    pub apparent_v: f64,
}
pub struct Bake {
    pub resolution: usize,
    /// Row major, faces +X,-X,+Y,-Y,+Z,-Z. See direction and index.
    pub diffuse_v_w_m2_sr: Vec<f32>,
    pub resolved: Vec<ResolvedStar>,
    /// Validity distance in pc, estimated from parallax.
    pub validity_pc: f64,
}

impl Request {
    fn source_limit(&self) -> f64 {
        self.magnitude_limit.max(NAKED_EYE)
    }
}

impl Bake {
    /// Return total V radiance, including each resolved star once.
    pub fn into_integrated_v(self) -> Vec<f32> {
        let mut total: Vec<f64> = self.diffuse_v_w_m2_sr.into_iter().map(f64::from).collect();
        for source in self.resolved {
            source.add_to_cube(&mut total, self.resolution);
        }
        total.into_iter().map(|v| v as f32).collect()
    }
}

impl ResolvedStar {
    fn add_to_cube(&self, cube: &mut [f64], n: usize) {
        let i = index(self.direction, n);
        cube[i] += self.flux_v_w_m2 / solid_angle(i, n);
    }
}

fn distance_modulus(pc: f64) -> f64 {
    5. * pc.log10() - 5.
}

fn length(vector: Vec3) -> f64 {
    vector.iter().map(|x| x * x).sum::<f64>().sqrt()
}

fn unit(d: Vec3) -> Vec3 {
    let length = length(d);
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
    let axis = (0..3)
        .max_by(|&a, &b| d[a].abs().total_cmp(&d[b].abs()))
        .unwrap();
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

#[derive(Clone, Copy, PartialEq)]
enum Component {
    Thin,
    Thick,
    Halo,
    Bulge,
    YoungThin,
}

impl Component {
    // gx_galaxy uses the same indices for population profiles and densities.
    fn population(self) -> usize {
        match self {
            Self::Thin | Self::YoungThin => 0,
            Self::Thick => 1,
            Self::Halo => 2,
            Self::Bulge => 3,
        }
    }
}

struct LuminosityFunction {
    component: Component,
    // Sorted faint to bright. Prefix sums give the unresolved flux at 10 pc.
    magnitudes: Vec<f64>,
    prefix: Vec<f64>,
}
const SAMPLES: usize = 131072;
// Stratify the IMF as in gx_galaxy's sector light estimate. The thin disc
// uses a separate young component where we can enumerate actual groups.
static LUMINOSITY_FUNCTIONS: LazyLock<[LuminosityFunction; 5]> = LazyLock::new(|| {
    use Component::*;
    [Thin, Thick, Halo, Bulge, YoungThin].map(|component| {
        let p = component.population();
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
            if (component == YoungThin) == (age_gyr < model::YOUNG_GROUP_AGE_GYR)
                && let Some(m) = absolute_v(&birth)
            {
                magnitudes.push(m);
            }
        }
        magnitudes.sort_by(|a, b| b.total_cmp(a));
        let mut prefix = vec![0.];
        for &m in &magnitudes {
            prefix.push(prefix.last().unwrap() + flux(m) / SAMPLES as f64);
        }
        LuminosityFunction {
            component,
            magnitudes,
            prefix,
        }
    })
});

fn ray_position(o: Vec3, d: Vec3, s: f64) -> Vec3 {
    std::array::from_fn(|k| o[k] + s * d[k])
}

fn resolved_star(direction: Vec3, apparent_v: f64, source: Option<(SystemId, u8)>) -> ResolvedStar {
    ResolvedStar {
        source,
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
const EXTINCTION_GRID_SIZE: usize = 32;
fn parallel<T: Send>(items: &mut [T], f: impl Fn(usize, &mut T) + Sync) {
    if items.is_empty() {
        return;
    }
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
struct Shells {
    edges: Vec<f64>,
    exterior_step: Option<f64>,
}
fn shells(observer: Vec3) -> Shells {
    let exterior_step = (observer[2].abs() > 5000.).then_some(100.);
    let distance = length(observer);
    let mut s = (distance - 40000.).max(FIELD_RADIUS_PC);
    let mut edges = vec![s];
    while s < distance + 40000. {
        // Keep short steps near the Galactic plane for exterior views.
        let step = exterior_step.unwrap_or_else(|| (s * 0.15).clamp(40., 500.));
        // Never integrate across the switch to statistical young light.
        s = if exterior_step.is_none() && s < GROUP_RADIUS {
            (s + step).min(GROUP_RADIUS)
        } else {
            s + step
        };
        edges.push(s);
    }
    Shells {
        edges,
        exterior_step,
    }
}

struct ExtinctionRay {
    direction: Vec3,
    av: Vec<f64>,
}

struct ExtinctionGrid {
    columns: Vec<ExtinctionRay>,
}
impl ExtinctionGrid {
    fn new(m: &Medium, o: Vec3, edges: &[f64]) -> Self {
        let mut columns: Vec<_> = (0..6 * (EXTINCTION_GRID_SIZE + 1).pow(2))
            .map(|_| ExtinctionRay {
                direction: [0.; 3],
                av: Vec::new(),
            })
            .collect();
        parallel(&mut columns, |i, col| {
            let w = EXTINCTION_GRID_SIZE + 1;
            let coord = |j: usize| 2. * j as f64 / EXTINCTION_GRID_SIZE as f64 - 1.;
            let d = ray(i / w / w, coord(i % w), coord(i / w % w));
            col.direction = d;
            let mut last = o;
            let mut av = 0.;
            for &s in edges {
                let end = ray_position(o, d, s);
                if av < COLUMN_LIMIT_AV {
                    av += extinction(m, last, end);
                }
                col.av.push(av);
                last = end;
            }
        });
        Self { columns }
    }
    fn corners(&self, i: usize, n: usize) -> [(&ExtinctionRay, f64); 4] {
        let coord = |j| (uv(j, n) + 1.) * 0.5 * EXTINCTION_GRID_SIZE as f64;
        let (x, y) = (coord(i % n), coord(i / n % n));
        let w = EXTINCTION_GRID_SIZE + 1;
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

struct RayColumns<'a> {
    corners: [(&'a ExtinctionRay, f64); 4],
    shells: &'a Shells,
    dir_z: f64,
}
impl RayColumns<'_> {
    fn midpoint_extinction(&self, shell: usize, distance_pc: f64) -> f64 {
        let Self {
            corners,
            shells,
            dir_z,
        } = *self;
        // For external views interpolate at the same height above the disc.
        // At equal distance even adjacent rays may lie on opposite sides of it.
        corners
            .iter()
            .map(|(c, w)| {
                let values = &c.av;
                let value = if let Some(step) = shells.exterior_step
                    && dir_z * c.direction[2] > 0.01
                {
                    let x = ((distance_pc * dir_z / c.direction[2] - shells.edges[0]) / step)
                        .clamp(0., (values.len() - 1) as f64);
                    let a = x as usize;
                    values[a] + x.fract() * (values[(a + 1).min(values.len() - 1)] - values[a])
                } else {
                    (values[shell] + values[shell + 1]) * 0.5
                };
                w * value
            })
            .sum()
    }
}

fn march(r: &Request, extinction_grid: &ExtinctionGrid, shells: &Shells, i: usize) -> f32 {
    let n = r.resolution;
    let o = r.observer_pc;
    let d = direction(i, n);

    let columns = RayColumns {
        corners: extinction_grid.corners(i, n),
        shells,
        dir_z: d[2],
    };
    let mut light = 0.;
    for (h, pair) in shells.edges.windows(2).enumerate() {
        let s = (pair[0] + pair[1]) * 0.5;
        let ds = pair[1] - pair[0];
        let pos = ray_position(o, d, s);
        if pos[2].abs() > HALF_HEIGHT_PC
            || pos[0] * pos[0] + pos[1] * pos[1] > DISC_RADIUS_PC.powi(2)
        {
            continue;
        }
        let av = columns.midpoint_extinction(h, s);
        if av > OPAQUE_AV {
            break;
        }
        let modulus = distance_modulus(s);
        let transmission = 10f64.powf(-0.4 * av);
        let densities = model::densities(pos, true);
        for lf in LUMINOSITY_FUNCTIONS.iter() {
            let density = densities[lf.component.population()];
            if lf.component == Component::YoungThin && s <= GROUP_RADIUS {
                continue;
            }

            let cut = lf
                .magnitudes
                .partition_point(|&v| v + modulus >= r.source_limit());
            // Inverse square cancels shell area. Fluxes are defined at 10 pc.
            light += density * ds * 100. * transmission * lf.prefix[cut];
        }
    }

    light as f32
}

/// Bake Johnson V starlight. For now the band set must be exactly
/// `[Band::LandoltV]`. Stars strictly brighter than the cut are resolved.
/// The number of resolved stars grows rapidly for limits fainter than naked-eye V.
pub fn bake(r: &Request) -> Bake {
    assert!(
        matches!(r.bands.as_slice(), [Band::LandoltV]),
        "only Landolt V is supported"
    );
    let n = r.resolution;
    assert!(n > 0 && r.magnitude_limit.is_finite() && r.observer_pc.iter().all(|v| v.is_finite()));
    let o = r.observer_pc;
    let m = Medium::new(r.seed);
    let shells = shells(o);
    let extinction_grid = ExtinctionGrid::new(&m, o, &shells.edges);
    let mut diffuse = vec![0f64; 6 * n * n];
    parallel(&mut diffuse, |i, pixel| {
        *pixel = march(r, &extinction_grid, &shells, i) as f64
    });
    let mut resolved = Vec::new();
    // The diffuse march starts at the field radius inside the Galaxy.
    // Outside, no shell can contribute before reaching the bounding cylinder.
    let radial_gap = (o[0].hypot(o[1]) - DISC_RADIUS_PC).max(0.);
    let vertical_gap = (o[2].abs() - HALF_HEIGHT_PC).max(0.);
    let mut nearest = radial_gap.hypot(vertical_gap).max(FIELD_RADIUS_PC);
    for (distance, star) in sources(r, &m) {
        nearest = nearest.min(distance);
        if star.apparent_v < r.magnitude_limit {
            resolved.push(star);
        } else {
            star.add_to_cube(&mut diffuse, n);
        }
    }
    // About half a face-centre texel of parallax at the closest source.
    Bake {
        resolution: n,
        diffuse_v_w_m2_sr: diffuse.into_iter().map(|v| v as f32).collect(),
        resolved,
        validity_pc: nearest / n as f64,
    }
}

fn cells(o: Vec3, width: f64, radius: f64) -> Vec<[i64; 3]> {
    let range =
        |v: f64| ((v - radius) / width).floor() as i64..=((v + radius) / width).floor() as i64;
    let mut cells = Vec::new();
    for x in range(o[0]) {
        for y in range(o[1]) {
            for z in range(o[2]) {
                cells.push([x, y, z]);
            }
        }
    }
    cells
}

type StarAtDistance = (f64, ResolvedStar);

fn sources(r: &Request, m: &Medium) -> Vec<StarAtDistance> {
    let o = r.observer_pc;
    let mut output = vec![];
    let add_births = |births: Vec<Birth>, group_av: Option<f64>, out: &mut Vec<StarAtDistance>| {
        for b in births {
            let s = b.distance_to(o);
            if s == 0. || s > GROUP_RADIUS || Some(b.system_id()) == r.own_system {
                continue;
            }
            if let Some(v) = absolute_v(&b) {
                let d = unit(std::array::from_fn(|k| b.position_pc[k] - o[k]));
                let apparent = v + distance_modulus(s);
                // Only share a column for group members too faint to resolve
                // even through vacuum. Candidates always get their own ray.
                let av = group_av
                    .filter(|_| apparent >= r.source_limit() && s > FIELD_RADIUS_PC)
                    .unwrap_or_else(|| extinction(m, o, b.position_pc));
                out.push((
                    s,
                    resolved_star(d, apparent + av, Some((b.system_id(), b.component))),
                ));
            }
        }
    };
    let local = cells(o, model::CELL_PC, FIELD_RADIUS_PC);
    let groups = groups_in_sphere(r.seed, o, GROUP_RADIUS);
    let mut batches: Vec<Vec<StarAtDistance>> = Vec::new();
    batches.resize_with(local.len(), Vec::new);
    parallel(&mut batches, |i, out| {
        let mut births = vec![];
        cell_births(
            r.seed,
            local[i],
            Some((o, FIELD_RADIUS_PC)),
            true,
            &mut births,
        );
        add_births(births, None, out);
    });
    output.extend(batches.drain(..).flatten());
    batches.resize_with(groups.len(), Vec::new);
    parallel(&mut batches, |i, out| {
        let g = &groups[i];
        add_births(
            member_births(g, 0.),
            Some(extinction(m, o, g.center_pc)),
            out,
        );
    });
    output.extend(batches.drain(..).flatten());

    // Materialize the intrinsically bright tail before extinction.
    // Stars below the requested cut go back into the cube exactly once.
    let limit = r.source_limit();

    let brightest = LUMINOSITY_FUNCTIONS
        .iter()
        .map(|lf| *lf.magnitudes.last().unwrap())
        .fold(f64::INFINITY, f64::min);
    let reach = 10. * 10f64.powf((limit - brightest) / 5.);
    // Bound storage by a slab per X index even for deep requests.
    let range = |axis: f64, extent: f64| {
        ((axis - reach).max(-extent) / SAMPLE_CELL_PC).floor() as i64
            ..((axis + reach).min(extent) / SAMPLE_CELL_PC).ceil() as i64
    };
    let xs = range(o[0], DISC_RADIUS_PC);
    batches.resize_with(xs.clone().count(), Vec::new);
    parallel(&mut batches, |i, out| {
        for y in range(o[1], DISC_RADIUS_PC) {
            for z in range(o[2], HALF_HEIGHT_PC) {
                let cell = [xs.start + i as i64, y, z];
                sample_cell(r, m, cell, limit, out);
            }
        }
    });
    output.extend(batches.into_iter().flatten());
    output
}

const SAMPLE_CELL_PC: f64 = 100.;
fn sample_cell(r: &Request, m: &Medium, cell: [i64; 3], limit: f64, out: &mut Vec<StarAtDistance>) {
    let o = r.observer_pc;
    let center = cell.map(|v| (v as f64 + 0.5) * SAMPLE_CELL_PC);
    let closest = length(std::array::from_fn(|k| {
        ((center[k] - o[k]).abs() - SAMPLE_CELL_PC / 2.).max(0.)
    }))
    .max(FIELD_RADIUS_PC);
    if center[0].hypot(center[1]) > DISC_RADIUS_PC {
        return;
    }
    let max_v = limit - distance_modulus(closest);
    let densities = model::densities(center, true);
    for lf in LUMINOSITY_FUNCTIONS.iter() {
        let density = densities[lf.component.population()];
        if density <= 0. {
            continue;
        }

        if lf.magnitudes.last().unwrap() >= &max_v {
            continue;
        }
        let [x, y, z] = cell;
        let mut rng = Rng::keyed(r.seed, b"sky field", &[x, y, z, lf.component as i64]);
        // Poisson arrivals in order of luminosity rank. Extending
        // the faint end never changes the preceding draws.
        let rate = density * SAMPLE_CELL_PC.powi(3) / SAMPLES as f64;
        let mut rank = 0.;
        loop {
            rank += rng.expovariate(rate);
            let Some(j) = lf.magnitudes.len().checked_sub(rank as usize + 1) else {
                break;
            };
            let v = lf.magnitudes[j];
            if v >= max_v {
                break;
            }
            let pos = center.map(|c| c + SAMPLE_CELL_PC * (rng.random() - 0.5));
            let delta = std::array::from_fn(|k| pos[k] - o[k]);
            let s = length(delta);
            if s <= FIELD_RADIUS_PC || (lf.component == Component::YoungThin && s <= GROUP_RADIUS) {
                continue;
            }
            let apparent = v + distance_modulus(s);
            if apparent < limit {
                out.push((
                    s,
                    resolved_star(unit(delta), apparent + extinction(m, o, pos), None),
                ));
            }
        }
    }
}
