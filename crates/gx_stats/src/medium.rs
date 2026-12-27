//! Medium rows: what the interstellar medium's query interface returns, measured the way observers
//! measure the Milky Way, against the committed published targets.

mod inner;
mod field;
mod filaments;
mod pillars;
mod local;
mod remnants;
pub mod star_formation;
mod turbulence;

use crate::score::{Estimate, Row, median};

mod hii;
mod lines;
use gx_core::quadrature::GAUSS_LEGENDRE_4;
use gx_core::units::{GAS_PER_HYDROGEN, HYDROGEN_CM2_PER_SOLAR_MASS_PC2, HYDROGEN_MASS, PC_CM, hydrogen_cm2_to_solar_mass_pc2};
use gx_galaxy::extinction::Band;
use gx_galaxy::medium::{InnerZone, Medium, MolecularCloud, PerPhase, Phase};
use gx_galaxy::model::SUN;
use gx_galaxy::morphology::{GasArmRing, SOLAR_RADIUS_PC};
use libm::{asin, atan2, cos, exp, hypot, log, log10, sin, sqrt};
use std::f64::consts::{PI, TAU};

/// The galaxy seed the medium is measured at.
const SEED: u64 = 42;
/// Vertical columns run from −Z to +Z (pc), far past the flared extraplanar layer at 35 kpc.
const COLUMN_HALF_HEIGHT_PC: f64 = 400_000.0;
/// Search half-range (pc) and coarse step (pc) for locating the local mid-plane density peak.
const MIDPLANE_SEARCH_LIMIT_PC: f64 = 1000.0;
const MIDPLANE_SEARCH_STEP_PC: f64 = 125.0;
const MIDPLANE_GOLDEN_STEPS: usize = 25;
const MIDPLANE_BEAM_RADIUS_PC: f64 = 500.0;
const MIDPLANE_BEAM_POINTS: usize = 48;
/// Azimuths of a ring-averaged vertical profile: enough far from the plane, where only smooth layers
/// are left.
const RING_PROFILE_AZIMUTHS: usize = 64;
/// Azimuths of a ring-averaged profile through the disc: 25 pc apart at R₀, so that every complex (#46,
/// 128 pc across or more) on the ring counts. With 64 the half width at R₀ came out 30 pc too wide by
/// chance.
const RING_DISC_AZIMUTHS: usize = 2048;
/// The atomic disc's mass is counted inside this radius (KK09, NS16: R < 30–35 kpc).
const MASS_RADIUS_PC: f64 = 35_000.0;
const RING_STEP_PC: f64 = 500.0;
/// The extraplanar layer is measured as the exponential tail of the sampled vertical profile between
/// these heights, in local half widths: there the disc's own exponentials (KK09 scale heights 150
/// and 400 pc) are below 10⁻⁵ of the layer, so the tail is the layer alone.
const TAIL_HALF_WIDTHS: (f64, f64) = (50.0, 70.0);
/// Azimuths of a ring's atomic columns, whose layers have no arms.
const AZIMUTHS: usize = 4;
/// Azimuthal samples around a ring for Fourier decomposition of the gas warp (m=1) and scalloping (m=10, 15).
const WARP_AZIMUTHS: usize = 72;
const CORRUGATION_AZIMUTHS: usize = 16;

/// Evenly spaced points around a galactocentric ring of `radius_pc`, returning `(phi, x, y)` where
/// `phi = atan2(y, -x)` is the Levine+06 galactocentric azimuth.
fn ring_points(radius_pc: f64, count: usize) -> impl Iterator<Item = (f64, f64, f64)> {
    (0..count).map(move |i| {
        let phi = TAU * (i as f64 + 0.5) / count as f64;
        (phi, -radius_pc * cos(phi), radius_pc * sin(phi))
    })
}

fn ring_mean(radius: f64, f: impl Fn(f64, f64) -> f64) -> f64 {
    ring_points(radius, RING_AZIMUTHS).map(|(_, x, y)| f(x, y)).sum::<f64>() / RING_AZIMUTHS as f64
}

/// A survey beam: points spread evenly (a sunflower lattice) over a disc of this radius (pc) in the
/// plane. The medium carries turbulent structure down to 0.1 pc (#46), so a single point or sight
/// line samples one clump or gap; surveys that report a smooth profile (a mid-plane, a half width,
/// a local mean density or column) average over many sight lines, and so do these rows.
const BEAM_RADIUS_PC: f64 = 400.0;
const BEAM_POINTS: usize = 24;

/// Beam-averaged columns average the line within this height (pc) of the mid-plane, where the
/// complexes lie; beyond it each column is the line at the beam's centre.
const BEAM_COLUMN_PC: f64 = 5000.0;

/// Mean of `f(x, y)` over the beam centred on (x, y).
fn beam_mean(x: f64, y: f64, f: impl Fn(f64, f64) -> f64) -> f64 {
    let golden = PI * (3.0 - sqrt(5.0));
    (0..BEAM_POINTS)
        .map(|k| {
            let r = BEAM_RADIUS_PC * sqrt((k as f64 + 0.5) / BEAM_POINTS as f64);
            let a = golden * k as f64;
            f(x + r * cos(a), y + r * sin(a))
        })
        .sum::<f64>()
        / BEAM_POINTS as f64
}

/// `f` over `items` on the machine's threads, in order (each measurement is deterministic, so the
/// result does not depend on the thread count).
fn par_map<T: Sync, U: Send>(items: Vec<T>, f: impl Fn(&T) -> U + Sync) -> Vec<U> {
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get()).min(8);
    let chunk = items.len().div_ceil(threads).max(1);
    std::thread::scope(|scope| {
        let handles: Vec<_> = items.chunks(chunk).map(|part| scope.spawn(|| part.iter().map(&f).collect::<Vec<U>>())).collect();
        handles.into_iter().flat_map(|h| h.join().unwrap()).collect()
    })
}

fn atomic_sum(values: PerPhase) -> f64 {
    values[Phase::ColdAtomic] + values[Phase::WarmAtomic]
}

/// Local mid-plane height (pc) above `(x, y)`, found purely from `Medium::sample` as the height
/// where the beam-averaged atomic density peaks.
///
/// The search scans ±MIDPLANE_SEARCH_LIMIT_PC about the model's own mid-plane (only a starting
/// guess: the peak is the sampled gas's), with a wider beam than the others, since a mid-plane
/// is a peak of a noisy average and a few complexes would otherwise pull it.
fn midplane_height(medium: &Medium, x: f64, y: f64) -> f64 {
    let density = |z: f64| {
        let golden = PI * (3.0 - sqrt(5.0));
        (0..MIDPLANE_BEAM_POINTS)
            .map(|k| {
                let r = MIDPLANE_BEAM_RADIUS_PC * sqrt((k as f64 + 0.5) / MIDPLANE_BEAM_POINTS as f64);
                let a = golden * k as f64;
                atomic_sum(medium.sample([x + r * cos(a), y + r * sin(a), z], 0.0).density)
            })
            .sum::<f64>()
    };
    let guess = medium.midplane_pc(x, y);
    let steps = (2.0 * MIDPLANE_SEARCH_LIMIT_PC / MIDPLANE_SEARCH_STEP_PC) as usize;
    let (mut best_z, mut best_n) = (guess, f64::MIN);
    for k in 0..=steps {
        let z = guess - MIDPLANE_SEARCH_LIMIT_PC + MIDPLANE_SEARCH_STEP_PC * k as f64;
        let n = density(z);
        if n > best_n {
            (best_z, best_n) = (z, n);
        }
    }
    // Golden-section search around the coarse maximum.
    let inv_phi = 0.5 * (sqrt(5.0) - 1.0);
    let (mut a, mut b) = (best_z - MIDPLANE_SEARCH_STEP_PC, best_z + MIDPLANE_SEARCH_STEP_PC);
    let mut c = b - inv_phi * (b - a);
    let mut d = a + inv_phi * (b - a);
    let (mut fc, mut fd) = (density(c), density(d));
    for _ in 0..MIDPLANE_GOLDEN_STEPS {
        if fc > fd {
            b = d;
            d = c;
            fd = fc;
            c = b - inv_phi * (b - a);
            fc = density(c);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + inv_phi * (b - a);
            fd = density(d);
        }
    }
    0.5 * (a + b)
}

/// The ring-averaged atomic density `dz` above (and below, averaged) the mid-plane, around the
/// ring of `radius` at `azimuths` points: Kalberla & Kerp 2009 measure the layer's profile on
/// azimuthal averages.
fn ring_profile(medium: &Medium, radius: f64, dz: f64, azimuths: usize) -> f64 {
    ring_points(radius, azimuths)
        .map(|(_, x, y)| {
            let z0 = medium.midplane_pc(x, y);
            // The Magellanic Stream's gas (warm atomic in the medium) is not the Galaxy's layer.
            let galactic = |z: f64| {
                let p = [x, y, z];
                atomic_sum(medium.sample(p, 0.0).density) - medium.local_group().sample(p).stream.atomic
            };
            0.5 * (galactic(z0 + dz) + galactic(z0 - dz))
        })
        .sum::<f64>()
        / azimuths as f64
}

/// How closely (pc) the half width is found.
const HALF_WIDTH_TOLERANCE_PC: f64 = 0.02;

/// Height (pc) above the mid-plane where the ring-averaged atomic density falls to half its
/// mid-plane value.
fn half_width_half_maximum(medium: &Medium, radius: f64, azimuths: usize) -> f64 {
    let density = |dz: f64| ring_profile(medium, radius, dz, azimuths);
    let half = 0.5 * density(0.0);
    let (mut low, mut high) = (0.0, COLUMN_HALF_HEIGHT_PC);
    while high - low > HALF_WIDTH_TOLERANCE_PC {
        let mid = 0.5 * (low + high);
        if density(mid) > half { low = mid } else { high = mid }
    }
    0.5 * (low + high)
}

/// Surface densities (M☉ pc⁻², hydrogen) through the disc at one place.
#[derive(Clone, Copy, Default)]
struct Columns {
    /// All atomic gas, from the line query.
    atomic: f64,
    /// Cold atomic gas, from the line query.
    cold: f64,
    /// The extraplanar layer: the exponential tail of the ring-averaged profile far from the
    /// mid-plane, extrapolated to it and integrated over both sides (set by [`ring_columns`]).
    extraplanar: f64,
}

impl Columns {
    fn measure(medium: &Medium, x: f64, y: f64) -> Columns {
        let z0 = medium.midplane_pc(x, y);
        let z = COLUMN_HALF_HEIGHT_PC;
        // The whole line at the beam's centre, with the structured part within ±BEAM_COLUMN_PC of
        // the mid-plane averaged over the beam.
        let (full, near) = (medium.column([x, y, -z], [x, y, z]).phase, medium.column([x, y, z0 - BEAM_COLUMN_PC], [x, y, z0 + BEAM_COLUMN_PC]).phase);
        let column = |phase: &dyn Fn(PerPhase) -> f64| {
            phase(full) - phase(near) + beam_mean(x, y, |u, v| phase(medium.column([u, v, z0 - BEAM_COLUMN_PC], [u, v, z0 + BEAM_COLUMN_PC]).phase))
        };
        Columns {
            atomic: hydrogen_cm2_to_solar_mass_pc2(column(&atomic_sum)),
            cold: hydrogen_cm2_to_solar_mass_pc2(column(&|p: PerPhase| p[Phase::ColdAtomic])),
            extraplanar: 0.0,
        }
    }

    fn add_scaled(&mut self, other: Columns, weight: f64) {
        self.atomic += weight * other.atomic;
        self.cold += weight * other.cold;
        self.extraplanar += weight * other.extraplanar;
    }
}

/// The mean columns around a ring.
fn ring_columns(medium: &Medium, radius: f64) -> Columns {
    let mut mean = Columns::default();
    for (_, x, y) in ring_points(radius, AZIMUTHS) {
        mean.add_scaled(Columns::measure(medium, x, y), 1.0 / AZIMUTHS as f64);
    }
    // The extraplanar layer from the ring-averaged profile's exponential tail.
    let hwhm = half_width_half_maximum(medium, radius, RING_PROFILE_AZIMUTHS);
    let (z1, z2) = (TAIL_HALF_WIDTHS.0 * hwhm, TAIL_HALF_WIDTHS.1 * hwhm);
    let (n1, n2) = (ring_profile(medium, radius, z1, RING_PROFILE_AZIMUTHS), ring_profile(medium, radius, z2, RING_PROFILE_AZIMUTHS));
    let scale_height = (z2 - z1) / libm::log(n1 / n2);
    let midplane = n1 * libm::exp(z1 / scale_height);
    mean.extraplanar = hydrogen_cm2_to_solar_mass_pc2(2.0 * midplane * scale_height * PC_CM);
    mean
}

/// ∫ 2πR c(R) dR from the centre to `outer` (M☉).
fn disc_integral(outer: f64, c: impl Fn(f64) -> Columns + Sync) -> Columns {
    let rings = libm::ceil(outer / RING_STEP_PC) as usize;
    let step = outer / rings as f64;
    let nodes: Vec<(f64, f64)> = (0..rings)
        .flat_map(|k| GAUSS_LEGENDRE_4.iter().map(move |&(u, w)| (step * (k as f64 + 0.5) + 0.5 * step * u, 0.5 * step * w)))
        .collect();
    let mut sum = Columns::default();
    for ((radius, weight), columns) in nodes.iter().zip(par_map(nodes.clone(), |&(radius, _)| c(radius))) {
        sum.add_scaled(columns, weight * TAU * radius);
    }
    sum
}

/// Least-squares slope of y against x.
fn least_squares_slope(points: &[(f64, f64)]) -> f64 {
    let n = points.len() as f64;
    let (mx, my) = (points.iter().map(|p| p.0).sum::<f64>() / n, points.iter().map(|p| p.1).sum::<f64>() / n);
    points.iter().map(|p| (p.0 - mx) * (p.1 - my)).sum::<f64>() / points.iter().map(|p| (p.0 - mx) * (p.0 - mx)).sum::<f64>()
}

/// Least-squares exponential scale length (kpc) of the surface density between two radii.
fn outer_scale_length(medium: &Medium, from_pc: f64, to_pc: f64) -> f64 {
    let points: Vec<(f64, f64)> = (0..=16)
        .map(|i| {
            let radius = from_pc + (to_pc - from_pc) * i as f64 / 16.0;
            (radius / 1000.0, libm::log(ring_columns(medium, radius).atomic))
        })
        .collect();
    -1.0 / least_squares_slope(&points)
}

/// Mid-plane azimuths per ring for the gas-to-dust ratio: dense enough that discrete molecular
/// clouds do not bias a ring.
const RING_AZIMUTHS: usize = 64;
/// Side (pc) of the cube each azimuth's gas-to-dust sample averages.
const RING_CUBE_PC: f64 = 100.0;

/// Gas-to-dust mass ratio (gas including helium, ×1.36) of the mid-plane ring at `radius`: the
/// ring's mean gas over its mean interstellar dust, every phase mixed by mass as the point query
/// returns them. At R₀ this is the local interstellar medium as a whole rather than whichever cloud the Sun is in.
fn ring_gas_to_dust(medium: &Medium, radius: f64) -> f64 {
    let (mut gas, mut dust) = (0.0, 0.0);
    for (_, x, y) in ring_points(radius, RING_AZIMUTHS) {
        // A 100 pc cube on the model's mid-plane: the cube query is the exact mean over it, so the
        // sparse cold complexes (#46), which carry the most dust per hydrogen, count by their mass
        // rather than by whether a point happens to fall in one.
        let s = medium.sample([x, y, medium.midplane_pc(x, y)], RING_CUBE_PC);
        gas += s.density.total();
        dust += s.dust.total();
    }
    gas * GAS_PER_HYDROGEN * HYDROGEN_MASS * 1000.0 / dust
}

/// Least-squares d log₁₀ γ / dR (dex/kpc) of the mid-plane gas-to-dust ratio between two radii, each
/// radius the [`ring_gas_to_dust`] ratio.
fn gas_to_dust_gradient(medium: &Medium, from_pc: f64, to_pc: f64) -> f64 {
    let ring_ratio = |radius: f64| ring_gas_to_dust(medium, radius);
    let points: Vec<(f64, f64)> = (0..=20)
        .map(|i| {
            let radius = from_pc + (to_pc - from_pc) * i as f64 / 20.0;
            (radius / 1000.0, log10(ring_ratio(radius)))
        })
        .collect();
    least_squares_slope(&points)
}

/// A point `distance_pc` from the Sun toward Galactic longitude and latitude (degrees).
fn from_sun(longitude: f64, latitude: f64, distance_pc: f64) -> [f64; 3] {
    let (l, b) = (longitude.to_radians(), latitude.to_radians());
    [SUN[0] - distance_pc * cos(l) * cos(b), distance_pc * sin(l) * cos(b), SUN[2] + distance_pc * sin(b)]
}

/// Mid-plane V extinction per kpc near the Sun: the median over eight longitudes of the extinction
/// gained between 0.5 and 2 kpc at b = 0, beyond the Local Bubble (#49) and the catalogued medium.
fn midplane_extinction(medium: &Medium) -> f64 {
    let mut rates: Vec<f64> = (0..8)
        .map(|k| {
            let l = 45.0 * k as f64;
            let av = |d: f64| medium.column(SUN, from_sun(l, 0.0, d)).extinction(Band::LandoltV);
            (av(2000.0) - av(500.0)) / 1.5
        })
        .collect();
    rates.sort_by(f64::total_cmp);
    0.5 * (rates[3] + rates[4])
}

/// Longitude sectors (degrees) of Marshall et al. 2006's map of the inner Galaxy's extinction.
const PLANE_SECTORS: [(f64, f64); 6] = [(0.0, 30.0), (30.0, 60.0), (60.0, 100.0), (260.0, 300.0), (300.0, 330.0), (330.0, 360.0)];

/// Median K_s extinction (mag) from the Sun to 3 kpc over a sector of the plane, |b| < 2.5°, on a grid of
/// lines half a degree apart in latitude and a third of one in longitude. A median sees the gas most lines
/// cross, where a mean is led by the few that meet a dense cloud.
fn plane_extinction(medium: &Medium, (from, to): (f64, f64)) -> f64 {
    let columns = ((to - from) * 3.0) as usize;
    let lines = (0..columns * 10).map(|k| (from + ((k / 10) as f64 + 0.5) / 3.0, -2.25 + 0.5 * (k % 10) as f64)).collect();
    let mut extinction = par_map(lines, |&(l, b)| medium.column(SUN, from_sun(l, b, 3000.0)).extinction(Band::TwoMassKs));
    extinction.sort_by(f64::total_cmp);
    0.5 * (extinction[(extinction.len() - 1) / 2] + extinction[extinction.len() / 2])
}

/// Mean E(B−V) from the Sun to 100 kpc toward the north and south Galactic poles.
fn polar_reddening(medium: &Medium) -> f64 {
    let pole = |sign: f64| medium.column(SUN, [SUN[0], SUN[1], SUN[2] + sign * 100_000.0]).reddening;
    0.5 * (pole(1.0) + pole(-1.0))
}

/// Lenz, Hensley & Doré 2017's measurement: over sight lines from the Sun with N_HI < 4×10²⁰ cm⁻²,
/// the least-squares fit E(B−V) = α N_HI + β, reported as 1/α. The sky is sampled by a Fibonacci
/// lattice of 3072 directions (≈ HEALPix N_side 16); only |b| > 30° can fall below the threshold.
fn low_column_hydrogen_per_reddening(medium: &Medium) -> f64 {
    const DIRECTIONS: usize = 3072;
    let golden = PI * (3.0 - sqrt(5.0));
    let mut pairs = Vec::new();
    for k in 0..DIRECTIONS {
        let sin_b = 1.0 - (2.0 * k as f64 + 1.0) / DIRECTIONS as f64;
        if sin_b.abs() < 0.5 {
            continue;
        }
        let (l, b) = ((golden * k as f64).to_degrees(), asin(sin_b).to_degrees());
        let column = medium.column(SUN, from_sun(l, b, 100_000.0));
        let atomic = column.phase[Phase::ColdAtomic] + column.phase[Phase::WarmAtomic];
        if atomic < 4e20 {
            pairs.push((atomic, column.reddening));
        }
    }
    if pairs.len() < 3 {
        return f64::NAN;
    }
    1.0 / least_squares_slope(&pairs)
}

/// Bohlin, Savage & Drake 1978 and Shull, Danforth & Anderson 2021's measurement: the mean N_H/E(B−V)
/// toward stars at |b| < 10° and 0.5–3 kpc with E(B−V) > 0.1 and N_H of 1–5×10²¹ cm⁻², where N_H is
/// the neutral hydrogen they measure in Lyα and H₂ absorption, N(H I) + 2N(H₂), without ionised gas.
fn reddened_hydrogen_per_reddening(medium: &Medium) -> f64 {
    let mut ratios = Vec::new();
    for il in 0..24 {
        for b in [-7.5, -2.5, 2.5, 7.5] {
            for id in 1..=6 {
                let column = medium.column(SUN, from_sun(15.0 * il as f64, b, 500.0 * id as f64));
                let neutral = atomic_sum(column.phase) + column.phase[Phase::Molecular] + column.phase[Phase::CoDark];
                if column.reddening > 0.1 && (1e21..=5e21).contains(&neutral) {
                    ratios.push(neutral / column.reddening);
                }
            }
        }
    }
    ratios.iter().sum::<f64>() / ratios.len() as f64
}

/// Rings and azimuths [`dust_lane_offset`] samples, and the cube (pc) each sample averages.
const LANE_RINGS: usize = 16;
const LANE_AZIMUTHS: usize = 384;
const LANE_CUBE_PC: f64 = 100.0;
/// The lanes fade out toward the Sun, so nothing this near it (pc) enters the offset.
const LANE_SOLAR_GAP_PC: f64 = 1500.0;

/// How far (pc) the dust lanes lie radially inside the gas arms' ridges: the radial shift of the gas arm
/// map (ADR 0009) that best matches dust per hydrogen, by their covariance around rings between 8.6 and
/// 11.4 kpc (where the arms are at full strength) summed over them.
///
/// A proxy: atomic gas has no arms, so the ridge is the map that **molecular clouds** and warm ionised gas
/// follow, not a ridge sampled from the gas, and the lane is dust per H, not dust. It checks where the lane
/// sits against that map but cannot see a missing or displaced gas ridge. Once atomic gas has arms, compare
/// the ridge of sampled gas density with the ridge of sampled dust density instead.
fn dust_lane_offset(medium: &Medium) -> f64 {
    const SHIFT_PC: f64 = 50.0;
    const SHIFTS: usize = 41;
    let shift = |k: f64| SHIFT_PC * k - 700.0;
    let radii = (0..LANE_RINGS).map(|i| 8600.0 + 2800.0 * (i as f64 + 0.5) / LANE_RINGS as f64).collect();
    let rings = par_map(radii, |&radius| {
        let lanes: Vec<(f64, f64)> = (0..LANE_AZIMUTHS)
            .filter_map(|k| {
                let azimuth = TAU * (k as f64 + 0.5) / LANE_AZIMUTHS as f64;
                let (x, y) = (radius * cos(azimuth), radius * sin(azimuth));
                if hypot(x - SUN[0], y - SUN[1]) < LANE_SOLAR_GAP_PC {
                    return None;
                }
                let sample = medium.sample([x, y, medium.midplane_pc(x, y)], LANE_CUBE_PC);
                Some((azimuth, atomic_sum(sample.dust) / (HYDROGEN_MASS * 1000.0) / atomic_sum(sample.density)))
            })
            .collect();
        let mean = lanes.iter().map(|lane| lane.1).sum::<f64>() / lanes.len() as f64;
        std::array::from_fn::<f64, SHIFTS, _>(|k| {
            let arms = GasArmRing::new(radius + shift(k as f64));
            // How well the shifted arms match, whatever their own height.
            let ridge: Vec<f64> = lanes.iter().map(|lane| arms.ridge(lane.0)).collect();
            let level = ridge.iter().sum::<f64>() / ridge.len() as f64;
            let spread = sqrt(ridge.iter().map(|r| (r - level) * (r - level)).sum::<f64>());
            ridge.iter().zip(&lanes).map(|(r, lane)| (r - level) * (lane.1 / mean - 1.0)).sum::<f64>() / spread
        })
    });
    let match_at = |k: usize| rings.iter().map(|ring| ring[k]).sum::<f64>();
    let best = (1..SHIFTS - 1).max_by(|&a, &b| match_at(a).total_cmp(&match_at(b))).unwrap();
    let [below, at, above] = [best - 1, best, best + 1].map(match_at);
    shift(best as f64 + 0.5 * (below - above) / (below - 2.0 * at + above))
}

/// Mid-plane heights (pc) sampled evenly in azimuth around a ring of radius `radius_pc`.
fn ring_midplane(medium: &Medium, radius_pc: f64) -> Vec<(f64, f64)> {
    par_map(ring_points(radius_pc, WARP_AZIMUTHS).collect(), |&(phi, x, y)| (phi, midplane_height(medium, x, y)))
}

/// Fourier amplitude (pc) of azimuthal mode `m` (m ≥ 1) from evenly spaced `(phi, z)` samples.
fn fourier_amplitude(samples: &[(f64, f64)], m: usize) -> f64 {
    let n = samples.len() as f64;
    let m = m as f64;
    let (mut c, mut s) = (0.0, 0.0);
    for &(phi, z) in samples {
        c += z * cos(m * phi);
        s += z * sin(m * phi);
    }
    2.0 * hypot(c, s) / n
}

/// Linear coefficient `k₁` (pc/kpc) of the Levine+06 Table 1 quadratic
/// `W₁(R) = k₀ + k₁ (R − 10) + k₂ (R − 10)²` fitted by ordinary least squares to the Fourier
/// `m = 1` amplitude of the sampled mid-plane height over 11–29 kpc.
fn gas_warp_m1_slope(medium: &Medium) -> f64 {
    let mut s = [0.0_f64; 5]; // sum of x^0 .. x^4
    let mut t = [0.0_f64; 3]; // sum of y * x^0 .. y * x^2
    for r_kpc in [11.0, 13.0, 15.0, 17.0, 19.0, 21.0, 23.0, 25.0, 27.0, 29.0] {
        let x = r_kpc - 10.0;
        let y = fourier_amplitude(&ring_midplane(medium, r_kpc * 1000.0), 1);
        let mut xp = 1.0;
        for power in 0..5 {
            s[power] += xp;
            if power < 3 {
                t[power] += y * xp;
            }
            xp *= x;
        }
    }
    solve_3x3([[s[0], s[1], s[2]], [s[1], s[2], s[3]], [s[2], s[3], s[4]]], t).map_or(f64::NAN, |k| k[1])
}

/// Minimum mid-plane height (pc) in the southern gas warp across 14–28 kpc (where the Levine+06
/// southern warp dips below the plane before rising back toward it at larger radii).
fn gas_warp_south_minimum(medium: &Medium, ring_25kpc: &[(f64, f64)]) -> f64 {
    let mut min_z = ring_25kpc.iter().map(|&(_, z)| z).fold(f64::MAX, f64::min);
    for r_kpc in [14.0, 15.5, 17.0, 19.0, 22.0, 28.0] {
        let ring_min = ring_midplane(medium, r_kpc * 1000.0).into_iter().map(|(_, z)| z).fold(f64::MAX, f64::min);
        min_z = min_z.min(ring_min);
    }
    min_z
}

/// RMS mid-plane displacement (pc) from inner-disc corrugations over 3–9 kpc (inside the warp onset).
fn inner_corrugation_rms(medium: &Medium) -> f64 {
    let (mut sum_sq, mut count) = (0.0, 0usize);
    for r_kpc in [3.0, 5.0, 7.0, 9.0] {
        for z in par_map(ring_points(r_kpc * 1000.0, CORRUGATION_AZIMUTHS).collect(), |&(_, x, y)| midplane_height(medium, x, y)) {
            sum_sq += z * z;
            count += 1;
        }
    }
    sqrt(sum_sq / count as f64)
}

/// Total molecular hydrogen mass (M☉, hydrogen only) measured through `Medium::sample` over a cube
/// enclosing the entire molecular disc.
fn phase_total_mass(medium: &Medium, phase: Phase) -> f64 {
    const BOX_PC: f64 = 60_000.0;
    let mean_n_h = medium.sample([0.0, 0.0, 0.0], BOX_PC).density[phase];
    mean_n_h * (BOX_PC * BOX_PC * BOX_PC) / (HYDROGEN_CM2_PER_SOLAR_MASS_PC2 / PC_CM)
}

/// Molecular surface-density survey across 1-kpc annuli in `[3, 17] kpc`. Each molecular cloud's
/// line queries integrate over its face to its mass, so the clouds' masses binned by centre are the
/// exact area integral of the vertical line query over each annulus (to within a cloud radius at
/// the annulus edges). Sparse vertical lines would sample the clouds' turbulent sub-structure (#46),
/// whose mass sits in clumps down to 0.1 pc, and converge only slowly on that integral.
struct MolecularRingSurvey {
    /// Mean molecular surface density (M☉ pc⁻², hydrogen only) for each 1-kpc annulus
    /// `[3 + i, 4 + i]` kpc (`i = 0..14`).
    annulus_sigma: [f64; 14],
    /// Arm-to-inter-arm molecular mass ratio over 5–12 kpc: the half of each ring nearest the gas
    /// arms' ridges over the other half.
    arm_contrast: f64,
}

impl MolecularRingSurvey {
    const MIN_KPC: usize = 3;
    const MAX_KPC: usize = 17;

    fn measure(medium: &Medium) -> MolecularRingSurvey {
        let mut annulus_mass = [0.0_f64; Self::MAX_KPC - Self::MIN_KPC];
        let (mut arm_mass, mut inter_mass) = (0.0_f64, 0.0_f64);
        // Rings of the gas arms with their median around the ring.
        const ARM_RING_PC: f64 = 50.0;
        let rings: Vec<(GasArmRing, f64)> = (0..140)
            .map(|k| {
                let ring = GasArmRing::new(5000.0 + ARM_RING_PC * (k as f64 + 0.5));
                let around = median((0..1024).map(|k| ring.ridge(TAU * k as f64 / 1024.0)).collect());
                (ring, around)
            })
            .collect();
        for cloud in medium.molecular_clouds() {
            let (x, y) = (cloud.centre_pc[0], cloud.centre_pc[1]);
            let r = hypot(x, y);
            let kpc = (r / 1000.0) as usize;
            if !(Self::MIN_KPC..Self::MAX_KPC).contains(&kpc) {
                continue;
            }
            annulus_mass[kpc - Self::MIN_KPC] += cloud.mass_solar;
            if (5..12).contains(&kpc) {
                let ring = &rings[((r - 5000.0) / ARM_RING_PC) as usize];
                if ring.0.ridge(atan2(y, x)) > ring.1 {
                    arm_mass += cloud.mass_solar;
                } else {
                    inter_mass += cloud.mass_solar;
                }
            }
        }
        let mut annulus_sigma = [0.0_f64; Self::MAX_KPC - Self::MIN_KPC];
        for (i, sigma) in annulus_sigma.iter_mut().enumerate() {
            let (inner, outer) = ((Self::MIN_KPC + i) as f64 * 1000.0, (Self::MIN_KPC + i + 1) as f64 * 1000.0);
            *sigma = annulus_mass[i] / (PI * (outer * outer - inner * inner));
        }
        MolecularRingSurvey { annulus_sigma, arm_contrast: arm_mass / inter_mass }
    }

    /// Peak azimuthally averaged molecular surface density in 1-kpc annuli across the molecular
    /// ring (4–5 and 5–6 kpc, matching Nakanishi & Sofue 2006 Table 1).
    fn ring_peak(&self) -> f64 {
        self.annulus_sigma[4 - Self::MIN_KPC].max(self.annulus_sigma[5 - Self::MIN_KPC])
    }

    /// Exponential scale length (kpc) of the molecular surface density across 1-kpc annuli in
    /// `[from_kpc, to_kpc]`.
    fn scale_length(&self, from_kpc: usize, to_kpc: usize) -> f64 {
        let points: Vec<(f64, f64)> = (from_kpc..to_kpc)
            .filter_map(|k| {
                let sigma = self.annulus_sigma[k - Self::MIN_KPC];
                (sigma > 0.0).then(|| (k as f64 + 0.5, log(sigma)))
            })
            .collect();
        -1.0 / least_squares_slope(&points)
    }
}

/// Solve a 3×3 linear system `A x = b` by Gaussian elimination with partial pivoting.
fn solve_3x3(mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> Option<[f64; 3]> {
    for col in 0..3 {
        let mut pivot = col;
        for row in (col + 1)..3 {
            if a[row][col].abs() > a[pivot][col].abs() {
                pivot = row;
            }
        }
        if a[pivot][col].abs() < 1e-18 {
            return None;
        }
        a.swap(col, pivot);
        b.swap(col, pivot);
        for row in (col + 1)..3 {
            let factor = a[row][col] / a[col][col];
            for k in col..3 {
                a[row][k] -= factor * a[col][k];
            }
            b[row] -= factor * b[col];
        }
    }
    let mut x = [0.0; 3];
    for i in (0..3).rev() {
        let mut rhs = b[i];
        for j in (i + 1)..3 {
            rhs -= a[i][j] * x[j];
        }
        x[i] = rhs / a[i][i];
    }
    Some(x)
}

/// Full signed vertical density profiles per azimuthal sector (`profiles[s][iz]` at
/// `z = (iz - half_bins) * z_step`).
struct SectorVerticalProfile {
    profiles: Vec<Vec<f64>>,
    half_bins: usize,
    z_step: f64,
}

impl SectorVerticalProfile {
    /// Compute each sector's molecular vertical centroid `z_bar`, fit the smooth `m = 0, 1`
    /// **gas warp** mid-plane `z_mid(φ) = c₀ + c₁ cos φ + s₁ sin φ` weighted by sector molecular
    /// mass (avoiding per-sector overfitting in the sparse outer disc), accumulate the combined
    /// profile relative to `z − z_mid(φ)`, and return the Gaussian FWHM (pc).
    ///
    /// Never folds about `z = 0`, so an outer-disc **gas warp** (#41) does not inflate the thickness.
    fn fwhm(&self) -> f64 {
        let sectors = self.profiles.len();
        let half_bins = self.half_bins;
        let z_step = self.z_step;
        let n_z = 2 * half_bins + 1;
        let mut rel_profile = vec![0.0_f64; n_z];

        // Step 1: compute each sector's mass and vertical centroid z_bar, then fit z_mid(φ) = c0 + c1 cos φ + s1 sin φ.
        let mut sector_stats = Vec::with_capacity(sectors);
        let mut normal = [[0.0_f64; 3]; 3];
        let mut rhs = [0.0_f64; 3];
        for (s, sector) in self.profiles.iter().enumerate() {
            let mut total = 0.0_f64;
            let mut z_sum = 0.0_f64;
            for (iz, &val) in sector.iter().enumerate() {
                if val > 0.0 {
                    let z = (iz as f64 - half_bins as f64) * z_step;
                    total += val;
                    z_sum += z * val;
                }
            }
            let phi = (s as f64 + 0.5) * TAU / sectors as f64;
            let z_bar = if total > 0.0 { z_sum / total } else { 0.0 };
            sector_stats.push((phi, total, z_bar));
            if total > 0.0 {
                let basis = [1.0, cos(phi), sin(phi)];
                for i in 0..3 {
                    rhs[i] += total * basis[i] * z_bar;
                    for j in 0..3 {
                        normal[i][j] += total * basis[i] * basis[j];
                    }
                }
            }
        }
        let gas_warp_coeffs = solve_3x3(normal, rhs);

        // Step 2: accumulate each sector's full signed profile shifted by z_mid(φ).
        for (s, sector) in self.profiles.iter().enumerate() {
            let (phi, total, z_bar) = sector_stats[s];
            if total <= 0.0 {
                continue;
            }
            let z_mid = match gas_warp_coeffs {
                Some([c0, c1, s1]) => c0 + c1 * cos(phi) + s1 * sin(phi),
                None => z_bar,
            };
            for (iz, &val) in sector.iter().enumerate() {
                if val <= 0.0 {
                    continue;
                }
                let z = (iz as f64 - half_bins as f64) * z_step;
                let pos = (z - z_mid) / z_step + half_bins as f64;
                let lo = pos.floor() as isize;
                let frac = pos - lo as f64;
                if lo >= 0 && (lo as usize) < n_z {
                    rel_profile[lo as usize] += val * (1.0 - frac);
                }
                if lo + 1 >= 0 && ((lo + 1) as usize) < n_z {
                    rel_profile[(lo + 1) as usize] += val * frac;
                }
            }
        }

        let peak = rel_profile.iter().copied().fold(0.0_f64, f64::max);
        if peak <= 0.0 {
            return f64::NAN;
        }

        // Fit `y(dz) = A exp(−dz² / (2 σ²))` via `y²`-weighted least squares on `ln y` vs `dz²`
        // (linearised Gauss–Newton on the core `y > 0.1 * peak`, matching Bronfman et al. 1988 and
        // Nakanishi & Sofue 2006's Gaussian FWHM fits and immune to single-molecular-cloud spikes).
        let (mut s_w, mut s_wx, mut s_wy, mut s_wxx, mut s_wxy) = (0.0, 0.0, 0.0, 0.0, 0.0);
        for (iz, &y) in rel_profile.iter().enumerate() {
            if y <= 0.1 * peak {
                continue;
            }
            let dz = (iz as f64 - half_bins as f64) * z_step;
            let x = dz * dz;
            let w = y * y;
            let ly = log(y);
            s_w += w;
            s_wx += w * x;
            s_wy += w * ly;
            s_wxx += w * x * x;
            s_wxy += w * x * ly;
        }
        let denom = s_w * s_wxx - s_wx * s_wx;
        if denom.abs() <= 1e-30 {
            return f64::NAN;
        }
        let slope = (s_w * s_wxy - s_wx * s_wy) / denom;
        if slope < 0.0 {
            2.0 * sqrt(-log(2.0) / slope)
        } else {
            f64::NAN
        }
    }
}

/// Full width at half maximum (pc) of the molecular gas vertical density profile in `[r_lo, r_hi]`
/// (pc), measured purely through radial `Medium::column` chords following the local atomic gas
/// mid-plane `z_mid(R, φ)` over signed offsets `dz ∈ [-z_max, +z_max]`.
///
/// Integrating radially at constant offset `dz` above the local warped and corrugated mid-plane
/// avoids point-sampling spikes from small high-central-density molecular clouds (`ρ₀ ∝ R⁻⁰·⁸`)
/// while `∫ ρ ds ∝ R⁺⁰·²` weights every molecular cloud by its mass, and prevents radial warp
/// slope or inner-disc corrugations across `[r_lo, r_hi]` from smearing the measured thickness.
fn molecular_fwhm(medium: &Medium, r_lo: f64, r_hi: f64) -> f64 {
    const SECTORS: usize = 12;
    const Z_STEP_PC: f64 = 20.0;
    const Z_MAX_PC: f64 = 440.0;
    const HALF_BINS: usize = (Z_MAX_PC / Z_STEP_PC) as usize;
    /// Fine enough for the measured width to settle to 2 pc; at 145 pc it scatters by 8 pc.
    const LINE_SPACING_PC: f64 = 18.0;
    const RADIAL_SUBSTEP_PC: f64 = 1000.0;
    let n_z = 2 * HALF_BINS + 1;

    let mean_r = 0.5 * (r_lo + r_hi);
    let az_per_sector = (((TAU * mean_r / SECTORS as f64) / LINE_SPACING_PC).ceil() as usize).max(24);
    let radial_steps = ((r_hi - r_lo) / RADIAL_SUBSTEP_PC).ceil().max(1.0) as usize;
    let dr = (r_hi - r_lo) / radial_steps as f64;
    let sector_width = TAU / SECTORS as f64;
    let dphi = sector_width / az_per_sector as f64;

    let profiles = par_map((0..SECTORS).collect(), |&s| {
        let mut prof = vec![0.0_f64; n_z];
        let phi0 = s as f64 * sector_width;
        for ip in 0..az_per_sector {
            let phi = phi0 + (ip as f64 + 0.5) * dphi;
            let (cp, sp) = (cos(phi), sin(phi));
            let mut ra = r_lo;
            let mut za = medium.midplane_pc(ra * cp, ra * sp);
            for ir in 0..radial_steps {
                let rb = r_lo + (ir + 1) as f64 * dr;
                let zb = medium.midplane_pc(rb * cp, rb * sp);
                let (xa, ya) = (ra * cp, ra * sp);
                let (xb, yb) = (rb * cp, rb * sp);
                for (iz, slot) in prof.iter_mut().enumerate() {
                    let dz = (iz as f64 - HALF_BINS as f64) * Z_STEP_PC;
                    let col = medium.column([xa, ya, za + dz], [xb, yb, zb + dz]).phase[Phase::Molecular];
                    if col > 0.0 {
                        *slot += col;
                    }
                }
                ra = rb;
                za = zb;
            }
        }
        prof
    });

    SectorVerticalProfile {
        profiles,
        half_bins: HALF_BINS,
        z_step: Z_STEP_PC,
    }
    .fwhm()
}

/// Least-squares power-law slope `γ` of `dN/dM ∝ M^γ` in equal logarithmic mass bins over `[m_lo, m_hi]`.
fn mass_function_slope(masses: &[f64], m_lo: f64, m_hi: f64, bins: usize) -> f64 {
    let (ln_lo, ln_hi) = (log(m_lo), log(m_hi));
    let step = (ln_hi - ln_lo) / bins as f64;
    let mut counts = vec![0usize; bins];
    for &m in masses {
        if m >= m_lo && m < m_hi {
            let idx = (((log(m) - ln_lo) / step) as usize).min(bins - 1);
            counts[idx] += 1;
        }
    }
    let points: Vec<(f64, f64)> = counts
        .iter()
        .enumerate()
        .filter_map(|(i, &n)| {
            if n == 0 {
                return None;
            }
            let a = exp(ln_lo + i as f64 * step);
            let b = exp(ln_lo + (i + 1) as f64 * step);
            let mid = ln_lo + (i as f64 + 0.5) * step;
            Some((mid, log(n as f64 / (b - a))))
        })
        .collect();
    least_squares_slope(&points)
}

/// Log-log least-squares fit of `M = A R^β` across all molecular clouds; returns `(β, A)`.
fn size_mass_fit(clouds: &[MolecularCloud]) -> (f64, f64) {
    let points: Vec<(f64, f64)> = clouds.iter().map(|c| (log(c.radius_pc), log(c.mass_solar))).collect();
    let n = points.len() as f64;
    let (mx, my) = (
        points.iter().map(|p| p.0).sum::<f64>() / n,
        points.iter().map(|p| p.1).sum::<f64>() / n,
    );
    let beta = least_squares_slope(&points);
    let norm = exp(my - beta * mx);
    (beta, norm)
}

/// Longitude and latitude windows (degrees) of the Exeter–FCRAO CO survey that Roman-Duval et al.
/// 2016 (§2.4) measured the outer molecular disc in.
const EXFC_WINDOWS: [([f64; 2], [f64; 2]); 2] = [([55.0, 100.0], [-1.4, 1.9]), ([135.0, 165.0], [-3.6, 5.6])];

/// Longitudes (degrees) of the whole layer's own centroid: toward l = 90°, where the warp is highest.
const WARP_LONGITUDES: [f64; 2] = [70.0, 110.0];

/// Mass-weighted vertical centroid (pc) of the molecular clouds at `R ∈ [13, 15] kpc`: height d·tan b
/// above the Sun's plane. First as Roman-Duval et al. 2016 measured the gas, inside [`EXFC_WINDOWS`];
/// then the whole layer's, at every latitude in [`WARP_LONGITUDES`]. Toward l = 90° the warped layer
/// (Levine et al. 2006: ~560 pc up at 14 kpc) is mostly above the survey's b = 1.9°, so the first says
/// little about the warp. A few clouds of one galaxy fall in the windows, so 64 seeds are pooled.
fn molecular_centroids_14kpc() -> [Estimate; 2] {
    let moments = |seed: u64| {
        let medium = Medium::new(seed);
        let mut sums = [(0.0, 0.0); 2];
        for cloud in medium.molecular_clouds() {
            let [x, y, z] = cloud.centre_pc;
            let (l, distance, height) = (atan2(y, SUN[0] - x).to_degrees(), hypot(x - SUN[0], y), z - SUN[2]);
            let b = atan2(height, distance).to_degrees();
            let surveyed = EXFC_WINDOWS.iter().any(|(ls, bs)| (ls[0]..=ls[1]).contains(&l) && (bs[0]..=bs[1]).contains(&b));
            if !(13_000.0..15_000.0).contains(&hypot(x, y)) {
                continue;
            }
            for (sum, counts) in sums.iter_mut().zip([surveyed, (WARP_LONGITUDES[0]..=WARP_LONGITUDES[1]).contains(&l)]) {
                if counts {
                    *sum = (sum.0 + cloud.mass_solar * height, sum.1 + cloud.mass_solar);
                }
            }
        }
        sums
    };
    let seeds: Vec<[(f64, f64); 2]> = (SEED..SEED + 64).map(moments).collect();
    [0, 1].map(|k| Estimate::Ratio(seeds.iter().map(|sums| sums[k]).collect()))
}

/// Hydrogen mass (M☉) of one phase over a cube of side `box_pc` centred on the Galactic centre, from
/// the cube-average query.
fn phase_mass_in_cube(medium: &Medium, phase: Phase, box_pc: f64) -> f64 {
    let mean_n_h = medium.sample([0.0, 0.0, 0.0], box_pc).density[phase];
    mean_n_h * box_pc * box_pc * box_pc / (HYDROGEN_CM2_PER_SOLAR_MASS_PC2 / PC_CM)
}

/// One side's perpendicular warm ionised column (pc cm⁻³) above and below Sol, from the gas mid-plane
/// to 100 kpc, both sides averaged: YMW16's n₁₀H₁ and Gaensler et al. 2008's n₀H, the dispersion
/// measure of a pulsar far above the plane times sin|b|. Both come from pulsars around the Sun, and
/// Gaensler et al. drop sight lines through spiral arms, so the row is measured at Sol (between the
/// gas arms) rather than around the solar circle, whose ring mean carries the arms' ionised gas too.
fn warm_ionised_perpendicular_column(medium: &Medium) -> f64 {
    let (x, y) = (SUN[0], SUN[1]);
    let z0 = medium.midplane_pc(x, y);
    let side = |sign: f64| beam_mean(x, y, |u, v| medium.column([u, v, z0], [u, v, z0 + sign * 100_000.0]).phase[Phase::WarmIonised]);
    0.5 * (side(1.0) + side(-1.0)) / PC_CM
}

/// Peak warm ionised mid-plane density (cm⁻³) between 3 and 5 kpc, around the thin ring: YMW16's
/// diffuse layer, so H II regions' bubbles and halos (discrete regions YMW16 models apart, #50) are
/// taken out.
fn warm_ionised_ring_peak(medium: &Medium) -> f64 {
    (0..=200)
        .map(|i| {
            let radius = 3000.0 + 10.0 * i as f64;
            ring_points(radius, 64)
                .map(|(_, x, y)| {
                    let p = [x, y, medium.midplane_pc(x, y)];
                    medium.sample(p, 0.0).density[Phase::WarmIonised] - medium.hii_density(p)
                })
                .sum::<f64>()
                / 64.0
        })
        .fold(f64::MIN, f64::max)
}

/// A derived quantity of one phase at height `dz` above the gas mid-plane, averaged over the solar circle.
fn solar_circle_state(medium: &Medium, dz: f64, f: impl Fn(&gx_galaxy::medium::Sample) -> f64) -> f64 {
    ring_mean(SOLAR_RADIUS_PC, |x, y| f(&medium.sample([x, y, medium.midplane_pc(x, y) + dz], 0.0)))
}

/// Distance (pc) along the solar circle either side of Sol at which [`solar_state`] measures: just
/// beyond the Local Bubble's wall (≤ ~400 pc in the plane), still between the gas arms.
const BESIDE_SOL_PC: f64 = 500.0;

/// A derived quantity of one phase at height `dz` above the gas mid-plane beside Sol, the mean of
/// the points [`BESIDE_SOL_PC`] either way along the solar circle: for the diffuse warm ionised
/// layer, whose local measurements (pulsar dispersion measures, [N II]/Hα at high latitude) look
/// away from the spiral arms' ionised gas that a solar-circle mean would include, and describe the
/// disc outside the Local Bubble (#49), whose cavity holds less of it (YMW16's J_LB).
fn solar_state(medium: &Medium, dz: f64, f: impl Fn(&gx_galaxy::medium::Sample) -> f64) -> f64 {
    beside_sol(medium, dz, |p| f(&medium.sample(p, 0.0)))
}

/// The mean of `f` at the points [`solar_state`] measures at.
fn beside_sol(medium: &Medium, dz: f64, f: impl Fn([f64; 3]) -> f64) -> f64 {
    let (radius, phi) = (hypot(SUN[0], SUN[1]), atan2(SUN[1], SUN[0]));
    let at = |sign: f64| {
        let a = phi + sign * BESIDE_SOL_PC / radius;
        let (x, y) = (radius * cos(a), radius * sin(a));
        f([x, y, medium.midplane_pc(x, y) + dz])
    };
    0.5 * (at(1.0) + at(-1.0))
}

/// Exponential scale (kpc) of hot disc gas between two points along one axis: −Δs / Δ ln n.
fn hot_disc_scale(medium: &Medium, a: [f64; 3], b: [f64; 3], distance_pc: f64) -> f64 {
    let n = |p: [f64; 3]| medium.sample(p, 0.0).density[Phase::HotDisc];
    distance_pc / 1000.0 / log(n(a) / n(b))
}

/// Hydrogen mass (M☉) of hot halo gas within 50 kpc of the Galactic centre: 4π ∫ r² n dr along 64
/// Fibonacci-lattice directions (Gauss–Legendre on 1 kpc shells), averaged over directions.
fn hot_halo_mass_50kpc(medium: &Medium) -> f64 {
    const DIRECTIONS: usize = 64;
    let golden = PI * (3.0 - sqrt(5.0));
    let mut sum = 0.0;
    for k in 0..DIRECTIONS {
        let cos_t = 1.0 - (2.0 * k as f64 + 1.0) / DIRECTIONS as f64;
        let sin_t = sqrt(1.0 - cos_t * cos_t);
        let phi = golden * k as f64;
        let direction = [sin_t * cos(phi), sin_t * sin(phi), cos_t];
        for shell in 0..50 {
            for (u, w) in GAUSS_LEGENDRE_4 {
                let r = 1000.0 * (shell as f64 + 0.5 + 0.5 * u);
                let n = medium.sample(direction.map(|d| d * r), 0.0).density[Phase::HotHalo];
                sum += 500.0 * w * 4.0 * PI * r * r * n / DIRECTIONS as f64;
            }
        }
    }
    sum / (HYDROGEN_CM2_PER_SOLAR_MASS_PC2 / PC_CM)
}

/// Partition molecular cloud masses into inner disc (`R < R₀`) and outer disc (`R ≥ R₀`).
fn split_inner_outer_masses(clouds: &[MolecularCloud]) -> (Vec<f64>, Vec<f64>) {
    let mut inner = Vec::new();
    let mut outer = Vec::new();
    for cloud in clouds {
        if hypot(cloud.centre_pc[0], cloud.centre_pc[1]) < SOLAR_RADIUS_PC {
            inner.push(cloud.mass_solar);
        } else {
            outer.push(cloud.mass_solar);
        }
    }
    (inner, outer)
}

/// Medium query budgets (#63): the averaging scale (pc) and the most time (s) a query may take on
/// average on one thread. Point first, then cubes up to a whole galaxy across.
const QUERY_BUDGETS: [(f64, f64); 13] = [
    (0.0, 0.05e-3),
    (0.1, 1e-3),
    (1.0, 1e-3),
    (10.0, 15e-3),
    (50.0, 15e-3),
    (200.0, 0.15),
    (800.0, 0.15),
    (3200.0, 0.6),
    (12_800.0, 1.5),
    (25_600.0, 5.0),
    (51_200.0, 1.5),
    (102_400.0, 0.5),
    (204_800.0, 0.5),
];
/// The same for a sight line 40 kpc long in the plane.
const COLUMN_BUDGET: f64 = 6e-3;

/// Medium query cost (#46, #63): points, cubes at every scale and sight lines, on one thread, against
/// their budgets, written to `reports/medium-budget.json`. Every query includes the turbulent
/// structure. Each scale is timed within 2 kpc of the Sun, where the catalogues are, and in the
/// molecular ring; the slower region's mean is what the budget judges.
pub fn budget() {
    use std::time::Instant;
    let started = Instant::now();
    let medium = Medium::new(SEED);
    medium.sample(SUN, 0.0);
    let build = started.elapsed().as_secs_f64();
    let golden = PI * (3.0 - sqrt(5.0));
    // Mean and slowest seconds per query.
    let time = |count: usize, query: &dyn Fn(usize)| {
        let each: Vec<f64> = (0..count)
            .map(|k| {
                let t = Instant::now();
                query(k);
                t.elapsed().as_secs_f64()
            })
            .collect();
        (each.iter().sum::<f64>() / count as f64, each.iter().copied().fold(0.0, f64::max))
    };
    let regions: [(&str, [f64; 2]); 2] = [("sun", [SUN[0], SUN[1]]), ("molecular_ring", [-4500.0, 1000.0])];
    let mut met = true;
    let mut queries = Vec::new();
    for (scale, budget) in QUERY_BUDGETS {
        let count = match scale {
            s if s == 0.0 => 16_384,
            s if s <= 1.0 => 1024,
            s if s <= 50.0 => 256,
            s if s <= 800.0 => 24,
            _ => 4,
        };
        let mut entry = serde_json::json!({"scale_pc": scale, "budget_seconds": budget, "queries_per_region": count});
        let mut slowest = 0f64;
        for (name, centre) in regions {
            let (mean, max) = time(count, &|k| {
                let r = 2000.0 * sqrt((k as f64 + 0.5) / count as f64);
                let (x, y) = (centre[0] + r * cos(golden * k as f64), centre[1] + r * sin(golden * k as f64));
                std::hint::black_box(medium.sample([x, y, medium.midplane_pc(x, y) + 20.0 * sin(k as f64)], scale));
            });
            slowest = slowest.max(mean);
            entry[name] = serde_json::json!({"mean_seconds": mean, "max_seconds": max});
        }
        entry["within_budget"] = (slowest <= budget).into();
        met &= slowest <= budget;
        queries.push(entry);
    }
    let column = |length: f64, height: f64| {
        time(256, &|k| {
            let (l, b) = ((golden * k as f64).to_degrees(), height * sin(k as f64));
            std::hint::black_box(medium.column(SUN, from_sun(l, b, length)));
        })
    };
    let (short, long) = (column(3000.0, 30.0), column(40_000.0, 0.0));
    met &= long.0 <= COLUMN_BUDGET;
    let report = serde_json::json!({
        "seed": SEED, "threads": 1, "build_seconds": build, "queries": queries,
        "column_3kpc": {"mean_seconds": short.0, "max_seconds": short.1},
        "column_40kpc_plane": {"mean_seconds": long.0, "max_seconds": long.1, "budget_seconds": COLUMN_BUDGET, "within_budget": long.0 <= COLUMN_BUDGET},
        "within_budget": met, "load_average": load_average(),
    });
    println!("{}", serde_json::to_string_pretty(&report).unwrap());
    std::fs::write(crate::root().join("reports/medium-budget.json"), serde_json::to_string_pretty(&report).unwrap() + "\n").unwrap();
}

/// The machine's 1, 5 and 15 minute load averages, where the system reports them: a timing means
/// little without them.
pub fn load_average() -> Option<String> {
    let text = std::fs::read_to_string("/proc/loadavg").ok()?;
    Some(text.split_whitespace().take(3).collect::<Vec<_>>().join(" "))
}

pub fn rows() -> Vec<Row> {
    // The dust-emission rows' starlight grid (~35 s, on its own worker threads) builds alongside
    // the rest of the medium rows.
    let starlight = std::thread::spawn(|| gx_sky::Starlight::of(SEED));
    let medium = Medium::shared(SEED);
    // Every group measures the same medium, whose queries do not depend on call order (ADR 0004),
    // so the slow groups (the disc rows, the inner zones' and turbulent structure's) run side by side;
    // the rows keep their order.
    let join = |handle: std::thread::ScopedJoinHandle<'_, Vec<Row>>| handle.join().unwrap_or_else(|e| std::panic::resume_unwind(e));
    std::thread::scope(|scope| {
        let inner = scope.spawn(|| inner::rows(&medium));
        let turbulence = scope.spawn(|| turbulence::rows(&medium));
        let star_formation = scope.spawn(star_formation::rows);
        let mut rows = disc_rows(&medium);
        rows.extend(join(inner));
        rows.extend(field::rows(&medium));
        rows.extend(hii::rows(&medium));
        rows.extend(remnants::rows(&medium));
        rows.extend(lines::rows(&medium));
        rows.extend(crate::medium_dust::rows(&medium, &starlight.join().expect("starlight grid")));
        rows.extend(crate::medium_scattering::rows(SEED));
        rows.extend(join(turbulence));
        rows.extend(filaments::rows(&medium));
        rows.extend(pillars::rows(&medium));
        rows.extend(join(star_formation));
        rows
    })
}

/// The rows of the atomic, dust, local, molecular, warm ionised and hot phases.
fn disc_rows(medium: &Medium) -> Vec<Row> {
    // The population statistics (count, mass function, size–mass) describe the seeded clouds; the
    // catalogued clouds near Sol are real clouds measured in a dust map, with projected radii and
    // molecular cores that can be empty, so they join only the mass and density rows. The central
    // molecular zone's clouds follow their own size–mass relation and mass limit, and the CO surveys
    // behind these rows blend them in their beam, so they are scored in the inner-zone rows instead.
    let clouds: Vec<MolecularCloud> = medium.molecular_clouds().filter(|c| !c.catalogued && !c.zone.is_some_and(InnerZone::central)).collect();
    let (inner_masses, outer_masses) = split_inner_outer_masses(&clouds);
    let molecular_cloud_count = clouds.len() as f64;
    let inner_max = inner_masses.iter().copied().fold(0.0_f64, f64::max);
    let (size_mass_beta, size_mass_norm) = size_mass_fit(&clouds);
    let molecular_rings = MolecularRingSurvey::measure(&medium);
    let disc = disc_integral(MASS_RADIUS_PC, |radius| ring_columns(&medium, radius));
    let r0 = SOLAR_RADIUS_PC;
    let hwhm = par_map(vec![r0, 15_000.0, 25_000.0], |&radius| half_width_half_maximum(&medium, radius, RING_DISC_AZIMUTHS));
    let ring_25kpc = ring_midplane(&medium, 25_000.0);
    let warp_north_max = ring_25kpc.iter().map(|&(_, z)| z).fold(f64::MIN, f64::max);
    let warp_south_min = gas_warp_south_minimum(&medium, &ring_25kpc);
    let [centroid, layer_centroid] = molecular_centroids_14kpc();
    let exact = |key: &str, label: &str, value: f64| Row::new(key, label, Estimate::Value(value, 0.0), 1);
    let plane = PLANE_SECTORS.map(|sector| {
        let (from, to) = sector;
        exact(&format!("dust_plane_extinction_{from:03}"), &format!("Median K_s extinction to 3 kpc, l {from}–{to}°, |b| < 2.5° (mag)"), plane_extinction(&medium, sector))
    });
    let plane = plane.map(|row| match row.key.as_str() {
        "dust_plane_extinction_000" | "dust_plane_extinction_330" => row.pending("this galaxy's draw of large clouds within 3 kpc: over seeds 42–45 the median is 0.57 toward l 0–30° (0.36 to 0.91) and 0.45 toward l 330–360° (0.39 to 0.60)"),
        _ => row,
    });
    let mut rows = vec![
        exact("atomic_mass", "Atomic hydrogen mass inside 35 kpc (M☉, hydrogen only)", disc.atomic)
            .pending("the inner disc: the medium follows Marasco et al. 2017 there, 0.8×10⁹ M☉ below the Kalberla & Dedes 2008 disc this total holds; atomic_mass_outside_r0 is inside its range"),
        exact("atomic_mass_outside_r0", "Atomic hydrogen mass, R₀ to 35 kpc (M☉, hydrogen only)", disc.atomic - disc_integral(r0, |radius| ring_columns(&medium, radius)).atomic),
        exact("atomic_surface_density_solar", "Atomic surface density at R₀ (M☉ pc⁻², hydrogen only)", ring_columns(&medium, r0).atomic),
        exact("atomic_outer_scale_length", "Atomic surface-density scale length, 14–30 kpc (kpc)", outer_scale_length(&medium, 14_000.0, 30_000.0)),
        exact(
            "atomic_midplane_density_solar",
            "Atomic mid-plane density at R₀ (H cm⁻³)",
            ring_points(r0, 256).map(|(_, x, y)| atomic_sum(medium.sample([x, y, medium.midplane_pc(x, y)], 0.0).density)).sum::<f64>() / 256.0,
        ),
        exact("atomic_hwhm_solar", "Atomic layer half width at half maximum at R₀ (pc)", hwhm[0]),
        exact("atomic_hwhm_15kpc", "Atomic layer half width at half maximum at 15 kpc (pc)", hwhm[1]),
        exact("atomic_hwhm_25kpc", "Atomic layer half width at half maximum at 25 kpc (pc)", hwhm[2]),
        exact("atomic_warp_m1_slope", "Atomic gas warp m=1 linear slope k₁, 11–29 kpc (pc/kpc)", gas_warp_m1_slope(&medium)),
        exact("atomic_warp_north_max", "Atomic gas warp northern maximum at 25 kpc (pc)", warp_north_max),
        exact("atomic_warp_south_min", "Atomic gas warp southern minimum, 14–28 kpc (pc)", warp_south_min),
        exact("atomic_scalloping_m10_amplitude", "Outer atomic gas scalloping m=10 amplitude at 25 kpc (pc)", fourier_amplitude(&ring_25kpc, 10)),
        exact("atomic_scalloping_m15_amplitude", "Outer atomic gas scalloping m=15 amplitude at 25 kpc (pc)", fourier_amplitude(&ring_25kpc, 15)),
        exact("atomic_corrugation_rms", "Inner atomic gas mid-plane corrugation RMS, 3–9 kpc (pc)", inner_corrugation_rms(&medium)),
        exact("atomic_cold_fraction", "Share of atomic mass in cold atomic gas", disc.cold / disc.atomic),
        exact("atomic_extraplanar_fraction", "Share of atomic mass in the extraplanar layer", disc.extraplanar / disc.atomic),
        exact("dust_gas_to_dust_solar", "Gas-to-dust mass ratio at R₀, all phases mixed by mass", ring_gas_to_dust(&medium, SOLAR_RADIUS_PC)),
        exact("dust_gas_to_dust_gradient", "Radial gradient of log gas-to-dust ratio, 5–15 kpc (dex/kpc)", gas_to_dust_gradient(&medium, 5000.0, 15_000.0)),
        exact("dust_lane_offset", "Dust lane inside the arm ridge (pc; proxy: gas arm map vs interstellar dust per H in atomic gas)", dust_lane_offset(&medium)),
        exact("dust_midplane_extinction_solar", "Mid-plane V extinction 0.5–2 kpc from the Sun (mag/kpc)", midplane_extinction(&medium)),
        exact("dust_gc_extinction_ks", "Ks extinction toward the Galactic centre (mag)", medium.column(SUN, [0.0, 0.0, 0.0]).extinction(Band::TwoMassKs))
            .pending("the clouds on this one sight line, and an inner-Galaxy extinction law (R_V = 3.1 here): seeded molecular clouds give 2.8 of its A_Ks 3.6 and smooth gas only 0.8"),
        exact("dust_polar_reddening", "E(B−V) toward the Galactic poles (mag)", polar_reddening(&medium))
            .pending("smooth layers above the Local Bubble (follow-up to #49): with the bubble cleared the poles still have E(B−V) 0.026, twice SFD's"),
        exact("dust_hydrogen_per_reddening_low_column", "N_HI/E(B−V) below N_HI 4×10²⁰ cm⁻² (cm⁻² mag⁻¹)", low_column_hydrogen_per_reddening(&medium))
            .pending("3% below the range, where Model 34 was at its bottom edge: more dust per H on the high-latitude sight lines since the dust lanes moved to the measured arms, also at seed 43; which lane does it was not isolated"),
        exact("dust_hydrogen_per_reddening_reddened", "N_H/E(B−V) on reddened disc sight lines (cm⁻² mag⁻¹)", reddened_hydrogen_per_reddening(&medium))
            .pending("the phase mix, not structure (#46 moves it by 2%): dust per H is calibrated on the whole atomic layer (8.8×10²¹, Lenz et al. 2017), whose mid-plane mix gives 8.1×10²¹, and ~80% of these sight lines miss every molecular cloud; the row needs warm gas's depletion to rise with density (Jenkins 2009 §10.2)"),
        exact("local_bubble_shell_mass", "Local Bubble shell gas mass (M☉, hydrogen ×1.37)", local::shell_mass(&medium)),
        exact(
            "local_neutral_column_offset",
            "Median log₁₀ of model over measured neutral hydrogen column to stars within 10 pc (dex)",
            local::neutral_column_offset(&medium),
        ),
        exact("molecular_mass", "Molecular hydrogen mass (M☉, hydrogen only)", phase_total_mass(&medium, Phase::Molecular)),
        exact("co_dark_mass", "CO-dark hydrogen mass (M☉, hydrogen only)", phase_total_mass(&medium, Phase::CoDark)),
        exact("molecular_scale_length", "Molecular surface-density scale length, 3–17 kpc (kpc)", molecular_rings.scale_length(3, 17)),
        exact("molecular_ring_peak_surface_density", "Molecular-ring peak surface density, 4–6 kpc (M☉ pc⁻², hydrogen only)", molecular_rings.ring_peak())
            .pending("this galaxy's draw of giant clouds: over 20 galaxies the peak is 4.9 ± 0.5 (5.0 ± 0.6 in Model 34), and 7 of them are above the range"),
        exact("molecular_fwhm_solar", "Molecular layer full width at half maximum at R₀ (pc)", molecular_fwhm(&medium, r0 - 1000.0, r0 + 1000.0)),
        exact("molecular_fwhm_outer", "Molecular layer full width at half maximum, 12–15 kpc (pc)", molecular_fwhm(&medium, 12_000.0, 15_000.0)),
        exact("molecular_arm_contrast", "Molecular arm-to-inter-arm mass ratio, 5–12 kpc", molecular_rings.arm_contrast),
        exact("molecular_cloud_count", "Total seeded molecular cloud count", molecular_cloud_count),
        exact("molecular_mass_slope_inner", "Inner-disc molecular cloud mass-function slope (R < R₀, 10⁵–5×10⁶ M☉)", mass_function_slope(&inner_masses, 1.0e5, 5.0e6, 8)),
        exact("molecular_mass_max_inner", "Inner-disc molecular cloud upper truncation mass (M☉)", inner_max),
        exact("molecular_mass_slope_outer", "Outer-disc molecular cloud mass-function slope (R ≥ R₀, 3×10⁴–6×10⁵ M☉)", mass_function_slope(&outer_masses, 3.0e4, 6.0e5, 8)),
        exact("molecular_size_mass_exponent", "Molecular cloud size–mass exponent β in M = A R^β", size_mass_beta),
        exact("molecular_size_mass_norm", "Molecular cloud size–mass normalisation A at R = 1 pc (M☉)", size_mass_norm),
        Row::new("molecular_centroid_14kpc", "Molecular gas vertical centroid, 13–15 kpc, in the Exeter–FCRAO survey's area (pc)", centroid, 1),
        Row::new("molecular_centroid_14kpc_layer", "Molecular gas vertical centroid toward l = 90 ± 20°, 13–15 kpc, the whole layer (pc)", layer_centroid, 1)
            .pending("the gas warp the clouds ride, Levine et al. 2006's, stands ~560 pc high here; the published 150 pc is a survey's that stops at b = 1.9°, below it (likely the reason: molecular_centroid_14kpc has the same area)"),
        exact("warm_ionised_mass", "Warm ionised hydrogen mass (M☉, hydrogen only)", phase_mass_in_cube(&medium, Phase::WarmIonised, 80_000.0)),
        exact("warm_ionised_perpendicular_column", "Warm ionised perpendicular column n₀H at Sol, one side (pc cm⁻³)", warm_ionised_perpendicular_column(&medium)),
        exact(
            "warm_ionised_midplane_density_solar",
            "Warm ionised mid-plane density at Sol, the diffuse layer (cm⁻³)",
            beside_sol(&medium, 0.0, |p| medium.sample(p, 0.0).density[Phase::WarmIonised] - medium.hii_density(p)),
        ),
        exact("warm_ionised_ring_peak_density", "Warm ionised mid-plane density at its 3–5 kpc peak, the thin ring (cm⁻³)", warm_ionised_ring_peak(&medium)),
        exact(
            "warm_ionised_filling_factor_midplane",
            "Warm ionised volume filling factor at the mid-plane, R₀",
            solar_circle_state(&medium, 0.0, |s| s.filling_factor[Phase::WarmIonised]),
        ),
        exact(
            "warm_ionised_filling_factor_1_25kpc",
            "Warm ionised volume filling factor 1.25 kpc above the mid-plane, R₀",
            solar_circle_state(&medium, 1250.0, |s| s.filling_factor[Phase::WarmIonised]),
        ),
        exact(
            "warm_ionised_temperature_midplane",
            "Warm ionised temperature at the mid-plane, Sol (K)",
            solar_state(&medium, 0.0, |s| s.temperature[Phase::WarmIonised]),
        ),
        exact(
            "warm_ionised_temperature_1kpc",
            "Warm ionised temperature 1 kpc above the mid-plane, Sol (K)",
            solar_state(&medium, 1000.0, |s| s.temperature[Phase::WarmIonised]),
        ),
        exact("cold_atomic_temperature", "Cold atomic temperature at the mid-plane, R₀ (K)", solar_circle_state(&medium, 0.0, |s| s.temperature[Phase::ColdAtomic])),
        exact("hot_disc_mass", "Hot disc hydrogen mass, both sides (M☉, hydrogen only)", phase_mass_in_cube(&medium, Phase::HotDisc, 60_000.0)),
        exact(
            "hot_disc_scale_height",
            "Hot disc exponential scale height, 3–8 kpc above the mid-plane at R₀ (kpc)",
            hot_disc_scale(&medium, [r0, 0.0, medium.midplane_pc(r0, 0.0) + 3000.0], [r0, 0.0, medium.midplane_pc(r0, 0.0) + 8000.0], 5000.0),
        ),
        exact(
            "hot_disc_scale_length",
            "Hot disc exponential scale length, 4–14 kpc, 3 kpc above the mid-plane (kpc)",
            hot_disc_scale(&medium, [0.0, 4000.0, medium.midplane_pc(0.0, 4000.0) + 3000.0], [0.0, 14_000.0, medium.midplane_pc(0.0, 14_000.0) + 3000.0], 10_000.0),
        ),
        exact("hot_halo_mass_50kpc", "Hot halo hydrogen mass within 50 kpc (M☉, hydrogen only)", hot_halo_mass_50kpc(&medium)),
        exact("hot_filling_factor_local", "Hot gas volume filling factor at the Sun", medium.sample(SUN, 0.0).filling_factor[Phase::HotDisc]),
    ];
    rows.extend(plane);
    rows
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::score::compare;
    use serde_json::{Value, json};

    fn targets() -> Value {
        serde_json::from_str(include_str!("../../../data/published_targets.json")).unwrap()
    }

    #[test]
    fn every_medium_row_is_inside_its_published_range() {
        let rows = rows();
        let keys: Vec<&str> = rows.iter().map(|r| r.key.as_str()).collect();
        for key in [
            "atomic_mass",
            "atomic_mass_outside_r0",
            "atomic_surface_density_solar",
            "atomic_outer_scale_length",
            "atomic_midplane_density_solar",
            "atomic_hwhm_solar",
            "atomic_hwhm_15kpc",
            "atomic_hwhm_25kpc",
            "atomic_warp_m1_slope",
            "atomic_warp_north_max",
            "atomic_warp_south_min",
            "atomic_scalloping_m10_amplitude",
            "atomic_scalloping_m15_amplitude",
            "atomic_corrugation_rms",
            "atomic_cold_fraction",
            "atomic_extraplanar_fraction",
            "dust_gas_to_dust_solar",
            "dust_gas_to_dust_gradient",
            "dust_lane_offset",
            "dust_midplane_extinction_solar",
            "dust_plane_extinction_000",
            "dust_plane_extinction_030",
            "dust_plane_extinction_060",
            "dust_plane_extinction_260",
            "dust_plane_extinction_300",
            "dust_plane_extinction_330",
            "co_dark_mass",
            "dust_gc_extinction_ks",
            "dust_polar_reddening",
            "dust_hydrogen_per_reddening_low_column",
            "dust_hydrogen_per_reddening_reddened",
            "local_bubble_shell_mass",
            "local_neutral_column_offset",
            "molecular_mass",
            "molecular_scale_length",
            "molecular_ring_peak_surface_density",
            "molecular_fwhm_solar",
            "molecular_fwhm_outer",
            "molecular_arm_contrast",
            "molecular_cloud_count",
            "molecular_mass_slope_inner",
            "molecular_mass_max_inner",
            "molecular_mass_slope_outer",
            "molecular_size_mass_exponent",
            "molecular_size_mass_norm",
            "molecular_centroid_14kpc",
            "molecular_centroid_14kpc_layer",
            "warm_ionised_mass",
            "warm_ionised_perpendicular_column",
            "warm_ionised_midplane_density_solar",
            "warm_ionised_ring_peak_density",
            "warm_ionised_filling_factor_midplane",
            "warm_ionised_filling_factor_1_25kpc",
            "warm_ionised_temperature_midplane",
            "warm_ionised_temperature_1kpc",
            "cold_atomic_temperature",
            "hot_disc_mass",
            "hot_disc_scale_height",
            "hot_disc_scale_length",
            "hot_halo_mass_50kpc",
            "hot_filling_factor_local",
            "ir_dust_temperature_inner",
            "ir_dust_temperature_solar",
            "ir_dust_temperature_outer",
            "ir_dust_power_per_hydrogen",
            "ir_dirbe_12um_per_hydrogen",
            "ir_dirbe_100um_per_hydrogen",
            "ir_dirbe_240um_per_hydrogen",
            "scattering_100um_b",
            "scattering_colour_rb",
            "scattering_share_high_latitude",
            "scattering_h_alpha_share",
            "snr_rate_per_century",
            "snr_collapse_to_thermonuclear",
            "snr_count_total",
            "snr_count_catalogue",
            "snr_diameter_geomean",
            "snr_sigma_d_slope",
            "snr_sii_halpha",
            "snr_hot_volume_share",
        ]
        .into_iter()
        .chain(inner::KEYS)
        .chain(field::KEYS)
        .chain(lines::KEYS)
        .chain(turbulence::KEYS)
        .chain(filaments::KEYS)
        .chain(pillars::KEYS)
        .chain(star_formation::KEYS)
        {
            assert!(keys.contains(&key), "{key} missing from medium rows: {keys:?}");
        }
        let (out, all) = compare(&rows, &json!({"rows": []}), &targets());
        for row in &out {
            assert!(row["citation"].is_string(), "{} has no published target", row["key"]);
        }
        assert!(all, "{out:#?}");
    }

    #[test]
    fn sector_aligned_fwhm_tracks_a_gas_warp_midplane_layer() {
        // Analytic Gaussian layer with true FWHM = 180 pc riding a 250 pc sinusoidal gas warp plus
        // a 40 pc constant vertical offset — far off z = 0.
        let true_fwhm = 180.0;
        let sigma = true_fwhm / (2.0 * sqrt(2.0 * log(2.0)));
        const SECTORS: usize = 12;
        const Z_STEP: f64 = 8.0;
        const HALF_BINS: usize = 94;
        let n_z = 2 * HALF_BINS + 1;
        let mut profiles = vec![vec![0.0_f64; n_z]; SECTORS];
        for (s, prof) in profiles.iter_mut().enumerate() {
            let phi0 = s as f64 * TAU / SECTORS as f64;
            for ip in 0..16 {
                let phi = phi0 + (ip as f64 + 0.5) * (TAU / SECTORS as f64) / 16.0;
                let z_mid = 40.0 + 250.0 * sin(phi);
                for (iz, slot) in prof.iter_mut().enumerate() {
                    let z = (iz as f64 - HALF_BINS as f64) * Z_STEP;
                    let dz = (z - z_mid) / sigma;
                    *slot += exp(-0.5 * dz * dz);
                }
            }
        }
        let measured = SectorVerticalProfile {
            profiles,
            half_bins: HALF_BINS,
            z_step: Z_STEP,
        }
        .fwhm();
        assert!(
            (measured - true_fwhm).abs() < 12.0,
            "sector-aligned FWHM on 250 pc gas-warp layer should recover ~{true_fwhm} pc, got {measured:.2} pc",
        );
    }
}
