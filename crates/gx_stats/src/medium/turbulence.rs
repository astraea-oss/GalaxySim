//! Turbulence-statistics rows (#46): each phase's structure measured from the medium's queries the
//! way observers measure the Milky Way's, against the targets gathered in the turbulence research
//! note (`docs/research/turbulence-statistics.md` §0, issue #20).
//!
//! Computable here: molecular column-density PDFs, tails, dense-gas fractions and power spectra;
//! the atomic power spectrum, cirrus contrast and sight-line scatter; the warm ionised
//! emission-measure distribution, sight-line scatter and structure function. Not computable from a
//! density field: velocity statistics, hot-gas patchiness, and H II bubble relations (#50, #51).
//! Filaments' widths and profiles and prestellar cores are in [`super::filaments`].
//!
//! Molecular clouds are sampled by the state of their star formation, as the observers' were: the
//! nearest star-forming clouds (Taurus, Ophiuchus, Orion, Aquila) and quiescent ones (Polaris, the
//! Pipe) have different column-density tails.

use super::{atomic_sum, from_sun};
use crate::score::{Estimate, Row};
use gx_galaxy::medium::{Medium, MolecularCloud, Phase};
use gx_galaxy::model::SUN;
use libm::{cos, log, log10, sin, sqrt};
use std::f64::consts::TAU;

/// Hydrogen nuclei per cm² per magnitude of A_V: N_H/E(B−V) = 5.8×10²¹ (Bohlin et al. 1978) at
/// R_V = 3.1, as the extinction maps behind the column-density PDFs assume.
const HYDROGEN_PER_AV: f64 = 5.8e21 / 3.1;

/// A deterministic uniform deviate in [0, 1) for index `i` (splitmix64).
pub(super) fn uniform(i: u64) -> f64 {
    let mut z = i.wrapping_add(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
}

fn mean_and_deviation(values: &[f64]) -> (f64, f64) {
    let n = values.len() as f64;
    let mean = values.iter().sum::<f64>() / n;
    (mean, sqrt(values.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / n))
}

fn least_squares_slope(points: &[(f64, f64)]) -> f64 {
    super::least_squares_slope(points)
}

/// In-place radix-2 FFT of `re`, `im` (length a power of two).
fn fft(re: &mut [f64], im: &mut [f64]) {
    let n = re.len();
    let mut j = 0;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j |= bit;
        if i < j {
            re.swap(i, j);
            im.swap(i, j);
        }
    }
    let mut len = 2;
    while len <= n {
        let angle = -TAU / len as f64;
        for start in (0..n).step_by(len) {
            for k in 0..len / 2 {
                let (wr, wi) = (cos(angle * k as f64), sin(angle * k as f64));
                let (a, b) = (start + k, start + k + len / 2);
                let (tr, ti) = (re[b] * wr - im[b] * wi, re[b] * wi + im[b] * wr);
                re[b] = re[a] - tr;
                im[b] = im[a] - ti;
                re[a] += tr;
                im[a] += ti;
            }
        }
        len <<= 1;
    }
}

/// Power-law index γ of the azimuthally averaged 2D power spectrum P(k) ∝ k^γ of a square map
/// (side a power of two), apodised by a Hann window, fitted over wavenumbers `k_range` (cycles per
/// map side) in logarithmic bins.
fn power_index(map: &[f64], side: usize, k_range: (f64, f64)) -> f64 {
    let mean = map.iter().sum::<f64>() / map.len() as f64;
    let hann = |i: usize| 0.5 - 0.5 * cos(TAU * (i as f64 + 0.5) / side as f64);
    let mut re: Vec<f64> = (0..side * side).map(|p| (map[p] - mean) * hann(p / side) * hann(p % side)).collect();
    let mut im = vec![0.0; side * side];
    for row in 0..side {
        fft(&mut re[row * side..(row + 1) * side], &mut im[row * side..(row + 1) * side]);
    }
    let (mut col_re, mut col_im) = (vec![0.0; side], vec![0.0; side]);
    for c in 0..side {
        for r in 0..side {
            col_re[r] = re[r * side + c];
            col_im[r] = im[r * side + c];
        }
        fft(&mut col_re, &mut col_im);
        for r in 0..side {
            re[r * side + c] = col_re[r];
            im[r * side + c] = col_im[r];
        }
    }
    const BINS: usize = 12;
    let (lk0, lk1) = (log(k_range.0), log(k_range.1));
    let (mut power, mut count) = ([0.0; BINS], [0usize; BINS]);
    for r in 0..side {
        for c in 0..side {
            let kx = if c <= side / 2 { c as f64 } else { c as f64 - side as f64 };
            let ky = if r <= side / 2 { r as f64 } else { r as f64 - side as f64 };
            let k = sqrt(kx * kx + ky * ky);
            if k < k_range.0 || k >= k_range.1 {
                continue;
            }
            let bin = (((log(k) - lk0) / (lk1 - lk0)) * BINS as f64) as usize;
            let p = r * side + c;
            power[bin.min(BINS - 1)] += re[p] * re[p] + im[p] * im[p];
            count[bin.min(BINS - 1)] += 1;
        }
    }
    let points: Vec<(f64, f64)> = (0..BINS)
        .filter(|&b| count[b] > 0 && power[b] > 0.0)
        .map(|b| (lk0 + (b as f64 + 0.5) * (lk1 - lk0) / BINS as f64, log(power[b] / count[b] as f64)))
        .collect();
    least_squares_slope(&points)
}

/// Molecular column map (hydrogen nuclei cm⁻²) of a cloud seen along z, on square pixels centred on
/// it, with the part of each column in filaments.
struct CloudMap {
    column: Vec<f64>,
    in_filaments: Vec<f64>,
    side: usize,
}

/// Pixels per side of a cloud's map.
const MAP_SIDE: usize = 256;

impl CloudMap {
    /// A map at a resolution of `beam_pc`, or as fine as shows the whole cloud.
    fn new(medium: &Medium, cloud: &MolecularCloud, beam_pc: f64) -> CloudMap {
        let pixel_pc = (2.0 * cloud.radius_pc / MAP_SIDE as f64).max(beam_pc);
        let [cx, cy, cz] = cloud.centre_pc;
        let depth = cloud.radius_pc * 1.01;
        let at = |k: usize| (k as f64 + 0.5 - 0.5 * MAP_SIDE as f64) * pixel_pc;
        let rows = super::par_map((0..MAP_SIDE).collect(), |&row| {
            (0..MAP_SIDE)
                .map(|col| {
                    let (x, y) = (cx + at(col), cy + at(row));
                    if at(col) * at(col) + at(row) * at(row) >= cloud.radius_pc * cloud.radius_pc {
                        return (0.0, 0.0);
                    }
                    let (from, to) = ([x, y, cz - depth], [x, y, cz + depth]);
                    (medium.column(from, to).phase[Phase::Molecular], medium.filament_column(from, to))
                })
                .collect::<Vec<_>>()
        });
        let (column, in_filaments) = rows.into_iter().flatten().unzip();
        CloudMap { column, in_filaments, side: MAP_SIDE }
    }

    /// Power-spectrum index between 2 pixels and a quarter of the map (Miville-Deschênes et al. 2010).
    fn power_index(&self) -> f64 {
        power_index(&self.column, self.side, (4.0, 0.5 * self.side as f64))
    }

    /// Share of the mass in pixels of A_V above `threshold` that lies in filaments.
    fn filament_share(&self, threshold: f64) -> f64 {
        let pixels = || self.column.iter().zip(&self.in_filaments).filter(|(n, _)| **n > threshold * HYDROGEN_PER_AV);
        pixels().map(|(_, f)| f).sum::<f64>() / pixels().map(|(n, _)| n).sum::<f64>()
    }
}

/// Column-density PDF statistics of one cloud's map: the lognormal width σ_η of η = ln(N/⟨N⟩) fitted
/// over η ∈ [−0.5, 1] (Kainulainen et al. 2009), the power-law tail slope s of the log-binned PDF
/// above A_V = 2 (Lombardi et al. 2015), and the share of the cloud's mass above A_V = 7 (Könyves et
/// al. 2015). The cloud is every pixel with gas: its column falls to nothing at its edge, so the last
/// closed contour is the cloud's own boundary, with no foreground.
struct ColumnPdf {
    width: f64,
    tail_slope: f64,
    dense_share: f64,
}

impl ColumnPdf {
    fn measure(map: &[f64]) -> ColumnPdf {
        let cloud: Vec<f64> = map.iter().copied().filter(|&n| n > 0.0).collect();
        let mean = cloud.iter().sum::<f64>() / cloud.len() as f64;
        // Lognormal body: a parabola through ln(counts) in 0.1-wide η bins over [−0.5, 1].
        const BODY_BINS: usize = 15;
        let mut body = [0usize; BODY_BINS];
        for &n in &cloud {
            let eta = log(n / mean);
            if (-0.5..1.0).contains(&eta) {
                body[(((eta + 0.5) / 0.1) as usize).min(BODY_BINS - 1)] += 1;
            }
        }
        let points: Vec<(f64, f64)> =
            (0..BODY_BINS).filter(|&b| body[b] > 0).map(|b| (-0.45 + 0.1 * b as f64, log(body[b] as f64))).collect();
        let width = sqrt(-0.5 / parabola(&points)[2]);
        // Tail: dN/dlog₁₀N in 0.1 dex bins above A_V = 2, bins holding at least ten pixels.
        let threshold = 2.0 * HYDROGEN_PER_AV;
        let mut tail = vec![0usize; 40];
        for &n in &cloud {
            if n >= threshold {
                tail[((log10(n / threshold) / 0.1) as usize).min(39)] += 1;
            }
        }
        let tail_points: Vec<(f64, f64)> =
            (0..39).filter(|&b| tail[b] >= 10).map(|b| (0.1 * (b as f64 + 0.5), log10(tail[b] as f64))).collect();
        let tail_slope = if tail_points.len() >= 3 { least_squares_slope(&tail_points) } else { f64::NAN };
        let total: f64 = cloud.iter().sum();
        let dense: f64 = cloud.iter().filter(|&&n| n >= 7.0 * HYDROGEN_PER_AV).sum();
        ColumnPdf { width, tail_slope, dense_share: dense / total }
    }
}

/// The coefficients of 1, x and x² of the least-squares parabola through `points`.
pub(super) fn parabola(points: &[(f64, f64)]) -> [f64; 3] {
    let mut a = [[0.0; 3]; 3];
    let mut b = [0.0; 3];
    for &(x, y) in points {
        let basis = [1.0, x, x * x];
        for i in 0..3 {
            for j in 0..3 {
                a[i][j] += basis[i] * basis[j];
            }
            b[i] += basis[i] * y;
        }
    }
    super::solve_3x3(a, b).unwrap_or([f64::NAN; 3])
}

/// How much of a cloud is dense gas forming stars: a cloud of the most active kind, or one with next
/// to none (the least active fifth). Or any cloud, as a volume of space holds them.
#[derive(Clone, Copy, PartialEq)]
pub(super) enum Activity {
    StarForming,
    Quiescent,
    Any,
}

/// Seeded disc molecular clouds of one kind whose mass is nearest `mass_solar`, leaving out those that
/// overlap another cloud, whose maps would show both.
pub(super) fn clouds_near_mass(medium: &Medium, activity: Activity, mass_solar: f64, count: usize) -> Vec<MolecularCloud> {
    let wanted = |c: &MolecularCloud| match activity {
        Activity::StarForming => c.dense_share > 0.08,
        Activity::Quiescent => c.dense_share < 0.003,
        Activity::Any => true,
    };
    let mut clouds: Vec<MolecularCloud> =
        medium.molecular_clouds().filter(|c| !c.catalogued && !c.zone.is_some_and(gx_galaxy::medium::InnerZone::central) && wanted(c)).collect();
    clouds.sort_by(|a, b| (log(a.mass_solar / mass_solar)).abs().total_cmp(&(log(b.mass_solar / mass_solar)).abs()).then(a.id.cmp(&b.id)));
    let isolated = |c: &MolecularCloud| {
        medium.molecular_clouds().all(|o| {
            let apart: f64 = (0..3).map(|i| (o.centre_pc[i] - c.centre_pc[i]) * (o.centre_pc[i] - c.centre_pc[i])).sum();
            o.id == c.id || apart > (o.radius_pc + c.radius_pc) * (o.radius_pc + c.radius_pc)
        })
    };
    clouds.into_iter().filter(isolated).take(count).collect()
}

/// σ of log₁₀ of the mean density along sight lines from the Sun, at |b| in `latitudes` (degrees)
/// and distances in `distances` (pc), for `phase_sum` of the line's columns.
fn sightline_scatter(medium: &Medium, latitudes: (f64, f64), distances: (f64, f64), phase_sum: impl Fn(&gx_galaxy::medium::Column) -> f64 + Sync, key: u64) -> f64 {
    /// σ is known to σ/√(2 LINES), 0.002–0.003 dex, well inside the published ranges.
    const LINES: u64 = 16_384;
    let values = super::par_map((0..LINES).collect(), |&i| {
        let k = key * 1_000_000 + 4 * i;
        let l = 360.0 * uniform(k);
        let sign = if uniform(k + 1) < 0.5 { -1.0 } else { 1.0 };
        let b = sign * (latitudes.0 + (latitudes.1 - latitudes.0) * uniform(k + 2));
        let d = distances.0 + (distances.1 - distances.0) * uniform(k + 3);
        let column = medium.column(SUN, from_sun(l, b, d));
        log10(phase_sum(&column) / (d * gx_core::units::PC_CM))
    });
    mean_and_deviation(&values).1
}

/// Contrast σ/⟨E(B−V)⟩ of the dust column on 12.5° fields at high latitude (Miville-Deschênes et
/// al. 2007's σ/⟨I₁₀₀⟩, with dust column for I₁₀₀): the median over twenty fields at |b| 45–65°,
/// each sampled by 24 × 24 sight lines to 5 kpc.
fn cirrus_contrast(medium: &Medium) -> f64 {
    let mut contrasts = Vec::new();
    for (f, b0) in [45.0_f64, 55.0, 65.0, -50.0, -60.0].iter().enumerate() {
        for k in 0..4 {
            let l0 = 90.0 * k as f64 + 20.0 * f as f64;
            let mut field = Vec::new();
            for i in 0..24 {
                for j in 0..24 {
                    let b = b0 + 12.5 * ((i as f64 + 0.5) / 24.0 - 0.5);
                    let l = l0 + 12.5 * ((j as f64 + 0.5) / 24.0 - 0.5) / cos(b0.to_radians());
                    field.push(medium.column(SUN, from_sun(l, b, 5000.0)).reddening);
                }
            }
            let (mean, deviation) = mean_and_deviation(&field);
            contrasts.push(deviation / mean);
        }
    }
    contrasts.sort_by(f64::total_cmp);
    0.5 * (contrasts[9] + contrasts[10])
}

/// Density (H cm⁻³) of the diffuse warm ionised gas at a point: H II regions' bubbles and halos (#50),
/// hundreds of times denser, are taken out, as the measurements below leave them out.
fn diffuse_ionised(medium: &Medium, p: [f64; 3]) -> f64 {
    medium.sample(p, 0.0).density[Phase::WarmIonised] - medium.hii_density(p)
}

/// Hill et al. 2008's emission-measure distribution: the lognormal mean and σ of log₁₀(EM sin|b|)
/// (EM in pc cm⁻⁶) over |b| > 10°, H II regions removed, each the mean over WHAM's 1° beam. EM =
/// ∫ n_e² dl through clumps of density n/f filling f of the volume is ∫ n²/f dl, with n_e the warm
/// ionised gas's hydrogen (helium stays neutral there).
fn emission_measure(medium: &Medium) -> (f64, f64) {
    const LINES: u64 = 300;
    // Seven sight lines share a 1° beam's solid angle: its centre and a ring at 0.36°.
    const BEAM_RING: usize = 6;
    const BEAM_RING_DEG: f64 = 0.36;
    let measure = |l: f64, b: f64| {
        let (mut em, mut s, mut step) = (0.0, 0.0, 2.0);
        while s < 20_000.0 {
            let p = from_sun(l, b, s + 0.5 * step);
            let n = diffuse_ionised(medium, p);
            if n > 0.0 {
                em += n * n / medium.warm_ionised_conditions(p, n).1 * step;
            }
            s += step;
            step = (step * 1.01).min(25.0);
        }
        em
    };
    let values = super::par_map((0..LINES).collect(), |&i| {
        let k = 7_000_000 + 3 * i;
        let l = 360.0 * uniform(k);
        let sin_b = 0.1736 + (1.0 - 0.1736) * uniform(k + 1);
        let b = libm::asin(sin_b).to_degrees() * if uniform(k + 2) < 0.5 { -1.0 } else { 1.0 };
        let ring: f64 = (0..BEAM_RING)
            .map(|j| {
                let a = TAU * j as f64 / BEAM_RING as f64;
                // Close to a pole the ring's longitudes are stretched, not its size.
                measure(l + BEAM_RING_DEG * cos(a) / cos(b.to_radians()).max(0.01), b + BEAM_RING_DEG * sin(a))
            })
            .sum();
        log10((measure(l, b) + ring) / (1 + BEAM_RING) as f64 * sin_b)
    });
    mean_and_deviation(&values)
}

/// Slope of the diffuse warm ionised density structure function D(r) = ⟨(n(x + r) − n(x))²⟩ ∝ r^m
/// (Kolmogorov: m = 2/3) over 8–64 pc, between 7 and 14 kpc from the centre, where the thick disc's
/// density depends on height alone.
///
/// The power law holds only between the structure's 3.2 pc floor, below which D ∝ r², and its 512 pc
/// outer scale, near which D levels off, so the lags keep clear of both. Each short line along the plane
/// (the layer's own fall with height is not turbulence) gives every lag, so that they share their
/// scatter. D is set by a few dense clumps, hence the wide annulus: one of 2 kpc around the solar circle
/// holds only ~100 complexes, and its slope scatters by ±0.15.
fn structure_function_slope(medium: &Medium) -> f64 {
    const LINES: u64 = 120_000;
    const RADII_PC: (f64, f64) = (7000.0, 14_000.0);
    const HALF_HEIGHT_PC: f64 = 800.0;
    const STEP_PC: f64 = 8.0;
    /// Lags of 1, 2, 4 and 8 steps.
    const LAGS: usize = 4;
    const POINTS: usize = (1 << (LAGS - 1)) + 1;
    let (inner, outer) = (RADII_PC.0 * RADII_PC.0, RADII_PC.1 * RADII_PC.1);
    let lines = super::par_map((0..LINES).collect(), |&i| {
        let k = 90_000_000 + 4 * i;
        let phi = TAU * uniform(k);
        let r = sqrt(inner + (outer - inner) * uniform(k + 1));
        let (x, y) = (r * cos(phi), r * sin(phi));
        let height = HALF_HEIGHT_PC * (2.0 * uniform(k + 2) - 1.0);
        let theta = TAU * uniform(k + 3);
        let density: [f64; POINTS] = std::array::from_fn(|j| {
            let s = STEP_PC * j as f64;
            let (u, v) = (x + s * cos(theta), y + s * sin(theta));
            diffuse_ionised(medium, [u, v, medium.midplane_pc(u, v) + height])
        });
        std::array::from_fn::<f64, LAGS, _>(|lag| {
            let apart = 1 << lag;
            let squares = (apart..POINTS).map(|j| (density[j] - density[j - apart]) * (density[j] - density[j - apart]));
            squares.sum::<f64>() / (POINTS - apart) as f64
        })
    });
    let points: Vec<(f64, f64)> =
        (0..LAGS).map(|lag| (log(STEP_PC * (1 << lag) as f64), log(lines.iter().map(|d| d[lag]).sum::<f64>()))).collect();
    least_squares_slope(&points)
}

/// Face-on atomic column map, 256 × 256 pixels of 5 pc, 2.5 kpc inward of the Sun (outside the
/// catalogue's footprint), each pixel a vertical line through ±3 kpc of the mid-plane.
fn atomic_map(medium: &Medium) -> Vec<f64> {
    const SIDE: usize = 256;
    const PIXEL_PC: f64 = 5.0;
    let (cx, cy) = (SUN[0] - 2500.0, 0.0);
    super::par_map((0..SIDE * SIDE).collect(), |&p| {
        let x = cx + ((p % SIDE) as f64 + 0.5 - 0.5 * SIDE as f64) * PIXEL_PC;
        let y = cy + ((p / SIDE) as f64 + 0.5 - 0.5 * SIDE as f64) * PIXEL_PC;
        let z = medium.midplane_pc(x, y);
        atomic_sum(medium.column([x, y, z - 3000.0], [x, y, z + 3000.0]).phase)
    })
}

/// Every turbulence row's key, for the medium rows' completeness test.
#[cfg(test)]
pub const KEYS: [&str; 19] = [
    "turb_molecular_pdf_width",
    "turb_molecular_pdf_width_giant",
    "turb_molecular_pdf_tail_slope",
    "turb_molecular_pdf_tail_slope_quiescent",
    "turb_molecular_dense_share",
    "filament_mass_share",
    "filament_dense_share",
    "turb_molecular_dense_share_any",
    "filament_mass_share_any",
    "filament_dense_share_any",
    "turb_molecular_power_index",
    "turb_atomic_power_index",
    "turb_cirrus_contrast",
    "turb_atomic_sightline_scatter_low",
    "turb_atomic_sightline_scatter_high",
    "turb_warm_ionised_sightline_scatter",
    "turb_warm_ionised_em_mean",
    "turb_warm_ionised_em_width",
    "turb_warm_ionised_structure_slope",
];

fn exact(key: &str, label: &str, value: f64) -> Row {
    Row::new(key, label, Estimate::Value(value, 0.0), 1)
}

pub fn rows(medium: &Medium) -> Vec<Row> {
    let mut rows = molecular_rows(medium);
    rows.extend(diffuse_rows(medium));
    rows
}

/// The column-density statistics of molecular clouds.
pub(super) fn molecular_rows(medium: &Medium) -> Vec<Row> {
    // Nearby clouds at 0.1 pc (Kainulainen et al. 2009's sample, 10³–10⁴ M☉, 13 of its 18 forming
    // stars): seeded clouds of 5×10³ M☉ of each kind. A cloud's tail slope goes with its own mean column
    // (from −5 at a mean A_V of 0.8 to −2.7 at 1.7 in quiescent clouds), so it takes twenty to settle the
    // mean to 0.15.
    let survey = |activity, mass_solar, count, beam_pc| -> Vec<(ColumnPdf, CloudMap)> {
        let clouds = clouds_near_mass(medium, activity, mass_solar, count);
        clouds.iter().map(|cloud| CloudMap::new(medium, cloud, beam_pc)).map(|map| (ColumnPdf::measure(&map.column), map)).collect()
    };
    let mean = |clouds: &[(ColumnPdf, CloudMap)], f: &dyn Fn(&(ColumnPdf, CloudMap)) -> f64| clouds.iter().map(f).sum::<f64>() / clouds.len() as f64;
    let forming = survey(Activity::StarForming, 5.0e3, 20, 0.1);
    let quiescent = survey(Activity::Quiescent, 5.0e3, 20, 0.1);
    let width = (13.0 * mean(&forming, &|c| c.0.width) + 5.0 * mean(&quiescent, &|c| c.0.width)) / 18.0;
    // Giant molecular clouds at 0.6 pc (Kainulainen et al. 2009's Orion, Perseus, Cepheus, California).
    let giant = survey(Activity::StarForming, 1.0e5, 8, 0.6);
    // Clouds taken as they come, of the median mass of Lada, Lombardi & Alves 2010's nearby ones
    // (1.5×10⁴ M☉ with helium): the samples above leave out the many between their two kinds.
    let any = survey(Activity::Any, 1.1e4, 20, 0.2);

    vec![
        exact("turb_molecular_pdf_width", "Molecular cloud column-density PDF lognormal width σ_η at 0.1 pc", width),
        exact("turb_molecular_pdf_width_giant", "Giant molecular cloud column-density PDF lognormal width σ_η at 0.6 pc", mean(&giant, &|c| c.0.width)),
        exact("turb_molecular_pdf_tail_slope", "Star-forming cloud column-density PDF power-law tail slope above A_V 2", mean(&forming, &|c| c.0.tail_slope)),
        exact("turb_molecular_pdf_tail_slope_quiescent", "Quiescent cloud column-density PDF power-law tail slope above A_V 2", mean(&quiescent, &|c| c.0.tail_slope))
            .pending("a sample as quiet as the Polaris Flare gives the Flare's own −3.9 to 0.15, at the edge of the range; the Pipe, its other cloud (−3.0), forms stars faster than any in the sample"),
        exact("turb_molecular_dense_share", "Share of star-forming molecular cloud mass above A_V 7", mean(&forming, &|c| c.0.dense_share)),
        exact("filament_mass_share", "Share of star-forming molecular cloud mass in filaments", mean(&forming, &|c| c.1.filament_share(0.0))),
        exact("filament_dense_share", "Share of star-forming cloud gas above A_V 7.5 (N_H₂ 7×10²¹ cm⁻²) in filaments", mean(&forming, &|c| c.1.filament_share(7.5))),
        exact("turb_molecular_dense_share_any", "Share of cloud mass above A_V 7, clouds of any activity", mean(&any, &|c| c.0.dense_share)),
        exact("filament_mass_share_any", "Share of cloud mass in filaments, clouds of any activity", mean(&any, &|c| c.1.filament_share(0.0)))
            .pending("filaments follow a cloud's star formation, so clouds of middling activity have fewer than the most active ones filament_mass_share takes"),
        exact("filament_dense_share_any", "Share of gas above A_V 7.5 in filaments, clouds of any activity", {
            // Quiet clouds have no such gas to share.
            let shares: Vec<f64> = any.iter().map(|c| c.1.filament_share(7.5)).filter(|share| share.is_finite()).collect();
            shares.iter().sum::<f64>() / shares.len() as f64
        })
        .pending("in clouds of middling activity turbulent clumps likely pass A_V 7.5 without a filament in them: the most active ones have the published share (filament_dense_share)"),
        exact("turb_molecular_power_index", "Quiescent cloud 2D column power-spectrum index, 0.2–6 pc", mean(&quiescent, &|c| c.1.power_index())),
    ]
}

/// The atomic and warm ionised gas's statistics.
fn diffuse_rows(medium: &Medium) -> Vec<Row> {
    let (em_mean, em_width) = emission_measure(medium);
    let atomic = atomic_map(medium);
    vec![
        exact("turb_atomic_power_index", "Atomic column 2D power-spectrum index, face-on, 10–130 pc", power_index(&atomic, 256, (1280.0 / 130.0, 128.0)))
        .pending("cold atomic gas, built to its own measured −3.6 ± 0.2 (diffuse 21 cm; Miville-Deschênes et al. 2003), holds nearly all the power at these scales; warm atomic gas alone gives −4.1"),
        exact("turb_cirrus_contrast", "Dust column contrast σ/⟨E(B−V)⟩ on 12.5° high-latitude fields", cirrus_contrast(medium))
        .pending("smooth atomic gas: within 1.25 kpc of Sol all of it outside the catalogued clouds, which add the dust map's excess over the smooth layers but not its gaps (#48); not the Local Bubble, as the Sun's ring elsewhere gives 0.10 too"),
        exact(
            "turb_atomic_sightline_scatter_low",
            "σ of log₁₀ sight-line mean atomic density to stars at |b| < 5°",
            sightline_scatter(medium, (0.0, 5.0), (300.0, 3000.0), |c| atomic_sum(c.phase), 1),
        )
        .pending("smooth atomic gas within the catalogue's 1.25 kpc of Sol (#48); putting all other cold gas and half the warm in complexes does not raise it"),
        exact(
            "turb_atomic_sightline_scatter_high",
            "σ of log₁₀ sight-line mean atomic density to stars at |b| ≥ 5°",
            sightline_scatter(medium, (5.0, 60.0), (100.0, 1500.0), |c| atomic_sum(c.phase), 2),
        )
        .pending("smooth atomic gas near Sol (#48): the same without #46's spectra and floors; 400 sight lines had put it at 0.470 by chance"),
        exact(
            "turb_warm_ionised_sightline_scatter",
            "σ of log₁₀ sight-line mean warm ionised density to pulsars",
            sightline_scatter(medium, (0.0, 40.0), (300.0, 4000.0), |c| c.phase[Phase::WarmIonised], 3),
        )
            .pending("the arms' warm ionised gas on narrower arms, some of them 1 to 2 kpc from Sol: 0.26 at seed 43. Without the Local Arm in it the row is 0.23, still outside"),
        exact("turb_warm_ionised_em_mean", "Mean log₁₀ EM sin|b| at |b| > 10° (pc cm⁻⁶)", em_mean)
        .pending("#42's warm ionised layer: without any structure (#46) or H II regions (#50) its density and filling factor already give 0.22; 0.04 ± 0.01 (Gaensler et al. 2008) alone allows ±0.11"),
        exact("turb_warm_ionised_em_width", "σ of log₁₀ EM sin|b| at |b| > 10° (dex)", em_width)
        .pending("#46's warm ionised complexes: 0.13 without them; their share stands for a sonic Mach number of 2–3 against Hill et al.'s 1.4–2.4"),
        exact("turb_warm_ionised_structure_slope", "Warm ionised density structure-function slope, 8–64 pc", structure_function_slope(medium)),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_power_law_map_has_its_own_power_index() {
        // Plane waves with amplitudes ∝ k^−1.5 and random phases: power per mode ∝ k^−3.
        let side = 64;
        let mut map = vec![0.0; side * side];
        for kx in 1..32 {
            for ky in 0..32 {
                let k = sqrt((kx * kx + ky * ky) as f64);
                let amplitude = k.powf(-1.5);
                let phase = TAU * uniform((kx * 100 + ky) as u64);
                for r in 0..side {
                    for c in 0..side {
                        map[r * side + c] += amplitude * cos(TAU * (kx * c + ky * r) as f64 / side as f64 + phase);
                    }
                }
            }
        }
        let gamma = power_index(&map, side, (4.0, 16.0));
        assert!((gamma + 3.0).abs() < 0.3, "{gamma}");
    }

    #[test]
    fn a_lognormal_pdf_has_its_own_width() {
        // Columns exp(σ g) for a Gaussian g of unit variance from the Irwin–Hall sum.
        let sigma = 0.4;
        let map: Vec<f64> = (0..200_000u64)
            .map(|i| {
                let g = (0..12).map(|j| uniform(12 * i + j)).sum::<f64>() - 6.0;
                1e21 * libm::exp(sigma * g)
            })
            .collect();
        let pdf = ColumnPdf::measure(&map);
        assert!((pdf.width - sigma).abs() < 0.03, "{}", pdf.width);
    }
}
