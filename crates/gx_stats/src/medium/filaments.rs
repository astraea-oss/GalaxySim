//! Rows for **filaments** and **prestellar cores** (#47): widths and profiles measured in column across
//! the crests, as Herschel's are, and the cores' masses and places, against the targets of the
//! turbulence research note (issue #20, §1.4–1.5). Filaments' shares of a cloud's mass come from the
//! cloud maps in [`super::turbulence`].

use super::turbulence::{Activity, clouds_near_mass, parabola, uniform};
use crate::score::{Estimate, Row};
use gx_galaxy::medium::{CRITICAL_LINE_MASS, Filament, Medium, Phase};
use gx_galaxy::model::{IMF_EDGES, imf_cdf};
use libm::{cos, exp, log, log10, pow, sin, sqrt};
use std::f64::consts::{LN_10, TAU};

#[cfg(test)]
pub const KEYS: [&str; 9] = [
    "filament_width",
    "filament_plummer_index",
    "core_mass_peak",
    "core_mass_sigma",
    "core_mass_slope",
    "core_supercritical_share",
    "core_star_mass_ratio",
    "dense_gas_star_formation_rate",
    "molecular_depletion_time",
];

type Vector = [f64; 3];

fn cross(a: Vector, b: Vector) -> Vector {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn unit(a: Vector) -> Vector {
    let length = sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
    a.map(|x| x / length)
}

/// Column profiles are sampled at this many offsets either side of the crest, out to the filament's
/// edge.
const OFFSETS: i32 = 24;
/// Cuts averaged along each crest.
const CUTS: usize = 5;

/// The crest-averaged column profile across a filament, seen from a random direction square to it: the
/// molecular column at offsets k/OFFSETS of its outer radius, both sides averaged, less the
/// background at its edges, relative to the crest. None if it does not stand out by a tenth
/// (Arzoumanian et al. 2019 keep filaments of contrast above 0.3 and see fainter ones).
fn column_profile(medium: &Medium, filament: &Filament, key: u64) -> Option<Vec<f64>> {
    let mut profile = vec![0.0; OFFSETS as usize + 1];
    for cut in 0..CUTS {
        let t = 1.4 * ((cut as f64 + 0.5) / CUTS as f64 - 0.5);
        let (crest, ahead) = (filament.crest_pc(t), filament.crest_pc(t + 0.01));
        let tangent = unit([ahead[0] - crest[0], ahead[1] - crest[1], ahead[2] - crest[2]]);
        let helper = if tangent[2].abs() < 0.7 { [0.0, 0.0, 1.0] } else { [1.0, 0.0, 0.0] };
        let (a, b) = (unit(cross(tangent, helper)), unit(cross(tangent, cross(tangent, helper))));
        let turn = TAU * uniform(key * CUTS as u64 + cut as u64);
        let sight: Vector = std::array::from_fn(|i| a[i] * cos(turn) + b[i] * sin(turn));
        let across = cross(tangent, sight);
        let reach = 1.05 * filament.outer_radius_pc;
        for k in -OFFSETS..=OFFSETS {
            let offset = filament.outer_radius_pc * k as f64 / OFFSETS as f64;
            let end = |side: f64| std::array::from_fn(|i| crest[i] + offset * across[i] + side * reach * sight[i]);
            let column = medium.column(end(-1.0), end(1.0)).phase[Phase::Molecular];
            profile[k.unsigned_abs() as usize] += if k == 0 { column } else { 0.5 * column };
        }
    }
    let edge = *profile.last()?;
    let contrast = profile[0] - edge;
    (contrast > 0.1 * edge).then(|| profile.iter().map(|n| (n - edge) / contrast).collect())
}

/// Full width at which a profile sampled at even offsets up to `outer` first falls to a half.
fn half_power_width(profile: &[f64], outer: f64) -> f64 {
    let step = outer / (profile.len() - 1) as f64;
    let k = (1..profile.len()).find(|&k| profile[k] < 0.5).unwrap_or(profile.len() - 1);
    2.0 * step * (k as f64 - (0.5 - profile[k]) / (profile[k - 1] - profile[k]).max(1e-12))
}

/// Plummer index p of a column profile N ∝ (1 + b²/R²)^(−(p−1)/2) less its value at the edge, by least
/// squares over p and R (Arzoumanian et al. 2019 fit the profile and its background together).
fn plummer_index(profile: &[f64]) -> f64 {
    let last = (profile.len() - 1) as f64;
    let mut best = (f64::INFINITY, f64::NAN);
    for i in 0..=150 {
        let p = 1.5 + 0.02 * i as f64;
        for j in 1..=100 {
            let r = 0.005 * j as f64;
            let model = |x: f64| pow(1.0 + x * x / (r * r), -0.5 * (p - 1.0));
            let edge = model(1.0);
            let error: f64 = profile.iter().enumerate().map(|(k, n)| (n - (model(k as f64 / last) - edge) / (1.0 - edge)).powi(2)).sum();
            if error < best.0 {
                best = (error, p);
            }
        }
    }
    best.1
}

fn median(mut values: Vec<f64>) -> f64 {
    values.sort_by(f64::total_cmp);
    let n = values.len();
    0.5 * (values[(n - 1) / 2] + values[n / 2])
}

/// Peak (M☉) and σ (dex) of the lognormal through a mass function between two masses.
fn lognormal_fit(masses: &[f64], low: f64, high: f64) -> (f64, f64) {
    const BINS: usize = 16;
    let width = log10(high / low) / BINS as f64;
    let mut counts = [0usize; BINS];
    for &m in masses.iter().filter(|m| (low..high).contains(*m)) {
        counts[((log10(m / low) / width) as usize).min(BINS - 1)] += 1;
    }
    let points: Vec<(f64, f64)> =
        (0..BINS).filter(|&b| counts[b] > 0).map(|b| (log10(low) + (b as f64 + 0.5) * width, log(counts[b] as f64))).collect();
    let [_, b, c] = parabola(&points);
    (exp(-0.5 * b / c * LN_10), sqrt(-0.5 / c))
}

/// Slope of dN/dlog M between two masses, by maximum likelihood for a truncated power law.
fn mass_slope(masses: &[f64], low: f64, high: f64) -> f64 {
    let logs: Vec<f64> = masses.iter().filter(|m| (low..high).contains(*m)).map(|m| log(m / low)).collect();
    let (mean, span) = (logs.iter().sum::<f64>() / logs.len() as f64, log(high / low));
    // The mean of a truncated exponential, 1/x − L/(e^{xL} − 1), falls with its rate x.
    let (mut a, mut b) = (0.05, 10.0);
    for _ in 0..60 {
        let x = 0.5 * (a + b);
        if 1.0 / x - span / (exp(x * span) - 1.0) > mean { a = x } else { b = x }
    }
    -0.5 * (a + b)
}

/// Mass (M☉) at which the model's stellar mass function dN/dlog M peaks.
fn star_mass_peak() -> f64 {
    let (low, high) = (log10(IMF_EDGES[0]), log10(IMF_EDGES[7]));
    let bins = 2000;
    let at = |k: usize| pow(10.0, low + (high - low) * k as f64 / bins as f64);
    let k = (0..bins).max_by(|&a, &b| (imf_cdf(at(a + 1)) - imf_cdf(at(a))).total_cmp(&(imf_cdf(at(b + 1)) - imf_cdf(at(b))))).unwrap();
    sqrt(at(k) * at(k + 1))
}

pub fn rows(medium: &Medium) -> Vec<Row> {
    let exact = |key: &str, label: &str, value: f64, count: usize| Row::new(key, label, Estimate::Value(value, 0.0), count);

    // Widths and profiles in the nearby star-forming clouds of the turbulence rows.
    let filaments: Vec<Filament> = clouds_near_mass(medium, Activity::StarForming, 5.0e3, 5).iter().flat_map(|cloud| medium.filaments(cloud.id)).collect();
    let sample: Vec<(u64, &Filament)> = filaments.iter().step_by(4).enumerate().map(|(k, f)| (k as u64, f)).collect();
    let profiles: Vec<(f64, Vec<f64>)> = super::par_map(sample, |&(key, filament)| {
        column_profile(medium, filament, key).map(|profile| (half_power_width(&profile, filament.outer_radius_pc), profile))
    })
    .into_iter()
    .flatten()
    .collect();
    let widths: Vec<f64> = profiles.iter().map(|p| p.0).collect();
    let indices: Vec<f64> = super::par_map(profiles, |(_, profile)| plummer_index(profile));

    // Cores of star-forming clouds of a few 10⁴ M☉ (Aquila's mass), pooled for their numbers.
    let cores: Vec<(f64, f64)> = super::par_map(clouds_near_mass(medium, Activity::StarForming, 2.4e4, 60), |cloud| medium.filaments(cloud.id))
        .into_iter()
        .flatten()
        .flat_map(|f| f.cores.iter().map(|core| (core.mass_solar, f.line_mass_solar_per_pc)).collect::<Vec<_>>())
        .collect();
    let masses: Vec<f64> = cores.iter().map(|c| c.0).collect();
    // The lognormal is fitted below the power-law tail.
    let (peak, sigma) = lognormal_fit(&masses, 0.1, 1.0);
    let supercritical = cores.iter().filter(|c| c.1 >= CRITICAL_LINE_MASS).count() as f64 / cores.len() as f64;
    let rate: f64 = medium.molecular_clouds().map(|c| c.star_formation_rate).sum();
    let gas: f64 = medium.molecular_clouds().map(|c| 1.37 * c.mass_solar).sum();

    vec![
        exact("filament_width", "Median filament width, full width at half maximum in column (pc)", median(widths.clone()), widths.len()),
        exact("filament_plummer_index", "Median filament Plummer index p", median(indices), widths.len()),
        exact("core_mass_peak", "Prestellar core mass function lognormal peak (M☉)", peak, masses.len()),
        exact("core_mass_sigma", "Prestellar core mass function lognormal σ (dex)", sigma, masses.len()),
        exact("core_mass_slope", "Prestellar core mass function slope dN/dlog M, 1–5 M☉", mass_slope(&masses, 1.0, 5.0), masses.len()),
        exact("core_supercritical_share", "Share of prestellar cores on filaments above 16 M☉/pc", supercritical, masses.len()),
        exact("core_star_mass_ratio", "Peak of the stellar mass function over the peak of the core mass function", star_mass_peak() / peak, masses.len()),
        exact("dense_gas_star_formation_rate", "Star formation rate today of every molecular cloud (M☉/yr)", rate, 1),
        exact("molecular_depletion_time", "Molecular gas, helium included, over the star formation rate today (Gyr)", gas / rate / 1e9, 1)
            .pending("the measured gas over Elia et al. 2022's measured rate, which sets it by radius, is 0.46 Gyr in the molecular ring where most of the gas is; Licquia & Newman 2015's total rate would give 0.85"),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_plummer_profile_has_its_own_index_and_width() {
        for p in [1.8, 2.2, 3.0] {
            let column = |x: f64| pow(1.0 + x * x / 0.01, -0.5 * (p - 1.0));
            let edge = column(1.0);
            let profile: Vec<f64> = (0..=24).map(|k| (column(k as f64 / 24.0) - edge) / (1.0 - edge)).collect();
            assert!((plummer_index(&profile) - p).abs() < 0.05, "{p}");
            // Half of the crest less background, solved for x.
            let half = 0.1 * sqrt(pow(0.5 * (1.0 + edge), -2.0 / (p - 1.0)) - 1.0);
            assert!((half_power_width(&profile, 1.0) - 2.0 * half).abs() < 0.02);
        }
    }

    #[test]
    fn mass_functions_have_their_own_peak_width_and_slope() {
        // Quantiles of a lognormal of peak 0.6 and σ 0.5 dex by summing its density, and of M^−1.3.
        let (mut lognormal, mut tail) = (Vec::new(), Vec::new());
        for k in 0..4000 {
            let x = -2.0 + 4.0 * k as f64 / 4000.0;
            let count = (200.0 * exp(-0.5 * (x / 0.5) * (x / 0.5))) as usize;
            lognormal.extend(std::iter::repeat_n(0.6 * pow(10.0, x), count));
            tail.push(pow(1.0 - (k as f64 + 0.5) / 4000.0, -1.0 / 1.3));
        }
        let (peak, sigma) = lognormal_fit(&lognormal, 0.1, 1.0);
        assert!((peak - 0.6).abs() < 0.02 && (sigma - 0.5).abs() < 0.02, "{peak} {sigma}");
        assert!((mass_slope(&tail, 1.0, 5.0) + 1.3).abs() < 0.02);
    }
}
