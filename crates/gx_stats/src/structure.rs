//! Structure rows (Python `structure_benchmark.py` and `outer_disc_flare.integrated_checks`): the
//! living-star decline from 13.5 to 14.5 kpc, stellar mass per area at 12 kpc, the density along and
//! across the bar at 12 kpc, and the bar's own length, angle, inner profile and mass, measured from the
//! model's face-on stellar surface density. Density integrals are exact; the mass per object is a
//! population synthesis (32,768 stars per population).

use crate::score::{Estimate, Row};
use gx_core::Rng;
use gx_core::rng::{draw, key};
use gx_galaxy::Birth;
use gx_galaxy::clusters::{central_formation_rate, disc_formation_rate, formation_window_myr};
use gx_galaxy::model::{
    BAR_HEIGHT_PC, BULGE_SCALES_PC, CELL_PC, DISCS, POPULATIONS, SUN, YOUNG_GROUP_AGE_GYR, bar_cos_sin, bulge_profile, densities, disk_flare_factors, halo_profile,
    initial_mass, long_bar_profile, sample_age, thin_disc_age_tilt, thin_disc_iron_offset,
};
use gx_galaxy::morphology::{BAR_COROTATION_RADIUS_PC, BAR_HALF_LENGTH_PC, disc_structure};
use gx_galaxy::stellar::{Kind, StellarGrid};
use libm::{atan2, cos, exp, floor, hypot, log, sin, sqrt};
use std::f64::consts::{PI, TAU};

/// Mean (legacy, total, living) mass per sampled object of a population at a radius.
fn population_weights(grid: &StellarGrid, population: usize, radius: f64) -> [f64; 3] {
    let mut rng = Rng::keyed(42, b"population weights", &[population as i64, radius as i64]);
    let age_key = key(42, b"bar stellar mass", &[population as i64, radius as i64]);
    let profile = POPULATIONS[population];
    let thin = population == 0;
    let tilt = if thin { thin_disc_age_tilt(radius) } else { 0.0 };
    let iron = if thin { thin_disc_iron_offset(radius) } else { 0.0 };
    let samples = 32768;
    let (mut legacy, mut total, mut living) = (0.0, 0.0, 0.0);
    for index in 0..samples {
        let height = if thin { rng.expovariate(1.0 / DISCS[0].1) } else { 0.0 };
        let age = sample_age(population, height, tilt, |stage, attempt| draw(&age_key, &[stage, &attempt.to_be_bytes()].concat(), index as u64));
        let birth = Birth {
            cell: [0, 0, 0],
            population: population as u8,
            index,
            position_pc: [radius, 0.0, height],
            initial_mass: initial_mass((index as f64 + 0.5) / samples as f64),
            age_gyr: age,
            feh: rng.gauss(profile.mean_feh + iron, profile.sigma_feh),
            group_id: None,
            component: 0,
            system_size: 1,
            orbit: None,
            evolution: Default::default(),
        };
        let star = grid.evolve(&birth);
        if star.kind == Kind::BrownDwarf {
            continue;
        }
        legacy += star.mass;
        if age < YOUNG_GROUP_AGE_GYR {
            continue; // these form in young groups in the structured galaxy
        }
        total += star.mass;
        if birth.initial_mass >= 0.1 && !matches!(star.kind, Kind::WhiteDwarf | Kind::NeutronStar | Kind::BlackHole) {
            living += star.mass;
        }
    }
    [legacy, total, living].map(|x| x / samples as f64)
}

/// (total, living) mass per unit initial mass of stars younger than the group window.
fn young_mass_fractions(grid: &StellarGrid) -> [f64; 2] {
    let masses: Vec<f64> = (0..2048).map(|i| initial_mass((i as f64 + 0.5) / 2048.0)).collect();
    let (mut total, mut living) = (0.0, 0.0);
    for age in [0.005, 0.015, 0.025] {
        for (index, &mass) in masses.iter().enumerate() {
            let birth = Birth {
                cell: [0, 0, 0],
                population: 0,
                index: index as i64,
                position_pc: SUN,
                initial_mass: mass,
                age_gyr: age,
                feh: -0.05,
                group_id: None,
                component: 0,
                system_size: 1,
                orbit: None,
                evolution: Default::default(),
            };
            let star = grid.evolve(&birth);
            if star.kind != Kind::BrownDwarf {
                total += star.mass;
            }
            if mass >= 0.1 && !matches!(star.kind, Kind::WhiteDwarf | Kind::NeutronStar | Kind::BlackHole) {
                living += star.mass;
            }
        }
    }
    let sum: f64 = masses.iter().sum();
    [total / (3.0 * sum), living / (3.0 * sum)]
}

/// Midplane densities and vertical integrals (pc) of the thin disc, thick disc and halo.
fn column_terms(radius: f64) -> [f64; 6] {
    let [thin, thick, halo, _] = densities([radius, 0.0, 0.0], false);
    let (thin_flare, thick_flare) = disk_flare_factors(radius);
    let step = 50.0;
    let depth: f64 = 2.0 * step * (0..1600).map(|i| halo_profile(radius, i as f64 * step + step / 2.0)).sum::<f64>();
    [thin, thick, halo, DISCS[0].1 * thin_flare, DISCS[1].1 * thick_flare, depth / halo_profile(radius, 0.0)]
}

fn planar_column(x: f64, y: f64, columns: [f64; 4], structured: bool) -> f64 {
    let (bc, bs) = bar_cos_sin();
    let (major, minor) = (bc * x + bs * y, -bs * x + bc * y);
    let arms = if structured { disc_structure(floor(x / CELL_PC) as i64, floor(y / CELL_PC) as i64, CELL_PC, SUN[0]).0 } else { 1.0 };
    let centre = sqrt(2.0 * PI) * BULGE_SCALES_PC.2 * bulge_profile(major, minor, 0.0) + 2.0 * BAR_HEIGHT_PC * long_bar_profile(major, minor, 0.0, None);
    columns[0] * arms + columns[1] + columns[2] + columns[3] * centre
}

fn columns(radius: f64, weights: [f64; 4]) -> [f64; 4] {
    let [thin, thick, halo, h_thin, h_thick, h_halo] = column_terms(radius);
    [2.0 * thin * h_thin * weights[0], 2.0 * thick * h_thick * weights[1], halo * h_halo * weights[2], weights[3]]
}

/// Ring-averaged mass per pc² (diffuse plus the recent young-group mass).
fn ring_mass(radius: f64, weights: [f64; 4], young: f64) -> f64 {
    let c = columns(radius, weights);
    let diffuse = (0..240).map(|i| {
        let angle = TAU * (i as f64 + 0.5) / 240.0;
        planar_column(radius * cos(angle), radius * sin(angle), c, true)
    }).sum::<f64>() / 240.0;
    diffuse + formation_window_myr() * (central_formation_rate(radius) + disc_formation_rate(radius)) * young
}

pub fn rows() -> Vec<Row> {
    let grid = StellarGrid::get();
    let fixed: Vec<[f64; 3]> = (1..4).map(|p| population_weights(grid, p, 0.0)).collect();
    let young = young_mass_fractions(grid);
    let weights = |radius: f64, which: usize| {
        let thin = population_weights(grid, 0, radius);
        [thin[which], fixed[0][which], fixed[1][which], fixed[2][which]]
    };
    let tail = 1.0 - ring_mass(14500.0, weights(14500.0, 2), young[1]) / ring_mass(13500.0, weights(13500.0, 2), young[1]);
    let total_12 = ring_mass(12000.0, weights(12000.0, 1), young[0]);
    let c = columns(12000.0, weights(12000.0, 0));
    let (bc, bs) = bar_cos_sin();
    let axis = |x: f64, y: f64| (planar_column(-x, -y, c, true) + planar_column(x, y, c, true)) / 2.0;
    let along_across = axis(bc * 12000.0, bs * 12000.0) / axis(-bs * 12000.0, bc * 12000.0);
    // Mass weights come from 32,768-star syntheses; allow 1% for their sampling noise.
    let mut rows = vec![
        Row::new("tail_decline", "Living-star density lost from 13.5 to 14.5 kpc", Estimate::Value(tail, 0.01 * tail), 1),
        Row::new("total_mass_12kpc", "Stellar mass per area at 12 kpc, including remnants", Estimate::Value(total_12, 0.01 * total_12), 1),
        Row::new("along_across_12kpc", "Density along ÷ across the bar at 12 kpc", Estimate::Value(along_across, 0.002 * along_across), 1),
    ];
    rows.extend(bar_rows(|radius| columns(radius, weights(radius, 0)), fixed[2][0]));
    rows
}

const BAR_RING_STEP_PC: f64 = 100.0;
const BAR_RINGS: usize = 70;
const BAR_AZIMUTHS: usize = 360;

/// One ring of the face-on surface density: along and across the bar (mean of opposite sides) and
/// the m=0 and m=2 Fourier terms.
struct Ring {
    radius: f64,
    along: f64,
    across: f64,
    a0: f64,
    a2: (f64, f64),
}

impl Ring {
    fn m2_relative(&self) -> f64 {
        hypot(self.a2.0, self.a2.1) / self.a0
    }
}

fn face_on_ring(radius: f64, c: [f64; 4]) -> Ring {
    let (bc, bs) = bar_cos_sin();
    let mirrored = |x: f64, y: f64| (planar_column(-x, -y, c, true) + planar_column(x, y, c, true)) / 2.0;
    let (mut a0, mut cos2, mut sin2) = (0.0, 0.0, 0.0);
    for i in 0..BAR_AZIMUTHS {
        let angle = TAU * (i as f64 + 0.5) / BAR_AZIMUTHS as f64;
        let density = planar_column(radius * cos(angle), radius * sin(angle), c, true);
        a0 += density;
        cos2 += density * cos(2.0 * angle);
        sin2 += density * sin(2.0 * angle);
    }
    let n = BAR_AZIMUTHS as f64;
    Ring {
        radius,
        along: mirrored(bc * radius, bs * radius),
        across: mirrored(-bs * radius, bc * radius),
        a0: a0 / n,
        a2: (2.0 * cos2 / n, 2.0 * sin2 / n),
    }
}

/// First radius beyond `start` where `f` falls below `level`, interpolated between rings.
fn first_below(rings: &[Ring], start: f64, level: impl Fn(&Ring) -> f64, f: impl Fn(&Ring) -> f64) -> f64 {
    for pair in rings.windows(2).filter(|p| p[0].radius >= start) {
        let (d0, d1) = (f(&pair[0]) - level(&pair[0]), f(&pair[1]) - level(&pair[1]));
        if d0 >= 0.0 && d1 < 0.0 {
            return pair[0].radius + (pair[1].radius - pair[0].radius) * d0 / (d0 - d1);
        }
    }
    f64::NAN
}

/// Bar half-length (pc) by Wegg et al. (2015) §5.2, after Athanassoula & Misiriotis (2002), on the
/// face-on density: the mean of L_m=2 (m=2 amplitude below 20% of its maximum), L_prof (major and
/// minor axis profiles within 30%) and L_mod (major − minor difference below 1/e of an exponential
/// fitted to it at 2–4 kpc). L_drop (fastest ellipticity drop) needs isophote fitting and is left out.
fn bar_half_length(rings: &[Ring]) -> f64 {
    let peak = rings.iter().max_by(|a, b| a.m2_relative().total_cmp(&b.m2_relative())).unwrap();
    let l_m2 = first_below(rings, peak.radius, |_| 0.2 * peak.m2_relative(), Ring::m2_relative);
    let l_prof = first_below(rings, 1000.0, |r| 1.3 * r.across, |r| r.along);
    let fit: Vec<(f64, f64)> =
        rings.iter().filter(|r| (2000.0..=4000.0).contains(&r.radius)).map(|r| (r.radius, log(r.along - r.across))).collect();
    let n = fit.len() as f64;
    let (mx, my) = (fit.iter().map(|p| p.0).sum::<f64>() / n, fit.iter().map(|p| p.1).sum::<f64>() / n);
    let slope = fit.iter().map(|p| (p.0 - mx) * (p.1 - my)).sum::<f64>() / fit.iter().map(|p| (p.0 - mx) * (p.0 - mx)).sum::<f64>();
    let exponential = |r: &Ring| exp(my + slope * (r.radius - mx) - 1.0);
    let l_mod = first_below(rings, 4000.0, exponential, |r| r.along - r.across);
    (l_m2 + l_prof + l_mod) / 3.0
}

/// Angle (degrees) between the Sun–centre line and the phase of the face-on m=2 mode, weighted by
/// ring area over 1–4 kpc.
fn bar_angle(rings: &[Ring]) -> f64 {
    let (c, s) = rings
        .iter()
        .filter(|r| (1000.0..=4000.0).contains(&r.radius))
        .fold((0.0, 0.0), |(c, s), r| (c + r.radius * r.a2.0, s + r.radius * r.a2.1));
    (0.5 * atan2(s, c)).to_degrees().abs()
}

/// Long-bar stellar mass (M☉): its face-on density integrated over the plane, times the exponential
/// height integral and the bulge population's mean mass per object.
fn long_bar_mass(bulge_mean_mass: f64) -> f64 {
    let (bc, bs) = bar_cos_sin();
    let step = 20.0;
    let mut sum = 0.0;
    for i in 0..700 {
        for j in 0..700 {
            let (x, y) = ((i as f64 - 349.5) * step, (j as f64 - 349.5) * step);
            sum += long_bar_profile(bc * x + bs * y, -bs * x + bc * y, 0.0, None);
        }
    }
    sum * step * step * 2.0 * BAR_HEIGHT_PC * bulge_mean_mass
}

/// The bar's length, angle, inner along ÷ across profile and mass, and the corotation consistency check.
fn bar_rows(columns_at: impl Fn(f64) -> [f64; 4], bulge_mean_mass: f64) -> Vec<Row> {
    let rings: Vec<Ring> = (1..=BAR_RINGS).map(|i| i as f64 * BAR_RING_STEP_PC).map(|r| face_on_ring(r, columns_at(r))).collect();
    let ratio_at = |radius: f64| rings.iter().find(|r| r.radius == radius).map(|r| r.along / r.across).unwrap();
    let mass = long_bar_mass(bulge_mean_mass);
    vec![
        Row::new("bar_half_length", "Bar half-length from the face-on density (kpc)", Estimate::Value(bar_half_length(&rings) / 1000.0, 0.0), 1),
        Row::new("bar_angle", "Bar angle from the Sun–centre line (°)", Estimate::Value(bar_angle(&rings), 0.0), 1),
        Row::new("bar_profile_inner_3kpc", "Surface density along ÷ across the bar at 3 kpc", Estimate::Value(ratio_at(3000.0), 0.0), 1),
        Row::new("bar_profile_inner_4kpc", "Surface density along ÷ across the bar at 4 kpc", Estimate::Value(ratio_at(4000.0), 0.0), 1),
        Row::new("bar_profile_inner_5kpc", "Surface density along ÷ across the bar at 5 kpc", Estimate::Value(ratio_at(5000.0), 0.0), 1),
        Row::new("bar_mass", "Long-bar stellar mass (M☉)", Estimate::Value(mass, 0.01 * mass), 1),
        Row::new("bar_corotation_ratio", "Corotation radius ÷ bar half-length", Estimate::Value(BAR_COROTATION_RADIUS_PC.0 / BAR_HALF_LENGTH_PC, 0.0), 1),
    ]
}
