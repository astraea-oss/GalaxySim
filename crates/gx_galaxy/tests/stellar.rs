//! Stellar evolution between the grid's isochrones.
use gx_galaxy::Birth;
use gx_galaxy::stellar::StellarGrid;

fn birth(initial_mass: f64, age_gyr: f64, feh: f64) -> Birth {
    Birth {
        cell: [0, 0, 0],
        population: 0,
        index: 0,
        position_pc: [8000.0, 0.0, 0.0],
        initial_mass,
        age_gyr,
        feh,
        group_id: None,
        component: 0,
        system_size: 1,
        orbit: None,
        evolution: Default::default(),
    }
}

/// ∫ L dM over the stars past the main sequence (MIST phase ≥ 2) of a single-age population, per
/// unit initial mass: the giant light of an old population, which the turnoff region decides.
fn post_main_sequence_light(log_age: f64, feh: f64) -> f64 {
    let grid = StellarGrid::get();
    let age_gyr = 10f64.powf(log_age - 9.0);
    let (low, high, step) = (0.6, 1.8, 1e-5);
    let steps = ((high - low) / step) as usize;
    (0..steps)
        .filter_map(|k| {
            let star = grid.evolve(&birth(low + (k as f64 + 0.5) * step, age_gyr, feh));
            (star.phase? >= 2.0 && star.phase? < 9.0).then(|| star.luminosity.unwrap() * step)
        })
        .sum()
}

/// Between two isochrones a star must evolve through the same phases as on them: the giant light of
/// a single-age population varies smoothly in age and metallicity instead of collapsing between
/// grid points (it used to lose the red clump and AGB, and most of the giant branch).
#[test]
fn giant_light_varies_smoothly_between_isochrones() {
    // MIST grid: log age every 0.05 dex, [Fe/H] −0.5, −0.25, 0, ...
    let cases: [(&str, [(f64, f64); 2]); 3] = [
        ("age, solar", [(10.10, 0.0), (10.15, 0.0)]),
        ("age, metal-poor", [(9.90, -0.5), (9.95, -0.5)]),
        ("metallicity, 10 Gyr", [(10.0, -0.5), (10.0, -0.25)]),
    ];
    for (name, [(age_a, feh_a), (age_b, feh_b)]) in cases {
        let (a, b) = (post_main_sequence_light(age_a, feh_a), post_main_sequence_light(age_b, feh_b));
        for k in 1..5 {
            let w = k as f64 / 5.0;
            let (age, feh) = (age_a + w * (age_b - age_a), feh_a + w * (feh_b - feh_a));
            let between = post_main_sequence_light(age, feh);
            let expected = a.powf(1.0 - w) * b.powf(w);
            assert!(
                (between / expected - 1.0).abs() < 0.2,
                "{name}: giant light at log age {age:.3}, [Fe/H] {feh:.3} is {between:.3}, nodes {a:.3} and {b:.3}"
            );
        }
    }
}

/// The thin disc's age density at a height is the one `sample_age` draws from: shares of young,
/// intermediate and old stars integrated from it match the sampler's draws.
#[test]
fn thin_disc_age_weight_is_the_density_sample_age_draws_from() {
    use gx_core::rng::Rng;
    use gx_galaxy::model::{POPULATIONS, sample_age, thin_disc_age_tilt, thin_disc_age_weight};
    let (low, high) = (POPULATIONS[0].low_age, POPULATIONS[0].high_age);
    for (height, radius) in [(0.0, 8178.0), (400.0, 12000.0), (1500.0, 5000.0)] {
        let tilt = thin_disc_age_tilt(radius);
        let steps = 200_000;
        let ages: Vec<f64> = (0..=steps).map(|k| low + (high - low) * k as f64 / steps as f64).collect();
        let weights: Vec<f64> = ages.iter().map(|&a| thin_disc_age_weight(a, height, tilt)).collect();
        let below = |limit: f64| -> f64 {
            let total: f64 = weights.windows(2).map(|w| w[0] + w[1]).sum();
            let part: f64 = ages.windows(2).zip(weights.windows(2)).filter(|(a, _)| a[1] <= limit).map(|(_, w)| w[0] + w[1]).sum();
            part / total
        };
        let mut rng = Rng::keyed(1, b"age weight test", &[height as i64]);
        let draws = 400_000;
        let sampled: Vec<f64> = (0..draws).map(|_| sample_age(0, height, tilt, |_, _| rng.random())).collect();
        for limit in [0.1, 1.0, 4.0] {
            let expected = below(limit);
            let share = sampled.iter().filter(|&&a| a <= limit).count() as f64 / draws as f64;
            let sigma = (expected * (1.0 - expected) / draws as f64).sqrt();
            assert!((share - expected).abs() < 5.0 * sigma + 1e-4, "height {height}: share below {limit} Gyr {share:.4}, density gives {expected:.4}");
        }
    }
}
