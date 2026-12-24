//! The galaxy formulas against the retired Python generator's values (frozen at I5.1).

use gx_galaxy::{clusters, model, morphology, multiplicity};
use serde_json::Value;

fn golden() -> Value {
    serde_json::from_str(include_str!("golden_galaxy.json")).unwrap()
}

fn f(v: &Value) -> f64 {
    v.as_f64().unwrap()
}

fn close(label: &str, actual: f64, expected: f64, tolerance: f64) {
    let scale = expected.abs().max(1e-300);
    let ok = (actual - expected).abs() <= tolerance * scale || (actual - expected).abs() < 1e-300;
    assert!(ok, "{label}: rust {actual:e}, python {expected:e}");
}

fn vec3(v: &Value) -> [f64; 3] {
    [f(&v[0]), f(&v[1]), f(&v[2])]
}

#[test]
fn densities_match_python() {
    let g = golden();
    for row in g["densities"].as_array().unwrap() {
        let p = vec3(&row[0]);
        let d = model::densities(p, true);
        for i in 0..4 {
            close(&format!("density {i} at {p:?}"), d[i], f(&row[1][i]), 1e-9);
        }
    }
    for row in g["densities_smooth"].as_array().unwrap() {
        let p = vec3(&row[0]);
        let d = model::densities(p, false);
        for i in 0..4 {
            close(&format!("smooth density {i} at {p:?}"), d[i], f(&row[1][i]), 1e-9);
        }
    }
    for row in g["cell_bounds"].as_array().unwrap() {
        let c = [0, 1, 2].map(|i| row[0][i].as_i64().unwrap() as f64 * 16.0);
        let d = model::cell_density_bounds(c, c.map(|v| v + 16.0), true);
        for i in 0..4 {
            close(&format!("bound {i} at {c:?}"), d[i], f(&row[1][i]), 1e-9);
        }
    }
}

#[test]
fn structure_matches_python() {
    let g = golden();
    for row in g["disc_structure"].as_array().unwrap() {
        let (x, y) = (row[0][0].as_i64().unwrap(), row[0][1].as_i64().unwrap());
        let (arms, warp) = morphology::disc_structure(x, y, 16.0, model::SUN[0]);
        close("spiral contrast", arms, f(&row[1][0]), 1e-12);
        assert!((warp - f(&row[1][1])).abs() < 1e-9, "warp at {x},{y}");
    }
    for row in g["arm_distance"].as_array().unwrap() {
        let (x, y) = (f(&row[0]), f(&row[1]));
        close("arm distance", morphology::arm_distance_squared(x, y, true), f(&row[2]), 1e-9);
        close("fitted arm distance", morphology::arm_distance_squared(x, y, false), f(&row[3]), 1e-9);
    }
    for row in g["arm_excess"].as_array().unwrap() {
        let (x, y) = (f(&row[0]), f(&row[1]));
        assert!((morphology::arm_excess(x, y, 1.0) - f(&row[2])).abs() < 1e-9, "arm excess at {x},{y}");
        assert!(
            (morphology::arm_excess(x, y, morphology::GROUP_ARM_WIDTH) - f(&row[3])).abs() < 1e-9,
            "group arm excess at {x},{y}"
        );
    }
    for row in g["group_surface_density"].as_array().unwrap() {
        close("group density", clusters::group_surface_density(f(&row[0]), f(&row[1])), f(&row[2]), 1e-9);
    }
}

#[test]
fn masses_and_multiples_match_python() {
    let g = golden();
    for row in g["imf"].as_array().unwrap() {
        close("imf cdf", model::imf_cdf(f(&row[0])), f(&row[1]), 1e-12);
    }
    for row in g["initial_mass"].as_array().unwrap() {
        close("initial mass", model::initial_mass(f(&row[0])), f(&row[1]), 1e-12);
    }
    // Model 29 replaced the Python companion solver with the cascade; its keep probabilities are
    // checked against the mass function in `multiplicity::tests` instead.
    for row in g["mass_ratio_cdf"].as_array().unwrap() {
        let actual = multiplicity::mass_ratio_cdf(f(&row[0]), f(&row[1]));
        assert!((actual - f(&row[2])).abs() < 1e-12, "mass ratio cdf {row}");
    }
    for row in g["mardling_aarseth"].as_array().unwrap() {
        close("Mardling–Aarseth", multiplicity::mardling_aarseth_limit(f(&row[0]), f(&row[1])), f(&row[2]), 1e-12);
    }
}

#[test]
fn radial_profiles_match_python() {
    let g = golden();
    for row in g["radial"].as_array().unwrap() {
        let r = f(&row[0]);
        close("equivalent radius", model::disk_equivalent_radius(r), f(&row[1]), 1e-12);
        let (thin, thick) = model::disk_flare_factors(r);
        close("thin flare", thin, f(&row[2]), 1e-12);
        close("thick flare", thick, f(&row[3]), 1e-12);
        assert!((model::thin_disc_iron_offset(r) - f(&row[4])).abs() < 1e-12);
        assert!((model::thin_disc_age_tilt(r) - f(&row[5])).abs() < 1e-12);
    }
    for row in g["birthrate"].as_array().unwrap() {
        close("birthrate", model::thin_disc_birthrate(f(&row[0])), f(&row[1]), 1e-12);
        close("scale height", model::thin_disc_scale_height(f(&row[0])), f(&row[2]), 1e-12);
    }
}

/// Python's stellar evolution, except 41 rows near or past the turnoff that now interpolate between
/// isochrones at equivalent evolutionary points (re-baselined from Rust when that landed).
#[test]
fn stellar_evolution_matches_python() {
    use gx_galaxy::Birth;
    use gx_galaxy::stellar::{Kind, StellarGrid};
    let rows: Value = serde_json::from_str(include_str!("golden_stars.json")).unwrap();
    let grid = StellarGrid::get();
    let (mut kinds_differ, mut worst) = (0, (0.0f64, String::new()));
    let rows = rows.as_array().unwrap();
    for row in rows {
        let birth = Birth {
            cell: [0, 0, 0],
            population: 0,
            index: 0,
            position_pc: vec3(&row[0]),
            initial_mass: f(&row[1]),
            age_gyr: f(&row[2]),
            feh: f(&row[3]),
            group_id: None,
            component: 0,
            system_size: 1,
            orbit: None,
            evolution: Default::default(),
        };
        let star = grid.evolve(&birth);
        if star.kind != Kind::from_name(row[4].as_str().unwrap()).unwrap() {
            kinds_differ += 1;
            eprintln!("kind differs: {row} → {:?}", star.kind);
            continue;
        }
        if star.kind == Kind::WhiteDwarf {
            continue; // the remnant mass is a seeded draw, hashed differently in Rust
        }
        let values = [Some(star.mass), star.temperature, star.luminosity, star.absolute_g, star.bp_rp, star.absolute_ks, star.phase];
        for (i, value) in values.iter().enumerate() {
            let expected = row[5 + i].as_f64();
            assert_eq!(value.is_some(), expected.is_some(), "presence of value {i} for {row}");
            if let (Some(a), Some(e)) = (value, expected) {
                // Magnitudes compare absolutely, physical values relatively (tables are f32).
                let error = if (3..6).contains(&i) { (a - e).abs() } else { (a - e).abs() / e.abs().max(1e-30) };
                if error > worst.0 {
                    worst = (error, format!("value {i}: rust {a} python {e} for {row}"));
                }
            }
        }
    }
    eprintln!("worst: {:e} {}", worst.0, worst.1);
    assert!(kinds_differ <= rows.len() / 500, "{kinds_differ} kinds differ");
    assert!(worst.0 < 1e-4, "{}", worst.1);
}
