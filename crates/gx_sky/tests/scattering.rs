//! Scattered starlight (#57): across the sky and in reflection nebulae.
use gx_galaxy::{extinction::Band, model::SUN};
use gx_sky::{Request, Starlight, bake, direction, solid_angle};

const N: usize = 32;

fn request(observer_pc: [f64; 3], bands: Vec<gx_sky::SkyBand>) -> Request {
    Request { seed: 42, observer_pc, own_system: None, bands, resolution: N, magnitude_limit: 5. }
}

/// Galactic direction (l, b in degrees) seen from Sol.
fn galactic(l: f64, b: f64) -> [f64; 3] {
    let (l, b) = (l.to_radians(), b.to_radians());
    [-b.cos() * l.cos(), b.cos() * l.sin(), b.sin()]
}

/// Solid-angle mean of a cube over texels within `radius` degrees of a direction.
fn cap_mean(cube: &[f32], n: usize, centre: [f64; 3], radius: f64) -> f64 {
    let (mut sum, mut area) = (0., 0.);
    let cos = radius.to_radians().cos();
    for (i, &v) in cube.iter().enumerate() {
        let d = direction(i, n);
        if d[0] * centre[0] + d[1] * centre[1] + d[2] * centre[2] >= cos {
            sum += f64::from(v) * solid_angle(i, n);
            area += solid_angle(i, n);
        }
    }
    sum / area
}

#[test]
fn the_model_starlight_at_the_sun_is_close_to_the_measured_local_field() {
    // Mathis, Mezger & Panagia 1983's local field heats dust at U = 1; the model's own stars, before
    // the grid is normalised, should give about that (Draine 2011 §12.5 puts estimates within ~30%).
    let raw = Starlight::of(42).raw_solar_intensity();
    assert!((0.7..1.5).contains(&raw), "{raw}");
}

#[test]
fn scattered_light_is_blue_and_brightest_toward_the_inner_galaxy() {
    let sky = bake(&request(SUN, vec![Band::LandoltB.into(), Band::LandoltV.into()]));
    let (b, v) = (&sky.scattered_w_m2_sr[0], &sky.scattered_w_m2_sr[1]);
    assert!(v.iter().all(|&x| x >= 0.) && v.iter().any(|&x| x > 0.));
    // Forward scattering of light streaming out of the inner Galaxy: at |b| = 20° the centre
    // outshines the anticentre.
    let at = |cube: &[f32], l: f64| cap_mean(cube, N, galactic(l, 20.), 8.) + cap_mean(cube, N, galactic(l, -20.), 8.);
    assert!(at(v, 0.) > 1.5 * at(v, 180.), "{} {}", at(v, 0.), at(v, 180.));
    // Scattered light is bluer than the starlight it comes from (more dust optical depth in B).
    let total = |cube: &[f32]| cube.iter().enumerate().map(|(i, &x)| f64::from(x) * solid_angle(i, N)).sum::<f64>();
    let stars = sky.diffuse_w_m2_sr.iter().zip(&sky.scattered_w_m2_sr).map(|(d, s)| total(d) - total(s)).collect::<Vec<_>>();
    assert!(total(b) / total(v) > stars[0] / stars[1], "{} vs {}", total(b) / total(v), stars[0] / stars[1]);
}

#[test]
fn a_bright_young_group_lights_a_reflection_nebula_above_the_diffuse_glow() {
    // The young group in dusty surroundings 150–1000 pc away that sends Sol the most light.
    let starlight = Starlight::of(42);
    let distance = |c: [f64; 3]| (0..3).map(|k| (c[k] - SUN[k]).powi(2)).sum::<f64>().sqrt();
    let flux = |g: &gx_sky::YoungSource| g.luminosity_lsun[2] / distance(g.centre_pc).powi(2);
    let group = starlight
        .young_sources()
        .iter()
        .filter(|g| (150. ..1000.).contains(&distance(g.centre_pc)) && g.av_per_pc > 1e-3)
        .max_by(|a, b| flux(a).total_cmp(&flux(b)))
        .unwrap();
    let d = distance(group.centre_pc);
    let towards = std::array::from_fn(|k| (group.centre_pc[k] - SUN[k]) / d);
    let n = 64;
    let mut r = request(SUN, vec![Band::LandoltB.into()]);
    r.resolution = n;
    let sky = bake(&r);
    let b = &sky.scattered_w_m2_sr[0];
    let (on, around) = (cap_mean(b, n, towards, 2.), cap_mean(b, n, towards, 12.));
    assert!(on > 1.5 * around, "{on} {around} for a group at {d:.0} pc");
}

#[test]
fn line_light_is_scattered_too() {
    let sky = bake(&request(SUN, vec![gx_sky::LineBand::HAlpha.into()]));
    let (all, scattered) = (&sky.diffuse_w_m2_sr[0], &sky.scattered_w_m2_sr[0]);
    assert!(scattered.iter().any(|&x| x > 0.));
    assert!(all.iter().zip(scattered).all(|(&a, &s)| s >= 0. && s <= a));
}
