//! Ultraviolet and X-ray sky bands (#59) through the public bakes.
use gx_galaxy::{extinction::Band, model::SUN};
use gx_sky::xray::{self, Survey, XrayBand, XrayRequest};
use gx_sky::{Request, SkyBand, UltravioletBand, bake, direction, solid_angle};

const N: usize = 16;

/// Mean of a cube over latitudes and an angle from the Galactic centre in longitude (degrees).
fn mean(cube: &[f32], latitude: (f64, f64), longitude: (f64, f64)) -> f64 {
    let (mut sum, mut area) = (0., 0.);
    for (i, &v) in cube.iter().enumerate() {
        let d = direction(i, N);
        let (l, b) = (d[1].atan2(-d[0]).to_degrees().abs(), d[2].asin().to_degrees().abs());
        if (latitude.0..=latitude.1).contains(&b) && (longitude.0..=longitude.1).contains(&l) {
            sum += f64::from(v) * solid_angle(i, N);
            area += solid_angle(i, N);
        }
    }
    sum / area
}

#[test]
fn ultraviolet_bands_join_a_bake_without_changing_its_other_bands() {
    let sky = |bands: Vec<SkyBand>| bake(&Request { seed: 42, observer_pc: SUN, own_system: None, bands, resolution: N, magnitude_limit: 5. });
    let alone = sky(vec![Band::LandoltV.into()]);
    let joined = sky(vec![Band::LandoltV.into(), UltravioletBand::Fuv.into(), UltravioletBand::Nuv.into()]);
    for (a, b) in alone.diffuse_w_m2_sr[0].iter().zip(&joined.diffuse_w_m2_sr[0]) {
        assert!((a - b).abs() <= 1e-5 * a.abs(), "{a} {b}");
    }
    for k in 1..3 {
        // Dust in the plane scatters ultraviolet starlight, as GALEX sees (cosecant law).
        let scattered = &joined.scattered_w_m2_sr[k];
        assert!(mean(scattered, (0., 15.), (0., 180.)) > 3. * mean(scattered, (60., 90.), (0., 180.)));
        assert!(joined.resolved.iter().all(|s| s.flux_w_m2[k].is_finite() && s.flux_w_m2[k] >= 0.));
    }
    // Hot stars, not giants, are the brightest in FUV: none of the ten brightest is redder there
    // than an A star behind a little dust; a solar twin has FUV − V ≈ 12, a K giant more.
    let mut stars: Vec<_> = joined.resolved.iter().collect();
    stars.sort_by(|a, b| b.flux_w_m2[1].total_cmp(&a.flux_w_m2[1]));
    assert!(stars.iter().take(10).all(|s| s.apparent[1] - s.apparent_v < 3.));
}

#[test]
fn soft_x_rays_are_shadowed_in_the_plane_and_hard_ones_trace_it() {
    let sky = xray::bake(&XrayRequest { seed: 42, observer_pc: SUN, bands: XrayBand::ALL.to_vec(), resolution: N });
    assert_eq!(sky.cubes.len(), 4);
    assert!(sky.cubes.iter().flatten().all(|v| v.is_finite() && *v > 0.));
    assert!(sky.validity_pc > 0. && sky.validity_pc <= 64. / N as f64, "{} pc", sky.validity_pc);
    let hard = &sky.cubes[3];
    // The extragalactic background, 2.2×10⁻¹¹ erg s⁻¹ cm⁻² deg⁻², is about as bright as the ridge is
    // on average over a 60° × 10° box (Revnivtsev et al. 2006).
    assert!(mean(hard, (0., 5.), (0., 30.)) > 1.3 * mean(hard, (60., 90.), (0., 180.)));
    // The plane's cold gas hides the hot halo behind it at 0.25 keV. Medians, so that a few bright
    // remnants in the plane do not count.
    let median = |low: f64, high: f64| {
        let inside = |i: &usize| (low..=high).contains(&direction(*i, N)[2].asin().to_degrees().abs());
        let mut v: Vec<f32> = (0..6 * N * N).filter(inside).map(|i| sky.cubes[0][i]).collect();
        v.sort_by(f32::total_cmp);
        v[v.len() / 2]
    };
    assert!(median(60., 90.) > median(0., 5.), "{} {}", median(60., 90.), median(0., 5.));
    // The hot gas behind the disc toward the inner Galaxy: absorption takes nearly all of its
    // 0.25 keV light and a few percent of the 2–10 keV light.
    let beam = [([-1.0, 0.0, 0.0], 1e-3)];
    let through = xray::sight_lines(42, SUN, &beam, Survey::default())[0].total();
    let clear = xray::sight_lines(42, SUN, &beam, Survey { unabsorbed: true, ..Default::default() })[0].total();
    assert!(through.radiance(XrayBand::Soft025) < 0.1 * clear.radiance(XrayBand::Soft025));
    assert!(through.radiance(XrayBand::Hard) > 0.3 * clear.radiance(XrayBand::Hard));
}
