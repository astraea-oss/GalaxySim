use gx_galaxy::medium::smooth_gas_warp_pc;
use gx_galaxy::model::SUN;
use gx_sky::{Starlight, point_heating_radius_pc};

#[test]
fn starlight_is_unit_at_the_sun_and_fades_outward_and_upward() {
    let s = Starlight::of(42);
    assert!((s.intensity(SUN) - 1.).abs() < 1e-6);
    let at = |r: f64, z: f64| s.intensity([r, 0., z]);
    assert!(at(4000., 0.) > at(SUN[0], 0.) && at(SUN[0], 0.) > at(12000., 0.) && at(12000., 0.) > at(16000., 0.));
    // Around the solar circle: the Sun itself may sit between young groups, where the plane is no brighter
    // than the sky above it.
    let around = |z: f64| {
        let ring = (0..36).map(|k| f64::from(k) * 10f64.to_radians()).map(|a| [SUN[0] * a.cos(), SUN[0] * a.sin()]);
        ring.map(|[x, y]| s.intensity([x, y, smooth_gas_warp_pc(x, y) + z])).sum::<f64>() / 36.
    };
    assert!(around(1500.) < 0.9 * around(0.) && around(3000.) < 0.9 * around(1500.));
    // Beyond the fine grid the coarse grid takes over smoothly.
    assert!(at(20000., 0.) > 0. && at(20000., 0.) < at(16000., 0.));
}

#[test]
fn starlight_at_the_solar_circle_streams_outward_from_the_inner_galaxy() {
    let s = Starlight::of(42);
    // Optical and near-IR light comes from the whole inner disc; the far-UV is local, from the
    // nearest young groups, and points anywhere.
    for band in 2..5 {
        let a = s.anisotropy(SUN, band);
        assert!(a[0] > 0.02, "band {band}: {a:?}");
        assert!(a.iter().map(|v| v * v).sum::<f64>() < 1.);
    }
}

#[test]
fn a_source_with_the_local_spectrum_reaches_unit_intensity_at_eleven_parsecs_per_root_luminosity() {
    // Derived from u_MMP: 11 pc × (L / 10⁵ L☉)^½ (research/dust-emission.md §3.2; 11.9 pc with
    // the 0.0912–10 µm MMP83 energy density 7.5×10⁻¹³ erg cm⁻³ of the table).
    let r = point_heating_radius_pc(1e5);
    assert!((10.5..12.5).contains(&r), "{r}");
    assert!((point_heating_radius_pc(1e7) / r - 10.).abs() < 1e-9);
}

#[test]
fn young_groups_heat_their_surroundings_and_clouds_shield_their_insides() {
    let s = Starlight::of(42);
    // A group whose own U = 1 radius is well inside the 125 pc cell (below ~45 pc the grid's cell
    // mean underestimates it).
    let g = s.young_sources().iter().find(|g| (5.0..15.0).contains(&g.heating_radius_pc)).unwrap();
    let c = g.centre_pc;
    let near = s.intensity([c[0] + 0.3 * g.heating_radius_pc, c[1], c[2]]);
    let far = s.intensity([c[0] + 400., c[1], c[2]]);
    assert!(near > 3. && near > 3. * far, "{near} {far}");
    let shielded = s.cloud_shielding().iter().copied().fold(1f64, f64::min);
    assert!(shielded < 0.8 && shielded > 0., "{shielded}");
}

#[test]
fn the_model_s_own_starlight_at_the_sun_is_near_the_observed_field() {
    // Before normalisation, against Mathis, Mezger & Panagia 1983's solar-neighbourhood field. The
    // stars are fitted to counts and colours, not to this, so a factor of two is all it promises;
    // a miscounted luminosity function shows up as several.
    let raw = Starlight::of(42).raw_solar_intensity();
    assert!((0.5..2.0).contains(&raw), "{raw}");
}

#[test]
fn starlight_keeps_fading_beyond_the_grid() {
    let s = Starlight::of(42);
    let total = |p: [f64; 3]| s.diffuse_energy_density(p).iter().sum::<f64>();
    let edge = total([0., 0., 8000.]);
    // Far from the galaxy its light falls as the inverse square, joining the grid at its edge.
    assert!((total([0., 0., 8001.]) / edge - 1.).abs() < 1e-3);
    assert!((total([0., 0., 16000.]) / edge - 0.25).abs() < 1e-3);
}
