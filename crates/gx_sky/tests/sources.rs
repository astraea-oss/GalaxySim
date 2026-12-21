use gx_galaxy::{extinction::Band, model::SUN};
use gx_sky::{Request, bake};

#[test]
fn resolution_and_limit_preserve_bright_sources() {
    let mut r = Request {
        seed: 42,
        observer_pc: SUN,
        own_system: None,
        bands: vec![Band::LandoltV],
        resolution: 8,
        magnitude_limit: 5.,
    };
    let bright = bake(&r);
    r.resolution = 12;
    r.magnitude_limit = 6.5;
    let deep = bake(&r);
    let sources = |s: &gx_sky::Bake| {
        s.resolved
            .iter()
            .filter(|p| p.apparent_v < 5.)
            .map(|p| (p.direction, p.flux_v_w_m2))
            .collect::<Vec<_>>()
    };
    assert!(bright.resolved.len() > 100);
    assert!(sources(&bright) == sources(&deep));
}

#[test]
fn crossing_sixteen_pc_keeps_the_same_field_star() {
    use gx_galaxy::{neighbourhood, stellar::StellarGrid};
    let b = neighbourhood(42, 10., SUN)
        .into_iter()
        .find(|b| {
            let s = StellarGrid::get().evolve(b);
            b.group_id.is_none() && s.absolute_g.is_some_and(|g| g < 3.) && s.bp_rp.is_some()
        })
        .unwrap();
    let mut r = Request {
        seed: 42,
        observer_pc: b.position_pc,
        own_system: None,
        bands: vec![Band::LandoltV],
        resolution: 8,
        magnitude_limit: 6.,
    };
    r.observer_pc[0] += 16. - 1e-6;
    let before = bake(&r);
    r.observer_pc[0] += 2e-6;
    assert!(before.validity_pc > 2e-6);
    let after = bake(&r);
    for sky in [&before, &after] {
        let mut matches = sky
            .resolved
            .iter()
            .filter(|p| p.source == Some((b.system_id(), b.component)));
        assert_eq!(matches.next().unwrap().direction, [-1., 0., 0.]);
        assert!(matches.next().is_none());
    }
}

#[test]
fn changing_the_cut_transfers_flux_once() {
    let mut r = Request {
        seed: 42,
        observer_pc: SUN,
        own_system: None,
        bands: vec![Band::LandoltV],
        resolution: 10,
        magnitude_limit: 6.,
    };
    let deep = bake(&r);
    r.magnitude_limit = 4.;
    let shallow = bake(&r);
    let mut expected = deep.diffuse_v_w_m2_sr;
    for p in deep.resolved.into_iter().filter(|p| p.apparent_v >= 4.) {
        let i = gx_sky::index(p.direction, r.resolution);
        expected[i] += (p.flux_v_w_m2 / gx_sky::solid_angle(i, r.resolution)) as f32;
    }
    for (got, want) in shallow.diffuse_v_w_m2_sr.into_iter().zip(expected) {
        assert!((got - want).abs() < 1e-5 * want, "{got} vs {want}");
    }
}
