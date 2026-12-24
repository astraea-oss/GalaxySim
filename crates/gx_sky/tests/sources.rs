use gx_galaxy::{extinction::Band, model::SUN};
use gx_sky::{Request, bake};

#[test]
fn resolution_and_limit_preserve_bright_sources() {
    let mut r = Request {
        seed: 42,
        observer_pc: SUN,
        own_system: None,
        bands: vec![Band::LandoltV.into()],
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
            .map(|p| (p.direction, p.flux_w_m2.clone()))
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
        bands: vec![Band::LandoltV.into()],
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
        bands: vec![Band::LandoltV.into()],
        resolution: 10,
        magnitude_limit: 6.,
    };
    let deep = bake(&r);
    r.magnitude_limit = 4.;
    let shallow = bake(&r);
    let mut expected = deep.diffuse_w_m2_sr[0].clone();
    for p in deep.resolved.into_iter().filter(|p| p.apparent_v >= 4.) {
        let i = gx_sky::index(p.direction, r.resolution);
        expected[i] += (p.flux_w_m2[0] / gx_sky::solid_angle(i, r.resolution)) as f32;
    }
    for (got, want) in shallow.diffuse_w_m2_sr[0].iter().copied().zip(expected) {
        assert!((got - want).abs() < 1e-5 * want, "{got} vs {want}");
    }
}

#[test]
fn exterior_validity_tracks_distance_to_the_emitting_volume() {
    let mut r = Request {
        seed: 42,
        observer_pc: [0., 0., 30000.],
        own_system: None,
        bands: vec![Band::LandoltV.into()],
        resolution: 8,
        magnitude_limit: 6.,
    };
    let face = bake(&r);
    assert!(face.resolved.is_empty());
    // Faint local halo stars also contribute to the diffuse cube.
    assert!(face.validity_pc > 0. && face.validity_pc < 64. / 8.);
    r.observer_pc = [24000., 0., 18000.];
    let oblique = bake(&r);
    assert!(oblique.resolved.is_empty());
    assert!(oblique.validity_pc > 0. && oblique.validity_pc <= 3000. / 8.);
    r.observer_pc = [0., 0., 500_000.];
    let distant = bake(&r);
    // The Milky Way's volume is 485 kpc away; the light of other galaxies can be nearer.
    assert!(distant.validity_pc > 0. && distant.validity_pc <= 485_000. / 8. + 1e-6);
}

#[test]
fn displaced_observer_excludes_the_whole_host_system() {
    let mut r = Request {
        seed: 42,
        observer_pc: SUN,
        own_system: None,
        bands: vec![Band::LandoltV.into()],
        resolution: 8,
        magnitude_limit: 6.,
    };
    let all = bake(&r);
    // Choose a multiple system so skipping just one component fails the test.
    let mut seen = std::collections::HashSet::new();
    let host = all
        .resolved
        .iter()
        .filter_map(|star| star.source)
        .map(|(system, _)| system)
        .find(|system| !seen.insert(*system))
        .expect("a nearby system with multiple visible components");
    r.own_system = Some(host);
    let excluded = bake(&r);
    let outside_host = |s: &&gx_sky::ResolvedStar| s.source.is_none_or(|(id, _)| id != host);
    assert!(excluded.resolved.len() < all.resolved.len());
    assert!(
        excluded.resolved.iter().map(|s| s.source).eq(all
            .resolved
            .iter()
            .filter(outside_host)
            .map(|s| s.source))
    );
}

#[test]
fn each_band_is_opt_in_and_leaves_the_others_unchanged() {
    let mut r = Request {
        seed: 42,
        observer_pc: SUN,
        own_system: None,
        bands: vec![Band::LandoltV.into()],
        resolution: 8,
        magnitude_limit: 4.,
    };
    let v = bake(&r);
    r.bands = vec![Band::TwoMassKs.into(), Band::LandoltB.into(), Band::LandoltV.into()];
    let three = bake(&r);
    assert_eq!(three.diffuse_w_m2_sr.len(), 3);
    assert_eq!(three.diffuse_w_m2_sr[2], v.diffuse_w_m2_sr[0]);
    // The V cut selects the same resolved stars whatever else is requested.
    assert_eq!(three.resolved.len(), v.resolved.len());
    for (a, b) in three.resolved.iter().zip(&v.resolved) {
        assert_eq!(a.flux_w_m2[2], b.flux_w_m2[0]);
        assert_eq!(a.apparent[2], a.apparent_v);
    }
    // Integrated light reddens towards the dusty Galactic centre: B − V there exceeds the poles'.
    let n = r.resolution;
    let colour = |d: [f64; 3]| {
        let i = gx_sky::index(d, n);
        let flux = |k: usize| three.diffuse_w_m2_sr[k][i] as f64 / gx_sky::zero_radiance(match r.bands[k] { gx_sky::SkyBand::Optical(b) => b, _ => unreachable!() }).unwrap();
        -2.5 * (flux(1) / flux(2)).log10()
    };
    let centre = colour([-1., 0., 0.02]);
    let pole = colour([0., 0., 1.]);
    assert!(centre > pole + 0.2, "B − V centre {centre} pole {pole}");
    assert!((0.5..1.1).contains(&pole), "polar B − V {pole}");
}

#[test]
#[should_panic(expected = "colour table")]
fn bands_without_a_colour_table_are_refused() {
    bake(&Request {
        seed: 42,
        observer_pc: SUN,
        own_system: None,
        bands: vec![Band::Ps1Y.into()],
        resolution: 4,
        magnitude_limit: 4.,
    });
}
