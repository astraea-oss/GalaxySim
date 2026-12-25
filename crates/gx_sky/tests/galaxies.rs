//! Other galaxies: the Local Group, catalogued dwarfs, seeded background galaxies and the
//! extragalactic background light, all dimmed by the Milky Way's dust.
use gx_galaxy::{extinction::Band, medium::{LocalGroupGalaxy, Medium}, model::SUN};
use gx_sky::{direction, index, other_galaxies, solid_angle, zero_flux_w_m2};

fn unit(d: [f64; 3]) -> [f64; 3] {
    let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    d.map(|x| x / l)
}

fn toward(from: [f64; 3], to: [f64; 3]) -> [f64; 3] {
    unit(std::array::from_fn(|k| to[k] - from[k]))
}

/// Apparent magnitude of a layer's flux within `radius_deg` of a direction.
fn magnitude(cube: &[f32], n: usize, centre: [f64; 3], radius_deg: f64, band: Band) -> f64 {
    let cos = radius_deg.to_radians().cos();
    let flux: f64 = (0..cube.len())
        .filter(|&i| {
            let d = gx_sky::direction(i, n);
            d[0] * centre[0] + d[1] * centre[1] + d[2] * centre[2] > cos
        })
        .map(|i| cube[i] as f64 * solid_angle(i, n))
        .sum();
    -2.5 * (flux / zero_flux_w_m2(band).unwrap()).log10()
}

#[test]
fn the_magellanic_clouds_and_andromeda_shine_where_they_are_from_sol() {
    let n = 128;
    let sky = other_galaxies(42, SUN, &[Band::LandoltB, Band::LandoltV], n);
    let lg = Medium::new(42);
    let lg = lg.local_group();
    // RC3 V_T = B_T − (B−V)_T, observed through the Galaxy's dust.
    for (galaxy, v_t, radius) in [
        (LocalGroupGalaxy::LargeMagellanicCloud, 0.40, 12.),
        (LocalGroupGalaxy::SmallMagellanicCloud, 2.25, 6.),
        (LocalGroupGalaxy::Andromeda, 3.44, 4.),
    ] {
        let d = toward(SUN, lg.centre_pc(galaxy));
        let v = magnitude(&sky.local_group[1], n, d, radius, Band::LandoltV);
        assert!((v - v_t).abs() < 0.4, "{galaxy:?}: V {v} against {v_t}");
        let b = magnitude(&sky.local_group[0], n, d, radius, Band::LandoltB);
        assert!((0.2..1.1).contains(&(b - v)), "{galaxy:?}: B − V {}", b - v);
    }
    // Nothing of the four far from them.
    let pole = index([0., 0., 1.], n);
    assert_eq!(sky.local_group[1][pole], 0.);
}

#[test]
fn the_local_group_is_seen_from_where_the_observer_is() {
    let n = 64;
    let observer = [0., 0., 40_000.];
    let sky = other_galaxies(42, observer, &[Band::LandoltV], n);
    let lg = Medium::new(42);
    let centre = lg.local_group().centre_pc(LocalGroupGalaxy::LargeMagellanicCloud);
    let here = index(toward(observer, centre), n);
    let from_sun = index(toward(SUN, centre), n);
    assert_ne!(here, from_sun);
    assert!(sky.local_group[0][here] > 100. * sky.local_group[0][from_sun].max(1e-30));
}

#[test]
fn the_extragalactic_background_is_dimmed_by_our_dust() {
    let n = 32;
    let sky = other_galaxies(42, SUN, &[Band::LandoltV, Band::TwoMassKs], n);
    let pole = sky.background[0][index([0., 0., 1.], n)];
    let i = index([-1., 0., 0.], n);
    let centre = sky.background[0][i];
    // A little gets through between the clouds: as much as the medium's own columns let through.
    let medium = Medium::shared(42);
    let (fine, row, column) = (32, i / n % n, i % n);
    let av = |d: [f64; 3]| medium.column(SUN, std::array::from_fn(|k| SUN[k] + 60_000. * d[k])).extinction(Band::LandoltV);
    let texel = (0..fine * fine).map(|q| direction(((i / n / n * n + row) * fine + q / fine) * n * fine + column * fine + q % fine, n * fine));
    let columns: Vec<f64> = texel.map(av).collect();
    let expected = |band: Band| {
        let through = |av: f64| 10f64.powf(-0.4 * av * band.extinction_per_reddening() / Band::LandoltV.extinction_per_reddening());
        columns.iter().map(|&a| through(a)).sum::<f64>() / columns.len() as f64 / through(av([0., 0., 1.]))
    };
    let ratio = f64::from(centre / pole);
    let v = expected(Band::LandoltV);
    assert!(pole > 0. && ratio < 0.03 && (0.6..1.7).contains(&(ratio / v)), "Galactic centre over pole {ratio:e}, through the medium {v:e}");
    // Ks sees much deeper through the dust than V.
    let ks_ratio = f64::from(sky.background[1][i] / sky.background[1][index([0., 0., 1.], n)]);
    let ks = expected(Band::TwoMassKs);
    assert!(ks_ratio > 10. * ratio && (0.6..1.7).contains(&(ks_ratio / ks)), "Galactic centre over pole {ks_ratio:e} in Ks, through the medium {ks:e}");
}

#[test]
fn catalogued_dwarfs_add_their_light() {
    let n = 128;
    let sky = other_galaxies(42, SUN, &[Band::LandoltV], n);
    let medium = Medium::new(42);
    let fornax = medium.local_group().catalogue().iter().find(|g| g.name == "Fornax").unwrap();
    let v = magnitude(&sky.dwarfs[0], n, toward(SUN, fornax.position_pc), 2., Band::LandoltV);
    // McConnachie 2012: V₀ 7.4, plus a little Galactic extinction at b = −66°.
    assert!((7.3..7.8).contains(&v), "Fornax V {v}");
}
