use gx_galaxy::{Birth, extinction::Band, model::SUN};
use gx_sky::absolute_magnitude;

fn sun() -> Birth {
    Birth {
        cell: [0; 3],
        population: 0,
        index: 0,
        position_pc: SUN,
        // MIST's 1 M☉ star is 70 K hotter than the Sun at 4.57 Gyr; 0.98 M☉ has Teff 5779 K.
        initial_mass: 0.98,
        age_gyr: 4.57,
        feh: 0.0,
        group_id: None,
        component: 0,
        system_size: 1,
        orbit: None,
        evolution: Default::default(),
    }
}

#[test]
fn a_solar_twin_has_the_suns_measured_colours() {
    let sun = sun();
    let m = |band| absolute_magnitude(&sun, band).unwrap();
    // Willmer 2018 (ApJS 236, 47): M_V = 4.81, SDSS g − r = 0.44 (AB).
    assert!((m(Band::LandoltV) - 4.81).abs() < 0.15, "M_V {}", m(Band::LandoltV));
    // Ramírez et al. 2012 (ApJ 752, 5): B − V = 0.653, U − B = 0.166, V − I_C = 0.702.
    assert!((m(Band::LandoltB) - m(Band::LandoltV) - 0.653).abs() < 0.05);
    assert!((m(Band::LandoltU) - m(Band::LandoltB) - 0.166).abs() < 0.12);
    assert!((m(Band::LandoltV) - m(Band::LandoltI) - 0.702).abs() < 0.05);
    // Casagrande et al. 2012 (ApJ 761, 16): V − Ks = 1.560.
    assert!((m(Band::LandoltV) - m(Band::TwoMassKs) - 1.560).abs() < 0.1);
    assert!((m(Band::SdssG) - m(Band::SdssR) - 0.44).abs() < 0.06);
}

#[test]
fn bands_without_a_colour_table_have_no_magnitude() {
    assert!(absolute_magnitude(&sun(), Band::Ps1Y).is_none());
}
