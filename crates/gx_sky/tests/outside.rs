use gx_galaxy::{extinction::Band, model::SUN};
use gx_sky::face_on;

#[test]
fn the_face_on_galaxy_is_dimmed_most_in_blue_light_and_little_at_the_sun() {
    let view = face_on(42, &[Band::LandoltB, Band::LandoltV, Band::TwoMassKs], 1000., 16000.);
    assert_eq!(view.width, 32);
    let pixel = |x: f64, y: f64| view.index(x, y).unwrap();
    let dimming = |b: usize, i: usize| -2.5 * (view.radiance_w_m2_sr[b][i] / view.intrinsic_w_m2_sr[b][i]).log10();
    for b in 0..3 {
        assert!(view.radiance_w_m2_sr[b].iter().zip(&view.intrinsic_w_m2_sr[b]).all(|(a, i)| a <= i));
    }
    let sun = pixel(SUN[0], SUN[1]);
    // Melchior et al. 2007: ~0.06 mag of face-on V dimming at the solar circle.
    assert!((0.005..0.3).contains(&dimming(1, sun)), "V dimming at the Sun {}", dimming(1, sun));
    assert!(dimming(0, sun) > dimming(1, sun) && dimming(1, sun) > 3. * dimming(2, sun));
    // The disc is brighter inside the solar circle than outside it.
    assert!(view.radiance_w_m2_sr[2][pixel(4000., 0.)] > 3. * view.radiance_w_m2_sr[2][pixel(12000., 0.)]);
    assert!(view.absorbed_fraction > 0.02 && view.absorbed_fraction < 0.6, "{}", view.absorbed_fraction);
}
