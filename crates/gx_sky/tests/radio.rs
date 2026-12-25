use gx_galaxy::medium::{Medium, Phase};
use gx_galaxy::model::SUN;
use gx_sky::radio::{CMB_TEMPERATURE_K, Emission, HI_COLUMN_PER_K_KM_S, RadioBand, RadioRequest, bake, sight_lines};
use gx_sky::{Starlight, direction, index};
use std::sync::LazyLock;

const BANDS: [RadioBand; 6] = [
    RadioBand::Hi21cm,
    RadioBand::CoJ10,
    RadioBand::Continuum408Mhz,
    RadioBand::Continuum1420Mhz,
    RadioBand::Continuum23Ghz,
    RadioBand::GAMMA,
];
/// Odd, so a row of texel centres lies on the Galactic plane.
const RESOLUTION: usize = 7;

static SKY: LazyLock<Vec<Vec<f32>>> = LazyLock::new(|| {
    bake(&RadioRequest { seed: 42, observer_pc: SUN, bands: BANDS.to_vec(), resolution: RESOLUTION }).cubes
});

/// Unit vector toward Galactic (l, b) in degrees: the Galactic centre lies along −x from the Sun
/// and l = 90° along +y.
fn galactic(l: f64, b: f64) -> [f64; 3] {
    let (l, b) = (l.to_radians(), b.to_radians());
    [-b.cos() * l.cos(), b.cos() * l.sin(), b.sin()]
}

fn value(band: usize, l: f64, b: f64) -> f64 {
    f64::from(SKY[band][index(galactic(l, b), RESOLUTION)])
}

#[test]
fn polar_21cm_is_the_optically_thin_atomic_column() {
    let medium = Medium::new(42);
    for sign in [1.0, -1.0] {
        let d = direction(index([0.0, 0.0, sign], RESOLUTION), RESOLUTION);
        let end = [SUN[0] + 200_000.0 * d[0], SUN[1] + 200_000.0 * d[1], SUN[2] + 200_000.0 * d[2]];
        let c = medium.column(SUN, end);
        let atomic = c.phase[Phase::ColdAtomic] + c.phase[Phase::WarmAtomic];
        let w = RadioBand::Hi21cm.line_k_km_s(f64::from(SKY[0][index(d, RESOLUTION)])).unwrap();
        let ratio = w * HI_COLUMN_PER_K_KM_S / atomic;
        assert!((0.9..1.02).contains(&ratio), "pole {sign}: 21 cm column / atomic column = {ratio}");
    }
}

#[test]
fn cold_gas_absorbs_21cm_toward_the_inner_galaxy() {
    let medium = Medium::new(42);
    let d = direction(index(galactic(20.0, 0.0), RESOLUTION), RESOLUTION);
    let end = [SUN[0] + 60_000.0 * d[0], SUN[1] + 60_000.0 * d[1], SUN[2] + 60_000.0 * d[2]];
    let c = medium.column(SUN, end);
    let atomic = c.phase[Phase::ColdAtomic] + c.phase[Phase::WarmAtomic];
    let w = RadioBand::Hi21cm.line_k_km_s(value(0, 20.0, 0.0)).unwrap();
    let ratio = w * HI_COLUMN_PER_K_KM_S / atomic;
    assert!(ratio < 0.97 && ratio > 0.4, "l = 20°: {ratio}");
}

#[test]
fn co_lies_in_the_inner_plane() {
    let plane = RadioBand::CoJ10.line_k_km_s(value(1, 25.0, 0.0)).unwrap();
    let pole = RadioBand::CoJ10.line_k_km_s(value(1, 0.0, 89.0)).unwrap();
    assert!(plane > 10.0, "inner-plane W_CO {plane} K km/s");
    assert!(pole < 0.1 * plane, "polar W_CO {pole} K km/s");
}

#[test]
fn continuum_temperatures_are_haslam_like_and_hold_the_microwave_background() {
    let t = |band: usize, l: f64, b: f64| BANDS[band].brightness_temperature_k(value(band, l, b)).unwrap();
    let pole = t(2, 0.0, 89.0);
    let centre = t(2, 0.0, 0.0);
    assert!((10.0..45.0).contains(&pole), "408 MHz pole {pole} K");
    assert!(centre > 5.0 * pole, "408 MHz centre {centre} K");
    // At 22.8 GHz the sky is the background plus tens of µK at the poles. The background's
    // Rayleigh–Jeans temperature there is (hν/k)/(e^{hν/kT} − 1) = 2.217 K.
    let x = 6.626_070_15e-34 * 22.8e9 / (1.380_649e-23 * CMB_TEMPERATURE_K);
    let cmb = CMB_TEMPERATURE_K * x / x.exp_m1();
    let pole23 = t(4, 0.0, 89.0) - cmb;
    assert!((5e-6..5e-4).contains(&pole23), "22.8 GHz pole above the background: {pole23} K");
    assert!(t(4, 0.0, 0.0) - cmb > 100.0 * pole23, "22.8 GHz centre");
    // The synchrotron spectrum falls: 408 MHz to 1.42 GHz index between 2.4 and 3.3 off the plane.
    let (a, b) = (t(2, 180.0, 45.0) - CMB_TEMPERATURE_K, t(3, 180.0, 45.0) - CMB_TEMPERATURE_K);
    let beta = (a / b).ln() / (1.42e9f64 / 408e6).ln();
    assert!((2.4..3.3).contains(&beta), "index {beta}");
}

#[test]
fn gamma_rays_follow_the_gas_and_cosmic_rays() {
    let plane = value(5, 20.0, 0.0);
    let anticentre = value(5, 180.0, 0.0);
    let pole = value(5, 0.0, 89.0);
    assert!(plane > anticentre && anticentre > pole && pole > 0.0, "{plane} {anticentre} {pole}");
}

#[test]
fn inverse_compton_scatters_the_starlight_grid() {
    let e = Emission::new(42);
    // At the Sun: microwave background 0.26, dust emission 0.31 and starlight 0.4–0.7 eV cm⁻³
    // (Draine 2011 Table 12.1; Mathis, Mezger & Panagia 1983's starlight is 0.47–0.54).
    let sun = e.radiation_field(SUN);
    let stars = |u: &[f64]| u[2..].iter().sum::<f64>();
    assert!((sun[0] - 0.2606).abs() < 0.002 && (sun[1] - 0.31).abs() < 1e-9, "{sun:?}");
    assert!((0.4..0.7).contains(&stars(&sun)), "{sun:?}");
    // Elsewhere it is the grid's, whose young groups make it uneven around a circle.
    let grid = Starlight::of(42);
    for p in [[4000.0, 0.0, 0.0], [0.0, -SUN[0], 0.0], [-SUN[0], 0.0, 0.0], [500.0, 0.0, 3000.0]] {
        let expected: f64 = grid.diffuse_energy_density(p).iter().sum::<f64>() / 1.602_176_634e-12;
        assert!((stars(&e.radiation_field(p)) / expected - 1.0).abs() < 1e-9);
    }
    // A brighter field scatters more: the same bubble electrons, nearer the disc's light.
    let bubble = |z: f64| e.fermi_bubbles([0.0, 0.0, z])[10] / e.medium().cosmic_rays([0.0, 0.0, z]).fermi_bubbles();
    assert!(bubble(2000.0) > 1.2 * bubble(6000.0));
}

/// Flux density (Jy) in a small beam on `(l, b)` above the same beam 1° away, at `band`.
fn beam_flux_jy(band: RadioBand, l: f64, b: f64) -> f64 {
    let omega = 1e-5;
    let request = RadioRequest { seed: 42, observer_pc: SUN, bands: vec![band], resolution: 0 };
    let v = sight_lines(&request, &[(galactic(l, b), omega), (galactic(l + 1.0, b), omega)]);
    (v[0][0] - v[1][0]) * omega / 1e-26
}

#[test]
fn supernova_remnants_shine_at_their_catalogued_flux() {
    // Cassiopeia A: Green's 2300 Jy at 1 GHz with index 0.77 is 1760 Jy at 1.42 GHz; the
    // remnants' shared index of 0.5 gives 1930. 6' across, it is a point in a 0.1° beam.
    let cas_a = beam_flux_jy(RadioBand::Continuum1420Mhz, 111.7, -2.1);
    assert!((1300.0..2200.0).contains(&cas_a), "Cas A {cas_a} Jy");
}
