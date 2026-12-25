//! Dust-scattered starlight from Sol (#57): the `medium` rows that pin it
//! against the dust that scatters it and the starlight that lights it.
//!
//! - b(λ) follows the optical–100 µm correlations compiled by Ienaka et al. 2013 (ApJ 767, 80,
//!   Table 3): the slope of the scattered light's I_ν against the 100 µm I_ν across the sky at
//!   high latitude, as Matsuoka et al. 2011 measured it from Pioneer 10/11 over |b| > 35°. The
//!   bake's 100 µm sky (dust heated by the grid, plus stars and galaxies) stands in for IRAS/DIRBE.
//! - The colour is b(R)/b(B), the same slopes' ratio.
//! - The high-latitude share is the scattered light over the integrated starlight at |b| > 30°.
//! - The scattered share of Hα is the scattered Hα over all Hα (the ionised gas's own lines plus
//!   the scattered light) at |b| > 30°, as Brandt & Draine 2012 measured it in SDSS sky spectra.
use crate::score::{Estimate, Row};
use gx_galaxy::{extinction::Band, model::SUN};
use gx_sky::{InfraredBand, LineBand, Request, bake, direction, frequency_width_hz, solid_angle};

const N: usize = 32;
const BANDS: [Band; 3] = [Band::LandoltB, Band::LandoltV, Band::LandoltR];

/// Least-squares slope of y on x.
fn slope(points: &[(f64, f64)]) -> f64 {
    let n = points.len() as f64;
    let (mx, my) = (points.iter().map(|p| p.0).sum::<f64>() / n, points.iter().map(|p| p.1).sum::<f64>() / n);
    points.iter().map(|p| (p.0 - mx) * (p.1 - my)).sum::<f64>() / points.iter().map(|p| (p.0 - mx).powi(2)).sum::<f64>()
}

pub fn rows(seed: u64) -> Vec<Row> {
    let mut bands: Vec<gx_sky::SkyBand> = BANDS.iter().map(|&b| b.into()).collect();
    bands.push(InfraredBand::Far100.into());
    bands.push(LineBand::HAlpha.into());
    let sky = bake(&Request { seed, observer_pc: SUN, own_system: None, bands, resolution: N, magnitude_limit: 6. });
    let scattered = sky.scattered_w_m2_sr.clone();
    let integrated = sky.into_integrated();
    let far = InfraredBand::Far100;
    let nu_100 = 299_792_458. / (far.wavelength_um() * 1e-6);
    // I_ν (W m⁻² Hz⁻¹ sr⁻¹) of the scattered light in each optical band and of the 100 µm sky.
    let i_nu = |k: usize, i: usize| f64::from(scattered[k][i]) / frequency_width_hz(BANDS[k]).unwrap();
    let i_100 = |i: usize| f64::from(integrated[3][i]) / far.log_width() / nu_100;
    let (mut blue, mut red) = (Vec::new(), Vec::new());
    let (mut scattered_v, mut stars, mut scattered_ha, mut all_ha) = (0., 0., 0., 0.);
    for i in 0..6 * N * N {
        let sin_b = direction(i, N)[2].abs();
        if sin_b > 35f64.to_radians().sin() {
            blue.push((i_100(i), i_nu(0, i)));
            red.push((i_100(i), i_nu(2, i)));
        }
        if sin_b > 30f64.to_radians().sin() {
            let w = solid_angle(i, N);
            scattered_v += f64::from(scattered[1][i]) * w;
            stars += f64::from(integrated[1][i] - scattered[1][i]) * w;
            scattered_ha += f64::from(scattered[4][i]) * w;
            all_ha += f64::from(integrated[4][i]) * w;
        }
    }
    let (b_blue, b_red) = (slope(&blue), slope(&red));
    let row = |key: &str, label: &str, v: f64| Row::new(key, label, Estimate::Value(v, 0.), 1);
    vec![
        // The ratio's denominator is the model's 100 µm emission per H, 18% below DIRBE's (pending
        // on the same follow-up): at DIRBE's value b(B) would be ~3.8.
        row("scattering_100um_b", "Scattered B light per 100 µm emission, I_ν ratio at |b| > 35° (×10⁻³)", 1e3 * b_blue)
            .pending("follow-up to #56: far-IR grain emissivity (THEMIS)"),
        // Pure scattering of the model's starlight by Draine 2003 grains gives 1.56; part of the
        // observed red excess is credited to extended red emission (Witt et al. 2008, ApJ 679,
        // 497), which Brandt & Draine 2012 bound at ≲1% of the scattered power.
        row("scattering_colour_rb", "Scattered light colour b(R)/b(B) at |b| > 35°", b_red / b_blue)
            .pending("follow-up to #57: red excess of scattered starlight (extended red emission or grains)"),
        row("scattering_share_high_latitude", "Scattered V light / starlight at |b| > 30°", scattered_v / stars),
        // The model's high-latitude Hα, direct plus scattered (0.73 R as I sin|b|), matches WHAM's
        // observed 0.68 R, but splits 60:40 instead of 81:19; b(B) runs ~2× Matsuoka's as well.
        row("scattering_h_alpha_share", "Scattered share of Hα at |b| > 30°", scattered_ha / all_ha)
            .pending("follow-up to #57: high-latitude scattered light ~2× the observed (Hα share, b(B))"),
    ]
}

#[test]
fn scattered_light_tracks_the_dust_and_starlight_as_observed() {
    let targets = serde_json::from_str(include_str!("../../../data/published_targets.json")).unwrap();
    let measured = rows(42);
    let (results, _) = crate::score::compare(&measured, &serde_json::json!({"rows":[]}), &targets);
    let outside: Vec<String> = results.iter().filter(|r| r["inside"] != true && r.get("pending").is_none()).map(|r| format!("{} = {} not in {}", r["key"], r["rust"], r["accepted"])).collect();
    assert!(outside.is_empty(), "{outside:?}");
}
