//! The Gordon et al. 2023 extinction law through its public interface, against independent values.

use gx_galaxy::extinction::{Band, relative_extinction};

/// A(λ)/A(V) from the reference implementation, `dust_extinction` 1.7 `G23` (Gordon et al. 2023,
/// ApJ 950, 86), at R_V = 3.1 and 2.5: across the far UV, both blend zones, the optical, the near
/// infrared and both silicate features.
const REFERENCE: [(f64, f64, f64); 12] = [
    (0.0912, 6.353716, 8.846728),
    (0.15, 2.823547, 3.619807),
    (0.2175, 3.220358, 3.920731),
    (0.30, 1.870858, 2.158135),
    (0.315, 1.784004, 2.022765),
    (0.44, 1.320415, 1.395449),
    (0.55, 0.998506, 0.998205),
    (0.95, 0.438373, 0.367297),
    (1.0, 0.395680, 0.320757),
    (2.159, 0.106552, 0.071396),
    (9.7, 0.084102, 0.076963),
    (32.0, 0.028166, 0.026154),
];

#[test]
fn the_law_matches_the_reference_implementation_from_the_far_uv_to_the_mid_infrared() {
    for (wavelength, at_3_1, at_2_5) in REFERENCE {
        for (r_v, expected) in [(3.1, at_3_1), (2.5, at_2_5)] {
            let value = relative_extinction(wavelength, r_v);
            // The reference is rounded to 6 decimals.
            assert!((value - expected).abs() <= 5.000_1e-7, "λ {wavelength} µm, R_V {r_v}: {value} vs {expected}");
        }
    }
}


/// Schlafly & Finkbeiner 2011, Table 6: A_b / E(B−V)_SFD at R_V = 3.1, for the Fitzpatrick 1999 law.
const SF11: [(Band, f64); 19] = [
    (Band::LandoltU, 4.334),
    (Band::LandoltB, 3.626),
    (Band::LandoltV, 2.742),
    (Band::LandoltR, 2.169),
    (Band::LandoltI, 1.505),
    (Band::SdssU, 4.239),
    (Band::SdssG, 3.303),
    (Band::SdssR, 2.285),
    (Band::SdssI, 1.698),
    (Band::SdssZ, 1.263),
    (Band::Ps1G, 3.172),
    (Band::Ps1R, 2.271),
    (Band::Ps1I, 1.682),
    (Band::Ps1Z, 1.322),
    (Band::Ps1Y, 1.087),
    (Band::UkirtJ, 0.709),
    (Band::UkirtH, 0.449),
    (Band::UkirtK, 0.302),
    (Band::UkirtLPrime, 0.153),
];

/// SF11's coefficients are per E(B−V) on the SFD scale; true reddening is 0.884 of it, the A_B − A_V of
/// their own table (Lenz, Hensley & Doré 2017, §2).
const SFD_SCALE: f64 = 3.626 - 2.742;

#[test]
fn sf11_puts_the_reddening_scale_where_g23_does() {
    let r_v = 2.742 / SFD_SCALE;
    assert!((r_v - gx_galaxy::extinction::R_V).abs() < 0.01, "SF11 A_V/E(B−V) = {r_v}");
    let b_minus_v = Band::LandoltB.extinction_per_reddening() - Band::LandoltV.extinction_per_reddening();
    assert!((b_minus_v - 1.0).abs() < 0.03, "G23 A_B − A_V per E(B−V) = {b_minus_v}");
}

/// G23 against F99 at the same wavelengths: within 8% from U to K (G23 is 1–2% higher in U, B, V and
/// g, 4–7% higher in R, I, z and y, 6% lower in K; research notes for #40, §3). Beyond K, F99 is an
/// extrapolation that G23's mid-infrared spectra replace, so L′ is not compared.
#[test]
fn g23_band_coefficients_agree_with_sf11_to_within_the_difference_of_the_two_laws() {
    for (band, sfd) in SF11.into_iter().filter(|&(band, _)| band != Band::UkirtLPrime) {
        let expected = sfd / SFD_SCALE;
        let value = band.extinction_per_reddening();
        assert!((value / expected - 1.0).abs() < 0.08, "{band:?}: G23 {value:.4}, SF11 {expected:.4}");
    }
}

#[test]
fn landolt_b_minus_v_at_effective_wavelengths_is_slightly_more_than_the_reported_reddening() {
    // The Galactic-centre column of the medium golden fixture: A_B 20.1091 and A_V 15.2437 at the
    // bands' effective wavelengths against E(B−V) 4.8379 on G23's scale, a ratio of 1.0057.
    let column = gx_galaxy::medium::Medium::new(42).column(gx_galaxy::model::SUN, [0.0, 0.0, 0.0]);
    let band = column.extinction(Band::LandoltB) - column.extinction(Band::LandoltV);
    let ratio = band / column.reddening;
    assert!((ratio - 1.0057).abs() < 1e-4, "A_B − A_V = {ratio} E(B−V)");
}
