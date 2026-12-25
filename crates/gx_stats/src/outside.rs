//! `outside_view`: the Milky Way as an outside observer would see it face-on (seed 42).
use crate::score::{Estimate, Row};
use gx_galaxy::extinction::Band;
use gx_sky::{FaceOn, SkyBand, UltravioletBand, face_on, zero_radiance};

const BANDS: [SkyBand; 8] = [
    SkyBand::Optical(Band::LandoltU),
    SkyBand::Optical(Band::LandoltB),
    SkyBand::Optical(Band::LandoltV),
    SkyBand::Optical(Band::LandoltI),
    SkyBand::Optical(Band::TwoMassKs),
    SkyBand::Optical(Band::SdssG),
    SkyBand::Optical(Band::SdssR),
    SkyBand::Ultraviolet(UltravioletBand::Nuv),
];
const PIXEL_PC: f64 = 250.;
const HALF_WIDTH_PC: f64 = 20000.;
/// Blanton & Roweis 2007 (AJ 133, 734), Table 1: 2MASS Ks(AB) − Ks(Vega).
const KS_AB_MINUS_VEGA: f64 = 1.85;

struct View {
    face: FaceOn,
}

impl View {
    fn band(b: impl Into<SkyBand>) -> usize {
        let b = b.into();
        BANDS.iter().position(|&x| x == b).unwrap()
    }
    fn radius(&self, i: usize) -> f64 {
        let (x, y) = self.face.centre(i);
        x.hypot(y)
    }
    /// Mean radiance (with dust unless `intrinsic`) over pixels whose centre satisfies `keep`.
    fn mean(&self, b: Band, intrinsic: bool, keep: impl Fn(f64, f64) -> bool) -> f64 {
        let map = if intrinsic { &self.face.intrinsic_w_m2_sr } else { &self.face.radiance_w_m2_sr };
        let (mut sum, mut n) = (0., 0.);
        for (i, v) in map[Self::band(b)].iter().enumerate() {
            let (x, y) = self.face.centre(i);
            if keep(x, y) {
                sum += v;
                n += 1.;
            }
        }
        sum / n
    }
    fn total(&self, b: impl Into<SkyBand>, keep: impl Fn(f64, f64) -> bool) -> f64 {
        self.face.radiance_w_m2_sr[Self::band(b)]
            .iter()
            .enumerate()
            .filter(|(i, _)| {
                let (x, y) = self.face.centre(*i);
                keep(x, y)
            })
            .map(|(_, v)| v)
            .sum()
    }
    /// Face-on absolute magnitude: every pixel's flux at 10 pc.
    fn absolute(&self, b: impl Into<SkyBand>) -> f64 {
        let b = b.into();
        let flux = self.total(b, |_, _| true) * PIXEL_PC * PIXEL_PC / 100.;
        -2.5 * (flux / b.zero_flux_w_m2()).log10()
    }
    fn surface_brightness(&self, b: Band, keep: impl Fn(f64, f64) -> bool) -> f64 {
        -2.5 * (self.mean(b, false, keep) / zero_radiance(b).unwrap()).log10()
    }
    /// Exponential scale length (pc) of the ring-averaged profile from 5 to 11 kpc.
    fn scale_length(&self, b: Band) -> f64 {
        let rings: Vec<(f64, f64)> = (0..12)
            .map(|k| {
                let r0 = 5000. + 500. * k as f64;
                let r = r0 + 250.;
                (r, self.mean(b, false, |x, y| (r0..r0 + 500.).contains(&x.hypot(y))).ln())
            })
            .collect();
        let n = rings.len() as f64;
        let (mx, my) = (rings.iter().map(|p| p.0).sum::<f64>() / n, rings.iter().map(|p| p.1).sum::<f64>() / n);
        let slope = rings.iter().map(|p| (p.0 - mx) * (p.1 - my)).sum::<f64>()
            / rings.iter().map(|p| (p.0 - mx).powi(2)).sum::<f64>();
        -1. / slope
    }
    /// Azimuthal max/min of the ring brightness in 15° bins, averaged over 0.5 kpc rings at 5–9 kpc.
    fn arm_interarm(&self, b: Band) -> f64 {
        let map = &self.face.radiance_w_m2_sr[Self::band(b)];
        let ratios: Vec<f64> = (0..8)
            .map(|k| {
                let r0 = 5000. + 500. * k as f64;
                let mut bins = [(0., 0.); 24];
                for (i, v) in map.iter().enumerate() {
                    let (x, y) = self.face.centre(i);
                    if (r0..r0 + 500.).contains(&self.radius(i)) {
                        let a = (y.atan2(x).to_degrees().rem_euclid(360.) / 15.) as usize % 24;
                        bins[a].0 += v;
                        bins[a].1 += 1.;
                    }
                }
                let means = bins.iter().filter(|b| b.1 > 0.).map(|b| b.0 / b.1);
                let (lo, hi) = means.fold((f64::INFINITY, 0f64), |(lo, hi), m| (lo.min(m), hi.max(m)));
                hi / lo
            })
            .collect();
        ratios.iter().sum::<f64>() / ratios.len() as f64
    }
}

fn solar_circle(x: f64, y: f64) -> bool {
    (7500. ..8900.).contains(&x.hypot(y))
}

pub fn rows() -> Vec<Row> {
    let view = View { face: face_on(42, &BANDS, PIXEL_PC, HALF_WIDTH_PC) };
    let row = |key: &str, label: &str, v: f64| Row::new(key, label, Estimate::Value(v, 0.), 1);
    use Band::*;
    let m = |b| view.absolute(b);
    vec![
        row("outside_abs_mag_b", "Face-on M_B (Vega)", m(LandoltB)),
        row("outside_abs_mag_v", "Face-on M_V (Vega)", m(LandoltV)),
        row("outside_abs_mag_ks", "Face-on M_Ks (AB)", m(TwoMassKs) + KS_AB_MINUS_VEGA),
        row("outside_color_bv", "Integrated B − V (Vega)", m(LandoltB) - m(LandoltV)),
        row("outside_color_gr", "Integrated g − r (AB)", m(SdssG) - m(SdssR)),
        row("outside_color_uv", "Integrated U − V (Vega)", m(LandoltU) - m(LandoltV)),
        row("outside_color_nuv_r", "Integrated NUV − r (AB)", view.absolute(UltravioletBand::Nuv) - m(SdssR))
            .pending("the starlight is too blue in every colour (gx_sky's README, \"Why the starlight is too blue\"): the thin disc formed too many stars in the last billion years"),
        row("outside_scale_length_v", "Face-on V disc scale length, 5–11 kpc (kpc)", view.scale_length(LandoltV) / 1000.),
        row("outside_scale_length_ks", "Face-on Ks disc scale length, 5–11 kpc (kpc)", view.scale_length(TwoMassKs) / 1000.),
        row(
            "outside_scale_length_ratio_bk",
            "Face-on scale length ratio h_B / h_Ks",
            view.scale_length(LandoltB) / view.scale_length(TwoMassKs),
        ),
        row("outside_sb_r0_b", "Face-on μ_B at R 7.5–8.9 kpc (mag/arcsec²)", view.surface_brightness(LandoltB, solar_circle)),
        row("outside_sb_r0_v", "Face-on μ_V at R 7.5–8.9 kpc (mag/arcsec²)", view.surface_brightness(LandoltV, solar_circle)),
        row("outside_sb_r0_i", "Face-on μ_I at R 7.5–8.9 kpc (mag/arcsec²)", view.surface_brightness(LandoltI, solar_circle)),
        row("outside_arm_interarm_ks", "Face-on Ks arm/interarm ratio, R 5–9 kpc", view.arm_interarm(TwoMassKs)),
        row("outside_absorbed_fraction", "Share of stellar luminosity absorbed by dust", view.face.absorbed_fraction),
        row(
            "outside_faceon_dimming_v",
            "Face-on V dimming at R 7.5–8.9 kpc (mag)",
            -2.5 * (view.mean(LandoltV, false, solar_circle) / view.mean(LandoltV, true, solar_circle)).log10(),
        ),
        row(
            "outside_bulge_bar_share_ks",
            "Face-on Ks light share within R 2.2 kpc",
            view.total(TwoMassKs, |x, y| x.hypot(y) < 2200.) / view.total(TwoMassKs, |_, _| true),
        ),
    ]
}
