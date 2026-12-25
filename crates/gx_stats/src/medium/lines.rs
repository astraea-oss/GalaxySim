//! Nebular line rows (#58): the line physics, the H II regions' and the diffuse warm ionised gas's
//! line ratios, the diffuse share of the Galaxy's Hα, and the Hα sky from Sol, against
//! `research/line-emission.md`'s targets (on branch `research/line-emission`).

use crate::score::{Estimate, Row, median};
use gx_core::units::PC_CM;
use gx_galaxy::model::SUN;
use gx_galaxy::medium::Medium;
use gx_sky::{HiiLines, LineBand, Request, bake, direction, hii_lines, line_checks, warm_ionised_lines};

#[cfg_attr(not(test), allow(dead_code))]
pub const KEYS: [&str; 26] = [
    "lines_em_per_rayleigh",
    "lines_h_alpha_h_beta",
    "lines_o_iii_doublet",
    "lines_s_ii_doublet_low_density",
    "lines_s_ii_doublet_1000",
    "lines_s_ii_doublet_10000",
    "lines_hii_n_ii_h_alpha",
    "lines_hii_s_ii_h_alpha",
    "lines_hii_o_iii_h_alpha",
    "lines_hii_temperature",
    "lines_hii_rim_contrast",
    "lines_hii_rim_bounded_over_thin",
    "lines_warm_ionised_n_ii_h_alpha",
    "lines_warm_ionised_s_ii_h_alpha_1kpc",
    "lines_warm_ionised_n_ii_rise_1kpc",
    "lines_warm_ionised_s_ii_n_ii",
    "lines_warm_ionised_s_plus_fraction",
    "lines_warm_ionised_o_iii_h_alpha",
    "lines_warm_ionised_o_iii_h_alpha_400pc",
    "lines_warm_ionised_o_iii_h_alpha_1kpc",
    "lines_warm_ionised_over_hii_o_iii",
    "lines_warm_ionised_recombinations",
    "lines_diffuse_h_alpha_share",
    "lines_sky_h_alpha_sinb",
    "lines_sky_em_sinb_log_mean",
    "lines_sky_em_sinb_log_sigma",
];

/// H II regions WHAM could study: within 3 kpc of Sol.
const NEARBY_PC: f64 = 3000.0;
/// Case B Hα photons per recombination at 10⁴ K (research L3).
const H_ALPHA_PER_RECOMBINATION: f64 = 0.45;
const H_ALPHA_PHOTON_ERG: f64 = 6.626_070_15e-27 * 2.997_924_58e10 / 6562.8e-8;

fn mean(v: impl Iterator<Item = f64>) -> f64 {
    let (s, n) = v.fold((0.0, 0.0), |(s, n), x| (s + x, n + 1.0));
    s / n
}

/// Diffuse gas at eight points around the solar circle at a height above the gas mid-plane, away
/// from the Local Bubble: the mean of a quantity.
fn solar_circle(medium: &Medium, z: f64, f: impl Fn(&gx_sky::WarmIonisedLines) -> f64) -> f64 {
    mean((0..8).map(|k| {
        let phi = std::f64::consts::TAU * (k as f64 + 0.5) / 8.0;
        let (x, y) = (SUN[0] * phi.cos(), SUN[0] * phi.sin());
        f(&warm_ionised_lines(medium, [x, y, medium.midplane_pc(x, y) + z]))
    }))
}

/// The solar neighbourhood WHAM's high-latitude sky samples: columns on a 125 pc grid within
/// 500 pc of Sol.
const NEIGHBOURHOOD_PC: f64 = 500.0;

/// Diffuse gas in vertical columns through the solar neighbourhood, both sides of the plane: the
/// mean recombinations per second per cm² of disc, and S⁺/S weighted by Hα, as line ratios along
/// sight lines measure it.
fn neighbourhood_columns(medium: &Medium) -> (f64, f64) {
    let heights: Vec<f64> = (0..80).map(|k| 25.0 * 1.06f64.powi(k)).collect();
    let step = NEIGHBOURHOOD_PC / 4.0;
    let (mut h_alpha, mut sulphur, mut columns) = (0.0, 0.0, 0.0);
    for i in -4..=4 {
        for j in -4..=4 {
            let (dx, dy) = (i as f64 * step, j as f64 * step);
            if dx.hypot(dy) > NEIGHBOURHOOD_PC {
                continue;
            }
            let (x, y) = (SUN[0] + dx, SUN[1] + dy);
            let z0 = medium.midplane_pc(x, y);
            let mut last = 0.0;
            for &z in &heights {
                let mid = 0.5 * (last + z);
                for side in [1.0, -1.0] {
                    let l = warm_ionised_lines(medium, [x, y, z0 + side * mid]);
                    let column = l.h_alpha_erg_s_cm3 * (z - last) * PC_CM;
                    h_alpha += column;
                    sulphur += column * l.s_ii_fraction;
                }
                last = z;
            }
            columns += 1.0;
        }
    }
    (h_alpha / columns / H_ALPHA_PHOTON_ERG / H_ALPHA_PER_RECOMBINATION, sulphur / h_alpha)
}

/// The diffuse gas's Hα luminosity (erg s⁻¹): its emissivity over the disc on a cylindrical grid.
fn diffuse_luminosity(medium: &Medium) -> f64 {
    const RINGS: usize = 64;
    const AZIMUTHS: usize = 32;
    let radius_step = 20_000.0 / RINGS as f64;
    let heights: Vec<f64> = (0..48).map(|k| 20.0 * 1.09f64.powi(k)).collect();
    let rings: Vec<f64> = (0..RINGS).collect::<Vec<_>>().iter().map(|&i| (i as f64 + 0.5) * radius_step).collect();
    let workers = 16;
    let parts: Vec<f64> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..workers)
            .map(|w| {
                let (rings, heights) = (&rings, &heights);
                scope.spawn(move || {
                    let mut sum = 0.0;
                    for (i, &r) in rings.iter().enumerate().skip(w).step_by(workers) {
                        let _ = i;
                        let area = std::f64::consts::TAU * r * radius_step / AZIMUTHS as f64;
                        for a in 0..AZIMUTHS {
                            let phi = std::f64::consts::TAU * (a as f64 + 0.5) / AZIMUTHS as f64;
                            let (x, y) = (r * phi.cos(), r * phi.sin());
                            let z0 = medium.midplane_pc(x, y);
                            let mut last = 0.0;
                            for &z in heights {
                                let mid = 0.5 * (last + z);
                                for side in [1.0, -1.0] {
                                    let l = warm_ionised_lines(medium, [x, y, z0 + side * mid]);
                                    sum += l.h_alpha_erg_s_cm3 * area * (z - last) * PC_CM.powi(3);
                                }
                                last = z;
                            }
                        }
                    }
                    sum
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    parts.iter().sum()
}

/// A texel of the line sky from Sol away from the plane (|b| > 10°), as observed, with the line light
/// dust scatters: sin|b|, Hα (R), and the sight line's [N II] λ6583/Hα and [S II] λ6716/Hα.
///
/// WHAM's intensities hold scattered light and no source of these rows takes it out: Haffner et al.
/// 2003 credit part of the low-latitude excess of I_Hα sin|b| to it (§5, after Wood & Reynolds 1999),
/// and neither Hill et al. 2008 (§2), who turn the same intensities into emission measures after
/// masking classical H II regions, nor Madsen et al. 2006 or Haffner et al. 1999 correct for it.
struct SkyTexel {
    sin_b: f64,
    h_alpha: f64,
    n_ii: f64,
    s_ii: f64,
}

/// [N II] λ6583's share of the doublet (PyNeb's fixed 2.94:1), and [S II] λ6716's at low density
/// (1.45:1, research L6; the diffuse gas is far below its critical densities).
const N_II_6583_SHARE: f64 = 2.94 / 3.94;
const S_II_6716_SHARE: f64 = 1.45 / 2.45;

/// What the line-sky rows wait for once they include the scattered light: the model scatters too much
/// line light, mostly H II regions' with their low [N II] and [S II].
const SCATTERED: &str = "too much scattered line light (see scattering_h_alpha_share): as observed, with scattered light, the median Hα sky rises from 0.44 to ~1.0 R and H II regions' light dilutes the diffuse gas's ratios; the gas alone is inside its range";

fn line_sky() -> Vec<SkyTexel> {
    let n = 48;
    let bands = vec![LineBand::HAlpha.into(), LineBand::NitrogenII.into(), LineBand::SulphurII.into()];
    let sky = bake(&Request { seed: super::SEED, observer_pc: SUN, own_system: None, bands, resolution: n, magnitude_limit: 6.0 });
    // W m⁻² sr⁻¹ per rayleigh at Hα (Haffner et al. 2003 §3.3.1).
    let rayleigh = 1e6 / (4.0 * std::f64::consts::PI) * H_ALPHA_PHOTON_ERG * 1e-3;
    let cube = |b: usize, i: usize| f64::from(sky.diffuse_w_m2_sr[b][i]);
    (0..6 * n * n)
        .filter_map(|i| {
            let sin_b = direction(i, n)[2].abs();
            (sin_b > 10f64.to_radians().sin() && cube(0, i) > 0.).then(|| SkyTexel {
                sin_b,
                h_alpha: cube(0, i) / rayleigh,
                n_ii: N_II_6583_SHARE * cube(1, i) / cube(0, i),
                s_ii: S_II_6716_SHARE * cube(2, i) / cube(0, i),
            })
        })
        .collect()
}

pub fn rows(medium: &Medium) -> Vec<Row> {
    let exact = |key: &str, label: &str, value: f64| Row::new(key, label, Estimate::Value(value, 0.0), 1);
    let checks = line_checks();
    let lines = hii_lines(medium);
    let regions: std::collections::HashMap<_, _> = medium.hii_regions().map(|r| (r.id, r)).collect();
    let nearby: Vec<&HiiLines> = lines
        .iter()
        .filter(|l| {
            let c = regions[&l.id].centre_pc;
            (0..3).map(|k| (c[k] - SUN[k]).powi(2)).sum::<f64>().sqrt() < NEARBY_PC
        })
        .collect();
    let hii_mean = |f: fn(&HiiLines) -> f64| median(nearby.iter().map(|l| f(l)).collect());
    let rim = |bounded: bool| median(lines.iter().filter(|l| l.radiation_bounded == bounded).map(|l| l.rim_contrast).collect());
    let shells: f64 = lines.iter().map(|l| l.h_alpha_erg_s).sum();
    let halos: f64 = lines.iter().map(|l| l.halo_h_alpha_erg_s).sum();
    let layer = diffuse_luminosity(medium);
    let (recombinations, s_plus) = neighbourhood_columns(medium);
    let wim = |z: f64, f: fn(&gx_sky::WarmIonisedLines) -> f64| solar_circle(medium, z, f);
    let sky = line_sky();
    let sky_median = |f: fn(&SkyTexel) -> f64, keep: fn(&SkyTexel) -> bool| median(sky.iter().filter(|t| keep(t)).map(f).collect());
    let log_em: Vec<f64> = sky.iter().map(|t| (2.25 * t.h_alpha * t.sin_b).log10()).collect();
    let log_mean = mean(log_em.iter().copied());
    let log_sigma = mean(log_em.iter().map(|x| (x - log_mean).powi(2))).sqrt();
    vec![
        exact("lines_em_per_rayleigh", "Emission measure per rayleigh of Hα at 8000 K (pc cm⁻⁶)", checks.emission_measure_per_rayleigh_8000k),
        exact("lines_h_alpha_h_beta", "Case B Hα/Hβ at 10⁴ K", checks.h_alpha_over_h_beta),
        exact("lines_o_iii_doublet", "[O III] λ5007/λ4959", checks.o_iii_doublet),
        exact("lines_s_ii_doublet_low_density", "[S II] λ6716/λ6731 at low density", checks.s_ii_doublet[0]),
        exact("lines_s_ii_doublet_1000", "[S II] λ6716/λ6731 at n_e = 10³ cm⁻³", checks.s_ii_doublet[1]),
        exact("lines_s_ii_doublet_10000", "[S II] λ6716/λ6731 at n_e = 10⁴ cm⁻³", checks.s_ii_doublet[2]),
        exact("lines_hii_n_ii_h_alpha", "[N II] λ6583/Hα, median H II region within 3 kpc", hii_mean(|l| l.n_ii_6583)),
        exact("lines_hii_s_ii_h_alpha", "[S II] λ6716/Hα, median H II region within 3 kpc", hii_mean(|l| l.s_ii_6716)).pending(
            "follow-up: the medium's leaky regions are wholly density bounded, so their 40% have no S⁺ zone (median 0.013); radiation-bounded regions alone give 0.09. Real leaky regions leak through holes in a radiation-bounded shell",
        ),
        exact("lines_hii_o_iii_h_alpha", "[O III] λ5007/Hα, median H II region within 3 kpc", hii_mean(|l| l.o_iii_5007)).pending(
            "the median region's stars are likely cooler than those of the regions WHAM averaged: it was at the bottom of the range (0.093) until groups near Sol were born in the catalogued clouds, which changed the regions within 3 kpc",
        ),
        exact("lines_hii_temperature", "Electron temperature, median H II region within 3 kpc (K)", hii_mean(|l| l.temperature_k)),
        exact("lines_hii_rim_contrast", "[S II]/Hα at 0.95 R over the centre, median radiation-bounded region", rim(true)),
        exact("lines_hii_rim_bounded_over_thin", "Rim contrast of radiation-bounded over density-bounded regions (medians)", rim(true) / rim(false)),
        exact("lines_warm_ionised_n_ii_h_alpha", "[N II] λ6583/Hα from Sol, median sight line at |b| > 10°", sky_median(|t| t.n_ii, |_| true)).pending(SCATTERED),
        exact("lines_warm_ionised_s_ii_h_alpha_1kpc", "[S II] λ6716/Hα from Sol, median sight line at |b| > 30°", sky_median(|t| t.s_ii, |t| t.sin_b > 0.5)).pending(SCATTERED),
        exact(
            "lines_warm_ionised_n_ii_rise_1kpc",
            "[N II]/Hα from Sol where I_Hα < 1 R over where I_Hα > 3 R (medians, |b| > 10°)",
            sky_median(|t| t.n_ii, |t| t.h_alpha < 1.0) / sky_median(|t| t.n_ii, |t| t.h_alpha > 3.0),
        )
        .pending(
            "follow-up: the line sky at |b| > 10° spans too little Hα (σ of log EM sin|b| 0.10 against 0.19); its bright sight lines are diffuse gas at the pressure-balance temperature, not H II regions and their low [N II]",
        ),
        exact("lines_warm_ionised_s_ii_n_ii", "[S II] λ6716/[N II] λ6583 from Sol, median sight line at |b| > 10°", sky_median(|t| t.s_ii / t.n_ii, |_| true)),
        exact("lines_warm_ionised_s_plus_fraction", "S⁺/S of diffuse warm ionised gas, Hα-weighted over vertical columns within 500 pc of Sol", s_plus),
        exact("lines_warm_ionised_o_iii_h_alpha", "[O III] λ5007/Hα of diffuse gas at the mid-plane, R₀", wim(0.0, |l| l.o_iii_5007)),
        exact("lines_warm_ionised_o_iii_h_alpha_400pc", "[O III] λ5007/Hα of diffuse gas 400 pc up, R₀", wim(400.0, |l| l.o_iii_5007)),
        exact("lines_warm_ionised_o_iii_h_alpha_1kpc", "[O III] λ5007/Hα of diffuse gas 1 kpc up, R₀", wim(1000.0, |l| l.o_iii_5007)),
        exact("lines_warm_ionised_over_hii_o_iii", "[O III]/Hα of diffuse mid-plane gas over the nearby H II regions'", wim(0.0, |l| l.o_iii_5007) / hii_mean(|l| l.o_iii_5007))
            .pending("both sides: the diffuse gas's 0.079 is near the top of its own range (0.03–0.09) and the H II regions' 0.195 in the lower half of theirs (0.09–0.36)"),
        exact("lines_warm_ionised_recombinations", "Recombinations in diffuse warm ionised gas per cm² of disc within 500 pc of Sol (s⁻¹)", recombinations),
        exact("lines_diffuse_h_alpha_share", "Share of the Galaxy's Hα from diffuse gas (layer and halos)", (layer + halos) / (layer + halos + shells)),
        exact("lines_sky_h_alpha_sinb", "Median I_Hα sin|b| from Sol, |b| > 10° (R, observed)", sky_median(|t| t.h_alpha * t.sin_b, |_| true)),
        exact("lines_sky_em_sinb_log_mean", "Mean log₁₀ EM sin|b| from Sol, |b| > 10° (8000 K)", log_mean)
            .pending("the diffuse layer itself is too bright: turb_warm_ionised_em_mean, which leaves out H II regions, dust and scattered light, gives 0.37 too"),
        exact("lines_sky_em_sinb_log_sigma", "Dispersion of log₁₀ EM sin|b| from Sol, |b| > 10°", log_sigma),
    ]
}
