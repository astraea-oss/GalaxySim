//! The X-ray and ultraviolet rows of `non_visible_bands` (#59): the sky from Sol against ROSAT's
//! soft X-ray maps, the hard X-ray Galactic ridge and GALEX's diffuse ultraviolet light.
//!
//! ROSAT and GALEX values are region means reduced offline by `gx_stats reduce-xuv`
//! ([`crate::reduce_xuv`]) with the same [`PROFILES`]. Model and survey are compared like with like:
//!
//! - **ROSAT** (Snowden et al. 1997) removed point sources down to a uniform flux, so the model
//!   leaves out stars nearer than 200 pc and remnants under 0.1°; it keeps the extragalactic
//!   background. Both means leave out what outshines ten times their region's median. The survey's charge exchange in our own heliosphere is taken off its value.
//! - **The ridge** is quoted without the extragalactic background, so the model's is left out.
//! - **GALEX** (Murthy 2014) masked every catalogued star, so the rows hold scattered starlight and
//!   the background galaxies, never direct stars.

use crate::non_visible::{HIGH, MID_OUTER, PLANE_INNER, PLANE_OUTER, Region, galactic_of, region_beams};
use crate::score::{Estimate, Row};
use gx_galaxy::model::SUN;
use gx_sky::xray::{self, Parts, XrayBand};
use gx_sky::{Request, SkyBand, UltravioletBand, bake, direction, other_galaxies, solid_angle};
use std::f64::consts::PI;

/// Toward the inner Galaxy off the plane: Loop I, the Fermi bubbles and the inner hot halo.
const MID_INNER: Region = Region { longitude: (-30.0, 30.0), latitude: (10.0, 30.0) };
const UPPER: Region = Region { longitude: (0.0, 360.0), latitude: (30.0, 50.0) };

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Map {
    /// ROSAT count rate (10⁻⁶ s⁻¹ arcmin⁻²) in a soft band.
    Rosat(XrayBand),
    /// GALEX diffuse light (photons cm⁻² s⁻¹ sr⁻¹ Å⁻¹).
    Galex(UltravioletBand),
}

pub struct Profile {
    pub key: &'static str,
    pub label: &'static str,
    pub map: Map,
    pub region: Region,
}

const fn profile(key: &'static str, label: &'static str, map: Map, region: Region) -> Profile {
    Profile { key, label, map, region }
}

const R12: Map = Map::Rosat(XrayBand::Soft025);
const R45: Map = Map::Rosat(XrayBand::Soft075);
const R67: Map = Map::Rosat(XrayBand::Soft15);
const FUV: Map = Map::Galex(UltravioletBand::Fuv);
const NUV: Map = Map::Galex(UltravioletBand::Nuv);

/// Every survey row. GALEX kept away from the plane's bright stars: regions it covered less than
/// 45% of have no row.
pub const PROFILES: [Profile; 24] = [
    profile("rosat_r12_plane_inner", "ROSAT ¼ keV (R1+R2), |l| < 30°, |b| < 5° (10⁻⁶ s⁻¹ arcmin⁻²)", R12, PLANE_INNER),
    profile("rosat_r12_plane_outer", "ROSAT ¼ keV, 150° < l < 210°, |b| < 5° (10⁻⁶ s⁻¹ arcmin⁻²)", R12, PLANE_OUTER),
    profile("rosat_r12_mid_inner", "ROSAT ¼ keV, |l| < 30°, 10° < |b| < 30° (10⁻⁶ s⁻¹ arcmin⁻²)", R12, MID_INNER),
    profile("rosat_r12_mid_outer", "ROSAT ¼ keV, 90° < l < 270°, 10° < |b| < 30° (10⁻⁶ s⁻¹ arcmin⁻²)", R12, MID_OUTER),
    profile("rosat_r12_high", "ROSAT ¼ keV, |b| > 50° (10⁻⁶ s⁻¹ arcmin⁻²)", R12, HIGH),
    profile("rosat_r45_plane_inner", "ROSAT ¾ keV (R4+R5), |l| < 30°, |b| < 5° (10⁻⁶ s⁻¹ arcmin⁻²)", R45, PLANE_INNER),
    profile("rosat_r45_plane_outer", "ROSAT ¾ keV, 150° < l < 210°, |b| < 5° (10⁻⁶ s⁻¹ arcmin⁻²)", R45, PLANE_OUTER),
    profile("rosat_r45_mid_inner", "ROSAT ¾ keV, |l| < 30°, 10° < |b| < 30° (10⁻⁶ s⁻¹ arcmin⁻²)", R45, MID_INNER),
    profile("rosat_r45_mid_outer", "ROSAT ¾ keV, 90° < l < 270°, 10° < |b| < 30° (10⁻⁶ s⁻¹ arcmin⁻²)", R45, MID_OUTER),
    profile("rosat_r45_high", "ROSAT ¾ keV, |b| > 50° (10⁻⁶ s⁻¹ arcmin⁻²)", R45, HIGH),
    profile("rosat_r67_plane_inner", "ROSAT 1.5 keV (R6+R7), |l| < 30°, |b| < 5° (10⁻⁶ s⁻¹ arcmin⁻²)", R67, PLANE_INNER),
    profile("rosat_r67_plane_outer", "ROSAT 1.5 keV, 150° < l < 210°, |b| < 5° (10⁻⁶ s⁻¹ arcmin⁻²)", R67, PLANE_OUTER),
    profile("rosat_r67_mid_inner", "ROSAT 1.5 keV, |l| < 30°, 10° < |b| < 30° (10⁻⁶ s⁻¹ arcmin⁻²)", R67, MID_INNER),
    profile("rosat_r67_mid_outer", "ROSAT 1.5 keV, 90° < l < 270°, 10° < |b| < 30° (10⁻⁶ s⁻¹ arcmin⁻²)", R67, MID_OUTER),
    profile("rosat_r67_high", "ROSAT 1.5 keV, |b| > 50° (10⁻⁶ s⁻¹ arcmin⁻²)", R67, HIGH),
    profile("galex_fuv_mid_inner", "GALEX diffuse FUV, |l| < 30°, 10° < |b| < 30° (ph cm⁻² s⁻¹ sr⁻¹ Å⁻¹)", FUV, MID_INNER),
    profile("galex_fuv_mid_outer", "GALEX diffuse FUV, 90° < l < 270°, 10° < |b| < 30° (ph cm⁻² s⁻¹ sr⁻¹ Å⁻¹)", FUV, MID_OUTER),
    profile("galex_fuv_upper", "GALEX diffuse FUV, 30° < |b| < 50° (ph cm⁻² s⁻¹ sr⁻¹ Å⁻¹)", FUV, UPPER),
    profile("galex_fuv_high", "GALEX diffuse FUV, |b| > 50° (ph cm⁻² s⁻¹ sr⁻¹ Å⁻¹)", FUV, HIGH),
    profile("galex_nuv_plane_outer", "GALEX diffuse NUV, 150° < l < 210°, |b| < 5° (ph cm⁻² s⁻¹ sr⁻¹ Å⁻¹)", NUV, PLANE_OUTER),
    profile("galex_nuv_mid_inner", "GALEX diffuse NUV, |l| < 30°, 10° < |b| < 30° (ph cm⁻² s⁻¹ sr⁻¹ Å⁻¹)", NUV, MID_INNER),
    profile("galex_nuv_mid_outer", "GALEX diffuse NUV, 90° < l < 270°, 10° < |b| < 30° (ph cm⁻² s⁻¹ sr⁻¹ Å⁻¹)", NUV, MID_OUTER),
    profile("galex_nuv_upper", "GALEX diffuse NUV, 30° < |b| < 50° (ph cm⁻² s⁻¹ sr⁻¹ Å⁻¹)", NUV, UPPER),
    profile("galex_nuv_high", "GALEX diffuse NUV, |b| > 50° (ph cm⁻² s⁻¹ sr⁻¹ Å⁻¹)", NUV, HIGH),
];

const LOCAL_BUBBLE: &str = "the Local Bubble's hot gas (#49 follow-up): the 3D dust cavity at n_e = 4.68×10⁻³ cm⁻³ gives an emission measure of 2–5×10⁻³ cm⁻⁶ pc and ~500 of this count rate, against ~200–300 seen; the likely cause is hot gas that fills less of the cavity, or is thinner, than the pressure-balance density";
const HOT_HALO: &str = "the hot halo's inner gas (follow-up), likely too dense, as inner_hot_mass_3kpc has it: halo emission measures are 0.16 cm⁻⁶ pc toward l = 0, |b| = 60° and 0.02–0.03 away from it, and emission goes as density squared";
const REMNANTS: &str = "the inner and outer plane's supernova remnants (follow-up): they give 167 of the 383 at ¾ keV toward the inner Galaxy (stars 126), 141 of the 494 at 1.5 keV there (stars 258) and 94 of the 130 at ¾ keV toward the anticentre (1386 before the cut on beams over 10 times the median), HB9 and its like shining far too brightly; the likely cause is that catalogued remnants expand into the medium's smooth ~0.5 cm⁻³ rather than their own measured surroundings";
const DUST_GLOW: &str = "ultraviolet light scattered by dust near the plane (follow-up to #57), 1.7–2.7 times too bright even after the scattering and starlight-colour fixes, which took 1–6% off (FUV 5140 and 3490 against 2560 and 1590; NUV 7360, 6730, 4030 and 1710 against 3310, 2510, 1880 and 1010). The phase series, still 15–40% high at 0.15 µm above 35°, may add to it; nearer the plane its error is not measured. GALEX kept away from bright stars, but that is not enough: the faintest part of the model's sky, as large as GALEX covered, still outshines the survey's mean. The smooth starlight grid and evenly spread, optically thick dust are the likely causes";

/// Rows that trace to other work, and what they wait for.
const PENDING: [(&str, &str); 18] = [
    ("rosat_r12_plane_inner", LOCAL_BUBBLE),
    ("rosat_r12_plane_outer", LOCAL_BUBBLE),
    ("rosat_r12_mid_inner", LOCAL_BUBBLE),
    ("rosat_r12_mid_outer", LOCAL_BUBBLE),
    ("rosat_r45_plane_inner", REMNANTS),
    ("rosat_r45_plane_outer", REMNANTS),
    ("rosat_r67_plane_inner", REMNANTS),
    ("rosat_r45_mid_inner", HOT_HALO),
    ("rosat_r45_high", HOT_HALO),
    ("rosat_r67_mid_inner", HOT_HALO),
    ("rosat_r67_high", HOT_HALO),
    ("galex_fuv_mid_inner", DUST_GLOW),
    ("galex_fuv_mid_outer", DUST_GLOW),
    ("galex_nuv_plane_outer", DUST_GLOW),
    ("galex_nuv_mid_inner", DUST_GLOW),
    ("galex_nuv_mid_outer", DUST_GLOW),
    ("galex_nuv_upper", DUST_GLOW),
    ("galex_fuv_high", "293 against 454 (376 before #64, inside the range by offsetting errors). The drop came with young groups born from the gas, likely because few lie near Sol in this galaxy; the cause was not isolated. The phase series is 15–40% high at 0.15 µm, while the model lacks the ~300 photon units of diffuse FUV that dust does not scatter (Hamden et al. 2013), of unknown origin and not modelled; nor is hydrogen's two-photon light or fluorescent H₂. (Follow-up: a longer phase series in the FUV, then add the two-photon and H₂ light, and an isotropic term for the rest)"),
];

/// What ROSAT's diffuse maps left out: remnants its 0.025 counts s⁻¹ source cut would have caught
/// as points, and the stars near enough for it.
const ROSAT: xray::Survey = xray::Survey { stars_beyond_pc: 200.0, smallest_remnant_rad: 0.1 * PI / 180.0, unabsorbed: false };

/// Pixels brighter than this many times their region's median are left out of ROSAT's means and of
/// the model's: single bright sources, such as the Crab, Cygnus X-2 and Scorpius X-1.
pub const BRIGHT_SOURCE: f64 = 10.0;

fn mean(beams: &[([f64; 3], f64)], sky: &[Parts], f: impl Fn(&Parts) -> f64) -> f64 {
    let (sum, weight) = beams.iter().zip(sky).fold((0.0, 0.0), |(s, w), ((_, omega), p)| (s + omega * f(p), w + omega));
    sum / weight
}

/// Beams on an even grid over a box in l and |b| (degrees, both hemispheres).
fn grid(longitude: (f64, f64), latitude: (f64, f64), n: usize) -> Vec<([f64; 3], f64)> {
    let mut beams = Vec::new();
    for sign in [1.0, -1.0] {
        for i in 0..n {
            for j in 0..n {
                let at = |r: (f64, f64), k: usize| (r.0 + (r.1 - r.0) * (k as f64 + 0.5) / n as f64).to_radians();
                let (l, b) = (at(longitude, i), sign * at(latitude, j));
                let area = (longitude.1 - longitude.0).to_radians() * (latitude.1 - latitude.0).to_radians() / (n * n) as f64;
                beams.push(([-b.cos() * l.cos(), b.cos() * l.sin(), b.sin()], area * b.cos()));
            }
        }
    }
    beams
}

/// W m⁻² sr⁻¹ in erg s⁻¹ cm⁻² sr⁻¹, and sr in a square degree.
const ERG: f64 = 1e3;
const DEG2: f64 = (PI / 180.0) * (PI / 180.0);

/// Hard X-rays of the Galaxy alone (erg s⁻¹ cm⁻² sr⁻¹, 2–10 keV).
fn ridge(p: &Parts) -> f64 {
    ERG * (p.hot_gas.radiance(XrayBand::Hard) + p.remnants.radiance(XrayBand::Hard) + p.stars.radiance(XrayBand::Hard))
}

fn ridge_rows(seed: u64) -> Vec<Row> {
    let absorbed = xray::Survey::default();
    let of = |beams: &[([f64; 3], f64)], survey| mean(beams, &xray::sight_lines(seed, SUN, beams, survey), ridge);
    // Revnivtsev et al. 2009's Chandra field, a 0.17° circle, is below the plane only.
    let field: Vec<_> = grid((-0.05, 0.21), (1.29, 1.55), 4).into_iter().filter(|(d, _)| d[2] < 0.0).collect();
    let low = of(&grid((-4.0, 4.0), (2.0, 3.0), 8), absorbed);
    let high = of(&grid((-4.0, 4.0), (5.0, 6.0), 8), absorbed);
    // On the plane, where the disc is brightest.
    let far = of(&grid((80.0, 280.0), (0.0, 1.0), 24), absorbed);
    let corrected = xray::Survey { unabsorbed: true, ..absorbed };
    let exact = |key: &str, label: &str, value: f64| Row::new(key, label, Estimate::Value(value, 0.0), 1);
    vec![
        exact("hard_ridge_field", "Hard X-ray ridge 2–10 keV, l = 0.08°, b = −1.42° (10⁻¹¹ erg s⁻¹ cm⁻² deg⁻²)", 1e11 * of(&field, absorbed) * DEG2),
        exact("hard_ridge_sides", "Hard X-ray ridge 2–10 keV before absorption, |l| < 15°, 1.5° < |b| < 4° (10⁻⁸ erg s⁻¹ cm⁻² sr⁻¹)", 1e8 * of(&grid((-15.0, 15.0), (1.5, 4.0), 16), corrected)),
        exact("hard_ridge_latitude", "Hard X-ray ridge, |b| = 5–6° / 2–3° at |l| < 4°", high / low),
        exact("hard_ridge_far", "Hard X-ray ridge 2–10 keV, 80° < l < 280°, |b| < 1° (10⁻¹¹ erg s⁻¹ cm⁻² deg⁻²)", 1e11 * far * DEG2),
    ]
}

/// Diffuse ultraviolet light as GALEX saw it (photon units), per band and texel.
fn ultraviolet(seed: u64, n: usize) -> Vec<Vec<f64>> {
    let bands: Vec<SkyBand> = UltravioletBand::ALL.map(SkyBand::from).to_vec();
    let galaxies = other_galaxies(seed, SUN, &bands, n).background;
    let sky = bake(&Request { seed, observer_pc: SUN, own_system: None, bands, resolution: n, magnitude_limit: 6.0 });
    let mut out = Vec::new();
    for (k, band) in UltravioletBand::ALL.into_iter().enumerate() {
        let of = |cube: &[f32]| (0..6 * n * n).filter(|&i| galactic_of(direction(i, n)).1.abs() > 50.0).map(|i| f64::from(cube[i]) * solid_angle(i, n)).sum::<f64>() / (4.0 * PI * (1.0 - 50f64.to_radians().sin()));
        eprintln!("{band:?} at |b| > 50°: scattered {:.0}, background galaxies {:.0} photon units", band.photon_units(of(&sky.scattered_w_m2_sr[k])), band.photon_units(of(&galaxies[k])));
        out.push(sky.scattered_w_m2_sr[k].iter().zip(&galaxies[k]).map(|(s, g)| band.photon_units(f64::from(s + g))).collect());
    }
    out
}

pub fn rows() -> Vec<Row> {
    const SEED: u64 = 42;
    const N: usize = 64;
    let started = std::time::Instant::now();
    let mut regions: Vec<Region> = Vec::new();
    for p in &PROFILES {
        if matches!(p.map, Map::Rosat(_)) && !regions.contains(&p.region) {
            regions.push(p.region);
        }
    }
    let beams: Vec<Vec<_>> = regions.iter().map(region_beams).collect();
    let all: Vec<_> = beams.iter().flatten().copied().collect();
    let mut sky = xray::sight_lines(SEED, SUN, &all, ROSAT).into_iter();
    let soft: Vec<Vec<Parts>> = beams.iter().map(|b| sky.by_ref().take(b.len()).collect()).collect();
    eprintln!("soft X-ray sight lines in {:.1} s", started.elapsed().as_secs_f64());
    let started = std::time::Instant::now();
    let light = ultraviolet(SEED, N);
    eprintln!("ultraviolet bake in {:.1} s", started.elapsed().as_secs_f64());
    let mut rows: Vec<Row> = PROFILES
        .iter()
        .map(|p| {
            let value = match p.map {
                Map::Rosat(band) => {
                    let k = regions.iter().position(|r| *r == p.region).unwrap();
                    let mut order: Vec<f64> = soft[k].iter().map(|s| s.total().rosat(band)).collect();
                    order.sort_by(f64::total_cmp);
                    let limit = BRIGHT_SOURCE * order[order.len() / 2];
                    let kept: Vec<_> = beams[k].iter().zip(&soft[k]).filter(|(_, s)| s.total().rosat(band) < limit).collect();
                    let area: f64 = kept.iter().map(|(b, _)| b.1).sum();
                    let part = |f: &dyn Fn(&Parts) -> xray::Brightness| kept.iter().map(|(b, s)| b.1 * f(s).rosat(band)).sum::<f64>() / area;
                    let whole: f64 = beams[k].iter().map(|b| b.1).sum();
                    let uncut = beams[k].iter().zip(&soft[k]).map(|(b, s)| b.1 * s.total().rosat(band)).sum::<f64>() / whole;
                    eprintln!("{}: {:.0}, or {uncut:.0} with the {} of {} beams over 10 times the median", p.key, part(&|s| s.total()), beams[k].len() - kept.len(), beams[k].len());
                    eprintln!("{}: hot gas {:.0}, remnants {:.0}, stars {:.0}, extragalactic {:.0}", p.key, part(&|s| s.hot_gas), part(&|s| s.remnants), part(&|s| s.stars), part(&|s| s.extragalactic));
                    part(&|s| s.total())
                }
                Map::Galex(band) => {
                    let (sum, area) = (0..6 * N * N).fold((0.0, 0.0), |(s, a), i| {
                        let (l, b) = galactic_of(direction(i, N));
                        if p.region.contains(l, b) { (s + light[band as usize][i] * solid_angle(i, N), a + solid_angle(i, N)) } else { (s, a) }
                    });
                    sum / area
                }
            };
            Row::new(p.key, p.label, Estimate::Value(value, 0.0), 1)
        })
        .collect();
    let started = std::time::Instant::now();
    rows.extend(ridge_rows(SEED));
    eprintln!("hard X-ray ridge in {:.1} s", started.elapsed().as_secs_f64());
    rows.into_iter()
        .map(|row| match PENDING.iter().find(|(key, _)| *key == row.key) {
            Some((_, waiting_for)) => row.pending(waiting_for),
            None => row,
        })
        .collect()
}
