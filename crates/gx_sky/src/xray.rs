//! Visual-only X-ray sky (ADR 0005, 0007): soft X-rays at 0.25, 0.75 and 1.5 keV and hard X-rays at
//! 2–10 keV, from the hot gas of the canonical **interstellar medium**, its **supernova remnants**
//! and **superbubbles**, the stars' summed X-ray light and the extragalactic background, behind the
//! photoelectric absorption of the colder gas in front. Nothing canonical depends on it.
//!
//! - **Hot gas** emits n_H² Λ(T) from `data/hot_plasma.json` (our own Cloudy run, see
//!   `data/README.md`), whose Λ is tabulated against the hydrogen column in front, so each step's
//!   spectrum is hardened by what absorbs it and cold clouds cast shadows. **Hot disc gas** has
//!   solar metallicity and **hot halo gas** (with the bubbles' gas) 0.3 solar, as assumed where
//!   their densities were measured (Nakashima et al. 2018; Miller & Bregman 2015). Those densities
//!   are √(emission measure) of a smooth layer, so the filling factor is not applied again.
//! - **The Local Bubble**'s cavity, where the smooth layer stands for the bubble's own gas, emits
//!   at its measured density and temperature: n_e = 4.68×10⁻³ cm⁻³ (Snowden et al. 2014, ApJ 791,
//!   L14, the density the medium's cavities use) and kT = 0.097 keV (Liu et al. 2017, ApJ 834, 33).
//!   Charge exchange in an observer's own heliosphere belongs to their system and is left out.
//! - **Supernova remnants** in free expansion or the Sedov stage shine from the gas they swept up,
//!   at the temperature behind the shock: the Sedov interior ρ ∝ r⁹ (which holds the swept mass)
//!   has ∫n² dV = 16/7 n₀² V. Radiative remnants and superbubbles shine from the hot interior the
//!   medium gives them, spread evenly.
//! - **Stars** add X-rays per unit mass: active binaries and cataclysmic variables everywhere, young
//!   coronal stars in the thin disc (Sazonov et al. 2006, A&A 450, 117, Table 4, measured near the
//!   Sun). X-ray binaries are not modelled: they are a few hundred bright points, not a glow.
//! - **The extragalactic background** is Hickox & Markevitch 2006's power law behind everything.
//! - **Absorption** counts all hydrogen that is not hot, with Morrison & McCammon 1983's solar
//!   cross-sections. Warm ionised gas counts in full: its helium and metals hold most of the opacity.
use crate::radio;
use gx_core::units::PC_CM;
use gx_galaxy::{
    Birth,
    medium::{Bubble, Medium, Phase, Remnant, RemnantKind, RemnantStage},
    model::{self, POPULATIONS},
    stellar::StellarGrid,
};
use serde_json::Value;
use std::f64::consts::PI;
use std::sync::LazyLock;

type Vec3 = [f64; 3];

/// An X-ray band of the sky bake. The soft bands span ROSAT's R1+R2, R4+R5 and R6+R7 at a tenth of
/// peak response, so they overlap as those do.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum XrayBand {
    /// 0.25 keV (0.11–0.284 keV).
    Soft025,
    /// 0.75 keV (0.44–1.21 keV).
    Soft075,
    /// 1.5 keV (0.73–2.05 keV).
    Soft15,
    /// 2–10 keV.
    Hard,
}

impl XrayBand {
    pub const ALL: [XrayBand; 4] = [XrayBand::Soft025, XrayBand::Soft075, XrayBand::Soft15, XrayBand::Hard];
}

/// Quantities the table folds: the four bands, then ROSAT count rates.
const CHANNELS: usize = 7;
/// Values per channel: bands in W m⁻² sr⁻¹, then ROSAT count rates in R1+R2, R4+R5 and R6+R7 in
/// 10⁻⁶ counts s⁻¹ arcmin⁻².
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Brightness([f64; CHANNELS]);

impl Brightness {
    /// Band radiance (W m⁻² sr⁻¹).
    pub fn radiance(&self, band: XrayBand) -> f64 {
        self.0[band as usize]
    }
    /// ROSAT PSPC count rate (10⁻⁶ s⁻¹ arcmin⁻²) in one of [`XrayBand`]'s soft bands.
    pub fn rosat(&self, band: XrayBand) -> f64 {
        assert!(band != XrayBand::Hard, "ROSAT does not reach 2–10 keV");
        self.0[4 + band as usize]
    }
    fn add(&mut self, other: &[f64; CHANNELS], weight: f64) {
        for (a, b) in self.0.iter_mut().zip(other) {
            *a += weight * b;
        }
    }
}

/// What makes the X-rays of a sight line.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Parts {
    pub hot_gas: Brightness,
    pub remnants: Brightness,
    pub stars: Brightness,
    pub extragalactic: Brightness,
}

impl Parts {
    pub fn total(&self) -> Brightness {
        let mut sum = Brightness::default();
        for part in [&self.hot_gas, &self.remnants, &self.stars, &self.extragalactic] {
            sum.add(&part.0, 1.0);
        }
        sum
    }
    fn to_surface_units(&mut self) {
        for part in [&mut self.hot_gas, &mut self.remnants, &mut self.stars, &mut self.extragalactic] {
            for (k, v) in part.0.iter_mut().enumerate() {
                *v *= if k < 4 { ERG_CM2 } else { PER_ARCMIN2 * 1e6 };
            }
        }
    }
}

/// erg s⁻¹ cm⁻² in W m⁻², and sr in an arcmin².
const ERG_CM2: f64 = 1e-3;
const PER_ARCMIN2: f64 = 8.461_594_994e-8;

struct Table {
    log_t: Vec<f64>,
    metallicity: Vec<f64>,
    column: Vec<f64>,
    /// ln values by [metallicity][temperature][column].
    plasma: Vec<Vec<Vec<[f64; CHANNELS]>>>,
    old_stars: Vec<[f64; CHANNELS]>,
    young_stars: Vec<[f64; CHANNELS]>,
    extragalactic: Vec<[f64; CHANNELS]>,
}

static TABLE: LazyLock<Table> = LazyLock::new(|| {
    let v: Value = serde_json::from_str(include_str!("../../../data/hot_plasma.json")).expect("hot plasma table");
    let floats = |v: &Value| -> Vec<f64> { v.as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect() };
    let rows = |v: &Value| -> Vec<[f64; CHANNELS]> {
        v.as_array().unwrap().iter().map(|r| <[f64; CHANNELS]>::try_from(floats(r)).unwrap().map(|x| x.max(1e-300).ln())).collect()
    };
    Table {
        log_t: floats(&v["log_temperature"]),
        metallicity: floats(&v["metallicity"]),
        column: floats(&v["hydrogen_column"]),
        plasma: v["plasma"].as_array().unwrap().iter().map(|z| z.as_array().unwrap().iter().map(rows).collect()).collect(),
        old_stars: rows(&v["old_stars"]),
        young_stars: rows(&v["young_stars"]),
        extragalactic: rows(&v["extragalactic"]),
    }
});

impl Table {
    /// Interval of the column axis holding `nh` and the place in it; past the end it extrapolates.
    fn place(&self, nh: f64) -> (usize, f64) {
        let i = self.column.partition_point(|&c| c <= nh).clamp(1, self.column.len() - 1) - 1;
        (i, (nh - self.column[i]) / (self.column[i + 1] - self.column[i]))
    }
    /// Between columns light falls exponentially.
    fn behind(&self, rows: &[[f64; CHANNELS]], (i, t): (usize, f64)) -> [f64; CHANNELS] {
        std::array::from_fn(|k| (rows[i][k] + t * (rows[i + 1][k] - rows[i][k])).exp())
    }
    fn plasma(&self, temperature: f64, metallicity: f64, place: (usize, f64)) -> [f64; CHANNELS] {
        let x = temperature.log10();
        if x < self.log_t[0] {
            return [0.0; CHANNELS];
        }
        let i = self.log_t.partition_point(|&t| t <= x).clamp(1, self.log_t.len() - 1) - 1;
        let t = ((x - self.log_t[i]) / (self.log_t[i + 1] - self.log_t[i])).min(1.0);
        // Metals add their emission in proportion to their number.
        let z = (metallicity - self.metallicity[0]) / (self.metallicity[1] - self.metallicity[0]);
        let at = |z: usize| {
            let (a, b) = (self.behind(&self.plasma[z][i], place), self.behind(&self.plasma[z][i + 1], place));
            std::array::from_fn::<f64, CHANNELS, _>(|k| a[k].powf(1.0 - t) * b[k].powf(t))
        };
        let (poor, solar) = (at(0), at(1));
        std::array::from_fn(|k| poor[k] + z * (solar[k] - poor[k]))
    }
}

const HOT_DISC_METALLICITY: f64 = 1.0;
const HOT_HALO_METALLICITY: f64 = 0.3;
/// The medium's hot disc gas away from remnants (Nakashima et al. 2018's median, 0.26 keV).
const HOT_DISC_TEMPERATURE: f64 = 3.0e6;
const LOCAL_BUBBLE_DENSITY: f64 = 4.68e-3 / 1.2;
const LOCAL_BUBBLE_TEMPERATURE: f64 = 0.097 * 1.160_451_8e7;
/// ∫n² dV over n₀² V for ρ = 4ρ₀ (r/R)⁹.
const SEDOV_CLUMPING: f64 = 16.0 / 7.0;

/// Mean present mass (M☉) per object of each population's density, remnants of dead stars included.
static MEAN_MASS: LazyLock<[f64; 4]> = LazyLock::new(|| {
    let grid = StellarGrid::get();
    std::array::from_fn(|p| {
        const DRAWS: usize = 8192;
        let profile = POPULATIONS[p];
        let mut mass = 0.0;
        for i in 0..DRAWS {
            // Ages by a second low-discrepancy coordinate, evenly over the population's span.
            let u = ((i as f64 + 0.5) * 0.618_033_988_749_895).fract();
            let birth = Birth {
                cell: [0; 3],
                population: p as u8,
                index: i as i64,
                position_pc: model::SUN,
                initial_mass: model::initial_mass((i as f64 + 0.5) / DRAWS as f64),
                age_gyr: profile.low_age + u * (profile.high_age - profile.low_age),
                feh: profile.mean_feh,
                group_id: None,
                component: 0,
                system_size: 1,
                orbit: None,
                evolution: Default::default(),
            };
            mass += grid.evolve(&birth).mass;
        }
        mass / DRAWS as f64
    })
});

/// Stellar mass density (M☉ pc⁻³) at a point: the thin disc and all populations.
fn stellar_density(p: Vec3) -> (f64, f64) {
    let d = model::densities(p, true);
    let mass: [f64; 4] = std::array::from_fn(|k| d[k] * MEAN_MASS[k]);
    (mass[0], mass.iter().sum())
}
const PC3_CM2: f64 = 1.0 / (PC_CM * PC_CM);

pub struct XrayRequest {
    pub seed: u64,
    pub observer_pc: Vec3,
    /// Bands to bake; outputs follow this order.
    pub bands: Vec<XrayBand>,
    pub resolution: usize,
}

pub struct XrayBake {
    pub resolution: usize,
    /// One cube per requested band of W m⁻² sr⁻¹, faces and texels as [`crate::Bake`].
    pub cubes: Vec<Vec<f32>>,
    /// **Validity distance** (pc), as [`crate::Bake`]'s: from the nearest remnant and the diffuse gas.
    pub validity_pc: f64,
}

/// What a survey leaves out of its diffuse maps, or has corrected for.
#[derive(Clone, Copy, Debug, Default)]
pub struct Survey {
    /// Stars nearer than this (pc) were removed as point sources.
    pub stars_beyond_pc: f64,
    /// Remnants of smaller angular radius (rad) were removed as point sources.
    pub smallest_remnant_rad: f64,
    /// Leave out absorption, for intensities published after correcting for it.
    pub unabsorbed: bool,
}

/// Bake the requested X-ray bands.
pub fn bake(r: &XrayRequest) -> XrayBake {
    let n = r.resolution;
    assert!(n > 0);
    let beams: Vec<(Vec3, f64)> = (0..6 * n * n).map(|i| (crate::direction(i, n), crate::solid_angle(i, n))).collect();
    let sky = sight_lines(r.seed, r.observer_pc, &beams, Survey::default());
    let cubes = r.bands.iter().map(|&b| sky.iter().map(|p| p.total().radiance(b) as f32).collect()).collect();
    let medium = Medium::shared(r.seed);
    let validity_pc = crate::validity_among(r.observer_pc, medium.remnants().map(|x| (x.centre_pc, x.radius_pc)), n);
    XrayBake { resolution: n, cubes, validity_pc }
}

/// The X-ray sky toward each of `beams`, each a unit direction and the solid angle (sr) it stands
/// for, by what makes the light.
pub fn sight_lines(seed: u64, observer_pc: Vec3, beams: &[(Vec3, f64)], survey: Survey) -> Vec<Parts> {
    assert!(observer_pc.iter().all(|v| v.is_finite()));
    let m = Medium::shared(seed);
    LazyLock::force(&TABLE);
    LazyLock::force(&MEAN_MASS);
    let mut out = vec![Parts::default(); beams.len()];
    crate::parallel(&mut out, |i, o| *o = march(&m, observer_pc, beams[i].0, &survey));
    add_remnants(&m, observer_pc, beams, &survey, &mut out);
    for o in &mut out {
        o.to_surface_units();
    }
    out
}

/// Hydrogen (cm⁻²) that absorbs X-rays in a column: all but the hot gas.
fn absorbing(column: &gx_galaxy::medium::Column) -> f64 {
    (column.hydrogen - column.phase[Phase::HotDisc] - column.phase[Phase::HotHalo]).max(0.0)
}

fn march(m: &Medium, o: Vec3, d: Vec3, survey: &Survey) -> Parts {
    let mut out = Parts::default();
    let mut before = 0.0;
    for pair in radio::steps(o, d, 60_000.0).windows(2) {
        let (s0, s1) = (pair[0], pair[1]);
        let mid = crate::ray_position(o, d, 0.5 * (s0 + s1));
        let column = m.column(crate::ray_position(o, d, s0), crate::ray_position(o, d, s1));
        let within = if survey.unabsorbed { 0.0 } else { absorbing(&column) };
        // Simpson's rule for light made evenly through the step's own absorption.
        let places = [(0.0, 1.0 / 6.0), (0.5, 4.0 / 6.0), (1.0, 1.0 / 6.0)].map(|(f, w)| (TABLE.place(before + f * within), w));
        before += within;
        let sample = m.sample(mid, 0.0);
        let length = (s1 - s0) * PC_CM;
        let in_local_bubble = sample.bubble == Some(Bubble::Local);
        let disc = if in_local_bubble { LOCAL_BUBBLE_DENSITY } else { column.phase[Phase::HotDisc] / length };
        let disc_t = if in_local_bubble { LOCAL_BUBBLE_TEMPERATURE } else { HOT_DISC_TEMPERATURE };
        let halo = column.phase[Phase::HotHalo] / length;
        let (thin, all) = stellar_density(mid);
        // Stars of the far part of the step, if a survey removed the near ones.
        let kept = ((s1 - s0.max(survey.stars_beyond_pc)) / (s1 - s0)).max(0.0);
        let stars = kept * (s1 - s0) * PC3_CM2;
        for (place, w) in places {
            for (n, t, z) in [(disc, disc_t, HOT_DISC_METALLICITY), (halo, sample.temperature[Phase::HotHalo], HOT_HALO_METALLICITY)] {
                if n > 0.0 {
                    out.hot_gas.add(&TABLE.plasma(t, z, place), w * n * n * length / (4.0 * PI));
                }
            }
            if stars * all > 0.0 {
                out.stars.add(&TABLE.behind(&TABLE.old_stars, place), w * stars * all / (4.0 * PI));
                out.stars.add(&TABLE.behind(&TABLE.young_stars, place), w * stars * thin / (4.0 * PI));
            }
        }
    }
    out.extragalactic.add(&TABLE.behind(&TABLE.extragalactic, TABLE.place(before)), 1.0);
    out
}

/// Emission measure ∫n_H² dV (cm⁻³) and temperature (K) of a remnant's X-ray gas.
fn remnant_gas(r: &Remnant) -> (f64, f64) {
    let volume = 4.0 / 3.0 * PI * (r.radius_pc * PC_CM).powi(3);
    let swept = r.kind == RemnantKind::SupernovaRemnant && matches!(r.stage, RemnantStage::FreeExpansion | RemnantStage::SedovTaylor);
    let n = if swept { r.ambient_density_cm3 * SEDOV_CLUMPING.sqrt() } else { r.interior_density_cm3 };
    (n * n * volume, r.interior_temperature_k)
}

/// Length (pc) of the ray from `o` along unit `d` inside a sphere.
fn chord(centre: Vec3, radius: f64, o: Vec3, d: Vec3) -> f64 {
    let to: Vec3 = std::array::from_fn(|k| centre[k] - o[k]);
    let along = (0..3).map(|k| to[k] * d[k]).sum::<f64>();
    let half_sq = radius * radius - (to.iter().map(|x| x * x).sum::<f64>() - along * along);
    if half_sq <= 0.0 {
        return 0.0;
    }
    let half = half_sq.sqrt();
    ((along + half) - (along - half).max(0.0)).max(0.0)
}

fn add_remnants(m: &Medium, o: Vec3, beams: &[(Vec3, f64)], survey: &Survey, out: &mut [Parts]) {
    let remnants: Vec<Remnant> = m.remnants().collect();
    // Per remnant: the light each beam gets (its index and weight on the power below, per cm² sr),
    // and the power per 4π sr behind the gas in front.
    type Light = (Vec<(usize, f64)>, [f64; CHANNELS]);
    let mut lights: Vec<Light> = vec![(Vec::new(), [0.0; CHANNELS]); remnants.len()];
    crate::parallel(&mut lights, |i, light| {
        let r = &remnants[i];
        let to: Vec3 = std::array::from_fn(|k| r.centre_pc[k] - o[k]);
        let distance = crate::length(to);
        if distance > r.radius_pc && (r.radius_pc / distance).asin() < survey.smallest_remnant_rad {
            return;
        }
        let (measure, temperature) = remnant_gas(r);
        let volume = 4.0 / 3.0 * PI * r.radius_pc.powi(3);
        let mut nearest = (-2.0, 0);
        for (b, &(d, _)) in beams.iter().enumerate() {
            let cosine = (0..3).map(|k| d[k] * to[k]).sum::<f64>() / distance.max(1e-9);
            if cosine > nearest.0 {
                nearest = (cosine, b);
            }
        }
        let Some(&(_, omega)) = beams.get(nearest.1) else { return };
        let beam_radius = (omega / PI).sqrt();
        if distance > r.radius_pc && r.radius_pc < distance * beam_radius {
            // Smaller than its beam: all its flux goes there, if that beam covers it.
            if nearest.0.clamp(-1.0, 1.0).acos() <= 2.0 * beam_radius {
                light.0.push((nearest.1, 1.0 / (distance * PC_CM).powi(2) / omega));
            }
        } else {
            for (b, &(d, _)) in beams.iter().enumerate() {
                let path = chord(r.centre_pc, r.radius_pc, o, d);
                if path > 0.0 {
                    light.0.push((b, path / volume * PC3_CM2));
                }
            }
        }
        if !light.0.is_empty() {
            let front = if survey.unabsorbed || distance == 0.0 { 0.0 } else { absorbing(&m.column(o, r.centre_pc)) };
            light.1 = TABLE.plasma(temperature, HOT_DISC_METALLICITY, TABLE.place(front)).map(|v| v * measure / (4.0 * PI));
        }
    });
    for (seen, power) in &lights {
        for &(b, weight) in seen {
            out[b].remnants.add(power, weight);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Cold gas in front dims soft X-rays far more than hard ones.
    #[test]
    fn a_cold_cloud_casts_a_shadow_in_soft_x_rays_only() {
        let through = |nh: f64| TABLE.plasma(3e6, 1.0, TABLE.place(nh));
        let (clear, behind) = (through(0.0), through(3e21));
        let ratio = |b: XrayBand| behind[b as usize] / clear[b as usize];
        assert!(ratio(XrayBand::Soft025) < 0.01, "{}", ratio(XrayBand::Soft025));
        assert!((0.05..0.6).contains(&ratio(XrayBand::Soft075)), "{}", ratio(XrayBand::Soft075));
        assert!(ratio(XrayBand::Soft15) > ratio(XrayBand::Soft075));
        assert!(ratio(XrayBand::Hard) > 0.9, "{}", ratio(XrayBand::Hard));
    }

    /// The extragalactic background is 2.2×10⁻¹¹ erg cm⁻² s⁻¹ deg⁻² in 2–10 keV (Hickox & Markevitch
    /// 2006), and old stars give 3.1×10²⁷ erg s⁻¹ M☉⁻¹ there (Sazonov et al. 2006).
    #[test]
    fn the_table_holds_its_published_normalisations() {
        let background = TABLE.behind(&TABLE.extragalactic, TABLE.place(0.0))[XrayBand::Hard as usize] * (PI / 180.0).powi(2);
        assert!((background / 2.19e-11 - 1.0).abs() < 0.03, "{background:e}");
        let stars = TABLE.behind(&TABLE.old_stars, TABLE.place(0.0))[XrayBand::Hard as usize];
        assert!((stars / 3.1e27 - 1.0).abs() < 0.03, "{stars:e}");
    }

    /// A remnant's flux is the same whether its beam holds it or it spans many beams.
    #[test]
    fn a_ray_through_a_sphere_holds_its_volume() {
        let (n, radius) = (64, 30.0);
        let volume: f64 = (0..6 * n * n).map(|i| chord([100.0, 0.0, 0.0], radius, [0.0; 3], crate::direction(i, n)) * crate::solid_angle(i, n)).sum();
        // ∫ path dΩ = ∫ dV / s², which for a sphere at distance D is ≈ V/D² (1 + R²/5D² …).
        let expected = 4.0 / 3.0 * PI * radius.powi(3) / 1e4;
        assert!((volume / expected - 1.0).abs() < 0.05, "{volume} vs {expected}");
    }
}
