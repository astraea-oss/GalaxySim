//! Rows for the **inner gas zones** of the bar region (#45): the **central molecular zone**, the x₁
//! disc, the 1.3–3 kpc depression, the **bar lanes**, the 3-kpc arms and the ionised gas inside 3 kpc,
//! measured through the medium's public queries and its cloud list.

use crate::score::{Estimate, Row};
use gx_core::quadrature::GAUSS_LEGENDRE_8;
use gx_core::units::{HYDROGEN_CM2_PER_SOLAR_MASS_PC2, PC_CM, hydrogen_cm2_to_solar_mass_pc2};
use gx_galaxy::medium::{InnerZone, Medium, MolecularCloud, Phase};
use gx_galaxy::morphology::BAR_ANGLE;
use libm::{acos, cos, hypot, log, sin};
use std::f64::consts::{PI, TAU};

/// Every row key this module adds.
#[cfg(test)]
pub(super) const KEYS: [&str; 12] = [
    "cmz_molecular_mass",
    "cmz_positive_longitude_share",
    "cmz_ring_radius",
    "cmz_cloud_density",
    "cmz_linewidth_10pc",
    "inner_x1_molecular_mass",
    "inner_depression_surface_density",
    "inner_3kpc_arm_line_mass",
    "bar_lane_mass",
    "bar_lane_inflow",
    "inner_warm_ionised_mass_3kpc",
    "inner_hot_mass_3kpc",
];

/// Time (yr) gas takes from the lanes' far ends to the central molecular zone (Sormani & Barnes
/// 2019, Fig. 1), which turns the lanes' static mass into an inflow.
const BAR_LANE_TRANSIT_YR: f64 = 15.7e6;
/// Hydrogen nuclei per cm³ in 1 M☉ per pc³.
const HYDROGEN_CM3_PER_SOLAR_MASS_PC3: f64 = HYDROGEN_CM2_PER_SOLAR_MASS_PC2 / PC_CM;
/// Radius (pc) of the 3-kpc arms' ring at the model's R₀ (Dame & Thaddeus 2008: 3.3 kpc at 8.5 kpc).
const ARM_RADIUS_PC: f64 = 3300.0 * gx_galaxy::morphology::SOLAR_RADIUS_PC / 8500.0;

fn in_zone(c: &MolecularCloud, zone: InnerZone) -> bool {
    c.zone == Some(zone)
}

/// Molecular hydrogen (M☉) in the axis-aligned cube of side `side` centred on `centre`.
fn molecular_mass_in_cube(medium: &Medium, centre: [f64; 3], side: f64) -> f64 {
    medium.sample(centre, side).density[Phase::Molecular] * side * side * side / HYDROGEN_CM3_PER_SOLAR_MASS_PC3
}

/// Molecular hydrogen of the central molecular zone (M☉) inside 300 pc of the centre, from four
/// 300 pc cubes, and the share of it at positive longitude (y > 0).
fn cmz_mass_and_share(medium: &Medium) -> (f64, f64) {
    let quadrant = |x: f64, y: f64| molecular_mass_in_cube(medium, [x, y, 0.0], 300.0);
    let positive = quadrant(150.0, 150.0) + quadrant(-150.0, 150.0);
    let negative = quadrant(150.0, -150.0) + quadrant(-150.0, -150.0);
    (positive + negative, positive / (positive + negative))
}

/// Mass-weighted mean galactocentric radius (pc) of the central molecular zone's clouds.
fn cmz_ring_radius(clouds: &[MolecularCloud]) -> f64 {
    let central = clouds.iter().filter(|c| in_zone(c, InnerZone::CentralMolecularZone));
    let (weighted, mass) = central.fold((0.0, 0.0), |(w, m), c| (w + c.mass_solar * hypot(c.centre_pc[0], c.centre_pc[1]), m + c.mass_solar));
    weighted / mass
}

/// Mass-weighted median mean density n(H₂) (cm⁻³) of the central molecular zone's clouds at least
/// as massive as the smallest of Kauffmann et al. 2017's (2.5×10⁴ M☉ of gas, 1.8×10⁴ of hydrogen),
/// each a uniform sphere as they assume.
fn cmz_cloud_density(clouds: &[MolecularCloud]) -> f64 {
    let mut dense: Vec<(f64, f64)> = clouds
        .iter()
        .filter(|c| in_zone(c, InnerZone::CentralMolecularZone) && c.mass_solar >= 2.5e4 * 2.0 / 2.8)
        .map(|c| {
            let volume = 4.0 / 3.0 * PI * c.radius_pc * c.radius_pc * c.radius_pc;
            (0.5 * c.mass_solar * HYDROGEN_CM3_PER_SOLAR_MASS_PC3 / volume, c.mass_solar)
        })
        .collect();
    dense.sort_by(|a, b| a.0.total_cmp(&b.0));
    let half = 0.5 * dense.iter().map(|d| d.1).sum::<f64>();
    let mut sum = 0.0;
    for (density, mass) in &dense {
        sum += mass;
        if sum >= half {
            return *density;
        }
    }
    f64::NAN
}

/// Velocity dispersion (km/s) at 10 pc of the central molecular zone's clouds: the log-log fit of
/// their dispersions against radius, evaluated at 10 pc.
fn cmz_linewidth_10pc(clouds: &[MolecularCloud]) -> f64 {
    let points: Vec<(f64, f64)> = clouds
        .iter()
        .filter(|c| in_zone(c, InnerZone::CentralMolecularZone) && c.radius_pc > 0.5)
        .map(|c| (log(c.radius_pc / 10.0), log(c.velocity_dispersion_km_s)))
        .collect();
    let n = points.len() as f64;
    let (mx, my) = (points.iter().map(|p| p.0).sum::<f64>() / n, points.iter().map(|p| p.1).sum::<f64>() / n);
    let sxy: f64 = points.iter().map(|p| (p.0 - mx) * (p.1 - my)).sum();
    let sxx: f64 = points.iter().map(|p| (p.0 - mx) * (p.0 - mx)).sum();
    libm::exp(my - sxy / sxx * mx)
}

fn zone_mass(clouds: &[MolecularCloud], zones: &[InnerZone]) -> f64 {
    clouds.iter().filter(|c| c.zone.is_some_and(|z| zones.contains(&z))).map(|c| c.mass_solar).sum()
}

/// Mean molecular surface density (M☉ pc⁻²) of the 1.3–3 kpc depression: every cloud centred in it.
fn depression_surface_density(clouds: &[MolecularCloud]) -> f64 {
    let (inner, outer) = (1300.0, 3000.0);
    let mass: f64 = clouds
        .iter()
        .filter(|c| (inner..outer).contains(&hypot(c.centre_pc[0], c.centre_pc[1])))
        .map(|c| c.mass_solar)
        .sum();
    mass / (PI * (outer * outer - inner * inner))
}

/// Mean molecular mass per kpc of the two 3-kpc arms: their clouds over their arcs, which run from
/// the tangent points to the bar's ends.
fn arm_line_mass(clouds: &[MolecularCloud]) -> f64 {
    let span = BAR_ANGLE + acos(ARM_RADIUS_PC / gx_galaxy::morphology::SOLAR_RADIUS_PC);
    let length_kpc = 2.0 * ARM_RADIUS_PC * span / 1000.0;
    zone_mass(clouds, &[InnerZone::NearArm, InnerZone::FarArm]) / length_kpc
}

/// Hydrogen mass (M☉) of the given phases inside the cylinder R < 3 kpc, |z| < 5 kpc (Ferrière et
/// al. 2007's region), from vertical columns on a polar Gauss–Legendre grid.
fn mass_inside_3kpc(medium: &Medium, phases: &[Phase]) -> f64 {
    const RADIUS: f64 = 3000.0;
    const RINGS: usize = 24;
    const AZIMUTHS: usize = 96;
    let mut sum = 0.0;
    for k in 0..RINGS {
        for (u, w) in GAUSS_LEGENDRE_8 {
            let step = RADIUS / RINGS as f64;
            let r = step * (k as f64 + 0.5 + 0.5 * u);
            let mut ring = 0.0;
            for i in 0..AZIMUTHS {
                let phi = TAU * (i as f64 + 0.5) / AZIMUTHS as f64;
                let (x, y) = (r * cos(phi), r * sin(phi));
                let column = medium.column([x, y, -5000.0], [x, y, 5000.0]);
                ring += phases.iter().map(|&p| hydrogen_cm2_to_solar_mass_pc2(column.phase[p])).sum::<f64>();
            }
            sum += 0.5 * step * w * TAU * r * ring / AZIMUTHS as f64;
        }
    }
    sum
}

pub(super) fn rows(medium: &Medium) -> Vec<Row> {
    let clouds: Vec<MolecularCloud> = medium.molecular_clouds().collect();
    let (cmz_mass, cmz_share) = cmz_mass_and_share(medium);
    let lane_mass = zone_mass(&clouds, &[InnerZone::NearBarLane, InnerZone::FarBarLane]);
    let exact = |key: &str, label: &str, value: f64| Row::new(key, label, Estimate::Value(value, 0.0), 1);
    vec![
        exact("cmz_molecular_mass", "Central molecular zone: molecular hydrogen inside 300 pc (M☉, hydrogen only)", cmz_mass),
        exact("cmz_positive_longitude_share", "Central molecular zone: share of its molecular gas at positive longitude", cmz_share),
        exact("cmz_ring_radius", "Central molecular zone: mass-weighted mean radius of its clouds (pc)", cmz_ring_radius(&clouds)),
        exact("cmz_cloud_density", "Central molecular zone: mass-weighted median mean density of clouds ≥ 2.5×10⁴ M☉ (H₂ cm⁻³)", cmz_cloud_density(&clouds)),
        exact("cmz_linewidth_10pc", "Central molecular zone: cloud velocity dispersion at 10 pc (km/s)", cmz_linewidth_10pc(&clouds)),
        exact("inner_x1_molecular_mass", "Tilted, holed x₁ disc: molecular hydrogen (M☉, hydrogen only)", zone_mass(&clouds, &[InnerZone::X1Disc])),
        exact("inner_depression_surface_density", "Molecular surface density of the 1.3–3 kpc depression (M☉ pc⁻², hydrogen only)", depression_surface_density(&clouds)),
        exact("inner_3kpc_arm_line_mass", "Near and far 3-kpc arms: molecular hydrogen per kpc (M☉ kpc⁻¹)", arm_line_mass(&clouds)),
        exact("bar_lane_mass", "Both bar lanes: molecular hydrogen (M☉, hydrogen only)", lane_mass),
        exact("bar_lane_inflow", "Both bar lanes: inflow, their mass over their 15.7 Myr transit (M☉ yr⁻¹, hydrogen only)", lane_mass / BAR_LANE_TRANSIT_YR),
        exact("inner_warm_ionised_mass_3kpc", "Warm ionised hydrogen inside R = 3 kpc, |z| < 5 kpc (M☉)", mass_inside_3kpc(medium, &[Phase::WarmIonised])),
        exact("inner_hot_mass_3kpc", "Hot hydrogen (hot disc and hot halo gas) inside R = 3 kpc, |z| < 5 kpc (M☉)", mass_inside_3kpc(medium, &[Phase::HotDisc, Phase::HotHalo]))
            .pending("an inner hot-gas profile: 5.2×10⁷ M☉, ~4× Almy et al.'s X-ray bulge, of which the hot halo β-model is ≈ 3.4×10⁷, the Fermi and eROSITA bubbles' gas (#53) ≈ 1.4×10⁷ and the hot disc ≈ 0.4×10⁷"),
    ]
}
