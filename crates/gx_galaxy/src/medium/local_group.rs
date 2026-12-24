//! The **Local Group galaxies** and the **Magellanic Stream** (#54), asked through
//! [`Medium::local_group`](super::Medium::local_group).
//!
//! - **Catalogued**: every galaxy of McConnachie 2012 (AJ 144, 4, tables 1–5; VizieR J/AJ/144/4)
//!   but the Milky Way, numbers only (`data/local_group_mcconnachie2012.json`, see `data/README.md`).
//! - **Modelled in 3D**: the Large and Small Magellanic Clouds, Andromeda and the Triangulum Galaxy
//!   as diffuse parametric models (`galaxies`): no star records, only densities and emissivities.
//! - **The Magellanic Stream**, its Bridge and its Leading Arm, as atomic and ionised gas along their
//!   measured path (`stream`). Its atomic gas is also part of the medium's **warm atomic gas**.
//!
//! Positions are galactocentric parsecs in the frame of `model::SUN`; directions on the sky are
//! converted from J2000 equatorial coordinates with the IAU Galactic rotation (ESA 1997, the
//! Hipparcos catalogue, vol. 1 §1.5.3), so no position depends on rounded (l, b).

mod galaxies;
mod stream;

pub use galaxies::{LocalGroupGalaxy, STARLIGHT_BANDS};
pub use stream::StreamPart;

use crate::model::SUN;
use libm::{cos, sin};
use serde_json::Value;

pub(super) use stream::{MagellanicStream, StreamGas};

use super::DEPLETED_DUST_PER_HYDROGEN_G;
use crate::extinction::Band;
use galaxies::{DUST, GalaxyModel, H_ALPHA, LIGHT, Values};
use std::sync::OnceLock;

/// The McConnachie 2012 subgroup a catalogued galaxy belongs to.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Subgroup {
    /// A satellite of the Milky Way.
    MilkyWay,
    /// A satellite of Andromeda.
    Andromeda,
    /// Neither: the isolated Local Group galaxies and the nearby galaxies around the group.
    Rest,
}

/// One **catalogued** galaxy of McConnachie 2012. Optional numbers are absent from the table.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct CataloguedGalaxy {
    pub name: String,
    pub subgroup: Subgroup,
    /// Morphological type as McConnachie gives it (e.g. `dSph`, `dIrr`).
    pub morphology: String,
    /// J2000 right ascension and declination (degrees).
    pub ra_deg: f64,
    pub dec_deg: f64,
    /// Heliocentric distance and its uncertainty (pc).
    pub distance_pc: f64,
    pub distance_error_pc: Option<f64>,
    /// Distance from the Local Group barycentre (pc).
    pub barycentre_distance_pc: Option<f64>,
    /// Galactocentric position (pc).
    pub position_pc: [f64; 3],
    pub heliocentric_velocity_km_s: Option<f64>,
    /// Apparent V magnitude, corrected for foreground extinction, and absolute V magnitude.
    pub apparent_v: Option<f64>,
    pub absolute_v: Option<f64>,
    /// Half-light radius along the major axis, in arcminutes and in parsecs.
    pub half_light_arcmin: Option<f64>,
    pub half_light_pc: Option<f64>,
    pub ellipticity: Option<f64>,
    /// Position angle of the major axis (degrees east of north).
    pub position_angle_deg: Option<f64>,
    /// Central V surface brightness (mag arcsec⁻²).
    pub central_surface_brightness_v: Option<f64>,
    pub stellar_mass_solar: Option<f64>,
    pub hi_mass_solar: Option<f64>,
    pub metallicity_fe_h: Option<f64>,
    /// Which 3D model stands for it, for the four brightest.
    pub modelled: Option<LocalGroupGalaxy>,
}

/// Gas and interstellar dust: hydrogen nuclei per cm³ (or per cm² along a line) in atomic,
/// molecular and ionised gas, and grams of dust per cm³ (or per cm²).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct LocalGroupGas {
    pub atomic: f64,
    pub molecular: f64,
    pub ionised: f64,
    pub dust: f64,
}

impl LocalGroupGas {
    fn from_values(v: &Values) -> LocalGroupGas {
        LocalGroupGas { atomic: v[0], molecular: v[1], ionised: v[2], dust: v[DUST] }
    }

    fn from_stream(gas: StreamGas) -> LocalGroupGas {
        LocalGroupGas { atomic: gas.atomic, molecular: 0.0, ionised: gas.ionised, dust: (gas.atomic_dust + gas.ionised_dust) * DEPLETED_DUST_PER_HYDROGEN_G }
    }

    /// 21 cm power of the atomic gas, optically thin (erg s⁻¹ cm⁻³ for a density, erg s⁻¹ cm⁻²
    /// for a column): ¾ of the atoms in the upper level, each emitting A₁₀ hν.
    pub fn power_21cm(&self) -> f64 {
        POWER_21CM_PER_ATOM * self.atomic
    }
}

/// ¾ A₁₀ hν (erg s⁻¹ per hydrogen atom): A₁₀ = 2.8843×10⁻¹⁵ s⁻¹, ν = 1420.405752 MHz.
pub const POWER_21CM_PER_ATOM: f64 = 0.75 * 2.8843e-15 * 6.626_070_15e-27 * 1.420_405_752e9;

/// The Local Group at a point: the gas, dust and light of the four galaxies modelled in 3D, and
/// the gas of the **Magellanic Stream**.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct LocalGroupSample {
    /// Gas and dust of the four galaxies.
    pub galaxies: LocalGroupGas,
    /// Gas and dust of the Magellanic Stream.
    pub stream: LocalGroupGas,
    /// Starlight in each of [`STARLIGHT_BANDS`] (L₀ pc⁻³: luminosity in units of a source of
    /// absolute magnitude 0 in the band).
    pub starlight: [f64; 3],
    /// Hα power from H II regions and diffuse ionised gas (erg s⁻¹ cm⁻³).
    pub h_alpha: f64,
    /// The galaxy whose starlight is brightest here, if any galaxy's is.
    pub galaxy: Option<LocalGroupGalaxy>,
}

/// The Local Group along a line, seen from its first point.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct LocalGroupColumn {
    /// Columns of the four galaxies' gas (cm⁻²) and dust (g cm⁻²).
    pub galaxies: LocalGroupGas,
    /// Columns of the Magellanic Stream's gas and dust.
    pub stream: LocalGroupGas,
    /// Reddening E(B−V) by the galaxies' own dust along the whole line.
    pub internal_reddening: f64,
    /// Starlight in each of [`STARLIGHT_BANDS`] (L₀ pc⁻²), as emitted and as it reaches the line's
    /// first point through the galaxies' own dust. Foreground extinction by the Milky Way is the
    /// caller's, from [`Medium::column`](super::Medium::column).
    pub starlight: [f64; 3],
    pub attenuated_starlight: [f64; 3],
    /// Hα power per cm² (erg s⁻¹ cm⁻²; the intensity is this over 4π sr), as emitted and through the
    /// galaxies' own dust.
    pub h_alpha: f64,
    pub attenuated_h_alpha: f64,
}

impl LocalGroupColumn {
    /// Surface brightness (mag arcsec⁻²) of the attenuated starlight in one of [`STARLIGHT_BANDS`].
    pub fn surface_brightness(&self, band: Band) -> f64 {
        let k = STARLIGHT_BANDS.iter().position(|&b| b == band).expect("the Local Group's starlight is in Landolt U, B and V");
        21.572 - 2.5 * libm::log10(self.attenuated_starlight[k])
    }
}

/// The Local Group of one galaxy seed.
#[derive(Debug)]
pub struct LocalGroup {
    catalogue: Vec<CataloguedGalaxy>,
    galaxies: Vec<GalaxyModel>,
}

/// The Stream depends on nothing but published numbers, so every seed shares one.
pub(super) fn magellanic_stream() -> &'static MagellanicStream {
    static STREAM: OnceLock<MagellanicStream> = OnceLock::new();
    STREAM.get_or_init(MagellanicStream::at_the_clouds)
}

impl LocalGroup {
    pub(super) fn new(galaxy_seed: u64) -> LocalGroup {
        LocalGroup { catalogue: load_catalogue(), galaxies: LocalGroupGalaxy::ALL.map(|g| GalaxyModel::new(g, galaxy_seed)).into() }
    }

    /// Gas, dust and light at a point (galactocentric pc).
    pub fn sample(&self, p: [f64; 3]) -> LocalGroupSample {
        let mut sum = [0.0; galaxies::VALUES];
        let (mut h_alpha, mut galaxy, mut brightest) = (0.0, None, 0.0);
        for model in &self.galaxies {
            let v = model.values(p);
            for k in 0..galaxies::VALUES {
                sum[k] += v[k];
            }
            h_alpha += model.region_h_alpha(p);
            if v[LIGHT + 2] > brightest {
                (brightest, galaxy) = (v[LIGHT + 2], Some(model.which));
            }
        }
        LocalGroupSample {
            galaxies: LocalGroupGas::from_values(&sum),
            stream: LocalGroupGas::from_stream(magellanic_stream().point(p)),
            starlight: [sum[LIGHT], sum[LIGHT + 1], sum[LIGHT + 2]],
            h_alpha: sum[H_ALPHA] + h_alpha,
            galaxy,
        }
    }

    /// Columns of gas and dust, and the light reaching `from`, along the line from `from` to `to`.
    pub fn column(&self, from: [f64; 3], to: [f64; 3]) -> LocalGroupColumn {
        let d: [f64; 3] = std::array::from_fn(|k| to[k] - from[k]);
        let length = libm::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        let stream = LocalGroupGas::from_stream(magellanic_stream().column(from, to));
        if length == 0.0 {
            return LocalGroupColumn { stream, ..LocalGroupColumn::default() };
        }
        let u = d.map(|x| x / length);
        let models: Vec<&GalaxyModel> = self.galaxies.iter().collect();
        let line = galaxies::line_integral(&models, from, u, length);
        let v = line.values;
        LocalGroupColumn {
            galaxies: LocalGroupGas::from_values(&v),
            stream,
            internal_reddening: v[DUST] * galaxies::reddening_per_gram(),
            starlight: [v[LIGHT], v[LIGHT + 1], v[LIGHT + 2]],
            attenuated_starlight: line.attenuated_light,
            h_alpha: line.h_alpha,
            attenuated_h_alpha: line.attenuated_h_alpha,
        }
    }

    /// Hydrogen mass (M☉) of the atomic and of the ionised gas in one part of the Magellanic Stream.
    pub fn stream_mass(&self, part: StreamPart) -> (f64, f64) {
        magellanic_stream().masses(part)
    }

    /// Every catalogued galaxy in and around the Local Group, in McConnachie 2012's order.
    pub fn catalogue(&self) -> &[CataloguedGalaxy] {
        &self.catalogue
    }

    /// The catalogued galaxies that are not modelled in 3D.
    pub fn dwarfs(&self) -> impl Iterator<Item = &CataloguedGalaxy> + '_ {
        self.catalogue.iter().filter(|g| g.modelled.is_none())
    }

    /// Galactocentric centre (pc) of a galaxy modelled in 3D. It can differ from its catalogue
    /// position, which uses McConnachie 2012's distance.
    pub fn centre_pc(&self, galaxy: LocalGroupGalaxy) -> [f64; 3] {
        self.galaxies.iter().find(|m| m.which == galaxy).expect("every modelled galaxy is built").centre
    }
}

/// J2000 equatorial to Galactic rotation (ESA 1997, vol. 1 eq. 1.5.11): rows are the Galactic x
/// (towards the centre), y (towards l = 90°) and z (north pole) axes in equatorial coordinates.
const EQUATORIAL_TO_GALACTIC: [[f64; 3]; 3] = [
    [-0.054_875_560_4, -0.873_437_090_2, -0.483_835_015_5],
    [0.494_109_427_9, -0.444_829_630_0, 0.746_982_244_5],
    [-0.867_666_149_0, -0.198_076_373_4, 0.455_983_776_2],
];

/// Unit vector in the galactocentric frame from the Sun towards J2000 (α, δ) in degrees.
pub fn equatorial_direction(ra_deg: f64, dec_deg: f64) -> [f64; 3] {
    SkyBasis::new(ra_deg, dec_deg).toward
}

/// Unit vector in the galactocentric frame (x from the centre to the Sun) of an equatorial
/// direction vector.
fn equatorial_vector_to_frame(e: [f64; 3]) -> [f64; 3] {
    let g = EQUATORIAL_TO_GALACTIC.map(|row| row[0] * e[0] + row[1] * e[1] + row[2] * e[2]);
    [-g[0], g[1], g[2]]
}

/// Direction from the Sun (unit vector, galactocentric frame) towards J2000 (α, δ) in degrees,
/// with the unit vectors pointing to the north and to the east on the sky there.
pub(in crate::medium) struct SkyBasis {
    pub toward: [f64; 3],
    pub north: [f64; 3],
    pub east: [f64; 3],
}

impl SkyBasis {
    pub(super) fn new(ra_deg: f64, dec_deg: f64) -> SkyBasis {
        let (a, d) = (ra_deg.to_radians(), dec_deg.to_radians());
        let (sa, ca, sd, cd) = (sin(a), cos(a), sin(d), cos(d));
        SkyBasis {
            toward: equatorial_vector_to_frame([cd * ca, cd * sa, sd]),
            north: equatorial_vector_to_frame([-sd * ca, -sd * sa, cd]),
            east: equatorial_vector_to_frame([-sa, ca, 0.0]),
        }
    }

    /// Unit vector on the sky at position angle `pa_deg` (east of north).
    pub(super) fn on_sky(&self, pa_deg: f64) -> [f64; 3] {
        let (s, c) = (sin(pa_deg.to_radians()), cos(pa_deg.to_radians()));
        std::array::from_fn(|k| c * self.north[k] + s * self.east[k])
    }

    /// The galactocentric point `distance_pc` from the Sun along this direction.
    pub(super) fn at(&self, distance_pc: f64) -> [f64; 3] {
        std::array::from_fn(|k| SUN[k] + distance_pc * self.toward[k])
    }
}

fn load_catalogue() -> Vec<CataloguedGalaxy> {
    let table: Value = serde_json::from_str(include_str!("../../../../data/local_group_mcconnachie2012.json")).expect("McConnachie 2012 table");
    let galaxies = table["galaxies"].as_array().expect("galaxies");
    galaxies
        .iter()
        .map(|g| {
            let number = |key: &str| g[key].as_f64();
            let kpc = |key: &str| number(key).map(|v| 1000.0 * v);
            let (ra_deg, dec_deg) = (number("ra_deg").expect("ra"), number("dec_deg").expect("dec"));
            let distance_pc = kpc("distance_kpc").expect("distance");
            let name = g["name"].as_str().expect("name").to_string();
            let modelled = LocalGroupGalaxy::ALL.into_iter().find(|m| m.catalogue_name() == name);
            CataloguedGalaxy {
                subgroup: match g["subgroup"].as_str() {
                    Some("milky_way") => Subgroup::MilkyWay,
                    Some("andromeda") => Subgroup::Andromeda,
                    _ => Subgroup::Rest,
                },
                morphology: g["type"].as_str().unwrap_or("").to_string(),
                ra_deg,
                dec_deg,
                distance_pc,
                distance_error_pc: kpc("distance_err_kpc"),
                barycentre_distance_pc: kpc("distance_lg_kpc"),
                position_pc: SkyBasis::new(ra_deg, dec_deg).at(distance_pc),
                heliocentric_velocity_km_s: number("v_helio_km_s"),
                apparent_v: number("v0_mag"),
                absolute_v: number("abs_v_mag"),
                half_light_arcmin: number("half_light_arcmin"),
                half_light_pc: number("half_light_pc"),
                ellipticity: number("ellipticity"),
                position_angle_deg: number("pa_deg"),
                central_surface_brightness_v: number("mu_v0"),
                stellar_mass_solar: number("stellar_mass_msun"),
                hi_mass_solar: number("hi_mass_msun"),
                metallicity_fe_h: number("fe_h"),
                modelled,
                name,
            }
        })
        .collect()
}
