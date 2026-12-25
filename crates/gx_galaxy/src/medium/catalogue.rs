//! **Catalogued** clouds near Sol (ADR 0002) and the completeness rule that hands the rest of the
//! sky to **seeded** clouds.
//!
//! The clouds come from `data/catalogued_clouds.json`, our own segmentation of 3D dust maps written
//! by the hand-run `gx_stats reduce-clouds` (ADR 0003; `data/README.md`), followed by the known
//! **Bok globules** with distances from `data/local_clouds.json` (`gx_stats reduce-local`), which
//! lie below the segmentation's completeness limit and are wholly molecular. Each cloud is split into a
//! molecular core (the gas behind more than the table's `molecular_av` of extinction) and an atomic
//! envelope (the rest, cold atomic gas), so dust-derived masses respect ADR 0001.
//!
//! Clouds of the regions whose young stars have been counted form stars at the published rate
//! (`data/cloud_star_formation.json`), shared among a region's clouds by molecular mass.
//!
//! Each catalogue has a footprint (a distance range, and the directions it covers) and detects a
//! cloud when its solid angle is at least Ω_min and its mean surface density at least Σ_min. Inside
//! the footprint every cloud of mass M ≥ M_min(d, l, b) = Σ_min Ω_min d² is therefore catalogued,
//! and seeded clouds are drawn only below it; outside every footprint M_min is infinite.
//!
//! Parsing the table's decimal numbers is exact and platform independent, and everything derived
//! from them uses basic `f64` arithmetic (ADR 0005).

use crate::model::SUN;
use gx_core::healpix;
use libm::{asin, atan2, sqrt};
use serde_json::Value;
use std::sync::OnceLock;

const TABLE: &str = include_str!("../../../../data/catalogued_clouds.json");
const LOCAL_TABLE: &str = include_str!("../../../../data/local_clouds.json");
const STAR_FORMATION_TABLE: &str = include_str!("../../../../data/cloud_star_formation.json");

/// One catalogue's footprint and detection thresholds.
#[derive(Debug)]
struct Footprint {
    sigma_min_solar_pc2: f64,
    omega_min_sr: f64,
    distance_min_pc: f64,
    distance_max_pc: f64,
    /// Directions covered, as the farthest covered distance (pc) per NESTED HEALPix pixel at this
    /// N_side (0 where the catalogue does not look); `None` covers the whole sky.
    sky: Option<(u32, Vec<f64>)>,
}

impl Footprint {
    fn contains(&self, h: [f64; 3], d: f64) -> bool {
        if d < self.distance_min_pc || d > self.distance_max_pc {
            return false;
        }
        match &self.sky {
            None => true,
            Some((nside, reach)) => d <= reach[healpix::vec2pix_nest(*nside, h) as usize],
        }
    }
}

/// One catalogued cloud in the model's galactocentric frame.
#[derive(Clone, Debug)]
pub(super) struct CataloguedCloud {
    pub centre_pc: [f64; 3],
    /// Hydrogen mass (M☉) and radius (pc) of the whole cloud.
    pub mass_solar: f64,
    pub radius_pc: f64,
    /// Hydrogen mass (M☉) and radius (pc) of its molecular core.
    pub molecular_mass_solar: f64,
    pub molecular_radius_pc: f64,
    /// The name of a named cloud (a known Bok globule).
    pub name: Option<String>,
    /// Published star formation rate (M☉ yr⁻¹) of its molecular core, where it has been measured.
    pub star_formation_rate: Option<f64>,
}

#[derive(Debug)]
pub(super) struct Catalogue {
    footprints: Vec<Footprint>,
    pub clouds: Vec<CataloguedCloud>,
}

fn number(v: &Value, key: &str) -> f64 {
    v[key].as_f64().unwrap_or_else(|| panic!("catalogue table: {key} is not a number"))
}

impl Catalogue {
    fn parse(text: &str) -> Catalogue {
        let table: Value = serde_json::from_str(text).expect("catalogued_clouds.json is valid JSON");
        let footprints = table["catalogues"]
            .as_array()
            .expect("catalogues")
            .iter()
            .map(|c| {
                let (t, f) = (&c["thresholds"], &c["footprint"]);
                let sky = f.get("distance_max_pc_by_pixel").map(|reach| {
                    let nside = f["nside"].as_u64().expect("footprint nside") as u32;
                    let reach: Vec<f64> = reach.as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
                    assert_eq!(reach.len() as u64, healpix::pixel_count(nside), "footprint pixel count");
                    (nside, reach)
                });
                Footprint {
                    sigma_min_solar_pc2: number(t, "sigma_min_solar_pc2"),
                    omega_min_sr: number(t, "omega_min_sr"),
                    distance_min_pc: number(f, "distance_min_pc"),
                    distance_max_pc: number(f, "distance_max_pc"),
                    sky,
                }
            })
            .collect();
        let columns: Vec<&str> = table["columns"].as_array().unwrap().iter().map(|c| c.as_str().unwrap()).collect();
        let col = |name: &str| columns.iter().position(|c| *c == name).unwrap_or_else(|| panic!("column {name}"));
        let (x, y, z) = (col("x_pc"), col("y_pc"), col("z_pc"));
        let (m, r, mm, mr) = (col("mass_solar"), col("radius_pc"), col("molecular_mass_solar"), col("molecular_radius_pc"));
        let clouds = table["clouds"]
            .as_array()
            .unwrap()
            .iter()
            .map(|row| {
                let v = |k: usize| row[k].as_f64().unwrap();
                CataloguedCloud {
                    centre_pc: galactocentric([v(x), v(y), v(z)]),
                    mass_solar: v(m),
                    radius_pc: v(r),
                    molecular_mass_solar: v(mm),
                    molecular_radius_pc: v(mr),
                    name: None,
                    star_formation_rate: None,
                }
            })
            .collect();
        Catalogue { footprints, clouds }
    }

    /// Append the known Bok globules: spheres of molecular gas, no envelope.
    fn with_globules(mut self, text: &str) -> Catalogue {
        let table: Value = serde_json::from_str(text).expect("local_clouds.json is valid JSON");
        for g in table["bok_globules"].as_array().expect("bok_globules") {
            let (mass, radius) = (number(g, "mass_solar"), number(g, "radius_pc"));
            self.clouds.push(CataloguedCloud {
                centre_pc: galactocentric([number(g, "x_pc"), number(g, "y_pc"), number(g, "z_pc")]),
                mass_solar: mass,
                radius_pc: radius,
                molecular_mass_solar: mass,
                molecular_radius_pc: radius,
                name: Some(g["name"].as_str().expect("globule name").to_string()),
                star_formation_rate: None,
            });
        }
        self
    }

    /// Give the clouds of each region with a published star formation rate their shares of it, by
    /// molecular mass.
    fn with_star_formation(mut self, text: &str) -> Catalogue {
        let table: Value = serde_json::from_str(text).expect("cloud_star_formation.json is valid JSON");
        for region in table["clouds"].as_array().expect("clouds") {
            let v = |k: usize| region[k].as_f64().unwrap_or_else(|| panic!("cloud_star_formation.json: column {k} of {region}"));
            let mut members: Vec<&mut CataloguedCloud> = self
                .clouds
                .iter_mut()
                .filter(|c| {
                    let h = heliocentric(c.centre_pc);
                    let d = sqrt(h[0] * h[0] + h[1] * h[1] + h[2] * h[2]);
                    let (l, b) = (atan2(h[1], h[0]).to_degrees(), asin(h[2] / d).to_degrees());
                    let past = l - v(1);
                    let within = past - 360.0 * libm::floor(past / 360.0) < v(2) - v(1);
                    within && (v(3)..v(4)).contains(&b) && (v(5)..v(6)).contains(&d) && c.molecular_mass_solar > 0.0
                })
                .collect();
            let mass: f64 = members.iter().map(|c| c.molecular_mass_solar).sum();
            for cloud in &mut members {
                cloud.star_formation_rate = Some(1.0e-6 * v(7) * cloud.molecular_mass_solar / mass);
            }
        }
        self
    }

    /// The catalogue, parsed once.
    pub fn get() -> &'static Catalogue {
        static CATALOGUE: OnceLock<Catalogue> = OnceLock::new();
        CATALOGUE.get_or_init(|| Catalogue::parse(TABLE).with_star_formation(STAR_FORMATION_TABLE).with_globules(LOCAL_TABLE))
    }

    /// M_min (M☉) at the heliocentric Galactic Cartesian offset `h` (pc): Σ_min Ω_min d² of the
    /// catalogue whose footprint holds `h`, infinite outside every footprint.
    pub fn completeness_mass(&self, h: [f64; 3]) -> f64 {
        let d = sqrt(h[0] * h[0] + h[1] * h[1] + h[2] * h[2]);
        self.footprints
            .iter()
            .find(|f| f.contains(h, d))
            .map_or(f64::INFINITY, |f| f.sigma_min_solar_pc2 * f.omega_min_sr * d * d)
    }
}

/// Heliocentric Galactic Cartesian (pc; x toward l = 0, y toward l = 90°, z north) to the model's
/// galactocentric frame, in which the Sun sits at `SUN` on the +x axis.
pub(super) fn galactocentric(h: [f64; 3]) -> [f64; 3] {
    [SUN[0] - h[0], SUN[1] + h[1], SUN[2] + h[2]]
}

/// The inverse of [`galactocentric`].
pub(super) fn heliocentric(g: [f64; 3]) -> [f64; 3] {
    [SUN[0] - g[0], g[1] - SUN[1], g[2] - SUN[2]]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frames_round_trip_and_the_galactic_centre_lies_toward_l_zero() {
        let h = heliocentric([0.0, 0.0, 0.0]);
        assert!(h[0] > 8000.0 && h[1] == 0.0 && h[2] < 0.0, "{h:?}");
        let g = [1234.5, -678.9, 42.0];
        assert_eq!(galactocentric(heliocentric(g)), g);
    }

    #[test]
    fn a_partial_sky_footprint_covers_only_its_pixels() {
        let text = r#"{
            "catalogues": [{"thresholds": {"sigma_min_solar_pc2": 3.0, "omega_min_sr": 1e-4},
                            "footprint": {"distance_min_pc": 100.0, "distance_max_pc": 3000.0, "nside": 1,
                                          "distance_max_pc_by_pixel": [3000, 3000, 3000, 3000, 2000, 0, 0, 0, 0, 0, 0, 0]}}],
            "columns": ["catalogue", "x_pc", "y_pc", "z_pc", "mass_solar", "radius_pc", "molecular_mass_solar", "molecular_radius_pc"],
            "clouds": []
        }"#;
        let c = Catalogue::parse(text);
        // Toward the north pole (pixels 0–3) out to 3 kpc; along x on the equator (pixel 4) to 2 kpc.
        assert_eq!(c.completeness_mass([0.0, 0.0, 2500.0]), 3.0 * 1e-4 * 2500.0 * 2500.0);
        assert_eq!(c.completeness_mass([1500.0, 0.0, 0.0]), 3.0 * 1e-4 * 1500.0 * 1500.0);
        assert_eq!(c.completeness_mass([2500.0, 0.0, 0.0]), f64::INFINITY);
        assert_eq!(c.completeness_mass([0.0, 0.0, -1000.0]), f64::INFINITY);
        assert_eq!(c.completeness_mass([0.0, 0.0, 50.0]), f64::INFINITY);
    }
}
