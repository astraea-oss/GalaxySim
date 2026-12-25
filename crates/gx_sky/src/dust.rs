//! Infrared emission of interstellar dust heated by starlight: the ten infrared bands and the
//! emission per hydrogen nucleus against starlight intensity U, read from `data/dust_emission.json`
//! (our own run of the Draine & Li 2007 MW3.1_60 dust physics by `gx_stats prepare-dust-emission`;
//! see `data/README.md`). U is the starlight heating rate relative to Mathis, Mezger & Panagia
//! 1983's solar-neighbourhood field.
use serde_json::Value;
use std::sync::LazyLock;

/// An infrared band the bake supports: dust emission (PAH features, very small grains and big
/// grains) plus the stellar photospheres. Each is a top-hat standing in for a survey filter.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum InfraredBand {
    /// 3.3 µm PAH C–H stretch (JWST NIRCam F335M).
    Pah3_3,
    /// 7.7 µm PAH complex (JWST MIRI F770W, Spitzer IRAC 8.0).
    Pah7_7,
    /// 12 µm PAH and very small grains (IRAS 12, WISE W3).
    Mid12,
    /// 24 µm very small grains (Spitzer MIPS 24).
    Mid24,
    /// 70 µm warm big grains (Herschel PACS 70).
    Far70,
    /// 100 µm big grains (IRAS 100, PACS 100).
    Far100,
    /// 160 µm big grains at the peak (PACS 160).
    Far160,
    /// 250, 350 and 500 µm cold big grains (Herschel SPIRE).
    Submm250,
    Submm350,
    Submm500,
}

impl InfraredBand {
    pub const ALL: [InfraredBand; 10] = [
        InfraredBand::Pah3_3,
        InfraredBand::Pah7_7,
        InfraredBand::Mid12,
        InfraredBand::Mid24,
        InfraredBand::Far70,
        InfraredBand::Far100,
        InfraredBand::Far160,
        InfraredBand::Submm250,
        InfraredBand::Submm350,
        InfraredBand::Submm500,
    ];
    pub(crate) fn index(self) -> usize {
        self as usize
    }
    /// Nominal wavelength (µm).
    pub fn wavelength_um(self) -> f64 {
        TABLE.bands[self.index()].0
    }
    /// Top-hat edges (µm).
    pub fn edges_um(self) -> (f64, f64) {
        let (_, lo, hi) = TABLE.bands[self.index()];
        (lo, hi)
    }
    /// ln(λ₂/λ₁): band-integrated radiance is ⟨νI_ν⟩ times this.
    pub fn log_width(self) -> f64 {
        let (lo, hi) = self.edges_um();
        (hi / lo).ln()
    }
    /// Frequency width (Hz): ⟨I_ν⟩ is band-integrated radiance over this.
    pub fn frequency_width_hz(self) -> f64 {
        let (lo, hi) = self.edges_um();
        299_792_458e6 * (1. / lo - 1. / hi)
    }
}

/// Which grains: diffuse gas, or molecular gas, whose grains have 1.75× the far-IR opacity
/// beyond 100 µm and so radiate the same power colder (Planck 2014 XI).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DustState {
    Diffuse,
    Dense,
}

pub(crate) struct Variant {
    /// ln ⟨νj_ν⟩ per [U][band].
    emission: Vec<[f64; 10]>,
    power: Vec<f64>,
    /// MMP83-weighted absorption per H (cm²) in each starlight band.
    pub absorption: [f64; 5],
    pub dust_mass_per_hydrogen_mass: f64,
}

pub(crate) struct Table {
    bands: Vec<(f64, f64, f64)>,
    log_u: Vec<f64>,
    pub starlight_bands_um: [(f64, f64); 5],
    /// MMP83 energy density in each starlight band (erg cm⁻³).
    pub starlight_energy_density: [f64; 5],
    pub diffuse: Variant,
    pub dense: Variant,
}

impl Table {
    pub(crate) fn variant(&self, state: DustState) -> &Variant {
        match state {
            DustState::Diffuse => &self.diffuse,
            DustState::Dense => &self.dense,
        }
    }
    /// The MMP83 heating rate per H (erg s⁻¹), against which U is measured.
    pub(crate) fn mmp_heating(&self) -> f64 {
        (0..5).map(|b| 2.997_924_58e10 * self.starlight_energy_density[b] * self.diffuse.absorption[b]).sum()
    }
}

fn floats(v: &Value) -> Vec<f64> {
    v.as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect()
}

pub(crate) static TABLE: LazyLock<Table> = LazyLock::new(|| {
    let v: Value = serde_json::from_str(include_str!("../../../data/dust_emission.json")).expect("dust emission table");
    let nominal = floats(&v["bands_um"]);
    let edges: Vec<Vec<f64>> = v["band_edges_um"].as_array().unwrap().iter().map(floats).collect();
    let pairs = |key: &str| -> [(f64, f64); 5] {
        let rows: Vec<Vec<f64>> = v[key].as_array().unwrap().iter().map(floats).collect();
        std::array::from_fn(|i| (rows[i][0], rows[i][1]))
    };
    let variant = |w: &Value| Variant {
        emission: w["emission"].as_array().unwrap().iter().map(|row| {
            let r = floats(row);
            std::array::from_fn(|b| r[b].max(1e-300).ln())
        }).collect(),
        power: floats(&w["power"]),
        absorption: floats(&w["absorption_cm2"]).try_into().unwrap(),
        dust_mass_per_hydrogen_mass: w["dust_mass_per_hydrogen_mass"].as_f64().unwrap(),
    };
    Table {
        bands: nominal.iter().zip(&edges).map(|(&l, e)| (l, e[0], e[1])).collect(),
        log_u: floats(&v["u"]).iter().map(|u| u.ln()).collect(),
        starlight_bands_um: pairs("starlight_bands_um"),
        starlight_energy_density: floats(&v["starlight_energy_density"]).try_into().unwrap(),
        diffuse: variant(&v["diffuse"]),
        dense: variant(&v["dense"]),
    }
});

/// Position in ln U, extrapolating past the top of the table along the last segment.
fn locate(u: f64) -> (usize, f64) {
    let t = &TABLE.log_u;
    let x = u.max(1e-30).ln();
    let i = t.partition_point(|&a| a <= x).clamp(1, t.len() - 1) - 1;
    (i, (x - t[i]) / (t[i + 1] - t[i]))
}

/// ⟨νj_ν⟩ (W sr⁻¹ H⁻¹) of dust at the local dust-to-gas ratio heated by starlight of intensity U.
pub fn emission_per_hydrogen(band: InfraredBand, u: f64, state: DustState) -> f64 {
    if u <= 0. {
        return 0.;
    }
    let v = TABLE.variant(state);
    let floor = TABLE.log_u[0].exp();
    if u < floor {
        // Below the table: the emission keeps its shape and scales with the absorbed power.
        return v.emission[0][band.index()].exp() * u / floor;
    }
    let (i, f) = locate(u);
    let b = band.index();
    (v.emission[i][b] * (1. - f) + v.emission[i + 1][b] * f).exp()
}

/// The power radiated per H (W), equal to what the dust absorbs: proportional to U.
pub fn power_per_hydrogen(u: f64, state: DustState) -> f64 {
    let v = TABLE.variant(state);
    u * v.power[0] / TABLE.log_u[0].exp()
}

/// Dust mass per gram of hydrogen in the grain model behind the table (MW3.1_60): divide a
/// medium's dust column (g cm⁻²) by this times the hydrogen mass to express it as the hydrogen
/// that [`emission_per_hydrogen`] and [`power_per_hydrogen`] count.
pub fn dust_to_hydrogen_mass_ratio() -> f64 {
    TABLE.diffuse.dust_mass_per_hydrogen_mass
}
