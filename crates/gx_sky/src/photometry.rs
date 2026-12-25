//! Stellar magnitudes in every optical and near-IR band the bake supports.
//!
//! V comes from the model's Gaia photometry (DR3 Table 5.9), as it always has. Every other band adds
//! a MIST v1.2 colour, BC_V − BC_X at the star's Teff, log g and [Fe/H] (`data/mist_colours.bin.gz`,
//! A_V = 0), so the canonical Gaia photometry stays the anchor. Stars with a temperature and
//! luminosity but no Gaia photometry use M_bol − BC_X directly.
//!
//! The GALEX bands add MIST colours the same way (`data/mist_ultraviolet.bin.gz`).
//!
//! The infrared bands carry each star's photosphere beyond Ks as a blackbody at its own
//! temperature, scaled to its Ks flux: band-mean F_ν = F_ν(Ks) ⟨B_ν(T)⟩ / B_ν(2.16 µm, T), as AB
//! magnitudes. Molecular bands, dusty envelopes of AGB stars and other excesses are left out.
use crate::{SkyBand, UltravioletBand, dust::InfraredBand};
use gx_galaxy::{
    Birth,
    extinction::Band,
    stellar::{Star, StellarGrid},
};
use std::{io::Read, sync::LazyLock};

/// The bands with a colour table, in the table's column order. Johnson–Cousins U B V R I and 2MASS
/// J H Ks are Vega magnitudes; SDSS u g r i z are AB magnitudes.
pub const BANDS: [Band; 13] = [
    Band::LandoltU,
    Band::LandoltB,
    Band::LandoltV,
    Band::LandoltR,
    Band::LandoltI,
    Band::TwoMassJ,
    Band::TwoMassH,
    Band::TwoMassKs,
    Band::SdssU,
    Band::SdssG,
    Band::SdssR,
    Band::SdssI,
    Band::SdssZ,
];
pub(crate) const N: usize = BANDS.len();
pub(crate) const V: usize = 2;
const KS: usize = 7;
/// Slots of starlight with a colour table: [`BANDS`], then the GALEX bands.
pub(crate) const STARLIT: usize = N + UltravioletBand::ALL.len();
/// Magnitude slots: the colour-table bands, then the infrared bands.
pub(crate) const SLOTS: usize = STARLIT + InfraredBand::ALL.len();

pub(crate) fn slot(band: Band) -> Option<usize> {
    BANDS.iter().position(|&b| b == band)
}

pub(crate) fn sky_slot(band: SkyBand) -> Option<usize> {
    match band {
        SkyBand::Optical(b) => slot(b),
        SkyBand::Ultraviolet(b) => Some(N + b as usize),
        SkyBand::Infrared(b) => Some(STARLIT + b.index()),
        SkyBand::Line(_) => None,
    }
}

/// Band-integrated flux (W m⁻²) of a zero-magnitude source in any slot (AB outside [`BANDS`]).
pub(crate) fn slot_zero_flux(slot: usize) -> f64 {
    match slot {
        s if s < N => zero_flux_w_m2(BANDS[s]).unwrap(),
        s if s < STARLIT => 3631e-26 * UltravioletBand::ALL[s - N].frequency_width_hz(),
        s => 3631e-26 * InfraredBand::ALL[s - STARLIT].frequency_width_hz(),
    }
}

/// ⟨B_ν(T)⟩ over a band divided by B_ν at the Ks pivot.
fn rayleigh_jeans_ratio(band: InfraredBand, t: f64) -> f64 {
    const HC_K: f64 = 14387.77; // µm K
    let b_nu = |lambda: f64| 1. / (lambda.powi(3) * (HC_K / (lambda * t)).exp_m1());
    let (lo, hi) = band.edges_um();
    let (nu_lo, nu_hi) = (1. / hi, 1. / lo);
    let steps = 16;
    let mean = (0..steps).map(|k| b_nu(1. / (nu_lo + (k as f64 + 0.5) / steps as f64 * (nu_hi - nu_lo)))).sum::<f64>() / steps as f64;
    mean / b_nu(2.1638606)
}

/// Band-integrated flux (W m⁻²) of a zero-magnitude source: the zero point (Jy) times c/λ_pivot² times
/// the effective width, from the SVO Filter Profile Service (Rodrigo & Solano 2020) for
/// Generic/Bessell, 2MASS and SLOAN/SDSS filters. SDSS uses the AB zero point, 3631 Jy.
pub fn zero_flux_w_m2(band: Band) -> Option<f64> {
    let (pivot, width, jansky) = FILTERS[slot(band)?];
    let pivot_m = pivot * 1e-10;
    Some(jansky * 1e-26 * 299_792_458. / (pivot_m * pivot_m) * width * 1e-10)
}

/// Effective frequency width (Hz) of a band in [`BANDS`]: band-integrated radiance over this is
/// the mean I_ν at its pivot wavelength.
pub fn frequency_width_hz(band: Band) -> Option<f64> {
    let (pivot, width, _) = FILTERS[slot(band)?];
    Some(299_792_458. * width * 1e-10 / (pivot * 1e-10).powi(2))
}

/// Pivot wavelength and effective width (Å) of a starlit slot, from the same SVO table.
pub(crate) fn pivot_and_width(slot: usize) -> (f64, f64) {
    if slot >= N {
        return UltravioletBand::ALL[slot - N].pivot_and_width_angstrom();
    }
    (FILTERS[slot].0, FILTERS[slot].1)
}

// (pivot wavelength Å, effective width Å, zero point Jy)
const FILTERS: [(f64, f64, f64); N] = [
    (3584.777, 640.400, 1699.710),
    (4371.071, 959.200, 3908.459),
    (5477.697, 893.100, 3630.217),
    (6498.088, 1591.000, 3056.928),
    (8020.142, 1495.100, 2415.650),
    (12393.089, 1520.259, 1594.0),
    (16494.947, 2410.182, 1024.0),
    (21638.606, 2506.189, 666.8),
    (3556.524, 540.971, 3631.0),
    (4702.495, 1064.683, 3631.0),
    (6175.579, 1055.513, 3631.0),
    (7489.977, 1102.565, 3631.0),
    (8946.710, 1164.015, 3631.0),
];

/// Radiance (W m⁻² sr⁻¹) of a surface at 0 mag/arcsec² in a band.
pub fn zero_radiance(band: Band) -> Option<f64> {
    zero_flux_w_m2(band).map(|f| f * 206_264.806f64.powi(2))
}

/// Bolometric corrections in `M` bands.
struct Colours<const M: usize> {
    feh: Vec<f64>,
    log_teff: Vec<f64>,
    logg: Vec<f64>,
    bc: Vec<[f32; M]>,
}

static COLOURS: LazyLock<Colours<N>> = LazyLock::new(|| read_colours(include_bytes!("../../../data/mist_colours.bin.gz")));
static ULTRAVIOLET: LazyLock<Colours<2>> = LazyLock::new(|| read_colours(include_bytes!("../../../data/mist_ultraviolet.bin.gz")));

fn read_colours<const M: usize>(table: &[u8]) -> Colours<M> {
    let mut data = Vec::new();
    flate2::read::GzDecoder::new(table)
        .read_to_end(&mut data)
        .expect("colour table");
    assert_eq!(&data[..8], b"GXBC0001");
    let mut at = 8;
    let mut take = |n: usize| {
        at += n;
        data[at - n..at].to_vec()
    };
    let mut u32s = || u32::from_le_bytes(take(4).try_into().unwrap()) as usize;
    let (metals, temperatures, gravities, bands) = (u32s(), u32s(), u32s(), u32s());
    assert_eq!(bands, M);
    let mut f64s = |n: usize| -> Vec<f64> { (0..n).map(|_| f64::from_le_bytes(take(8).try_into().unwrap())).collect() };
    let log_teff = f64s(temperatures).into_iter().map(f64::log10).collect();
    let logg = f64s(gravities);
    let mut take = |n: usize| {
        at += n;
        data[at - n..at].to_vec()
    };
    let mut feh = Vec::new();
    let mut bc = Vec::new();
    for _ in 0..metals {
        feh.push(f64::from_le_bytes(take(8).try_into().unwrap()));
        for _ in 0..temperatures * gravities {
            bc.push(std::array::from_fn(|_| f32::from_le_bytes(take(4).try_into().unwrap())));
        }
    }
    Colours {
        feh,
        log_teff,
        logg,
        bc,
    }
}

fn bracket(axis: &[f64], x: f64) -> (usize, f64) {
    let i = axis.partition_point(|&a| a <= x).clamp(1, axis.len() - 1) - 1;
    (i, ((x - axis[i]) / (axis[i + 1] - axis[i])).clamp(0., 1.))
}

/// Bolometric corrections, trilinear in [Fe/H], log Teff and log g, clamped to the grid.
fn bolometric_corrections<const M: usize>(c: &Colours<M>, feh: f64, teff: f64, logg: f64) -> [f64; M] {
    let (i, a) = bracket(&c.feh, feh);
    let (j, b) = bracket(&c.log_teff, teff.log10());
    let (k, g) = bracket(&c.logg, logg);
    let (nt, ng) = (c.log_teff.len(), c.logg.len());
    let mut out = [0.; M];
    for (di, wi) in [(0, 1. - a), (1, a)] {
        for (dj, wj) in [(0, 1. - b), (1, b)] {
            for (dk, wk) in [(0, 1. - g), (1, g)] {
                let row = &c.bc[((i + di) * nt + j + dj) * ng + k + dk];
                for (o, v) in out.iter_mut().zip(row) {
                    *o += wi * wj * wk * f64::from(*v);
                }
            }
        }
    }
    out
}

// Approximate Johnson V from the model's Gaia photometry (DR3 Table 5.9).
fn gaia_v(star: &Star) -> Option<f64> {
    let c = star.bp_rp?.clamp(-0.5, 5.);
    Some(star.absolute_g? + 0.02704 + c * (-0.01424 + c * (0.2156 - 0.01426 * c)))
}

/// Absolute magnitudes in slot order ([`BANDS`], then the GALEX and infrared bands in AB), with bolometric
/// luminosity (L☉) and temperature (K), or None for objects without photometry.
pub(crate) fn absolute_magnitudes(b: &Birth) -> Option<([f64; SLOTS], f64, f64)> {
    let star = StellarGrid::get().evolve(b);
    let v = gaia_v(&star);
    let (Some(teff), Some(luminosity), Some(radius)) = (star.temperature, star.luminosity, star.radius()) else {
        return None;
    };
    let logg = 4.438 + star.mass.log10() - 2. * radius.log10();
    let bc = bolometric_corrections(&COLOURS, b.feh, teff, logg);
    let uv = bolometric_corrections(&ULTRAVIOLET, b.feh, teff, logg);
    let optical: [f64; N] = match v {
        Some(v) => std::array::from_fn(|i| v + bc[V] - bc[i]),
        None => std::array::from_fn(|i| 4.74 - 2.5 * luminosity.log10() - bc[i]),
    };
    // Ks (Vega, 666.8 Jy) to F_ν, then AB magnitudes against 3631 Jy.
    let ks_jansky = 666.8 * 10f64.powf(-0.4 * optical[KS]);
    let magnitudes = std::array::from_fn(|i| {
        match i {
            i if i < N => optical[i],
            // The same anchor as the optical bands: V where there is Gaia photometry, else M_bol.
            i if i < STARLIT => optical[V] + bc[V] - uv[i - N],
            i => -2.5 * (ks_jansky * rayleigh_jeans_ratio(InfraredBand::ALL[i - STARLIT], teff) / 3631.).log10(),
        }
    });
    Some((magnitudes, luminosity, teff))
}

/// A star's absolute magnitude in a band (Vega for U–Ks, AB for SDSS), or None if the band has no
/// colour table or the object no photometry.
pub fn absolute_magnitude(b: &Birth, band: Band) -> Option<f64> {
    Some(absolute_magnitudes(b)?.0[slot(band)?])
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The Sun's absolute NUV is 10.16 AB (Willmer 2018, ApJS 236, 47, Table 3); its FUV light is
    /// chromospheric, which photospheric models lack, so only NUV is compared.
    #[test]
    fn a_solar_twin_has_the_suns_near_ultraviolet_magnitude() {
        let sun = Birth {
            cell: [0; 3],
            population: 0,
            index: 0,
            position_pc: gx_galaxy::model::SUN,
            initial_mass: 0.98,
            age_gyr: 4.57,
            feh: 0.0,
            group_id: None,
            component: 0,
            system_size: 1,
            orbit: None,
            evolution: Default::default(),
        };
        let nuv = absolute_magnitudes(&sun).unwrap().0[N + 1];
        assert!((nuv - 10.16).abs() < 0.3, "{nuv}");
    }
}
