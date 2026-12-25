//! GALEX's two ultraviolet bands. Starlight comes from stellar photometry (`photometry`), dimmed by
//! the medium's extinction and scattered by its dust (`scatter`) like the optical bands.

/// An ultraviolet band the bake supports, in AB magnitudes. Hydrogen's two-photon light, C IV and
/// fluorescent molecular hydrogen are not modelled.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum UltravioletBand {
    /// GALEX FUV, 1340–1810 Å.
    Fuv,
    /// GALEX NUV, 1690–3010 Å.
    Nuv,
}

const HC_J_M: f64 = 1.986_445_857e-25;

impl UltravioletBand {
    pub const ALL: [UltravioletBand; 2] = [UltravioletBand::Fuv, UltravioletBand::Nuv];

    /// Pivot wavelength and effective width (Å), from the SVO Filter Profile Service (Rodrigo &
    /// Solano 2020), GALEX/GALEX.FUV and GALEX/GALEX.NUV.
    pub(crate) fn pivot_and_width_angstrom(self) -> (f64, f64) {
        match self {
            UltravioletBand::Fuv => (1535.079, 265.567),
            UltravioletBand::Nuv => (2300.785, 768.314),
        }
    }
    /// Pivot wavelength (µm).
    pub fn wavelength_um(self) -> f64 {
        self.pivot_and_width_angstrom().0 * 1e-4
    }
    /// Effective frequency width (Hz).
    pub fn frequency_width_hz(self) -> f64 {
        let (pivot, width) = self.pivot_and_width_angstrom();
        299_792_458. * width * 1e-10 / (pivot * 1e-10).powi(2)
    }
    /// Mean photon intensity (photons cm⁻² s⁻¹ sr⁻¹ Å⁻¹, the unit of diffuse ultraviolet surveys)
    /// of a band-integrated radiance (W m⁻² sr⁻¹).
    pub fn photon_units(self, radiance_w_m2_sr: f64) -> f64 {
        let (pivot, width) = self.pivot_and_width_angstrom();
        radiance_w_m2_sr / width * 1e-4 / (HC_J_M / (pivot * 1e-10))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 1 nW m⁻² sr⁻¹ of λI_λ is 50.3 photon units at any wavelength.
    #[test]
    fn photon_units_follow_from_the_photon_energy() {
        for b in UltravioletBand::ALL {
            let (pivot, width) = b.pivot_and_width_angstrom();
            assert!((b.photon_units(1e-9 * width / pivot) / 50.34 - 1.).abs() < 1e-3);
        }
    }
}
