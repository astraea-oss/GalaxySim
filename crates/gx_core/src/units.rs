//! SI constants and conversions. Internally everything is SI (m, s, kg); players see light years
//! between stars, au inside systems and km near bodies.

/// Newtonian constant of gravitation, m³ kg⁻¹ s⁻² (CODATA 2018).
pub const G: f64 = 6.674_30e-11;
/// Speed of light, m s⁻¹ (exact).
pub const C: f64 = 299_792_458.0;
/// Astronomical unit, m (IAU 2012, exact).
pub const AU: f64 = 149_597_870_700.0;
/// Parsec, m (IAU 2015: 648000/π au).
pub const PC: f64 = AU * 648_000.0 / core::f64::consts::PI;
/// Julian year, s.
pub const YEAR: f64 = 365.25 * 86_400.0;
/// Light year (Julian), m.
pub const LY: f64 = C * YEAR;
/// Nominal solar mass parameter GM☉, m³ s⁻² (IAU 2015 B3), and the derived mass.
pub const GM_SUN: f64 = 1.327_124_4e20;
pub const M_SUN: f64 = GM_SUN / G;
/// Parsec in centimetres, for interstellar densities (cm⁻³) and columns (cm⁻²).
pub const PC_CM: f64 = PC * 100.0;
/// Mean mass of a hydrogen atom, kg: the standard atomic weight 1.00794 u (CIAAW 2007) times the
/// atomic mass constant 1.660 539 × 10⁻²⁷ kg (CODATA 2018).
pub const HYDROGEN_MASS: f64 = 1.673_557_5e-27;
/// Mass of the Galaxy's gas per mass of its hydrogen, helium and heavier elements included. Sources
/// that state another factor for their own numbers keep it.
pub const GAS_PER_HYDROGEN: f64 = 1.36;
/// Hydrogen atoms per cm² in a column of 1 M☉ pc⁻² of hydrogen (about 1.25 × 10²⁰).
pub const HYDROGEN_CM2_PER_SOLAR_MASS_PC2: f64 = M_SUN / HYDROGEN_MASS / (PC_CM * PC_CM);
/// Nominal Earth GM and radius (IAU 2015 B3).
pub const GM_EARTH: f64 = 3.986_004e14;
pub const M_EARTH: f64 = GM_EARTH / G;
pub const R_EARTH: f64 = 6.378_1e6;
/// Nominal solar and Jovian equatorial radii (IAU 2015 B3), m.
pub const R_SUN: f64 = 6.957e8;
pub const R_JUPITER: f64 = 7.149_2e7;
/// Standard gravity, m s⁻² (for "g" units of thrust).
pub const STANDARD_GRAVITY: f64 = 9.806_65;
/// One tonne, kg.
pub const TONNE: f64 = 1_000.0;

pub fn pc_to_ly(pc: f64) -> f64 {
    pc * PC / LY
}

pub fn ly_to_pc(ly: f64) -> f64 {
    ly * LY / PC
}

/// Hydrogen surface density (M☉ pc⁻²) of a column of `n` hydrogen atoms per cm².
pub fn hydrogen_cm2_to_solar_mass_pc2(n: f64) -> f64 {
    n / HYDROGEN_CM2_PER_SOLAR_MASS_PC2
}

pub fn m_to_au(m: f64) -> f64 {
    m / AU
}

pub fn au_to_m(au: f64) -> f64 {
    au * AU
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn conversions() {
        assert!((pc_to_ly(1.0) - 3.261_563_777).abs() < 1e-8);
        assert!((ly_to_pc(pc_to_ly(12.5)) - 12.5).abs() < 1e-12);
        assert!((m_to_au(au_to_m(5.2)) - 5.2).abs() < 1e-15);
        // GM☉ / (1 au)² is the Sun's pull at Earth: 5.93 mm s⁻².
        assert!((GM_SUN / (AU * AU) - 5.930e-3).abs() < 1e-6);
        // 1 M☉ pc⁻² of hydrogen is 1.25 × 10²⁰ atoms cm⁻².
        assert!((HYDROGEN_CM2_PER_SOLAR_MASS_PC2 / 1.249e20 - 1.0).abs() < 1e-3);
        assert!((hydrogen_cm2_to_solar_mass_pc2(HYDROGEN_CM2_PER_SOLAR_MASS_PC2) - 1.0).abs() < 1e-15);
    }
}
