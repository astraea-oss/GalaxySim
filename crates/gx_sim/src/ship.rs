//! Ship configuration and what it implies for the drives.

use crate::constants::*;
use gx_core::units::{STANDARD_GRAVITY, TONNE};
use serde::{Deserialize, Serialize};

/// A ship as the simulation sees it. Real builds will come from SM2 blocks.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
pub struct ShipConfig {
    pub name: String,
    pub mass_t: f64,
    /// Conventional thrust, N.
    pub thrust_n: f64,
    pub jump_blocks: f64,
    pub reactor_mw: f64,
    /// Power the ship's other systems need, MW.
    pub systems_mw: f64,
}

impl ShipConfig {
    pub fn preset(name: &str) -> Option<ShipConfig> {
        let (mass_t, thrust_g, jump_blocks, reactor_mw, systems_mw) = match name {
            "scout" => (10.0, 30.0, 1.0, 2.0, 0.5),
            "reference" => (1_000.0, 25.0, 50.0, 80.0, 20.0),
            "capital" => (1_000_000.0, 2.5, 50_000.0, 20_000.0, 5_000.0),
            _ => return None,
        };
        Some(ShipConfig { name: name.into(), mass_t, thrust_n: thrust_g * STANDARD_GRAVITY * mass_t * TONNE,
                          jump_blocks, reactor_mw, systems_mw })
    }

    pub fn validate(&self) -> Result<(), String> {
        let values = [self.mass_t, self.thrust_n, self.jump_blocks, self.reactor_mw, self.systems_mw];
        if values.iter().any(|v| !v.is_finite() || *v < 0.0) || self.mass_t <= 0.0 {
            return Err("ship values must be finite and non-negative, with positive mass".into());
        }
        Ok(())
    }

    pub fn mass_kg(&self) -> f64 {
        self.mass_t * TONNE
    }

    pub fn thrust_acceleration(&self) -> f64 {
        self.thrust_n / self.mass_kg()
    }

    pub fn field_length_m(&self) -> f64 {
        FIELD_L_REF_M * libm::pow(self.mass_t / MASS_REF_T, FIELD_L_EXPONENT)
    }

    pub fn g_block(&self) -> f64 {
        G_BLOCK_REF * libm::pow(MASS_REF_T / self.mass_t, G_BLOCK_EXPONENT)
    }

    /// Energy for a jump of `ly` light years, MJ.
    pub fn jump_energy_mj(&self, ly: f64) -> f64 {
        JUMP_ENERGY_PER_LY * libm::pow(self.mass_t, JUMP_MASS_EXPONENT) * ly
    }

    pub fn jump_capacity_mj(&self) -> f64 {
        JUMP_BLOCK_MJ * self.jump_blocks
    }

    pub fn jump_range_ly(&self) -> f64 {
        self.jump_capacity_mj() / (JUMP_ENERGY_PER_LY * libm::pow(self.mass_t, JUMP_MASS_EXPONENT))
    }

    /// Charging power at full rate, MW: limited by the blocks and by the reactor.
    pub fn max_charge_mw(&self) -> f64 {
        (JUMP_BLOCK_MW * self.jump_blocks).min(self.reactor_mw)
    }
}

/// Speed cap of the grav engine for field strength g and tidal shear T.
pub fn grav_cap(ship: &ShipConfig, g: f64, tidal: f64) -> (f64, f64, f64) {
    let s = if g <= G_MIN { 0.0 } else { (libm::log(g / G_MIN) / libm::log(G_FULL / G_MIN)).clamp(0.0, 1.0) };
    let c = (1.0 - tidal * ship.field_length_m() / tau()).clamp(0.0, 1.0);
    (E_MAX * s * c, s, c)
}

/// Radius of a body's tidal exclusion for this ship (single-body approximation): C = 0 inside.
pub fn exclusion_radius(ship: &ShipConfig, gm: f64) -> f64 {
    libm::cbrt(2.0 * gm * ship.field_length_m() / tau())
}

/// Charging slows by this factor deeper in a well.
pub fn well_penalty(g: f64) -> f64 {
    libm::pow((g / G_QUIET).max(1.0), WELL_EXPONENT)
}

#[cfg(test)]
mod tests {
    use super::*;
    use gx_core::units::{AU, GM_EARTH, GM_SUN, R_EARTH};

    #[test]
    fn presets_match_the_spec_table() {
        let reference = ShipConfig::preset("reference").unwrap();
        let scout = ShipConfig::preset("scout").unwrap();
        let capital = ShipConfig::preset("capital").unwrap();
        assert!((reference.jump_range_ly() - 33.0).abs() < 1e-9);
        assert!((scout.jump_range_ly() - 14.22).abs() < 0.01, "{}", scout.jump_range_ly());
        assert!((capital.jump_range_ly() - 330.0).abs() < 1e-6);
        // Full-range quiet spool: capacity / charge power.
        assert!((reference.jump_capacity_mj() / reference.max_charge_mw() - 30.0).abs() < 1e-9);
        assert!((capital.jump_capacity_mj() / capital.max_charge_mw() - 75.0).abs() < 1e-9);
    }

    #[test]
    fn blocked_zones() {
        let reference = ShipConfig::preset("reference").unwrap();
        let capital = ShipConfig::preset("capital").unwrap();
        let sun = |ship: &ShipConfig| (GM_SUN / ship.g_block()).sqrt() / AU;
        let earth = |ship: &ShipConfig| (GM_EARTH / ship.g_block()).sqrt() / R_EARTH;
        assert!((sun(&reference) - 0.2435).abs() < 0.001);
        assert!((sun(&capital) - 0.344).abs() < 0.001);
        assert!((earth(&reference) - 9.9).abs() < 0.1);
        assert!((earth(&capital) - 14.0).abs() < 0.1);
    }

    #[test]
    fn grav_engine_limits() {
        let reference = ShipConfig::preset("reference").unwrap();
        // Tidal exclusion at 2.5 R⊕ around Earth.
        let r = 2.5 * R_EARTH;
        let (cap, _, c) = grav_cap(&reference, GM_EARTH / (r * r), 2.0 * GM_EARTH / (r * r * r));
        assert!(c.abs() < 1e-12 && cap.abs() < 1e-3);
        // Sun at 1 au: full throttle; S at 5 au about 0.68.
        let g1 = GM_SUN / (AU * AU);
        let (_, s1, _) = grav_cap(&reference, g1, 0.0);
        let (_, s5, _) = grav_cap(&reference, g1 / 25.0, 0.0);
        assert!(s1 > 0.99 && (s5 - 0.681).abs() < 0.005, "{s1} {s5}");
        assert!((well_penalty(g1) - 5.68).abs() < 0.02);
    }
}
