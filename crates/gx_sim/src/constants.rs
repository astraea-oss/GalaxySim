//! Every provisional drive constant in one place (SM2 docs/specs/drives.md §2; moat rules in SM2 PLAN.md §2.3).

use gx_core::units::{GM_EARTH, R_EARTH};

/// Simulation ticks per second (fixed; time warp runs more ticks, never longer ones).
pub const TICK_HZ: u64 = 60;
pub const DT: f64 = 1.0 / TICK_HZ as f64;

/// Reference ship mass, tonnes.
pub const MASS_REF_T: f64 = 1_000.0;

// Grav engine.
/// Top field speed, m s⁻¹ (about 20 c).
pub const E_MAX: f64 = 6.0e9;
/// Field strength at which the whole throttle is unlocked (the Sun at 1 au), m s⁻².
pub const G_FULL: f64 = 6.0e-3;
/// Field strength below which the engine has nothing to push on (about 157 au from the Sun), m s⁻².
pub const G_MIN: f64 = 2.4e-7;
/// Field length of the reference ship and its mass exponent.
pub const FIELD_L_REF_M: f64 = 200.0;
pub const FIELD_L_EXPONENT: f64 = 1.0 / 6.0;
/// Tidal exclusion around Earth for the reference ship, in Earth radii.
pub const EXCLUSION_EARTH_RADII: f64 = 2.5;
/// Response time of the field velocity when speeding up, and when slowing down (6.3: braking faster
/// keeps the overshoot after cutting the throttle at 20 c near 0.04 au instead of 0.16 au).
pub const FIELD_RESPONSE_S: f64 = 4.0;
pub const FIELD_BRAKE_S: f64 = 1.0;
/// Turn rate, degrees per second.
pub const TURN_RATE_DEG_S: f64 = 90.0;

/// Tidal tolerance τ (m s⁻²): r_ex = (2 G M L / τ)^(1/3) is 2.5 R⊕ around Earth for the reference ship.
pub fn tau() -> f64 {
    let r = EXCLUSION_EARTH_RADII * R_EARTH;
    2.0 * GM_EARTH * FIELD_L_REF_M / (r * r * r)
}

// Jump drive.
/// Energy to jump one light year per tonne^(2/3), MJ: the reference ship (50 blocks) reaches 33 ly.
pub const JUMP_ENERGY_PER_LY: f64 = 15.0 / 33.0;
pub const JUMP_MASS_EXPONENT: f64 = 2.0 / 3.0;
/// Energy capacity and charge throughput per jump-drive block.
pub const JUMP_BLOCK_MJ: f64 = 30.0;
pub const JUMP_BLOCK_MW: f64 = 1.0;
/// Field strength at which charging is unimpeded, and the well-penalty exponent.
pub const G_QUIET: f64 = 1.0e-6;
pub const WELL_EXPONENT: f64 = 0.2;
/// Jump blocked where g ≥ G_BLOCK_REF (m₀/m)^G_BLOCK_EXPONENT.
pub const G_BLOCK_REF: f64 = 0.1;
pub const G_BLOCK_EXPONENT: f64 = 0.1;
/// Arrival search: directions per ring, first ring in block radii of the destination stars, growth, rings.
pub const ARRIVAL_DIRECTIONS: usize = 12;
pub const ARRIVAL_FIRST_RING: f64 = 3.0;
pub const ARRIVAL_RING_GROWTH: f64 = 1.5;
pub const ARRIVAL_RINGS: usize = 5;

/// Version of this table; recordings store it and refuse to replay against another.
pub const CONSTANTS_VERSION: u32 = 2;
