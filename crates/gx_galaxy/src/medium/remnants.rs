//! **Supernova remnants**, **superbubbles** and **pulsar wind nebulae**: what dead massive stars
//! leave in the **interstellar medium**. Private to `medium`; callers see [`Remnant`]s through
//! [`super::Medium::remnants`], [`super::Medium::remnant`] and the identity a sample reports.
//!
//! Sources (spec #37 "Supernova remnants"):
//! - **Collapse supernovae of young-group stars.** Every massive member of every young group is
//!   followed through [`StellarGrid::collapse`], the same evolution that makes its neutron star or
//!   black hole, binaries included; the time since its collapse is the group's age minus its
//!   collapse age. Its remnant is centred on its compact object.
//! - **Collapse supernovae of older field stars.** Stars of 8 M☉ live 42 Myr, longer than the
//!   30 Myr young-group window, so the youngest field stars (8 M☉ up to the mass whose lifetime is
//!   the window, ~9.2 M☉, about 16% of collapses) die among the field population, which cannot be
//!   enumerated galaxy-wide. They are seeded at the young groups' formation rate (molecular gas over its
//!   depletion time, taken as steady over the last 42 Myr) and IMF, with a neutron star but no link to
//!   a field star record.
//! - **Type Ia supernovae**, seeded across the old disc and bulge at 0.54 ± 0.12 per century (Li et
//!   al. 2011, MNRAS 412, 1473, the Milky Way as an Sbc of its mass). The rate per stellar mass
//!   follows the delay-time distribution ∝ t⁻¹ (Maoz & Mannucci 2012, PASA 29, 447), so the old
//!   thick disc and bulge (mean ages ~10 Gyr) make 0.4 as many per M☉ as the thin disc (~4 Gyr):
//!   with Bland-Hawthorn & Gerhard 2016's masses (thin 3.5, thick 0.6, bulge and bar 1.6 ×10¹⁰ M☉)
//!   the shares are 0.80, 0.055 and 0.145. Thin and thick discs are double exponentials (Jurić et
//!   al. 2008 scales, `model::DISCS`); the bulge is a Gaussian of `model::BULGE_SCALES_PC` along the
//!   bar.
//! - **Catalogued remnants** (ADR 0002): every remnant of Green's 2024 catalogue with a distance
//!   (Ranasinghe & Leahy 2022), `data/catalogued_remnants.json`. Within the catalogue's completeness
//!   (1 GHz surface brightness ≥ 10⁻²⁰ W m⁻² Hz⁻¹ sr⁻¹, Green 2015's limit, and either within 1 kpc,
//!   where Ranasinghe & Leahy take selection effects to vanish, or at least 4′ across, below which
//!   Green 2015 finds remnants under-represented) they replace the derived remnants, whose stars
//!   keep their compact objects ([`super::Medium::replaced_remnants`] lists those left out). The
//!   fainter catalogued remnants beyond 1 kpc are added to the derived ones (~130 among ~5000).
//!
//! Structure: each supernova releases E = 10⁵¹ erg into ambient gas of the medium's smooth phases
//! at its site (hydrogen density n₀, gas density 1.36 m_H n₀).
//! - Ejecta-dominated and Sedov–Taylor stages: Truelove & McKee 1999 (ApJS 120, 299), uniform ejecta
//!   (n = 0) in uniform gas (s = 0), Table 5: R* = 2.01 t*(1 + 1.72 t*^{3/2})^{−2/3} until
//!   t*_ST = 0.495, then R* = (1.42 t* − 0.254)^{2/5}, in units R_ch = M_ej^{1/3} ρ₀^{−1/3} and
//!   t_ch = E^{−1/2} M_ej^{5/6} ρ₀^{−1/3}.
//! - Radiative (pressure-driven snowplough) stage: Cioffi, McKee & Bertschinger 1988 (ApJ 334, 252):
//!   from t_PDS = 1.33×10⁴ yr E₅₁^{3/14} ζ^{−5/14} n₀^{−4/7}, R = R(t_PDS)(4t/3t_PDS − 1/3)^{3/10},
//!   continuous in radius and speed; ζ is the metallicity relative to solar (the thin disc's radial
//!   [Fe/H] gradient). Their later momentum-conserving stage starts at ≳ 10² t_PDS, after merger.
//! - Merger: a remnant fades into the medium when its shock slows to β = 2 times the ambient signal
//!   speed (Cioffi et al. 1988's merger criterion): the fast magnetosonic speed, the thermal sound
//!   speed of the phase mix in quadrature with 10 km s⁻¹ of turbulence and the Alfvén speed of a
//!   5 µG field (below it the disturbance is no longer a shock). Near the Sun this is a few ×10⁵ yr;
//!   in thin hot gas it is far sooner.
//! - Remnants are smooth spheres: the turbulent noise of the medium around them (#46) does not shape
//!   their shells into filaments.
//!
//! Superbubbles (groups with two or more supernovae so far): the wind-bubble solution of Weaver et
//! al. 1977 (ApJ 218, 377, eqs. 51, 37 and 41 as scaled there) with the mean mechanical luminosity
//! L = N E / t of the N supernovae since the first: R = 27 pc L₃₆^{1/5} n₀^{−1/5} t₆^{3/5},
//! T = 1.6×10⁶ K L₃₆^{8/35} n₀^{2/35} t₆^{−6/35}, n = 0.01 cm⁻³ L₃₆^{6/35} n₀^{19/35} t₆^{−22/35}. A
//! bubble stalls when its interior pressure (2.3 n k T) falls to the ambient pressure, the gas's
//! ρ₀ c_eff² plus the 5 µG field's B²/8π (pressure confinement, Oey & García-Segura 2004, ApJ 613,
//! 302, who find the field's share matters), and the ambient gas then
//! refills it in a crossing time R/c_eff. Later supernovae of the group
//! explode inside it: into its interior density, merging when they reach its wall. Blowout out of
//! the disc is not modelled.
//!
//! Pulsar wind nebulae surround neutron stars younger than 20 kyr: R = C (E_w/E)^{1/5} V₀ t in the
//! freely expanding ejecta, with V₀ = (10E/3M_ej)^{1/2} and C = 0.839, and R_snr (E_w/E)^{1/3} once
//! the reverse shock confines them in the Sedov interior, whichever is smaller (van der Swaluw et
//! al. 2001, A&A 380, 309; E_w is the wind's injected energy, their L₀ t). Each neutron star's
//! spin-down comes from Faucher-Giguère & Kaspi 2006's (ApJ 643, 332) birth distributions,
//! P₀ ~ N(300 ms, 150 ms) and log B ~ N(12.65, 0.55), through magnetic dipole braking
//! (B = 3.2×10¹⁹ (P Ṗ)^{1/2} G, I = 10⁴⁵ g cm²; L = L₀/(1 + t/τ₀)²).
//!
//! Radio brightness (for the catalogue's completeness and the scorecard's Σ–D check): synchrotron
//! from the shell, a quarter of a twelfth of the radius thick (compression 4), electrons
//! E^{−2} (spectral index −0.5, Ranasinghe & Leahy 2023's mean −0.51) from m_e c² to 100 TeV carrying
//! ε_e = 10⁻³ of the shock's ram pressure ρ₀v² (cosmic rays take ~10% of it and electrons ~1% of
//! those, the electron-to-proton ratio of cosmic rays at Earth), in a field amplified to
//! B²/8π = 0.035 ρ₀v² (Völk, Berezhko & Ksenofontov 2005, A&A 433, 229) or the compressed ambient
//! 4 × 5 µG, whichever is larger; Rybicki & Lightman's power-law emissivity averaged over pitch
//! angle. It is not fitted: Tycho comes out ~3× too bright, the Cygnus Loop ~7× too faint and Cas A
//! (in its dense wind, taken here as 1 cm⁻³) ~8× too faint, the order-of-magnitude scatter of
//! remnants about any Σ–D relation.
//!
//! Remnants read the medium's smooth phases; the medium's gas does not yet move into their shells
//! and out of their cavities (mass-conserving restructuring needs exact cube integrals of uniform
//! shells, a follow-up). A point inside a remnant reports it, and its hot disc gas takes the
//! remnant's interior temperature and fills the volume. Everything canonical uses basic f64 and
//! `libm` (ADR 0005).

use super::catalogue::{galactocentric, heliocentric};
use super::{IONISED_FRACTION, Medium, State};
use crate::clusters::{GROUP_TILE_PC, formation_rate, group_max_drift_pc, groups_in_tile, massive_system_births};
use crate::model::{BULGE_SCALES_PC, DISCS, YOUNG_GROUP_AGE_GYR, bar_cos_sin, disk_flare_factors, imf_cdf, initial_mass, thin_disc_iron_offset};
use crate::sampler::{Birth, SystemId};
use crate::stellar::{Kind, StellarGrid};
use gx_core::{PerSeed, Rng};
use gx_core::rng::{key, subkey};
use gx_core::units::{GAS_PER_HYDROGEN, HYDROGEN_MASS, M_SUN, PC_CM, YEAR};
use libm::{cbrt, cos, floor, hypot, log, pow, sin, sqrt, tgamma};
use serde_json::Value;
use std::f64::consts::{PI, TAU};
use std::sync::{Arc, OnceLock};

/// Opaque canonical identity of a **supernova remnant** or **superbubble**: a source tag and its
/// place in that source's canonical order, for one galaxy seed.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct RemnantId(u64);

impl RemnantId {
    const KIND_GROUP: u64 = 1;
    const KIND_FIELD: u64 = 2;
    const KIND_IA: u64 = 3;
    const KIND_SUPERBUBBLE: u64 = 4;
    const KIND_CATALOGUED: u64 = 5;

    fn new(kind: u64, index: usize) -> RemnantId {
        RemnantId((kind << 56) | index as u64)
    }

    /// Canonical 64-bit representation for logging and serialisation.
    pub fn as_u64(self) -> u64 {
        self.0
    }
}

impl std::fmt::Display for RemnantId {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{:016x}", self.0)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum RemnantKind {
    SupernovaRemnant,
    Superbubble,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum SupernovaType {
    /// Core collapse of a massive star (types II, Ib, Ic).
    CoreCollapse,
    /// Thermonuclear explosion of a white dwarf (type Ia).
    Thermonuclear,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum RemnantStage {
    /// Ejecta-dominated free expansion.
    FreeExpansion,
    /// Adiabatic blast wave.
    SedovTaylor,
    /// Pressure-driven snowplough: a cool radiative shell around a hot interior.
    Radiative,
    /// A superbubble still driven outward by its supernovae.
    Expanding,
    /// A superbubble confined by the ambient pressure.
    Stalled,
}

/// The neutron star or black hole a collapse left.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct CompactObject {
    pub kind: Kind,
    pub mass_solar: f64,
    /// The star it was: its system and component, for young-group members.
    pub star: Option<(SystemId, u8)>,
    /// Spin-down luminosity today (erg s⁻¹) of a neutron star.
    pub spin_down_erg_s: Option<f64>,
}

/// One **supernova remnant** or **superbubble**.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct Remnant {
    pub id: RemnantId,
    pub kind: RemnantKind,
    /// The explosion, for a supernova remnant (None when a catalogued remnant's type is unknown,
    /// and for superbubbles).
    pub supernova_type: Option<SupernovaType>,
    pub stage: RemnantStage,
    pub centre_pc: [f64; 3],
    /// Radius of the forward shock (pc).
    pub radius_pc: f64,
    /// Years since the explosion (since the first supernova, for a superbubble).
    pub age_yr: f64,
    pub shock_velocity_km_s: f64,
    /// Temperature (K) and hydrogen density (cm⁻³) of the hot interior.
    pub interior_temperature_k: f64,
    pub interior_density_cm3: f64,
    /// Hydrogen density (cm⁻³) of the gas it expands into.
    pub ambient_density_cm3: f64,
    /// Supernovae that made it.
    pub supernovae: u32,
    pub compact_object: Option<CompactObject>,
    /// Radius (pc) of the **pulsar wind nebula** around its neutron star, while it is under 20 kyr old.
    pub pulsar_wind_nebula_radius_pc: Option<f64>,
    /// Mean 1 GHz surface brightness (W m⁻² Hz⁻¹ sr⁻¹) of a supernova remnant (0 for superbubbles).
    pub radio_surface_brightness: f64,
    /// Name, for a catalogued remnant (Green's G-name).
    pub name: Option<&'static str>,
    pub catalogued: bool,
}

/// Supernovae of each type within a recent window.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SupernovaCounts {
    pub collapse: usize,
    pub thermonuclear: usize,
}

const ERG_PER_SUPERNOVA: f64 = 1e51;
const M_SUN_G: f64 = M_SUN * 1000.0;
const M_H_G: f64 = HYDROGEN_MASS * 1000.0;
const K_B: f64 = 1.380_649e-16;
const KM_S: f64 = 1e5;
const ELECTRON_CHARGE: f64 = 4.803_204_7e-10;
const ELECTRON_MASS_G: f64 = 9.109_383_7e-28;
const LIGHT_CM_S: f64 = 2.997_924_58e10;

/// Truelove & McKee 1999 Table 5, n = 0, s = 0.
const TM_ED_COEFF: f64 = 2.01;
const TM_ED_BEND: f64 = 1.72;
const TM_ST_TIME: f64 = 0.495;
const TM_ST_SLOPE: f64 = 1.42;
const TM_ST_OFFSET: f64 = 0.254;
/// Cioffi et al. 1988: t_PDS = 1.33×10⁴ yr E₅₁^{3/14} ζ^{−5/14} n₀^{−4/7}.
const PDS_TIME_YR: f64 = 1.33e4;
/// Merger at β × the ambient effective sound speed (Cioffi et al. 1988).
const MERGER_BETA: f64 = 2.0;
/// Turbulent part of the ambient effective sound speed (cm s⁻¹).
const TURBULENT_SPEED: f64 = 10.0 * KM_S;
/// Mean mass per particle (units of m_H) of fully ionised gas, for shock temperatures.
const IONISED_MU: f64 = 0.61;
/// Ejecta masses (M☉) where a star's own evolution does not set them: Type Ia (Chandrasekhar), and
/// catalogued collapses (Ranasinghe & Leahy 2020's 5 M☉).
const IA_EJECTA_SOLAR: f64 = 1.4;
const CATALOGUED_COLLAPSE_EJECTA_SOLAR: f64 = 5.0;
const NEUTRON_STAR_SOLAR: f64 = 1.4;

/// Weaver et al. 1977 scalings (L in 10³⁶ erg s⁻¹, t in Myr, n₀ in cm⁻³).
const WEAVER_RADIUS_PC: f64 = 27.0;
const WEAVER_TEMPERATURE_K: f64 = 1.6e6;
const WEAVER_DENSITY: f64 = 0.01;
/// Particles per hydrogen nucleus in fully ionised gas (for pressures).
const IONISED_PARTICLES_PER_H: f64 = 2.3;

/// Pulsar wind nebulae (van der Swaluw et al. 2001; Faucher-Giguère & Kaspi 2006).
const PWN_MAX_AGE_YR: f64 = 20_000.0;
const PWN_COEFF: f64 = 0.839;
const SPIN_PERIOD_MEAN_S: f64 = 0.300;
const SPIN_PERIOD_SIGMA_S: f64 = 0.150;
const SPIN_PERIOD_MIN_S: f64 = 0.001;
const LOG_FIELD_MEAN: f64 = 12.65;
const LOG_FIELD_SIGMA: f64 = 0.55;
const NEUTRON_STAR_INERTIA: f64 = 1e45;
const DIPOLE_FIELD_COEFF: f64 = 3.2e19;

/// Radio: electron share of the ram pressure, amplified field share, ambient field (G), electron
/// energy range, shell thickness over radius.
const ELECTRON_EFFICIENCY: f64 = 1e-3;
const FIELD_EFFICIENCY: f64 = 0.035;
const AMBIENT_FIELD_G: f64 = 5e-6;
const ELECTRON_MAX_ERG: f64 = 1e14 * 1.602_176_634e-12;
const SHELL_FRACTION: f64 = 1.0 / 12.0;
const RADIO_FREQUENCY_HZ: f64 = 1e9;

/// Rates and windows.
const IA_RATE_PER_YR: f64 = 0.54e-2;
const IA_SHARES: [f64; 3] = [0.80, 0.055, 0.145];
/// Seeded explosions are drawn over this many years before today; every remnant has merged long
/// before (checked when drawing).
const SEEDED_WINDOW_YR: f64 = 1.5e7;
/// Explosions are logged for the rate over this many years.
const LOG_WINDOW_YR: f64 = 1e6;
/// Seeded collapses lie, and young groups are followed, within this radius (pc).
const DISC_LIMIT_PC: f64 = 22_000.0;
/// Formation-rate grid (pc) for seeding field collapses.
const RATE_GRID_PC: f64 = 200.0;
/// Catalogue completeness.
const COMPLETE_DISTANCE_PC: f64 = 1000.0;
pub(super) const SIGMA_LIMIT: f64 = 1e-20;
/// Remnants smaller than this (arcmin) fall off sharply in the catalogue (Green 2015).
const MIN_SIZE_ARCMIN: f64 = 4.0;

/// Spatial index tiles (pc) across ±25 kpc.
const INDEX_TILE_PC: f64 = 1000.0;
const INDEX_HALF: i32 = 25;
const INDEX_SIDE: usize = (2 * INDEX_HALF) as usize;

/// The gas a supernova goes off in.
#[derive(Clone, Copy, Debug)]
pub(super) struct Ambient {
    /// Hydrogen density (cm⁻³).
    pub n_h: f64,
    /// Effective sound speed (cm s⁻¹).
    pub sound: f64,
    /// Metallicity relative to solar.
    pub zeta: f64,
}

impl Ambient {
    fn rho(&self) -> f64 {
        GAS_PER_HYDROGEN * M_H_G * self.n_h
    }

    /// The pressure confining a bubble: the gas's (thermal and turbulent) and the ambient field's
    /// B²/8π.
    fn pressure(&self) -> f64 {
        self.rho() * self.sound * self.sound + AMBIENT_FIELD_G * AMBIENT_FIELD_G / (8.0 * PI)
    }

    /// The fast magnetosonic speed (cm s⁻¹) across the ambient field: the effective sound speed and
    /// the Alfvén speed in quadrature, the speed below which a shock is no longer one.
    fn signal_speed(&self) -> f64 {
        sqrt(self.sound * self.sound + AMBIENT_FIELD_G * AMBIENT_FIELD_G / (4.0 * PI * self.rho()))
    }
}

/// The smooth medium's gas at `p`: every phase's hydrogen, and the effective sound speed of their
/// mix (thermal pressure over density, in quadrature with the turbulence).
pub(super) fn ambient_at(medium: &Medium, p: [f64; 3]) -> Ambient {
    let gas = medium.point(p).gas;
    let radius = hypot(p[0], p[1]);
    let state = State::at(radius, p[2] - medium.midplane_pc(p[0], p[1]), gas, false, false, Default::default());
    let (mut n, mut pressure) = (0.0, 0.0);
    for (phase, density) in gas.iter() {
        n += density;
        pressure += density * (1.1 + 1.2 * IONISED_FRACTION[phase]) * K_B * state.temperature[phase];
    }
    let n = n.max(1e-6);
    let thermal = pressure / (n * GAS_PER_HYDROGEN * M_H_G);
    Ambient { n_h: n, sound: sqrt(thermal + TURBULENT_SPEED * TURBULENT_SPEED), zeta: pow(10.0, thin_disc_iron_offset(radius)) }
}

/// A blast wave of `ERG_PER_SUPERNOVA` from `ejecta_g` of ejecta into uniform ambient gas.
#[derive(Clone, Copy, Debug)]
pub(super) struct Blast {
    ejecta_g: f64,
    ambient: Ambient,
}

/// Radius (cm), shock speed (cm s⁻¹) and stage of a blast wave.
#[derive(Clone, Copy, Debug)]
pub(super) struct Shock {
    pub radius: f64,
    pub speed: f64,
    pub stage: RemnantStage,
}

impl Blast {
    pub(super) fn new(ejecta_solar: f64, ambient: Ambient) -> Blast {
        Blast { ejecta_g: ejecta_solar * M_SUN_G, ambient }
    }

    fn characteristic(&self) -> (f64, f64) {
        let rho = self.ambient.rho();
        let r_ch = pow(self.ejecta_g / rho, 1.0 / 3.0);
        let t_ch = pow(ERG_PER_SUPERNOVA, -0.5) * pow(self.ejecta_g, 5.0 / 6.0) * pow(rho, -1.0 / 3.0);
        (r_ch, t_ch)
    }

    /// Truelove & McKee 1999 at time `t` (s).
    fn truelove_mckee(&self, t: f64) -> Shock {
        let (r_ch, t_ch) = self.characteristic();
        let ts = t / t_ch;
        let (r, v, stage) = if ts < TM_ST_TIME {
            let u = 1.0 + TM_ED_BEND * pow(ts, 1.5);
            (TM_ED_COEFF * ts * pow(u, -2.0 / 3.0), TM_ED_COEFF * pow(u, -5.0 / 3.0), RemnantStage::FreeExpansion)
        } else {
            let w = TM_ST_SLOPE * ts - TM_ST_OFFSET;
            (pow(w, 0.4), 0.4 * TM_ST_SLOPE * pow(w, -0.6), RemnantStage::SedovTaylor)
        };
        Shock { radius: r * r_ch, speed: v * r_ch / t_ch, stage }
    }

    /// Start of the pressure-driven snowplough (s).
    fn pds_time(&self) -> f64 {
        let a = self.ambient;
        PDS_TIME_YR * YEAR * pow(ERG_PER_SUPERNOVA / 1e51, 3.0 / 14.0) * pow(a.zeta, -5.0 / 14.0) * pow(a.n_h, -4.0 / 7.0)
    }

    /// The shock at time `t` (s) after the explosion.
    pub(super) fn at(&self, t: f64) -> Shock {
        let t_pds = self.pds_time();
        if t < t_pds {
            return self.truelove_mckee(t);
        }
        let start = self.truelove_mckee(t_pds).radius;
        let w = 4.0 * t / (3.0 * t_pds) - 1.0 / 3.0;
        Shock { radius: start * pow(w, 0.3), speed: start * 0.4 / t_pds * pow(w, -0.7), stage: RemnantStage::Radiative }
    }

    /// The shock speed (cm s⁻¹) at which the remnant merges with the medium.
    fn merger_speed(&self) -> f64 {
        MERGER_BETA * self.ambient.signal_speed()
    }

    /// When (s) the shock slows to the merger speed.
    #[cfg(test)]
    fn merger_time(&self) -> f64 {
        let target = self.merger_speed();
        let (mut lo, mut hi) = (log(YEAR), log(1e10 * YEAR));
        if self.at(libm::exp(lo)).speed <= target {
            return libm::exp(lo);
        }
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if self.at(libm::exp(mid)).speed > target {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        libm::exp(hi)
    }

    /// When (s) the shock reaches `radius` (cm).
    fn time_at_radius(&self, radius: f64) -> f64 {
        let (mut lo, mut hi) = (log(1e-3 * YEAR), log(1e10 * YEAR));
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if self.at(libm::exp(mid)).radius < radius {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        libm::exp(0.5 * (lo + hi))
    }

    /// Interior temperature (K): the post-shock temperature while adiabatic, then cooling
    /// adiabatically (T ∝ R⁻²) inside the radiative shell.
    fn interior_temperature(&self, t: f64) -> f64 {
        let shock_temperature = |v: f64| 3.0 / 16.0 * IONISED_MU * M_H_G * v * v / K_B;
        let t_pds = self.pds_time();
        if t < t_pds {
            return shock_temperature(self.at(t).speed);
        }
        let start = self.truelove_mckee(t_pds);
        let r = self.at(t).radius;
        shock_temperature(start.speed) * (start.radius / r) * (start.radius / r)
    }
}

/// Mean 1 GHz synchrotron surface brightness (W m⁻² Hz⁻¹ sr⁻¹) of a remnant shell of radius
/// `radius` (cm) driven at `speed` (cm s⁻¹) into gas of hydrogen density `n_h`.
pub(super) fn radio_surface_brightness(n_h: f64, speed: f64, radius: f64) -> f64 {
    let ram = GAS_PER_HYDROGEN * M_H_G * n_h * speed * speed;
    let field = sqrt(8.0 * PI * FIELD_EFFICIENCY * ram).max(4.0 * AMBIENT_FIELD_G);
    let rest = ELECTRON_MASS_G * LIGHT_CM_S * LIGHT_CM_S;
    // N(E) = K E^{−2}: u_e = K ln(E_max / E_min); N(γ) = C γ^{−2} with C = K / (m_e c²).
    let c = ELECTRON_EFFICIENCY * ram / log(ELECTRON_MAX_ERG / rest) / rest;
    let p = 2.0;
    let gammas = tgamma(p / 4.0 + 19.0 / 12.0) * tgamma(p / 4.0 - 1.0 / 12.0);
    // ⟨sin^{(p+1)/2} α⟩ over isotropic pitch angles.
    let pitch = 0.5 * sqrt(PI) * tgamma((p + 5.0) / 4.0) / tgamma((p + 7.0) / 4.0);
    let e3 = ELECTRON_CHARGE * ELECTRON_CHARGE * ELECTRON_CHARGE;
    let power_per_hz = sqrt(3.0) * e3 * c * field / (rest * (p + 1.0))
        * gammas
        * pow(2.0 * PI * ELECTRON_MASS_G * LIGHT_CM_S * RADIO_FREQUENCY_HZ / (3.0 * ELECTRON_CHARGE * field), -(p - 1.0) / 2.0)
        * pitch;
    let luminosity = power_per_hz * 4.0 * PI * radius * radius * SHELL_FRACTION * radius;
    luminosity / (4.0 * PI * PI * radius * radius) * 1e-3
}

/// A bubble several supernovae blew.
pub(super) struct Superbubble {
    pub radius_cm: f64,
    /// Of its shell.
    pub speed_cm_s: f64,
    pub interior_temperature_k: f64,
    /// Hydrogen (cm⁻³).
    pub interior_density_cm3: f64,
    pub stalled: bool,
}

/// The Weaver et al. 1977 bubble of `supernovae` over `t` (s) in `ambient`; None once a stalled bubble
/// has been refilled.
pub(super) fn superbubble(supernovae: u32, t: f64, ambient: Ambient) -> Option<Superbubble> {
    let l36 = supernovae as f64 * ERG_PER_SUPERNOVA / t / 1e36;
    let n0 = ambient.n_h;
    let at = |t6: f64| {
        let r = WEAVER_RADIUS_PC * PC_CM * pow(l36, 0.2) * pow(n0, -0.2) * pow(t6, 0.6);
        let temp = WEAVER_TEMPERATURE_K * pow(l36, 8.0 / 35.0) * pow(n0, 2.0 / 35.0) * pow(t6, -6.0 / 35.0);
        let n = WEAVER_DENSITY * pow(l36, 6.0 / 35.0) * pow(n0, 19.0 / 35.0) * pow(t6, -22.0 / 35.0);
        (r, temp, n)
    };
    let t6 = t / (1e6 * YEAR);
    let (r, temp, n) = at(t6);
    let pressure = IONISED_PARTICLES_PER_H * n * K_B * temp;
    if pressure > ambient.pressure() {
        return Some(Superbubble { radius_cm: r, speed_cm_s: 0.6 * r / t, interior_temperature_k: temp, interior_density_cm3: n, stalled: false });
    }
    // P ∝ t^{−4/5}: the stall time, when the interior pressure met the ambient. Once confined, the
    // cavity is refilled by the ambient gas in a crossing time R / c_eff.
    let t6_stall = t6 * pow(pressure / ambient.pressure(), 1.25);
    let (r, temp, n) = at(t6_stall);
    if (t6 - t6_stall) * 1e6 * YEAR > r / ambient.sound {
        return None;
    }
    Some(Superbubble { radius_cm: r, speed_cm_s: 0.0, interior_temperature_k: temp, interior_density_cm3: n, stalled: true })
}

/// A neutron star's spin-down luminosity today (erg s⁻¹) and the energy (erg) its wind has injected,
/// `age_s` after its birth, from Faucher-Giguère & Kaspi 2006's birth distributions of period and
/// field, spinning down as a magnetic dipole: L = L₀ / (1 + t/τ₀)², τ₀ = P₀ / 2Ṗ₀.
fn spin_down(key: &[u8; 16], age_s: f64) -> (f64, f64) {
    let mut rng = Rng::from_key(*key);
    let mut period = rng.gauss(SPIN_PERIOD_MEAN_S, SPIN_PERIOD_SIGMA_S);
    while period < SPIN_PERIOD_MIN_S {
        period = rng.gauss(SPIN_PERIOD_MEAN_S, SPIN_PERIOD_SIGMA_S);
    }
    let field = pow(10.0, rng.gauss(LOG_FIELD_MEAN, LOG_FIELD_SIGMA));
    let pdot = (field / DIPOLE_FIELD_COEFF) * (field / DIPOLE_FIELD_COEFF) / period;
    let birth = 4.0 * PI * PI * NEUTRON_STAR_INERTIA * pdot / (period * period * period);
    let tau = period / (2.0 * pdot);
    let slowing = 1.0 + age_s / tau;
    (birth / (slowing * slowing), birth * tau * age_s / (tau + age_s))
}

/// Radius (pc) of a pulsar wind nebula `t` (s) after the explosion, its wind having injected
/// `injected_erg`, inside a remnant of `remnant_cm`: van der Swaluw et al. 2001's nebula sweeping up
/// the freely expanding ejecta, until the reverse shock confines it to pressure balance with the
/// Sedov interior, where it grows as R_snr (L t / E)^{1/3} ∝ t^{11/15} (their coefficient is of
/// order unity; taken as 1). Their constant luminosity's L t is the injected energy here. A wind that has
/// put in as much energy as the explosion fills the remnant as far as its shell.
fn pulsar_wind_nebula(injected_erg: f64, ejecta_g: f64, t: f64, remnant_cm: f64) -> f64 {
    let v0 = sqrt(10.0 * ERG_PER_SUPERNOVA / (3.0 * ejecta_g));
    let energy = injected_erg / ERG_PER_SUPERNOVA;
    let free = PWN_COEFF * pow(energy, 0.2) * v0 * t;
    free.min(remnant_cm * cbrt(energy).min(1.0 - SHELL_FRACTION)) / PC_CM
}

/// One supernova to become (perhaps) a remnant.
struct Explosion {
    source: u64,
    kind: SupernovaType,
    centre: [f64; 3],
    ago_yr: f64,
    ejecta_solar: f64,
    compact: Option<CompactObject>,
    /// Energy (erg) a neutron star's wind has injected since the explosion.
    wind_erg: Option<f64>,
    /// Interior gas of the group's earlier bubble and its radius (cm), if any.
    inside: Option<(Ambient, f64)>,
}

/// A dead member of a young group.
struct Death {
    collapse_gyr: f64,
    birth: Birth,
    kind: Kind,
    /// Present for a disrupted binary's departed remnant (Phase 5b.5):
    /// `(presupernova_mass, remnant_mass, original_component)`.
    departed: Option<(f64, f64, u8)>,
}

struct GroupDeaths {
    centre: [f64; 3],
    age_gyr: f64,
    seed: u64,
    deaths: Vec<Death>,
}

fn group_deaths(seed: u64, tiles_x: std::ops::Range<i64>, half: i64) -> Vec<GroupDeaths> {
    let grid = StellarGrid::get();
    let mut out = Vec::new();
    for tx in tiles_x {
        for ty in -half..half {
            let (x0, y0) = (tx as f64 * GROUP_TILE_PC, ty as f64 * GROUP_TILE_PC);
            let near = hypot(x0.abs().min((x0 + GROUP_TILE_PC).abs()), y0.abs().min((y0 + GROUP_TILE_PC).abs()));
            if near > DISC_LIMIT_PC + group_max_drift_pc() {
                continue;
            }
            for group in groups_in_tile(seed, [tx, ty]) {
                if hypot(group.center_pc[0], group.center_pc[1]) > DISC_LIMIT_PC {
                    continue;
                }
                // No star collapses before 3 Myr (120 M☉ lives 3.2 Myr).
                if group.age_gyr < 0.003 {
                    continue;
                }
                let mut deaths: Vec<Death> = Vec::new();
                for birth in massive_system_births(&group, 8.0) {
                    if let Some((collapse_gyr, kind)) = grid.collapse(&birth) {
                        deaths.push(Death { collapse_gyr, birth: birth.clone(), kind, departed: None });
                    }
                    // A disrupted binary's remnant left the system (Phase 5b.5), but its supernova
                    // still exploded in this group at `runaway.from_gyr`. Preserve its own
                    // pre-collapse mass, remnant mass and original component without linking it
                    // to the surviving runaway companion.
                    if let Some(runaway) = birth.evolution.runaway.filter(|r| r.from_gyr <= group.age_gyr) {
                        let kind = if runaway.black_hole { Kind::BlackHole } else { Kind::NeutronStar };
                        deaths.push(Death {
                            collapse_gyr: runaway.from_gyr,
                            birth,
                            kind,
                            departed: Some((runaway.presupernova_mass, runaway.remnant_mass, runaway.original_component)),
                        });
                    }
                }
                if deaths.is_empty() {
                    continue;
                }
                deaths.sort_by(|a, b| a.collapse_gyr.total_cmp(&b.collapse_gyr));
                out.push(GroupDeaths { centre: group.center_pc, age_gyr: group.age_gyr, seed: group.member_seed, deaths });
            }
        }
    }
    out
}

/// Every young group's dead massive members, in tile order, scanned on a few threads that take
/// tile columns in turn.
fn all_group_deaths(seed: u64) -> Vec<GroupDeaths> {
    let half = ((DISC_LIMIT_PC + group_max_drift_pc()) / GROUP_TILE_PC) as i64 + 1;
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get()).min(8);
    let next = std::sync::atomic::AtomicI64::new(-half);
    let mut columns: Vec<(i64, Vec<GroupDeaths>)> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..threads)
            .map(|_| {
                scope.spawn(|| {
                    let mut done = Vec::new();
                    loop {
                        let tx = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        if tx >= half {
                            return done;
                        }
                        done.push((tx, group_deaths(seed, tx..tx + 1, half)));
                    }
                })
            })
            .collect();
        handles.into_iter().flat_map(|h| h.join().expect("remnant scan thread")).collect()
    });
    columns.sort_by_key(|c| c.0);
    columns.into_iter().flat_map(|c| c.1).collect()
}

/// The pre-supernova mass (M☉) of a dying star.
fn presupernova_mass(grid: &StellarGrid, birth: &Birth, collapse_gyr: f64) -> f64 {
    let before = Birth { age_gyr: collapse_gyr * (1.0 - 1e-6), ..birth.clone() };
    grid.evolve(&before).mass
}

/// One catalogued remnant from the committed table.
struct CataloguedRemnant {
    name: String,
    centre: [f64; 3],
    radius_pc: f64,
    kind: Option<SupernovaType>,
    age_yr: Option<f64>,
    flux_jy: Option<f64>,
    solid_angle: f64,
}

fn catalogued_remnants() -> &'static [CataloguedRemnant] {
    static TABLE: OnceLock<Vec<CataloguedRemnant>> = OnceLock::new();
    TABLE.get_or_init(|| parse_catalogue(include_str!("../../../../data/catalogued_remnants.json")))
}

fn parse_catalogue(text: &str) -> Vec<CataloguedRemnant> {
    let table: Value = serde_json::from_str(text).expect("catalogued_remnants.json is valid JSON");
    let columns: Vec<&str> = table["columns"].as_array().unwrap().iter().map(|c| c.as_str().unwrap()).collect();
    let col = |name: &str| columns.iter().position(|c| *c == name).unwrap_or_else(|| panic!("column {name}"));
    let (name, l, b, d, major, minor) = (col("name"), col("l_deg"), col("b_deg"), col("distance_pc"), col("major_arcmin"), col("minor_arcmin"));
    let (flux, kind, age) = (col("flux_1ghz_jy"), col("supernova_type"), col("age_yr"));
    let arcmin = PI / (180.0 * 60.0);
    table["remnants"]
        .as_array()
        .unwrap()
        .iter()
        .map(|row| {
            let (l, b, d) = (row[l].as_f64().unwrap().to_radians(), row[b].as_f64().unwrap().to_radians(), row[d].as_f64().unwrap());
            let (major, minor) = (row[major].as_f64().unwrap(), row[minor].as_f64().unwrap());
            let h = [d * cos(b) * cos(l), d * cos(b) * sin(l), d * sin(b)];
            CataloguedRemnant {
                name: row[name].as_str().unwrap().to_string(),
                centre: galactocentric(h),
                radius_pc: d * libm::tan(0.5 * sqrt(major * minor) * arcmin),
                kind: match row[kind].as_str() {
                    Some("Ia") => Some(SupernovaType::Thermonuclear),
                    Some("CC") => Some(SupernovaType::CoreCollapse),
                    _ => None,
                },
                age_yr: row[age].as_f64(),
                flux_jy: row[flux].as_f64(),
                solid_angle: PI / 4.0 * major * minor * arcmin * arcmin,
            }
        })
        .collect()
}

/// Every remnant and superbubble of one galaxy seed, with a spatial index.
#[derive(Debug)]
pub(super) struct RemnantIndex {
    remnants: Vec<Remnant>,
    /// Derived remnants the catalogue replaced.
    replaced: Vec<Remnant>,
    /// Remnant indices per index tile.
    tiles: Vec<Vec<u32>>,
    max_radius_pc: f64,
    /// (years ago, thermonuclear) of every supernova in the last `LOG_WINDOW_YR`.
    explosions: Vec<(f64, bool)>,
}

impl RemnantIndex {
    /// The index of `medium`'s seed, built once and shared by every medium of that seed.
    pub fn get(medium: &Medium) -> Arc<RemnantIndex> {
        static CACHE: PerSeed<OnceLock<Arc<RemnantIndex>>> = PerSeed::new(super::SEEDS_KEPT);
        let slot = CACHE.get(medium.seed, OnceLock::new);
        slot.get_or_init(|| Arc::new(RemnantIndex::build(medium))).clone()
    }

    fn build(medium: &Medium) -> RemnantIndex {
        let seed = medium.seed;
        let grid = StellarGrid::get();
        let mut explosions = Vec::new();
        let mut bubbles = Vec::new();
        let mut candidates: Vec<Explosion> = Vec::new();

        let all = all_group_deaths(seed);
        // Collapses of young-group members, and the groups' superbubbles.
        for group in all {
            let ambient = ambient_at(medium, group.centre);
            let first = group.deaths[0].collapse_gyr;
            let since_first = (group.age_gyr - first) * 1e9 * YEAR;
            let count = group.deaths.len() as u32;
            if count >= 2
                && let Some(bubble) = superbubble(count, since_first, ambient)
            {
                bubbles.push(Remnant {
                    id: RemnantId::new(RemnantId::KIND_SUPERBUBBLE, bubbles.len()),
                    kind: RemnantKind::Superbubble,
                    supernova_type: None,
                    stage: if bubble.stalled { RemnantStage::Stalled } else { RemnantStage::Expanding },
                    centre_pc: group.centre,
                    radius_pc: bubble.radius_cm / PC_CM,
                    age_yr: since_first / YEAR,
                    shock_velocity_km_s: bubble.speed_cm_s / KM_S,
                    interior_temperature_k: bubble.interior_temperature_k,
                    interior_density_cm3: bubble.interior_density_cm3,
                    ambient_density_cm3: ambient.n_h,
                    supernovae: count,
                    compact_object: None,
                    pulsar_wind_nebula_radius_pc: None,
                    radio_surface_brightness: 0.0,
                    name: None,
                    catalogued: false,
                });
            }
            for (k, death) in group.deaths.iter().enumerate() {
                let ago_yr = (group.age_gyr - death.collapse_gyr) * 1e9;
                if ago_yr < LOG_WINDOW_YR {
                    explosions.push((ago_yr, false));
                }
                if ago_yr > SEEDED_WINDOW_YR {
                    continue;
                }
                let inside = if k >= 1 { superbubble(k as u32, since_first, ambient) } else { None }.map(|bubble| {
                    let sound = sqrt(IONISED_PARTICLES_PER_H * K_B * bubble.interior_temperature_k / (GAS_PER_HYDROGEN * M_H_G));
                    (Ambient { n_h: bubble.interior_density_cm3, sound: hypot(sound, TURBULENT_SPEED), zeta: ambient.zeta }, bubble.radius_cm)
                });
                let star = death.birth.system_id();
                let (presupernova, compact_mass, spin_component, linked_star) = match death.departed {
                    Some((pre_m, rem_m, orig_comp)) => (pre_m, rem_m, orig_comp, None),
                    None => (
                        presupernova_mass(grid, &death.birth, death.collapse_gyr),
                        if death.kind == Kind::NeutronStar { NEUTRON_STAR_SOLAR } else { grid.evolve(&death.birth).mass },
                        death.birth.component,
                        Some((star, death.birth.component)),
                    ),
                };
                let spin = (death.kind == Kind::NeutronStar).then(|| {
                    let domain: &[u8] = if death.departed.is_some() { b"departed-component" } else { b"component" };
                    spin_down(&subkey(&key(group.seed, b"pulsar spin", &star), domain, &[spin_component as i64]), ago_yr * YEAR)
                });
                candidates.push(Explosion {
                    source: RemnantId::KIND_GROUP,
                    kind: SupernovaType::CoreCollapse,
                    centre: death.birth.position_pc,
                    ago_yr,
                    ejecta_solar: (presupernova - compact_mass).max(1.0),
                    compact: Some(CompactObject { kind: death.kind, mass_solar: compact_mass, star: linked_star, spin_down_erg_s: spin.map(|s| s.0) }),
                    wind_erg: spin.map(|s| s.1),
                    inside,
                });
            }
        }

        // Collapses of field stars older than the young-group window.
        let field = seeded_field_collapses(seed, medium, grid);
        // Type Ia supernovae.
        let ia = seeded_thermonuclear(seed, medium);
        for e in field.iter().chain(&ia) {
            if e.ago_yr < LOG_WINDOW_YR {
                explosions.push((e.ago_yr, e.kind == SupernovaType::Thermonuclear));
            }
        }
        candidates.extend(field);
        candidates.extend(ia);

        // Each explosion's remnant today, unless it has merged.
        let mut by_source: [Vec<Remnant>; 3] = Default::default();
        for e in candidates {
            let ambient = e.inside.map_or_else(|| ambient_at(medium, e.centre), |(a, _)| a);
            let ejecta = if e.kind == SupernovaType::Thermonuclear { IA_EJECTA_SOLAR } else { e.ejecta_solar };
            let blast = Blast::new(ejecta, ambient);
            let t = e.ago_yr * YEAR;
            // The shock only slows, so it has merged once it is slower than the merger speed.
            let shock = blast.at(t);
            if shock.speed <= blast.merger_speed() {
                continue;
            }
            debug_assert!(e.source == RemnantId::KIND_GROUP || blast.at(SEEDED_WINDOW_YR * YEAR).speed <= blast.merger_speed(), "a seeded remnant outlives the window");
            if let Some((_, wall)) = e.inside
                && shock.radius >= wall
            {
                continue;
            }
            let slot = (e.source - 1) as usize;
            let pwn = e.wind_erg.filter(|_| e.ago_yr < PWN_MAX_AGE_YR).map(|w| pulsar_wind_nebula(w, blast.ejecta_g, t, shock.radius));
            by_source[slot].push(Remnant {
                id: RemnantId::new(e.source, by_source[slot].len()),
                kind: RemnantKind::SupernovaRemnant,
                supernova_type: Some(e.kind),
                stage: shock.stage,
                centre_pc: e.centre,
                radius_pc: shock.radius / PC_CM,
                age_yr: e.ago_yr,
                shock_velocity_km_s: shock.speed / KM_S,
                interior_temperature_k: blast.interior_temperature(t),
                interior_density_cm3: blast.ejecta_g / (GAS_PER_HYDROGEN * M_H_G) / (4.0 / 3.0 * PI * shock.radius * shock.radius * shock.radius),
                ambient_density_cm3: ambient.n_h,
                supernovae: 1,
                compact_object: e.compact,
                pulsar_wind_nebula_radius_pc: pwn,
                radio_surface_brightness: radio_surface_brightness(ambient.n_h, shock.speed, shock.radius),
                name: None,
                catalogued: false,
            });
        }

        // Within the catalogue's completeness, catalogued remnants replace derived ones: every
        // remnant above Green's surface-brightness limit that is either within 1 kpc or at least 4′
        // across.
        let complete = |r: &Remnant| {
            let h = heliocentric(r.centre_pc);
            let distance = sqrt(h[0] * h[0] + h[1] * h[1] + h[2] * h[2]);
            let arcmin = 2.0 * r.radius_pc / distance * (180.0 * 60.0 / PI);
            r.radio_surface_brightness >= SIGMA_LIMIT && (distance <= COMPLETE_DISTANCE_PC || arcmin >= MIN_SIZE_ARCMIN)
        };
        let (replaced, mut remnants): (Vec<Remnant>, Vec<Remnant>) = by_source.into_iter().flatten().partition(complete);
        remnants.extend(bubbles);
        remnants.extend(catalogued(medium));

        let mut tiles = vec![Vec::new(); INDEX_SIDE * INDEX_SIDE];
        let mut max_radius_pc = 0.0_f64;
        for (i, r) in remnants.iter().enumerate() {
            if let Some(slot) = tile_slot(r.centre_pc[0], r.centre_pc[1]) {
                tiles[slot].push(i as u32);
                max_radius_pc = max_radius_pc.max(r.radius_pc);
            }
        }
        RemnantIndex { remnants, replaced, tiles, max_radius_pc, explosions }
    }

    pub fn remnants(&self) -> &[Remnant] {
        &self.remnants
    }

    pub fn replaced(&self) -> &[Remnant] {
        &self.replaced
    }

    pub fn remnant(&self, id: RemnantId) -> Option<Remnant> {
        self.remnants.iter().find(|r| r.id == id).copied()
    }

    pub fn supernova_counts(&self, within_yr: f64) -> SupernovaCounts {
        assert!(within_yr <= LOG_WINDOW_YR, "supernovae are counted over at most {LOG_WINDOW_YR} years");
        let mut counts = SupernovaCounts::default();
        for &(ago, thermonuclear) in &self.explosions {
            if ago < within_yr {
                if thermonuclear {
                    counts.thermonuclear += 1;
                } else {
                    counts.collapse += 1;
                }
            }
        }
        counts
    }

    /// The smallest remnant or superbubble containing `p` (ties: smallest id).
    pub fn point(&self, p: [f64; 3]) -> Option<&Remnant> {
        let span = |c: f64| {
            let lo = (floor((c - self.max_radius_pc) / INDEX_TILE_PC) as i32).max(-INDEX_HALF);
            let hi = (floor((c + self.max_radius_pc) / INDEX_TILE_PC) as i32).min(INDEX_HALF - 1);
            lo..=hi
        };
        let mut best: Option<&Remnant> = None;
        for tx in span(p[0]) {
            for ty in span(p[1]) {
                for &i in &self.tiles[((tx + INDEX_HALF) as usize) * INDEX_SIDE + (ty + INDEX_HALF) as usize] {
                    let r = &self.remnants[i as usize];
                    let d = [p[0] - r.centre_pc[0], p[1] - r.centre_pc[1], p[2] - r.centre_pc[2]];
                    if d[0] * d[0] + d[1] * d[1] + d[2] * d[2] < r.radius_pc * r.radius_pc
                        && best.is_none_or(|b| r.radius_pc < b.radius_pc || (r.radius_pc == b.radius_pc && r.id < b.id))
                    {
                        best = Some(r);
                    }
                }
            }
        }
        best
    }
}

fn tile_slot(x: f64, y: f64) -> Option<usize> {
    let (tx, ty) = (floor(x / INDEX_TILE_PC) as i32, floor(y / INDEX_TILE_PC) as i32);
    ((-INDEX_HALF..INDEX_HALF).contains(&tx) && (-INDEX_HALF..INDEX_HALF).contains(&ty))
        .then(|| ((tx + INDEX_HALF) as usize) * INDEX_SIDE + (ty + INDEX_HALF) as usize)
}

/// The birth mass (M☉) whose lifetime equals the young-group window, at solar metallicity.
fn window_mass(grid: &StellarGrid) -> f64 {
    let lifetime = |m: f64| {
        grid.pre_remnant_end_gyr(&Birth::single(m, 1.0, 0.0))
    };
    let (mut lo, mut hi) = (8.0, 20.0);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if lifetime(mid) > YOUNG_GROUP_AGE_GYR {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Mean birth mass (M☉) of the IMF.
fn imf_mean_mass() -> f64 {
    let n = 1 << 16;
    (0..n).map(|i| initial_mass((i as f64 + 0.5) / n as f64)).sum::<f64>() / n as f64
}

fn seeded_field_collapses(seed: u64, medium: &Medium, grid: &StellarGrid) -> Vec<Explosion> {
    let upper = window_mass(grid);
    let (low_cdf, high_cdf) = (imf_cdf(8.0), imf_cdf(upper));
    let per_solar_mass = (high_cdf - low_cdf) / imf_mean_mass();
    // Formation-rate cells and their cumulative weights.
    let half = (DISC_LIMIT_PC / RATE_GRID_PC) as i64;
    let mut cells = Vec::new();
    let mut total = 0.0;
    for ix in -half..half {
        for iy in -half..half {
            let (x, y) = ((ix as f64 + 0.5) * RATE_GRID_PC, (iy as f64 + 0.5) * RATE_GRID_PC);
            if hypot(x, y) > DISC_LIMIT_PC {
                continue;
            }
            total += 1e-6 * formation_rate(x, y) * RATE_GRID_PC * RATE_GRID_PC;
            cells.push((total, ix, iy));
        }
    }
    let mut rng = Rng::keyed(seed, b"field collapse supernovae", &[]);
    let count = rng.poisson(total * per_solar_mass * SEEDED_WINDOW_YR);
    (0..count)
        .map(|index| {
            let pick = rng.random() * total;
            let cell = cells.partition_point(|c| c.0 <= pick).min(cells.len() - 1);
            let (_, ix, iy) = cells[cell];
            let x = (ix as f64 + rng.random()) * RATE_GRID_PC;
            let y = (iy as f64 + rng.random()) * RATE_GRID_PC;
            let radius = hypot(x, y);
            let height = -70.0 * disk_flare_factors(radius).0 * log(1.0 - rng.random());
            let z = medium.midplane_pc(x, y) + if rng.random() < 0.5 { -height } else { height };
            let mass = initial_mass(low_cdf + rng.random() * (high_cdf - low_cdf));
            let ago_yr = rng.random() * SEEDED_WINDOW_YR;
            let feh = thin_disc_iron_offset(radius);
            let birth = Birth { position_pc: [x, y, z], ..Birth::single(mass, 1.0, feh) };
            let lifetime = grid.pre_remnant_end_gyr(&birth);
            let presupernova = presupernova_mass(grid, &birth, lifetime);
            let spin = spin_down(&key(seed, b"field pulsar spin", &[index as i64]), ago_yr * YEAR);
            Explosion {
                source: RemnantId::KIND_FIELD,
                kind: SupernovaType::CoreCollapse,
                centre: [x, y, z],
                ago_yr,
                ejecta_solar: (presupernova - NEUTRON_STAR_SOLAR).max(1.0),
                compact: Some(CompactObject {
                    kind: Kind::NeutronStar,
                    mass_solar: NEUTRON_STAR_SOLAR,
                    star: None,
                    spin_down_erg_s: Some(spin.0),
                }),
                wind_erg: Some(spin.1),
                inside: None,
            }
        })
        .collect()
}

fn seeded_thermonuclear(seed: u64, medium: &Medium) -> Vec<Explosion> {
    let mut rng = Rng::keyed(seed, b"type ia supernovae", &[]);
    let count = rng.poisson(IA_RATE_PER_YR * SEEDED_WINDOW_YR);
    let (bc, bs) = bar_cos_sin();
    let laplace = |rng: &mut Rng, scale: f64| {
        let h = -scale * log(1.0 - rng.random());
        if rng.random() < 0.5 { -h } else { h }
    };
    (0..count)
        .map(|_| {
            let u = rng.random();
            let centre = if u < IA_SHARES[0] + IA_SHARES[1] {
                let (rd, zd, _) = if u < IA_SHARES[0] { DISCS[0] } else { DISCS[1] };
                let radius = loop {
                    let r = -rd * log((1.0 - rng.random()) * (1.0 - rng.random()));
                    if r <= DISC_LIMIT_PC {
                        break r;
                    }
                };
                let phi = rng.random() * TAU;
                let (x, y) = (radius * cos(phi), radius * sin(phi));
                [x, y, medium.midplane_pc(x, y) + laplace(&mut rng, zd)]
            } else {
                let (length, width, depth) = BULGE_SCALES_PC;
                let (major, minor, z) = (rng.gauss(0.0, length), rng.gauss(0.0, width), rng.gauss(0.0, depth));
                [bc * major - bs * minor, bs * major + bc * minor, z]
            };
            Explosion {
                source: RemnantId::KIND_IA,
                kind: SupernovaType::Thermonuclear,
                centre,
                ago_yr: rng.random() * SEEDED_WINDOW_YR,
                ejecta_solar: IA_EJECTA_SOLAR,
                compact: None,
                wind_erg: None,
                inside: None,
            }
        })
        .collect()
}

/// The catalogued remnants as remnants of this medium: their stage and speed from their measured
/// age where known, else from the age at which a 10⁵¹ erg blast in the local gas reaches their
/// measured radius.
fn catalogued(medium: &Medium) -> Vec<Remnant> {
    catalogued_remnants()
        .iter()
        .enumerate()
        .map(|(i, c)| {
            let ambient = ambient_at(medium, c.centre);
            let ejecta = if c.kind == Some(SupernovaType::Thermonuclear) { IA_EJECTA_SOLAR } else { CATALOGUED_COLLAPSE_EJECTA_SOLAR };
            let blast = Blast::new(ejecta, ambient);
            let radius = c.radius_pc * PC_CM;
            let t = c.age_yr.map_or_else(|| blast.time_at_radius(radius), |a| a * YEAR);
            let shock = blast.at(t);
            Remnant {
                id: RemnantId::new(RemnantId::KIND_CATALOGUED, i),
                kind: RemnantKind::SupernovaRemnant,
                supernova_type: c.kind,
                stage: shock.stage,
                centre_pc: c.centre,
                radius_pc: c.radius_pc,
                age_yr: t / YEAR,
                shock_velocity_km_s: shock.speed / KM_S,
                interior_temperature_k: blast.interior_temperature(t),
                interior_density_cm3: blast.ejecta_g / (GAS_PER_HYDROGEN * M_H_G) / (4.0 / 3.0 * PI * radius * radius * radius),
                ambient_density_cm3: ambient.n_h,
                supernovae: 1,
                compact_object: None,
                pulsar_wind_nebula_radius_pc: None,
                radio_surface_brightness: c.flux_jy.map_or(0.0, |s| s * 1e-26 / c.solid_angle),
                name: Some(c.name.as_str()),
                catalogued: true,
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn solar_ambient(n_h: f64) -> Ambient {
        Ambient { n_h, sound: 10.0 * KM_S, zeta: 1.0 }
    }

    #[test]
    fn sedov_taylor_radius_matches_the_classic_solution_and_cioffi_takes_over_at_14_pc() {
        // Sedov: R = 1.15 (E t² / ρ)^{1/5}; 10⁴ yr into n = 1 gives 12.5 pc (ρ = 1.36 m_H).
        let blast = Blast::new(1.4, solar_ambient(1.0));
        let t = 1e4 * YEAR;
        let rho = GAS_PER_HYDROGEN * M_H_G;
        let sedov = 1.15 * pow(1e51 * t * t / rho, 0.2);
        let r = blast.at(t).radius;
        assert!((r / sedov - 1.0).abs() < 0.03, "{} pc against Sedov {} pc", r / PC_CM, sedov / PC_CM);
        assert_eq!(blast.at(t).stage, RemnantStage::SedovTaylor);
        // Cioffi et al. 1988: t_PDS = 1.33×10⁴ yr and R_PDS = 14.0 pc for E₅₁ = n₀ = ζ = 1.
        let r_pds = blast.at(blast.pds_time()).radius / PC_CM;
        assert!((blast.pds_time() / YEAR - 1.33e4).abs() < 1.0);
        assert!((r_pds - 14.0).abs() < 0.8, "R_PDS {r_pds} pc");
        assert_eq!(blast.at(2.0 * blast.pds_time()).stage, RemnantStage::Radiative);
    }

    #[test]
    fn a_remnant_in_average_gas_merges_after_a_few_hundred_kyr_and_sooner_in_hot_gas() {
        let warm = Blast::new(3.0, Ambient { n_h: 1.0, sound: 11.0 * KM_S, zeta: 1.0 }).merger_time() / YEAR;
        assert!((1e5..1e6).contains(&warm), "merger after {warm} yr");
        let hot = Blast::new(3.0, Ambient { n_h: 0.005, sound: 150.0 * KM_S, zeta: 1.0 }).merger_time() / YEAR;
        assert!(hot < warm, "{hot} vs {warm}");
    }

    #[test]
    fn the_local_bubble_s_supernovae_blow_a_bubble_of_its_measured_size() {
        // Zucker et al. 2022: 15 (+11/−7) supernovae over 14.4 Myr into 2.7 cm⁻³ gave a bubble of
        // 165 ± 6 pc expanding at 6.7 km/s. Weaver's adiabatic solution is known to overshoot.
        let ambient = Ambient { n_h: 2.7, sound: 1.0 * KM_S, zeta: 1.0 };
        let bubble = superbubble(15, 14.4e6 * YEAR, ambient).expect("a driven bubble");
        let (r, v) = (bubble.radius_cm, bubble.speed_cm_s);
        assert!(!bubble.stalled);
        assert!((150.0..260.0).contains(&(r / PC_CM)), "radius {} pc", r / PC_CM);
        assert!((5.0..12.0).contains(&(v / KM_S)), "speed {} km/s", v / KM_S);
    }

    #[test]
    fn radio_brightness_of_three_remnants_within_an_order_of_magnitude() {
        let within_ten = |model: f64, observed: f64| (observed / 10.0..observed * 10.0).contains(&model);
        // Tycho: R ≈ 4 pc (8′ at 3–4 kpc), ~5000 km/s into n ~ 0.3; 50 Jy over 8′: Σ = 1.2×10⁻¹⁹.
        let tycho = radio_surface_brightness(0.3, 5000.0 * KM_S, 4.0 * PC_CM);
        assert!(within_ten(tycho, 1.2e-19), "Tycho {tycho:e}");
        // Cygnus Loop: R ≈ 18.5 pc at 735 pc, shock ~350 km/s into n ~ 0.3; 210 Jy over
        // 230′ × 160′: Σ = 8.6×10⁻²² W m⁻² Hz⁻¹ sr⁻¹.
        let cygnus = radio_surface_brightness(0.3, 350.0 * KM_S, 18.5 * PC_CM);
        assert!(within_ten(cygnus, 8.6e-22), "Cygnus Loop {cygnus:e}");
        // Cas A: R ≈ 2.5 pc, 5000 km/s into its wind (n ~ 1); 2300 Jy at 3.3 kpc ⇒ L ≈ 3×10²⁵ erg/s/Hz.
        let sigma = radio_surface_brightness(1.0, 5000.0 * KM_S, 2.5 * PC_CM);
        let luminosity = sigma * 1e3 * 4.0 * PI * PI * (2.5 * PC_CM) * (2.5 * PC_CM);
        assert!(within_ten(luminosity, 3e25), "Cas A {luminosity:e}");
    }

    #[test]
    fn crab_like_pulsar_blows_a_nebula_of_about_two_parsecs() {
        // The Crab nebula, ~970 yr old, is about 4.4 × 2.9 pc across; its pulsar's spin-down was a
        // few ×10³⁸ erg/s, into ~5 M☉ of ejecta.
        let r = pulsar_wind_nebula(5e38 * 970.0 * YEAR, 5.0 * M_SUN_G, 970.0 * YEAR, 1e20);
        assert!((1.2..3.0).contains(&r), "{r} pc");
    }

    #[test]
    fn the_catalogue_holds_the_famous_remnants() {
        let table = catalogued_remnants();
        assert!(table.len() >= 100, "{} catalogued", table.len());
        let crab = table.iter().find(|c| c.name == "G184.6-5.8").expect("Crab");
        assert_eq!(crab.kind, Some(SupernovaType::CoreCollapse));
        let vela = table.iter().find(|c| c.name == "G263.9-3.3").expect("Vela");
        let d = heliocentric(vela.centre);
        assert!((sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) - 250.0).abs() < 1.0);
    }
}
