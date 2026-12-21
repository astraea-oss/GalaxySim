//! The **interstellar medium**: one scale-consistent continuous function of position (ADR 0004),
//! canonical (ADR 0005), asked through two queries:
//!
//! - [`Medium::sample`]: the mean density of each **gas phase**, the **interstellar dust** it
//!   carries, and the identity of the **molecular cloud** containing the query centre (if any),
//!   over a cube of a chosen size;
//! - [`Medium::column`]: the column of each phase, of hydrogen and of **interstellar dust** along a
//!   straight line, and from the dust the **reddening** E(B−V) and the **extinction** in any
//!   [`Band`].
//!
//! Callers never see how the medium is built. Today it holds **cold atomic gas** and **warm atomic
//! gas** as smooth axisymmetric components with a flat mid-plane, **seeded** **molecular clouds**
//! carrying all **molecular gas** (ADR 0001; there is no smooth molecular layer), and the
//! **interstellar dust** each phase carries, with **dust lanes** on the inner edges of the arms;
//! later phases, **gas warp**, turbulent structure and **catalogued** objects join behind the same
//! queries.
//!
//! Positions are galactocentric parsecs (the frame of `model::SUN`). Densities count hydrogen nuclei
//! (cm⁻³) and columns count hydrogen nuclei per cm²; masses derived from them are hydrogen only, with
//! helium an explicit ×1.36 for whoever needs it.
//!
//! Atomic gas (Kalberla & Kerp 2009, ARA&A 47, 27, "KK09"; the sources are gathered in
//! `research/gas-phases.md` on branch `research/gas-phases`). Formulas KK09 quote with R₀ = 8.5 kpc
//! are evaluated at the model's R₀ = 8.178 kpc.
//! - Surface density 6.9 − 5.9·e^{−(R/1.65 kpc)²} M☉ pc⁻²: about 1 at the centre, rising to a
//!   plateau by 3.5 kpc (the flat-topped profile of Ferrière 2001, Rev. Mod. Phys. 73, 1031, Fig. 1;
//!   ~1 at the centre rising outward in Miville-Deschênes, Murray & Lee 2017, ApJ 834, 57, §4.2.1;
//!   saturation for R ≲ 12.5 kpc in KK09 §3.1.3), then 30·e^{−(R−R₀)/3.75 kpc} where that is smaller
//!   (KK09 §3.1.3; Kalberla & Dedes 2008, A&A 487, 951), i.e. beyond 13.7 kpc, joined by a smooth
//!   minimum. The rise is a Gaussian rather than a ramp and the join is smooth so that cube means
//!   nest (ADR 0004). About 6.9×10⁹ M☉ inside 35 kpc.
//! - The plateau is the measured local value, 6.9 ± 1.1 M☉ pc⁻² hydrogen only (McKee, Parravano &
//!   Hollenbach 2015, ApJ 814, 13, "MPH15", Table 1: 9.7 ± 1.5 with helium and heavier elements,
//!   ×1.4, and the cold gas's 21 cm opacity corrected), not the ~10 of KK09 §3.1.3 that #37 quotes.
//!   MPH15 report (from Kalberla, private communication) that the Kalberla & Dedes surface densities
//!   behind that 10 include helium; read as hydrogen only, 10 gave a polar 21 cm column from the Sun
//!   of 5.8×10²⁰ cm⁻², against 3.7×10²⁰ outside the Local Bubble from Heiles 1976's fit (via MPH15
//!   eq. 13: 7.45×10²⁰ through the whole disc), and polar reddening 5–6× SFD's. The outer
//!   exponential is kept as KK09 give it: the helium remark is second-hand and names only the
//!   inner value, so nothing justifies rescaling it.
//! - The layer flares by e^{(R−R₀)/9.8 kpc}, KK09 §3.1.4's flare of the half width at half maximum,
//!   softened on the axis and held flat beyond 35 kpc where the fit ends.
//! - By mass, 28% of atomic gas is cold, 20% thermally unstable and 52% warm (Murray et al. 2018,
//!   ApJS 238, 14; arXiv:1806.06065). The six gas phases have no unstable phase, so unstable gas
//!   (250–1000 K) counts as warm atomic gas. The cold share is the same at every radius: Dickey et
//!   al. 2009 (ApJ 693, 1250) find the ratio of 21 cm absorption to emission roughly constant out to
//!   25 kpc, and KK09 §5.2 conclude the cold-to-warm mixture is constant throughout the Galaxy. It
//!   varies with height only, because the cold layer is thinner.
//! - Vertically, at R₀, cold atomic gas (28%) is a two-sided exponential of scale height 150 pc
//!   (KK09 §3.2.2, exponential per KK09 §5.1, from Kalberla 2003) and the warm disc (62%) one of
//!   200 pc. The warm height is derived, not quoted: it is the height at which Σ = 6.9 M☉ pc⁻² keeps
//!   the mid-plane density at 0.70 cm⁻³ (between Dickey & Lockman 1990's 0.57, via Ferrière 2001
//!   eq. 2, and KK09's 0.9; MPH15's optically thin 0.68), i.e. an effective thickness Σ/(2n₀) of
//!   199 pc, near Dickey & Lockman's 177 pc and MPH15's ~205 pc. KK09 §3.2.2's own 400 pc warm
//!   height came with mid-plane densities (0.3 and 0.1 cm⁻³) that imply about half the mass cold and
//!   only ~4 M☉ pc⁻², contradicting Murray+18's measured 28%; with 400 pc and Σ = 6.9 the mid-plane
//!   density would fall to 0.49 and the polar column barely change. The layer's half width at half
//!   maximum comes out at 126 pc at R₀, against KK09 §3.1.4's 150 pc and Dickey & Lockman's 127 pc.
//! - The other 10% of atomic gas (the anomalous or extraplanar share, KK09 §3.1; Kalberla & Dedes
//!   2008) is a warm extraplanar layer, exponential with scale height 1.6 kpc at R₀ (Marasco &
//!   Fraternali 2011, A&A 525, A134; arXiv:1010.3563), who measure this layer directly from its
//!   lagging kinematics. KK09 §3.2.2's faint 4 kpc component (0.001 cm⁻³, about 5% of the column) is
//!   a hydrostatic fit to all high-latitude emission, not the extraplanar layer itself, so it is not
//!   used. KK09 §3.1 note that much of this layer is cold and clumpy; the model counts it as warm
//!   until structure arrives.
//! - Every component flares by the same factor, so the shape is the same at every radius.
//!
//! Interstellar dust follows each gas phase through that phase's own dust per hydrogen:
//! - **Depletion** sets how the phases differ. Jenkins 2009 (ApJ 700, 1299, Table 4) puts 0.0095 u
//!   of C, O, Mg, Si, Fe and Ni in grains per H atom in the most depleted diffuse gas (F* = 1, the
//!   ζ Oph cold cloud) and 0.0040 u in the least (F* = 0). **Cold atomic gas** is fully depleted
//!   (F* = 1); **warm atomic gas** carries 0.42 of its dust per H (F* = 0). Dust per hydrogen
//!   therefore rises with the gas's density, as depletions do (Jenkins 2009 §10.2: F* = 0.772 +
//!   0.461 log⟨n_H⟩ along sight lines), through the phases: a sight line's F* is its mix of cold and
//!   warm gas.
//! - **The gas-to-dust ratio** sets the absolute scale: the local ISM as a whole has a gas-to-dust
//!   mass ratio γ (gas including helium, ×1.36) of 136, a hydrogen-to-dust ratio of ~100 (Giannetti
//!   et al. 2017, A&A 606, L12, §1), every phase's gas over every phase's dust. The mid-plane mix at
//!   R₀ (37% cold, 63% warm by hydrogen) carries it, so fully depleted gas has γ ≈ 86 and warm atomic
//!   gas ≈ 205. Jenkins' absolute grain masses would give γ ≈ 143 and ≈ 340 instead, ≈ 225 for the
//!   mix: dust masses summed from depletions fall short of the dust the local ISM is measured to
//!   hold (carbon's depletion in particular is measured on few sight lines), so the table sets only
//!   the contrast between the phases and the measured local ratio sets the scale.
//! - γ's log rises 0.087 dex/kpc outward (Giannetti et al. 2017, eq. 2; γ ∝ Z^−1.4) in every phase.
//!   Giannetti's eq. 2 gives 147 at their R₀ = 8.34 kpc; the model keeps 136 at its own R₀ and their
//!   slope. Their fit is poorly constrained inside ~4 kpc (research/interstellar-dust.md on branch
//!   research/interstellar-dust), so the ratio stops rising inward there, through a smooth minimum.
//! - Warm ionised gas will carry about a third of warm atomic gas's dust per H (West, Gaensler &
//!   Miville-Deschênes 2023, arXiv:2311.09434: τ₃₅₃/N_H 0.3 ± 0.3 against 1.0 ± 0.1 ×10⁻²⁶ cm²), and
//!   hot disc and hot halo gas none (grains sputter at ~10⁶ K), when those phases join.
//! - **Dust lanes** sit 300 pc inside the gas arm ridge (Vallée 2016, ApJ 821, 53: hot dust 340 ± 56
//!   pc inside the CO mid-arm; Vallée 2018, arXiv:1808.01379: ~315 pc; inside for every arm, Vallée
//!   2017, arXiv:1711.05228). Gas uses the broad two-armed log spiral of the stars (#37), and the gas
//!   is still axisymmetric, so the lane is carried by the dust alone: dust per hydrogen is modulated
//!   by [`morphology::arm_lane_contrast`], the broad arms' modulation taken 300 pc radially inward
//!   at each azimuth, with an arm-to-inter-arm ratio of 1.5 (the gas arm contrast of #37; amplitude
//!   0.2) and unit ring mean, so ring-averaged dust-to-gas ratios are untouched. It fades out within
//!   1.5 kpc of Sol, about the reach of the catalogued clouds that will replace the seeded medium
//!   there (ADR 0002: Edenhofer 2024 within 1.25 kpc), so the Sun keeps the mean dust of its ring,
//!   on which the extinction scale below is set; the broad two-armed pattern has no Local Arm and
//!   would otherwise put Sol in an inter-arm trough at 0.8. The fade moves the ring mean near the
//!   solar circle by under 0.1%. When gas gets its own arm contrast, the lane stays defined against
//!   the same ridge.
//!
//! Extinction (crate::extinction): reddening E(B−V) is proportional to the dust column, A_V = R_V ·
//! E(B−V) with R_V = 3.1, and every band follows Gordon et al. 2023. The scale is set by the atomic
//! gas as a whole: the solar circle's atomic layer, 28% cold and 72% warm by mass, has N_HI/E(B−V) =
//! 8.8×10²¹ cm⁻² mag⁻¹ (Lenz, Hensley & Doré 2017, ApJ 846, 38, measured on diffuse, almost wholly
//! atomic gas), so fully depleted gas has 5.1×10²¹ at R₀, near the 5.8×10²¹ that Bohlin, Savage &
//! Drake 1978 (ApJ 224, 132) measure on reddened sight lines, which include molecular gas. The
//! reddening scale is set on hydrogen, not on dust mass, so the gas-to-dust scale above does not
//! move it.

mod clouds;

pub use clouds::{MolecularCloud, MolecularCloudId};

use crate::extinction::Band;
use crate::morphology::{self, SOLAR_RADIUS_PC};
use clouds::{CloudIndex, GasDust, PointMolecular};
use gx_core::quadrature::{GAUSS_LEGENDRE_5, GAUSS_LEGENDRE_8};
use gx_core::units::{HYDROGEN_CM2_PER_SOLAR_MASS_PC2, HYDROGEN_MASS, PC_CM};
use libm::{atan2, exp, hypot, pow, sqrt};
use std::ops::{Add, Index, Mul};
use std::sync::{Arc, OnceLock};

/// A **gas phase** the medium holds. Warm ionised, hot disc and hot halo gas join later.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Phase {
    ColdAtomic,
    WarmAtomic,
    Molecular,
}

impl Phase {
    pub const ALL: [Phase; PHASES] = [Phase::ColdAtomic, Phase::WarmAtomic, Phase::Molecular];
}

const PHASES: usize = 3;

/// One value for each gas phase.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PerPhase([f64; PHASES]);

impl PerPhase {
    /// The sum over every phase.
    pub fn total(&self) -> f64 {
        self.0.iter().sum()
    }

    /// Each phase with its value, in the order of [`Phase::ALL`].
    pub fn iter(&self) -> impl Iterator<Item = (Phase, f64)> + '_ {
        Phase::ALL.into_iter().zip(self.0)
    }

    fn add_scaled(&mut self, other: PerPhase, weight: f64) {
        for (a, b) in self.0.iter_mut().zip(other.0) {
            *a += weight * b;
        }
    }

    fn scaled(mut self, weight: f64) -> PerPhase {
        for a in &mut self.0 {
            *a *= weight;
        }
        self
    }
}

impl Add for PerPhase {
    type Output = PerPhase;
    fn add(mut self, other: PerPhase) -> PerPhase {
        self.add_scaled(other, 1.0);
        self
    }
}

impl Mul<f64> for PerPhase {
    type Output = PerPhase;
    fn mul(self, weight: f64) -> PerPhase {
        self.scaled(weight)
    }
}

impl Index<Phase> for PerPhase {
    type Output = f64;
    fn index(&self, phase: Phase) -> &f64 {
        &self.0[phase as usize]
    }
}

/// What the medium is like, averaged over a cube.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct Sample {
    /// Hydrogen nuclei per cm³ in each phase.
    pub density: PerPhase,
    /// Interstellar dust carried by each phase (grams per cm³).
    pub dust: PerPhase,
    /// Identity of the **molecular cloud** containing the query centre, if any.
    pub molecular_cloud: Option<MolecularCloudId>,
}

/// What lies along a line.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct Column {
    /// Hydrogen nuclei per cm² in each phase.
    pub phase: PerPhase,
    /// Hydrogen nuclei per cm² in all phases (N_H).
    pub hydrogen: f64,
    /// Interstellar dust carried by each phase (grams per cm²).
    pub dust: PerPhase,
    /// Reddening E(B−V) (mag) on the extinction law's own scale: A_V / R_V, where Gordon et al. 2023
    /// define R_V = A(V)/E(B−V) at the law's monochromatic B and V (0.44 and 0.55 µm). Compare this
    /// with reddening maps and N_H/E(B−V) measurements (on their true scale, e.g. SFD × 0.86), and
    /// multiply by a band's A/E(B−V) for its extinction, as [`Column::extinction`] does.
    ///
    /// It is not quite the reddening a Landolt B − V colour shows: [`Column::extinction`] takes each
    /// band at its effective wavelength (0.4329 and 0.5422 µm for a 7000 K source), and A_B − A_V
    /// there is 1.0057 × E(B−V). To redden a synthetic B − V colour, use
    /// `extinction(Band::LandoltB) - extinction(Band::LandoltV)`, as for any other pair of bands.
    pub reddening: f64,
}

impl Column {
    /// Extinction (mag) in a band: E(B−V) × the band's A/E(B−V) under G23 at its effective wavelength.
    pub fn extinction(&self, band: Band) -> f64 {
        self.reddening * band.extinction_per_reddening()
    }
}

/// The interstellar medium of one galaxy seed.
#[derive(Clone, Debug)]
pub struct Medium {
    seed: u64,
    clouds: Arc<OnceLock<CloudIndex>>,
}

const ATOMIC_CENTRE_SURFACE_DENSITY: f64 = 1.0;
/// The inner rise reaches 99% of the plateau by 3.5 kpc: 6.9 − 5.9·e^{−(R/1.65 kpc)²}.
const ATOMIC_INNER_RISE_PC: f64 = 1650.0;
const ATOMIC_PLATEAU_SURFACE_DENSITY: f64 = 6.9;
const ATOMIC_OUTER_SURFACE_DENSITY_AT_R0: f64 = 30.0;
const ATOMIC_OUTER_SCALE_LENGTH_PC: f64 = 3750.0;
const ATOMIC_FLARE_SCALE_LENGTH_PC: f64 = 9800.0;
const ATOMIC_FLARE_LIMIT_PC: f64 = 35000.0;
const ATOMIC_FLARE_CORE_PC: f64 = 1000.0;
const SOFT_MIN_POWER: f64 = 20.0;
const COLD_SHARE: f64 = 0.28;
const EXTRAPLANAR_SHARE: f64 = 0.10;
const WARM_DISC_SHARE: f64 = 1.0 - COLD_SHARE - EXTRAPLANAR_SHARE;
const COLD_SCALE_HEIGHT_PC: f64 = 150.0;
const WARM_SCALE_HEIGHT_PC: f64 = 200.0;
const EXTRAPLANAR_SCALE_HEIGHT_PC: f64 = 1600.0;

/// Gas-to-dust mass ratio of the local ISM as a whole, gas including helium, every phase's gas over
/// every phase's dust (Giannetti et al. 2017, §1: hydrogen-to-dust ~100).
const GAS_TO_DUST_LOCAL: f64 = 136.0;
/// Gas mass per hydrogen mass (helium and heavier elements), the medium's ×1.36.
const GAS_PER_HYDROGEN: f64 = 1.36;
/// d log₁₀ γ / dR (per pc): 0.087 dex/kpc (Giannetti et al. 2017, eq. 2).
const GAS_TO_DUST_GRADIENT_PER_PC: f64 = 0.087e-3;
/// Inside this radius the gas-to-dust ratio stops falling inward.
const GAS_TO_DUST_INNER_LIMIT_PC: f64 = 4000.0;
/// Dust per H of each phase relative to fully depleted gas: cold atomic F* = 1, warm atomic F* = 0
/// (Jenkins 2009, Table 4: 0.0040 against 0.0095 u per H; checked in the tests below), molecular
/// gas fully depleted (F* = 1).
pub(super) const DUST_PER_HYDROGEN: [f64; PHASES] = [1.0, 0.42, 1.0];
/// N_HI/E(B−V) (cm⁻² mag⁻¹) of the solar circle's atomic layer as a whole (Lenz et al. 2017).
const ATOMIC_HYDROGEN_PER_REDDENING: f64 = 8.8e21;
/// The same for fully depleted gas at R₀: the atomic layer's dust per H is its mass-weighted mean.
const DEPLETED_HYDROGEN_PER_REDDENING: f64 =
    ATOMIC_HYDROGEN_PER_REDDENING * (COLD_SHARE * DUST_PER_HYDROGEN[0] + (1.0 - COLD_SHARE) * DUST_PER_HYDROGEN[1]);
/// Share of hydrogen in cold atomic gas in the mid-plane at R₀: each component's mid-plane density is
/// its share of the column over twice its scale height.
const LOCAL_COLD_SHARE: f64 = (COLD_SHARE / COLD_SCALE_HEIGHT_PC)
    / (COLD_SHARE / COLD_SCALE_HEIGHT_PC + WARM_DISC_SHARE / WARM_SCALE_HEIGHT_PC + EXTRAPLANAR_SHARE / EXTRAPLANAR_SCALE_HEIGHT_PC);
/// Dust per H of the local mid-plane mix relative to fully depleted gas (0.64).
const LOCAL_DUST_PER_HYDROGEN: f64 = LOCAL_COLD_SHARE * DUST_PER_HYDROGEN[0] + (1.0 - LOCAL_COLD_SHARE) * DUST_PER_HYDROGEN[1];
/// Dust mass (g) per hydrogen nucleus of fully depleted gas at R₀: the local mix carries γ = 136, so
/// fully depleted gas has γ = 136 × 0.64 ≈ 86.
const DEPLETED_DUST_PER_HYDROGEN_G: f64 = GAS_PER_HYDROGEN * HYDROGEN_MASS * 1000.0 / (GAS_TO_DUST_LOCAL * LOCAL_DUST_PER_HYDROGEN);
/// Arm-to-inter-arm ratio 1.5 of the dust lanes: 1 ± 0.2.
const DUST_LANE_AMPLITUDE: f64 = 0.2;
/// The dust lanes' crests lie this far (pc) radially inside the gas arm ridge.
const DUST_LANE_OFFSET_PC: f64 = 300.0;
/// The dust lanes fade out within this distance (pc) of Sol.
const DUST_LANE_SOLAR_FADE_PC: f64 = 1500.0;

/// Atomic surface density (M☉ pc⁻², hydrogen) at a galactocentric radius.
fn atomic_surface_density(radius: f64) -> f64 {
    let x = radius / ATOMIC_INNER_RISE_PC;
    let rise = ATOMIC_PLATEAU_SURFACE_DENSITY - ATOMIC_CENTRE_SURFACE_DENSITY;
    let inner = ATOMIC_PLATEAU_SURFACE_DENSITY - rise * exp(-x * x);
    let outer = ATOMIC_OUTER_SURFACE_DENSITY_AT_R0 * exp(-(radius - SOLAR_RADIUS_PC) / ATOMIC_OUTER_SCALE_LENGTH_PC);
    soft_min(inner, outer)
}

/// A smooth minimum of two positive values: `(a⁻ᵏ + b⁻ᵏ)^(−1/k)` with `k = SOFT_MIN_POWER`.
fn soft_min(a: f64, b: f64) -> f64 {
    soft_min_with_power(a, b, SOFT_MIN_POWER)
}

/// A smooth minimum of two positive values: `(a⁻ᵏ + b⁻ᵏ)^(−1/k)`. It has no kink, so cube averages
/// stay consistent across the change of regime (ADR 0004).
pub(super) fn soft_min_with_power(a: f64, b: f64, power: f64) -> f64 {
    let (low, high) = if a < b { (a, b) } else { (b, a) };
    low * libm::pow(1.0 + libm::pow(low / high, power), -1.0 / power)
}

/// The flare is a function of hypot(R, 1 kpc) rather than R, so the layer has no cusp on the axis;
/// it differs from KK09's e^{(R−R₀)/9.8 kpc} by under 1% outside 5 kpc and is exactly 1 at R₀.
fn atomic_flare(radius: f64) -> f64 {
    let soft = |r: f64| hypot(soft_min(r, ATOMIC_FLARE_LIMIT_PC), ATOMIC_FLARE_CORE_PC);
    exp((soft(radius) - soft(SOLAR_RADIUS_PC)) / ATOMIC_FLARE_SCALE_LENGTH_PC)
}

/// Mean over [low, high] of a unit-mass two-sided exponential of scale height h.
fn exponential_mean(low: f64, high: f64, h: f64) -> f64 {
    let width = high - low;
    if width <= 1e-6 * h {
        return exp(-(0.5 * (low + high)).abs() / h) / (2.0 * h);
    }
    let mass = if low >= 0.0 {
        0.5 * (exp(-low / h) - exp(-high / h))
    } else if high <= 0.0 {
        0.5 * (exp(high / h) - exp(low / h))
    } else {
        1.0 - 0.5 * exp(-high / h) - 0.5 * exp(low / h)
    };
    mass / width
}

/// Density of each phase (cm⁻³) at radius R averaged over heights [low, high].
fn vertical_mean(radius: f64, low: f64, high: f64) -> PerPhase {
    let column = atomic_surface_density(radius) * HYDROGEN_CM2_PER_SOLAR_MASS_PC2 / PC_CM;
    let flare = atomic_flare(radius);
    let cold = COLD_SHARE * exponential_mean(low, high, COLD_SCALE_HEIGHT_PC * flare);
    let warm = WARM_DISC_SHARE * exponential_mean(low, high, WARM_SCALE_HEIGHT_PC * flare)
        + EXTRAPLANAR_SHARE * exponential_mean(low, high, EXTRAPLANAR_SCALE_HEIGHT_PC * flare);
    PerPhase([column * cold, column * warm, 0.0])
}

/// Radial metallicity factor for interstellar dust per H, relative to R₀ (Giannetti et al. 2017,
/// eq. 2), floored smoothly inside 4 kpc.
pub(super) fn dust_metallicity_scale(radius: f64) -> f64 {
    let dex = |r: f64| pow(10.0, -GAS_TO_DUST_GRADIENT_PER_PC * (r - SOLAR_RADIUS_PC));
    soft_min(dex(radius), dex(GAS_TO_DUST_INNER_LIMIT_PC))
}

/// Dust per H of fully depleted gas at (x, y), relative to its value at R₀, with the dust lanes.
fn dust_scale(x: f64, y: f64) -> f64 {
    let radius = hypot(x, y);
    let lane = morphology::arm_lane_contrast(radius, atan2(y, x), SOLAR_RADIUS_PC, DUST_LANE_AMPLITUDE, DUST_LANE_OFFSET_PC, DUST_LANE_SOLAR_FADE_PC);
    dust_metallicity_scale(radius) * lane
}

/// What the quadratures carry: each phase's gas, and the dust it carries in units of fully depleted
/// gas at R₀ (H nuclei of that gas per cm³, or per cm² for a column).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Contents {
    gas: PerPhase,
    dust: PerPhase,
}

impl Contents {
    /// The mean contents over heights [low, high] above (x, y).
    fn vertical_mean(x: f64, y: f64, low: f64, high: f64) -> Contents {
        let gas = vertical_mean(hypot(x, y), low, high);
        let scale = dust_scale(x, y);
        let dust = PerPhase(std::array::from_fn(|k| gas.0[k] * DUST_PER_HYDROGEN[k] * scale));
        Contents { gas, dust }
    }

    /// Every phase's gas, then every phase's dust.
    fn values(&self) -> impl Iterator<Item = f64> {
        self.gas.0.into_iter().chain(self.dust.0)
    }

    fn add_scaled(&mut self, other: Contents, weight: f64) {
        self.gas.add_scaled(other.gas, weight);
        self.dust.add_scaled(other.dust, weight);
    }

    fn sample(&self, molecular_cloud: Option<MolecularCloudId>) -> Sample {
        Sample { density: self.gas, dust: self.dust * DEPLETED_DUST_PER_HYDROGEN_G, molecular_cloud }
    }
}

impl Add for Contents {
    type Output = Contents;
    fn add(mut self, other: Contents) -> Contents {
        self.add_scaled(other, 1.0);
        self
    }
}

impl Mul<f64> for Contents {
    type Output = Contents;
    fn mul(self, weight: f64) -> Contents {
        Contents { gas: self.gas * weight, dust: self.dust * weight }
    }
}

fn point(p: [f64; 3]) -> Contents {
    Contents::vertical_mean(p[0], p[1], p[2], p[2])
}

/// Horizontal quadrature: a cube's square is first cut into a power-of-two grid of squares no wider
/// than this (pc), the same squares its eight half-size cubes cut theirs into, so no square is wide
/// enough for its quadrature points to miss the disc.
const SAMPLE_GRID_PC: f64 = 51_200.0;
/// Each square is then halved until an 8×8-point Gauss–Legendre rule on it agrees with the same rule
/// on its four quarters to this fraction of the cube's mean density (or of the square's own, where
/// that is larger), phase by phase. The quarters' estimate, which is kept, is far closer still.
const SAMPLE_TOLERANCE: f64 = 1e-10;
const SAMPLE_MAX_DEPTH: u32 = 24;
/// Line panels start at most this long (pc) and split until two halves agree to this fraction.
const LINE_PANEL_PC: f64 = 2000.0;
const LINE_TOLERANCE: f64 = 1e-11;
/// A panel whose column is below this (cm⁻³ pc) is not refined further.
const LINE_FLOOR: f64 = 1e-12;
const LINE_MAX_DEPTH: u32 = 40;

impl Medium {
    pub fn new(galaxy_seed: u64) -> Medium {
        Medium {
            seed: galaxy_seed,
            clouds: Arc::new(OnceLock::new()),
        }
    }

    fn cloud_index(&self) -> &CloudIndex {
        self.clouds.get_or_init(|| CloudIndex::build(self.seed))
    }

    /// Look up one **molecular cloud** by its [`MolecularCloudId`].
    pub fn molecular_cloud(&self, id: MolecularCloudId) -> Option<MolecularCloud> {
        self.cloud_index().molecular_cloud(id)
    }

    /// Every **molecular cloud** in the galaxy, in canonical order.
    pub fn molecular_clouds(&self) -> impl Iterator<Item = MolecularCloud> + '_ {
        self.cloud_index().molecular_clouds()
    }

    /// Mean density of each phase, and of its dust, over the axis-aligned cube of side `scale_pc` centred on
    /// `centre_pc` (a point when the scale is 0). The mean over a cube equals the mean of the means
    /// over its eight half-size cubes at every scale: exactly in height, where the profiles are
    /// integrated analytically, and to well within 10⁻⁹ across, where adaptive quadrature holds every
    /// cube to the same tolerance of its own mean.
    pub fn sample(&self, centre_pc: [f64; 3], scale_pc: f64) -> Sample {
        let half = 0.5 * scale_pc.max(0.0);
        let PointMolecular { gas: mol_point_gas, dust: mol_point_dust, molecular_cloud } =
            self.cloud_index().point(centre_pc);
        if half == 0.0 {
            let mut contents = point(centre_pc);
            contents.gas.0[Phase::Molecular as usize] = mol_point_gas;
            contents.dust.0[Phase::Molecular as usize] = mol_point_dust;
            return contents.sample(molecular_cloud);
        }
        let (low, high) = (centre_pc[2] - half, centre_pc[2] + half);
        let f = |x: f64, y: f64| Contents::vertical_mean(x, y, low, high);
        let mut grid = 1;
        while scale_pc / grid as f64 > SAMPLE_GRID_PC {
            grid *= 2;
        }
        let side = scale_pc / grid as f64;
        let squares: Vec<Square> = (0..grid * grid)
            .map(|k| Square::new(&f, centre_pc[0] - half + side * (k / grid) as f64, centre_pc[1] - half + side * (k % grid) as f64, side))
            .collect();
        let weight = 1.0 / (grid * grid) as f64;
        let rough = squares.iter().fold(Contents::default(), |sum, square| sum + square.fine * weight);
        let mut contents = squares.into_iter().fold(Contents::default(), |sum, square| sum + square.refine(&f, rough, 0) * weight);
        let GasDust { gas: mol_gas, dust: mol_dust } = self.cloud_index().cube_mean(centre_pc, scale_pc);
        contents.gas.0[Phase::Molecular as usize] = mol_gas;
        contents.dust.0[Phase::Molecular as usize] = mol_dust;
        contents.sample(molecular_cloud)
    }

    /// Column of each phase, of hydrogen and of dust along the straight line between two points (the
    /// integral of the point densities along it), with the reddening and extinction of that dust.
    pub fn column(&self, from_pc: [f64; 3], to_pc: [f64; 3]) -> Column {
        let d = [to_pc[0] - from_pc[0], to_pc[1] - from_pc[1], to_pc[2] - from_pc[2]];
        let length = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        let mut column = Contents::default();
        if length > 0.0 {
            let at = |t: f64| point([from_pc[0] + t * d[0], from_pc[1] + t * d[1], from_pc[2] + t * d[2]]);
            // Break where the line crosses the mid-plane and where it passes closest to the axis.
            let mut breaks = vec![0.0, 1.0];
            if d[2] != 0.0 {
                breaks.push(-from_pc[2] / d[2]);
            }
            let planar = d[0] * d[0] + d[1] * d[1];
            if planar > 0.0 {
                breaks.push(-(from_pc[0] * d[0] + from_pc[1] * d[1]) / planar);
            }
            breaks.retain(|t| (0.0..=1.0).contains(t));
            breaks.sort_by(f64::total_cmp);
            breaks.dedup();
            for pair in breaks.windows(2) {
                let (a, b) = (pair[0], pair[1]);
                let panels = libm::ceil((b - a) * length / LINE_PANEL_PC).max(1.0) as usize;
                for k in 0..panels {
                    let (t0, t1) = (a + (b - a) * k as f64 / panels as f64, a + (b - a) * (k + 1) as f64 / panels as f64);
                    let whole = gauss_panel(&at, t0, t1);
                    column.add_scaled(adaptive(&at, t0, t1, whole, length, 0), length * PC_CM);
                }
            }
            let GasDust { gas: mol_gas, dust: mol_dust } = self.cloud_index().column(from_pc, to_pc, length);
            column.gas.0[Phase::Molecular as usize] += mol_gas * PC_CM;
            column.dust.0[Phase::Molecular as usize] += mol_dust * PC_CM;
        }
        let Contents { gas, dust } = column;
        Column {
            phase: gas,
            hydrogen: gas.total(),
            dust: dust * DEPLETED_DUST_PER_HYDROGEN_G,
            reddening: dust.total() / DEPLETED_HYDROGEN_PER_REDDENING,
        }
    }
}

/// One horizontal square of a cube with the 8×8-point Gauss–Legendre mean of the density over it
/// (`coarse`) and over each of its quarters.
struct Square {
    x: f64,
    y: f64,
    side: f64,
    coarse: Contents,
    quarters: [Contents; 4],
    /// The mean of the quarters.
    fine: Contents,
}

impl Square {
    fn new(f: &impl Fn(f64, f64) -> Contents, x: f64, y: f64, side: f64) -> Square {
        Square::with_coarse(f, x, y, side, gauss_square(f, x, y, side))
    }

    fn with_coarse(f: &impl Fn(f64, f64) -> Contents, x: f64, y: f64, side: f64, coarse: Contents) -> Square {
        let h = 0.5 * side;
        let quarters = [(0.0, 0.0), (h, 0.0), (0.0, h), (h, h)].map(|(dx, dy)| gauss_square(f, x + dx, y + dy, h));
        let fine = quarters.iter().fold(Contents::default(), |sum, &q| sum + q * 0.25);
        Square { x, y, side, coarse, quarters, fine }
    }

    /// The mean contents over the square, to `SAMPLE_TOLERANCE` of `scale` in every phase's gas and dust. The
    /// result depends only on the square, the density and `scale`, so a cube's estimate is the
    /// mean of its half-size cubes' estimates to within twice the tolerance.
    fn refine(&self, f: &impl Fn(f64, f64) -> Contents, scale: Contents, depth: u32) -> Contents {
        let settled = self.coarse.values().zip(self.fine.values()).zip(scale.values()).all(|((c, q), s)| (q - c).abs() <= SAMPLE_TOLERANCE * s.max(q.abs()) || q == c);
        if settled || depth >= SAMPLE_MAX_DEPTH {
            return self.fine;
        }
        let h = 0.5 * self.side;
        [(0.0, 0.0), (h, 0.0), (0.0, h), (h, h)].iter().zip(self.quarters).fold(Contents::default(), |sum, (&(dx, dy), coarse)| {
            sum + Square::with_coarse(f, self.x + dx, self.y + dy, h, coarse).refine(f, scale, depth + 1) * 0.25
        })
    }
}

/// 8×8-point Gauss–Legendre mean of f over the square with corner (x, y).
fn gauss_square(f: &impl Fn(f64, f64) -> Contents, x: f64, y: f64, side: f64) -> Contents {
    let h = 0.5 * side;
    let mut sum = Contents::default();
    for (u, wu) in GAUSS_LEGENDRE_8 {
        for (v, wv) in GAUSS_LEGENDRE_8 {
            sum.add_scaled(f(x + h * (1.0 + u), y + h * (1.0 + v)), 0.25 * wu * wv);
        }
    }
    sum
}

fn gauss_panel(f: &impl Fn(f64) -> Contents, a: f64, b: f64) -> Contents {
    let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
    let mut sum = Contents::default();
    for (x, w) in GAUSS_LEGENDRE_5 {
        sum.add_scaled(f(mid + half * x), w * half);
    }
    sum
}

/// ∫ f dt over [a, b] given the one-panel estimate, splitting until the halves agree in every
/// phase's gas and dust.
fn adaptive(f: &impl Fn(f64) -> Contents, a: f64, b: f64, whole: Contents, length: f64, depth: u32) -> Contents {
    let mid = 0.5 * (a + b);
    let (left, right) = (gauss_panel(f, a, mid), gauss_panel(f, mid, b));
    let mut halves = left;
    halves.add_scaled(right, 1.0);
    let floor = LINE_FLOOR * (b - a) * length;
    let settled = whole.values().zip(halves.values()).all(|(c, q)| ((q - c) * length).abs() <= (LINE_TOLERANCE * (q * length).abs()).max(floor));
    if depth >= LINE_MAX_DEPTH || settled {
        return halves;
    }
    let mut sum = adaptive(f, a, mid, left, length, depth + 1);
    sum.add_scaled(adaptive(f, mid, b, right, length, depth + 1), 1.0);
    sum
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Grain mass per H atom (u) at depletion strength F*, from Jenkins 2009 Table 4: for each element,
    /// protosolar abundance log(X/H) + 12, A_X, B_X, z_X and atomic mass; the gas keeps
    /// 10^(B_X + A_X (F* − z_X)) of the element and grains hold the rest.
    fn grain_mass_per_hydrogen(depletion: f64) -> f64 {
        const TABLE_4: [(f64, f64, f64, f64, f64); 7] = [
            (8.46, -0.101, -0.193, 0.803, 12.011), // C
            (7.90, -0.000, -0.109, 0.550, 14.007), // N
            (8.76, -0.225, -0.145, 0.598, 15.999), // O
            (7.62, -0.997, -0.800, 0.531, 24.305), // Mg
            (7.61, -1.136, -0.570, 0.305, 28.086), // Si
            (7.54, -1.285, -1.513, 0.437, 55.845), // Fe
            (6.29, -1.490, -1.829, 0.599, 58.693), // Ni
        ];
        TABLE_4
            .iter()
            .map(|&(abundance, a, b, z, mass)| pow(10.0, abundance - 12.0) * mass * (1.0 - pow(10.0, b + a * (depletion - z))))
            .sum()
    }

    #[test]
    fn warm_atomic_gas_carries_the_dust_of_the_weakest_depletions() {
        let ratio = grain_mass_per_hydrogen(0.0) / grain_mass_per_hydrogen(1.0);
        assert!((DUST_PER_HYDROGEN[1] - ratio).abs() < 0.005, "Jenkins F* = 0 against F* = 1: {ratio}");
    }
}
