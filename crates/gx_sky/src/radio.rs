//! Visual-only radio and γ-ray sky (ADR 0005, 0007): 21 cm, CO J=1–0, continuum at 408 MHz,
//! 1.42 GHz and 22.8 GHz, and diffuse γ rays, derived from the canonical **interstellar medium**,
//! its **Galactic magnetic field** and its **cosmic rays**. Nothing canonical depends on it.
//!
//! Each texel's ray is marched from the observer through [`Medium::column`] (exact columns of every
//! **gas phase** and its **interstellar dust** per step) and the medium's point queries:
//!
//! - **21 cm**: cold and warm atomic gas with their own spin temperatures (the medium's kinetic
//!   temperatures), radiative transfer channel by channel in line-of-sight velocity so cold gas
//!   absorbs the emission behind it at the same velocity (self-absorption), against the microwave
//!   background. Velocities come from a flat 230 km/s rotation curve (morphology's bar corotation
//!   uses 230–235 km/s) softened inside 0.5 kpc, plus each phase's thermal width and a 6 km/s
//!   non-thermal (cloud-to-cloud) dispersion, plus the rotation's spread across the step. HI4PI's
//!   column densities assume optically thin gas, so the scorecard compares N_HI = 1.823×10¹⁸
//!   cm⁻² × ∫T_B dv, as surveys do. The **Local Group galaxies**' atomic gas is added optically thin.
//! - **CO J=1–0**: W_CO = N(H₂)/X_CO(R). X_CO is the disc value 2×10²⁰ cm⁻² (K km s⁻¹)⁻¹ ±30%
//!   (Bolatto, Wolfire & Leroy 2013, ARA&A 51, 207, abstract), the factor the medium's molecular
//!   surface densities were built with (Nakanishi & Sofue 2006, Miville-Deschênes et al. 2017),
//!   so inside the solar circle the sky gives back the CO those masses came from. It is 3–10× lower
//!   at R ≈ 0–1.5 kpc (Bolatto et al. §IV; ¹⁄₁₀ here) and rises outward, to 3.7×10²⁰ at 11 kpc
//!   (Roman-Duval et al. 2016, ApJ 818, 144, via research/gas-phases.md), an e-folding of 4.6 kpc beyond R₀.
//!   The rise is the **CO-dark** fraction of molecular gas growing outward (Pineda et al. 2013,
//!   A&A 554, A103: ~20% at 4 kpc to ~80% at 10 kpc, ~30% Galaxy-wide): with CO-bright gas keeping
//!   its own conversion, X_CO = X_bright/(1 − f_dark), so [`co_dark_fraction`] is the share of
//!   molecular gas this conversion treats as dark, taking Pineda's Galaxy-wide 30% inside R₀.
//! - **Continuum**: synchrotron of the cosmic-ray leptons in the field (see `cosmic`), free-free
//!   emission and absorption of the diffuse warm ionised gas (in the optical's clouds, no denser than pressure balance), hot gas
//!   and, on their own, H II regions, whose gas is taken out of the diffuse layer's (Rybicki & Lightman 1979 eq. 5.14b with Draine 2011 eq. 10.9's Gaunt factor;
//!   absorption by Kirchhoff's law), spinning dust at 22.8 GHz, and the uniform microwave
//!   background (2.7255 K, Fixsen 2009) behind everything. Spinning dust is 20 µK per MJy sr⁻¹ of
//!   100 µm emission at 22.8 GHz (Dickinson et al. 2018, New Astron. Rev. 80, 1, §3.1: diffuse
//!   AME "≈20 µK/(MJy/sr) at 22.8 GHz") times DIRBE's 0.61 MJy sr⁻¹ per 10²⁰ H of high-latitude gas
//!   (#37's medium target), scaled by each phase's dust per H relative to high-latitude atomic gas:
//!   1.2×10⁻¹⁹ µK cm², near Dickinson et al.'s 6×10⁻²⁰ µK cm² at 30 GHz once the spectrum's fall
//!   from 23 to 30 GHz (20 → 6–10 µK per MJy sr⁻¹) is allowed for. H II regions within 1 kpc
//!   are the sim's own nebulae (`gx_galaxy::nebulae`), each a uniform sphere at its Strömgren
//!   density; beyond, their light is smooth, from the young groups' surface density times the mean
//!   ionising output per group of the sim's own groups around the Sun (ionisation-bounded:
//!   every photon recombines, case B).
//! - **γ rays**: pion decay, bremsstrahlung and inverse Compton scattering (see `cosmic`), with the
//!   local emissivity anchored to Abdo et al. 2009 above 100 MeV with Casandjian 2015's shape.
//!   Inverse Compton scattering uses the microwave background, the sky's own starlight grid
//!   ([`Starlight`]: the diffuse energy density in its five bands, 912 Å to 10 µm, normalised to
//!   the observed dust heating at the Sun) and dust emission: 0.31 eV cm⁻³ at the Sun (Draine 2011,
//!   Table 12.1), following the grid's total starlight elsewhere, since dust re-emits what it
//!   absorbs. That leaves out the dust's own distribution and the far infrared's free escape. The
//!   field is taken as isotropic.
//!
//! - **Supernova remnants**: #52's remnants with their 1 GHz surface brightness (its synchrotron
//!   estimate on the Σ–D relation, or Green's flux for a catalogued remnant), as shells a twelfth
//!   of the radius thick, limb-brightened, with S ∝ ν^−0.5. They are added on top of the ray,
//!   unabsorbed (free-free optical depth in the plane is ≲ 0.1 at 408 MHz).
//!
//! Not yet here: the remnants' shock lines, which need a shock-model table generated offline (the
//! published libraries carry no licence; see `data/README.md`).

mod cosmic;

pub use cosmic::{GAMMA_ENERGIES, GammaEmissivity, LOCAL_EMISSIVITY_ABOVE_100_MEV, gamma_energy};

use crate::starlight::Starlight;
use cosmic::{LeptonSpectrum, Leptons, ProtonRatio};
use gx_galaxy::clusters::{group_surface_density, groups_in_sphere};
use gx_galaxy::medium::{Medium, Phase, RemnantKind};
use gx_galaxy::model::SUN;
use gx_galaxy::morphology::SOLAR_RADIUS_PC;
use gx_galaxy::nebulae::{emission_nebula, massive_members};
use gx_galaxy::stellar::StellarGrid;
use gx_core::{PerSeed, units::PC_CM};
use libm::{exp, expm1, hypot, log, sqrt};
use std::sync::{Arc, OnceLock};

type Vec3 = [f64; 3];

/// A radio or γ-ray band of the sky bake.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum RadioBand {
    /// 21 cm line of atomic hydrogen, velocity-integrated.
    Hi21cm,
    /// ¹²CO J=1–0 at 115.27 GHz, velocity-integrated.
    CoJ10,
    /// Continuum at 408 MHz (Haslam et al. 1982).
    Continuum408Mhz,
    /// Continuum at 1.42 GHz (Reich 1982; Reich & Reich 1986).
    Continuum1420Mhz,
    /// Continuum at 22.8 GHz (WMAP's K band).
    Continuum23Ghz,
    /// Diffuse γ rays between two energies (GeV); [`RadioBand::GAMMA`] is #37's 0.1–100 GeV.
    Gamma { from_gev: f64, to_gev: f64 },
}

/// Speed of light (m s⁻¹), Boltzmann (J K⁻¹) and Planck (J s) constants.
const C: f64 = 299_792_458.0;
const K_B: f64 = 1.380_649e-23;
const H: f64 = 6.626_070_15e-34;
const HI_FREQUENCY_HZ: f64 = 1.420_405_752e9;
const CO_FREQUENCY_HZ: f64 = 115.271_201_8e9;
/// N_HI per ∫T_B dv in the optically thin limit (cm⁻² per K km s⁻¹).
pub const HI_COLUMN_PER_K_KM_S: f64 = 1.823e18;
/// The microwave background's temperature (K): Fixsen 2009, ApJ 707, 916.
pub const CMB_TEMPERATURE_K: f64 = 2.7255;
const GEV_J: f64 = 1.602_176_634e-10;

impl RadioBand {
    /// #37's γ-ray band.
    pub const GAMMA: RadioBand = RadioBand::Gamma { from_gev: 0.1, to_gev: 100.0 };

    /// The continuum frequency (Hz), if the band is continuum.
    pub fn frequency_hz(self) -> Option<f64> {
        match self {
            RadioBand::Continuum408Mhz => Some(408.0e6),
            RadioBand::Continuum1420Mhz => Some(1.42e9),
            RadioBand::Continuum23Ghz => Some(22.8e9),
            _ => None,
        }
    }

    /// Velocity-integrated brightness temperature (K km s⁻¹) of a line band's radiance
    /// (W m⁻² sr⁻¹): ∫I_ν dν = (2kν³/c³) ∫T_B dv in the Rayleigh–Jeans limit.
    pub fn line_k_km_s(self, radiance_w_m2_sr: f64) -> Option<f64> {
        let nu = match self {
            RadioBand::Hi21cm => HI_FREQUENCY_HZ,
            RadioBand::CoJ10 => CO_FREQUENCY_HZ,
            _ => return None,
        };
        Some(radiance_w_m2_sr / (2.0 * K_B * nu * nu * nu / (C * C * C)) / 1000.0)
    }

    /// Rayleigh–Jeans brightness temperature (K) of a continuum band's intensity (W m⁻² Hz⁻¹ sr⁻¹).
    pub fn brightness_temperature_k(self, intensity: f64) -> Option<f64> {
        self.frequency_hz().map(|nu| intensity * C * C / (2.0 * K_B * nu * nu))
    }
}

/// Planck intensity (W m⁻² Hz⁻¹ sr⁻¹).
fn planck(nu: f64, t: f64) -> f64 {
    2.0 * H * nu * nu * nu / (C * C) / expm1(H * nu / (K_B * t))
}

pub struct RadioRequest {
    pub seed: u64,
    pub observer_pc: Vec3,
    /// Bands to bake, each only when requested. Outputs follow this order.
    pub bands: Vec<RadioBand>,
    pub resolution: usize,
}

pub struct RadioBake {
    pub resolution: usize,
    /// One cube per requested band, faces and texels as [`crate::Bake`]: line bands in
    /// line-integrated W m⁻² sr⁻¹, continuum in W m⁻² Hz⁻¹ sr⁻¹ (microwave background included),
    /// γ rays in W m⁻² sr⁻¹ integrated over the band's energies.
    pub cubes: Vec<Vec<f32>>,
    /// **Validity distance** (pc), as [`crate::Bake`]'s: from the nearest H II region or supernova
    /// remnant if a continuum band was asked for, and the diffuse gas.
    pub validity_pc: f64,
}

/// Share of molecular gas without CO that the conversion [`x_co`] implies at radius `r_pc`
/// relative to CO-bright gas at the solar circle's 30% (Pineda et al. 2013's Galaxy-wide share).
pub fn co_dark_fraction(r_pc: f64) -> f64 {
    let bright = (1.0 - LOCAL_CO_DARK) * X_CO_DISC;
    if r_pc < CMZ_X_CO_RADIUS_PC {
        return LOCAL_CO_DARK;
    }
    (1.0 - bright / x_co(r_pc)).max(LOCAL_CO_DARK)
}
const LOCAL_CO_DARK: f64 = 0.3;
const X_CO_DISC: f64 = 2.0e20;
const X_CO_SCALE_PC: f64 = 4600.0;
const CMZ_X_CO_RADIUS_PC: f64 = 1500.0;
/// X_CO near the centre over the disc's: ¹⁄₁₀, the low end of Bolatto et al.'s 3–10× lower that
/// the medium's central molecular zone implies (3.5×10⁷ M☉ of H₂ against Dame et al.'s W_CO there,
/// as Dahmen et al. 1998 found).
const CMZ_X_CO_SHARE: f64 = 0.1;

/// CO-to-H₂ conversion X_CO (cm⁻² per K km s⁻¹) at Galactocentric radius `r_pc`.
pub fn x_co(r_pc: f64) -> f64 {
    let centre = CMZ_X_CO_SHARE + (1.0 - CMZ_X_CO_SHARE) / (1.0 + exp(-(r_pc - CMZ_X_CO_RADIUS_PC) / 250.0));
    let outward = exp((r_pc - SOLAR_RADIUS_PC).max(0.0) / X_CO_SCALE_PC);
    X_CO_DISC * centre * outward
}

/// Energy density of dust emission at the Sun (eV cm⁻³): Draine 2011, Physics of the Interstellar
/// and Intergalactic Medium, Table 12.1.
const LOCAL_DUST_EMISSION_EV_CM3: f64 = 0.31;
const EV_ERG: f64 = 1.602_176_634e-12;

/// The radiation field's energy densities at a point (eV cm⁻³): the microwave background, dust
/// emission and each starlight band, shortest wavelength first (see the module docs).
fn radiation_field(starlight: &Starlight, p: Vec3) -> [f64; cosmic::RADIATION] {
    let bands = starlight.diffuse_energy_density(p);
    let local: f64 = starlight.diffuse_energy_density(SUN).iter().sum();
    let mut out = [0.0; cosmic::RADIATION];
    out[0] = cosmic::microwave_energy_density();
    out[1] = LOCAL_DUST_EMISSION_EV_CM3 * bands.iter().sum::<f64>() / local;
    for (o, u) in out[2..].iter_mut().zip(bands) {
        *o = u / EV_ERG;
    }
    out
}

/// The emission model of one galaxy seed: point emissivities for the bake and for the scorecard.
pub struct Emission {
    seed: u64,
    medium: Arc<Medium>,
    leptons: Arc<Leptons>,
    hii: Arc<HiiLight>,
    /// Built on the first γ-ray query, so radio bakes never wait for it.
    starlight: OnceLock<Arc<Starlight>>,
}

impl Emission {
    pub fn new(seed: u64) -> Emission {
        let medium = Medium::shared(seed);
        let leptons = Leptons::get(&medium, seed);
        Emission { seed, hii: HiiLight::get(seed), medium, leptons, starlight: OnceLock::new() }
    }

    pub fn medium(&self) -> &Medium {
        &self.medium
    }

    /// Energy densities (eV cm⁻³) of the radiation field that inverse Compton scattering draws on:
    /// the microwave background, dust emission, then the [`Starlight`] grid's bands from the far
    /// ultraviolet to the near infrared.
    pub fn radiation_field(&self, p: Vec3) -> [f64; cosmic::RADIATION] {
        radiation_field(self.starlight.get_or_init(|| Starlight::of(self.seed)), p)
    }

    fn leptons(&self, p: Vec3) -> (LeptonSpectrum, gx_galaxy::medium::CosmicRays) {
        let cr = self.medium.cosmic_rays(p);
        let height = p[2] - self.medium.midplane_pc(p[0], p[1]);
        (self.leptons.at(p, height, &cr), cr)
    }

    /// γ-ray emissivity at a point (ph s⁻¹ cm⁻³ sr⁻¹ GeV⁻¹ on [`gamma_energy`]), with the gas of
    /// every phase there.
    pub fn gamma(&self, p: Vec3) -> GammaEmissivity {
        let hydrogen = self.medium.sample(p, 0.0).density.total();
        self.gamma_with(p, hydrogen)
    }

    fn gamma_with(&self, p: Vec3, hydrogen: f64) -> GammaEmissivity {
        let (leptons, cr) = self.leptons(p);
        cosmic::gamma(hydrogen, &leptons, &ProtonRatio::new(&cr), &self.radiation_field(p))
    }

    /// Inverse Compton emissivity of the **Fermi bubbles**' own electrons (ph s⁻¹ cm⁻³ sr⁻¹ GeV⁻¹
    /// on [`gamma_energy`]): their part of [`Emission::gamma`], without the gas query.
    pub fn fermi_bubbles(&self, p: Vec3) -> [f64; GAMMA_ENERGIES] {
        if self.medium.cosmic_rays(p).fermi_bubbles() == 0.0 {
            return [0.0; GAMMA_ENERGIES];
        }
        self.gamma_with(p, 0.0).fermi_bubbles
    }

    /// Synchrotron emissivity (W m⁻³ Hz⁻¹ sr⁻¹) at `nu_hz` toward the unit direction `n`.
    pub fn synchrotron(&self, p: Vec3, n: Vec3, nu_hz: f64) -> f64 {
        let (leptons, _) = self.leptons(p);
        cosmic::synchrotron(&leptons, self.medium.magnetic_field(p).perpendicular_sq(n), nu_hz) * 0.1
    }
}

/// H II-region light: the smooth ionising output per young group, and the dust per H of
/// high-latitude atomic gas that the spinning-dust emissivity is quoted against.
struct HiiLight {
    photons_per_group: f64,
    /// Exponential scale height (pc) of that output about the gas mid-plane, by ring of [`LAYER_RING_PC`].
    layer_pc: [f64; LAYER_RINGS],
    reference_dust_per_hydrogen: f64,
}

/// How many galaxy seeds' H II light and lepton tables stay in memory between uses: as many as media.
const SEEDS_KEPT: usize = 4;
/// Radius (pc) of the disc around the Sun whose young groups set the mean ionising output.
const HII_SAMPLE_RADIUS_PC: f64 = 3000.0;
/// Rings the height of the ionising output is measured in: out to 20 kpc, past nearly all of it.
const LAYER_RING_PC: f64 = 2000.0;
const LAYER_RINGS: usize = 10;
/// Within this distance of the observer H II regions are the sim's own nebulae.
const NEBULA_RADIUS_PC: f64 = 1000.0;
const HII_TEMPERATURE_K: f64 = 8000.0;
/// Case B recombination coefficient at 8000 K (cm³ s⁻¹), as `gx_galaxy::nebulae` uses.
const CASE_B: f64 = 2.6e-13;

impl HiiLight {
    fn get(seed: u64) -> Arc<HiiLight> {
        static CACHE: PerSeed<OnceLock<Arc<HiiLight>>> = PerSeed::new(SEEDS_KEPT);
        CACHE.get(seed, OnceLock::new).get_or_init(|| Arc::new(HiiLight::build(seed))).clone()
    }

    fn build(seed: u64) -> HiiLight {
        let groups = groups_in_sphere(seed, SUN, HII_SAMPLE_RADIUS_PC);
        let grid = StellarGrid::get();
        let photons: f64 = groups
            .iter()
            .filter_map(|g| emission_nebula(g, &massive_members(g, grid)))
            .map(|n| n["ionizing_photons_per_s"].as_f64().unwrap())
            .sum();
        let medium = Medium::shared(seed);
        let polar = medium.column(SUN, [SUN[0], SUN[1], 20_000.0]);
        let atomic = [Phase::ColdAtomic, Phase::WarmAtomic];
        let dust: f64 = atomic.iter().map(|&p| polar.dust[p]).sum();
        let hydrogen: f64 = atomic.iter().map(|&p| polar.phase[p]).sum();
        // An exponential layer's mean distance from its middle is its scale height.
        let mut heights = [[0.0; 2]; LAYER_RINGS];
        for region in medium.hii_regions() {
            let [x, y, z] = region.centre_pc;
            if let Some(ring) = heights.get_mut((hypot(x, y) / LAYER_RING_PC) as usize) {
                ring[0] += region.ionising_photons_per_s * (z - medium.midplane_pc(x, y)).abs();
                ring[1] += region.ionising_photons_per_s;
            }
        }
        let whole = heights.iter().fold([0.0; 2], |s, r| [s[0] + r[0], s[1] + r[1]]);
        HiiLight {
            photons_per_group: photons / groups.len().max(1) as f64,
            // The few rings with next to no regions take the galaxy's mean.
            layer_pc: heights.map(|[sum, weight]| if weight > 1e-3 * whole[1] { sum / weight } else { whole[0] / whole[1] }),
            reference_dust_per_hydrogen: dust / hydrogen,
        }
    }

    /// Ionising photons per second per cm³ at `p`: young groups per pc² times the mean output, spread
    /// over an exponential layer as thick as the H II regions' about the gas mid-plane, `midplane` pc
    /// high at `p`.
    fn photons(&self, p: Vec3, midplane: f64) -> f64 {
        let per_pc2 = group_surface_density(p[0], p[1]);
        if per_pc2 <= 0.0 {
            return 0.0;
        }
        let h = self.layer_pc[((hypot(p[0], p[1]) / LAYER_RING_PC) as usize).min(LAYER_RINGS - 1)];
        per_pc2 * self.photons_per_group * exp(-(p[2] - midplane).abs() / h) / (2.0 * h) / (PC_CM * PC_CM * PC_CM)
    }
}

/// Free-free emissivity (W m⁻³ Hz⁻¹ sr⁻¹) per unit n_e Σ Z² n_i (cm⁻⁶) at temperature `t`:
/// 6.8×10⁻³⁸ T^−½ e^{−hν/kT} g_ff erg s⁻¹ cm⁻³ Hz⁻¹ over 4π (Rybicki & Lightman 1979 eq. 5.14b),
/// with g_ff = ln{exp[5.960 − (√3/π) ln(ν₉ T₄^−1.5)] + e} (Draine 2011 eq. 10.9).
fn free_free(nu: f64, t: f64) -> f64 {
    let gaunt = log(exp(5.960 - 3f64.sqrt() / std::f64::consts::PI * log(nu * 1e-9 * libm::pow(t * 1e-4, -1.5))) + std::f64::consts::E);
    6.8e-38 / sqrt(t) * exp(-H * nu / (K_B * t)) * gaunt / (4.0 * std::f64::consts::PI) * 0.1
}

/// Spinning-dust brightness per H of high-latitude atomic gas at 22.8 GHz (K cm²): 20 µK per MJy
/// sr⁻¹ at 100 µm times 0.61 MJy sr⁻¹ per 10²⁰ H.
const SPINNING_DUST_K_CM2: f64 = 20e-6 * 0.61e-20;

/// One explicit H II region on a ray: where it is along the ray, its optical depth and emission.
struct NebulaCrossing {
    distance_pc: f64,
    chord_cm: f64,
    electrons_sq: f64,
}

/// Rotation speed (km s⁻¹) at radius r (pc): flat 230 km/s softened inside 0.5 kpc.
fn rotation_km_s(r: f64) -> f64 {
    230.0 * r / hypot(r, 500.0)
}

/// Line-of-sight velocity (km s⁻¹) of gas on circular orbits at `p` seen from `o` along `d`, relative
/// to the observer's own circular orbit.
fn los_velocity(p: Vec3, o: Vec3, d: Vec3) -> f64 {
    let v = |q: Vec3| {
        let r = hypot(q[0], q[1]).max(1.0);
        let s = rotation_km_s(r) / r;
        [-q[1] * s, q[0] * s]
    };
    let (a, b) = (v(p), v(o));
    (a[0] - b[0]) * d[0] + (a[1] - b[1]) * d[1]
}

const CHANNEL_KM_S: f64 = 1.0;
const CHANNELS: usize = 900;
/// Non-thermal velocity dispersion of atomic gas (km s⁻¹).
const NON_THERMAL_KM_S: f64 = 6.0;
/// k/m_H in km² s⁻² K⁻¹.
const THERMAL_KM2_S2_K: f64 = 1.380_649e-23 / 1.673_557_5e-27 * 1e-6;

/// Ray steps (pc): 10 pc near the observer, growing by 15% to 400 pc, and 2 kpc steps once the
/// ray is 30 kpc from the Galactic centre, out to `reach` from the observer.
pub(crate) fn steps(o: Vec3, d: Vec3, reach: f64) -> Vec<f64> {
    let mut edges = vec![0.0];
    let mut s = 0.0;
    while s < reach {
        let p = crate::ray_position(o, d, s);
        let far = crate::length(p) > 30_000.0;
        let step = (0.15 * s).clamp(10.0, if far { 2000.0 } else { 400.0 });
        s += step;
        edges.push(s);
        // Outside the halo and moving away, nothing is left but the Stream and other galaxies.
        if far && crate::length(p) > 200_000.0 {
            break;
        }
    }
    edges
}

struct Needs {
    hi: bool,
    co: bool,
    continuum: Vec<f64>,
    gamma: Vec<[f64; GAMMA_ENERGIES]>,
}

/// Band weights for ∫ E² j d ln E between two energies, with E² j linear in ln E between grid points.
fn gamma_weights(from_gev: f64, to_gev: f64) -> [f64; GAMMA_ENERGIES] {
    let mut w = [0.0; GAMMA_ENERGIES];
    let (a, b) = (log(from_gev), log(to_gev));
    for i in 0..GAMMA_ENERGIES - 1 {
        let (x0, x1) = (log(gamma_energy(i)), log(gamma_energy(i + 1)));
        let (lo, hi) = (a.max(x0), b.min(x1));
        if hi <= lo {
            continue;
        }
        // ∫ over [lo, hi] of the linear interpolant: weights on the two end nodes.
        let span = x1 - x0;
        let (u0, u1) = ((lo - x0) / span, (hi - x0) / span);
        let node1 = 0.5 * (u1 * u1 - u0 * u0) * span;
        let node0 = (u1 - u0) * span - node1;
        w[i] += node0;
        w[i + 1] += node1;
    }
    w
}

/// Bake the requested radio and γ-ray bands.
pub fn bake(r: &RadioRequest) -> RadioBake {
    let n = r.resolution;
    assert!(n > 0);
    let beams: Vec<(Vec3, f64)> = (0..6 * n * n).map(|i| (crate::direction(i, n), crate::solid_angle(i, n))).collect();
    let values = sight_lines(r, &beams);
    let cubes = (0..r.bands.len()).map(|b| values.iter().map(|v| v[b] as f32).collect()).collect();
    let medium = Medium::shared(r.seed);
    let continuum = r.bands.iter().any(|b| b.frequency_hz().is_some());
    let regions = medium.hii_regions().map(|x| (x.centre_pc, x.radius_pc));
    let bodies = regions.chain(remnant_shells(&medium).into_iter().map(|x| (x.centre, x.radius)));
    let validity_pc = crate::validity_among(r.observer_pc, bodies.filter(|_| continuum), n);
    RadioBake { resolution: n, cubes, validity_pc }
}

/// The requested bands toward each of `beams`, each a unit direction and the solid angle (sr) it
/// stands for, in [`RadioBake`]'s units; one value per band in the request's order, per beam.
/// `resolution` is not used. H II regions smaller than a beam would be hit or missed by its
/// central ray: their flux is spread over the beam nearest their centre instead, and larger ones
/// are crossed by the rays.
pub fn sight_lines(r: &RadioRequest, beams: &[(Vec3, f64)]) -> Vec<Vec<f64>> {
    assert!(r.observer_pc.iter().all(|v| v.is_finite()));
    let emission = Emission::new(r.seed);
    let needs = Needs {
        hi: r.bands.contains(&RadioBand::Hi21cm),
        co: r.bands.contains(&RadioBand::CoJ10),
        continuum: r.bands.iter().filter_map(|b| b.frequency_hz()).collect(),
        gamma: r
            .bands
            .iter()
            .filter_map(|b| match *b {
                RadioBand::Gamma { from_gev, to_gev } => Some(gamma_weights(from_gev, to_gev)),
                _ => None,
            })
            .collect(),
    };
    let nebulae: Vec<(Vec3, f64, f64)> = if needs.continuum.is_empty() {
        Vec::new()
    } else {
        let grid = StellarGrid::get();
        groups_in_sphere(r.seed, r.observer_pc, NEBULA_RADIUS_PC)
            .iter()
            .filter_map(|g| emission_nebula(g, &massive_members(g, grid)))
            .map(|v| {
                let c: Vec<f64> = v["pc"].as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect();
                (
                    [c[0], c[1], c[2]],
                    v["radius_pc"].as_f64().unwrap(),
                    v["ionizing_photons_per_s"].as_f64().unwrap(),
                )
            })
            .collect()
    };
    // A source smaller than its beam is a point: its flux goes to the beam nearest its centre, if
    // that beam covers it (within twice the beam's equal-area radius, which holds a tiling grid's
    // corners); a source outside every beam is left out.
    let beam_radius = |i: usize| (beams[i].1 / std::f64::consts::PI).sqrt();
    let covering_beam = |to: Vec3| -> Option<usize> {
        let distance = crate::length(to);
        let cosine = |i: usize| (0..3).map(|k| beams[i].0[k] * to[k]).sum::<f64>() / distance;
        let nearest = (0..beams.len()).max_by(|&a, &b| cosine(a).total_cmp(&cosine(b)))?;
        (cosine(nearest).clamp(-1.0, 1.0).acos() <= 2.0 * beam_radius(nearest)).then_some(nearest)
    };
    let mut resolved = Vec::new();
    let mut unresolved = Vec::new();
    for (c, radius, photons) in nebulae {
        let to: Vec3 = std::array::from_fn(|k| c[k] - r.observer_pc[k]);
        let distance = crate::length(to);
        if distance == 0.0 || beams.is_empty() {
            continue;
        }
        if radius >= distance * beam_radius(covering_beam(to).unwrap_or(0)) {
            resolved.push((c, radius, photons));
        } else if let Some(i) = covering_beam(to) {
            unresolved.push((i, radius, photons, distance));
        }
    }
    let shells = if needs.continuum.is_empty() { Vec::new() } else { remnant_shells(emission.medium()) };
    let mut values = vec![Vec::new(); beams.len()];
    crate::parallel(&mut values, |i, out| *out = march(&emission, r, &needs, &resolved, beams[i].0));
    let first_continuum = usize::from(needs.hi) + usize::from(needs.co);
    for (i, radius, photons, distance) in unresolved {
        for (k, &nu) in needs.continuum.iter().enumerate() {
            values[i][first_continuum + k] += nebula_flux(nu, radius, photons, distance) / beams[i].1;
        }
    }
    // Supernova remnants: resolved shells add their limb-brightened profile to every ray through
    // them, and unresolved ones their flux to the beam that covers them.
    for shell in &shells {
        let to: Vec3 = std::array::from_fn(|k| shell.centre[k] - r.observer_pc[k]);
        let distance = crate::length(to);
        let nearest = if distance > shell.radius { covering_beam(to) } else { None };
        match nearest {
            Some(i) if shell.radius < distance * beam_radius(i) => {
                let flux = shell.surface_brightness * std::f64::consts::PI * (shell.radius / distance).powi(2);
                for (k, &nu) in needs.continuum.iter().enumerate() {
                    values[i][first_continuum + k] += flux * remnant_spectrum(nu) / beams[i].1;
                }
            }
            _ => {
                for (i, (d, _)) in beams.iter().enumerate() {
                    let path = shell.path_pc(r.observer_pc, *d);
                    if path > 0.0 {
                        for (k, &nu) in needs.continuum.iter().enumerate() {
                            values[i][first_continuum + k] += shell.surface_brightness * path / shell.mean_path_pc * remnant_spectrum(nu);
                        }
                    }
                }
            }
        }
    }
    // Bands come out in the request's order: map each to its slot in a beam's values.
    values.into_iter().map(|v| (0..r.bands.len()).map(|b| v[band_slot(&r.bands, b)]).collect()).collect()
}

/// Radio spectral index of supernova remnants' synchrotron, S ∝ ν^−α: 0.5 for #52's E⁻² electrons
/// (Ranasinghe & Leahy 2023's mean is 0.51).
const REMNANT_INDEX: f64 = 0.5;

/// A remnant's surface brightness at `nu` relative to its 1 GHz value.
fn remnant_spectrum(nu: f64) -> f64 {
    libm::pow(nu / 1e9, -REMNANT_INDEX)
}

/// A supernova remnant's radio shell: #52's mean 1 GHz surface brightness spread over a shell a
/// twelfth of the radius thick (the thickness #52's brightness assumes).
struct RemnantShell {
    centre: Vec3,
    radius: f64,
    surface_brightness: f64,
    /// The shell's path length averaged over its disc (pc): its volume over πR².
    mean_path_pc: f64,
}

impl RemnantShell {
    const INNER: f64 = 11.0 / 12.0;

    /// Length (pc) of the ray from `o` along unit `d` inside the shell.
    fn path_pc(&self, o: Vec3, d: Vec3) -> f64 {
        let to: Vec3 = std::array::from_fn(|k| self.centre[k] - o[k]);
        let along = (0..3).map(|k| to[k] * d[k]).sum::<f64>();
        let miss_sq = (0..3).map(|k| to[k] * to[k]).sum::<f64>() - along * along;
        // Length of the ray's s ≥ 0 part inside a sphere of radius `r`.
        let chord = |r: f64| {
            let h_sq = r * r - miss_sq;
            if h_sq <= 0.0 {
                return 0.0;
            }
            let h = sqrt(h_sq);
            ((along + h) - (along - h).max(0.0)).max(0.0)
        };
        chord(self.radius) - chord(self.radius * Self::INNER)
    }
}

/// Every supernova remnant in the medium with a radio shell.
fn remnant_shells(m: &Medium) -> Vec<RemnantShell> {
    m.remnants()
        .filter(|x| x.kind == RemnantKind::SupernovaRemnant && x.radio_surface_brightness > 0.0)
        .map(|x| RemnantShell {
            centre: x.centre_pc,
            radius: x.radius_pc,
            surface_brightness: x.radio_surface_brightness,
            mean_path_pc: 4.0 / 3.0 * x.radius_pc * (1.0 - libm::pow(RemnantShell::INNER, 3.0)),
        })
        .collect()
}

/// Where band `b` sits in a texel's values: 21 cm, CO, each continuum frequency, each γ band.
fn band_slot(bands: &[RadioBand], b: usize) -> usize {
    let hi = usize::from(bands.contains(&RadioBand::Hi21cm));
    let co = usize::from(bands.contains(&RadioBand::CoJ10));
    let continuum = bands.iter().filter(|x| x.frequency_hz().is_some()).count();
    match bands[b] {
        RadioBand::Hi21cm => 0,
        RadioBand::CoJ10 => hi,
        RadioBand::Gamma { .. } => hi + co + continuum + bands[..b].iter().filter(|x| matches!(x, RadioBand::Gamma { .. })).count(),
        _ => hi + co + bands[..b].iter().filter(|x| x.frequency_hz().is_some()).count(),
    }
}


fn march(e: &Emission, r: &RadioRequest, needs: &Needs, nebulae: &[(Vec3, f64, f64)], d: Vec3) -> Vec<f64> {
    let o = r.observer_pc;
    let m = &e.medium;
    let reach = if needs.hi || needs.co { 200_000.0 } else { 60_000.0 };
    let edges = steps(o, d, reach);
    // 21 cm: per channel, optical depth so far and brightness above the background.
    let (mut tau, mut tb) = if needs.hi { (vec![0.0; CHANNELS], vec![0.0; CHANNELS]) } else { (Vec::new(), Vec::new()) };
    let mut co = 0.0;
    let nc = needs.continuum.len();
    let mut intensity = vec![0.0; nc];
    let mut depth = vec![0.0; nc];
    let mut gamma = vec![0.0; needs.gamma.len()];
    let crossings = nebula_crossings(o, d, nebulae);
    let mut next_nebula = 0;
    let want_cr = nc > 0 || !needs.gamma.is_empty();
    for pair in edges.windows(2) {
        let (s0, s1) = (pair[0], pair[1]);
        let mid = crate::ray_position(o, d, 0.5 * (s0 + s1));
        // Nebulae that lie before this step's end shine through what is in front of them.
        while next_nebula < crossings.len() && crossings[next_nebula].distance_pc < s1 {
            let x = &crossings[next_nebula];
            for k in 0..nc {
                let nu = needs.continuum[k];
                let kappa = x.electrons_sq * free_free(nu, HII_TEMPERATURE_K) / planck(nu, HII_TEMPERATURE_K) * 1e-2;
                let t = kappa * x.chord_cm;
                intensity[k] += exp(-depth[k]) * planck(nu, HII_TEMPERATURE_K) * (-expm1(-t));
                depth[k] += t;
            }
            next_nebula += 1;
        }
        let (from, to) = (crate::ray_position(o, d, s0), crate::ray_position(o, d, s1));
        let column = m.column(from, to);
        let length_cm = (s1 - s0) * PC_CM;
        let hydrogen = column.hydrogen / length_cm;
        let r_mid = hypot(mid[0], mid[1]);
        if needs.co {
            co += column.phase[Phase::Molecular] / 2.0 / x_co(r_mid);
        }
        let atomic = column.phase[Phase::ColdAtomic] + column.phase[Phase::WarmAtomic];
        let ionised = column.phase[Phase::WarmIonised] + column.phase[Phase::HotDisc] + column.phase[Phase::HotHalo];
        let sample = ((needs.hi && atomic > 0.0) || (nc > 0 && ionised > 0.0)).then(|| m.sample(mid, 0.0));
        if needs.hi && atomic > 0.0 {
            let s = sample.as_ref().unwrap();
            let v = los_velocity(mid, o, d);
            let spread = los_velocity(crate::ray_position(o, d, s1), o, d) - los_velocity(crate::ray_position(o, d, s0), o, d);
            hi_step(&mut tau, &mut tb, v, spread, [(column.phase[Phase::ColdAtomic], s.temperature[Phase::ColdAtomic]), (column.phase[Phase::WarmAtomic], s.temperature[Phase::WarmAtomic])]);
        }
        let in_halo = r_mid < 31_500.0 && (mid[2] - m.midplane_pc(mid[0], mid[1])).abs() < 6000.0;
        if want_cr && in_halo {
            let (leptons, cr) = e.leptons(mid);
            if nc > 0 {
                let b_perp_sq = m.magnetic_field(mid).perpendicular_sq(d);
                let s = sample.as_ref();
                // The H II regions' gas shines on its own, below and in `nebula_crossings`: only the
                // diffuse layer is left to the ray, as in the optical (`nebulae::Diffuse`).
                let diffuse = crate::nebulae::diffuse_density(m, &column, from, to);
                // Free electrons squared per cm⁶ with their temperatures, clumped by the filling factor.
                let thermal: Vec<(f64, f64)> = s
                    .map(|s| {
                        [Phase::WarmIonised, Phase::HotDisc, Phase::HotHalo]
                            .iter()
                            .map(|&p| {
                                if p == Phase::WarmIonised {
                                    if diffuse <= 0.0 {
                                        return (0.0, s.temperature[p]);
                                    }
                                    // The optical's clouds: no denser than pressure balance allows.
                                    let clouds = crate::nebulae::cloud_density(diffuse, m.warm_ionised_conditions(mid, diffuse).1, r_mid);
                                    let ionised = s.ionised_fraction[p];
                                    return (ionised * ionised * diffuse * clouds, Medium::warm_ionised_cloud_temperature(clouds));
                                }
                                // Hot gas: helium fully ionised too (n_e = 1.2 n_H, Σ Z² n_i = 1.38 n_H).
                                let n = column.phase[p] / length_cm;
                                (1.2 * 1.38 * n * n / s.filling_factor[p].max(1e-3), s.temperature[p])
                            })
                            .collect()
                    })
                    .unwrap_or_default();
                let dust: f64 = column.dust.total() / length_cm;
                let hii = if s0 >= NEBULA_RADIUS_PC { e.hii.photons(mid, e.medium.midplane_pc(mid[0], mid[1])) } else { 0.0 };
                for k in 0..nc {
                    let nu = needs.continuum[k];
                    let mut j = cosmic::synchrotron(&leptons, b_perp_sq, nu) * 0.1;
                    let mut kappa = 0.0;
                    for &(product, t) in &thermal {
                        let jt = product * free_free(nu, t);
                        j += jt;
                        kappa += jt / planck(nu, t);
                    }
                    if hii > 0.0 {
                        // Every ionising photon recombines: n_e n_p = q / α_B.
                        let jt = hii / CASE_B * free_free(nu, HII_TEMPERATURE_K);
                        j += jt;
                        kappa += jt / planck(nu, HII_TEMPERATURE_K);
                    }
                    if nu > 10e9 {
                        j += 2.0 * K_B * nu * nu / (C * C) * SPINNING_DUST_K_CM2 * 100.0 * dust / e.hii.reference_dust_per_hydrogen;
                    }
                    // W m⁻³ Hz⁻¹ sr⁻¹ over the step's length in m.
                    let l = length_cm * 1e-2;
                    let t = kappa * l;
                    let add = if t > 1e-6 { j / kappa * (-expm1(-t)) } else { j * l };
                    intensity[k] += exp(-depth[k]) * add;
                    depth[k] += t;
                }
            }
            if !needs.gamma.is_empty() {
                let g = cosmic::gamma(hydrogen, &leptons, &ProtonRatio::new(&cr), &e.radiation_field(mid));
                for (out, weights) in gamma.iter_mut().zip(&needs.gamma) {
                    let mut sum = 0.0;
                    for (i, w) in weights.iter().enumerate() {
                        let k = gamma_energy(i);
                        sum += w * k * k * g.total(i);
                    }
                    // GeV s⁻¹ cm⁻² sr⁻¹ → W m⁻² sr⁻¹.
                    *out += sum * length_cm * GEV_J * 1e4;
                }
            }
        } else if nc > 0 && ionised > 0.0 {
            // Beyond the cosmic-ray halo: free-free of the hot halo only.
            let s = sample.as_ref().unwrap();
            let n = column.phase[Phase::HotHalo] / length_cm;
            let t = s.temperature[Phase::HotHalo];
            for k in 0..nc {
                let nu = needs.continuum[k];
                let j = 1.2 * 1.38 * n * n * free_free(nu, t);
                intensity[k] += exp(-depth[k]) * j * length_cm * 1e-2;
            }
        }
    }
    let mut out = Vec::new();
    if needs.hi {
        let thin: f64 = {
            let lg = m.local_group().column(o, crate::ray_position(o, d, 1.5e6));
            lg.galaxies.atomic / HI_COLUMN_PER_K_KM_S
        };
        let w = tb.iter().sum::<f64>() * CHANNEL_KM_S + thin;
        out.push(line_radiance(HI_FREQUENCY_HZ, w));
    }
    if needs.co {
        out.push(line_radiance(CO_FREQUENCY_HZ, co));
    }
    for k in 0..nc {
        out.push(intensity[k] + exp(-depth[k]) * planck(needs.continuum[k], CMB_TEMPERATURE_K));
    }
    out.extend(gamma);
    out
}

/// Line radiance (W m⁻² sr⁻¹) of ∫T_B dv (K km s⁻¹).
fn line_radiance(nu: f64, w: f64) -> f64 {
    2.0 * K_B * nu * nu * nu / (C * C * C) * w * 1000.0
}

/// One step of 21 cm transfer: `columns` of cold and warm atomic gas (cm⁻²) at their spin
/// temperatures, centred on velocity `v` with the rotation's `spread` across the step.
fn hi_step(tau: &mut [f64], tb: &mut [f64], v: f64, spread: f64, columns: [(f64, f64); 2]) {
    let widths = columns.map(|(_, t)| sqrt(THERMAL_KM2_S2_K * t + NON_THERMAL_KM_S * NON_THERMAL_KM_S + spread * spread / 12.0));
    let reach = 4.0 * widths[0].max(widths[1]);
    let centre = (v / CHANNEL_KM_S + CHANNELS as f64 / 2.0).round() as i64;
    let half = (reach / CHANNEL_KM_S).ceil() as i64;
    for c in (centre - half).max(0)..(centre + half + 1).min(CHANNELS as i64) {
        let u = (c as f64 - CHANNELS as f64 / 2.0) * CHANNEL_KM_S;
        let mut dtau = 0.0;
        let mut source = 0.0;
        for ((n, t), w) in columns.iter().zip(widths) {
            let phi = exp(-0.5 * ((u - v) / w) * ((u - v) / w)) / (w * 2.506_628_27);
            let x = n * phi / HI_COLUMN_PER_K_KM_S / t.max(1.0);
            dtau += x;
            source += x * t;
        }
        if dtau <= 0.0 {
            continue;
        }
        let s = source / dtau;
        let c = c as usize;
        let emitted = if dtau > 1e-6 { -expm1(-dtau) } else { dtau };
        tb[c] += (s - CMB_TEMPERATURE_K) * emitted * exp(-tau[c]);
        tau[c] += dtau;
    }
}

/// Electron density squared (cm⁻⁶) of a uniform ionisation-bounded sphere: 3Q / (4π α_B R³).
fn nebula_electrons_sq(radius_pc: f64, photons: f64) -> f64 {
    let r_cm = radius_pc * PC_CM;
    3.0 * photons / (4.0 * std::f64::consts::PI * CASE_B * r_cm * r_cm * r_cm)
}

/// Flux density (W m⁻² Hz⁻¹) of a uniform H II sphere at `distance_pc`: ∫ B_ν(T)(1 − e^{−τ(p)}) dΩ
/// over impact parameters p, τ along each chord.
fn nebula_flux(nu: f64, radius_pc: f64, photons: f64, distance_pc: f64) -> f64 {
    let kappa = nebula_electrons_sq(radius_pc, photons) * free_free(nu, HII_TEMPERATURE_K) / planck(nu, HII_TEMPERATURE_K) * 1e-2 * PC_CM;
    let mut sum = 0.0;
    for (u, w) in gx_core::quadrature::GAUSS_LEGENDRE_8 {
        let p = 0.5 * radius_pc * (1.0 + u);
        let chord = 2.0 * sqrt(radius_pc * radius_pc - p * p);
        sum += 0.5 * radius_pc * w * 2.0 * std::f64::consts::PI * p * (-expm1(-kappa * chord));
    }
    planck(nu, HII_TEMPERATURE_K) * sum / (distance_pc * distance_pc)
}

fn nebula_crossings(o: Vec3, d: Vec3, nebulae: &[(Vec3, f64, f64)]) -> Vec<NebulaCrossing> {
    let mut out: Vec<NebulaCrossing> = nebulae
        .iter()
        .filter_map(|&(c, radius, photons)| {
            let to: Vec3 = std::array::from_fn(|k| c[k] - o[k]);
            let along = to[0] * d[0] + to[1] * d[1] + to[2] * d[2];
            let miss_sq = to.iter().map(|x| x * x).sum::<f64>() - along * along;
            if along <= 0.0 || miss_sq >= radius * radius {
                return None;
            }
            let chord = 2.0 * sqrt(radius * radius - miss_sq);
            Some(NebulaCrossing { distance_pc: along, chord_cm: chord * PC_CM, electrons_sq: nebula_electrons_sq(radius, photons) })
        })
        .collect();
    out.sort_by(|a, b| a.distance_pc.total_cmp(&b.distance_pc));
    out
}
