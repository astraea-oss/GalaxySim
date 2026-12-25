//! Where the **nebular lines** shine (#58), visual-only: the diffuse **warm ionised gas**, each
//! **H II region**'s ionised shell and the halo its leaked light ionises, and the cooling shells of
//! radiative **supernova remnants**. Line physics is in `lines`.
//!
//! - **H II regions**: the medium's shell profile ((r² − r_in²)(R² − r²))² at its peak density. Each
//!   radius takes the Cloudy model of the region's ionising stars (their photon-weighted T_eff), its
//!   inner-face ionisation parameter U = Q / (4π r_in² n c) (n the shell's rms density) and the
//!   local O/H, at the share of the absorbed light reached from the inner face. A density-bounded
//!   region absorbs only 1 − its leak fraction, so it stops short of the ionisation front and has no
//!   [S II] rim; a radiation-bounded one reaches the front, its ionised rim.
//!   The light the rims of its **pillars** and **globules** stop is not taken from the shell's, so it is
//!   counted twice, but it is little: those rims hold 0.006% of the shells' Hα over the galaxy, under 1%
//!   in 99 regions of 100 and 9% in the worst (seeds 42 and 43).
//! - **Ionised rims** (#51), on **pillars**, **cometary globules** and the **molecular clouds** leaked
//!   light reaches: the same models at the rim's own flux and density, entered from the stars' side,
//!   so [O III] glows on the outside and [S II] against the cloud. A rim's density fades as
//!   (1 + cos θ)/2 away from its stars, and its light as the square of that. They absorb all the
//!   ionising light falling on them.
//! - **Halos and the diffuse layer**: warm ionised gas is clumped into clouds of density n/f, so its
//!   emission measure is n²/f per unit length (Gaensler et al. 2008's filling factor, as the medium
//!   gives it), but no cloud is denser than thermal pressure balance with the gas around it allows (Wolfire et
//!   al. 2003's P(R)): the arms' denser layer fills more of space instead. Its temperature is the
//!   medium's rule at that cloud density. Its ionisation is a whole Cloudy model at log U =
//!   −3.25, inside the 10⁻⁴–10⁻³ Reynolds 1995 infers from the Hα skins of H I clouds (as quoted by
//!   Haffner et al. 2009 §II.B) and set there by the near-plane [O III]/Hα of ≈ 0.06 (Madsen et al.
//!   2006), which keeps H⁺/H above 0.9 (Reynolds 1998, Hausen 2002, ibid.). The
//!   light's hardness is the photon-weighted T_eff of what the H II regions leak near the plane,
//!   softening with height to that of a 35 kK star: helium absorbs the hardest photons on their way
//!   out of the plane, and the diffuse gas's faint He I recombination puts He⁺/He near 0.3, a
//!   spectrum softer than the O stars' (Madsen et al. 2006 §2, §4). The softening, a Gaussian of
//!   300 pc in height, is fitted, not derived: it is set so that O⁺⁺/O falls from ≈ 0.1 near the
//!   plane to ≲ 0.02 above 700 pc, as WHAM measures along a vertical filament (Madsen et al. 2006 §5).
//! - **Radiative supernova remnants**: a shell of a twelfth of the radius radiating, per line, the
//!   shock grid's emission per gram times the mass the shock sweeps up, 1.4 m_H n₀ v_s 4πR² per
//!   second. Remnants still in free expansion or the Sedov phase, whose faint Balmer-dominated
//!   shocks need non-radiative shock physics the grid lacks, and superbubbles, whose walls the H II
//!   regions and diffuse gas already light, add nothing.
use gx_core::units::{GAS_PER_HYDROGEN, PC_CM};
use crate::lines::{GRIDS, IONS, Ion, Ionisation, LINES, Line, abundances, h_alpha_emissivity, oxygen, quenched, ratios, thin_ratios};
use crate::{direction, index, paint::{GlowSource, Glows}, solid_angle};
use gx_galaxy::medium::{HiiRegion, HiiRegionId, IonisedRim, Medium, Phase, Remnant, RemnantId, RemnantStage};

type Vec3 = [f64; 3];

const LIGHT_CM_S: f64 = 2.997_924_58e10;
const HYDROGEN_G: f64 = 1.673_557_5e-24;
const SOLAR_HYDROGEN: f64 = 1.988_92e33 / HYDROGEN_G;
/// He/H by number, for electrons from singly ionised helium.
const HELIUM: f64 = 0.0851;
/// Radial nodes across a shell or ball, and impact parameters of its tabulated profile.
const NODES: usize = 64;
const IMPACTS: usize = 48;
/// A remnant's radiating shell, as a fraction of its radius.
const REMNANT_SHELL: f64 = 1. / 12.;

/// The diffuse gas's ionisation parameter (see the module doc).
const DIFFUSE_LOG_U: f64 = -3.25;
/// T_eff (K) of the softest light the diffuse gas sees, far from the plane, and the height (pc)
/// over which the leaked light softens to it.
const SOFT_TEMPERATURE: f64 = 35_000.;
const SOFTENING_HEIGHT_PC: f64 = 300.;

/// Hardness (T_eff, K) of the light ionising the diffuse gas at a height above the gas mid-plane,
/// given the hardness of the leaked light.
fn diffuse_hardness(leaked: f64, z_rel: f64) -> f64 {
    SOFT_TEMPERATURE + (leaked - SOFT_TEMPERATURE).max(0.) * (-(z_rel / SOFTENING_HEIGHT_PC).powi(2)).exp()
}

/// Photon-weighted ionising temperature of the light H II regions leak, which ionises the diffuse gas.
fn leaked_temperature(m: &Medium) -> f64 {
    let (mut w, mut t) = (0., 0.);
    for r in m.hii_regions() {
        let leaked = r.ionising_photons_per_s * r.leak_fraction;
        w += leaked;
        t += leaked * r.ionising_temperature_k;
    }
    if w > 0. { t / w } else { 35_000. }
}

/// Thermal pressure P/k (K cm⁻³) of the interstellar medium at R₀ = 0 and its radial scale (pc): Wolfire et al.
/// 2003 (ApJ 587, 278, eq. 7), 1.4×10⁴ e^{−R/5.5 kpc}, ≈ 3000 K cm⁻³ near the Sun as Jenkins &
/// Tripp 2011 measure (log P/k = 3.58).
const PRESSURE_K_CM3: f64 = 1.4e4;
const PRESSURE_SCALE_PC: f64 = 5_500.;
/// Particles per hydrogen nucleus in warm ionised gas: protons, electrons (with He⁺) and helium.
const PARTICLES_PER_H: f64 = 2.0 + 2.0 * HELIUM;

/// Hydrogen density (cm⁻³) inside the clouds of warm ionised gas of mean density `density` at the
/// medium's filling factor `filling`, at Galactocentric radius `radius` (pc): n/f, but no denser than
/// thermal pressure balance with the gas around allows, n_c T(n_c) ≤ P/(2.17 k), unless the gas fills
/// all space. The medium's mid-plane filling factor (0.04, Gaensler et al. 2008) is fitted to the
/// thick disc; applied to the spiral arms' denser layer it would pack 0.1 cm⁻³ into clouds of
/// 2–5 cm⁻³, ten times over-pressured, and their Hα would outshine what the H II regions leak.
pub(crate) fn cloud_density(density: f64, filling: f64, radius: f64) -> f64 {
    let clumped = density / filling.max(1e-6);
    let pressure = PRESSURE_K_CM3 * (-radius / PRESSURE_SCALE_PC).exp() / PARTICLES_PER_H;
    // n T(n) rises monotonically; bisect in log n for the balance density.
    let (mut lo, mut hi) = (1e-4f64, 1e2f64);
    for _ in 0..40 {
        let mid = (lo * hi).sqrt();
        if mid * Medium::warm_ionised_cloud_temperature(mid) > pressure { hi = mid } else { lo = mid }
    }
    clumped.min(lo.max(density))
}

/// Lines of warm ionised gas at mean density `density` (cm⁻³), the medium's filling factor
/// `filling`, height `z_rel` (pc) and Galactocentric radius `radius` (pc): 4πj_Hα (erg s⁻¹ cm⁻³)
/// and every line's ratio to Hα. Its clouds' density is [`cloud_density`], their temperature the
/// medium's rule for it.
fn diffuse_emission(density: f64, filling: f64, z_rel: f64, radius: f64, hardness: f64) -> (f64, [f64; LINES], Ionisation) {
    let clouds = cloud_density(density, filling, radius);
    let filling = density / clouds;
    let temperature = Medium::warm_ionised_cloud_temperature(clouds);
    let mut state = GRIDS.whole(diffuse_hardness(hardness, z_rel), DIFFUSE_LOG_U, oxygen(radius));
    state.temperature = temperature;
    let (h_alpha, electrons) = diffuse_h_alpha(clouds, &state);
    (filling * h_alpha, ratios(&state, electrons, abundances(radius)), state)
}

/// 4πj_Hα (erg s⁻¹ cm⁻³) inside clouds of hydrogen density `clouds` (cm⁻³), and their electron density.
fn diffuse_h_alpha(clouds: f64, state: &Ionisation) -> (f64, f64) {
    let protons = clouds * state.fractions[Ion::HII as usize];
    let electrons = protons + clouds * HELIUM * state.fractions[Ion::HeII as usize];
    (protons * electrons * h_alpha_emissivity(state.temperature), electrons)
}

/// Mean hydrogen density (cm⁻³) of the diffuse warm ionised gas along the segment a→b of this column:
/// less the gas of the H II regions, which shine as emitters of their own.
pub(crate) fn diffuse_density(m: &Medium, column: &gx_galaxy::medium::Column, a: Vec3, b: Vec3) -> f64 {
    let all = column.phase[Phase::WarmIonised];
    if all <= 0. {
        return 0.;
    }
    let length_cm = (0..3).map(|k| (b[k] - a[k]).powi(2)).sum::<f64>().sqrt() * PC_CM;
    (all - m.hii_column(a, b)).max(0.) / length_cm
}

/// What the diffuse grid needs per galaxy.
pub(crate) struct Diffuse<'a> {
    pub medium: &'a Medium,
    pub hardness: f64,
}

impl<'a> Diffuse<'a> {
    pub(crate) fn new(medium: &'a Medium) -> Self {
        Self { medium, hardness: leaked_temperature(medium) }
    }

    /// Radiance per line (W m⁻² sr⁻¹) of a segment's diffuse warm ionised gas, as it leaves the
    /// segment: its mean density from the column less the H II regions' share, clumped by the
    /// filling factor at its midpoint.
    pub(crate) fn segment(&self, column: &gx_galaxy::medium::Column, a: Vec3, b: Vec3) -> [f64; LINES] {
        let length_pc = (0..3).map(|k| (b[k] - a[k]).powi(2)).sum::<f64>().sqrt();
        let mut out = [0.; LINES];
        if length_pc <= 0. {
            return out;
        }
        let density = diffuse_density(self.medium, column, a, b);
        if density <= 0. {
            return out;
        }
        let mid: Vec3 = std::array::from_fn(|k| 0.5 * (a[k] + b[k]));
        let (_, filling) = self.medium.warm_ionised_conditions(mid, density);
        let z_rel = mid[2] - self.medium.midplane_pc(mid[0], mid[1]);
        let (h_alpha, ratio, _) = diffuse_emission(density, filling, z_rel, mid[0].hypot(mid[1]), self.hardness);
        let radiance = h_alpha * length_pc * PC_CM / (4. * std::f64::consts::PI) * 1e-3;
        for (o, r) in out.iter_mut().zip(ratio) {
            *o = radiance * r;
        }
        out
    }
}

/// [`diffuse_emission`] tabulated for a sky's texels over what it depends on but the gas's own
/// density: height above the gas mid-plane and Galactocentric radius.
///
/// Of gas of mean density n in clouds of density c, the emissivity is n c E(T), the clouds' T running
/// between two limits as S/(S + c) falls from 1 to 0 with their density; E is kept at both limits
/// and halfway, for the parabola through them.
pub(crate) struct EmissionTable {
    /// Index in [`crate::lines::ALL_LINES`] of each line held.
    pub lines: Vec<usize>,
    /// S (cm⁻³).
    pub sparse_density: f32,
    /// By height and radius: [`EmissionTable::VALUES`] and then E of each line at the three temperatures.
    values: Vec<f32>,
}

impl EmissionTable {
    /// The filling factor and the clouds' greatest density (cm⁻³).
    pub const VALUES: usize = 2;
    const HEIGHTS: usize = 48;
    const RADII: usize = 48;
    /// Node k is at `k / (nodes − k)` times this height and radius (pc).
    const MIDDLE_PC: (f64, f64) = (400., 8000.);

    pub fn new(m: &Medium, lines: Vec<usize>) -> Self {
        let hardness = leaked_temperature(m);
        // T = a + b S/(S + c).
        let t = Medium::warm_ionised_cloud_temperature;
        let (sparse, dense) = (t(1e-12), t(1e12));
        let share = (t(1.) - dense) / (sparse - dense);
        let sparse_density = share / (1. - share);
        let rows = crate::galaxies::queue(Self::HEIGHTS * Self::RADII, |i| {
            let at = |k: usize, of: usize, middle: f64| middle * k as f64 / (of - k) as f64;
            let (z, radius) = (at(i / Self::RADII, Self::HEIGHTS, Self::MIDDLE_PC.0), at(i % Self::RADII, Self::RADII, Self::MIDDLE_PC.1));
            let midplane = m.midplane_pc(radius, 0.);
            let filling = m.warm_ionised_conditions([radius, 0., midplane + z], 1.).1;
            // However dense its clumps would be, the clouds stop at the pressure balance.
            let greatest = cloud_density(1e-4, 1e-6, radius);
            let mut row = vec![filling as f32, greatest as f32];
            let at_share: [_; 3] = [1e-6, 0.5, 1. - 1e-6].map(|share| {
                // Of gas that fills all space, so that its own density is its clouds'.
                let density = sparse_density * (1. - share) / share;
                let mut state = GRIDS.whole(diffuse_hardness(hardness, z), DIFFUSE_LOG_U, oxygen(radius));
                state.temperature = t(density);
                let (h_alpha, electrons) = diffuse_h_alpha(density, &state);
                // Few of these clouds are dense enough for collisions to quench a line.
                (h_alpha / (density * density), ratios(&state, electrons.min(1.), abundances(radius)))
            });
            for &l in &lines {
                row.extend(at_share.iter().map(|(h_alpha, ratio)| (h_alpha * ratio[l] * PC_CM / (4. * std::f64::consts::PI) * 1e-3) as f32));
            }
            row
        });
        Self { lines, sparse_density: sparse_density as f32, values: rows.concat() }
    }

    /// Every value at a height and radius (pc).
    pub fn at(&self, z: f64, radius: f64, out: &mut [f32]) {
        let place = |x: f64, of: usize, middle: f64| {
            let k = (of as f64 * x / (middle + x)).min((of - 1) as f64 - 1e-9);
            (k as usize, (k - k.floor()) as f32)
        };
        let ((i, u), (j, v)) = (place(z.abs(), Self::HEIGHTS, Self::MIDDLE_PC.0), place(radius, Self::RADII, Self::MIDDLE_PC.1));
        let row = |i: usize, j: usize| &self.values[(i * Self::RADII + j) * out.len()..];
        let (a, b, c, d) = (row(i, j), row(i, j + 1), row(i + 1, j), row(i + 1, j + 1));
        for (k, o) in out.iter_mut().enumerate() {
            *o = (a[k] * (1. - v) + b[k] * v) * (1. - u) + (c[k] * (1. - v) + d[k] * v) * u;
        }
    }

    /// The clouds' density times the gas's mean density, and the weights of the three temperatures.
    pub fn clouds(&self, density: f32, filling: f32, greatest: f32) -> (f32, [f32; 3]) {
        let clouds = (density / filling).min(greatest.max(density));
        let share = self.sparse_density / (self.sparse_density + clouds);
        (density * clouds, [(1. - share) * (1. - 2. * share), 4. * share * (1. - share), share * (2. * share - 1.)])
    }
}

// ---------------------------------------------------------------------------------------------
// Discrete emitters.

/// A spherical emitter: per line, volume emissivity 4πj (erg s⁻¹ cm⁻³) at radial nodes, the same all
/// round or, `lit` from one direction, falling as ((1 + cos θ)/2)² from there.
struct Sphere {
    lit: Option<Vec3>,
    centre: Vec3,
    radius: f64,
    inner: f64,
    nodes: Vec<f64>,
    emissivity: Vec<[f64; LINES]>,
}

fn gauss_nodes(a: f64, b: f64, n: usize) -> Vec<f64> {
    // Midpoints are enough for these smooth, tabulated profiles.
    (0..n).map(|k| a + (b - a) * (k as f64 + 0.5) / n as f64).collect()
}

impl Sphere {
    /// Emissivity (per line) at radius r by linear interpolation between nodes; zero outside.
    fn at(&self, r: f64) -> [f64; LINES] {
        if r < self.inner || r > self.radius || self.nodes.is_empty() {
            return [0.; LINES];
        }
        let i = self.nodes.partition_point(|&x| x <= r);
        if i == 0 {
            return self.emissivity[0];
        }
        if i >= self.nodes.len() {
            return self.emissivity[self.nodes.len() - 1];
        }
        let t = (r - self.nodes[i - 1]) / (self.nodes[i] - self.nodes[i - 1]);
        std::array::from_fn(|k| self.emissivity[i - 1][k] * (1. - t) + self.emissivity[i][k] * t)
    }

    /// Luminosity per line (erg s⁻¹).
    fn luminosity(&self) -> [f64; LINES] {
        let dr = (self.radius - self.inner) / self.nodes.len() as f64 * PC_CM;
        // The mean of ((1 + cos θ)/2)² over the sphere.
        let covered = if self.lit.is_some() { 1. / 3. } else { 1. };
        let mut out = [0.; LINES];
        for (r, e) in self.nodes.iter().zip(&self.emissivity) {
            let shell = covered * 4. * std::f64::consts::PI * (r * PC_CM).powi(2) * dr;
            for (o, x) in out.iter_mut().zip(e) {
                *o += x * shell;
            }
        }
        out
    }

    /// ∫ 4πj dl (erg s⁻¹ cm⁻²) along a chord at impact parameter b (pc) from s0 to s1 (pc from the
    /// closest approach), lit all round.
    fn chord(&self, b: f64, s0: f64, s1: f64) -> [f64; LINES] {
        self.integrate(b, s0, s1, |_| 1.)
    }

    /// The same along direction `u`, whose closest approach is at `foot` (pc from the centre), lit as
    /// the sphere is.
    fn sight(&self, foot: Vec3, u: Vec3, s0: f64, s1: f64) -> [f64; LINES] {
        let dot = |a: Vec3, b: Vec3| (0..3).map(|k| a[k] * b[k]).sum::<f64>();
        let b = dot(foot, foot).sqrt();
        match self.lit {
            None => self.chord(b, s0, s1),
            Some(star) => {
                let (across, along) = (dot(foot, star), dot(u, star));
                self.integrate(b, s0, s1, |s| (0.5 + 0.5 * (across + s * along) / b.hypot(s).max(1e-12)).powi(2))
            }
        }
    }

    fn integrate(&self, b: f64, s0: f64, s1: f64, lit: impl Fn(f64) -> f64) -> [f64; LINES] {
        let mut out = [0.; LINES];
        if s1 <= s0 {
            return out;
        }
        let steps = 48;
        let ds = (s1 - s0) / steps as f64;
        for k in 0..steps {
            let s = s0 + (k as f64 + 0.5) * ds;
            let e = self.at(b.hypot(s));
            let weight = lit(s) * ds * PC_CM;
            for (o, x) in out.iter_mut().zip(e) {
                *o += x * weight;
            }
        }
        out
    }

    /// Per line, ∫ 4πj dl through the whole sphere at each tabulated impact parameter.
    fn profile(&self) -> Vec<[f64; LINES]> {
        (0..IMPACTS)
            .map(|k| {
                let b = self.radius * (k as f64 + 0.5) / IMPACTS as f64;
                let half = (self.radius * self.radius - b * b).max(0.).sqrt();
                let c = self.chord(b, 0., half);
                c.map(|x| 2. * x)
            })
            .collect()
    }
}

/// Gas of the medium's shell profile lit by ionising stars.
struct LitShell {
    centre: Vec3,
    inner: f64,
    outer: f64,
    /// Peak hydrogen density (cm⁻³).
    peak: f64,
    /// Ionising photons cm⁻² s⁻¹ on the face the light enters, and their stars' T_eff (K).
    flux: f64,
    temperature_k: f64,
    /// Share of the light it absorbs.
    absorbed: f64,
    /// The direction the light comes from, if it enters from outside instead of from the centre.
    lit: Option<Vec3>,
}

impl LitShell {
    /// Its emission, binned by recombination share into the Cloudy model it matches, with its
    /// luminosity per line and Hα-weighted temperature (K).
    fn sphere(&self) -> Option<(Sphere, [f64; LINES], f64)> {
        let (a, big_r, peak) = (self.inner, self.outer, self.peak);
        if big_r <= a || peak <= 0. || self.flux <= 0. {
            return None;
        }
        let norm = ((big_r * big_r - a * a) / 2.).powi(4);
        let density = |x: f64| peak * ((x * x - a * a) * (big_r * big_r - x * x)).powi(2) / norm;
        let nodes = gauss_nodes(a, big_r, NODES);
        let weights: Vec<f64> = nodes.iter().map(|&x| density(x).powi(2) * x * x).collect();
        let volume: f64 = nodes.iter().map(|&x| x * x).sum();
        let total: f64 = weights.iter().sum();
        let rms = (total / volume).sqrt();
        let log_u = (self.flux / (rms * LIGHT_CM_S)).log10();
        let galactic_radius = self.centre[0].hypot(self.centre[1]);
        let bins = GRIDS.hii(self.temperature_k, log_u, oxygen(galactic_radius));
        let edges: Vec<f64> = bins.iter().scan(0., |c, b| { *c += b[IONS + 1]; Some(*c) }).collect();
        let abundance = abundances(galactic_radius);
        let mut cumulative = 0.;
        let mut temperature = (0., 0.);
        // Neighbouring nodes mostly share a bin, and so its state.
        let mut held: Option<(usize, Ionisation, f64, [f64; LINES])> = None;
        let emissivity = nodes
            .iter()
            .zip(&weights)
            .map(|(&x, &w)| {
                let within = (cumulative + 0.5 * w) / total;
                cumulative += w;
                let q = self.absorbed * if self.lit.is_some() { 1. - within } else { within };
                let k = edges.partition_point(|&e| e < q).min(bins.len() - 1);
                let (_, state, h_alpha_per_square, thin) = held.filter(|h| h.0 == k).unwrap_or_else(|| {
                    let state = Ionisation { fractions: std::array::from_fn(|f| bins[k][f]), temperature: bins[k][IONS] };
                    (k, state, h_alpha_emissivity(state.temperature), thin_ratios(&state, abundance))
                });
                held = Some((k, state, h_alpha_per_square, thin));
                let n = density(x);
                let protons = n * state.fractions[Ion::HII as usize];
                let electrons = n * (state.fractions[Ion::HII as usize] + HELIUM * state.fractions[Ion::HeII as usize]);
                let h_alpha = protons * electrons * h_alpha_per_square;
                temperature.0 += h_alpha * x * x * state.temperature;
                temperature.1 += h_alpha * x * x;
                quenched(thin, electrons).map(|r| r * h_alpha)
            })
            .collect();
        let sphere = Sphere { lit: self.lit, centre: self.centre, radius: big_r, inner: a, nodes, emissivity };
        let luminosity = sphere.luminosity();
        Some((sphere, luminosity, temperature.0 / temperature.1.max(f64::MIN_POSITIVE)))
    }
}

/// An H II region's shell.
fn hii_sphere(r: &HiiRegion) -> Option<(Sphere, [f64; LINES], f64)> {
    let inner_cm = r.shell_inner_radius_pc.max(1e-3 * r.radius_pc) * PC_CM;
    LitShell {
        centre: r.centre_pc,
        inner: r.shell_inner_radius_pc,
        outer: r.radius_pc,
        peak: r.shell_density,
        flux: r.ionising_photons_per_s / (4. * std::f64::consts::PI * inner_cm * inner_cm),
        temperature_k: r.ionising_temperature_k,
        absorbed: 1. - r.leak_fraction,
        lit: None,
    }
    .sphere()
}

/// The ionised rim of a pillar, globule or cloud.
fn rim_sphere(r: &IonisedRim) -> Option<(Sphere, [f64; LINES], f64)> {
    LitShell {
        centre: r.centre_pc,
        inner: r.radius_pc,
        outer: r.outer_radius_pc,
        peak: r.density,
        flux: r.ionising_flux,
        temperature_k: r.ionising_temperature_k,
        absorbed: 1.,
        lit: Some(r.toward_stars),
    }
    .sphere()
}

/// The halo of warm ionised gas an H II region's leaked light ionises: a (1 − r²/R²)² ball.
fn halo_sphere(m: &Medium, r: &HiiRegion, hardness: f64) -> Option<Sphere> {
    if r.halo_mass_solar <= 0. || r.halo_radius_pc <= 0. {
        return None;
    }
    let big_r = r.halo_radius_pc;
    let atoms = r.halo_mass_solar * SOLAR_HYDROGEN;
    let central = gx_galaxy::medium::ball_central_density(atoms, big_r * PC_CM);
    let mean = atoms / (4. / 3. * std::f64::consts::PI * (big_r * PC_CM).powi(3));
    let (_, filling) = m.warm_ionised_conditions(r.centre_pc, mean);
    let c = r.centre_pc;
    let z_rel = c[2] - m.midplane_pc(c[0], c[1]);
    let nodes = gauss_nodes(0., big_r, NODES);
    let emissivity = nodes
        .iter()
        .map(|&x| {
            let n = central * (1. - (x / big_r).powi(2)).powi(2);
            let (h_alpha, ratio, _) = diffuse_emission(n, filling, z_rel, c[0].hypot(c[1]), hardness);
            ratio.map(|k| k * h_alpha)
        })
        .collect();
    Some(Sphere { lit: None, centre: c, radius: big_r, inner: 0., nodes, emissivity })
}

/// The cooling shell of a radiative supernova remnant.
fn remnant_sphere(r: &Remnant) -> Option<Sphere> {
    if r.stage != RemnantStage::Radiative || r.shock_velocity_km_s <= 0. || r.radius_pc <= 0. {
        return None;
    }
    let per_gram = GRIDS.shock(r.shock_velocity_km_s);
    let swept = GAS_PER_HYDROGEN * HYDROGEN_G * r.ambient_density_cm3 * r.shock_velocity_km_s * 1e5 * 4. * std::f64::consts::PI * (r.radius_pc * PC_CM).powi(2);
    let inner = r.radius_pc * (1. - REMNANT_SHELL);
    let volume = 4. / 3. * std::f64::consts::PI * (r.radius_pc.powi(3) - inner.powi(3)) * PC_CM.powi(3);
    let nodes = gauss_nodes(inner, r.radius_pc, 8);
    let emissivity = vec![per_gram.map(|e| e * swept / volume); nodes.len()];
    Some(Sphere { lit: None, centre: r.centre_pc, radius: r.radius_pc, inner, nodes, emissivity })
}

/// A sphere seen from `o`: its line radiance (W m⁻² sr⁻¹ per line, before extinction) at positions
/// along a profile, and each texel it covers with its distance (pc) and position on the profile. Its
/// total flux is kept.
fn glow(sphere: &Sphere, o: Vec3, n: usize) -> Option<(Vec<[f32; LINES]>, Vec<(usize, f64, f64)>)> {
    let delta: Vec3 = std::array::from_fn(|k| sphere.centre[k] - o[k]);
    let d = delta.iter().map(|x| x * x).sum::<f64>().sqrt();
    if d < 1e-6 {
        return None;
    }
    let toward = delta.map(|x| x / d);
    // erg s⁻¹ cm⁻² over 4π sr to W m⁻² sr⁻¹.
    let unit = 1e-3 / (4. * std::f64::consts::PI);
    let flux: [f64; LINES] = sphere.luminosity().map(|l| unit * l / (d * PC_CM).powi(2));
    let texel = std::f64::consts::FRAC_PI_2 / n as f64;
    let inside = d <= sphere.radius;
    let angle = if inside { std::f64::consts::PI } else { (sphere.radius / d).asin() };
    if angle < 0.75 * texel {
        let i = index(toward, n);
        return Some((vec![flux.map(|f| (f / solid_angle(i, n)) as f32)], vec![(i, d, 0.)]));
    }
    let shared = (!inside && sphere.lit.is_none()).then(|| sphere.profile());
    let mut own: Vec<[f64; LINES]> = Vec::new();
    let mut over = Vec::new();
    for i in crate::galaxies::texels_near(toward, angle + texel, n) {
        let u = direction(i, n);
        let along = (0..3).map(|k| u[k] * delta[k]).sum::<f64>();
        let b = (d * d - along * along).max(0.).sqrt();
        if b >= sphere.radius || (!inside && along <= 0.) {
            continue;
        }
        let half = (sphere.radius * sphere.radius - b * b).max(0.).sqrt();
        let at = if shared.is_some() {
            (b / sphere.radius * IMPACTS as f64 - 0.5).clamp(0., (IMPACTS - 1) as f64)
        } else {
            // From the near side, or the observer (at −along from the closest approach), to the far side.
            own.push(sphere.sight(std::array::from_fn(|k| along * u[k] - delta[k]), u, (-along).max(-half), half));
            (own.len() - 1) as f64
        };
        // The middle of the stretch of line inside it.
        over.push((i, 0.5 * ((along - half).max(0.) + along + half), at));
    }
    let mut profile = shared.unwrap_or(own);
    if profile.is_empty() {
        return None;
    }
    let mut scale = unit;
    // Keep the flux: the profile is sampled at texel centres.
    if !inside {
        let h_alpha = Line::HAlpha.index();
        let seen: f64 = over
            .iter()
            .map(|&(i, _, at)| {
                let k = at as usize;
                let (a, b) = (profile[k][h_alpha], profile[(k + 1).min(profile.len() - 1)][h_alpha]);
                (a + (at - k as f64) * (b - a)) * solid_angle(i, n)
            })
            .sum();
        if seen > 0. && flux[h_alpha] > 0. {
            scale = flux[h_alpha] / seen;
        }
    }
    profile.iter_mut().flatten().for_each(|x| *x *= scale);
    Some((profile.into_iter().map(|p| p.map(|x| x as f32)).collect(), over))
}

/// Add every H II region, halo, ionised rim and radiative remnant to the glows; the nearest distance
/// (pc) to any of them.
pub(crate) fn add(m: &Medium, o: Vec3, n: usize, glows: &mut Glows) -> f64 {
    add_in_range(m, o, n, crate::DistanceRange { near_pc: 0.0, far_pc: f64::INFINITY }, glows)
}

/// Like [`add`], but skips H II regions, halos, remnants and pillar rims outside `range`.
pub(crate) fn add_in_range(m: &Medium, o: Vec3, n: usize, range: crate::DistanceRange, glows: &mut Glows) -> f64 {
    let overlaps = |c: Vec3, r: f64| -> bool {
        let d = ((c[0] - o[0]).powi(2) + (c[1] - o[1]).powi(2) + (c[2] - o[2]).powi(2)).sqrt();
        d + r >= range.near_pc && d - r <= range.far_pc
    };
    let hardness = leaked_temperature(m);
    let regions: Vec<HiiRegion> = m
        .hii_regions()
        .filter(|r| overlaps(r.centre_pc, r.halo_radius_pc.max(r.radius_pc)))
        .collect();
    let remnants: Vec<Remnant> = m
        .remnants()
        .filter(|r| overlaps(r.centre_pc, r.radius_pc))
        .collect();
    let rims: Vec<IonisedRim> = if range.near_pc == 0.0 && range.far_pc.is_infinite() {
        m.ionised_rims().collect()
    } else {
        m.ionised_rims_in_range(o, range.near_pc, range.far_pc)
    };
    let tasks = 2 * regions.len() + remnants.len() + rims.len();
    let found = crate::galaxies::queue(tasks, |t| {
        let sphere = if t < regions.len() {
            hii_sphere(&regions[t]).map(|s| s.0)
        } else if t < 2 * regions.len() {
            halo_sphere(m, &regions[t - regions.len()], hardness)
        } else if t < 2 * regions.len() + remnants.len() {
            remnant_sphere(&remnants[t - 2 * regions.len()])
        } else {
            rim_sphere(&rims[t - 2 * regions.len() - remnants.len()]).map(|s| s.0)
        }?;
        let distance = (0..3).map(|k| (sphere.centre[k] - o[k]).powi(2)).sum::<f64>().sqrt();
        glow(&sphere, o, n).map(|g| ((distance - sphere.radius).max(0.), g))
    });
    let mut nearest = f64::INFINITY;
    for (near, (profile, over)) in found.into_iter().flatten() {
        nearest = nearest.min(near);
        glows.add(GlowSource::Lines(profile), over);
    }
    nearest
}

// ---------------------------------------------------------------------------------------------
// Summaries for the scorecard.

/// The lines of one **H II region**, integrated over its shell.
#[derive(Clone, Copy, Debug)]
pub struct HiiLines {
    pub id: HiiRegionId,
    pub ionising_photons_per_s: f64,
    pub radiation_bounded: bool,
    /// Hα luminosity (erg s⁻¹) of the shell, and of the halo its leaked light ionises.
    pub h_alpha_erg_s: f64,
    pub halo_h_alpha_erg_s: f64,
    /// Line ratios to Hα (energy units) of the whole shell.
    pub n_ii_6583: f64,
    pub s_ii_6716: f64,
    pub s_ii_6731: f64,
    pub o_iii_5007: f64,
    /// Hα-weighted electron temperature (K).
    pub temperature_k: f64,
    /// [S II] λλ6716,6731 / Hα along the chord at 0.95 of the radius over the same through the
    /// centre: above 1 where a low-ionisation rim surrounds the region.
    pub rim_contrast: f64,
}

/// Every line's luminosity (erg s⁻¹) of each H II region's shell and the halo its leaked light
/// ionises, by its young group's id: the light the bake renders.
pub(crate) fn region_luminosities(m: &Medium) -> Vec<([i64; 3], [f64; LINES])> {
    let hardness = leaked_temperature(m);
    let regions: Vec<HiiRegion> = m.hii_regions().collect();
    crate::galaxies::queue(regions.len(), |k| {
        let r = &regions[k];
        let mut l = hii_sphere(r)?.1;
        if let Some(halo) = halo_sphere(m, r, hardness) {
            for (a, b) in l.iter_mut().zip(halo.luminosity()) {
                *a += b;
            }
        }
        Some((r.id.group_id(), l))
    })
    .into_iter()
    .flatten()
    .collect()
}

/// Every H II region's lines.
pub fn hii_lines(m: &Medium) -> Vec<HiiLines> {
    let hardness = leaked_temperature(m);
    let regions: Vec<HiiRegion> = m.hii_regions().collect();
    crate::galaxies::queue(regions.len(), |k| {
        let r = &regions[k];
        let (sphere, l, temperature) = hii_sphere(r)?;
        let halo = halo_sphere(m, r, hardness).map_or(0., |h| h.luminosity()[Line::HAlpha.index()]);
        let ha = l[Line::HAlpha.index()];
        let ratio = |line: Line| l[line.index()] / ha;
        let s_over_h = |b: f64| {
            let half = (sphere.radius * sphere.radius - b * b).max(0.).sqrt();
            let c = sphere.chord(b, 0., half);
            (c[Line::SII6716.index()] + c[Line::SII6731.index()]) / c[Line::HAlpha.index()].max(f64::MIN_POSITIVE)
        };
        let rim_contrast = s_over_h(0.95 * sphere.radius) / s_over_h(0.);
        Some(HiiLines {
            id: r.id,
            ionising_photons_per_s: r.ionising_photons_per_s,
            radiation_bounded: r.ionised_rim,
            h_alpha_erg_s: ha,
            halo_h_alpha_erg_s: halo,
            n_ii_6583: ratio(Line::NII6583),
            s_ii_6716: ratio(Line::SII6716),
            s_ii_6731: ratio(Line::SII6731),
            o_iii_5007: ratio(Line::OIII5007),
            temperature_k: temperature,
            rim_contrast,
        })
    })
    .into_iter()
    .flatten()
    .collect()
}

/// The lines of one **ionised rim**.
#[derive(Clone, Copy, Debug)]
pub struct RimLines {
    pub rim: IonisedRim,
    /// Hα luminosity (erg s⁻¹).
    pub h_alpha_erg_s: f64,
    /// Hα surface brightness (erg s⁻¹ cm⁻² sr⁻¹) of its lit face, seen from its stars, and at the
    /// brightest place of its limb, seen from the side.
    pub face_brightness: f64,
    pub limb_brightness: f64,
    /// Line ratios to Hα (energy units) of the whole rim.
    pub s_ii: f64,
    pub o_iii_5007: f64,
}

/// Every **ionised rim**'s lines, in the medium's order.
pub fn rim_lines(m: &Medium) -> Vec<RimLines> {
    let rims: Vec<IonisedRim> = m.ionised_rims().collect();
    crate::galaxies::queue(rims.len(), |k| {
        let (sphere, l, _) = rim_sphere(&rims[k])?;
        let star = rims[k].toward_stars;
        let ha = l[Line::HAlpha.index()];
        let four_pi = 4. * std::f64::consts::PI;
        let brightness = |foot: Vec3, u: Vec3, s0: f64, s1: f64| sphere.sight(foot, u, s0, s1)[Line::HAlpha.index()] / four_pi;
        let face = brightness([0.; 3], star, sphere.inner, sphere.radius);
        // Any direction square to the stars'.
        let helper: Vec3 = if star[2].abs() < 0.7 { [0., 0., 1.] } else { [1., 0., 0.] };
        let side: Vec3 = [star[1] * helper[2] - star[2] * helper[1], star[2] * helper[0] - star[0] * helper[2], star[0] * helper[1] - star[1] * helper[0]];
        let length = side.iter().map(|x| x * x).sum::<f64>().sqrt();
        let side = side.map(|x| x / length);
        let limb = (0..16)
            .map(|k| {
                let b = sphere.inner + (sphere.radius - sphere.inner) * (k as f64 + 0.5) / 16.;
                let half = (sphere.radius * sphere.radius - b * b).max(0.).sqrt();
                brightness(star.map(|x| x * b), side, -half, half)
            })
            .fold(0., f64::max);
        Some(RimLines {
            rim: rims[k],
            h_alpha_erg_s: ha,
            face_brightness: face,
            limb_brightness: limb,
            s_ii: (l[Line::SII6716.index()] + l[Line::SII6731.index()]) / ha,
            o_iii_5007: l[Line::OIII5007.index()] / ha,
        })
    })
    .into_iter()
    .flatten()
    .collect()
}

/// The lines of the diffuse warm ionised gas at a point.
#[derive(Clone, Copy, Debug)]
pub struct WarmIonisedLines {
    /// 4πj_Hα (erg s⁻¹ cm⁻³) of the diffuse gas (H II regions' gas left out).
    pub h_alpha_erg_s_cm3: f64,
    pub temperature_k: f64,
    /// Line ratios to Hα (energy units).
    pub n_ii_6583: f64,
    pub s_ii_6716: f64,
    pub s_ii_6731: f64,
    pub o_iii_5007: f64,
    /// S⁺/S and O⁺⁺/O.
    pub s_ii_fraction: f64,
    pub o_iii_fraction: f64,
}

/// The diffuse warm ionised gas's lines at a point.
pub fn warm_ionised_lines(m: &Medium, p: Vec3) -> WarmIonisedLines {
    let density = (m.sample(p, 0.).density[Phase::WarmIonised] - m.hii_density(p)).max(0.);
    let (_, filling) = m.warm_ionised_conditions(p, density);
    let z_rel = p[2] - m.midplane_pc(p[0], p[1]);
    let (h_alpha, r, state) = diffuse_emission(density, filling, z_rel, p[0].hypot(p[1]), leaked_temperature(m));
    WarmIonisedLines {
        h_alpha_erg_s_cm3: h_alpha,
        temperature_k: state.temperature,
        n_ii_6583: r[Line::NII6583.index()],
        s_ii_6716: r[Line::SII6716.index()],
        s_ii_6731: r[Line::SII6731.index()],
        o_iii_5007: r[Line::OIII5007.index()],
        s_ii_fraction: state.fractions[Ion::SII as usize],
        o_iii_fraction: state.fractions[Ion::OIII as usize],
    }
}

/// [S II] λλ6716,6731 / Hα of every radiative supernova remnant's shock, with its id.
pub fn remnant_sii_halpha(m: &Medium) -> Vec<(RemnantId, f64)> {
    m.remnants()
        .filter(|r| r.stage == RemnantStage::Radiative && r.shock_velocity_km_s > 0.)
        .map(|r| {
            let l = GRIDS.shock(r.shock_velocity_km_s);
            (r.id, (l[Line::SII6716.index()] + l[Line::SII6731.index()]) / l[Line::HAlpha.index()])
        })
        .collect()
}

/// Unit checks of the line physics (research/line-emission.md L1, L4–L6).
#[derive(Clone, Copy, Debug)]
pub struct LineChecks {
    /// Emission measure (pc cm⁻⁶) per rayleigh of Hα at 8000 K.
    pub emission_measure_per_rayleigh_8000k: f64,
    /// Case B Hα/Hβ at 10⁴ K (energy).
    pub h_alpha_over_h_beta: f64,
    /// [O III] λ5007/λ4959.
    pub o_iii_doublet: f64,
    /// [S II] λ6716/λ6731 at n_e = 1, 10³ and 10⁴ cm⁻³ (9000 K).
    pub s_ii_doublet: [f64; 3],
}

pub fn line_checks() -> LineChecks {
    let photon_erg = 6.626_070_15e-27 * LIGHT_CM_S / 6562.8e-8;
    let rayleigh_per_em = h_alpha_emissivity(8000.) * PC_CM / photon_erg / 1e6;
    let mut state = Ionisation { temperature: 10_000., ..Default::default() };
    state.fractions[Ion::HII as usize] = 1.;
    state.fractions[Ion::SII as usize] = 0.5;
    state.fractions[Ion::OIII as usize] = 0.5;
    let at = |t: f64, n: f64| ratios(&Ionisation { temperature: t, ..state }, n, abundances(8200.));
    let r = at(10_000., 1.);
    let doublet = |n: f64| {
        let r = at(9000., n);
        r[Line::SII6716.index()] / r[Line::SII6731.index()]
    };
    LineChecks {
        emission_measure_per_rayleigh_8000k: 1. / rayleigh_per_em,
        h_alpha_over_h_beta: 1. / r[Line::HBeta.index()],
        o_iii_doublet: r[Line::OIII5007.index()] / r[Line::OIII4959.index()],
        s_ii_doublet: [doublet(1.), doublet(1e3), doublet(1e4)],
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_emission_table_holds_the_diffuse_gas_s_lines() {
        let m = Medium::shared(42);
        let table = EmissionTable::new(&m, (0..LINES).collect());
        let hardness = leaked_temperature(&m);
        let mut held = vec![0.; EmissionTable::VALUES + 3 * LINES];
        for (x, z) in [(8300., 10.), (8300., 250.), (3700., 60.), (900., 900.), (12000., 1500.), (15500., 90.)] {
            let p = [x, 0., m.midplane_pc(x, 0.) + z];
            let filling = m.warm_ionised_conditions(p, 1.).1;
            table.at(z, x, &mut held);
            for density in [1e-4, 3e-3, 0.02, 0.1, 1.5] {
                let (h_alpha, ratio, _) = diffuse_emission(density, filling, z, x, hardness);
                let (squared, weights) = table.clouds(density as f32, held[0], held[1]);
                for line in crate::lines::ALL_LINES {
                    let l = line.index();
                    let exact = h_alpha * ratio[l] * PC_CM / (4. * std::f64::consts::PI) * 1e-3;
                    let found: f32 = (0..3).map(|i| squared * weights[i] * held[EmissionTable::VALUES + 3 * l + i]).sum();
                    // Collisional lines rise steeply with temperature, where the parabola is loosest.
                    let within = if line == Line::HAlpha { 0.02 } else { 0.08 };
                    assert!((f64::from(found) / exact - 1.).abs() < within, "{line:?} at R {x}, z {z}, {density} cm⁻³: {found} against {exact}");
                }
            }
        }
    }

    /// Energy (erg) of an Hα photon.
    const H_ALPHA_ERG: f64 = 6.626_070_15e-27 * LIGHT_CM_S / 6562.8e-8;

    #[test]
    fn ionised_rims_glow_in_h_alpha_with_the_light_that_falls_on_them() {
        let medium = Medium::shared(42);
        let rims = rim_lines(&medium);
        assert_eq!(rims.len(), medium.ionised_rims().count());
        // Where the light is not so faint that it leaves the gas partly neutral.
        let bright = |r: &&RimLines| r.rim.ionising_flux > 1e-4 * r.rim.density * LIGHT_CM_S;
        for r in rims.iter().filter(bright).step_by(97) {
            // Case B turns 0.45 of the ionising photons into Hα (Osterbrock & Ferland 2006); a rim fading as
            // (1 + cos θ)/2 recombines its facing flux over 4π/3 r², r in the middle of the rim. Helium's
            // electrons add 9%, neutral gas takes some off, and gas colder than the 10⁴ K the rim's density
            // is set at recombines faster, up to twice as fast in the metal-rich centre.
            let middle = 0.5 * (r.rim.radius_pc + r.rim.outer_radius_pc) * PC_CM;
            let photons = r.rim.ionising_flux * 4. / 3. * std::f64::consts::PI * middle * middle;
            let temperature = rim_sphere(&r.rim).unwrap().2;
            let share = r.h_alpha_erg_s / H_ALPHA_ERG / photons * h_alpha_emissivity(1e4) / h_alpha_emissivity(temperature);
            assert!((0.3..0.52).contains(&share), "{share} Hα photons per ionising photon at 10⁴ K, from {temperature} K, on {:?}", r.rim);
            assert!(r.limb_brightness > r.face_brightness, "limb brightening on {:?}", r.rim);
        }
    }

    #[test]
    fn the_diffuse_gas_across_an_h_ii_region_leaves_the_region_out() {
        let m = Medium::shared(42);
        let region = m.hii_regions().max_by(|a, b| a.shell_density.total_cmp(&b.shell_density)).unwrap();
        let end = |side: f64| -> Vec3 { [region.centre_pc[0] + side * region.radius_pc, region.centre_pc[1], region.centre_pc[2]] };
        let (a, b) = (end(-1.), end(1.));
        let column = m.column(a, b);
        let whole = column.phase[Phase::WarmIonised] / (2. * region.radius_pc * PC_CM);
        let diffuse = diffuse_density(&m, &column, a, b);
        assert!(whole > 10. && diffuse < 1., "{diffuse} cm⁻³ of the {whole} across {region:?} left to the diffuse layer");
    }

    #[test]
    fn a_rim_s_image_faces_its_stars_and_keeps_its_flux() {
        let medium = Medium::shared(42);
        let rim = medium.ionised_rims().max_by(|a, b| a.radius_pc.total_cmp(&b.radius_pc)).unwrap();
        let (sphere, luminosity, _) = rim_sphere(&rim).unwrap();
        // From the side, near enough to resolve it.
        let star = rim.toward_stars;
        let helper: Vec3 = if star[2].abs() < 0.7 { [0., 0., 1.] } else { [1., 0., 0.] };
        let side: Vec3 = [star[1] * helper[2] - star[2] * helper[1], star[2] * helper[0] - star[0] * helper[2], star[0] * helper[1] - star[1] * helper[0]];
        let length = side.iter().map(|x| x * x).sum::<f64>().sqrt();
        let d = 5. * rim.radius_pc;
        let from: Vec3 = std::array::from_fn(|k| rim.centre_pc[k] + d * side[k] / length);
        let n = 128;
        let (mut near, mut far, mut flux) = (0., 0., 0.);
        let (profile, over) = glow(&sphere, from, n).unwrap();
        for (i, _, at) in over {
            let light = f64::from(profile[at as usize][Line::HAlpha.index()]) * solid_angle(i, n);
            let u = direction(i, n);
            if (0..3).map(|k| u[k] * star[k]).sum::<f64>() > 0. { near += light } else { far += light }
            flux += light;
        }
        assert!(near > 5. * far, "{near} on the stars' side against {far} behind");
        let expected = 1e-3 * luminosity[Line::HAlpha.index()] / (4. * std::f64::consts::PI * (d * PC_CM).powi(2));
        assert!((flux / expected - 1.).abs() < 1e-6, "{flux} of {expected}");
    }
}
