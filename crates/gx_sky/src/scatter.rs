//! **Scattered starlight** (visual-only, ADR 0005 and 0007): starlight scattered by interstellar
//! dust across the whole sky, and the reflection nebulae around young groups, from the [`Starlight`] grid's own light.
//!
//! - **Grains.** Albedo ω and asymmetry g per band at its effective wavelength, from Draine 2003
//!   (ApJ 598, 1017) for Weingartner & Draine 2001's R_V = 3.1 grains ([`crate::outside`]).
//! - **Single scattering.** Along a ray, dust of extinction depth dτ scatters toward the observer
//!   ω dτ ∫ I(Ω′) Φ(Ω′·ŝ) dΩ′, ŝ the direction of travel. The grid gives the mean intensity
//!   J = cu/4π, the dipole a = F/(cu) and the vertical quadrupole Q = ⟨P₂(Ω_z)⟩ of the light,
//!   I(Ω′) ≈ J [1 + 3a·Ω′ + 5Q P₂(Ω′_z)] (the field taken as symmetric about the vertical in
//!   its second moment), and Henyey & Greenstein 1941's phase function, whose Legendre terms are
//!   gˡ, gives S = J [1 + 3g a·ŝ + 5g² Q P₂(ŝ_z)]. Forward scattering of light streaming out of
//!   the inner Galaxy brightens the sky toward it, and light crowding toward the plane scatters
//!   less toward the poles, where it must turn by ~90°. A segment of depth Δτ behind depth τ adds
//!   ω S (1 − e^{−Δτ}) e^{−τ}.
//! - **Band conversion.** The grid has five broad bands; a requested band takes the two whose
//!   central wavelengths bracket its own, interpolated in log wavelength, each converted by the
//!   ratio of the band's light to the grid band's in the model's own starlight at the Sun (its
//!   luminosity functions weighted by the local stellar densities). Line light from H II regions
//!   is in the grid's bands, so it is scattered with the stars' light. A line band ([`crate::LineBand`])
//!   scatters the grid's own Hα channel times the ratio of its lines to Hα summed over the
//!   galaxy's H II regions and their halos.
//! - **Multiple scattering.** The grid carries direct starlight, attenuated by the full
//!   extinction. Scattered light scatters again: light interacts with probability
//!   p = 1 − E₂(τ⊥/2), the chance of meeting dust before escaping from the mid-plane of the disc
//!   (τ⊥ its full depth at the solar circle), and is scattered with probability ω, so every order
//!   together raises the field, and its scattered light, by 1/(1 − ωp). For the B band that is
//!   ~1.3, as Bianchi 2024 (A&A 691, A330) finds the whole local field ~30% above its direct
//!   starlight in the optical.
//! - **Reflection nebulae.** Within the point-heating radius r_c of a young group its own light
//!   beats the grid's cell mean by L/(4πr²) − L/(4πr_c²), as for dust heating, so only that excess
//!   is added and nothing is counted twice. Dust of extinction x per unit length around it
//!   scatters ω L ∫₀^{r_c} (1 − r²/r_c²) x e^{−xr} dr of it, which, the dust being spread evenly
//!   about the group, leaves equally in every direction; it is seen through the observer's column
//!   to the group as a disc of the scattering-weighted mean radius in V.
use crate::lines::{self, ALL_LINES, Line};
use crate::starlight::{BANDS as GRID_BANDS, CENTRES_UM, CHANNELS, H_ALPHA, cell_radius_pc, light_per_draw};
use crate::{LUMINOSITY_FUNCTIONS, SkyBand, Starlight, luminosity_functions_at, model, outside, photometry::sky_slot};
use gx_galaxy::medium::Medium;

type Vec3 = [f64; 3];
const C_CM: f64 = 2.997_924_58e10;
const L_SUN_W: f64 = 3.828e26;
const PC_M: f64 = 3.085_677_581e16;
const MAG_PER_TAU: f64 = 1.085_736;
/// Albedo is tabulated to 5.6 µm; longer bands are not scattered.
const LONGEST_UM: f64 = 5.;

/// Scattering of one requested band.
struct Scatterer {
    /// Index of the band in the request.
    out: usize,
    albedo: f64,
    asymmetry: f64,
    boost: f64,
    /// Extinction relative to A_V.
    relative: f64,
    /// A_V beyond which this band's scattered light is not followed: where it alone is opaque,
    /// as the starlight march stops, plus the margin the extinction grid samples beyond.
    limit_av: f64,
    /// Watts in this band per watt in each grid channel, times its interpolation weight.
    weight: [f64; CHANNELS],
}

pub(crate) struct Scattering {
    bands: Vec<Scatterer>,
}

/// ∫₀^y tⁿ e^{−t} dt, the lower incomplete gamma function of integer order.
fn lower_gamma(n: i32, y: f64) -> f64 {
    if y < 2. {
        // Alternating series, accurate where the closed form cancels.
        let (mut sum, mut term, mut k) = (0., y.powi(n + 1), 0);
        loop {
            let add = term / f64::from(n + 1 + k);
            sum += add;
            k += 1;
            term *= -y / f64::from(k);
            if add.abs() < 1e-16 * sum.abs() || k > 60 {
                return sum;
            }
        }
    }
    let (mut partial, mut term, mut factorial) = (1., 1., 1.);
    for k in 1..=n {
        term *= y / f64::from(k);
        partial += term;
        factorial *= f64::from(k);
    }
    factorial * (1. - (-y).exp() * partial)
}

/// For dust of extinction depth y = x r_c across the point-heating radius: the share of the
/// source's excess light it scatters per unit albedo, ∫₀^{r_c} (1 − r²/r_c²) x e^{−xr} dr, and the
/// scattering-weighted mean radius over r_c.
fn nebula(y: f64) -> (f64, f64) {
    if y <= 0. {
        return (0., 3. / 8.);
    }
    let share = lower_gamma(0, y) - lower_gamma(2, y) / (y * y);
    let moment = lower_gamma(1, y) / y - lower_gamma(3, y) / (y * y * y);
    (share, if share > 0. { moment / share } else { 3. / 8. })
}

impl Scatterer {
    fn new(out: usize, lambda: f64, relative: f64, weight: [f64; CHANNELS], tau_perpendicular: f64) -> Self {
        let albedo = outside::albedo(lambda);
        let interact = 1. - outside::e2(0.5 * tau_perpendicular * relative);
        Scatterer {
            out,
            albedo,
            asymmetry: outside::asymmetry(lambda),
            boost: outside::multiple_scattering_boost(albedo, interact),
            relative,
            limit_av: crate::OPAQUE / relative + 2.,
            weight,
        }
    }
}

impl Scattering {
    /// Scattering for every requested band short of [`LONGEST_UM`], or `None` if there is none.
    pub(crate) fn new(bands: &[SkyBand], seed: u64, medium: &Medium, starlight: &Starlight) -> Option<Self> {
        // The model's own light at the Sun, per requested slot (W at 10 pc, per pc³) and per grid band.
        let densities = model::densities(model::SUN, true);
        let mut grid_light = [0.; GRID_BANDS];
        let mut weighted = Vec::new();
        for (j, w) in luminosity_functions_at(model::SUN) {
            let lf = &LUMINOSITY_FUNCTIONS[j];
            let d = w * densities[lf.component.population()];
            if d > 0. && !lf.magnitudes.is_empty() {
                let l = light_per_draw(lf);
                for b in 0..GRID_BANDS {
                    grid_light[b] += d * l[b] * L_SUN_W;
                }
                weighted.push((j, d));
            }
        }
        let tau_perpendicular = starlight.vertical_tau_v();
        let mut out = Vec::new();
        for (k, &band) in bands.iter().enumerate() {
            let lambda = match band {
                SkyBand::Optical(b) => b.wavelength_um(),
                SkyBand::Infrared(b) => b.wavelength_um(),
                SkyBand::Line(b) => b.wavelength_um(),
                SkyBand::Ultraviolet(b) => b.wavelength_um(),
            };
            if lambda > LONGEST_UM {
                continue;
            }
            let relative = band.extinction_per_av();
            let mut weight = [0.; CHANNELS];
            let Some(slot) = sky_slot(band) else {
                // A line band: the grid's Hα light times the galaxy's ratio of the band's lines to Hα.
                let luminosity = crate::nebulae::galaxy_line_luminosity(seed, medium);
                let in_band = lines::weights(band);
                let h_alpha = luminosity[Line::HAlpha.index()];
                if h_alpha > 0. {
                    weight[H_ALPHA] = ALL_LINES.iter().map(|l| in_band[l.index()] * luminosity[l.index()]).sum::<f64>() / h_alpha;
                }
                out.push(Scatterer::new(k, lambda, relative, weight, tau_perpendicular));
                continue;
            };
            let slot_light: f64 = weighted
                .iter()
                .map(|&(j, d)| d * LUMINOSITY_FUNCTIONS[j].prefix(slot).last().unwrap() * 4. * std::f64::consts::PI * (10. * PC_M).powi(2))
                .sum();
            let centres = &CENTRES_UM[..GRID_BANDS];
            let hi = centres.partition_point(|&c| c <= lambda).clamp(1, GRID_BANDS - 1);
            let t = ((lambda.ln() - centres[hi - 1].ln()) / (centres[hi].ln() - centres[hi - 1].ln())).clamp(0., 1.);
            for (b, share) in [(hi - 1, 1. - t), (hi, t)] {
                if grid_light[b] > 0. {
                    weight[b] = share * slot_light / grid_light[b];
                }
            }
            out.push(Scatterer::new(k, lambda, relative, weight, tau_perpendicular));
        }
        (!out.is_empty()).then_some(Self { bands: out })
    }

    pub(crate) fn len(&self) -> usize {
        self.bands.len()
    }

    /// Request index of each scattered band, in the order of [`Scattering::segment`]'s output.
    pub(crate) fn outputs(&self) -> impl Iterator<Item = usize> + '_ {
        self.bands.iter().map(|b| b.out)
    }

    /// Light a ray segment's dust scatters toward the observer, dimmed by the dust before it
    /// (W m⁻² sr⁻¹ per scattered band): the segment has V extinction `av` (mag) and lies behind
    /// `av_before`; `d` is the direction from the observer.
    pub(crate) fn segment(&self, starlight: &Starlight, mid: Vec3, d: Vec3, av: f64, av_before: f64, out: &mut [f64]) {
        if av <= 0. {
            return;
        }
        let (u, m) = starlight.raw_field(mid);
        let p2 = 0.5 * (3. * d[2] * d[2] - 1.);
        for (b, o) in self.bands.iter().zip(out.iter_mut()) {
            if av_before > b.limit_av {
                continue;
            }
            let (mut j, mut toward, mut planar) = (0., 0., 0.);
            for q in 0..CHANNELS {
                j += b.weight[q] * u[q];
                toward += b.weight[q] * (m[q][0] * d[0] + m[q][1] * d[1] + m[q][2] * d[2]);
                planar += b.weight[q] * m[q][3];
            }
            // Light travels along −d: the dipole term is 3g a·(−d), and P₂ is even.
            let g = b.asymmetry;
            let phase = j - 3. * g * toward + 5. * g * g * planar * p2;
            let source = phase.max(0.) * C_CM / (4. * std::f64::consts::PI) * 1e-3;
            let (tau, before) = (av * b.relative / MAG_PER_TAU, av_before * b.relative / MAG_PER_TAU);
            *o += b.albedo * b.boost * source * -(-tau).exp_m1() * (-before).exp();
        }
    }

    /// Every young group's reflection nebula as seen from `observer`: its direction, angular
    /// radius (rad) and flux (W m⁻²) per scattered band after the observer's extinction, whose V
    /// column `av_to` gives for a direction, distance and the band's cap on it.
    pub(crate) fn nebulae(&self, starlight: &Starlight, observer: Vec3, av_to: impl Fn(Vec3, f64, f64) -> f64, mut emit: impl FnMut(Vec3, f64, &[(usize, f64)])) {
        let r_c = cell_radius_pc();
        let mut flux = Vec::with_capacity(self.bands.len());
        for s in starlight.young_sources() {
            let delta: Vec3 = std::array::from_fn(|k| s.centre_pc[k] - observer[k]);
            let distance = (delta[0] * delta[0] + delta[1] * delta[1] + delta[2] * delta[2]).sqrt();
            if distance < r_c || s.av_per_pc <= 0. {
                // Inside a nebula the ray march's grid level is all there is.
                continue;
            }
            let direction = delta.map(|v| v / distance);
            flux.clear();
            // One disc for every band, the size the nebula has in V.
            let radius = nebula(s.av_per_pc / MAG_PER_TAU * r_c).1 * r_c;
            for b in &self.bands {
                let luminosity = ((0..GRID_BANDS).map(|q| b.weight[q] * s.luminosity_lsun[q]).sum::<f64>() + b.weight[H_ALPHA] * s.h_alpha_lsun) * L_SUN_W;
                let av = av_to(direction, distance, b.limit_av);
                if av >= b.limit_av {
                    continue;
                }
                let share = nebula(s.av_per_pc * b.relative / MAG_PER_TAU * r_c).0;
                let seen = b.albedo * luminosity * share / (4. * std::f64::consts::PI * (distance * PC_M).powi(2)) * 10f64.powf(-0.4 * av * b.relative);
                flux.push((b.out, seen));
            }
            emit(direction, (radius / distance).atan(), &flux);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_optically_thin_nebula_scatters_two_thirds_of_its_depth_at_three_eighths_of_its_radius() {
        // ∫₀^R (1 − r²/R²) dr = 2R/3; ∫₀^R r (1 − r²/R²) dr / (2R/3) = 3R/8.
        let (share, mean) = nebula(1e-4);
        assert!((share / 1e-4 - 2. / 3.).abs() < 1e-3 && (mean - 0.375).abs() < 1e-3, "{share} {mean}");
        // A thick one scatters all the excess light, close to the group.
        let (share, mean) = nebula(200.);
        assert!((share - 1.).abs() < 1e-3 && mean < 0.01, "{share} {mean}");
        // Series and closed form meet at y = 2.
        assert!((lower_gamma(3, 2. - 1e-9) - lower_gamma(3, 2.)).abs() < 1e-8);
        assert!((lower_gamma(2, 3.) - (2. - (-3f64).exp() * 17.)).abs() < 1e-12);
    }
}
