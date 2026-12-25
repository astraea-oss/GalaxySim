//! **Scattered starlight** (visual-only, ADR 0005 and 0007): starlight scattered by interstellar
//! dust across the whole sky, and the reflection nebulae around young groups, from the [`Starlight`] grid's own light.
//!
//! - **Grains.** Albedo ω and asymmetry g per band at its effective wavelength, from Draine 2003
//!   (ApJ 598, 1017) for Weingartner & Draine 2001's R_V = 3.1 grains ([`crate::outside`]).
//! - **Single scattering.** Along a ray, dust of extinction depth dτ scatters toward the observer
//!   ω dτ ∫ I(Ω′) Φ(Ω′·ŝ) dΩ′, ŝ the direction of travel. The grid gives the mean intensity
//!   J = cu/4π, the dipole a = F/(cu) and the vertical moments Q_l = ⟨P_l(Ω_z)⟩ of the light for
//!   l = 2, 3 and 4, I(Ω′) ≈ J [1 + 3a·Ω′ + Σ (2l+1) Q_l P_l(Ω′_z)] (the field taken as symmetric
//!   about the vertical beyond its dipole), and Henyey & Greenstein 1941's phase function, whose
//!   Legendre terms are gˡ, gives S = J [1 + 3g a·ŝ + Σ (2l+1) gˡ Q_l P_l(ŝ_z)]. The full phase
//!   function summed over every source gives the dust above Sol 1–7% less light than this turns
//!   toward it at |b| = 15–60° and 11–15% less at 75–90°, in B and Hα (stopping at l = 2, 11–20% less at
//!   35–45° and 45–90% more at the poles). At 0.15 µm, where g = 0.67, the series is 15–40% high
//!   above 35°. Forward scattering of light streaming out of
//!   the inner Galaxy brightens the sky toward it, and light crowding toward the plane scatters
//!   less toward the poles, where it must turn by ~90°. A segment of depth Δτ behind depth τ adds
//!   ω S (1 − e^{−Δτ}) e^{−τ}.
//! - **Band conversion.** The grid has five broad bands; a requested band takes the two whose
//!   central wavelengths bracket its own, interpolated in log wavelength, each converted by the
//!   ratio of the band's light to the grid band's in the model's own starlight at the Sun (its
//!   luminosity functions weighted by the local stellar densities). Line light from H II regions
//!   is in the grid's bands, so it is scattered with the stars' light. A line band ([`crate::LineBand`])
//!   scatters the grid's own Hα channel times the ratio of its lines to Hα summed over all of the
//!   galaxy's H II regions, their halos and the diffuse ionised layer.
//! - **Multiple scattering.** Scattered light scatters again. The grid carries direct starlight and,
//!   for heating, direct plus scattered light of every order; each point's scattered light is raised
//!   by their ratio there, the scattered light taken to come from the same directions as the direct.
//! - **Reflection nebulae.** Within the point-heating radius r_c of a young group its own light
//!   beats the grid's cell mean by L/(4πr²) − L/(4πr_c²), as for dust heating, so only that excess
//!   is added and nothing is counted twice. Dust of extinction x per unit length around it
//!   scatters ω L ∫₀^{r_c} (1 − r²/r_c²) x e^{−xr} dr of it, which, the dust being spread evenly
//!   about the group, leaves equally in every direction; it is seen through the observer's column
//!   to the group as a disc of the scattering-weighted mean radius in V.
use crate::lines::{self, ALL_LINES, Line};
use crate::starlight::{BANDS as GRID_BANDS, CENTRES_UM, CHANNELS, H_ALPHA, MOMENTS, cell_radius_pc, light_per_draw, vertical_legendre};
use crate::{LUMINOSITY_FUNCTIONS, SkyBand, Starlight, luminosity_functions_at, model, outside, photometry::sky_slot};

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

/// Energy density `u` with directional moments `m`, weighted by the Henyey–Greenstein phase function
/// of asymmetry `g` for scattering toward the observer along −`d` (4π Φ, 1 for isotropic light);
/// `legendre` holds P₂, P₃ and P₄ of the travel direction's height, −d_z.
fn turned(u: f64, m: &[f64; MOMENTS], g: f64, d: Vec3, legendre: &[f64; 3]) -> f64 {
    let dipole = -(m[0] * d[0] + m[1] * d[1] + m[2] * d[2]);
    let vertical = g * g * (5. * m[3] * legendre[0] + g * (7. * m[4] * legendre[1] + g * 9. * m[5] * legendre[2]));
    (u + 3. * g * dipole + vertical).max(0.)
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
    fn new(out: usize, lambda: f64, relative: f64, weight: [f64; CHANNELS]) -> Self {
        Scatterer {
            out,
            albedo: outside::albedo(lambda),
            asymmetry: outside::asymmetry(lambda),
            relative,
            limit_av: crate::OPAQUE / relative + 2.,
            weight,
        }
    }
}

impl Scattering {
    /// Scattering for every requested band short of [`LONGEST_UM`], or `None` if there is none.
    pub(crate) fn new(bands: &[SkyBand], starlight: &Starlight) -> Option<Self> {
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
                let luminosity = starlight.line_luminosity();
                let in_band = lines::weights(band);
                let h_alpha = luminosity[Line::HAlpha.index()];
                if h_alpha > 0. {
                    weight[H_ALPHA] = ALL_LINES.iter().map(|l| in_band[l.index()] * luminosity[l.index()]).sum::<f64>() / h_alpha;
                }
                out.push(Scatterer::new(k, lambda, relative, weight));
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
            out.push(Scatterer::new(k, lambda, relative, weight));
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
        let boost = starlight.scattering_boost(mid);
        // Light travels along −d.
        let legendre = vertical_legendre(-d[2]);
        for (b, o) in self.bands.iter().zip(out.iter_mut()) {
            if av_before > b.limit_av {
                continue;
            }
            let g = b.asymmetry;
            let mut phase = 0.;
            for q in 0..CHANNELS {
                phase += b.weight[q] * boost[q] * turned(u[q], &m[q], g, d, &legendre);
            }
            let source = phase * C_CM / (4. * std::f64::consts::PI) * 1e-3;
            let (tau, before) = (av * b.relative / MAG_PER_TAU, av_before * b.relative / MAG_PER_TAU);
            *o += b.albedo * source * -(-tau).exp_m1() * (-before).exp();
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

    #[test]
    fn light_streaming_up_from_the_plane_scatters_as_henyey_and_greenstein_have_it() {
        // Light spread evenly in azimuth and between 10° and 50° above the horizontal, as high
        // dust sees the disc, summed directly over its directions.
        let (n, g) = (200, 0.55);
        let mut m = [0.; MOMENTS];
        let mut rays = Vec::new();
        for i in 0..n {
            let z = 10f64.to_radians().sin() + (50f64.to_radians().sin() - 10f64.to_radians().sin()) * (f64::from(i) + 0.5) / f64::from(n);
            for k in 0..n {
                let phi = std::f64::consts::TAU * (f64::from(k) + 0.5) / f64::from(n);
                let r = (1. - z * z).sqrt();
                let ray = [r * phi.cos(), r * phi.sin(), z];
                let p = vertical_legendre(z);
                for (a, b) in m.iter_mut().zip([ray[0], ray[1], ray[2], p[0], p[1], p[2]]) {
                    *a += b / f64::from(n * n);
                }
                rays.push(ray);
            }
        }
        for latitude in [30f64, 45., 60., 90.] {
            let b = latitude.to_radians();
            let d = [b.cos(), 0., b.sin()];
            let exact = rays.iter().map(|r| -(r[0] * d[0] + r[1] * d[1] + r[2] * d[2])).map(|c| (1. - g * g) / (1. + g * g - 2. * g * c).powf(1.5)).sum::<f64>() / rays.len() as f64;
            let grid = turned(1., &m, g, d, &vertical_legendre(-d[2]));
            assert!((grid - exact).abs() < 0.05, "{latitude}°: {grid} against {exact}");
        }
    }
}
