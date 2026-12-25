//! **Ionised rims** (#51): the glowing skin that ionising light boils off a rounded cloud surface, on
//! pillars, globules and the molecular clouds that leaked light reaches.
//!
//! A rim is a thin shell around its surface's centre of curvature, brightest toward the stars and
//! fading to nothing behind: density ∝ ((r² − a²)(b² − r²))² (1 + cos θ)/2, θ from the direction of the
//! stars. Its peak is Bertoldi 1989's density ([`super::ionised_rim_density`]) and its recombinations
//! along the way in absorb the flux that sets it. Points, boxes and lines through it are exact, as the
//! medium's other bodies are (ADR 0004).

use super::hii::{HYDROGEN_PER_SOLAR_MASS, PC3_CM3, RIM_THICKNESS_FRACTION, even_antiderivative, integrate_pieces, radial_moment, shell_shape, shifted};
use super::hii::HiiGas;
use super::hii::ionised_rim_density;
use super::{DUST_PER_HYDROGEN, Phase, dust_metallicity_scale};
use libm::{hypot, sqrt};
use std::f64::consts::PI;
use std::sync::OnceLock;

/// The **ionised rim** of one lit surface.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct IonisedRim {
    /// Centre (galactocentric pc) and radius (pc) of curvature of the lit surface, where the rim
    /// begins; it ends at `outer_radius_pc`.
    pub centre_pc: [f64; 3],
    pub radius_pc: f64,
    pub outer_radius_pc: f64,
    /// Unit vector toward the ionising stars.
    pub toward_stars: [f64; 3],
    /// Peak hydrogen density (cm⁻³), on the face toward the stars.
    pub density: f64,
    /// Ionising photons per cm² per second falling on it.
    pub ionising_flux: f64,
    /// Effective temperature (K) of the stars lighting it.
    pub ionising_temperature_k: f64,
}

impl IonisedRim {
    pub(super) fn new(centre_pc: [f64; 3], radius_pc: f64, toward_stars: [f64; 3], ionising_flux: f64, ionising_temperature_k: f64) -> IonisedRim {
        IonisedRim {
            centre_pc,
            radius_pc,
            outer_radius_pc: outer_ratio() * radius_pc,
            toward_stars,
            density: ionised_rim_density(ionising_flux, radius_pc),
            ionising_flux,
            ionising_temperature_k,
        }
    }

    /// Hydrogen mass (M☉).
    pub fn mass_solar(&self) -> f64 {
        Body::new(self).total * PC3_CM3 / HYDROGEN_PER_SOLAR_MASS
    }
}

/// Outer over inner radius of a rim: the one whose recombinations from the stars' side, at its peak
/// density n, are Bertoldi's n² η r_c.
fn outer_ratio() -> f64 {
    static RATIO: OnceLock<f64> = OnceLock::new();
    *RATIO.get_or_init(|| {
        let (mut lo, mut hi) = (1.0, 2.0);
        for _ in 0..50 {
            let mid = 0.5 * (lo + hi);
            let shape = shell_shape(1.0, mid);
            let depth = radial_moment(1.0, mid, |r| {
                let n = poly(&shape, r * r);
                n * n
            });
            if depth < RIM_THICKNESS_FRACTION { lo = mid } else { hi = mid }
        }
        0.5 * (lo + hi)
    })
}

fn poly(c: &[f64; 5], u: f64) -> f64 {
    c[0] + u * (c[1] + u * (c[2] + u * (c[3] + u * c[4])))
}

/// A rim ready to be integrated: density P(r²)(1 + g·r) on u_lo ≤ r² < u_hi.
#[derive(Clone, Copy, Debug)]
pub(super) struct Body {
    centre: [f64; 3],
    u_lo: f64,
    u_hi: f64,
    r_hi: f64,
    /// P's coefficients.
    coef: [f64; 5],
    /// g = (direction of the stars)/r_hi.
    gradient: [f64; 3],
    /// ∫ n dV (cm⁻³ pc³).
    total: f64,
    dust_per_h: f64,
}

impl Body {
    pub fn new(rim: &IonisedRim) -> Body {
        let (a, b) = (rim.radius_pc, rim.outer_radius_pc);
        // The profile peaks midway in r²; there, toward the stars, the density is the rim's own.
        let facing = 1.0 + sqrt(0.5 * (a * a + b * b)) / b;
        let coef = shell_shape(a, b).map(|c| rim.density / facing * c);
        Body {
            centre: rim.centre_pc,
            u_lo: a * a,
            u_hi: b * b,
            r_hi: b,
            coef,
            gradient: rim.toward_stars.map(|v| v / b),
            total: 4.0 * PI * radial_moment(a, b, |r| poly(&coef, r * r) * r * r),
            dust_per_h: DUST_PER_HYDROGEN[Phase::WarmIonised as usize] * dust_metallicity_scale(hypot(rim.centre_pc[0], rim.centre_pc[1])),
        }
    }

    /// Dust-equivalent hydrogen along a line (cm⁻³ pc) and in all (cm⁻³ pc³).
    pub fn dust_chord(&self, from: [f64; 3], dir: [f64; 3], length: f64) -> f64 {
        self.chord(from, dir, length) * self.dust_per_h
    }

    pub fn dust_total(&self) -> f64 {
        self.total * self.dust_per_h
    }

    fn density_at(&self, p: [f64; 3]) -> f64 {
        let d: [f64; 3] = std::array::from_fn(|i| p[i] - self.centre[i]);
        let u = dot(d, d);
        if u >= self.u_lo && u < self.u_hi { poly(&self.coef, u) * (1.0 + dot(d, self.gradient)) } else { 0.0 }
    }

    /// ∫ (α + β s) P(b² + s²) ds over [lo, hi] ∩ the shell, on a line at squared distance `b2` from the
    /// centre.
    fn line(&self, b2: f64, alpha: f64, beta: f64, lo: f64, hi: f64) -> f64 {
        if b2 >= self.u_hi {
            return 0.0;
        }
        let d = shifted(self.coef, b2);
        // ∫ s P ds = ½ ∫ P dv, v = s².
        let odd = |s: f64| {
            let v = s * s;
            0.5 * v * (d[0] + v * (d[1] / 2.0 + v * (d[2] / 3.0 + v * (d[3] / 4.0 + v * d[4] / 5.0))))
        };
        let (inner, outer) = (sqrt((self.u_lo - b2).max(0.0)), sqrt(self.u_hi - b2));
        let mut sum = 0.0;
        for (a, b) in [(-outer, -inner), (inner, outer)] {
            let (a, b) = (a.max(lo), b.min(hi));
            if b > a {
                sum += alpha * (even_antiderivative(d, b) - even_antiderivative(d, a)) + beta * (odd(b) - odd(a));
            }
        }
        sum
    }

    /// ∫ n ds (cm⁻³ pc) along `from + s dir`, s ∈ [0, length].
    fn chord(&self, from: [f64; 3], dir: [f64; 3], length: f64) -> f64 {
        let to: [f64; 3] = std::array::from_fn(|i| self.centre[i] - from[i]);
        let middle = dot(to, dir);
        if middle + self.r_hi <= 0.0 || middle - self.r_hi >= length {
            return 0.0;
        }
        let nearest: [f64; 3] = std::array::from_fn(|i| middle * dir[i] - to[i]);
        self.line(dot(nearest, nearest), 1.0 + dot(nearest, self.gradient), dot(dir, self.gradient), -middle, length - middle)
    }

    /// ∫ n dV (cm⁻³ pc³) over an axis-aligned box: exact in z, adaptive Gauss–Legendre in y and x
    /// between every point where the integrand changes its form.
    fn box_integral(&self, lo: [f64; 3], hi: [f64; 3]) -> f64 {
        let r = self.r_hi;
        let a: [f64; 3] = std::array::from_fn(|k| (lo[k] - self.centre[k]).max(-r));
        let b: [f64; 3] = std::array::from_fn(|k| (hi[k] - self.centre[k]).min(r));
        if (0..3).any(|k| a[k] >= b[k]) {
            return 0.0;
        }
        if (0..3).all(|k| a[k] <= -r && b[k] >= r) {
            return self.total;
        }
        let planes = |k: usize| if a[k] < 0.0 && b[k] > 0.0 { vec![a[k], 0.0, b[k]] } else { vec![a[k], b[k]] };
        let (y_planes, z_planes) = (planes(1), planes(2));
        let tolerance = 1e-12 * self.total;
        let roots = |rem: f64, breaks: &mut Vec<f64>| {
            if rem > 0.0 {
                breaks.extend([-sqrt(rem), sqrt(rem)]);
            }
        };
        let g = self.gradient;
        let slab = |x: f64| {
            let mut breaks = vec![a[1], b[1]];
            for u in [self.u_lo, self.u_hi] {
                z_planes.iter().for_each(|z| roots(u - x * x - z * z, &mut breaks));
            }
            integrate_pieces(&|y: f64| self.line(x * x + y * y, 1.0 + g[0] * x + g[1] * y, g[2], a[2], b[2]), a[1], b[1], breaks, tolerance / (b[0] - a[0]))
        };
        let mut breaks = vec![a[0], b[0]];
        for u in [self.u_lo, self.u_hi] {
            for y in &y_planes {
                z_planes.iter().for_each(|z| roots(u - y * y - z * z, &mut breaks));
            }
        }
        integrate_pieces(&slab, a[0], b[0], breaks, tolerance)
    }
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Things with a bounding sphere, sorted by its centre's x so that a query meets only those near it.
#[derive(Debug)]
pub(super) struct Sorted<T> {
    items: Vec<T>,
    reach: f64,
}

pub(super) trait Bounded {
    /// Centre and radius (pc) of a sphere holding the whole thing.
    fn bound(&self) -> ([f64; 3], f64);
}

impl<T: Bounded> Sorted<T> {
    pub fn new(mut items: Vec<T>) -> Sorted<T> {
        items.sort_by(|a, b| a.bound().0[0].total_cmp(&b.bound().0[0]));
        let reach = items.iter().map(|t| t.bound().1).fold(0.0, f64::max);
        Sorted { items, reach }
    }

    pub fn iter(&self) -> impl Iterator<Item = &T> {
        self.items.iter()
    }

    #[cfg(test)]
    pub fn items(&self) -> &[T] {
        &self.items
    }

    fn slice(&self, lo: f64, hi: f64) -> &[T] {
        let start = self.items.partition_point(|t| t.bound().0[0] < lo - self.reach);
        let len = self.items[start..].partition_point(|t| t.bound().0[0] <= hi + self.reach);
        &self.items[start..start + len]
    }

    /// The things whose spheres hold `p`.
    pub fn at(&self, p: [f64; 3]) -> impl Iterator<Item = &T> {
        self.slice(p[0], p[0]).iter().filter(move |t| {
            let (c, r) = t.bound();
            let d: [f64; 3] = std::array::from_fn(|i| p[i] - c[i]);
            dot(d, d) < r * r
        })
    }

    /// The things whose spheres' own boxes meet the box.
    pub fn in_box(&self, lo: [f64; 3], hi: [f64; 3]) -> impl Iterator<Item = &T> {
        self.slice(lo[0], hi[0]).iter().filter(move |t| {
            let (c, r) = t.bound();
            (0..3).all(|k| c[k] + r > lo[k] && c[k] - r < hi[k])
        })
    }

    /// The things whose spheres the line `from + s dir`, s ∈ [0, length], enters.
    pub fn along(&self, from: [f64; 3], dir: [f64; 3], length: f64) -> impl Iterator<Item = &T> {
        let end = from[0] + length * dir[0];
        self.slice(from[0].min(end), from[0].max(end)).iter().filter(move |t| {
            let (c, r) = t.bound();
            let d: [f64; 3] = std::array::from_fn(|i| c[i] - from[i]);
            let s = dot(d, dir).clamp(0.0, length);
            let off: [f64; 3] = std::array::from_fn(|i| d[i] - s * dir[i]);
            dot(off, off) < r * r
        })
    }
}

impl Bounded for Body {
    fn bound(&self) -> ([f64; 3], f64) {
        (self.centre, self.r_hi)
    }
}

/// Every rim of one kind in a galaxy.
#[derive(Debug)]
pub(super) struct Rims {
    bodies: Sorted<Body>,
    rims: Vec<IonisedRim>,
}

impl Rims {
    pub fn new(rims: Vec<IonisedRim>) -> Rims {
        Rims { bodies: Sorted::new(rims.iter().map(Body::new).collect()), rims }
    }

    pub fn bodies(&self) -> impl Iterator<Item = &Body> {
        self.bodies.iter()
    }

    pub fn rims(&self) -> &[IonisedRim] {
        &self.rims
    }

    pub fn point(&self, p: [f64; 3]) -> HiiGas {
        sum(self.bodies.at(p), |b| b.density_at(p))
    }

    /// ∫ n ds (cm⁻³ pc) along the line.
    pub fn column(&self, from: [f64; 3], dir: [f64; 3], length: f64) -> HiiGas {
        sum(self.bodies.along(from, dir, length), |b| b.chord(from, dir, length))
    }

    /// ∫ n dV (cm⁻³ pc³) over the box.
    pub fn box_integral(&self, lo: [f64; 3], hi: [f64; 3]) -> HiiGas {
        sum(self.bodies.in_box(lo, hi), |b| b.box_integral(lo, hi))
    }
}

fn sum<'a>(bodies: impl Iterator<Item = &'a Body>, integral: impl Fn(&Body) -> f64) -> HiiGas {
    let mut out = HiiGas::default();
    for b in bodies {
        let n = integral(b);
        out.gas += n;
        out.dust += n * b.dust_per_h;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::medium::hii::CASE_B_RECOMBINATION_CM3_S;
    use gx_core::units::PC_CM;

    fn rim() -> IonisedRim {
        IonisedRim::new([5.0, -3.0, 1.0], 0.4, [0.6, 0.0, 0.8], 3.0e9, 38_000.0)
    }

    fn numeric(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
        let n = 20_000;
        (0..n).map(|k| f(a + (b - a) * (k as f64 + 0.5) / n as f64)).sum::<f64>() * (b - a) / n as f64
    }

    #[test]
    fn a_rim_s_recombinations_absorb_the_light_that_falls_on_its_face() {
        let r = rim();
        let b = Body::new(&r);
        let at = |s: f64| b.density_at(std::array::from_fn(|i| r.centre_pc[i] + s * r.toward_stars[i]));
        let absorbed = numeric(|s| at(s) * at(s), r.radius_pc, r.outer_radius_pc) * PC_CM * CASE_B_RECOMBINATION_CM3_S;
        // (1 + cos θ r/b)/2 falls a little below 1 inside the outer edge.
        assert!(absorbed / r.ionising_flux > 0.7 && absorbed / r.ionising_flux <= 1.0, "{}", absorbed / r.ionising_flux);
        assert!(at(-0.5 * (r.radius_pc + r.outer_radius_pc)) < 0.15 * at(0.5 * (r.radius_pc + r.outer_radius_pc)));
    }

    #[test]
    fn a_rim_s_lines_and_boxes_integrate_its_points() {
        let r = rim();
        let b = Body::new(&r);
        let c = r.centre_pc;
        let from = [c[0] - 1.0, c[1] + 0.13, c[2] - 0.7];
        let to = [c[0] + 0.9, c[1] - 0.05, c[2] + 0.8];
        let d: [f64; 3] = std::array::from_fn(|i| to[i] - from[i]);
        let length = sqrt(dot(d, d));
        let dir = d.map(|v| v / length);
        let sum = numeric(|s| b.density_at(std::array::from_fn(|i| from[i] + s * dir[i])), 0.0, length);
        assert!((b.chord(from, dir, length) / sum - 1.0).abs() < 1e-6);
        // Octants about an off-centre point add up to the whole, and each is the integral of its lines.
        let split = [c[0] + 0.21, c[1] - 0.13, c[2] + 0.34];
        let mut whole = 0.0;
        for corner in 0..8 {
            let lo: [f64; 3] = std::array::from_fn(|k| if corner >> k & 1 == 1 { split[k] } else { c[k] - 1.0 });
            let hi: [f64; 3] = std::array::from_fn(|k| if corner >> k & 1 == 1 { c[k] + 1.0 } else { split[k] });
            let part = b.box_integral(lo, hi);
            let n = 300;
            let (hx, hy) = ((hi[0] - lo[0]) / n as f64, (hi[1] - lo[1]) / n as f64);
            let lines: f64 = (0..n * n)
                .map(|k| b.chord([lo[0] + hx * ((k % n) as f64 + 0.5), lo[1] + hy * ((k / n) as f64 + 0.5), lo[2]], [0.0, 0.0, 1.0], hi[2] - lo[2]) * hx * hy)
                .sum();
            assert!((part - lines).abs() < 1e-3 * b.total, "{corner}: {part} vs {lines}");
            whole += part;
        }
        assert!((whole / b.total - 1.0).abs() < 1e-10, "{whole} vs {}", b.total);
    }
}
