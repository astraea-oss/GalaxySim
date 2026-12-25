//! The medium's interstellar dust taken apart for drawing: the discrete bodies that carry its fine
//! structure (**molecular clouds**, the diffuse phases' complexes, **Bok globules**, the shadows
//! behind **pillars** and **H II regions**' gas), the smooth layers, and the rest near Sol.
//!
//! The three together are the dust of [`Medium::column`], piece by piece: summing them along a line
//! gives its reddening. A sky image needs millions of sight lines, and asking for each column on its
//! own would open the same clouds again for every one. This only reads the canonical medium and
//! changes nothing in it.
//!
//! A cloud is a hierarchy of clumps (`clouds::hierarchy`), so it can be drawn as finely as its image
//! asks: a clump whose own clumps are smaller than a texel is handed over as one sphere of all the
//! gas in it, which keeps the mass exactly at any resolution.

use super::{DEPLETED_HYDROGEN_PER_REDDENING, Medium, Phase, PlaneFactors, clouds, globules, hii, rims};
use gx_core::units::PC_CM;

/// Reddening (mag) of a column of 1 dust-equivalent hydrogen cm⁻³ pc.
const REDDENING: f64 = PC_CM / DEPLETED_HYDROGEN_PER_REDDENING;

/// One piece of a [`DustBody`].
pub enum DustPiece<'a> {
    /// A ball of density ∝ (1 − r²/R²)².
    Sphere(DustSphere),
    /// A hollow or lopsided shell of ionised gas.
    Shell(DustShell<'a>),
}

/// A ball of dust of density ∝ (1 − r²/R²)².
#[derive(Clone, Copy, Debug)]
pub struct DustSphere {
    pub centre_pc: [f64; 3],
    pub radius_pc: f64,
    /// E(B−V) integrated over the ball's face (mag pc²). Negative for gas another piece holds too
    /// many of: what a **pillar**'s shadow took from its filament.
    pub reddening_pc2: f64,
    /// Whether its dust is **molecular gas**'s.
    pub molecular: bool,
    /// Its hydrogen (cm⁻³ pc³) if it is diffuse **warm ionised gas**, else 0. H II regions' gas is
    /// not diffuse, and neither is that of the rims.
    pub ionised: f64,
}

/// A shell of ionised gas: an **H II region**'s, its halo's or a rim's.
#[derive(Clone, Copy)]
pub struct DustShell<'a>(Shell<'a>);

#[derive(Clone, Copy)]
enum Shell<'a> {
    Region(&'a hii::Body),
    Rim(rims::Body),
}

impl DustShell<'_> {
    /// Centre and outer radius (pc).
    pub fn bound(&self) -> ([f64; 3], f64) {
        match self.0 {
            Shell::Region(b) => b.bound(),
            Shell::Rim(ref b) => rims::Bounded::bound(b),
        }
    }

    /// E(B−V) (mag) along `from + s dir`, s ∈ [0, length] (pc), `dir` of unit length.
    pub fn reddening(&self, from: [f64; 3], dir: [f64; 3], length: f64) -> f64 {
        REDDENING
            * match self.0 {
                Shell::Region(b) => b.dust_chord(from, dir, length),
                Shell::Rim(ref b) => b.dust_chord(from, dir, length),
            }
    }

    /// The ball of the same dust, for a shell too small to show its shape.
    pub fn as_sphere(&self) -> DustSphere {
        let (centre, radius) = self.bound();
        let dust = match self.0 {
            Shell::Region(b) => b.dust_total(),
            Shell::Rim(ref b) => b.dust_total(),
        };
        sphere(centre, radius, dust, false)
    }
}

/// `dust` is ∫ n dV of dust-equivalent hydrogen (cm⁻³ pc³).
fn sphere(centre_pc: [f64; 3], radius_pc: f64, dust: f64, molecular: bool) -> DustSphere {
    DustSphere { centre_pc, radius_pc, reddening_pc2: dust * REDDENING, molecular, ionised: 0.0 }
}

/// One discrete body of the medium.
#[derive(Clone, Copy)]
pub struct DustBody<'a>(Body<'a>);

#[derive(Clone, Copy)]
enum Body<'a> {
    Cloud(clouds::CloudBody<'a>),
    RegionShadows { medium: &'a Medium, region: usize, bound: ([f64; 3], f64) },
    Globule(globules::BokBody<'a>),
    Shell(Shell<'a>),
}

impl<'a> DustBody<'a> {
    /// Centre and radius (pc) of a sphere holding all of it.
    pub fn bound(&self) -> ([f64; 3], f64) {
        match self.0 {
            Body::Cloud(b) => b.bound(),
            Body::RegionShadows { bound, .. } => bound,
            Body::Globule(b) => b.bound(),
            Body::Shell(b) => DustShell(b).bound(),
        }
    }

    /// Hand every piece in view to `visit`. `view` is asked about spheres (centre and radius, pc):
    /// `None` if nothing in one is wanted, else the size (pc) below which its detail is not: parts
    /// smaller than that arrive as one sphere of all their dust.
    pub fn draw(&self, view: &impl Fn([f64; 3], f64) -> Option<f64>, visit: &mut impl FnMut(DustPiece<'a>)) {
        let mut ball = |b: clouds::Ball| {
            let ionised = if b.phase == Phase::WarmIonised { b.hydrogen } else { 0.0 };
            visit(DustPiece::Sphere(DustSphere { ionised, ..sphere(b.centre_pc, b.radius_pc, b.hydrogen * b.dust_per_h, b.phase == Phase::Molecular) }))
        };
        match self.0 {
            Body::Cloud(b) => b.draw(view, &mut ball),
            Body::RegionShadows { medium, region, bound } => {
                if view(bound.0, bound.1).is_none() {
                    return;
                }
                let rs = medium.region_shadows(region);
                for body in rs.bodies() {
                    body.draw(view, &mut ball);
                }
                for rim in rs.rims.bodies() {
                    let (centre, radius) = rims::Bounded::bound(rim);
                    if view(centre, radius).is_some() {
                        visit(DustPiece::Shell(DustShell(Shell::Rim(*rim))));
                    }
                }
            }
            Body::Globule(b) => {
                let (centre, radius) = b.bound();
                if view(centre, radius).is_some() {
                    visit(DustPiece::Sphere(sphere(centre, radius, b.dust_total(), true)));
                }
            }
            Body::Shell(b) => {
                let (centre, radius) = DustShell(b).bound();
                if view(centre, radius).is_some() {
                    visit(DustPiece::Shell(DustShell(b)));
                }
            }
        }
    }
}

impl Medium {
    /// Every discrete body of dust in the galaxy, in no particular order.
    pub fn dust_bodies(&self) -> Vec<DustBody<'_>> {
        let clouds = std::iter::once(self.cloud_index()).chain(self.complexes()).flat_map(|index| index.bodies());
        let mut out: Vec<DustBody> = clouds.map(|c| DustBody(Body::Cloud(c))).collect();
        out.extend(self.hii_index().regions().iter().enumerate().map(|(region, r)| {
            DustBody(Body::RegionShadows { medium: self, region, bound: clouds::region_bound(r) })
        }));
        out.extend(self.bok_index().bodies().map(|g| DustBody(Body::Globule(g))));
        out.extend(self.hii_index().bodies().map(|b| DustBody(Body::Shell(Shell::Region(b)))));
        out.extend(self.hii_index().cloud_rims().bodies().map(|b| DustBody(Body::Shell(Shell::Rim(*b)))));
        out
    }

    /// The smooth layers alone above (x, y), at each height (pc) from the gas mid-plane: reddening
    /// per parsec (mag pc⁻¹, [`Medium::smooth_reddening_per_pc`]) and warm ionised hydrogen (cm⁻³).
    pub fn smooth_layers(&self, x: f64, y: f64, heights_pc: &[f64]) -> Vec<[f64; 2]> {
        let plane = PlaneFactors::new(x, y, self.midplane_pc(x, y));
        let arm_scale = self.hii_index().arm_scale;
        let at = |h: &f64| {
            let layers = plane.vertical_mean(plane.midplane_pc + h, plane.midplane_pc + h, arm_scale);
            [layers.dust.total() * REDDENING, layers.gas[Phase::WarmIonised]]
        };
        heights_pc.iter().map(at).collect()
    }

    /// Reddening (mag) and warm ionised hydrogen (cm⁻³ pc) between two points of what is in neither
    /// the discrete bodies nor the smooth layers: the **Local Bubble** and Loop I, with their walls less the smooth gas they swept up
    /// (so it can be negative), the warm clouds around Sol, and the **Magellanic Stream**.
    pub fn remaining_layers(&self, from_pc: [f64; 3], to_pc: [f64; 3]) -> [f64; 2] {
        let stream = super::local_group::magellanic_stream().column(from_pc, to_pc);
        let local = self.local().column(from_pc, to_pc);
        [
            local.dust.total() * REDDENING + (stream.atomic_dust + stream.ionised_dust) / DEPLETED_HYDROGEN_PER_REDDENING,
            local.gas[Phase::WarmIonised] + stream.ionised / PC_CM,
        ]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::SUN;

    /// The column of a ball at impact parameter `b`, over its face-integrated dust.
    fn ball_column(s: &DustSphere, from: [f64; 3], dir: [f64; 3]) -> f64 {
        let to: [f64; 3] = std::array::from_fn(|k| s.centre_pc[k] - from[k]);
        let along: f64 = (0..3).map(|k| to[k] * dir[k]).sum();
        let b2: f64 = (0..3).map(|k| (to[k] - along * dir[k]).powi(2)).sum();
        let w = 1.0 - b2 / (s.radius_pc * s.radius_pc);
        if w <= 0.0 || along <= 0.0 { 0.0 } else { s.reddening_pc2 * 3.5 / (std::f64::consts::PI * s.radius_pc * s.radius_pc) * w * w * libm::sqrt(w) }
    }

    /// Down to its finest detail, the pieces along a line add up to the medium's own column.
    #[test]
    fn the_pieces_add_up_to_the_column() {
        let m = Medium::new(42);
        let bodies = m.dust_bodies();
        for (k, (l, b, length)) in [(0.3, 0.4, 4000.0), (40.0, -1.0, 6000.0), (133.0, 3.0, 3000.0), (171.0, -15.0, 900.0), (265.0, 0.1, 5000.0), (353.0, 16.0, 700.0)].into_iter().enumerate() {
            let (l, b): (f64, f64) = (f64::to_radians(l), f64::to_radians(b));
            let dir = [-libm::cos(b) * libm::cos(l), libm::cos(b) * libm::sin(l), libm::sin(b)];
            // From off the Sun, where no body's gas straddles either end by chance.
            let to: [f64; 3] = std::array::from_fn(|i| SUN[i] + length * dir[i]);
            let on_line = |c: [f64; 3], r: f64| {
                let d: [f64; 3] = std::array::from_fn(|i| c[i] - SUN[i]);
                let s = (0..3).map(|i| d[i] * dir[i]).sum::<f64>();
                let off: f64 = (0..3).map(|i| (d[i] - s * dir[i]).powi(2)).sum();
                (off < r * r && s > -r && s < length + r).then_some(0.0)
            };
            let [mut sum, mut ionised] = m.remaining_layers(SUN, to);
            let steps = 40_000;
            for i in 0..steps {
                let s = length * (i as f64 + 0.5) / steps as f64;
                let p: [f64; 3] = std::array::from_fn(|j| SUN[j] + s * dir[j]);
                let [reddening, gas] = m.smooth_layers(p[0], p[1], &[p[2] - m.midplane_pc(p[0], p[1])])[0];
                sum += reddening * length / steps as f64;
                ionised += gas * length / steps as f64;
            }
            for body in &bodies {
                let (c, r) = body.bound();
                if on_line(c, r).is_some() {
                    body.draw(&on_line, &mut |piece| {
                        sum += match piece {
                            DustPiece::Shell(shell) => shell.reddening(SUN, dir, length),
                            // A piece across the far end is not wholly on the line.
                            DustPiece::Sphere(s) => {
                                let along: f64 = (0..3).map(|i| (s.centre_pc[i] - SUN[i]) * dir[i]).sum();
                                if along < length {
                                    let red = ball_column(&s, SUN, dir);
                                    ionised += red * s.ionised / s.reddening_pc2;
                                    red
                                } else {
                                    0.0
                                }
                            }
                        }
                    });
                }
            }
            let column = m.column(SUN, to);
            assert!((sum / column.reddening - 1.0).abs() < 2e-3, "line {k}: {sum} from pieces against {}", column.reddening);
            let diffuse = (column.phase[Phase::WarmIonised] - m.hii_column(SUN, to)) / PC_CM;
            // Looser: a complex across the line's far end counts whole or not at all here.
            assert!((ionised / diffuse - 1.0).abs() < 1e-2, "line {k}: {ionised} cm⁻³ pc of ionised gas from pieces against {diffuse}");
        }
    }

    /// However coarsely it is drawn, a cloud keeps its dust.
    #[test]
    fn a_body_keeps_its_dust_at_any_resolution() {
        let m = Medium::new(42);
        let bodies = m.dust_bodies();
        for body in bodies.iter().step_by(bodies.len() / 300) {
            let total = |finest: f64| {
                let mut sum = 0.0;
                body.draw(&|_, _| Some(finest), &mut |piece| {
                    sum += match piece {
                        DustPiece::Sphere(s) => s.reddening_pc2,
                        DustPiece::Shell(s) => s.as_sphere().reddening_pc2,
                    }
                });
                sum
            };
            let coarse = total(f64::INFINITY);
            for finest in [30.0, 3.0, 0.8] {
                let fine = total(finest);
                assert!((fine - coarse).abs() <= 1e-9 * coarse.abs().max(1e-3), "{fine} at {finest} pc against {coarse}");
            }
        }
    }
}
