//! Means of the smooth layers over a cube's square footprint, by quadrature in polar coordinates.
//!
//! The layers are functions of galactocentric radius (the arms' ends, the complexes' fade at
//! 22–24 kpc, the bar region's rings, all with every derivative continuous but far narrower than the
//! disc) that vary gently with azimuth, plus fades centred on the Sun. A Cartesian rule must cut the whole
//! length of each such ring into squares as small as the ring is narrow; in polar coordinates about
//! the ring's own centre the same transition lies along one axis. So the layers are split into exact
//! parts, each integrated about its own centre and only where it is not 0: the disc without its solar
//! fades, with hot halo gas, about the Galactic centre; what the fades change, within 1.5 kpc of the
//! Sun, about the Sun for the complexes' share and about the Galactic centre for the arms' gas and
//! the dust lanes, whose own radial structure is the sharper; and each structure of the bar region
//! about the Galactic centre.
//!
//! Radii are cut into panels at the layers' transitions and where the circle meets a corner or
//! touches an edge of the square, then halved until 8-point Gauss–Legendre settles. Around each
//! circle the arcs inside the square are integrated by doubling: the trapezoid rule on whole circles
//! (it converges geometrically on a periodic function), Gauss–Legendre on partial arcs, halved where
//! structure is narrow. The result depends only on the square, the heights and the medium, never on
//! earlier queries.

use super::inner::SmoothPart;
use super::{AtomicRing, Contents, DustRing, MidplaneRipples, PerPhase, Phase, Ring, SAMPLE_TOLERANCE, SOLAR_RADIUS_PC, SolarFades, WarpRing, dust_of, hot_halo_mean};
use crate::morphology;
use gx_core::quadrature::{GAUSS_LEGENDRE_4, GAUSS_LEGENDRE_8, gauss_legendre};
use libm::{atan2, ceil, cos, hypot, sin, sqrt};
use std::f64::consts::{PI, TAU};
use std::sync::OnceLock;

/// Arcs settle by the radial panels' own test: the rule kept has twice the points of the one it is
/// compared with, so its error is far below the tolerance and does not look like radial structure.
const ARC_TOLERANCE: f64 = SAMPLE_TOLERANCE;
const PANEL_MAX_DEPTH: u32 = 24;
const ARC_MAX_DEPTH: u32 = 24;
/// A whole circle not settled by this many points has narrow structure somewhere on it, which halving
/// arcs finds.
const CIRCLE_MAX_POINTS: usize = 1024;
/// Every solar fade is 1 at least this far (pc) from the Sun.
const SOLAR_FADES_REACH_PC: f64 = 1500.0;
const _: () = assert!(
    super::CATALOGUE_REACH_PC + super::CATALOGUE_REACH_FADE_PC <= SOLAR_FADES_REACH_PC
        && super::WARM_IONISED_ARM_SOLAR_FADE_PC <= SOLAR_FADES_REACH_PC
        && super::DUST_LANE_SOLAR_FADE_PC <= SOLAR_FADES_REACH_PC
);

/// Radii (pc) at which the disc's panels start: its transitions, then panels doubling in width.
const DISC_BREAKS_PC: [f64; 16] = [
    1200.0, 2600.0, 5000.0, 6500.0, 8000.0, 10_000.0, 12_000.0, 15_000.0, 18_500.0, 22_000.0, 24_000.0, 27_000.0, 30_000.0, 35_000.0, 45_000.0, 70_000.0,
];

/// Part of the smooth layers, integrated in polar coordinates about its own centre.
trait Layers {
    /// What a circle of the quadrature shares between its points.
    type Circle;
    fn circle(&self, radius: f64) -> Self::Circle;
    /// Density at azimuth `phi` of the circle, whose offset from the centre is `at`.
    fn density(&self, circle: &Self::Circle, phi: f64, at: [f64; 2]) -> Contents;
    /// The part of the density that is the same all around the circle.
    fn even(&self, _radius: f64) -> Contents {
        Contents::default()
    }
}

/// The disc layers without their solar fades, and hot halo gas.
struct Disc<'a> {
    ripples: &'a MidplaneRipples,
    arm_scale: f64,
    low: f64,
    high: f64,
}

/// A galactocentric circle with the warp around it.
struct Midplane<'a> {
    ripples: &'a MidplaneRipples,
    warp: Option<WarpRing>,
}

impl<'a> Midplane<'a> {
    fn new(ripples: &'a MidplaneRipples, radius: f64) -> Midplane<'a> {
        Midplane { ripples, warp: WarpRing::new(radius * radius * 1e-6) }
    }

    /// Height (pc) of the gas mid-plane at azimuth `phi`.
    fn height(&self, phi: f64, [x, y]: [f64; 2]) -> f64 {
        // The warp's azimuth runs from the −x axis the other way round.
        let warp_phi = PI - phi;
        self.warp.map_or(0.0, |ring| ring.smooth_height(warp_phi) + self.ripples.height_pc(&ring, x, y, warp_phi))
    }
}

impl<'a> Layers for Disc<'a> {
    type Circle = (Ring, Midplane<'a>);

    fn circle(&self, radius: f64) -> Self::Circle {
        (Ring::new(radius), Midplane::new(self.ripples, radius))
    }

    fn density(&self, (ring, midplane): &Self::Circle, phi: f64, at: [f64; 2]) -> Contents {
        let z = midplane.height(phi, at);
        let gas = ring.gas(&ring.vertical_means(self.low - z, self.high - z), phi, SolarFades::NONE, self.arm_scale);
        Contents { gas, dust: dust_of(gas, ring.dust.scale(phi, 1.0)) }
    }

    /// Hot halo gas, which does not warp and carries no dust lanes' azimuthal structure (no dust).
    fn even(&self, radius: f64) -> Contents {
        let mut contents = Contents::default();
        contents.gas.0[Phase::HotHalo as usize] = hot_halo_mean(radius, self.low, self.high);
        contents
    }
}

/// The atomic gas (with its dust) that the smooth layers keep inside the catalogue's reach of Sol
/// because no complexes are seeded there: what the complexes' fade changes, about the Sun.
struct Reach<'a>(&'a Disc<'a>);

impl Layers for Reach<'_> {
    /// The share of complexes the fade takes away, which depends only on the distance from the Sun.
    type Circle = f64;

    fn circle(&self, radius: f64) -> f64 {
        1.0 - super::catalogue_fade(SOLAR_RADIUS_PC + radius, 0.0)
    }

    fn density(&self, &kept: &f64, _: f64, [dx, y]: [f64; 2]) -> Contents {
        let x = SOLAR_RADIUS_PC + dx;
        let (radius, phi) = (hypot(x, y), atan2(y, x));
        let z = Midplane::new(self.0.ripples, radius).height(phi, [x, y]);
        let ring = AtomicRing::new(radius);
        let [cold, warm] = ring.complexes(self.0.low - z, self.0.high - z);
        let gas = PerPhase([kept * cold, kept * warm, 0.0, 0.0, 0.0, 0.0]);
        let lane_fade = solar_lane_fade(radius, phi);
        Contents { gas, dust: dust_of(gas, DustRing::new(radius).scale(phi, lane_fade)) }
    }
}

fn solar_lane_fade(radius: f64, phi: f64) -> f64 {
    morphology::solar_fade(radius, phi, SOLAR_RADIUS_PC, super::DUST_LANE_SOLAR_FADE_PC)
}

/// What the solar fades of the spiral arms' ionised gas and of the dust lanes change, about the
/// Galactic centre: both features' own radial structure is sharper than their fades.
struct SolarArms<'a>(&'a Disc<'a>);

impl<'a> Layers for SolarArms<'a> {
    type Circle = (Ring, Midplane<'a>);

    fn circle(&self, radius: f64) -> Self::Circle {
        self.0.circle(radius)
    }

    fn density(&self, (ring, midplane): &Self::Circle, phi: f64, at: [f64; 2]) -> Contents {
        let z = midplane.height(phi, at);
        let means = ring.vertical_means(self.0.low - z, self.0.high - z);
        let contents = |arms: f64, lane: f64| {
            let gas = ring.gas(&means, phi, SolarFades { arms, ..SolarFades::NONE }, self.0.arm_scale);
            Contents { gas, dust: dust_of(gas, ring.dust.scale(phi, lane)) }
        };
        let mut difference = contents(super::warm_ionised_arm_fade(at[0], at[1]), solar_lane_fade(hypot(at[0], at[1]), phi));
        difference.add_scaled(contents(1.0, 1.0), -1.0);
        difference
    }
}

/// One of the bar region's structures (`inner::SmoothPart`).
struct Inner<'a> {
    disc: &'a Disc<'a>,
    part: SmoothPart,
}

impl<'a> Layers for Inner<'a> {
    type Circle = (f64, Midplane<'a>);

    fn circle(&self, radius: f64) -> Self::Circle {
        (super::dust_metallicity_scale(radius), Midplane::new(self.disc.ripples, radius))
    }

    fn density(&self, (dust_scale, midplane): &Self::Circle, phi: f64, at: [f64; 2]) -> Contents {
        // The dust lanes start at the arms' anchor, outside this gas.
        let gas = self.part.gas(at[0], at[1], self.disc.low, self.disc.high, midplane.height(phi, at));
        Contents { gas, dust: dust_of(gas, *dust_scale) }
    }
}

/// Mean of the smooth layers over the square `[x₀, x₁, y₀, y₁]` between heights `low` and `high`.
pub(super) fn mean(ripples: &MidplaneRipples, arm_scale: f64, square: [f64; 4], low: f64, high: f64) -> Contents {
    let disc = Disc { ripples, arm_scale, low, high };
    let area = (square[1] - square[0]) * (square[3] - square[2]);
    let outer_breaks = std::iter::successors(Some(2.0 * DISC_BREAKS_PC[DISC_BREAKS_PC.len() - 1]), |r| Some(2.0 * r));
    let whole_disc = Region::new(&disc, square, [0.0, f64::INFINITY], DISC_BREAKS_PC.into_iter().chain(outer_breaks), DISC_SPACING);
    let reach = SOLAR_FADES_REACH_PC;
    let about_sun = [square[0] - SOLAR_RADIUS_PC, square[1] - SOLAR_RADIUS_PC, square[2], square[3]];
    let solar = Reach(&disc);
    let solar = Region::new(&solar, about_sun, [0.0, reach], [1250.0], Spacing::pc(500.0));
    let near_sun = overlap(square, [SOLAR_RADIUS_PC - reach, SOLAR_RADIUS_PC + reach, -reach, reach]);
    let solar_arms = SolarArms(&disc);
    let solar_arms = Region::new(&solar_arms, near_sun, [SOLAR_RADIUS_PC - reach, SOLAR_RADIUS_PC + reach], [7200.0, 7800.0, 8400.0, 9000.0], Spacing::pc(100.0));
    let inner = SmoothPart::ALL.map(|part| Inner { disc: &disc, part });
    let inner = inner.each_ref().map(|layers| {
        let extent = layers.part.extent();
        Region::new(layers, overlap(square, extent.square), extent.radii, extent.breaks.iter().copied(), Spacing::pc(extent.scale_pc))
    });
    // Every part settles against the cube's mean of the whole.
    let rough = inner.iter().fold(whole_disc.rough() + solar.rough() + solar_arms.rough(), |sum, region| sum + region.rough());
    let scale = rough * (1.0 / area);
    let smooth = whole_disc.integral(scale) + solar.integral(scale) + solar_arms.integral(scale);
    inner.iter().fold(smooth, |sum, region| sum + region.integral(scale)) * (1.0 / area)
}

fn overlap(a: [f64; 4], b: [f64; 4]) -> [f64; 4] {
    [a[0].max(b[0]), a[1].min(b[1]), a[2].max(b[2]), a[3].min(b[3])]
}

/// Spacing of the first points tried along an arc: this far apart (pc), but no more than so many
/// around a whole circle.
#[derive(Clone, Copy)]
struct Spacing {
    pc: f64,
    most: f64,
}

impl Spacing {
    fn pc(pc: f64) -> Spacing {
        Spacing { pc, most: f64::INFINITY }
    }
}

/// The gas arms' ridges are Gaussians of 180 pc and wider; the disc's ripples, warp and scalloping are longer.
const DISC_SPACING: Spacing = Spacing { pc: 400.0, most: 128.0 };

/// A square (relative to the layers' centre) and the radii its panels start from.
struct Region<'a, L: Layers> {
    layers: &'a L,
    square: [f64; 4],
    spans: Vec<Span>,
    spacing: Spacing,
}

/// Radii from `from` to `to`. Where the circle first touches an edge at `from`, its arcs open as
/// √(R − from); substituting R = from + (to − from) s² makes the integrand smooth in s.
#[derive(Clone, Copy)]
struct Span {
    from: f64,
    to: f64,
    opens: bool,
}

impl Span {
    /// (R, dR/ds) at s ∈ [0, 1].
    fn at(&self, s: f64) -> (f64, f64) {
        let width = self.to - self.from;
        if self.opens { (self.from + width * s * s, 2.0 * width * s) } else { (self.from + width * s, width) }
    }
}

/// An integral over part of a region, with the area it covers.
#[derive(Clone, Copy, Default)]
struct Part {
    integral: Contents,
    area: f64,
}

impl Part {
    fn add_scaled(&mut self, other: Part, weight: f64) {
        self.integral.add_scaled(other.integral, weight);
        self.area += weight * other.area;
    }

    /// Whether a coarser estimate of the same part agrees, its error counted as a mean density.
    fn settles(&self, coarse: &Part, scale: Contents, tolerance: f64) -> bool {
        self.integral.settles(&coarse.integral, &(scale * self.area), tolerance)
    }
}

impl<'a, L: Layers> Region<'a, L> {
    /// The part of `square` (empty if its sides are reversed) between the radii `reach` about the layers'
    /// centre, its radii cut at `breaks` (ascending) and at the square's own corners and edges.
    fn new(layers: &'a L, square: [f64; 4], reach: [f64; 2], breaks: impl IntoIterator<Item = f64>, spacing: Spacing) -> Region<'a, L> {
        let [x0, x1, y0, y1] = square;
        if x0 >= x1 || y0 >= y1 {
            return Region { layers, square, spans: Vec::new(), spacing };
        }
        let nearest = hypot(0.0_f64.clamp(x0, x1), 0.0_f64.clamp(y0, y1)).max(reach[0]);
        let corners = [hypot(x0, y0), hypot(x1, y0), hypot(x0, y1), hypot(x1, y1)];
        let farthest = corners.into_iter().fold(0.0, f64::max).min(reach[1]);
        // An edge touches a circle at the foot of the perpendicular from the centre, if it has one.
        let foot = |edge: f64, [low, high]: [f64; 2]| (low < 0.0 && high > 0.0 && edge != 0.0).then_some(edge.abs());
        let feet = [foot(x0, [y0, y1]), foot(x1, [y0, y1]), foot(y0, [x0, x1]), foot(y1, [x0, x1])];
        let mut spans = Vec::new();
        if nearest < farthest {
            let mut radii: Vec<f64> = corners.into_iter().chain(feet.into_iter().flatten()).filter(|r| (nearest..farthest).contains(r)).collect();
            radii.extend(breaks.into_iter().skip_while(|&r| r <= nearest).take_while(|&r| r < farthest));
            radii.extend([nearest, farthest]);
            radii.sort_by(f64::total_cmp);
            radii.dedup();
            spans.extend(radii.windows(2).map(|pair| Span { from: pair[0], to: pair[1], opens: feet.contains(&Some(pair[0])) }));
        }
        Region { layers, square, spans, spacing }
    }

    /// The integral over the region to within a small factor: the scale errors are judged against.
    fn rough(&self) -> Contents {
        let mut sum = Contents::default();
        for span in &self.spans {
            for (u, w) in GAUSS_LEGENDRE_4 {
                sum.add_scaled(self.circle(*span, 0.5 * (1.0 + u), None).integral, 0.5 * w);
            }
        }
        sum
    }

    /// The integral over the region, each radial panel settled to `SAMPLE_TOLERANCE` of the mean
    /// density `scale`, or of its own where that is larger.
    fn integral(&self, scale: Contents) -> Contents {
        self.spans.iter().fold(Contents::default(), |sum, &span| {
            let whole = self.panel(span, 0.0, 1.0, scale);
            sum + self.refine(span, 0.0, 1.0, whole, scale, 0).integral
        })
    }

    fn refine(&self, span: Span, a: f64, b: f64, whole: Part, scale: Contents, depth: u32) -> Part {
        let mid = 0.5 * (a + b);
        let (low, high) = (self.panel(span, a, mid, scale), self.panel(span, mid, b, scale));
        let mut halves = low;
        halves.add_scaled(high, 1.0);
        if depth >= PANEL_MAX_DEPTH || halves.settles(&whole, scale, SAMPLE_TOLERANCE) {
            return halves;
        }
        let mut sum = self.refine(span, a, mid, low, scale, depth + 1);
        sum.add_scaled(self.refine(span, mid, b, high, scale, depth + 1), 1.0);
        sum
    }

    /// The span's part with s ∈ [a, b], by 8-point Gauss–Legendre.
    fn panel(&self, span: Span, a: f64, b: f64, scale: Contents) -> Part {
        let half = 0.5 * (b - a);
        let mut sum = Part::default();
        for (u, w) in GAUSS_LEGENDRE_8 {
            sum.add_scaled(self.circle(span, a + half * (1.0 + u), Some(scale)), w * half);
        }
        sum
    }

    /// The integrand in s: R dR/ds times the integral over azimuth inside the square. Without a
    /// `scale` the first rule on each arc is taken as it is.
    fn circle(&self, span: Span, s: f64, scale: Option<Contents>) -> Part {
        let (radius, slope) = span.at(s);
        let circle = self.layers.circle(radius);
        let density = |phi: f64| {
            let at = [radius * cos(phi), radius * sin(phi)];
            self.layers.density(&circle, phi, at)
        };
        let mut sum = Contents::default();
        let mut angle = 0.0;
        for (start, length) in arcs(self.square, radius) {
            angle += length;
            let steps = length * (radius / self.spacing.pc).min(self.spacing.most / TAU);
            let arc = if length == TAU {
                whole_circle(&density, steps, scale)
            } else {
                arc_pieces(&density, start, length, steps, scale)
            };
            sum = sum + arc;
        }
        if angle > 0.0 {
            sum.add_scaled(self.layers.even(radius), angle);
        }
        Part { integral: sum * (radius * slope), area: angle * radius * slope }
    }
}

/// The arcs (start, length) of the circle of `radius` about the origin inside `[x₀, x₁, y₀, y₁]`.
fn arcs([x0, x1, y0, y1]: [f64; 4], radius: f64) -> impl Iterator<Item = (f64, f64)> {
    // The half-chord a line at distance d cuts, without cancellation near tangency.
    let chord = |d: f64| sqrt((radius - d) * (radius + d));
    let mut crossings = [f64::INFINITY; 8];
    let mut count = 0;
    let mut cross = |angle: f64| {
        crossings[count] = if angle > PI { angle - TAU } else { angle };
        count += 1;
    };
    for x in [x0, x1] {
        if x.abs() < radius {
            let angle = atan2(chord(x), x);
            cross(angle);
            cross(-angle);
        }
    }
    for y in [y0, y1] {
        if y.abs() < radius {
            let angle = atan2(y, chord(y));
            cross(angle);
            cross(PI - angle);
        }
    }
    crossings.sort_by(f64::total_cmp);
    let inside = move |phi: f64| {
        let (x, y) = (radius * cos(phi), radius * sin(phi));
        x0 < x && x < x1 && y0 < y && y < y1
    };
    (0..count.max(1)).filter_map(move |k| {
        if count == 0 {
            return inside(0.0).then_some((0.0, TAU));
        }
        let start = crossings[k];
        let end = if k + 1 < count { crossings[k + 1] } else { crossings[0] + TAU };
        (end > start && inside(0.5 * (start + end))).then_some((start, end - start))
    })
}

/// ∫ f dφ around a whole circle: the trapezoid rule from at least `steps` points, doubled until settled.
fn whole_circle(f: &impl Fn(f64) -> Contents, steps: f64, scale: Option<Contents>) -> Contents {
    if steps > 0.5 * CIRCLE_MAX_POINTS as f64 {
        return arc_pieces(f, 0.0, TAU, steps, scale);
    }
    let mut n = 16;
    while (n as f64) < steps {
        n *= 2;
    }
    let sum = |n: usize, offset: f64| (0..n).fold(Contents::default(), |sum, k| sum + f(TAU * (k as f64 + offset) / n as f64));
    let mut total = sum(n, 0.0);
    let Some(scale) = scale else {
        return total * (TAU / n as f64);
    };
    loop {
        let coarse = total * (TAU / n as f64);
        total = total + sum(n, 0.5);
        n *= 2;
        let fine = total * (TAU / n as f64);
        if fine.settles(&coarse, &(scale * TAU), ARC_TOLERANCE) {
            return fine;
        }
        if n >= CIRCLE_MAX_POINTS {
            return arc_pieces(f, 0.0, TAU, steps, Some(scale));
        }
    }
}

/// ∫ f dφ over the arc from `start`, in equal pieces of at most 8 `steps`.
fn arc_pieces(f: &impl Fn(f64) -> Contents, start: f64, length: f64, steps: f64, scale: Option<Contents>) -> Contents {
    let pieces = ceil(steps / 8.0).max(1.0);
    let step = length / pieces;
    (0..pieces as usize).fold(Contents::default(), |sum, k| sum + partial_arc(f, start + step * k as f64, step, scale))
}

/// ∫ f dφ over the arc from `start`, by Gauss–Legendre at 8, 16 and 32 points, then in halves.
fn partial_arc(f: &impl Fn(f64) -> Contents, start: f64, length: f64, scale: Option<Contents>) -> Contents {
    let coarse = gauss_arc(f, start, length, &GAUSS_LEGENDRE_8);
    match scale {
        None => coarse,
        Some(scale) => refine_arc(f, start, length, coarse, scale, 0),
    }
}

fn refine_arc(f: &impl Fn(f64) -> Contents, start: f64, length: f64, coarse: Contents, scale: Contents, depth: u32) -> Contents {
    static RULE_16: OnceLock<[(f64, f64); 16]> = OnceLock::new();
    static RULE_32: OnceLock<[(f64, f64); 32]> = OnceLock::new();
    let (rule_16, rule_32) = (RULE_16.get_or_init(gauss_legendre), RULE_32.get_or_init(gauss_legendre));
    let scale_here = scale * length;
    let fine = gauss_arc(f, start, length, rule_16);
    if fine.settles(&coarse, &scale_here, ARC_TOLERANCE) {
        return fine;
    }
    let finest = gauss_arc(f, start, length, rule_32);
    if depth >= ARC_MAX_DEPTH || finest.settles(&fine, &scale_here, ARC_TOLERANCE) {
        return finest;
    }
    let half = 0.5 * length;
    let piece = |start: f64| refine_arc(f, start, half, gauss_arc(f, start, half, &GAUSS_LEGENDRE_8), scale, depth + 1);
    piece(start) + piece(start + half)
}

fn gauss_arc(f: &impl Fn(f64) -> Contents, start: f64, length: f64, rule: &[(f64, f64)]) -> Contents {
    let half = 0.5 * length;
    let mut sum = Contents::default();
    for &(u, w) in rule {
        sum.add_scaled(f(start + half * (1.0 + u)), w * half);
    }
    sum
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::medium::Medium;

    /// The mean by 8×8-point Gauss–Legendre on a fixed grid of `cells`² squares: the layers as point
    /// queries see them, with no polar coordinates, split into parts or adaptivity.
    fn grid_mean(medium: &Medium, arm_scale: f64, [x0, x1, y0, y1]: [f64; 4], low: f64, high: f64, cells: usize) -> Contents {
        let (dx, dy) = ((x1 - x0) / cells as f64, (y1 - y0) / cells as f64);
        let mut sum = Contents::default();
        for i in 0..cells * cells {
            let (cx, cy) = (x0 + dx * (i / cells) as f64, y0 + dy * (i % cells) as f64);
            for (u, wu) in GAUSS_LEGENDRE_8 {
                for (v, wv) in GAUSS_LEGENDRE_8 {
                    let (x, y) = (cx + 0.5 * dx * (1.0 + u), cy + 0.5 * dy * (1.0 + v));
                    sum.add_scaled(Contents::vertical_mean(x, y, low, high, medium.midplane_pc(x, y), arm_scale), 0.25 * wu * wv);
                }
            }
        }
        sum * (1.0 / (cells * cells) as f64)
    }

    #[test]
    fn a_polar_mean_is_the_mean_of_the_layers_as_points_see_them() {
        let medium = Medium::new(42);
        let arm_scale = 0.8;
        // The Sun off centre with its fades cut by an edge; the Sun's fades whole; the bar region with the
        // central zone, both lanes and both 3-kpc arms cut; the complexes' fade at 22–24 kpc; and
        // the arms' outer end, sliced through the warped layer. Cells are ~50 pc, or 100 pc where nothing is sharper.
        for ([x, y], side, low, high, cells) in [
            ([8900.0, 700.0], 1600.0, -300.0, 500.0, 40),
            ([SOLAR_RADIUS_PC, 0.0], 3200.0, -1600.0, 1600.0, 64),
            ([1500.0, 900.0], 4800.0, 0.0, 2400.0, 96),
            ([-16_000.0, 16_000.0], 3000.0, 0.0, 3000.0, 30),
            ([0.0, 18_000.0], 3000.0, 500.0, 1500.0, 30),
        ] {
            let half = 0.5 * side;
            let square = [x - half, x + half, y - half, y + half];
            let polar = mean(&medium.ripples, arm_scale, square, low, high);
            let grid = grid_mean(&medium, arm_scale, square, low, high, cells);
            for (k, (p, g)) in polar.values().zip(grid.values()).enumerate() {
                assert!((p - g).abs() <= 1e-10 * g.abs(), "value {k} at ({x}, {y}), side {side}: {p:e} against {g:e}");
            }
        }
    }

    #[test]
    fn arcs_cover_exactly_the_part_of_each_circle_inside_the_square() {
        let quarter = std::f64::consts::FRAC_PI_2;
        let total = |square, radius| arcs(square, radius).map(|(_, length)| length).sum::<f64>();
        // Whole circles, none, and halves and quarters about an edge and a corner.
        assert_eq!(total([-2.0, 3.0, -2.0, 2.0], 1.0), TAU);
        assert_eq!(total([-1.0, 1.0, -1.0, 1.0], 1.5), 0.0);
        assert!((total([0.0, 4.0, -2.0, 2.0], 1.0) - 2.0 * quarter).abs() < 1e-15);
        assert!((total([0.0, 4.0, 0.0, 4.0], 1.0) - quarter).abs() < 1e-15);
        // Four arcs, one across each corner of a centred square.
        assert_eq!(arcs([-1.0, 1.0, -1.0, 1.0], 1.2).count(), 4);
        // Over all radii the arcs sweep out the square's area.
        let square = [-0.4, 1.7, 0.3, 2.4];
        let n = 20_000;
        let step = 3.0 / n as f64;
        let area: f64 = (0..n).map(|k| (k as f64 + 0.5) * step).map(|r| r * total(square, r) * step).sum();
        assert!((area - 2.1 * 2.1).abs() < 1e-5, "{area}");
    }
}
