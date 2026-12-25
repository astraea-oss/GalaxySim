//! **Turbulent structure** (#46, ADR 0004): every sphere of cloud gas is a hierarchy of clumps.
//!
//! A clump of radius R and mass M keeps `1 − f` of its mass in its own `(1 − r²/R²)²` profile and
//! hands `f` to five child clumps of radius R/2 lying wholly inside it, each splitting the same way,
//! down to the phase's floor; a clump whose children would be smaller than the floor is a leaf and
//! keeps all of its mass, so the gas is smooth below the floor. Five children at half the size is a
//! fractal of dimension log₂ 5 = 2.32, the dimension of the molecular and atomic interstellar
//! medium (Elmegreen & Falgarone 1996, ApJ 471, 816: D = 2.3 ± 0.3).
//!
//! Children take relative masses m (Σ m = 1), so each level carries Σ (f m)² of the power of the one
//! above at twice its wavenumber: the 3D density power spectrum is P ∝ k^{−β} with
//! 2^{−β} = f² ⟨Σ m²⟩, and each phase's `f = √(2^{−β} / ⟨Σ m²⟩)` sets its measured spectrum (see
//! [`shape`]). ⟨Σ m²⟩ is 1/N only for equal masses; the children's scatter below raises it to 0.238,
//! and leaving that out makes the spectrum 0.25 too shallow.
//! The mass spectrum of the clumps that follows, dN/dM ∝ M^{−α} with α = 1 + log₂ N / log₂(N/f),
//! is 1.93 in molecular gas, inside the 1.6–1.9 of clump decompositions (Stutzki et al. 1998, A&A
//! 336, 697, who derive the same β–α relation).
//!
//! Children's masses scatter lognormally about the mean, which with the profiles sets the density
//! PDF; scored in `gx_stats` against the column-density PDFs of the turbulence research note.
//!
//! Every integral is exact: a box wholly containing a clump holds its whole mass without opening
//! it, a box missing it holds none, and only clumps a box face or line crosses are opened, each
//! contributing its own profile's closed-form integral. Cost grows with the number of clumps the
//! query's surface crosses (~(R/r_floor)^{D−1} per cloud cut), never with the volume.
//!
//! Children are drawn from the parent's key alone (galaxy seed, cloud identity, phase and path), so
//! any clump is the same whichever query opens it and in whatever order (ADR 0004/0005).

use super::{Bounds3, CloudRecord};
use crate::medium::Phase;
use std::f64::consts::PI;

/// √3: four uniforms sum to variance 1/3.
const SQRT_3: f64 = 1.732_050_807_568_877_2;

/// Children per clump; their radius is half their parent's.
const CHILDREN: usize = 5;

/// How one phase's clumps split.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(in crate::medium) struct Shape {
    /// Share f of a clump's mass handed to its children.
    pub share: f64,
    /// A clump splits only if its children's radius is at least this (pc).
    pub floor_radius_pc: f64,
    /// Lognormal scatter (natural log) of the children's masses about their mean.
    pub spread: f64,
}

/// Each phase's split, `f = √(2^{−β} / ⟨Σ m²⟩)` from its 3D density power spectrum P ∝ k^{−β}
/// (⟨Σ m²⟩ = 0.238436, see the module's documentation):
/// - **molecular gas**: β = 2.7, the projected spectrum of the Polaris Flare from 0.01 to 8 pc
///   (Miville-Deschênes et al. 2010, γ = −2.7 ± 0.1; Stutzki et al. 1998's −2.8 in CO), f = 0.877;
///   floor 0.1 pc across (#11, ADR 0004). This share is still the one for equal masses,
///   √(5 · 2^{−β}), and gives β = 2.45; the children's scatter asks for 0.8034 (left to #47, which
///   reworks the clouds' interiors).
/// - **cold atomic gas**: β = 3.6, diffuse 21 cm emission (Miville-Deschênes et al. 2003, as quoted
///   by Miville-Deschênes et al. 2007: −3.6 ± 0.2), f = 0.588; floor 0.5 pc across, the sonic scale
///   at 80 K (c_s = 0.72 km s⁻¹ against δv = 0.9 km s⁻¹ (ℓ/pc)^0.56, Heyer & Brunt 2004, gives
///   0.67 pc), below which the gas is subsonic and smooth.
/// - **warm atomic gas**: β = 4.0, velocity-integrated Galactic-plane H I from 6 to 130 pc (Dickey
///   et al. 2001), f = 0.512; floor 6 pc across, the smallest scale of that spectrum. Its sonic
///   scale (c_s ≈ 8 km s⁻¹: ~50 pc) is no floor: the measured power law runs straight through it.
/// - **warm ionised gas**: β = 11/3, the Kolmogorov electron-density spectrum (Armstrong, Rickett &
///   Spangler 1995, as quoted by Chepurnov & Lazarian 2010), f = 0.575; floor 3.2 pc across, the
///   10¹⁷ m to which that spectrum is measured unbroken from far smaller scales.
/// - **hot disc gas** and **hot halo gas** do not split: they are subsonic, and no density PDF or
///   spectrum has been measured for them (the research note's §4–5).
pub(in crate::medium) fn shape(phase: Phase) -> Shape {
    match phase {
        Phase::Molecular => Shape { share: 0.877_192, floor_radius_pc: 0.05, spread: MASS_SPREAD },
        Phase::ColdAtomic => Shape { share: 0.588_112, floor_radius_pc: 0.25, spread: MASS_SPREAD },
        Phase::WarmAtomic => Shape { share: 0.511_981, floor_radius_pc: 3.0, spread: MASS_SPREAD },
        Phase::WarmIonised => Shape { share: 0.574_679, floor_radius_pc: 1.6, spread: MASS_SPREAD },
        Phase::HotDisc | Phase::HotHalo => Shape { share: 0.0, floor_radius_pc: f64::INFINITY, spread: 0.0 },
    }
}

/// ⟨Σ m²⟩ of the relative masses m (Σ m = 1) of a clump's five children: 1/5 for equal masses, more
/// with their lognormal scatter [`MASS_SPREAD`] (checked in the tests below).
#[cfg(test)]
const SQUARE_SHARE: f64 = 0.238_436;

/// Lognormal scatter of sibling clump masses.
const MASS_SPREAD: f64 = 0.5;

/// One clump: its own profile (`own`, carrying the mass it keeps) and everything inside it.
#[derive(Clone, Copy)]
struct Clump {
    own: CloudRecord,
    /// ∫ n_H dV of the clump and all its descendants (cm⁻³ pc³).
    total: f64,
    key: u64,
    split: bool,
}

fn mix(a: u64, b: u64) -> u64 {
    let mut z = a ^ b.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

impl Clump {
    fn root(seed: u64, record: &CloudRecord) -> Clump {
        let key = mix(mix(seed, record.id.as_u64()), record.phase as u64 + 1);
        Clump::new(*record, record.total_h_vol, key)
    }

    fn new(record: CloudRecord, total: f64, key: u64) -> Clump {
        let shape = shape(record.phase);
        let split = 0.5 * record.radius_pc >= shape.floor_radius_pc;
        let keep = if split { 1.0 - shape.share } else { 1.0 };
        let own = CloudRecord { total_h_vol: total * keep, central_n_h: record.central_n_h * keep * total / record.total_h_vol, ..record };
        Clump { own, total, key, split }
    }

    fn children(&self) -> [Clump; CHILDREN] {
        let shape = shape(self.own.phase);
        let radius = 0.5 * self.own.radius_pc;
        let c = self.own.centre_pc;
        let (draws, weights) = draw_children(self.key, shape.spread);
        let r3 = radius * radius * radius;
        let given = shape.share * self.total;
        std::array::from_fn(|i| {
            let (offset, weight) = draws[i];
            let total = given * weight / weights;
            let record = CloudRecord {
                centre_pc: [c[0] + radius * offset[0], c[1] + radius * offset[1], c[2] + radius * offset[2]],
                radius_pc: radius,
                inv_r2: 1.0 / (radius * radius),
                total_h_vol: total,
                central_n_h: total * (105.0 / (32.0 * PI * r3)),
                ..self.own
            };
            Clump::new(record, total, mix(self.key, i as u64 + 1))
        })
    }
}

/// Each child's offset from its parent's centre, in units of its own radius (half the parent's), and
/// its relative mass; and the sum of the masses.
type Draws = ([([f64; 3], f64); CHILDREN], f64);

/// The next state of the random stream each clump's key starts.
#[inline]
fn next_state(state: u64) -> u64 {
    mix(state, 0x5851_F42D_4C95_7F2D)
}

/// The children of the clump with this key.
fn draw_children(key: u64, spread: f64) -> Draws {
    let mut state = key;
    draw_from(spread, || {
        state = next_state(state);
        state
    })
}

/// How many clumps [`draw_children_together`] draws for.
const TOGETHER: usize = 4;
/// Stream states computed ahead for each: five children take 49 on average, and 56 or fewer 4 times in 5.
const STATES_AHEAD: usize = 56;

/// [`draw_children`] for several clumps at once, giving the same draws. A stream is a chain, each state
/// hashed from the last, so one stream leaves the processor waiting on it; streams are independent, so
/// stepping several together takes little longer than one.
fn draw_children_together(keys: [u64; TOGETHER], spread: f64) -> [Draws; TOGETHER] {
    // One row per stream: with one per step the compiler vectorises the 64-bit multiplications, which
    // baseline x86-64 only has as a slow emulation.
    let mut ahead = [[0_u64; STATES_AHEAD]; TOGETHER];
    let mut states = keys;
    for step in 0..STATES_AHEAD {
        for (state, row) in states.iter_mut().zip(&mut ahead) {
            *state = next_state(*state);
            row[step] = *state;
        }
    }
    std::array::from_fn(|k| {
        let mut row = ahead[k].iter();
        let mut state = states[k];
        draw_from(spread, || {
            row.next().copied().unwrap_or_else(|| {
                state = next_state(state);
                state
            })
        })
    })
}

/// `libm::exp`, bit for bit, for the small arguments (|x| < 2) of the children's masses: the same
/// reduction by a multiple of ln 2 and the same rational approximation, but without its branches on
/// the size of `x`, which random masses mispredict about as often as not.
#[inline]
fn weight_exp(x: f64) -> f64 {
    const LN2_HIGH: f64 = 0.693_147_180_369_123_8;
    const LN2_LOW: f64 = 1.908_214_929_270_587_7e-10;
    const P: [f64; 5] = [
        0.166_666_666_666_666_02,
        -0.002_777_777_777_701_559_3,
        6.613_756_321_437_934e-5,
        -1.653_390_220_546_525_2e-6,
        4.138_136_797_057_238_5e-8,
    ];
    // Adding 1.5 × 2⁵² rounds to the nearest integer.
    const ROUND: f64 = 6_755_399_441_055_744.0;
    let k = (std::f64::consts::LOG2_E * x + ROUND) - ROUND;
    let (high, low) = (x - k * LN2_HIGH, k * LN2_LOW);
    let r = high - low;
    let r2 = r * r;
    let c = r - r2 * (P[0] + r2 * (P[1] + r2 * (P[2] + r2 * (P[3] + r2 * P[4]))));
    let y = 1.0 + (r * c / (2.0 - c) - low + high);
    y * f64::from_bits(((1023 + k as i64) as u64) << 52)
}

#[inline]
fn draw_from(spread: f64, mut next: impl FnMut() -> u64) -> Draws {
    // The top 53 bits as a fraction of 2⁵³ (they fit an i64, which converts faster).
    let mut uniform = || (next() >> 11) as i64 as f64 * (1.0 / (1u64 << 53) as f64);
    let mut draws = [([0.0; 3], 0.0); CHILDREN];
    let mut weights = 0.0;
    for draw in &mut draws {
        // Uniform in the ball of radius R/2 about the parent's centre, by rejection from its cube.
        let offset = loop {
            let v = [2.0 * uniform() - 1.0, 2.0 * uniform() - 1.0, 2.0 * uniform() - 1.0];
            if v[0] * v[0] + v[1] * v[1] + v[2] * v[2] <= 1.0 {
                break v;
            }
        };
        // A unit normal deviate by Irwin–Hall: the sum of four uniforms, centred and scaled.
        let normal = (uniform() + uniform() + uniform() + uniform() - 2.0) * SQRT_3;
        let weight = weight_exp(spread * normal);
        *draw = (offset, weight);
        weights += weight;
    }
    (draws, weights)
}

/// Hydrogen density (cm⁻³) of a sphere of cloud gas and its sub-clumps at `p`.
pub(super) fn density(seed: u64, record: &CloudRecord, p: [f64; 3]) -> f64 {
    clump_density(&Clump::root(seed, record), p)
}

fn clump_density(clump: &Clump, p: [f64; 3]) -> f64 {
    let own = clump.own.density_at(p);
    if own <= 0.0 || !clump.split {
        return own;
    }
    own + clump.children().iter().map(|child| clump_density(child, p)).sum::<f64>()
}

/// ∫ n_H ds (cm⁻³ pc) of a sphere of cloud gas and its sub-clumps along `from + s·dir`, s ∈ [0, length].
pub(super) fn chord(seed: u64, record: &CloudRecord, from: [f64; 3], dir: [f64; 3], length: f64) -> f64 {
    clump_chord(&Clump::root(seed, record), from, dir, length)
}

fn clump_chord(clump: &Clump, from: [f64; 3], dir: [f64; 3], length: f64) -> f64 {
    let own = clump.own.chord_integral(from, dir, length);
    if own <= 0.0 || !clump.split {
        return own;
    }
    own + clump.children().iter().map(|child| clump_chord(child, from, dir, length)).sum::<f64>()
}

/// ∫ n_H dV (cm⁻³ pc³) of a sphere of cloud gas and its sub-clumps over `bounds`.
pub(super) fn box_integral(seed: u64, record: &CloudRecord, bounds: Bounds3) -> f64 {
    clump_box(&Clump::root(seed, record), bounds)
}

fn clump_box(clump: &Clump, bounds: Bounds3) -> f64 {
    let (c, r) = (clump.own.centre_pc, clump.own.radius_pc);
    let axes = [bounds.x, bounds.y, bounds.z];
    let mut cuts = 0;
    let mut cut = (0, 0.0, true);
    for (i, [lo, hi]) in axes.into_iter().enumerate() {
        if hi <= c[i] - r || lo >= c[i] + r {
            return 0.0;
        }
        if lo > c[i] - r {
            cuts += 1;
            cut = (i, lo, false);
        }
        if hi < c[i] + r {
            cuts += 1;
            cut = (i, hi, true);
        }
    }
    if cuts == 0 {
        return clump.total;
    }
    if cuts == 1 {
        let (axis, at, below) = cut;
        return Face { axis, at, below, shape: shape(clump.own.phase) }.integral(CutClump { key: clump.key, centre: c[axis], radius: r, total: clump.total });
    }
    let own = if let Some(mean) = inside_mean(&clump.own, bounds) {
        // The box lies wholly inside the clump: integrate the polynomial about the box's centre.
        mean * (bounds.x[1] - bounds.x[0]) * (bounds.y[1] - bounds.y[0]) * (bounds.z[1] - bounds.z[0])
    } else {
        clump.own.box_integral(bounds)
    };
    if !clump.split {
        return own;
    }
    own + clump.children().iter().map(|child| clump_box(child, bounds)).sum::<f64>()
}

/// The one face of a box that crosses a clump: the plane `at` along `axis`, the box `below` it or above.
/// Everything inside the clump is then cut by that plane or by nothing, so only the coordinate along
/// the axis matters. Most of the clumps a large box opens are cut like this.
struct Face {
    axis: usize,
    at: f64,
    below: bool,
    shape: Shape,
}

/// A clump a [`Face`] crosses, with its centre along the face's axis.
#[derive(Clone, Copy)]
struct CutClump {
    key: u64,
    centre: f64,
    radius: f64,
    /// ∫ n_H dV of the clump and all its descendants (cm⁻³ pc³).
    total: f64,
}

impl Face {
    /// ∫ n_H dV on the box's side of the face of a clump it crosses and all its descendants. The
    /// clumps are opened in an order fixed by the hierarchy alone, so the sum is always the same.
    fn integral(&self, root: CutClump) -> f64 {
        let mut sum = 0.0;
        let mut open = Vec::with_capacity(64);
        self.add(root, &mut sum, &mut open);
        loop {
            if let Some(together) = open.last_chunk::<TOGETHER>().copied() {
                open.truncate(open.len() - TOGETHER);
                let draws = draw_children_together(together.map(|clump| clump.key), self.shape.spread);
                for (clump, draws) in together.iter().zip(&draws) {
                    self.add_children(clump, draws, &mut sum, &mut open);
                }
            } else if let Some(clump) = open.pop() {
                self.add_children(&clump, &draw_children(clump.key, self.shape.spread), &mut sum, &mut open);
            } else {
                return sum;
            }
        }
    }

    /// Adds a cut clump's own profile to `sum`, and the clump to `open` if it has children.
    fn add(&self, clump: CutClump, sum: &mut f64, open: &mut Vec<CutClump>) {
        // The mass on one side of a plane is a polynomial.
        let fraction = half_space_fraction((self.at - clump.centre) / clump.radius);
        let side = clump.total * if self.below { fraction } else { 1.0 - fraction };
        if 0.5 * clump.radius >= self.shape.floor_radius_pc {
            *sum += (1.0 - self.shape.share) * side;
            open.push(clump);
        } else {
            *sum += side;
        }
    }

    fn add_children(&self, clump: &CutClump, (draws, weights): &Draws, sum: &mut f64, open: &mut Vec<CutClump>) {
        let radius = 0.5 * clump.radius;
        let given = self.shape.share * clump.total;
        for (i, (offset, weight)) in draws.iter().enumerate() {
            let centre = clump.centre + radius * offset[self.axis];
            let total = given * weight / weights;
            // How far the child's centre is on the box's side of the face.
            let inside = if self.below { self.at - centre } else { centre - self.at };
            if inside >= radius {
                *sum += total;
            } else if inside > -radius {
                self.add(CutClump { key: mix(clump.key, i as u64 + 1), centre, radius, total }, sum, open);
            }
        }
    }
}

/// Mean density over `bounds` when every corner lies inside the sphere, where the profile is the
/// polynomial c(1 − |b + q|²/R²)² of the offset q from the box's centre b: its odd moments vanish,
/// leaving ⟨q_i²⟩ = h_i²/3 and ⟨q_i⁴⟩ = h_i⁴/5. Exact, and free of the cancellation that differencing
/// antiderivatives at the clump's scale suffers on a box far smaller than the clump.
fn inside_mean(sphere: &CloudRecord, bounds: Bounds3) -> Option<f64> {
    let axes = [bounds.x, bounds.y, bounds.z];
    let b = std::array::from_fn::<f64, 3, _>(|i| 0.5 * (axes[i][0] + axes[i][1]) - sphere.centre_pc[i]);
    let h = std::array::from_fn::<f64, 3, _>(|i| 0.5 * (axes[i][1] - axes[i][0]));
    let far: f64 = (0..3).map(|i| (b[i].abs() + h[i]) * (b[i].abs() + h[i])).sum();
    if far >= sphere.radius_pc * sphere.radius_pc {
        return None;
    }
    let inv_r2 = sphere.inv_r2;
    let a = 1.0 - (b[0] * b[0] + b[1] * b[1] + b[2] * b[2]) * inv_r2;
    let q2: [f64; 3] = h.map(|h| h * h / 3.0);
    let sum_q2 = q2[0] + q2[1] + q2[2];
    let bq2: f64 = (0..3).map(|i| b[i] * b[i] * q2[i]).sum();
    let q4: f64 = h.iter().map(|h| h * h * h * h / 5.0).sum::<f64>() + 2.0 * (q2[0] * q2[1] + q2[1] * q2[2] + q2[0] * q2[2]);
    Some(sphere.central_n_h * (a * a - 2.0 * a * sum_q2 * inv_r2 + (4.0 * bq2 + q4) * inv_r2 * inv_r2))
}

/// Share of a `(1 − r²/R²)²` sphere's mass with coordinate below `v·R` along an axis: the slab at v
/// holds a disc of mass ∝ (1 − v²)³, so the share is (35/32) ∫₋₁^v (1 − u²)³ du.
fn half_space_fraction(v: f64) -> f64 {
    let v = v.clamp(-1.0, 1.0);
    let v2 = v * v;
    (35.0 / 32.0) * (v * (1.0 - v2 * (1.0 - v2 * (0.6 - v2 / 7.0))) + 16.0 / 35.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use libm::pow;

    /// The relative masses' ⟨Σ m²⟩ (Σ m = 1) over many clumps' children.
    fn mean_square_share() -> f64 {
        let clumps = 200_000;
        (0..clumps)
            .map(|key| {
                let (draws, weights) = draw_children(mix(key, 46), MASS_SPREAD);
                draws.iter().map(|(_, w)| (w / weights) * (w / weights)).sum::<f64>()
            })
            .sum::<f64>()
            / clumps as f64
    }

    #[test]
    fn each_diffuse_phase_s_share_gives_its_spectral_index_with_unequal_children() {
        // A level's clumps carry ⟨Σ (f m)²⟩ of their parents' power at twice the wavenumber.
        let square = mean_square_share();
        assert!((square / SQUARE_SHARE - 1.0).abs() < 1e-3, "{square}");
        for (phase, beta) in [(Phase::ColdAtomic, 3.6), (Phase::WarmAtomic, 4.0), (Phase::WarmIonised, 11.0 / 3.0)] {
            let share = shape(phase).share;
            let index = -libm::log2(share * share * square);
            assert!((index - beta).abs() < 0.005, "{phase:?}: {index} against {beta}");
        }
    }

    #[test]
    fn the_children_s_mass_exponential_is_libm_s_bit_for_bit() {
        // Every spread × Irwin–Hall deviate lies within ±√3.
        for k in -200_000..=200_000 {
            let x = SQRT_3 * k as f64 / 200_000.0;
            assert_eq!(weight_exp(x).to_bits(), libm::exp(x).to_bits(), "{x}");
        }
    }

    #[test]
    fn children_drawn_together_are_the_children_drawn_alone() {
        for first in 0..500 {
            let keys = [0, 1, 2, 3].map(|k| mix(first, k));
            for (key, together) in keys.into_iter().zip(draw_children_together(keys, MASS_SPREAD)) {
                assert_eq!(together, draw_children(key, MASS_SPREAD));
            }
        }
    }

    #[test]
    fn a_face_s_two_sides_hold_a_clump_and_agree_with_opening_it_child_by_child() {
        let id = crate::medium::clouds::MolecularCloudId(7);
        let root = Clump::root(42, &CloudRecord::new(id, Phase::WarmAtomic, [10.0, -4.0, 2.0], 256.0, 9000.0));
        // Every clump's own share by the plane polynomial, recursively.
        fn open(clump: &Clump, axis: usize, at: f64) -> f64 {
            let below = clump.own.total_h_vol * half_space_fraction((at - clump.own.centre_pc[axis]) / clump.own.radius_pc);
            below + if clump.split { clump.children().iter().map(|child| open(child, axis, at)).sum::<f64>() } else { 0.0 }
        }
        for axis in 0..3 {
            for offset in [-250.0, -90.0, 3.0, 41.0, 200.0] {
                let at = root.own.centre_pc[axis] + offset;
                let side = |below| {
                    let cut = CutClump { key: root.key, centre: root.own.centre_pc[axis], radius: root.own.radius_pc, total: root.total };
                    Face { axis, at, below, shape: shape(Phase::WarmAtomic) }.integral(cut)
                };
                assert!((side(true) + side(false) - root.total).abs() < 1e-13 * root.total);
                assert!((side(true) - open(&root, axis, at)).abs() < 1e-13 * root.total);
            }
        }
    }

    #[test]
    fn a_box_inside_a_clump_holds_the_polynomial_s_integral() {
        let id = crate::medium::clouds::MolecularCloudId(1);
        let sphere = CloudRecord::new(id, Phase::Molecular, [10.0, -4.0, 2.0], 5.0, 1000.0);
        let bounds = Bounds3 { x: [11.0, 12.5], y: [-5.0, -3.2], z: [0.5, 2.7] };
        let mean = inside_mean(&sphere, bounds).unwrap();
        // Against a 40³-point midpoint sum of the profile.
        let n = 400;
        let mut sum = 0.0;
        for i in 0..n {
            for j in 0..n {
                for k in 0..n / 10 {
                    let p = [11.0 + 1.5 * (i as f64 + 0.5) / n as f64, -5.0 + 1.8 * (j as f64 + 0.5) / n as f64, 0.5 + 2.2 * (k as f64 + 0.5) / (n / 10) as f64];
                    sum += sphere.density_at(p);
                }
            }
        }
        let reference = sum / (n * n * (n / 10)) as f64;
        assert!((mean / reference - 1.0).abs() < 1e-4, "{mean} vs {reference}");
        assert!((mean / (sphere.box_integral(bounds) / (1.5 * 1.8 * 2.2)) - 1.0).abs() < 1e-10);
    }

    #[test]
    fn the_half_space_share_runs_from_none_to_all_through_a_half() {
        assert!(half_space_fraction(-1.0).abs() < 1e-15);
        assert!((half_space_fraction(1.0) - 1.0).abs() < 1e-15);
        assert!((half_space_fraction(0.0) - 0.5).abs() < 1e-15);
        // Against Simpson's rule on the slab masses.
        let v = 0.37;
        let n = 2000;
        let h = (v + 1.0) / n as f64;
        let slab = |u: f64| pow(1.0 - u * u, 3.0);
        let s: f64 = (0..=n).map(|k| slab(-1.0 + h * k as f64) * if k == 0 || k == n { 1.0 } else if k % 2 == 1 { 4.0 } else { 2.0 }).sum::<f64>() * h / 3.0;
        assert!((half_space_fraction(v) - s * 35.0 / 32.0).abs() < 1e-12);
    }
}
