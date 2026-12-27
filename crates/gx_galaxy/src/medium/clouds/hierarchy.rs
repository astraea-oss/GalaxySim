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
//! The mass spectrum of the clumps that follows is dN/dM ∝ M^{−α} with α = 1 + log₂ N / log₂(N/f)
//! (Stutzki et al. 1998, A&A 336, 697, who derive the same β–α relation).
//!
//! A **molecular cloud** differs in two ways (#47). It first splits into 48 smaller clumps that fill
//! it evenly, whose own children follow the rule above, so its column-density PDF has a lognormal
//! body. And it hands a share of its mass, set by its star formation, past the turbulent clumps to
//! **filaments** and their **prestellar cores** ([`super::filaments`]), which make the PDF's tail.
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

use super::filaments::{self, DenseHit, FilamentId, HOST_RADIUS_PC, Thread};
use super::{Bounds3, CloudRecord};
use crate::medium::Phase;
use libm::{cos, exp, pow, sin, sqrt};
use std::f64::consts::PI;
use std::sync::OnceLock;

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

/// Each phase's split: `f = √(2^{−β} / ⟨Σ m²⟩)` from its 3D density power
/// spectrum P ∝ k^{−β} (⟨Σ m²⟩ = 0.238436, see the module's documentation):
/// - **molecular gas**: β = 2.8, the Polaris Flare in CO (Stutzki et al. 1998), which traces the
///   turbulent gas but little of the dense filaments: f = 0.776. Their **filaments**, narrower than
///   the clumps holding them, add the small-scale power that makes a quiescent cloud's dust column
///   spectrum −2.7 ± 0.1 (Miville-Deschênes et al. 2010).
///   Floor 0.1 pc across: the sonic scale at 10–15 K, where turbulence hands over to coherent
///   filaments and cores, which carry the structure on to 0.02 pc (ADR 0004).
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
///
/// > _Contradicts ADR-0004 (one structure floor of 0.1 pc), but worth reopening because cold atomic gas
/// > is subsonic below its 0.5 pc, and warm atomic gas's spectrum isn't measured below 6 pc: splitting
/// > them further would invent structure. Warm ionised gas is the weak case, since its spectrum is
/// > measured far below the 3.2 pc it stops at._
pub(in crate::medium) fn shape(phase: Phase) -> Shape {
    match phase {
        Phase::Molecular => Shape { share: 0.776_019, floor_radius_pc: 0.05, spread: MASS_SPREAD },
        // CO-dark gas splits as the catalogued clouds' envelopes do.
        Phase::ColdAtomic | Phase::CoDark => Shape { share: 0.588_112, floor_radius_pc: 0.25, spread: MASS_SPREAD },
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

/// A **molecular cloud** itself first splits into this many clumps, of this share of its radius,
/// spread evenly through it. Five clumps of half its size would leave it centrally condensed and full
/// of holes, with a flat column-density PDF; real clouds have a lognormal body about a plateau
/// (Kainulainen et al. 2009), since at their edge the column is still enough (A_V ≈ 1) to shield H₂.
const CLOUD_CHILDREN: usize = 48;
const CLOUD_CHILD_RATIO: f64 = 0.285;
/// Clumps' distances from the cloud's centre go as this power of a uniform deviate (1/3 fills a ball
/// evenly; less favours its outside, which makes up for the clumps' own overlap in the middle).
const CLOUD_RADIAL_POWER: f64 = 0.13;
/// Lognormal scatter of those clumps' masses.
const CLOUD_MASS_SPREAD: f64 = 0.27;
/// Share of its turbulent gas a molecular cloud, and each of its first clumps, keeps in its own
/// profile. A cloud's first clumps being mostly smooth sets the width of the PDF's body.
const CLOUD_KEEPS: f64 = 0.17;
const FIRST_CLUMP_KEEPS: f64 = 0.65;

/// Radius of a molecular cloud's clumps over their parent's, `level` splits below the cloud.
pub(super) fn child_ratio(level: u32) -> f64 {
    if level == 0 { CLOUD_CHILD_RATIO } else { 0.5 }
}

/// Where a molecular cloud's first clumps sit in it, before its random rotation: a golden spiral, in
/// units of the farthest any lies from its centre.
fn cloud_layout() -> &'static [[f64; 3]; CLOUD_CHILDREN] {
    static LAYOUT: OnceLock<[[f64; 3]; CLOUD_CHILDREN]> = OnceLock::new();
    LAYOUT.get_or_init(|| {
        let n = CLOUD_CHILDREN as f64;
        let golden_angle = PI * (3.0 - sqrt(5.0));
        std::array::from_fn(|i| {
            let k = i as f64;
            // Distances in a low-discrepancy order, so neighbours on the spiral differ.
            let u = (k * 0.618_033_988_749_895 + 0.5) % 1.0;
            let r = pow((u * (n - 0.5) + 0.25) / n, CLOUD_RADIAL_POWER);
            let z = 1.0 - (2.0 * k + 1.0) / n;
            let s = sqrt(1.0 - z * z);
            [r * s * cos(golden_angle * k), r * s * sin(golden_angle * k), r * z]
        })
    })
}

/// One clump: its own profile (`own`, carrying the mass it keeps) and everything inside it.
#[derive(Clone, Copy)]
struct Clump {
    own: CloudRecord,
    /// ∫ n_H dV of the clump and all its descendants (cm⁻³ pc³).
    total: f64,
    /// The part of `total` in **filaments** (zero below the clumps that hold them, and outside
    /// molecular clouds).
    filaments: f64,
    key: u64,
    split: bool,
    /// Splits above it, up to 2: a molecular cloud and its first clumps split in their own ways.
    level: u8,
    /// Its path of children from the cloud, for [`FilamentId`].
    path: u32,
}

pub(super) fn mix(a: u64, b: u64) -> u64 {
    let mut z = a ^ b.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

impl Clump {
    fn root(seed: u64, record: &CloudRecord) -> Clump {
        let key = mix(mix(seed, record.id.as_u64()), record.phase as u64 + 1);
        if record.phase != Phase::Molecular {
            return Clump::new(*record, record.total_h_vol, key);
        }
        Clump::molecular(*record, record.total_h_vol, record.stars.filament_share * record.total_h_vol, key, 0, 1)
    }

    fn new(record: CloudRecord, total: f64, key: u64) -> Clump {
        let shape = shape(record.phase);
        let split = 0.5 * record.radius_pc >= shape.floor_radius_pc;
        let keep = if split { 1.0 - shape.share } else { 1.0 };
        let own = CloudRecord { total_h_vol: total * keep, central_n_h: record.central_n_h * keep * total / record.total_h_vol, ..record };
        Clump { own, total, filaments: 0.0, key, split, level: 2, path: 0 }
    }

    /// A clump of a molecular cloud (`level` 0 is the cloud), whose `record` holds `total`.
    fn molecular(record: CloudRecord, total: f64, filaments: f64, key: u64, level: u8, path: u32) -> Clump {
        let split = child_ratio(level as u32) * record.radius_pc >= shape(Phase::Molecular).floor_radius_pc;
        let keep = match (split, level) {
            (false, _) => 1.0,
            (true, 0) => CLOUD_KEEPS,
            (true, 1) => FIRST_CLUMP_KEEPS,
            _ => 1.0 - shape(Phase::Molecular).share,
        };
        let own = CloudRecord { total_h_vol: (total - filaments) * keep, central_n_h: record.central_n_h * keep * ((total - filaments) / total), ..record };
        Clump { own, total, filaments, key, split, level, path }
    }

    /// Whether it splits as every clump of its phase does below it, with no filament in it.
    fn plain(&self) -> bool {
        self.level == 2 && self.filaments == 0.0
    }

    /// Whether this clump holds a filament itself, rather than its children.
    fn hosts(&self) -> bool {
        self.filaments > 0.0 && self.own.radius_pc < HOST_RADIUS_PC
    }

    /// The filament this clump holds, if any and if `reached` (see [`Thread::new`]).
    fn thread(&self, reached: impl Fn([f64; 3], f64, [f64; 3], f64) -> bool) -> Option<Thread> {
        if !self.hosts() {
            return None;
        }
        Thread::new(FilamentId { cloud: self.own.id, path: self.path }, self.key, &self.own, self.filaments, reached)
    }

    fn sphere(&self, centre_pc: [f64; 3], radius_pc: f64, total: f64) -> CloudRecord {
        CloudRecord {
            centre_pc,
            radius_pc,
            inv_r2: 1.0 / (radius_pc * radius_pc),
            total_h_vol: total,
            central_n_h: super::ball_central_density(total, radius_pc),
            ..self.own
        }
    }

    /// Calls `visit` with each child, in order; a molecular cloud's only if `reached`, given its
    /// centre and radius.
    #[inline]
    fn for_children(&self, reached: impl Fn([f64; 3], f64) -> bool, mut visit: impl FnMut(&Clump)) {
        if self.level == 0 {
            self.for_cloud_children(reached, visit);
        } else {
            for child in &self.children() {
                visit(child);
            }
        }
    }

    fn for_cloud_children(&self, reached: impl Fn([f64; 3], f64) -> bool, mut visit: impl FnMut(&Clump)) {
        let radius = CLOUD_CHILD_RATIO * self.own.radius_pc;
        let span = self.own.radius_pc - radius;
        let mut state = self.key;
        let axes = filaments::random_axes(&mut state);
        let centres: [[f64; 3]; CLOUD_CHILDREN] = std::array::from_fn(|k| {
            let v = &cloud_layout()[k];
            std::array::from_fn(|i| self.own.centre_pc[i] + span * (v[0] * axes[0][i] + v[1] * axes[1][i] + v[2] * axes[2][i]))
        });
        if !centres.iter().any(|&centre| reached(centre, radius)) {
            return;
        }
        let holds_filaments = self.filaments > 0.0 && !self.hosts();
        let mut weights = [(0.0, 0.0); CLOUD_CHILDREN];
        let mut sums = (0.0, 0.0);
        for weight in &mut weights {
            let normal = normal_of(|| {
                state = next_state(state);
                state
            });
            *weight = (weight_exp(CLOUD_MASS_SPREAD * normal), if holds_filaments { exp(self.own.stars.filament_spread * normal) } else { 0.0 });
            sums = (sums.0 + weight.0, sums.1 + weight.1);
        }
        let turbulent = (1.0 - CLOUD_KEEPS) * (self.total - self.filaments) / sums.0;
        let threads = if holds_filaments { self.filaments / sums.1 } else { 0.0 };
        for (k, (centre, weight)) in centres.into_iter().zip(weights).enumerate() {
            if reached(centre, radius) {
                let filaments = threads * weight.1;
                let total = turbulent * weight.0 + filaments;
                visit(&Clump::molecular(self.sphere(centre, radius, total), total, filaments, mix(self.key, k as u64 + 1), 1, self.path << 6 | k as u32));
            }
        }
    }

    fn children(&self) -> [Clump; CHILDREN] {
        let shape = shape(self.own.phase);
        let radius = 0.5 * self.own.radius_pc;
        let c = self.own.centre_pc;
        let (draws, weights) = draw_children(self.key, shape.spread);
        let molecular = self.own.phase == Phase::Molecular;
        let share = if self.level == 1 { 1.0 - FIRST_CLUMP_KEEPS } else { shape.share };
        let given = share * (self.total - self.filaments);
        // Filaments' masses are drawn with the clumps' own deviates, more widely spread, so the
        // heaviest clumps hold the heaviest filaments.
        let holds_filaments = self.filaments > 0.0 && !self.hosts();
        let amplified = if holds_filaments { draws.map(|(_, weight)| pow(weight, self.own.stars.filament_spread / shape.spread)) } else { [0.0; CHILDREN] };
        let threads = if holds_filaments { self.filaments / amplified.iter().sum::<f64>() } else { 0.0 };
        std::array::from_fn(|i| {
            let (offset, weight) = draws[i];
            let centre = [c[0] + radius * offset[0], c[1] + radius * offset[1], c[2] + radius * offset[2]];
            let key = mix(self.key, i as u64 + 1);
            let turbulent = given * weight / weights;
            if molecular {
                let filaments = threads * amplified[i];
                let total = turbulent + filaments;
                Clump::molecular(self.sphere(centre, radius, total), total, filaments, key, 2, self.path << 3 | i as u32)
            } else {
                Clump::new(self.sphere(centre, radius, turbulent), turbulent, key)
            }
        })
    }
}

/// Each child's offset from its parent's centre, in units of its own radius (half the parent's), and
/// its relative mass; and the sum of the masses.
type Draws = ([([f64; 3], f64); CHILDREN], f64);

/// The next state of the random stream each clump's key starts.
#[inline]
pub(super) fn next_state(state: u64) -> u64 {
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

/// A uniform deviate in [0, 1): the top 53 bits as a fraction of 2⁵³ (they fit an i64, which converts
/// faster).
#[inline]
pub(super) fn uniform_of(bits: u64) -> f64 {
    (bits >> 11) as i64 as f64 * (1.0 / (1u64 << 53) as f64)
}

/// A unit normal deviate by Irwin–Hall: the sum of four uniforms, centred and scaled.
#[inline]
fn normal_of(mut next: impl FnMut() -> u64) -> f64 {
    let mut uniform = || uniform_of(next());
    (uniform() + uniform() + uniform() + uniform() - 2.0) * SQRT_3
}

#[inline]
fn draw_from(spread: f64, mut next: impl FnMut() -> u64) -> Draws {
    let mut draws = [([0.0; 3], 0.0); CHILDREN];
    let mut weights = 0.0;
    for draw in &mut draws {
        // Uniform in the ball of radius R/2 about the parent's centre, by rejection from its cube.
        let offset = loop {
            let v = [2.0 * uniform_of(next()) - 1.0, 2.0 * uniform_of(next()) - 1.0, 2.0 * uniform_of(next()) - 1.0];
            if v[0] * v[0] + v[1] * v[1] + v[2] * v[2] <= 1.0 {
                break v;
            }
        };
        let normal = normal_of(&mut next);
        let weight = weight_exp(spread * normal);
        *draw = (offset, weight);
        weights += weight;
    }
    (draws, weights)
}

/// How many filaments a young group's birthplace is looked for in before settling for the one of the
/// highest line mass among them: all of a quiescent cloud's may be subcritical and hold no core.
const BIRTHPLACE_TRIES: usize = 32;

/// Where a **young group** is born in a molecular cloud: a **prestellar core** drawn by mass from the
/// cloud's **filaments**, themselves drawn by mass from those that hold cores. Filaments are found by
/// following their mass down the clumps, so no other clump is opened. Without a core within reach it is
/// the middle of the heaviest filament found, and in a cloud too small for filaments its centre.
pub(super) fn birthplace(seed: u64, record: &CloudRecord, mut uniform: impl FnMut() -> f64) -> [f64; 3] {
    let root = Clump::root(seed, record);
    let mut heaviest: Option<(f64, [f64; 3])> = None;
    for _ in 0..BIRTHPLACE_TRIES {
        let mut clump = root;
        while !clump.hosts() {
            let mut left = uniform() * clump.filaments;
            let mut next = None;
            clump.for_children(|_, _| true, |child| {
                if left >= 0.0 && child.filaments > 0.0 {
                    next = Some(*child);
                    left -= child.filaments;
                }
            });
            match next {
                Some(child) => clump = child,
                None => return record.centre_pc,
            }
        }
        let Some(thread) = clump.thread(|_, _, _, _| true) else { continue };
        let mut left = uniform() * thread.cores.iter().map(|core| core.mass_solar).sum::<f64>();
        for core in &thread.cores {
            left -= core.mass_solar;
            if left < 0.0 {
                return core.centre_pc;
            }
        }
        if heaviest.is_none_or(|(mass, _)| thread.line_mass > mass) {
            heaviest = Some((thread.line_mass, thread.crest.at(0.0)));
        }
    }
    heaviest.map_or(record.centre_pc, |(_, centre)| centre)
}

/// Hydrogen density (cm⁻³) of a sphere of cloud gas, its sub-clumps and its filaments at `p`, noting
/// the densest **filament** and **prestellar core** there in `hit`.
pub(super) fn density(seed: u64, record: &CloudRecord, p: [f64; 3], hit: &mut DenseHit) -> f64 {
    // A clump's own profile is zero exactly outside it, and every clump keeps some of its gas.
    if record.density_at(p) <= 0.0 {
        return 0.0;
    }
    clump_density(&Clump::root(seed, record), p, hit)
}

fn clump_density(clump: &Clump, p: [f64; 3], hit: &mut DenseHit) -> f64 {
    let own = clump.own.density_at(p);
    if own <= 0.0 {
        return own;
    }
    let mut below = 0.0;
    if let Some(thread) = clump.thread(|centre, half_length, axis, radius| segment_distance_squared(centre, half_length, axis, p) < radius * radius) {
        below += thread.density(p, hit);
    }
    if clump.split {
        clump.for_children(|centre, radius| distance_squared(centre, p) < radius * radius, |child| below += clump_density(child, p, hit));
    }
    own + below
}

fn distance_squared(a: [f64; 3], b: [f64; 3]) -> f64 {
    let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    d[0] * d[0] + d[1] * d[1] + d[2] * d[2]
}

/// Squared distance of `p` from the segment reaching `half_length` either way from `centre` along `axis`.
fn segment_distance_squared(centre: [f64; 3], half_length: f64, axis: [f64; 3], p: [f64; 3]) -> f64 {
    let d = [p[0] - centre[0], p[1] - centre[1], p[2] - centre[2]];
    let t = (d[0] * axis[0] + d[1] * axis[1] + d[2] * axis[2]).clamp(-half_length, half_length);
    distance_squared([t * axis[0], t * axis[1], t * axis[2]], d)
}

/// ∫ n_H ds (cm⁻³ pc) of a sphere of cloud gas, its sub-clumps and its filaments along `from +
/// s·dir`, s ∈ [0, length], adding the filaments' part to `in_filaments`.
pub(super) fn chord(seed: u64, record: &CloudRecord, from: [f64; 3], dir: [f64; 3], length: f64, in_filaments: &mut f64) -> f64 {
    if !line_reaches(from, dir, length, record.centre_pc, record.radius_pc) {
        return 0.0;
    }
    clump_chord(&Clump::root(seed, record), from, dir, length, in_filaments)
}

/// Whether the line passes through the sphere.
fn line_reaches(from: [f64; 3], dir: [f64; 3], length: f64, centre: [f64; 3], radius: f64) -> bool {
    let d = [centre[0] - from[0], centre[1] - from[1], centre[2] - from[2]];
    let s = (d[0] * dir[0] + d[1] * dir[1] + d[2] * dir[2]).clamp(0.0, length);
    distance_squared([s * dir[0], s * dir[1], s * dir[2]], d) < radius * radius
}

fn clump_chord(clump: &Clump, from: [f64; 3], dir: [f64; 3], length: f64, in_filaments: &mut f64) -> f64 {
    let own = clump.own.chord_integral(from, dir, length);
    if own <= 0.0 {
        return own;
    }
    let mut below = 0.0;
    // A line misses the filament if it stays farther than its outer radius from its axis's line.
    let reached = |centre: [f64; 3], _, axis: [f64; 3], radius: f64| {
        let normal = [dir[1] * axis[2] - dir[2] * axis[1], dir[2] * axis[0] - dir[0] * axis[2], dir[0] * axis[1] - dir[1] * axis[0]];
        let d = [centre[0] - from[0], centre[1] - from[1], centre[2] - from[2]];
        let apart = d[0] * normal[0] + d[1] * normal[1] + d[2] * normal[2];
        apart * apart <= radius * radius * distance_squared(normal, [0.0; 3]) + 1e-12
    };
    if let Some(thread) = clump.thread(reached) {
        below = thread.chord(from, dir, length);
        *in_filaments += below;
    }
    if clump.split {
        clump.for_children(|centre, radius| line_reaches(from, dir, length, centre, radius), |child| below += clump_chord(child, from, dir, length, in_filaments));
    }
    own + below
}

/// Hands `visit` the centre, radius (pc) and gas (cm⁻³ pc³) of the spheres a cloud is made of, leaving
/// out those `view` has no size for and drawing whole any clump whose children, or half of whose
/// radius, are smaller than that size.
pub(super) fn draw(seed: u64, record: &CloudRecord, view: &impl Fn([f64; 3], f64) -> Option<f64>, visit: &mut impl FnMut([f64; 3], f64, f64)) {
    if let Some(finest) = view(record.centre_pc, record.radius_pc) {
        draw_clump(&Clump::root(seed, record), finest, view, visit);
    }
}

fn draw_clump(clump: &Clump, finest: f64, view: &impl Fn([f64; 3], f64) -> Option<f64>, visit: &mut impl FnMut([f64; 3], f64, f64)) {
    let (centre, radius) = (clump.own.centre_pc, clump.own.radius_pc);
    if !(clump.split || clump.hosts()) || child_ratio(clump.level as u32) * radius < finest {
        return visit(centre, radius, clump.total);
    }
    visit(centre, radius, clump.own.total_h_vol);
    if let Some(thread) = clump.thread(|_, _, _, _| true) {
        thread.draw(finest, visit);
    }
    if clump.split {
        clump.for_children(
            |centre, radius| view(centre, radius).is_some(),
            |child| {
                if let Some(finest) = view(child.own.centre_pc, child.own.radius_pc) {
                    draw_clump(child, finest, view, visit);
                }
            },
        );
    }
}

/// ∫ n_H dV (cm⁻³ pc³) of a sphere of cloud gas, its sub-clumps and its filaments over `bounds`.
pub(super) fn box_integral(seed: u64, record: &CloudRecord, bounds: Bounds3) -> f64 {
    clump_box(&Clump::root(seed, record), bounds)
}

/// How a box cuts a sphere.
enum Cut {
    Outside,
    Inside,
    /// By the one plane `at` along `axis`, the box `below` it or above.
    Face { axis: usize, at: f64, below: bool },
    Faces,
}

fn cut(c: [f64; 3], r: f64, bounds: Bounds3) -> Cut {
    let mut cuts = 0;
    let mut cut = Cut::Inside;
    for (axis, [lo, hi]) in [bounds.x, bounds.y, bounds.z].into_iter().enumerate() {
        if hi <= c[axis] - r || lo >= c[axis] + r {
            return Cut::Outside;
        }
        if lo > c[axis] - r {
            cuts += 1;
            cut = Cut::Face { axis, at: lo, below: false };
        }
        if hi < c[axis] + r {
            cuts += 1;
            cut = Cut::Face { axis, at: hi, below: true };
        }
    }
    if cuts > 1 { Cut::Faces } else { cut }
}

fn box_volume(bounds: Bounds3) -> f64 {
    (bounds.x[1] - bounds.x[0]) * (bounds.y[1] - bounds.y[0]) * (bounds.z[1] - bounds.z[0])
}

/// ∫ n_H dV (cm⁻³ pc³) of one sphere alone over `bounds`.
pub(super) fn sphere_box(sphere: &CloudRecord, bounds: Bounds3) -> f64 {
    match cut(sphere.centre_pc, sphere.radius_pc, bounds) {
        Cut::Outside => 0.0,
        Cut::Inside => sphere.total_h_vol,
        Cut::Face { axis, at, below } => {
            // The mass on one side of a plane is a polynomial.
            let fraction = half_space_fraction((at - sphere.centre_pc[axis]) / sphere.radius_pc);
            sphere.total_h_vol * if below { fraction } else { 1.0 - fraction }
        }
        Cut::Faces => match inside_mean(sphere, bounds) {
            // The box lies wholly inside the sphere: integrate the polynomial about the box's centre.
            Some(mean) => mean * box_volume(bounds),
            None => sphere.box_integral(bounds),
        },
    }
}

fn clump_box(clump: &Clump, bounds: Bounds3) -> f64 {
    match cut(clump.own.centre_pc, clump.own.radius_pc, bounds) {
        Cut::Outside => return 0.0,
        Cut::Inside => return clump.total,
        Cut::Face { axis, at, below } if clump.plain() => {
            let root = CutClump { key: clump.key, centre: clump.own.centre_pc[axis], radius: clump.own.radius_pc, total: clump.total };
            return Face { axis, at, below, shape: shape(clump.own.phase) }.integral(root);
        }
        _ => {}
    }
    let own = sphere_box(&clump.own, bounds);
    let mut below = 0.0;
    if let Some(thread) = clump.thread(|centre, half_length, axis, radius| box_reaches(bounds, centre, half_length, axis, radius)) {
        below += thread.box_integral(bounds);
    }
    if clump.split {
        clump.for_children(|centre, radius| !matches!(cut(centre, radius, bounds), Cut::Outside), |child| below += clump_box(child, bounds));
    }
    own + below
}

/// Whether the box may touch a filament of this outer radius about the segment reaching `half_length`
/// either way from `centre` along `axis`: whether their bounding boxes overlap, and the box's own
/// bounding sphere the filament.
fn box_reaches(bounds: Bounds3, centre: [f64; 3], half_length: f64, axis: [f64; 3], radius: f64) -> bool {
    let sides = [bounds.x, bounds.y, bounds.z];
    let near = (0..3).all(|i| {
        let reach = half_length * axis[i].abs() + radius;
        sides[i][0] < centre[i] + reach && sides[i][1] > centre[i] - reach
    });
    let middle = sides.map(|[lo, hi]| 0.5 * (lo + hi));
    let half = sides.map(|[lo, hi]| 0.5 * (hi - lo));
    let reach = radius + sqrt(distance_squared(half, [0.0; 3]));
    near && segment_distance_squared(centre, half_length, axis, middle) < reach * reach
}

/// Calls `visit` with every filament of a molecular cloud in canonical order, opening only clumps
/// that `reached`, given their centre, radius and path, accepts.
pub(super) fn filaments(seed: u64, record: &CloudRecord, reached: &impl Fn([f64; 3], f64, u32) -> bool, visit: &mut impl FnMut(Thread)) {
    let root = Clump::root(seed, record);
    if root.filaments > 0.0 {
        clump_filaments(&root, reached, visit);
    }
}

fn clump_filaments(clump: &Clump, reached: &impl Fn([f64; 3], f64, u32) -> bool, visit: &mut impl FnMut(Thread)) {
    if !reached(clump.own.centre_pc, clump.own.radius_pc, clump.path) {
        return;
    }
    if let Some(thread) = clump.thread(|_, _, _, _| true) {
        visit(thread);
    } else {
        clump.for_children(|_, _| true, |child| clump_filaments(child, reached, visit));
    }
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
    fn each_phase_s_share_gives_its_spectral_index_with_unequal_children() {
        // A level's clumps carry ⟨Σ (f m)²⟩ of their parents' power at twice the wavenumber.
        let square = mean_square_share();
        assert!((square / SQUARE_SHARE - 1.0).abs() < 1e-3, "{square}");
        for (phase, beta) in [(Phase::Molecular, 2.8), (Phase::ColdAtomic, 3.6), (Phase::WarmAtomic, 4.0), (Phase::WarmIonised, 11.0 / 3.0)] {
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
