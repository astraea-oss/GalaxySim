//! What each object is today: MIST v1.2 isochrones, Montréal white-dwarf cooling, the low-mass and
//! brown-dwarf extension and the local Gaia calibration (Python `stellar.py`, `photometry.py`,
//! `cool_dwarfs.py`). Tables are embedded (`data/`), so the game needs no files.

use crate::model::HYDROGEN_LIMIT;
use crate::sampler::Birth;
use gx_core::hash::blake2b_16;
use gx_core::rng::{normal_cdf, normal_inv_cdf};
use libm::{floor, log10, pow, sqrt};
use serde_json::Value;
use std::io::Read;
use std::sync::OnceLock;

pub const SOLAR_TEMPERATURE: f64 = 5772.0;

const WD_BIRTH_MASSES: [f64; 12] = [0.84, 1.00, 1.25, 1.50, 2.00, 2.50, 3.00, 3.50, 4.00, 5.00, 6.00, 8.39];
const WD_REMNANT_MASSES: [f64; 12] = [0.520, 0.551, 0.594, 0.613, 0.631, 0.657, 0.711, 0.760, 0.835, 0.875, 0.912, 1.280];
const WD_MASS_SPREAD: f64 = 0.045;

/// What an object is (Python `KIND_ORDER`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Kind {
    O,
    B,
    A,
    F,
    G,
    K,
    M,
    L,
    PreMainSequence,
    Evolved,
    WolfRayet,
    WhiteDwarf,
    BrownDwarf,
    NeutronStar,
    BlackHole,
}

impl Kind {
    pub const ALL: [Kind; 15] = [
        Kind::O,
        Kind::B,
        Kind::A,
        Kind::F,
        Kind::G,
        Kind::K,
        Kind::M,
        Kind::L,
        Kind::PreMainSequence,
        Kind::Evolved,
        Kind::WolfRayet,
        Kind::WhiteDwarf,
        Kind::BrownDwarf,
        Kind::NeutronStar,
        Kind::BlackHole,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Kind::O => "O",
            Kind::B => "B",
            Kind::A => "A",
            Kind::F => "F",
            Kind::G => "G",
            Kind::K => "K",
            Kind::M => "M",
            Kind::L => "L",
            Kind::PreMainSequence => "Pre-main sequence",
            Kind::Evolved => "Evolved",
            Kind::WolfRayet => "Wolf–Rayet",
            Kind::WhiteDwarf => "White dwarf",
            Kind::BrownDwarf => "Brown dwarf",
            Kind::NeutronStar => "Neutron star",
            Kind::BlackHole => "Black hole",
        }
    }

    /// Stars that shine (everything but brown dwarfs, neutron stars and black holes).
    pub fn is_visible_star(self) -> bool {
        !matches!(self, Kind::BrownDwarf | Kind::NeutronStar | Kind::BlackHole)
    }

    /// Kinds the local Gaia dwarf calibration applies to.
    pub fn is_dwarf(self) -> bool {
        matches!(self, Kind::K | Kind::M | Kind::L | Kind::PreMainSequence)
    }

    pub fn from_name(name: &str) -> Option<Kind> {
        Kind::ALL.into_iter().find(|kind| kind.name() == name)
    }
}

/// One dated binary-evolution interaction recorded on a star (Phase 5b.6).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct InteractionRecord {
    pub outcome: crate::binary::Outcome,
    /// System age when the interaction began (or occurred, Gyr).
    pub time_gyr: f64,
    /// Monotonic event ID within the system's evolution: both participants of the same event share
    /// one `event_id`, while every distinct event (including a second SN in the same pair) gets its own.
    pub event_id: u16,
    /// Whether this star was the donor / exploding star in this specific interaction.
    pub is_donor: bool,
}

/// What a star's companions did to it, in system time (Phase 5b). Before `from_gyr` the star
/// evolves alone, so evolving it at a past age stays right.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Evolution {
    pub rejuvenated: Option<Rejuvenated>,
    pub stripped: Option<Stripped>,
    /// The last interaction this star took part in (its pair's state today for contact,
    /// semi-detached, cataclysmic and X-ray binary pairs).
    pub last_outcome: Option<crate::binary::Outcome>,
    /// Dated interaction history on this star (up to 4 events in chronological order).
    pub events: [Option<InteractionRecord>; 4],
    /// s-process material caught from an AGB companion's wind (Phase 5b.4).
    pub accreted: Option<Accreted>,
    /// A companion's supernova unbound the pair, launching this star as a runaway (Phase 5b.5).
    pub runaway: Option<Runaway>,
}

impl Evolution {
    pub fn push_event(&mut self, record: InteractionRecord) {
        for slot in &mut self.events {
            if slot.is_none() {
                *slot = Some(record);
                return;
            }
        }
        self.events[3] = Some(record);
    }
}

/// From system age `from_gyr`, this star is a runaway whose companion collapsed in a supernova
/// and left the system (Phase 5b.5).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Runaway {
    pub from_gyr: f64,
    pub speed_km_s: f64,
    /// Pre-supernova mass (M☉) of the departed star (stripped core or unstripped progenitor).
    pub presupernova_mass: f64,
    /// Compact remnant mass (M☉) of the departed star.
    pub remnant_mass: f64,
    /// Original component index of the departed star in the birth hierarchy.
    pub original_component: u8,
    pub black_hole: bool,
}

/// From system age `from_gyr` the star carries `mass` (M☉) of an AGB companion's wind whose
/// barium abundance was `agb_ba_dex` ([Ba/Fe]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Accreted {
    pub from_gyr: f64,
    pub mass: f64,
    pub agb_ba_dex: f64,
}

impl Accreted {
    /// Surface [Ba/Fe] once the material is mixed through `mixed_mass` (M☉) of the star.
    pub fn barium_dex(&self, mixed_mass: f64) -> f64 {
        log10(1.0 + self.mass / mixed_mass.max(1e-6) * (pow(10.0, self.agb_ba_dex) - 1.0))
    }
}

/// From system age `from_gyr` the star evolves as one of `mass` whose effective age is the system
/// age minus `shift_gyr` (merger products and stars that gained mass).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rejuvenated {
    pub from_gyr: f64,
    pub mass: f64,
    pub shift_gyr: f64,
}

/// From system age `from_gyr` the star has lost its envelope and is its core of `mass`: a white
/// dwarf, or a helium star that collapses at `collapse_gyr`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stripped {
    pub from_gyr: f64,
    pub mass: f64,
    pub collapse_gyr: Option<f64>,
}

/// An object today.
#[derive(Clone, Debug, PartialEq)]
pub struct Star {
    pub kind: Kind,
    /// Current mass (M☉).
    pub mass: f64,
    pub temperature: Option<f64>,
    pub luminosity: Option<f64>,
    pub absolute_g: Option<f64>,
    pub bp_rp: Option<f64>,
    pub absolute_ks: Option<f64>,
    pub phase: Option<f64>,
}

impl Star {
    fn bare(kind: Kind, mass: f64) -> Star {
        Star { kind, mass, temperature: None, luminosity: None, absolute_g: None, bp_rp: None, absolute_ks: None, phase: None }
    }

    /// Radius in solar radii, from luminosity and temperature.
    pub fn radius(&self) -> Option<f64> {
        match (self.temperature, self.luminosity) {
            (Some(t), Some(l)) if t != 0.0 && l != 0.0 => Some(sqrt(l) * (SOLAR_TEMPERATURE / t) * (SOLAR_TEMPERATURE / t)),
            _ => None,
        }
    }
}

pub fn spectral_kind(temperature: f64, phase: f64) -> Kind {
    if phase < 0.0 {
        return Kind::PreMainSequence;
    }
    if phase == 9.0 {
        return Kind::WolfRayet;
    }
    if phase > 0.0 {
        return Kind::Evolved;
    }
    for (minimum, kind) in [
        (32000.0, Kind::O),
        (10000.0, Kind::B),
        (7500.0, Kind::A),
        (6000.0, Kind::F),
        (5300.0, Kind::G),
        (3870.0, Kind::K),
        (2350.0, Kind::M),
    ] {
        if temperature >= minimum {
            return kind;
        }
    }
    Kind::L
}

/// (lower index, upper index, weight), clamped at the ends (Python `bracket`, bisect_right).
fn bracket(grid: &[f64], value: f64) -> (usize, usize, f64) {
    let upper = grid.partition_point(|&g| g <= value);
    if upper == 0 {
        return (0, 0, 0.0);
    }
    if upper == grid.len() {
        return (upper - 1, upper - 1, 0.0);
    }
    let lower = upper - 1;
    (lower, upper, (value - grid[lower]) / (grid[upper] - grid[lower]))
}

fn blend<const N: usize>(left: &[f64; N], right: &[f64; N], weight: f64) -> [f64; N] {
    std::array::from_fn(|i| left[i] + (right[i] - left[i]) * weight)
}

/// Current mass, log T, log L, G, BP−RP, Ks, MIST phase.
type Properties = [f64; 7];

fn blend_phase(left: Option<Properties>, right: Option<Properties>, weight: f64) -> Option<Properties> {
    match (left, right) {
        (None, other) | (other, None) => other,
        (Some(l), Some(r)) => {
            if l[6] != r[6] {
                return Some(if weight < 0.5 { l } else { r });
            }
            let mut out = blend(&l, &r, weight);
            out[6] = l[6];
            Some(out)
        }
    }
}

struct Isochrone {
    masses: Vec<f64>,
    properties: Vec<Properties>,
    /// Equivalent evolutionary points: (key, initial mass) for the first row, the first row of each
    /// post-main-sequence MIST phase in phase order, and the last row. Pairs of isochrones add a
    /// shared point below the turnoff ([`MAIN_SEQUENCE`]) under which masses stay as they are.
    anchors: Vec<(i32, f64)>,
}

/// Anchor keys for the first and last rows; phases (−1 to 9) sit between.
const FIRST_ROW: i32 = -10;
const LAST_ROW: i32 = 100;

impl Isochrone {
    fn new(masses: Vec<f64>, properties: Vec<Properties>) -> Isochrone {
        let mut anchors = vec![(FIRST_ROW, masses[0])];
        for (&mass, p) in masses.iter().zip(&properties) {
            let (key, last) = (p[6] as i32, *anchors.last().unwrap());
            if key >= POST_MAIN_SEQUENCE && key > last.0 && mass > last.1 {
                anchors.push((key, mass));
            }
        }
        // The last row always closes the anchors, so any two isochrones share their whole span.
        let terminal = *masses.last().unwrap();
        while anchors.len() > 1 && anchors.last().unwrap().1 >= terminal {
            anchors.pop();
        }
        anchors.push((LAST_ROW, terminal));
        assert!(anchors.len() < MAX_POINTS, "isochrone anchors");
        Isochrone { masses, properties, anchors }
    }

    fn sample(&self, mass: f64) -> Option<Properties> {
        if mass > *self.masses.last()? {
            return None;
        }
        let (lower, upper, weight) = if mass < self.masses[0] {
            // The MIST grid starts at 0.10 M☉: extend its low-mass tangent in log M.
            let upper = self.masses.partition_point(|&m| m < self.masses[0] * 1.1);
            (0, upper, log10(mass / self.masses[0]) / log10(self.masses[upper] / self.masses[0]))
        } else {
            bracket(&self.masses, mass)
        };
        blend_phase(Some(self.properties[lower]), Some(self.properties[upper]), weight)
    }
}

struct Tracks {
    ages: Vec<f64>,
    isochrones: Vec<Isochrone>,
    end_masses: Vec<f64>,
    end_ages: Vec<f64>,
}

impl Tracks {
    fn new(mut grouped: Vec<(f64, Isochrone)>) -> Tracks {
        grouped.sort_by(|a, b| a.0.total_cmp(&b.0));
        let ages: Vec<f64> = grouped.iter().map(|g| g.0).collect();
        let isochrones: Vec<Isochrone> = grouped.into_iter().map(|g| g.1).collect();
        // After the physical turnoff, monotonically falling terminal masses give a death clock.
        let (mut end_masses, mut end_ages) = (Vec::new(), Vec::new());
        for (age, track) in ages.iter().zip(&isochrones) {
            let terminal = *track.masses.last().unwrap();
            if *age >= 6.0 && end_masses.last().is_none_or(|&last| -terminal > last) {
                end_masses.push(-terminal);
                end_ages.push(*age);
            }
        }
        Tracks { ages, isochrones, end_masses, end_ages }
    }

    fn end_age(&self, mass: f64) -> f64 {
        let (lower, upper, weight) = bracket(&self.end_masses, -mass);
        self.end_ages[lower] + weight * (self.end_ages[upper] - self.end_ages[lower])
    }

    /// The isochrone at a log age, between the grid's.
    fn at(&self, log_age: f64) -> Between<'_> {
        let (lower, upper, weight) = bracket(&self.ages, log_age);
        let (lower, upper) = (&self.isochrones[lower], &self.isochrones[upper]);
        Between { lower, upper, weight, points: equivalent_points(&lower.anchors, &upper.anchors, weight) }
    }
}

/// An isochrone between two of the grid's, `weight` of the way from `lower` to `upper`.
struct Between<'a> {
    lower: &'a Isochrone,
    upper: &'a Isochrone,
    weight: f64,
    points: Points,
}

impl Between<'_> {
    /// Its anchors (the equivalent points the two isochrones share).
    fn anchors(&self) -> Anchors {
        let mut out = Anchors::default();
        for e in self.points.iter().filter(|e| e.key != MAIN_SEQUENCE) {
            out.push((e.key, e.mass));
        }
        out
    }

    /// A star of this initial mass takes the properties of the stars at the same evolutionary point
    /// on both isochrones (same fractional position between the same equivalent points), blended.
    /// Interpolating at fixed mass instead would let a star of a mass that is on the giant branch on
    /// one isochrone and dead or still on the main sequence on the other drop its
    /// post-main-sequence phases: they span a few per cent in mass, less than the turnoff moves
    /// between grid ages.
    fn sample(&self, mass: f64) -> Option<Properties> {
        let (low_mass, high_mass) = equivalent_masses(&self.points, mass);
        blend_phase(self.lower.sample(low_mass), self.upper.sample(high_mass), self.weight)
    }
}

/// At most this many anchors per isochrone (first row, MIST phases 2–6 and 9, last row) plus the
/// shared main-sequence point.
const MAX_POINTS: usize = 10;

/// A short list kept inline: `evolve` builds these for every star.
#[derive(Clone, Copy)]
struct Inline<T: Copy + Default> {
    items: [T; MAX_POINTS],
    len: usize,
}
impl<T: Copy + Default> Default for Inline<T> {
    fn default() -> Self {
        Inline { items: [T::default(); MAX_POINTS], len: 0 }
    }
}
impl<T: Copy + Default> Inline<T> {
    fn push(&mut self, item: T) {
        self.items[self.len] = item;
        self.len += 1;
    }
}
impl<T: Copy + Default> std::ops::Deref for Inline<T> {
    type Target = [T];
    fn deref(&self) -> &[T] {
        &self.items[..self.len]
    }
}
type Anchors = Inline<(i32, f64)>;
type Points = Inline<Equivalent>;

/// An evolutionary point shared by two isochrones: its initial mass on each and in between.
#[derive(Clone, Copy, Default)]
struct Equivalent {
    key: i32,
    low: f64,
    high: f64,
    mass: f64,
}

/// Anchor key of the first post-main-sequence phase (MIST phase 2, the subgiant branch).
const POST_MAIN_SEQUENCE: i32 = 2;
/// Key of the shared point below which masses stay as they are, and its mass as a share of the
/// lower turnoff mass: a star there has spent about 0.9^2.5 ≈ ¾ of its main-sequence life, so the
/// state of lower masses hardly depends on age (and pre-main-sequence arrival, which does, keeps
/// interpolating at fixed mass).
const MAIN_SEQUENCE: i32 = 1;
const UNCHANGED_SHARE: f64 = 0.9;

/// The anchors two isochrones share, at `weight` of the way from the first to the second. None
/// (fixed-mass interpolation) unless both mark where the main sequence ends: some young isochrones
/// in the table label their evolved massive stars as main sequence, and on the main sequence mass
/// is the right coordinate anyway.
fn equivalent_points(low: &[(i32, f64)], high: &[(i32, f64)], weight: f64) -> Points {
    let mut out = Points::default();
    let marks_turnoff = |anchors: &[(i32, f64)]| anchors.iter().any(|a| a.0 == POST_MAIN_SEQUENCE);
    if !marks_turnoff(low) || !marks_turnoff(high) {
        return out;
    }
    let turnoff = |anchors: &[(i32, f64)]| anchors.iter().find(|a| a.0 == POST_MAIN_SEQUENCE).unwrap().1;
    let unchanged = UNCHANGED_SHARE * turnoff(low).min(turnoff(high));
    for &(key, a) in low {
        let Some(&(_, b)) = high.iter().find(|h| h.0 == key) else { continue };
        if key == POST_MAIN_SEQUENCE && unchanged > out.last().map_or(0.0, |last: &Equivalent| last.mass) {
            out.push(Equivalent { key: MAIN_SEQUENCE, low: unchanged, high: unchanged, mass: unchanged });
        }
        let mass = a + weight * (b - a);
        if out.last().is_none_or(|last| a > last.low && b > last.high && mass > last.mass) {
            out.push(Equivalent { key, low: a, high: b, mass });
        }
    }
    out
}

/// Initial masses on the two isochrones equivalent to `mass` in between: the same fractional
/// position between neighbouring equivalent points, scaled below the first, and the last point
/// beyond the last (stars the death clock keeps alive a little past the blended terminal mass).
/// Without points, the mass itself.
fn equivalent_masses(points: &[Equivalent], mass: f64) -> (f64, f64) {
    let Some(first) = points.first() else { return (mass, mass) };
    if mass <= first.mass {
        return (mass * first.low / first.mass, mass * first.high / first.mass);
    }
    for pair in points.windows(2) {
        let (a, b) = (&pair[0], &pair[1]);
        if mass <= b.mass {
            let x = (mass - a.mass) / (b.mass - a.mass);
            return (a.low + x * (b.low - a.low), a.high + x * (b.high - a.high));
        }
    }
    let last = points.last().unwrap();
    (last.low, last.high)
}

/// The stellar evolution grid (MIST tracks by metallicity and white-dwarf cooling curves).
pub struct StellarGrid {
    metallicities: Vec<f64>,
    tracks: Vec<Tracks>,
    wd_masses: Vec<f64>,
    cooling_ages: Vec<Vec<f64>>,
    cooling_values: Vec<Vec<[f64; 4]>>,
}

struct Reader<'a> {
    data: &'a [u8],
    at: usize,
}

impl Reader<'_> {
    fn take<const N: usize>(&mut self) -> [u8; N] {
        let out = self.data[self.at..self.at + N].try_into().unwrap();
        self.at += N;
        out
    }
    fn tag(&mut self, expected: &[u8; 8]) {
        assert_eq!(&self.take::<8>(), expected, "stellar table format");
    }
    fn u32(&mut self) -> usize {
        u32::from_le_bytes(self.take()) as usize
    }
    fn f64(&mut self) -> f64 {
        f64::from_le_bytes(self.take())
    }
    fn f32(&mut self) -> f64 {
        f32::from_le_bytes(self.take()) as f64
    }
    fn i8(&mut self) -> f64 {
        i8::from_le_bytes(self.take()) as f64
    }
}

static TRACKS_GZ: &[u8] = include_bytes!("../../../data/stellar_tracks.bin.gz");

impl StellarGrid {
    fn load() -> StellarGrid {
        let mut data = Vec::new();
        flate2::read::GzDecoder::new(TRACKS_GZ).read_to_end(&mut data).expect("stellar tables");
        let mut r = Reader { data: &data, at: 0 };
        r.tag(b"GXTRACK1");
        let groups = r.u32();
        let mut by_metal: Vec<(f64, Vec<(f64, Isochrone)>)> = Vec::new();
        for _ in 0..groups {
            let (feh, age, rows) = (r.f64(), r.f64(), r.u32());
            let (mut masses, mut properties) = (Vec::with_capacity(rows), Vec::with_capacity(rows));
            for _ in 0..rows {
                masses.push(r.f64());
                properties.push([r.f32(), r.f32(), r.f32(), r.f32(), r.f32(), r.f32(), r.i8()]);
            }
            let iso = Isochrone::new(masses, properties);
            match by_metal.iter_mut().find(|(m, _)| *m == feh) {
                Some((_, list)) => list.push((age, iso)),
                None => by_metal.push((feh, vec![(age, iso)])),
            }
        }
        by_metal.sort_by(|a, b| a.0.total_cmp(&b.0));
        let metallicities = by_metal.iter().map(|m| m.0).collect();
        let tracks = by_metal.into_iter().map(|(_, list)| Tracks::new(list)).collect();
        r.tag(b"GXCOOL01");
        let masses = r.u32();
        let (mut wd_masses, mut cooling_ages, mut cooling_values) = (Vec::new(), Vec::new(), Vec::new());
        for _ in 0..masses {
            wd_masses.push(r.f64());
            let rows = r.u32();
            let (mut ages, mut values) = (Vec::new(), Vec::new());
            for _ in 0..rows {
                ages.push(r.f64());
                values.push([r.f32(), r.f32(), r.f32(), r.f32()]);
            }
            cooling_ages.push(ages);
            cooling_values.push(values);
        }
        StellarGrid { metallicities, tracks, wd_masses, cooling_ages, cooling_values }
    }

    /// The shared grid (loaded once, about 0.2 s).
    pub fn get() -> &'static StellarGrid {
        static GRID: OnceLock<StellarGrid> = OnceLock::new();
        GRID.get_or_init(StellarGrid::load)
    }

    fn cooling(&self, mass: f64, age: f64) -> [f64; 4] {
        let (lower, upper, mass_weight) = bracket(&self.wd_masses, mass);
        let reading = |index: usize| {
            let (lo, hi, w) = bracket(&self.cooling_ages[index], age);
            blend(&self.cooling_values[index][lo], &self.cooling_values[index][hi], w)
        };
        blend(&reading(lower), &reading(upper), mass_weight)
    }

    /// Age (Gyr) at which a star of this birth mass and metallicity leaves its pre-remnant track.
    pub fn pre_remnant_end_gyr(&self, birth: &Birth) -> f64 {
        let (lo, hi, weight) = bracket(&self.metallicities, birth.feh);
        let (low, high) = (self.tracks[lo].end_age(birth.initial_mass), self.tracks[hi].end_age(birth.initial_mass));
        pow(10.0, low + weight * (high - low) - 9.0)
    }

    /// The system age (Gyr) at which a birth collapsed to a neutron star or black hole, with which,
    /// if it has by `birth.age_gyr`: the moment [`StellarGrid::evolve`] first returns one, through
    /// the same branches (a stripped helium star collapses at its `collapse_gyr`; a merger product
    /// or mass gainer leaves its track as a star of its new mass and shifted age; a lone star at the
    /// end of its own track).
    pub fn collapse(&self, birth: &Birth) -> Option<(f64, Kind)> {
        let kind = self.evolve(birth).kind;
        if !matches!(kind, Kind::NeutronStar | Kind::BlackHole) {
            return None;
        }
        let t = birth.age_gyr;
        let age = match (birth.evolution.stripped.filter(|x| t >= x.from_gyr), birth.evolution.rejuvenated.filter(|x| t >= x.from_gyr)) {
            (Some(s), _) => s.collapse_gyr?,
            (None, Some(r)) => {
                let alone = Birth { initial_mass: r.mass, evolution: Evolution::default(), ..birth.clone() };
                (r.shift_gyr + self.pre_remnant_end_gyr(&alone)).max(r.from_gyr)
            }
            (None, None) => self.pre_remnant_end_gyr(birth),
        };
        Some((age.min(t), kind))
    }

    /// The object a birth has become (Python `StellarGrid.evolve` with every calibration on).
    /// The star today (at `birth.age_gyr`), after anything its companions did to it.
    pub fn evolve(&self, birth: &Birth) -> Star {
        let t = birth.age_gyr;
        if let Some(stripped) = birth.evolution.stripped.filter(|x| t >= x.from_gyr) {
            return self.stripped(birth, stripped, t);
        }
        if let Some(r) = birth.evolution.rejuvenated.filter(|x| t >= x.from_gyr) {
            let alone = Birth { initial_mass: r.mass, age_gyr: (t - r.shift_gyr).max(1e-4), evolution: Evolution::default(), ..birth.clone() };
            return self.evolve_alone(&alone);
        }
        self.evolve_alone(birth)
    }

    /// A star stripped of its envelope: a white dwarf of the core mass, or for massive donors a
    /// helium (Wolf–Rayet) star until its core collapses.
    fn stripped(&self, birth: &Birth, s: Stripped, t: f64) -> Star {
        match s.collapse_gyr {
            Some(collapse) if t < collapse => {
                // Helium-star mass–luminosity relation L ≈ 10^3.3 M^2.2 (provisional) at 60 kK.
                let luminosity = pow(10.0, 3.3) * pow(s.mass, 2.2);
                Star { kind: Kind::WolfRayet, mass: s.mass, temperature: Some(60_000.0), luminosity: Some(luminosity), absolute_g: None, bp_rp: None, absolute_ks: None, phase: None }
            }
            Some(_) if birth.initial_mass >= 25.0 => Star::bare(Kind::BlackHole, s.mass),
            Some(_) => Star::bare(Kind::NeutronStar, 1.4),
            None => {
                let [log_t, log_l, g, color] = self.cooling(s.mass, t - s.from_gyr);
                Star { kind: Kind::WhiteDwarf, mass: s.mass, temperature: Some(pow(10.0, log_t)), luminosity: Some(pow(10.0, log_l)), absolute_g: Some(g), bp_rp: Some(color), absolute_ks: None, phase: None }
            }
        }
    }

    fn evolve_alone(&self, birth: &Birth) -> Star {
        let mass = birth.initial_mass;
        if mass < HYDROGEN_LIMIT {
            let (log_t, log_l, ks, g, color) = brown_dwarf_sample(mass, birth.age_gyr, birth.feh);
            return Star {
                kind: Kind::BrownDwarf,
                mass,
                temperature: Some(pow(10.0, log_t)),
                luminosity: Some(pow(10.0, log_l)),
                absolute_g: g,
                bp_rp: color,
                absolute_ks: Some(ks),
                phase: None,
            };
        }
        let (lo, hi, metal_weight) = bracket(&self.metallicities, birth.feh);
        let (low_tracks, high_tracks) = (&self.tracks[lo], &self.tracks[hi]);
        let log_age = 9.0 + log10(birth.age_gyr);
        let (low_end, high_end) = (low_tracks.end_age(mass), high_tracks.end_age(mass));
        let end = low_end + metal_weight * (high_end - low_end);
        if log_age >= end {
            if mass >= 25.0 {
                return Star::bare(Kind::BlackHole, mass * 0.2);
            }
            if mass >= 8.0 {
                return Star::bare(Kind::NeutronStar, 1.4);
            }
            let final_mass = sample_white_dwarf_mass(birth, *self.wd_masses.last().unwrap());
            let cooling_age = birth.age_gyr - pow(10.0, end - 9.0);
            let [log_t, log_l, g, color] = self.cooling(final_mass, cooling_age);
            return Star {
                kind: Kind::WhiteDwarf,
                mass: final_mass,
                temperature: Some(pow(10.0, log_t)),
                luminosity: Some(pow(10.0, log_l)),
                absolute_g: Some(g),
                bp_rp: Some(color),
                absolute_ks: None,
                phase: None,
            };
        }
        // Between metallicities too, blend stars at the same evolutionary point.
        let (low_iso, high_iso) = (low_tracks.at(log_age), high_tracks.at(log_age));
        let points = equivalent_points(&low_iso.anchors(), &high_iso.anchors(), metal_weight);
        let (low_mass, high_mass) = equivalent_masses(&points, mass);
        let properties = blend_phase(low_iso.sample(low_mass), high_iso.sample(high_mass), metal_weight)
            .unwrap_or_else(|| panic!("missing pre-remnant track at mass {mass} and log age {log_age}"));
        let [current_mass, mut log_t, mut log_l, mut g, mut color, mut ks, phase] = properties;
        let mut temperature = pow(10.0, log_t);
        let mut kind = spectral_kind(temperature, phase);
        if kind.is_dwarf() {
            let (delta_g, delta_color) = gaia_offsets(ks, birth.feh);
            g += delta_g;
            color += delta_color;
        }
        if mass < 0.13 {
            let low = low_mass_sample(mass, birth.age_gyr, birth.feh);
            let w = unit((0.13 - mass) / 0.03);
            [log_t, log_l, ks, g, color] = blend(&[log_t, log_l, ks, g, color], &low, w);
            temperature = pow(10.0, log_t);
            kind = spectral_kind(temperature, phase);
        }
        if kind.is_dwarf() {
            (g, color) = apply_subdwarf_scale(ks, birth.feh, g, color);
        }
        Star {
            kind,
            mass: if mass < 0.1 { mass } else { mass.min(current_mass) },
            temperature: Some(temperature),
            luminosity: Some(pow(10.0, log_l)),
            absolute_g: Some(g),
            bp_rp: Some(color),
            absolute_ks: Some(ks),
            phase: Some(phase),
        }
    }
}

pub(crate) fn white_dwarf_mass(mass: f64) -> f64 {
    let (lower, upper, weight) = bracket(&WD_BIRTH_MASSES, mass);
    WD_REMNANT_MASSES[lower] + weight * (WD_REMNANT_MASSES[upper] - WD_REMNANT_MASSES[lower])
}

/// Remnant mass with a seed-stable spread, kept within the single-star range and cooling coverage.
fn sample_white_dwarf_mass(birth: &Birth, cooling_grid_max: f64) -> f64 {
    let mean = white_dwarf_mass(birth.initial_mass);
    let mut bytes = Vec::with_capacity(24);
    for axis in birth.position_pc {
        bytes.extend_from_slice(&axis.to_be_bytes());
    }
    let digest = blake2b_16(&bytes, b"wd mass scatter");
    let uniform = ((u64::from_be_bytes(digest[..8].try_into().unwrap()) >> 12) as f64 + 0.5) * pow(2.0, -52.0);
    let low = normal_cdf((0.49 - mean) / WD_MASS_SPREAD);
    let high = normal_cdf((birth.initial_mass.min(cooling_grid_max) - mean) / WD_MASS_SPREAD);
    mean + WD_MASS_SPREAD * normal_inv_cdf(low + uniform * (high - low))
}

// ---------------------------------------------------------------------------------------------
// Gaia calibration (photometry.py) and the cool-dwarf extension (cool_dwarfs.py)

fn unit(value: f64) -> f64 {
    value.clamp(0.0, 1.0)
}

struct Calibration {
    knots: Vec<Vec<f64>>,
    metallicity_response_knots: Vec<Vec<f64>>,
    tracks: Vec<(f64, Vec<f64>, Vec<Vec<f64>>)>,
    sonora: Vec<(f64, Vec<f64>, Vec<Vec<f64>>)>,
    faint_knots: Vec<Vec<f64>>,
    subdwarf: Vec<Vec<f64>>,
    late_dwarf_ks: Vec<Vec<f64>>,
}

fn rows(value: &Value) -> Vec<Vec<f64>> {
    value.as_array().unwrap().iter().map(|row| row.as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect()).collect()
}

/// Cooling curves keyed by log age: (log age, masses, value rows), each sorted.
fn cooling_curves(table: &[Vec<f64>]) -> Vec<(f64, Vec<f64>, Vec<Vec<f64>>)> {
    let mut by_age: Vec<(f64, Vec<(f64, Vec<f64>)>)> = Vec::new();
    for row in table {
        let log_age = log10(row[0]);
        let entry = (row[1], row[2..].to_vec());
        match by_age.iter_mut().find(|(a, _)| *a == log_age) {
            Some((_, list)) => list.push(entry),
            None => by_age.push((log_age, vec![entry])),
        }
    }
    by_age.sort_by(|a, b| a.0.total_cmp(&b.0));
    by_age
        .into_iter()
        .map(|(age, mut list)| {
            list.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.partial_cmp(&b.1).unwrap()));
            (age, list.iter().map(|e| e.0).collect(), list.into_iter().map(|e| e.1).collect())
        })
        .collect()
}

fn calibration() -> &'static Calibration {
    static CALIBRATION: OnceLock<Calibration> = OnceLock::new();
    CALIBRATION.get_or_init(|| {
        let gaia: Value = serde_json::from_str(include_str!("../../../data/gaia_correction.json")).unwrap();
        let cool: Value = serde_json::from_str(include_str!("../../../data/cool_dwarfs.json")).unwrap();
        let mut calibration = Calibration {
            knots: rows(&gaia["knots"]),
            metallicity_response_knots: rows(&gaia["metallicity_response_knots"]),
            tracks: cooling_curves(&rows(&cool["tracks"])),
            sonora: cooling_curves(&rows(&cool["sonora"])),
            faint_knots: rows(&cool["faint_knots"]),
            subdwarf: rows(&cool["subdwarf_fit"]["coefficients"]),
            late_dwarf_ks: vec![],
        };
        // Anchor old, near-solar late dwarfs to the dynamical mass–Ks relation.
        let mut knots = vec![vec![0.070, 0.0]];
        for mass in [HYDROGEN_LIMIT, 0.078, 0.080, 0.084, 0.088, 0.095] {
            let track_ks = sample_cooling(&calibration.tracks, mass, 5.0, true).unwrap()[2];
            knots.push(vec![mass, 0.65 * (mann_ks(mass) - track_ks)]);
        }
        knots.push(vec![0.10, 0.0]);
        calibration.late_dwarf_ks = knots;
        calibration
    })
}

/// Linear interpolation of table rows, clamped at the ends (Python `cool_dwarfs.interpolate`).
fn interpolate(value: f64, axis: &[f64], rows: &[Vec<f64>]) -> Vec<f64> {
    let upper = axis.partition_point(|&a| a <= value);
    if upper == 0 {
        return rows[0].clone();
    }
    if upper == axis.len() {
        return rows[rows.len() - 1].clone();
    }
    let lower = upper - 1;
    let scale = (value - axis[lower]) / (axis[upper] - axis[lower]);
    rows[lower].iter().zip(&rows[upper]).map(|(a, b)| a + (b - a) * scale).collect()
}

fn sample_cooling(curves: &[(f64, Vec<f64>, Vec<Vec<f64>>)], mass: f64, age: f64, require_mass_coverage: bool) -> Option<Vec<f64>> {
    let log_age = log10(age);
    let ages: Vec<f64> = curves.iter().map(|c| c.0).collect();
    let upper = (ages.len() - 1).min(ages.partition_point(|&a| a < log_age));
    let lower = if log_age >= ages[upper] { upper } else { upper.saturating_sub(1) };
    let active = &curves[lower..=upper];
    if require_mass_coverage && active.iter().any(|(_, masses, _)| !(masses[0] <= mass && mass <= masses[masses.len() - 1])) {
        return None;
    }
    let rows: Vec<Vec<f64>> = active.iter().map(|(_, masses, values)| interpolate(mass, masses, values)).collect();
    let active_ages: Vec<f64> = active.iter().map(|c| c.0).collect();
    Some(interpolate(log_age, &active_ages, &rows))
}

/// Knot interpolation that is zero outside the knots (Python `photometry.interpolated_offsets`).
fn interpolated_offsets(x: f64, knots: &[Vec<f64>]) -> Vec<f64> {
    let upper = knots.partition_point(|k| k[0] <= x);
    if upper == 0 || upper == knots.len() {
        return vec![0.0; knots[0].len() - 1];
    }
    let (left, right) = (&knots[upper - 1], &knots[upper]);
    let weight = (x - left[0]) / (right[0] - left[0]);
    left[1..].iter().zip(&right[1..]).map(|(a, b)| a + (b - a) * weight).collect()
}

/// Mann et al. (2019) mass–Ks relation, inverted over 0.075–0.67 M☉.
fn mann_ks(mass: f64) -> f64 {
    const COEFFICIENTS: [f64; 6] = [-0.642, -0.208, -0.000843, 0.00787, 0.000142, -0.000213];
    let (mut lo, mut hi) = (4.5, 11.0);
    for _ in 0..32 {
        let middle = (lo + hi) / 2.0;
        let x = middle - 7.5;
        let mut log_mass = 0.0;
        for coefficient in COEFFICIENTS.iter().rev() {
            log_mass = log_mass * x + coefficient;
        }
        if pow(10.0, log_mass) > mass {
            lo = middle;
        } else {
            hi = middle;
        }
    }
    (lo + hi) / 2.0
}

/// Changes to G and BP−RP from the local calibration (Ks and physics unchanged).
fn gaia_offsets(ks: f64, feh: f64) -> (f64, f64) {
    let metal_weight = 0.0f64.max(1.0f64.min((feh + 0.8) / 0.2).min((0.6 - feh) / 0.2));
    if !(4.25 < ks && ks < 9.75) || metal_weight == 0.0 {
        return (0.0, 0.0);
    }
    let c = calibration();
    let base = interpolated_offsets(ks, &c.knots);
    let response = interpolated_offsets(ks, &c.metallicity_response_knots);
    let (dg, dc) = (response[0] * (feh + 0.05), response[1] * (feh + 0.05));
    ((base[0] + dg) * metal_weight, (base[1] + dc) * metal_weight)
}

fn empirical_faint_photometry(ks: f64) -> (f64, f64) {
    let c = calibration();
    let axis: Vec<f64> = c.faint_knots.iter().map(|r| r[0]).collect();
    let values: Vec<Vec<f64>> = c.faint_knots.iter().map(|r| r[1..].to_vec()).collect();
    let row = interpolate(ks, &axis, &values);
    (ks + row[0], row[1])
}

/// (log T, log L, Ks, G, BP−RP) for very low-mass stars and warm brown dwarfs.
fn low_mass_sample(mass: f64, age: f64, feh: f64) -> [f64; 5] {
    let c = calibration();
    let v = sample_cooling(&c.tracks, mass, age, false).unwrap();
    let (log_t, log_l, mut ks, mut g, mut bp_rp) = (v[0], v[1], v[2], v[3], v[4]);
    if 0.070 < mass && mass < 0.10 {
        let delta_ks = interpolated_offsets(mass, &c.late_dwarf_ks)[0];
        let age_weight = unit((age - 1.0) / 2.0);
        let metal_weight = unit((0.65 - feh.abs()) / 0.35);
        let warm_weight = unit((log_t - log10(1950.0)) / (log10(2000.0) - log10(1950.0)));
        ks += delta_ks * age_weight * metal_weight * warm_weight;
    }
    let (reference_g, color) = empirical_faint_photometry(ks);
    let weight = unit((ks - 8.5) / 0.75) * unit((13.5 - ks) / 0.75) * unit((feh + 0.9) / 0.45);
    g += (reference_g - g) * weight;
    bp_rp += (color - bp_rp) * weight;
    [log_t, log_l, ks, g, bp_rp]
}

/// (log T, log L, Ks, G, BP−RP) for brown dwarfs; G and colour are None when too faint.
fn brown_dwarf_sample(mass: f64, age: f64, feh: f64) -> (f64, f64, f64, Option<f64>, Option<f64>) {
    let c = calibration();
    if let Some(warm) = sample_cooling(&c.tracks, mass, age, true)
        && warm[0] >= log10(1800.0)
    {
        let [log_t, log_l, ks, g, color] = low_mass_sample(mass, age, feh);
        return (log_t, log_l, ks, Some(g), Some(color));
    }
    let v = sample_cooling(&c.sonora, mass, age, false).unwrap();
    let (log_t, log_l, ks) = (v[0], v[1], v[2]);
    if (8.75..=13.25).contains(&ks) {
        let (g, color) = empirical_faint_photometry(ks);
        return (log_t, log_l, ks, Some(g), if ks > 12.75 { None } else { Some(color) });
    }
    (log_t, log_l, ks, None, None)
}

fn apply_subdwarf_scale(ks: f64, feh: f64, g: f64, color: f64) -> (f64, f64) {
    let weight = unit((-0.55 - feh) / 0.40) * unit((ks - 4.3) / 0.5) * unit((9.0 - ks) / 0.5);
    if weight == 0.0 {
        return (g, color);
    }
    let x = ks - 6.5;
    let z = feh.max(-2.45) + 1.0;
    let terms = [1.0, x, x * x, z, x * z];
    let c = calibration();
    let value = |row: &Vec<f64>| row.iter().zip(terms).map(|(a, t)| a * t).sum::<f64>();
    let (relative_g, reference_color) = (value(&c.subdwarf[0]), value(&c.subdwarf[1]));
    (g + (ks + relative_g - g) * weight, color + (reference_color - color) * weight)
}

// ---------------------------------------------------------------------------------------------
// Radius history (Phase 5b): per metallicity and initial-mass bin, when each phase group starts and
// the largest radius reached in it.

/// Main sequence, Hertzsprung gap and giant branch, core helium burning, AGB.
pub const PHASE_GROUPS: [&str; 4] = ["main sequence", "giant branch", "core helium burning", "AGB"];
const HISTORY_LOG_MASS_MIN: f64 = -1.0;
const HISTORY_BIN_DEX: f64 = 0.01;
const HISTORY_BINS: usize = 360;
/// Running maximum over ±2 bins: the tip of each phase is sampled only every 1–2 bins.
const HISTORY_SMOOTH_BINS: usize = 2;
const HISTORY_FILL_BINS: usize = 6;

fn phase_group(phase: f64) -> Option<usize> {
    match phase as i8 {
        0 => Some(0),
        2 => Some(1),
        3 => Some(2),
        4 | 5 => Some(3),
        _ => None,
    }
}

/// One phase group of one mass bin: onset log age (yr) and largest radius (R☉).
#[derive(Clone, Copy, Debug)]
pub struct PhaseSpan {
    pub onset_log_age: f64,
    pub max_radius: f64,
}

pub struct RadiusHistory {
    metallicities: Vec<f64>,
    /// [metallicity][bin][group]
    spans: Vec<Vec<[Option<PhaseSpan>; 4]>>,
}

impl RadiusHistory {
    fn build(grid: &StellarGrid) -> RadiusHistory {
        let mut spans = Vec::new();
        for tracks in &grid.tracks {
            let mut table: Vec<[Option<PhaseSpan>; 4]> = vec![[None; 4]; HISTORY_BINS];
            for (age, iso) in tracks.ages.iter().zip(&tracks.isochrones) {
                for (mass, p) in iso.masses.iter().zip(&iso.properties) {
                    let Some(group) = phase_group(p[6]) else { continue };
                    let bin = floor((log10(*mass) - HISTORY_LOG_MASS_MIN) / HISTORY_BIN_DEX);
                    if bin < 0.0 || bin as usize >= HISTORY_BINS {
                        continue;
                    }
                    let t = pow(10.0, p[1] as f64);
                    let radius = sqrt(pow(10.0, p[2] as f64)) * (SOLAR_TEMPERATURE / t) * (SOLAR_TEMPERATURE / t);
                    let cell = &mut table[bin as usize][group];
                    *cell = Some(match *cell {
                        None => PhaseSpan { onset_log_age: *age, max_radius: radius },
                        Some(s) => PhaseSpan { onset_log_age: s.onset_log_age.min(*age), max_radius: s.max_radius.max(radius) },
                    });
                }
            }
            // Short phases are sampled only every 1–3 bins: fill a gap from populated bins at most
            // 6 bins away on both sides (log radius and onset interpolated), then let each bin take
            // the largest radius within ±2 bins.
            for group in 0..4 {
                let filled: Vec<usize> = (0..HISTORY_BINS).filter(|&b| table[b][group].is_some()).collect();
                for pair in filled.windows(2) {
                    let (a, b) = (pair[0], pair[1]);
                    if b - a < 2 || b - a > HISTORY_FILL_BINS {
                        continue;
                    }
                    let (sa, sb) = (table[a][group].unwrap(), table[b][group].unwrap());
                    for bin in a + 1..b {
                        let w = (bin - a) as f64 / (b - a) as f64;
                        table[bin][group] = Some(PhaseSpan {
                            onset_log_age: sa.onset_log_age + w * (sb.onset_log_age - sa.onset_log_age),
                            max_radius: pow(10.0, log10(sa.max_radius) + w * (log10(sb.max_radius) - log10(sa.max_radius))),
                        });
                    }
                }
            }
            let raw = table.clone();
            for bin in 0..HISTORY_BINS {
                for group in 0..4 {
                    let Some(own) = raw[bin][group] else { continue };
                    let lo = bin.saturating_sub(HISTORY_SMOOTH_BINS);
                    let hi = (bin + HISTORY_SMOOTH_BINS).min(HISTORY_BINS - 1);
                    let largest = (lo..=hi).filter_map(|b| raw[b][group]).map(|s| s.max_radius).fold(own.max_radius, f64::max);
                    table[bin][group] = Some(PhaseSpan { max_radius: largest, ..own });
                }
            }
            spans.push(table);
        }
        RadiusHistory { metallicities: grid.metallicities.clone(), spans }
    }

    /// The shared table (built from the stellar grid once).
    pub fn get() -> &'static RadiusHistory {
        static HISTORY: OnceLock<RadiusHistory> = OnceLock::new();
        HISTORY.get_or_init(|| RadiusHistory::build(StellarGrid::get()))
    }

    fn at(&self, metal: usize, mass: f64, group: usize) -> Option<PhaseSpan> {
        let position = (log10(mass) - HISTORY_LOG_MASS_MIN) / HISTORY_BIN_DEX - 0.5;
        let lower = floor(position).clamp(0.0, (HISTORY_BINS - 1) as f64) as usize;
        let upper = (lower + 1).min(HISTORY_BINS - 1);
        let weight = (position - lower as f64).clamp(0.0, 1.0);
        let table = &self.spans[metal];
        match (table[lower][group], table[upper][group]) {
            (Some(a), Some(b)) => Some(PhaseSpan {
                onset_log_age: a.onset_log_age + weight * (b.onset_log_age - a.onset_log_age),
                max_radius: pow(10.0, log10(a.max_radius) + weight * (log10(b.max_radius) - log10(a.max_radius))),
            }),
            (Some(a), None) if weight < 0.5 => Some(a),
            (None, Some(b)) if weight >= 0.5 => Some(b),
            _ => None,
        }
    }

    /// Onset and largest radius of a phase group for a star of this initial mass and [Fe/H], or
    /// None if the star never reaches it within the grid's ages (13.8 Gyr and beyond, to log age 10.3).
    pub fn span(&self, mass: f64, feh: f64, group: usize) -> Option<PhaseSpan> {
        let (lo, hi, w) = bracket(&self.metallicities, feh);
        match (self.at(lo, mass, group), self.at(hi, mass, group)) {
            (Some(a), Some(b)) => Some(PhaseSpan {
                onset_log_age: a.onset_log_age + w * (b.onset_log_age - a.onset_log_age),
                max_radius: pow(10.0, log10(a.max_radius) + w * (log10(b.max_radius) - log10(a.max_radius))),
            }),
            (Some(a), None) if w < 0.5 => Some(a),
            (None, Some(b)) if w >= 0.5 => Some(b),
            _ => None,
        }
    }
}
