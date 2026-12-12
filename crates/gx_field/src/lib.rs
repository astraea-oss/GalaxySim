//! Systems for flight (`orbits v1`): bodies on analytic Kepler orbits, their positions and
//! velocities at any time, and the gravity fields the drives read.
//!
//! Stars follow the multiplicity hierarchy: star B's elements give its orbit relative to A, star C's
//! its orbit relative to the A–B barycentre; each relative separation is split by mass. Planets orbit
//! the barycentre of their host stars and moons orbit their planet, both as test masses. Positions are
//! metres relative to the system barycentre at time t seconds from the epoch.

use gx_core::units::G;
use gx_core::Vec3;
use serde::{Deserialize, Serialize};

pub const SCHEMA: &str = "orbits v1";

#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
pub struct Elements {
    pub a_m: f64,
    pub e: f64,
    /// Inclination, longitude of the ascending node, argument of periapsis, mean anomaly at epoch (rad).
    pub i: f64,
    pub node: f64,
    pub peri: f64,
    pub m0: f64,
    /// The generated period controls mean motion.
    pub period_s: f64,
}

#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
pub struct StarRecord {
    pub id: String,
    pub name: String,
    pub mass_kg: f64,
    pub radius_m: f64,
    #[serde(default)]
    pub elements: Option<Elements>,
    /// Components this star's subsystem orbits (contiguous, see `gx_core::hierarchy`); absent means
    /// every lower component, the binary and triple convention.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub host: Option<Vec<usize>>,
}

#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
pub struct PlanetRecord {
    pub id: String,
    pub name: String,
    /// Component indices of the host stars (barycentre of these).
    pub host: Vec<usize>,
    pub mass_kg: f64,
    pub radius_m: f64,
    pub elements: Elements,
}

#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
pub struct MoonRecord {
    pub id: String,
    pub name: String,
    /// ID of the parent planet.
    pub planet: String,
    pub mass_kg: f64,
    pub radius_m: f64,
    pub elements: Elements,
}

#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
pub struct SystemRecord {
    pub schema: String,
    pub id: String,
    pub name: String,
    /// Galactocentric position in pc.
    pub position_pc: [f64; 3],
    pub stars: Vec<StarRecord>,
    #[serde(default)]
    pub planets: Vec<PlanetRecord>,
    #[serde(default)]
    pub moons: Vec<MoonRecord>,
    #[serde(default = "stable")]
    pub stability: String,
}

fn stable() -> String {
    "stable".into()
}

#[derive(Debug, PartialEq)]
pub enum RecordError {
    Schema(String),
    Unstable,
    Invalid(String),
}

impl std::fmt::Display for RecordError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            RecordError::Schema(s) => write!(f, "unsupported system schema '{s}' (expected '{SCHEMA}')"),
            RecordError::Unstable => write!(f, "unstable systems need N-body integration, which is not supported yet"),
            RecordError::Invalid(s) => write!(f, "invalid system record: {s}"),
        }
    }
}

/// What a body is, for naming and drive messages.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Star,
    Planet,
    Moon,
}

#[derive(Clone, Debug)]
pub struct Body {
    pub id: String,
    pub name: String,
    pub kind: Kind,
    pub gm: f64,
    pub mass_kg: f64,
    pub radius_m: f64,
}

/// (first, count) of the stars component k orbits.
fn star_host(stars: &[StarRecord], k: usize) -> (usize, usize) {
    match &stars[k].host {
        Some(host) if !host.is_empty() => (host[0], host.len()),
        _ => gx_core::hierarchy::default_host(k),
    }
}

/// A loaded system: bodies in a fixed order (stars, planets, moons) with their orbits.
#[derive(Clone, Debug)]
pub struct System {
    pub record: SystemRecord,
    pub bodies: Vec<Body>,
    planet_index: Vec<usize>, // moon -> planet body index
}

/// Position and velocity of every body (same order as `System::bodies`).
#[derive(Clone, Debug, Default)]
pub struct Snapshot {
    pub t: f64,
    pub positions: Vec<Vec3>,
    pub velocities: Vec<Vec3>,
}

/// The gravity at a point.
#[derive(Clone, Copy, Debug)]
pub struct Field {
    /// Σ G·M/r² (m s⁻², scalar sum).
    pub g: f64,
    /// Σ 2G·M/r³ (s⁻²).
    pub tidal: f64,
    /// Vector gravitational acceleration (m s⁻²).
    pub acceleration: Vec3,
    /// Index of the body with the largest G·M/r².
    pub dominant: usize,
    pub dominant_g: f64,
}

/// Solve Kepler's equation M = E − e sin E (Newton, bounded, then bisection fallback).
pub fn eccentric_anomaly(mean: f64, e: f64) -> f64 {
    let two_pi = 2.0 * core::f64::consts::PI;
    let m = mean - two_pi * libm::floor(mean / two_pi);
    let mut big_e = if e < 0.8 { m } else { core::f64::consts::PI };
    for _ in 0..50 {
        let f = big_e - e * libm::sin(big_e) - m;
        let step = f / (1.0 - e * libm::cos(big_e));
        big_e -= step;
        if libm::fabs(step) < 1e-14 {
            return big_e;
        }
    }
    // Bisection on [0, 2π] (monotonic) if Newton did not settle.
    let (mut lo, mut hi) = (0.0, two_pi);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if mid - e * libm::sin(mid) < m { lo = mid } else { hi = mid }
    }
    0.5 * (lo + hi)
}

/// Relative position and velocity on an orbit at time t (seconds from epoch).
pub fn orbit_state(el: &Elements, t: f64) -> (Vec3, Vec3) {
    let two_pi = 2.0 * core::f64::consts::PI;
    let n = two_pi / el.period_s;
    let big_e = eccentric_anomaly(el.m0 + n * t, el.e);
    let (sin_e, cos_e) = (libm::sin(big_e), libm::cos(big_e));
    let root = libm::sqrt((1.0 - el.e * el.e).max(0.0));
    let x = el.a_m * (cos_e - el.e);
    let y = el.a_m * root * sin_e;
    let rate = n / (1.0 - el.e * cos_e);
    let vx = -el.a_m * sin_e * rate;
    let vy = el.a_m * root * cos_e * rate;
    (rotate(el, x, y), rotate(el, vx, vy))
}

fn rotate(el: &Elements, x: f64, y: f64) -> Vec3 {
    let (so, co) = (libm::sin(el.node), libm::cos(el.node));
    let (sw, cw) = (libm::sin(el.peri), libm::cos(el.peri));
    let (si, ci) = (libm::sin(el.i), libm::cos(el.i));
    Vec3::new(
        (co * cw - so * sw * ci) * x + (-co * sw - so * cw * ci) * y,
        (so * cw + co * sw * ci) * x + (-so * sw + co * cw * ci) * y,
        (sw * si) * x + (cw * si) * y,
    )
}

impl System {
    pub fn load(record: SystemRecord) -> Result<Self, RecordError> {
        if record.schema != SCHEMA {
            return Err(RecordError::Schema(record.schema.clone()));
        }
        if record.stability != "stable" {
            return Err(RecordError::Unstable);
        }
        if record.stars.is_empty() || record.stars.len() > 12 {
            return Err(RecordError::Invalid("a system has one to twelve stars".into()));
        }
        for (k, star) in record.stars.iter().enumerate() {
            if let Some(host) = &star.host
                && (host.is_empty() || host.windows(2).any(|w| w[1] != w[0] + 1) || host[host.len() - 1] + 1 != k)
            {
                return Err(RecordError::Invalid(format!("star {} orbits a non-contiguous host", star.id)));
            }
        }
        let n = record.stars.len();
        if !gx_core::hierarchy::valid(|k| star_host(&record.stars, k), n) {
            return Err(RecordError::Invalid("the stars do not form a hierarchy".into()));
        }
        for (k, star) in record.stars.iter().enumerate() {
            if (k == 0) != star.elements.is_none() {
                return Err(RecordError::Invalid("star A has no orbit; companions need one".into()));
            }
        }
        let mut bodies = Vec::new();
        for s in &record.stars {
            bodies.push(Body { id: s.id.clone(), name: s.name.clone(), kind: Kind::Star, gm: G * s.mass_kg,
                               mass_kg: s.mass_kg, radius_m: s.radius_m });
        }
        for p in &record.planets {
            if p.host.is_empty() || p.host.iter().any(|&c| c >= record.stars.len()) {
                return Err(RecordError::Invalid(format!("planet {} has an unknown host", p.id)));
            }
            bodies.push(Body { id: p.id.clone(), name: p.name.clone(), kind: Kind::Planet, gm: G * p.mass_kg,
                               mass_kg: p.mass_kg, radius_m: p.radius_m });
        }
        let mut planet_index = Vec::new();
        for m in &record.moons {
            let parent = record.planets.iter().position(|p| p.id == m.planet)
                .ok_or_else(|| RecordError::Invalid(format!("moon {} has an unknown planet", m.id)))?;
            planet_index.push(record.stars.len() + parent);
            bodies.push(Body { id: m.id.clone(), name: m.name.clone(), kind: Kind::Moon, gm: G * m.mass_kg,
                               mass_kg: m.mass_kg, radius_m: m.radius_m });
        }
        Ok(System { record, bodies, planet_index })
    }

    pub fn star_count(&self) -> usize {
        self.record.stars.len()
    }

    /// Barycentre of a set of stars in a snapshot (position, velocity).
    pub fn host_state(&self, snap: &Snapshot, host: &[usize]) -> (Vec3, Vec3) {
        let mut mass = 0.0;
        let (mut p, mut v) = (Vec3::ZERO, Vec3::ZERO);
        for &c in host {
            let m = self.record.stars[c].mass_kg;
            mass += m;
            p += snap.positions[c] * m;
            v += snap.velocities[c] * m;
        }
        (p / mass, v / mass)
    }

    /// Positions and velocities of every body at time t.
    pub fn snapshot(&self, t: f64) -> Snapshot {
        let stars = &self.record.stars;
        let n = self.bodies.len();
        let mut positions = vec![Vec3::ZERO; n];
        let mut velocities = vec![Vec3::ZERO; n];
        // Outermost orbit first: each subsystem's barycentre splits along its orbit by mass.
        for (lo, k, hi) in gx_core::hierarchy::subsystems(|k| star_host(stars, k), stars.len()) {
            let (rel, vrel) = orbit_state(stars[k].elements.as_ref().unwrap(), t);
            let m_a: f64 = stars[lo..k].iter().map(|s| s.mass_kg).sum();
            let m_b: f64 = stars[k..hi].iter().map(|s| s.mass_kg).sum();
            let f = m_b / (m_a + m_b);
            for c in lo..k {
                positions[c] -= rel * f;
                velocities[c] -= vrel * f;
            }
            for c in k..hi {
                positions[c] += rel * (1.0 - f);
                velocities[c] += vrel * (1.0 - f);
            }
        }
        let mut snap = Snapshot { t, positions, velocities };
        let first_planet = stars.len();
        for (k, planet) in self.record.planets.iter().enumerate() {
            let (hp, hv) = self.host_state(&snap, &planet.host);
            let (rel, vrel) = orbit_state(&planet.elements, t);
            snap.positions[first_planet + k] = hp + rel;
            snap.velocities[first_planet + k] = hv + vrel;
        }
        let first_moon = first_planet + self.record.planets.len();
        for (k, moon) in self.record.moons.iter().enumerate() {
            let parent = self.planet_index[k];
            let (rel, vrel) = orbit_state(&moon.elements, t);
            snap.positions[first_moon + k] = snap.positions[parent] + rel;
            snap.velocities[first_moon + k] = snap.velocities[parent] + vrel;
        }
        snap
    }

    /// The body whose frame a ship at `point` moves in: a moon or planet when the point is inside its Hill
    /// sphere (a·(m / 3M)^(1/3) about its parent), otherwise the star pulling hardest.
    pub fn frame_body(&self, snap: &Snapshot, point: Vec3) -> usize {
        let first_planet = self.star_count();
        let first_moon = first_planet + self.record.planets.len();
        for (k, moon) in self.record.moons.iter().enumerate() {
            let parent = &self.bodies[self.planet_index[k]];
            let hill = moon.elements.a_m * libm::cbrt(moon.mass_kg / (3.0 * parent.mass_kg));
            if (snap.positions[first_moon + k] - point).length() < hill {
                return first_moon + k;
            }
        }
        for (k, planet) in self.record.planets.iter().enumerate() {
            let host: f64 = planet.host.iter().map(|&c| self.record.stars[c].mass_kg).sum();
            let hill = planet.elements.a_m * libm::cbrt(planet.mass_kg / (3.0 * host));
            if (snap.positions[first_planet + k] - point).length() < hill {
                return first_planet + k;
            }
        }
        (0..first_planet).max_by(|&a, &b| {
            let g = |k: usize| self.bodies[k].gm / (snap.positions[k] - point).length_squared().max(1.0);
            g(a).partial_cmp(&g(b)).unwrap().then(b.cmp(&a))
        }).unwrap()
    }

    /// Gravity at a point. Inside a body the distance is clamped to its radius.
    pub fn field(&self, snap: &Snapshot, point: Vec3) -> Field {
        let mut field = Field { g: 0.0, tidal: 0.0, acceleration: Vec3::ZERO, dominant: 0, dominant_g: -1.0 };
        for (k, body) in self.bodies.iter().enumerate() {
            let offset = snap.positions[k] - point;
            let r = offset.length().max(body.radius_m);
            let g = body.gm / (r * r);
            field.g += g;
            field.tidal += 2.0 * g / r;
            field.acceleration += offset.normalized() * g;
            if g > field.dominant_g {
                field.dominant_g = g;
                field.dominant = k;
            }
        }
        field
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gx_core::units::{AU, GM_SUN, M_SUN, R_SUN, YEAR};

    fn circular(a: f64, period: f64) -> Elements {
        Elements { a_m: a, e: 0.0, i: 0.0, node: 0.0, peri: 0.0, m0: 0.0, period_s: period }
    }

    #[test]
    fn kepler_periapse_and_apoapse() {
        let el = Elements { a_m: 2.0, e: 0.9, i: 0.3, node: 1.0, peri: 2.0, m0: 0.0, period_s: 100.0 };
        let (p, _) = orbit_state(&el, 0.0);
        assert!((p.length() - 0.2).abs() < 1e-12);
        let (p, _) = orbit_state(&el, 50.0);
        assert!((p.length() - 3.8).abs() < 1e-12);
        let (p0, _) = orbit_state(&el, 10.0);
        let (p1, _) = orbit_state(&el, 110.0);
        assert!((p0 - p1).length() < 1e-9);
    }

    #[test]
    fn velocity_is_the_derivative() {
        let el = Elements { a_m: 1.5e11, e: 0.3, i: 0.2, node: 0.4, peri: 1.1, m0: 0.7, period_s: YEAR };
        let (_, v) = orbit_state(&el, 1e6);
        let (a, _) = orbit_state(&el, 1e6 - 1.0);
        let (b, _) = orbit_state(&el, 1e6 + 1.0);
        let numeric = (b - a) / 2.0;
        assert!((numeric - v).length() / v.length() < 1e-6);
    }

    #[test]
    fn equal_binary_midpoint() {
        // Two 1 M☉ stars 1 au apart on a circular orbit: stars at ±0.5 au, midpoint g = 0.04744 m s⁻².
        let period = 2.0 * core::f64::consts::PI * (AU * AU * AU / (2.0 * GM_SUN)).sqrt();
        let star = |id: &str, elements| StarRecord { id: id.into(), name: id.into(), mass_kg: M_SUN, radius_m: R_SUN, elements, host: None };
        let record = SystemRecord { schema: SCHEMA.into(), id: "binary".into(), name: "binary".into(), position_pc: [0.0; 3],
                                    stars: vec![star("A", None), star("B", Some(circular(AU, period)))],
                                    planets: vec![], moons: vec![], stability: "stable".into() };
        let system = System::load(record).unwrap();
        let snap = system.snapshot(0.0);
        assert!((snap.positions[0].x + 0.5 * AU).abs() < 1e-3 && (snap.positions[1].x - 0.5 * AU).abs() < 1e-3);
        let field = system.field(&snap, Vec3::ZERO);
        assert!((field.g - 0.047_44).abs() < 1e-5, "{}", field.g);
        assert!(field.acceleration.length() < 1e-12);
        assert!((field.tidal - 1.268e-12).abs() < 1e-14, "{}", field.tidal);
    }

    #[test]
    fn two_pairs_place_each_pair_about_its_own_barycentre() {
        // (A, B) 1 au apart and (C, D) 1 au apart, the two pairs 100 au apart; all 1 M☉.
        let inner = 2.0 * core::f64::consts::PI * (AU * AU * AU / (2.0 * GM_SUN)).sqrt();
        let wide = 2.0 * core::f64::consts::PI * (1e6 * AU * AU * AU / (4.0 * GM_SUN)).sqrt();
        let star = |id: &str, elements, host: Option<Vec<usize>>| StarRecord { id: id.into(), name: id.into(), mass_kg: M_SUN, radius_m: R_SUN, elements, host };
        let mut record = SystemRecord { schema: SCHEMA.into(), id: "quad".into(), name: "quad".into(), position_pc: [0.0; 3],
                                        stars: vec![star("A", None, None), star("B", Some(circular(AU, inner)), None),
                                                    star("C", Some(circular(100.0 * AU, wide)), None), star("D", Some(circular(AU, inner)), Some(vec![2]))],
                                        planets: vec![], moons: vec![], stability: "stable".into() };
        let system = System::load(record.clone()).unwrap();
        let p = system.snapshot(0.0).positions;
        let mid = |i: usize, j: usize| (p[i] + p[j]) * 0.5;
        assert!(mid(0, 1).length() - 50.0 * AU < 1e-3 * AU && mid(2, 3).length() - 50.0 * AU < 1e-3 * AU);
        assert!(((p[1] - p[0]).length() - AU).abs() < 1e-3 && ((p[3] - p[2]).length() - AU).abs() < 1e-3);
        assert!((p[0] + p[1] + p[2] + p[3]).length() < 1e-3);
        // D about A alone (while B also orbits A) is not a hierarchy.
        record.stars[3].host = Some(vec![0]);
        assert!(System::load(record).is_err());
    }

    #[test]
    fn refuses_unstable_and_wrong_schema() {
        let star = StarRecord { id: "A".into(), name: "A".into(), mass_kg: M_SUN, radius_m: R_SUN, elements: None, host: None };
        let mut record = SystemRecord { schema: "orbits v0".into(), id: "x".into(), name: "x".into(), position_pc: [0.0; 3],
                                        stars: vec![star], planets: vec![], moons: vec![], stability: "stable".into() };
        assert!(matches!(System::load(record.clone()), Err(RecordError::Schema(_))));
        record.schema = SCHEMA.into();
        record.stability = "unstable".into();
        assert_eq!(System::load(record).unwrap_err(), RecordError::Unstable);
    }
}
