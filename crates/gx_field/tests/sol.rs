//! The real Solar System record (`prototype/galaxy_lab/data/sol_orbits_v1.json`, integration I1) loads and
//! puts bodies where they belong.

use gx_core::units::AU;
use gx_field::{System, SystemRecord};

fn sol() -> System {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../prototype/galaxy_lab/data/sol_orbits_v1.json");
    let record: SystemRecord = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    System::load(record).unwrap()
}

fn index(system: &System, name: &str) -> usize {
    system.bodies.iter().position(|b| b.name == name).unwrap()
}

#[test]
fn sol_loads_with_its_bodies() {
    let sol = sol();
    assert_eq!(sol.bodies[0].name, "Sun");
    assert_eq!(sol.record.planets.len(), 11); // eight planets and three dwarf planets
    assert_eq!(sol.record.moons.len(), 27);
}

#[test]
fn earth_and_moon_stay_at_real_distances() {
    let sol = sol();
    let (earth, moon, sun) = (index(&sol, "Earth"), index(&sol, "Moon"), 0);
    // J2000: the Earth's heliocentric ecliptic longitude is about 100.5 degrees.
    let snap = sol.snapshot(0.0);
    let p = snap.positions[earth] - snap.positions[sun];
    let longitude = p.y.atan2(p.x).to_degrees();
    assert!((longitude - 100.5).abs() < 1.0, "Earth longitude {longitude}");
    for day in [0.0, 50.0, 100.0, 183.0, 300.0] {
        let snap = sol.snapshot(day * 86_400.0);
        let r = (snap.positions[earth] - snap.positions[sun]).length() / AU;
        assert!((0.982..=1.018).contains(&r), "Earth at {r} au on day {day}");
        let d = (snap.positions[moon] - snap.positions[earth]).length() / 1000.0;
        assert!((360_000.0..=410_000.0).contains(&d), "Moon at {d} km on day {day}");
    }
}

#[test]
fn ships_near_a_planet_move_in_its_frame() {
    let sol = sol();
    let snap = sol.snapshot(1.0e6);
    let (earth, moon, mars) = (index(&sol, "Earth"), index(&sol, "Moon"), index(&sol, "Mars"));
    let up = gx_core::Vec3::new(0.0, 0.0, 1.0);
    assert_eq!(sol.frame_body(&snap, snap.positions[earth] + up * 1.0e7), earth);
    assert_eq!(sol.frame_body(&snap, snap.positions[moon] + up * 1.0e6), moon);
    assert_eq!(sol.frame_body(&snap, snap.positions[mars] + up * 1.0e7), mars);
    assert_eq!(sol.frame_body(&snap, gx_core::Vec3::new(3.0 * AU, 0.0, 0.0)), 0);
}

#[test]
fn uranus_moons_orbit_in_its_tipped_equator() {
    let sol = sol();
    for moon in sol.record.moons.iter().filter(|m| m.planet == "Uranus" && m.name != "Caliban") {
        let i = moon.elements.i.to_degrees();
        assert!((95.0..105.0).contains(&i), "{} inclination {i}", moon.name);
    }
}
