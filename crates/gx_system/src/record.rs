//! One generated system as a record (Python `system_view.system_record`, Phase 4e): what the map,
//! the postcards, interest scoring and the flight export all read, so they cannot disagree.
//! Orbit orientations and positions along orbits come from a separate "orbits v1" stream.

use crate::belts::{Belt, describe_belt, snow_line_au};
use crate::histories::{HISTORY_MODEL_VERSION, instabilities, system_log};
use crate::moons::{MOON_MODEL_VERSION, MoonSystem, system_worlds};
use crate::outer::{OUTER_MODEL_VERSION, dynamical_hosts, system_bodies};
use crate::planets::{EARTH_PER_JUPITER, PLANET_MODEL_VERSION, Planet, Population};
use crate::rogues::ROGUE_MODEL_VERSION;
use crate::worlds::{WORLD_MODEL_VERSION, World, host_for, hz_limit};
use gx_core::rng::{draw, key};
use gx_galaxy::Birth;
use gx_galaxy::binary::Outcome;
use gx_galaxy::model::{MODEL_VERSION, SUN};
use gx_galaxy::sampler::distance;
use gx_galaxy::stellar::{Kind, Star, StellarGrid};
use serde_json::{Value, json};
use std::f64::consts::PI;

pub const SYSTEM_VIEW_VERSION: u32 = 3;
const LETTERS: [&str; 12] = ["A", "B", "C", "D", "E", "F", "G", "H", "I", "J", "K", "L"];

/// Versions of every generator stage (Rust implementation).
pub fn versions() -> Value {
    json!({"implementation": "rust", "model": MODEL_VERSION, "planets": PLANET_MODEL_VERSION, "outer": OUTER_MODEL_VERSION,
           "worlds": WORLD_MODEL_VERSION, "moons": MOON_MODEL_VERSION, "histories": HISTORY_MODEL_VERSION,
           "rogues": ROGUE_MODEL_VERSION, "system_view": SYSTEM_VIEW_VERSION})
}

pub fn star_name(kind: Kind) -> &'static str {
    match kind {
        Kind::O => "O star",
        Kind::B => "B star",
        Kind::A => "A star",
        Kind::F => "F star",
        Kind::G => "G star",
        Kind::K => "K dwarf",
        Kind::M => "M dwarf",
        Kind::L => "ultracool dwarf",
        Kind::PreMainSequence => "young star",
        Kind::Evolved => "giant star",
        Kind::WhiteDwarf => "white dwarf",
        Kind::BrownDwarf => "brown dwarf",
        Kind::NeutronStar => "neutron star",
        Kind::BlackHole => "black hole",
        Kind::WolfRayet => "Wolf–Rayet star",
    }
}

fn join(parts: &[String]) -> String {
    match parts.len() {
        0 => String::new(),
        1 => parts[0].clone(),
        n => format!("{} and {}", parts[..n - 1].join(", "), parts[n - 1]),
    }
}

/// "binary", "triple", "quadruple", …
pub fn size_name(stars: usize) -> &'static str {
    match stars {
        1 => "single",
        2 => "binary",
        3 => "triple",
        4 => "quadruple",
        5 => "quintuple",
        6 => "sextuple",
        _ => "multiple",
    }
}

fn capitalise(text: &str) -> String {
    let mut chars = text.chars();
    chars.next().map_or_else(String::new, |c| c.to_uppercase().collect::<String>() + chars.as_str())
}

/// "K dwarf with 2 sub-Neptunes and an asteroid belt".
pub fn summary(stars: &[Star], labels: &[String]) -> String {
    let names: Vec<&str> = stars.iter().map(|s| star_name(s.kind)).collect();
    let head = match names.len() {
        1 => names[0].to_string(),
        2 => names.join(" and "),
        n => format!("{}: {}", crate::record::size_name(n), names.join(", ")),
    };
    if labels.is_empty() {
        return format!("{} with no planets or belts", capitalise(&head));
    }
    // Counter.most_common: by count, ties in first-seen order.
    let mut kinds: Vec<(String, usize)> = Vec::new();
    for label in labels {
        match kinds.iter_mut().find(|(k, _)| k == label) {
            Some((_, n)) => *n += 1,
            None => kinds.push((label.clone(), 1)),
        }
    }
    kinds.sort_by(|a, b| b.1.cmp(&a.1));
    let parts: Vec<String> = kinds
        .iter()
        .map(|(kind, count)| if *count > 1 { format!("{count} {kind}s") } else { format!("a{} {kind}", if "aeiou".contains(&kind[..1]) { "n" } else { "" }) })
        .collect();
    format!("{} with {}", capitalise(&head), join(&parts))
}

/// '' for a single star, 'star 2', or 'around stars 1 and 2'.
pub fn host_name(components: &[u8], stars: usize) -> String {
    if components.len() == 1 {
        return if stars > 1 { format!("star {}", components[0] + 1) } else { String::new() };
    }
    format!("around stars {}", components.iter().map(|c| (c + 1).to_string()).collect::<Vec<_>>().join(" and "))
}

fn host_letters(components: &[u8], size: usize) -> String {
    if size == 1 { String::new() } else { components.iter().map(|&c| LETTERS[c as usize]).collect() }
}

fn host_label(components: &[u8], size: usize) -> String {
    if size == 1 {
        "Star".into()
    } else if components.len() == 1 {
        format!("Star {}", LETTERS[components[0] as usize])
    } else {
        format!("Stars {}", join(&components.iter().map(|&c| LETTERS[c as usize].to_string()).collect::<Vec<_>>()))
    }
}

/// Game designation, outward from the host: b, c, d … (A b, AB c in multiple systems).
pub fn designation(letters: &str, index: usize) -> String {
    let suffix = if index < 25 { ((b'a' + index as u8 + 1) as char).to_string() } else { (index + 1).to_string() };
    if letters.is_empty() { suffix } else { format!("{letters} {suffix}") }
}

/// Uniform [0, 1) of the canonical orbits v1 stream for an object (namespace + ID parts) and purpose.
pub fn orbit_fraction(seed: u64, parts: &[i64], purpose: &str) -> f64 {
    draw(&key(seed, b"orbits v1", parts), purpose.as_bytes(), 0)
}

pub fn orbit_angle(seed: u64, parts: &[i64], purpose: &str) -> f64 {
    2.0 * PI * orbit_fraction(seed, parts, purpose)
}

fn round6(x: f64) -> f64 {
    (x * 1e6).round() / 1e6
}

fn display(node: f64, peri: f64, m0: f64) -> Value {
    let deg = |a: f64| round6((a * 180.0 / PI).rem_euclid(360.0));
    json!({"periapse_deg": deg(node + peri), "mean_anomaly_deg": deg(m0)})
}

fn habitable_zone_au(luminosity: Option<f64>, temperature: Option<f64>) -> Value {
    let (Some(l), Some(t)) = (luminosity, temperature) else {
        return Value::Null;
    };
    let r = |edge| (l / hz_limit(edge, t)).sqrt();
    json!({"optimistic_inner": r("recent_venus"), "conservative_inner": r("runaway_greenhouse"),
           "conservative_outer": r("maximum_greenhouse"), "optimistic_outer": r("early_mars")})
}

/// "1.2× asteroid belt" below 100 times the asteroid belt (4×10⁻⁴ M⊕), else "0.31 M⊕".
pub fn mass_label(mass_earth: f64) -> String {
    let ratio = mass_earth / 4.0e-4;
    if ratio < 100.0 { format!("{}× asteroid belt", format_g2(ratio)) } else { format!("{} M⊕", format_g2(mass_earth)) }
}

/// Python's `{:.2g}`.
pub fn format_g2(value: f64) -> String {
    if value == 0.0 {
        return "0".into();
    }
    let exponent = value.abs().log10().floor() as i32;
    let rounded: f64 = format!("{:.1e}", value).parse().unwrap();
    let exponent = if rounded.abs() >= 10f64.powi(exponent + 1) { exponent + 1 } else { exponent };
    if !(-4..2).contains(&exponent) {
        let text = format!("{:.1e}", value);
        let (mantissa, exp) = text.split_once('e').unwrap();
        let mantissa = mantissa.trim_end_matches('0').trim_end_matches('.');
        let exp: i32 = exp.parse().unwrap();
        return format!("{mantissa}e{}{:02}", if exp < 0 { '-' } else { '+' }, exp.abs());
    }
    let decimals = (1 - exponent).max(0) as usize;
    let text = format!("{:.*}", decimals, rounded);
    if text.contains('.') { text.trim_end_matches('0').trim_end_matches('.').to_string() } else { text }
}

#[allow(clippy::too_many_arguments)]
fn planet_card(seed: u64, planet: &Planet, world: &World, moons: &MoonSystem, components: &[u8], stars: usize, letters: &str, order: usize, host_node: f64, host_median: f64) -> Value {
    let mut parts = vec![0];
    parts.extend(&planet.host_id);
    parts.push(planet.index as i64);
    let offset = planet.inclination_deg - host_median;
    let node = host_node + if offset < 0.0 { PI } else { 0.0 };
    let inclination = offset.abs() * PI / 180.0;
    let (peri, m0) = (orbit_angle(seed, &parts, "peri"), orbit_angle(seed, &parts, "m0"));
    let moon_rows: Vec<Value> = moons
        .moons
        .iter()
        .enumerate()
        .map(|(k, m)| {
            let mut moon_parts = parts.clone();
            moon_parts[0] = 1;
            moon_parts.push(k as i64);
            let retrograde = m.origin == "captured retrograde";
            json!({"index": k, "origin": m.origin, "mass_earth": m.mass_earth, "radius_earth": m.radius_earth,
                   "distance_rp": m.distance_rp, "period_hours": m.period_hours, "eccentricity": m.eccentricity,
                   "composition": m.composition, "volcanic": m.tidal_heat_w_m2 > 1.0, "locked": m.locked,
                   "orbit": {"i": inclination + if retrograde { PI } else { 0.0 }, "node": node,
                             "peri": orbit_angle(seed, &moon_parts, "peri"), "m0": orbit_angle(seed, &moon_parts, "m0")}})
        })
        .collect();
    json!({
        "host": components, "host_name": host_name(components, stars),
        "designation": designation(letters, order), "description": world.label(),
        "population": planet.population.name(), "semimajor_au": planet.semimajor_au, "period_days": planet.period_days,
        "mass_earth": planet.mass_earth, "radius_earth": planet.radius_earth,
        "mass_jupiter": planet.mass_earth / EARTH_PER_JUPITER, "eccentricity": planet.eccentricity,
        "inclination_to_view_deg": planet.inclination_deg,
        "equilibrium_k": world.equilibrium_k, "surface_k": world.surface_temperature_k,
        "atmosphere": world.atmosphere, "surface": world.surface, "water": world.water, "climate": world.climate,
        "spin": world.spin, "day_hours": world.day_hours, "bulk": world.bulk,
        "composition_status": world.composition_status,
        "density_g_cm3": world.density_g_cm3, "gravity_m_s2": world.gravity_m_s2, "flux_earth": world.flux_earth,
        "habitable_zone": world.habitable_zone,
        "in_habitable_zone": world.habitable_zone == "conservative" && planet.population != Population::Giant,
        "potentially_habitable": world.potentially_habitable(),
        "moons": moon_rows,
        "rings": moons.rings, "ring_outer_rp": moons.ring_outer_rp, "irregular_moons": moons.irregular_moons,
        "index": planet.index, "host_id": planet.host_id,
        "orbit": {"i": inclination, "node": node, "peri": peri, "m0": m0},
        "display": display(node, peri, m0),
    })
}

fn belt_card(belt: &Belt, components: &[u8], stars: usize) -> Value {
    json!({"host": components, "host_name": host_name(components, stars), "description": describe_belt(belt),
           "kind": belt.kind.name(), "inner_au": belt.inner_au, "outer_au": belt.outer_au, "mass_earth": belt.mass_earth,
           "mass_label": mass_label(belt.mass_earth), "composition": belt.composition.name(),
           "temperature_k": belt.temperature_k, "game_belt": belt.is_game_belt(),
           "largest_body_km": belt.largest_body_km, "large_bodies": belt.large_bodies,
           "dwarf_planets": belt.has_dwarf_planets()})
}

fn median(values: &mut [f64]) -> f64 {
    values.sort_by(f64::total_cmp);
    let n = values.len();
    if n % 2 == 1 { values[n / 2] } else { 0.5 * (values[n / 2 - 1] + values[n / 2]) }
}

pub fn binary_state_name(outcome: Outcome) -> &'static str {
    match outcome {
        Outcome::Merger => "merger product",
        Outcome::CommonEnvelope => "post-common-envelope binary",
        Outcome::EnvelopeMerger => "envelope merger",
        Outcome::StableTransfer => "mass transfer survivor",
        Outcome::Transferring => "Algol",
        Outcome::Contact => "contact binary",
        Outcome::ContactMerger => "contact merger",
        Outcome::Cataclysmic => "cataclysmic variable",
        Outcome::SupernovaBound => "supernova binary",
        Outcome::SupernovaDisrupted => "runaway",
        Outcome::SupernovaCollision => "supernova collision",
        Outcome::XrayBinary => "X-ray binary",
    }
}

/// True when a rejuvenated star is still on the main sequence even though a lone star of the same
/// mass at the system's age would already have evolved off it.
pub fn is_blue_straggler(birth: &Birth, star: &Star, grid: &StellarGrid) -> bool {
    let Some(r) = birth.evolution.rejuvenated.filter(|r| birth.age_gyr >= r.from_gyr) else {
        return false;
    };
    if !matches!(star.kind, Kind::O | Kind::B | Kind::A | Kind::F | Kind::G | Kind::K | Kind::M) {
        return false;
    }
    let lone = grid.evolve(&Birth::single(r.mass, birth.age_gyr, birth.feh));
    matches!(lone.kind, Kind::Evolved | Kind::WhiteDwarf | Kind::NeutronStar | Kind::BlackHole)
}

/// Surface [Ba/Fe] (dex) from AGB wind accretion, mixed through the convective envelope (80% of a
/// giant's mass, 20% of a dwarf's). Restricted to living hydrogen-burning / giant stars (never
/// awarded to compact remnants or brown dwarfs).
pub fn barium_dex(birth: &Birth, star: &Star) -> Option<f64> {
    if !matches!(star.kind, Kind::O | Kind::B | Kind::A | Kind::F | Kind::G | Kind::K | Kind::M | Kind::Evolved) {
        return None;
    }
    let acc = birth.evolution.accreted.filter(|a| birth.age_gyr >= a.from_gyr)?;
    let mixed = if star.kind == Kind::Evolved { 0.8 * star.mass } else { 0.2 * star.mass };
    Some(acc.barium_dex(mixed))
}

pub fn id_text(parts: &[i64]) -> String {
    parts.iter().map(i64::to_string).collect::<Vec<_>>().join(":")
}

/// Everything the map, postcards, interest and flight export show for one system (members sorted
/// by component).
pub fn system_record(seed: u64, members: &[Birth], grid: &StellarGrid) -> Value {
    let size = members.len();
    let stars: Vec<Star> = members.iter().map(|b| grid.evolve(b)).collect();
    let bodies = system_bodies(seed, members, &stars, grid, None);
    let worlds = system_worlds(seed, members, &stars, &bodies);
    let limits: Vec<(Vec<u8>, (f64, f64))> = dynamical_hosts(members).into_iter().map(|h| (h.components, h.allowed)).collect();
    let (mut planets, mut belts, mut labels, mut hosts) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for entry in &bodies.hosts {
        let components = &entry.host;
        let letters = host_letters(components, size);
        let mut rows: Vec<&crate::moons::WorldRow> = worlds.iter().find(|(h, _)| h == components).map(|(_, r)| r.iter().collect()).unwrap_or_default();
        rows.sort_by(|a, b| a.planet.semimajor_au.total_cmp(&b.planet.semimajor_au));
        if !rows.is_empty() {
            let host_median = median(&mut rows.iter().map(|r| r.planet.inclination_deg).collect::<Vec<_>>());
            let mut node_parts = vec![3];
            node_parts.extend(&rows[0].planet.host_id);
            let host_node = orbit_angle(seed, &node_parts, "node");
            for (order, row) in rows.iter().enumerate() {
                labels.push(row.world.label());
                planets.push(planet_card(seed, &row.planet, &row.world, &row.moons, components, size, &letters, order, host_node, host_median));
            }
        }
        for belt in &entry.belts {
            labels.push(describe_belt(belt));
            belts.push(belt_card(belt, components, size));
        }
        let host = host_for(components, members, &stars);
        let (floor_au, ceiling_au) = limits.iter().find(|(c, _)| c == components).unwrap().1;
        hosts.push(json!({
            "components": components, "letters": letters, "label": host_label(components, size),
            "planets": rows.len(), "belts": entry.belts.len(),
            "luminosity": host.luminosity, "temperature": host.temperature, "flags": host.flags,
            "habitable_zone_au": habitable_zone_au(host.luminosity, host.temperature),
            "snow_line_au": host.snow_line_au(),
            "placement_limits_au": [floor_au, if ceiling_au.is_finite() { Some(ceiling_au) } else { None }],
            "widening": host.widening()}));
    }
    planets.sort_by(|a, b| {
        let host = |p: &Value| p["host"].as_array().unwrap().iter().map(|v| v.as_u64().unwrap()).collect::<Vec<_>>();
        host(a).cmp(&host(b)).then(a["semimajor_au"].as_f64().unwrap().total_cmp(&b["semimajor_au"].as_f64().unwrap()))
    });
    let star_rows: Vec<Value> = members
        .iter()
        .zip(&stars)
        .map(|(birth, star)| {
            let orbit = birth.orbit.as_ref().map(|o| {
                let mut parts = vec![2];
                parts.extend(birth.system_id());
                parts.push(birth.component as i64);
                let (peri, m0) = (orbit_angle(seed, &parts, "peri"), orbit_angle(seed, &parts, "m0"));
                json!({"host": o.host, "semimajor_au": o.semimajor_au, "eccentricity": o.eccentricity, "period_days": o.period_days,
                       "elements": {"i": 0.0, "node": 0.0, "peri": peri, "m0": m0}, "display": display(0.0, peri, m0)})
            });
            let binary_state = birth.evolution.last_outcome.map(binary_state_name);
            let blue_straggler = is_blue_straggler(birth, star, grid);
            let ba_dex = barium_dex(birth, star);
            let barium_star = ba_dex.is_some_and(|d| d >= 0.25);
            let runaway_km_s = birth.evolution.runaway.filter(|r| birth.age_gyr >= r.from_gyr).map(|r| r.speed_km_s);
            let rejuvenated_from_gyr = birth.evolution.rejuvenated.filter(|r| birth.age_gyr >= r.from_gyr).map(|r| r.from_gyr);
            let stripped_from_gyr = birth.evolution.stripped.filter(|s| birth.age_gyr >= s.from_gyr).map(|s| s.from_gyr);
            json!({"component": birth.component, "letter": LETTERS[birth.component as usize], "id": birth.id_text(),
                   "kind": star.kind.name(), "name": star_name(star.kind),
                   "birth_mass": birth.initial_mass, "mass": star.mass, "temperature": star.temperature,
                   "luminosity": star.luminosity, "radius_rsun": star.radius(),
                   "separation_au": birth.orbit.as_ref().map(|o| o.semimajor_au), "orbit": orbit,
                   "binary_state": binary_state, "blue_straggler": blue_straggler,
                   "barium_dex": ba_dex, "barium_star": barium_star,
                   "runaway_km_s": runaway_km_s,
                   "rejuvenated_from_gyr": rejuvenated_from_gyr,
                   "stripped_from_gyr": stripped_from_gyr})
        })
        .collect();
    let lead = &members[0];
    let history: Vec<Value> = system_log(seed, members, &stars, &bodies, &worlds).into_iter().map(|(t, text)| json!({"myr": t, "text": text})).collect();
    let events: Vec<Value> = instabilities(seed, members, &bodies)
        .into_iter()
        .map(|e| json!({"host": e.host, "time_myr": e.time_myr, "trigger": e.trigger.name(), "ejected_mass_earth": e.ejected_mass_earth}))
        .collect();
    json!({
        "id": id_text(&lead.system_id()), "pc": lead.position_pc,
        "distance_pc": distance(lead.position_pc, SUN), "age_gyr": lead.age_gyr, "feh": lead.feh,
        "snow_line_au": snow_line_au(lead.initial_mass),
        "stars": star_rows, "hosts": hosts, "planets": planets, "belts": belts,
        "history": history, "instabilities": events,
        "summary": summary(&stars, &labels),
    })
}

/// A marker for a star on the map (Python `inspection.star_record`).
pub fn star_marker(birth: &Birth, star: &Star) -> Value {
    let r = |v: f64, d: i32| (v * 10f64.powi(d)).round() / 10f64.powi(d);
    json!({"id": birth.id_text(), "kind": star.kind.name(), "pc": birth.position_pc.map(|v| r(v, 6)),
           "mass": r(star.mass, 5), "birth_mass": r(birth.initial_mass, 5), "age_gyr": r(birth.age_gyr, 6),
           "feh": r(birth.feh, 3), "temperature": star.temperature.map(|t| t.round()), "luminosity": star.luminosity,
           "absolute_g": star.absolute_g, "group_id": birth.group_id.map(|g| id_text(&g))})
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn python_number_formats() {
        // Python: f"{x:.2g}"
        for (x, expected) in [(0.5, "0.5"), (1.234, "1.2"), (12.6, "13"), (99.6, "1e+02"), (0.000123, "0.00012"), (0.0000123, "1.2e-05"), (3.0, "3")] {
            assert_eq!(format_g2(x), expected, "{x}");
        }
        assert_eq!(designation("", 0), "b");
        assert_eq!(designation("AB", 2), "AB d");
    }

    #[test]
    fn binary_evolution_fields_logs_and_traits_appear_in_records() {
        use gx_galaxy::binary::{Outcome, evolve_system};
        use gx_galaxy::multiplicity::{DAYS_PER_YEAR, Orbit};
        use gx_galaxy::stellar::{Accreted, Evolution, InteractionRecord, Rejuvenated, Runaway};
        let grid = StellarGrid::get();
        // 1. Synthetic blue-straggler merger + barium + runaway record.
        let mut birth = Birth::single(0.9, 10.0, 0.0);
        birth.evolution = Evolution {
            rejuvenated: Some(Rejuvenated { from_gyr: 8.0, mass: 1.3, shift_gyr: 7.5 }),
            stripped: None,
            last_outcome: Some(Outcome::Merger),
            events: [Some(InteractionRecord { outcome: Outcome::Merger, time_gyr: 8.0, event_id: 0, is_donor: true }), None, None, None],
            accreted: Some(Accreted { from_gyr: 5.0, mass: 0.1, agb_ba_dex: 1.0 }),
            runaway: Some(Runaway {
                from_gyr: 0.01,
                speed_km_s: 45.0,
                presupernova_mass: 15.0,
                remnant_mass: 1.4,
                original_component: 1,
                black_hole: false,
            }),
        };
        let rec = system_record(42, &[birth], grid);
        let st = &rec["stars"][0];
        assert_eq!(st["binary_state"], "merger product");
        assert_eq!(st["blue_straggler"], true);
        assert_eq!(st["barium_star"], true);
        assert_eq!(st["runaway_km_s"], 45.0);
        let log: Vec<&str> = rec["history"].as_array().unwrap().iter().filter_map(|e| e["text"].as_str()).collect();
        assert!(log.iter().any(|l| l.contains("blue straggler")), "{log:?}");
        assert!(log.iter().any(|l| l.contains("runaway")), "{log:?}");
        assert!(log.iter().any(|l| l.contains("barium star")), "{log:?}");
        let traits = crate::interest::system_traits(&rec, None);
        for key in ["merger_product", "blue_straggler", "barium_star", "runaway_star"] {
            assert!(traits.contains_key(key), "missing trait {key} in {:?}", traits.keys().collect::<Vec<_>>());
        }

        // 2. White dwarfs must NOT receive barium_dex / barium_star traits.
        let mut wd_birth = Birth::single(2.0, 10.0, 0.0);
        wd_birth.evolution.accreted = Some(Accreted { from_gyr: 1.0, mass: 0.1, agb_ba_dex: 1.0 });
        let wd_star = grid.evolve(&wd_birth);
        assert_eq!(wd_star.kind, Kind::WhiteDwarf);
        assert_eq!(barium_dex(&wd_birth, &wd_star), None);
        let wd_rec = system_record(42, &[wd_birth], grid);
        assert_eq!(wd_rec["stars"][0]["barium_star"], false);
        assert!(!crate::interest::system_traits(&wd_rec, None).contains_key("barium_star"));

        // 3. Generator-to-record integration: evolve_system -> Birth -> system_record -> histories & traits.
        let (mut m, mut o) = (
            vec![1.0, 0.3],
            vec![Orbit { host: vec![0], period_days: DAYS_PER_YEAR * libm::sqrt(1.0 / 1.3), semimajor_au: 1.0, eccentricity: 0.0 }],
        );
        let (ev, _) = evolve_system(&mut m, &mut o, 13.0, 0.0, &[0u8; 16], 1);
        let mut b0 = Birth::single(m[0], 13.0, 0.0);
        b0.system_size = 2;
        b0.evolution = ev[0];
        let mut b1 = Birth::single(m[1], 13.0, 0.0);
        b1.component = 1;
        b1.system_size = 2;
        b1.orbit = Some(o[0].clone());
        b1.evolution = ev[1];
        let ce_rec = system_record(42, &[b0, b1], grid);
        assert_eq!(ce_rec["stars"][0]["binary_state"], "post-common-envelope binary");
        assert!(crate::interest::system_traits(&ce_rec, None).contains_key("post_common_envelope"));
        let ce_log: Vec<&str> = ce_rec["history"].as_array().unwrap().iter().filter_map(|e| e["text"].as_str()).collect();
        assert!(ce_log.iter().any(|l| l.contains("common envelope")), "{ce_log:?}");
    }
}
