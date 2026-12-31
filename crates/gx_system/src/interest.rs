//! Phase 5a: how unusual a system is, calibrated against the solar neighbourhood (Python
//! `interest.py`; specs/phase-5-interest.md).
//!
//! Traits are yes/no facts read from a system record. Each family contributes the surprisal
//! −log₁₀ f of its strongest trait among those rarer than 1 in 10 in the reference sample; the raw
//! score adds them rarest first with weights 1, 0.1, 0.01, …; interest is the empirical rarity of
//! that raw score: I = −log₁₀(share of reference systems scoring at least as high).

use crate::record::versions;
use serde_json::{Map, Value, json};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::OnceLock;

pub const INTEREST_SCHEMA_VERSION: u32 = 1;
pub const SCORER_VERSION: u32 = 4;
const DECAY: f64 = 0.1;
const INCLUDE_BELOW: f64 = 0.1;
const EXTREME_QUANTILE: f64 = 0.999;
pub const CALIBRATION_SEEDS: std::ops::Range<u64> = 42..52;
pub const CALIBRATION_RADIUS_PC: f64 = 25.0;
const TIERS: [(f64, &str); 3] = [(4.0, "exceptional"), (3.0, "remarkable"), (2.0, "notable")];
const WATER_FAMILY: &str = "liquid water";

type Finder = Box<dyn Fn(&Value) -> Vec<String> + Send + Sync>;

pub struct Trait {
    pub key: String,
    pub family: String,
    pub label: String,
    find: Finder,
    /// A planet badge.
    pub planet: bool,
}

fn f(v: &Value) -> f64 {
    v.as_f64().unwrap_or(f64::NAN)
}

fn s<'a>(v: &'a Value) -> &'a str {
    v.as_str().unwrap_or("")
}

fn arr(v: &Value) -> &[Value] {
    v.as_array().map(Vec::as_slice).unwrap_or(&[])
}

fn named(r: &Value, star: &Value) -> String {
    if arr(&r["stars"]).len() > 1 { format!("star {}", s(&star["letter"])) } else { String::new() }
}

fn stars(test: impl Fn(&Value) -> bool + Send + Sync + 'static) -> Finder {
    Box::new(move |r| arr(&r["stars"]).iter().filter(|st| test(st)).map(|st| named(r, st)).collect())
}

fn system(test: impl Fn(&Value) -> bool + Send + Sync + 'static) -> Finder {
    Box::new(move |r| if test(r) { vec![String::new()] } else { vec![] })
}

fn planets(test: impl Fn(&Value, &Value) -> bool + Send + Sync + 'static) -> Finder {
    Box::new(move |r| arr(&r["planets"]).iter().filter(|p| test(p, r)).map(|p| s(&p["designation"]).to_string()).collect())
}

fn moons(test: impl Fn(&Value, &Value) -> bool + Send + Sync + 'static) -> Finder {
    planets(move |p, _| arr(&p["moons"]).iter().any(|m| test(m, p)))
}

fn giant(p: &Value) -> bool {
    s(&p["population"]) == "giant"
}

fn kind_is(k: &'static str) -> impl Fn(&Value) -> bool + Send + Sync {
    move |st| s(&st["kind"]) == k
}

fn description_is(label: &'static str) -> impl Fn(&Value, &Value) -> bool + Send + Sync {
    move |p, _| s(&p["description"]) == label
}

fn t(key: &str, family: &str, label: &str, find: Finder, planet: bool) -> Trait {
    Trait { key: key.into(), family: family.into(), label: label.into(), find, planet }
}

const WORLD_LABELS: [&str; 13] = [
    "lava world", "desert world", "hothouse world", "frozen water world", "water world", "frozen world", "hot airless rock",
    "airless rock", "hot gas dwarf", "gas dwarf", "ice giant", "sub-Saturn", "gas giant",
];

pub fn traits() -> &'static [Trait] {
    static TRAITS: OnceLock<Vec<Trait>> = OnceLock::new();
    TRAITS.get_or_init(|| {
        let remnant = |k: &str| matches!(k, "White dwarf" | "Neutron star" | "Black hole" | "Brown dwarf");
        let mut out = vec![
            t("star_o", "O star", "O star", stars(kind_is("O")), false),
            t("star_b", "B star", "B star", stars(kind_is("B")), false),
            t("star_a", "A star", "A star", stars(kind_is("A")), false),
            t("star_wolf_rayet", "Wolf–Rayet star", "Wolf–Rayet star", stars(kind_is("Wolf–Rayet")), false),
            t("star_giant", "giant star", "giant star", stars(kind_is("Evolved")), false),
            t("star_young", "young star", "young star still contracting", stars(kind_is("Pre-main sequence")), false),
            t("star_white_dwarf", "white dwarf", "white dwarf", stars(kind_is("White dwarf")), false),
            t("star_neutron", "neutron star", "neutron star", stars(kind_is("Neutron star")), false),
            t("star_black_hole", "black hole", "black hole", stars(kind_is("Black hole")), false),
            t("binary", "multiplicity", "binary star", system(|r| arr(&r["stars"]).len() == 2), false),
            t("triple", "multiplicity", "triple star", system(|r| arr(&r["stars"]).len() == 3), false),
            t("quadruple", "multiplicity", "four or more stars", system(|r| arr(&r["stars"]).len() >= 4), false),
            t("close_binary", "close binary", "stars orbiting each other in under 10 days", stars(|st| !st["orbit"].is_null() && f(&st["orbit"]["period_days"]) < 10.0), false),
            t("eccentric_binary", "eccentric binary", "stars on a very stretched orbit (e > 0.8)", stars(|st| !st["orbit"].is_null() && f(&st["orbit"]["eccentricity"]) > 0.8), false),
            t(
                "white_dwarf_companion",
                "white dwarf companion",
                "white dwarf with a living companion star",
                system(move |r| arr(&r["stars"]).iter().any(|st| s(&st["kind"]) == "White dwarf") && arr(&r["stars"]).iter().any(|st| !remnant(s(&st["kind"])))),
                false,
            ),
            t("contact_binary", "contact binary", "contact binary (W UMa)", system(|r| arr(&r["stars"]).iter().any(|st| s(&st["binary_state"]) == "contact binary")), false),
            t("algol", "Algol", "Algol-type semi-detached binary", system(|r| arr(&r["stars"]).iter().any(|st| s(&st["binary_state"]) == "Algol")), false),
            t("blue_straggler", "blue straggler", "blue straggler", stars(|st| st["blue_straggler"].as_bool() == Some(true)), false),
            t(
                "post_common_envelope",
                "post-common-envelope binary",
                "post-common-envelope binary",
                system(|r| arr(&r["stars"]).iter().any(|st| s(&st["binary_state"]) == "post-common-envelope binary")),
                false,
            ),
            t(
                "cataclysmic_variable",
                "cataclysmic variable",
                "cataclysmic variable",
                system(|r| arr(&r["stars"]).iter().any(|st| s(&st["binary_state"]) == "cataclysmic variable")),
                false,
            ),
            t("barium_star", "barium star", "barium star", stars(|st| st["barium_star"].as_bool() == Some(true)), false),
            t(
                "merger_product",
                "merger product",
                "stellar merger product",
                stars(|st| matches!(s(&st["binary_state"]), "merger product" | "contact merger" | "envelope merger" | "supernova collision")),
                false,
            ),
            t("xray_binary", "X-ray binary", "X-ray binary", system(|r| arr(&r["stars"]).iter().any(|st| s(&st["binary_state"]) == "X-ray binary")), false),
            t("runaway_star", "runaway star", "runaway star from a disrupted supernova pair", stars(|st| !st["runaway_km_s"].is_null()), false),
            t("metal_poor", "metallicity", "metal-poor stars (iron below a third of the Sun's)", system(|r| f(&r["feh"]) < -0.5), false),
            t("metal_rich", "metallicity", "metal-rich stars (iron twice the Sun's)", system(|r| f(&r["feh"]) > 0.3), false),
            t("very_old", "very old", "older than 10 billion years", system(|r| f(&r["age_gyr"]) > 10.0), false),
            t("planets_8", "many planets", "8 or more planets", system(|r| arr(&r["planets"]).len() >= 8), false),
            t("planets_12", "many planets", "12 or more planets", system(|r| arr(&r["planets"]).len() >= 12), false),
            t("hot_jupiter", "hot giant", "hot Jupiter (giant on an orbit under 10 days)", planets(|p, _| giant(p) && f(&p["period_days"]) < 10.0), true),
            t(
                "lonely_hot_jupiter",
                "hot giant",
                "lonely hot Jupiter (no other planet within 50 days)",
                planets(|p, r| {
                    giant(p) && f(&p["period_days"]) < 10.0 && !arr(&r["planets"]).iter().any(|q| !std::ptr::eq(q, p) && q["host"] == p["host"] && f(&q["period_days"]) < 50.0)
                }),
                true,
            ),
            t("warm_jupiter", "warm giant", "warm Jupiter (giant on a 10–200 day orbit)", planets(|p, _| giant(p) && (10.0..200.0).contains(&f(&p["period_days"]))), true),
            t("giant_10", "wide giant", "giant planet beyond 10 au", planets(|p, _| f(&p["mass_earth"]) >= 30.0 && f(&p["semimajor_au"]) > 10.0), true),
            t("giant_30", "wide giant", "giant planet beyond 30 au", planets(|p, _| f(&p["mass_earth"]) >= 30.0 && f(&p["semimajor_au"]) > 30.0), true),
            t(
                "both_stars",
                "both stars",
                "planets around both stars of a binary",
                system(|r| arr(&r["planets"]).iter().any(|p| p["host"] == json!([0])) && arr(&r["planets"]).iter().any(|p| p["host"] == json!([1]))),
                false,
            ),
            t("circumbinary", "circumbinary", "planets orbiting two stars at once", planets(|p, _| arr(&p["host"]).len() >= 2), true),
            t(
                "white_dwarf_planets",
                "white dwarf planets",
                "planets that survived their star becoming a white dwarf",
                planets(|p, r| {
                    let host = arr(&p["host"]);
                    host.len() == 1 && s(&r["stars"][host[0].as_u64().unwrap() as usize]["kind"]) == "White dwarf"
                }),
                true,
            ),
            t(
                "two_belts",
                "two belts",
                "two asteroid belts around one star (Solar-like layout)",
                system(|r| {
                    let mut hosts: HashMap<String, usize> = HashMap::new();
                    for b in arr(&r["belts"]).iter().filter(|b| b["game_belt"].as_bool() == Some(true)) {
                        *hosts.entry(b["host"].to_string()).or_default() += 1;
                    }
                    hosts.values().any(|n| *n >= 2)
                }),
                false,
            ),
            t("dwarf_planets", "dwarf planets", "belt with surviving dwarf planets", system(|r| arr(&r["belts"]).iter().any(|b| b["dwarf_planets"].as_bool() == Some(true))), false),
            t("massive_belt", "massive belt", "belt heavier than a tenth of Earth", system(|r| arr(&r["belts"]).iter().any(|b| f(&b["mass_earth"]) > 0.1)), false),
            t("ejection", "ejection", "a planet was thrown out of the system", system(|r| arr(&r["instabilities"]).iter().any(|e| !e["ejected_mass_earth"].is_null())), false),
            t("ejected_giant", "ejection", "a giant planet was thrown out of the system", system(|r| arr(&r["instabilities"]).iter().any(|e| e["ejected_mass_earth"].as_f64().unwrap_or(0.0) >= 95.0)), false),
        ];
        for label in WORLD_LABELS {
            let key = format!("world_{}", label.replace([' ', '-'], "_"));
            out.push(t(&key, &format!("world {label}"), label, planets(description_is(label)), true));
        }
        let habitable = |p: &Value| p["potentially_habitable"].as_bool() == Some(true);
        out.extend([
            t("world_hot_jupiter_label", "hot giant", "scorching giant (hot Jupiter)", planets(description_is("hot Jupiter")), true),
            t("ocean_world", WATER_FAMILY, "ocean world", planets(description_is("ocean world")), true),
            t("temperate_world", WATER_FAMILY, "temperate world with land and seas", planets(description_is("temperate world")), true),
            t("potentially_habitable", WATER_FAMILY, "potentially habitable world", planets(move |p, _| habitable(p)), true),
            t("two_habitable", WATER_FAMILY, "two or more potentially habitable worlds", system(move |r| arr(&r["planets"]).iter().filter(|p| habitable(p)).count() >= 2), false),
            t(
                "earth_analogue",
                WATER_FAMILY,
                "Earth-sized rocky world with possible liquid water",
                planets(move |p, _| s(&p["bulk"]) == "Earth-like rock" && (0.8..=1.25).contains(&f(&p["radius_earth"])) && habitable(p)),
                true,
            ),
            t("locked_temperate", WATER_FAMILY, "tidally locked temperate world", planets(|p, _| s(&p["description"]) == "temperate world" && s(&p["spin"]) == "tidally locked"), true),
            t("ultra_short", "ultra-short orbit", "planet with a year under one day", planets(|p, _| f(&p["period_days"]) < 1.0), true),
            t("eccentric_planet", "eccentric planet", "planet on a very stretched orbit (e > 0.5)", planets(|p, _| f(&p["eccentricity"]) > 0.5), true),
            t("iron_world", "iron world", "iron-rich world", planets(|p, _| s(&p["bulk"]) == "iron-rich rock" && s(&p["composition_status"]) == "resolved"), true),
            t("deuterium", "deuterium", "planet heavier than 13 Jupiters (deuterium-burning mass)", planets(|p, _| f(&p["mass_jupiter"]) >= 13.0), true),
            t("bright_rings", "rings", "bright rings", planets(|p, _| s(&p["rings"]) == "bright"), true),
            t(
                "ringed_hz_giant",
                "rings",
                "ringed giant in the habitable zone",
                planets(|p, _| giant(p) && s(&p["habitable_zone"]) == "conservative" && s(&p["rings"]) != "none"),
                true,
            ),
            t(
                "many_moons",
                "many moons",
                "planet with 4 or more large moons",
                planets(|p, _| arr(&p["moons"]).iter().filter(|m| s(&m["origin"]) != "captured").count() >= 4),
                true,
            ),
            t("impact_moon", "impact moon", "large moon from a giant impact (Moon-like)", moons(|m, _| s(&m["origin"]) == "impact"), true),
            t("volcanic_moon", "heated moon", "volcanic moon", moons(|m, _| m["volcanic"].as_bool() == Some(true)), true),
            t("heated_icy_moon", "heated moon", "tidally heated icy moon", moons(|m, _| m["volcanic"].as_bool() == Some(true) && s(&m["composition"]) == "icy"), true),
            t("retrograde_moon", "retrograde moon", "captured moon orbiting backwards", moons(|m, _| s(&m["origin"]) == "captured retrograde"), true),
            t("big_moon", "big moon", "moon larger than Mars", moons(|m, _| f(&m["radius_earth"]) > 0.53), true),
            t(
                "hz_giant_moon",
                "habitable-zone moon",
                "large moon of a giant in the habitable zone",
                moons(|m, p| giant(p) && s(&p["habitable_zone"]) == "conservative" && f(&m["radius_earth"]) >= 0.3),
                true,
            ),
        ]);
        out
    })
}

/// (key, family, label, max side?, values of one system as (value, where)).
pub struct Extreme {
    pub key: &'static str,
    pub family: &'static str,
    pub label: &'static str,
    pub max: bool,
    values: fn(&Value) -> Vec<(f64, String)>,
}

fn planet_values(r: &Value, test: fn(&Value) -> bool, field: &str) -> Vec<(f64, String)> {
    arr(&r["planets"]).iter().filter(|p| test(p)).filter_map(|p| p[field].as_f64().map(|v| (v, s(&p["designation"]).to_string()))).collect()
}

pub const EXTREMES: [Extreme; 7] = [
    Extreme { key: "hottest_surface", family: "hottest surface", label: "one of the hottest surfaces", max: true, values: |r| planet_values(r, |_| true, "surface_k") },
    Extreme {
        key: "coldest_air",
        family: "coldest air",
        label: "one of the coldest worlds with air",
        max: false,
        values: |r| planet_values(r, |p| matches!(s(&p["atmosphere"]), "thin" | "substantial"), "surface_k"),
    },
    Extreme { key: "longest_day", family: "longest day", label: "one of the longest days", max: true, values: |r| planet_values(r, |_| true, "day_hours") },
    Extreme { key: "densest", family: "densest", label: "one of the densest planets", max: true, values: |r| planet_values(r, |p| s(&p["composition_status"]) == "resolved", "density_g_cm3") },
    Extreme { key: "least_dense", family: "least dense", label: "one of the least dense planets", max: false, values: |r| planet_values(r, |_| true, "density_g_cm3") },
    Extreme { key: "heaviest_belt", family: "massive belt", label: "one of the heaviest belts", max: true, values: |r| arr(&r["belts"]).iter().map(|b| (f(&b["mass_earth"]), String::new())).collect() },
    Extreme { key: "widest_orbit", family: "wide giant", label: "one of the widest planetary orbits", max: true, values: |r| planet_values(r, |_| true, "semimajor_au") },
];

fn label_of(key: &str) -> &str {
    traits().iter().find(|t| t.key == key).map(|t| t.label.as_str()).or_else(|| EXTREMES.iter().find(|e| e.key == key).map(|e| e.label)).unwrap_or(key)
}

fn family_of(key: &str) -> &str {
    traits().iter().find(|t| t.key == key).map(|t| t.family.as_str()).or_else(|| EXTREMES.iter().find(|e| e.key == key).map(|e| e.family)).unwrap_or(key)
}

fn is_planet_trait(key: &str) -> bool {
    traits().iter().any(|t| t.key == key && t.planet) || EXTREMES.iter().any(|e| e.key == key && e.key != "heaviest_belt")
}

/// All trait keys, sorted.
pub fn trait_keys() -> Vec<String> {
    let mut keys: Vec<String> = traits().iter().map(|t| t.key.clone()).chain(EXTREMES.iter().map(|e| e.key.to_string())).collect();
    keys.sort();
    keys
}

pub fn extreme_value(record: &Value, extreme: &Extreme) -> Option<(f64, String)> {
    let rows = (extreme.values)(record);
    let mut best: Option<(f64, String)> = None;
    for row in rows {
        // Python's max/min keep the first of equal values.
        if best.as_ref().is_none_or(|b| if extreme.max { row.0 > b.0 } else { row.0 < b.0 }) {
            best = Some(row);
        }
    }
    best
}

/// {trait key: [where…]} for every trait the record has; extremes need the table's cuts.
pub fn system_traits(record: &Value, cuts: Option<&Map<String, Value>>) -> BTreeMap<String, Vec<String>> {
    let mut found = BTreeMap::new();
    for t in traits() {
        let mut where_: Vec<String> = (t.find)(record);
        if !where_.is_empty() {
            where_.sort();
            where_.dedup();
            found.insert(t.key.clone(), where_);
        }
    }
    if let Some(cuts) = cuts {
        for e in &EXTREMES {
            let Some(cut) = cuts.get(e.key).and_then(|c| c["cut"].as_f64()) else {
                continue;
            };
            if let Some((value, where_)) = extreme_value(record, e)
                && (if e.max { value >= cut } else { value <= cut })
            {
                found.insert(e.key.to_string(), vec![where_]);
            }
        }
    }
    found
}

// --- Table and score --------------------------------------------------------------------------

pub fn table_identity() -> Value {
    json!({"generator": versions(), "schema": INTEREST_SCHEMA_VERSION, "scorer": SCORER_VERSION})
}

/// The reference table: trait counts among the reference systems and the exceedance of raw scores.
#[derive(Clone, Debug)]
pub struct Table {
    pub value: Value,
    systems: f64,
    counts: HashMap<String, f64>,
    included: BTreeSet<String>,
    /// (raw score, systems scoring at least this), ascending.
    exceedance: Vec<(f64, f64)>,
}

impl Table {
    pub fn from_value(value: Value) -> Result<Table, String> {
        if value["identity"] != table_identity() {
            return Err("the interest reference was built by other generator, schema or scorer versions; run gx_stats calibrate-interest".into());
        }
        let systems = value["systems"].as_f64().ok_or("bad interest table")?;
        let counts = value["counts"].as_object().ok_or("bad interest table")?.iter().map(|(k, v)| (k.clone(), f(v))).collect();
        let included = arr(&value["included"]).iter().map(|v| s(v).to_string()).collect();
        let exceedance = arr(&value["exceedance"]).iter().map(|row| (f(&row[0]), f(&row[1]))).collect();
        Ok(Table { value, systems, counts, included, exceedance })
    }

    /// The table shipped with the generator (data/interest_reference.json).
    pub fn bundled() -> Result<&'static Table, &'static str> {
        static TABLE: OnceLock<Result<Table, String>> = OnceLock::new();
        TABLE
            .get_or_init(|| {
                let value: Value = serde_json::from_str(include_str!("../../../data/interest_reference.json")).map_err(|e| e.to_string())?;
                Table::from_value(value)
            })
            .as_ref()
            .map_err(String::as_str)
    }

    pub fn systems(&self) -> f64 {
        self.systems
    }

    fn count(&self, key: &str) -> f64 {
        self.counts.get(key).copied().unwrap_or(0.0)
    }

    fn weight(&self, key: &str) -> f64 {
        let count = self.count(key);
        if count > 0.0 { -(count / self.systems).log10() } else { self.systems.log10() }
    }

    fn cuts(&self) -> Option<&Map<String, Value>> {
        self.value["cuts"].as_object()
    }

    /// (raw score, [(weight, trait)] family-best contributions, rarest first).
    pub fn raw_score<'a>(&self, traits: impl IntoIterator<Item = &'a String>) -> (f64, Vec<(f64, String)>) {
        let mut best: HashMap<&str, (f64, String)> = HashMap::new();
        for key in traits {
            if self.included.contains(key) || self.count(key) == 0.0 {
                let w = self.weight(key);
                let family = family_of(key);
                if best.get(family).is_none_or(|b| w > b.0) {
                    best.insert(family, (w, key.clone()));
                }
            }
        }
        let mut ordered: Vec<(f64, String)> = best.into_values().collect();
        ordered.sort_by(|a, b| b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
        let raw: f64 = ordered.iter().enumerate().map(|(rank, (w, _))| w * DECAY.powi(rank as i32)).sum();
        ((raw * 1e6).round() / 1e6, ordered)
    }

    /// (interest, above every reference system).
    pub fn interest_from_raw(&self, raw: f64) -> (f64, bool) {
        if raw <= 0.0 {
            return (0.0, false);
        }
        let index = self.exceedance.partition_point(|row| row.0 < raw - 5e-7);
        if index == self.exceedance.len() {
            return (self.systems.log10(), true);
        }
        (-(self.exceedance[index].1 / self.systems).log10(), false)
    }

    fn frequency_text(&self, key: &str) -> String {
        let count = self.count(key);
        if count == 0.0 {
            return format!("unseen in {} reference systems", thousands(self.systems));
        }
        let one_in = self.systems / count;
        if one_in >= 10.0 { format!("1 in {} systems", thousands(one_in.round())) } else { format!("{:.0}% of systems", 100.0 * count / self.systems) }
    }

    /// Interest, tier, rarity, the top three reasons and per-planet badges for a record.
    pub fn score(&self, record: &Value) -> Value {
        let found = system_traits(record, self.cuts());
        let (raw, contributions) = self.raw_score(found.keys());
        let (interest, above) = self.interest_from_raw(raw);
        let reasons: Vec<Value> = contributions
            .iter()
            .take(3)
            .map(|(_, key)| json!({"trait": key, "label": label_of(key), "frequency": self.frequency_text(key), "where": found[key].iter().filter(|w| !w.is_empty()).collect::<Vec<_>>()}))
            .collect();
        let mut badges: BTreeMap<String, Vec<String>> = BTreeMap::new();
        for (key, where_) in &found {
            if is_planet_trait(key) && (self.included.contains(key) || self.count(key) == 0.0) {
                for designation in where_.iter().filter(|w| !w.is_empty()) {
                    badges.entry(designation.clone()).or_default().push(label_of(key).to_string());
                }
            }
        }
        let interest = (interest * 1000.0).round() / 1000.0;
        let mut result = json!({"raw": raw, "interest": interest, "tier": tier(interest), "above_reference": above,
                                "reference_systems": self.systems, "reasons": reasons, "badges": badges,
                                "traits": found.keys().collect::<Vec<_>>()});
        result["rarity"] = json!(rarity_text(interest, above, self.systems));
        result
    }
}

fn thousands(value: f64) -> String {
    let digits = format!("{:.0}", value);
    let mut out = String::new();
    for (i, c) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i) % 3 == 0 {
            out.push(',');
        }
        out.push(c);
    }
    out
}

pub fn tier(interest: f64) -> &'static str {
    TIERS.iter().find(|(threshold, _)| interest >= *threshold).map_or("", |t| t.1)
}

pub fn rarity_text(interest: f64, above: bool, systems: f64) -> String {
    if above {
        return format!("more unusual than all {} reference systems", thousands(systems));
    }
    if interest <= 0.0 {
        return "an ordinary system".into();
    }
    if interest < 1.0 {
        return format!("more unusual than {:.0}% of systems near the Sun", 100.0 * (1.0 - 10f64.powf(-interest)));
    }
    format!("about 1 in {} systems near the Sun are this unusual", thousands(10f64.powf(interest).round()))
}

// --- Calibration ------------------------------------------------------------------------------

/// One reference system: its traits without extremes, and its extreme values.
pub struct ReferenceRow {
    pub traits: Vec<String>,
    pub extremes: HashMap<&'static str, f64>,
}

pub fn reference_row(record: &Value) -> ReferenceRow {
    let traits = system_traits(record, None).into_keys().collect();
    let extremes = EXTREMES.iter().filter_map(|e| extreme_value(record, e).map(|(v, _)| (e.key, v))).collect();
    ReferenceRow { traits, extremes }
}

fn quantile(values: &mut [f64], q: f64) -> f64 {
    values.sort_by(f64::total_cmp);
    values[((q * values.len() as f64) as usize).min(values.len() - 1)]
}

/// Build the reference table from the reference systems' rows.
pub fn build_table(rows: &[ReferenceRow], sample: Value) -> Table {
    let n = rows.len() as f64;
    let mut cuts = Map::new();
    for e in &EXTREMES {
        let mut values: Vec<f64> = rows.iter().filter_map(|r| r.extremes.get(e.key).copied()).collect();
        if !values.is_empty() {
            let eligible = values.len();
            let cut = quantile(&mut values, if e.max { EXTREME_QUANTILE } else { 1.0 - EXTREME_QUANTILE });
            cuts.insert(e.key.into(), json!({"cut": cut, "side": if e.max { "max" } else { "min" }, "eligible": eligible}));
        }
    }
    let mut counts: BTreeMap<String, f64> = trait_keys().into_iter().map(|k| (k, 0.0)).collect();
    let mut present_sets = Vec::new();
    for row in rows {
        let mut present: BTreeSet<String> = row.traits.iter().cloned().collect();
        for e in &EXTREMES {
            if let (Some(cut), Some(v)) = (cuts.get(e.key).and_then(|c| c["cut"].as_f64()), row.extremes.get(e.key))
                && (if e.max { *v >= cut } else { *v <= cut })
            {
                present.insert(e.key.to_string());
            }
        }
        for key in &present {
            *counts.get_mut(key).unwrap() += 1.0;
        }
        present_sets.push(present);
    }
    let included: Vec<String> = counts.iter().filter(|(_, c)| **c / n < INCLUDE_BELOW).map(|(k, _)| k.clone()).collect();
    let mut value = json!({"identity": table_identity(), "sample": sample, "systems": rows.len(), "counts": counts, "included": included, "cuts": cuts, "exceedance": []});
    let partial = Table::from_value(value.clone()).expect("fresh table");
    let mut raws: Vec<f64> = present_sets.iter().map(|p| partial.raw_score(p.iter()).0).collect();
    raws.sort_by(f64::total_cmp);
    let mut exceedance: Vec<(f64, f64)> = Vec::new();
    for (index, raw) in raws.iter().enumerate() {
        if *raw > 0.0 && exceedance.last().is_none_or(|last| last.0 != *raw) {
            exceedance.push((*raw, n - index as f64));
        }
    }
    value["exceedance"] = json!(exceedance.iter().map(|(r, c)| json!([r, c])).collect::<Vec<_>>());
    Table::from_value(value).expect("fresh table")
}
