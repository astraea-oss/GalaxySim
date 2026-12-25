//! What the galaxy map shows (Python `inspection.py`, `system_view.py` survey, `flight_export.py` pack,
//! `navigation.py`): region catalogues, system records with interest, planet surveys, flight packs and
//! the whole-galaxy overview. `run` takes the Python command lines, so the map's loaders did not change
//! shape when Python was retired.

use crate::export::{LY_M, PACK_SCHEMA, PC_M, flight_record};
use crate::interest::Table;
use crate::record::{id_text, star_marker, system_record, versions};
use crate::rogues::neighbourhood_rogues;
use gx_core::Rng;
use gx_galaxy::clusters::{GROUP_TILE_PC, YoungGroup, group_max_drift_pc, groups_in_sphere, groups_in_tile};
use gx_galaxy::model::{BULGE_SCALES_PC, BAR_HEIGHT_PC, CELL_PC, DISCS, HALO_CORE_PC, MODEL_VERSION, SUN, bar_cos_sin, densities, disk_flare_factors, long_bar_profile};
use gx_galaxy::morphology::{ARMS, BAR_HALF_LENGTH_PC, continuations, disc_structure, far_maser, paired_arm_paths};
use gx_galaxy::nebulae::{MAX_NEBULA_RADIUS_PC, can_host_nebula, emission_nebula, group_record, massive_members};
use gx_galaxy::sampler::{Birth, distance};
use gx_galaxy::sectors::{BRIGHT_LIMIT_LSUN, Column, HIGHEST_PER_SECTOR, MIN_BRIGHT_GROUP_MASS, build_octree, diffuse_bright_candidates, diffuse_sector_light, retain_bright, sector_key, young_light_per_mass};
use gx_galaxy::stellar::{Kind, StellarGrid};
use gx_galaxy::{SystemId, group_systems, neighbourhood};
use libm::{atan, cos, floor, hypot, log1p, pow, sqrt};
use serde_json::{Map, Value, json};
use std::collections::{BTreeMap, BTreeSet};

const MAX_MARKERS_PER_TYPE: usize = 400;
const MARKER_LIMIT: usize = 400;
const LOOKUP_RADIUS_PC: f64 = 0.01;

fn median(values: &mut [f64]) -> Option<f64> {
    if values.is_empty() {
        return None;
    }
    values.sort_by(f64::total_cmp);
    let n = values.len();
    Some(if n % 2 == 1 { values[n / 2] } else { 0.5 * (values[n / 2 - 1] + values[n / 2]) })
}

/// Stars, young groups and nebulae in a sphere (Python `inspection.region_data`).
pub fn region_data(seed: u64, centre: [f64; 3], radius: f64) -> Value {
    let grid = StellarGrid::get();
    let mut counts: BTreeMap<Kind, u64> = Kind::ALL.iter().map(|k| (*k, 0)).collect();
    let mut by_kind: BTreeMap<Kind, Vec<(f64, usize, Value)>> = BTreeMap::new();
    let (mut ages, mut total_mass, mut total_light) = (Vec::new(), 0.0, 0.0);
    let mut luminous: Vec<Value> = Vec::new();
    for (sequence, birth) in neighbourhood(seed, radius, centre).iter().enumerate() {
        let star = grid.evolve(birth);
        *counts.get_mut(&star.kind).unwrap() += 1;
        ages.push(birth.age_gyr);
        total_mass += star.mass;
        let light = star.luminosity.unwrap_or(0.0);
        total_light += light;
        if light > 0.0 {
            retain_bright(&mut luminous, star_marker(birth, &star), HIGHEST_PER_SECTOR);
        }
        by_kind.entry(star.kind).or_default().push((distance(birth.position_pc, centre), sequence, star_marker(birth, &star)));
    }
    let mut markers = Vec::new();
    for kind in Kind::ALL {
        if let Some(mut list) = by_kind.remove(&kind) {
            list.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
            markers.extend(list.into_iter().take(MAX_MARKERS_PER_TYPE).map(|e| e.2));
        }
    }
    let (mut groups, mut nebulae) = (Vec::new(), Vec::new());
    for group in groups_in_sphere(seed, centre, radius + MAX_NEBULA_RADIUS_PC) {
        let d = distance(group.center_pc, centre);
        if d <= radius {
            groups.push(group_record(&group));
        }
        if d <= radius + group.radius_pc + MAX_NEBULA_RADIUS_PC
            && can_host_nebula(&group)
            && let Some(nebula) = emission_nebula(&group, &massive_members(&group, grid))
        {
            let pc = [0, 1, 2].map(|i| nebula["pc"][i].as_f64().unwrap());
            if distance(pc, centre) <= radius + nebula["radius_pc"].as_f64().unwrap() {
                nebulae.push(nebula);
            }
        }
    }
    let counts: Map<String, Value> = counts.into_iter().map(|(k, n)| (k.name().to_string(), json!(n))).collect();
    json!({"model_version": MODEL_VERSION, "seed": seed.to_string(), "centre_pc": centre, "radius_pc": radius,
           "marker_limit_per_type": MAX_MARKERS_PER_TYPE, "counts": counts, "median_age_gyr": median(&mut ages),
           "mass": total_mass, "stars": markers, "groups": groups, "nebulae": nebulae,
           "luminosity_lsun": total_light, "bright_stars": luminous})
}

/// Every member of a system, regenerated around its catalogue position, sorted by component.
pub fn find_members(seed: u64, system_id: &SystemId, pc: [f64; 3]) -> Result<Vec<Birth>, String> {
    let mut members: Vec<Birth> = neighbourhood(seed, LOOKUP_RADIUS_PC, pc).into_iter().filter(|b| &b.system_id() == system_id).collect();
    members.sort_by_key(|b| b.component);
    if members.is_empty() {
        return Err(format!("no system {} near {pc:?}", id_text(system_id)));
    }
    if members.iter().enumerate().any(|(i, b)| b.component as usize != i) || members.len() != members[0].system_size as usize {
        return Err(format!("system {} is incomplete", id_text(system_id)));
    }
    Ok(members)
}

/// "x:y:z:population:index[:component]" → the five-part system ID.
pub fn parse_system_id(text: &str) -> Result<SystemId, String> {
    let parts: Vec<i64> = text.split(':').map(str::parse).collect::<Result<_, _>>().map_err(|_| format!("not a star or system ID: {text}"))?;
    if !(5..=6).contains(&parts.len()) {
        return Err(format!("not a star or system ID: {text}"));
    }
    Ok([parts[0], parts[1], parts[2], parts[3], parts[4]])
}

fn interest_of(record: &Value) -> Value {
    match Table::bundled() {
        Ok(table) => table.score(record),
        Err(problem) => json!({"error": problem}),
    }
}

/// One system's full record with its interest (the map's system view).
pub fn open_system(seed: u64, system_id: &SystemId, pc: [f64; 3]) -> Result<Value, String> {
    let record = system_record(seed, &find_members(seed, system_id, pc)?, StellarGrid::get());
    let interest = interest_of(&record);
    let mut out = json!({"versions": versions(), "seed": seed.to_string()});
    for (k, v) in record.as_object().unwrap() {
        out[k] = v.clone();
    }
    out["interest"] = interest;
    Ok(out)
}

fn keep_nearest(list: &mut Vec<(f64, String, Value)>, limit: usize) {
    list.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    list.truncate(limit);
}

/// Planet statistics and interest for every system in a sphere, plus its rogue planets.
pub fn region_survey(seed: u64, centre: [f64; 3], radius: f64) -> Value {
    let grid = StellarGrid::get();
    let mut systems = group_systems(neighbourhood(seed, radius, centre));
    systems.sort_by(|a, b| a[0].system_id().cmp(&b[0].system_id()));
    let mut by_system = Map::new();
    let (mut nearest, mut notable) = (Vec::new(), Vec::new());
    let mut totals: BTreeMap<&str, u64> = BTreeMap::new();
    let interest_problem = Table::bundled().err();
    for members in &systems {
        let record = system_record(seed, members, grid);
        let key = record["id"].as_str().unwrap().to_string();
        let planets = record["planets"].as_array().unwrap();
        let belts = record["belts"].as_array().unwrap();
        let hz_worlds = planets.iter().filter(|p| p["in_habitable_zone"] == true).count();
        let interest = interest_of(&record);
        let level = interest["interest"].as_f64().unwrap_or(0.0);
        let tier = interest["tier"].as_str().unwrap_or("").to_string();
        let reasons: Vec<&Value> = interest["reasons"].as_array().map(|r| r.iter().collect()).unwrap_or_default();
        let reason = reasons.first().map(|r| r["label"].clone()).unwrap_or(json!(""));
        by_system.insert(key.clone(), json!([planets.len(), belts.len(), u8::from(hz_worlds > 0), record["summary"], level, tier, reason]));
        for (name, hit) in [
            ("systems", true),
            ("planets", false),
            ("with_planets", !planets.is_empty()),
            ("with_belts", !belts.is_empty()),
            ("with_game_belts", belts.iter().any(|b| b["game_belt"] == true)),
            ("with_hz_world", hz_worlds > 0),
            ("with_potentially_habitable", planets.iter().any(|p| p["potentially_habitable"] == true)),
            ("notable", level >= 2.0),
            ("remarkable", level >= 3.0),
        ] {
            *totals.entry(name).or_default() += u64::from(hit);
        }
        *totals.get_mut("planets").unwrap() += planets.len() as u64;
        let lead = &members[0];
        let mut marker = star_marker(lead, &grid.evolve(lead));
        marker["system_id"] = json!(key);
        marker["planets"] = json!(planets.len());
        marker["belts"] = json!(belts.len());
        marker["hz_worlds"] = json!(hz_worlds);
        marker["summary"] = record["summary"].clone();
        marker["system_size"] = json!(members.len());
        marker["interest"] = json!(level);
        marker["tier"] = json!(tier);
        marker["rarity"] = interest["rarity"].clone();
        marker["reasons"] = json!(reasons.iter().map(|r| format!("{} · {}", r["label"].as_str().unwrap(), r["frequency"].as_str().unwrap())).collect::<Vec<_>>());
        if !planets.is_empty() {
            nearest.push((distance(lead.position_pc, centre), key.clone(), marker.clone()));
        }
        if level >= 2.0 {
            notable.push((-level, key, marker));
        }
    }
    keep_nearest(&mut nearest, MARKER_LIMIT);
    keep_nearest(&mut notable, MARKER_LIMIT);
    let mut rogues = Vec::new();
    let mut rogue_kinds: BTreeMap<&str, u64> = BTreeMap::new();
    let all_rogues = neighbourhood_rogues(seed, radius, centre);
    for rogue in &all_rogues {
        *rogue_kinds.entry(rogue.label()).or_default() += 1;
        let id = id_text(&rogue.id);
        let record = json!({"id": id, "kind": "Rogue planet", "rogue": true, "label": rogue.label(),
                            "pc": rogue.position_pc.map(|v| (v * 1e6).round() / 1e6), "mass_earth": rogue.mass_earth,
                            "radius_earth": rogue.radius_earth, "temperature_k": rogue.temperature_k,
                            "age_gyr": rogue.age_gyr, "feh": rogue.feh});
        rogues.push((distance(rogue.position_pc, centre), id, record));
    }
    keep_nearest(&mut rogues, MARKER_LIMIT);
    json!({"versions": versions(), "seed": seed.to_string(), "centre_pc": centre, "radius_pc": radius,
           "marker_limit": MARKER_LIMIT, "totals": totals, "by_system": by_system, "interest_problem": interest_problem,
           "planetary_systems": nearest.into_iter().map(|e| e.2).collect::<Vec<_>>(),
           "notable_systems": notable.into_iter().map(|e| e.2).collect::<Vec<_>>(),
           "rogue_count": all_rogues.len(), "rogue_kinds": rogue_kinds,
           "rogues": rogues.into_iter().map(|e| e.2).collect::<Vec<_>>()})
}

/// The start system plus every system within `radius_ly`, as jump destinations.
pub fn flight_pack(seed: u64, system_id: &SystemId, pc: [f64; 3], radius_ly: f64) -> Result<Value, String> {
    let grid = StellarGrid::get();
    let start = system_record(seed, &find_members(seed, system_id, pc)?, grid);
    let start_id = start["id"].as_str().unwrap().to_string();
    let mut systems = group_systems(neighbourhood(seed, radius_ly * LY_M / PC_M, pc));
    systems.sort_by(|a, b| a[0].system_id().cmp(&b[0].system_id()));
    let mut records = vec![flight_record(&start)];
    for members in &systems {
        if id_text(&members[0].system_id()) != start_id {
            records.push(flight_record(&system_record(seed, members, grid)));
        }
    }
    Ok(json!({"schema": PACK_SCHEMA, "seed": seed, "start": start_id, "systems": records}))
}

// --- Whole-galaxy overview (Python navigation.py) ---------------------------------------------

const MAP_RADIUS_PC: f64 = 22000.0;
const SECTOR_SIZE_PC: f64 = 250.0;
const GRID_SIZE: usize = 128;
const HALO_CUTOFF_PC: f64 = 15000.0;
const POPULATION_NAMES: [&str; 5] = ["Thin disc", "Thick disc", "Stellar halo", "Bulge", "Long bar"];

fn halo_column_depth(scale: f64) -> f64 {
    let angle = atan(HALO_CUTOFF_PC / scale);
    let intervals = 24;
    let step = angle / intervals as f64;
    let weighted: f64 = (1..intervals).map(|i| (if i % 2 == 1 { 4.0 } else { 2.0 }) * pow(cos(i as f64 * step), 0.8)).sum();
    2.0 * scale * step / 3.0 * (1.0 + pow(cos(angle), 0.8) + weighted)
}

/// Column weights of the five components, their scale heights and the warp at (x, y).
pub fn column_components(x: f64, y: f64) -> Column {
    let radius = hypot(x, y);
    let [thin, thick, halo, central] = densities([x, y, 0.0], false);
    let (arm_factor, warp) = disc_structure(floor(x / CELL_PC) as i64, floor(y / CELL_PC) as i64, CELL_PC, SUN[0]);
    let (thin_flare, thick_flare) = disk_flare_factors(radius);
    let (thin_scale, thick_scale) = (DISCS[0].1 * thin_flare, DISCS[1].1 * thick_flare);
    let halo_scale = 0.64 * hypot(radius, HALO_CORE_PC);
    let (bc, bs) = bar_cos_sin();
    let bar = long_bar_profile(bc * x + bs * y, -bs * x + bc * y, 0.0, None);
    let weights = [
        2.0 * thin * arm_factor * thin_scale,
        2.0 * thick * thick_scale,
        halo * halo_column_depth(halo_scale),
        (central - bar) * BULGE_SCALES_PC.2 * sqrt(2.0 * std::f64::consts::PI),
        2.0 * bar * BAR_HEIGHT_PC,
    ];
    (weights, thin_scale, thick_scale, halo_scale, warp)
}

fn sign(rng: &mut Rng) -> f64 {
    if rng.random() < 0.5 { -1.0 } else { 1.0 }
}

fn sample_height(rng: &mut Rng, component: usize, column: &Column) -> f64 {
    let (_, thin, thick, halo, warp) = *column;
    match component {
        0 => warp + sign(rng) * rng.expovariate(1.0 / thin),
        1 => sign(rng) * rng.expovariate(1.0 / thick),
        // A Student-t draw has the halo profile's vertical falloff at fixed R.
        2 => loop {
            let height = halo * rng.gauss(0.0, 1.0) / sqrt(2.0 * rng.gammavariate(0.9));
            if height.abs() <= HALO_CUTOFF_PC {
                break height;
            }
        },
        3 => rng.gauss(0.0, BULGE_SCALES_PC.2),
        _ => sign(rng) * rng.expovariate(1.0 / BAR_HEIGHT_PC),
    }
}

fn base64(bytes: &[u8]) -> String {
    const TABLE: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(bytes.len().div_ceil(3) * 4);
    for chunk in bytes.chunks(3) {
        let n = (chunk[0] as u32) << 16 | (*chunk.get(1).unwrap_or(&0) as u32) << 8 | *chunk.get(2).unwrap_or(&0) as u32;
        for i in 0..4 {
            if i <= chunk.len() {
                out.push(TABLE[(n >> (18 - 6 * i) & 63) as usize] as char);
            } else {
                out.push('=');
            }
        }
    }
    out
}

fn weighted_pick(cumulative: &[f64], rng: &mut Rng) -> usize {
    let target = rng.random() * *cumulative.last().unwrap();
    cumulative.partition_point(|&c| c <= target).min(cumulative.len() - 1)
}

fn map_groups(seed: u64, limit_pc: f64) -> Vec<YoungGroup> {
    let reach = limit_pc + group_max_drift_pc();
    let tiles = floor(-reach / GROUP_TILE_PC) as i64..=floor(reach / GROUP_TILE_PC) as i64;
    let mut out = Vec::new();
    for tx in tiles.clone() {
        for ty in tiles.clone() {
            out.extend(groups_in_tile(seed, [tx, ty]).into_iter().filter(|g| hypot(g.center_pc[0], g.center_pc[1]) <= limit_pc));
        }
    }
    out
}

fn sector_catalogue(seed: u64) -> (Vec<Value>, Vec<Value>, Value) {
    let grid = StellarGrid::get();
    let mut light = diffuse_sector_light(grid, &column_components, MAP_RADIUS_PC);
    let young_light = young_light_per_mass(grid);
    let mut bright: BTreeMap<[i64; 3], Vec<Value>> = BTreeMap::new();
    let (mut groups, mut nebulae) = (Vec::new(), Vec::new());
    for group in map_groups(seed, MAP_RADIUS_PC) {
        let indexed = group.target_mass >= MIN_BRIGHT_GROUP_MASS;
        if indexed {
            groups.push(group_record(&group));
        }
        let hosts_nebula = can_host_nebula(&group);
        let scanned = indexed || hosts_nebula;
        let members = if scanned { massive_members(&group, grid) } else { vec![] };
        if hosts_nebula && let Some(nebula) = emission_nebula(&group, &members) {
            nebulae.push(nebula);
        }
        for (birth, star) in &members {
            if star.luminosity.unwrap_or(0.0) >= BRIGHT_LIMIT_LSUN {
                let record = star_marker(birth, star);
                retain_bright(bright.entry(sector_key(birth.position_pc)).or_default(), record, HIGHEST_PER_SECTOR);
            }
        }
        let age_index = ((group.age_gyr * 500.0).floor() as usize).min(young_light.len() - 1);
        let mut group_light = group.target_mass * if scanned { young_light[age_index].1 } else { young_light[age_index].0 };
        group_light += members.iter().map(|(_, s)| s.luminosity.unwrap_or(0.0)).sum::<f64>();
        *light.entry(sector_key(group.center_pc)).or_default() += group_light;
    }
    let sectors: BTreeSet<[i64; 3]> = light.keys().copied().collect();
    for (birth, star) in diffuse_bright_candidates(seed, grid, &column_components, MAP_RADIUS_PC, &sectors) {
        retain_bright(bright.entry(sector_key(birth.position_pc)).or_default(), star_marker(&birth, &star), HIGHEST_PER_SECTOR);
    }
    let octree = build_octree(&light, &bright);
    (groups, nebulae, octree)
}

fn rounded_path(points: impl Iterator<Item = (f64, f64)>) -> Vec<[i64; 2]> {
    points.map(|(x, y)| [x.round() as i64, y.round() as i64]).collect()
}

/// The map's whole-galaxy overview (`prototype/galaxy_map/galaxy_navigation.json`).
pub fn navigation_data(seed: u64) -> Value {
    let mut rng = Rng::keyed(seed, b"map overview", &[]);
    let step = 2.0 * MAP_RADIUS_PC / GRID_SIZE as f64;
    let mut cells: Vec<(f64, f64, f64, Option<Column>)> = Vec::with_capacity(GRID_SIZE * GRID_SIZE);
    for row in 0..GRID_SIZE {
        let y = MAP_RADIUS_PC - (row as f64 + 0.5) * step;
        for col in 0..GRID_SIZE {
            let x = -MAP_RADIUS_PC + (col as f64 + 0.5) * step;
            let taper = ((MAP_RADIUS_PC - hypot(x, y)) / 1200.0).clamp(0.0, 1.0);
            let column = (taper > 0.0).then(|| column_components(x, y));
            let weight = column.map_or(0.0, |c| c.0.iter().sum::<f64>() * taper);
            cells.push((x, y, weight, column));
        }
    }
    let glow: Vec<u8> = cells.iter().map(|c| (255.0 * (log1p(c.2) / log1p(800000.0)).min(1.0)).round() as u8).collect();
    let mut running = 0.0;
    let cumulative: Vec<f64> = cells.iter().map(|c| {
        running += c.2;
        running
    }).collect();
    let (mut cloud, mut population_counts) = (Vec::new(), BTreeMap::new());
    for _ in 0..19000 {
        let (x0, y0, _, column) = cells[weighted_pick(&cumulative, &mut rng)];
        let x = x0 + rng.uniform(-0.5, 0.5) * step;
        let y = y0 + rng.uniform(-0.5, 0.5) * step;
        if hypot(x, y) > MAP_RADIUS_PC {
            continue;
        }
        let column = column.expect("weighted cells have columns");
        let mut component_running = 0.0;
        let component_cumulative: Vec<f64> = column.0.iter().map(|w| {
            component_running += w;
            component_running
        }).collect();
        let component = weighted_pick(&component_cumulative, &mut rng);
        let height = sample_height(&mut rng, component, &column);
        cloud.push([x.round() as i64, y.round() as i64, height.round() as i64, rng.randint(0, 3)]);
        *population_counts.entry(POPULATION_NAMES[component]).or_insert(0u64) += 1;
    }
    let arms: Vec<Value> = ARMS.iter().map(|a| json!({"name": a.name, "points_pc": rounded_path(a.path().into_iter())})).collect();
    let mut guides: Vec<Value> = continuations().iter().map(|a| json!({"name": a.name, "points_pc": rounded_path(a.path().into_iter().map(|p| (p.0, p.1)))})).collect();
    guides.extend(paired_arm_paths().iter().map(|(name, _, points)| json!({"name": name, "points_pc": rounded_path(points.iter().map(|p| (p.0, p.1)))})));
    let (groups, nebulae, index) = sector_catalogue(seed);
    let (bc, bs) = bar_cos_sin();
    let (mx, my) = far_maser();
    let bar: Vec<[f64; 2]> = [-1.0, 1.0].iter().map(|s| [(s * BAR_HALF_LENGTH_PC * bc).round(), (s * BAR_HALF_LENGTH_PC * bs).round()]).collect();
    json!({"model_version": MODEL_VERSION, "seed": seed.to_string(), "sun_pc": [SUN[0], SUN[1]], "sun_height_pc": SUN[2],
           "radius_pc": MAP_RADIUS_PC, "sector_pc": SECTOR_SIZE_PC, "grid_size": GRID_SIZE, "glow": base64(&glow),
           "cloud_dimensions": 3, "cloud_pc": cloud, "cloud_population_counts": population_counts,
           "groups": groups, "nebulae": nebulae, "sector_index": index, "arms": arms, "continuations": guides,
           "bar_pc": bar,
           "far_maser_pc": [mx.round(), my.round()],
           "implementation": "rust"})
}

// --- Command lines --------------------------------------------------------------------------

fn option<'a>(args: &'a [String], name: &str, count: usize) -> Option<&'a [String]> {
    let at = args.iter().position(|a| a == name)?;
    args.get(at + 1..at + 1 + count)
}

fn number(text: &str) -> Result<f64, String> {
    text.parse::<f64>().ok().filter(|v| v.is_finite()).ok_or_else(|| format!("not a finite number: {text}"))
}

fn centre_and_radius(args: &[String], max_radius: f64) -> Result<([f64; 3], f64), String> {
    let centre = option(args, "--centre", 2).ok_or("--centre X Y is required")?;
    let (x, y) = (number(&centre[0])?, number(&centre[1])?);
    if hypot(x, y) > 22000.0 {
        return Err("coordinates must be within the map boundary".into());
    }
    let radius = option(args, "--radius", 1).map(|r| number(&r[0])).transpose()?.unwrap_or(10.0);
    if !(radius > 0.0 && radius <= max_radius) {
        return Err(format!("radius must be in (0, {max_radius}] pc"));
    }
    let height = match option(args, "--height", 1) {
        Some(h) => number(&h[0])?,
        None => disc_structure(floor(x / CELL_PC) as i64, floor(y / CELL_PC) as i64, CELL_PC, SUN[0]).1,
    };
    if height.abs() > 20000.0 {
        return Err("height must be within 20000 pc of the plane".into());
    }
    Ok(([x, y, height], radius))
}

fn system_and_position(args: &[String]) -> Result<(SystemId, [f64; 3]), String> {
    let id = parse_system_id(&option(args, "--system-id", 1).ok_or("--system-id is required")?[0])?;
    let pc = option(args, "--pc", 3).ok_or("--pc X Y Z is required")?;
    Ok((id, [number(&pc[0])?, number(&pc[1])?, number(&pc[2])?]))
}

/// Run one map command (the former Python command lines) and return its JSON:
/// `region --seed S --centre X Y [--height Z] [--radius R]`, `record --seed S --system-id ID --pc X Y Z`,
/// `survey --seed S --centre X Y [--height Z] [--radius R]`, `pack --seed S --system-id ID --pc X Y Z
/// [--radius-ly R] [--output PATH]`, `navigation --seed S`. Errors come back as {"error": …}.
pub fn run(args: &[String]) -> Value {
    let seed = match option(args, "--seed", 1).map(|s| s[0].parse::<u64>()) {
        None => 42,
        Some(Ok(seed)) => seed,
        Some(Err(_)) => return json!({"error": "seed must be an unsigned 64-bit integer"}),
    };
    let result: Result<Value, String> = match args.first().map(String::as_str) {
        Some("region") => centre_and_radius(args, 20.0).map(|(c, r)| region_data(seed, c, r)),
        Some("survey") => centre_and_radius(args, 20.0).map(|(c, r)| region_survey(seed, c, r)),
        Some("record") => system_and_position(args).and_then(|(id, pc)| open_system(seed, &id, pc)),
        Some("pack") => system_and_position(args).and_then(|(id, pc)| {
            let radius = option(args, "--radius-ly", 1).map(|r| number(&r[0])).transpose()?.unwrap_or(35.0);
            let pack = flight_pack(seed, &id, pc, radius)?;
            match option(args, "--output", 1) {
                Some(path) => {
                    std::fs::write(&path[0], serde_json::to_string(&pack).unwrap()).map_err(|e| e.to_string())?;
                    Ok(json!({"path": path[0], "systems": pack["systems"].as_array().unwrap().len()}))
                }
                None => Ok(pack),
            }
        }),
        Some("navigation") => Ok(navigation_data(seed)),
        other => Err(format!("unknown map command {other:?}; use region, record, survey, pack or navigation")),
    };
    result.unwrap_or_else(|error| json!({"error": error}))
}
