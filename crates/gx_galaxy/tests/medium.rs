//! The interstellar medium through its query interface: golden values, scale consistency (ADR 0004)
//! and line-query consistency, for the gas phases and the interstellar dust they carry.

use gx_core::units::{GAS_PER_HYDROGEN, PC_CM};
use gx_galaxy::extinction::Band;
use gx_galaxy::medium::{
    Bubble, Filament, Globule, GlobuleKind, HiiRegion, HiiRegionId, InnerZone, Medium, MolecularCloud, MolecularCloudId, PerPhase, Phase, Pillar, Remnant, RemnantKind, RemnantStage,
    SupernovaType, catalogue_completeness_mass,
};
use gx_galaxy::stellar::Kind;
use std::collections::HashMap;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Mutex, OnceLock};

fn relative(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-300)
}

/// The medium of `seed`, built once per test binary and shared by every test that only reads it:
/// a medium is immutable and its lazily built indexes do not depend on call order (ADR 0004), so
/// sharing changes no query, only how often the indexes are built. The golden and determinism
/// tests build their own media.
fn shared_medium(seed: u64) -> &'static Medium {
    static MEDIA: OnceLock<Mutex<HashMap<u64, &'static Medium>>> = OnceLock::new();
    let mut media = MEDIA.get_or_init(Default::default).lock().unwrap_or_else(|e| e.into_inner());
    media.entry(seed).or_insert_with(|| Box::leak(Box::new(Medium::new(seed))))
}

/// `f` of every item, computed on every available core and returned in the items' order, so a
/// caller folding the results sums them exactly as a serial loop would.
fn par_map<T: Sync, R: Send>(items: &[T], f: impl Fn(&T) -> R + Sync) -> Vec<R> {
    let next = AtomicUsize::new(0);
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get()).min(items.len().max(1));
    let mut done: Vec<(usize, R)> = std::thread::scope(|scope| {
        let workers: Vec<_> = (0..threads)
            .map(|_| {
                scope.spawn(|| {
                    let mut out = Vec::new();
                    loop {
                        let k = next.fetch_add(1, Ordering::Relaxed);
                        let Some(item) = items.get(k) else { return out };
                        out.push((k, f(item)));
                    }
                })
            })
            .collect();
        workers.into_iter().flat_map(|w| w.join().unwrap_or_else(|e| std::panic::resume_unwind(e))).collect()
    });
    done.sort_unstable_by_key(|&(k, _)| k);
    done.into_iter().map(|(_, r)| r).collect()
}

/// Adaptive Simpson's rule over point queries, independent of the line query's own quadrature:
/// `steps` uniform panels, each halved until it resolves the clumps of molecular clouds and complexes
/// down to their floors.
fn simpson_column(medium: &Medium, from: [f64; 3], to: [f64; 3], steps: usize) -> (PerPhase, PerPhase) {
    let d = [to[0] - from[0], to[1] - from[1], to[2] - from[2]];
    let length = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    let sample_at = |t: f64| {
        let s = medium.sample([from[0] + t * d[0], from[1] + t * d[1], from[2] + t * d[2]], 0.0);
        (s.density, s.dust)
    };
    let dt = 1.0 / steps as f64;
    // Panels in parallel (each re-samples its own left end, the same point its neighbour ends on),
    // summed in panel order.
    let panels: Vec<usize> = (0..steps).collect();
    let integrals = par_map(&panels, |&k| {
        let (t0, t1) = (k as f64 * dt, (k + 1) as f64 * dt);
        adaptive_simpson(&sample_at, t0, t1, sample_at(t0), sample_at(0.5 * (t0 + t1)), sample_at(t1), 0)
    });
    let (mut gas, mut dust) = (PerPhase::default(), PerPhase::default());
    for (g, du) in integrals {
        gas = gas + g * (length * PC_CM);
        dust = dust + du * (length * PC_CM);
    }
    (gas, dust)
}

/// ∫ over [a, b] of the gas and dust by Simpson's rule, halving until the halves agree in every
/// phase to 10⁻⁹ of the panel (or 22 halvings).
fn adaptive_simpson(
    f: &impl Fn(f64) -> (PerPhase, PerPhase),
    a: f64,
    b: f64,
    fa: (PerPhase, PerPhase),
    fm: (PerPhase, PerPhase),
    fb: (PerPhase, PerPhase),
    depth: u32,
) -> (PerPhase, PerPhase) {
    let h = b - a;
    let whole = ((fa.0 + fm.0 * 4.0 + fb.0) * (h / 6.0), (fa.1 + fm.1 * 4.0 + fb.1) * (h / 6.0));
    let (l, r) = (f(a + 0.25 * h), f(a + 0.75 * h));
    let left = ((fa.0 + l.0 * 4.0 + fm.0) * (h / 12.0), (fa.1 + l.1 * 4.0 + fm.1) * (h / 12.0));
    let right = ((fm.0 + r.0 * 4.0 + fb.0) * (h / 12.0), (fm.1 + r.1 * 4.0 + fb.1) * (h / 12.0));
    let halves = (left.0 + right.0, left.1 + right.1);
    let close = |x: PerPhase, y: PerPhase| x.iter().zip(y.iter()).all(|((_, p), (_, q))| (p - q).abs() <= 1e-9 * p.abs().max(1e-30 * h));
    if depth >= 22 || (close(whole.0, halves.0) && close(whole.1, halves.1)) {
        return halves;
    }
    let lo = adaptive_simpson(f, a, a + 0.5 * h, fa, l, fm, depth + 1);
    let hi = adaptive_simpson(f, a + 0.5 * h, b, fm, r, fb, depth + 1);
    (lo.0 + hi.0, lo.1 + hi.1)
}

const SUN: [f64; 3] = gx_galaxy::model::SUN;

/// The most massive **catalogued** cloud near Sol with a molecular core.
fn catalogued_probe(medium: &Medium) -> MolecularCloud {
    medium
        .molecular_clouds()
        .filter(|c| c.catalogued && c.name.is_none() && c.mass_solar > 0.0)
        .max_by(|a, b| (a.mass_solar + a.envelope_mass_solar).total_cmp(&(b.mass_solar + b.envelope_mass_solar)))
        .expect("the catalogue must hold clouds with molecular cores")
}

/// Heliocentric distance (pc), Galactic longitude and latitude (degrees) of a galactocentric point.
fn heliocentric_dlb(p: [f64; 3]) -> (f64, f64, f64) {
    let h = [SUN[0] - p[0], p[1] - SUN[1], p[2] - SUN[2]];
    let d = (h[0] * h[0] + h[1] * h[1] + h[2] * h[2]).sqrt();
    (d, h[1].atan2(h[0]).to_degrees().rem_euclid(360.0), (h[2] / d).asin().to_degrees())
}

/// The first radiation-bounded **H II region** (with an ionised rim) at least 10 pc across.
fn rimmed_probe(medium: &Medium) -> HiiRegion {
    medium.hii_regions().find(|r| r.ionised_rim && r.radius_pc > 10.0).expect("a radiation-bounded H II region")
}

/// The first leaky **H II region** whose leaked light ionises a halo.
fn leaky_probe(medium: &Medium) -> HiiRegion {
    medium.hii_regions().find(|r| r.halo_mass_solar > 0.0 && r.halo_radius_pc > 100.0).expect("a leaky H II region with a halo")
}

/// Sgr B2, the most massive named cloud of the central molecular zone (ADR 0002).
fn sgr_b2(medium: &Medium) -> MolecularCloud {
    medium.molecular_clouds().find(|c| c.name == Some("Sgr B2")).expect("Sgr B2 must be catalogued")
}

fn probe_cloud(medium: &Medium) -> MolecularCloud {
    medium
        .molecular_clouds()
        .find(|c| c.mass_solar > 5.0e5 && c.radius_pc > 30.0)
        .expect("galaxy seed must have a large molecular cloud")
}

/// A seeded cloud of a few thousand M☉ among the most active, and its filament with the most cores.
fn star_forming_probe(medium: &Medium) -> (MolecularCloud, Filament) {
    let cloud = medium
        .molecular_clouds()
        .find(|c| !c.catalogued && c.zone.is_none() && (3.0e3..2.0e4).contains(&c.mass_solar) && c.dense_share > 0.085)
        .expect("some clouds form stars briskly");
    let filament = medium.filaments(cloud.id).into_iter().max_by_key(|f| f.cores.len()).expect("the cloud has filaments");
    (cloud, filament)
}

#[test]
fn a_line_column_is_the_integral_of_point_densities_along_it() {
    let medium = shared_medium(GOLDEN_SEED);
    // Pick a substantial molecular cloud to test full, partial (starting inside), and grazing chords.
    let cloud = probe_cloud(&medium);
    let c = cloud.centre_pc;
    let r = cloud.radius_pc;
    let lines = [
        (SUN, [0.0, 0.0, 0.0]),                    // towards the Galactic centre, in the plane
        (SUN, [SUN[0], 0.0, 5000.0]),              // north Galactic pole, 5 kpc up
        ([20000.0, -3000.0, -4000.0], [17000.0, 6000.0, 3500.0]), // obliquely through the flared outer disc
        ([-12000.0, 14000.0, 30.0], [25000.0, 1000.0, -60.0]),     // grazing the plane across the outer disc
        ([4000.0, -9000.0, 10.0], [9000.0, 2000.0, -10.0]),        // across the arms and their dust lanes
        ([0.0, 25000.0, -2000.0], [0.0, 25000.0, 10000.0]),        // vertically through the warped outer north disc
        ([c[0] - 1.5 * r, c[1] - 0.3 * r, c[2] - 0.2 * r], [c[0] + 1.5 * r, c[1] + 0.4 * r, c[2] + 0.1 * r]), // full chord through a molecular cloud
        ([c[0] + 0.15 * r, c[1] - 0.1 * r, c[2]], [c[0] + 1.4 * r, c[1] + 0.2 * r, c[2] + 0.3 * r]),           // partial chord starting inside a molecular cloud
        ([c[0] - 1.2 * r, c[1] + 0.85 * r, c[2]], [c[0] + 1.2 * r, c[1] + 0.85 * r, c[2]]),                    // grazing chord near a molecular cloud edge
        (SUN, catalogued_probe(&medium).centre_pc),                                                             // from Sol into a catalogued cloud
        (SUN, [SUN[0] + 400.0, -300.0, SUN[2] - 150.0]),                                                        // through the catalogued medium toward Orion
        (SUN, sgr_b2(&medium).centre_pc),                                                                       // into Sgr B2, through the bar region
        ([-400.0, -300.0, 30.0], [400.0, 300.0, -30.0]),                                                        // across the central molecular zone and the x1 disc
        ([2600.0, 1500.0, 0.0], [-200.0, 150.0, 0.0]),                                                          // along the near bar lane
    ];
    // Through an H II region's shell and cavity, from inside its shell outward, and across a leaky
    // region's halo.
    let (h, k) = (rimmed_probe(&medium), leaky_probe(&medium));
    let (hc, hr, kc, kr) = (h.centre_pc, h.radius_pc, k.centre_pc, k.halo_radius_pc);
    let lines = lines.into_iter().chain([
        ([hc[0] - 1.5 * hr, hc[1] + 0.2 * hr, hc[2] - 0.1 * hr], [hc[0] + 1.5 * hr, hc[1] - 0.3 * hr, hc[2] + 0.2 * hr]),
        ([hc[0] + 0.9 * hr, hc[1], hc[2]], [hc[0] + 2.0 * hr, hc[1] + 0.5 * hr, hc[2]]),
        ([kc[0] - 1.3 * kr, kc[1] - 0.4 * kr, kc[2]], [kc[0] + 1.3 * kr, kc[1] + 0.2 * kr, kc[2] + 0.3 * kr]),
    ]);
    // Across a filament's crest, from a prestellar core's centre outward, and along the crest.
    let (_, filament) = star_forming_probe(medium);
    let (f, core) = (filament.crest_pc(0.1), filament.cores[0].centre_pc);
    let lines = lines.chain([
        ([f[0] - 0.7, f[1] + 0.4, f[2] - 0.3], [f[0] + 0.7, f[1] - 0.4, f[2] + 0.3]),
        (core, [core[0] + 0.5, core[1] - 0.8, core[2] + 0.6]),
        (filament.crest_pc(-1.0), filament.crest_pc(1.0)),
    ]);
    for (from, to) in lines {
        let column = medium.column(from, to);
        let (gas, dust) = simpson_column(&medium, from, to, 50_000);
        for (phase, expected) in gas.iter() {
            let error = relative(column.phase[phase], expected);
            assert!(error < 1e-7, "{phase:?} {from:?}→{to:?}: line {:e} vs points {expected:e}", column.phase[phase]);
        }
        for (phase, expected) in dust.iter() {
            let error = relative(column.dust[phase], expected);
            assert!(error < 1e-7, "{phase:?} interstellar dust {from:?}→{to:?}: line {:e} vs points {expected:e}", column.dust[phase]);
        }
        assert!(relative(column.hydrogen, gas.total()) < 1e-7, "hydrogen {from:?}→{to:?}");
    }
    // Confirm the molecular-cloud-crossing line actually picked up molecular gas and interstellar dust.
    let through = medium.column([c[0] - 1.5 * r, c[1], c[2]], [c[0] + 1.5 * r, c[1], c[2]]);
    assert!(through.phase[Phase::Molecular] > 0.0);
    assert!(through.dust[Phase::Molecular] > 0.0);
}

/// Asserts that the mean over the cube of side `scale` at `centre` is the mean of the means over its
/// eight half-size cubes, to 10⁻⁹ in every phase's gas and interstellar dust; returns whether the
/// cube holds molecular gas.
fn assert_nests(medium: &Medium, centre: [f64; 3], scale: f64) -> bool {
    let coarse = medium.sample(centre, scale);
    let (mut gas, mut dust) = (PerPhase::default(), PerPhase::default());
    for corner in 0..8 {
        let offset = [0, 1, 2].map(|axis| if corner >> axis & 1 == 1 { 0.25 * scale } else { -0.25 * scale });
        let sub = medium.sample([centre[0] + offset[0], centre[1] + offset[1], centre[2] + offset[2]], 0.5 * scale);
        gas = gas + sub.density * 0.125;
        dust = dust + sub.dust * 0.125;
    }
    for (what, coarse, fine) in [("gas", coarse.density, gas), ("dust", coarse.dust, dust)] {
        for (phase, expected) in fine.iter() {
            let error = relative(coarse[phase], expected);
            assert!(error < 1e-9, "{phase:?} {what} at {centre:?}, scale {scale} pc: coarse {:e} vs fine {expected:e} ({error:e})", coarse[phase]);
        }
    }
    coarse.density[Phase::Molecular] > 0.0
}

#[test]
fn a_coarse_sample_is_the_mean_of_its_eight_finer_samples() {
    let medium = shared_medium(GOLDEN_SEED);
    let cloud = probe_cloud(&medium);
    let c = cloud.centre_pc;
    let r = cloud.radius_pc;
    let centres = [
        SUN,
        [0.0, 0.0, 0.0],                // the axis
        [3000.0, 2200.0, -40.0],        // the inner rise to the plateau
        [8700.0, -8700.0, 150.0],       // the plateau's outer edge (12.3 kpc), off the plane
        [-21000.0, 4000.0, 900.0],      // the flared outer disc
        [5000.0, 1000.0, 2500.0],       // the extraplanar layer
        [-2990.0, 5996.0, 30.0],        // on a dust lane, 6.7 kpc out
        [-60.0, 140.0, 5.0],            // on the central molecular zone's ring
        [700.0, 300.0, 20.0],           // the tilted x1 disc
        [1200.0, 900.0, 0.0],           // the near bar lane
        [-1500.0, -2900.0, 0.0],        // the far 3-kpc arm
    ];
    let mut cases: Vec<([f64; 3], f64)> = Vec::new();
    for centre in centres {
        for scale in [0.02, 1.0, 37.0, 160.0, 800.0, 3200.0, 25600.0] {
            cases.push((centre, scale));
        }
    }
    // Up to 409.6 kpc: well past the disc, the extraplanar layer's flared reach and the old 25.6 kpc cap.
    for centre in centres {
        for scale in [102_400.0, 409_600.0] {
            cases.push((centre, scale));
        }
    }
    // Exercise molecular-cloud-centred, face-straddling and edge-grazing cubes across relevant scales,
    // for a seeded cloud and for a catalogued cloud's core and envelope.
    let k = catalogued_probe(&medium);
    let (kc, kr, ke) = (k.centre_pc, k.radius_pc, k.envelope_radius_pc);
    let (bc, br) = (sgr_b2(&medium).centre_pc, sgr_b2(&medium).radius_pc);
    for centre in [
        bc,
        [bc[0] + 0.98 * br, bc[1], bc[2]],
        c,
        [c[0] + 0.45 * r, c[1] - 0.3 * r, c[2] + 0.25 * r],
        [c[0] + 0.98 * r, c[1], c[2]],
        kc,
        [kc[0] + 0.98 * kr, kc[1], kc[2]],
        [kc[0], kc[1] - 0.6 * ke, kc[2] + 0.3 * ke],
    ] {
        for scale in [0.02, 1.0, 37.0, 160.0, 800.0, 3200.0] {
            cases.push((centre, scale));
        }
    }
    // Inside a filament and a prestellar core, down to the 0.02 pc floor.
    let (_, filament) = star_forming_probe(medium);
    let core = filament.cores[0];
    for centre in [filament.crest_pc(0.1), filament.crest_pc(-0.99), core.centre_pc, [core.centre_pc[0] + 0.9 * core.radius_pc, core.centre_pc[1], core.centre_pc[2]]] {
        for scale in [0.02, 0.04, 0.1, 0.5, 2.0, 10.0] {
            cases.push((centre, scale));
        }
    }
    // And H II regions: centred on a bubble, straddling its shell, and on a leaky region's halo edge.
    let (h, k) = (rimmed_probe(&medium), leaky_probe(&medium));
    let (hc, hr, kc, kr) = (h.centre_pc, h.radius_pc, k.centre_pc, k.halo_radius_pc);
    for centre in [hc, [hc[0] + 0.85 * hr, hc[1] - 0.2 * hr, hc[2] + 0.1 * hr], [kc[0] + 0.97 * kr, kc[1], kc[2]]] {
        for scale in [0.02, 1.0, 9.0, 37.0, 160.0, 800.0] {
            cases.push((centre, scale));
        }
    }
    // The slowest cubes first, so they do not trail the parallel run.
    cases.sort_by(|a, b| b.1.total_cmp(&a.1));
    let molecular = par_map(&cases, |&(centre, scale)| assert_nests(medium, centre, scale));
    assert!(molecular.contains(&true), "cube-splitting test must exercise non-zero molecular clouds");
}

const POINTS: [[f64; 3]; 8] = [
    SUN,
    [0.0, 0.0, 0.0],
    [4000.0, -1500.0, 60.0],
    [-11000.0, 7000.0, -350.0],
    [18000.0, 9000.0, 1200.0],
    [-30000.0, -5000.0, 4000.0],
    [0.0, 25000.0, 3600.0],   // outer warped north disc
    [0.0, -25000.0, -1000.0], // outer warped south disc
];
/// Points in the bar region: the central molecular zone's ring, the x1 disc, a bar lane and a 3-kpc arm.
const INNER_POINTS: [[f64; 3]; 4] = [[-60.0, 140.0, 5.0], [700.0, 300.0, 20.0], [1200.0, 900.0, 0.0], [-1500.0, -2900.0, 0.0]];
const SCALES: [f64; 4] = [0.0, 0.1, 50.0, 2000.0];
const LINES: [([f64; 3], [f64; 3]); 6] = [
    (SUN, [0.0, 0.0, 0.0]),
    (SUN, [SUN[0], 0.0, 100_000.0]),
    (SUN, [-25000.0, 3000.0, -800.0]),
    ([60000.0, 0.0, 30000.0], [-60000.0, 0.0, -30000.0]),
    ([4000.0, -9000.0, 10.0], [9000.0, 2000.0, -10.0]),
    ([0.0, 25000.0, -4000.0], [0.0, 25000.0, 12000.0]),
];

fn molecular_cloud_id_json(id: Option<MolecularCloudId>) -> serde_json::Value {
    match id {
        None => serde_json::Value::Null,
        Some(id) => serde_json::Value::String(id.to_string()),
    }
}

/// Point, scale, mid-plane and line queries at fixed positions plus one in-molecular-cloud point
/// and one molecular-cloud-crossing line, for one galaxy seed.
fn golden_values(medium: &Medium) -> serde_json::Value {
    use serde_json::json;
    let probe = probe_cloud(medium);
    let c = probe.centre_pc;
    let r = probe.radius_pc;
    let midplane: Vec<_> = POINTS
        .iter()
        .map(|&p| json!({"xy": [p[0], p[1]], "midplane_pc": medium.midplane_pc(p[0], p[1])}))
        .collect();
    let k = catalogued_probe(medium);
    let (h, l) = (rimmed_probe(medium), leaky_probe(medium));
    let (hc, hr) = (h.centre_pc, h.radius_pc);
    let shell_point = [hc[0] + 0.85 * hr, hc[1], hc[2]];
    // The local medium (#49): the Sun in the LIC, the Local Bubble's wall toward Sco–Cen, its open
    // northern cap, Loop I's interior, and lines to α Cen and the poles.
    let local = [SUN, from_sun(330.0, 15.0, 140.0), from_sun(0.0, 90.0, 400.0), from_sun(329.0, 17.5, 236.0)];
    let b2 = sgr_b2(medium);
    // Turbulent structure (#46): off-centre inside the probe cloud, among its sub-clumps, and on the
    // mid-plane among the diffuse phases' complexes outside the catalogue's footprint.
    let inner = [SUN[0] - 3000.0, 300.0, medium.midplane_pc(SUN[0] - 3000.0, 300.0)];
    let structured = [[c[0] + 0.37 * r, c[1] - 0.21 * r, c[2] + 0.05 * r], inner];
    // Filaments and prestellar cores (#47): on a crest and in a core of a star-forming cloud.
    let (_, filament) = star_forming_probe(medium);
    let core = filament.cores[0];
    let dense = [filament.crest_pc(0.0), core.centre_pc];
    // Pillars and globules (#51): halfway down a pillar, on its foot and in the rim on its tip; in a
    // cometary globule's head and tail, a globulette and a Bok globule.
    let (pillar, cometary, globulette, bok) = small_cloud_probes(medium);
    let rim = medium.ionised_rims().find(|r| r.centre_pc == pillar.tip_pc).expect("the rim on its tip");
    let skin = std::array::from_fn(|i| rim.centre_pc[i] + 0.5 * (rim.radius_pc + rim.outer_radius_pc) * rim.toward_stars[i]);
    let axis = between(pillar.tip_pc, pillar.foot_pc, 0.5);
    let tail = between(cometary.centre_pc, cometary.tail_pc.unwrap(), 0.5);
    let small = [axis, pillar.foot_pc, skin, cometary.centre_pc, tail, globulette.centre_pc, bok.centre_pc];
    let points: Vec<[f64; 3]> =
        POINTS.into_iter().chain(INNER_POINTS).chain([c, k.centre_pc, hc, shell_point, l.centre_pc, b2.centre_pc]).chain(local).chain(structured).chain(dense).chain(small).collect();
    let lines: Vec<([f64; 3], [f64; 3])> = LINES
        .into_iter()
        .chain([
            ([c[0] - 1.5 * r, c[1] - 0.2 * r, c[2]], [c[0] + 1.5 * r, c[1] + 0.2 * r, c[2]]),
            (SUN, k.centre_pc),
            ([hc[0] - 1.5 * hr, hc[1] + 0.2 * hr, hc[2]], [hc[0] + 1.5 * hr, hc[1] - 0.2 * hr, hc[2]]),
            (SUN, b2.centre_pc),
            ([-400.0, -300.0, 30.0], [400.0, 300.0, -30.0]),
        ])
        .chain([(SUN, from_sun(315.7, -0.7, 1.35)), (SUN, from_sun(0.0, 90.0, 1000.0)), (SUN, from_sun(0.0, -90.0, 1000.0))])
        .chain([(filament.crest_pc(-1.0), core.centre_pc)])
        .chain([(between(pillar.tip_pc, pillar.foot_pc, -0.3), between(pillar.tip_pc, pillar.foot_pc, 1.1)), (bok.centre_pc, between(cometary.centre_pc, tail, -0.5))])
        .collect();
    let hii: Vec<_> = [h, l]
        .iter()
        .map(|r| {
            json!({
                "id": r.id.to_string(), "centre_pc": r.centre_pc, "radius_pc": r.radius_pc,
                "shell_inner_radius_pc": r.shell_inner_radius_pc, "stall_radius_pc": r.stall_radius_pc,
                "shell_density": r.shell_density, "leak_fraction": r.leak_fraction, "ionised_rim": r.ionised_rim,
                "halo_radius_pc": r.halo_radius_pc, "halo_mass_solar": r.halo_mass_solar,
            })
        })
        .collect();
    let regions: Vec<HiiRegion> = medium.hii_regions().collect();
    let leaked: f64 = regions.iter().map(|r| r.leak_fraction * r.ionising_photons_per_s).sum();
    let hii_summary = json!({
        "count": regions.len(),
        "ionising_photons_per_s": regions.iter().map(|r| r.ionising_photons_per_s).sum::<f64>(),
        "leaked_photons_per_s": leaked,
        "halo_mass_solar": regions.iter().map(|r| r.halo_mass_solar).sum::<f64>(),
        "regions": hii,
    });
    let named: Vec<_> = medium
        .molecular_clouds()
        .filter(|c| c.name.is_some())
        .map(|c| json!({
            "name": c.name, "id": c.id.to_string(), "centre_pc": c.centre_pc, "radius_pc": c.radius_pc,
            "mass_solar": c.mass_solar, "velocity_dispersion_km_s": c.velocity_dispersion_km_s,
        }))
        .collect();
    let mut zone_mass = std::collections::BTreeMap::new();
    for cloud in medium.molecular_clouds() {
        if let Some(zone) = cloud.zone {
            *zone_mass.entry(format!("{zone:?}")).or_insert(0.0) += cloud.mass_solar;
        }
    }
    let completeness: Vec<_> = COMPLETENESS_PROBES
        .iter()
        .map(|&(d, l, b)| {
            let m = catalogue_completeness_mass(d, l, b);
            json!({"dlb": [d, l, b], "mass_min_solar": if m.is_finite() { json!(m) } else { json!("inf") }})
        })
        .collect();

    let samples: Vec<_> = points
        .iter()
        .flat_map(|&p| SCALES.map(|scale| {
            let s = medium.sample(p, scale);
            json!({
                "position": p, "scale": scale,
                "density": Phase::ALL.map(|phase| s.density[phase]),
                "dust": Phase::ALL.map(|phase| s.dust[phase]),
                "molecular_cloud": molecular_cloud_id_json(s.molecular_cloud),
                "filament": s.filament.map(|id| id.to_string()), "prestellar_core": s.prestellar_core.map(|id| id.to_string()),
                "bubble": s.bubble.map(|b| format!("{b:?}")), "warm_cloud": s.warm_cloud,
                "temperature": Phase::ALL.map(|phase| s.temperature[phase]),
                "ionised_fraction": Phase::ALL.map(|phase| s.ionised_fraction[phase]),
                "filling_factor": Phase::ALL.map(|phase| s.filling_factor[phase]),
                "hii_region": s.hii_region.map(|id| id.to_string()),
                "pillar": s.pillar.map(|id| id.to_string()), "globule": s.globule.map(|id| id.to_string()),
            })
        }))
        .collect();
    let columns: Vec<_> = lines
        .iter()
        .map(|&(from, to)| {
            let c = medium.column(from, to);
            json!({
                "from": from, "to": to, "column": Phase::ALL.map(|phase| c.phase[phase]), "hydrogen": c.hydrogen,
                "dust": Phase::ALL.map(|phase| c.dust[phase]), "reddening": c.reddening,
                "extinction": Band::ALL.map(|band| c.extinction(band)),
            })
        })
        .collect();
    // Field and cosmic-ray queries at the fixed points plus inside a Fermi bubble and in an eROSITA
    // shell (#53).
    let fields: Vec<_> = POINTS
        .into_iter()
        .chain([[0.0, 0.0, 5000.0], [3500.0, 0.0, 7000.0]])
        .map(|p| {
            let b = medium.magnetic_field(p);
            let cr = medium.cosmic_rays(p);
            json!({
                "position": p, "coherent": b.coherent, "striated_rms": b.striated_rms, "random_rms": b.random_rms,
                "energies_gev": GOLDEN_ENERGIES_GEV,
                "protons": GOLDEN_ENERGIES_GEV.map(|e| cr.proton_intensity(e)),
                "electrons": GOLDEN_ENERGIES_GEV.map(|e| cr.electron_intensity(e)),
                "positrons": GOLDEN_ENERGIES_GEV.map(|e| cr.positron_intensity(e)),
            })
        })
        .collect();
    json!({
        "seed": GOLDEN_SEED, "midplane": midplane, "samples": samples, "columns": columns, "completeness": completeness,
        "named_clouds": named, "inner_zone_molecular_mass": zone_mass, "fields": fields, "local_group": local_group_golden(medium),
        "hii": hii_summary,
        "remnants": remnant_golden_values(medium),
        "small_clouds": small_cloud_golden(medium),
    })
}

/// The counts and masses of pillars, globules and ionised rims, and one of each.
fn small_cloud_golden(medium: &Medium) -> serde_json::Value {
    use serde_json::json;
    let (p, c, s, b) = small_cloud_probes(medium);
    let kinds: Vec<_> = [GlobuleKind::Cometary, GlobuleKind::Globulette, GlobuleKind::Bok]
        .iter()
        .map(|&kind| {
            let masses: Vec<f64> = medium.globules().filter(|g| g.id.kind() == kind).map(|g| g.mass_solar).collect();
            json!({"kind": format!("{kind:?}"), "count": masses.len(), "mass_solar": masses.iter().sum::<f64>()})
        })
        .collect();
    let globules: Vec<_> = [c, s, b]
        .iter()
        .map(|g| json!({
            "id": g.id.to_string(), "centre_pc": g.centre_pc, "radius_pc": g.radius_pc, "tail_pc": g.tail_pc, "mass_solar": g.mass_solar,
            "hii_region": g.hii_region.map(|id| id.to_string()), "core": g.core.map(|id| id.to_string()),
        }))
        .collect();
    json!({
        "pillar_count": medium.pillars().count(), "pillar_mass_solar": medium.pillars().map(|p| p.mass_solar).sum::<f64>(),
        "globule_kinds": kinds, "globules": globules,
        "rim_count": medium.ionised_rims().count(), "rim_mass_solar": medium.ionised_rims().map(|r| r.mass_solar()).sum::<f64>(),
        "pillar": {
            "id": p.id.to_string(), "tip_pc": p.tip_pc, "foot_pc": p.foot_pc, "length_pc": p.length_pc, "width_pc": p.width_pc,
            "mass_solar": p.mass_solar, "density": p.density, "exposed_myr": p.exposed_myr, "rim_density": p.rim_density,
            "ionising_flux": p.ionising_flux, "core": p.core.map(|id| id.to_string()),
        },
    })
}

fn remnant_json(r: &Remnant) -> serde_json::Value {
    serde_json::json!({
        "id": r.id.to_string(), "kind": format!("{:?}", r.kind), "type": format!("{:?}", r.supernova_type),
        "stage": format!("{:?}", r.stage), "centre_pc": r.centre_pc, "radius_pc": r.radius_pc, "age_yr": r.age_yr,
        "shock_velocity_km_s": r.shock_velocity_km_s, "interior_temperature_k": r.interior_temperature_k,
        "interior_density_cm3": r.interior_density_cm3, "ambient_density_cm3": r.ambient_density_cm3,
        "supernovae": r.supernovae, "radio_surface_brightness": r.radio_surface_brightness,
        "compact_object": r.compact_object.map(|c| format!("{:?} {} {:?} {:?}", c.kind, c.mass_solar, c.star, c.spin_down_erg_s)),
        "pulsar_wind_nebula_radius_pc": r.pulsar_wind_nebula_radius_pc, "name": r.name,
    })
}

/// Counts of remnants by source, the first two of each source, the supernova counts and a sample
/// at the first remnant's centre.
fn remnant_golden_values(medium: &Medium) -> serde_json::Value {
    use serde_json::json;
    let remnants: Vec<Remnant> = medium.remnants().collect();
    let source = |r: &Remnant| r.id.as_u64() >> 56;
    let by_source: Vec<_> = (1..=5)
        .map(|k| {
            let of: Vec<&Remnant> = remnants.iter().filter(|r| source(r) == k).collect();
            json!({"source": k, "count": of.len(), "first": of.iter().take(2).map(|r| remnant_json(r)).collect::<Vec<_>>()})
        })
        .collect();
    let counts = medium.supernova_counts(1e5);
    let first = remnants[0];
    let at = medium.sample(first.centre_pc, 0.0);
    json!({
        "by_source": by_source, "replaced": medium.replaced_remnants().count(),
        "supernovae_1e5_yr": [counts.collapse, counts.thermonuclear],
        "sample_at_first": {"remnant": at.remnant.map(|id| id.to_string()), "hot_temperature": at.temperature[Phase::HotDisc]},
    })
}

/// Local Group queries: points in the four galaxies, 30 Doradus and the Stream; lines from the Sun
/// through them; and the catalogue.
fn local_group_golden(medium: &Medium) -> serde_json::Value {
    use gx_galaxy::medium::{LocalGroupGas, equatorial_direction};
    use serde_json::json;
    let lg = medium.local_group();
    let from_sun = |dir: [f64; 3], d: f64| [SUN[0] + d * dir[0], SUN[1] + d * dir[1], SUN[2] + d * dir[2]];
    // (α, δ, distance in pc): the four galaxies' centres, 30 Doradus, NGC 604, the Stream at
    // L_MS ≈ −27° and the Leading Arm near NGC 3783.
    let targets = [
        (80.8946, -69.7561, 49_590.0),
        (13.1588, -72.8003, 62_440.0),
        (10.6848, 41.2690, 761_000.0),
        (23.4621, 30.6603, 809_000.0),
        (84.676, -69.101, 49_400.0),
        (23.643, 30.787, 809_000.0),
        (6.0, -75.0, 55_000.0),
        (174.76, -37.74, 55_000.0),
    ];
    let gas = |g: LocalGroupGas| json!([g.atomic, g.molecular, g.ionised, g.dust]);
    let samples: Vec<_> = targets
        .iter()
        .map(|&(ra, dec, d)| {
            let p = from_sun(equatorial_direction(ra, dec), d);
            let s = lg.sample(p);
            json!({"position": p, "galaxies": gas(s.galaxies), "stream": gas(s.stream), "starlight": s.starlight, "h_alpha": s.h_alpha, "galaxy": s.galaxy.map(|g| format!("{g:?}"))})
        })
        .collect();
    let columns: Vec<_> = targets
        .iter()
        .map(|&(ra, dec, d)| {
            let to = from_sun(equatorial_direction(ra, dec), 2.0 * d);
            let c = lg.column(SUN, to);
            json!({
                "to": to, "galaxies": gas(c.galaxies), "stream": gas(c.stream), "internal_reddening": c.internal_reddening,
                "starlight": c.starlight, "attenuated_starlight": c.attenuated_starlight, "h_alpha": c.h_alpha, "attenuated_h_alpha": c.attenuated_h_alpha,
            })
        })
        .collect();
    let catalogue = lg.catalogue();
    let dwarfs: Vec<_> = catalogue.iter().step_by(10).map(|g| json!({"name": g.name, "position": g.position_pc, "absolute_v": g.absolute_v})).collect();
    json!({"samples": samples, "columns": columns, "catalogued": catalogue.len(), "dwarfs": dwarfs})
}

/// Kinetic energies (GeV) at which the cosmic-ray goldens are pinned.
const GOLDEN_ENERGIES_GEV: [f64; 5] = [0.1, 1.0, 10.0, 100.0, 1000.0];

const GOLDEN_SEED: u64 = 42;
/// Another galaxy seed, for seed dependence.
const OTHER_SEED: u64 = 7_000_001;

/// (distance pc, l°, b°) at which the completeness rule is pinned.
const COMPLETENESS_PROBES: [(f64, f64, f64); 6] =
    [(50.0, 0.0, 0.0), (500.0, 0.0, 0.0), (1000.0, 120.0, -30.0), (1248.0, 200.0, 45.0), (2000.0, 90.0, 0.0), (2000.0, 300.0, -60.0)];

/// Every number in `now` within `tolerance` (relative) of the same number in `stored`; every other
/// value equal. Relative, like tests/golden.rs, so other platforms' libm can match (#62).
fn assert_close(stored: &serde_json::Value, now: &serde_json::Value, tolerance: f64, at: &str) {
    use serde_json::Value;
    match (stored, now) {
        (Value::Number(a), Value::Number(b)) => {
            let (a, b) = (a.as_f64().unwrap(), b.as_f64().unwrap());
            assert!((a - b).abs() <= tolerance * a.abs().max(b.abs()), "{at}: stored {a:e}, now {b:e}");
        }
        (Value::Array(a), Value::Array(b)) => {
            assert_eq!(a.len(), b.len(), "{at}: length");
            for (i, (x, y)) in a.iter().zip(b).enumerate() {
                assert_close(x, y, tolerance, &format!("{at}[{i}]"));
            }
        }
        (Value::Object(a), Value::Object(b)) => {
            assert_eq!(a.keys().collect::<Vec<_>>(), b.keys().collect::<Vec<_>>(), "{at}: keys");
            for (key, x) in a {
                assert_close(x, &b[key], tolerance, &format!("{at}.{key}"));
            }
        }
        _ => assert_eq!(stored, now, "{at}"),
    }
}

#[test]
fn queries_match_the_golden_fixture() {
    let path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/golden_medium.json");
    let now = golden_values(&Medium::new(GOLDEN_SEED));
    if std::env::var("GX_BLESS").is_ok() {
        std::fs::write(&path, serde_json::to_string_pretty(&now).unwrap() + "\n").unwrap();
        return;
    }
    let stored: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&path).expect("golden_medium.json; bless with GX_BLESS=1")).unwrap();
    assert_close(&stored, &now, 1e-9, "medium goldens (re-bless deliberately with GX_BLESS=1)");
}

#[test]
fn the_medium_depends_on_the_seed_and_is_deterministic() {
    let (a, a_again, b) = (Medium::new(GOLDEN_SEED), Medium::new(GOLDEN_SEED), shared_medium(OTHER_SEED));
    // Determinism and call-order independence for the same seed.
    for p in POINTS.iter().rev() {
        assert_eq!(a.midplane_pc(p[0], p[1]), a_again.midplane_pc(p[0], p[1]), "midplane at {p:?}");
        assert_eq!(a.sample(*p, 50.0), a_again.sample(*p, 50.0), "sample at {p:?}");
    }
    for (from, to) in LINES.iter().rev() {
        assert_eq!(a.column(*from, *to), a_again.column(*from, *to), "column {from:?}→{to:?}");
    }
    // Different seeds produce different mid-plane ripples (corrugations and scalloping) and queries.
    for p in [[4000.0, -1500.0, 60.0], [0.0, 25000.0, 3600.0]] {
        assert_ne!(a.midplane_pc(p[0], p[1]), b.midplane_pc(p[0], p[1]), "midplane seed dependence at {p:?}");
        assert_ne!(a.sample(p, 50.0), b.sample(p, 50.0), "sample seed dependence at {p:?}");
    }
    assert_ne!(a.column(SUN, [0.0, 0.0, 0.0]), b.column(SUN, [0.0, 0.0, 0.0]));
}

#[test]
fn molecular_gas_lives_only_in_discrete_molecular_clouds() {
    let medium = shared_medium(GOLDEN_SEED);
    // Far above the disc, outside every molecular cloud: zero molecular gas and interstellar dust,
    // no molecular cloud id.
    let empty_point = medium.sample([SUN[0], 0.0, 4000.0], 0.0);
    assert_eq!(empty_point.density[Phase::Molecular], 0.0);
    assert_eq!(empty_point.dust[Phase::Molecular], 0.0);
    assert_eq!(empty_point.molecular_cloud, None);

    let empty_line = medium.column([SUN[0], 0.0, 4000.0], [SUN[0], 0.0, 8000.0]);
    assert_eq!(empty_line.phase[Phase::Molecular], 0.0);
    assert_eq!(empty_line.dust[Phase::Molecular], 0.0);

    // Every seeded molecular cloud reports positive molecular gas and interstellar dust and an id at its centre.
    let cloud: MolecularCloud = medium.molecular_clouds().next().expect("galaxy seed must produce molecular clouds");
    let looked_up = medium.molecular_cloud(cloud.id).expect("molecular cloud id must resolve");
    assert_eq!(looked_up, cloud);
    let inside = medium.sample(cloud.centre_pc, 0.0);
    assert!(inside.density[Phase::Molecular] > 0.0);
    assert!(inside.dust[Phase::Molecular] > 0.0);
    assert!(inside.molecular_cloud.is_some());
    let id: MolecularCloudId = inside.molecular_cloud.unwrap();
    assert!(medium.molecular_cloud(id).is_some());

    // Small molecular clouds with masses typical of a Bok globule (0.1–1 pc across, a few solar
    // masses) form the continuous small end of the molecular cloud population without a separate component.
    let bok = medium
        .molecular_clouds()
        .find(|c| c.mass_solar <= 50.0 && (0.1..=1.0).contains(&(2.0 * c.radius_pc)))
        .expect("molecular clouds with masses typical of a Bok globule must exist at the small end");
    let inside_bok = medium.sample(bok.centre_pc, 0.0);
    assert!(inside_bok.density[Phase::Molecular] > 0.0);
    assert!(inside_bok.molecular_cloud.is_some());
}

#[test]
fn molecular_cloud_id_is_opaque_canonical_and_ordered() {
    let a1 = Medium::new(GOLDEN_SEED);
    let a2 = Medium::new(GOLDEN_SEED);

    let probe = probe_cloud(&a1);
    let id = a1
        .sample(probe.centre_pc, 0.0)
        .molecular_cloud
        .expect("probe molecular cloud centre must report an id");
    assert_ne!(id.as_u64(), 0);
    assert_eq!(Some(id), a2.sample(probe.centre_pc, 0.0).molecular_cloud);

    // Neither Debug nor Display exposes seeding or tiling internals.
    for repr in [format!("{id:?}"), format!("{id}")] {
        let lower = repr.to_ascii_lowercase();
        for forbidden in ["tile", "seeded", "index"] {
            assert!(!lower.contains(forbidden), "MolecularCloudId formatting leaked `{forbidden}`: {repr}");
        }
    }

    // Molecular cloud ids are strictly ordered and every id resolves back to its summary.
    let mut prev: Option<MolecularCloudId> = None;
    for cloud in a1.molecular_clouds().take(256) {
        if let Some(p) = prev {
            assert!(p < cloud.id, "molecular cloud ids must be strictly ordered");
        }
        assert_eq!(a1.molecular_cloud(cloud.id), Some(cloud));
        prev = Some(cloud.id);
    }
}

#[test]
fn seeded_molecular_clouds_are_canonical_seed_dependent_and_order_independent() {
    let a1 = Medium::new(GOLDEN_SEED);
    let a2 = Medium::new(GOLDEN_SEED);
    let b = shared_medium(OTHER_SEED);

    // Same seed produces bit-identical molecular clouds and point/line queries regardless of call order.
    let c1: Vec<MolecularCloud> = a1.molecular_clouds().take(32).collect();
    let c2: Vec<MolecularCloud> = a2.molecular_clouds().take(32).collect();
    assert_eq!(c1, c2);
    let cb: Vec<MolecularCloud> = b.molecular_clouds().take(32).collect();
    assert_ne!(c1, cb, "different galaxy seeds must produce different molecular clouds");

    let probe_points: Vec<[f64; 3]> = POINTS.into_iter().chain(c1.iter().take(5).map(|c| c.centre_pc)).collect();
    let forward: Vec<_> = probe_points.iter().map(|&p| a1.sample(p, 0.0)).collect();
    let mut reversed: Vec<_> = probe_points.iter().rev().map(|&p| a2.sample(p, 0.0)).collect();
    reversed.reverse();
    assert_eq!(forward, reversed, "point queries must not depend on call order");

    let cols_fwd: Vec<_> = LINES.iter().map(|&(from, to)| a1.column(from, to)).collect();
    let mut cols_rev: Vec<_> = LINES.iter().rev().map(|&(from, to)| a2.column(from, to)).collect();
    cols_rev.reverse();
    assert_eq!(cols_fwd, cols_rev, "line queries must not depend on call order");

    // Molecular queries differ across seeds.
    let hit_a = a1.sample(c1[0].centre_pc, 0.0);
    let hit_b = b.sample(c1[0].centre_pc, 0.0);
    assert_ne!(hit_a.molecular_cloud, hit_b.molecular_cloud);
    assert_ne!(
        a1.column(SUN, [0.0, 0.0, 0.0]).phase[Phase::Molecular],
        b.column(SUN, [0.0, 0.0, 0.0]).phase[Phase::Molecular],
    );
}

#[test]
fn grazing_queries_inside_molecular_cloud_boundaries_see_molecular_gas() {
    let medium = shared_medium(GOLDEN_SEED);
    // Check point, line, and cube queries just inside the top and bottom poles (within 1e-8 of
    // the molecular cloud radius) across a broad sample of molecular clouds, catching any
    // spatial-culling bound narrowing (ADR 0004 / ADR 0005).
    let mut checked = 0usize;
    for cloud in medium.molecular_clouds().filter(|c| c.radius_pc > 10.0).take(200) {
        let [cx, cy, cz] = cloud.centre_pc;
        let r = cloud.radius_pc;
        let eps = 1e-8 * r;
        for sign in [-1.0, 1.0] {
            let z_edge = cz + sign * (r - eps);
            let p = [cx, cy, z_edge];
            let s = medium.sample(p, 0.0);
            assert!(
                s.density[Phase::Molecular] > 0.0 && s.molecular_cloud.is_some(),
                "point {p:?} inside molecular cloud {} (r={r}) was culled",
                cloud.id,
            );
            let col = medium.column([cx - 1.5 * r, cy, z_edge], [cx + 1.5 * r, cy, z_edge]);
            assert!(
                col.phase[Phase::Molecular] > 0.0,
                "grazing chord at z={z_edge} through molecular cloud {} was culled",
                cloud.id,
            );
            for lateral in [[cx + sign * (r - eps), cy, cz], [cx, cy + sign * (r - eps), cz]] {
                let sl = medium.sample(lateral, 0.0);
                assert!(
                    sl.density[Phase::Molecular] > 0.0 && sl.molecular_cloud.is_some(),
                    "lateral point {lateral:?} inside molecular cloud {} (r={r}) was culled",
                    cloud.id,
                );
            }
            let cube_scale = 2e-4 * r;
            let cube_centre = [cx, cy, cz + sign * r];
            let cube = medium.sample(cube_centre, cube_scale);
            assert!(
                cube.density[Phase::Molecular] > 0.0,
                "grazing cube at {cube_centre:?} (scale {cube_scale}) touching molecular cloud {} was culled",
                cloud.id,
            );
        }
        checked += 1;
    }
    assert_eq!(checked, 200);
}

#[test]
fn the_completeness_rule_is_sigma_min_omega_min_d_squared_inside_each_footprint() {
    // Edenhofer 2024 (68.6 pc–1.248 kpc, whole sky): Σ_min = 2 M☉ pc⁻² and Ω_min = 4 N_side 256
    // pixels = 6.391586616190171×10⁻⁵ sr, so M_min = 1.2783173232380342×10⁻⁴ d² M☉.
    let k = 2.0 * 6.391586616190171e-5;
    for (d, l, b) in [(500.0, 0.0, 0.0), (1000.0, 120.0, -30.0), (1248.0, 200.0, 45.0), (70.0, 300.0, 80.0)] {
        let m = catalogue_completeness_mass(d, l, b);
        assert!(relative(m, k * d * d) < 1e-12, "M_min({d}, {l}, {b}) = {m}");
    }
    assert!(relative(catalogue_completeness_mass(500.0, 0.0, 0.0), 31.957933080950855) < 1e-12);
    assert!(relative(catalogue_completeness_mass(1000.0, 120.0, -30.0), 127.83173232380342) < 1e-12);
    // Inside the map's inner edge and beyond every catalogue, nothing is catalogued.
    assert_eq!(catalogue_completeness_mass(50.0, 0.0, 0.0), f64::INFINITY);
    assert_eq!(catalogue_completeness_mass(5000.0, 90.0, 0.0), f64::INFINITY);
}

#[test]
fn seeded_clouds_near_sol_stay_below_the_completeness_limit() {
    let medium = shared_medium(GOLDEN_SEED);
    let (mut catalogued, mut seeded_near) = (0, 0);
    for cloud in medium.molecular_clouds() {
        let (d, l, b) = heliocentric_dlb(cloud.centre_pc);
        if cloud.name.is_some() && cloud.zone.is_some() {
            continue; // the central molecular zone's named clouds, catalogued from the literature
        }
        if cloud.catalogued {
            catalogued += 1;
            assert!(cloud.envelope_radius_pc >= cloud.radius_pc && cloud.envelope_mass_solar >= 0.0);
            assert!(d < 1300.0 || cloud.name.is_some(), "catalogued cloud at {d} pc");
            continue;
        }
        assert_eq!(cloud.envelope_mass_solar, 0.0);
        let limit = catalogue_completeness_mass(d, l, b);
        assert!(cloud.mass_solar < limit, "seeded cloud of {} M☉ at ({d}, {l}, {b}) is above M_min = {limit}", cloud.mass_solar);
        if limit.is_finite() {
            seeded_near += 1;
        }
    }
    assert!(catalogued > 1000, "{catalogued} catalogued clouds");
    // Far from Sol nothing changes: the large seeded clouds are still there.
    assert!(medium.molecular_clouds().filter(|c| !c.catalogued && c.mass_solar > 1e5).count() > 300);
    println!("{catalogued} catalogued clouds; {seeded_near} seeded clouds inside a footprint");
}

#[test]
fn catalogued_clouds_hold_a_molecular_core_inside_an_atomic_envelope() {
    let medium = shared_medium(GOLDEN_SEED);
    let k = catalogued_probe(&medium);
    assert_eq!(medium.molecular_cloud(k.id), Some(k));
    assert!(k.envelope_mass_solar > 0.0 && k.envelope_radius_pc > k.radius_pc);
    let centre = medium.sample(k.centre_pc, 0.0);
    assert_eq!(centre.molecular_cloud, Some(k.id));
    assert!(centre.density[Phase::Molecular] > 0.0);
    // The envelope is cold atomic gas: between the core's edge and the envelope's, the point is still
    // in the cloud, holds no molecular gas from it, and more cold atomic gas than the smooth layer.
    let shell = [k.centre_pc[0] + 0.5 * (k.radius_pc + k.envelope_radius_pc), k.centre_pc[1], k.centre_pc[2]];
    let mirror = [k.centre_pc[0] + 3.0 * k.envelope_radius_pc, k.centre_pc[1], k.centre_pc[2]];
    let (in_shell, outside) = (medium.sample(shell, 0.0), medium.sample(mirror, 0.0));
    assert!(in_shell.molecular_cloud.is_some());
    assert!(in_shell.density[Phase::ColdAtomic] > outside.density[Phase::ColdAtomic]);
    // Mass: the cube around the core holds the core's molecular gas (plus any neighbour's core it touches).
    let side = 2.2 * k.radius_pc;
    let solar_per_cm3_pc3 = gx_core::units::HYDROGEN_MASS / gx_core::units::M_SUN * PC_CM.powi(3);
    let molecular = medium.sample(k.centre_pc, side).density[Phase::Molecular] * side.powi(3) * solar_per_cm3_pc3;
    let touching: f64 = medium
        .molecular_clouds()
        .filter(|c| c.id != k.id && (0..3).all(|i| (c.centre_pc[i] - k.centre_pc[i]).abs() < 0.5 * side + c.radius_pc))
        .map(|c| c.mass_solar)
        .sum();
    assert!(molecular >= k.mass_solar * (1.0 - 1e-6) && molecular <= (k.mass_solar + touching) * (1.0 + 1e-6), "{molecular} vs core {} (+{touching})", k.mass_solar);
}

/// Mean of `f` over 720 points around the ring of radius `radius` at height `dz` above the gas
/// mid-plane: turbulent structure scatters single points, so profiles are checked on ring means.
fn ring_mean_at(medium: &Medium, radius: f64, dz: f64, f: impl Fn(&gx_galaxy::medium::Sample) -> f64) -> f64 {
    (0..720)
        .map(|k| {
            let a = k as f64 * std::f64::consts::TAU / 720.0;
            let (x, y) = (radius * a.cos(), radius * a.sin());
            f(&medium.sample([x, y, medium.midplane_pc(x, y) + dz], 0.0))
        })
        .sum::<f64>()
        / 720.0
}

/// The gas mid-plane 500 pc from Sol along the solar circle: the local disc just beyond the Local
/// Bubble's wall, whose cavity holds less warm ionised gas (YMW16's J_LB) than the disc around it. On
/// the side where no **superbubble** or **supernova remnant** of this seed stands.
fn beside_sol(medium: &Medium) -> [f64; 3] {
    let radius = SUN[0].hypot(SUN[1]);
    [500.0, -500.0]
        .map(|along| {
            let phi = SUN[1].atan2(SUN[0]) + along / radius;
            let (x, y) = (radius * phi.cos(), radius * phi.sin());
            [x, y, medium.midplane_pc(x, y)]
        })
        .into_iter()
        .find(|&p| medium.sample(p, 0.0).remnant.is_none())
        .expect("undisturbed gas on one side of Sol")
}

/// A galactocentric point at heliocentric distance `d` (pc) toward (l, b) in degrees.
fn from_sun(l: f64, b: f64, d: f64) -> [f64; 3] {
    let (l, b) = (l.to_radians(), b.to_radians());
    [SUN[0] - d * b.cos() * l.cos(), SUN[1] + d * b.cos() * l.sin(), SUN[2] + d * b.sin()]
}

#[test]
fn the_local_bubble_empties_the_smooth_layers_around_the_sun() {
    let medium = shared_medium(GOLDEN_SEED);
    // The same ring and height on the far side of the Galaxy, untouched by the bubble.
    let reference = medium.sample([-SUN[0], 0.0, SUN[2]], 0.0);
    for (l, b, d) in [(0.0, 0.0, 40.0), (120.0, 30.0, 60.0), (250.0, -40.0, 50.0), (90.0, 80.0, 100.0)] {
        let p = from_sun(l, b, d);
        let here = medium.sample(p, 0.0);
        assert_eq!(here.bubble, Some(Bubble::Local), "({l}, {b}, {d})");
        // The far half of the same ring and height: complexes (#46) scatter single points, so the
        // smooth layer is their mean over 360 points.
        let radius = p[0].hypot(p[1]);
        let (mut far_gas, mut far_dust) = (0.0, 0.0);
        for k in 0..360 {
            let a = std::f64::consts::FRAC_PI_2 + std::f64::consts::PI * (k as f64 + 0.5) / 360.0;
            let s = medium.sample([radius * a.cos(), radius * a.sin(), p[2]], 0.0);
            far_gas += s.density[Phase::ColdAtomic] / 360.0;
            far_dust += s.dust[Phase::ColdAtomic] / 360.0;
        }
        let ratio = here.density[Phase::ColdAtomic] / far_gas;
        assert!(ratio > 0.0 && ratio < 0.02, "cold atomic gas at ({l}, {b}, {d}) is {ratio} of the smooth layer");
        assert!(here.dust[Phase::ColdAtomic] < 0.02 * far_dust, "cold atomic dust at ({l}, {b}, {d}): {} against {far_dust}", here.dust[Phase::ColdAtomic]);
    }
    assert!(reference.density[Phase::ColdAtomic] > 0.1);
    // Out beyond the shell the smooth layers are back.
    let beyond = medium.sample(from_sun(180.0, 0.0, 900.0), 0.0);
    assert_eq!(beyond.bubble, None);
    // The shell: toward every direction, more cold atomic gas between 69 and 650 pc than the smooth
    // layer would hold out to the shell, sum over directions.
    let column = |m: &Medium, l: f64, b: f64| m.column(SUN, from_sun(l, b, 650.0)).phase[Phase::ColdAtomic];
    assert!(column(&medium, 0.0, 0.0) > 1e20, "{}", column(&medium, 0.0, 0.0));
}

#[test]
fn the_sun_sits_in_the_local_interstellar_cloud_inside_the_local_bubble() {
    let medium = shared_medium(GOLDEN_SEED);
    let here = medium.sample(SUN, 0.0);
    assert_eq!(here.bubble, Some(Bubble::Local));
    assert_eq!(here.warm_cloud, Some("LIC"));
    assert!(here.molecular_cloud.is_none());
    // Warm, partly ionised gas of n(H I) ≈ 0.1 cm⁻³ (Linsky et al. 2022), not the smooth layer's 0.7.
    let warm = here.density[Phase::WarmAtomic];
    assert!(warm > 0.03 && warm < 0.25, "warm atomic gas at the Sun: {warm}");
    // A few parsecs away the clouds give way to the cavity.
    let away = medium.sample(from_sun(90.0, 60.0, 30.0), 0.0);
    assert_eq!(away.warm_cloud, None);
    assert!(away.density.total() < 0.02, "{:?}", away.density);
}

#[test]
fn no_seeded_cloud_lies_inside_a_bubble() {
    // Seeded clouds near Sol are drawn only below the completeness limit, which at the bubbles'
    // distances (< 700 pc) is a few tens of M☉, so at this seed none falls closer than ~1 kpc; the
    // test guards the rule for every seeded cloud and checks that the footprint still has some.
    let medium = shared_medium(GOLDEN_SEED);
    let mut near = 0;
    for cloud in medium.molecular_clouds().filter(|c| !c.catalogued) {
        assert_eq!(medium.sample(cloud.centre_pc, 0.0).bubble, None, "seeded cloud {}", cloud.id);
        near += (heliocentric_dlb(cloud.centre_pc).0 < 1300.0) as usize;
    }
    assert!(near > 0, "seeded clouds must still fill in near Sol below the completeness limit");
}

#[test]
fn the_local_medium_nests_across_scales_and_lines_integrate_its_points() {
    let medium = shared_medium(GOLDEN_SEED);
    let centres = [
        SUN,
        from_sun(330.0, 15.0, 140.0), // the Local Bubble's wall toward Sco–Cen
        from_sun(0.0, 90.0, 400.0),   // the open northern cap
        from_sun(329.0, 17.5, 236.0), // Loop I's centre
        from_sun(20.0, -10.0, 2.0),   // among the warm clouds
    ];
    let cases: Vec<([f64; 3], f64)> = centres.into_iter().flat_map(|centre| [0.3, 4.0, 37.0, 300.0].map(|scale| (centre, scale))).collect();
    par_map(&cases, |&(centre, scale)| assert_nests(medium, centre, scale));
    for (from, to) in [(SUN, from_sun(329.0, 17.5, 500.0)), (from_sun(200.0, -5.0, 8.0), from_sun(20.0, 5.0, 8.0)), (from_sun(100.0, 60.0, 300.0), from_sun(280.0, -30.0, 300.0))] {
        let column = medium.column(from, to);
        let (gas, _) = simpson_column(&medium, from, to, 400_000);
        for (phase, expected) in gas.iter() {
            assert!(relative(column.phase[phase], expected) < 1e-7, "{phase:?} {from:?}→{to:?}: {:e} vs {expected:e}", column.phase[phase]);
        }
    }
}

#[test]
fn known_bok_globules_are_catalogued_molecular_clouds() {
    let medium = shared_medium(GOLDEN_SEED);
    let globules: Vec<MolecularCloud> = medium.molecular_clouds().filter(|c| c.name.is_some() && c.zone.is_none()).collect();
    assert_eq!(globules.len(), 32);
    let b335 = globules.iter().find(|c| c.name == Some("CB 199")).expect("B335 (CB 199)");
    let (d, l, b) = heliocentric_dlb(b335.centre_pc);
    assert!((d - 100.0).abs() < 0.1 && (l - 44.9).abs() < 0.2 && (b + 6.6).abs() < 0.2, "({d}, {l}, {b})");
    assert!(b335.catalogued && b335.mass_solar > 5.0 && b335.radius_pc < 0.5);
    let at = medium.sample(b335.centre_pc, 0.0);
    assert_eq!(at.molecular_cloud, Some(b335.id));
    assert!(at.density[Phase::Molecular] > 1e3, "{}", at.density[Phase::Molecular]);
}

#[test]
fn warm_ionised_gas_keeps_ymw16s_profile_on_average_around_rings() {
    // The exact YMW16 profile is checked on the mean layer in medium.rs's unit tests; here the
    // structured medium must keep it on average. At 9 kpc: the thick disc's 0.01132 cm⁻³ plus the
    // arms' ring mean 0.0439 cm⁻³ (YMW16's full arm tracks), less what H II regions' halos took, falling as sech² of the thick disc.
    let medium = shared_medium(GOLDEN_SEED);
    // H II regions' bubbles and halos are taken out; what is left of the smooth arms is the share
    // `arm_scale` the halos did not take.
    let ring_mean_at = |radius: f64, dz: f64| -> f64 {
        (0..720)
            .map(|k| {
                let a = k as f64 * std::f64::consts::TAU / 720.0;
                let (x, y) = (radius * a.cos(), radius * a.sin());
                smooth_warm_ionised(&medium, [x, y, medium.midplane_pc(x, y) + dz])
            })
            .sum::<f64>()
            / 720.0
    };
    let halo_mass: f64 = medium.hii_regions().map(|r| r.halo_mass_solar).sum();
    let arm_scale = 1.0 - halo_mass / WARM_IONISED_ARM_HYDROGEN_SOLAR;
    let plane = ring_mean_at(9000.0, 0.0);
    let expected = 0.01132 + arm_scale * 0.0439;
    assert!((plane / expected - 1.0).abs() < 0.05, "ring-mean warm ionised density at 9 kpc: {plane} vs {expected}");
    let sech2 = |u: f64| 1.0 / (u.cosh() * u.cosh());
    let up = ring_mean_at(9000.0, 3000.0);
    assert!((up / (0.01132 * sech2(3000.0 / 1673.0)) - 1.0).abs() < 0.2, "ring-mean warm ionised density 3 kpc up at 9 kpc: {up}");
    // The thin ring peaks near 0.40 cm⁻³ at 4 kpc.
    let ring = ring_mean_at(4000.0, 0.0) - 0.01132;
    assert!((ring - 0.404).abs() < 0.08, "thin ring at 4 kpc: {ring}");
}

#[test]
fn hot_disc_gas_is_an_exponential_warped_disc_and_hot_halo_gas_an_unwarped_sphere() {
    let medium = shared_medium(GOLDEN_SEED);
    let at = |p: [f64; 3], phase: Phase| medium.sample(p, 0.0).density[phase];
    // Hot disc (Nakashima et al. 2018): e^{−R/7 kpc} e^{−|z|/2.7 kpc} about the warped mid-plane.
    let disc = |x: f64, y: f64, dz: f64| at([x, y, medium.midplane_pc(x, y) + dz], Phase::HotDisc);
    let vertical = disc(SUN[0], 0.0, 3000.0) / disc(SUN[0], 0.0, 6000.0);
    assert!((vertical.ln() - 3000.0 / 2700.0).abs() < 1e-3, "hot disc scale height: {vertical}");
    let radial = disc(5000.0, 0.0, 3000.0) / disc(12_000.0, 0.0, 3000.0);
    assert!((radial.ln() - 1.0).abs() < 0.01, "hot disc scale length: {radial}");
    let (x, y) = (0.0, 22_000.0);
    assert!((disc(x, y, 1500.0) / disc(x, y, -1500.0) - 1.0).abs() < 1e-12, "hot disc follows the gas warp");
    // Hot halo (Miller & Bregman 2015): spherical about the Galactic centre, not warped.
    let halo = |p: [f64; 3]| at(p, Phase::HotHalo);
    assert!((halo([x, y, 1500.0]) / halo([x, y, -1500.0]) - 1.0).abs() < 1e-12, "hot halo gas does not warp");
    let r = 30_000.0;
    let (a, b) = (halo([r, 0.0, 0.0]), halo([0.0, 0.0, r]));
    // The Fermi and eROSITA bubbles' Gaussian tails, on the axis, add under 10⁻⁶ of it there.
    assert!((a / b - 1.0).abs() < 1e-6, "hot halo gas is spherical: {a} vs {b}");
    // β = 0.5: density falls as r^{−1.5} far outside the core.
    let slope = (halo([0.0, 0.0, 20_000.0]) / halo([0.0, 0.0, 80_000.0])).ln() / 4f64.ln();
    assert!((slope - 1.5).abs() < 0.03, "hot halo density slope: {slope}");
}

#[test]
fn every_phase_carries_a_derived_temperature_and_ionisation_state() {
    let medium = shared_medium(GOLDEN_SEED);
    let z0 = medium.midplane_pc(SUN[0], 0.0);
    let plane = medium.sample(beside_sol(&medium), 0.0);
    // Ferrière 2001 (Rev. Mod. Phys. 73, 1031, Table I) temperatures; #37's examples.
    assert!((50.0..=100.0).contains(&plane.temperature[Phase::ColdAtomic]), "cold atomic {}", plane.temperature[Phase::ColdAtomic]);
    assert!((10.0..=20.0).contains(&plane.temperature[Phase::Molecular]));
    assert!((4000.0..=10_000.0).contains(&plane.temperature[Phase::WarmAtomic]));
    // Warm ionised temperature follows its density, which turbulent structure scatters: on average
    // around the solar circle ~7000 K at the plane and > 9000 K a kiloparsec up (Haffner et al. 1999).
    let wim_t = |s: &gx_galaxy::medium::Sample| s.temperature[Phase::WarmIonised];
    let (wim_plane, wim_kpc) = (ring_mean_at(&medium, SUN[0], 0.0, wim_t), ring_mean_at(&medium, SUN[0], 1000.0, wim_t));
    assert!((6000.0..=7500.0).contains(&wim_plane), "warm ionised at the plane: {wim_plane}");
    assert!(wim_kpc > 9000.0 && wim_kpc < 12_000.0, "warm ionised 1 kpc up: {wim_kpc}");
    assert!(plane.temperature[Phase::HotDisc] > 1e6 && plane.temperature[Phase::HotHalo] > 1e6);
    // Warm atomic gas warms with height as the extraplanar layer (all warm neutral gas) takes over.
    assert!(medium.sample([SUN[0], 0.0, z0 + 3000.0], 0.0).temperature[Phase::WarmAtomic] > plane.temperature[Phase::WarmAtomic]);
    // Ionisation state: the fraction of each phase's hydrogen that is ionised.
    let x = plane.ionised_fraction;
    assert!(x[Phase::Molecular] < x[Phase::ColdAtomic] && x[Phase::ColdAtomic] < x[Phase::WarmAtomic] && x[Phase::WarmAtomic] < 0.1);
    assert!(x[Phase::WarmIonised] > 0.9 && x[Phase::HotDisc] == 1.0 && x[Phase::HotHalo] == 1.0);
    // Filling factors (Gaensler et al. 2008; hot cavities at the Local Bubble's interior density).
    let f = plane.filling_factor;
    assert!((0.03..=0.05).contains(&f[Phase::WarmIonised]), "warm ionised filling factor at the plane: {}", f[Phase::WarmIonised]);
    let f_high = medium.sample([SUN[0], 0.0, z0 + 1250.0], 0.0).filling_factor[Phase::WarmIonised];
    assert!((0.2..=0.4).contains(&f_high), "warm ionised filling factor at 1.25 kpc: {f_high}");
    assert!((0.1..=0.4).contains(&f[Phase::HotDisc]), "local hot filling factor: {}", f[Phase::HotDisc]);
    // Deterministic: the same query twice gives the same state.
    assert_eq!(plane, medium.sample(beside_sol(&medium), 0.0));
}

#[test]
fn every_phase_carries_turbulent_structure_down_to_its_own_floor() {
    let medium = shared_medium(GOLDEN_SEED);
    let z = medium.midplane_pc(SUN[0], 0.0);
    // Lines start 2 kpc inward of the Sun, outside the catalogue's footprint, where cold complexes
    // above the completeness mass give way to catalogued clouds.
    let along = |phase: Phase, length: f64, step: f64| {
        let n = |p: [f64; 3]| medium.sample(p, 0.0).density[phase];
        peaks_along(n, [SUN[0] - 2000.0 - length, 300.0, z], [SUN[0] - 2000.0, 300.0, z], step)
    };
    // Cold atomic complexes split down to the 0.5 pc sonic scale; warm atomic and warm ionised
    // complexes to 6 and 3.2 pc, the smallest scales of their measured spectra; hot gas is smooth.
    let cold = along(Phase::ColdAtomic, 2000.0, 0.1);
    assert!(cold > 10, "{cold} cold atomic peaks over 2 kpc");
    let warm = along(Phase::WarmAtomic, 20_000.0, 5.0);
    assert!(warm > 5, "{warm} warm atomic peaks over 20 kpc");
    let ionised = along(Phase::WarmIonised, 20_000.0, 5.0);
    assert!(ionised > 5, "{ionised} warm ionised peaks over 20 kpc");
    for phase in [Phase::HotDisc, Phase::HotHalo] {
        let hot = along(phase, 20_000.0, 5.0);
        assert!(hot <= 1, "{hot} {phase:?} peaks over 20 kpc");
    }
    // Below the floor every phase is smooth, even at its densest point on the line.
    for (phase, floor) in [(Phase::ColdAtomic, 0.5), (Phase::WarmAtomic, 6.0), (Phase::WarmIonised, 3.2)] {
        let n = |p: [f64; 3]| medium.sample(p, 0.0).density[phase];
        let x = (0..20_000)
            .map(|k| SUN[0] - 4000.0 + 0.1 * k as f64)
            .max_by(|a, b| n([*a, 300.0, z]).total_cmp(&n([*b, 300.0, z])))
            .unwrap();
        let fine = peaks_along(n, [x - 0.5 * floor, 300.0, z], [x + 0.5 * floor, 300.0, z], floor / 200.0);
        assert!(fine <= 1, "{fine} {phase:?} peaks within its {floor} pc floor");
    }
}

#[test]
fn complexes_dust_carries_the_dust_lanes_like_the_smooth_layers() {
    // Around the ring at 10 kpc (away from Sol, where the lanes fade out) dust per hydrogen of each
    // atomic phase follows the lanes, 1.5 times as high on one as far from the arms, wherever the gas is: in
    // the smooth layer or in a complex (#46), which holds half the cold gas.
    let medium = shared_medium(GOLDEN_SEED);
    // The lanes lie 300 pc inside the gas arms.
    let lanes = gx_galaxy::morphology::GasArmRing::new(10_300.0);
    for phase in [Phase::ColdAtomic, Phase::WarmAtomic] {
        let ratios: Vec<(f64, f64)> = (0..360)
            .filter_map(|k| {
                let a = (k as f64).to_radians();
                let (x, y) = (10_000.0 * a.cos(), 10_000.0 * a.sin());
                let s = medium.sample([x, y, medium.midplane_pc(x, y)], 0.0);
                ((x - SUN[0]).hypot(y - SUN[1]) > 2500.0).then(|| (s.dust[phase] / s.density[phase], lanes.contrast(a, 0.5)))
            })
            .collect();
        let mut sorted: Vec<f64> = ratios.iter().map(|r| r.0).collect();
        sorted.sort_by(f64::total_cmp);
        let contrast = sorted[sorted.len() - 4] / sorted[3];
        assert!((contrast - 1.5).abs() < 0.03, "{phase:?}: lane contrast {contrast}");
        // No jump where the ring enters a complex, which carries the lanes' value at its centre, beyond
        // the lanes' own change over its radius.
        let level = ratios.iter().map(|r| r.0).sum::<f64>() / ratios.iter().map(|r| r.1).sum::<f64>();
        let off = ratios.iter().map(|r| (r.0 / (level * r.1) - 1.0).abs()).fold(0.0, f64::max);
        assert!(off < 0.1, "{phase:?}: dust per H strays from the lanes by {off}");
    }
}

/// The galaxy's own warm ionised gas at a point, less H II regions' bubbles and halos: the medium's
/// warm ionised gas less the Magellanic Stream's ionised gas (which the medium also counts as warm
/// ionised gas) and the H II regions' gas.
fn smooth_warm_ionised(medium: &Medium, p: [f64; 3]) -> f64 {
    medium.sample(p, 0.0).density[Phase::WarmIonised] - medium.local_group().sample(p).stream.ionised - medium.hii_density(p)
}

#[test]
fn warm_ionised_spiral_arm_gas_lies_on_the_gas_arms_and_carries_ymw16s_ring_mean() {
    // The exact arm profile is checked on the mean layer in medium.rs's unit tests; here the
    // structured medium (whose warm ionised complexes rearrange only the thick disc) must keep it
    // around the ring. H II regions' gas, and the halos their leaked light gathers from the arm gas,
    // are taken out; what is left of the smooth arms is the share the halos did not take.
    let medium = shared_medium(GOLDEN_SEED);
    let halo_mass: f64 = medium.hii_regions().map(|r| r.halo_mass_solar).sum();
    let arm_scale = 1.0 - halo_mass / WARM_IONISED_ARM_HYDROGEN_SOLAR;
    assert!(arm_scale > 0.5 && arm_scale < 1.0, "share of arm gas left smooth: {arm_scale}");
    // At 9 kpc YMW16's four arms (Table 2: n_a, w_a, pitch; A_a = 11.68 kpc about B₂ₛ = 4 kpc)
    // average Σ n_a 2w_a / (2πR sin p) sech²((R − 4 kpc)/A_a) = 0.0439 cm⁻³ around the ring
    // (Carina–Sagittarius ×3.4 there), on top of the thick disc's 0.01132 cm⁻³.
    let arm_mean = ymw16_arm_ring_mean(9000.0);
    assert!((arm_mean - 0.0439).abs() < 0.0001, "YMW16's ring mean at 9 kpc: {arm_mean}");
    let ring: Vec<(f64, f64)> = (0..720)
        .map(|k| {
            let azimuth = k as f64 * std::f64::consts::TAU / 720.0;
            let (x, y) = (9000.0 * azimuth.cos(), 9000.0 * azimuth.sin());
            (azimuth, smooth_warm_ionised(&medium, [x, y, medium.midplane_pc(x, y)]))
        })
        .collect();
    let mean = ring.iter().map(|r| r.1).sum::<f64>() / ring.len() as f64;
    let kept = arm_scale * arm_mean;
    assert!(((mean - 0.01132) / kept - 1.0).abs() < 0.05, "ring-mean arm gas at 9 kpc: {} vs {kept}", mean - 0.01132);
    // The arm crests stand well above the inter-arm troughs, which hold little beyond the thick disc,
    // and the densest gas lies on the arms' ridges.
    let (low, high) = ring.iter().fold((f64::MAX, f64::MIN), |(a, b), r| (a.min(r.1), b.max(r.1)));
    assert!(low < 0.01132 + 0.2 * kept, "inter-arm trough: {low}");
    assert!(high > 0.01132 + 1.5 * kept, "arm crest: {high}");
    let arms = gx_galaxy::morphology::GasArmRing::new(9000.0);
    let on_crest: Vec<f64> = ring.iter().filter(|r| arms.ridge(r.0) > 0.9).map(|r| r.1).collect();
    let crest_mean = on_crest.iter().sum::<f64>() / on_crest.len() as f64;
    assert!(crest_mean > 0.01132 + 1.5 * kept, "arm gas on the ridges: {crest_mean}");
}

/// YMW16's ring mean (cm⁻³) of its four major arms at radius R on the mid-plane, before g_d, straight
/// from `spiral.cpp` and `ymw16par.txt`: each log-spiral arm r = r_min e^{φ tan p} crosses the ring
/// once, at φ = ln(R/r_min)/tan p and azimuth θ = θ_min + φ, contributing n_a 2w_a / (2πR sin p);
/// Norma–Outer and Perseus run over φ ∈ [0, 4π − θ_min), Carina–Sagittarius and Crux–Scutum over
/// [0, 4π). Carina–Sagittarius carries (1 − n_sg e^{−((θ−θ_sg)/w_sg)²}) times 1 + n_cn e^{−((θ−θ_cn)/w_cn)²},
/// or 1 + n_cn where R > 6 kpc and θ > θ_cn (degrees, θ in [0°, 360°)).
fn ymw16_arm_ring_mean(radius: f64) -> f64 {
    use std::f64::consts::{PI, TAU};
    // (r_min pc, θ_min rad, tan p, n_a, w_a pc, φ_max)
    let arms = [
        (3350.0, 0.77, 0.202, 0.135, 300.0, 4.0 * PI - 0.77),
        (3707.0, 2.093, 0.173, 0.129, 500.0, 4.0 * PI - 2.093),
        (3560.0, 3.81, 0.183, 0.103, 300.0, 4.0 * PI),
        (3670.0, 5.76, 0.186, 0.116, 500.0, 4.0 * PI),
    ];
    let mut sum = 0.0;
    for (i, &(r_min, theta_min, tan_p, n, w, phi_max)) in arms.iter().enumerate() {
        let phi = (radius / r_min).ln() / tan_p;
        if !(0.0..phi_max).contains(&phi) {
            continue;
        }
        let sin_p = tan_p / (1.0 + tan_p * tan_p).sqrt();
        let mut f = 1.0;
        if i == 2 {
            let theta = ((theta_min + phi) % TAU).to_degrees();
            let gap = 1.0 - 0.626 * (-((theta - 75.8) / 20.0).powi(2)).exp();
            let spur = if radius > 6000.0 && theta > 109.0 { 3.4 } else { 1.0 + 2.4 * (-((theta - 109.0) / 8.2).powi(2)).exp() };
            f = gap * spur;
        }
        sum += n * 2.0 * w / (TAU * radius * sin_p) * f;
    }
    sum / ((radius - 4000.0) / 11_680.0).cosh().powi(2)
}

#[test]
fn warm_ionised_arm_gas_follows_ymw16s_full_arm_tracks_and_carina_enhancement() {
    let medium = shared_medium(GOLDEN_SEED);
    // The medium lays YMW16's ring mean on its own gas arms, so the ring mean of the arm gas is
    // YMW16's times the arms' radial window, times the share
    // `arm_scale` ionising leakage leaves smooth; H II regions' bubbles and halos are taken out.
    let halo_mass: f64 = medium.hii_regions().map(|r| r.halo_mass_solar).sum();
    let arm_scale = 1.0 - halo_mass / WARM_IONISED_ARM_HYDROGEN_SOLAR;
    let ring_arm_gas = |radius: f64| -> (f64, f64) {
        let mut gas = 0.0;
        let n = 1440;
        for k in 0..n {
            let azimuth = k as f64 * std::f64::consts::TAU / n as f64;
            let (x, y) = (radius * azimuth.cos(), radius * azimuth.sin());
            let ring = 0.404 / ((radius.hypot(200.0) - 4000.0) / 1200.0).cosh().powi(2);
            let p = [x, y, medium.midplane_pc(x, y)];
            gas += smooth_warm_ionised(&medium, p) - 0.01132 - ring;
        }
        (gas / n as f64, gx_galaxy::morphology::gas_arm_window(radius))
    };
    // 9 kpc: Carina–Sagittarius is beyond θ_cn there, ×3.4. 13 kpc: beyond where one turn of
    // Norma–Outer (11.9 kpc) and Perseus (11.0 kpc) would end; YMW16 runs them on to 36 and 23 kpc.
    for radius in [9000.0, 13_000.0] {
        let (gas, window) = ring_arm_gas(radius);
        let expected = arm_scale * ymw16_arm_ring_mean(radius) * window;
        assert!((gas / expected - 1.0).abs() < 0.05, "ring-mean arm gas at {radius} pc: {gas} against YMW16's {expected}");
    }
}

/// Local maxima of `f` sampled every `step` pc along `from → to` (pc), counting only peaks that
/// stand at least 5% above the troughs on both sides.
fn peaks_along(f: impl Fn([f64; 3]) -> f64, from: [f64; 3], to: [f64; 3], step: f64) -> usize {
    let d = [to[0] - from[0], to[1] - from[1], to[2] - from[2]];
    let length = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    let n = (length / step) as usize;
    let values: Vec<f64> = (0..=n)
        .map(|k| {
            let t = k as f64 / n as f64;
            f([from[0] + t * d[0], from[1] + t * d[1], from[2] + t * d[2]])
        })
        .collect();
    let mut peaks = 0;
    let mut trough = values[0];
    for w in values.windows(3) {
        trough = trough.min(w[1]);
        if w[1] > w[0] && w[1] >= w[2] && w[1] > 1.05 * trough.max(1e-300) {
            peaks += 1;
            trough = w[1];
        }
    }
    peaks
}

#[test]
fn molecular_clouds_are_structured_down_to_the_floor_and_smooth_below_it() {
    let medium = shared_medium(GOLDEN_SEED);
    let cloud = probe_cloud(&medium);
    let (c, r) = (cloud.centre_pc, cloud.radius_pc);
    let n = |p: [f64; 3]| medium.sample(p, 0.0).density[Phase::Molecular];
    // A single (1 − r²/R²)² sphere has one peak on a chord, nine on nine chords; a D = 2.3 fractal is
    // sparse on any one line but shows several times that.
    let mut across = 0;
    for i in -1..=1 {
        for j in -1..=1 {
            let (dy, dz) = (0.3 * r * i as f64, 0.3 * r * j as f64);
            across += peaks_along(n, [c[0] - r, c[1] + dy, c[2] + dz], [c[0] + r, c[1] + dy, c[2] + dz], 0.025);
        }
    }
    assert!(across > 27, "{across} density peaks on nine chords across a {r:.0} pc molecular cloud");
    // Below the 0.02 pc floor the gas is smooth, even through a prestellar core.
    let (_, filament) = star_forming_probe(medium);
    for p in [c, filament.crest_pc(0.0), filament.cores[0].centre_pc] {
        let fine = peaks_along(n, [p[0] - 0.01, p[1], p[2]], [p[0] + 0.01, p[1], p[2]], 0.0005);
        assert!(fine <= 1, "{fine} peaks within 0.02 pc");
    }
}

#[test]
fn point_queries_report_the_filament_and_prestellar_core_they_lie_in() {
    let medium = shared_medium(GOLDEN_SEED);
    let (cloud, filament) = star_forming_probe(medium);
    let on_crest = medium.sample(filament.crest_pc(0.3), 0.0);
    assert_eq!(on_crest.molecular_cloud, Some(cloud.id));
    assert_eq!(on_crest.filament, Some(filament.id));
    for core in &filament.cores {
        let id = medium.sample(core.centre_pc, 0.0).prestellar_core.expect("a core's centre lies in a core");
        // Its own, unless a denser one overlaps it.
        let found = medium.prestellar_core(id).unwrap();
        let apart = (0..3).map(|i| (found.centre_pc[i] - core.centre_pc[i]).powi(2)).sum::<f64>().sqrt();
        assert!(id == core.id || apart < found.radius_pc, "{id} at the centre of {}", core.id);
        assert_eq!(medium.prestellar_core(core.id), Some(*core));
        assert_eq!(core.id.filament(), filament.id);
    }
    // Every filament is found again by its id, and by where it is.
    let all = medium.filaments(cloud.id);
    for f in all.iter().step_by(7) {
        assert_eq!(medium.filament(f.id).as_ref(), Some(f));
        assert_eq!(f.id.molecular_cloud(), cloud.id);
    }
    let near = medium.filaments_within(filament.crest_pc(0.0), 1.0);
    assert!(near.contains(&filament));
    assert!(near.len() < all.len());
    assert!(medium.filaments_within(cloud.centre_pc, cloud.radius_pc).len() >= all.len());
    // Outside the cloud there is neither.
    let c = cloud.centre_pc;
    let outside = medium.sample([c[0], c[1], c[2] + 40.0 * cloud.radius_pc], 0.0);
    assert_eq!((outside.filament, outside.prestellar_core), (None, None));
}

#[test]
fn nearby_clouds_form_stars_at_their_published_rates() {
    let (a, b) = (shared_medium(GOLDEN_SEED), shared_medium(OTHER_SEED));
    // Catalogued clouds centred in a box of Galactic longitude, latitude and distance.
    let rate = |medium: &Medium, l: (f64, f64), b: (f64, f64), d: (f64, f64)| -> f64 {
        medium
            .molecular_clouds()
            .filter(|c| c.catalogued && c.zone.is_none())
            .filter(|c| {
                let h = [SUN[0] - c.centre_pc[0], c.centre_pc[1] - SUN[1], c.centre_pc[2] - SUN[2]];
                let r = (h[0] * h[0] + h[1] * h[1] + h[2] * h[2]).sqrt();
                let (lon, lat) = (h[1].atan2(h[0]).to_degrees().rem_euclid(360.0), (h[2] / r).asin().to_degrees());
                (l.0..l.1).contains(&lon) && (b.0..b.1).contains(&lat) && (d.0..d.1).contains(&r)
            })
            .map(|c| c.star_formation_rate * 1.0e6)
            .sum()
    };
    for medium in [a, b] {
        // Lada, Lombardi & Alves 2010, Table 2 (10⁻⁶ M☉/yr): Orion A forms stars ten times as fast as
        // California, a cloud as massive.
        let orion_a = rate(medium, (205.0, 217.0), (-22.0, -16.5), (340.0, 480.0));
        let california = rate(medium, (154.0, 170.0), (-15.0, -4.0), (380.0, 560.0));
        assert!((orion_a - 715.0).abs() < 1e-6 && (california - 70.0).abs() < 1e-6, "{orion_a}, {california}");
    }
    // The other clouds' rates are the galaxy's own.
    let unmeasured = |medium: &Medium| medium.molecular_clouds().filter(|c| c.catalogued && c.zone.is_none()).map(|c| c.star_formation_rate).sum::<f64>();
    assert_ne!(unmeasured(a), unmeasured(b));
}

#[test]
fn giant_clouds_are_as_compact_as_the_milky_way_s_and_keep_to_the_mid_plane() {
    let medium = shared_medium(GOLDEN_SEED);
    let seeded: Vec<MolecularCloud> = medium.molecular_clouds().filter(|c| !c.catalogued && c.zone.is_none()).collect();
    let median_radius = |low: f64, high: f64| {
        let mut radii: Vec<f64> = seeded.iter().filter(|c| (low..high).contains(&c.mass_solar)).map(|c| c.radius_pc).collect();
        radii.sort_by(f64::total_cmp);
        radii[radii.len() / 2]
    };
    // Medians of Miville-Deschênes, Murray & Lee 2017's Table 1: 96 pc for 73 clouds of 2–5×10⁶ M☉ and
    // 33 pc for 776 of 1–2×10⁵ M☉.
    let (giant, ordinary) = (median_radius(2.0e6, 5.0e6), median_radius(1.0e5, 2.0e5));
    assert!((giant / 96.0 - 1.0).abs() < 0.2 && (ordinary / 33.0 - 1.0).abs() < 0.2, "{giant} pc, {ordinary} pc");
    // Their centres' dispersion about the mid-plane at 7–8 kpc: 38–41 pc above 10⁵ M☉, 50–52 pc below.
    let height = |low: f64, high: f64| {
        let z: Vec<f64> = seeded
            .iter()
            .filter(|c| (low..high).contains(&c.mass_solar) && (6000.0..9000.0).contains(&c.centre_pc[0].hypot(c.centre_pc[1])))
            .map(|c| c.centre_pc[2] - medium.midplane_pc(c.centre_pc[0], c.centre_pc[1]))
            .collect();
        (z.iter().map(|z| z * z).sum::<f64>() / z.len() as f64).sqrt()
    };
    let (giant, ordinary) = (height(1.0e6, 1.0e8), height(1.0e4, 1.0e5));
    assert!(giant < 0.95 * ordinary && (45.0..56.0).contains(&ordinary), "{giant} pc, {ordinary} pc");
}

#[test]
fn a_cloud_s_filaments_follow_its_star_formation() {
    let medium = shared_medium(GOLDEN_SEED);
    // Seeded clouds of 10⁴–10⁵ M☉, the least and the most active.
    let mut clouds: Vec<MolecularCloud> = medium.molecular_clouds().filter(|c| c.zone.is_none() && !c.catalogued && (1.0e4..1.0e5).contains(&c.mass_solar)).collect();
    clouds.sort_by(|a, b| (a.star_formation_rate / a.mass_solar).total_cmp(&(b.star_formation_rate / b.mass_solar)));
    let survey = |clouds: &[MolecularCloud]| {
        let (mut mass, mut supercritical, mut cores) = (0.0, 0.0, 0);
        for cloud in clouds {
            mass += cloud.mass_solar * GAS_PER_HYDROGEN;
            for f in medium.filaments(cloud.id) {
                supercritical += if f.supercritical { f.mass_solar() } else { 0.0 };
                cores += f.cores.len();
                assert!(f.supercritical || f.line_mass_solar_per_pc < 16.0);
                assert!(f.cores.is_empty() || f.line_mass_solar_per_pc > 8.0, "cores on a filament of {} M☉/pc", f.line_mass_solar_per_pc);
            }
        }
        (supercritical / mass, cores)
    };
    let (quiet, quiet_cores) = survey(&clouds[..20]);
    let (active, active_cores) = survey(&clouds[clouds.len() - 20..]);
    assert!(quiet < 0.005 && 20 * quiet_cores < active_cores, "quiescent clouds: {quiet} supercritical, {quiet_cores} cores");
    assert!((0.08..0.18).contains(&active) && active_cores > 1000, "active clouds: {active} supercritical, {active_cores} cores");
}

/// Hydrogen mass (M☉) of YMW16's spiral-arm warm ionised gas as the medium lays it down.
const WARM_IONISED_ARM_HYDROGEN_SOLAR: f64 = 4.0875e8;

#[test]
fn h_ii_regions_are_the_young_groups_nebulae_and_point_queries_report_them() {
    use gx_galaxy::clusters::groups_in_tile;
    use gx_galaxy::nebulae::{emission_nebula, massive_members};
    use gx_galaxy::stellar::StellarGrid;
    let medium = shared_medium(GOLDEN_SEED);
    let regions: Vec<HiiRegion> = medium.hii_regions().collect();
    assert!(regions.len() > 2000, "H II regions: {}", regions.len());
    assert!(regions.windows(2).all(|w| w[0].id < w[1].id), "canonical order");
    // Each is the galaxy map's nebula of the same young group, centred on its stars.
    let grid = StellarGrid::get();
    for r in regions.iter().step_by(regions.len() / 25) {
        let [tx, ty, index] = r.id.group_id();
        let group = groups_in_tile(GOLDEN_SEED, [tx, ty]).into_iter().find(|g| g.id[2] == index).expect("the region's young group");
        let nebula = emission_nebula(&group, &massive_members(&group, grid)).expect("a nebula");
        assert_eq!(nebula["id"].as_str().unwrap(), r.id.to_string());
        for k in 0..3 {
            assert!((nebula["pc"][k].as_f64().unwrap() - r.centre_pc[k]).abs() < 1e-5, "{} centre", r.id);
        }
        assert!((nebula["ionizing_photons_per_s"].as_f64().unwrap() / r.ionising_photons_per_s - 1.0).abs() < 1e-12);
        assert_eq!(medium.hii_region(r.id), Some(*r));
    }
    // The point query names the region whose bubble holds the point, cavity and shell alike.
    let h = rimmed_probe(&medium);
    let (c, r) = (h.centre_pc, h.radius_pc);
    assert_eq!(medium.sample(c, 0.0).hii_region, Some(h.id));
    let shell = medium.sample([c[0], c[1] + 0.5 * (r + h.shell_inner_radius_pc), c[2]], 0.0);
    assert_eq!(shell.hii_region, Some(h.id));
    assert_eq!(medium.sample(c, 2.0 * r).hii_region, Some(h.id), "identity is the centre's at any scale");
    let outside = medium.sample([c[0], c[1], c[2] + 1.01 * r], 0.0);
    assert_ne!(outside.hii_region, Some(h.id));
    assert_eq!(medium.sample(SUN, 0.0).hii_region, None);
    let id: HiiRegionId = h.id;
    assert!(id.to_string().starts_with("hii:"));
}

#[test]
fn bubbles_expand_stall_and_leak_and_only_radiation_bounded_ones_keep_an_ionised_rim() {
    let medium = shared_medium(GOLDEN_SEED);
    let regions: Vec<HiiRegion> = medium.hii_regions().collect();
    for r in &regions {
        assert!(r.shell_inner_radius_pc >= 0.0 && r.shell_inner_radius_pc < r.radius_pc, "{}: shell", r.id);
        assert!(r.radius_pc <= r.stall_radius_pc * (1.0 + 1e-12), "{}: past its stall radius", r.id);
        assert!((0.0..1.0).contains(&r.leak_fraction), "{}: leak {}", r.id, r.leak_fraction);
        assert_eq!(r.ionised_rim, r.leak_fraction == 0.0, "{}: rim", r.id);
        assert!(r.shell_density > 0.0 && r.shell_density < r.parent_density * 10.0, "{}: shell density", r.id);
        assert!(r.halo_mass_solar == 0.0 || r.leak_fraction > 0.0, "{}: a halo needs leaked light", r.id);
    }
    // The shell's gas: a radiation-bounded shell absorbs every ionising photon.
    let h = rimmed_probe(&medium);
    let c = h.centre_pc;
    let shell_peak = (0..=400)
        .map(|k| {
            let d = h.shell_inner_radius_pc + (h.radius_pc - h.shell_inner_radius_pc) * k as f64 / 400.0;
            medium.sample([c[0] + d, c[1], c[2]], 0.0).density[Phase::WarmIonised]
        })
        .fold(0.0, f64::max);
    assert!(shell_peak > h.shell_density && shell_peak < h.shell_density + 1.0, "shell peak {shell_peak} vs {}", h.shell_density);
    // Leaky (density-bounded) regions are the brighter ones (Pellegrini et al. 2012).
    let mean_q = |rim: bool| {
        let sel: Vec<f64> = regions.iter().filter(|r| r.ionised_rim == rim).map(|r| r.ionising_photons_per_s.ln()).collect();
        sel.iter().sum::<f64>() / sel.len() as f64
    };
    assert!(mean_q(false) > mean_q(true));
}

#[test]
fn leaked_light_reshapes_the_arm_gas_around_leaky_regions() {
    let medium = shared_medium(GOLDEN_SEED);
    let k = leaky_probe(&medium);
    let (c, rh) = (k.centre_pc, k.halo_radius_pc);
    // Inside the halo but outside the bubble the warm ionised gas is denser than just beyond it.
    let inside = medium.sample([c[0] + 2.0 * k.radius_pc, c[1], c[2]], 0.0).density[Phase::WarmIonised];
    let beyond = medium.sample([c[0] + 1.2 * rh, c[1], c[2]], 0.0).density[Phase::WarmIonised];
    assert!(inside > 1.5 * beyond, "halo {inside} vs beyond {beyond}");
}

#[test]
fn the_central_molecular_zone_holds_its_named_clouds_and_dense_turbulent_warm_gas() {
    let (a, b) = (shared_medium(GOLDEN_SEED), shared_medium(OTHER_SEED));
    let named: Vec<MolecularCloud> = a.molecular_clouds().filter(|c| c.zone == Some(InnerZone::CentralMolecularZone) && c.name.is_some()).collect();
    let mut names: Vec<_> = named.iter().map(|c| c.name.unwrap()).collect();
    names.sort_unstable();
    assert_eq!(names, ["20 km/s cloud", "50 km/s cloud", "Sgr B2", "Sgr C", "the Brick"]);
    // Catalogued from published numbers: the same in every galaxy, resolvable by id, in the zone. Only
    // how briskly each forms stars, which the catalogue does not give, is the galaxy's own.
    let published = |clouds: &[MolecularCloud]| -> Vec<_> { clouds.iter().map(|c| (c.id, c.name, c.centre_pc, c.radius_pc, c.mass_solar, c.velocity_dispersion_km_s)).collect() };
    let named_b: Vec<MolecularCloud> = b.molecular_clouds().filter(|c| c.zone == Some(InnerZone::CentralMolecularZone) && c.name.is_some()).collect();
    assert_eq!(published(&named), published(&named_b), "named clouds are catalogued, not seeded");
    let disc_sigma = a
        .molecular_clouds()
        .find(|c| c.zone.is_none() && !c.catalogued && (5.0..10.0).contains(&c.radius_pc))
        .map(|c| (c.radius_pc, c.velocity_dispersion_km_s))
        .unwrap();
    for cloud in &named {
        assert!(cloud.catalogued && cloud.zone == Some(InnerZone::CentralMolecularZone), "{:?}", cloud.name);
        assert_eq!(a.molecular_cloud(cloud.id).as_ref(), Some(cloud));
        let (d, l, _) = heliocentric_dlb(cloud.centre_pc);
        assert!((7900.0..8200.0).contains(&d) && (l < 1.0 || l > 359.0), "{:?} at {d} pc, l = {l}", cloud.name);
        let inside = a.sample(cloud.centre_pc, 0.0);
        assert_eq!(inside.molecular_cloud, Some(cloud.id));
        assert!(inside.temperature[Phase::Molecular] > 50.0, "central molecular zone gas is warm");
        // Mean density ≥ 10× a disc cloud's ~10² H2 cm⁻³; linewidth several times a disc cloud's at its size.
        assert!(inside.density[Phase::Molecular] > 2.0e3, "{:?}: {} H cm⁻³", cloud.name, inside.density[Phase::Molecular]);
        let disc_at_size = disc_sigma.1 * (cloud.radius_pc / disc_sigma.0).powf(0.5);
        assert!(cloud.velocity_dispersion_km_s > 2.5 * disc_at_size, "{:?}", cloud.name);
    }
    // Seeded clouds fill every inner zone, and differ by seed.
    for zone in [
        InnerZone::CentralMolecularZone,
        InnerZone::X1Disc,
        InnerZone::NearBarLane,
        InnerZone::FarBarLane,
        InnerZone::NearArm,
        InnerZone::FarArm,
    ] {
        let first = |m: &Medium| m.molecular_clouds().find(|c| c.zone == Some(zone) && !c.catalogued);
        let (fa, fb) = (first(&a).expect("every inner zone seeds clouds"), first(&b).unwrap());
        assert_ne!(fa, fb, "{zone:?} clouds depend on the seed");
        // A cloud's centre reports the densest cloud there: always one that covers it, and the cloud
        // itself where no other does.
        let zone_clouds: Vec<MolecularCloud> = a.molecular_clouds().filter(|c| c.zone == Some(zone) && !c.catalogued).collect();
        let mut alone = 0;
        for cloud in zone_clouds.iter().take(200) {
            let covering: Vec<_> = a
                .molecular_clouds()
                .filter(|o| (0..3).map(|i| (o.centre_pc[i] - cloud.centre_pc[i]).powi(2)).sum::<f64>() < o.radius_pc * o.radius_pc)
                .map(|o| o.id)
                .collect();
            let found = a.sample(cloud.centre_pc, 0.0).molecular_cloud.expect("molecular gas at a cloud's centre");
            assert!(covering.contains(&found), "{zone:?}: {found:?} at the centre of {cloud:?}");
            if covering.len() == 1 {
                assert_eq!(found, cloud.id);
                alone += 1;
            }
        }
        assert!(alone > 0, "{zone:?}: every one of {} clouds is covered by another", zone_clouds.len());
    }
}

fn heliocentric_distance(p: [f64; 3]) -> f64 {
    let (d, _, _) = heliocentric_dlb(p);
    d
}

#[test]
fn remnants_are_canonical_seed_dependent_and_found_by_id() {
    let (a, a_again, b) = (Medium::new(GOLDEN_SEED), Medium::new(GOLDEN_SEED), shared_medium(OTHER_SEED));
    let ra: Vec<Remnant> = a.remnants().collect();
    assert_eq!(ra, a_again.remnants().collect::<Vec<_>>());
    assert_ne!(ra[..100], b.remnants().take(100).collect::<Vec<_>>()[..], "remnants depend on the galaxy seed");
    let mut ids: Vec<_> = ra.iter().map(|r| r.id).collect();
    ids.sort();
    ids.dedup();
    assert_eq!(ids.len(), ra.len(), "remnant ids are unique");
    for r in ra.iter().step_by(997) {
        assert_eq!(a.remnant(r.id), Some(*r));
    }
    // Point queries at remnants do not depend on call order.
    let probes: Vec<[f64; 3]> = ra.iter().step_by(1499).map(|r| r.centre_pc).collect();
    let forward: Vec<_> = probes.iter().map(|&p| a.sample(p, 0.0)).collect();
    let mut reversed: Vec<_> = probes.iter().rev().map(|&p| a_again.sample(p, 0.0)).collect();
    reversed.reverse();
    assert_eq!(forward, reversed);
}

#[test]
fn a_point_inside_a_remnant_reports_it_with_its_hot_interior() {
    let medium = shared_medium(GOLDEN_SEED);
    // The smallest remnant contains no smaller one at its centre.
    let smallest = medium.remnants().min_by(|x, y| x.radius_pc.total_cmp(&y.radius_pc)).unwrap();
    let s = medium.sample(smallest.centre_pc, 0.0);
    assert_eq!(s.remnant, Some(smallest.id));
    assert_eq!(s.temperature[Phase::HotDisc], smallest.interior_temperature_k);
    assert_eq!(s.filling_factor[Phase::HotDisc], 1.0);
    assert_eq!(medium.sample([SUN[0], 0.0, 4000.0], 0.0).remnant, None, "no remnant 4 kpc above the disc");
}

#[test]
fn supernovae_are_counted_by_type_about_a_quarter_thermonuclear() {
    let medium = shared_medium(GOLDEN_SEED);
    let (recent, longer) = (medium.supernova_counts(1e4), medium.supernova_counts(1e5));
    assert!(recent.collapse <= longer.collapse && recent.thermonuclear <= longer.thermonuclear);
    let share = longer.thermonuclear as f64 / (longer.collapse + longer.thermonuclear) as f64;
    assert!((0.15..0.35).contains(&share), "Type Ia share {share}");
    // 10⁵ yr at ~2 per century.
    assert!((1000..4000).contains(&(longer.collapse + longer.thermonuclear)), "{longer:?}");
}

#[test]
fn collapse_remnants_surround_their_compact_objects_and_young_pulsars_blow_wind_nebulae() {
    let medium = shared_medium(GOLDEN_SEED);
    let (mut nebulae, mut linked_group, mut departed_group) = (0, 0, 0);
    for r in medium.remnants().filter(|r| r.kind == RemnantKind::SupernovaRemnant && !r.catalogued) {
        match r.supernova_type {
            Some(SupernovaType::Thermonuclear) => assert!(r.compact_object.is_none(), "{r:?}"),
            Some(SupernovaType::CoreCollapse) => {
                let c = r.compact_object.expect("a collapse leaves a neutron star or black hole");
                assert!(matches!(c.kind, Kind::NeutronStar | Kind::BlackHole), "{c:?}");
                if r.id.as_u64() >> 56 == 1 {
                    // Single massive stars and bound SN pairs keep their star link; disrupted
                    // binary remnants (Phase 5b.5) leave their system so `c.star` is None.
                    if c.star.is_some() {
                        linked_group += 1;
                    } else {
                        departed_group += 1;
                    }
                }
            }
            None => panic!("derived remnants have a type: {r:?}"),
        }
        if let Some(pwn) = r.pulsar_wind_nebula_radius_pc {
            nebulae += 1;
            assert!(r.age_yr < 20_000.0, "{r:?}");
            assert_eq!(r.compact_object.map(|c| c.kind), Some(Kind::NeutronStar));
            assert!(pwn > 0.0 && pwn < r.radius_pc, "{r:?}");
        }
    }
    assert!(linked_group > 0 && departed_group > 0, "linked {linked_group}, departed {departed_group}");
    assert!(nebulae > 0);
}

#[test]
fn catalogued_remnants_replace_derived_ones_where_the_catalogue_is_complete() {
    let medium = shared_medium(GOLDEN_SEED);
    let complete = |r: &Remnant| {
        let d = heliocentric_distance(r.centre_pc);
        let arcmin = 2.0 * r.radius_pc / d * (180.0 * 60.0 / std::f64::consts::PI);
        r.radio_surface_brightness >= 1e-20 && (d <= 1000.0 || arcmin >= 4.0)
    };
    let remnants: Vec<Remnant> = medium.remnants().collect();
    assert!(remnants.iter().filter(|r| !r.catalogued && r.kind == RemnantKind::SupernovaRemnant).all(|r| !complete(r)));
    let replaced: Vec<Remnant> = medium.replaced_remnants().collect();
    assert!(!replaced.is_empty() && replaced.iter().all(complete));
    assert!(replaced.iter().all(|r| !remnants.contains(r)));
    // The Crab, with its age from SN 1054 (2024 epoch) and its distance of 2 kpc.
    let crab = remnants.iter().find(|r| r.name == Some("G184.6-5.8")).expect("the Crab is catalogued");
    assert!(crab.catalogued);
    assert_eq!(crab.supernova_type, Some(SupernovaType::CoreCollapse));
    assert_eq!(crab.age_yr, 970.0);
    assert!((heliocentric_distance(crab.centre_pc) - 2000.0).abs() < 1.0);
}

#[test]
fn superbubbles_hold_several_supernovae_and_stall_in_place() {
    let medium = shared_medium(GOLDEN_SEED);
    let bubbles: Vec<Remnant> = medium.remnants().filter(|r| r.kind == RemnantKind::Superbubble).collect();
    assert!(!bubbles.is_empty());
    for b in &bubbles {
        assert!(b.supernovae >= 2, "{b:?}");
        assert!((1e5..1e8).contains(&b.interior_temperature_k), "{b:?}");
        match b.stage {
            RemnantStage::Stalled => assert_eq!(b.shock_velocity_km_s, 0.0),
            RemnantStage::Expanding => assert!(b.shock_velocity_km_s > 0.0),
            other => panic!("superbubble in stage {other:?}"),
        }
    }
}

#[test]
fn the_shared_medium_is_one_per_seed_and_answers_as_a_fresh_one() {
    let shared = Medium::shared(GOLDEN_SEED);
    let again = std::thread::spawn(|| Medium::shared(GOLDEN_SEED)).join().unwrap();
    assert!(std::sync::Arc::ptr_eq(&shared, &again), "one medium per seed");
    assert!(!std::sync::Arc::ptr_eq(&shared, &Medium::shared(OTHER_SEED)));
    let fresh = Medium::new(GOLDEN_SEED);
    for p in POINTS {
        assert_eq!(shared.sample(p, 50.0), fresh.sample(p, 50.0), "sample at {p:?}");
    }
    for (from, to) in LINES {
        assert_eq!(shared.column(from, to), fresh.column(from, to), "column {from:?}→{to:?}");
    }
}

/// A pillar and a cometary globule of ordinary size with a prestellar core at the head, and the first
/// globulette and seeded Bok globule.
fn small_cloud_probes(medium: &Medium) -> (Pillar, Globule, Globule, Globule) {
    let pillar = medium.pillars().find(|p| p.core.is_some() && p.width_pc > 0.1 && p.length_pc > 0.6).expect("a pillar");
    let of = |kind: GlobuleKind| medium.globules().find(|g| g.id.kind() == kind && (g.core.is_some() || kind != GlobuleKind::Cometary)).expect("a globule");
    (pillar, of(GlobuleKind::Cometary), of(GlobuleKind::Globulette), of(GlobuleKind::Bok))
}

fn between(a: [f64; 3], b: [f64; 3], t: f64) -> [f64; 3] {
    std::array::from_fn(|i| a[i] + t * (b[i] - a[i]))
}

fn apart(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt()
}

#[test]
fn pillars_stand_in_the_shadow_of_their_tips_and_reach_the_wall() {
    let medium = shared_medium(GOLDEN_SEED);
    let pillars: Vec<Pillar> = medium.pillars().collect();
    assert!(pillars.windows(2).all(|w| w[0].id < w[1].id), "canonical order");
    for p in pillars.iter().step_by(61) {
        let region = medium.hii_region(p.id.hii_region()).expect("its H II region");
        let (tip, foot) = (apart(p.tip_pc, region.centre_pc), apart(p.foot_pc, region.centre_pc));
        assert!((foot / region.radius_pc - 1.0).abs() < 1e-9 && (foot - tip - p.length_pc).abs() < 1e-9, "{} ends at the wall", p.id);
        // Tip, foot and stars in line.
        assert!((apart(p.tip_pc, p.foot_pc) - p.length_pc).abs() < 1e-9, "{} points at its stars", p.id);
        // The front has passed the tip since the stars lit up, and is at the wall now.
        assert!(p.exposed_myr > 0.0 && p.exposed_myr <= region.age_myr);
        assert!((region.front_radius_pc(region.age_myr - p.exposed_myr) - tip).abs() < 1e-3 * region.radius_pc, "{} was reached on time", p.id);
        assert!(p.length_pc > p.width_pc && p.width_pc >= 0.02, "{} is no dimple", p.id);
        // A tip's core is an ordinary prestellar core of the filament the pillar was cut from.
        if let Some(core) = p.core {
            assert_eq!(core.filament(), p.filament);
            assert_eq!(medium.prestellar_core(core).expect("its core").centre_pc, p.tip_pc);
        }
    }
    let (p, ..) = small_cloud_probes(medium);
    assert_eq!(medium.pillar(p.id), Some(p));
    // On its axis it is molecular, as dense as it says, and it is reported.
    let inside = medium.sample(between(p.tip_pc, p.foot_pc, 0.5), 0.0);
    assert_eq!(inside.pillar, Some(p.id));
    assert!(inside.density[Phase::Molecular] > 0.9 * p.density, "{} of {}", inside.density[Phase::Molecular], p.density);
}

#[test]
fn ionised_rims_face_the_stars_on_pillars_and_globules() {
    let medium = shared_medium(GOLDEN_SEED);
    // Far denser than the bubble's own gas around it.
    let p = medium.pillars().find(|p| p.rim_density > 200.0).expect("a brightly lit pillar");
    let rim = medium.ionised_rims().find(|r| r.centre_pc == p.tip_pc).expect("the rim on its tip");
    let skin = 0.5 * (rim.radius_pc + rim.outer_radius_pc);
    let at = |side: f64| std::array::from_fn(|i| rim.centre_pc[i] + side * skin * rim.toward_stars[i]);
    let (lit, dark) = (medium.hii_density(at(1.0)), medium.hii_density(at(-1.0)));
    assert!((lit / rim.density - 1.0).abs() < 0.1 && dark < 0.2 * rim.density, "{lit} lit, {dark} behind, {} stated", rim.density);
    let region = medium.hii_region(p.id.hii_region()).unwrap();
    assert!(apart(at(1.0), region.centre_pc) < apart(p.tip_pc, region.centre_pc), "the lit side faces the stars");
    // The leaked light of other regions raises rims on clouds outside every bubble.
    assert!(medium.ionised_rims().any(|r| r.radius_pc > 2.0));
}

#[test]
fn globules_are_found_by_id_and_reported_at_their_points() {
    let medium = shared_medium(GOLDEN_SEED);
    let (_, cometary, globulette, bok) = small_cloud_probes(medium);
    for g in [cometary, globulette, bok] {
        assert_eq!(medium.globule(g.id), Some(g));
        assert_eq!(medium.sample(g.centre_pc, 0.0).globule, Some(g.id), "{}", g.id);
    }
    let globules: Vec<Globule> = medium.globules().collect();
    for g in globules.iter().filter(|g| g.id.kind() == GlobuleKind::Cometary) {
        let region = medium.hii_region(g.hii_region.unwrap()).unwrap();
        let tail = g.tail_pc.expect("a cometary globule has a tail");
        let (head, end) = (apart(g.centre_pc, region.centre_pc), apart(tail, region.centre_pc));
        assert!(head < end && end <= region.radius_pc * (1.0 + 1e-9), "{}'s tail points away from the stars", g.id);
    }
    for g in globules.iter().filter(|g| g.id.kind() == GlobuleKind::Globulette) {
        let region = medium.hii_region(g.hii_region.unwrap()).unwrap();
        assert!(apart(g.centre_pc, region.centre_pc) + g.radius_pc <= region.radius_pc, "{} is inside its region", g.id);
        assert!((0.0048..0.049).contains(&g.radius_pc), "{} is {} pc", g.id, g.radius_pc);
    }
    // A known globule is one object: the catalogued cloud, reported as both.
    let b335 = medium.molecular_clouds().find(|c| c.name == Some("CB 199")).unwrap();
    let id = medium.sample(b335.centre_pc, 0.0).globule.expect("B335 is a globule");
    let known = medium.globule(id).unwrap();
    assert_eq!((id.kind(), known.molecular_cloud, known.centre_pc), (GlobuleKind::Bok, Some(b335.id), b335.centre_pc));
    assert_eq!(globules.iter().filter(|g| g.molecular_cloud.is_some()).count(), 32);
    // Far out of the plane there are none.
    let high = medium.sample([4000.0, 0.0, 6000.0], 0.0);
    assert_eq!((high.pillar, high.globule), (None, None));
}

#[test]
fn small_clouds_nest_across_scales_and_lines_integrate_their_points() {
    let medium = shared_medium(GOLDEN_SEED);
    let (p, c, s, b) = small_cloud_probes(medium);
    let cloud_rim = medium.ionised_rims().find(|r| r.radius_pc > 5.0).expect("a rim on a cloud");
    let mut cases: Vec<([f64; 3], f64)> = Vec::new();
    for centre in [p.tip_pc, between(p.tip_pc, p.foot_pc, 0.5), p.foot_pc, c.centre_pc, c.tail_pc.unwrap(), s.centre_pc, b.centre_pc] {
        for scale in [0.02, 0.1, 0.5, 3.0, 20.0] {
            cases.push((centre, scale));
        }
    }
    let r = cloud_rim;
    let face = std::array::from_fn(|i| r.centre_pc[i] + 0.5 * (r.radius_pc + r.outer_radius_pc) * r.toward_stars[i]);
    for scale in [0.5, 5.0, 60.0] {
        cases.push((face, scale));
    }
    par_map(&cases, |&(centre, scale)| assert_nests(medium, centre, scale));
    // Along a pillar from outside its rim to its wall, across it, across a tail, and through a
    // globulette, a Bok globule and a cloud's rim.
    let ray = |centre: [f64; 3], reach: f64| {
        ([centre[0] - 0.8 * reach, centre[1] + 0.5 * reach, centre[2] - 0.3 * reach], [centre[0] + 0.8 * reach, centre[1] - 0.5 * reach, centre[2] + 0.35 * reach])
    };
    let lines = [
        (between(p.tip_pc, p.foot_pc, -0.3), between(p.tip_pc, p.foot_pc, 1.1)),
        ray(between(p.tip_pc, p.foot_pc, 0.4), 0.8),
        ray(between(c.centre_pc, c.tail_pc.unwrap(), 0.3), 0.5),
        ray(s.centre_pc, 0.1),
        ray(b.centre_pc, 2.0),
        ray(face, r.radius_pc),
    ];
    for (from, to) in lines {
        let column = medium.column(from, to);
        let (gas, dust) = simpson_column(medium, from, to, 4_000);
        for (phase, expected) in gas.iter() {
            assert!(relative(column.phase[phase], expected) < 1e-7, "{phase:?} {from:?}→{to:?}: line {:e} vs points {expected:e}", column.phase[phase]);
        }
        for (phase, expected) in dust.iter() {
            assert!(relative(column.dust[phase], expected) < 1e-7, "{phase:?} dust {from:?}→{to:?}");
        }
    }
}

#[test]
fn small_clouds_do_not_depend_on_the_order_of_calls() {
    let shared = shared_medium(GOLDEN_SEED);
    let fresh = Medium::new(GOLDEN_SEED);
    let (p, c, ..) = small_cloud_probes(shared);
    // Asked for a point first, before any list was built.
    let density = |m: &Medium| Phase::ALL.map(|phase| m.sample(p.foot_pc, 0.0).density[phase]);
    assert_eq!(density(&fresh), density(shared));
    assert_eq!(fresh.globule(c.id), Some(c));
    assert!(fresh.pillars().eq(shared.pillars()));
    assert!(fresh.ionised_rims().eq(shared.ionised_rims()));
    let other = shared_medium(7);
    assert!(!other.pillars().map(|p| p.tip_pc).eq(shared.pillars().map(|p| p.tip_pc)));
}
