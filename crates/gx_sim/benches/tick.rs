//! Whole-tick and field-query cost in the busiest generated fixture (PLAN §5.5 budgets: a g/T query
//! ≤ 1 µs; 100× warp at 60 fps needs a whole tick ≤ 167 µs).

use criterion::{Criterion, criterion_group, criterion_main};
use gx_core::Vec3;
use gx_sim::Pilot;
use serde_json::json;
use std::hint::black_box;

fn busy_pilot() -> Pilot {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/fixtures/generated/busy.json");
    let mut pilot = Pilot::default();
    assert_eq!(pilot.handle(&json!({"cmd": "load", "scenario": "orbit", "pack_path": path}))["ok"], true);
    let first = pilot.session.as_ref().unwrap().system().record.planets[0].id.clone();
    for command in [json!({"cmd": "point_away", "target": first}), json!({"cmd": "throttle", "value": 1}),
                    json!({"cmd": "advance", "until": "grav_available", "limit_ticks": 100_000}),
                    json!({"cmd": "drive", "mode": "grav"})] {
        assert_eq!(pilot.handle(&command)["ok"], true);
    }
    pilot
}

fn bench(c: &mut Criterion) {
    let mut pilot = busy_pilot();
    let session = pilot.session.as_mut().unwrap();
    let bodies = session.system().bodies.len();
    c.bench_function(&format!("whole tick, {bodies} bodies, grav flight"), |b| b.iter(|| session.step()));
    let session = pilot.session.as_ref().unwrap();
    let snapshot = session.snapshot().clone();
    let point = session.state.position + Vec3::new(1.0e9, 2.0e9, 0.0);
    c.bench_function(&format!("g/T field query, {bodies} bodies"), |b| {
        b.iter(|| black_box(session.system().field(&snapshot, black_box(point))))
    });
    c.bench_function(&format!("body positions, {bodies} bodies"), |b| {
        b.iter(|| black_box(session.system().snapshot(black_box(1.0e7))))
    });
}

criterion_group!(benches, bench);
criterion_main!(benches);
