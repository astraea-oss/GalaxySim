//! Phase 5c.1 prototype: companion cascade against Model 28 and the 20 pc census (no generated
//! value changes).

use gx_core::rng::{draw, key};
use gx_galaxy::binary::{circularised_au, first_overflow};
use gx_galaxy::model::{IMF_EDGES, imf_cdf, initial_mass};
use gx_galaxy::multiplicity::{Node, Orbit, cascade, model_28_plan};
use gx_galaxy::stellar::RadiusHistory;
use serde_json::{Value, json};

const BINS: [f64; 9] = [0.01, 0.075, 0.15, 0.30, 0.60, 1.05, 2.0, 8.0, 120.0];
/// Kirkpatrick et al. (2024) 20 pc census by primary mass: systems, then 1, 2, 3, 4, 5+ stars; and
/// quadruples as (two pairs, triple plus one).
const CENSUS: [(u32, [u32; 5], (u32, u32)); 8] = [
    (482, [448, 31, 3, 0, 0], (0, 0)), // brown-dwarf primaries (with masses, or L/T/Y types)
    (405, [332, 68, 5, 0, 0], (0, 0)),
    (651, [511, 121, 19, 0, 0], (0, 0)),
    (601, [431, 143, 22, 3, 2], (1, 2)),
    (329, [184, 100, 38, 6, 1], (4, 2)),
    (194, [102, 69, 20, 1, 2], (1, 0)),
    (83, [65, 11, 4, 2, 1], (2, 0)),
    (0, [0, 0, 0, 0, 0], (0, 0)),
];

#[derive(Default, Clone)]
struct Tally {
    systems: f64,
    sizes: [f64; 5],
    two_pairs: f64,
    triple_plus_one: f64,
    dropped: f64,
}

impl Tally {
    fn add(&mut self, stars: usize, split: Option<(usize, usize)>) {
        self.systems += 1.0;
        self.sizes[stars.min(5) - 1] += 1.0;
        if stars == 4 {
            match split {
                Some((2, 2)) => self.two_pairs += 1.0,
                _ => self.triple_plus_one += 1.0,
            }
        }
    }

    fn json(&self, scale: f64) -> Value {
        let s = |x: f64| x / self.systems;
        json!({
            "share": {"single": s(self.sizes[0]), "binary": s(self.sizes[1]), "triple": s(self.sizes[2]), "quadruple": s(self.sizes[3]), "five_plus": s(self.sizes[4])},
            "per_census": {"triple": s(self.sizes[2]) * scale, "quadruple": s(self.sizes[3]) * scale, "five_plus": s(self.sizes[4]) * scale},
            "quadruple_two_pairs": self.two_pairs / (self.two_pairs + self.triple_plus_one).max(1.0),
            "dropped_unstable_per_system": s(self.dropped),
        })
    }
}

fn sample(low: f64, high: f64, index: u64) -> ([u8; 16], f64) {
    let (lo, hi, total) = (imf_cdf(low), imf_cdf(high), imf_cdf(IMF_EDGES[7]));
    let k = key(42, b"cascade census", &[low.to_bits() as i64, index as i64]);
    (k, initial_mass((lo + draw(&k, b"mass", 0) * (hi - lo)) / total))
}

fn model_28(mass: f64, k: &[u8; 16], index: u64) -> (usize, Option<(usize, usize)>) {
    // Ignore the keep draw: every sampled mass is treated as a primary, as in the cascade.
    for attempt in 0..1000u64 {
        if let Some(plan) = model_28_plan(mass, k, index * 1000 + attempt) {
            let n = plan.masses.len();
            return (n, (n == 3).then_some((2, 1)));
        }
    }
    (1, None)
}

/// The primary's closest companion: (primary, companion's heaviest star, orbit).
fn nearest(node: &Node) -> Option<(f64, f64, Orbit)> {
    let Node::Pair { a, b, period_days, eccentricity } = node else { return None };
    let (with, other) = if a.primary() >= b.primary() { (a, b) } else { (b, a) };
    if let Node::Star(m) = **with {
        let orbit = Orbit { host: vec![0], period_days: *period_days, semimajor_au: node.semimajor_au().unwrap(), eccentricity: *eccentricity };
        return Some((m, other.primary(), orbit));
    }
    nearest(with)
}

pub fn report(samples: u64) -> Value {
    let mut rows = Vec::new();
    let mut totals = [[0.0; 3]; 3]; // census, model 28, cascade: triple, quad, 5+
    for (i, w) in BINS.windows(2).enumerate() {
        let (mut old, mut new) = (Tally::default(), Tally::default());
        for index in 0..samples {
            let (k, mass) = sample(w[0], w[1], index);
            let (n, split) = model_28(mass, &k, index);
            old.add(n, split);
            let (node, dropped) = cascade(mass, &k, index);
            new.add(node.stars(), node.split());
            new.dropped += dropped as f64;
        }
        let (systems, sizes, (pairs, plus_one)) = CENSUS[i];
        let scale = systems as f64;
        for (j, t) in [&old, &new].iter().enumerate() {
            totals[j + 1][0] += t.sizes[2] / t.systems * scale;
            totals[j + 1][1] += t.sizes[3] / t.systems * scale;
            totals[j + 1][2] += t.sizes[4] / t.systems * scale;
        }
        totals[0][0] += sizes[2] as f64;
        totals[0][1] += sizes[3] as f64;
        totals[0][2] += sizes[4] as f64;
        let c = |x: u32| if systems > 0 { x as f64 / scale } else { 0.0 };
        rows.push(json!({
            "primary_mass": [w[0], w[1]],
            "census": {"systems": systems, "share": {"single": c(sizes[0]), "binary": c(sizes[1]), "triple": c(sizes[2]), "quadruple": c(sizes[3]), "five_plus": c(sizes[4])},
                        "counts": sizes, "quadruples_two_pairs_triple_plus_one": [pairs, plus_one]},
            "model_28": old.json(scale),
            "cascade": new.json(scale),
        }));
    }
    // O stars: closest companion interacts during the primary's life (Sana et al. 2012: 71 ± 8%).
    let history = RadiusHistory::get();
    let (mut o_systems, mut o_interact) = (0.0, 0.0);
    for index in 0..samples {
        let (k, mass) = sample(15.0, 60.0, index);
        o_systems += 1.0;
        let (node, _) = cascade(mass, &k, index);
        if let Some((m1, m2, orbit)) = nearest(&node)
            && first_overflow(history, m1, 0.0, m2, circularised_au(&orbit)).is_some()
        {
            o_interact += 1.0;
        }
    }
    json!({
        "model_version": gx_galaxy::model::MODEL_VERSION,
        "samples_per_bin": samples,
        "census_source": "https://exoplanetarchive.ipac.caltech.edu/docs/20pcCensus.html",
        "bins": rows,
        "within_20pc": {
            "census": {"triple": totals[0][0], "quadruple": totals[0][1], "five_plus": totals[0][2]},
            "model_28": {"triple": totals[1][0], "quadruple": totals[1][1], "five_plus": totals[1][2]},
            "cascade": {"triple": totals[2][0], "quadruple": totals[2][1], "five_plus": totals[2][2]},
        },
        "o_star_closest_companion_interacts": {"cascade": o_interact / o_systems, "model_28": 0.68, "sana_2012": "0.71 ± 0.08"},
    })
}
