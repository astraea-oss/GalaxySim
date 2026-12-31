//! Field stars of the discs, stellar halo and bulge do not depend on the interstellar medium (ADR
//! 0006): only the young lineage does. Re-baselined at Model 37 when Phase 5b.5 (supernovae in
//! pairs) added natal kicks and disrupted massive binaries; must survive any change to the medium.

use gx_galaxy::model::SUN;
use gx_galaxy::{Birth, neighbourhood};

/// Where, how far around (pc), and the field objects there by population with the hash of every one's
/// place, mass, age, metallicity and orbit, summed over the seeds.
const PLACES: [(&str, [f64; 3], f64, [usize; 4], u64); 8] = [
    ("the Sun", SUN, 30.0, [32390, 4178, 186, 0], 0x5043b5d60bb90566),
    ("above the Sun", [SUN[0], 0.0, 900.0], 60.0, [14099, 12391, 1363, 0], 0x6a5dcb969206e4ea),
    ("the molecular ring", [-3800.0, 3000.0, 0.0], 20.0, [57151, 14731, 205, 0], 0x8e83a18220eb770b),
    ("the bar's end", [4450.0, 2270.0, 10.0], 20.0, [52881, 13931, 199, 50558], 0xb38017f9c7d15df5),
    ("the bulge", [500.0, 300.0, 200.0], 8.0, [1573, 683, 718, 32695], 0xde6028193b559263),
    ("the central molecular zone", [0.0, 150.0, 0.0], 3.0, [188, 49, 50, 2222], 0xb6a36f12a16eb9a5),
    ("the warped outer disc", [0.0, 13_500.0, 700.0], 120.0, [137104, 2067, 2683, 0], 0x2bfab05c71abf7fc),
    ("the stellar halo", [3000.0, -9000.0, 7000.0], 250.0, [0, 666, 20593, 0], 0x841e6ae716d8f9d4),
];
const SEEDS: [u64; 3] = [42, 1, 7_000_001];

fn fold(hash: u64, bits: u64) -> u64 {
    bits.to_le_bytes().iter().fold(hash, |h, &b| (h ^ b as u64).wrapping_mul(0x100_0000_01b3))
}

fn hash(birth: &Birth) -> u64 {
    let orbit = birth.orbit.as_ref().map(|o| format!("{o:?}")).unwrap_or_default();
    let numbers = [birth.position_pc[0], birth.position_pc[1], birth.position_pc[2], birth.initial_mass, birth.age_gyr, birth.feh].map(f64::to_bits);
    let start = birth.id().iter().fold(0xcbf2_9ce4_8422_2325, |h, &part| fold(h, part as u64));
    orbit.bytes().fold(numbers.into_iter().fold(start, fold), |h, b| fold(h, b as u64))
}

#[test]
fn field_stars_keep_their_hashes() {
    let found = |centre: [f64; 3], radius: f64| {
        let (mut found, mut sum) = ([0; 4], 0u64);
        for seed in SEEDS {
            for birth in neighbourhood(seed, radius, centre).iter().filter(|b| b.group_id.is_none()) {
                found[birth.population as usize] += 1;
                sum = sum.wrapping_add(hash(birth));
            }
        }
        (found, sum)
    };
    let changed: Vec<String> = std::thread::scope(|scope| {
        let places = PLACES.map(|(name, centre, radius, counts, stored)| (name, (counts, stored), scope.spawn(move || found(centre, radius))));
        places
            .into_iter()
            .filter_map(|(name, stored, place)| {
                let (found, sum) = place.join().expect("a place's stars");
                ((found, sum) != stored).then(|| format!("{name}: {found:?}, {sum:#x}"))
            })
            .collect()
    });
    assert!(changed.is_empty(), "field stars moved:\n{}", changed.join("\n"));
}
