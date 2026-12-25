//! Field stars of the discs, stellar halo and bulge do not depend on the interstellar medium (ADR
//! 0006): only the young lineage does. Their hashes here were taken before young groups were born from
//! molecular gas (v34) and must survive any change to the medium.

use gx_galaxy::model::SUN;
use gx_galaxy::{Birth, neighbourhood};

/// Where, how far around (pc), and the field objects there by population with the hash of every one's
/// place, mass, age, metallicity and orbit, summed over the seeds.
const PLACES: [(&str, [f64; 3], f64, [usize; 4], u64); 8] = [
    ("the Sun", SUN, 30.0, [32445, 4195, 186, 0], 0x7ec4a9afe6e4b2ae),
    ("above the Sun", [SUN[0], 0.0, 900.0], 60.0, [14124, 12405, 1364, 0], 0xefb8b5b8c8e114dc),
    ("the molecular ring", [-3800.0, 3000.0, 0.0], 20.0, [57251, 14751, 205, 0], 0x2066f33294be6b9),
    ("the bar's end", [4450.0, 2270.0, 10.0], 20.0, [52979, 13964, 199, 50646], 0xa7964f99bb7b130f),
    ("the bulge", [500.0, 300.0, 200.0], 8.0, [1574, 684, 718, 32747], 0xd519e506a9f48401),
    ("the central molecular zone", [0.0, 150.0, 0.0], 3.0, [188, 49, 50, 2228], 0xac3139ea9483ea8c),
    ("the warped outer disc", [0.0, 13_500.0, 700.0], 120.0, [137351, 2068, 2688, 0], 0x91070255ed6421ae),
    ("the stellar halo", [3000.0, -9000.0, 7000.0], 250.0, [0, 667, 20626, 0], 0x402972434b14b859),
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
