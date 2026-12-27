//! The sky's dust against the medium it is drawn from.
use gx_core::rng::Rng;
use gx_galaxy::{extinction::Band, medium::Medium, model::SUN};
use gx_sky::{direction, extinction_cube, index};

const SEED: u64 = 42;
const TO_PC: f64 = 3000.;

/// The A_V of a texel is the mean of `Medium::column` over it, in any direction, near the plane and
/// through the middle of compact clouds.
#[test]
fn every_texel_holds_the_medium_s_own_column() {
    let (n, m) = (1024, Medium::shared(SEED));
    let cube = extinction_cube(SEED, SUN, n, &[TO_PC]).remove(0);
    let mut rng = Rng::keyed(1, b"dust test", &[0]);
    let mut within = |z: f64| {
        let (z, phi) = (z * (2. * rng.random() - 1.), std::f64::consts::TAU * rng.random());
        let c = (1. - z * z).sqrt();
        [c * phi.cos(), c * phi.sin(), z]
    };
    let anywhere: Vec<[f64; 3]> = (0..60).map(|_| within(1.)).collect();
    let plane: Vec<[f64; 3]> = (0..60).map(|_| within(0.05)).collect();
    let to_sun = |c: [f64; 3]| -> ([f64; 3], f64) {
        let d: [f64; 3] = std::array::from_fn(|k| c[k] - SUN[k]);
        let s = d.iter().map(|x| x * x).sum::<f64>().sqrt();
        (d.map(|x| x / s), s)
    };
    let clouds: Vec<[f64; 3]> = m.molecular_clouds().map(|c| to_sun(c.centre_pc)).filter(|c| c.1 < 0.9 * TO_PC).map(|c| c.0).collect();
    let clouds = clouds.iter().step_by(clouds.len() / 60).copied().collect();
    for (name, directions, median, ninth) in [("anywhere", anywhere, 0.01, 0.05), ("near the plane", plane, 0.03, 0.15), ("cloud centres", clouds, 0.1, 0.4)] {
        let mut errors: Vec<f64> = directions
            .iter()
            .map(|&d| {
                let i = index(d, n);
                let (face, row, column) = (i / n / n, i / n % n, i % n);
                // 8 × 8 lines: where clumps are smaller than a texel, 4 × 4 are themselves 10% out.
                let mean = (0..64)
                    .map(|q| {
                        let d = direction((face * 8 * n + 8 * row + q / 8) * 8 * n + 8 * column + q % 8, 8 * n);
                        m.column(SUN, std::array::from_fn(|k| SUN[k] + TO_PC * d[k])).extinction(Band::LandoltV) / 64.
                    })
                    .sum::<f64>();
                (f64::from(cube[i]) / mean - 1.).abs()
            })
            .collect();
        errors.sort_by(f64::total_cmp);
        let (mid, high) = (errors[errors.len() / 2], errors[errors.len() * 9 / 10]);
        assert!(mid < median && high < ninth, "{name}: |error| {mid:.4} median, {high:.4} at the ninth decile");
    }
}

/// Across a cube edge the dust changes no more than between texels of one face, from the Sun and
/// from outside the disc.
#[test]
fn cube_edges_leave_no_mark() {
    let n = 256;
    for observer in [SUN, [3000., -2000., 12_000.]] {
        let cube = extinction_cube(SEED, observer, n, &[60_000.]).remove(0);
        let (mut across, mut inside) = (0., 0.);
        for face in 0..6 {
            for k in 0..n {
                for (edge, next) in [((k, 0), (k, 1)), ((k, n - 1), (k, n - 2)), ((0, k), (1, k)), ((n - 1, k), (n - 2, k))] {
                    let at = |(row, column): (usize, usize)| (face * n + row) * n + column;
                    let (a, b) = (direction(at(edge), n), direction(at(next), n));
                    let beyond = index(std::array::from_fn(|q| 2. * a[q] - b[q]), n);
                    assert_ne!(beyond / n / n, face);
                    // Transmission: opaque texels differ by tens of magnitudes that nobody sees.
                    let seen = |i: usize| 10f64.powf(-0.4 * f64::from(cube[i]));
                    across += (seen(at(edge)) - seen(beyond)).abs();
                    inside += (seen(at(edge)) - seen(at(next))).abs();
                }
            }
        }
        assert!(across < 1.15 * inside, "from {observer:?}: {across} across the edges against {inside} beside them");
    }
}
