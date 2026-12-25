//! Gauss–Legendre quadrature rules shared by canonical integrals.

/// Four-point Gauss–Legendre nodes and weights on [−1, 1] (exact for polynomials of degree 7).
pub const GAUSS_LEGENDRE_4: [(f64, f64); 4] = [
    (-0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
    (-0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
    (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
    (0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
];

/// Five-point Gauss–Legendre nodes and weights on [−1, 1] (exact for polynomials of degree 9).
pub const GAUSS_LEGENDRE_5: [(f64, f64); 5] = [
    (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
    (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (0.0, 0.568_888_888_888_888_9),
    (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (0.906_179_845_938_664, 0.236_926_885_056_189_1),
];

/// Eight-point Gauss–Legendre nodes and weights on [−1, 1] (exact for polynomials of degree 15).
pub const GAUSS_LEGENDRE_8: [(f64, f64); 8] = [
    (-0.960_289_856_497_536_3, 0.101_228_536_290_376_3),
    (-0.796_666_477_413_626_7, 0.222_381_034_453_374_5),
    (-0.525_532_409_916_329, 0.313_706_645_877_887_3),
    (-0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.525_532_409_916_329, 0.313_706_645_877_887_3),
    (0.796_666_477_413_626_7, 0.222_381_034_453_374_5),
    (0.960_289_856_497_536_3, 0.101_228_536_290_376_3),
];

/// ∫ f over [a, b] by the eight-point rule.
#[inline]
pub fn gauss_8(f: &impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
    half * GAUSS_LEGENDRE_8.iter().map(|&(u, w)| w * f(mid + half * u)).sum::<f64>()
}

/// The N-point Gauss–Legendre nodes (ascending) and weights on [−1, 1], by Newton's method on the
/// Legendre polynomial's recurrence: the constants above where they have the same size, to rounding.
pub fn gauss_legendre<const N: usize>() -> [(f64, f64); N] {
    let mut rule = [(0.0, 0.0); N];
    for i in 0..N.div_ceil(2) {
        let mut x = libm::cos(std::f64::consts::PI * (i as f64 + 0.75) / (N as f64 + 0.5));
        let mut slope = 1.0;
        // Newton doubles the ~3 correct digits of the asymptotic guess each step.
        for _ in 0..6 {
            let (mut p, mut before) = (x, 1.0);
            for k in 2..=N {
                (p, before) = (((2 * k - 1) as f64 * x * p - (k - 1) as f64 * before) / k as f64, p);
            }
            slope = N as f64 * (x * p - before) / (x * x - 1.0);
            x -= p / slope;
        }
        if 2 * i + 1 == N {
            x = 0.0;
        }
        let weight = 2.0 / ((1.0 - x * x) * slope * slope);
        rule[i] = (-x, weight);
        rule[N - 1 - i] = (x, weight);
    }
    rule
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rules_integrate_their_polynomials_exactly() {
        // ∫₋₁¹ x⁶ dx = 2/7, ∫₋₁¹ x⁸ dx = 2/9 and ∫₋₁¹ x¹⁴ dx = 2/15.
        let four: f64 = GAUSS_LEGENDRE_4.iter().map(|(x, w)| w * x.powi(6)).sum();
        let five: f64 = GAUSS_LEGENDRE_5.iter().map(|(x, w)| w * x.powi(8)).sum();
        let eight: f64 = GAUSS_LEGENDRE_8.iter().map(|(x, w)| w * x.powi(14)).sum();
        assert!((four - 2.0 / 7.0).abs() < 1e-15 && (five - 2.0 / 9.0).abs() < 1e-15 && (eight - 2.0 / 15.0).abs() < 1e-15);
    }

    #[test]
    fn computed_rules_match_the_tabulated_ones_and_stay_exact_at_higher_order() {
        for ((x, w), (tx, tw)) in gauss_legendre::<8>().into_iter().zip(GAUSS_LEGENDRE_8).chain(gauss_legendre::<5>().into_iter().zip(GAUSS_LEGENDRE_5)) {
            assert!((x - tx).abs() < 2e-16 && (w - tw).abs() < 5e-16, "{x} {w} against {tx} {tw}");
        }
        // ∫₋₁¹ x⁶² dx = 2/63: the 32-point rule is exact to degree 63.
        let high: f64 = gauss_legendre::<32>().iter().map(|(x, w)| w * x.powi(62)).sum();
        assert!((high - 2.0 / 63.0).abs() < 1e-15, "{high}");
    }
}
