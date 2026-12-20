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
}
