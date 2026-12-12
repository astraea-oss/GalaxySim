//! Binary interaction (Phase 5b): which pairs overflow their Roche lobes, when and how.
//!
//! Milestone 5b.0 classifies interactions without changing any generated star.

use crate::multiplicity::Orbit;
use crate::stellar::{PHASE_GROUPS, RadiusHistory};
use libm::{cbrt, log, pow};

pub const SOLAR_RADII_PER_AU: f64 = 215.032;

/// Roche-lobe radius over separation for the star of mass ratio q = M_star / M_other (Eggleton 1983).
pub fn roche_lobe_fraction(q: f64) -> f64 {
    let q23 = cbrt(q) * cbrt(q);
    0.49 * q23 / (0.6 * q23 + log(1.0 + cbrt(q)))
}

/// Separation used for overflow: tides circularise at fixed angular momentum first (provisional).
pub fn circularised_au(orbit: &Orbit) -> f64 {
    orbit.semimajor_au * (1.0 - orbit.eccentricity * orbit.eccentricity)
}

/// Core mass (M☉) of a giant of initial mass `mass` with luminosity `luminosity` (L☉): degenerate
/// helium cores from L = 2.3e5 Mc⁶ (Boothroyd & Sackmann 1988), AGB cores from Paczyński (1970)
/// L = 5.9e4 (Mc − 0.522), non-degenerate cores 0.1 M (provisional).
pub fn core_mass(mass: f64, luminosity: f64, group: usize) -> f64 {
    let core = match group {
        0 => 0.0,
        3 => (luminosity / 5.9e4 + 0.522).max(pow(luminosity / 2.3e5, 1.0 / 6.0)),
        _ if mass < 2.0 => pow(luminosity / 2.3e5, 1.0 / 6.0),
        _ => 0.1 * mass,
    };
    core.max(if mass >= 2.0 { 0.1 * mass } else { 0.0 }).min(0.95 * mass)
}

/// Hurley, Tout & Pols (2002) critical mass ratio M_donor / M_accretor above which transfer is
/// unstable. Giant-branch donors below 2 M☉ have convective envelopes; above, the phase-2 span is the
/// radiative Hertzsprung gap.
pub fn critical_mass_ratio(mass: f64, group: usize, core: f64) -> f64 {
    let convective = |core: f64| (1.67 - 0.3 + 2.0 * pow(core / mass, 5.0)) / 2.13;
    match group {
        0 if mass <= 0.7 => 0.695,
        0 => 3.0,
        1 if mass >= 2.0 => 4.0,
        _ => convective(core),
    }
}

/// The first overflow of `donor` (initial mass, [Fe/H]) towards a companion of `other` M☉ at
/// circularised separation `a_au`, over the star's whole life: (phase group, onset log age, Roche
/// radius in R☉), or None if it never fills its lobe.
pub fn first_overflow(history: &RadiusHistory, donor: f64, feh: f64, other: f64, a_au: f64) -> Option<(usize, f64, f64)> {
    let lobe = roche_lobe_fraction(donor / other) * a_au * SOLAR_RADII_PER_AU;
    (0..PHASE_GROUPS.len())
        .filter_map(|g| history.span(donor, feh, g).map(|s| (g, s)))
        .find(|(_, s)| s.max_radius >= lobe)
        .map(|(g, s)| (g, s.onset_log_age, lobe))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roche_lobe_matches_eggleton() {
        // Equal masses: 0.379 a (Eggleton's table).
        assert!((roche_lobe_fraction(1.0) - 0.3789).abs() < 1e-3);
        assert!(roche_lobe_fraction(10.0) > roche_lobe_fraction(1.0));
    }

    #[test]
    fn the_sun_reaches_giant_sizes_and_red_dwarfs_do_not() {
        let history = RadiusHistory::get();
        let ms = history.span(1.0, 0.0, 0).unwrap();
        assert!((1.2..1.8).contains(&ms.max_radius), "Sun's main-sequence radius {}", ms.max_radius);
        let rgb = history.span(1.0, 0.0, 1).unwrap();
        assert!((100.0..300.0).contains(&rgb.max_radius), "Sun's red-giant tip {}", rgb.max_radius);
        assert!((9.9..10.2).contains(&rgb.onset_log_age), "Sun leaves the main sequence at {}", rgb.onset_log_age);
        assert!(history.span(0.3, 0.0, 1).is_none());
        // A 1 M☉ star with a 1 M☉ companion 1 au away overflows on the giant branch.
        let (group, _, lobe) = first_overflow(history, 1.0, 0.0, 1.0, 1.0).unwrap();
        assert_eq!(group, 1, "lobe {lobe}");
        assert!(first_overflow(history, 1.0, 0.0, 1.0, 50.0).is_none());
    }
}

#[cfg(test)]
mod print {
    #[test]
    #[ignore]
    fn print_radius_table() {
        let h = crate::stellar::RadiusHistory::get();
        for m in [0.8, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 15.0, 25.0, 40.0, 60.0] {
            let row: Vec<String> = (0..4)
                .map(|g| h.span(m, 0.0, g).map_or("-".into(), |s| format!("{:.0} R at {:.2} Gyr", s.max_radius, libm::pow(10.0, s.onset_log_age - 9.0))))
                .collect();
            println!("{m:>5}: {}", row.join(" | "));
        }
    }
}
