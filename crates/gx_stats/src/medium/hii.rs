//! H II region rows: bubbles, their shells and ionising leakage, measured through the medium's
//! queries and its list of **H II regions**.

use crate::score::{Estimate, Row};
use gx_galaxy::medium::{HiiRegion, Medium, Phase};

/// Shells measured through point queries, one region in this many.
const SHELL_STRIDE: usize = 40;
const SHELL_STEPS: usize = 600;

/// Escape fraction of every region's ionising light, weighted by its ionising luminosity.
fn leak_fraction(regions: &[HiiRegion]) -> f64 {
    let leaked: f64 = regions.iter().map(|r| r.leak_fraction * r.ionising_photons_per_s).sum();
    leaked / regions.iter().map(|r| r.ionising_photons_per_s).sum::<f64>()
}

/// Share of regions that are optically thin (density bounded).
fn thin_share(regions: &[HiiRegion]) -> f64 {
    regions.iter().filter(|r| !r.ionised_rim).count() as f64 / regions.len() as f64
}

/// Median over regions of the shell's thickness over its outer radius, as seen: the full width at
/// half maximum of the warm ionised density above its value just outside, along a ray from the
/// centre, over the radius where the density falls back to that value.
fn shell_thickness(medium: &Medium, regions: &[HiiRegion]) -> f64 {
    let mut ratios: Vec<f64> = regions
        .iter()
        .step_by(SHELL_STRIDE)
        .filter_map(|r| {
            let c = r.centre_pc;
            let reach = 1.2 * r.radius_pc;
            let profile: Vec<(f64, f64)> = (0..=SHELL_STEPS)
                .map(|k| {
                    let d = reach * k as f64 / SHELL_STEPS as f64;
                    (d, medium.sample([c[0], c[1] + d, c[2]], 0.0).density[Phase::WarmIonised])
                })
                .collect();
            let base = profile[SHELL_STEPS].1;
            let peak = profile.iter().map(|p| p.1).fold(0.0, f64::max) - base;
            let above: Vec<f64> = profile.iter().filter(|p| p.1 - base >= 0.5 * peak).map(|p| p.0).collect();
            let edge = profile.iter().rev().find(|p| p.1 - base > 1e-6 * peak)?.0;
            Some((above.last()? - above.first()?) / edge)
        })
        .collect();
    ratios.sort_by(f64::total_cmp);
    ratios[ratios.len() / 2]
}

pub fn rows(medium: &Medium) -> Vec<Row> {
    let regions: Vec<HiiRegion> = medium.hii_regions().collect();
    let exact = |key: &str, label: &str, value: f64| Row::new(key, label, Estimate::Value(value, 0.0), 1);
    vec![
        exact("hii_leak_fraction", "Ionising photons leaking from H II regions, luminosity weighted", leak_fraction(&regions)),
        exact("hii_optically_thin_fraction", "Share of H II regions that are optically thin (density bounded)", thin_share(&regions)),
        exact("hii_shell_thickness", "Median H II bubble shell thickness over outer radius", shell_thickness(medium, &regions)),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::score::compare;
    use serde_json::{Value, json};

    #[test]
    fn every_hii_row_is_inside_its_published_range() {
        let rows = rows(&Medium::shared(super::super::SEED));
        let keys: Vec<&str> = rows.iter().map(|r| r.key.as_str()).collect();
        assert_eq!(keys, ["hii_leak_fraction", "hii_optically_thin_fraction", "hii_shell_thickness"]);
        let targets: Value = serde_json::from_str(include_str!("../../../../data/published_targets.json")).unwrap();
        let (out, all) = compare(&rows, &json!({"rows": []}), &targets);
        for row in &out {
            assert!(row["citation"].is_string(), "{} has no published target", row["key"]);
        }
        assert!(all, "{out:#?}");
    }
}
