//! Local census and multiple-system rows (Python `scorecard.local_metrics`).

use crate::score::{Estimate, Row};
use gx_galaxy::model::{HYDROGEN_LIMIT, SUN};
use gx_galaxy::neighbourhood;
use gx_galaxy::stellar::{Kind, StellarGrid};
use std::collections::HashMap;

/// Python's census seeds were 42–65 (24) and 42–44 for white dwarfs within 40 pc.
pub fn rows(seeds: std::ops::Range<u64>, white_dwarf_seeds: std::ops::Range<u64>) -> Vec<Row> {
    let grid = StellarGrid::get();
    let (mut stars, mut wd_share, mut m_share, mut brown, mut low_mass) = (vec![], vec![], vec![], vec![], vec![]);
    let (mut per_system, mut sunlike) = (vec![], vec![]);
    for seed in seeds {
        let births = neighbourhood(seed, 25.0, SUN);
        let (mut visible, mut white_dwarfs, mut m_candidates, mut bd, mut lm) = (0.0, 0.0, 0.0, 0.0, 0.0);
        let mut systems: HashMap<[i64; 5], (f64, f64)> = HashMap::new(); // objects, primary mass
        for birth in &births {
            let star = grid.evolve(birth);
            if star.kind.is_visible_star() {
                visible += 1.0;
            }
            if star.kind == Kind::WhiteDwarf {
                white_dwarfs += 1.0;
            }
            // CNS5 Gaia-magnitude M-dwarf selection (Python report.count_census_star).
            if (star.kind as u8) <= Kind::PreMainSequence as u8
                && star.absolute_g.is_some_and(|g| (8.16..=16.60).contains(&g))
            {
                m_candidates += 1.0;
            }
            if birth.distance_to(SUN) <= 20.0 {
                bd += f64::from((0.025..HYDROGEN_LIMIT).contains(&birth.initial_mass));
                lm += f64::from((HYDROGEN_LIMIT..0.60).contains(&birth.initial_mass));
                let entry = systems.entry(birth.system_id()).or_default();
                entry.0 += 1.0;
                if birth.component == 0 {
                    entry.1 = birth.initial_mass;
                }
            }
        }
        stars.push(visible);
        wd_share.push(white_dwarfs / visible);
        m_share.push(m_candidates / visible);
        brown.push(bd);
        low_mass.push(lm);
        let stellar: Vec<_> = systems.values().filter(|s| s.1 >= HYDROGEN_LIMIT).collect();
        per_system.push((stellar.iter().map(|s| s.0).sum::<f64>(), stellar.len() as f64));
        let sun: Vec<_> = stellar.iter().filter(|s| (0.6..1.05).contains(&s.1)).collect();
        sunlike.push((sun.iter().filter(|s| s.0 > 1.0).count() as f64, sun.len() as f64));
    }
    let white_dwarfs_40: Vec<f64> = white_dwarf_seeds
        .map(|seed| neighbourhood(seed, 40.0, SUN).iter().filter(|b| grid.evolve(b).kind == Kind::WhiteDwarf).count() as f64)
        .collect();
    vec![
        Row::new("stars_25pc", "Stars within 25 pc", Estimate::Median(stars), 24),
        Row::new("white_dwarf_share_25pc", "White-dwarf share of stars within 25 pc", Estimate::Mean(wd_share), 24),
        Row::new("m_dwarf_share_25pc", "M-dwarf candidate share within 25 pc", Estimate::Mean(m_share), 24),
        Row::new("white_dwarfs_40pc", "White dwarfs within 40 pc", Estimate::Mean(white_dwarfs_40), 3),
        Row::new("brown_dwarfs_20pc", "Brown dwarfs within 20 pc", Estimate::Mean(brown), 24),
        Row::new("low_mass_stars_20pc", "Low-mass stars within 20 pc", Estimate::Mean(low_mass), 24),
        Row::new("objects_per_stellar_system_20pc", "Objects per system with a star as primary, 20 pc", Estimate::Ratio(per_system), 24),
        Row::new("multiple_share_sunlike_20pc", "Share of Sun-like primaries with companions", Estimate::Ratio(sunlike), 24),
    ]
}
