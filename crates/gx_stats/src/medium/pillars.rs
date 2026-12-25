//! Rows for **pillars**, **globules** and **ionised rims** (#51), the six checks of issue #31: pillars'
//! numbers and shapes, their rims, **cometary globules**, **Bok globules** near Sol, **globulettes**, and
//! the share of forming stars at pillar tips.

use super::SUN;
use crate::score::{Estimate, Row};
use gx_core::units::{AU, PC};
use gx_galaxy::medium::{Globule, GlobuleKind, HiiRegionId, Medium, Pillar};
use gx_sky::{RimLines, rim_lines};
use libm::sqrt;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

#[cfg(test)]
pub const KEYS: [&str; 14] = [
    "pillar_count",
    "pillar_length",
    "pillar_width",
    "pillar_aspect",
    "pillar_rim_density",
    "pillar_rim_brightness",
    "cometary_count",
    "cometary_tail",
    "bok_count_500pc",
    "bok_diameter",
    "bok_mass",
    "globulette_radius_peak",
    "globulette_planetary_share",
    "pillar_forming_star_share",
];

/// The surveys these rows compare with resolve pillars and globule heads this wide, and list pillars this
/// long (pc): the smallest of Schneider et al. 2016's Table 1 and of the Gum Nebula's heads.
const SEEN_WIDTH_PC: f64 = 0.1;
const SEEN_LENGTH_PC: f64 = 0.6;
/// Ionising photons cm⁻² s⁻¹ on the faintest rim Morgan et al. 2004 detected.
const SEEN_FLUX: f64 = 1.2e8;
/// Hα photons per recombination (case B, 10⁴ K: Osterbrock & Ferland 2006) and an Hα photon's energy (erg).
const H_ALPHA_SHARE: f64 = 0.45;
const H_ALPHA_ERG: f64 = 3.0268e-12;
/// 13 Jupiter masses, the least a brown dwarf has (M☉).
const PLANETARY_SOLAR: f64 = 0.01241;

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    sqrt((0..3).map(|i| (a[i] - b[i]) * (a[i] - b[i])).sum())
}

fn mean(values: impl Iterator<Item = f64>) -> f64 {
    let (sum, count) = values.fold((0.0, 0), |(s, n), v| (s + v, n + 1));
    sum / count as f64
}

fn median(mut values: Vec<f64>) -> f64 {
    values.sort_by(f64::total_cmp);
    let n = values.len();
    if n == 0 { f64::NAN } else { 0.5 * (values[(n - 1) / 2] + values[n / 2]) }
}

/// Middle of the half-unit bin holding the most values, as a histogram's peak is read.
fn peak(values: &[f64]) -> f64 {
    let mut bins = BTreeMap::new();
    for v in values {
        *bins.entry((2.0 * v) as u32).or_insert(0) += 1;
    }
    let most = bins.iter().max_by_key(|(bin, count)| (**count, std::cmp::Reverse(**bin))).map(|(bin, _)| *bin);
    most.map_or(f64::NAN, |bin| 0.5 * bin as f64 + 0.25)
}

/// Mean number per region, over the regions with any.
fn per_region(regions: impl Iterator<Item = HiiRegionId>) -> f64 {
    let mut counts = BTreeMap::new();
    for id in regions {
        *counts.entry(id).or_insert(0.0) += 1.0;
    }
    mean(counts.values().copied())
}

/// Share of the prestellar cores of the clouds each pillared region touches, out to twice its radius,
/// that sit at the tip of a pillar: the cores are where the ordinary rule forms the next stars.
fn forming_star_share(medium: &Medium, pillars: &[Pillar]) -> (f64, usize) {
    let tips: BTreeSet<_> = pillars.iter().filter_map(|p| p.core).collect();
    let regions: BTreeSet<_> = pillars.iter().map(|p| p.id.hii_region()).collect();
    let cores: BTreeSet<_> = super::par_map(regions.into_iter().collect::<Vec<_>>(), |&id| {
        let region = medium.hii_region(id).expect("a pillar's region");
        let reach = 2.0 * region.radius_pc;
        medium
            .filaments_within(region.centre_pc, reach)
            .into_iter()
            .flat_map(|f| f.cores)
            .filter(|c| distance(c.centre_pc, region.centre_pc) < reach)
            .map(|c| c.id)
            .collect::<Vec<_>>()
    })
    .into_iter()
    .flatten()
    .collect();
    (cores.intersection(&tips).count() as f64 / cores.len() as f64, cores.len())
}

pub fn rows(medium: &Medium) -> Vec<Row> {
    let exact = |key: &str, label: &str, value: f64, count: usize| Row::new(key, label, Estimate::Value(value, 0.0), count);
    let pillars: Vec<Pillar> = medium.pillars().collect();
    let seen: Vec<&Pillar> = pillars.iter().filter(|p| p.width_pc >= SEEN_WIDTH_PC && p.length_pc >= SEEN_LENGTH_PC).collect();

    // Rims on the heads of pillars a survey would resolve, lit as brightly as those it detected.
    let tips: BTreeSet<[u64; 3]> = seen.iter().map(|p| p.tip_pc.map(f64::to_bits)).collect();
    let rims: Vec<RimLines> =
        rim_lines(medium).into_iter().filter(|r| r.rim.ionising_flux >= SEEN_FLUX && tips.contains(&r.rim.centre_pc.map(f64::to_bits))).collect();
    // The recombinations its Hα stands for, in the units surveys quote.
    let brightness = |r: &RimLines| 4.0 * PI * r.face_brightness / (H_ALPHA_ERG * H_ALPHA_SHARE) / 1.0e8;

    let globules: Vec<Globule> = medium.globules().collect();
    let of = |kind: GlobuleKind| globules.iter().filter(move |g| g.id.kind() == kind);
    let heads: Vec<&Globule> = of(GlobuleKind::Cometary).filter(|g| 2.0 * g.radius_pc >= SEEN_WIDTH_PC).collect();
    let near: Vec<&Globule> = of(GlobuleKind::Bok).filter(|g| distance(g.centre_pc, SUN) < 500.0).collect();
    let bok: Vec<&Globule> = of(GlobuleKind::Bok).collect();
    let scraps: Vec<&Globule> = of(GlobuleKind::Globulette).collect();
    let radii: Vec<f64> = scraps.iter().map(|g| g.radius_pc * PC / AU / 1000.0).collect();
    let planetary = scraps.iter().filter(|g| g.mass_solar < PLANETARY_SOLAR).count() as f64 / scraps.len() as f64;
    let (star_share, cores) = forming_star_share(medium, &pillars);

    vec![
        exact("pillar_count", "Pillars ≥ 0.1 pc wide and 0.6 pc long per H II region that has any", per_region(seen.iter().map(|p| p.id.hii_region())), seen.len()),
        exact("pillar_length", "Mean length of pillars ≥ 0.1 pc wide and 0.6 pc long (pc)", mean(seen.iter().map(|p| p.length_pc)), seen.len()),
        exact("pillar_width", "Mean width of those pillars, full width at half maximum in column (pc)", mean(seen.iter().map(|p| p.width_pc)), seen.len()),
        exact("pillar_aspect", "Mean width over length of those pillars", mean(seen.iter().map(|p| p.width_pc / p.length_pc)), seen.len())
            .pending("follow-up to #64: fronts now meet 30 times as many clumps, lighter ones on the whole (median pillar 6 M☉, 8 before), so more pillars crowd the 0.1 pc limit of what is seen and the mean width falls to 0.15 pc"),
        exact("pillar_rim_density", "Median peak density of the brighter ionised rims on those pillars (cm⁻³)", median(rims.iter().map(|r| r.rim.density).collect()), rims.len()),
        exact("pillar_rim_brightness", "Median recombinations their Hα shows (10⁸ cm⁻² s⁻¹)", median(rims.iter().map(brightness).collect()), rims.len()),
        exact("cometary_count", "Cometary globules with heads ≥ 0.1 pc wide per H II region that has any", per_region(heads.iter().filter_map(|g| g.hii_region)), heads.len()),
        exact("cometary_tail", "Median tail length of those cometary globules (pc)", median(heads.iter().map(|g| g.tail_length_pc()).collect()), heads.len())
            .pending("follow-up to #64: bubbles are inside their clouds now, but every head this wide is cut loose where its cloud ends close behind it, some 3 pc short of the wall; narrower heads have 2.6 pc tails"),
        exact("bok_count_500pc", "Bok globules within 500 pc of Sol", near.len() as f64, near.len()),
        exact("bok_diameter", "Mean diameter of Bok globules (pc)", mean(bok.iter().map(|g| 2.0 * g.radius_pc)), bok.len()),
        exact("bok_mass", "Mean mass of Bok globules (M☉)", mean(bok.iter().map(|g| g.mass_solar)), bok.len()),
        exact("globulette_radius_peak", "Most common radius of globulettes (kAU)", peak(&radii), radii.len()),
        exact("globulette_planetary_share", "Share of globulettes below 13 Jupiter masses", planetary, radii.len())
            .pending("globulettes under 1 kAU (0.005 pc), most of the planetary ones, are below the medium's range"),
        exact("pillar_forming_star_share", "Share of the prestellar cores in and around pillared H II regions at pillar tips", star_share, cores)
            .pending("follow-up to #64: regions are among their cloud's cores now, but 73% of those counted lie beyond the front, most shadows inside it wear too narrow to resolve, and fronts do not press new cores into collapse"),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_histogram_s_peak_is_its_fullest_bin() {
        assert_eq!(peak(&[0.3, 1.1, 1.2, 1.4, 2.6, 2.7, 9.0]), 1.25);
        assert_eq!(peak(&[0.1, 0.2, 2.6, 2.7]), 0.25);
        assert_eq!(median(vec![3.0, 1.0, 2.0, 10.0]), 2.5);
    }
}
