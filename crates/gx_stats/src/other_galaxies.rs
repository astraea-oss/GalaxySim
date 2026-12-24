//! `other_galaxies`: the extragalactic sky from Sol (seed 42). The Local Group's big four as the sky
//! bake renders them (integrated V, B − V and the 25 B mag arcsec⁻² isophote), the catalogued
//! dwarfs against McConnachie 2012, the Magellanic Stream's gas, and the seeded background galaxies
//! and extragalactic background light against the counts and integrated light Driver et al. 2016
//! compiled.
use crate::score::{Estimate, Row};
use gx_galaxy::{
    extinction::Band,
    medium::{LocalGroupGalaxy, Medium},
    model::SUN,
};
use gx_sky::{CELL_COLUMNS, CELL_DEG2, CELL_ROWS, background_galaxies, direction, other_galaxies, solid_angle, zero_flux_w_m2, zero_radiance};

const SEED: u64 = 42;
/// Cube faces of 1024 texels: about 5′ per texel, a seventh of Triangulum's isophotal radius.
const RESOLUTION: usize = 1024;
const BANDS: [Band; 3] = [Band::LandoltB, Band::LandoltV, Band::SdssR];
type Vec3 = [f64; 3];

fn unit(d: Vec3) -> Vec3 {
    let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    d.map(|x| x / l)
}

fn toward(p: Vec3) -> Vec3 {
    unit(std::array::from_fn(|k| p[k] - SUN[k]))
}

fn angle(a: Vec3, b: Vec3) -> f64 {
    (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]).clamp(-1., 1.).acos()
}

/// A Galactic (l, b) in degrees as a unit vector.
fn galactic(l: f64, b: f64) -> Vec3 {
    let (l, b) = (l.to_radians(), b.to_radians());
    [-b.cos() * l.cos(), b.cos() * l.sin(), b.sin()]
}

/// Texels whose centre lies within `radius` (rad) of a direction.
fn cone(n: usize, centre: Vec3, radius: f64) -> Vec<usize> {
    let cos = radius.cos();
    (0..6 * n * n)
        .filter(|&i| {
            let d = direction(i, n);
            d[0] * centre[0] + d[1] * centre[1] + d[2] * centre[2] >= cos
        })
        .collect()
}

/// Apparent magnitude of a cube's light in a set of texels.
fn magnitude(cube: &[f32], n: usize, texels: &[usize], band: Band) -> f64 {
    let flux: f64 = texels.iter().map(|&i| cube[i] as f64 * solid_angle(i, n)).sum();
    -2.5 * (flux / zero_flux_w_m2(band).unwrap()).log10()
}

/// RC3 (de Vaucouleurs et al. 1991): observed V_T = B_T − (B−V)_T, (B−V)_T and the isophotal radius
/// R25 (arcmin), for the four galaxies modelled in 3D.
const BIG_FOUR: [(LocalGroupGalaxy, &str, &str, f64); 4] = [
    (LocalGroupGalaxy::LargeMagellanicCloud, "lmc", "LMC", 322.8),
    (LocalGroupGalaxy::SmallMagellanicCloud, "smc", "SMC", 158.1),
    (LocalGroupGalaxy::Andromeda, "m31", "Andromeda", 95.3),
    (LocalGroupGalaxy::Triangulum, "m33", "Triangulum", 35.4),
];

/// Fox et al. 2014 (ApJ 787, 147) Table 1 on-Stream sightlines: (l, b, log₁₀ N_HI / cm⁻²).
const STREAM_SIGHTLINES: [(f64, f64, f64); 6] =
    [(295.07, -57.83, 19.97), (299.48, -65.84, 20.17), (88.22, -55.56, 19.01), (88.79, -59.39, 18.54), (80.68, -71.32, 18.27), (92.32, -70.89, 18.43)];

/// Count bins (r bin centre, sky cells seeded): enough cells for ~10⁴ galaxies in each.
const COUNT_BINS: [(f64, usize); 7] = [(14., CELL_ROWS * CELL_COLUMNS), (16., CELL_ROWS * CELL_COLUMNS), (18., 8192), (20., 1024), (22., 128), (24., 32), (26., 8)];

fn parallel_sum<T: Send + Default + std::ops::AddAssign>(n: usize, f: impl Fn(usize) -> T + Sync) -> T {
    let workers = gx_sky::WORKERS;
    std::thread::scope(|s| {
        let handles: Vec<_> = (0..workers)
            .map(|w| {
                let f = &f;
                s.spawn(move || {
                    let mut total = T::default();
                    for k in (w..n).step_by(workers) {
                        total += f(k);
                    }
                    total
                })
            })
            .collect();
        let mut total = T::default();
        for h in handles {
            total += h.join().unwrap();
        }
        total
    })
}

pub fn rows() -> Vec<Row> {
    let row = |key: String, label: String, v: f64| Row::new(&key, &label, Estimate::Value(v, 0.), 1);
    let mut rows = Vec::new();
    let medium = Medium::shared(SEED);
    let lg = medium.local_group();
    let n = RESOLUTION;
    let sky = other_galaxies(SEED, SUN, &BANDS, n);

    // The big four.
    let zero_b = zero_radiance(Band::LandoltB).unwrap();
    for (galaxy, key, name, r25) in BIG_FOUR {
        let centre = toward(lg.centre_pc(galaxy));
        let reach = (3. * r25 / 60.).to_radians();
        let texels = cone(n, centre, reach);
        let (b, v) = (magnitude(&sky.local_group[0], n, &texels, Band::LandoltB), magnitude(&sky.local_group[1], n, &texels, Band::LandoltV));
        rows.push(row(format!("og_{key}_v"), format!("{name}: integrated V from Sol, through our dust (mag)"), v));
        rows.push(row(format!("og_{key}_bv"), format!("{name}: integrated B − V from Sol, through our dust"), b - v));
        // The isophote's largest radius: the farthest texel brighter than 25 B mag arcsec⁻².
        let major = texels
            .iter()
            .filter(|&&i| -2.5 * (sky.local_group[0][i] as f64 / zero_b).log10() < 25.)
            .map(|&i| angle(direction(i, n), centre))
            .fold(0., f64::max);
        rows.push(row(format!("og_{key}_r25"), format!("{name}: radius of the 25 B mag arcsec⁻² isophote (arcmin)"), major.to_degrees() * 60.));
    }

    // Catalogued dwarfs: rendered brightness against McConnachie's, through our own dust.
    let mut residuals = Vec::new();
    let (mut rendered, mut catalogued) = (0, 0);
    for g in lg.dwarfs().filter(|g| g.absolute_v.is_some()) {
        catalogued += 1;
        let centre = toward(g.position_pc);
        let texel = (90f64 / n as f64).to_radians();
        let arcmin = g.half_light_arcmin.unwrap_or(0.);
        let texels = cone(n, centre, (4. * arcmin / 60.).to_radians().max(2. * texel));
        let v = magnitude(&sky.dwarfs[1], n, &texels, Band::LandoltV);
        if v.is_finite() {
            rendered += 1;
        }
        // Only those standing clear of their neighbours' light: bright ones, away from others.
        let crowded = lg.dwarfs().any(|o| o.name != g.name && angle(toward(o.position_pc), centre) < (8. * arcmin / 60.).to_radians());
        if let (Some(v0), true) = (g.apparent_v, arcmin > 0. && !crowded)
            && v0 < 14.
        {
            let av = medium.column(SUN, g.position_pc).extinction(Band::LandoltV);
            residuals.push(v - (v0 + av));
        }
    }
    residuals.sort_by(|a, b| a.abs().total_cmp(&b.abs()));
    rows.push(row("og_dwarfs_rendered_share".into(), "Share of McConnachie 2012 dwarfs with M_V that are rendered".into(), rendered as f64 / catalogued as f64));
    rows.push(row(
        "og_dwarfs_median_dv".into(),
        format!("Rendered V − (McConnachie V₀ + our A_V), median |Δ| of {} clear dwarfs with V₀ < 14 (mag)", residuals.len()),
        residuals[residuals.len() / 2].abs(),
    ));

    // The Magellanic Stream, as observers weigh it: every column at 55 kpc.
    let (n_l, n_b) = (180, 90);
    let pixel = (360f64 / n_l as f64).to_radians() * (2. / n_b as f64);
    let (atomic, ionised) = parallel_sum(n_l * n_b, |k| {
        let (i, j) = (k % n_l, k / n_l);
        let l = (i as f64 + 0.5) * 360. / n_l as f64;
        let b = (-1. + (j as f64 + 0.5) * 2. / n_b as f64).asin().to_degrees();
        let d = galactic(l, b);
        let column = lg.column(SUN, std::array::from_fn(|k| SUN[k] + 300_000. * d[k])).stream;
        Pair(column.atomic, column.ionised)
    })
    .into();
    let pc_cm = gx_core::units::PC_CM;
    let hydrogen_per_msun = 1.98847e33 / gx_core::units::HYDROGEN_MASS / 1000.;
    let area = pixel * (55_000. * pc_cm).powi(2) / hydrogen_per_msun;
    rows.push(row("og_stream_hi_mass".into(), "Magellanic Stream complex H I mass at 55 kpc (M☉)".into(), atomic * area));
    rows.push(row("og_stream_total_mass".into(), "Magellanic Stream complex hydrogen mass with ionised gas, at 55 kpc (M☉)".into(), (atomic + ionised) * area));
    let path: f64 = STREAM_SIGHTLINES
        .iter()
        .map(|&(l, b, log_n)| {
            let d = galactic(l, b);
            let column = lg.column(SUN, std::array::from_fn(|k| SUN[k] + 300_000. * d[k])).stream;
            (column.atomic.log10() - log_n).powi(2)
        })
        .sum::<f64>()
        / STREAM_SIGHTLINES.len() as f64;
    rows.push(row("og_stream_path_rms".into(), "Stream H I columns on Fox et al. 2014's sightlines: RMS Δlog N".into(), path.sqrt()));

    // Background galaxies per 0.5 mag per deg² in r.
    for (centre, cells) in COUNT_BINS {
        let (lo, hi) = (centre - 0.25, centre + 0.25);
        let count: usize = parallel_sum(cells, |c| background_galaxies(SEED, c, hi).iter().filter(|g| g.r >= lo).count());
        rows.push(row(format!("og_counts_r{centre:02}"), format!("Background galaxies at r = {centre} (per 0.5 mag per deg²)"), count as f64 / (cells as f64 * CELL_DEG2)));
    }

    // The extragalactic background light at high latitude, corrected for our dust there.
    // Every 97th polar texel: the floor is uniform, and seeded galaxies average out over ~8000.
    let polar: Vec<usize> = (0..6 * n * n).step_by(97).filter(|&i| direction(i, n)[2].abs() > 60f64.to_radians().sin()).collect();
    let (light, area) = parallel_sum(polar.len(), |k| {
        let i = polar[k];
        let d = direction(i, n);
        let av = medium.column(SUN, std::array::from_fn(|k| SUN[k] + 30_000. * d[k])).extinction(Band::SdssR);
        Pair(sky.background[2][i] as f64 * solid_angle(i, n) * 10f64.powf(0.4 * av), solid_angle(i, n))
    })
    .into();
    // In-band radiance to λI_λ: × pivot / width (SVO SLOAN r: 6175.6 Å, 1055.5 Å).
    rows.push(row("og_igl_r".into(), "Extragalactic light at r, |b| > 60°, dust-corrected (nW m⁻² sr⁻¹)".into(), light / area * 6175.579 / 1055.513 * 1e9));
    rows
}

#[derive(Default)]
struct Pair(f64, f64);
impl std::ops::AddAssign for Pair {
    fn add_assign(&mut self, o: Pair) {
        self.0 += o.0;
        self.1 += o.1;
    }
}
impl From<Pair> for (f64, f64) {
    fn from(p: Pair) -> (f64, f64) {
        (p.0, p.1)
    }
}

#[test]
fn every_other_galaxies_row_is_inside_its_published_range() {
    let targets = serde_json::from_str(include_str!("../../../data/published_targets.json")).unwrap();
    let measured = rows();
    let (results, _) = crate::score::compare(&measured, &serde_json::json!({"rows":[]}), &targets);
    assert_eq!(results.len(), measured.len());
    for row in &results {
        assert!(row["citation"].is_string(), "{} has a citation", row["key"]);
        assert!(row["inside"] == true, "{} = {} outside its range", row["key"], row["rust"]);
    }
}
