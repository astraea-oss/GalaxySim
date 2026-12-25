//! The **Local Group galaxies** and the **Magellanic Stream** through the medium's Local Group
//! query: the catalogued list, the four galaxies modelled in 3D, and the Stream's gas.

use gx_galaxy::medium::{LocalGroupGalaxy, Medium, Subgroup};

const SUN: [f64; 3] = gx_galaxy::model::SUN;

/// Galactic longitude and latitude (degrees) and distance (pc) of a galactocentric point seen
/// from the Sun.
fn from_sun(p: [f64; 3]) -> (f64, f64, f64) {
    let d = [p[0] - SUN[0], p[1] - SUN[1], p[2] - SUN[2]];
    let r = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    let l = d[1].atan2(-d[0]).to_degrees().rem_euclid(360.0);
    (l, (d[2] / r).asin().to_degrees(), r)
}

#[test]
fn the_catalogue_holds_every_mcconnachie_2012_galaxy_but_the_milky_way() {
    let medium = Medium::new(42);
    let catalogue = medium.local_group().catalogue();
    // McConnachie 2012 Table 1 lists 102 galaxies in and around the Local Group, the first being
    // the Milky Way itself.
    assert_eq!(catalogue.len(), 101);
    let fornax = catalogue.iter().find(|g| g.name == "Fornax").expect("Fornax");
    assert_eq!(fornax.subgroup, Subgroup::MilkyWay);
    let (l, b, d) = from_sun(fornax.position_pc);
    // McConnachie 2012: (l, b) = (237.1°, −65.7°), D = 147 ± 12 kpc, M_V = −13.4.
    assert!((l - 237.1).abs() < 0.1 && (b + 65.7).abs() < 0.1, "Fornax at ({l}, {b})");
    assert!((d - 147_000.0).abs() < 1.0, "Fornax at {d} pc");
    assert_eq!(fornax.absolute_v, Some(-13.4));
    let leo_t = catalogue.iter().find(|g| g.name == "Leo T").expect("Leo T");
    assert_eq!(leo_t.subgroup, Subgroup::Rest);
    assert!(leo_t.hi_mass_solar.unwrap() > 1e5);
}

#[test]
fn the_dwarf_list_leaves_out_the_four_galaxies_modelled_in_3d() {
    let medium = Medium::new(42);
    let lg = medium.local_group();
    let modelled: Vec<_> = lg.catalogue().iter().filter_map(|g| g.modelled).collect();
    assert_eq!(modelled.len(), 4);
    for galaxy in LocalGroupGalaxy::ALL {
        assert!(modelled.contains(&galaxy), "{galaxy:?} is catalogued");
    }
    assert_eq!(lg.dwarfs().count(), 97);
    assert!(lg.dwarfs().all(|g| g.modelled.is_none()));
}

/// A point `distance_pc` from the Sun towards Galactic (l, b) in degrees.
fn toward(l: f64, b: f64, distance_pc: f64) -> [f64; 3] {
    let (l, b) = (l.to_radians(), b.to_radians());
    [SUN[0] - distance_pc * l.cos() * b.cos(), distance_pc * l.sin() * b.cos(), SUN[2] + distance_pc * b.sin()]
}

const HYDROGEN_PER_SOLAR_MASS: f64 = 1.98847e33 / 1.6735575e-24;
const PC_CM: f64 = gx_core::units::PC * 100.0;

#[test]
fn the_magellanic_stream_holds_its_measured_mass_seen_from_the_sun() {
    // Observers turn the Stream's columns into masses with everything at 55 kpc: H I
    // 4.87×10⁸ M☉ (Brüns et al. 2005, Table 3: Stream, Interface Region, Bridge and Leading Arm)
    // and 2.0×10⁹ M☉ with the ionised gas (Fox et al. 2014, §5), hydrogen only. Integrate the
    // query's columns over the whole sky the same way.
    let medium = Medium::new(42);
    let lg = medium.local_group();
    let (n_l, n_b) = (180, 90);
    let pixel = (360.0 / n_l as f64).to_radians() * (2.0 / n_b as f64);
    let (mut atomic, mut ionised) = (0.0, 0.0);
    for i in 0..n_l {
        for j in 0..n_b {
            let l = (i as f64 + 0.5) * 360.0 / n_l as f64;
            let b = (-1.0 + (j as f64 + 0.5) * 2.0 / n_b as f64).asin().to_degrees();
            let column = lg.column(SUN, toward(l, b, 300_000.0));
            atomic += column.stream.atomic;
            ionised += column.stream.ionised;
        }
    }
    let area_cm2 = pixel * (55_000.0 * PC_CM) * (55_000.0 * PC_CM);
    let (atomic, ionised) = (atomic * area_cm2 / HYDROGEN_PER_SOLAR_MASS, ionised * area_cm2 / HYDROGEN_PER_SOLAR_MASS);
    assert!((atomic / 4.87e8 - 1.0).abs() < 0.10, "H I {atomic:e} M☉");
    assert!(((atomic + ionised) / 2.0e9 - 1.0).abs() < 0.15, "total {:e} M☉", atomic + ionised);
    assert!(ionised > 2.0 * atomic, "Fox et al. 2014: over twice as much ionised as atomic gas");
}

#[test]
fn magellanic_stream_columns_follow_the_measured_21cm_sightlines() {
    // 21 cm columns on Fox et al. 2014 Table 1's on-Stream sightlines: (l, b, log N_HI). A smooth
    // Stream cannot match clumpy pencil beams, but must follow the steep fall along it.
    let medium = Medium::new(42);
    let lg = medium.local_group();
    for (l, b, log_n) in [(295.07, -57.83, 19.97), (299.48, -65.84, 20.17), (88.22, -55.56, 19.01), (88.79, -59.39, 18.54), (80.68, -71.32, 18.27), (92.32, -70.89, 18.43)] {
        let column = lg.column(SUN, toward(l, b, 300_000.0)).stream.atomic;
        assert!((column.log10() - log_n).abs() < 0.6, "({l}, {b}): log N_HI {} against {log_n}", column.log10());
    }
}

#[test]
fn the_streams_atomic_gas_is_warm_atomic_gas_of_the_medium() {
    use gx_galaxy::medium::Phase;
    let medium = Medium::new(42);
    // Beyond 40 kpc towards the Stream only the flared extraplanar layer's far tail remains.
    let (near, far) = (toward(295.07, -57.83, 40_000.0), toward(295.07, -57.83, 300_000.0));
    let gained = medium.column(near, far);
    let stream = medium.local_group().column(near, far).stream;
    let excess = gained.phase[Phase::WarmAtomic] / stream.atomic - 1.0;
    assert!((0.0..0.01).contains(&excess), "medium {:e} against Stream {:e}", gained.phase[Phase::WarmAtomic], stream.atomic);
    assert!(gained.dust[Phase::WarmAtomic] > 0.0 && gained.reddening > 0.0);
    let inside = toward(295.07, -57.83, 55_000.0);
    let point = medium.sample(inside, 0.0).density[Phase::WarmAtomic];
    let lg_point = medium.local_group().sample(inside).stream.atomic;
    assert!(lg_point > 1e-4 && point >= lg_point, "medium {point:e} against Stream {lg_point:e}");
}

/// A tangent-plane basis on the sky around the direction from the Sun to `p`.
fn sky_basis(p: [f64; 3]) -> ([f64; 3], [f64; 3], [f64; 3]) {
    let d = [p[0] - SUN[0], p[1] - SUN[1], p[2] - SUN[2]];
    let r = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    let n = [d[0] / r, d[1] / r, d[2] / r];
    let up = [0.0, 0.0, 1.0];
    let e1 = {
        let c = [up[1] * n[2] - up[2] * n[1], up[2] * n[0] - up[0] * n[2], up[0] * n[1] - up[1] * n[0]];
        let m = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
        [c[0] / m, c[1] / m, c[2] / m]
    };
    let e2 = [n[1] * e1[2] - n[2] * e1[1], n[2] * e1[0] - n[0] * e1[2], n[0] * e1[1] - n[1] * e1[0]];
    (n, e1, e2)
}

/// The far end of a sight line from the Sun at tangent-plane offsets (radians) from `n`.
fn sight_line(basis: ([f64; 3], [f64; 3], [f64; 3]), x: f64, y: f64, reach: f64) -> [f64; 3] {
    let (n, e1, e2) = basis;
    let d = [n[0] + x * e1[0] + y * e2[0], n[1] + x * e1[1] + y * e2[1], n[2] + x * e1[2] + y * e2[2]];
    let m = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    [SUN[0] + reach * d[0] / m, SUN[1] + reach * d[1] / m, SUN[2] + reach * d[2] / m]
}

struct Published {
    galaxy: LocalGroupGalaxy,
    /// Distance (pc) the model is placed at.
    distance: f64,
    /// RC3 isophotal radius at 25 B mag arcsec⁻² (arcmin) and axis ratio there (10^−logR25).
    r25_arcmin: f64,
    axis_ratio: f64,
    /// Absolute V (McConnachie 2012; Andromeda from RC3 V_T and its Galactic A_V) and B−V
    /// (RC3 (B−V)_T less the Galactic reddening A_g/4.1), both with the galaxy's own dust.
    absolute_v: f64,
    b_minus_v: f64,
    /// Total V corrected for Galactic extinction (RC3 B_T − (B−V)_T − A_g × 3.1/4.1), which the
    /// model's light is set to: it comes back only if its internal attenuation is right.
    rc3_v: f64,
}

const PUBLISHED: [Published; 4] = [
    Published { galaxy: LocalGroupGalaxy::LargeMagellanicCloud, distance: 49_590.0, r25_arcmin: 322.8, axis_ratio: 0.85, absolute_v: -18.1, b_minus_v: 0.44, rc3_v: 0.196 },
    Published { galaxy: LocalGroupGalaxy::SmallMagellanicCloud, distance: 62_440.0, r25_arcmin: 158.1, axis_ratio: 0.59, absolute_v: -16.8, b_minus_v: 0.41, rc3_v: 2.114 },
    Published { galaxy: LocalGroupGalaxy::Andromeda, distance: 761_000.0, r25_arcmin: 95.3, axis_ratio: 0.32, absolute_v: -21.2, b_minus_v: 0.84, rc3_v: 3.190 },
    Published { galaxy: LocalGroupGalaxy::Triangulum, distance: 809_000.0, r25_arcmin: 35.4, axis_ratio: 0.59, absolute_v: -18.8, b_minus_v: 0.50, rc3_v: 5.576 },
];

fn centre_of(medium: &Medium, galaxy: LocalGroupGalaxy) -> [f64; 3] {
    medium.local_group().catalogue().iter().find(|g| g.modelled == Some(galaxy)).unwrap().position_pc
}

#[test]
fn the_four_galaxies_have_their_published_brightness_colour_and_size() {
    let medium = Medium::new(42);
    let lg = medium.local_group();
    let mut failures = Vec::new();
    let mut check = |ok: bool, what: String| {
        eprintln!("{what}");
        if !ok {
            failures.push(what);
        }
    };
    for p in PUBLISHED {
        let basis = sky_basis(centre_of(&medium, p.galaxy));
        let reach = 3.0 * p.distance;
        // Integrated light over ±1.6 R25, at offsets half·u³ with u uniform: a uniform 31 × 31 grid
        // is 2 kpc coarse at Andromeda, whose inclined disc and bulge are thinner than that, and read
        // it 0.3 mag too bright. This one is within 0.001 mag of 124 × 124.
        let (n, half) = (31, 1.6 * (p.r25_arcmin / 60.0).to_radians());
        let offset = |i: usize| {
            let u = -1.0 + (i as f64 + 0.5) * 2.0 / n as f64;
            (half * u * u * u, 3.0 * half * u * u * 2.0 / n as f64)
        };
        let (mut b, mut v) = (0.0, 0.0);
        let mut raw = [0.0; 3];
        let mut att = [0.0; 3];
        for i in 0..n {
            for j in 0..n {
                let ((x, dx), (y, dy)) = (offset(i), offset(j));
                let pixel = dx * dy * p.distance * p.distance;
                let column = lg.column(SUN, sight_line(basis, x, y, reach));
                for k in 0..3 { raw[k] += column.starlight[k] * pixel; att[k] += column.attenuated_starlight[k] * pixel; }
                b += column.attenuated_starlight[1] * pixel;
                v += column.attenuated_starlight[2] * pixel;
            }
        }
        let (absolute_v, colour) = (-2.5 * v.log10(), -2.5 * (b / v).log10());
        eprintln!("{:?} internal attenuation U B V: {:?}", p.galaxy, (0..3).map(|k| 2.5 * (raw[k] / att[k]).log10()).collect::<Vec<_>>());
        let apparent_v = absolute_v + 5.0 * p.distance.log10() - 5.0;
        check((apparent_v - p.rc3_v).abs() < 0.01, format!("{:?}: V {apparent_v} against RC3's {}", p.galaxy, p.rc3_v));
        check((absolute_v - p.absolute_v).abs() < 0.35, format!("{:?}: M_V {absolute_v} against {}", p.galaxy, p.absolute_v));
        check((colour - p.b_minus_v).abs() < 0.12, format!("{:?}: B−V {colour} against {}", p.galaxy, p.b_minus_v));
        // The 25 B mag arcsec⁻² isophote: its largest and smallest radius over 24 directions.
        let isophote = |angle: f64| {
            let (c, s) = (angle.cos(), angle.sin());
            let bright = |r: f64| lg.column(SUN, sight_line(basis, r * c, r * s, reach)).surface_brightness(gx_galaxy::extinction::Band::LandoltB) < 25.0;
            let (mut lo, mut hi) = (0.0, 4.0 * (p.r25_arcmin / 60.0).to_radians());
            for _ in 0..16 {
                let mid = 0.5 * (lo + hi);
                if bright(mid) { lo = mid } else { hi = mid }
            }
            lo.to_degrees() * 60.0
        };
        let radii: Vec<f64> = (0..24).map(|k| isophote(std::f64::consts::PI * k as f64 / 24.0)).collect();
        let (major, minor) = (radii.iter().cloned().fold(0.0, f64::max), radii.iter().cloned().fold(f64::INFINITY, f64::min));
        check((major / p.r25_arcmin - 1.0).abs() < 0.25, format!("{:?}: R25 {major}′ against {}′", p.galaxy, p.r25_arcmin));
        check((minor / major - p.axis_ratio).abs() < 0.15, format!("{:?}: b/a {} against {}", p.galaxy, minor / major, p.axis_ratio));
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

#[test]
fn the_magellanic_clouds_hold_their_measured_gas_and_dust() {
    // Hydrogen masses: atomic from Brüns et al. 2005 at the model's distances, molecular from
    // Fukui et al. 2008 (LMC) and Leroy et al. 2007 (SMC); dust from Gordon et al. 2014 (HERITAGE).
    let medium = Medium::new(42);
    let lg = medium.local_group();
    for (galaxy, distance, extent, atomic, molecular, dust) in [
        (LocalGroupGalaxy::LargeMagellanicCloud, 49_590.0, 12_000.0, 4.34e8, 5.0e7, 7.3e5),
        (LocalGroupGalaxy::SmallMagellanicCloud, 62_440.0, 8_000.0, 4.35e8, 3.0e7, 8.3e4),
    ] {
        let basis = sky_basis(centre_of(&medium, galaxy));
        let (n, half) = (41, extent / distance);
        let pixel_cm2 = (2.0 * half / n as f64).powi(2) * (distance * PC_CM).powi(2);
        let mut sum = [0.0; 3];
        for i in 0..n {
            for j in 0..n {
                let (x, y) = (-half + (i as f64 + 0.5) * 2.0 * half / n as f64, -half + (j as f64 + 0.5) * 2.0 * half / n as f64);
                let gas = lg.column(SUN, sight_line(basis, x, y, 3.0 * distance)).galaxies;
                sum = [sum[0] + gas.atomic, sum[1] + gas.molecular, sum[2] + gas.dust];
            }
        }
        let got = [sum[0] * pixel_cm2 / HYDROGEN_PER_SOLAR_MASS, sum[1] * pixel_cm2 / HYDROGEN_PER_SOLAR_MASS, sum[2] * pixel_cm2 / 1.98847e33];
        for (what, got, want) in [("atomic", got[0], atomic), ("molecular", got[1], molecular), ("dust", got[2], dust)] {
            eprintln!("{galaxy:?} {what}: {got:e} M☉ against {want:e}");
            assert!((got / want - 1.0).abs() < 0.08, "{galaxy:?} {what}: {got:e} M☉ against {want:e}");
        }
    }
}

#[test]
fn the_lmc_bar_and_disc_point_different_ways_and_discs_redden_inwards() {
    let medium = Medium::new(42);
    let lg = medium.local_group();
    // The LMC's bar lies at PA ≈ 120° (de Vaucouleurs & Freeman 1972) and its outer star counts at
    // PA 189° (van der Marel 2001): about 70° apart on the sky.
    let basis = sky_basis(centre_of(&medium, LocalGroupGalaxy::LargeMagellanicCloud));
    let brightest_angle = |r_pc: f64| {
        let r = r_pc / 49_590.0;
        (0..90)
            .map(|k| std::f64::consts::PI * k as f64 / 90.0)
            .max_by(|&a, &b| {
                let sb = |t: f64| lg.column(SUN, sight_line(basis, r * t.cos(), r * t.sin(), 150_000.0)).attenuated_starlight[2];
                sb(a).total_cmp(&sb(b))
            })
            .unwrap()
            .to_degrees()
    };
    let (bar, disc) = (brightest_angle(700.0), brightest_angle(4500.0));
    let apart = ((bar - disc).rem_euclid(180.0)).min((disc - bar).rem_euclid(180.0));
    assert!((apart - 69.0).abs() < 25.0, "bar at {bar}°, outer disc at {disc}°");
    // Discs are bluer outside (de Jong 1996): B−V of Triangulum's light near its centre against 2 R25/3 out.
    let basis = sky_basis(centre_of(&medium, LocalGroupGalaxy::Triangulum));
    let colour = |r: f64| {
        let c = lg.column(SUN, sight_line(basis, r, 0.0, 2_400_000.0));
        -2.5 * (c.starlight[1] / c.starlight[2]).log10()
    };
    let r25 = (35.4f64 / 60.0).to_radians();
    assert!(colour(0.15 * r25) > colour(0.67 * r25) + 0.03, "inner {} outer {}", colour(0.15 * r25), colour(0.67 * r25));
}

#[test]
fn h_ii_regions_are_seeded_and_30_doradus_outshines_them() {
    let (a, b) = (Medium::new(42), Medium::new(7_000_001));
    let basis = sky_basis(centre_of(&a, LocalGroupGalaxy::LargeMagellanicCloud));
    let h_alpha = |m: &Medium, x: f64, y: f64| m.local_group().column(SUN, sight_line(basis, x, y, 150_000.0)).h_alpha;
    // Across a grid the seeded regions (tens of pc, so most sight lines miss them) move with the seed.
    let (n, half) = (41, 0.09);
    let (mut differ, mut brightest) = (0, 0.0_f64);
    for i in 0..n {
        for j in 0..n {
            let (x, y) = (-half + (i as f64 + 0.5) * 2.0 * half / n as f64, -half + (j as f64 + 0.5) * 2.0 * half / n as f64);
            let (ha, hb) = (h_alpha(&a, x, y), h_alpha(&b, x, y));
            differ += (ha != hb) as usize;
            brightest = brightest.max(ha);
        }
    }
    assert!(differ >= 10, "seeded H II regions follow the galaxy seed: {differ} sight lines differ");
    // 30 Doradus, at (α, δ) = (84.676°, −69.101°), is the brightest H II region of the Local Group.
    let toward_30_dor = gx_galaxy::medium::equatorial_direction(84.676, -69.101);
    let far = [SUN[0] + 150_000.0 * toward_30_dor[0], SUN[1] + 150_000.0 * toward_30_dor[1], SUN[2] + 150_000.0 * toward_30_dor[2]];
    let at_30_dor = a.local_group().column(SUN, far).h_alpha;
    assert!(at_30_dor > brightest, "30 Doradus {at_30_dor:e} against the grid's brightest {brightest:e}");
    let inside = a.local_group().sample([SUN[0] + 49_590.0 * toward_30_dor[0], SUN[1] + 49_590.0 * toward_30_dor[1], SUN[2] + 49_590.0 * toward_30_dor[2]]);
    assert_eq!(inside.galaxy, Some(LocalGroupGalaxy::LargeMagellanicCloud));
}

#[test]
fn a_local_group_column_is_the_integral_of_its_point_samples() {
    let medium = Medium::new(42);
    let lg = medium.local_group();
    let toward_30_dor = gx_galaxy::medium::equatorial_direction(84.676, -69.101);
    let dor = |d: f64| [SUN[0] + d * toward_30_dor[0], SUN[1] + d * toward_30_dor[1], SUN[2] + d * toward_30_dor[2]];
    let lmc = centre_of(&medium, LocalGroupGalaxy::LargeMagellanicCloud);
    let m31 = centre_of(&medium, LocalGroupGalaxy::Andromeda);
    let lines = [
        (dor(48_500.0), dor(51_000.0)),                                         // through 30 Doradus
        ([lmc[0] - 6000.0, lmc[1] + 2000.0, lmc[2] - 3000.0], [lmc[0] + 6000.0, lmc[1] - 1000.0, lmc[2] + 2500.0]), // across the LMC
        ([m31[0] - 20_000.0, m31[1] + 15_000.0, m31[2]], [m31[0] + 20_000.0, m31[1] - 12_000.0, m31[2] + 3000.0]), // across Andromeda's disc
        (toward(295.07, -57.83, 30_000.0), toward(295.07, -57.83, 80_000.0)), // through the Stream
    ];
    for (from, to) in lines {
        let column = lg.column(from, to);
        let d = [to[0] - from[0], to[1] - from[1], to[2] - from[2]];
        let length = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let steps = 40_000;
        let mut sum = [0.0; 9];
        for k in 0..=steps {
            let t = k as f64 / steps as f64;
            let w = if k == 0 || k == steps { 1.0 } else if k % 2 == 1 { 4.0 } else { 2.0 };
            let s = lg.sample([from[0] + t * d[0], from[1] + t * d[1], from[2] + t * d[2]]);
            let v = [s.galaxies.atomic, s.galaxies.molecular, s.galaxies.ionised, s.galaxies.dust, s.starlight[1], s.starlight[2], s.h_alpha, s.stream.atomic, s.stream.ionised];
            for i in 0..9 {
                sum[i] += w * v[i];
            }
        }
        let h = length / steps as f64 / 3.0;
        let (cm, pc) = (h * PC_CM, h);
        let points = [sum[0] * cm, sum[1] * cm, sum[2] * cm, sum[3] * cm, sum[4] * pc, sum[5] * pc, sum[6] * cm, sum[7] * cm, sum[8] * cm];
        let line = [column.galaxies.atomic, column.galaxies.molecular, column.galaxies.ionised, column.galaxies.dust, column.starlight[1], column.starlight[2], column.h_alpha, column.stream.atomic, column.stream.ionised];
        for (i, (a, b)) in line.iter().zip(points).enumerate() {
            let error = (a - b).abs() / b.abs().max(1e-300);
            assert!(error < 1e-5 || (a.abs() < 1e-30 && b.abs() < 1e-30), "value {i} {from:?}→{to:?}: line {a:e} against points {b:e}");
        }
        for k in 0..3 {
            assert!(column.attenuated_starlight[k] <= column.starlight[k]);
        }
        assert!(column.attenuated_h_alpha <= column.h_alpha);
    }
    // Andromeda's dust reddens: B is dimmed more than V across its disc.
    let c = lg.column(lines[2].0, lines[2].1);
    assert!(c.attenuated_starlight[1] / c.starlight[1] < c.attenuated_starlight[2] / c.starlight[2]);
    assert!(c.internal_reddening > 0.0);
}
