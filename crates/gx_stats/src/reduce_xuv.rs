//! `gx_stats reduce-xuv`: the hand-run reduction of the ROSAT and GALEX maps behind the X-ray and
//! ultraviolet rows (#59; ADR 0003). It downloads the ROSAT soft X-ray background maps (HEALPix)
//! and Murthy 2014's GALEX diffuse maps into the git-ignored `downloads/xray/` and `downloads/uv/`
//! folders, takes the region means of [`crate::non_visible_xuv::PROFILES`], and prints the target
//! rows for `data/published_targets.json`. It never runs in CI; `data/README.md` says how to
//! reproduce them.

use crate::fits;
use crate::non_visible_xuv::{BRIGHT_SOURCE, Map, PROFILES};
use crate::reduce::round_sig;
use crate::reduce_radio::{File, fetch_to, lb};
use gx_core::healpix;
use gx_sky::UltravioletBand;
use gx_sky::xray::XrayBand;
use serde_json::{Value, json};
use std::path::Path;

/// A sky map as (l, b in degrees, value) of its equal-area pixels, `None` where unobserved.
type Pixels = Vec<(f64, f64, Option<f64>)>;

/// ROSAT count rate of two adjacent channels. NESTED HEALPix, N_side 512, Galactic; unobserved
/// pixels have no uncertainty.
fn rosat(root: &Path, channels: [u8; 2]) -> Pixels {
    const NSIDE: u32 = 512;
    let mut sum = vec![Some(0.0); 12 * (NSIDE * NSIDE) as usize];
    for c in channels {
        let name = format!("RASS_SXRB_R{c}.fits");
        let url = format!("https://www.jb.man.ac.uk/research/cosmos/rosat/{name}");
        let path = fetch_to(root, "xray", &File { name: &name, url: &url, bytes: 25_176_960 });
        let hdus = fits::hdus(&path);
        assert_eq!((hdus[1].get("ORDERING"), hdus[1].int("NSIDE")), (Some("NESTED"), i64::from(NSIDE)));
        let (rate, error) = (fits::read_column(&path, &hdus[1], 1), fits::read_column(&path, &hdus[1], 2));
        for (s, (r, e)) in sum.iter_mut().zip(rate.iter().zip(&error)) {
            *s = s.filter(|_| *e > 0.0).map(|s| s + r);
        }
    }
    sum.into_iter()
        .enumerate()
        .map(|(p, v)| {
            let (l, b) = lb(healpix::pix2vec_nest(NSIDE, p as u64));
            (l, b, v)
        })
        .collect()
}

/// Murthy 2014's all-sky diffuse map: a Hammer–Aitoff projection in Galactic coordinates, 0.1°
/// pixels of equal area, unobserved ones at 1 or below.
fn galex(root: &Path, band: UltravioletBand) -> Pixels {
    let tag = match band {
        UltravioletBand::Fuv => "fuv",
        UltravioletBand::Nuv => "nuv",
    };
    let name = format!("hlsp_uv-bkgd_galex_map_allsky_{tag}_v1_skymap.fits");
    let url = format!("https://archive.stsci.edu/missions/hlsp/uv-bkgd/aitoff/{name}");
    let path = fetch_to(root, "uv", &File { name: &name, url: &url, bytes: 51_848_640 });
    let hdus = fits::hdus(&path);
    let map = &hdus[0];
    let (nx, ny) = (map.int("NAXIS1") as usize, map.int("NAXIS2") as usize);
    let key = |k: &str| map.get(k).unwrap().parse::<f64>().unwrap();
    assert_eq!(map.get("CTYPE1"), Some("GLON-AIT"));
    let (x0, y0, dx, dy) = (key("CRPIX1"), key("CRPIX2"), key("CDELT1"), key("CDELT2"));
    let values = fits::read_f32(&path, map, 0, nx * ny);
    (0..nx * ny)
        .filter_map(|p| {
            let (x, y) = (((p % nx) as f64 + 1.0 - x0) * dx, ((p / nx) as f64 + 1.0 - y0) * dy);
            let (l, b) = aitoff(x, y)?;
            let v = f64::from(values[p]);
            Some((l, b, (v.is_finite() && v > 1.0).then_some(v)))
        })
        .collect()
}

/// Galactic (l, b) of a Hammer–Aitoff position, all in degrees, or `None` outside the sky
/// (Calabretta & Greisen 2002, A&A 395, 1077, §5.2.4).
fn aitoff(x: f64, y: f64) -> Option<(f64, f64)> {
    let (x, y) = (x.to_radians(), y.to_radians());
    let square = 1.0 - (x / 4.0).powi(2) - (y / 2.0).powi(2);
    if square < 0.5 {
        return None;
    }
    let z = square.sqrt();
    Some((2.0 * (z * x / 2.0).atan2(2.0 * square - 1.0).to_degrees(), (y * z).clamp(-1.0, 1.0).asin().to_degrees()))
}

pub fn run(root: &Path) {
    let mut rows: Vec<Value> = Vec::new();
    let mut loaded: Option<(Map, Pixels)> = None;
    for p in &PROFILES {
        if loaded.as_ref().is_none_or(|(m, _)| *m != p.map) {
            let pixels = match p.map {
                Map::Rosat(XrayBand::Soft025) => rosat(root, [1, 2]),
                Map::Rosat(XrayBand::Soft075) => rosat(root, [4, 5]),
                Map::Rosat(XrayBand::Soft15) => rosat(root, [6, 7]),
                Map::Rosat(XrayBand::Hard) => unreachable!("ROSAT does not reach 2–10 keV"),
                Map::Galex(band) => galex(root, band),
            };
            loaded = Some((p.map, pixels));
        }
        let inside: Vec<Option<f64>> = loaded.as_ref().unwrap().1.iter().filter(|(l, b, _)| p.region.contains(*l, *b)).map(|x| x.2).collect();
        let mut seen: Vec<f64> = inside.iter().flatten().copied().collect();
        let coverage = seen.len() as f64 / inside.len() as f64;
        assert!(coverage > 0.45, "{} is only {:.0}% covered", p.key, 100.0 * coverage);
        let uncut = seen.iter().sum::<f64>() / seen.len() as f64;
        if matches!(p.map, Map::Rosat(_)) {
            seen.sort_by(f64::total_cmp);
            let median = seen[seen.len() / 2];
            seen.retain(|v| *v < BRIGHT_SOURCE * median);
        }
        // Foreground left in the map, and its error.
        let (foreground, error) = match p.map {
            // Uprety et al. 2016 Table 4: heliospheric charge exchange averaged over the survey.
            Map::Rosat(XrayBand::Soft025) => (168.0, 57.0),
            Map::Rosat(XrayBand::Soft075) => (9.0, 9.2),
            Map::Rosat(_) => (0.0, 0.0),
            // Murthy 2014's default error of one visit's foreground.
            Map::Galex(_) => (0.0, 50.0),
        };
        let uncut = round_sig(uncut - foreground);
        let value = round_sig(seen.iter().sum::<f64>() / seen.len() as f64 - foreground);
        let half = (0.3 * value).hypot(error);
        eprintln!("{}: {value} ({uncut} with its brightest pixels; {:.0}% covered)", p.key, 100.0 * coverage);
        let (citation, note) = match p.map {
            Map::Rosat(_) => (
                "Snowden et al. 1997, ApJ 485, 125 (ROSAT All-Sky Survey diffuse background); HEALPix version of Planck Collaboration XXV 2016, A&A 594, A25, from the Jodrell Bank CMB group; charge exchange from Uprety et al. 2016, ApJ 829, 83, Table 4".to_string(),
                format!("Mean over the region's observed pixels ({:.0}%), leaving out those over 10 times the median (single bright X-ray sources), as in the model, less {foreground:.0} for charge exchange in the heliosphere; {uncut} without that cut; reduced by gx_stats reduce-xuv (data/README.md). Range ±30% (model choice) and the charge exchange's error in quadrature.", 100.0 * coverage),
            ),
            Map::Galex(_) => (
                "Murthy 2014, ApJS 213, 32 (GALEX diffuse background; MAST HLSP uv-bkgd)".to_string(),
                format!("Mean over the region's observed pixels ({:.0}%), stars masked and airglow and zodiacal light subtracted by the author; reduced by gx_stats reduce-xuv (data/README.md). Range ±30% (model choice) and the foreground's 50 in quadrature.", 100.0 * coverage),
            ),
        };
        rows.push(json!({"key": p.key, "label": p.label, "value": value, "accepted": [round_sig(value - half), round_sig(value + half)], "citation": citation, "note": note}));
    }
    println!("{}", serde_json::to_string_pretty(&rows).unwrap());
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_aitoff_map_covers_the_sky_in_equal_areas() {
        let (l, b) = aitoff(0.0, 0.0).unwrap();
        assert!(l.abs() < 1e-9 && b.abs() < 1e-9);
        // The poles lie √2 rad from the centre and l = 180° 2√2 rad.
        let (_, b) = aitoff(0.0, 2f64.sqrt().to_degrees() - 1e-4).unwrap();
        assert!(b > 89.0, "{b}");
        let (l, _) = aitoff(-(8f64.sqrt()).to_degrees() + 1e-4, 0.0).unwrap();
        assert!(l < -179.0, "{l}");
        // Pixels of 1° hold the sky's 41 253 square degrees.
        let pixels = (-180..180).flat_map(|x| (-90..90).map(move |y| aitoff(f64::from(x) + 0.5, f64::from(y) + 0.5))).flatten().count();
        assert!((pixels as f64 / 41_253.0 - 1.0).abs() < 0.005, "{pixels}");
    }
}
