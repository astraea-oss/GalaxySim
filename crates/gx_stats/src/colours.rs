//! `gx_stats prepare-colours DIR`: reduce the MIST v1.2 bolometric-correction tables to the small
//! colour table the sky bake embeds (`data/mist_colours.bin.gz`, see data/README.md).
//!
//! DIR holds the extracted `UBVRIplus` and `SDSSugriz` archives from
//! <https://mist.science/BC_tables/v1/>. Only A_V = 0 rows are kept: the medium supplies extinction.
use flate2::{Compression, write::GzEncoder};
use std::{io::Write, path::Path};

/// Metallicity files kept, and the band columns read from each archive (1-based, as in the headers).
const METALLICITIES: [(&str, f64); 6] =
    [("m200", -2.0), ("m150", -1.5), ("m100", -1.0), ("m050", -0.5), ("p000", 0.0), ("p050", 0.5)];
/// Bessell U B V R I and 2MASS J H Ks (Vega).
const UBVRI_COLUMNS: [usize; 8] = [6, 7, 8, 9, 10, 11, 12, 13];
/// SDSS u g r i z (AB).
const SDSS_COLUMNS: [usize; 5] = [6, 7, 8, 9, 10];
/// Hotter rows only matter for central stars of planetary nebulae, which the bake does not draw.
const MAX_TEMPERATURE: f64 = 100_000.;

type Rows = Vec<(f64, f64, Vec<f64>)>;

fn read(path: &Path, columns: &[usize]) -> Rows {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    text.lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .filter_map(|l| {
            let v: Vec<f64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
            (v[3] == 0. && v[0] <= MAX_TEMPERATURE).then(|| (v[0], v[1], columns.iter().map(|&c| v[c - 1]).collect()))
        })
        .collect()
}

fn axis(rows: &Rows, pick: impl Fn(&(f64, f64, Vec<f64>)) -> f64) -> Vec<f64> {
    let mut a: Vec<f64> = rows.iter().map(pick).collect();
    a.sort_by(f64::total_cmp);
    a.dedup();
    a
}

/// The GALEX columns, FUV and NUV (AB).
const GALEX_COLUMNS: [usize; 2] = [6, 7];

/// `gx_stats prepare-ultraviolet DIR`: `data/mist_ultraviolet.bin.gz` from the extracted `GALEX`
/// archive in DIR, on the same grid and in the same format as the optical table.
pub fn prepare_ultraviolet(dir: &Path) {
    let mut body = Vec::new();
    let mut shape = None;
    for (tag, feh) in METALLICITIES {
        let mut rows = read(&dir.join(format!("feh{tag}.GALEX")), &GALEX_COLUMNS);
        rows.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
        let axes = (axis(&rows, |r| r.0), axis(&rows, |r| r.1));
        assert_eq!(axes.0.len() * axes.1.len(), rows.len(), "complete Teff × log g grid");
        assert_eq!(shape.get_or_insert_with(|| axes.clone()), &axes);
        body.extend_from_slice(&feh.to_le_bytes());
        for bc in rows.iter().flat_map(|r| &r.2) {
            body.extend_from_slice(&(*bc as f32).to_le_bytes());
        }
    }
    write("data/mist_ultraviolet.bin.gz", shape.unwrap(), GALEX_COLUMNS.len(), &body);
}

fn write(name: &str, (teff, logg): (Vec<f64>, Vec<f64>), bands: usize, body: &[u8]) {
    let mut out = b"GXBC0001".to_vec();
    for n in [METALLICITIES.len(), teff.len(), logg.len(), bands] {
        out.extend_from_slice(&(n as u32).to_le_bytes());
    }
    for v in teff.iter().chain(&logg) {
        out.extend_from_slice(&v.to_le_bytes());
    }
    out.extend_from_slice(body);
    let path = crate::root().join(name);
    let mut gz = GzEncoder::new(Vec::new(), Compression::best());
    gz.write_all(&out).unwrap();
    std::fs::write(&path, gz.finish().unwrap()).unwrap();
    eprintln!("wrote {} ({} Teff × {} log g × {} [Fe/H])", path.display(), teff.len(), logg.len(), METALLICITIES.len());
}

pub fn prepare(dir: &Path) {
    let mut body = Vec::new();
    let mut shape = None;
    for (tag, feh) in METALLICITIES {
        let ubv = read(&dir.join(format!("ubv/feh{tag}.UBVRIplus")), &UBVRI_COLUMNS);
        let sdss = read(&dir.join(format!("sdss/feh{tag}.SDSSugriz")), &SDSS_COLUMNS);
        assert_eq!(ubv.len(), sdss.len());
        let (teff, logg) = (axis(&ubv, |r| r.0), axis(&ubv, |r| r.1));
        assert_eq!(teff.len() * logg.len(), ubv.len(), "complete Teff × log g grid");
        shape.get_or_insert_with(|| (teff.clone(), logg.clone()));
        assert_eq!(shape.as_ref().unwrap(), &(teff, logg));
        let mut rows: Vec<_> = ubv.into_iter().zip(sdss).collect();
        rows.sort_by(|a, b| a.0.0.total_cmp(&b.0.0).then(a.0.1.total_cmp(&b.0.1)));
        body.extend_from_slice(&feh.to_le_bytes());
        for (u, s) in rows {
            assert_eq!((u.0, u.1), (s.0, s.1));
            for bc in u.2.iter().chain(&s.2) {
                body.extend_from_slice(&(*bc as f32).to_le_bytes());
            }
        }
    }
    write("data/mist_colours.bin.gz", shape.unwrap(), UBVRI_COLUMNS.len() + SDSS_COLUMNS.len(), &body);
}
