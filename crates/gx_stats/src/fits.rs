//! A minimal FITS reader for the catalogue reduction: header cards, IMAGE extensions of big-endian
//! `f32`, and single-column `E` (f32) binary tables. Enough for the Edenhofer 2024 HEALPix maps; no
//! general FITS support is intended.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::path::Path;

const BLOCK: u64 = 2880;

/// One header–data unit: its keywords (values with quotes and comments stripped) and where its data lie.
#[derive(Debug, Clone)]
pub struct Hdu {
    pub keys: BTreeMap<String, String>,
    pub data_offset: u64,
    pub data_len: u64,
}

impl Hdu {
    pub fn get(&self, key: &str) -> Option<&str> {
        self.keys.get(key).map(String::as_str)
    }

    pub fn int(&self, key: &str) -> i64 {
        self.get(key).and_then(|v| v.parse().ok()).unwrap_or_else(|| panic!("FITS keyword {key} missing or not an integer"))
    }

    pub fn name(&self) -> &str {
        self.get("EXTNAME").unwrap_or("")
    }
}

fn parse_value(raw: &str) -> String {
    let raw = raw.trim_start();
    if let Some(rest) = raw.strip_prefix('\'') {
        // Quoted string: '' is an escaped quote; the string ends at the first lone quote.
        let mut out = String::new();
        let mut chars = rest.chars().peekable();
        while let Some(c) = chars.next() {
            if c == '\'' {
                if chars.peek() == Some(&'\'') {
                    out.push('\'');
                    chars.next();
                } else {
                    break;
                }
            } else {
                out.push(c);
            }
        }
        out.trim_end().to_string()
    } else {
        raw.split('/').next().unwrap_or("").trim().to_string()
    }
}

/// Every HDU in the file, in order.
pub fn hdus(path: &Path) -> Vec<Hdu> {
    let mut file = BufReader::new(File::open(path).unwrap_or_else(|e| panic!("open {}: {e}", path.display())));
    let size = std::fs::metadata(path).unwrap().len();
    let mut offset = 0u64;
    let mut out = Vec::new();
    while offset + BLOCK <= size {
        file.seek(SeekFrom::Start(offset)).unwrap();
        let mut keys = BTreeMap::new();
        let mut ended = false;
        while !ended {
            let mut block = [0u8; BLOCK as usize];
            file.read_exact(&mut block).expect("truncated FITS header");
            offset += BLOCK;
            for card in block.chunks(80) {
                let card = String::from_utf8_lossy(card);
                let key = card[..8].trim().to_string();
                if key == "END" {
                    ended = true;
                    break;
                }
                if &card[8..10] == "= " {
                    keys.insert(key, parse_value(&card[10..]));
                }
            }
        }
        let naxis = keys.get("NAXIS").and_then(|v| v.parse::<i64>().ok()).unwrap_or(0);
        let mut len = 0u64;
        if naxis > 0 {
            len = (keys["BITPIX"].parse::<i64>().unwrap().unsigned_abs()) / 8;
            for i in 1..=naxis {
                len *= keys[&format!("NAXIS{i}")].parse::<u64>().unwrap();
            }
        }
        len += keys.get("PCOUNT").and_then(|v| v.parse::<u64>().ok()).unwrap_or(0);
        out.push(Hdu { keys, data_offset: offset, data_len: len });
        offset += len.div_ceil(BLOCK) * BLOCK;
    }
    out
}

/// The HDU called `name` (EXTNAME).
pub fn find<'a>(hdus: &'a [Hdu], name: &str) -> &'a Hdu {
    hdus.iter().find(|h| h.name() == name).unwrap_or_else(|| panic!("FITS extension {name:?} not found"))
}

/// `count` big-endian `f32` values starting `skip` values into the HDU's data.
pub fn read_f32(path: &Path, hdu: &Hdu, skip: u64, count: usize) -> Vec<f32> {
    assert!((skip + count as u64) * 4 <= hdu.data_len, "read past the end of {}", hdu.name());
    let mut file = File::open(path).unwrap();
    file.seek(SeekFrom::Start(hdu.data_offset + skip * 4)).unwrap();
    let mut out = Vec::with_capacity(count);
    let mut buf = vec![0u8; 1 << 22];
    let mut remaining = count * 4;
    while remaining > 0 {
        let n = remaining.min(buf.len());
        file.read_exact(&mut buf[..n]).expect("truncated FITS data");
        out.extend(buf[..n].chunks_exact(4).map(|b| f32::from_be_bytes([b[0], b[1], b[2], b[3]])));
        remaining -= n;
    }
    out
}

/// Every value of binary-table column `column` (1-based) as `f64`, rows in order and each row's
/// repeat count flattened: formats E (f32), D (f64), K (i64) and J (i32), with any repeat count.
pub fn read_column(path: &Path, hdu: &Hdu, column: usize) -> Vec<f64> {
    let width = |form: &str| -> (usize, char) {
        let code = form.trim().chars().last().expect("TFORM");
        let repeat: usize = form.trim()[..form.trim().len() - 1].parse().unwrap_or(1);
        (repeat, code)
    };
    let size = |code: char| match code {
        'E' | 'J' => 4,
        'D' | 'K' => 8,
        'I' => 2,
        'B' | 'L' | 'A' => 1,
        other => panic!("unsupported TFORM code {other}"),
    };
    let fields = hdu.int("TFIELDS") as usize;
    let mut offset = 0;
    let mut target = None;
    for k in 1..=fields {
        let (repeat, code) = width(hdu.get(&format!("TFORM{k}")).expect("TFORM"));
        if k == column {
            target = Some((offset, repeat, code));
        }
        offset += repeat * size(code);
    }
    let row = hdu.int("NAXIS1") as usize;
    assert_eq!(offset, row, "row width of {}", hdu.name());
    let rows = hdu.int("NAXIS2") as usize;
    let (start, repeat, code) = target.expect("column exists");
    let mut file = BufReader::with_capacity(1 << 22, File::open(path).unwrap());
    file.seek(SeekFrom::Start(hdu.data_offset)).unwrap();
    let mut out = Vec::with_capacity(rows * repeat);
    let mut buf = vec![0u8; row];
    for _ in 0..rows {
        file.read_exact(&mut buf).expect("truncated FITS table");
        for v in buf[start..start + repeat * size(code)].chunks_exact(size(code)) {
            out.push(match code {
                'E' => f64::from(f32::from_be_bytes(v.try_into().unwrap())),
                'D' => f64::from_be_bytes(v.try_into().unwrap()),
                'K' => i64::from_be_bytes(v.try_into().unwrap()) as f64,
                'J' => f64::from(i32::from_be_bytes(v.try_into().unwrap())),
                'I' => f64::from(i16::from_be_bytes(v.try_into().unwrap())),
                _ => f64::from(v[0]),
            });
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_lose_quotes_and_comments() {
        assert_eq!(parse_value(" 'MEAN    '           / extension name"), "MEAN");
        assert_eq!(parse_value("                  -32 / array data type"), "-32");
        assert_eq!(parse_value("'it''s'"), "it's");
    }

    #[test]
    fn a_written_image_reads_back() {
        let dir = std::env::temp_dir().join(format!("gx_fits_test_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("t.fits");
        let card = |s: &str| format!("{s:<80}");
        let mut header = String::new();
        for c in ["SIMPLE  =                    T", "BITPIX  =                    8", "NAXIS   =                    0", "END"] {
            header += &card(c);
        }
        let mut bytes = header.into_bytes();
        bytes.resize(2880, b' ');
        let mut ext = String::new();
        for c in [
            "XTENSION= 'IMAGE   '",
            "BITPIX  =                  -32",
            "NAXIS   =                    2",
            "NAXIS1  =                    3",
            "NAXIS2  =                    2",
            "EXTNAME = 'MEAN    '",
            "END",
        ] {
            ext += &card(c);
        }
        let mut ext = ext.into_bytes();
        ext.resize(2880, b' ');
        bytes.extend(ext);
        for v in [1.0f32, 2.0, 3.0, 4.0, 5.0, 6.5] {
            bytes.extend(v.to_be_bytes());
        }
        bytes.resize(2880 * 3, 0);
        std::fs::write(&path, bytes).unwrap();
        let hdus = hdus(&path);
        assert_eq!(hdus.len(), 2);
        let mean = find(&hdus, "MEAN");
        assert_eq!((mean.int("NAXIS1"), mean.int("NAXIS2")), (3, 2));
        assert_eq!(read_f32(&path, mean, 2, 4), vec![3.0, 4.0, 5.0, 6.5]);
        std::fs::remove_dir_all(dir).unwrap();
    }
}
