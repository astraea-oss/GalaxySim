//! HEALPix pixelisation in the NESTED scheme (Górski et al. 2005, ApJ 622, 759), enough to look up
//! the pixel of a direction and the centre of a pixel. Basic `f64` arithmetic and `libm` only, so a
//! lookup is canonical (ADR 0005).
//!
//! Directions are `(z, φ)`: `z = cos θ` (sine of latitude) and `φ` the longitude in radians.

use libm::{atan2, fmod, sqrt};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// Number of pixels on the sphere at resolution `nside`.
pub const fn pixel_count(nside: u32) -> u64 {
    12 * nside as u64 * nside as u64
}

/// Solid angle (sr) of one pixel at resolution `nside`.
pub fn pixel_area(nside: u32) -> f64 {
    4.0 * PI / pixel_count(nside) as f64
}

fn spread_bits(v: u32) -> u64 {
    let mut x = v as u64 & 0xffff_ffff;
    x = (x | (x << 16)) & 0x0000_ffff_0000_ffff;
    x = (x | (x << 8)) & 0x00ff_00ff_00ff_00ff;
    x = (x | (x << 4)) & 0x0f0f_0f0f_0f0f_0f0f;
    x = (x | (x << 2)) & 0x3333_3333_3333_3333;
    (x | (x << 1)) & 0x5555_5555_5555_5555
}

fn compress_bits(v: u64) -> u32 {
    let mut x = v & 0x5555_5555_5555_5555;
    x = (x | (x >> 1)) & 0x3333_3333_3333_3333;
    x = (x | (x >> 2)) & 0x0f0f_0f0f_0f0f_0f0f;
    x = (x | (x >> 4)) & 0x00ff_00ff_00ff_00ff;
    x = (x | (x >> 8)) & 0x0000_ffff_0000_ffff;
    ((x | (x >> 16)) & 0xffff_ffff) as u32
}

/// NESTED pixel index of the direction `(z, φ)` at resolution `nside` (a power of two).
pub fn ang2pix_nest(nside: u32, z: f64, phi: f64) -> u64 {
    debug_assert!(nside.is_power_of_two());
    let n = nside as i64;
    let z = z.clamp(-1.0, 1.0);
    let za = z.abs();
    let mut tt = fmod(phi, TAU);
    if tt < 0.0 {
        tt += TAU;
    }
    let tt = tt / FRAC_PI_2; // in [0, 4)
    let (face, ix, iy) = if za <= 2.0 / 3.0 {
        let temp1 = n as f64 * (0.5 + tt);
        let temp2 = n as f64 * z * 0.75;
        let jp = (temp1 - temp2) as i64;
        let jm = (temp1 + temp2) as i64;
        let ifp = jp / n;
        let ifm = jm / n;
        let face = if ifp == ifm { ifp | 4 } else if ifp < ifm { ifp } else { ifm + 8 };
        (face, jm & (n - 1), n - (jp & (n - 1)) - 1)
    } else {
        let ntt = (tt as i64).min(3);
        let tp = tt - ntt as f64;
        let tmp = n as f64 * sqrt(3.0 * (1.0 - za));
        let jp = ((tp * tmp) as i64).min(n - 1);
        let jm = (((1.0 - tp) * tmp) as i64).min(n - 1);
        if z >= 0.0 { (ntt, n - jm - 1, n - jp - 1) } else { (ntt + 8, jp, jm) }
    };
    face as u64 * (n * n) as u64 + spread_bits(ix as u32) + (spread_bits(iy as u32) << 1)
}

/// Centre `(z, φ)` of NESTED pixel `pix` at resolution `nside`, with `φ` in `[0, 2π)`.
pub fn pix2ang_nest(nside: u32, pix: u64) -> (f64, f64) {
    const JRLL: [i64; 12] = [2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4];
    const JPLL: [i64; 12] = [1, 3, 5, 7, 0, 2, 4, 6, 1, 3, 5, 7];
    let n = nside as i64;
    let npface = (n * n) as u64;
    let face = (pix / npface) as usize;
    let ipf = pix % npface;
    let ix = compress_bits(ipf) as i64;
    let iy = compress_bits(ipf >> 1) as i64;
    let jr = JRLL[face] * n - ix - iy - 1;
    let fact2 = 4.0 / pixel_count(nside) as f64;
    let (nr, z, kshift) = if jr < n {
        (jr, 1.0 - (jr * jr) as f64 * fact2, 0)
    } else if jr > 3 * n {
        let nr = 4 * n - jr;
        (nr, (nr * nr) as f64 * fact2 - 1.0, 0)
    } else {
        (n, (2 * n - jr) as f64 * 2.0 * n as f64 * fact2, (jr - n) & 1)
    };
    let mut jp = (JPLL[face] * nr + ix - iy + 1 + kshift) / 2;
    if jp > 4 * n {
        jp -= 4 * n;
    }
    if jp < 1 {
        jp += 4 * n;
    }
    (z, (jp as f64 - (kshift + 1) as f64 * 0.5) * (FRAC_PI_2 / nr as f64))
}

/// NESTED pixel of the (not necessarily unit) direction vector `v`.
pub fn vec2pix_nest(nside: u32, v: [f64; 3]) -> u64 {
    let r = sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    ang2pix_nest(nside, v[2] / r, atan2(v[1], v[0]))
}

/// Unit vector toward the centre of NESTED pixel `pix`.
pub fn pix2vec_nest(nside: u32, pix: u64) -> [f64; 3] {
    let (z, phi) = pix2ang_nest(nside, pix);
    let s = sqrt((1.0 - z * z).max(0.0));
    [s * libm::cos(phi), s * libm::sin(phi), z]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_pixel_centre_maps_back_to_its_pixel() {
        for nside in [1, 2, 16, 64] {
            for pix in 0..pixel_count(nside) {
                let (z, phi) = pix2ang_nest(nside, pix);
                assert_eq!(ang2pix_nest(nside, z, phi), pix, "nside {nside} pixel {pix}");
            }
        }
    }

    #[test]
    fn reference_pixels_match_healpy() {
        // healpy.ang2pix(nside, theta, phi, nest=True) reference values.
        assert_eq!(ang2pix_nest(1, 1.0, 0.0), 0); // north pole, face 0
        assert_eq!(ang2pix_nest(1, -1.0, 0.0), 8); // south pole, face 8
        assert_eq!(ang2pix_nest(1, 0.0, 0.0), 4); // equator at φ = 0, face 4
        assert_eq!(ang2pix_nest(1, 0.0, PI), 6);
        // Fine resolution: the eight pixels touching the north pole at nside 256 are the last of each
        // polar face's sub-pixels, n² − 1.
        let nside = 256;
        let last = (nside as u64 * nside as u64) - 1;
        for face in 0..4u64 {
            let phi = (face as f64 + 0.5) * FRAC_PI_2;
            assert_eq!(ang2pix_nest(nside, 0.999_999_9, phi), face * (last + 1) + last);
        }
    }

    #[test]
    fn pixels_have_equal_area_in_a_uniform_sample() {
        let nside = 2;
        let mut counts = vec![0u32; pixel_count(nside) as usize];
        let n = 480_000;
        for k in 0..n {
            // Fibonacci lattice: uniform on the sphere.
            let z = 1.0 - (2.0 * k as f64 + 1.0) / n as f64;
            let phi = k as f64 * PI * (3.0 - sqrt(5.0));
            counts[ang2pix_nest(nside, z, phi) as usize] += 1;
        }
        let expected = n as f64 / counts.len() as f64;
        for c in counts {
            assert!((c as f64 / expected - 1.0).abs() < 0.01, "{c} vs {expected}");
        }
    }
}
