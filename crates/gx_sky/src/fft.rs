//! A small three-dimensional complex FFT for the starlight grid: radix-2 on every axis, values
//! stored as f32 pairs and transformed in f64, lines spread over the bake's worker threads.
use crate::WORKERS;

pub(crate) type Complex = [f32; 2];
const BLOCK: usize = 16;

struct Plan {
    n: usize,
    cos: Vec<f64>,
    sin: Vec<f64>,
    reverse: Vec<usize>,
}

impl Plan {
    fn new(n: usize) -> Plan {
        assert!(n.is_power_of_two() && n >= 1);
        let bits = n.trailing_zeros();
        let reverse = (0..n).map(|i| if n == 1 { 0 } else { i.reverse_bits() >> (usize::BITS - bits) }).collect();
        let (cos, sin) = (0..n / 2).map(|k| {
            let a = -std::f64::consts::TAU * k as f64 / n as f64;
            (a.cos(), a.sin())
        }).unzip();
        Plan { n, cos, sin, reverse }
    }

    /// In-place transform of one line; `inverse` conjugates the twiddles (no 1/n scaling).
    fn run(&self, re: &mut [f64], im: &mut [f64], inverse: bool) {
        let n = self.n;
        for i in 0..n {
            let j = self.reverse[i];
            if j > i {
                re.swap(i, j);
                im.swap(i, j);
            }
        }
        let sign = if inverse { -1. } else { 1. };
        let mut len = 2;
        while len <= n {
            let half = len / 2;
            let stride = n / len;
            for start in (0..n).step_by(len) {
                for k in 0..half {
                    let (c, s) = (self.cos[k * stride], sign * self.sin[k * stride]);
                    let (a, b) = (start + k, start + k + half);
                    let (tr, ti) = (re[b] * c - im[b] * s, re[b] * s + im[b] * c);
                    re[b] = re[a] - tr;
                    im[b] = im[a] - ti;
                    re[a] += tr;
                    im[a] += ti;
                }
            }
            len *= 2;
        }
    }
}

#[derive(Clone, Copy)]
struct Shared(*mut Complex);
unsafe impl Send for Shared {}
unsafe impl Sync for Shared {}

/// Transform `data` laid out as [z][y][x] with `dims` = [nx, ny, nz]. The inverse is scaled by
/// 1/(nx ny nz), so a forward then inverse transform returns the input.
pub(crate) fn fft3(data: &mut [Complex], dims: [usize; 3], inverse: bool) {
    let [nx, ny, nz] = dims;
    assert_eq!(data.len(), nx * ny * nz);
    let strides = [1, nx, nx * ny];
    let scale = if inverse { 1. / data.len() as f64 } else { 1. };
    let ptr = Shared(data.as_mut_ptr());
    for axis in 0..3 {
        let n = dims[axis];
        if n == 1 {
            continue;
        }
        let plan = Plan::new(n);
        let stride = strides[axis];
        // Lines along x are contiguous; along y and z, blocks of adjacent lines (consecutive x)
        // are gathered together so every read touches whole cache lines.
        let block = if axis == 0 { 1 } else { BLOCK.min(nx) };
        let starts: Vec<usize> = (0..data.len()).filter(|&i| (i / stride) % n == 0 && (i % nx) % block == 0).collect();
        let chunk = starts.len().div_ceil(WORKERS);
        let s = if axis == 2 || (axis == 1 && nz == 1) { scale } else { 1. };
        std::thread::scope(|scope| {
            for part in starts.chunks(chunk) {
                let plan = &plan;
                scope.spawn(move || {
                    let ptr = ptr;
                    let mut re = vec![vec![0.; n]; block];
                    let mut im = vec![vec![0.; n]; block];
                    for &start in part {
                        // SAFETY: each block of lines along one axis is disjoint and owned by one thread.
                        unsafe {
                            for k in 0..n {
                                for b in 0..block {
                                    let v = *ptr.0.add(start + b + k * stride);
                                    re[b][k] = f64::from(v[0]);
                                    im[b][k] = f64::from(v[1]);
                                }
                            }
                            for b in 0..block {
                                plan.run(&mut re[b], &mut im[b], inverse);
                            }
                            for k in 0..n {
                                for b in 0..block {
                                    *ptr.0.add(start + b + k * stride) = [(re[b][k] * s) as f32, (im[b][k] * s) as f32];
                                }
                            }
                        }
                    }
                });
            }
        });
    }
    if dims[1] == 1 && dims[2] == 1 && inverse {
        for v in data.iter_mut() {
            *v = [(f64::from(v[0]) * scale) as f32, (f64::from(v[1]) * scale) as f32];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_transform_matches_a_direct_fourier_sum_and_inverts() {
        let dims = [8, 4, 2];
        let n = 64;
        let input: Vec<Complex> = (0..n).map(|i| [((i * 37) % 11) as f32 - 5., ((i * 13) % 7) as f32 - 3.]).collect();
        let mut data = input.clone();
        fft3(&mut data, dims, false);
        for (k, out) in data.iter().enumerate() {
            let (kx, ky, kz) = (k % 8, k / 8 % 4, k / 32);
            let (mut re, mut im) = (0., 0.);
            for (i, v) in input.iter().enumerate() {
                let (x, y, z) = (i % 8, i / 8 % 4, i / 32);
                let phase = -std::f64::consts::TAU * ((kx * x) as f64 / 8. + (ky * y) as f64 / 4. + (kz * z) as f64 / 2.);
                re += f64::from(v[0]) * phase.cos() - f64::from(v[1]) * phase.sin();
                im += f64::from(v[0]) * phase.sin() + f64::from(v[1]) * phase.cos();
            }
            assert!((f64::from(out[0]) - re).abs() < 1e-3 && (f64::from(out[1]) - im).abs() < 1e-3, "{k}");
        }
        fft3(&mut data, dims, true);
        for (a, b) in data.iter().zip(&input) {
            assert!((a[0] - b[0]).abs() < 1e-4 && (a[1] - b[1]).abs() < 1e-4);
        }
    }
}
