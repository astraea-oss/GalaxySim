//! A small three-dimensional complex FFT for the starlight grid: radix-2 on every axis, values
//! stored as f32 pairs and transformed in f64, lines spread over the bake's worker threads.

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

    /// In-place transform of [`BLOCK`] lines side by side, element k of each in row k, gathered in
    /// bit-reversed order; `inverse` conjugates the twiddles (no 1/n scaling).
    #[inline(always)]
    fn butterflies(&self, re: &mut [[f64; BLOCK]], im: &mut [[f64; BLOCK]], inverse: bool) {
        let n = self.n;
        assert!(re.len() == n && im.len() == n);
        let sign = if inverse { -1. } else { 1. };
        let mut len = 2;
        while len <= n {
            let half = len / 2;
            let stride = n / len;
            for (re, im) in re.chunks_exact_mut(len).zip(im.chunks_exact_mut(len)) {
                let ((re_a, re_b), (im_a, im_b)) = (re.split_at_mut(half), im.split_at_mut(half));
                for k in 0..half {
                    let (c, s) = (self.cos[k * stride], sign * self.sin[k * stride]);
                    let (ra, rb, ia, ib) = (&mut re_a[k], &mut re_b[k], &mut im_a[k], &mut im_b[k]);
                    for l in 0..BLOCK {
                        let (tr, ti) = (rb[l] * c - ib[l] * s, rb[l] * s + ib[l] * c);
                        rb[l] = ra[l] - tr;
                        ib[l] = ia[l] - ti;
                        ra[l] += tr;
                        ia[l] += ti;
                    }
                }
            }
            len *= 2;
        }
    }

    /// [`Plan::butterflies`] on four lanes. The compiler never fuses multiplications with additions, so
    /// the values are the same.
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn butterflies_avx2(&self, re: &mut [[f64; BLOCK]], im: &mut [[f64; BLOCK]], inverse: bool) {
        self.butterflies(re, im, inverse);
    }

    fn run(&self, re: &mut [[f64; BLOCK]], im: &mut [[f64; BLOCK]], inverse: bool) {
        #[cfg(target_arch = "x86_64")]
        if is_x86_feature_detected!("avx2") {
            // SAFETY: the processor has AVX2.
            return unsafe { self.butterflies_avx2(re, im, inverse) };
        }
        self.butterflies(re, im, inverse);
    }
}

#[derive(Clone, Copy)]
struct Shared(*mut Complex);
unsafe impl Send for Shared {}
unsafe impl Sync for Shared {}

/// Which part of a transform's data matters, so that lines of zeros and lines nobody reads are skipped.
#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Extent {
    Whole,
    /// The input is zero beyond the lower half along every axis.
    PaddedInput,
    /// Only the lower half of the output along every axis is read; the rest is left unspecified.
    PaddedOutput,
}

/// Transform `data` laid out as [z][y][x] with `dims` = [nx, ny, nz]. The inverse is scaled by
/// 1/(nx ny nz), so a forward then inverse transform returns the input.
pub(crate) fn fft3(data: &mut [Complex], dims: [usize; 3], inverse: bool, extent: Extent) {
    assert_eq!(data.len(), dims.iter().product::<usize>());
    let strides = [1, dims[0], dims[0] * dims[1]];
    // The last axis to be transformed carries the inverse's scale.
    let last = (0..3).rev().find(|&axis| dims[axis] > 1);
    let ptr = Shared(data.as_mut_ptr());
    for axis in (0..3).filter(|&axis| dims[axis] > 1) {
        let n = dims[axis];
        let plan = Plan::new(n);
        let stride = strides[axis];
        // Blocks of adjacent lines are transformed together: consecutive in x (so every read touches
        // whole cache lines), or in y for the lines along x themselves.
        let (inner, outer) = if axis == 0 { (1, 2) } else { (0, 3 - axis) };
        let lines = |other: usize| {
            let halved = match extent {
                Extent::Whole => false,
                Extent::PaddedInput => other > axis,
                Extent::PaddedOutput => other < axis,
            };
            if halved { dims[other].div_ceil(2) } else { dims[other] }
        };
        let mut blocks: Vec<(usize, usize)> = (0..lines(outer))
            .flat_map(|o| (0..lines(inner)).step_by(BLOCK).map(move |i| (o, i)))
            .map(|(o, i)| (o * strides[outer] + i * strides[inner], BLOCK.min(lines(inner) - i)))
            .collect();
        let scale = if inverse && Some(axis) == last { 1. / data.len() as f64 } else { 1. };
        let step = strides[inner];
        let scratch = || (vec![[0.; BLOCK]; n], vec![[0.; BLOCK]; n]);
        crate::parallel_with(&mut blocks, scratch, |(re, im), _, &mut (start, width)| {
            let ptr = ptr;
            // SAFETY: each block of lines along one axis is disjoint and visited once.
            unsafe {
                for k in 0..n {
                    let to = plan.reverse[k];
                    for l in 0..width {
                        let v = *ptr.0.add(start + l * step + k * stride);
                        re[to][l] = f64::from(v[0]);
                        im[to][l] = f64::from(v[1]);
                    }
                }
                plan.run(re, im, inverse);
                for k in 0..n {
                    for l in 0..width {
                        *ptr.0.add(start + l * step + k * stride) = [(re[k][l] * scale) as f32, (im[k][l] * scale) as f32];
                    }
                }
            }
        });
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
        fft3(&mut data, dims, false, Extent::Whole);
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
        fft3(&mut data, dims, true, Extent::Whole);
        for (a, b) in data.iter().zip(&input) {
            assert!((a[0] - b[0]).abs() < 1e-4 && (a[1] - b[1]).abs() < 1e-4);
        }
    }

    /// Skipping the zero lines of a padded input, or the lines nobody reads of a padded output,
    /// changes no value.
    #[test]
    fn a_padded_transform_gives_the_same_values() {
        let dims = [64, 32, 8];
        let low = |i: usize| i % 64 < 32 && i / 64 % 32 < 16 && i / 2048 < 4;
        let input: Vec<Complex> = (0..64 * 32 * 8).map(|i| if low(i) { [((i * 37) % 101) as f32 - 50., ((i * 13) % 71) as f32 - 35.] } else { [0.; 2] }).collect();
        let (mut whole, mut padded) = (input.clone(), input);
        fft3(&mut whole, dims, false, Extent::Whole);
        fft3(&mut padded, dims, false, Extent::PaddedInput);
        assert!(whole == padded);
        fft3(&mut whole, dims, true, Extent::Whole);
        fft3(&mut padded, dims, true, Extent::PaddedOutput);
        assert!((0..whole.len()).filter(|&i| low(i)).all(|i| whole[i] == padded[i]));
    }
}
