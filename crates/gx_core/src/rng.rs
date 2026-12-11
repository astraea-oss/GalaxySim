//! Seeded random numbers for the generator.
//!
//! Every stage draws from its own generator, keyed by the galaxy seed, a stage name and the ID of the
//! object it works on (PLAN.md §3), so retuning one stage never changes another. The generator is
//! xoshiro256++ and the distributions use only basic arithmetic and `libm`, so a key gives the same
//! numbers on every platform.

use crate::hash::blake2b_16;

/// A stage key: BLAKE2b-128 over the stage name, the seed and the object's ID parts.
pub fn key(seed: u64, stage: &[u8], parts: &[i64]) -> [u8; 16] {
    let mut data = Vec::with_capacity(stage.len() + 9 + 8 * parts.len());
    data.extend_from_slice(stage);
    data.push(0);
    data.extend_from_slice(&seed.to_be_bytes());
    for part in parts {
        data.extend_from_slice(&part.to_be_bytes());
    }
    blake2b_16(&data, b"gx key")
}

/// A key derived from another key (a sub-stage of the same object).
pub fn subkey(key: &[u8; 16], stage: &[u8], parts: &[i64]) -> [u8; 16] {
    let mut data = stage.to_vec();
    data.push(0);
    data.extend_from_slice(key);
    for part in parts {
        data.extend_from_slice(&part.to_be_bytes());
    }
    blake2b_16(&data, b"gx subkey")
}

/// One keyed uniform in [0, 1): the draw named `stage` for object `index` under `key`. Independent
/// of every other draw, so a value can be recomputed without replaying a stream.
pub fn draw(key: &[u8; 16], stage: &[u8], index: u64) -> f64 {
    let mut data = Vec::with_capacity(16 + stage.len() + 8);
    data.extend_from_slice(key);
    data.extend_from_slice(&index.to_be_bytes());
    data.extend_from_slice(stage);
    let digest = blake2b_16(&data, b"gx draw");
    unit_f64(u64::from_be_bytes(digest[..8].try_into().unwrap()))
}

fn unit_f64(bits: u64) -> f64 {
    (bits >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
}

fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// xoshiro256++ with Python-`random`-like distributions.
#[derive(Clone, Debug)]
pub struct Rng {
    s: [u64; 4],
}

impl Rng {
    pub fn from_key(key: [u8; 16]) -> Self {
        let mut a = u64::from_be_bytes(key[..8].try_into().unwrap());
        let b = u64::from_be_bytes(key[8..].try_into().unwrap());
        let mut s = [0u64; 4];
        for (i, slot) in s.iter_mut().enumerate() {
            if i == 2 {
                a ^= b;
            }
            *slot = splitmix64(&mut a) ^ if i % 2 == 1 { b } else { 0 };
        }
        if s.iter().all(|&v| v == 0) {
            s[0] = 1;
        }
        Rng { s }
    }

    pub fn from_seed(seed: u64) -> Self {
        let mut state = seed;
        let mut s = [0u64; 4];
        for slot in &mut s {
            *slot = splitmix64(&mut state);
        }
        Rng { s }
    }

    /// The generator for one object of one stage.
    pub fn keyed(seed: u64, stage: &[u8], parts: &[i64]) -> Self {
        Rng::from_key(key(seed, stage, parts))
    }

    pub fn next_u64(&mut self) -> u64 {
        let result = self.s[0]
            .wrapping_add(self.s[3])
            .rotate_left(23)
            .wrapping_add(self.s[0]);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        result
    }

    /// Uniform in [0, 1).
    pub fn random(&mut self) -> f64 {
        unit_f64(self.next_u64())
    }

    /// Uniform between a and b.
    pub fn uniform(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.random()
    }

    /// Integer in [a, b], inclusive.
    pub fn randint(&mut self, a: i64, b: i64) -> i64 {
        assert!(b >= a);
        let span = (b - a) as u64 + 1;
        // Lemire's nearly divisionless method, with rejection for exact uniformity.
        loop {
            let x = self.next_u64();
            let m = (x as u128) * (span as u128);
            let low = m as u64;
            if low >= span.wrapping_neg() % span {
                return a + (m >> 64) as i64;
            }
        }
    }

    /// Normal with mean mu and standard deviation sigma (Box–Muller).
    pub fn gauss(&mut self, mu: f64, sigma: f64) -> f64 {
        let u = 1.0 - self.random();
        let v = self.random();
        mu + sigma * libm::sqrt(-2.0 * libm::log(u)) * libm::cos(core::f64::consts::TAU * v)
    }

    pub fn expovariate(&mut self, rate: f64) -> f64 {
        -libm::log(1.0 - self.random()) / rate
    }

    pub fn lognormvariate(&mut self, mu: f64, sigma: f64) -> f64 {
        libm::exp(self.gauss(mu, sigma))
    }

    /// Gamma(shape, 1) by Marsaglia and Tsang (shape < 1 boosted).
    pub fn gammavariate(&mut self, shape: f64) -> f64 {
        assert!(shape > 0.0);
        if shape < 1.0 {
            let boost = libm::pow(self.random().max(f64::MIN_POSITIVE), 1.0 / shape);
            return self.gammavariate(shape + 1.0) * boost;
        }
        let d = shape - 1.0 / 3.0;
        let c = 1.0 / libm::sqrt(9.0 * d);
        loop {
            let x = self.gauss(0.0, 1.0);
            let v = 1.0 + c * x;
            if v <= 0.0 {
                continue;
            }
            let v = v * v * v;
            let u = 1.0 - self.random();
            if libm::log(u) < 0.5 * x * x + d - d * v + d * libm::log(v) {
                return d * v;
            }
        }
    }

    pub fn betavariate(&mut self, alpha: f64, beta: f64) -> f64 {
        let y = self.gammavariate(alpha);
        if y == 0.0 {
            return 0.0;
        }
        y / (y + self.gammavariate(beta))
    }

    /// Poisson count: unit-rate exponential arrivals within an interval of length `mean` (as Python's
    /// sampler), switching to a normal approximation only for very large means.
    pub fn poisson(&mut self, mean: f64) -> u64 {
        if mean <= 0.0 {
            return 0;
        }
        if mean > 1.0e5 {
            return libm::round(self.gauss(mean, libm::sqrt(mean))).max(0.0) as u64;
        }
        let mut count = 0;
        let mut arrival = self.expovariate(1.0);
        while arrival < mean {
            count += 1;
            arrival += self.expovariate(1.0);
        }
        count
    }
}

/// Standard normal cumulative distribution.
pub fn normal_cdf(x: f64) -> f64 {
    0.5 * libm::erfc(-x / core::f64::consts::SQRT_2)
}

/// Inverse of the standard normal distribution (Wichura's AS241, as Python's `NormalDist.inv_cdf`).
#[allow(clippy::excessive_precision)]
pub fn normal_inv_cdf(p: f64) -> f64 {
    assert!(p > 0.0 && p < 1.0, "probability must be in (0, 1)");
    let q = p - 0.5;
    if libm::fabs(q) <= 0.425 {
        let r = 0.180625 - q * q;
        let num = ((((((((2.5090809287301226727e+3) * r + 3.3430575583588128105e+4) * r
            + 6.7265770927008700853e+4)
            * r
            + 4.5921953931549871457e+4)
            * r
            + 1.3731693765509461125e+4)
            * r
            + 1.9715909503065514427e+3)
            * r
            + 1.3314166789178437745e+2)
            * r
            + 3.3871328727963666080e+0)
            * q;
        let den = (((((((5.2264952788528545610e+3) * r + 2.8729085735721942674e+4) * r
            + 3.9307895800092710610e+4)
            * r
            + 2.1213794301586595867e+4)
            * r
            + 5.3941960214247511077e+3)
            * r
            + 6.8718700749205790830e+2)
            * r
            + 4.2313330701600911252e+1)
            * r
            + 1.0;
        return num / den;
    }
    let mut r = if q <= 0.0 { p } else { 1.0 - p };
    r = libm::sqrt(-libm::log(r));
    let (num, den) = if r <= 5.0 {
        let r = r - 1.6;
        (
            (((((((7.7454501427834140764e-4) * r + 2.2723844989269184583e-2) * r
                + 2.4178072517745061177e-1)
                * r
                + 1.2704582524523683826e+0)
                * r
                + 3.6478483247632045605e+0)
                * r
                + 5.7694972214606914055e+0)
                * r
                + 4.6303378461565452959e+0)
                * r
                + 1.4234371107496835773e+0,
            (((((((1.0507500716444168432e-9) * r + 5.4759380849953449460e-4) * r
                + 1.5198666563616457197e-2)
                * r
                + 1.4810397642748007459e-1)
                * r
                + 6.8976733498510000455e-1)
                * r
                + 1.6763848301838038494e+0)
                * r
                + 2.0531916266377588219e+0)
                * r
                + 1.0,
        )
    } else {
        let r = r - 5.0;
        (
            (((((((2.0103343992922881326e-7) * r + 2.7115555687434875782e-5) * r
                + 1.2426609473880784386e-3)
                * r
                + 2.6532189526576123093e-2)
                * r
                + 2.9656057182850489123e-1)
                * r
                + 1.7848265399172913358e+0)
                * r
                + 5.4637849111641143699e+0)
                * r
                + 6.6579046435011037772e+0,
            (((((((2.0442631033899397856e-15) * r + 1.4215117583164458887e-7) * r
                + 1.8463183175100546818e-5)
                * r
                + 7.8686913114561325910e-4)
                * r
                + 1.4875361290850614852e-2)
                * r
                + 1.3692988092273580531e-1)
                * r
                + 5.9983220655588793769e-1)
                * r
                + 1.0,
        )
    };
    let x = num / den;
    if q < 0.0 { -x } else { x }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn keyed_streams_are_independent_and_repeatable() {
        let mut a = Rng::keyed(42, b"stage a", &[1, 2, 3]);
        let mut a2 = Rng::keyed(42, b"stage a", &[1, 2, 3]);
        let mut b = Rng::keyed(42, b"stage b", &[1, 2, 3]);
        let (x, y, z) = (a.random(), a2.random(), b.random());
        assert_eq!(x, y);
        assert_ne!(x, z);
        assert_eq!(
            draw(&key(1, b"s", &[]), b"age", 5),
            draw(&key(1, b"s", &[]), b"age", 5)
        );
        assert_ne!(
            draw(&key(1, b"s", &[]), b"age", 5),
            draw(&key(1, b"s", &[]), b"age", 6)
        );
    }

    #[test]
    fn distributions_have_the_right_moments() {
        let mut rng = Rng::from_seed(7);
        let n = 200_000;
        let mean = |f: &mut dyn FnMut() -> f64| (0..n).map(|_| f()).sum::<f64>() / n as f64;
        assert!((mean(&mut || rng.random()) - 0.5).abs() < 0.005);
        assert!((mean(&mut || rng.gauss(1.0, 2.0)) - 1.0).abs() < 0.02);
        assert!((mean(&mut || rng.expovariate(2.0)) - 0.5).abs() < 0.005);
        assert!((mean(&mut || rng.betavariate(2.0, 3.0)) - 0.4).abs() < 0.005);
        assert!((mean(&mut || rng.gammavariate(0.5)) - 0.5).abs() < 0.01);
        assert!((mean(&mut || rng.poisson(3.5) as f64) - 3.5).abs() < 0.03);
        assert!(
            (0..1000)
                .map(|_| rng.randint(1, 6))
                .all(|v| (1..=6).contains(&v))
        );
    }

    #[test]
    fn inverse_normal_matches_python() {
        // Python: NormalDist().inv_cdf(p)
        assert!((normal_inv_cdf(0.975) - 1.9599639845400536).abs() < 1e-14);
        assert!((normal_inv_cdf(0.001) + 3.090232306167813).abs() < 1e-13);
        assert!((normal_inv_cdf(1e-10) + 6.361340902404056).abs() < 1e-12);
        assert!((normal_cdf(1.0) - 0.8413447460685429).abs() < 1e-15);
    }
}
