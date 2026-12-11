//! Stable keys compatible with the Python generator, and counter-based streams.
//!
//! Python keys are `blake2b(pack(">Q", seed) + repr(value).encode(), person=…, digest_size=16)`.
//! `PyValue` reproduces Python's `repr` for the integer, string and tuple values used as IDs, so a
//! Rust stage can derive the same key as the Python stage it continues.

use blake2::Blake2bVarCore;
use blake2::digest::core_api::{Buffer, UpdateCore, VariableOutputCore};
use std::fmt::Write;

/// The subset of Python values used in generator IDs.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PyValue {
    Int(i64),
    Str(String),
    Tuple(Vec<PyValue>),
}

impl PyValue {
    pub fn ints(values: &[i64]) -> Self {
        PyValue::Tuple(values.iter().map(|&v| PyValue::Int(v)).collect())
    }

    /// Python's `repr` (integers, plain ASCII strings without quotes inside, tuples).
    pub fn repr(&self) -> String {
        let mut out = String::new();
        self.write_repr(&mut out);
        out
    }

    fn write_repr(&self, out: &mut String) {
        match self {
            PyValue::Int(v) => write!(out, "{v}").unwrap(),
            PyValue::Str(s) => write!(out, "'{s}'").unwrap(),
            PyValue::Tuple(items) => {
                out.push('(');
                for (index, item) in items.iter().enumerate() {
                    if index > 0 {
                        out.push_str(", ");
                    }
                    item.write_repr(out);
                }
                if items.len() == 1 {
                    out.push(',');
                }
                out.push(')');
            }
        }
    }
}

/// Unkeyed BLAKE2b with a 16-byte digest and a personalisation of at most 16 bytes, exactly as
/// Python's `hashlib.blake2b(data, person=person, digest_size=16)`. (The crate's MAC type always
/// hashes a padded key block, even for an empty key, so the core is driven directly.)
pub fn blake2b_16(data: &[u8], person: &[u8]) -> [u8; 16] {
    assert!(person.len() <= 16, "BLAKE2b personalisation is at most 16 bytes");
    let mut core = Blake2bVarCore::new_with_params(&[], person, 0, 16);
    let mut buffer = Buffer::<Blake2bVarCore>::default();
    buffer.digest_blocks(data, |blocks| core.update_blocks(blocks));
    let mut full = Default::default();
    core.finalize_variable_core(&mut buffer, &mut full);
    full[..16].try_into().unwrap()
}

/// The key a Python stage derives for `(seed, value)` under `person`.
pub fn stream_key(seed: u64, value: &PyValue, person: &[u8]) -> [u8; 16] {
    let mut data = seed.to_be_bytes().to_vec();
    data.extend_from_slice(value.repr().as_bytes());
    blake2b_16(&data, person)
}

/// Counter-based stream: value n is the first 8 bytes (big-endian) of BLAKE2b(key ‖ n) under
/// the personalisation "gx stream". Independent of call order, so any draw can be recomputed.
#[derive(Clone, Debug)]
pub struct Stream {
    key: [u8; 16],
    counter: u64,
}

impl Stream {
    pub const PERSON: &'static [u8] = b"gx stream";

    pub fn new(key: [u8; 16]) -> Self {
        Stream { key, counter: 0 }
    }

    pub fn value_at(&self, counter: u64) -> u64 {
        let mut data = self.key.to_vec();
        data.extend_from_slice(&counter.to_be_bytes());
        let digest = blake2b_16(&data, Self::PERSON);
        u64::from_be_bytes(digest[..8].try_into().unwrap())
    }

    pub fn next_u64(&mut self) -> u64 {
        let value = self.value_at(self.counter);
        self.counter += 1;
        value
    }

    /// Uniform in [0, 1) with 53 random bits.
    pub fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn repr_matches_python() {
        assert_eq!(PyValue::ints(&[510, 0, 1, 0, 131]).repr(), "(510, 0, 1, 0, 131)");
        assert_eq!(PyValue::ints(&[5]).repr(), "(5,)");
        assert_eq!(PyValue::Tuple(vec![]).repr(), "()");
        let nested = PyValue::Tuple(vec![PyValue::ints(&[1, -2]), PyValue::Int(3), PyValue::Str("0+1".into())]);
        assert_eq!(nested.repr(), "((1, -2), 3, '0+1')");
    }

    #[test]
    fn stages_are_independent() {
        let id = PyValue::ints(&[510, 0, 1, 0, 131]);
        let a = stream_key(42, &id, b"stage a");
        let b = stream_key(42, &id, b"stage b");
        assert_ne!(a, b);
        // Drawing from one stream never changes another's values.
        let mut first = Stream::new(a);
        let reference: Vec<u64> = (0..4).map(|_| Stream::new(b).next_u64()).collect();
        for _ in 0..100 {
            first.next_u64();
        }
        let after: Vec<u64> = (0..4).map(|_| Stream::new(b).next_u64()).collect();
        assert_eq!(reference, after);
        let f = Stream::new(a).next_f64();
        assert!((0.0..1.0).contains(&f));
    }
}
