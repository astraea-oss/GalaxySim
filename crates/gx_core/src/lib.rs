//! Galaxy Sim core: SI units and conversions, quadrature rules, stable hashing compatible with the Python
//! generator, keyed counter streams, and galaxy coordinates (cells and sectors).
//!
//! Determinism rules (PLAN.md §3): seeds are hashed, never drawn from a shared generator, and
//! canonical maths uses basic f64 arithmetic or `libm`.

pub mod hash;
pub mod healpix;
pub mod hierarchy;
pub mod per_seed;
pub mod quadrature;
pub mod rng;
pub mod space;
pub mod units;
pub mod vec3;

pub use hash::{PyValue, Stream, stream_key};
pub use per_seed::PerSeed;
pub use rng::Rng;
pub use space::{CELL_PC, SECTOR_PC, cell_of, sector_of};
pub use vec3::Vec3;
