//! The galaxy (Python `model.py`, `morphology.py`, `multiplicity.py`, `clusters.py`, `stellar.py`):
//! where stars are, how massive, old and metal-rich they are, which are multiple, and what each
//! one is today.

pub mod binary;
pub mod clusters;
pub mod extinction;
pub mod medium;
pub mod model;
pub mod morphology;
pub mod multiplicity;
pub mod nebulae;
pub mod sampler;
pub mod sectors;
pub mod stellar;

pub use sampler::{Birth, SystemId, group_systems, neighbourhood};
