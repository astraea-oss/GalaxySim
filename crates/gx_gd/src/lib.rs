//! Godot extension for Galaxy Sim. Milestone 6.0 exposes the workspace version and the shared
//! key derivation so a headless Godot check can prove the extension loads and agrees with Rust.

use godot::prelude::*;
use gx_core::{PyValue, stream_key};

struct GalaxySimExtension;

#[gdextension]
unsafe impl ExtensionLibrary for GalaxySimExtension {}

/// The flight session node. Later milestones add the simulation; 6.0 proves the boundary.
#[derive(GodotClass)]
#[class(base = Node, init)]
pub struct FlightSession {
    base: Base<Node>,
}

#[godot_api]
impl FlightSession {
    /// Workspace version of the Rust simulation.
    #[func]
    fn version(&self) -> GString {
        env!("CARGO_PKG_VERSION").into()
    }

    /// Hex key for (seed, integer ID tuple, person), identical to the Python generator's keys.
    #[func]
    fn stream_key_hex(&self, seed: i64, id: PackedInt64Array, person: GString) -> GString {
        let value = PyValue::ints(id.as_slice());
        let key = stream_key(seed as u64, &value, person.to_string().as_bytes());
        let text: String = key.iter().map(|b| format!("{b:02x}")).collect();
        GString::from(text.as_str())
    }
}
