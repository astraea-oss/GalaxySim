//! Godot extension for Galaxy Sim: the flight simulation behind a `FlightSession` node. Godot sends the
//! same JSON commands as the terminal pilot, so both front ends run one simulation.

use godot::prelude::*;
use gx_core::{PyValue, stream_key};
use gx_sim::Pilot;

struct GalaxySimExtension;

#[gdextension]
unsafe impl ExtensionLibrary for GalaxySimExtension {}

#[derive(GodotClass)]
#[class(base = Node, init)]
pub struct FlightSession {
    pilot: Pilot,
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

    /// One JSON request in, one JSON reply out (see `gx_cli help`).
    #[func]
    fn command(&mut self, request: GString) -> GString {
        GString::from(self.pilot.handle_line(&request.to_string()).as_str())
    }

    /// Bodies of the current system for drawing: name, kind, radius and position relative to the ship (m).
    #[func]
    fn bodies(&self) -> Array<VarDictionary> {
        let mut out = Array::new();
        let Some(session) = self.pilot.session.as_ref() else { return out };
        let ship = session.state.position;
        for (k, body) in session.system().bodies.iter().enumerate() {
            let offset = session.snapshot().positions[k] - ship;
            let mut entry = VarDictionary::new();
            entry.set("name", body.name.as_str());
            entry.set("kind", format!("{:?}", body.kind).as_str());
            entry.set("radius_m", body.radius_m);
            entry.set("x", offset.x);
            entry.set("y", offset.y);
            entry.set("z", offset.z);
            out.push(&entry);
        }
        out
    }
}
