//! Godot extension for Galaxy Sim: the generator behind the galaxy map (`GalaxyTools`). The flight
//! simulation moved to SM2 (SM2 PLAN.md §5).

use godot::prelude::*;
use std::collections::HashMap;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{LazyLock, Mutex};

struct GalaxySimExtension;

#[gdextension]
unsafe impl ExtensionLibrary for GalaxySimExtension {
    /// Wait for generator jobs still running: their code must not be unloaded under them.
    fn on_stage_deinit(_stage: godot::init::InitStage) {
        let running: Vec<std::thread::JoinHandle<()>> = WORKERS.lock().unwrap().drain(..).collect();
        for worker in running {
            let _ = worker.join();
        }
    }
}

/// The generator for the galaxy map: region catalogues, system records, surveys and flight packs,
/// from the same command lines the Python tools took (see `gx_system::map::run`).
#[derive(GodotClass)]
#[class(base = RefCounted, init)]
pub struct GalaxyTools {
    base: Base<RefCounted>,
}

#[godot_api]
impl GalaxyTools {
    /// Run one map command, e.g. ["region", "--seed", "42", "--centre", "8178", "0", "--radius", "10"];
    /// returns its JSON ({"error": …} on failure). Safe to call from a worker thread.
    #[func]
    fn run(args: PackedStringArray) -> GString {
        let args: Vec<String> = args.as_slice().iter().map(GString::to_string).collect();
        GString::from(serde_json::to_string(&gx_system::map::run(&args)).unwrap().as_str())
    }

    /// Start a map command on a Rust worker thread (Godot threads may not call into the extension);
    /// returns a job number for `take`.
    #[func]
    fn start(args: PackedStringArray) -> i64 {
        let args: Vec<String> = args.as_slice().iter().map(GString::to_string).collect();
        let job = NEXT_JOB.fetch_add(1, Ordering::Relaxed);
        JOBS.lock().unwrap().insert(job, None);
        let worker = std::thread::spawn(move || {
            let text = serde_json::to_string(&gx_system::map::run(&args)).unwrap();
            JOBS.lock().unwrap().insert(job, Some(text));
        });
        let mut workers = WORKERS.lock().unwrap();
        workers.retain(|w| !w.is_finished());
        workers.push(worker);
        job as i64
    }

    /// The JSON of a finished job (and forget it), or "" while it is still running.
    #[func]
    fn take(job: i64) -> GString {
        let mut jobs = JOBS.lock().unwrap();
        match jobs.get(&(job as u64)) {
            Some(Some(_)) => GString::from(jobs.remove(&(job as u64)).flatten().unwrap().as_str()),
            Some(None) => GString::new(),
            None => GString::from(r#"{"error":"unknown job"}"#),
        }
    }
}

static NEXT_JOB: AtomicU64 = AtomicU64::new(1);
static WORKERS: Mutex<Vec<std::thread::JoinHandle<()>>> = Mutex::new(Vec::new());
static JOBS: LazyLock<Mutex<HashMap<u64, Option<String>>>> = LazyLock::new(|| Mutex::new(HashMap::new()));
