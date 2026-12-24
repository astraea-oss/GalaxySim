//! A bounded, thread-safe store of one shared value per galaxy seed.

use std::sync::{Arc, Mutex, Weak};

/// Hands every caller of a seed the same value, and keeps the values of the most recently used seeds
/// alive. A value that falls out of those is freed once its last user drops it; until then callers
/// of its seed still get that same value, so a seed never has two values in use at once.
pub struct PerSeed<T> {
    capacity: usize,
    entries: Mutex<Vec<Entry<T>>>,
}

/// Most recently used first; only the first `capacity` hold their value alive.
struct Entry<T> {
    seed: u64,
    value: Weak<T>,
    kept: Option<Arc<T>>,
}

impl<T> PerSeed<T> {
    /// A store that keeps the values of the last `capacity` seeds used.
    pub const fn new(capacity: usize) -> Self {
        PerSeed { capacity, entries: Mutex::new(Vec::new()) }
    }

    /// The value of `seed`, made by `new` if there is none. `new` runs with the store locked, so it
    /// must be cheap: leave slow work to a `OnceLock` inside the value, which builds once however
    /// many threads ask, without holding up other seeds.
    pub fn get(&self, seed: u64, new: impl FnOnce() -> T) -> Arc<T> {
        // Freed after the lock is released: a value can be large.
        let mut evicted = None;
        let mut entries = self.entries.lock().unwrap_or_else(|e| e.into_inner());
        entries.retain(|e| e.value.strong_count() > 0);
        let found = entries.iter().position(|e| e.seed == seed).and_then(|k| entries.remove(k).value.upgrade());
        let value = found.unwrap_or_else(|| Arc::new(new()));
        entries.insert(0, Entry { seed, value: Arc::downgrade(&value), kept: Some(value.clone()) });
        if let Some(oldest) = entries.get_mut(self.capacity) {
            evicted = oldest.kept.take();
        }
        drop(entries);
        drop(evicted);
        value
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::{Barrier, OnceLock, atomic::{AtomicUsize, Ordering}};

    #[test]
    fn threads_asking_for_a_seed_at_once_share_one_build() {
        let store: PerSeed<OnceLock<u64>> = PerSeed::new(2);
        let (builds, start) = (AtomicUsize::new(0), Barrier::new(8));
        std::thread::scope(|scope| {
            for _ in 0..8 {
                scope.spawn(|| {
                    start.wait();
                    let slot = store.get(42, OnceLock::new);
                    let value = *slot.get_or_init(|| {
                        std::thread::sleep(std::time::Duration::from_millis(20));
                        builds.fetch_add(1, Ordering::Relaxed);
                        4242
                    });
                    assert_eq!(value, 4242);
                });
            }
        });
        assert_eq!(builds.load(Ordering::Relaxed), 1);
    }

    #[test]
    fn only_the_most_recently_used_seeds_stay_in_memory() {
        let store = PerSeed::new(2);
        let probe = |seed: u64| Arc::downgrade(&store.get(seed, || seed));
        let (one, two) = (probe(1), probe(2));
        probe(1);
        let three = probe(3);
        assert!(one.upgrade().is_some() && three.upgrade().is_some(), "the last two seeds used stay");
        assert!(two.upgrade().is_none(), "the least recently used seed is freed");
        for seed in 10..1000 {
            probe(seed);
        }
        assert!(one.upgrade().is_none() && three.upgrade().is_none());
        assert!(store.entries.lock().unwrap().len() <= 3, "freed seeds are forgotten");
    }

    #[test]
    fn a_seed_still_in_use_is_never_made_twice() {
        let store = PerSeed::new(1);
        let held = store.get(1, || 1);
        store.get(2, || 2);
        store.get(3, || 3);
        assert!(Arc::ptr_eq(&held, &store.get(1, || panic!("made twice"))));
    }
}
