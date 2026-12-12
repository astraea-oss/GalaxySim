//! Star hierarchies of any size. Components are numbered so that every subsystem is a contiguous
//! range; component k > 0 orbits the stars [lo, k) of the smallest subsystem [lo, hi) containing it
//! (its host). A subsystem [lo, hi) therefore splits at the largest k in (lo, hi) whose host starts
//! at lo. Binaries (B about A) and triples (C about A–B) are the two smallest cases.

/// Where subsystem [lo, hi) splits: sides [lo, k) and [k, hi). `host(k)` gives (first, count).
pub fn split(host: impl Fn(usize) -> (usize, usize), lo: usize, hi: usize) -> Option<usize> {
    (lo + 1..hi).rev().find(|&k| host(k) == (lo, k - lo))
}

/// Every subsystem of two or more stars, outermost first: (lo, k, hi) with sides [lo, k) and [k, hi).
pub fn subsystems(host: impl Fn(usize) -> (usize, usize) + Copy, n: usize) -> Vec<(usize, usize, usize)> {
    let mut out = Vec::new();
    let mut stack = vec![(0, n)];
    while let Some((lo, hi)) = stack.pop() {
        if hi - lo < 2 {
            continue;
        }
        let Some(k) = split(host, lo, hi) else { continue };
        out.push((lo, k, hi));
        stack.push((k, hi));
        stack.push((lo, k));
    }
    out
}

/// True when every component after the first is the split of exactly one subsystem.
pub fn valid(host: impl Fn(usize) -> (usize, usize) + Copy, n: usize) -> bool {
    n >= 1 && subsystems(host, n).len() == n - 1
}

/// Host of component k under the binary/triple convention (all lower components).
pub fn default_host(k: usize) -> (usize, usize) {
    (0, k)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn triples_and_two_pairs() {
        assert_eq!(subsystems(default_host, 3), vec![(0, 2, 3), (0, 1, 2)]);
        // (A, B) + (C, D): C orbits A–B, D orbits C.
        let hosts = [(0, 0), (0, 1), (0, 2), (2, 1)];
        let host = |k: usize| hosts[k];
        assert_eq!(subsystems(host, 4), vec![(0, 2, 4), (0, 1, 2), (2, 3, 4)]);
        assert!(valid(host, 4));
        // A + (B, C) is valid; C about A alone while B also orbits A is not.
        let pair_side = [(0, 0), (0, 1), (1, 1)];
        assert!(valid(|k: usize| pair_side[k], 3));
        let broken = [(0, 0), (0, 1), (0, 1)];
        assert!(!valid(|k: usize| broken[k], 3));
    }
}
