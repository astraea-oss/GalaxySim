//! Cloud segmentation of a heliocentric 3D dust map on HEALPix shells (the catalogue reduction's
//! core, run by hand through `gx_stats reduce-clouds`).
//!
//! A voxel is one NESTED HEALPix pixel of one distance shell. Each voxel holds two numbers: the
//! map's reddening per parsec (E(B−V) pc⁻¹, the "raw" dust used for shielding) and the hydrogen
//! density of the dust in excess of the model's smooth atomic layers (n_H cm⁻³, the cloud's own gas).
//!
//! Segmentation is a small dendrogram. Connected voxels above the boundary density form trunks;
//! each region is split into its sub-regions above twice the density when two or more of them are
//! clouds on their own (detected under the completeness rule), the region's remaining voxels going
//! to the nearest such sub-region (a multi-source breadth-first fill). A region that does not split
//! is one cloud. A cloud is **detected**, and so catalogued, when its solid angle is at least
//! Ω_min and its mean surface density at least Σ_min, so every cloud of mass ≥ Σ_min Ω_min d² is
//! found: the completeness rule of ADR 0002.

use gx_core::healpix;
use std::collections::{HashMap, VecDeque};
use std::f64::consts::PI;

/// Thresholds of one segmentation.
#[derive(Clone, Copy, Debug)]
pub struct Thresholds {
    /// Boundary of a cloud: hydrogen density of the excess dust (cm⁻³).
    pub boundary_density_cm3: f64,
    /// Each level of the dendrogram multiplies the density by this.
    pub level_factor: f64,
    pub max_levels: u32,
    /// Minimum mean surface density (M☉ pc⁻², hydrogen only).
    pub sigma_min_solar_pc2: f64,
    /// Minimum solid angle (sr).
    pub omega_min_sr: f64,
    /// Visual extinction through a cloud above which its gas is molecular (mag).
    pub molecular_av: f64,
    /// R_V that turns E(B−V) into A_V.
    pub rv: f64,
}

/// A distance-shelled HEALPix grid of one dust map.
pub struct Grid {
    pub nside: u32,
    pub npix: usize,
    /// Shell boundaries (pc), one more than the shells.
    pub edges: Vec<f64>,
    /// Map reddening per parsec, E(B−V) pc⁻¹, `[shell * npix + pixel]`.
    pub raw: Vec<f32>,
    /// Hydrogen density of the dust in excess of the smooth medium (cm⁻³), same layout.
    pub excess: Vec<f32>,
    /// Hydrogen mass (M☉) per unit `excess` in each shell's voxel: volume × n_H → M☉.
    pub mass_per_density: Vec<f64>,
    /// N_H/E(B−V) (cm⁻² mag⁻¹) of cloud gas at a heliocentric position (pc).
    hydrogen_per_reddening: Box<dyn Fn([f64; 3]) -> f64 + Sync>,
    neighbours: Vec<[u32; 8]>,
    mark: Vec<u32>,
    generation: u32,
}

/// One segmented cloud, measured.
#[derive(Clone, Debug)]
pub struct Cloud {
    /// Heliocentric Galactic Cartesian centroid (pc; x toward l = 0, y toward l = 90°, z north).
    pub centroid: [f64; 3],
    /// Mass-weighted mean distance (pc).
    pub distance: f64,
    /// Hydrogen mass of the excess dust (M☉).
    pub mass: f64,
    /// Solid angle (sr).
    pub omega: f64,
    /// Hydrogen mass behind more than `molecular_av` of extinction (M☉).
    pub molecular_mass: f64,
    /// Solid angle of the molecular part (sr).
    pub molecular_omega: f64,
    pub voxels: usize,
}

impl Cloud {
    pub fn sigma(&self) -> f64 {
        self.mass / (self.omega * self.distance * self.distance)
    }

    /// Projected radius `d √(Ω/π)` (pc).
    pub fn radius(&self) -> f64 {
        self.distance * (self.omega / PI).sqrt()
    }

    pub fn molecular_radius(&self) -> f64 {
        self.distance * (self.molecular_omega / PI).sqrt()
    }

    pub fn detected(&self, t: &Thresholds) -> bool {
        self.omega >= t.omega_min_sr && self.sigma() >= t.sigma_min_solar_pc2
    }
}

/// Angular neighbours of every NESTED pixel: the pixels one pixel width away in eight directions.
fn pixel_neighbours(nside: u32) -> Vec<[u32; 8]> {
    let npix = healpix::pixel_count(nside) as usize;
    let width = healpix::pixel_area(nside).sqrt();
    (0..npix)
        .map(|p| {
            let c = healpix::pix2vec_nest(nside, p as u64);
            // Local east and north on the sphere (any perpendicular pair at the poles).
            let mut east = [-c[1], c[0], 0.0];
            let norm = (east[0] * east[0] + east[1] * east[1]).sqrt();
            if norm < 1e-9 {
                east = [1.0, 0.0, 0.0];
            } else {
                east = [east[0] / norm, east[1] / norm, 0.0];
            }
            let north = [c[1] * east[2] - c[2] * east[1], c[2] * east[0] - c[0] * east[2], c[0] * east[1] - c[1] * east[0]];
            let mut out = [u32::MAX; 8];
            let mut n = 0;
            for k in 0..8 {
                let a = k as f64 * PI / 4.0;
                let (ca, sa) = (a.cos() * width, a.sin() * width);
                let v = [c[0] + ca * east[0] + sa * north[0], c[1] + ca * east[1] + sa * north[1], c[2] + ca * east[2] + sa * north[2]];
                let q = healpix::vec2pix_nest(nside, v) as u32;
                if q as usize != p && !out[..n].contains(&q) {
                    out[n] = q;
                    n += 1;
                }
            }
            out
        })
        .collect()
}

impl Grid {
    pub fn new(
        nside: u32,
        edges: Vec<f64>,
        raw: Vec<f32>,
        excess: Vec<f32>,
        hydrogen_per_reddening: Box<dyn Fn([f64; 3]) -> f64 + Sync>,
    ) -> Grid {
        let npix = healpix::pixel_count(nside) as usize;
        assert_eq!(raw.len(), npix * (edges.len() - 1));
        assert_eq!(excess.len(), raw.len());
        let omega = healpix::pixel_area(nside);
        let pc3_cm3 = gx_core::units::PC_CM.powi(3);
        let mass_per_density = edges
            .windows(2)
            .map(|e| omega * (e[1].powi(3) - e[0].powi(3)) / 3.0 * pc3_cm3 * gx_core::units::HYDROGEN_MASS / gx_core::units::M_SUN)
            .collect();
        let len = raw.len();
        Grid {
            nside,
            npix,
            edges,
            raw,
            excess,
            mass_per_density,
            hydrogen_per_reddening,
            neighbours: pixel_neighbours(nside),
            mark: vec![0; len],
            generation: 0,
        }
    }

    pub fn shells(&self) -> usize {
        self.edges.len() - 1
    }

    fn for_neighbours(&self, v: u32, mut f: impl FnMut(u32)) {
        let (shell, pix) = (v as usize / self.npix, v as usize % self.npix);
        if shell > 0 {
            f(v - self.npix as u32);
        }
        if shell + 1 < self.shells() {
            f(v + self.npix as u32);
        }
        let base = (shell * self.npix) as u32;
        for &q in &self.neighbours[pix] {
            if q == u32::MAX {
                break;
            }
            f(base + q);
        }
    }

    fn next_generation(&mut self) -> u32 {
        if self.generation >= u32::MAX - 4 {
            self.mark.fill(0);
            self.generation = 0;
        }
        self.generation += 2;
        self.generation
    }

    /// Connected components of the voxels in `set` (all of them when `None`) whose excess density
    /// is at least `threshold`.
    fn components(&mut self, set: Option<&[u32]>, threshold: f32) -> Vec<Vec<u32>> {
        let g = self.next_generation();
        let (inside, seen) = (g, g + 1);
        let mut seeds = Vec::new();
        match set {
            Some(set) => {
                for &v in set {
                    if self.excess[v as usize] >= threshold {
                        self.mark[v as usize] = inside;
                        seeds.push(v);
                    }
                }
            }
            None => {
                for (v, &n) in self.excess.iter().enumerate() {
                    if n >= threshold {
                        self.mark[v] = inside;
                        seeds.push(v as u32);
                    }
                }
            }
        }
        let mut out = Vec::new();
        let mut queue = VecDeque::new();
        for s in seeds {
            if self.mark[s as usize] != inside {
                continue;
            }
            self.mark[s as usize] = seen;
            let mut component = vec![s];
            queue.push_back(s);
            while let Some(v) = queue.pop_front() {
                let mut found = Vec::new();
                self.for_neighbours(v, |w| {
                    if self.mark[w as usize] == inside {
                        found.push(w);
                    }
                });
                for w in found {
                    if self.mark[w as usize] == inside {
                        self.mark[w as usize] = seen;
                        component.push(w);
                        queue.push_back(w);
                    }
                }
            }
            out.push(component);
        }
        out
    }

    /// Split `territory` among `cores` (disjoint subsets of it) by breadth-first growth from all
    /// cores at once; voxels the growth cannot reach go to no core.
    fn partition(&mut self, territory: &[u32], cores: &[Vec<u32>]) -> Vec<Vec<u32>> {
        let g = self.next_generation();
        for &v in territory {
            self.mark[v as usize] = g;
        }
        // Owner is encoded in the mark as g + 2 + index; reserve the generations it uses.
        let base = g + 2;
        self.generation = base + cores.len() as u32;
        let mut out: Vec<Vec<u32>> = cores.to_vec();
        let mut queue = VecDeque::new();
        for (k, core) in cores.iter().enumerate() {
            for &v in core {
                self.mark[v as usize] = base + k as u32;
                queue.push_back(v);
            }
        }
        while let Some(v) = queue.pop_front() {
            let owner = self.mark[v as usize];
            let mut found = Vec::new();
            self.for_neighbours(v, |w| {
                if self.mark[w as usize] == g {
                    found.push(w);
                }
            });
            for w in found {
                if self.mark[w as usize] == g {
                    self.mark[w as usize] = owner;
                    out[(owner - base) as usize].push(w);
                    queue.push_back(w);
                }
            }
        }
        out
    }

    /// Per-pixel sums over `voxels`: (pixel, hydrogen mass, mass × distance, cloud column cm⁻², map A_V).
    fn pixel_sums(&self, voxels: &[u32], t: &Thresholds) -> Vec<(usize, f64, f64, f64, f64)> {
        let mut sorted: Vec<u32> = voxels.to_vec();
        sorted.sort_unstable_by_key(|&v| (v as usize % self.npix, v));
        let mut out: Vec<(usize, f64, f64, f64, f64)> = Vec::new();
        for v in sorted {
            let (shell, pix) = (v as usize / self.npix, v as usize % self.npix);
            let (r0, r1) = (self.edges[shell], self.edges[shell + 1]);
            let n = self.excess[v as usize].max(0.0) as f64;
            let m = n * self.mass_per_density[shell];
            if out.last().is_none_or(|p| p.0 != pix) {
                out.push((pix, 0.0, 0.0, 0.0, 0.0));
            }
            let p = out.last_mut().unwrap();
            p.1 += m;
            p.2 += m * 0.5 * (r0 + r1);
            p.3 += n * (r1 - r0) * gx_core::units::PC_CM;
            p.4 += self.raw[v as usize].max(0.0) as f64 * (r1 - r0) * t.rv;
        }
        out
    }

    /// The molecular share of the cloud gas on each sight line through `voxels` (a whole complex):
    /// the gas behind more than `molecular_av` of the map's extinction through the complex. The
    /// map's whole column shields; the complex holds only its excess over the smooth medium.
    fn molecular_shares(&self, voxels: &[u32], t: &Thresholds) -> HashMap<usize, f64> {
        self.pixel_sums(voxels, t)
            .into_iter()
            .filter(|&(_, m, _, _, av)| av > t.molecular_av && m > 0.0)
            .map(|(pix, m, mr, column, av)| {
                let at = healpix::pix2vec_nest(self.nside, pix as u64).map(|c| c * mr / m);
                let cloud_av = column * t.rv / (self.hydrogen_per_reddening)(at);
                (pix, ((av - t.molecular_av) / cloud_av).min(1.0))
            })
            .collect()
    }

    /// Measure the cloud made of `voxels`, its molecular gas from `shares` (by default, the
    /// cloud's own sight lines).
    pub fn measure(&self, voxels: &[u32], t: &Thresholds, shares: Option<&HashMap<usize, f64>>) -> Cloud {
        let own;
        let shares = match shares {
            Some(s) => s,
            None => {
                own = self.molecular_shares(voxels, t);
                &own
            }
        };
        let omega_pix = healpix::pixel_area(self.nside);
        let (mut mass, mut weighted_r, mut molecular_mass, mut molecular_pixels) = (0.0, 0.0, 0.0, 0usize);
        let mut centroid = [0.0; 3];
        let sums = self.pixel_sums(voxels, t);
        for &(pix, m, mr, _, _) in &sums {
            let dir = healpix::pix2vec_nest(self.nside, pix as u64);
            mass += m;
            weighted_r += mr;
            for k in 0..3 {
                centroid[k] += mr * dir[k];
            }
            if let Some(&share) = shares.get(&pix) {
                molecular_mass += m * share;
                molecular_pixels += 1;
            }
        }
        let inv = if mass > 0.0 { 1.0 / mass } else { 0.0 };
        Cloud {
            centroid: centroid.map(|c| c * inv),
            distance: weighted_r * inv,
            mass,
            omega: sums.len() as f64 * omega_pix,
            molecular_mass,
            molecular_omega: molecular_pixels as f64 * omega_pix,
            voxels: voxels.len(),
        }
    }

    /// Mass, distance and solid angle only (for detection while splitting).
    fn detected(&self, voxels: &[u32], t: &Thresholds) -> bool {
        self.measure(voxels, t, Some(&HashMap::new())).detected(t)
    }

    /// Segment the whole grid into detected clouds.
    pub fn segment(&mut self, t: &Thresholds) -> Vec<Cloud> {
        let trunks = self.components(None, t.boundary_density_cm3 as f32);
        if std::env::var("GX_SEGMENT_DEBUG").is_ok() {
            let mut m: Vec<Cloud> = trunks.iter().map(|c| self.measure(c, t, None)).collect();
            m.sort_by(|a, b| b.mass.total_cmp(&a.mass));
            eprintln!("{} trunks; {} with Ω ≥ Ω_min", m.len(), m.iter().filter(|c| c.omega >= t.omega_min_sr).count());
            for c in m.iter().take(25) {
                eprintln!("  M {:.3e} d {:.0} Ω {:.3} deg² Σ {:.2} R {:.1} mol {:.2e} voxels {}", c.mass, c.distance, c.omega * 3282.8, c.sigma(), c.radius(), c.molecular_mass, c.voxels);
            }
            let mut sig: Vec<f64> = m.iter().filter(|c| c.omega >= t.omega_min_sr).map(|c| c.sigma()).collect();
            sig.sort_by(f64::total_cmp);
            if !sig.is_empty() {
                eprintln!("Σ of trunks with Ω ≥ Ω_min: 10% {:.2} 50% {:.2} 90% {:.2} 99% {:.2}", sig[sig.len() / 10], sig[sig.len() / 2], sig[sig.len() * 9 / 10], sig[sig.len() * 99 / 100]);
            }
        }
        let mut clouds = Vec::new();
        for trunk in trunks {
            if !self.detected(&trunk, t) {
                continue;
            }
            let shares = self.molecular_shares(&trunk, t);
            let mut leaves = Vec::new();
            self.split(trunk, 0, t, &mut leaves);
            clouds.extend(leaves.iter().map(|leaf| self.measure(leaf, t, Some(&shares))));
        }
        clouds
    }

    fn split(&mut self, territory: Vec<u32>, level: u32, t: &Thresholds, out: &mut Vec<Vec<u32>>) {
        let mut level = level;
        loop {
            if level >= t.max_levels {
                break;
            }
            let threshold = (t.boundary_density_cm3 * t.level_factor.powi(level as i32 + 1)) as f32;
            let children: Vec<Vec<u32>> =
                self.components(Some(&territory), threshold).into_iter().filter(|c| self.detected(c, t)).collect();
            match children.len() {
                0 => break,
                // One detected child: keep the whole territory and look for splits deeper down.
                1 => level += 1,
                _ => {
                    let parts = self.partition(&territory, &children);
                    for part in parts {
                        self.split(part, level + 1, t, out);
                    }
                    return;
                }
            }
                    }
        out.push(territory);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn thresholds() -> Thresholds {
        Thresholds {
            boundary_density_cm3: 1.0,
            level_factor: 2.0,
            max_levels: 6,
            sigma_min_solar_pc2: 0.0,
            omega_min_sr: 0.0,
            molecular_av: 1.0,
            rv: 3.1,
        }
    }

    /// A grid with two dense blobs joined by a bridge just above the boundary density splits in two.
    #[test]
    fn two_blobs_on_one_trunk_split_and_share_the_trunk() {
        let nside = 8;
        let npix = healpix::pixel_count(nside) as usize;
        let edges: Vec<f64> = (0..=10).map(|k| 100.0 + 10.0 * k as f64).collect();
        let shells = edges.len() - 1;
        let mut excess = vec![0.0f32; npix * shells];
        let a = healpix::ang2pix_nest(nside, 0.0, 0.0) as usize;
        let b = healpix::ang2pix_nest(nside, 0.0, 0.5) as usize;
        let bridge: Vec<usize> = (0..=10).map(|k| healpix::ang2pix_nest(nside, 0.0, 0.05 * k as f64) as usize).collect();
        for &p in &bridge {
            excess[5 * npix + p] = 1.5;
        }
        excess[5 * npix + a] = 20.0;
        excess[5 * npix + b] = 20.0;
        let raw = excess.iter().map(|&n| n * 1e-3).collect();
        let mut grid = Grid::new(nside, edges, raw, excess, Box::new(|_| 5e21));
        let clouds = grid.segment(&thresholds());
        assert_eq!(clouds.len(), 2, "{clouds:?}");
        let total: usize = clouds.iter().map(|c| c.voxels).sum();
        let mut unique = bridge.clone();
        unique.extend([a, b]);
        unique.sort();
        unique.dedup();
        assert_eq!(total, unique.len(), "every trunk voxel belongs to one cloud");
    }

    #[test]
    fn a_cloud_is_measured_from_its_voxels() {
        let nside = 4;
        let npix = healpix::pixel_count(nside) as usize;
        let edges = vec![99.0, 101.0];
        let mut excess = vec![0.0f32; npix];
        let mut raw = vec![0.0f32; npix];
        // Excess column 10 cm⁻³ × 2 pc = 6.17e19 cm⁻², A_V 0.0383 at 5e21 cm⁻² per E(B−V); the raw
        // map's A_V is 0.01 pc⁻¹ × 2 pc × 3.1 = 0.062 mag through it, so 0.062 − 0.05 = 0.012 of
        // the cloud's 0.0383 mag is molecular.
        excess[0] = 10.0;
        raw[0] = 0.01;
        let grid = Grid::new(nside, edges, raw, excess, Box::new(|_| 5e21));
        let c = grid.measure(&[0], &thresholds(), None);
        assert!((c.distance - 100.0).abs() < 1e-9);
        let expected_mass = 10.0 * grid.mass_per_density[0];
        assert!((c.mass / expected_mass - 1.0).abs() < 1e-12);
        let t = Thresholds { molecular_av: 0.05, ..thresholds() };
        let c = grid.measure(&[0], &t, None);
        let cloud_av = 10.0 * 2.0 * gx_core::units::PC_CM * 3.1 / 5e21;
        assert!((c.molecular_mass / c.mass - (0.062 - 0.05) / cloud_av).abs() < 1e-6, "{}", c.molecular_mass / c.mass);
        assert!((c.omega - healpix::pixel_area(nside)).abs() < 1e-15);
    }
}
