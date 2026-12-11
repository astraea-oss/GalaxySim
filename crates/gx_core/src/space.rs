//! Galaxy coordinates in parsecs (Galactocentric, the Sun at x = 8178 pc) and their cells.

/// Sampling cell edge (Python `model.CELL_PC`).
pub const CELL_PC: f64 = 16.0;
/// Map sector edge (Python `sectors.LEAF_PC`).
pub const SECTOR_PC: f64 = 2000.0;

fn index(point: [f64; 3], edge: f64) -> [i64; 3] {
    point.map(|axis| libm::floor(axis / edge) as i64)
}

/// The 16 pc sampling cell containing a point (matches Python `floor(axis / CELL_PC)`).
pub fn cell_of(point_pc: [f64; 3]) -> [i64; 3] {
    index(point_pc, CELL_PC)
}

/// The 2 kpc map sector containing a point (matches Python `sectors.sector_key`).
pub fn sector_of(point_pc: [f64; 3]) -> [i64; 3] {
    index(point_pc, SECTOR_PC)
}
