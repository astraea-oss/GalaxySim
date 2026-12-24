//! Local Bubble rows (#49): the catalogued medium nearest Sol, measured through the public queries
//! against the tables it was built from and the published values those tables reproduce.

use gx_core::healpix;
use gx_core::units::{HYDROGEN_MASS, M_SUN, PC_CM};
use gx_galaxy::medium::{Medium, Phase};
use gx_galaxy::model::SUN;
use libm::{cos, log10, sin};
use serde_json::Value;

/// Radial step (pc) of the shell-mass integral: a seventh of O'Neill et al. 2024's 7 pc smoothing.
const SHELL_STEP_PC: f64 = 1.0;
/// O'Neill et al. 2024's mass convention: hydrogen ×1.37 for helium.
const ONEILL_HELIUM: f64 = 1.37;

fn table(text: &str) -> Value {
    serde_json::from_str(text).expect("committed local table")
}

/// A galactocentric point `distance_pc` from the Sun along heliocentric unit vector `u`.
fn along(u: [f64; 3], distance_pc: f64) -> [f64; 3] {
    [SUN[0] - distance_pc * u[0], SUN[1] + distance_pc * u[1], SUN[2] + distance_pc * u[2]]
}

/// The medium's gas mass (M☉, O'Neill's convention of hydrogen ×1.37) between the Local Bubble
/// shell's inner and outer edges, every phase, by the point query on 1 pc radial steps along each
/// N_side 32 direction of `data/local_bubble.json`.
pub fn shell_mass(medium: &Medium) -> f64 {
    let bubble = table(include_str!("../../../../data/local_bubble.json"));
    let nside = bubble["nside"].as_u64().unwrap() as u32;
    let area = healpix::pixel_area(nside);
    let mut volume_density = 0.0; // Σ n r² dr dΩ, cm⁻³ pc³
    for (p, row) in bubble["pixels"].as_array().unwrap().iter().enumerate() {
        let (inner, outer) = (row[0].as_f64().unwrap(), row[2].as_f64().unwrap());
        let u = healpix::pix2vec_nest(nside, p as u64);
        let steps = ((outer - inner) / SHELL_STEP_PC).ceil().max(1.0) as usize;
        let dr = (outer - inner) / steps as f64;
        for k in 0..steps {
            let r = inner + (k as f64 + 0.5) * dr;
            volume_density += medium.sample(along(u, r), 0.0).density.total() * r * r * dr * area;
        }
    }
    volume_density * PC_CM.powi(3) * HYDROGEN_MASS * ONEILL_HELIUM / M_SUN
}

/// Median over Linsky et al. 2022's sight lines within 10 pc of log₁₀(model neutral hydrogen column
/// / measured column): the line query from the Sun to each star, atomic phases only.
pub fn neutral_column_offset(medium: &Medium) -> f64 {
    let clouds = table(include_str!("../../../../data/local_clouds.json"));
    let mut offsets: Vec<f64> = clouds["sight_lines"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| {
            let (l, b) = (s["l_deg"].as_f64().unwrap().to_radians(), s["b_deg"].as_f64().unwrap().to_radians());
            let u = [cos(l) * cos(b), sin(l) * cos(b), sin(b)];
            let c = medium.column(SUN, along(u, s["distance_pc"].as_f64().unwrap()));
            log10((c.phase[Phase::ColdAtomic] + c.phase[Phase::WarmAtomic]) / s["hydrogen_cm2"].as_f64().unwrap())
        })
        .collect();
    offsets.sort_by(f64::total_cmp);
    let n = offsets.len();
    0.5 * (offsets[(n - 1) / 2] + offsets[n / 2])
}
