//! The **Galactic magnetic field**: the Unger & Farrar 2023 coherent field (UF23; Unger & Farrar
//! 2024, ApJ 970, 95, arXiv:2311.12120) and the Unger & Farrar 2026 isotropic random field (UF26,
//! "The Random Magnetic Field of the Milky Way", arXiv:2608.21293 v2), in the sim's frame.
//!
//! The coherent field is a port of the authors' reference implementation, `UF23Field.cc` of
//! <https://github.com/MichaelUnger/GalacticMagneticFieldUF23> (Zenodo 10.5281/zenodo.10627090),
//! which carries this notice:
//!
//! > BSD 2-Clause License. Copyright (c) 2024, Michael Unger and Glennys R. Farrar.
//! > Redistribution and use in source and binary forms, with or without modification, are permitted
//! > provided that the following conditions are met: 1. Redistributions of source code must retain
//! > the above copyright notice, this list of conditions and the following disclaimer.
//! > 2. Redistributions in binary form must reproduce the above copyright notice, this list of
//! > conditions and the following disclaimer in the documentation and/or other materials provided
//! > with the distribution. THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS
//! > IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES
//! > OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
//! > COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
//! > EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE
//! > GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
//! > ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
//! > NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF
//! > THE POSSIBILITY OF SUCH DAMAGE.
//!
//! The parameters below are the reference code's (Table 3 of the paper to more digits), and the
//! integration tests check the port against the reference code's own test values for all eight
//! variants at nine positions.

use libm::{acos, atan2, cos, exp, fabs, log, pow, sin, sqrt, tan};
use std::f64::consts::{PI, TAU};

/// UF23 puts the Galactic centre at the origin, the Sun on −x and +y toward ℓ = 90°; the sim puts
/// the Sun on +x. The frames differ by the reflection x → −x (a rotation would turn +y around).
pub(super) fn to_uf23_kpc(p_pc: [f64; 3]) -> [f64; 3] {
    [-p_pc[0] * 1e-3, p_pc[1] * 1e-3, p_pc[2] * 1e-3]
}

/// A field vector from the UF23 frame back to the sim's (the reflection again).
pub(super) fn from_uf23(b: [f64; 3]) -> [f64; 3] {
    [-b[0], b[1], b[2]]
}

/// One of the eight UF23 coherent-field models (UF23 Table 2), bracketing today's systematics.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum CoherentField {
    /// The base model: the default.
    Base,
    /// NE2001 thermal electrons with the local clumps kept.
    NeCl,
    /// An exponential, not coasting, poloidal X-field.
    ExpX,
    /// A single local spur in place of the Fourier spiral disc.
    Spur,
    /// Cosmic-ray electrons from a 10 kpc diffusion halo.
    Cre10,
    /// Synchrotron data from the COSMOGLOBE analysis.
    SynCg,
    /// A toroidal halo derived from the shear of the poloidal field.
    TwistX,
    /// Rotation measures with the "nebula" correction.
    NebCor,
}

impl CoherentField {
    pub const ALL: [CoherentField; 8] = [
        CoherentField::Base,
        CoherentField::NeCl,
        CoherentField::ExpX,
        CoherentField::Spur,
        CoherentField::Cre10,
        CoherentField::SynCg,
        CoherentField::TwistX,
        CoherentField::NebCor,
    ];
}

/// One of the two UF26 random-field models (UF26 Table 2).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum RandomField {
    /// An exponential disc (expDisk): b⊙ = 4.4 µG, 1/e height 1.0 kpc, scale length 15 kpc.
    Disk,
    /// A disc plus an inner annulus at 4.5 kpc (ringDisk): b⊙ = 4.1 µG, 1/e height 0.9 kpc. The
    /// default: the annulus stands for the turbulence of the molecular ring and bar end, where the
    /// sim's bar ends at 5 kpc and UF23's disc spiral is cut off.
    Ring,
}

impl RandomField {
    pub const ALL: [RandomField; 2] = [RandomField::Disk, RandomField::Ring];
}

/// Which members of the published field ensembles the medium uses. The default is UF23 base with
/// the UF26 ring model; goldens move only when the choice changes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct FieldModel {
    pub coherent: CoherentField,
    pub random: RandomField,
}

impl Default for FieldModel {
    fn default() -> Self {
        FieldModel { coherent: CoherentField::Base, random: RandomField::Ring }
    }
}

/// The **Galactic magnetic field** at a point (µG), in the sim's galactocentric frame.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct MagneticField {
    /// The coherent (regular) field vector, µG: what rotation measures see.
    pub coherent: [f64; 3],
    /// RMS (µG) of the striated random field: fluctuations along the coherent field lines that
    /// raise polarised synchrotron but cancel in rotation measures. UF23's striation factor ξ
    /// multiplies the coherent field to (1 + ξ)B in polarised intensity, so this is
    /// |B| √((1 + ξ)² − 1).
    pub striated_rms: f64,
    /// RMS (µG) of the isotropic random field: UF26, plus the field inside the **Fermi bubbles**.
    pub random_rms: f64,
}

impl MagneticField {
    /// Total RMS field strength (µG): √(|B|² + b²_striated + b²_random).
    pub fn total_rms(&self) -> f64 {
        sqrt(self.coherent_strength_sq() + self.striated_rms * self.striated_rms + self.random_rms * self.random_rms)
    }

    /// Mean square of the field component perpendicular to a unit direction `n` (µG²): the coherent
    /// and striated field across `n`, plus two thirds of the isotropic random field's.
    pub fn perpendicular_sq(&self, n: [f64; 3]) -> f64 {
        let b = self.coherent;
        let along = b[0] * n[0] + b[1] * n[1] + b[2] * n[2];
        let b_sq = self.coherent_strength_sq();
        let ordered = if b_sq > 0.0 { (b_sq + self.striated_rms * self.striated_rms) * (1.0 - along * along / b_sq) } else { 0.0 };
        ordered + 2.0 / 3.0 * self.random_rms * self.random_rms
    }

    fn coherent_strength_sq(&self) -> f64 {
        self.coherent.iter().map(|c| c * c).sum()
    }
}

/// UF23 model parameters (kpc, µG, radians, Myr), named as in `UF23Field.h`.
#[derive(Clone, Copy, Debug)]
struct Uf23 {
    disk_b: [f64; 3],
    disk_h: f64,
    disk_phase: [f64; 3],
    disk_pitch: f64,
    disk_w: f64,
    poloidal_a: f64,
    poloidal_b: f64,
    poloidal_p: f64,
    poloidal_r: f64,
    poloidal_w: f64,
    poloidal_z: f64,
    spur_center: f64,
    spur_length: f64,
    spur_width: f64,
    striation: f64,
    toroidal_bn: f64,
    toroidal_bs: f64,
    toroidal_r: f64,
    toroidal_w: f64,
    toroidal_z: f64,
    twisting_time: f64,
    spur: bool,
    twisted: bool,
    exponential_x: bool,
}

const DEG: f64 = PI / 180.0;
/// All but expX have a → ∞ (UF23 eq. 38); the reference code uses 1 Gpc.
const GPC_KPC: f64 = 1e6;
/// UF23's maximum Galactocentric radius (kpc): the reference code's default; the field is 0 beyond.
const UF23_MAX_RADIUS_KPC: f64 = 30.0;

const ZERO: Uf23 = Uf23 {
    disk_b: [0.0; 3],
    disk_h: 0.0,
    disk_phase: [0.0; 3],
    disk_pitch: 0.0,
    disk_w: 0.0,
    poloidal_a: GPC_KPC,
    poloidal_b: 0.0,
    poloidal_p: 0.0,
    poloidal_r: 0.0,
    poloidal_w: 0.0,
    poloidal_z: 0.0,
    spur_center: 0.0,
    spur_length: 0.0,
    spur_width: 0.0,
    striation: 0.0,
    toroidal_bn: 0.0,
    toroidal_bs: 0.0,
    toroidal_r: 0.0,
    toroidal_w: 0.0,
    toroidal_z: 0.0,
    twisting_time: 0.0,
    spur: false,
    twisted: false,
    exponential_x: false,
};

impl Uf23 {
    fn new(model: CoherentField) -> Uf23 {
        match model {
            CoherentField::Base => Uf23 {
                disk_b: [1.0878565e+00, 2.6605034e+00, 3.1166311e+00],
                disk_h: 7.9408965e-01,
                disk_phase: [2.6316589e+02 * DEG, 9.7782269e+01 * DEG, 3.5112281e+01 * DEG],
                disk_pitch: 1.0106900e+01 * DEG,
                disk_w: 1.0720909e-01,
                poloidal_b: 9.7775487e-01,
                poloidal_p: 1.4266186e+00,
                poloidal_r: 7.2925417e+00,
                poloidal_w: 1.1188158e-01,
                poloidal_z: 4.4597373e+00,
                striation: 3.4557571e-01,
                toroidal_bn: 3.2556760e+00,
                toroidal_bs: -3.0914569e+00,
                toroidal_r: 1.0193815e+01,
                toroidal_w: 1.6936993e+00,
                toroidal_z: 4.0242749e+00,
                ..ZERO
            },
            CoherentField::Cre10 => Uf23 {
                disk_b: [1.2035697e+00, 2.7478490e+00, 3.2104342e+00],
                disk_h: 8.0844932e-01,
                disk_phase: [2.6515882e+02 * DEG, 9.8211313e+01 * DEG, 3.5944588e+01 * DEG],
                disk_pitch: 1.0162759e+01 * DEG,
                disk_w: 1.0824003e-01,
                poloidal_b: 9.6938453e-01,
                poloidal_p: 1.4150957e+00,
                poloidal_r: 7.2987296e+00,
                poloidal_w: 1.0923051e-01,
                poloidal_z: 4.5748332e+00,
                striation: 2.4950386e-01,
                toroidal_bn: 3.7308133e+00,
                toroidal_bs: -3.5039958e+00,
                toroidal_r: 1.0407507e+01,
                toroidal_w: 1.7398375e+00,
                toroidal_z: 2.9272800e+00,
                ..ZERO
            },
            CoherentField::NebCor => Uf23 {
                disk_b: [1.4081935e+00, 3.5292400e+00, 4.1290147e+00],
                disk_h: 8.1151971e-01,
                disk_phase: [2.6447529e+02 * DEG, 9.7572660e+01 * DEG, 3.6403798e+01 * DEG],
                disk_pitch: 1.0151183e+01 * DEG,
                disk_w: 1.1863734e-01,
                poloidal_b: 1.3485916e+00,
                poloidal_p: 1.3414395e+00,
                poloidal_r: 7.2473841e+00,
                poloidal_w: 1.4318227e-01,
                poloidal_z: 4.8242603e+00,
                striation: 3.8610837e-10,
                toroidal_bn: 4.6491142e+00,
                toroidal_bs: -4.5006610e+00,
                toroidal_r: 1.0205288e+01,
                toroidal_w: 1.7004868e+00,
                toroidal_z: 3.5557767e+00,
                ..ZERO
            },
            CoherentField::NeCl => Uf23 {
                disk_b: [1.4259645e+00, 1.3543223e+00, 3.4390669e+00],
                disk_h: 6.7405199e-01,
                disk_phase: [1.9961898e+02 * DEG, 1.3541461e+02 * DEG, 6.4909767e+01 * DEG],
                disk_pitch: 1.1867859e+01 * DEG,
                disk_w: 6.1162799e-02,
                poloidal_b: 9.8387831e-01,
                poloidal_p: 1.6773615e+00,
                poloidal_r: 7.4084361e+00,
                poloidal_w: 1.4168192e-01,
                poloidal_z: 3.6521188e+00,
                striation: 3.3600213e-01,
                toroidal_bn: 2.6256593e+00,
                toroidal_bs: -2.5699466e+00,
                toroidal_r: 1.0134257e+01,
                toroidal_w: 1.1547728e+00,
                toroidal_z: 4.5585463e+00,
                ..ZERO
            },
            CoherentField::Spur => Uf23 {
                disk_b: [-4.2993328e+00, 0.0, 0.0],
                disk_h: 7.5019749e-01,
                disk_phase: [1.5589875e+02 * DEG, 0.0, 0.0],
                disk_pitch: 1.2074432e+01 * DEG,
                disk_w: 1.2263120e-01,
                poloidal_b: 9.9302987e-01,
                poloidal_p: 1.3982374e+00,
                poloidal_r: 7.1973387e+00,
                poloidal_w: 1.2262244e-01,
                poloidal_z: 4.4853270e+00,
                spur_center: 1.5718686e+02 * DEG,
                spur_length: 3.1839577e+01 * DEG,
                spur_width: 1.0318114e+01 * DEG,
                striation: 3.3022369e-01,
                toroidal_bn: 2.9286724e+00,
                toroidal_bs: -2.5979895e+00,
                toroidal_r: 9.7536425e+00,
                toroidal_w: 1.4210055e+00,
                toroidal_z: 6.0941229e+00,
                spur: true,
                ..ZERO
            },
            CoherentField::SynCg => Uf23 {
                disk_b: [8.1386878e-01, 2.0586930e+00, 2.9437335e+00],
                disk_h: 6.2172353e-01,
                disk_phase: [2.2988551e+02 * DEG, 9.7388282e+01 * DEG, 3.2927367e+01 * DEG],
                disk_pitch: 9.9034844e+00 * DEG,
                disk_w: 6.6517521e-02,
                poloidal_b: 8.0883734e-01,
                poloidal_p: 1.5820957e+00,
                poloidal_r: 7.4625235e+00,
                poloidal_w: 1.5003765e-01,
                poloidal_z: 3.5338550e+00,
                striation: 6.3434763e-01,
                toroidal_bn: 2.3991193e+00,
                toroidal_bs: -2.0919944e+00,
                toroidal_r: 9.4227834e+00,
                toroidal_w: 9.1608418e-01,
                toroidal_z: 5.5844594e+00,
                ..ZERO
            },
            CoherentField::TwistX => Uf23 {
                disk_b: [1.3741995e+00, 2.0089881e+00, 1.5212463e+00],
                disk_h: 9.3806180e-01,
                disk_phase: [2.3560316e+02 * DEG, 1.0189856e+02 * DEG, 5.6187572e+01 * DEG],
                disk_pitch: 1.2100979e+01 * DEG,
                disk_w: 1.4933338e-01,
                poloidal_b: 6.2793114e-01,
                poloidal_p: 2.3292519e+00,
                poloidal_r: 7.9212358e+00,
                poloidal_w: 2.9056201e-01,
                poloidal_z: 2.6274437e+00,
                striation: 7.7616317e-01,
                twisting_time: 5.4733549e+01,
                twisted: true,
                ..ZERO
            },
            CoherentField::ExpX => {
                let poloidal_a = 6.1938701e+00;
                // Internally ξ is fitted and z = tan(ξ) a.
                let poloidal_xi = 2.0926122e+01 * DEG;
                Uf23 {
                    disk_b: [9.9258148e-01, 2.1821124e+00, 3.1197345e+00],
                    disk_h: 7.1508681e-01,
                    disk_phase: [2.4745741e+02 * DEG, 9.8578879e+01 * DEG, 3.4884485e+01 * DEG],
                    disk_pitch: 1.0027070e+01 * DEG,
                    disk_w: 9.8524736e-02,
                    poloidal_a,
                    poloidal_b: 5.8357990e+00,
                    poloidal_p: 1.9510779e+00,
                    poloidal_r: 2.4994376e+00,
                    poloidal_z: poloidal_a * tan(poloidal_xi),
                    striation: 5.1440500e-01,
                    toroidal_bn: 2.7077434e+00,
                    toroidal_bs: -2.5677104e+00,
                    toroidal_r: 1.0134022e+01,
                    toroidal_w: 2.0956159e+00,
                    toroidal_z: 5.4564991e+00,
                    exponential_x: true,
                    ..ZERO
                }
            }
        }
    }

    /// The coherent field (µG, UF23 frame) at `p` (kpc, UF23 frame). The disc is evaluated at
    /// `disc_z`, the height above the gas mid-plane; the halo at the true height `p[2]`.
    fn field(&self, p: [f64; 3], disc_z: f64) -> [f64; 3] {
        if p[0] * p[0] + p[1] * p[1] + p[2] * p[2] > UF23_MAX_RADIUS_KPC * UF23_MAX_RADIUS_KPC {
            return [0.0; 3];
        }
        let disc = if self.spur { self.spur_field(p[0], p[1], disc_z) } else { self.spiral_field(p[0], p[1], disc_z) };
        let halo = if self.twisted {
            self.twisted_halo_field(p[0], p[1], p[2])
        } else {
            add(self.toroidal_halo_field(p[0], p[1], p[2]), self.poloidal_halo_field(p[0], p[1], p[2]))
        };
        add(disc, halo)
    }

    /// UF23 §5.2.2, eqs. 10–15.
    fn spiral_field(&self, x: f64, y: f64, z: f64) -> [f64; 3] {
        const R_REF: f64 = 5.0;
        const R_INNER: f64 = 5.0;
        const W_INNER: f64 = 0.5;
        const R_OUTER: f64 = 20.0;
        const W_OUTER: f64 = 0.5;
        const R_SCALE: f64 = 1.0;
        let r = sqrt(x * x + y * y);
        if r < f64::MIN_POSITIVE {
            return [0.0; 3];
        }
        let phi = atan2(y, x);
        let hdz = 1.0 - sigmoid(fabs(z), self.disk_h, self.disk_w);
        let r_fac_inner = sigmoid(r, R_INNER, W_INNER);
        let r_fac_outer = 1.0 - sigmoid(r, R_OUTER, W_OUTER);
        let rho = r / R_SCALE;
        // lim ρ → 0 of (1 − e^{−ρ²})/r = r/r_s² (1 − ρ²/2 + …)
        let r_fac = if rho > 1e-8 { (1.0 - exp(-rho * rho)) / r } else { r / (R_SCALE * R_SCALE) * (1.0 - rho * rho / 2.0) };
        let gdr_times_rref_by_r = R_REF * r_fac * r_fac_outer * r_fac_inner;
        let phi0 = phi - log(r / R_REF) / tan(self.disk_pitch);
        let b = self.disk_b[0] * cos(phi0 - self.disk_phase[0])
            + self.disk_b[1] * cos(2.0 * (phi0 - self.disk_phase[1]))
            + self.disk_b[2] * cos(3.0 * (phi0 - self.disk_phase[2]));
        let fac = hdz * gdr_times_rref_by_r;
        cyl_to_cart([b * fac * sin(self.disk_pitch), b * fac * cos(self.disk_pitch), 0.0], x / r, y / r)
    }

    /// UF23 §5.2.3, eqs. 16–18.
    fn spur_field(&self, x: f64, y: f64, z: f64) -> [f64; 3] {
        const R_REF: f64 = 8.2;
        let r = sqrt(x * x + y * y);
        if r < f64::MIN_POSITIVE {
            return [0.0; 3];
        }
        let mut phi = atan2(y, x);
        if phi < 0.0 {
            phi += TAU;
        }
        let tan_pitch = tan(self.disk_pitch);
        let phi_ref = self.disk_phase[0];
        let mut best_i = -2;
        let mut best_dist = -1.0;
        for i in -1..=1 {
            let pphi = phi - phi_ref + i as f64 * TAU;
            let rr = R_REF * exp(pphi * tan_pitch);
            if best_dist < 0.0 || fabs(r - rr) < best_dist {
                best_dist = fabs(r - rr);
                best_i = i;
            }
        }
        if best_i != 0 {
            return [0.0; 3];
        }
        let phi0 = phi - log(r / R_REF) / tan_pitch;
        let delta = delta_phi(phi_ref, phi0) / self.spur_width;
        let b = self.disk_b[0] * exp(-0.5 * delta * delta);
        let w_s = 5.0 * DEG;
        let g_s = 1.0 - sigmoid(fabs(delta_phi(self.spur_center, phi)), self.spur_length, w_s);
        let hd = 1.0 - sigmoid(fabs(z), self.disk_h, self.disk_w);
        let b_s = R_REF / r * b * hd * g_s;
        cyl_to_cart([b_s * sin(self.disk_pitch), b_s * cos(self.disk_pitch), 0.0], x / r, y / r)
    }

    /// UF23 §5.3.1, eq. 21.
    fn toroidal_halo_field(&self, x: f64, y: f64, z: f64) -> [f64; 3] {
        let r = sqrt(x * x + y * y);
        let abs_z = fabs(z);
        let b0 = if z >= 0.0 { self.toroidal_bn } else { self.toroidal_bs };
        let sigmoid_r = sigmoid(r, self.toroidal_r, self.toroidal_w);
        let sigmoid_z = sigmoid(abs_z, self.disk_h, self.disk_w);
        let b_phi = b0 * (1.0 - sigmoid_r) * sigmoid_z * exp(-abs_z / self.toroidal_z);
        let (c, s) = if r > f64::MIN_POSITIVE { (x / r, y / r) } else { (1.0, 0.0) };
        cyl_to_cart([0.0, b_phi, 0.0], c, s)
    }

    /// UF23 §5.3.2, eqs. 28–36 (p = n).
    fn poloidal_halo_field(&self, x: f64, y: f64, z: f64) -> [f64; 3] {
        let r = sqrt(x * x + y * y);
        let p = self.poloidal_p;
        let c = pow(self.poloidal_a / self.poloidal_z, p);
        let a0p = pow(self.poloidal_a, p);
        let rp = pow(r, p);
        let abszp = pow(fabs(z), p);
        let cabszp = c * abszp;
        // √(a² + b) − a is unstable for b ≪ a; b/(√(a² + b) + a) is not.
        let t0 = a0p + cabszp - rp;
        let t1 = sqrt(t0 * t0 + 4.0 * a0p * rp);
        let ap = 2.0 * a0p * rp / (t1 + t0);
        let a = if ap < 0.0 { 0.0 } else { pow(ap, 1.0 / p) };
        let radial = if self.exponential_x { exp(-a / self.poloidal_r) } else { 1.0 - sigmoid(a, self.poloidal_r, self.poloidal_w) };
        let bzz = self.poloidal_b * radial;
        let r_over_a = 1.0 / pow(2.0 * a0p / (t1 + t0), 1.0 / p);
        let sign_z = if z < 0.0 { -1.0 } else { 1.0 };
        let br = bzz * c * a / r_over_a * sign_z * pow(fabs(z), p - 1.0) / t1;
        let bz = bzz * pow(r_over_a, p - 2.0) * (ap + a0p) / t1;
        if r < f64::MIN_POSITIVE { [0.0, 0.0, bz] } else { cyl_to_cart([br, 0.0, bz], x / r, y / r) }
    }

    /// UF23 §5.3.3, eqs. 43–47: the toroidal field from the shear of the poloidal one.
    fn twisted_halo_field(&self, x: f64, y: f64, z: f64) -> [f64; 3] {
        let r = sqrt(x * x + y * y);
        let (cos_phi, sin_phi) = if r > f64::MIN_POSITIVE { (x / r, y / r) } else { (1.0, 0.0) };
        let bx = self.poloidal_halo_field(x, y, z);
        let cyl = cart_to_cyl(bx, cos_phi, sin_phi);
        let (b_r, b_z) = (cyl[0], cyl[2]);
        let mut b_phi = 0.0;
        if self.twisting_time != 0.0 && r != 0.0 {
            // Rotation curve (fit to Reid et al. 2014): −240 km/s in kpc/Myr.
            const KM_PER_KPC: f64 = 3.0856775807e+16;
            const SECONDS_PER_MYR: f64 = 1e6 * 60.0 * 60.0 * 24.0 * 365.25;
            let v0 = -240.0 * SECONDS_PER_MYR / KM_PER_KPC;
            let r0 = 1.6;
            // Vertical gradient (Levine et al. 2008).
            let z0 = 10.0;
            let fr = 1.0 - exp(-r / r0);
            let max_arg = f64::MAX_10_EXP as f64 * std::f64::consts::LN_10;
            let arg = 2.0 * fabs(z) / z0;
            if arg <= max_arg {
                let t0 = exp(arg);
                let gz = 2.0 / (1.0 + t0);
                let sign_z = if z < 0.0 { -1.0 } else { 1.0 };
                let delta_z = -sign_z * v0 * fr / z0 * t0 * gz * gz;
                let delta_r = v0 * ((1.0 - fr) / r0 - fr / r) * gz;
                b_phi = (b_z * delta_z + b_r * delta_r) * self.twisting_time;
            }
        }
        cyl_to_cart([b_r, b_phi, b_z], cos_phi, sin_phi)
    }
}

fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn cyl_to_cart(v: [f64; 3], cos_phi: f64, sin_phi: f64) -> [f64; 3] {
    [v[0] * cos_phi - v[1] * sin_phi, v[0] * sin_phi + v[1] * cos_phi, v[2]]
}

fn cart_to_cyl(v: [f64; 3], cos_phi: f64, sin_phi: f64) -> [f64; 3] {
    [v[0] * cos_phi + v[1] * sin_phi, -v[0] * sin_phi + v[1] * cos_phi, v[2]]
}

/// The reference code's logistic sigmoid 1/(1 + e^{−(x − x₀)/w}).
fn sigmoid(x: f64, x0: f64, w: f64) -> f64 {
    1.0 / (1.0 + exp(-(x - x0) / w))
}

/// Angle between the unit vectors at azimuths φ₀ and φ₁.
fn delta_phi(phi0: f64, phi1: f64) -> f64 {
    let c = cos(phi1) * cos(phi0) + sin(phi1) * sin(phi0);
    acos(c.clamp(-1.0, 1.0))
}

/// UF23's R⊙ (kpc), the sim's `SOLAR_RADIUS_PC`; UF26 adopts the same.
const UF_SOLAR_RADIUS_KPC: f64 = 8.178;
/// arcosh(e): UF26 eq. 16 normalises the sech profile to 1/e at z_d.
const ARCOSH_E: f64 = 1.657_454_454_153_077_6;
/// UF26 truncation of the random disc (eq. 14 and text): R_max = 18 kpc, w = 2 kpc.
const UF26_TRUNCATION_KPC: f64 = 18.0;
const UF26_TRUNCATION_WIDTH_KPC: f64 = 2.0;

/// UF26 random field rms (µG) at cylindrical radius `r` (kpc) and height `z` (kpc) above the gas
/// mid-plane (UF26 eqs. 13–18, Table 2).
fn uf26_rms(model: RandomField, r: f64, z: f64) -> f64 {
    let truncation = 1.0 / (1.0 + exp((r - UF26_TRUNCATION_KPC) / UF26_TRUNCATION_WIDTH_KPC));
    match model {
        RandomField::Disk => {
            // expDisk: b⊙ = 4.4 µG, z_d = 1.0 kpc, l_r = 15 kpc, r_c = 1 kpc.
            let radial = |r: f64| exp(-sqrt(r * r + 1.0) / 15.0);
            4.4 * sech(ARCOSH_E * z / 1.0) * truncation * radial(r) / radial(UF_SOLAR_RADIUS_KPC)
        }
        RandomField::Ring => {
            // ringDisk: b⊙ = 4.1 µG, z_d = 0.9 kpc, l_r ≥ 30 kpc (100 kpc in the fit), r_c = 0, the
            // disc phased out inside r_a along the annulus's inner flank; the annulus b_a = 4.1 µG,
            // r_a = 4.5 kpc, w_a = 2.0 kpc, z_a = 1.9 kpc; the two add in quadrature.
            let (r_a, w_a, z_a) = (4.5, 2.0, 1.9);
            let gauss = |x: f64, sigma: f64| exp(-x * x / (2.0 * sigma * sigma));
            let radial = |r: f64| exp(-r / 100.0) * gauss((r - r_a).min(0.0), w_a);
            let disc = 4.1 * sech(ARCOSH_E * z / 0.9) * truncation * radial(r) / radial(UF_SOLAR_RADIUS_KPC);
            let annulus = 4.1 * gauss(z, z_a) * gauss(r - r_a, w_a);
            sqrt(disc * disc + annulus * annulus)
        }
    }
}

fn sech(x: f64) -> f64 {
    let e = exp(-fabs(x));
    2.0 * e / (1.0 + e * e)
}

/// The field at `p_pc` (sim frame, pc) with the gas mid-plane at `midplane_pc` above it: UF23's disc
/// and UF26's random disc follow the **gas warp** (their heights are measured from the mid-plane),
/// the halo fields do not. `extra_random_rms` adds in quadrature to the random field.
pub(super) fn magnetic_field(model: FieldModel, p_pc: [f64; 3], midplane_pc: f64, extra_random_rms: f64) -> MagneticField {
    let uf23 = coherent_params(model.coherent);
    let q = to_uf23_kpc(p_pc);
    let disc_z = (p_pc[2] - midplane_pc) * 1e-3;
    let coherent = from_uf23(uf23.field(q, disc_z));
    let strength = sqrt(coherent.iter().map(|c| c * c).sum::<f64>());
    let xi = uf23.striation;
    let striated_rms = strength * sqrt((1.0 + xi) * (1.0 + xi) - 1.0);
    let r = sqrt(q[0] * q[0] + q[1] * q[1]);
    let random = uf26_rms(model.random, r, disc_z);
    MagneticField { coherent, striated_rms, random_rms: sqrt(random * random + extra_random_rms * extra_random_rms) }
}

fn coherent_params(model: CoherentField) -> &'static Uf23 {
    use std::sync::OnceLock;
    static TABLE: OnceLock<[Uf23; 8]> = OnceLock::new();
    let table = TABLE.get_or_init(|| CoherentField::ALL.map(Uf23::new));
    &table[CoherentField::ALL.iter().position(|&m| m == model).expect("every variant is tabulated")]
}

/// The UF23 coherent field (µG) in the sim's frame at `p_pc` (galactocentric pc), with the disc
/// left unwarped: the reference implementation's `operator()` after the reflection x → −x, for
/// checking the port against its published test values.
pub fn unwarped_coherent_field(model: CoherentField, p_pc: [f64; 3]) -> [f64; 3] {
    let q = to_uf23_kpc(p_pc);
    from_uf23(coherent_params(model).field(q, q[2]))
}
