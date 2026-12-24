//! The **Galactic magnetic field**, **cosmic rays** and the **Fermi** and **eROSITA bubbles**.

use gx_galaxy::medium::{CoherentField, FieldModel, Medium, Phase, RandomField, lis, unwarped_coherent_field};
use gx_galaxy::model::SUN;
use libm::{atan2, exp, sqrt};

/// The reference implementation's test positions (kpc, UF23 frame), `Test/testUF23Field.cxx`.
const UF23_POSITIONS: [[f64; 3]; 9] =
    [[1.0, 1.0, 1.0], [0.0, 0.0, -8.0], [0.1, -0.1, -8.0], [0.1, 0.1, 0.1], [-1.0, 3.0, 4.0], [-10.0, -3.0, 2.0], [-10.0, -10.0, 20.0], [-4.0, -2.0, 1.0], [6.0, 5.0, -0.1]];

/// The reference implementation's expected fields (µG, UF23 frame) at those positions.
const UF23_REFERENCE: [(CoherentField, [[f64; 3]; 9]); 8] = [
    (CoherentField::Base, [
        [-1.46860417e+00, 1.64555489e+00, 8.35702311e-01],
        [0.00000000e+00, -4.22433497e-01, 1.83232985e-01],
        [-3.00239177e-01, -2.97045767e-01, 1.83232985e-01],
        [8.58382023e-04, 7.71891049e-03, 9.71705527e-01],
        [-1.17276875e+00, -2.33013590e-01, 4.10798494e-01],
        [2.63883569e-01, -8.79631081e-01, 5.54229961e-06],
        [-1.71971907e-02, -2.00291358e-02, 4.16024875e-02],
        [6.18960813e-01, -2.14437026e+00, 8.35702315e-01],
        [-1.50883911e+00, 2.63874909e+00, 1.16578928e-02],
    ]),
    (CoherentField::NeCl, [
        [-1.39447625e+00, 1.57135437e+00, 8.65163870e-01],
        [0.00000000e+00, -4.44318027e-01, 1.54430718e-01],
        [-3.15695875e-01, -3.12652066e-01, 1.54430718e-01],
        [2.09678202e-03, 2.63832916e-03, 9.81077691e-01],
        [-1.08603376e+00, -1.86359136e-01, 3.91730436e-01],
        [2.11095801e-01, -7.04082667e-01, 8.86591950e-05],
        [-1.38087843e-02, -1.52011002e-02, 3.06842086e-02],
        [5.76543516e-01, -2.03544911e+00, 8.65163870e-01],
        [-3.77778745e-01, 6.89644787e-01, 5.85347897e-02],
    ]),
    (CoherentField::ExpX, [
        [-1.04170166e+00, 1.93212739e+00, 2.95362499e+00],
        [0.00000000e+00, -5.87995638e-01, 4.66925506e-01],
        [-4.20802701e-01, -4.10291633e-01, 4.59557272e-01],
        [7.79982996e-03, 1.50482351e-02, 5.50337531e+00],
        [-1.34639246e+00, 6.80103301e-02, 8.60002649e-01],
        [1.37242004e-01, -8.67085225e-01, 1.25106474e-01],
        [-1.69325979e-02, -2.95454738e-02, 4.72616404e-02],
        [4.53873303e-01, -2.03292501e+00, 9.95205454e-01],
        [-1.30599234e+00, 2.25151057e+00, 2.56704152e-01],
    ]),
    (CoherentField::Spur, [
        [-1.45840221e+00, 1.64227817e+00, 8.41586777e-01],
        [0.00000000e+00, -6.98341816e-01, 1.84323895e-01],
        [-4.95342500e-01, -4.92154113e-01, 1.84323895e-01],
        [-5.27533653e-03, 1.48965596e-02, 9.86107885e-01],
        [-1.47472798e+00, -3.33905274e-01, 4.11265918e-01],
        [2.31202234e-01, -7.70722755e-01, 1.12129423e-05],
        [-1.54200071e-02, -2.22012150e-02, 4.22733003e-02],
        [5.92201401e-01, -2.10378256e+00, 8.41586782e-01],
        [4.05057122e-03, -9.76673905e-03, 8.24321504e-03],
    ]),
    (CoherentField::Cre10, [
        [-1.50595160e+00, 1.67869437e+00, 8.29806168e-01],
        [0.00000000e+00, -2.27289811e-01, 1.86869632e-01],
        [-1.62291024e-01, -1.59076795e-01, 1.86869632e-01],
        [6.71536463e-04, 7.88990042e-03, 9.63291786e-01],
        [-9.35561196e-01, -1.55840707e-01, 4.13609050e-01],
        [2.68120686e-01, -8.93743434e-01, 3.48927149e-06],
        [-1.88291055e-02, -1.94245715e-02, 4.29970299e-02],
        [6.50804557e-01, -2.18817590e+00, 8.29806172e-01],
        [-1.58450595e+00, 2.77817014e+00, 1.10336683e-02],
    ]),
    (CoherentField::SynCg, [
        [-1.33098823e+00, 1.49556466e+00, 6.88642986e-01],
        [0.00000000e+00, -4.99342453e-01, 1.16143813e-01],
        [-3.54225500e-01, -3.51947350e-01, 1.16143813e-01],
        [2.14352986e-03, 3.57971370e-03, 8.05219599e-01],
        [-1.15136627e+00, -2.48536546e-01, 2.95713475e-01],
        [1.18057505e-01, -3.98308301e-01, 9.11299352e-04],
        [-1.06899006e-02, -1.12335952e-02, 2.33358311e-02],
        [5.61264936e-01, -1.94601963e+00, 6.88642987e-01],
        [-1.18200258e+00, 2.01179003e+00, 8.02453884e-02],
    ]),
    (CoherentField::TwistX, [
        [-3.65508814e-01, 4.74456797e-01, 5.76165841e-01],
        [0.00000000e+00, 0.00000000e+00, 6.36668108e-02],
        [-3.68784336e-03, -2.20689056e-03, 6.36668108e-02],
        [-5.03208784e-02, 5.09887480e-02, 6.27665021e-01],
        [-4.04821314e-01, -1.01426396e-02, 2.06022291e-01],
        [-2.34287239e-02, -9.72536117e-02, 2.80624948e-02],
        [-4.42698169e-03, -6.23429869e-03, 1.07555956e-02],
        [3.25022555e-01, -1.18950549e+00, 5.76163734e-01],
        [-8.65217092e-01, 1.85270104e+00, 3.73913202e-01],
    ]),
    (CoherentField::NebCor, [
        [-1.92580231e+00, 2.17134243e+00, 1.13723929e+00],
        [0.00000000e+00, -4.73261099e-01, 2.65974345e-01],
        [-3.36780079e-01, -3.32368900e-01, 2.65974345e-01],
        [-5.24558924e-04, 1.51886238e-02, 1.33757258e+00],
        [-1.47213976e+00, -2.82203258e-01, 5.71920142e-01],
        [3.54206333e-01, -1.18108962e+00, 1.00077423e-04],
        [-2.67268842e-02, -2.88588605e-02, 6.38364561e-02],
        [7.90570955e-01, -2.84039611e+00, 1.13723931e+00],
        [-1.97316856e+00, 3.44153600e+00, 3.20266742e-02],
    ]),
];

fn close(a: f64, b: f64, tolerance: f64) -> bool {
    (a - b).abs() <= tolerance * a.abs().max(b.abs())
}

/// UF23's frame has the Sun on −x, the sim's on +x: positions and fields map by x → −x.
fn to_sim_pc(p_kpc: [f64; 3]) -> [f64; 3] {
    [-1000.0 * p_kpc[0], 1000.0 * p_kpc[1], 1000.0 * p_kpc[2]]
}

#[test]
fn the_uf23_port_reproduces_the_reference_test_values_in_the_sim_frame() {
    for (model, expected) in UF23_REFERENCE {
        for (p, want) in UF23_POSITIONS.iter().zip(expected) {
            let got = unwarped_coherent_field(model, to_sim_pc(*p));
            let want_sim = [-want[0], want[1], want[2]];
            for k in 0..3 {
                assert!(close(got[k], want_sim[k], 1e-6), "{model:?} at {p:?}: {got:?} vs {want_sim:?}");
            }
        }
    }
}

#[test]
fn the_uf23_port_reproduces_the_research_note_vectors_after_mapping() {
    // research/magnetic-field-cosmic-rays.md §1.2: every variant at (1, 3, 2) kpc in UF23's frame,
    // from the reference build (the README's base value first).
    let at = to_sim_pc([1.0, 3.0, 2.0]);
    for (model, uf23) in [
        (CoherentField::Base, [-1.7697, 0.85706, 0.66356]),
        (CoherentField::ExpX, [-1.4513, 1.3754, 1.4031]),
        (CoherentField::Spur, [-1.9006, 0.9044, 0.6652]),
        (CoherentField::NeCl, [-1.5118, 0.8062, 0.6794]),
        (CoherentField::TwistX, [-0.8381, 0.5309, 0.4359]),
        (CoherentField::NebCor, [-2.3675, 1.1433, 0.9048]),
        (CoherentField::SynCg, [-1.5132, 0.7575, 0.5256]),
        (CoherentField::Cre10, [-1.6816, 0.8216, 0.6618]),
    ] {
        let got = unwarped_coherent_field(model, at);
        let want = [-uf23[0], uf23[1], uf23[2]];
        for k in 0..3 {
            assert!((got[k] - want[k]).abs() < 1e-3 * want[k].abs().max(0.1), "{model:?}: {got:?} vs {want:?}");
        }
    }
}

#[test]
fn the_local_coherent_field_points_toward_longitude_80_degrees() {
    // UF23's local field points toward ℓ ≈ 80° (research note §1.2); a wrong frame turns it around.
    let medium = Medium::new(42);
    let b = medium.magnetic_field(SUN).coherent;
    let longitude = atan2(b[1], -b[0]).to_degrees();
    assert!((longitude - 80.0).abs() < 5.0, "local field toward ℓ = {longitude}°");
}

#[test]
fn every_ensemble_member_is_available_and_the_default_is_base_with_the_ring() {
    assert_eq!(FieldModel::default(), FieldModel { coherent: CoherentField::Base, random: RandomField::Ring });
    let p = [6000.0, 2000.0, 300.0];
    let mut seen = Vec::new();
    for coherent in CoherentField::ALL {
        for random in RandomField::ALL {
            let medium = Medium::new(42).with_field_model(FieldModel { coherent, random });
            assert_eq!(medium.field_model(), FieldModel { coherent, random });
            let f = medium.magnetic_field(p);
            assert!(f.total_rms().is_finite() && f.total_rms() > 0.0);
            seen.push((f.coherent, f.random_rms));
        }
    }
    for i in 0..seen.len() {
        for j in i + 1..seen.len() {
            assert_ne!(seen[i], seen[j], "ensemble members {i} and {j} agree");
        }
    }
}

#[test]
fn the_random_field_has_uf26_s_local_rms_and_1_over_e_height_about_the_gas_midplane() {
    for (random, local, height) in [(RandomField::Disk, 4.4, 1000.0), (RandomField::Ring, 4.1, 900.0)] {
        let medium = Medium::new(42).with_field_model(FieldModel { coherent: CoherentField::Base, random });
        let z0 = medium.midplane_pc(SUN[0], SUN[1]);
        let at = |dz: f64| medium.magnetic_field([SUN[0], SUN[1], z0 + dz]).random_rms;
        assert!((4.0..=4.5).contains(&at(0.0)), "{random:?}: {} µG at the Sun's mid-plane", at(0.0));
        if random == RandomField::Disk {
            // UF26 eq. 13 normalises E_d at R⊙ but not the 18 kpc truncation, 0.993 there.
            let truncation = 1.0 / (1.0 + exp((8.178 - 18.0) / 2.0));
            assert!(close(at(0.0), local * truncation, 1e-12));
            assert!(close(at(height) / at(0.0), 1.0 / std::f64::consts::E, 1e-9), "{random:?}: {} at 1/e height", at(height));
        } else {
            // The annulus adds 0.8 µG in quadrature at R⊙.
            let truncation = 1.0 / (1.0 + exp((8.178 - 18.0) / 2.0));
            let annulus = 4.1 * exp(-(3.678_f64 * 3.678) / 8.0);
            assert!(close(at(0.0), sqrt((local * truncation).powi(2) + annulus * annulus), 1e-3));
            assert!((at(height) / at(0.0) - 1.0 / std::f64::consts::E).abs() < 0.03);
        }
        // The disc follows the gas warp, even where it is kiloparsecs high.
        let (x, y) = (0.0, 16_000.0);
        let zw = medium.midplane_pc(x, y);
        assert!(zw > 500.0, "warp at 16 kpc toward ℓ = 90°: {zw} pc");
        let b = |dz: f64| medium.magnetic_field([x, y, zw + dz]).random_rms;
        assert!(b(0.0) > b(300.0) && close(b(300.0), b(-300.0), 1e-12));
    }
}

#[test]
fn the_local_spectra_are_bisschoff_s_at_the_sun() {
    let medium = Medium::new(42);
    let cr = medium.cosmic_rays(SUN);
    for e in [0.01, 0.1, 1.0, 10.0, 100.0, 1000.0] {
        assert!(close(cr.proton_intensity(e), lis::proton(e), 1e-12), "protons at {e} GeV");
        assert!(close(cr.electron_intensity(e), lis::electron(e), 1e-9), "electrons at {e} GeV");
        assert!(close(cr.positron_intensity(e), lis::positron(e), 1e-12), "positrons at {e} GeV");
    }
}

#[test]
fn cosmic_rays_fill_a_6_kpc_halo_about_the_gas_midplane() {
    let medium = Medium::new(42);
    let z0 = medium.midplane_pc(SUN[0], SUN[1]);
    let p = |dz: f64| medium.cosmic_rays([SUN[0], SUN[1], z0 + dz]).proton_intensity(10.0);
    // Protons: the tent 1 − |z|/H about the mid-plane.
    assert!(close(p(3000.0) / p(0.0), 0.5, 1e-9) && close(p(-3000.0), p(3000.0), 1e-12));
    assert!(p(5999.0) / p(0.0) < 2e-4 && p(6001.0) == 0.0);
    // Electrons at TeV energies stay closer to the disc than at GeV energies.
    let e = |dz: f64, energy: f64| medium.cosmic_rays([SUN[0], SUN[1], z0 + dz]).electron_intensity(energy);
    assert!(e(2000.0, 1000.0) / e(0.0, 1000.0) < e(2000.0, 3.0) / e(0.0, 3.0));
    assert_eq!(e(6500.0, 10.0), 0.0);
}

#[test]
fn cosmic_rays_fall_outward_and_harden_inward() {
    let medium = Medium::new(42);
    let at = |r: f64| {
        let (x, y) = (0.0, r);
        medium.cosmic_rays([x, y, medium.midplane_pc(x, y)])
    };
    let index = |c: &gx_galaxy::medium::CosmicRays| -libm::log(c.proton_intensity(100.0) / c.proton_intensity(10.0)) / libm::log(10.0);
    let (inner, outer) = (at(5000.0), at(18_000.0));
    assert!(inner.proton_intensity(10.0) > outer.proton_intensity(10.0));
    assert!(index(&inner) < index(&medium.cosmic_rays(SUN)) && index(&medium.cosmic_rays(SUN)) < index(&outer));
}

#[test]
fn the_fermi_bubbles_hold_hard_electrons_and_a_strong_random_field() {
    let medium = Medium::new(42);
    let inside = [0.0, 0.0, 5000.0];
    let cr = medium.cosmic_rays(inside);
    assert!(cr.fermi_bubbles() > 0.99);
    assert_eq!(medium.cosmic_rays([0.0, 0.0, 12_000.0]).fermi_bubbles(), 0.0);
    assert_eq!(medium.cosmic_rays(SUN).fermi_bubbles(), 0.0);
    // Hard (E^−2.17) bubble electrons dominate the Galactic ones at TeV energies above the centre.
    assert!(cr.electron_intensity(1000.0) > 10.0 * lis::electron(1000.0) * 0.1);
    assert!(medium.magnetic_field(inside).random_rms > 8.0);
}

#[test]
fn the_bubbles_join_hot_halo_gas_at_their_measured_temperatures() {
    let medium = Medium::new(42);
    // The eROSITA shells peak 3.5 kpc from their centres at ±7 kpc, at 0.3 keV.
    let shell = medium.sample([3500.0, 0.0, 7000.0], 0.0);
    let centre = medium.sample([0.0, 0.0, 7000.0], 0.0);
    let far = medium.sample([3500.0, 0.0, 30_000.0], 0.0);
    assert!(shell.density[Phase::HotHalo] > far.density[Phase::HotHalo]);
    assert!(shell.temperature[Phase::HotHalo] > 2.5e6, "{}", shell.temperature[Phase::HotHalo]);
    assert!(centre.temperature[Phase::HotHalo] > 2.0e6 && shell.temperature[Phase::HotHalo] < 4.5e6);
    // North and south mirror each other.
    let south = medium.sample([3500.0, 0.0, -7000.0], 0.0);
    assert!(close(south.density[Phase::HotHalo], shell.density[Phase::HotHalo], 1e-12));
}

#[test]
fn bubble_gas_is_scale_consistent_and_its_columns_integrate_its_points() {
    let medium = Medium::new(42);
    // A coarse cube is the mean of its eight half-size cubes.
    let (c, s) = ([1500.0, -800.0, 6200.0], 4000.0);
    let coarse = medium.sample(c, s).density[Phase::HotHalo];
    let mut fine = 0.0;
    for k in 0..8 {
        let d = |bit: usize| if k & bit == 0 { -0.25 * s } else { 0.25 * s };
        fine += medium.sample([c[0] + d(1), c[1] + d(2), c[2] + d(4)], 0.5 * s).density[Phase::HotHalo] / 8.0;
    }
    assert!(close(coarse, fine, 1e-8), "{coarse:e} vs {fine:e}");
    // A line through both kinds of bubble.
    let (from, to) = ([8178.0, 0.0, 20.0], [-2000.0, 1000.0, 15_000.0]);
    let column = medium.column(from, to).phase[Phase::HotHalo];
    let n = 4000;
    let length = sqrt((0..3).map(|k| (to[k] - from[k]) * (to[k] - from[k])).sum::<f64>());
    let mut sum = 0.0;
    for i in 0..n {
        for (u, w) in gx_core::quadrature::GAUSS_LEGENDRE_5 {
            let t = (i as f64 + 0.5 + 0.5 * u) / n as f64;
            let p = [from[0] + t * (to[0] - from[0]), from[1] + t * (to[1] - from[1]), from[2] + t * (to[2] - from[2])];
            sum += 0.5 * w / n as f64 * medium.sample(p, 0.0).density[Phase::HotHalo];
        }
    }
    let integral = sum * length * gx_core::units::PC_CM;
    assert!(close(column, integral, 1e-6), "{column:e} vs {integral:e}");
}
