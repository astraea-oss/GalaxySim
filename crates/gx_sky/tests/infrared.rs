use gx_sky::{DustState, InfraredBand, emission_per_hydrogen, power_per_hydrogen};

/// MJy sr⁻¹ per 10²⁰ H cm⁻² from ⟨νj_ν⟩ in W sr⁻¹ H⁻¹ at the band's nominal wavelength.
fn mjy_per_1e20(band: InfraredBand, nu_j: f64) -> f64 {
    let nu = 299_792_458. / (band.wavelength_um() * 1e-6);
    nu_j / nu * 1e4 * 1e20 / 1e-20
}

#[test]
fn diffuse_dust_at_unit_starlight_emits_dirbe_100um_per_hydrogen() {
    // Arendt et al. 1998 via Li & Draine 2001 Table 4: 0.61 MJy/sr per 10²⁰ H at 100 µm, ±20%.
    let v = mjy_per_1e20(InfraredBand::Far100, emission_per_hydrogen(InfraredBand::Far100, 1., DustState::Diffuse));
    assert!((0.49..0.73).contains(&v), "{v}");
}

#[test]
fn pah_emission_scales_with_starlight_while_big_grains_warm() {
    // DL07 §6: below U ~ 10³ the normalised emission at λ < 20 µm is independent of U.
    let pah = |u| emission_per_hydrogen(InfraredBand::Pah7_7, u, DustState::Diffuse);
    assert!((pah(10.) / pah(1.) / 10. - 1.).abs() < 0.05);
    // Big grains warm as U^(1/(4+β)): 100/250 µm rises with U.
    let colour = |u| emission_per_hydrogen(InfraredBand::Far100, u, DustState::Diffuse) / emission_per_hydrogen(InfraredBand::Submm250, u, DustState::Diffuse);
    assert!(colour(10.) > 2. * colour(1.));
    // Power per H is proportional to U.
    assert!((power_per_hydrogen(3., DustState::Diffuse) / power_per_hydrogen(1., DustState::Diffuse) / 3. - 1.).abs() < 0.01);
}

#[test]
fn dense_dust_radiates_the_same_power_colder() {
    for u in [0.1, 1., 30.] {
        let ratio = power_per_hydrogen(u, DustState::Dense) / power_per_hydrogen(u, DustState::Diffuse);
        assert!((ratio - 1.).abs() < 0.01);
        let sub = emission_per_hydrogen(InfraredBand::Submm500, u, DustState::Dense) / emission_per_hydrogen(InfraredBand::Submm500, u, DustState::Diffuse);
        assert!(sub > 1.2, "{sub}");
    }
}

mod bake {
    use gx_galaxy::{extinction::Band, model::SUN};
    use gx_sky::{InfraredBand, Request, bake, direction, solid_angle};

    fn request(bands: Vec<gx_sky::SkyBand>) -> Request {
        Request { seed: 42, observer_pc: SUN, own_system: None, bands, resolution: 16, magnitude_limit: 5. }
    }

    /// Mean radiance of a cube over texels with |sin b| below or above a cut.
    fn mean(cube: &[f32], n: usize, plane: bool) -> f64 {
        let (mut sum, mut area) = (0., 0.);
        for (i, &v) in cube.iter().enumerate() {
            let z = direction(i, n)[2].abs();
            if (plane && z < 0.05) || (!plane && z > 0.9) {
                sum += f64::from(v) * solid_angle(i, n);
                area += solid_angle(i, n);
            }
        }
        sum / area
    }

    #[test]
    fn infrared_bands_glow_in_the_plane_and_leave_the_optical_alone() {
        let optical = bake(&request(vec![Band::LandoltV.into()]));
        let both = bake(&request(vec![Band::LandoltV.into(), InfraredBand::Far100.into(), InfraredBand::Pah3_3.into()]));
        let n = 16;
        for (a, b) in optical.diffuse_w_m2_sr[0].iter().zip(&both.diffuse_w_m2_sr[0]) {
            assert!((a - b).abs() <= 1e-5 * a.abs().max(1e-30), "{a} {b}");
        }
        assert_eq!(optical.resolved.len(), both.resolved.len());
        let far = &both.diffuse_w_m2_sr[1];
        assert!(mean(far, n, true) > 10. * mean(far, n, false));
        // 3.3 µm carries starlight even at the poles; resolved stars have a 3.3 µm flux.
        assert!(mean(&both.diffuse_w_m2_sr[2], n, false) > 0.);
        assert!(both.resolved.iter().all(|s| s.flux_w_m2[2] > 0.));
    }
}
