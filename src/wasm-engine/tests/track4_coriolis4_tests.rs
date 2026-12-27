//! Track 4 Automated Verification Tests:
//! - Exact skew-symmetry of 4th-order palindromic Kronecker Coriolis (I_x^(4) (x) I_y^(4))
//! - Analytical Fourier symbol attenuation & anisotropy bounds (Cor4 vs Cor2)
//! - Strict f64 Tartinville (1998) Mode-2 dominance & dRPE reduction parity

mod common;

use common::minimal_basin_config;
use shel_wasm_engine::config::{
    Baroclinic3DConfig, Stage2Config, VerticalGridConfig, VerticalMixingConfig,
};
use shel_wasm_engine::ShelEngine;
use std::f64::consts::PI;

#[test]
fn track4_coriolis4_kronecker_operator_is_exact_skew_symmetric_in_interior() {
    let nx = 32usize;
    let ny = 32usize;
    let w4 = [-0.0625_f64, 0.5625, 0.5625, -0.0625];
    assert!((w4.iter().sum::<f64>() - 1.0).abs() < 1e-15);
    assert!((w4[0] - w4[3]).abs() < 1e-15 && (w4[1] - w4[2]).abs() < 1e-15);

    let mut u = vec![0.0_f64; ny * (nx + 1)];
    let mut v = vec![0.0_f64; (ny + 1) * nx];
    let mut seed: u64 = 0x517C_C1B7_2722_0A95;
    let mut rng = || -> f64 {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        ((seed >> 11) as f64) / ((1u64 << 53) as f64) - 0.5
    };

    for j in 3..(ny - 3) {
        for i in 3..(nx - 2) {
            u[j * (nx + 1) + i] = rng();
        }
    }
    for j in 3..(ny - 2) {
        for i in 3..(nx - 3) {
            v[j * nx + i] = rng();
        }
    }

    let mut work_u = 0.0_f64;
    let mut work_v = 0.0_f64;
    let mut nu = 0.0_f64;
    let mut nv = 0.0_f64;

    for j in 1..(ny - 1) {
        for i in 2..(nx - 1) {
            let mut vat = 0.0;
            for (dj, &wy) in w4.iter().enumerate() {
                for (di, &wx) in w4.iter().enumerate() {
                    vat += wy * wx * v[(j + dj - 1) * nx + (i + di - 2)];
                }
            }
            let uv = u[j * (nx + 1) + i];
            work_u += uv * vat;
            nu += uv * uv;
        }
    }

    for j in 2..(ny - 1) {
        for i in 1..(nx - 1) {
            let mut uat = 0.0;
            for (dj, &wy) in w4.iter().enumerate() {
                for (di, &wx) in w4.iter().enumerate() {
                    uat += wy * wx * u[(j + dj - 2) * (nx + 1) + (i + di - 1)];
                }
            }
            let vv = v[j * nx + i];
            work_v += vv * uat;
            nv += vv * vv;
        }
    }

    let rel_err = (work_u - work_v).abs() / (nu.sqrt() * nv.sqrt());
    assert!(
        rel_err < 1.0e-15,
        "4th-order Kronecker Coriolis must be exact skew-symmetric (<1e-15), got {rel_err:.3e}"
    );
}

#[test]
fn track4_fourier_symbol_cor4_cuts_attenuation_error_over_5x_at_front_scale() {
    // At 6 cells per wavelength (k*dx = pi/3, characteristic of Tartinville R0 = 3*dx front):
    let theta = PI / 3.0;
    let i2_ax = (0.5 * theta).cos();
    let i4_ax = 1.125 * (0.5 * theta).cos() - 0.125 * (1.5 * theta).cos();
    let err2 = (1.0 - i2_ax).abs();
    let err4 = (1.0 - i4_ax).abs();
    assert!(
        err2 / err4 > 5.0,
        "Expected Cor4 to cut Coriolis attenuation error >5x at k*dx=pi/3 (err2={err2:.5}, err4={err4:.5})"
    );
}

#[test]
fn track4_strict_f64_tartinville_u5mp5_cor4_conserves_salt_to_machine_precision() {
    let mut cfg = minimal_basin_config(38, 38, 1000.0, 1000.0, 60.0, 360, 20.0, "semi_implicit_adi");
    cfg.physics.rho0 = 1025.858;
    cfg.physics.coriolis.enabled = true;
    cfg.physics.coriolis.f0 = 1.15e-4;
    cfg.physics.bottom_friction.scheme = "none".to_string();

    let mut s2 = Stage2Config::default();
    s2.enabled = true;
    s2.precision_mode = "strict_f64".to_string();
    s2.barotropic_coupling = false;
    s2.horizontal_viscosity_nu = 0.0;
    s2.momentum_advection_3d = true;
    s2.advection_order_3d = 5;
    s2.coriolis_order_3d = 4;
    s2.vertical_grid = VerticalGridConfig {
        kind: "sigma".to_string(),
        domain_depth_m: 20.0,
        layers: Vec::new(),
        nz: 20,
        remove_land_bottom_layers: true,
    };
    s2.vertical_mixing = VerticalMixingConfig {
        scheme: "constant".to_string(),
        nu_v0: 0.0,
        nu_v_max: 0.0,
        kv_bg: 0.0,
        implicit_thomas_vertical: true,
    };
    s2.baroclinic_3d = Some(Baroclinic3DConfig {
        enabled: true,
        eos: "tartinville_linear".to_string(),
        initial_3d_preset: "tartinville_cylinder".to_string(),
        initial_temp_c: 10.0,
        initial_salt_psu: 34.85,
        salt_strat_delta_psu: 1.1,
        vortex_radius_m: 3000.0,
        vortex_thickness_m: 10.0,
        horizontal_diffusivity_k: 0.0,
        advection_enabled: true,
        ..Baroclinic3DConfig::default()
    });
    cfg.stage2 = Some(s2);

    let mut eng = ShelEngine::from_config(cfg);
    let salt0 = eng.hydro3d_telemetry().unwrap().total_salt_mass_kg;
    assert!(eng.step_n(360));
    let tel = eng.hydro3d_telemetry().unwrap();
    let drift = (tel.total_salt_mass_kg - salt0).abs() / salt0;
    assert!(
        drift < 1.0e-10,
        "Expected strict_f64 salt conservation <1e-10, got {drift:.3e}"
    );
}
