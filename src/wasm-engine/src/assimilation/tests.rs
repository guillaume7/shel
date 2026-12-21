//! Quantitative verification tests for SHEL v5.1 Inverse GFD, EnKF & Exact Discrete Adjoint.

use crate::assimilation::adjoint::{
    tracer_adjoint_step, tracer_forward_step, verify_swe_adjoint_dot_product,
};
use crate::assimilation::enkf::{gaspari_cohn, EnkfConfig, EnkfSystem, ObsSite, ObsVariable};
use crate::config::ScenarioConfig;
use crate::ShelEngine;

fn test_osse_scenario() -> ScenarioConfig {
    let json = r#"{
      "schemaVersion": "shel-scenario/v1",
      "id": "osse-test",
      "name": "OSSE Geostrophic Bump",
      "grid": { "nx": 32, "ny": 32, "dx": 2000.0, "dy": 2000.0 },
      "time": { "dt": 4.0, "numSteps": 100, "integrator": "rk2_heun" },
      "physics": {
        "gravity": 9.81,
        "rho0": 1025.0,
        "coriolis": { "enabled": true, "mode": "f_plane", "f0": 1.0e-4 },
        "viscosity": { "enabled": true, "nu": 40.0 },
        "advection": { "enabled": true },
        "bottomFriction": { "scheme": "none" },
        "wind": { "enabled": false }
      },
      "boundaryConditions": {
        "sides": {
          "north": { "kind": "closed_freeslip" },
          "south": { "kind": "closed_freeslip" },
          "east": { "kind": "closed_freeslip" },
          "west": { "kind": "closed_freeslip" }
        }
      },
      "wettingDrying": { "enabled": false },
      "bathymetry": { "preset": "flat", "params": { "depth0": 100.0 } },
      "initialElevation": { "preset": "gaussian", "params": { "amp": 0.5, "sigma": 10000.0 } },
      "initialVelocity": { "preset": "zero" },
      "tracer": { "enabled": true, "diffusivityK": 200.0, "initPreset": "gaussian" }
    }"#;
    serde_json::from_str(json).expect("valid OSSE config")
}

#[test]
fn test_gaspari_cohn_compact_support_properties() {
    assert!((gaspari_cohn(0.0, 10.0) - 1.0).abs() < 1e-14);
    assert!(gaspari_cohn(5.0, 10.0) > 0.5 && gaspari_cohn(5.0, 10.0) < 0.8);
    assert!(gaspari_cohn(10.0, 10.0) > 0.15 && gaspari_cohn(10.0, 10.0) < 0.3);
    assert_eq!(gaspari_cohn(20.0, 10.0), 0.0);
    assert_eq!(gaspari_cohn(25.0, 10.0), 0.0);
}

#[test]
fn test_enkf_osse_reduces_rmse_and_reconstructs_unobserved_velocity() {
    let sc = test_osse_scenario();
    let cfg = EnkfConfig {
        ensemble_size: 16,
        obs_sigma: 0.015,
        loc_radius_cells: 9.0,
        inflation: 1.05,
        initial_bias_eta: -0.08,
        initial_spread_eta: 0.14,
        initial_shift_x_cells: 4,
        initial_shift_y_cells: -3,
        satellite_swath: true,
        seed: 42,
    };
    let mut sys = EnkfSystem::new(&sc, cfg);

    // Deploy 9 mooring buoys across the basin observing ONLY sea-surface elevation `eta`
    sys.obs_sites.clear();
    for &iy in &[8, 16, 24] {
        for &ix in &[8, 16, 24] {
            sys.obs_sites.push(ObsSite {
                ix,
                iy,
                var: ObsVariable::Eta,
            });
        }
    }

    // Run 8 assimilation cycles (12 steps per cycle -> waves & currents couple strongly)
    for _cycle in 0..8 {
        assert!(sys.step_n(12));
        sys.assimilate_now();
    }

    let tel = sys.telemetry();
    println!(
        "[EnKF OSSE] RMSE_free={:.4} m -> RMSE_enkf={:.4} m ({:.1}% reduction), RMSE_u: {:.4} -> {:.4} m/s",
        tel.rmse_free_eta, tel.rmse_enkf_eta, tel.error_reduction_pct, tel.rmse_free_u, tel.rmse_enkf_u
    );
    assert!(
        tel.rmse_enkf_eta < 0.55 * tel.rmse_free_eta,
        "EnKF failed to slash elevation RMSE: free={} vs enkf={}",
        tel.rmse_free_eta,
        tel.rmse_enkf_eta
    );
    assert!(
        tel.rmse_enkf_u < tel.rmse_free_u,
        "Cross-variate EnKF failed to improve unobserved velocity u: free={} vs enkf={}",
        tel.rmse_free_u,
        tel.rmse_enkf_u
    );
}

#[test]
fn test_exact_discrete_swe_and_tracer_adjoint_dot_product_identity() {
    let sc = test_osse_scenario();
    let eng = ShelEngine::from_config(sc);
    let grid = eng.grid_ref();
    let d = eng.d_slice();

    // 1. SWE tangent vs adjoint dot-product identity over 15 steps must match to ~1e-13
    let rel_err_swe = verify_swe_adjoint_dot_product(d, grid, 9.81, 1e-5, 4.0, 15);
    println!("[SWE Adjoint Dot-Product] rel_err = {rel_err_swe:.3e}");
    assert!(
        rel_err_swe < 1e-12,
        "SWE discrete adjoint dot-product mismatch: {rel_err_swe}"
    );

    // 2. Tracer advection-diffusion forward vs adjoint dot-product identity + source localization
    let nx = grid.nx;
    let ny = grid.ny;
    let mut u = vec![0.0; grid.nu()];
    let v = vec![0.0; grid.nv()];
    for j in 0..ny {
        for i in 1..nx {
            u[grid.idx_u(j, i)] = 100.0; // 0.2 grid cells per step eastward
        }
    }
    let dt = 4.0;
    let k_diff = 1.5e4;
    let mut x = vec![0.0; grid.nt()];
    let mut y = vec![0.0; grid.nt()];
    for k in 0..grid.nt() {
        if grid.mask_t[k] != 0 {
            x[k] = ((k as f64) * 0.91).sin();
            y[k] = ((k as f64) * 1.73).cos();
        }
    }
    let mut lx = x.clone();
    let mut lty = y.clone();
    for _ in 0..20 {
        tracer_forward_step(&mut lx, &u, &v, grid, k_diff, dt);
        tracer_adjoint_step(&mut lty, &u, &v, grid, k_diff, dt);
    }
    let lhs: f64 = lx.iter().zip(&y).map(|(a, b)| a * b).sum();
    let rhs: f64 = x.iter().zip(&lty).map(|(a, b)| a * b).sum();
    let rel_err_tr = (lhs - rhs).abs() / lhs.abs().max(1e-15);
    println!("[Tracer Adjoint Dot-Product] rel_err = {rel_err_tr:.3e}");
    assert!(
        rel_err_tr < 1e-12,
        "Tracer discrete adjoint dot-product mismatch: {rel_err_tr}"
    );

    // 3. Verify backward source inversion traces an eastward flow (`0.2 cells/step * 30 steps = 6 cells`)
    //    from sensor at x=20 cleanly back to upstream leak at x=14!
    let mut adj_c = vec![0.0; grid.nt()];
    adj_c[grid.idx_t(16, 20)] = 1.0;
    for _ in 0..30 {
        tracer_adjoint_step(&mut adj_c, &u, &v, grid, k_diff, dt);
    }
    let mut best_i = 0;
    let mut best_v = -1.0;
    for i in 0..nx {
        let val = adj_c[grid.idx_t(16, i)];
        if val > best_v {
            best_v = val;
            best_i = i;
        }
    }
    println!("[Source Inversion] sensor ix=20 -> inferred leak ix={best_i} (expected ~14)");
    assert!(
        (best_i as isize - 14).abs() <= 1,
        "Backward source inversion missed upstream leak: got {best_i}, expected 14"
    );
}

#[test]
fn test_fourdvar_conjugate_gradient_reconstructs_initial_state() {
    use crate::assimilation::fourdvar::FourDVarSystem;
    let sc = test_osse_scenario();
    let eng = ShelEngine::from_config(sc);
    let grid = eng.grid_ref();
    let d = eng.d_slice();

    let mut fdv = FourDVarSystem::new(d, grid, 9.81, 1e-5, 4.0);
    let s0 = fdv.summary(grid);
    let s15 = fdv.iterate(15, d, grid, 9.81, 1e-5, 4.0);
    println!(
        "[4D-Var CG] J: {:.4e} -> {:.4e} ({:.1}% drop), init RMSE: {:.4} -> {:.4} ({:.1}% drop)",
        s0.cost_j, s15.cost_j, s15.cost_reduction_pct, s0.rmse_init, s15.rmse_init, s15.init_reduction_pct
    );
    assert!(
        s15.cost_reduction_pct > 90.0,
        "4D-Var failed to slash cost J by >90%: got {:.1}%",
        s15.cost_reduction_pct
    );
    assert!(
        s15.init_reduction_pct > 50.0,
        "4D-Var failed to reconstruct initial state by >50%: got {:.1}%",
        s15.init_reduction_pct
    );
}

#[test]
fn test_planetary_globe_enkf_reduces_global_rmse() {
    use crate::assimilation::planetary_enkf::PlanetaryEnkfSystem;
    let mut penkf = PlanetaryEnkfSystem::new(18, 35.0, 1.05, 0.04);
    let t0 = penkf.telemetry();
    let t1 = penkf.step_n(28);
    println!(
        "[Planetary EnKF] Free RMSE={:.4} -> EnKF RMSE={:.4} ({:.1}% drop after {} cycles)",
        t1.free_rmse, t1.enkf_rmse, t1.reduction_pct, t1.assimilation_cycles
    );
    assert!(t0.free_rmse > 0.1);
    assert!(
        t1.reduction_pct > 50.0,
        "Planetary Globe EnKF failed to cut global RMSE by >50%: got {:.1}%",
        t1.reduction_pct
    );
}
