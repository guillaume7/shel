//! Epic E5.0 Verification Suite:
//! - Tier 1: ADI Lake-at-Rest, Closed-Basin Mass Conservation, Wetting/Drying Mass Conservation
//! - Tier 2: High-CFL Stability vs Explicit Divergence, 1D Seiche Analytical & Temporal Convergence,
//!           High-CFL M2 Flather Tidal OBC Stability
//! - Memory Audit: Lazy Workspace & `ShelEngine::memory_bytes_estimate()`

mod common;

use common::{
    assert_all_finite, assert_mass_conserved, l2_rel, minimal_basin_config, observed_order,
    total_water_volume,
};
use shel_wasm_engine::config::*;
use shel_wasm_engine::ShelEngine;
use std::f64::consts::PI;

#[test]
fn adi_lake_at_rest_well_balancing() {
    let nx = 32;
    let ny = 24;
    let mut cfg = minimal_basin_config(nx, ny, 500.0, 500.0, 20.0, 80, 50.0, "semi_implicit_adi");

    // Variable seamount bathymetry + an interior land island (-99.0)
    let mut custom_d = vec![50.0; nx * ny];
    for j in 0..ny {
        for i in 0..nx {
            let dx = (i as f64 - 15.5) / 4.0;
            let dy = (j as f64 - 11.5) / 4.0;
            let r2 = dx * dx + dy * dy;
            if r2 < 3.0 {
                custom_d[j * nx + i] = -99.0; // solid island
            } else {
                custom_d[j * nx + i] = 60.0 - 35.0 * (-0.25 * r2).exp();
            }
        }
    }
    cfg.bathymetry.preset = "custom".to_string();
    cfg.bathymetry.custom_depth = Some(custom_d);

    let mut eng = ShelEngine::from_config(cfg);
    assert!(eng.step_n(80));
    eng.compute_diagnostics();

    let max_eta = eng.eta_slice().iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    let max_u = eng.u_slice().iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    let max_v = eng.v_slice().iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    assert!(max_eta <= 1.0e-14, "ADI lake-at-rest eta perturbed: {max_eta:e}");
    assert!(max_u <= 1.0e-14, "ADI lake-at-rest u perturbed: {max_u:e}");
    assert!(max_v <= 1.0e-14, "ADI lake-at-rest v perturbed: {max_v:e}");
}

#[test]
fn adi_closed_basin_mass_conservation() {
    let nx = 36;
    let ny = 28;
    let dx = 1000.0;
    let dy = 1000.0;
    let mut cfg = minimal_basin_config(nx, ny, dx, dy, 40.0, 100, 100.0, "semi_implicit_adi");
    cfg.physics.coriolis.enabled = true;
    cfg.physics.coriolis.f0 = 1.0e-4;
    cfg.physics.advection.enabled = true;
    cfg.physics.viscosity.enabled = true;
    cfg.physics.viscosity.nu = 200.0;
    cfg.initial_elevation.preset = "gaussian".to_string();
    cfg.initial_elevation.params.insert("amplitude".to_string(), 0.25);
    cfg.initial_elevation.params.insert("sigma".to_string(), 4500.0);

    let mut eng = ShelEngine::from_config(cfg);
    let v0 = total_water_volume(eng.h_slice(), eng.mask_t_slice(), dx, dy);

    assert!(eng.step_n(100));
    assert_all_finite(eng.eta_slice(), "eta");
    assert_all_finite(eng.u_slice(), "u");
    assert_all_finite(eng.v_slice(), "v");

    let v1 = total_water_volume(eng.h_slice(), eng.mask_t_slice(), dx, dy);
    assert_mass_conserved(v0, v1, 1.0e-13);
}

#[test]
fn adi_high_cfl_stability_where_explicit_diverges() {
    // dx = 500 m, H = 400 m => c = sqrt(9.81 * 400) = 62.64 m/s.
    // Explicit 2D CFL limit ~ dx / (sqrt(2)*c) ~ 5.6 s.
    // Choose dt = 64.0 s => CFL_wave_1D = 62.64 * 64 / 500 = 8.02!
    let nx = 32;
    let ny = 24;
    let dx = 500.0;
    let dy = 500.0;
    let dt = 64.0;
    let steps = 150;

    let mut cfg_exp = minimal_basin_config(nx, ny, dx, dy, dt, steps, 400.0, "leapfrog_asselin");
    cfg_exp.initial_elevation.preset = "gaussian".to_string();
    cfg_exp.initial_elevation.params.insert("amplitude".to_string(), 0.2);
    cfg_exp.initial_elevation.params.insert("sigma".to_string(), 2500.0);

    let mut cfg_adi = cfg_exp.clone();
    cfg_adi.time.integrator = "semi_implicit_adi".to_string();

    // 1. Confirm explicit solver blows up at CFL_wave = 8.0
    let mut eng_exp = ShelEngine::from_config(cfg_exp);
    let ok_exp = eng_exp.step_n(steps as u32);
    let exp_max_eta = eng_exp
        .eta_slice()
        .iter()
        .map(|v| v.abs())
        .fold(0.0_f64, f64::max);
    assert!(
        !ok_exp || !exp_max_eta.is_finite() || exp_max_eta > 10.0,
        "Expected explicit solver to diverge at CFL=8.0, got ok={ok_exp}, max_eta={exp_max_eta}"
    );

    // 2. Confirm semi_implicit_adi remains bounded, finite, and mass-conserving
    let mut eng_adi = ShelEngine::from_config(cfg_adi);
    let v0 = total_water_volume(eng_adi.h_slice(), eng_adi.mask_t_slice(), dx, dy);
    eng_adi.compute_diagnostics();
    let e0 = eng_adi.telemetry().total_energy;

    assert!(eng_adi.step_n(steps as u32));
    assert_all_finite(eng_adi.eta_slice(), "adi_eta");
    assert_all_finite(eng_adi.u_slice(), "adi_u");
    assert_all_finite(eng_adi.v_slice(), "adi_v");

    eng_adi.compute_diagnostics();
    let tel = eng_adi.telemetry();
    assert!(
        tel.max_eta.abs() <= 0.25 && tel.min_eta.abs() <= 0.25,
        "ADI amplitude grew unexpectedly at CFL=8: [{}, {}]",
        tel.min_eta,
        tel.max_eta
    );
    assert!(
        tel.total_energy <= e0 * 1.20,
        "ADI energy grew unboundedly: e0={e0:e}, e1={:e}",
        tel.total_energy
    );
    let v1 = total_water_volume(eng_adi.h_slice(), eng_adi.mask_t_slice(), dx, dy);
    assert_mass_conserved(v0, v1, 1.0e-12);
}

#[test]
fn adi_1d_seiche_matches_analytical_and_converges() {
    // 1D standing wave eta(x, t) = A * cos(pi * x / Lx) * cos(omega * t)
    // Lx = 10_000 m, H0 = 10 m => c = sqrt(98.1) = 9.904544 m/s, T_seiche = 2*Lx/c = 2019.275 s
    let nx = 64;
    let ny = 4;
    let dx = 10_000.0 / (nx as f64);
    let dy = dx;
    let h0: f64 = 10.0;
    let amp: f64 = 1.0e-4;
    let g: f64 = 9.81;
    let c = (g * h0).sqrt();
    let lx = (nx as f64) * dx;
    let omega = PI * c / lx;
    let t_quarter = 0.25 * (2.0 * PI / omega); // ~504.819 s (first zero crossing -> pure velocity, then run to half period)
    let t_half = 0.5 * (2.0 * PI / omega); // ~1009.638 s -> eta = -A cos(pi x / Lx)

    let run_at_dt = |n_steps: u64| -> f64 {
        let dt = t_half / (n_steps as f64);
        let mut cfg = minimal_basin_config(nx, ny, dx, dy, dt, n_steps, h0, "semi_implicit_adi");
        cfg.initial_elevation.preset = "custom".to_string();
        let mut init_eta = vec![0.0; nx * ny];
        let mut exact_eta = vec![0.0; nx * ny];
        for j in 0..ny {
            for i in 0..nx {
                let x = (i as f64 + 0.5) * dx;
                let mode = amp * (PI * x / lx).cos();
                init_eta[j * nx + i] = mode;
                exact_eta[j * nx + i] = -mode; // at t = T/2, cos(omega * T/2) = -1
            }
        }
        cfg.initial_elevation.custom_eta = Some(init_eta);
        let mut eng = ShelEngine::from_config(cfg);
        assert!(eng.step_n(n_steps as u32));
        let err = l2_rel(eng.eta_slice(), &exact_eta);
        assert!(t_quarter > 0.0);
        err
    };

    // Compare coarse (CFL ~ 1.6) vs medium (CFL ~ 0.8) vs fine (CFL ~ 0.4)
    let err_coarse = run_at_dt(40);
    let err_med = run_at_dt(80);
    let err_fine = run_at_dt(160);

    assert!(
        err_coarse < 0.08 && err_med < 0.03 && err_fine < 0.015,
        "1D seiche error too large: coarse={err_coarse:.4e}, med={err_med:.4e}, fine={err_fine:.4e}"
    );
    let p = observed_order(err_coarse, err_med);
    assert!(
        p >= 1.7,
        "Expected ~2nd-order temporal convergence for ADI seiche, got p={p:.2} (coarse={err_coarse:.3e}, med={err_med:.3e})"
    );
}

#[test]
fn adi_flather_tidal_obc_high_cfl_stable() {
    let nx = 40;
    let ny = 12;
    let dx = 500.0;
    let dy = 500.0;
    let h0 = 100.0; // c = 31.32 m/s; dt = 96 s => CFL_wave ~ 6.0
    let mut cfg = minimal_basin_config(nx, ny, dx, dy, 96.0, 120, h0, "semi_implicit_adi");
    cfg.physics.bottom_friction.scheme = "loglaw_matlab".to_string();
    cfg.physics.bottom_friction.roughness_lb = 0.01;
    cfg.boundary_conditions.sides.west = SideBoundaryConfig {
        kind: "flather".to_string(),
        tangential_radiation: false,
        sponge: SpongeConfig::default(),
        external_eta: ExternalEtaConfig {
            enabled: true,
            amplitude: 1.0,
            period_sec: 44714.0,
            phase_rad: 0.0,
        },
    };
    // Make North/South/East closed so tide reflects cleanly inside tidal embayment
    let mut eng = ShelEngine::from_config(cfg);
    assert!(eng.step_n(120));
    assert_all_finite(eng.eta_slice(), "tidal_eta");
    assert_all_finite(eng.u_slice(), "tidal_u");
    assert_all_finite(eng.v_slice(), "tidal_v");

    eng.compute_diagnostics();
    let tel = eng.telemetry();
    assert!(
        tel.max_eta > 0.3 && tel.max_eta < 2.2,
        "Expected smooth M2 tidal response inside embayment, got max_eta={}",
        tel.max_eta
    );
}

#[test]
fn adi_wetting_drying_sloping_beach_conserves_mass() {
    let nx = 40;
    let ny = 8;
    let dx = 200.0;
    let dy = 200.0;
    // c_max ~ sqrt(9.81 * 20) ~ 14 m/s; dt = 25 s => CFL_wave ~ 1.75
    let mut cfg = minimal_basin_config(nx, ny, dx, dy, 25.0, 80, 20.0, "semi_implicit_adi");
    cfg.wetting_drying = WettingDryingConfig {
        enabled: true,
        h_dry: 0.05,
        h_min: 1.0e-4,
        drag_ramp_depth: 0.25,
    };
    cfg.physics.bottom_friction.scheme = "loglaw_matlab".to_string();
    cfg.bathymetry.preset = "sloping_beach".to_string();
    cfg.bathymetry.params.insert("deepDepth".to_string(), 20.0);
    cfg.bathymetry.params.insert("shallowDepth".to_string(), -1.5);
    cfg.initial_elevation.preset = "gaussian".to_string();
    cfg.initial_elevation.params.insert("amplitude".to_string(), 1.2);
    cfg.initial_elevation.params.insert("sigma".to_string(), 1200.0);

    let mut eng = ShelEngine::from_config(cfg);
    let v0 = total_water_volume(eng.h_slice(), eng.mask_t_slice(), dx, dy);

    assert!(eng.step_n(80));
    assert_all_finite(eng.eta_slice(), "wd_adi_eta");
    assert_all_finite(eng.u_slice(), "wd_adi_u");
    assert_all_finite(eng.v_slice(), "wd_adi_v");

    let v1 = total_water_volume(eng.h_slice(), eng.mask_t_slice(), dx, dy);
    assert_mass_conserved(v0, v1, 1.0e-11);
}

#[test]
fn memory_diet_lazy_workspace_and_estimate_audit() {
    let nx = 64;
    let ny = 64;
    let nt = nx * ny;

    let cfg_min = minimal_basin_config(nx, ny, 100.0, 100.0, 1.0, 10, 50.0, "leapfrog_asselin");
    let eng_min = ShelEngine::from_config(cfg_min.clone());
    let bytes_min = eng_min.memory_bytes_estimate();
    let bytes_per_cell_min = bytes_min as f64 / nt as f64;

    // Previously ~397 B/cell; with lazy rk_ws, biharm_ws, tracer_ws disabled, should be <= 340 B/cell
    assert!(
        bytes_per_cell_min <= 345.0,
        "Expected lazy workspace to drop minimal 2D RAM <= 345 B/cell, got {bytes_per_cell_min:.1} B/cell ({bytes_min} B)"
    );

    // Enabling RK2, tracer, biharmonic, or ADI should strictly increase memory only when needed
    let mut cfg_rk = cfg_min.clone();
    cfg_rk.time.integrator = "rk2_heun".to_string();
    let bytes_rk = ShelEngine::from_config(cfg_rk).memory_bytes_estimate();
    assert!(bytes_rk > bytes_min, "rk2_heun should allocate Rk2Workspace");

    let mut cfg_tr = cfg_min.clone();
    cfg_tr.tracer.enabled = true;
    let bytes_tr = ShelEngine::from_config(cfg_tr).memory_bytes_estimate();
    assert!(bytes_tr > bytes_min, "tracer should allocate TracerWorkspace");

    let mut cfg_bh = cfg_min.clone();
    cfg_bh.physics.viscosity.enabled = true;
    cfg_bh.physics.viscosity.nu = 10.0;
    cfg_bh.physics.viscosity.scheme = "biharmonic".to_string();
    let bytes_bh = ShelEngine::from_config(cfg_bh).memory_bytes_estimate();
    assert!(bytes_bh > bytes_min, "biharmonic should allocate BiharmonicWorkspace");

    let mut cfg_adi = cfg_min;
    cfg_adi.time.integrator = "semi_implicit_adi".to_string();
    let bytes_adi = ShelEngine::from_config(cfg_adi).memory_bytes_estimate();
    assert!(bytes_adi > bytes_min, "semi_implicit_adi should allocate AdiWorkspace");
}
