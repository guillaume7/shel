//! Integration & physics verification tests for Wave 4 Stream B4:
//! Two-Layer Reduced-Gravity Baroclinic Mode (`two_layer.rs`).

use shel_wasm_engine::config::{ScenarioConfig, TwoLayerConfig};
use shel_wasm_engine::grid::Grid;
use shel_wasm_engine::two_layer::TwoLayerState;

fn make_base_config(nx: usize, ny: usize, dx: f64, dy: f64, dt: f64, depth0: f64) -> ScenarioConfig {
    let json = format!(
        r#"{{
          "schemaVersion": "shel-scenario/v1",
          "id": "b4-test",
          "name": "B4 Two-Layer Test",
          "grid": {{ "nx": {nx}, "ny": {ny}, "dx": {dx}, "dy": {dy} }},
          "time": {{ "dt": {dt}, "numSteps": 200, "integrator": "rk2_heun" }},
          "physics": {{
            "gravity": 9.81,
            "rho0": 1025.0,
            "coriolis": {{ "enabled": false, "mode": "f_plane", "f0": 0.0, "beta": 0.0 }},
            "viscosity": {{ "enabled": false, "nu": 0.0, "scheme": "laplacian_matlab" }},
            "advection": {{ "enabled": false, "scheme": "centered_flux_matlab" }},
            "bottomFriction": {{ "scheme": "none", "linearDragR": 0.0 }},
            "wind": {{ "enabled": false }}
          }},
          "boundaryConditions": {{
            "openBoundaryNumerics": "matlab",
            "noslipWalls": false,
            "sides": {{
              "north": {{ "kind": "closed_freeslip" }},
              "south": {{ "kind": "closed_freeslip" }},
              "east": {{ "kind": "closed_freeslip" }},
              "west": {{ "kind": "closed_freeslip" }}
            }}
          }},
          "wettingDrying": {{ "enabled": false }},
          "bathymetry": {{ "preset": "flat", "params": {{ "depth0": {depth0} }} }},
          "initialElevation": {{ "preset": "flat" }},
          "initialVelocity": {{ "preset": "zero" }},
          "tracer": {{ "enabled": false }}
        }}"#
    );
    serde_json::from_str(&json).expect("valid test ScenarioConfig JSON")
}

fn default_two_layer(enabled: bool, preset: &str, amp: f64, sigma: f64) -> TwoLayerConfig {
    TwoLayerConfig {
        enabled,
        rho1: 1025.0,
        rho2: 1028.0,
        upper_layer_rest_depth: 40.0,
        interfacial_drag: 0.0,
        initial_interface_preset: preset.to_string(),
        interface_amp: amp,
        interface_sigma: sigma,
    }
}

/// Parabolic sub-cell peak coordinate along row `j` in range `i_start..i_end`.
fn find_subcell_peak_x(field: &[f64], grid: &Grid, j: usize, i_start: usize, i_end: usize) -> f64 {
    let mut best_i = i_start;
    let mut best_val = f64::NEG_INFINITY;
    for i in i_start..i_end {
        let v = field[grid.idx_t(j, i)];
        if v > best_val {
            best_val = v;
            best_i = i;
        }
    }
    let mut x_peak = grid.x_t[grid.idx_t(j, best_i)];
    if best_i > i_start && best_i + 1 < i_end {
        let yl = field[grid.idx_t(j, best_i - 1)];
        let yc = field[grid.idx_t(j, best_i)];
        let yr = field[grid.idx_t(j, best_i + 1)];
        let denom = yl - 2.0 * yc + yr;
        if denom.abs() > 1.0e-18 {
            let delta = 0.5 * (yl - yr) / denom;
            x_peak += delta.clamp(-0.5, 0.5) * grid.dx;
        }
    }
    x_peak
}

/// Criterion 1: Exact independent layer volume conservation in a closed basin over 200 steps.
#[test]
fn exact_layer_volume_conservation_closed_basin() {
    let mut cfg = make_base_config(32, 24, 2000.0, 2000.0, 8.0, 200.0);
    cfg.physics.coriolis.enabled = true;
    cfg.physics.coriolis.f0 = 1.0e-4;
    cfg.physics.advection.enabled = true;
    cfg.physics.viscosity.enabled = true;
    cfg.physics.viscosity.nu = 50.0;
    cfg.two_layer = Some(TwoLayerConfig {
        enabled: true,
        rho1: 1025.0,
        rho2: 1028.0,
        upper_layer_rest_depth: 50.0,
        interfacial_drag: 1.0e-6,
        initial_interface_preset: "gaussian_dome".to_string(),
        interface_amp: 12.0,
        interface_sigma: 10000.0,
    });

    let mut grid = Grid::new(&cfg.grid, &cfg.physics.coriolis);
    let d = vec![200.0; grid.nt()];
    grid.rebuild_masks_from_depth(&d, cfg.boundary_conditions.noslip_walls, false);

    // Include a non-trivial surface elevation bump as well to excite both modes
    let xc = 0.5 * (grid.nx as f64) * grid.dx;
    let yc = 0.5 * (grid.ny as f64) * grid.dy;
    let mut init_eta1 = vec![0.0; grid.nt()];
    for k in 0..grid.nt() {
        let r2 = (grid.x_t[k] - xc).powi(2) + (grid.y_t[k] - yc).powi(2);
        init_eta1[k] = 0.35 * (-r2 / (2.0 * 9000.0_f64.powi(2))).exp();
    }
    let init_u = vec![0.0; grid.nu()];
    let init_v = vec![0.0; grid.nv()];

    let mut state = TwoLayerState::new(&cfg, &grid, &d, &init_eta1, &init_u, &init_v)
        .expect("two-layer should initialize when enabled");

    let vol1_init: f64 = state.h1.iter().sum();
    let vol2_init: f64 = state.h2.iter().sum();

    for _ in 0..200 {
        state.step_rk2(&cfg, &grid, &d, cfg.time.dt);
    }

    assert!(state.is_finite(), "two-layer state must remain finite");
    let vol1_final: f64 = state.h1.iter().sum();
    let vol2_final: f64 = state.h2.iter().sum();

    let rel_err_h1 = (vol1_final - vol1_init).abs() / vol1_init;
    let rel_err_h2 = (vol2_final - vol2_init).abs() / vol2_init;

    assert!(
        rel_err_h1 < 1.0e-13,
        "upper layer volume drift too large: rel_err_h1 = {rel_err_h1:.3e}"
    );
    assert!(
        rel_err_h2 < 1.0e-13,
        "lower layer volume drift too large: rel_err_h2 = {rel_err_h2:.3e}"
    );
}

/// Criterion 2: Internal gravity wave phase speed matches analytical c1 = sqrt(g' h1 h2 / (h1 + h2)) within ±6%.
#[test]
fn internal_wave_phase_speed_matches_analytical_c1() {
    let nx = 140;
    let ny = 6;
    let dx = 500.0;
    let dy = 500.0;
    let dt = 5.0; // c0 = sqrt(9.81 * 100) = 31.32 m/s -> CFL = 0.313
    let depth0 = 100.0;
    let h1_0 = 30.0;
    let h2_0 = depth0 - h1_0;
    let rho1 = 1025.0;
    let rho2 = 1028.0;

    let mut cfg = make_base_config(nx, ny, dx, dy, dt, depth0);
    cfg.two_layer = Some(TwoLayerConfig {
        enabled: true,
        rho1,
        rho2,
        upper_layer_rest_depth: h1_0,
        interfacial_drag: 0.0,
        initial_interface_preset: "flat".to_string(),
        interface_amp: 0.0,
        interface_sigma: 0.0,
    });

    let mut grid = Grid::new(&cfg.grid, &cfg.physics.coriolis);
    let d = vec![depth0; grid.nt()];
    grid.rebuild_masks_from_depth(&d, false, false);

    let init_eta1 = vec![0.0; grid.nt()];
    let init_u = vec![0.0; grid.nu()];
    let init_v = vec![0.0; grid.nv()];

    let mut state = TwoLayerState::new(&cfg, &grid, &d, &init_eta1, &init_u, &init_v)
        .expect("two-layer enabled");

    // Initialize clean 1D pure baroclinic Gaussian pulse in eta2 (eta1 = 0, uniform in y)
    let x0 = 0.5 * (nx as f64) * dx;
    let sigma = 3000.0;
    let amp = 0.25;
    for j in 0..ny {
        for i in 0..nx {
            let k = grid.idx_t(j, i);
            let e2 = amp * (-((grid.x_t[k] - x0).powi(2)) / (2.0 * sigma * sigma)).exp();
            state.h2[k] = h2_0 + e2;
            state.h1[k] = h1_0 - e2; // h1 + h2 = depth0 => eta1 == 0
        }
    }
    state.update_diagnostics(&grid, &d);

    let g_prime = cfg.physics.gravity * (rho2 - rho1) / rho2;
    let c1_exact = (g_prime * (h1_0 * h2_0) / (h1_0 + h2_0)).sqrt();

    let n_steps = 3600usize; // T = 18000 s -> distance ~14 km (28 cells)
    for _ in 0..n_steps {
        state.step_rk2(&cfg, &grid, &d, dt);
    }
    assert!(state.is_finite());

    let t_total = (n_steps as f64) * dt;
    let x_peak_right = find_subcell_peak_x(&state.eta2, &grid, ny / 2, nx / 2 + 4, nx - 2);
    let c1_measured = (x_peak_right - x0) / t_total;
    let rel_err = (c1_measured - c1_exact).abs() / c1_exact;

    assert!(
        rel_err < 0.06,
        "internal wave speed mismatch: measured={c1_measured:.4} m/s, exact={c1_exact:.4} m/s, rel_err={:.2}%",
        rel_err * 100.0
    );
}

/// Criterion 3: Barotropic limit consistency — pure barotropic surface wave propagates at c0 = sqrt(g(h1+h2))
/// with negligible spurious internal mode excitation.
#[test]
fn barotropic_limit_consistency() {
    let nx = 140;
    let ny = 6;
    let dx = 1000.0;
    let dy = 1000.0;
    let dt = 8.0; // c0 = 31.32 m/s -> CFL = 0.25
    let depth0 = 100.0;
    let h1_0 = 40.0;
    let rho1 = 1025.0;
    let rho2 = 1028.0;

    let mut cfg = make_base_config(nx, ny, dx, dy, dt, depth0);
    cfg.two_layer = Some(TwoLayerConfig {
        enabled: true,
        rho1,
        rho2,
        upper_layer_rest_depth: h1_0,
        interfacial_drag: 0.0,
        initial_interface_preset: "flat".to_string(),
        interface_amp: 0.0,
        interface_sigma: 0.0,
    });

    let mut grid = Grid::new(&cfg.grid, &cfg.physics.coriolis);
    let d = vec![depth0; grid.nt()];
    grid.rebuild_masks_from_depth(&d, false, false);

    // 1D Gaussian free-surface elevation bump with eta2 = 0, u1 = u2 = 0, v1 = v2 = 0
    let x0 = 0.5 * (nx as f64) * dx;
    let sigma = 5000.0;
    let amp = 0.2;
    let mut init_eta1 = vec![0.0; grid.nt()];
    for j in 0..ny {
        for i in 0..nx {
            let k = grid.idx_t(j, i);
            init_eta1[k] = amp * (-((grid.x_t[k] - x0).powi(2)) / (2.0 * sigma * sigma)).exp();
        }
    }
    let init_u = vec![0.0; grid.nu()];
    let init_v = vec![0.0; grid.nv()];

    let mut state = TwoLayerState::new(&cfg, &grid, &d, &init_eta1, &init_u, &init_v)
        .expect("two-layer enabled");

    let c0_exact = (cfg.physics.gravity * depth0).sqrt();
    let n_steps = 120usize; // T = 960 s -> distance ~30.1 km (30 cells)
    for _ in 0..n_steps {
        state.step_rk2(&cfg, &grid, &d, dt);
    }
    assert!(state.is_finite());

    let t_total = (n_steps as f64) * dt;
    let x_peak_right = find_subcell_peak_x(&state.eta1, &grid, ny / 2, nx / 2 + 5, nx - 2);
    let c0_measured = (x_peak_right - x0) / t_total;
    let rel_err_c0 = (c0_measured - c0_exact).abs() / c0_exact;

    assert!(
        rel_err_c0 < 0.03,
        "barotropic wave speed mismatch: measured={c0_measured:.4} m/s, exact={c0_exact:.4} m/s, rel_err={:.2}%",
        rel_err_c0 * 100.0
    );

    // Verify spurious baroclinic shear |u1 - u2| is negligible relative to barotropic current |u1|
    let max_u1 = state.u1.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    let max_shear = state
        .baroclinic_shear
        .iter()
        .copied()
        .fold(0.0_f64, f64::max);
    assert!(max_u1 > 1.0e-3, "barotropic wave should generate finite velocity");
    let shear_ratio = max_shear / max_u1;
    assert!(
        shear_ratio < 0.03,
        "spurious baroclinic shear too large in barotropic limit: max_shear/max_u1 = {shear_ratio:.4}"
    );

    // Verify internal APE is negligible compared to barotropic surface potential energy
    let tel = state.baroclinic_telemetry(&cfg, &grid, &d);
    let da = dx * dy;
    let pe_surface: f64 = state
        .eta1
        .iter()
        .map(|&e1| 0.5 * rho1 * cfg.physics.gravity * e1 * e1 * da)
        .sum();
    assert!(pe_surface > 0.0);
    assert!(
        tel.ape_internal / pe_surface < 0.01,
        "spurious internal APE ratio too large: {:.4}",
        tel.ape_internal / pe_surface
    );
}

/// Criterion 4: Disabled zero-allocation — returns `None` when `two_layer` is absent or `enabled == false`.
#[test]
fn disabled_two_layer_returns_none() {
    let mut cfg = make_base_config(16, 16, 1000.0, 1000.0, 5.0, 100.0);
    let grid = Grid::new(&cfg.grid, &cfg.physics.coriolis);
    let d = vec![100.0; grid.nt()];
    let eta = vec![0.0; grid.nt()];
    let u = vec![0.0; grid.nu()];
    let v = vec![0.0; grid.nv()];

    // Case A: cfg.two_layer == None
    cfg.two_layer = None;
    assert!(TwoLayerState::new(&cfg, &grid, &d, &eta, &u, &v).is_none());

    // Case B: cfg.two_layer == Some(enabled: false)
    cfg.two_layer = Some(default_two_layer(false, "gaussian_dome", 10.0, 5000.0));
    assert!(TwoLayerState::new(&cfg, &grid, &d, &eta, &u, &v).is_none());
}

/// Verify all 4 interface presets (and both TS/Rust alias names), field packing 40..=47,
/// sync_to_barotropic, and BaroclinicTelemetry JSON serialization.
#[test]
fn presets_field_packing_sync_and_telemetry() {
    let presets = [
        ("flat", 0.0),
        ("gaussian_dome", 10.0),
        ("gaussian_pycnocline", 10.0),
        ("coastal_kelvin", 12.0),
        ("internal_kelvin", 12.0),
        ("baroclinic_shear", 0.5),
        ("shear_jet", 0.5),
    ];

    for (preset, amp) in presets {
        let mut cfg = make_base_config(24, 20, 2000.0, 2000.0, 8.0, 200.0);
        cfg.physics.coriolis.enabled = true;
        cfg.physics.coriolis.f0 = 1.0e-4;
        cfg.physics.advection.enabled = true;
        cfg.physics.viscosity.enabled = true;
        cfg.physics.viscosity.nu = 20.0;
        cfg.two_layer = Some(default_two_layer(true, preset, amp, 8000.0));

        let mut grid = Grid::new(&cfg.grid, &cfg.physics.coriolis);
        let d = vec![200.0; grid.nt()];
        grid.rebuild_masks_from_depth(&d, false, false);
        let eta0 = vec![0.0; grid.nt()];
        let u0 = vec![0.0; grid.nu()];
        let v0 = vec![0.0; grid.nv()];

        let mut state = TwoLayerState::new(&cfg, &grid, &d, &eta0, &u0, &v0)
            .expect("preset should initialize");

        for _ in 0..20 {
            state.step_rk2(&cfg, &grid, &d, cfg.time.dt);
        }
        assert!(state.is_finite(), "preset {preset} became non-finite");

        // Pack all baroclinic field IDs 40..=47
        let mut buf = vec![0.0_f32; grid.nt()];
        for id in 40..=47 {
            assert!(
                state.copy_baroclinic_field_f32(id, &mut buf),
                "field id {id} must pack cleanly"
            );
            assert!(buf.iter().all(|v| v.is_finite()), "field {id} had non-finite value");
        }
        assert!(!state.copy_baroclinic_field_f32(39, &mut buf));
        assert!(!state.copy_baroclinic_field_f32(48, &mut buf));

        // Verify sync_to_barotropic
        let mut eta_bt = vec![0.0; grid.nt()];
        let mut h_bt = vec![0.0; grid.nt()];
        let mut u_bt = vec![0.0; grid.nu()];
        let mut v_bt = vec![0.0; grid.nv()];
        state.sync_to_barotropic(&mut eta_bt, &mut h_bt, &mut u_bt, &mut v_bt, &d);
        assert_eq!(eta_bt, state.eta1);
        assert_eq!(u_bt, state.u1);
        assert_eq!(v_bt, state.v1);
        for k in 0..grid.nt() {
            assert!((h_bt[k] - (state.h1[k] + state.h2[k])).abs() < 1e-12);
        }

        // Verify BaroclinicTelemetry JSON contains expected camelCase fields
        let json = state.baroclinic_telemetry_json(&cfg, &grid, &d);
        let val: serde_json::Value = serde_json::from_str(&json).expect("valid telemetry json");
        for key in [
            "keLayer1",
            "keLayer2",
            "ke1",
            "ke2",
            "apeInternal",
            "baroclinicRdM",
            "rdInternal",
            "maxAbsEta2",
            "gPrime",
            "c1Ms",
        ] {
            assert!(
                val.get(key).and_then(|x| x.as_f64()).is_some(),
                "missing numeric telemetry key {key} in {json}"
            );
        }
    }
}

/// Verify open Flather/radiative boundaries stay stable and radiate internal waves out of the basin.
#[test]
fn open_boundaries_radiate_cleanly() {
    let mut cfg = make_base_config(32, 24, 2000.0, 2000.0, 8.0, 200.0);
    cfg.boundary_conditions.sides.east.kind = "flather".to_string();
    cfg.boundary_conditions.sides.west.kind = "flather".to_string();
    cfg.boundary_conditions.sides.north.kind = "radiative".to_string();
    cfg.boundary_conditions.sides.south.kind = "radiative".to_string();
    cfg.two_layer = Some(default_two_layer(true, "gaussian_dome", 8.0, 8000.0));

    let mut grid = Grid::new(&cfg.grid, &cfg.physics.coriolis);
    let d = vec![200.0; grid.nt()];
    grid.rebuild_masks_from_depth(&d, false, false);
    let mut state = TwoLayerState::new(
        &cfg,
        &grid,
        &d,
        &vec![0.0; grid.nt()],
        &vec![0.0; grid.nu()],
        &vec![0.0; grid.nv()],
    )
    .expect("two-layer enabled");

    let tel0 = state.baroclinic_telemetry(&cfg, &grid, &d);
    for _ in 0..200 {
        state.step_rk2(&cfg, &grid, &d, cfg.time.dt);
    }
    assert!(state.is_finite(), "open-boundary run must remain finite");
    let tel1 = state.baroclinic_telemetry(&cfg, &grid, &d);
    assert!(
        tel1.ape_internal < tel0.ape_internal,
        "open boundaries should radiate internal APE out of the domain"
    );
}

/// Verify Beckers U5 momentum + MP5 continuity + 4th-order skew-symmetric Kronecker Coriolis
/// conserves both layer volumes to machine precision (<= 1e-13) and remains crisp & finite.
#[test]
fn beckers_u5_two_layer_conserves_volume_and_sharpens_fronts() {
    let mut cfg = make_base_config(48, 36, 2000.0, 2000.0, 8.0, 200.0);
    cfg.physics.coriolis.enabled = true;
    cfg.physics.coriolis.f0 = 1.0e-4;
    cfg.physics.advection.enabled = true;
    cfg.physics.advection.scheme = "beckers_u5".to_string();
    cfg.physics.viscosity.enabled = true;
    cfg.physics.viscosity.nu = 5.0;
    cfg.two_layer = Some(default_two_layer(true, "shear_jet", 0.5, 10000.0));

    let mut grid = Grid::new(&cfg.grid, &cfg.physics.coriolis);
    let d = vec![200.0; grid.nt()];
    grid.rebuild_masks_from_depth(&d, false, false);
    let mut state = TwoLayerState::new(
        &cfg,
        &grid,
        &d,
        &vec![0.0; grid.nt()],
        &vec![0.0; grid.nu()],
        &vec![0.0; grid.nv()],
    )
    .expect("two-layer enabled");

    let da = grid.dx * grid.dy;
    let v1_0: f64 = state.h1.iter().sum::<f64>() * da;
    let v2_0: f64 = state.h2.iter().sum::<f64>() * da;

    for _ in 0..150 {
        state.step_rk2(&cfg, &grid, &d, cfg.time.dt);
    }
    assert!(state.is_finite(), "beckers_u5 two-layer run must remain finite");

    let v1_1: f64 = state.h1.iter().sum::<f64>() * da;
    let v2_1: f64 = state.h2.iter().sum::<f64>() * da;
    let rel_v1 = (v1_1 - v1_0).abs() / v1_0;
    let rel_v2 = (v2_1 - v2_0).abs() / v2_0;
    assert!(rel_v1 < 1.0e-13, "Layer 1 volume drift under Beckers U5/MP5: {rel_v1:e}");
    assert!(rel_v2 < 1.0e-13, "Layer 2 volume drift under Beckers U5/MP5: {rel_v2:e}");
    let max_shear = state.baroclinic_shear.iter().copied().fold(0.0_f64, f64::max);
    assert!(max_shear > 0.05, "Expected active baroclinic shear jet, got {max_shear:.4}");
}
