//! Verification tests for Wave 4 Stream B3:
//! - Lagrangian RK4 drifter advection & C-grid bilinear interpolation
//! - Land/dry-cell boundary guarding and domain exit
//! - Live mid-run eta pulse, tracer plume, continuous dye emitters, and moving Holland cyclone
//! - Serde wire compatibility for `LivePerturbationCmd`

use std::f64::consts::TAU;

use shel_wasm_engine::config::{
    CoriolisConfig, DriftersConfig, DyeEmitterConfig, GridConfig, ScenarioConfig,
};
use shel_wasm_engine::drifters::{sample_uv_cgrid, DrifterEnsemble, HARD_MAX_DRIFTERS};
use shel_wasm_engine::grid::Grid;
use shel_wasm_engine::live_perturb::{
    apply_dye_emitters, inject_eta_pulse, inject_tracer_plume, LivePerturbationCmd, MovingCyclone,
};
use shel_wasm_engine::stepper::{step_once, SolverWorkspace};

fn make_grid(nx: usize, ny: usize, dx: f64, dy: f64) -> Grid {
    let gcfg = GridConfig {
        nx,
        ny,
        dx,
        dy,
        x_origin: 0.0,
        y_origin: 0.0,
    };
    let cor = CoriolisConfig {
        enabled: false,
        mode: "f_plane".to_string(),
        f0: 0.0,
        beta: 0.0,
        latitude_deg: None,
    };
    Grid::new(&gcfg, &cor)
}

#[test]
fn test_solid_body_rotation_rk4_orbit_accuracy() {
    let grid = make_grid(40, 40, 1000.0, 1000.0);
    let cx = 20_000.0;
    let cy = 20_000.0;
    let omega = 2.0e-4; // rad/s

    // Populate exact staggered C-grid solid-body rotation: u = -omega*(y - cy), v = +omega*(x - cx)
    let mut u = vec![0.0; grid.nu()];
    for j in 0..grid.ny {
        let y_u = grid.y_origin + (j as f64 + 0.5) * grid.dy;
        for i in 0..=grid.nx {
            u[grid.idx_u(j, i)] = -omega * (y_u - cy);
        }
    }
    let mut v = vec![0.0; grid.nv()];
    for j in 0..=grid.ny {
        for i in 0..grid.nx {
            let x_v = grid.x_origin + (i as f64 + 0.5) * grid.dx;
            v[grid.idx_v(j, i)] = omega * (x_v - cx);
        }
    }

    // Verify bilinear interpolation reproduces exact linear solid-body velocity
    let test_x = cx + 7_345.0;
    let test_y = cy - 4_123.0;
    let (su, sv) = sample_uv_cgrid(test_x, test_y, &u, &v, &grid);
    assert!((su - (-omega * (test_y - cy))).abs() < 1e-12);
    assert!((sv - (omega * (test_x - cx))).abs() < 1e-12);

    // Negative Okubo-Weiss (pure solid-body vorticity = 2*omega, strain = 0 => Q < 0)
    let ow = vec![-2.0 * omega * omega; grid.nt()];
    let wet_t: Vec<u8> = vec![1; grid.nt()];

    let r0 = 8_000.0;
    let mut ensemble = DrifterEnsemble::new(16);
    assert_eq!(ensemble.spawn_points(&[(cx + r0, cy)], &grid, &wet_t), 1);

    let period = TAU / omega;
    let n_steps = 200;
    let dt = period / (n_steps as f64);

    for _ in 0..n_steps {
        ensemble.advance_rk4(dt, &u, &v, &ow, &wet_t, &grid);
    }

    assert_eq!(ensemble.alive_count(), 1);
    let p = &ensemble.points()[0];
    assert!(p.alive);
    assert!(p.x.is_finite() && p.y.is_finite());

    let r_final = ((p.x - cx).powi(2) + (p.y - cy).powi(2)).sqrt();
    let rel_radial_err = (r_final - r0).abs() / r0;
    assert!(
        rel_radial_err < 1.0e-4,
        "RK4 relative radial error too large: {rel_radial_err}"
    );
    let pos_err = ((p.x - (cx + r0)).powi(2) + (p.y - cy).powi(2)).sqrt() / r0;
    assert!(
        pos_err < 1.0e-3,
        "RK4 orbit phase/return error too large: {pos_err}"
    );
    assert!(
        p.ow < 0.0,
        "Drifter in solid-body rotation should sample negative Okubo-Weiss"
    );
}

#[test]
fn test_inject_eta_pulse_volume_and_leapfrog_smoothness() {
    let mut grid = make_grid(32, 32, 1000.0, 1000.0);
    let nt = grid.nt();
    let mut d = vec![50.0; nt];
    // Mark a small land corner so mask_t == 0 is tested
    d[grid.idx_t(0, 0)] = -10.0;
    grid.rebuild_masks_from_depth(&d, true, false);

    let mut eta = vec![0.0; nt];
    let mut eta_old = vec![0.0; nt];
    let mut h = d.clone();
    let mut h_old = d.clone();
    let wet_t: Vec<u8> = Vec::new();

    let x0 = 16_000.0;
    let y0 = 16_000.0;
    let amp = 0.75;
    let sigma = 3_500.0;

    inject_eta_pulse(
        &mut eta,
        &mut eta_old,
        &mut h,
        &mut h_old,
        &d,
        &wet_t,
        &grid,
        x0,
        y0,
        amp,
        sigma,
    );

    // Land cell must remain completely untouched
    assert_eq!(eta[grid.idx_t(0, 0)], 0.0);
    assert_eq!(eta_old[grid.idx_t(0, 0)], 0.0);

    let mut expected_vol = 0.0;
    let mut actual_vol = 0.0;
    let da = grid.dx * grid.dy;
    for k in 0..nt {
        // Identical update on both Leapfrog levels
        assert!((eta[k] - eta_old[k]).abs() < 1e-15);
        if grid.mask_t[k] != 0 {
            assert!((h[k] - (eta[k] + d[k])).abs() < 1e-14);
            assert!((h_old[k] - (eta_old[k] + d[k])).abs() < 1e-14);
            let dx = grid.x_t[k] - x0;
            let dy = grid.y_t[k] - y0;
            expected_vol += amp * (-(dx * dx + dy * dy) / (2.0 * sigma * sigma)).exp() * da;
            actual_vol += eta[k] * da;
        }
    }
    assert!(
        (actual_vol - expected_vol).abs() < 1e-6 * expected_vol.abs().max(1.0),
        "Volume mismatch: actual={actual_vol}, expected={expected_vol}"
    );

    // Verify 1 step of Leapfrog produces smooth radiation with zero odd-even jump
    let json = r#"{
      "schemaVersion": "shel-scenario/v1",
      "id": "pulse-smooth",
      "name": "Pulse Smoothness",
      "grid": { "nx": 32, "ny": 32, "dx": 1000.0, "dy": 1000.0 },
      "time": { "dt": 2.0, "numSteps": 10, "asselinNu": 0.1, "integrator": "leapfrog_asselin" },
      "physics": {
        "coriolis": { "enabled": false, "mode": "f_plane", "f0": 0.0 },
        "viscosity": { "enabled": false, "nu": 0.0 },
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
      "bathymetry": { "preset": "flat", "params": { "depth0": 50.0 } },
      "initialElevation": { "preset": "flat" },
      "initialVelocity": { "preset": "zero" },
      "tracer": { "enabled": false }
    }"#;
    let cfg: ScenarioConfig = serde_json::from_str(json).expect("valid config");
    let grid_flat = Grid::new(&cfg.grid, &cfg.physics.coriolis);
    let d_flat = vec![50.0; grid_flat.nt()];
    let mut eta_s = vec![0.0; grid_flat.nt()];
    let mut h_s = d_flat.clone();
    let mut u_s = vec![0.0; grid_flat.nu()];
    let mut v_s = vec![0.0; grid_flat.nv()];
    let mut tr_s = vec![0.0; grid_flat.nt()];
    let mut ws = SolverWorkspace::new(&grid_flat, &eta_s, &h_s, &u_s, &v_s, cfg.time.dt);

    // Step 2 steps first so Leapfrog is in steady mid-run state, then inject pulse
    let mut step_count = 0u64;
    let mut sim_time = 0.0f64;
    let mut tr_steps = 0u64;
    for _ in 0..2 {
        assert!(step_once(
            &mut eta_s,
            &mut h_s,
            &mut u_s,
            &mut v_s,
            &d_flat,
            &mut tr_s,
            &mut ws,
            &grid_flat,
            &cfg,
            &mut step_count,
            &mut sim_time,
            &mut tr_steps,
        ));
    }

    inject_eta_pulse(
        &mut eta_s,
        &mut ws.eta_old,
        &mut h_s,
        &mut ws.h_old,
        &d_flat,
        &[],
        &grid_flat,
        16_000.0,
        16_000.0,
        0.5,
        3_000.0,
    );
    let peak_before = eta_s[grid_flat.idx_t(16, 16)];
    assert!(step_once(
        &mut eta_s,
        &mut h_s,
        &mut u_s,
        &mut v_s,
        &d_flat,
        &mut tr_s,
        &mut ws,
        &grid_flat,
        &cfg,
        &mut step_count,
        &mut sim_time,
        &mut tr_steps,
    ));
    let peak_after = eta_s[grid_flat.idx_t(16, 16)];
    // Starting from zero velocity at the injected pulse, dh/dt = 0 at step 1 so eta should stay very close to peak_before
    assert!(
        (peak_after - peak_before).abs() < 1e-2,
        "Unexpected Leapfrog jump after eta pulse: before={peak_before}, after={peak_after}"
    );
}

#[test]
fn test_moving_cyclone_symmetry_peak_pressure_and_track() {
    let grid = make_grid(64, 64, 5_000.0, 5_000.0); // 320 km x 320 km
    let x0 = 100_000.0;
    let y0 = 160_000.0;
    let vmax = 50.0;
    let rmw = 30_000.0;
    let dp_hpa = 55.0;
    let rho_air = 1.225;
    let rho0 = 1025.0;

    let mut cyc = MovingCyclone::launch(x0, y0, 10.0, 2.0, vmax, rmw, dp_hpa, 1.0);
    assert!(cyc.active);

    // 1. Eye (r = 0): strictly zero wind, zero wind stress, zero pressure gradient, no NaN
    let (ue, ve) = cyc.wind_uv_at(x0, y0);
    assert_eq!((ue, ve), (0.0, 0.0));
    let (txe, tye) = cyc.wind_stress_uv_at(x0, y0, rho_air);
    assert_eq!((txe, tye), (0.0, 0.0));
    assert_eq!(cyc.pressure_grad_x_at(x0, y0, rho0), 0.0);
    assert_eq!(cyc.pressure_grad_y_at(x0, y0, rho0), 0.0);

    // Near-eye numerical stability check (tiny radius -> no NaN/Inf)
    let (un, vn) = cyc.wind_uv_at(x0 + 1.0e-3, y0);
    assert!(un.is_finite() && vn.is_finite());

    // 2. Peak at r = rmw across all cardinal azimuths + NH counterclockwise spin
    let (u_e, v_e) = cyc.wind_uv_at(x0 + rmw, y0);
    assert!(u_e.abs() < 1e-12);
    assert!((v_e - vmax).abs() < 1e-10, "East of NH eye should blow North at vmax, got v={v_e}");

    let (u_n, v_n) = cyc.wind_uv_at(x0, y0 + rmw);
    assert!((u_n - (-vmax)).abs() < 1e-10, "North of NH eye should blow West at vmax, got u={u_n}");
    assert!(v_n.abs() < 1e-12);

    let (u_w, v_w) = cyc.wind_uv_at(x0 - rmw, y0);
    assert!(u_w.abs() < 1e-12);
    assert!((v_w - (-vmax)).abs() < 1e-10);

    let (u_s, v_s) = cyc.wind_uv_at(x0, y0 - rmw);
    assert!((u_s - vmax).abs() < 1e-10);
    assert!(v_s.abs() < 1e-12);

    // Wind stress peaks strictly at r = rmw compared to inner and outer radii
    let stress_mag = |x: f64, y: f64| {
        let (tx, ty) = cyc.wind_stress_uv_at(x, y, rho_air);
        (tx * tx + ty * ty).sqrt()
    };
    let tau_rmw = stress_mag(x0 + rmw, y0);
    let tau_inner = stress_mag(x0 + 0.5 * rmw, y0);
    let tau_outer = stress_mag(x0 + 2.0 * rmw, y0);
    assert!(tau_rmw > tau_inner && tau_rmw > tau_outer);

    // 3. Southern Hemisphere flips rotation direction cleanly
    let cyc_sh = MovingCyclone::launch(x0, y0, 0.0, 0.0, vmax, rmw, dp_hpa, -1.0);
    let (_, v_e_sh) = cyc_sh.wind_uv_at(x0 + rmw, y0);
    assert!((v_e_sh - (-vmax)).abs() < 1e-10, "East of SH eye should blow South");

    // 4. Inverted-barometer forcing points inward toward the low-pressure eye
    assert!(cyc.pressure_grad_x_at(x0 + rmw, y0, rho0) < 0.0);
    assert!(cyc.pressure_grad_x_at(x0 - rmw, y0, rho0) > 0.0);
    assert!(cyc.pressure_grad_y_at(x0, y0 + rmw, rho0) < 0.0);
    assert!(cyc.pressure_grad_y_at(x0, y0 - rmw, rho0) > 0.0);

    // 5. Smooth translation & automatic deactivation once far outside domain
    cyc.advance(100.0, &grid);
    assert!((cyc.x_m - (x0 + 1_000.0)).abs() < 1e-10);
    assert!((cyc.y_m - (y0 + 200.0)).abs() < 1e-10);
    assert!(cyc.active);

    // Advance far outside domain (x > 320 km + 5*30 km = 470 km)
    cyc.advance(50_000.0, &grid);
    assert!(!cyc.active, "Cyclone should deactivate once far outside domain");
    assert_eq!(cyc.wind_uv_at(cyc.x_m + rmw, cyc.y_m), (0.0, 0.0));

    // Manual clear
    let mut cyc2 = MovingCyclone::launch(x0, y0, 5.0, 0.0, 40.0, rmw, 30.0, 1.0);
    cyc2.clear();
    assert!(!cyc2.active);
}

#[test]
fn test_land_boundary_guard_and_domain_exit() {
    let mut grid = make_grid(24, 24, 1000.0, 1000.0);
    let mut d = vec![50.0; grid.nt()];
    // Place a solid land island block in the middle: ix in 10..=14, iy in 8..=16
    for j in 8..=16 {
        for i in 10..=14 {
            d[grid.idx_t(j, i)] = -99.0;
        }
    }
    grid.rebuild_masks_from_depth(&d, true, false);

    // Strong eastward + slight northward current pushing directly into the island
    let u = vec![2.5; grid.nu()];
    let v = vec![0.4; grid.nv()];
    let ow = vec![0.0; grid.nt()];
    let wet_t = vec![1u8; grid.nt()];

    let mut ensemble = DrifterEnsemble::new(64);
    // Attempting to spawn on land should be skipped
    assert_eq!(ensemble.spawn_points(&[(12_500.0, 12_500.0)], &grid, &wet_t), 0);

    // Spawn a column of drifters just west of the island + one near east open boundary
    let mut pts = Vec::new();
    for j in 8..=16 {
        pts.push((8_500.0, (j as f64 + 0.5) * 1000.0));
    }
    pts.push((23_200.0, 3_500.0)); // near east exit
    let spawned = ensemble.spawn_points(&pts, &grid, &wet_t);
    assert_eq!(spawned, pts.len());

    // Advance 120 steps (dt = 60s -> 18 km travel if unobstructed)
    for _ in 0..120 {
        ensemble.advance_rk4(60.0, &u, &v, &ow, &wet_t, &grid);
        for p in ensemble.points() {
            assert!(p.x.is_finite() && p.y.is_finite() && p.ow.is_finite());
            if p.alive {
                let ix = ((p.x - grid.x_origin) / grid.dx).floor() as usize;
                let iy = ((p.y - grid.y_origin) / grid.dy).floor() as usize;
                let k = grid.idx_t(iy.min(grid.ny - 1), ix.min(grid.nx - 1));
                assert_eq!(
                    grid.mask_t[k], 1,
                    "Drifter {} entered land cell ({ix}, {iy}) at ({}, {})",
                    p.id, p.x, p.y
                );
            }
        }
    }

    // The drifter near the east open boundary must have exited cleanly (`alive == false`)
    let east_drifter = ensemble.points().last().unwrap();
    assert!(!east_drifter.alive, "Drifter leaving open boundary should be marked dead");
}

#[test]
fn test_continuous_vertical_line_dye_emitter_and_plume() {
    let mut grid = make_grid(30, 30, 1000.0, 1000.0);
    let mut d = vec![40.0; grid.nt()];
    // Put a land cell right on the line to confirm land masking
    d[grid.idx_t(15, 6)] = -5.0;
    grid.rebuild_masks_from_depth(&d, true, false);

    let mut tracer = vec![0.0; grid.nt()];
    let wet_t: Vec<u8> = Vec::new();

    let emitters = vec![DyeEmitterConfig {
        enabled: true,
        kind: "vertical_line".to_string(),
        x_meters: 6_500.0,
        y_meters: 15_000.0,
        half_length_m: Some(5_000.0), // spans y in [10_000, 20_000]
        radius_m: 1_000.0,
        concentration: 1.5,
    }];

    apply_dye_emitters(&mut tracer, &wet_t, &grid, &emitters);

    // Along the vertical segment at x = 6_500 (ix = 6), wet cells in iy = 10..20 should reach ~1.5
    assert!((tracer[grid.idx_t(12, 6)] - 1.5).abs() < 1e-12);
    assert!((tracer[grid.idx_t(18, 6)] - 1.5).abs() < 1e-12);
    // Land cell on the segment must remain 0
    assert_eq!(tracer[grid.idx_t(15, 6)], 0.0);
    // Far away cell must remain near 0
    assert!(tracer[grid.idx_t(15, 25)] < 1e-6);

    // Simulate advection washing away half the dye, then re-apply emitter -> replenishes to 1.5
    for v in &mut tracer {
        *v *= 0.3;
    }
    assert!(tracer[grid.idx_t(12, 6)] < 0.5);
    apply_dye_emitters(&mut tracer, &wet_t, &grid, &emitters);
    assert!((tracer[grid.idx_t(12, 6)] - 1.5).abs() < 1e-12);

    // Test one-shot inject_tracer_plume clamping to [0.0, 10.0]
    inject_tracer_plume(&mut tracer, &wet_t, &grid, 15_500.0, 15_500.0, 15.0, 2_000.0);
    assert!((tracer[grid.idx_t(15, 15)] - 10.0).abs() < 1e-12);
    for &c in &tracer {
        assert!((0.0..=10.0).contains(&c));
    }
}

#[test]
fn test_drifter_patterns_cap_snapshots_and_cmd_serde() {
    let grid = make_grid(32, 32, 1000.0, 1000.0);
    let wet_t = vec![1u8; grid.nt()];

    // Config-based init with grid_5x5
    let cfg = DriftersConfig {
        enabled: true,
        max_count: 999, // must clamp to HARD_MAX_DRIFTERS (500)
        trail_length: 40,
        init_pattern: "grid_5x5".to_string(),
    };
    let mut ens = DrifterEnsemble::init_from_config(&cfg, &grid, &wet_t);
    assert_eq!(ens.max_count, HARD_MAX_DRIFTERS);
    assert_eq!(ens.count(), 25);
    assert_eq!(ens.alive_count(), 25);

    // Snapshot buffers
    let (xs, ys, ows, alive) = ens.snapshot_buffers();
    assert_eq!(xs.len(), 25);
    assert_eq!(ys.len(), 25);
    assert_eq!(ows.len(), 25);
    assert_eq!(alive.len(), 25);
    let (interleaved, ows2, alive2) = ens.snapshot_interleaved();
    assert_eq!(interleaved.len(), 50);
    assert_eq!(ows2.len(), 25);
    assert_eq!(alive2.len(), 25);

    // Eddy ring + cross transect + clear
    ens.clear();
    assert_eq!(ens.count(), 0);
    assert_eq!(ens.spawn_pattern("eddy_ring", &grid, &wet_t), 24);
    assert_eq!(ens.spawn_pattern("cross_transect", &grid, &wet_t), 25);
    assert_eq!(ens.count(), 49);

    // Wire JSON deserialization matching worker.ts LivePerturbation payloads
    let pulse_json = r#"{"kind":"eta_pulse","xMeters":12000,"yMeters":15000,"amplitudeM":0.5,"sigmaM":4000}"#;
    let cmd: LivePerturbationCmd = serde_json::from_str(pulse_json).expect("eta_pulse json");
    assert!(matches!(cmd, LivePerturbationCmd::EtaPulse { amplitude_m, .. } if (amplitude_m - 0.5).abs() < 1e-12));

    let plume_json = r#"{"kind":"tracer_plume","xMeters":8000,"yMeters":9000,"concentration":2.0,"sigmaM":3000}"#;
    let cmd2: LivePerturbationCmd = serde_json::from_str(plume_json).expect("tracer_plume json");
    assert!(matches!(cmd2, LivePerturbationCmd::TracerPlume { concentration, .. } if (concentration - 2.0).abs() < 1e-12));

    let cyc_ts_json = r#"{"kind":"moving_cyclone","active":true,"xMeters":50000,"yMeters":60000,"vxMs":8,"vyMs":-2,"maxWindMs":45,"radiusMaxWindM":25000,"pressureDropHpa":50}"#;
    let cmd3: LivePerturbationCmd = serde_json::from_str(cyc_ts_json).expect("moving_cyclone json");
    assert!(matches!(cmd3, LivePerturbationCmd::Cyclone { active: true, max_wind_ms, radius_max_wind_m, .. } if (max_wind_ms - 45.0).abs() < 1e-12 && (radius_max_wind_m - 25000.0).abs() < 1e-12));

    let clear_json = r#"{"kind":"clear_cyclone"}"#;
    let cmd4: LivePerturbationCmd = serde_json::from_str(clear_json).expect("clear_cyclone json");
    assert!(matches!(cmd4, LivePerturbationCmd::ClearCyclone));
}
