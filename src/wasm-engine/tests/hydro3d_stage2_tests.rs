//! Wave 8 (Epic E8.0 — Stage 2): 4-Tier Headless Verification Suite for
//! Full 3D Hydrostatic, CSR Active-Water Packing & Mixed Precision (`Core3D<B: BulkFloat>`).
//!
//! Covers every Epic E8.0 headless gate:
//! 1. 1D vertical implicit Thomas diffusion: analytical Gaussian match, convergence & exact `<= 1e-14` conservation.
//! 2. Analytical Ekman (1905) spiral: full vertical profile `(u(z), v(z))`, `-45°` surface angle, and Ekman transport.
//! 3. `mixed_f64_f32` vs `strict_f64` baroclinic equivalence (`L2_rel <= 1e-5`) & exact volume drift (`<= 1e-13`).
//! 4. `512x512x30` coastal 3D CSR packing & memory budget (`< 250 MB` total engine heap).
//! 5. Turbulence closures (`pacanowski_philander`, `gotm_keps`, `gotm_my25`) & UNESCO-1983 / TEOS-10 EOS.
//! 6. Barotropic/baroclinic mode-split depth-averaged velocity consistency & 3D continuity `w`.
//! 7. Zero-cost disabled guard, packed WebGL fields `90..=97`, and JSON telemetry/column profiles.

mod common;

use common::{assert_all_finite, assert_mass_conserved, l2_rel, minimal_basin_config, total_water_volume};
use shel_wasm_engine::config::{Baroclinic3DConfig, Stage2Config, VerticalGridConfig, VerticalMixingConfig};
use shel_wasm_engine::csr3d::CsrGrid3D;
use shel_wasm_engine::grid::Grid;
use shel_wasm_engine::hydro3d::{
    eos_density_anomaly_kg_m3, solve_vertical_diffusion_column_f64, Hydro3DState,
};
use shel_wasm_engine::rpe_ape::{
    analytical_cylinder_adjustment, bessel_i0, bessel_i1, compute_3d_pe_rpe_ape,
};
use shel_wasm_engine::ShelEngine;

#[test]
fn stage2_1d_vertical_diffusion_gaussian_match_and_conservation() {
    let h_tot = 60.0_f64;
    let kv = 0.02_f64;
    let z0 = -30.0_f64;
    let t0 = 200.0_f64;
    let t_run = 600.0_f64;
    let t1 = t0 + t_run;

    let run_case = |nz: usize, n_steps: usize| -> (f64, f64) {
        let dz_val = h_tot / (nz as f64);
        let dz = vec![dz_val; nz];
        let diff_face = vec![kv; nz];
        let mut phi = vec![0.0_f64; nz];
        let mut z_mid = vec![0.0_f64; nz];
        let norm0 = (4.0 * std::f64::consts::PI * kv * t0).sqrt();
        for k in 0..nz {
            z_mid[k] = -h_tot + ((k as f64) + 0.5) * dz_val;
            let d = z_mid[k] - z0;
            phi[k] = (-d * d / (4.0 * kv * t0)).exp() / norm0;
        }
        let m0: f64 = phi.iter().zip(dz.iter()).map(|(&p, &d)| p * d).sum();

        let mut lower = vec![0.0; nz];
        let mut diag = vec![0.0; nz];
        let mut upper = vec![0.0; nz];
        let mut rhs = vec![0.0; nz];
        let mut c_prime = vec![0.0; nz];
        let mut d_prime = vec![0.0; nz];

        let dt = t_run / (n_steps as f64);
        for _ in 0..n_steps {
            solve_vertical_diffusion_column_f64(
                &mut phi,
                &dz,
                &diff_face,
                nz,
                dt,
                0.0,
                0.0,
                0.0,
                &mut lower,
                &mut diag,
                &mut upper,
                &mut rhs,
                &mut c_prime,
                &mut d_prime,
            );
        }
        let m1: f64 = phi.iter().zip(dz.iter()).map(|(&p, &d)| p * d).sum();
        let mass_rel = (m1 - m0).abs() / m0;

        let norm1 = (4.0 * std::f64::consts::PI * kv * t1).sqrt();
        let exact: Vec<f64> = z_mid
            .iter()
            .map(|&z| {
                let d = z - z0;
                (-d * d / (4.0 * kv * t1)).exp() / norm1
            })
            .collect();
        (l2_rel(&phi, &exact), mass_rel)
    };

    let (err_coarse, mass_c) = run_case(60, 150);
    let (err_fine, mass_f) = run_case(120, 600);

    assert!(
        mass_c <= 1.0e-13 && mass_f <= 1.0e-13,
        "1D implicit Thomas diffusion mass conservation violated: coarse={mass_c:.3e}, fine={mass_f:.3e}"
    );
    assert!(
        err_fine < 0.01,
        "1D vertical diffusion Gaussian L2_rel too large: fine={err_fine:.4e}"
    );
    assert!(
        err_fine < err_coarse * 0.45,
        "Expected clear convergence under refinement: coarse={err_coarse:.4e}, fine={err_fine:.4e}"
    );
}

#[test]
fn stage2_ekman_spiral_analytical_match() {
    // Open-ocean Northern Hemisphere Ekman layer (H = 140 m ~ 5 * D_E, D_E = sqrt(2*nu/f) = 28.28 m)
    let f0 = 1.0e-4_f64;
    let nu_v = 0.04_f64;
    let d_ekman = (2.0 * nu_v / f0).sqrt(); // 28.284 m
    let h_depth = 140.0_f64;
    let u_wind = 10.0_f64;

    let mut cfg = minimal_basin_config(4, 4, 2000.0, 2000.0, 300.0, 4500, h_depth, "semi_implicit_adi");
    cfg.physics.coriolis.enabled = true;
    cfg.physics.coriolis.mode = "f_plane".to_string();
    cfg.physics.coriolis.f0 = f0;
    cfg.physics.wind.enabled = true;
    cfg.physics.wind.u_wind = u_wind;
    cfg.physics.wind.v_wind = 0.0;
    // Deep-bed linear drag (at z = -5*D_E where Ekman spiral ~ e^-5 = 0.0067) damps
    // the undamped barotropic inertial oscillation cleanly (~7 e-foldings over 4500 steps).
    cfg.physics.bottom_friction.scheme = "linear".to_string();
    cfg.physics.bottom_friction.linear_drag_r = 0.05;

    let mut s2 = Stage2Config::default();
    s2.enabled = true;
    s2.precision_mode = "strict_f64".to_string();
    s2.barotropic_coupling = false; // Pure open-ocean 1D Ekman column (no horizontal PG)
    s2.vertical_grid = VerticalGridConfig {
        kind: "sigma".to_string(),
        domain_depth_m: h_depth,
        layers: Vec::new(),
        nz: 70,
        remove_land_bottom_layers: true,
    };
    s2.vertical_mixing = VerticalMixingConfig {
        scheme: "constant".to_string(),
        nu_v0: nu_v,
        nu_v_max: nu_v,
        kv_bg: nu_v,
        implicit_thomas_vertical: true,
    };
    cfg.stage2 = Some(s2);

    // Exact kinematic wind stress (tau_x / rho0 [m^2/s^2]) used by SHEL's compute_wind_stress
    let rho0 = cfg.physics.rho0;
    let (tau_kin_x, _) = shel_wasm_engine::momentum::compute_wind_stress(
        cfg.physics.wind.u_wind,
        cfg.physics.wind.v_wind,
        rho0,
        cfg.physics.wind.rho_air,
        &cfg.physics.wind.scheme,
    );
    let v0_ana = tau_kin_x / (f0 * nu_v).sqrt();

    let mut eng = ShelEngine::from_config(cfg);
    // Integrate ~21 inertial periods (1,350,000 s = 4500 steps @ 300 s -> ~7 viscous e-foldings)
    assert!(eng.step_n(4500));

    let prof = eng.hydro3d_column_profile(2, 2).expect("3D profile should exist");
    assert_eq!(prof.nz, 70);

    let mut u_ana = Vec::with_capacity(prof.nz);
    let mut v_ana = Vec::with_capacity(prof.nz);
    let mut u_trans = 0.0_f64;
    let mut v_trans = 0.0_f64;
    for k in 0..prof.nz {
        let z = prof.z_mid_m[k]; // <= 0
        let arg = z / d_ekman - std::f64::consts::FRAC_PI_4;
        let decay = (z / d_ekman).exp();
        u_ana.push(v0_ana * decay * arg.cos());
        v_ana.push(v0_ana * decay * arg.sin());
        u_trans += prof.u_ms[k] * prof.dz_m[k];
        v_trans += prof.v_ms[k] * prof.dz_m[k];
    }

    let u_err = l2_rel(&prof.u_ms, &u_ana);
    let v_err = l2_rel(&prof.v_ms, &v_ana);
    assert!(
        u_err < 0.03 && v_err < 0.03,
        "Ekman spiral profile mismatch: u_err={u_err:.4e}, v_err={v_err:.4e}"
    );

    // Surface current direction: ~ -45 deg (45 deg to the right of eastward wind in NH)
    let u_surf = *prof.u_ms.last().unwrap();
    let v_surf = *prof.v_ms.last().unwrap();
    let angle_deg = v_surf.atan2(u_surf).to_degrees();
    assert!(
        (angle_deg + 45.0).abs() < 3.0,
        "Ekman surface angle should be near -45 deg (SE), got {angle_deg:.2} deg"
    );

    // Depth-integrated Ekman transport: U_E ~ 0, V_E = -(tau_x / rho0) / f0
    let ve_exact = -tau_kin_x / f0;
    let ve_rel = (v_trans - ve_exact).abs() / ve_exact.abs();
    assert!(
        ve_rel < 0.02 && u_trans.abs() < 0.03 * ve_exact.abs(),
        "Ekman transport mismatch: U_E={u_trans:.5}, V_E={v_trans:.5}, exact V_E={ve_exact:.5} (rel={ve_rel:.4e})"
    );
}

#[test]
fn stage2_mixed_f64_f32_vs_strict_f64_equivalence_and_conservation() {
    let build_cfg = |precision: &str| {
        let mut cfg = minimal_basin_config(16, 12, 1000.0, 1000.0, 30.0, 80, 40.0, "semi_implicit_adi");
        cfg.physics.coriolis.enabled = true;
        cfg.physics.coriolis.f0 = 1.0e-4;
        cfg.physics.wind.enabled = true;
        cfg.physics.wind.u_wind = 6.0;
        cfg.physics.bottom_friction.scheme = "quadratic_loglaw".to_string();

        let mut s2 = Stage2Config::default();
        s2.enabled = true;
        s2.precision_mode = precision.to_string();
        s2.vertical_grid = VerticalGridConfig {
            kind: "sigma".to_string(),
            domain_depth_m: 40.0,
            layers: Vec::new(),
            nz: 12,
            remove_land_bottom_layers: true,
        };
        s2.vertical_mixing = VerticalMixingConfig {
            scheme: "pacanowski_philander".to_string(),
            nu_v0: 1.0e-4,
            nu_v_max: 2.0e-2,
            kv_bg: 1.0e-5,
            implicit_thomas_vertical: true,
        };
        s2.baroclinic_3d = Some(Baroclinic3DConfig {
            enabled: true,
            eos: "unesco_1983".to_string(),
            coare_heat_flux: false,
            surface_heat_flux_w_m2: 0.0,
            initial_temp_c: 16.0,
            initial_salt_psu: 35.0,
            temp_strat_delta_c: 4.0,
            salt_strat_delta_psu: -1.0,
            temp_x_grad_c_per_m: 1.5e-4, // Baroclinic front driving vertical shear
            salt_x_grad_psu_per_m: 0.0,
            horizontal_diffusivity_k: 0.0,
            advection_enabled: true,
            ..Baroclinic3DConfig::default()
        });
        cfg.stage2 = Some(s2);
        cfg
    };

    let mut eng_mix = ShelEngine::from_config(build_cfg("mixed_f64_f32"));
    let mut eng_f64 = ShelEngine::from_config(build_cfg("strict_f64"));

    let v0_mix = total_water_volume(eng_mix.h_slice(), eng_mix.mask_t_slice(), 1000.0, 1000.0);
    let v0_f64 = total_water_volume(eng_f64.h_slice(), eng_f64.mask_t_slice(), 1000.0, 1000.0);
    let t0_f64 = eng_f64.hydro3d_telemetry().unwrap();
    let t0_mix = eng_mix.hydro3d_telemetry().unwrap();

    // Mixed precision must use strictly less 3D heap than strict_f64
    assert!(
        t0_mix.heap_bytes_3d < (t0_f64.heap_bytes_3d * 65) / 100,
        "mixed_f64_f32 should save ~40-50% 3D RAM: mix={} B, f64={} B",
        t0_mix.heap_bytes_3d,
        t0_f64.heap_bytes_3d
    );

    assert!(eng_mix.step_n(60));
    assert!(eng_f64.step_n(60));

    // Exact closed-basin volume conservation <= 1e-13 in BOTH modes
    let v1_mix = total_water_volume(eng_mix.h_slice(), eng_mix.mask_t_slice(), 1000.0, 1000.0);
    let v1_f64 = total_water_volume(eng_f64.h_slice(), eng_f64.mask_t_slice(), 1000.0, 1000.0);
    assert_mass_conserved(v0_mix, v1_mix, 1.0e-13);
    assert_mass_conserved(v0_f64, v1_f64, 1.0e-13);

    // Compare full 3D fields between mixed_f64_f32 and strict_f64
    let (u_m, v_m, temp_m, salt_m, rp_m) = match eng_mix.hydro3d_state().unwrap() {
        Hydro3DState::MixedF32(c) => (
            c.u.iter().map(|&x| x as f64).collect::<Vec<_>>(),
            c.v.iter().map(|&x| x as f64).collect::<Vec<_>>(),
            c.temp.iter().map(|&x| c.temp_ref + x as f64).collect::<Vec<_>>(),
            c.salt.iter().map(|&x| c.salt_ref + x as f64).collect::<Vec<_>>(),
            c.rho_prime.iter().map(|&x| x as f64).collect::<Vec<_>>(),
        ),
        _ => panic!("Expected MixedF32"),
    };
    let (u_d, v_d, temp_d, salt_d, rp_d) = match eng_f64.hydro3d_state().unwrap() {
        Hydro3DState::StrictF64(c) => (
            c.u.clone(),
            c.v.clone(),
            c.temp.iter().map(|&x| c.temp_ref + x).collect::<Vec<_>>(),
            c.salt.iter().map(|&x| c.salt_ref + x).collect::<Vec<_>>(),
            c.rho_prime.clone(),
        ),
        _ => panic!("Expected StrictF64"),
    };

    assert_all_finite(&u_m, "u_mixed");
    assert_all_finite(&v_m, "v_mixed");
    assert_all_finite(&temp_m, "temp_mixed");
    assert_all_finite(&salt_m, "salt_mixed");
    assert_all_finite(&rp_m, "rho_prime_mixed");

    let l2_u = l2_rel(&u_m, &u_d);
    let l2_v = l2_rel(&v_m, &v_d);
    let l2_t = l2_rel(&temp_m, &temp_d);
    let l2_s = l2_rel(&salt_m, &salt_d);
    let l2_rp = l2_rel(&rp_m, &rp_d);

    assert!(
        l2_u <= 1.0e-5 && l2_v <= 1.0e-5 && l2_t <= 1.0e-5 && l2_s <= 1.0e-5 && l2_rp <= 1.0e-5,
        "mixed_f64_f32 vs strict_f64 L2_rel exceeded 1e-5: u={l2_u:.3e}, v={l2_v:.3e}, T={l2_t:.3e}, S={l2_s:.3e}, rho'={l2_rp:.3e}"
    );

    // Check baroclinic vertical shear was actually generated by the horizontal front + wind
    let prof = eng_f64.hydro3d_column_profile(6, 8).unwrap();
    let shear = (prof.u_ms[prof.nz - 1] - prof.u_ms[0]).abs();
    assert!(shear > 1.0e-3, "Expected nonzero baroclinic+wind vertical shear, got {shear:.3e}");

    // Global salt conservation in strict_f64 under 3D advection + wind-tilted free surface (<= 1e-8)
    let t1_f64 = eng_f64.hydro3d_telemetry().unwrap();
    let salt_rel_f64 = (t1_f64.total_salt_mass_kg - t0_f64.total_salt_mass_kg).abs()
        / t0_f64.total_salt_mass_kg;
    assert!(
        salt_rel_f64 <= 1.0e-8,
        "strict_f64 global salt conservation drift too large: {salt_rel_f64:.3e}"
    );
}

#[test]
fn stage2_csr_coastal_512x512x30_memory_budget_under_250mb() {
    // Realistic 512x512x30 coastal shelf domain: ~40% landmass + continental shelf slope (5m -> 120m)
    let nx = 512usize;
    let ny = 512usize;
    let mut custom_depth = vec![-99.0_f64; nx * ny];
    for j in 0..ny {
        let yf = (j as f64) / (ny as f64);
        // Meandering coastline around x ~ 0.35..0.45 * nx
        let coast_x = 0.38 + 0.06 * (2.0 * std::f64::consts::PI * yf * 2.0).sin();
        for i in 0..nx {
            let xf = (i as f64) / (nx as f64);
            if xf > coast_x {
                let shelf_frac = ((xf - coast_x) / (1.0 - coast_x)).clamp(0.0, 1.0);
                custom_depth[j * nx + i] = 5.0 + 115.0 * shelf_frac;
            }
        }
    }

    let mut cfg = minimal_basin_config(nx, ny, 250.0, 250.0, 30.0, 2, 100.0, "semi_implicit_adi");
    cfg.bathymetry.preset = "custom".to_string();
    cfg.bathymetry.custom_depth = Some(custom_depth);
    cfg.physics.wind.enabled = true;
    cfg.physics.wind.u_wind = 5.0;

    let mut s2 = Stage2Config::default();
    s2.enabled = true;
    s2.precision_mode = "mixed_f64_f32".to_string();
    s2.csr_active_water_packing = true;
    s2.vertical_grid = VerticalGridConfig {
        kind: "cartesian".to_string(),
        domain_depth_m: 120.0,
        layers: Vec::new(),
        nz: 30,
        remove_land_bottom_layers: true,
    };
    s2.vertical_mixing = VerticalMixingConfig {
        scheme: "pacanowski_philander".to_string(),
        nu_v0: 1.0e-4,
        nu_v_max: 2.0e-2,
        kv_bg: 1.0e-5,
        implicit_thomas_vertical: true,
    };
    s2.baroclinic_3d = Some(Baroclinic3DConfig {
        enabled: true,
        eos: "unesco_1983".to_string(),
        ..Baroclinic3DConfig::default()
    });
    cfg.stage2 = Some(s2);

    let mut eng = ShelEngine::from_config(cfg);
    let tel = eng.hydro3d_telemetry().unwrap();
    let total_bytes = eng.memory_bytes_estimate();
    let total_mb = (total_bytes as f64) / (1024.0 * 1024.0);

    assert_eq!(tel.nz_max, 30);
    assert_eq!(tel.dense_t_cells, 512 * 512 * 30);
    assert!(
        tel.csr_fill_ratio < 0.50,
        "CSR should skip coastal land & below-seabed rock layers: fill={:.3}",
        tel.csr_fill_ratio
    );
    assert!(
        total_mb < 250.0,
        "512x512x30 coastal 3D exceeded 250 MB budget: {total_mb:.2} MB (3D heap = {:.2} MB, active_t = {})",
        (tel.heap_bytes_3d as f64) / (1024.0 * 1024.0),
        tel.total_active_t_cells
    );

    // Step once to prove full 512x512x30 execution is clean and finite
    assert!(eng.step_n(1));
    let tel1 = eng.hydro3d_telemetry().unwrap();
    assert!(tel1.mean_surface_speed_ms.is_finite() && tel1.mean_surface_speed_ms > 0.0);
}

#[test]
fn stage2_turbulence_closures_pp_keps_my25_and_eos_teos10() {
    // 1. EOS sanity: UNESCO-1983 & TEOS-10 at 15 C, 35 psu -> ~1025.97 kg/m^3
    let rp_unesco = eos_density_anomaly_kg_m3(15.0, 35.0, 1000.0, "unesco_1983");
    let rp_teos = eos_density_anomaly_kg_m3(15.0, 35.0, 1000.0, "teos10");
    assert!(
        (rp_unesco - 25.97).abs() < 0.05,
        "UNESCO-1983 sigma-t at (15C, 35psu) mismatch: {rp_unesco:.4}"
    );
    assert!(
        (rp_teos - 26.10).abs() < 0.15,
        "TEOS-10 sigma-t at (15C, 35psu) mismatch: {rp_teos:.4}"
    );
    // Warmer & fresher water must be lighter
    assert!(eos_density_anomaly_kg_m3(22.0, 35.0, 1000.0, "unesco_1983") < rp_unesco);
    assert!(eos_density_anomaly_kg_m3(15.0, 30.0, 1000.0, "unesco_1983") < rp_unesco);

    // 2. Compare unstratified vs strongly stratified mixing across all 3 turbulence closures
    for scheme in ["pacanowski_philander", "gotm_keps", "gotm_my25"] {
        let run_closure = |strat_dt: f64| -> f64 {
            let mut cfg = minimal_basin_config(6, 6, 1000.0, 1000.0, 30.0, 40, 30.0, "semi_implicit_adi");
            cfg.physics.wind.enabled = true;
            cfg.physics.wind.u_wind = 10.0;
            let mut s2 = Stage2Config::default();
            s2.enabled = true;
            s2.vertical_grid.nz = 10;
            s2.vertical_mixing = VerticalMixingConfig {
                scheme: scheme.to_string(),
                nu_v0: 1.0e-4,
                nu_v_max: 2.0e-2,
                kv_bg: 1.0e-5,
                implicit_thomas_vertical: true,
            };
            s2.baroclinic_3d = Some(Baroclinic3DConfig {
                enabled: true,
                eos: "teos10".to_string(),
                initial_temp_c: 15.0,
                initial_salt_psu: 35.0,
                temp_strat_delta_c: strat_dt,
                ..Baroclinic3DConfig::default()
            });
            cfg.stage2 = Some(s2);
            let mut eng = ShelEngine::from_config(cfg);
            assert!(eng.step_n(30));
            let prof = eng.hydro3d_column_profile(3, 3).unwrap();
            for &nu in &prof.nu_v_m2s {
                assert!(nu.is_finite() && nu >= 1.0e-4 - 1e-7 && nu <= 2.0e-2 + 1e-7);
            }
            prof.nu_v_m2s[prof.nz / 2]
        };

        let nu_unstrat = run_closure(0.0);
        let nu_strat = run_closure(12.0);
        assert!(
            nu_strat < nu_unstrat,
            "Stable stratification should damp vertical eddy viscosity for {scheme}: unstrat={nu_unstrat:.4e}, strat={nu_strat:.4e}"
        );
    }
}

#[test]
fn stage2_mode_split_transport_consistency_and_continuity_w() {
    let mut cfg = minimal_basin_config(12, 8, 500.0, 500.0, 20.0, 50, 25.0, "semi_implicit_adi");
    cfg.physics.wind.enabled = true;
    cfg.physics.wind.u_wind = 12.0;
    cfg.physics.bottom_friction.scheme = "quadratic_loglaw".to_string();

    let mut s2 = Stage2Config::default();
    s2.enabled = true;
    s2.precision_mode = "strict_f64".to_string();
    s2.barotropic_coupling = true;
    s2.vertical_grid.nz = 10;
    s2.vertical_mixing.scheme = "constant".to_string();
    s2.vertical_mixing.nu_v0 = 5.0e-3;
    cfg.stage2 = Some(s2);

    let mut eng = ShelEngine::from_config(cfg);
    assert!(eng.step_n(40));

    // Check exact depth-averaged 3D velocity matches 2D barotropic U across interior U-faces
    let nx = eng.nx();
    let ny = eng.ny();
    let u2d = eng.u_slice().to_vec();
    let eta = eng.eta_slice().to_vec();
    let h = eng.h_slice().to_vec();
    let core = match eng.hydro3d_state().unwrap() {
        Hydro3DState::StrictF64(c) => c,
        _ => panic!("Expected StrictF64"),
    };
    let mut dz = vec![0.0; 10];
    let mut zm = vec![0.0; 10];
    let mut max_diff = 0.0_f64;
    for j in 0..ny {
        for i in 1..nx {
            let iu = j * (nx + 1) + i;
            let nz = core.csr.u_col_nz[iu] as usize;
            if nz == 0 {
                continue;
            }
            let off = core.csr.u_col_offset[iu] as usize;
            let kb = core.csr.u_col_k_bot[iu] as usize;
            let it_l = j * nx + (i - 1);
            let it_r = j * nx + i;
            let h_u = 0.5 * (h[it_l] + h[it_r]);
            let eta_u = 0.5 * (eta[it_l] + eta[it_r]);
            core.csr.column_dz_and_z(h_u, eta_u, nz, kb, &mut dz, &mut zm);
            let u_bar_3d: f64 = (0..nz).map(|k| core.u[off + k] * dz[k]).sum::<f64>() / h_u;
            let diff = (u_bar_3d - u2d[iu]).abs();
            if diff > max_diff {
                max_diff = diff;
            }
        }
    }
    assert!(
        max_diff <= 1.0e-13,
        "Mode-split 3D depth-average deviated from 2D barotropic U: max_diff={max_diff:.3e}"
    );

    // Wind setup in a closed basin creates surface downwind drift + bottom return flow -> nonzero upwelling/downwelling w
    let tel = eng.hydro3d_telemetry().unwrap();
    assert!(
        tel.max_abs_w_ms > 1.0e-6,
        "Expected nonzero wind-driven vertical circulation w near end walls, got {:.3e}",
        tel.max_abs_w_ms
    );
}

#[test]
fn stage2_end_to_end_pack_fields_90_97_profile_and_zero_cost_disabled() {
    // 1. Disabled guard
    let cfg_off = minimal_basin_config(8, 6, 500.0, 500.0, 20.0, 5, 20.0, "semi_implicit_adi");
    let mut eng_off = ShelEngine::from_config(cfg_off.clone());
    assert!(eng_off.hydro3d_state().is_none());
    assert_eq!(eng_off.hydro3d_telemetry_json(), "null");
    assert_eq!(eng_off.hydro3d_column_profile_json(2, 2), "null");
    let mem_off = eng_off.memory_bytes_estimate();

    // 2. Enabled Stage 2 + packed fields 90..=97 + JSON telemetry + column profile
    let mut cfg_on = cfg_off;
    cfg_on.physics.wind.enabled = true;
    cfg_on.physics.wind.u_wind = 8.0;
    let mut s2 = Stage2Config::default();
    s2.enabled = true;
    s2.vertical_grid.nz = 8;
    s2.baroclinic_3d = Some(Baroclinic3DConfig {
        enabled: true,
        initial_temp_c: 18.0,
        initial_salt_psu: 34.5,
        temp_strat_delta_c: 3.0,
        coare_heat_flux: true,
        surface_heat_flux_w_m2: 200.0,
        ..Baroclinic3DConfig::default()
    });
    cfg_on.stage2 = Some(s2);

    let mut eng_on = ShelEngine::from_config(cfg_on);
    assert!(eng_on.memory_bytes_estimate() > mem_off);
    assert!(eng_on.step_n(10));

    let tel_json = eng_on.hydro3d_telemetry_json();
    let tel_v: serde_json::Value = serde_json::from_str(&tel_json).expect("Valid hydro3d telemetry JSON");
    assert_eq!(tel_v["precisionMode"].as_str(), Some("mixed_f64_f32"));
    assert_eq!(tel_v["nzMax"].as_u64(), Some(8));
    assert!(tel_v["meanSurfaceTempC"].as_f64().unwrap() > 18.0);

    let prof_json = eng_on.hydro3d_column_profile_json(3, 4);
    let prof_v: serde_json::Value = serde_json::from_str(&prof_json).expect("Valid column profile JSON");
    assert_eq!(prof_v["nz"].as_u64(), Some(8));

    let len = eng_on.field_f32_len();
    assert_eq!(len, 8 * 6);
    for fid in 90..=97 {
        let ptr = eng_on.pack_field_f32(fid);
        let slice = unsafe { std::slice::from_raw_parts(ptr, len) };
        for &val in slice {
            assert!(val.is_finite(), "Non-finite value in packed 3D field {fid}");
        }
    }
}

#[test]
fn benchmark_ows_papa_1d_vertical_mixing_mld_deepening_and_heat_budget() {
    // GOTM OWS Papa (50N, 145W): f0 = 2*Omega*sin(50 deg) = 1.117e-4 s^-1, H = 250 m, nz = 50 (dz = 5 m)
    let f0 = 1.117e-4_f64;
    let h_depth = 250.0_f64;
    let dt = 300.0_f64;
    let n_steps = 288u32; // 24 hours of autumn storm cooling & wind mixing
    let q_surf = -200.0_f64; // W/m^2 cooling
    let i_solar = 60.0_f64; // W/m^2 Jerlov Type I penetrating shortwave (net = -140 W/m^2)

    let mut cfg = minimal_basin_config(4, 4, 2000.0, 2000.0, dt, n_steps as u64, h_depth, "semi_implicit_adi");
    cfg.physics.coriolis.enabled = true;
    cfg.physics.coriolis.f0 = f0;
    cfg.physics.wind.enabled = true;
    cfg.physics.wind.u_wind = 14.0;
    cfg.physics.wind.v_wind = 0.0;
    cfg.physics.bottom_friction.scheme = "linear".to_string();
    cfg.physics.bottom_friction.linear_drag_r = 0.002;

    let mut s2 = Stage2Config::default();
    s2.enabled = true;
    s2.precision_mode = "strict_f64".to_string();
    s2.barotropic_coupling = false; // Pure 1D OWS Papa open-ocean water column
    s2.vertical_grid = VerticalGridConfig {
        kind: "sigma".to_string(),
        domain_depth_m: h_depth,
        layers: Vec::new(),
        nz: 50,
        remove_land_bottom_layers: true,
    };
    s2.vertical_mixing = VerticalMixingConfig {
        scheme: "gotm_keps".to_string(),
        nu_v0: 1.0e-4,
        nu_v_max: 5.0e-2,
        kv_bg: 1.0e-5,
        implicit_thomas_vertical: true,
    };
    s2.baroclinic_3d = Some(Baroclinic3DConfig {
        enabled: true,
        eos: "unesco_1983".to_string(),
        initial_3d_preset: "ows_papa".to_string(),
        coare_heat_flux: true,
        surface_heat_flux_w_m2: q_surf,
        solar_irradiance_w_m2: i_solar,
        initial_temp_c: 12.0,
        initial_salt_psu: 32.6,
        temp_strat_delta_c: 8.0,  // 12 C surface -> 4 C deep
        salt_strat_delta_psu: -1.2, // 32.6 psu surface -> 33.8 psu deep halocline
        pycnocline_depth_m: 35.0,
        pycnocline_width_m: 12.0,
        advection_enabled: false, // Pure 1D vertical column (zero horizontal advection)
        ..Baroclinic3DConfig::default()
    });
    cfg.stage2 = Some(s2);

    let mut eng = ShelEngine::from_config(cfg);
    let t0 = eng.hydro3d_telemetry().unwrap();
    let prof0 = eng.hydro3d_column_profile(2, 2).unwrap();

    assert!(eng.step_n(n_steps));
    let t1 = eng.hydro3d_telemetry().unwrap();
    let prof1 = eng.hydro3d_column_profile(2, 2).unwrap();

    // 1. Exact global salt conservation in 1D vertical mixing (<= 1e-12)
    let salt_rel = (t1.total_salt_mass_kg - t0.total_salt_mass_kg).abs() / t0.total_salt_mass_kg;
    assert!(
        salt_rel <= 1.0e-12,
        "OWS Papa 1D salt conservation drift too high: {salt_rel:.3e}"
    );

    // 2. Exact net surface heat budget: dE_heat == (Q_surf + I_solar) * Area * elapsed_time
    let area = (4.0 * 2000.0) * (4.0 * 2000.0);
    let expected_dheat = (q_surf + i_solar) * area * ((n_steps as f64) * dt);
    let actual_dheat = t1.total_heat_content_j - t0.total_heat_content_j;
    let heat_rel = (actual_dheat - expected_dheat).abs() / expected_dheat.abs();
    assert!(
        heat_rel < 1.0e-3,
        "OWS Papa heat budget mismatch: actual={actual_dheat:.4e}, expected={expected_dheat:.4e} (rel={heat_rel:.3e})"
    );

    // 3. Storm cooling + wind shear deepens MLD and cools surface
    assert!(
        t1.mean_surface_temp_c < t0.mean_surface_temp_c - 0.05,
        "Expected OWS Papa surface cooling: t0={:.3}, t1={:.3}",
        t0.mean_surface_temp_c,
        t1.mean_surface_temp_c
    );
    assert!(
        t1.mixed_layer_depth_m > t0.mixed_layer_depth_m,
        "Expected OWS Papa MLD deepening under autumn storm: mld0={:.2} m, mld1={:.2} m",
        t0.mixed_layer_depth_m,
        t1.mixed_layer_depth_m
    );
    // Upper mixed layer has energized GOTM k-eps turbulence compared to quiescent deep interior
    let nu_upper = prof1.nu_v_m2s[prof1.nz - 2];
    let nu_deep = prof1.nu_v_m2s[4];
    assert!(
        nu_upper > nu_deep * 2.0,
        "Expected GOTM k-eps mixing elevated in upper layer vs stratified deep: upper={nu_upper:.3e}, deep={nu_deep:.3e}"
    );
    assert_eq!(prof0.nz, 50);
}

#[test]
fn benchmark_verzicco_1997_baroclinic_vortex_collapse_and_mode_conversion() {
    // Verzicco, Lalli & Campana (1997) / Griffiths & Linden (1981) buoyant cylinder release:
    // Radial collapse spins up an anticyclonic upper lens (zeta_surf < 0) + cyclonic lower vortex (zeta_bot > 0),
    // and bottom Ekman damping drives baroclinic-to-barotropic mode conversion.
    let mut cfg = minimal_basin_config(28, 28, 1500.0, 1500.0, 45.0, 160, 80.0, "semi_implicit_adi");
    cfg.physics.coriolis.enabled = true;
    cfg.physics.coriolis.f0 = 1.0e-4;
    cfg.physics.bottom_friction.scheme = "linear".to_string();
    cfg.physics.bottom_friction.linear_drag_r = 0.005;

    let mut s2 = Stage2Config::default();
    s2.enabled = true;
    s2.precision_mode = "mixed_f64_f32".to_string();
    s2.barotropic_coupling = false; // Rigid-lid Boussinesq rotating-tank mode
    s2.horizontal_viscosity_nu = 15.0;
    s2.momentum_advection_3d = true;
    s2.vertical_grid = VerticalGridConfig {
        kind: "sigma".to_string(),
        domain_depth_m: 80.0,
        layers: Vec::new(),
        nz: 12,
        remove_land_bottom_layers: true,
    };
    s2.vertical_mixing = VerticalMixingConfig {
        scheme: "pacanowski_philander".to_string(),
        nu_v0: 2.0e-4,
        nu_v_max: 5.0e-3,
        kv_bg: 1.0e-5,
        implicit_thomas_vertical: true,
    };
    s2.baroclinic_3d = Some(Baroclinic3DConfig {
        enabled: true,
        eos: "unesco_1983".to_string(),
        initial_3d_preset: "verzicco_cylinder".to_string(),
        initial_temp_c: 12.0,
        initial_salt_psu: 35.0,
        vortex_radius_m: 4500.0, // R0 ~ Rd = sqrt(g' h0)/f0 ~ 5.3 km (Griffiths & Linden Bu ~ 1)
        vortex_thickness_m: 40.0, // h0 / H = 0.5
        vortex_delta_t_c: 3.5,    // Buoyant warm lens
        perturb_mode: 2,
        perturb_amp: 0.08,
        horizontal_diffusivity_k: 5.0,
        advection_enabled: true,
        ..Baroclinic3DConfig::default()
    });
    cfg.stage2 = Some(s2);

    let mut eng = ShelEngine::from_config(cfg);
    let t0 = eng.hydro3d_telemetry().unwrap();
    assert_eq!(t0.baroclinic_ke_j, 0.0);
    assert_eq!(t0.barotropic_ke_j, 0.0);

    // Step 240 steps (~3 h -> collapse wave reaches center & spins up anticyclonic/cyclonic cores)
    assert!(eng.step_n(240));
    let t1 = eng.hydro3d_telemetry().unwrap();

    // 1. Upper-layer core spins up ANTICYCLONICALLY (zeta_surf < 0 in NH)
    assert!(
        t1.surface_vorticity_center_s1 < -5.0e-6,
        "Expected Verzicco (1997) anticyclonic upper core (zeta_surf < 0), got {:.3e}",
        t1.surface_vorticity_center_s1
    );
    // 2. Lower-layer core spins up CYCLONICALLY (zeta_bot > 0 in NH)
    assert!(
        t1.bottom_vorticity_center_s1 > 2.0e-6,
        "Expected Verzicco (1997) cyclonic lower vortex (zeta_bot > 0), got {:.3e}",
        t1.bottom_vorticity_center_s1
    );
    // 3. Bottom Ekman drag selectively damps lower cyclone -> baroclinic-to-barotropic mode conversion!
    assert!(
        t1.baroclinic_ke_j > 0.0 && t1.barotropic_ke_j > 0.0,
        "Expected both baroclinic KE ({:.3e}) and Ekman-converted barotropic KE ({:.3e}) > 0",
        t1.baroclinic_ke_j,
        t1.barotropic_ke_j
    );
    assert!(
        t1.max_abs_w_ms > 1.0e-5 && t1.max_speed_3d_ms.is_finite(),
        "Expected 3D slumping vertical velocity w > 0, got {:.3e}",
        t1.max_abs_w_ms
    );
}

#[test]
fn benchmark_mahdinia_2017_3d_gaussian_pancake_vortex_balance_and_stability() {
    // Mahdinia, Hassanzadeh, Marcus & Jiang (2017):
    // 3D Gaussian anticyclonic pancake vortex in continuously stratified (N0) rotating (f0) fluid.
    let mut cfg = minimal_basin_config(28, 28, 2000.0, 2000.0, 45.0, 120, 200.0, "semi_implicit_adi");
    cfg.physics.coriolis.enabled = true;
    cfg.physics.coriolis.f0 = 1.0e-4;
    cfg.physics.bottom_friction.scheme = "none".to_string();

    let mut s2 = Stage2Config::default();
    s2.enabled = true;
    s2.precision_mode = "strict_f64".to_string();
    s2.barotropic_coupling = false; // Unbounded-style 3D Boussinesq stratified vortex
    s2.horizontal_viscosity_nu = 5.0;
    s2.momentum_advection_3d = true;
    s2.vertical_grid = VerticalGridConfig {
        kind: "sigma".to_string(),
        domain_depth_m: 200.0,
        layers: Vec::new(),
        nz: 16,
        remove_land_bottom_layers: true,
    };
    s2.vertical_mixing = VerticalMixingConfig {
        scheme: "constant".to_string(),
        nu_v0: 1.0e-4,
        nu_v_max: 1.0e-4,
        kv_bg: 1.0e-5,
        implicit_thomas_vertical: true,
    };
    s2.baroclinic_3d = Some(Baroclinic3DConfig {
        enabled: true,
        eos: "unesco_1983".to_string(),
        initial_3d_preset: "mahdinia_gaussian".to_string(),
        initial_temp_c: 12.0,
        initial_salt_psu: 35.0,
        temp_strat_delta_c: 6.0,     // Continuous background stratification N0
        vortex_radius_m: 10000.0,    // L = 10 km
        vortex_thickness_m: 70.0,    // 2*Hv = 70 m -> Hv = 35 m centered at z_c = -100 m
        vortex_z_center_m: -100.0,
        vortex_peak_speed_ms: 0.15,  // Moderate Rossby number Ro ~ 0.2
        perturb_mode: 2,
        perturb_amp: 0.04,
        horizontal_diffusivity_k: 2.0,
        advection_enabled: true,
        ..Baroclinic3DConfig::default()
    });
    cfg.stage2 = Some(s2);

    let mut eng = ShelEngine::from_config(cfg);
    let t0 = eng.hydro3d_telemetry().unwrap();
    let prof_center0 = eng.hydro3d_column_profile(14, 14).unwrap();
    let prof_edge0 = eng.hydro3d_column_profile(2, 2).unwrap();

    // 1. Verify exact biconvex pancake isopycnal structure at center vs ambient edge:
    // Above z_c (k = 11): denser (rho' > rho'_ambient); below z_c (k = 4): lighter (rho' < rho'_ambient)!
    let drho_above = prof_center0.rho_prime_kg_m3[11] - prof_edge0.rho_prime_kg_m3[11];
    let drho_below = prof_center0.rho_prime_kg_m3[4] - prof_edge0.rho_prime_kg_m3[4];
    assert!(
        drho_above > 0.01 && drho_below < -0.01,
        "Expected biconvex anticyclonic pancake density anomaly: above={drho_above:.4}, below={drho_below:.4}"
    );
    assert!(
        (t0.max_speed_3d_ms - 0.15).abs() < 0.025,
        "Expected peak 3D swirl near 0.15 m/s, got {:.4}",
        t0.max_speed_3d_ms
    );

    // 2. Integrate 80 steps (~1 hour): 3D thermal-wind balance must stay coherent & hydrostatic (|w| << |u|)
    assert!(eng.step_n(80));
    let t1 = eng.hydro3d_telemetry().unwrap();
    assert!(
        t1.max_speed_3d_ms > 0.10 && t1.max_speed_3d_ms < 0.25,
        "Mahdinia (2017) balanced 3D Gaussian vortex should stay coherent: v0={:.4}, v1={:.4}",
        t0.max_speed_3d_ms,
        t1.max_speed_3d_ms
    );
    assert!(
        t1.max_abs_w_ms < 0.05 * t1.max_speed_3d_ms,
        "Expected hydrostatic low-aspect-ratio vertical velocity |w| << |u|: max_w={:.3e}, max_u={:.3e}",
        t1.max_abs_w_ms,
        t1.max_speed_3d_ms
    );
    assert!(
        t1.baroclinic_ke_j > 0.5 * t0.baroclinic_ke_j,
        "3D baroclinic vortex KE should remain sustained: ke0={:.3e}, ke1={:.3e}",
        t0.baroclinic_ke_j,
        t1.baroclinic_ke_j
    );
}

#[test]
fn rpe_ape_bessel_functions_and_analytical_cylinder_asymptotics() {
    // 1. Verify modified Bessel functions I_0(x) and I_1(x) across power-series & asymptotic crossover
    let check_rel = |got: f64, exact: f64, label: &str| {
        let rel = (got - exact).abs() / exact.abs().max(1.0);
        assert!(
            rel <= 1.0e-12,
            "{label}: got={got:.16e}, exact={exact:.16e}, rel={rel:.3e}"
        );
    };
    check_rel(bessel_i0(0.0), 1.0, "I0(0)");
    check_rel(bessel_i1(0.0), 0.0, "I1(0)");
    check_rel(bessel_i0(1.0), 1.266_065_877_752_008_4, "I0(1)");
    check_rel(bessel_i1(1.0), 0.565_159_103_992_485_1, "I1(1)");
    check_rel(bessel_i0(5.0), 27.239_871_823_604_442, "I0(5)");
    check_rel(bessel_i1(5.0), 24.335_642_142_450_527, "I1(5)");
    // Asymptotic branch x = 20 (known high-precision values)
    check_rel(bessel_i0(20.0), 43_558_282.559_553_53, "I0(20)");
    check_rel(bessel_i1(20.0), 42_454_973.385_127_75, "I1(20)");
    // Continuity across x = 15 crossover
    let i0_left = bessel_i0(15.0);
    let i0_right = bessel_i0(15.000_001);
    assert!(((i0_right - i0_left) / i0_left).abs() < 2.0e-6);

    // 2. Verify exact initial finite-basin PE_0, RPE_0, APE_0 identity
    let r0 = 4500.0_f64;
    let h0 = 40.0_f64;
    let area = 32_000.0 * 32_000.0;
    let h_tot = 80.0_f64;
    let rho2 = 1025.0_f64;
    let drho = 0.8_f64;
    let g = 9.81_f64;
    let f0 = 1.0e-4_f64;
    let an = analytical_cylinder_adjustment(r0, h0, area, h_tot, rho2, drho, g, f0);
    let expected_ape0 = 0.5
        * std::f64::consts::PI
        * r0
        * r0
        * h0
        * h0
        * g
        * drho
        * (1.0 - std::f64::consts::PI * r0 * r0 / area);
    check_rel(an.ape0_exact_j, expected_ape0, "APE0_exact");
    // PE_0 and RPE_0 are ~3.3e16 J while APE_0 is ~3.7e11 J (~5 digits lost in subtraction -> <= 1e-10 rel)
    let rel_diff_abs = ((an.pe0_abs_j - an.rpe0_abs_j) - an.ape0_exact_j).abs() / an.ape0_exact_j;
    assert!(
        rel_diff_abs <= 1.0e-10,
        "PE0_abs - RPE0_abs should equal APE0_exact within f64 cancellation bound: rel={rel_diff_abs:.3e}"
    );

    // 3. Verify exact PV-conserving 1.5-layer Bessel adjusted state across Burger-number regimes
    //    (Gill 1982; McWilliams 1988; Verzicco, Lalli & Campana 1997)
    // Case A: Bu = 1.0 (R0 == Rd => xi_0 = 1)
    let g_prime = g * drho / rho2;
    let rd = (g_prime * h0).sqrt() / f0;
    let bu1 = analytical_cylinder_adjustment(rd, h0, 1.0e12, h_tot, rho2, drho, g, f0);
    assert!((bu1.burger_number - 1.0).abs() < 1.0e-12);
    // Verify exact Bessel volume root G(xi_f) = xi_f^2 - 2*xi_f*I1(xi_f)/I0(xi_f) == xi_0^2 == 1.0
    let xi_f = bu1.rf_m / rd;
    let vol_residual = xi_f * xi_f - 2.0 * xi_f * (bessel_i1(xi_f) / bessel_i0(xi_f)) - 1.0;
    assert!(
        vol_residual.abs() <= 1.0e-12,
        "Exact Bessel volume conservation residual too large: {vol_residual:.3e}"
    );
    // Exact root at Bu=1 is xi_f = Rf/R0 = 1.8865..., h(0)/H0 = 0.5268...
    assert!(
        (bu1.rf_over_r0 - 1.8865).abs() < 0.005,
        "At Bu=1 expected exact Bessel root Rf/R0 = 1.8865, got {:.6}",
        bu1.rf_over_r0
    );
    let h_center_frac = bu1.h_center_m / h0;
    assert!(
        (h_center_frac - 0.5268).abs() < 0.005,
        "At Bu=1 expected exact h(0)/H0 = 0.5268, got {:.6}",
        h_center_frac
    );
    // Cross-check closed-form APE_inf against independent 512-point Simpson quadrature of (h/H0)^2 * x dx
    let i0_f = bessel_i0(xi_f);
    let n_q = 512usize;
    let dx_q = xi_f / (n_q as f64);
    let mut sum_ape_q = 0.0_f64;
    for k in 0..=n_q {
        let x = (k as f64) * dx_q;
        let w = if k == 0 || k == n_q {
            1.0
        } else if k % 2 == 1 {
            4.0
        } else {
            2.0
        };
        let hf = 1.0 - bessel_i0(x) / i0_f;
        sum_ape_q += w * hf * hf * x;
    }
    let ape_frac_quad = 2.0 * sum_ape_q * (dx_q / 3.0);
    assert!(
        (bu1.ape_retention_frac - ape_frac_quad).abs() <= 1.0e-10,
        "Closed-form APE_inf/APE_0 ({:.12}) must match Simpson quadrature ({:.12})",
        bu1.ape_retention_frac,
        ape_frac_quad
    );
    assert!(
        bu1.ape_retention_frac > 0.34 && bu1.ape_retention_frac < 0.38
            && bu1.ke_conversion_frac > 0.10 && bu1.ke_conversion_frac < 0.22
            && bu1.wave_loss_frac > 0.42 && bu1.wave_loss_frac < 0.56,
        "At Bu=1 expected exact Bessel energy partition (APE~36.3%, KE~15%, waves~49%), got APE={:.4}, KE={:.4}, wave={:.4}",
        bu1.ape_retention_frac,
        bu1.ke_conversion_frac,
        bu1.wave_loss_frac
    );
    let sum_frac = bu1.ape_retention_frac + bu1.ke_conversion_frac + bu1.wave_loss_frac;
    assert!(
        (sum_frac - 1.0).abs() < 1.0e-12,
        "Energy fractions must sum to 1.0, got {sum_frac:.15}"
    );

    // Case B: Bu = 0.01 (wide cylinder, R0 = 10 * Rd): Rf ~ R0 + Rd, h(0) ~ H0, low KE conversion
    let bu_small = analytical_cylinder_adjustment(10.0 * rd, h0, 1.0e14, h_tot, rho2, drho, g, f0);
    let rf_asym_wide = 10.0 * rd + rd;
    assert!(
        (bu_small.rf_m - rf_asym_wide).abs() / rf_asym_wide < 0.05,
        "Wide limit (Bu=0.01) expected Rf ~ R0+Rd ({rf_asym_wide:.1}), got {:.1}",
        bu_small.rf_m
    );
    assert!(bu_small.h_center_m / h0 > 0.99);
    assert!(bu_small.ke_conversion_frac < 0.05);

    // Case C: Bu = 25.0 (narrow cylinder, R0 = 0.2 * Rd): exact small-xi Taylor G(xi) ~ xi^4/8 => Rf ~ 8^(1/4) * sqrt(R0 * Rd)
    let bu_large = analytical_cylinder_adjustment(0.2 * rd, h0, 1.0e14, h_tot, rho2, drho, g, f0);
    let rf_asym_narrow = 8.0_f64.powf(0.25) * (0.2 * rd * rd).sqrt();
    assert!(
        (bu_large.rf_m - rf_asym_narrow).abs() / rf_asym_narrow < 0.05,
        "Narrow limit (Bu=25) expected Rf ~ 8^(1/4)*sqrt(R0*Rd) ({rf_asym_narrow:.1}), got {:.1}",
        bu_large.rf_m
    );
    assert!(
        bu_large.wave_loss_frac > 0.70,
        "Narrow limit (Bu=25) expected >70% wave loss, got {:.3}",
        bu_large.wave_loss_frac
    );
}

#[test]
fn rpe_ape_discrete_3d_sorting_matches_analytical_and_tracks_verzicco_collapse() {
    // 1. Direct discrete sorting verification on flat-bottom 40x40x10 grid:
    //    (a) Horizontally uniform stably stratified basin -> APE == 0 identically
    //    (b) Sharp step-function buoyant cylinder -> discrete APE matches exact analytical APE_0 (< 3%)
    let nx = 40usize;
    let ny = 40usize;
    let dx = 800.0_f64;
    let dy = 800.0_f64;
    let h_tot = 80.0_f64;
    let nz = 10usize;
    let g = 9.81_f64;
    let rho_ref = 1025.0_f64;
    let cfg_flat = minimal_basin_config(nx, ny, dx, dy, 10.0, 1, h_tot, "semi_implicit_adi");
    let grid = Grid::new(&cfg_flat.grid, &cfg_flat.physics.coriolis);
    let depth = vec![h_tot; nx * ny];
    let vcfg = VerticalGridConfig {
        kind: "sigma".to_string(),
        domain_depth_m: h_tot,
        layers: Vec::new(),
        nz,
        remove_land_bottom_layers: true,
    };
    let csr = CsrGrid3D::build(&vcfg, true, &grid, &depth);
    let eta = vec![0.0_f64; nx * ny];
    let h = vec![h_tot; nx * ny];

    // (a) Stably stratified horizontally uniform -> APE == 0
    let mut rp_strat = vec![0.0_f64; csr.total_t_cells];
    for it in 0..(nx * ny) {
        let off = csr.col_offset[it] as usize;
        for k in 0..nz {
            // k = 0 seabed (densest), k = nz-1 surface (lightest)
            rp_strat[off + k] = 1.5 * (1.0 - (k as f64) / ((nz - 1) as f64));
        }
    }
    let flat_res = compute_3d_pe_rpe_ape(&csr, &rp_strat, rho_ref, &eta, &h, &grid, g);
    assert!(
        flat_res.ape_j.abs() <= 1.0e-6,
        "Stably stratified horizontally uniform basin must have APE == 0, got {:.3e}",
        flat_res.ape_j
    );

    // (b) Sharp step-function buoyant cylinder: R0 = 5600 m, H0 = 40 m (top 5 of 10 layers), drho = 0.8 kg/m3
    let r0 = 5600.0_f64;
    let h0 = 40.0_f64;
    let drho = 0.8_f64;
    let cx = 0.5 * ((nx as f64) - 1.0) * dx;
    let cy = 0.5 * ((ny as f64) - 1.0) * dy;
    let mut rp_cyl = vec![0.0_f64; csr.total_t_cells];
    let mut wet_cyl_area = 0.0_f64;
    for j in 0..ny {
        for i in 0..nx {
            let it = grid.idx_t(j, i);
            let off = csr.col_offset[it] as usize;
            let r = ((i as f64 * dx - cx).hypot(j as f64 * dy - cy)).abs();
            if r <= r0 {
                wet_cyl_area += dx * dy;
                for k in (nz / 2)..nz {
                    rp_cyl[off + k] = -drho;
                }
            }
        }
    }
    let disc = compute_3d_pe_rpe_ape(&csr, &rp_cyl, rho_ref, &eta, &h, &grid, g);
    // Exact effective radius matching rasterized disk area gives exact match to machine precision!
    let r0_eff = (wet_cyl_area / std::f64::consts::PI).sqrt();
    let basin_area = (nx as f64) * dx * (ny as f64) * dy;
    let an_exact = analytical_cylinder_adjustment(r0_eff, h0, basin_area, h_tot, rho_ref, drho, g, 1.0e-4);
    let rel_exact = (disc.ape_j - an_exact.ape0_exact_j).abs() / an_exact.ape0_exact_j;
    assert!(
        rel_exact <= 1.0e-12,
        "Discrete 3D sorted APE must match exact finite-basin cylinder formula to 1e-12 for rasterized disk: disc={:.6e}, an={:.6e}, rel={:.3e}",
        disc.ape_j,
        an_exact.ape0_exact_j,
        rel_exact
    );
    let an_cont = analytical_cylinder_adjustment(r0, h0, basin_area, h_tot, rho_ref, drho, g, 1.0e-4);
    let rel_cont = (disc.ape_j - an_cont.ape0_exact_j).abs() / an_cont.ape0_exact_j;
    assert!(
        rel_cont < 0.03,
        "Discrete 3D cylinder APE should agree with continuous circle within 3%, got {:.2}%",
        rel_cont * 100.0
    );

    // 2. Full 3D Verzicco (1997) collapse telemetry: APE decays into KE + waves, RPE rises monotonically via mixing!
    let mut cfg = minimal_basin_config(32, 32, 1000.0, 1000.0, 45.0, 240, 80.0, "semi_implicit_adi");
    cfg.physics.coriolis.enabled = true;
    cfg.physics.coriolis.f0 = 1.0e-4;
    cfg.physics.bottom_friction.scheme = "linear".to_string();
    cfg.physics.bottom_friction.linear_drag_r = 2.0e-4;

    let mut s2 = Stage2Config::default();
    s2.enabled = true;
    s2.precision_mode = "strict_f64".to_string();
    s2.barotropic_coupling = false;
    s2.horizontal_viscosity_nu = 10.0;
    s2.momentum_advection_3d = true;
    s2.vertical_grid = VerticalGridConfig {
        kind: "sigma".to_string(),
        domain_depth_m: 80.0,
        layers: Vec::new(),
        nz: 10,
        remove_land_bottom_layers: true,
    };
    s2.vertical_mixing = VerticalMixingConfig {
        scheme: "constant".to_string(),
        nu_v0: 5.0e-4,
        nu_v_max: 5.0e-4,
        kv_bg: 1.0e-5,
        implicit_thomas_vertical: true,
    };
    s2.baroclinic_3d = Some(Baroclinic3DConfig {
        enabled: true,
        eos: "unesco_1983".to_string(),
        initial_3d_preset: "verzicco_cylinder".to_string(),
        initial_temp_c: 15.0,
        initial_salt_psu: 35.0,
        vortex_radius_m: 4500.0,
        vortex_thickness_m: 40.0,
        vortex_delta_t_c: 3.5,
        perturb_mode: 2,
        perturb_amp: 0.08,
        horizontal_diffusivity_k: 5.0,
        advection_enabled: true,
        ..Baroclinic3DConfig::default()
    });
    cfg.stage2 = Some(s2);

    let mut eng = ShelEngine::from_config(cfg);
    let t0 = eng.hydro3d_telemetry().unwrap();
    let an_v = t0
        .analytical_cylinder
        .as_ref()
        .expect("verzicco_cylinder preset must populate analytical_cylinder energetics");

    // Discrete smooth-tanh APE_0 should be positive and track sharp-cylinder analytical APE_0
    assert!(t0.ape_0_j > 0.0 && t0.ape_j > 0.0);
    let ratio_init = t0.ape_0_j / an_v.ape0_exact_j;
    assert!(
        ratio_init > 0.70 && ratio_init < 1.15,
        "Initial discrete APE_0 ({:.3e}) should track sharp analytical APE_0 ({:.3e}), ratio={:.3}",
        t0.ape_0_j,
        an_v.ape0_exact_j,
        ratio_init
    );

    assert!(eng.step_n(240));
    let t1 = eng.hydro3d_telemetry().unwrap();
    let total_ke1 = t1.baroclinic_ke_j + t1.barotropic_ke_j;
    let heat_rel_drift = (t1.total_heat_content_j - t0.total_heat_content_j).abs()
        / t0.total_heat_content_j.abs().max(1.0);
    assert!(
        heat_rel_drift <= 1.0e-7,
        "Rigid-lid divergence projection must preserve global heat content <= 1e-7: drift={heat_rel_drift:.3e}"
    );

    // During buoyant cylinder collapse:
    // - APE drops strictly (converted to KE + Poincaré waves + irreversible mixing)
    // - RPE increases strictly (delta_rpe_j > 0, rpe_mixing_rate_w > 0) capturing physical+numerical diapycnal mixing
    // - Total KE remains strictly bounded by initial APE_0
    assert!(
        t1.ape_j >= 0.0 && t1.ape_j < t0.ape_0_j,
        "Expected APE to decrease during collapse: ape0={:.3e}, ape1={:.3e}",
        t0.ape_0_j,
        t1.ape_j
    );
    assert!(
        t1.delta_rpe_j > 0.0 && t1.rpe_mixing_rate_w > 0.0,
        "Expected positive diapycnal mixing d(RPE)/dt > 0: dRPE={:.3e} J, M={:.3e} W",
        t1.delta_rpe_j,
        t1.rpe_mixing_rate_w
    );
    assert!(
        total_ke1 > 0.0 && total_ke1 < t0.ape_0_j,
        "Total KE ({:.3e} J) must be positive and bounded by APE_0 ({:.3e} J)",
        total_ke1,
        t0.ape_0_j
    );

    // 3. Verify 3D volume packer (`prop_id = 0..=8`) returns nz*ny*nx finite f32s with anticyclonic top & cyclonic bottom
    let nz = eng.hydro3d_nz();
    assert_eq!(nz, 10);
    let nt = eng.nx() * eng.ny();
    let expected_len = nz * nt;
    for prop_id in 0..=8u32 {
        let ptr = eng.pack_hydro3d_volume_f32(prop_id);
        let len = eng.hydro3d_volume_f32_len();
        assert_eq!(len, expected_len, "prop_id={prop_id} expected len {expected_len}, got {len}");
        let slice = unsafe { std::slice::from_raw_parts(ptr, len) };
        assert!(slice.iter().all(|v| v.is_finite()), "prop_id={prop_id} had non-finite voxel");
    }
    // Check vorticity volume (prop_id = 8): center cell at surface (k=nz-1) < 0, bottom (k=0) > 0
    let ptr_vort = eng.pack_hydro3d_volume_f32(8);
    let vort = unsafe { std::slice::from_raw_parts(ptr_vort, expected_len) };
    let center_it = (eng.ny() / 2) * eng.nx() + (eng.nx() / 2);
    let vort_top = vort[(nz - 1) * nt + center_it];
    let vort_bot = vort[center_it];
    assert!(
        vort_top < -1.0e-6 && vort_bot > 1.0e-6,
        "Expected 3D vorticity volume anticyclonic top ({vort_top:.3e}) & cyclonic bottom ({vort_bot:.3e})"
    );
}

#[test]
fn benchmark_tartinville_1998_freshwater_cylinder_intercomparison() {
    // Tartinville, Deleersnijder, Lazure, Proctor, Ruddick & Uittenbogaard (1998),
    // Applied Mathematical Modelling 22(3), 165-182:
    // 30 km x 30 km interior + 4-cell parabolic relaxation zone = 38 x 38 grid (dx = dy = 1 km),
    // H = 20 m, 20 sigma levels, phi = 52N (f0 = 1.15e-4 s^-1), zero wind & zero bottom stress,
    // upper 10 m freshwater cylinder (R0 = 3 km) with S(r) = 1.1*(r/R0)^8 + 33.75 psu, S_amb = 34.85 psu,
    // linearised EOS rho(S) = 1025 + 0.78*(S - 33.75) kg/m^3.
    let mut cfg = minimal_basin_config(38, 38, 1000.0, 1000.0, 60.0, 600, 20.0, "semi_implicit_adi");
    cfg.physics.rho0 = 1025.858;
    cfg.physics.coriolis.enabled = true;
    cfg.physics.coriolis.f0 = 1.15e-4;
    cfg.physics.bottom_friction.scheme = "none".to_string();

    let mut s2 = Stage2Config::default();
    s2.enabled = true;
    s2.precision_mode = "mixed_f64_f32".to_string();
    s2.barotropic_coupling = false;
    s2.horizontal_viscosity_nu = 0.0;
    s2.momentum_advection_3d = true;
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

    // 1. Verify exact Tartinville (1998) Eq. (1)-(2) initial profile & linear EOS
    let prof_c = eng.hydro3d_column_profile(19, 19).unwrap();
    let prof_amb = eng.hydro3d_column_profile(6, 6).unwrap();
    assert_eq!(prof_c.nz, 20);
    // Top layer at exact T-cell center: S = 33.75 psu, rho' = 1025.000 - 1025.858 = -0.858 kg/m^3
    assert!(
        (prof_c.salt_psu[19] - 33.75).abs() < 1.0e-4,
        "Expected Tartinville center surface S=33.75 psu, got {:.5}",
        prof_c.salt_psu[19]
    );
    assert!(
        (prof_c.rho_prime_kg_m3[19] + 0.858).abs() < 1.0e-4,
        "Expected Tartinville center rho'=-0.858 kg/m^3, got {:.5}",
        prof_c.rho_prime_kg_m3[19]
    );
    // Lower half (k = 0..9, depth > 10 m) and ambient column: S = 34.85 psu, rho' = 0
    assert!((prof_c.salt_psu[0] - 34.85).abs() < 1.0e-4);
    assert!((prof_amb.salt_psu[19] - 34.85).abs() < 1.0e-4);

    // 2. Verify initial APE_0 and analytical Bessel parameters (Rd ~ 2491 m, Bu ~ 0.689)
    let t0 = eng.hydro3d_telemetry().unwrap();
    let ana = t0.analytical_cylinder.as_ref().expect("Tartinville must populate analyticalCylinder");
    assert!((ana.delta_rho_kg_m3 - 0.858).abs() < 1.0e-5);
    assert!(
        (ana.rd_m - 2491.0).abs() < 20.0,
        "Expected Rd ~ 2491 m, got {:.1} m",
        ana.rd_m
    );
    // With (r/R0)^8 profile (buoyancy factor 4/5 = 0.80), discrete initial APE_0 is ~8.94 GJ
    // and analytical (r/R0)^8 Bessel targets are APE0 ~ 9.37 GJ, APE_inf ~ 3.95 GJ, KE_inf ~ 1.07 GJ
    assert!(
        t0.ape_0_j > 8.5e9 && t0.ape_0_j < 9.5e9,
        "Expected Tartinville initial APE_0 in [8.5, 9.5] GJ, got {:.3e} J",
        t0.ape_0_j
    );
    assert!(
        ana.ape0_exact_j > 9.0e9 && ana.ape0_exact_j < 9.8e9,
        "Expected analytical (r/R0)^8 APE0_exact ~ 9.37 GJ, got {:.3e} J",
        ana.ape0_exact_j
    );
    assert!(
        ana.ape_inf_j > 3.6e9 && ana.ape_inf_j < 4.3e9,
        "Expected analytical (r/R0)^8 APE_inf ~ 3.95 GJ, got {:.3e} J",
        ana.ape_inf_j
    );

    // 3. Integrate 360 steps (6 hours = 0.4 Ti: first KE peak / APE trough in Tartinville Fig. 2)
    //    and verify 3D MUSCL-TVD (MC) + SSP-RK2 reproduces sharp S_min = 33.75 psu, KE ~ 4.1 GJ,
    //    low diapycnal dRPE < 0.15 GJ, anticyclonic upper / cyclonic lower spin-up, and exact salt conservation
    assert!(eng.step_n(360));
    let t1 = eng.hydro3d_telemetry().unwrap();
    let total_ke1 = t1.baroclinic_ke_j + t1.barotropic_ke_j;
    assert!(
        t1.ape_j > 2.2e9 && t1.ape_j < 4.0e9,
        "Expected Tartinville 6h APE slump near 3.0 GJ (Fig. 2a), got {:.3e} J",
        t1.ape_j
    );
    assert!(
        total_ke1 > 3.2e9 && total_ke1 < 5.5e9,
        "Expected Tartinville 6h KE peak in [3.2, 5.5] GJ (Fig. 2b), got {:.3e} J",
        total_ke1
    );
    assert!(
        t1.surface_vorticity_center_s1 < -1.0e-5 && t1.bottom_vorticity_center_s1 > 1.0e-5,
        "Expected Tartinville anticyclonic upper core ({:.3e}) & cyclonic lower core ({:.3e})",
        t1.surface_vorticity_center_s1,
        t1.bottom_vorticity_center_s1
    );
    assert!(
        t1.delta_rpe_j >= 0.0 && t1.delta_rpe_j < 0.15e9,
        "Expected low TVD diapycnal mixing 0 <= dRPE < 0.15 GJ at 6h, got {:.3e} J",
        t1.delta_rpe_j
    );
    let prof_c1 = eng.hydro3d_column_profile(19, 19).unwrap();
    assert!(
        (prof_c1.salt_psu[19] - 33.75).abs() < 0.02,
        "Expected MUSCL-TVD to preserve sharp core S_min ~ 33.75 psu at 6h, got {:.4}",
        prof_c1.salt_psu[19]
    );
    let salt_drift = (t1.total_salt_mass_kg - t0.total_salt_mass_kg).abs() / t0.total_salt_mass_kg;
    assert!(
        salt_drift <= 1.0e-6,
        "Expected Tartinville global salt conservation <= 1e-6, got {salt_drift:.3e}"
    );
}

#[test]
fn stage2_beckers_nth_order_vandermonde_and_cor4_outperforms_upwind() {
    // Compare Beckers Vandermonde n=1 (Upwind, Cor2) vs n=5 (U5 momentum + MP5 salinity + SSP-RK3 + Cor4)
    // on the Tartinville (1998) freshwater cylinder over 6h (0.4 Ti):
    // n=5 + Cor4 must achieve substantially higher KE conversion, sharper S_min, and lower irreversible dRPE.
    let run_order = |order: u8, cor_order: u8| {
        let mut cfg = minimal_basin_config(38, 38, 1000.0, 1000.0, 60.0, 360, 20.0, "semi_implicit_adi");
        cfg.physics.rho0 = 1025.858;
        cfg.physics.coriolis.enabled = true;
        cfg.physics.coriolis.f0 = 1.15e-4;
        cfg.physics.bottom_friction.scheme = "none".to_string();
        let mut s2 = Stage2Config::default();
        s2.enabled = true;
        s2.precision_mode = "mixed_f64_f32".to_string();
        s2.barotropic_coupling = false;
        s2.horizontal_viscosity_nu = 0.0;
        s2.momentum_advection_3d = true;
        s2.advection_order_3d = order;
        s2.coriolis_order_3d = cor_order;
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
        assert!(eng.step_n(360));
        let tel = eng.hydro3d_telemetry().unwrap();
        let prof_c = eng.hydro3d_column_profile(19, 19).unwrap();
        (
            tel.baroclinic_ke_j + tel.barotropic_ke_j,
            tel.delta_rpe_j,
            prof_c.salt_psu[19],
        )
    };

    let (ke_1, drpe_1, smin_1) = run_order(1, 2);
    let (ke_5, drpe_5, smin_5) = run_order(5, 4);

    assert!(
        ke_5 > ke_1 * 1.35,
        "Beckers n=5 + Cor4 KE ({ke_5:.3e}) must exceed n=1 Upwind ({ke_1:.3e}) by >35%"
    );
    assert!(
        drpe_5 < drpe_1 * 0.55,
        "Beckers n=5 MP5 + Cor4 dRPE ({drpe_5:.3e}) must be <55% of n=1 Upwind ({drpe_1:.3e})"
    );
    assert!(
        (smin_5 - 33.75).abs() < 0.005 && smin_5 < smin_1,
        "Beckers n=5 MP5 core S_min ({smin_5:.4}) must stay ~33.75 psu and sharper than n=1 ({smin_1:.4})"
    );
}

#[test]
fn shchepetkin_mcwilliams_cubic_spline_pg_reduces_seamount_haney_error() {
    let run_seamount_rest = |cubic_spline_pg: bool| -> f64 {
        let mut cfg = minimal_basin_config(24, 16, 1500.0, 1500.0, 20.0, 40, 400.0, "rk2_heun");
        cfg.bathymetry.preset = "seamount".to_string();
        cfg.bathymetry.params.insert("depth0".to_string(), 400.0);
        cfg.bathymetry.params.insert("height".to_string(), 280.0);
        cfg.bathymetry.params.insert("sigma".to_string(), 4500.0);
        cfg.physics.coriolis.enabled = false;
        cfg.physics.wind.enabled = false;
        let mut s2 = Stage2Config::default();
        s2.enabled = true;
        s2.precision_mode = "strict_f64".to_string();
        s2.vertical_grid.kind = "sigma".to_string();
        s2.vertical_grid.nz = 10;
        s2.vertical_mixing.scheme = "constant".to_string();
        s2.vertical_mixing.nu_v0 = 0.0;
        s2.vertical_mixing.kv_bg = 0.0;
        s2.barotropic_coupling = false;
        s2.cubic_spline_pg = cubic_spline_pg;
        s2.baroclinic_3d = Some(Baroclinic3DConfig {
            enabled: true,
            eos: "linear".to_string(),
            initial_3d_preset: "ows_papa".to_string(),
            initial_temp_c: 14.0,
            initial_salt_psu: 35.0,
            temp_strat_delta_c: 10.0,
            pycnocline_depth_m: 120.0,
            pycnocline_width_m: 50.0,
            advection_enabled: false,
            horizontal_diffusivity_k: 0.0,
            ..Baroclinic3DConfig::default()
        });
        cfg.stage2 = Some(s2);
        let mut eng = ShelEngine::from_config(cfg);
        assert!(eng.step_n(20));
        eng.hydro3d_telemetry().unwrap().max_speed_3d_ms
    };

    let u_trap = run_seamount_rest(false);
    let u_sm03 = run_seamount_rest(true);
    let reduction = u_trap / u_sm03.max(1e-18);
    println!(
        "[Seamount Haney PG Benchmark] 2nd-order Blumberg-Mellor max|u|={u_trap:.3e} m/s vs SM03 Cubic-Spline max|u|={u_sm03:.3e} m/s ({reduction:.1}x reduction)"
    );
    assert!(
        u_sm03 < u_trap * 0.5,
        "Expected SM03 cubic-spline PG ({u_sm03:.3e}) to cut seamount Haney error by >2x vs trapezoidal ({u_trap:.3e})"
    );
}
