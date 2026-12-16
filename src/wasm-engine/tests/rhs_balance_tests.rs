//! Wave 3 Stream A4 integration tests for `rhs_diagnostics.rs`.
//!
//! Verifies:
//! 1. Exact decomposition sum identity against `momentum::compute_momentum_rhs` (`L_inf <= 1e-13`).
//! 2. Geostrophic balance residual (`< 0.05`) on an analytical geostrophic Gaussian bump.
//! 3. Zero-cost disabled guard (zero allocation and zero work when `enabled == false`).

use shel_wasm_engine::config::{
    AdvectionConfig, BottomFrictionConfig, CoriolisConfig, GridConfig, PhysicsConfig,
    ViscosityConfig, WindConfig,
};
use shel_wasm_engine::grid::Grid;
use shel_wasm_engine::momentum::compute_momentum_rhs;
use shel_wasm_engine::rhs_diagnostics::{compute_rhs_balance, RhsDiagnosticsBuffers};

fn make_rotating_windy_seamount_state(
    adv_scheme: &str,
    visc_scheme: &str,
    wind_scheme: &str,
) -> (
    Grid,
    PhysicsConfig,
    Vec<f64>,
    Vec<f64>,
    Vec<f64>,
    Vec<f64>,
    Vec<f64>,
    Vec<f64>,
    Vec<f64>,
) {
    let gcfg = GridConfig {
        nx: 32,
        ny: 28,
        dx: 2000.0,
        dy: 2000.0,
        x_origin: 0.0,
        y_origin: 0.0,
    };
    let physics = PhysicsConfig {
        gravity: 9.81,
        rho0: 1033.0,
        coriolis: CoriolisConfig {
            enabled: true,
            mode: "beta_plane".to_string(),
            f0: 1.0e-4,
            beta: 2.0e-11,
            latitude_deg: Some(43.3),
        },
        viscosity: ViscosityConfig {
            enabled: true,
            nu: 60.0,
            scheme: visc_scheme.to_string(),
            noslip_wall_stress: false,
        },
        advection: AdvectionConfig {
            enabled: true,
            scheme: adv_scheme.to_string(),
        },
        bottom_friction: BottomFrictionConfig {
            scheme: "loglaw_matlab".to_string(),
            linear_drag_r: 0.0,
            roughness_lb: 0.01,
            karman: 0.4,
        },
        wind: WindConfig {
            enabled: true,
            scheme: wind_scheme.to_string(),
            u_wind: 12.5,
            v_wind: -4.2,
            rho_air: 1.225,
        },
        boussinesq_dispersion: false,
    };

    let mut grid = Grid::new(&gcfg, &physics.coriolis);
    let nx = grid.nx;
    let ny = grid.ny;
    let nt = grid.nt();
    let nu = grid.nu();
    let nv = grid.nv();

    let x0 = 0.5 * (nx as f64) * grid.dx;
    let y0 = 0.5 * (ny as f64) * grid.dy;
    let sigma = 14_000.0;

    // Seamount bathymetry with a small land island in the corner to test masking
    let mut d = vec![0.0; nt];
    let mut eta = vec![0.0; nt];
    let mut h = vec![0.0; nt];
    let mut h_old = vec![0.0; nt];
    for j in 0..ny {
        for i in 0..nx {
            let it = grid.idx_t(j, i);
            let rx = grid.x_t[it] - x0;
            let ry = grid.y_t[it] - y0;
            let r2 = rx * rx + ry * ry;
            if i < 2 && j < 2 {
                d[it] = -99.0; // static land corner
            } else {
                d[it] = 120.0 - 65.0 * (-r2 / (2.0 * sigma * sigma)).exp();
            }
            eta[it] = 0.4 * (-r2 / (2.0 * 10_000.0 * 10_000.0)).exp()
                + 0.08 * (2.0 * std::f64::consts::PI * (i as f64) / (nx as f64)).sin()
                    * (2.0 * std::f64::consts::PI * (j as f64) / (ny as f64)).cos();
            h[it] = (d[it] + eta[it]).max(0.1);
            h_old[it] = (d[it] + 0.95 * eta[it]).max(0.1);
        }
    }
    grid.rebuild_masks_from_depth(&d, true, false);

    let mut u = vec![0.0; nu];
    let mut u_old = vec![0.0; nu];
    for j in 0..ny {
        for i in 0..=nx {
            let iu = grid.idx_u(j, i);
            if grid.mask_u[iu] != 0 {
                let x = (i as f64) * grid.dx;
                let y = (j as f64 + 0.5) * grid.dy;
                let val = 0.35 * ((y - y0) / 18_000.0).sin()
                    + 0.15 * ((x - x0) / 22_000.0).cos();
                u[iu] = val;
                u_old[iu] = 0.92 * val;
            }
        }
    }

    let mut v = vec![0.0; nv];
    let mut v_old = vec![0.0; nv];
    for j in 0..=ny {
        for i in 0..nx {
            let iv = grid.idx_v(j, i);
            if grid.mask_v[iv] != 0 {
                let x = (i as f64 + 0.5) * grid.dx;
                let y = (j as f64) * grid.dy;
                let val = -0.28 * ((x - x0) / 18_000.0).sin()
                    + 0.12 * ((y - y0) / 20_000.0).cos();
                v[iv] = val;
                v_old[iv] = 0.94 * val;
            }
        }
    }

    (grid, physics, eta, h, u, v, h_old, u_old, v_old)
}

#[test]
fn exact_decomposition_sum_identity_centered_laplacian() {
    let (grid, physics, eta, h, u, v, h_old, u_old, v_old) = make_rotating_windy_seamount_state(
        "centered_flux_matlab",
        "laplacian_matlab",
        "matlab_piecewise",
    );

    let mut rhs_u = vec![0.0; grid.nu()];
    let mut rhs_v = vec![0.0; grid.nv()];
    let mut lap_u = vec![0.0; grid.nu()];
    let mut lap_v = vec![0.0; grid.nv()];

    compute_momentum_rhs(
        &mut rhs_u,
        &mut rhs_v,
        &mut lap_u,
        &mut lap_v,
        &eta,
        &h,
        &u,
        &v,
        &h_old,
        &u_old,
        &v_old,
        &grid.mask_u,
        &grid.mask_v,
        &grid,
        &physics,
    );

    let mut diag = RhsDiagnosticsBuffers::new_disabled();
    diag.set_enabled(true, &grid);
    compute_rhs_balance(
        &mut diag,
        &eta,
        &h,
        &u,
        &v,
        &h_old,
        &u_old,
        &v_old,
        &grid.mask_u,
        &grid.mask_v,
        &grid,
        &physics,
    );

    let mut max_err_u = 0.0f64;
    for iu in 0..grid.nu() {
        let sum = diag.ru_pg[iu]
            + diag.ru_adv[iu]
            + diag.ru_visc[iu]
            + diag.ru_cor[iu]
            + diag.ru_bot[iu]
            + diag.ru_wind[iu];
        max_err_u = max_err_u.max((sum - rhs_u[iu]).abs());
    }

    let mut max_err_v = 0.0f64;
    for iv in 0..grid.nv() {
        let sum = diag.rv_pg[iv]
            + diag.rv_adv[iv]
            + diag.rv_visc[iv]
            + diag.rv_cor[iv]
            + diag.rv_bot[iv]
            + diag.rv_wind[iv];
        max_err_v = max_err_v.max((sum - rhs_v[iv]).abs());
    }

    assert!(
        max_err_u <= 1.0e-13,
        "U-face decomposition sum L_inf error too large: {max_err_u:e}"
    );
    assert!(
        max_err_v <= 1.0e-13,
        "V-face decomposition sum L_inf error too large: {max_err_v:e}"
    );

    // Verify all 6 terms are actually non-trivial in this test state
    assert!(diag.ru_pg.iter().any(|&x| x.abs() > 1e-6));
    assert!(diag.ru_cor.iter().any(|&x| x.abs() > 1e-6));
    assert!(diag.ru_adv.iter().any(|&x| x.abs() > 1e-6));
    assert!(diag.ru_visc.iter().any(|&x| x.abs() > 1e-6));
    assert!(diag.ru_wind.iter().any(|&x| x.abs() > 1e-6));
    assert!(diag.ru_bot.iter().any(|&x| x.abs() > 1e-9));

    // Verify copy_field_f32 for IDs 20..=33 and rejection of out-of-range IDs
    let mut out = vec![0.0f32; grid.nt()];
    for id in 20..=33 {
        assert!(diag.copy_field_f32(id, &mut out), "field_id {id} should copy");
    }
    assert!(!diag.copy_field_f32(19, &mut out));
    assert!(!diag.copy_field_f32(34, &mut out));
}

#[test]
fn exact_decomposition_sum_identity_upwind_biharmonic() {
    let (grid, physics, eta, h, u, v, h_old, u_old, v_old) =
        make_rotating_windy_seamount_state("upwind_first", "biharmonic", "constant_cd");

    let mut rhs_u = vec![0.0; grid.nu()];
    let mut rhs_v = vec![0.0; grid.nv()];
    let mut lap_u = vec![0.0; grid.nu()];
    let mut lap_v = vec![0.0; grid.nv()];

    compute_momentum_rhs(
        &mut rhs_u,
        &mut rhs_v,
        &mut lap_u,
        &mut lap_v,
        &eta,
        &h,
        &u,
        &v,
        &h_old,
        &u_old,
        &v_old,
        &grid.mask_u,
        &grid.mask_v,
        &grid,
        &physics,
    );

    let mut diag = RhsDiagnosticsBuffers::new_disabled();
    diag.set_enabled(true, &grid);
    compute_rhs_balance(
        &mut diag,
        &eta,
        &h,
        &u,
        &v,
        &h_old,
        &u_old,
        &v_old,
        &grid.mask_u,
        &grid.mask_v,
        &grid,
        &physics,
    );

    let mut max_err_u = 0.0f64;
    for iu in 0..grid.nu() {
        let sum = diag.ru_pg[iu]
            + diag.ru_adv[iu]
            + diag.ru_visc[iu]
            + diag.ru_cor[iu]
            + diag.ru_bot[iu]
            + diag.ru_wind[iu];
        max_err_u = max_err_u.max((sum - rhs_u[iu]).abs());
    }

    let mut max_err_v = 0.0f64;
    for iv in 0..grid.nv() {
        let sum = diag.rv_pg[iv]
            + diag.rv_adv[iv]
            + diag.rv_visc[iv]
            + diag.rv_cor[iv]
            + diag.rv_bot[iv]
            + diag.rv_wind[iv];
        max_err_v = max_err_v.max((sum - rhs_v[iv]).abs());
    }

    assert!(
        max_err_u <= 1.0e-13,
        "Upwind/biharmonic U-face sum L_inf error: {max_err_u:e}"
    );
    assert!(
        max_err_v <= 1.0e-13,
        "Upwind/biharmonic V-face sum L_inf error: {max_err_v:e}"
    );
}

#[test]
fn geostrophic_balance_bump_has_low_residual() {
    let gcfg = GridConfig {
        nx: 48,
        ny: 48,
        dx: 2000.0,
        dy: 2000.0,
        x_origin: 0.0,
        y_origin: 0.0,
    };
    let g = 9.81;
    let f0 = 1.0e-4;
    let physics = PhysicsConfig {
        gravity: g,
        rho0: 1033.0,
        coriolis: CoriolisConfig {
            enabled: true,
            mode: "f_plane".to_string(),
            f0,
            beta: 0.0,
            latitude_deg: Some(43.3),
        },
        viscosity: ViscosityConfig {
            enabled: false,
            nu: 0.0,
            scheme: "laplacian_matlab".to_string(),
            noslip_wall_stress: false,
        },
        advection: AdvectionConfig {
            enabled: false,
            scheme: "centered_flux_matlab".to_string(),
        },
        bottom_friction: BottomFrictionConfig {
            scheme: "none".to_string(),
            linear_drag_r: 0.0,
            roughness_lb: 0.01,
            karman: 0.4,
        },
        wind: WindConfig {
            enabled: false,
            scheme: "matlab_piecewise".to_string(),
            u_wind: 0.0,
            v_wind: 0.0,
            rho_air: 1.225,
        },
        boussinesq_dispersion: false,
    };

    let grid = Grid::new(&gcfg, &physics.coriolis);
    let nx = grid.nx;
    let ny = grid.ny;
    let x0 = 0.5 * (nx as f64) * grid.dx;
    let y0 = 0.5 * (ny as f64) * grid.dy;
    let amp = 0.5;
    let sigma = 16_000.0;
    let inv_s2 = 1.0 / (sigma * sigma);
    let h0 = 100.0;

    let eta_fn = |x: f64, y: f64| -> f64 {
        let rx = x - x0;
        let ry = y - y0;
        amp * (-0.5 * (rx * rx + ry * ry) * inv_s2).exp()
    };

    let mut eta = vec![0.0; grid.nt()];
    let mut h = vec![0.0; grid.nt()];
    for j in 0..ny {
        for i in 0..nx {
            let it = grid.idx_t(j, i);
            eta[it] = eta_fn(grid.x_t[it], grid.y_t[it]);
            h[it] = h0 + eta[it];
        }
    }

    // Exact analytical geostrophic velocity on staggered U and V faces:
    // u_g = -(g/f) * d(eta)/dy, v_g = +(g/f) * d(eta)/dx
    let mut u = vec![0.0; grid.nu()];
    for j in 0..ny {
        let y = (j as f64 + 0.5) * grid.dy;
        for i in 0..=nx {
            let x = (i as f64) * grid.dx;
            let e = eta_fn(x, y);
            let d_eta_dy = -(y - y0) * inv_s2 * e;
            u[grid.idx_u(j, i)] = -(g / f0) * d_eta_dy;
        }
    }

    let mut v = vec![0.0; grid.nv()];
    for j in 0..=ny {
        let y = (j as f64) * grid.dy;
        for i in 0..nx {
            let x = (i as f64 + 0.5) * grid.dx;
            let e = eta_fn(x, y);
            let d_eta_dx = -(x - x0) * inv_s2 * e;
            v[grid.idx_v(j, i)] = (g / f0) * d_eta_dx;
        }
    }

    let mut diag = RhsDiagnosticsBuffers::new_disabled();
    diag.set_enabled(true, &grid);
    compute_rhs_balance(
        &mut diag,
        &eta,
        &h,
        &u,
        &v,
        &h,
        &u,
        &v,
        &grid.mask_u,
        &grid.mask_v,
        &grid,
        &physics,
    );

    // Check geostrophic residual across the interior ring where the bump gradient is strong
    let mut ring_count = 0usize;
    let mut max_residual = 0.0f64;
    for j in 4..(ny - 4) {
        for i in 4..(nx - 4) {
            let it = grid.idx_t(j, i);
            let r = ((grid.x_t[it] - x0).powi(2) + (grid.y_t[it] - y0).powi(2)).sqrt();
            if r >= 0.4 * sigma && r <= 1.8 * sigma {
                ring_count += 1;
                let res = diag.geostrophic_residual[it];
                max_residual = max_residual.max(res);
                assert!(
                    res < 0.05,
                    "Expected geostrophic_residual < 0.05 at ({i},{j}) r={r:.0}, got {res:.4}"
                );
            }
        }
    }
    assert!(ring_count > 50, "Expected substantial interior ring sample");
    assert!(max_residual < 0.05);

    // Core should exhibit finite non-zero local Rossby number
    let center_it = grid.idx_t(ny / 2, nx / 2);
    assert!(diag.rossby_local[center_it] > 0.01 && diag.rossby_local[center_it] < 5.0);
}

#[test]
fn zero_cost_disabled_guard_allocates_nothing() {
    let (grid, physics, eta, h, u, v, h_old, u_old, v_old) = make_rotating_windy_seamount_state(
        "centered_flux_matlab",
        "laplacian_matlab",
        "matlab_piecewise",
    );

    let mut diag = RhsDiagnosticsBuffers::new_disabled();
    assert!(!diag.enabled);
    assert_eq!(diag.pg_x.len(), 0);
    assert_eq!(diag.pg_x.capacity(), 0);
    assert_eq!(diag.geostrophic_residual.len(), 0);
    assert_eq!(diag.rossby_local.len(), 0);
    assert_eq!(diag.ru_pg.len(), 0);
    assert_eq!(diag.rv_pg.len(), 0);

    // Calling compute_rhs_balance while disabled must be a complete no-op
    compute_rhs_balance(
        &mut diag,
        &eta,
        &h,
        &u,
        &v,
        &h_old,
        &u_old,
        &v_old,
        &grid.mask_u,
        &grid.mask_v,
        &grid,
        &physics,
    );

    assert!(!diag.enabled);
    assert_eq!(diag.pg_x.len(), 0);
    assert_eq!(diag.cor_x.len(), 0);
    assert_eq!(diag.adv_x.len(), 0);
    assert_eq!(diag.visc_x.len(), 0);
    assert_eq!(diag.wind_x.len(), 0);
    assert_eq!(diag.bot_x.len(), 0);
    assert_eq!(diag.geostrophic_residual.len(), 0);
    assert_eq!(diag.rossby_local.len(), 0);
    assert_eq!(diag.ru_pg.len(), 0);
    assert_eq!(diag.rv_pg.len(), 0);

    let mut out = vec![-1.0f32; grid.nt()];
    assert!(!diag.copy_field_f32(20, &mut out));
    assert!(!diag.copy_field_f32(32, &mut out));

    // Toggle on then off again -> buffers release cleanly back to len 0
    diag.set_enabled(true, &grid);
    assert_eq!(diag.pg_x.len(), grid.nt());
    assert_eq!(diag.ru_pg.len(), grid.nu());
    assert_eq!(diag.rv_pg.len(), grid.nv());

    diag.set_enabled(false, &grid);
    assert!(!diag.enabled);
    assert_eq!(diag.pg_x.len(), 0);
    assert_eq!(diag.ru_pg.len(), 0);
    assert_eq!(diag.rv_pg.len(), 0);
}
