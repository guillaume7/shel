//! Verification tests for:
//! 1. True no-slip tangential wall shear stress (`noslip_wall_stress: true`) in both
//!    Laplacian and Biharmonic viscosity + exact 6-term RHS force-balance identity.
//! 2. 2nd-order MUSCL-TVD (Monotonized Central limiter) + SSP-RK2 passive tracer advection:
//!    mass conservation, strict positivity/non-oscillation, and superior filament sharpness
//!    relative to 1st-order upwind.

use shel_wasm_engine::config::*;
use shel_wasm_engine::grid::Grid;
use shel_wasm_engine::momentum::compute_momentum_rhs;
use shel_wasm_engine::rhs_diagnostics::{compute_rhs_balance, RhsDiagnosticsBuffers};
use shel_wasm_engine::tracer::compute_tracer_step_dt;

fn make_island_grid_and_physics(scheme: &str, noslip_wall_stress: bool) -> (Grid, PhysicsConfig, Vec<f64>) {
    let gcfg = GridConfig {
        nx: 32,
        ny: 24,
        dx: 1000.0,
        dy: 1000.0,
        x_origin: 0.0,
        y_origin: 0.0,
    };
    let physics = PhysicsConfig {
        gravity: 9.81,
        rho0: 1033.0,
        coriolis: CoriolisConfig {
            enabled: false,
            mode: "f_plane".into(),
            f0: 0.0,
            beta: 0.0,
            latitude_deg: None,
        },
        viscosity: ViscosityConfig {
            enabled: true,
            nu: 40.0,
            scheme: scheme.into(),
            noslip_wall_stress,
        },
        advection: AdvectionConfig {
            enabled: true,
            scheme: "centered_flux_matlab".into(),
        },
        bottom_friction: BottomFrictionConfig {
            scheme: "none".into(),
            linear_drag_r: 0.0,
            roughness_lb: 0.01,
            karman: 0.4,
        },
        wind: WindConfig {
            enabled: false,
            scheme: "matlab_piecewise".into(),
            u_wind: 0.0,
            v_wind: 0.0,
            rho_air: 1.225,
        },
        boussinesq_dispersion: false,
    };
    let mut grid = Grid::new(&gcfg, &physics.coriolis);
    let mut d = vec![50.0; grid.nt()];
    // Place a solid circular island centered at (x=12km, y=12km, R=3km)
    for j in 0..grid.ny {
        for i in 0..grid.nx {
            let it = grid.idx_t(j, i);
            let dx = grid.x_t[it] - 12_000.0;
            let dy = grid.y_t[it] - 12_000.0;
            if dx * dx + dy * dy <= 3_000.0 * 3_000.0 {
                d[it] = -99.0;
            }
        }
    }
    grid.rebuild_masks_from_depth(&d, true, false);
    (grid, physics, d)
}

#[test]
fn noslip_wall_stress_generates_shear_and_preserves_exact_rhs_sum_identity() {
    for scheme in ["laplacian_matlab", "biharmonic"] {
        let (grid, phys_free, d) = make_island_grid_and_physics(scheme, false);
        let (_, phys_noslip, _) = make_island_grid_and_physics(scheme, true);

        let eta = vec![0.0; grid.nt()];
        let h: Vec<f64> = d.iter().map(|&depth| depth).collect();
        // Uniform zonal flow on all active U-faces: zero interior gradient, so ONLY
        // true no-slip wall stress next to the masked island can produce tangential drag!
        let u: Vec<f64> = grid.mask_u.iter().map(|&m| if m != 0 { 0.8 } else { 0.0 }).collect();
        let v = vec![0.0; grid.nv()];

        let mut rhs_u_free = vec![0.0; grid.nu()];
        let mut rhs_v_free = vec![0.0; grid.nv()];
        let mut rhs_u_ns = vec![0.0; grid.nu()];
        let mut rhs_v_ns = vec![0.0; grid.nv()];
        let mut lap_u = vec![0.0; grid.nu()];
        let mut lap_v = vec![0.0; grid.nv()];

        compute_momentum_rhs(
            &mut rhs_u_free,
            &mut rhs_v_free,
            &mut lap_u,
            &mut lap_v,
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
            &phys_free,
        );
        compute_momentum_rhs(
            &mut rhs_u_ns,
            &mut rhs_v_ns,
            &mut lap_u,
            &mut lap_v,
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
            &phys_noslip,
        );

        // Find active U-faces directly north/south of the masked island collar
        let mut wall_adj_count = 0usize;
        let mut drag_diff_sum = 0.0f64;
        for j in 1..(grid.ny - 1) {
            for i in 1..grid.nx {
                let iu = grid.idx_u(j, i);
                if grid.mask_u[iu] != 0
                    && (grid.mask_u[grid.idx_u(j + 1, i)] == 0
                        || grid.mask_u[grid.idx_u(j - 1, i)] == 0)
                {
                    wall_adj_count += 1;
                    // True no-slip must decelerate positive u along the wall (more negative RHS)
                    assert!(
                        rhs_u_ns[iu] < rhs_u_free[iu] - 1.0e-6,
                        "{scheme}: expected stronger wall drag at ({j},{i}): ns={} vs free={}",
                        rhs_u_ns[iu],
                        rhs_u_free[iu]
                    );
                    drag_diff_sum += (rhs_u_free[iu] - rhs_u_ns[iu]).abs();
                }
            }
        }
        assert!(wall_adj_count >= 4, "expected island wall-adjacent U faces");
        assert!(drag_diff_sum > 1.0e-3);

        // Verify exact 6-term RHS force-balance identity with noslip_wall_stress == true
        let mut buf = RhsDiagnosticsBuffers::new_disabled();
        buf.set_enabled(true, &grid);
        compute_rhs_balance(
            &mut buf,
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
            &phys_noslip,
        );

        let mut max_err_u = 0.0f64;
        for iu in 0..grid.nu() {
            let sum = buf.ru_pg[iu]
                + buf.ru_adv[iu]
                + buf.ru_visc[iu]
                + buf.ru_cor[iu]
                + buf.ru_wind[iu]
                + buf.ru_bot[iu];
            max_err_u = max_err_u.max((sum - rhs_u_ns[iu]).abs());
        }
        let mut max_err_v = 0.0f64;
        for iv in 0..grid.nv() {
            let sum = buf.rv_pg[iv]
                + buf.rv_adv[iv]
                + buf.rv_visc[iv]
                + buf.rv_cor[iv]
                + buf.rv_wind[iv]
                + buf.rv_bot[iv];
            max_err_v = max_err_v.max((sum - rhs_v_ns[iv]).abs());
        }
        assert!(
            max_err_u <= 1.0e-14 && max_err_v <= 1.0e-14,
            "{scheme} noslip RHS sum mismatch: u={max_err_u:e}, v={max_err_v:e}"
        );
    }
}

#[test]
fn tvd_mc_tracer_conserves_mass_preserves_positivity_and_sharpness_over_upwind() {
    let gcfg = GridConfig {
        nx: 96,
        ny: 16,
        dx: 100.0,
        dy: 100.0,
        x_origin: 0.0,
        y_origin: 0.0,
    };
    let cor = CoriolisConfig {
        enabled: false,
        mode: "f_plane".into(),
        f0: 0.0,
        beta: 0.0,
        latitude_deg: None,
    };
    let grid = Grid::new(&gcfg, &cor);
    let nt = grid.nt();
    let h = vec![20.0; nt];
    // Closed outer walls on all 4 sides, uniform interior flow u = 1.0 m/s
    let mut mask_u = vec![1u8; grid.nu()];
    let mut mask_v = vec![1u8; grid.nv()];
    for j in 0..grid.ny {
        mask_u[grid.idx_u(j, 0)] = 0;
        mask_u[grid.idx_u(j, grid.nx)] = 0;
    }
    for i in 0..grid.nx {
        mask_v[grid.idx_v(0, i)] = 0;
        mask_v[grid.idx_v(grid.ny, i)] = 0;
    }
    let u: Vec<f64> = mask_u.iter().map(|&m| if m != 0 { 1.0 } else { 0.0 }).collect();
    let v = vec![0.0; grid.nv()];

    // Narrow Gaussian dye stripe (sigma = 2.5 dx) near x = 20 dx
    let mut tr_tvd = vec![0.0; nt];
    for j in 0..grid.ny {
        for i in 0..grid.nx {
            let it = grid.idx_t(j, i);
            let dx = grid.x_t[it] - 2000.0;
            tr_tvd[it] = (-dx * dx / (2.0 * 250.0 * 250.0)).exp();
        }
    }
    let mut tr_upw = tr_tvd.clone();
    let initial_mass: f64 = tr_tvd.iter().zip(h.iter()).map(|(&c, &hi)| c * hi).sum();
    let initial_peak = tr_tvd.iter().copied().fold(0.0f64, f64::max);

    let mut stage = vec![0.0; nt];
    let mut rhs = vec![0.0; nt];
    let mut fu = vec![0.0; grid.nu()];
    let mut fv = vec![0.0; grid.nv()];

    // Advect 40 cells downstream (4000 m at u = 1 m/s -> 4000 s = 200 steps of dt = 20 s)
    for _ in 0..200 {
        compute_tracer_step_dt(
            &mut tr_tvd,
            &mut stage,
            &mut rhs,
            &mut fu,
            &mut fv,
            &h,
            &u,
            &v,
            &grid.mask_t,
            &mask_u,
            &mask_v,
            0.0,
            "tvd_mc",
            20.0,
            &grid,
        );
        compute_tracer_step_dt(
            &mut tr_upw,
            &mut stage,
            &mut rhs,
            &mut fu,
            &mut fv,
            &h,
            &u,
            &v,
            &grid.mask_t,
            &mask_u,
            &mask_v,
            0.0,
            "upwind_first",
            20.0,
            &grid,
        );
    }

    let final_mass_tvd: f64 = tr_tvd.iter().zip(h.iter()).map(|(&c, &hi)| c * hi).sum();
    let mass_rel_err = (final_mass_tvd - initial_mass).abs() / initial_mass;
    assert!(mass_rel_err < 1.0e-13, "TVD mass error too high: {mass_rel_err:e}");

    let min_tvd = tr_tvd.iter().copied().fold(f64::INFINITY, f64::min);
    let max_tvd = tr_tvd.iter().copied().fold(0.0f64, f64::max);
    let max_upw = tr_upw.iter().copied().fold(0.0f64, f64::max);

    assert!(min_tvd >= -1.0e-12, "TVD undershoot detected: {min_tvd:e}");
    assert!(max_tvd <= initial_peak + 1.0e-12, "TVD overshoot detected: {max_tvd}");
    assert!(
        max_tvd > 1.35 * max_upw,
        "Expected TVD-MC peak ({max_tvd:.3}) to stay much sharper than 1st-order upwind ({max_upw:.3})"
    );
}

#[test]
fn beckers_mp5_and_koren_u3_tracer_conserve_mass_and_outperform_tvd_mc() {
    let grid_cfg = GridConfig {
        nx: 80,
        ny: 12,
        dx: 100.0,
        dy: 100.0,
        x_origin: 0.0,
        y_origin: 0.0,
    };
    let cor_cfg = CoriolisConfig {
        enabled: false,
        mode: "f_plane".into(),
        f0: 0.0,
        beta: 0.0,
        latitude_deg: None,
    };
    let grid = Grid::new(&grid_cfg, &cor_cfg);
    let nt = grid.nt();
    let h = vec![50.0; nt];
    let mut mask_u = vec![1u8; grid.nu()];
    let mut mask_v = vec![1u8; grid.nv()];
    for j in 0..grid.ny {
        mask_u[grid.idx_u(j, 0)] = 0;
        mask_u[grid.idx_u(j, grid.nx)] = 0;
    }
    for i in 0..grid.nx {
        mask_v[grid.idx_v(0, i)] = 0;
        mask_v[grid.idx_v(grid.ny, i)] = 0;
    }
    let u: Vec<f64> = mask_u.iter().map(|&m| if m != 0 { 1.0 } else { 0.0 }).collect();
    let v = vec![0.0; grid.nv()];

    let mut tr_mp5 = vec![0.0; nt];
    for j in 0..grid.ny {
        for i in 0..grid.nx {
            let it = grid.idx_t(j, i);
            let dx = grid.x_t[it] - 2000.0;
            tr_mp5[it] = (-dx * dx / (2.0 * 250.0 * 250.0)).exp();
        }
    }
    let mut tr_u3 = tr_mp5.clone();
    let mut tr_tvd = tr_mp5.clone();
    let initial_mass: f64 = tr_mp5.iter().zip(h.iter()).map(|(&c, &hi)| c * hi).sum();
    let initial_peak = tr_mp5.iter().copied().fold(0.0f64, f64::max);

    let mut stage = vec![0.0; nt];
    let mut rhs = vec![0.0; nt];
    let mut fu = vec![0.0; grid.nu()];
    let mut fv = vec![0.0; grid.nv()];

    for _ in 0..200 {
        for (buf, scheme) in [
            (&mut tr_mp5, "mp5"),
            (&mut tr_u3, "koren_u3"),
            (&mut tr_tvd, "tvd_mc"),
        ] {
            compute_tracer_step_dt(
                buf,
                &mut stage,
                &mut rhs,
                &mut fu,
                &mut fv,
                &h,
                &u,
                &v,
                &grid.mask_t,
                &mask_u,
                &mask_v,
                0.0,
                scheme,
                20.0,
                &grid,
            );
        }
    }

    for (label, buf) in [("mp5", &tr_mp5), ("koren_u3", &tr_u3)] {
        let final_mass: f64 = buf.iter().zip(h.iter()).map(|(&c, &hi)| c * hi).sum();
        let rel_err = (final_mass - initial_mass).abs() / initial_mass;
        assert!(rel_err < 1.0e-13, "{label} mass error too high: {rel_err:e}");
        let min_c = buf.iter().copied().fold(f64::INFINITY, f64::min);
        let max_c = buf.iter().copied().fold(0.0f64, f64::max);
        assert!(min_c >= -1.0e-10, "{label} undershoot detected: {min_c:e}");
        assert!(max_c <= initial_peak + 1.0e-6, "{label} overshoot detected: {max_c}");
    }

    let max_mp5 = tr_mp5.iter().copied().fold(0.0f64, f64::max);
    let max_u3 = tr_u3.iter().copied().fold(0.0f64, f64::max);
    let max_tvd = tr_tvd.iter().copied().fold(0.0f64, f64::max);
    assert!(
        max_mp5 > max_tvd,
        "Expected MP5 peak ({max_mp5:.4}) to beat 2nd-order TVD-MC ({max_tvd:.4})"
    );
    assert!(
        max_u3 > max_tvd,
        "Expected Koren U3 peak ({max_u3:.4}) to beat 2nd-order TVD-MC ({max_tvd:.4})"
    );
}
