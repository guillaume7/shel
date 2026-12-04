//! Zero-allocation time integrators (`leapfrog_asselin` and `rk2_heun`) and solver workspace.
//!
//! Matches MATLAB `ComputeLeapfrog.m` & Python `ModelRunner._advance_timestep` to machine precision.

use crate::config::ScenarioConfig;
use crate::continuity::compute_continuity_rhs;
use crate::fv_riemann::{step_fv_riemann, FvFluxScheme, FvWorkspace};
use crate::grid::Grid;
use crate::momentum::{compute_momentum_rhs, step_velocities_conservative};
use crate::obc::{apply_eta_bc_per_side, apply_momentum_bc_per_side, apply_sponge_layers};
use crate::tracer::{compute_tracer_ft, compute_tracer_step_dt, update_running_velocity_average};
use crate::wetdry::{
    compute_continuity_rhs_wetdry, compute_wet_masks, enforce_dry_face_velocities,
};

/// Pre-allocated solver scratch & multi-level state buffers (zero allocations per step).
#[derive(Debug, Clone)]
pub struct SolverWorkspace {
    pub eta_old: Vec<f64>,
    pub eta_new: Vec<f64>,
    pub h_old: Vec<f64>,
    pub h_new: Vec<f64>,
    pub u_old: Vec<f64>,
    pub u_new: Vec<f64>,
    pub v_old: Vec<f64>,
    pub v_new: Vec<f64>,

    pub rhs_eta: Vec<f64>,
    pub rhs_u: Vec<f64>,
    pub rhs_v: Vec<f64>,

    // Biharmonic scratch
    pub lap_u: Vec<f64>,
    pub lap_v: Vec<f64>,

    // Wet-dry & tracer flux scratch
    pub flux_u: Vec<f64>,
    pub flux_v: Vec<f64>,
    pub drain_scale: Vec<f64>,
    pub wet_t: Vec<u8>,
    pub wet_u: Vec<u8>,
    pub wet_v: Vec<u8>,

    // Tracer running average & RHS
    pub u_avg: Vec<f64>,
    pub v_avg: Vec<f64>,
    pub tr_rhs: Vec<f64>,
    pub tracer_next_time: f64,

    // RK2 predictor stage buffers
    pub rk_eta: Vec<f64>,
    pub rk_h: Vec<f64>,
    pub rk_u: Vec<f64>,
    pub rk_v: Vec<f64>,

    // A3: Lazy-allocated Finite-Volume Godunov workspace (zero overhead for Leapfrog/RK2)
    pub fv_ws: Option<FvWorkspace>,
}

impl SolverWorkspace {
    pub fn new(
        grid: &Grid,
        eta0: &[f64],
        h0: &[f64],
        u0: &[f64],
        v0: &[f64],
        dt: f64,
    ) -> Self {
        let nt = grid.nt();
        let nu = grid.nu();
        let nv = grid.nv();
        Self {
            eta_old: eta0.to_vec(),
            eta_new: eta0.to_vec(),
            h_old: h0.to_vec(),
            h_new: h0.to_vec(),
            u_old: u0.to_vec(),
            u_new: u0.to_vec(),
            v_old: v0.to_vec(),
            v_new: v0.to_vec(),
            rhs_eta: vec![0.0; nt],
            rhs_u: vec![0.0; nu],
            rhs_v: vec![0.0; nv],
            lap_u: vec![0.0; nu],
            lap_v: vec![0.0; nv],
            flux_u: vec![0.0; nu],
            flux_v: vec![0.0; nv],
            drain_scale: vec![1.0; nt],
            wet_t: grid.mask_t.clone(),
            wet_u: grid.mask_u.clone(),
            wet_v: grid.mask_v.clone(),
            u_avg: u0.to_vec(),
            v_avg: v0.to_vec(),
            tr_rhs: vec![0.0; nt],
            tracer_next_time: 2.0 * dt,
            rk_eta: vec![0.0; nt],
            rk_h: vec![0.0; nt],
            rk_u: vec![0.0; nu],
            rk_v: vec![0.0; nv],
            fv_ws: None,
        }
    }

    /// Sync multi-level history buffers when external initial fields are loaded.
    pub fn sync_from_state(&mut self, eta: &[f64], h: &[f64], u: &[f64], v: &[f64], dt: f64) {
        self.eta_old.copy_from_slice(eta);
        self.eta_new.copy_from_slice(eta);
        self.h_old.copy_from_slice(h);
        self.h_new.copy_from_slice(h);
        self.u_old.copy_from_slice(u);
        self.u_new.copy_from_slice(u);
        self.v_old.copy_from_slice(v);
        self.v_new.copy_from_slice(v);
        self.u_avg.copy_from_slice(u);
        self.v_avg.copy_from_slice(v);
        self.tracer_next_time = 2.0 * dt;
        if let Some(fv) = self.fv_ws.as_mut() {
            fv.reset();
        }
    }
}

/// Advance the hydrodynamic + tracer state by a single physical time step `dt`.
///
/// Returns `false` if any `NaN` or `Inf` is detected.
#[allow(clippy::too_many_arguments)]
pub fn step_once(
    eta: &mut [f64],
    h: &mut [f64],
    u: &mut [f64],
    v: &mut [f64],
    d: &[f64],
    tracer: &mut [f64],
    ws: &mut SolverWorkspace,
    grid: &Grid,
    cfg: &ScenarioConfig,
    step_count: &mut u64,
    sim_time: &mut f64,
    tracer_steps: &mut u64,
) -> bool {
    let dt = cfg.time.dt;
    let t_next = *sim_time + dt;

    if cfg.time.integrator.eq_ignore_ascii_case("fv_hll") {
        let fv_ws = ws.fv_ws.get_or_insert_with(|| FvWorkspace::new(grid));
        if !step_fv_riemann(eta, h, u, v, d, grid, cfg, fv_ws, FvFluxScheme::Hll) {
            return false;
        }
    } else if cfg.time.integrator.eq_ignore_ascii_case("fv_rusanov") {
        let fv_ws = ws.fv_ws.get_or_insert_with(|| FvWorkspace::new(grid));
        if !step_fv_riemann(eta, h, u, v, d, grid, cfg, fv_ws, FvFluxScheme::Rusanov) {
            return false;
        }
    } else if cfg.time.integrator.eq_ignore_ascii_case("rk2_heun") {
        advance_rk2_heun(eta, h, u, v, d, ws, grid, cfg, dt, t_next);
    } else {
        advance_leapfrog_asselin(eta, h, u, v, d, ws, grid, cfg, dt, t_next);
    }

    *sim_time += dt;
    *step_count += 1;

    // Tracer transport & mixing:
    // - Legacy MATLAB `adaptive_dttr: true`: exact `model_runner.py:135-136` adaptive cadence + `(u_avg, v_avg)`
    // - Interactive default `adaptive_dttr: false`: smooth per-`dt` conservative advection-diffusion with instantaneous `(u, v)`
    if cfg.tracer.enabled {
        let (mt, mu, mv) = if cfg.wetting_drying.enabled {
            compute_wet_masks(
                &mut ws.wet_t,
                &mut ws.wet_u,
                &mut ws.wet_v,
                eta,
                h,
                d,
                grid,
                &cfg.wetting_drying,
            );
            (&ws.wet_t[..], &ws.wet_u[..], &ws.wet_v[..])
        } else {
            (&grid.mask_t[..], &grid.mask_u[..], &grid.mask_v[..])
        };

        if cfg.tracer.adaptive_dttr {
            if *sim_time >= ws.tracer_next_time {
                let use_avg = cfg.boundary_conditions.is_matlab_mode();
                let (u_tr, v_tr) = if use_avg {
                    (&ws.u_avg[..], &ws.v_avg[..])
                } else {
                    (&u[..], &v[..])
                };
                let dttr = compute_tracer_ft(
                    tracer,
                    &mut ws.tr_rhs,
                    &mut ws.flux_u,
                    &mut ws.flux_v,
                    h,
                    u_tr,
                    v_tr,
                    mt,
                    mu,
                    mv,
                    cfg.tracer.diffusivity_k,
                    dt,
                    grid,
                );
                *tracer_steps += 1;
                ws.tracer_next_time = *sim_time + if dttr > 0.0 { dttr } else { dt };
            }
        } else {
            compute_tracer_step_dt(
                tracer,
                &mut ws.tr_rhs,
                &mut ws.flux_u,
                &mut ws.flux_v,
                h,
                u,
                v,
                mt,
                mu,
                mv,
                cfg.tracer.diffusivity_k,
                dt,
                grid,
            );
            *tracer_steps += 1;
        }
    }

    // Running time-averaged velocity (updated AFTER tracer step, matching model_runner.py)
    update_running_velocity_average(&mut ws.u_avg, &mut ws.v_avg, u, v, *step_count);

    // Check numerical stability (no NaN / Inf)
    eta.iter().all(|x| x.is_finite())
        && u.iter().all(|x| x.is_finite())
        && v.iter().all(|x| x.is_finite())
}

#[allow(clippy::too_many_arguments)]
fn advance_leapfrog_asselin(
    eta: &mut [f64],
    h: &mut [f64],
    u: &mut [f64],
    v: &mut [f64],
    d: &[f64],
    ws: &mut SolverWorkspace,
    grid: &Grid,
    cfg: &ScenarioConfig,
    dt: f64,
    t_next: f64,
) {
    let dt2 = 2.0 * dt;
    let wd_on = cfg.wetting_drying.enabled;
    let nt = grid.nt();
    let nu_len = grid.nu();
    let nv_len = grid.nv();

    // 1. Continuity RHS & free-surface leapfrog update
    if wd_on {
        compute_wet_masks(
            &mut ws.wet_t,
            &mut ws.wet_u,
            &mut ws.wet_v,
            eta,
            h,
            d,
            grid,
            &cfg.wetting_drying,
        );
        compute_continuity_rhs_wetdry(
            &mut ws.rhs_eta,
            &mut ws.flux_u,
            &mut ws.flux_v,
            &mut ws.drain_scale,
            &ws.h_old,
            h,
            u,
            v,
            &ws.wet_u,
            &ws.wet_v,
            grid,
            &cfg.boundary_conditions,
            &cfg.wetting_drying,
            dt2,
        );
    } else {
        compute_continuity_rhs(
            &mut ws.rhs_eta,
            h,
            u,
            v,
            grid,
            &cfg.boundary_conditions,
        );
    }

    for k in 0..nt {
        let e_new = ws.eta_old[k] + dt2 * ws.rhs_eta[k];
        ws.eta_new[k] = e_new;
        ws.h_new[k] = e_new + d[k];
    }

    // 2. Momentum RHS & conservative velocity update
    let (fmu, fmv): (&[u8], &[u8]) = if wd_on {
        (&ws.wet_u[..], &ws.wet_v[..])
    } else {
        (&grid.mask_u[..], &grid.mask_v[..])
    };

    compute_momentum_rhs(
        &mut ws.rhs_u,
        &mut ws.rhs_v,
        &mut ws.lap_u,
        &mut ws.lap_v,
        eta,
        h,
        u,
        v,
        &ws.h_old,
        &ws.u_old,
        &ws.v_old,
        fmu,
        fmv,
        grid,
        &cfg.physics,
    );

    step_velocities_conservative(
        &mut ws.u_new,
        &mut ws.v_new,
        &ws.u_old,
        &ws.v_old,
        u,
        v,
        &ws.rhs_u,
        &ws.rhs_v,
        &ws.h_old,
        &ws.h_new,
        fmu,
        fmv,
        dt2,
        grid,
        &cfg.physics,
        wd_on,
        cfg.wetting_drying.drag_ramp_depth,
        cfg.wetting_drying.h_min,
    );

    // 3. Per-side BCs in exact MATLAB ComputeOB_U order:
    //    (a) eta BC -> (b) refresh H_new = eta_new + d (unmasked) -> (c) momentum BC -> (d) sponge
    apply_eta_bc_per_side(
        &mut ws.eta_new,
        &ws.eta_old,
        &ws.h_old,
        grid,
        &cfg.boundary_conditions,
        cfg.physics.gravity,
        dt2,
        t_next,
    );
    for k in 0..nt {
        ws.h_new[k] = ws.eta_new[k] + d[k];
    }
    apply_momentum_bc_per_side(
        &mut ws.u_new,
        &mut ws.v_new,
        &ws.u_old,
        &ws.v_old,
        &ws.eta_new,
        &ws.h_old,
        &ws.h_new,
        grid,
        &cfg.boundary_conditions,
        cfg.physics.gravity,
        dt2,
        t_next,
    );
    apply_sponge_layers(
        &mut ws.eta_new,
        &mut ws.u_new,
        &mut ws.v_new,
        grid,
        &cfg.boundary_conditions,
        t_next,
    );
    for k in 0..nt {
        ws.h_new[k] = ws.eta_new[k] + d[k];
    }

    if wd_on {
        compute_wet_masks(
            &mut ws.wet_t,
            &mut ws.wet_u,
            &mut ws.wet_v,
            &ws.eta_new,
            &ws.h_new,
            d,
            grid,
            &cfg.wetting_drying,
        );
        enforce_dry_face_velocities(
            &mut ws.u_new,
            &mut ws.v_new,
            &ws.h_new,
            &ws.wet_u,
            &ws.wet_v,
            grid,
            cfg.wetting_drying.h_dry,
        );
    }

    // 4. Robert-Asselin filter on full (eta, u, v) — NOT H!
    let alpha = cfg.time.asselin_nu;
    for k in 0..nt {
        ws.eta_old[k] = eta[k] + alpha * (ws.eta_old[k] - 2.0 * eta[k] + ws.eta_new[k]);
    }
    for k in 0..nu_len {
        ws.u_old[k] = u[k] + alpha * (ws.u_old[k] - 2.0 * u[k] + ws.u_new[k]);
    }
    for k in 0..nv_len {
        ws.v_old[k] = v[k] + alpha * (ws.v_old[k] - 2.0 * v[k] + ws.v_new[k]);
    }

    // 5. Cycle time levels: H_old <- UNFILTERED H_n; current <- new
    ws.h_old.copy_from_slice(h);
    eta.copy_from_slice(&ws.eta_new);
    u.copy_from_slice(&ws.u_new);
    v.copy_from_slice(&ws.v_new);
    for k in 0..nt {
        h[k] = eta[k] + d[k];
    }
}

/// Optional RK2 / Heun predictor-corrector integrator (Method Builder alternative).
#[allow(clippy::too_many_arguments)]
fn advance_rk2_heun(
    eta: &mut [f64],
    h: &mut [f64],
    u: &mut [f64],
    v: &mut [f64],
    d: &[f64],
    ws: &mut SolverWorkspace,
    grid: &Grid,
    cfg: &ScenarioConfig,
    dt: f64,
    t_next: f64,
) {
    let wd_on = cfg.wetting_drying.enabled;
    let nt = grid.nt();
    let nu_len = grid.nu();
    let nv_len = grid.nv();

    // ---------------- Stage 1: Euler predictor (state_n -> rk_state) ----------------
    if wd_on {
        compute_wet_masks(
            &mut ws.wet_t,
            &mut ws.wet_u,
            &mut ws.wet_v,
            eta,
            h,
            d,
            grid,
            &cfg.wetting_drying,
        );
        compute_continuity_rhs_wetdry(
            &mut ws.rhs_eta,
            &mut ws.flux_u,
            &mut ws.flux_v,
            &mut ws.drain_scale,
            h,
            h,
            u,
            v,
            &ws.wet_u,
            &ws.wet_v,
            grid,
            &cfg.boundary_conditions,
            &cfg.wetting_drying,
            dt,
        );
    } else {
        compute_continuity_rhs(&mut ws.rhs_eta, h, u, v, grid, &cfg.boundary_conditions);
    }
    for k in 0..nt {
        ws.rk_eta[k] = eta[k] + dt * ws.rhs_eta[k];
        ws.rk_h[k] = ws.rk_eta[k] + d[k];
    }

    let (fmu1, fmv1): (&[u8], &[u8]) = if wd_on {
        (&ws.wet_u[..], &ws.wet_v[..])
    } else {
        (&grid.mask_u[..], &grid.mask_v[..])
    };
    compute_momentum_rhs(
        &mut ws.rhs_u,
        &mut ws.rhs_v,
        &mut ws.lap_u,
        &mut ws.lap_v,
        eta,
        h,
        u,
        v,
        h,
        u,
        v,
        fmu1,
        fmv1,
        grid,
        &cfg.physics,
    );
    step_velocities_conservative(
        &mut ws.rk_u,
        &mut ws.rk_v,
        u,
        v,
        u,
        v,
        &ws.rhs_u,
        &ws.rhs_v,
        h,
        &ws.rk_h,
        fmu1,
        fmv1,
        dt,
        grid,
        &cfg.physics,
        wd_on,
        cfg.wetting_drying.drag_ramp_depth,
        cfg.wetting_drying.h_min,
    );
    apply_eta_bc_per_side(
        &mut ws.rk_eta,
        eta,
        h,
        grid,
        &cfg.boundary_conditions,
        cfg.physics.gravity,
        dt,
        t_next,
    );
    for k in 0..nt {
        ws.rk_h[k] = ws.rk_eta[k] + d[k];
    }
    apply_momentum_bc_per_side(
        &mut ws.rk_u,
        &mut ws.rk_v,
        u,
        v,
        &ws.rk_eta,
        h,
        &ws.rk_h,
        grid,
        &cfg.boundary_conditions,
        cfg.physics.gravity,
        dt,
        t_next,
    );
    apply_sponge_layers(
        &mut ws.rk_eta,
        &mut ws.rk_u,
        &mut ws.rk_v,
        grid,
        &cfg.boundary_conditions,
        t_next,
    );
    for k in 0..nt {
        ws.rk_h[k] = ws.rk_eta[k] + d[k];
    }
    if wd_on {
        compute_wet_masks(
            &mut ws.wet_t,
            &mut ws.wet_u,
            &mut ws.wet_v,
            &ws.rk_eta,
            &ws.rk_h,
            d,
            grid,
            &cfg.wetting_drying,
        );
        enforce_dry_face_velocities(
            &mut ws.rk_u,
            &mut ws.rk_v,
            &ws.rk_h,
            &ws.wet_u,
            &ws.wet_v,
            grid,
            cfg.wetting_drying.h_dry,
        );
    }

    // ---------------- Stage 2: Heun corrector (rk_state -> eta_new) ----------------
    if wd_on {
        compute_continuity_rhs_wetdry(
            &mut ws.rhs_eta,
            &mut ws.flux_u,
            &mut ws.flux_v,
            &mut ws.drain_scale,
            &ws.rk_h,
            &ws.rk_h,
            &ws.rk_u,
            &ws.rk_v,
            &ws.wet_u,
            &ws.wet_v,
            grid,
            &cfg.boundary_conditions,
            &cfg.wetting_drying,
            dt,
        );
    } else {
        compute_continuity_rhs(
            &mut ws.rhs_eta,
            &ws.rk_h,
            &ws.rk_u,
            &ws.rk_v,
            grid,
            &cfg.boundary_conditions,
        );
    }
    for k in 0..nt {
        ws.eta_new[k] = ws.rk_eta[k] + dt * ws.rhs_eta[k];
        ws.h_new[k] = ws.eta_new[k] + d[k];
    }

    let (fmu2, fmv2): (&[u8], &[u8]) = if wd_on {
        (&ws.wet_u[..], &ws.wet_v[..])
    } else {
        (&grid.mask_u[..], &grid.mask_v[..])
    };
    compute_momentum_rhs(
        &mut ws.rhs_u,
        &mut ws.rhs_v,
        &mut ws.lap_u,
        &mut ws.lap_v,
        &ws.rk_eta,
        &ws.rk_h,
        &ws.rk_u,
        &ws.rk_v,
        &ws.rk_h,
        &ws.rk_u,
        &ws.rk_v,
        fmu2,
        fmv2,
        grid,
        &cfg.physics,
    );
    step_velocities_conservative(
        &mut ws.u_new,
        &mut ws.v_new,
        &ws.rk_u,
        &ws.rk_v,
        &ws.rk_u,
        &ws.rk_v,
        &ws.rhs_u,
        &ws.rhs_v,
        &ws.rk_h,
        &ws.h_new,
        fmu2,
        fmv2,
        dt,
        grid,
        &cfg.physics,
        wd_on,
        cfg.wetting_drying.drag_ramp_depth,
        cfg.wetting_drying.h_min,
    );
    apply_eta_bc_per_side(
        &mut ws.eta_new,
        &ws.rk_eta,
        &ws.rk_h,
        grid,
        &cfg.boundary_conditions,
        cfg.physics.gravity,
        dt,
        t_next,
    );
    for k in 0..nt {
        ws.h_new[k] = ws.eta_new[k] + d[k];
    }
    apply_momentum_bc_per_side(
        &mut ws.u_new,
        &mut ws.v_new,
        &ws.rk_u,
        &ws.rk_v,
        &ws.eta_new,
        &ws.rk_h,
        &ws.h_new,
        grid,
        &cfg.boundary_conditions,
        cfg.physics.gravity,
        dt,
        t_next,
    );
    apply_sponge_layers(
        &mut ws.eta_new,
        &mut ws.u_new,
        &mut ws.v_new,
        grid,
        &cfg.boundary_conditions,
        t_next,
    );

    // Combine Heun average: y_{n+1} = 0.5 * (y_n + y_pred_next)
    for k in 0..nt {
        eta[k] = 0.5 * (eta[k] + ws.eta_new[k]);
        h[k] = eta[k] + d[k];
    }
    for k in 0..nu_len {
        u[k] = 0.5 * (u[k] + ws.u_new[k]);
    }
    for k in 0..nv_len {
        v[k] = 0.5 * (v[k] + ws.v_new[k]);
    }
    if wd_on {
        compute_wet_masks(
            &mut ws.wet_t,
            &mut ws.wet_u,
            &mut ws.wet_v,
            eta,
            h,
            d,
            grid,
            &cfg.wetting_drying,
        );
        enforce_dry_face_velocities(
            u,
            v,
            h,
            &ws.wet_u,
            &ws.wet_v,
            grid,
            cfg.wetting_drying.h_dry,
        );
    }

    // Keep history synchronized
    ws.eta_old.copy_from_slice(eta);
    ws.h_old.copy_from_slice(h);
    ws.u_old.copy_from_slice(u);
    ws.v_old.copy_from_slice(v);
}
