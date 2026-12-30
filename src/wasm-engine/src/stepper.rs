//! Zero-allocation time integrators (`leapfrog_asselin` and `rk2_heun`) and solver workspace.
//!
//! Matches MATLAB `ComputeLeapfrog.m` & Python `ModelRunner._advance_timestep` to machine precision.

use crate::adi::{step_semi_implicit_adi, AdiWorkspace};
use crate::config::ScenarioConfig;
use crate::continuity::compute_continuity_rhs;
use crate::forcing_presets::{
    apply_geostrophic_inflow_obc, apply_periodic_ew_eta, apply_periodic_ew_uv,
    apply_periodic_ns_eta, apply_periodic_ns_uv, has_inflow_geostrophic, is_periodic_ew,
    is_periodic_ns, wind_stress_u_at, wind_stress_v_at,
};
use crate::fv_riemann::{step_fv_riemann, FvFluxScheme, FvWorkspace};
use crate::grid::Grid;
use crate::live_perturb::{apply_dye_emitters, MovingCyclone};
use crate::momentum::{compute_momentum_rhs, compute_wind_stress, step_velocities_conservative};
use crate::obc::{
    apply_eta_bc_per_side_for_cfg, apply_momentum_bc_per_side_for_cfg,
    apply_sponge_layers_for_cfg,
};
use crate::tracer::{compute_tracer_ft, compute_tracer_step_dt, update_running_velocity_average};
use crate::wetdry::{
    compute_continuity_rhs_wetdry, compute_wet_masks, enforce_dry_face_velocities,
};

/// Lazy-allocated biharmonic hyperviscosity scratch buffers.
#[derive(Debug, Clone)]
pub struct BiharmonicWorkspace {
    pub lap_u: Vec<f64>,
    pub lap_v: Vec<f64>,
}

impl BiharmonicWorkspace {
    pub fn new(grid: &Grid) -> Self {
        Self {
            lap_u: vec![0.0; grid.nu()],
            lap_v: vec![0.0; grid.nv()],
        }
    }

    pub fn heap_bytes(&self) -> usize {
        (self.lap_u.capacity() + self.lap_v.capacity()) * std::mem::size_of::<f64>()
    }
}

/// Lazy-allocated RK2/Heun predictor buffers.
#[derive(Debug, Clone)]
pub struct Rk2Workspace {
    pub rk_eta: Vec<f64>,
    pub rk_h: Vec<f64>,
    pub rk_u: Vec<f64>,
    pub rk_v: Vec<f64>,
}

impl Rk2Workspace {
    pub fn new(grid: &Grid) -> Self {
        Self {
            rk_eta: vec![0.0; grid.nt()],
            rk_h: vec![0.0; grid.nt()],
            rk_u: vec![0.0; grid.nu()],
            rk_v: vec![0.0; grid.nv()],
        }
    }

    pub fn heap_bytes(&self) -> usize {
        (self.rk_eta.capacity() + self.rk_h.capacity() + self.rk_u.capacity() + self.rk_v.capacity())
            * std::mem::size_of::<f64>()
    }
}

/// Lazy-allocated passive tracer advection/averaging workspace.
#[derive(Debug, Clone)]
pub struct TracerWorkspace {
    pub u_avg: Vec<f64>,
    pub v_avg: Vec<f64>,
    pub tr_stage: Vec<f64>,
    pub tr_rhs: Vec<f64>,
}

impl TracerWorkspace {
    pub fn new(grid: &Grid, u0: &[f64], v0: &[f64]) -> Self {
        let nt = grid.nt();
        Self {
            u_avg: u0.to_vec(),
            v_avg: v0.to_vec(),
            tr_stage: vec![0.0; nt],
            tr_rhs: vec![0.0; nt],
        }
    }

    pub fn heap_bytes(&self) -> usize {
        (self.u_avg.capacity()
            + self.v_avg.capacity()
            + self.tr_stage.capacity()
            + self.tr_rhs.capacity())
            * std::mem::size_of::<f64>()
    }
}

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

    // Wet-dry & tracer flux scratch
    pub flux_u: Vec<f64>,
    pub flux_v: Vec<f64>,
    pub drain_scale: Vec<f64>,
    pub wet_t: Vec<u8>,
    pub wet_u: Vec<u8>,
    pub wet_v: Vec<u8>,

    pub tracer_next_time: f64,

    // Lazy-allocated feature workspaces (zero RAM when disabled)
    pub biharm_ws: Option<BiharmonicWorkspace>,
    pub tracer_ws: Option<TracerWorkspace>,
    pub rk_ws: Option<Rk2Workspace>,
    pub fv_ws: Option<FvWorkspace>,
    pub adi_ws: Option<AdiWorkspace>,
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
            flux_u: vec![0.0; nu],
            flux_v: vec![0.0; nv],
            drain_scale: vec![1.0; nt],
            wet_t: grid.mask_t.clone(),
            wet_u: grid.mask_u.clone(),
            wet_v: grid.mask_v.clone(),
            tracer_next_time: 2.0 * dt,
            biharm_ws: None,
            tracer_ws: None,
            rk_ws: None,
            fv_ws: None,
            adi_ws: None,
        }
    }

    /// Construct workspace with lazy sub-workspaces pre-allocated only for active config features.
    pub fn new_for_config(
        grid: &Grid,
        eta0: &[f64],
        h0: &[f64],
        u0: &[f64],
        v0: &[f64],
        cfg: &ScenarioConfig,
    ) -> Self {
        let mut ws = Self::new(grid, eta0, h0, u0, v0, cfg.time.dt);
        if cfg.physics.viscosity.enabled
            && cfg.physics.viscosity.nu != 0.0
            && cfg.physics.viscosity.scheme.eq_ignore_ascii_case("biharmonic")
        {
            ws.biharm_ws = Some(BiharmonicWorkspace::new(grid));
        }
        if cfg.tracer.enabled {
            ws.tracer_ws = Some(TracerWorkspace::new(grid, u0, v0));
        }
        if cfg.time.integrator.eq_ignore_ascii_case("rk2_heun") {
            ws.rk_ws = Some(Rk2Workspace::new(grid));
        } else if cfg.time.integrator.eq_ignore_ascii_case("semi_implicit_adi") {
            ws.adi_ws = Some(AdiWorkspace::new(grid));
        } else if cfg.time.integrator.eq_ignore_ascii_case("fv_hll")
            || cfg.time.integrator.eq_ignore_ascii_case("fv_rusanov")
        {
            ws.fv_ws = Some(FvWorkspace::new(grid));
        }
        ws
    }

    /// Approximate heap bytes owned by `SolverWorkspace` (including active lazy sub-workspaces).
    pub fn heap_bytes(&self) -> usize {
        use std::mem::size_of;
        let f64_bytes = (self.eta_old.capacity()
            + self.eta_new.capacity()
            + self.h_old.capacity()
            + self.h_new.capacity()
            + self.u_old.capacity()
            + self.u_new.capacity()
            + self.v_old.capacity()
            + self.v_new.capacity()
            + self.rhs_eta.capacity()
            + self.rhs_u.capacity()
            + self.rhs_v.capacity()
            + self.flux_u.capacity()
            + self.flux_v.capacity()
            + self.drain_scale.capacity())
            * size_of::<f64>();
        let u8_bytes = (self.wet_t.capacity() + self.wet_u.capacity() + self.wet_v.capacity())
            * size_of::<u8>();
        let lazy_bytes = self.biharm_ws.as_ref().map(|w| w.heap_bytes()).unwrap_or(0)
            + self.tracer_ws.as_ref().map(|w| w.heap_bytes()).unwrap_or(0)
            + self.rk_ws.as_ref().map(|w| w.heap_bytes()).unwrap_or(0)
            + self.fv_ws.as_ref().map(|w| w.heap_bytes()).unwrap_or(0)
            + self.adi_ws.as_ref().map(|w| w.heap_bytes()).unwrap_or(0);
        f64_bytes + u8_bytes + lazy_bytes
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
        if let Some(ref mut tw) = self.tracer_ws {
            tw.u_avg.copy_from_slice(u);
            tw.v_avg.copy_from_slice(v);
        }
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
    step_once_with_cyclone(
        eta,
        h,
        u,
        v,
        d,
        tracer,
        ws,
        grid,
        cfg,
        step_count,
        sim_time,
        tracer_steps,
        None,
    )
}

/// Wave 4 extension of `step_once` supporting optional live moving cyclone forcing
/// and continuous passive-tracer dye emitters.
#[allow(clippy::too_many_arguments)]
pub fn step_once_with_cyclone(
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
    mut cyclone: Option<&mut MovingCyclone>,
) -> bool {
    let dt = cfg.time.dt;
    let t_next = *sim_time + dt;
    let cyc_ref = cyclone.as_deref();

    if cfg.time.integrator.eq_ignore_ascii_case("fv_hll") {
        let fv_ws = ws.fv_ws.get_or_insert_with(|| FvWorkspace::new(grid));
        if !step_fv_riemann(eta, h, u, v, d, grid, cfg, fv_ws, FvFluxScheme::Hll, *sim_time) {
            return false;
        }
    } else if cfg.time.integrator.eq_ignore_ascii_case("fv_rusanov") {
        let fv_ws = ws.fv_ws.get_or_insert_with(|| FvWorkspace::new(grid));
        if !step_fv_riemann(eta, h, u, v, d, grid, cfg, fv_ws, FvFluxScheme::Rusanov, *sim_time) {
            return false;
        }
    } else if cfg.time.integrator.eq_ignore_ascii_case("semi_implicit_adi") {
        let mut adi_ws = ws.adi_ws.take().unwrap_or_else(|| AdiWorkspace::new(grid));
        let mut biharm_ws = if cfg.physics.viscosity.enabled
            && cfg.physics.viscosity.nu != 0.0
            && cfg.physics.viscosity.scheme.eq_ignore_ascii_case("biharmonic")
        {
            Some(ws.biharm_ws.take().unwrap_or_else(|| BiharmonicWorkspace::new(grid)))
        } else {
            None
        };
        let (lu_opt, lv_opt) = match biharm_ws.as_mut() {
            Some(bw) => (Some(bw.lap_u.as_mut_slice()), Some(bw.lap_v.as_mut_slice())),
            None => (None, None),
        };
        let ok = step_semi_implicit_adi(
            eta,
            h,
            u,
            v,
            d,
            &mut adi_ws,
            &mut ws.rhs_u,
            &mut ws.rhs_v,
            lu_opt,
            lv_opt,
            &mut ws.wet_t,
            &mut ws.wet_u,
            &mut ws.wet_v,
            grid,
            cfg,
            dt,
            t_next,
            cyc_ref,
        );
        ws.adi_ws = Some(adi_ws);
        if let Some(bw) = biharm_ws {
            ws.biharm_ws = Some(bw);
        }
        if !ok {
            return false;
        }
        ws.eta_old.copy_from_slice(eta);
        ws.h_old.copy_from_slice(h);
        ws.u_old.copy_from_slice(u);
        ws.v_old.copy_from_slice(v);
    } else if cfg.time.integrator.eq_ignore_ascii_case("ho_2d_rk4")
        || cfg.time.integrator.eq_ignore_ascii_case("ho_2d_o4")
    {
        let max_order = if cfg.time.integrator.eq_ignore_ascii_case("ho_2d_o4") {
            4
        } else {
            6
        };
        let adv_recipe = crate::advection_2d::AdvectionRecipe::from_scheme_str(
            &cfg.physics.advection.scheme,
            false,
        )
        .unwrap_or(crate::advection_2d::AdvectionRecipe::U5_2d { limited: false });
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
            (
                ws.wet_t.as_slice(),
                ws.wet_u.as_slice(),
                ws.wet_v.as_slice(),
            )
        } else {
            (
                grid.mask_t.as_slice(),
                grid.mask_u.as_slice(),
                grid.mask_v.as_slice(),
            )
        };
        crate::high_order_2d::step_swe_ho2d_rk4(
            eta,
            h,
            u,
            v,
            d,
            mt,
            mu,
            mv,
            grid,
            &cfg.physics,
            is_periodic_ew(cfg),
            is_periodic_ns(cfg),
            max_order,
            adv_recipe,
            dt,
        );
        ws.eta_old.copy_from_slice(eta);
        ws.h_old.copy_from_slice(h);
        ws.u_old.copy_from_slice(u);
        ws.v_old.copy_from_slice(v);
    } else if cfg.time.integrator.eq_ignore_ascii_case("rk2_heun") {
        advance_rk2_heun(eta, h, u, v, d, ws, grid, cfg, dt, t_next, cyc_ref);
    } else {
        advance_leapfrog_asselin(eta, h, u, v, d, ws, grid, cfg, *step_count == 0, t_next, cyc_ref);
    }

    if let Some(cyc) = cyclone.as_deref_mut() {
        cyc.advance(dt, grid);
    }

    *sim_time += dt;
    *step_count += 1;

    // Tracer transport & mixing:
    // - Legacy MATLAB `adaptive_dttr: true`: exact `model_runner.py:135-136` adaptive cadence + `(u_avg, v_avg)`
    // - Interactive default `adaptive_dttr: false`: smooth per-`dt` conservative advection-diffusion with instantaneous `(u, v)`
    if cfg.tracer.enabled {
        let mut tw = ws
            .tracer_ws
            .take()
            .unwrap_or_else(|| TracerWorkspace::new(grid, u, v));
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

        if !cfg.dye_emitters.is_empty() {
            apply_dye_emitters(tracer, mt, grid, &cfg.dye_emitters);
        }
        if is_periodic_ew(cfg) {
            apply_periodic_ew_eta(tracer, grid);
        }
        if is_periodic_ns(cfg) {
            apply_periodic_ns_eta(tracer, grid);
        }
        if !cfg.river_discharges.is_empty() {
            crate::discharges::apply_discharge_tracer_mixing(
                tracer,
                h,
                grid,
                &cfg.river_discharges,
                *sim_time - 0.5 * dt,
                dt,
            );
        }

        if cfg.tracer.adaptive_dttr {
            if *sim_time >= ws.tracer_next_time {
                let use_avg = cfg.boundary_conditions.is_matlab_mode();
                let (u_tr, v_tr) = if use_avg {
                    (&tw.u_avg[..], &tw.v_avg[..])
                } else {
                    (&u[..], &v[..])
                };
                let dttr = compute_tracer_ft(
                    tracer,
                    &mut tw.tr_rhs,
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
                &mut tw.tr_stage,
                &mut tw.tr_rhs,
                &mut ws.flux_u,
                &mut ws.flux_v,
                h,
                u,
                v,
                mt,
                mu,
                mv,
                cfg.tracer.diffusivity_k,
                &cfg.tracer.advection_scheme,
                dt,
                grid,
            );
            *tracer_steps += 1;
        }

        if !cfg.dye_emitters.is_empty() {
            apply_dye_emitters(tracer, mt, grid, &cfg.dye_emitters);
        }
        if is_periodic_ew(cfg) {
            apply_periodic_ew_eta(tracer, grid);
        }
        if is_periodic_ns(cfg) {
            apply_periodic_ns_eta(tracer, grid);
        }
        ws.tracer_ws = Some(tw);
    }

    // Running time-averaged velocity (updated AFTER tracer step, matching model_runner.py)
    if let Some(ref mut tw) = ws.tracer_ws {
        update_running_velocity_average(&mut tw.u_avg, &mut tw.v_avg, u, v, *step_count);
    }

    // Check numerical stability (no NaN / Inf)
    eta.iter().all(|x| x.is_finite())
        && u.iter().all(|x| x.is_finite())
        && v.iter().all(|x| x.is_finite())
}

/// Apply Wave 4 spatial wind stress (`B1`), Wave 5B time-varying wind (`atmosphere_series`),
/// and active moving Holland cyclone forcing (`B3`) onto momentum RHS buffers
/// without altering canonical v1 uniform-wind parity.
#[allow(clippy::too_many_arguments)]
fn apply_wave4_momentum_forcing(
    rhs_u: &mut [f64],
    rhs_v: &mut [f64],
    h: &[f64],
    face_mask_u: &[u8],
    face_mask_v: &[u8],
    grid: &Grid,
    cfg: &ScenarioConfig,
    t_eval: f64,
    cyclone: Option<&MovingCyclone>,
) {
    let ny = grid.ny;
    let nx = grid.nx;

    // 1. Spatial wind pattern (B1: single_gyre_cosine, double_gyre_sinusoidal, zonal_channel_jet)
    let mut replaced_with_spatial = false;
    if cfg.physics.wind.enabled {
        if let Some(ref wp) = cfg.wind_pattern {
            let kind = wp.kind.to_ascii_lowercase();
            if !kind.is_empty() && kind != "uniform" {
                replaced_with_spatial = true;
                // Remove any uniform wind added by `compute_momentum_rhs` before applying spatial curl
                let (unif_u, unif_v) = compute_wind_stress(
                    cfg.physics.wind.u_wind,
                    cfg.physics.wind.v_wind,
                    cfg.physics.rho0,
                    cfg.physics.wind.rho_air,
                    &cfg.physics.wind.scheme,
                );
                for j in 0..ny {
                    for i in 0..=nx {
                        let iu = grid.idx_u(j, i);
                        let m = face_mask_u[iu] as f64;
                        if m != 0.0 {
                            rhs_u[iu] += m * (wind_stress_u_at(j, i, grid, cfg) - unif_u);
                        }
                    }
                }
                for j in 0..=ny {
                    for i in 0..nx {
                        let iv = grid.idx_v(j, i);
                        let m = face_mask_v[iv] as f64;
                        if m != 0.0 {
                            rhs_v[iv] += m * (wind_stress_v_at(j, i, grid, cfg) - unif_v);
                        }
                    }
                }
            }
        }
    }

    // 1b. Wave 5B time-varying atmospheric wind series (if present and no spatial curl active)
    if !replaced_with_spatial {
        if let Some((atm_u, atm_v)) = crate::atmosphere::compute_series_wind_stress(cfg, t_eval) {
            let (base_u, base_v) = if cfg.physics.wind.enabled {
                compute_wind_stress(
                    cfg.physics.wind.u_wind,
                    cfg.physics.wind.v_wind,
                    cfg.physics.rho0,
                    cfg.physics.wind.rho_air,
                    &cfg.physics.wind.scheme,
                )
            } else {
                (0.0, 0.0)
            };
            let du = atm_u - base_u;
            let dv = atm_v - base_v;
            if du != 0.0 {
                for j in 0..ny {
                    for i in 1..nx {
                        let iu = grid.idx_u(j, i);
                        if face_mask_u[iu] != 0 {
                            rhs_u[iu] += du;
                        }
                    }
                }
            }
            if dv != 0.0 {
                for j in 1..ny {
                    for i in 0..nx {
                        let iv = grid.idx_v(j, i);
                        if face_mask_v[iv] != 0 {
                            rhs_v[iv] += dv;
                        }
                    }
                }
            }
        }
    }

    // 2. Live moving tropical cyclone (B3: Holland wind stress + inverted-barometer pressure gradient)
    if let Some(cyc) = cyclone {
        if cyc.active {
            let rho0 = cfg.physics.rho0.max(1.0);
            let inv_rho0 = 1.0 / rho0;
            let rho_air = cfg.physics.wind.rho_air;
            for j in 0..ny {
                let y_u = grid.y_origin + (j as f64 + 0.5) * grid.dy;
                for i in 1..nx {
                    let iu = grid.idx_u(j, i);
                    let m = face_mask_u[iu] as f64;
                    if m != 0.0 {
                        let x_u = grid.x_origin + (i as f64) * grid.dx;
                        let h_u = 0.5 * (h[grid.idx_t(j, i)] + h[grid.idx_t(j, i - 1)]);
                        let (tx, _) = cyc.wind_stress_uv_at(x_u, y_u, rho_air);
                        let pg_x = cyc.pressure_grad_x_at(x_u, y_u, rho0);
                        rhs_u[iu] += m * (tx * inv_rho0 + h_u * pg_x);
                    }
                }
            }
            for j in 1..ny {
                let y_v = grid.y_origin + (j as f64) * grid.dy;
                for i in 0..nx {
                    let iv = grid.idx_v(j, i);
                    let m = face_mask_v[iv] as f64;
                    if m != 0.0 {
                        let x_v = grid.x_origin + (i as f64 + 0.5) * grid.dx;
                        let h_v = 0.5 * (h[grid.idx_t(j, i)] + h[grid.idx_t(j - 1, i)]);
                        let (_, ty) = cyc.wind_stress_uv_at(x_v, y_v, rho_air);
                        let pg_y = cyc.pressure_grad_y_at(x_v, y_v, rho0);
                        rhs_v[iv] += m * (ty * inv_rho0 + h_v * pg_y);
                    }
                }
            }
        }
    }
}

/// Apply Wave 4 `periodic` E-W channel wrap and `inflow_geostrophic` OBCs when configured.
fn apply_wave4_obcs(
    eta: &mut [f64],
    u: &mut [f64],
    v: &mut [f64],
    h: &mut [f64],
    d: &[f64],
    grid: &Grid,
    cfg: &ScenarioConfig,
) {
    let mut touched = false;
    if is_periodic_ew(cfg) {
        apply_periodic_ew_eta(eta, grid);
        apply_periodic_ew_uv(u, v, grid);
        touched = true;
    }
    if is_periodic_ns(cfg) {
        apply_periodic_ns_eta(eta, grid);
        apply_periodic_ns_uv(u, v, grid);
        touched = true;
    }
    if has_inflow_geostrophic(cfg) {
        apply_geostrophic_inflow_obc(eta, u, v, d, grid, cfg);
        touched = true;
    }
    if touched {
        for k in 0..grid.nt() {
            h[k] = eta[k] + d[k];
        }
    }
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
    first_step: bool,
    t_next: f64,
    cyclone: Option<&MovingCyclone>,
) {
    let dt = cfg.time.dt;
    let (step_span, alpha) = cfg.time.leapfrog_parameters(first_step);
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
            step_span,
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
    if !cfg.river_discharges.is_empty() {
        crate::discharges::add_discharge_continuity_rhs(
            &mut ws.rhs_eta,
            grid,
            &cfg.river_discharges,
            t_next - dt,
        );
    }

    for k in 0..nt {
        let e_new = ws.eta_old[k] + step_span * ws.rhs_eta[k];
        ws.eta_new[k] = e_new;
        ws.h_new[k] = e_new + d[k];
    }

    // 2. Momentum RHS & conservative velocity update
    let (fmu, fmv): (&[u8], &[u8]) = if wd_on {
        (&ws.wet_u[..], &ws.wet_v[..])
    } else {
        (&grid.mask_u[..], &grid.mask_v[..])
    };

    let mut biharm_ws = if cfg.physics.viscosity.enabled
        && cfg.physics.viscosity.nu != 0.0
        && cfg.physics.viscosity.scheme.eq_ignore_ascii_case("biharmonic")
    {
        Some(ws.biharm_ws.take().unwrap_or_else(|| BiharmonicWorkspace::new(grid)))
    } else {
        None
    };
    {
        let (lap_u, lap_v): (&mut [f64], &mut [f64]) = match biharm_ws.as_mut() {
            Some(bw) => (&mut bw.lap_u, &mut bw.lap_v),
            None => (&mut [], &mut []),
        };
        compute_momentum_rhs(
            &mut ws.rhs_u,
            &mut ws.rhs_v,
            lap_u,
            lap_v,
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
    }
    if let Some(bw) = biharm_ws {
        ws.biharm_ws = Some(bw);
    }
    apply_wave4_momentum_forcing(
        &mut ws.rhs_u,
        &mut ws.rhs_v,
        h,
        fmu,
        fmv,
        grid,
        cfg,
        t_next - dt,
        cyclone,
    );

    if cfg.physics.boussinesq_dispersion {
        apply_boussinesq_dispersion_tridiag(&mut ws.rhs_u, &mut ws.rhs_v, h, fmu, fmv, grid);
    }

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
        step_span,
        grid,
        &cfg.physics,
        wd_on,
        cfg.wetting_drying.drag_ramp_depth,
        cfg.wetting_drying.h_min,
    );

    // 3. Per-side BCs in exact MATLAB ComputeOB_U order:
    //    (a) eta BC -> (b) refresh H_new = eta_new + d (unmasked) -> (c) momentum BC -> (d) sponge
    apply_eta_bc_per_side_for_cfg(
        &mut ws.eta_new,
        &ws.eta_old,
        &ws.h_old,
        grid,
        cfg,
        cfg.physics.gravity,
        step_span,
        t_next,
    );
    for k in 0..nt {
        ws.h_new[k] = ws.eta_new[k] + d[k];
    }
    apply_momentum_bc_per_side_for_cfg(
        &mut ws.u_new,
        &mut ws.v_new,
        &ws.u_old,
        &ws.v_old,
        &ws.eta_new,
        &ws.h_old,
        &ws.h_new,
        grid,
        cfg,
        cfg.physics.gravity,
        step_span,
        t_next,
    );
    apply_sponge_layers_for_cfg(
        &mut ws.eta_new,
        &mut ws.u_new,
        &mut ws.v_new,
        grid,
        cfg,
        t_next,
    );
    for k in 0..nt {
        ws.h_new[k] = ws.eta_new[k] + d[k];
    }
    apply_wave4_obcs(
        &mut ws.eta_new,
        &mut ws.u_new,
        &mut ws.v_new,
        &mut ws.h_new,
        d,
        grid,
        cfg,
    );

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
    cyclone: Option<&MovingCyclone>,
) {
    let wd_on = cfg.wetting_drying.enabled;
    let nt = grid.nt();
    let nu_len = grid.nu();
    let nv_len = grid.nv();
    let mut rk = ws.rk_ws.take().unwrap_or_else(|| Rk2Workspace::new(grid));
    let mut biharm_ws = if cfg.physics.viscosity.enabled
        && cfg.physics.viscosity.nu != 0.0
        && cfg.physics.viscosity.scheme.eq_ignore_ascii_case("biharmonic")
    {
        Some(ws.biharm_ws.take().unwrap_or_else(|| BiharmonicWorkspace::new(grid)))
    } else {
        None
    };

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
    if !cfg.river_discharges.is_empty() {
        crate::discharges::add_discharge_continuity_rhs(
            &mut ws.rhs_eta,
            grid,
            &cfg.river_discharges,
            t_next - dt,
        );
    }
    for k in 0..nt {
        rk.rk_eta[k] = eta[k] + dt * ws.rhs_eta[k];
        rk.rk_h[k] = rk.rk_eta[k] + d[k];
    }

    let (fmu1, fmv1): (&[u8], &[u8]) = if wd_on {
        (&ws.wet_u[..], &ws.wet_v[..])
    } else {
        (&grid.mask_u[..], &grid.mask_v[..])
    };
    {
        let (lap_u, lap_v): (&mut [f64], &mut [f64]) = match biharm_ws.as_mut() {
            Some(bw) => (&mut bw.lap_u, &mut bw.lap_v),
            None => (&mut [], &mut []),
        };
        compute_momentum_rhs(
            &mut ws.rhs_u,
            &mut ws.rhs_v,
            lap_u,
            lap_v,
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
    }
    apply_wave4_momentum_forcing(
        &mut ws.rhs_u,
        &mut ws.rhs_v,
        h,
        fmu1,
        fmv1,
        grid,
        cfg,
        t_next - dt,
        cyclone,
    );
    if cfg.physics.boussinesq_dispersion {
        apply_boussinesq_dispersion_tridiag(&mut ws.rhs_u, &mut ws.rhs_v, h, fmu1, fmv1, grid);
    }
    step_velocities_conservative(
        &mut rk.rk_u,
        &mut rk.rk_v,
        u,
        v,
        u,
        v,
        &ws.rhs_u,
        &ws.rhs_v,
        h,
        &rk.rk_h,
        fmu1,
        fmv1,
        dt,
        grid,
        &cfg.physics,
        wd_on,
        cfg.wetting_drying.drag_ramp_depth,
        cfg.wetting_drying.h_min,
    );
    apply_eta_bc_per_side_for_cfg(
        &mut rk.rk_eta,
        eta,
        h,
        grid,
        cfg,
        cfg.physics.gravity,
        dt,
        t_next,
    );
    for k in 0..nt {
        rk.rk_h[k] = rk.rk_eta[k] + d[k];
    }
    apply_momentum_bc_per_side_for_cfg(
        &mut rk.rk_u,
        &mut rk.rk_v,
        u,
        v,
        &rk.rk_eta,
        h,
        &rk.rk_h,
        grid,
        cfg,
        cfg.physics.gravity,
        dt,
        t_next,
    );
    apply_sponge_layers_for_cfg(
        &mut rk.rk_eta,
        &mut rk.rk_u,
        &mut rk.rk_v,
        grid,
        cfg,
        t_next,
    );
    for k in 0..nt {
        rk.rk_h[k] = rk.rk_eta[k] + d[k];
    }
    apply_wave4_obcs(
        &mut rk.rk_eta,
        &mut rk.rk_u,
        &mut rk.rk_v,
        &mut rk.rk_h,
        d,
        grid,
        cfg,
    );
    if wd_on {
        compute_wet_masks(
            &mut ws.wet_t,
            &mut ws.wet_u,
            &mut ws.wet_v,
            &rk.rk_eta,
            &rk.rk_h,
            d,
            grid,
            &cfg.wetting_drying,
        );
        enforce_dry_face_velocities(
            &mut rk.rk_u,
            &mut rk.rk_v,
            &rk.rk_h,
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
            &rk.rk_h,
            &rk.rk_h,
            &rk.rk_u,
            &rk.rk_v,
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
            &rk.rk_h,
            &rk.rk_u,
            &rk.rk_v,
            grid,
            &cfg.boundary_conditions,
        );
    }
    if !cfg.river_discharges.is_empty() {
        crate::discharges::add_discharge_continuity_rhs(
            &mut ws.rhs_eta,
            grid,
            &cfg.river_discharges,
            t_next,
        );
    }
    for k in 0..nt {
        ws.eta_new[k] = rk.rk_eta[k] + dt * ws.rhs_eta[k];
        ws.h_new[k] = ws.eta_new[k] + d[k];
    }

    let (fmu2, fmv2): (&[u8], &[u8]) = if wd_on {
        (&ws.wet_u[..], &ws.wet_v[..])
    } else {
        (&grid.mask_u[..], &grid.mask_v[..])
    };
    {
        let (lap_u, lap_v): (&mut [f64], &mut [f64]) = match biharm_ws.as_mut() {
            Some(bw) => (&mut bw.lap_u, &mut bw.lap_v),
            None => (&mut [], &mut []),
        };
        compute_momentum_rhs(
            &mut ws.rhs_u,
            &mut ws.rhs_v,
            lap_u,
            lap_v,
            &rk.rk_eta,
            &rk.rk_h,
            &rk.rk_u,
            &rk.rk_v,
            &rk.rk_h,
            &rk.rk_u,
            &rk.rk_v,
            fmu2,
            fmv2,
            grid,
            &cfg.physics,
        );
    }
    apply_wave4_momentum_forcing(
        &mut ws.rhs_u,
        &mut ws.rhs_v,
        &rk.rk_h,
        fmu2,
        fmv2,
        grid,
        cfg,
        t_next,
        cyclone,
    );
    if cfg.physics.boussinesq_dispersion {
        apply_boussinesq_dispersion_tridiag(&mut ws.rhs_u, &mut ws.rhs_v, &rk.rk_h, fmu2, fmv2, grid);
    }
    step_velocities_conservative(
        &mut ws.u_new,
        &mut ws.v_new,
        &rk.rk_u,
        &rk.rk_v,
        &rk.rk_u,
        &rk.rk_v,
        &ws.rhs_u,
        &ws.rhs_v,
        &rk.rk_h,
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
    apply_eta_bc_per_side_for_cfg(
        &mut ws.eta_new,
        &rk.rk_eta,
        &rk.rk_h,
        grid,
        cfg,
        cfg.physics.gravity,
        dt,
        t_next,
    );
    for k in 0..nt {
        ws.h_new[k] = ws.eta_new[k] + d[k];
    }
    apply_momentum_bc_per_side_for_cfg(
        &mut ws.u_new,
        &mut ws.v_new,
        &rk.rk_u,
        &rk.rk_v,
        &ws.eta_new,
        &rk.rk_h,
        &ws.h_new,
        grid,
        cfg,
        cfg.physics.gravity,
        dt,
        t_next,
    );
    apply_sponge_layers_for_cfg(
        &mut ws.eta_new,
        &mut ws.u_new,
        &mut ws.v_new,
        grid,
        cfg,
        t_next,
    );
    apply_wave4_obcs(
        &mut ws.eta_new,
        &mut ws.u_new,
        &mut ws.v_new,
        &mut ws.h_new,
        d,
        grid,
        cfg,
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
    ws.rk_ws = Some(rk);
    if let Some(bw) = biharm_ws {
        ws.biharm_ws = Some(bw);
    }
}

/// Peregrine (1967) weakly non-hydrostatic Boussinesq dispersive momentum filter:
/// solves the strictly SPD tridiagonal elliptic system
/// `(1 - (H_u^2 / 3) d^2/dx^2) RHS_u* = RHS_u` along each zonal U-row, and
/// `(1 - (H_v^2 / 3) d^2/dy^2) RHS_v* = RHS_v` along each meridional V-column.
///
/// Matches exact linear Stokes/Airy dispersion `omega^2 = g H k^2 / (1 + (kH)^2 / 3)`
/// to O((kH)^4), balancing nonlinear shallow-water steepening into shape-preserving KdV
/// solitary waves and undular bores.
fn apply_boussinesq_dispersion_tridiag(
    rhs_u: &mut [f64],
    rhs_v: &mut [f64],
    h: &[f64],
    mask_u: &[u8],
    mask_v: &[u8],
    grid: &Grid,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    let max_n = (nx + 1).max(ny + 1);
    if max_n < 3 {
        return;
    }
    let mut c_prime = vec![0.0_f64; max_n];
    let mut d_prime = vec![0.0_f64; max_n];
    let inv_3dx2 = 1.0 / (3.0 * grid.dx * grid.dx);
    let inv_3dy2 = 1.0 / (3.0 * grid.dy * grid.dy);

    // 1. Zonal U-rows: i in 0..=nx
    let nu_row = nx + 1;
    for j in 0..ny {
        let mut prev_c = 0.0;
        let mut prev_d = 0.0;
        for i in 0..nu_row {
            let iu = grid.idx_u(j, i);
            let active = mask_u[iu] != 0 && i > 0 && i < nx;
            let (a, b, c, r) = if active {
                let hu = (0.5 * (h[grid.idx_t(j, i - 1)] + h[grid.idx_t(j, i)])).max(0.0);
                let alpha = (hu * hu * inv_3dx2).min(12.0);
                let left_open = i > 1 && mask_u[grid.idx_u(j, i - 1)] != 0;
                let right_open = i + 1 < nx && mask_u[grid.idx_u(j, i + 1)] != 0;
                let a_i = if left_open { -alpha } else { 0.0 };
                let c_i = if right_open { -alpha } else { 0.0 };
                let b_i = 1.0 - a_i - c_i;
                (a_i, b_i, c_i, rhs_u[iu])
            } else {
                (0.0, 1.0, 0.0, rhs_u[iu])
            };
            if i == 0 {
                let inv_b = 1.0 / b.max(1.0e-12);
                prev_c = c * inv_b;
                prev_d = r * inv_b;
            } else {
                let denom = (b - a * prev_c).max(1.0e-12);
                prev_c = c / denom;
                prev_d = (r - a * prev_d) / denom;
            }
            c_prime[i] = prev_c;
            d_prime[i] = prev_d;
        }
        let mut next_x = d_prime[nu_row - 1];
        rhs_u[grid.idx_u(j, nu_row - 1)] = next_x;
        for i in (0..(nu_row - 1)).rev() {
            next_x = d_prime[i] - c_prime[i] * next_x;
            rhs_u[grid.idx_u(j, i)] = next_x;
        }
    }

    // 2. Meridional V-columns: j in 0..=ny
    let nv_col = ny + 1;
    for i in 0..nx {
        let mut prev_c = 0.0;
        let mut prev_d = 0.0;
        for j in 0..nv_col {
            let iv = grid.idx_v(j, i);
            let active = mask_v[iv] != 0 && j > 0 && j < ny;
            let (a, b, c, r) = if active {
                let hv = (0.5 * (h[grid.idx_t(j - 1, i)] + h[grid.idx_t(j, i)])).max(0.0);
                let beta = (hv * hv * inv_3dy2).min(12.0);
                let s_open = j > 1 && mask_v[grid.idx_v(j - 1, i)] != 0;
                let n_open = j + 1 < ny && mask_v[grid.idx_v(j + 1, i)] != 0;
                let a_j = if s_open { -beta } else { 0.0 };
                let c_j = if n_open { -beta } else { 0.0 };
                let b_j = 1.0 - a_j - c_j;
                (a_j, b_j, c_j, rhs_v[iv])
            } else {
                (0.0, 1.0, 0.0, rhs_v[iv])
            };
            if j == 0 {
                let inv_b = 1.0 / b.max(1.0e-12);
                prev_c = c * inv_b;
                prev_d = r * inv_b;
            } else {
                let denom = (b - a * prev_c).max(1.0e-12);
                prev_c = c / denom;
                prev_d = (r - a * prev_d) / denom;
            }
            c_prime[j] = prev_c;
            d_prime[j] = prev_d;
        }
        let mut next_x = d_prime[nv_col - 1];
        rhs_v[grid.idx_v(nv_col - 1, i)] = next_x;
        for j in (0..(nv_col - 1)).rev() {
            next_x = d_prime[j] - c_prime[j] * next_x;
            rhs_v[grid.idx_v(j, i)] = next_x;
        }
    }
}
