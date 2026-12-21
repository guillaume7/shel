//! SHEL v5.1 — Inverse GFD, Data Assimilation (EnKF) & Exact Discrete Adjoint Studio.
//!
//! Exposes a standalone `#[wasm_bindgen]` `DataAssimilationLab` handle so normal `ShelEngine`
//! simulations incur zero overhead while enabling:
//! - Live Serial EnKF with Gaspari–Cohn localization, multiplicative inflation, virtual buoys & satellite swaths
//! - Exact Discrete Adjoint Coastal Surge Sensitivity (`d eta(x*, y*, T) / d eta_0`)
//! - Exact Discrete Adjoint Backward Pollutant Source Inversion (`d C(x*, y*, T) / d C_0`)

pub mod adjoint;
pub mod enkf;
pub mod fourdvar;
pub mod planetary_enkf;

#[cfg(test)]
mod tests;

use wasm_bindgen::prelude::*;

use crate::assimilation::adjoint::{
    swe_adjoint_step, tracer_adjoint_step, tracer_forward_step, verify_swe_adjoint_dot_product,
    AdjointSummary,
};
use crate::assimilation::enkf::{EnkfConfig, EnkfSystem, ObsSite, ObsVariable};
use crate::assimilation::fourdvar::FourDVarSystem;
use crate::assimilation::planetary_enkf::PlanetaryEnkfSystem;
use crate::config::ScenarioConfig;

/// Standalone WASM controller for the Inverse GFD & Data Assimilation Studio.
#[wasm_bindgen]
pub struct DataAssimilationLab {
    sys: EnkfSystem,
    /// Latest backward adjoint sensitivity map (`len = nx * ny`).
    adjoint_field: Vec<f64>,
    /// Forward tracer plume field used in source-inversion mode (`len = nx * ny`).
    source_forward_plume: Vec<f64>,
    /// Real-time 4D-Var variational inversion system (lazily initialized).
    fourdvar: Option<FourDVarSystem>,
    /// Real-time Planetary Globe EnKF system (lazily initialized).
    planetary_enkf: Option<PlanetaryEnkfSystem>,
    f32_scratch: Vec<f32>,
}

#[wasm_bindgen]
impl DataAssimilationLab {
    #[wasm_bindgen(constructor)]
    pub fn new(scenario_json: &str, enkf_json: &str) -> Result<DataAssimilationLab, JsValue> {
        let scenario: ScenarioConfig = serde_json::from_str(scenario_json)
            .map_err(|e| JsValue::from_str(&format!("Invalid ScenarioConfig JSON: {e}")))?;
        let enkf_cfg: EnkfConfig = if enkf_json.trim().is_empty() {
            EnkfConfig::default()
        } else {
            serde_json::from_str(enkf_json)
                .map_err(|e| JsValue::from_str(&format!("Invalid EnkfConfig JSON: {e}")))?
        };
        let sys = EnkfSystem::new(&scenario, enkf_cfg);
        let nt = sys.nx * sys.ny;
        Ok(Self {
            sys,
            adjoint_field: vec![0.0; nt],
            source_forward_plume: vec![0.0; nt],
            fourdvar: None,
            planetary_enkf: None,
            f32_scratch: vec![0.0; nt],
        })
    }

    pub fn nx(&self) -> usize {
        self.sys.nx
    }

    pub fn ny(&self) -> usize {
        self.sys.ny
    }

    pub fn step_n(&mut self, n_steps: u32) -> bool {
        self.sys.step_n(n_steps)
    }

    pub fn assimilate_now(&mut self) {
        self.sys.assimilate_now();
    }

    pub fn set_obs_sites_json(&mut self, json: &str) -> Result<(), JsValue> {
        let sites: Vec<ObsSite> = serde_json::from_str(json)
            .map_err(|e| JsValue::from_str(&format!("Invalid ObsSite[] JSON: {e}")))?;
        self.sys.obs_sites = sites;
        Ok(())
    }

    pub fn obs_sites_json(&self) -> String {
        serde_json::to_string(&self.sys.obs_sites).unwrap_or_else(|_| "[]".to_string())
    }

    pub fn update_enkf_params(
        &mut self,
        obs_sigma: f64,
        loc_radius_cells: f64,
        inflation: f64,
        satellite_swath: bool,
    ) {
        self.sys.cfg.obs_sigma = obs_sigma.max(1e-4);
        self.sys.cfg.loc_radius_cells = loc_radius_cells.clamp(2.0, 64.0);
        self.sys.cfg.inflation = inflation.clamp(1.0, 1.35);
        self.sys.cfg.satellite_swath = satellite_swath;
    }

    pub fn telemetry_json(&self) -> String {
        serde_json::to_string(&self.sys.telemetry()).unwrap_or_else(|_| "{}".to_string())
    }

    /// Run exact backward discrete adjoint of linearized SWE from target harbor `(target_ix, target_iy)`
    /// over `n_steps` to compute `d(eta(target, T)) / d(eta_0(x, y))`.
    pub fn run_surge_adjoint_json(&mut self, target_ix: usize, target_iy: usize, n_steps: u32) -> String {
        let nx = self.sys.nx;
        let ny = self.sys.ny;
        let ix = target_ix.min(nx - 1);
        let iy = target_iy.min(ny - 1);
        let steps = (n_steps as usize).clamp(1, 400);

        let grid = self.sys.truth.grid_ref();
        let d = self.sys.truth.d_slice();
        let g = self.sys.truth.cfg_ref().physics.gravity;
        let dt = self.sys.truth.cfg_ref().time.dt;
        let r_drag = 1.0e-5;

        let mut adj_eta = vec![0.0; grid.nt()];
        let mut adj_u = vec![0.0; grid.nu()];
        let mut adj_v = vec![0.0; grid.nv()];
        adj_eta[grid.idx_t(iy, ix)] = 1.0;

        for _ in 0..steps {
            swe_adjoint_step(&mut adj_eta, &mut adj_u, &mut adj_v, d, grid, g, r_drag, dt);
        }

        let mut peak_ix = ix;
        let mut peak_iy = iy;
        let mut peak_val = 0.0_f64;
        for j in 0..ny {
            for i in 0..nx {
                let v = adj_eta[j * nx + i];
                if v.abs() > peak_val.abs() {
                    peak_val = v;
                    peak_ix = i;
                    peak_iy = j;
                }
            }
        }
        self.adjoint_field = adj_eta;

        // Verify exact machine-precision dot-product identity (5-step check)
        let dot_err = verify_swe_adjoint_dot_product(d, grid, g, r_drag, dt, steps.min(8));
        let summary = AdjointSummary {
            mode: "surge_sensitivity".to_string(),
            n_steps: steps,
            target_ix: ix,
            target_iy: iy,
            peak_ix,
            peak_iy,
            peak_sensitivity: peak_val,
            total_time_s: (steps as f64) * dt,
            dot_product_rel_err: dot_err,
        };
        serde_json::to_string(&summary).unwrap_or_else(|_| "{}".to_string())
    }

    /// Run a forward pollutant release from `(leak_ix, leak_iy)` over `n_steps` along a steady
    /// circulating flow field (or current Truth velocity), then run the **exact backward discrete
    /// adjoint** from sensor `(sensor_ix, sensor_iy)` to pinpoint the upstream leak origin!
    pub fn run_source_inversion_json(
        &mut self,
        leak_ix: usize,
        leak_iy: usize,
        sensor_ix: usize,
        sensor_iy: usize,
        n_steps: u32,
    ) -> String {
        let nx = self.sys.nx;
        let ny = self.sys.ny;
        let lix = leak_ix.min(nx - 1);
        let liy = leak_iy.min(ny - 1);
        let six = sensor_ix.min(nx - 1);
        let siy = sensor_iy.min(ny - 1);
        let steps = (n_steps as usize).clamp(1, 400);

        let grid = self.sys.truth.grid_ref();
        let dt = self.sys.truth.cfg_ref().time.dt;
        // Use current Truth velocity only if it has substantial advective Courant transport (>= 0.05 cells/step);
        // otherwise use a clean eastward meandering coastal current so source inversion travels visibly across the basin.
        let mut u = self.sys.truth.u_slice().to_vec();
        let mut v = self.sys.truth.v_slice().to_vec();
        let max_u = u.iter().fold(0.0_f64, |a, &b| a.max(b.abs()));
        let min_advect_u = 0.05 * grid.dx / dt.max(1.0);
        if max_u < min_advect_u {
            let u0 = 0.28 * grid.dx / dt.max(1.0);
            for j in 0..ny {
                let yn = (j as f64 + 0.5) / (ny as f64) - 0.5;
                for i in 1..nx {
                    let iu = grid.idx_u(j, i);
                    if grid.mask_u[iu] != 0 {
                        u[iu] = u0 * (0.75 + 0.35 * (std::f64::consts::PI * yn).cos());
                    }
                }
            }
            for j in 1..ny {
                for i in 0..nx {
                    let iv = grid.idx_v(j, i);
                    let xn = (i as f64 + 0.5) / (nx as f64) - 0.5;
                    if grid.mask_v[iv] != 0 {
                        v[iv] = 0.25 * u0 * (std::f64::consts::TAU * xn).sin();
                    }
                }
            }
        }
        let k_diff = 0.04 * grid.dx * grid.dx / dt.max(1.0);

        // 1. Forward pollutant dispersion from hidden leak (lix, liy)
        let mut plume = vec![0.0; grid.nt()];
        for j in 0..ny {
            for i in 0..nx {
                let d2 = ((i as f64 - lix as f64).powi(2) + (j as f64 - liy as f64).powi(2)) / 4.0;
                if grid.mask_t[j * nx + i] != 0 {
                    plume[j * nx + i] = (-d2).exp();
                }
            }
        }
        for _ in 0..steps {
            tracer_forward_step(&mut plume, &u, &v, grid, k_diff, dt);
        }
        self.source_forward_plume = plume;

        // 2. Exact backward discrete adjoint from sensor detection at (six, siy)
        let mut adj_c = vec![0.0; grid.nt()];
        adj_c[grid.idx_t(siy, six)] = 1.0;
        for _ in 0..steps {
            tracer_adjoint_step(&mut adj_c, &u, &v, grid, k_diff, dt);
        }

        let mut peak_ix = six;
        let mut peak_iy = siy;
        let mut peak_val = 0.0_f64;
        for j in 0..ny {
            for i in 0..nx {
                let val = adj_c[j * nx + i];
                if val > peak_val {
                    peak_val = val;
                    peak_ix = i;
                    peak_iy = j;
                }
            }
        }
        self.adjoint_field = adj_c;

        // Verify exact dot-product identity `<L x, y> == <x, L^T y>`
        let mut x = vec![0.0; grid.nt()];
        let mut y = vec![0.0; grid.nt()];
        for k in 0..grid.nt() {
            if grid.mask_t[k] != 0 {
                x[k] = ((k as f64) * 1.17).sin();
                y[k] = ((k as f64) * 2.09).cos();
            }
        }
        let mut lx = x.clone();
        let mut lty = y.clone();
        for _ in 0..steps.min(8) {
            tracer_forward_step(&mut lx, &u, &v, grid, k_diff, dt);
            tracer_adjoint_step(&mut lty, &u, &v, grid, k_diff, dt);
        }
        let lhs: f64 = lx.iter().zip(&y).map(|(a, b)| a * b).sum();
        let rhs: f64 = x.iter().zip(&lty).map(|(a, b)| a * b).sum();
        let dot_err = (lhs - rhs).abs() / lhs.abs().max(1e-15);

        let summary = AdjointSummary {
            mode: "source_inversion".to_string(),
            n_steps: steps,
            target_ix: six,
            target_iy: siy,
            peak_ix,
            peak_iy,
            peak_sensitivity: peak_val,
            total_time_s: (steps as f64) * dt,
            dot_product_rel_err: dot_err,
        };
        serde_json::to_string(&summary).unwrap_or_else(|_| "{}".to_string())
    }

    /// Reset & initialize the 4D-Var Variational Inversion problem on the active SWE basin.
    pub fn reset_fourdvar_json(&mut self) -> String {
        let grid = self.sys.truth.grid_ref();
        let d = self.sys.truth.d_slice();
        let g = self.sys.truth.cfg_ref().physics.gravity;
        let dt = self.sys.truth.cfg_ref().time.dt;
        let sys4d = FourDVarSystem::new(d, grid, g, 1.0e-5, dt);
        let summary = sys4d.summary(grid);
        self.fourdvar = Some(sys4d);
        serde_json::to_string(&summary).unwrap_or_else(|_| "{}".to_string())
    }

    /// Execute `n_iters` Conjugate-Gradient 4D-Var iterations using the exact discrete SWE adjoint.
    pub fn step_fourdvar_json(&mut self, n_iters: u32) -> String {
        if self.fourdvar.is_none() {
            let _ = self.reset_fourdvar_json();
        }
        let grid = self.sys.truth.grid_ref();
        let d = self.sys.truth.d_slice();
        let g = self.sys.truth.cfg_ref().physics.gravity;
        let dt = self.sys.truth.cfg_ref().time.dt;
        let sys4d = self.fourdvar.as_mut().unwrap();
        let summary = sys4d.iterate((n_iters as usize).clamp(1, 30), d, grid, g, 1.0e-5, dt);
        serde_json::to_string(&summary).unwrap_or_else(|_| "{}".to_string())
    }

    /// Initialize / reset the Planetary Globe EnKF with great-circle Gaspari–Cohn localization.
    pub fn init_planetary_enkf_json(
        &mut self,
        n_members: u32,
        loc_deg: f64,
        inflation: f64,
        obs_sigma: f64,
    ) -> String {
        let p = PlanetaryEnkfSystem::new(n_members as usize, loc_deg, inflation, obs_sigma);
        let tel = p.telemetry();
        self.planetary_enkf = Some(p);
        serde_json::to_string(&tel).unwrap_or_else(|_| "{}".to_string())
    }

    /// Step the Planetary Globe EnKF forward and assimilate the polar-orbiting altimetry swath.
    pub fn step_planetary_enkf_json(&mut self, n_steps: u32) -> String {
        if self.planetary_enkf.is_none() {
            let _ = self.init_planetary_enkf_json(18, 35.0, 1.05, 0.05);
        }
        let p = self.planetary_enkf.as_mut().unwrap();
        let tel = p.step_n((n_steps as usize).clamp(1, 40));
        serde_json::to_string(&tel).unwrap_or_else(|_| "{}".to_string())
    }

    /// Update Planetary EnKF parameters live without resetting the run.
    pub fn update_planetary_enkf_params(&mut self, loc_deg: f64, inflation: f64, obs_sigma: f64) {
        if let Some(p) = self.planetary_enkf.as_mut() {
            p.loc_deg = loc_deg.clamp(12.0, 90.0);
            p.inflation = inflation.clamp(1.0, 1.3);
            p.obs_sigma = obs_sigma.clamp(0.01, 0.25);
        }
    }

    /// Pack 2D `[ny * nx]` field as `f32`:
    /// - `0..7`: Regional EnKF / Adjoint fields
    /// - `8`: 4D-Var True Initial `eta0_true`
    /// - `9`: 4D-Var Reconstructed Initial `eta0_guess`
    /// - `10`: 4D-Var Residual `eta0_guess - eta0_true`
    /// - `11`: Planetary EnKF Truth (`36 x 18`)
    /// - `12`: Planetary EnKF Free Run (`36 x 18`)
    /// - `13`: Planetary EnKF Analysis Mean (`36 x 18`)
    /// - `14`: Planetary EnKF Spread (`36 x 18`)
    pub fn pack_field_f32(&mut self, kind: u32) -> *const f32 {
        if kind >= 11 && kind <= 14 {
            if let Some(p) = self.planetary_enkf.as_ref() {
                let src: &[f64] = match kind {
                    11 => &p.truth,
                    12 => &p.free_run,
                    13 => &p.mean,
                    _ => &p.spread,
                };
                if self.f32_scratch.len() != src.len() {
                    self.f32_scratch.resize(src.len(), 0.0);
                }
                for (d, &s) in self.f32_scratch.iter_mut().zip(src.iter()) {
                    *d = s as f32;
                }
                return self.f32_scratch.as_ptr();
            }
        }
        let nt = self.sys.nx * self.sys.ny;
        if self.f32_scratch.len() != nt {
            self.f32_scratch.resize(nt, 0.0);
        }
        match kind {
            0 => {
                for (d, &s) in self.f32_scratch.iter_mut().zip(self.sys.truth.eta_slice()) {
                    *d = s as f32;
                }
            }
            1 => {
                for (d, &s) in self.f32_scratch.iter_mut().zip(self.sys.free_run.eta_slice()) {
                    *d = s as f32;
                }
            }
            2 => {
                for (d, &s) in self.f32_scratch.iter_mut().zip(self.sys.mean_eta.iter()) {
                    *d = s as f32;
                }
            }
            3 => {
                for (d, &s) in self.f32_scratch.iter_mut().zip(self.sys.spread_eta.iter()) {
                    *d = s as f32;
                }
            }
            4 => {
                let te = self.sys.truth.eta_slice();
                for k in 0..nt {
                    self.f32_scratch[k] = (self.sys.mean_eta[k] - te[k]) as f32;
                }
            }
            5 => {
                for (d, &s) in self.f32_scratch.iter_mut().zip(self.adjoint_field.iter()) {
                    *d = s as f32;
                }
            }
            6 => {
                for (d, &s) in self
                    .f32_scratch
                    .iter_mut()
                    .zip(self.source_forward_plume.iter())
                {
                    *d = s as f32;
                }
            }
            7 => {
                for (d, &s) in self.f32_scratch.iter_mut().zip(self.sys.truth.mask_t_slice()) {
                    *d = s as f32;
                }
            }
            8 => {
                if let Some(fdv) = self.fourdvar.as_ref() {
                    for (d, &s) in self.f32_scratch.iter_mut().zip(fdv.eta0_true.iter()) {
                        *d = s as f32;
                    }
                } else {
                    self.f32_scratch.fill(0.0);
                }
            }
            9 => {
                if let Some(fdv) = self.fourdvar.as_ref() {
                    for (d, &s) in self.f32_scratch.iter_mut().zip(fdv.eta0_guess.iter()) {
                        *d = s as f32;
                    }
                } else {
                    self.f32_scratch.fill(0.0);
                }
            }
            10 => {
                if let Some(fdv) = self.fourdvar.as_ref() {
                    for k in 0..nt {
                        self.f32_scratch[k] = (fdv.eta0_guess[k] - fdv.eta0_true[k]) as f32;
                    }
                } else {
                    self.f32_scratch.fill(0.0);
                }
            }
            _ => self.f32_scratch.fill(0.0),
        }
        self.f32_scratch.as_ptr()
    }

    pub fn field_f32_len(&self) -> usize {
        self.f32_scratch.len()
    }
}

#[allow(dead_code)]
fn _keep_obs_var(_: ObsVariable) {}
