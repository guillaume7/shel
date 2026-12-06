//! SHEL Rust/WASM Shallow-Water Equations Engine.
//!
//! Full calibrated Arakawa C-grid SWE solver with:
//! - Canonical SHEL Leapfrog + Robert-Asselin + MATLAB OBC parity (`L2_rel <= 1e-12`)
//! - Opt-in mass-conserving ROMS/Uchiyama wetting & drying
//! - Upwind adaptive-`dttr` tracer advection-diffusion with running `(u_avg, v_avg)`
//! - Method-builder extensions (RK2/Heun, 1st-order upwind momentum, biharmonic viscosity)
//! - Frozen `#[wasm_bindgen]` ABI (`docs/wasm-lab/CONTRACTS.md`)

pub mod config;
pub mod continuity;
pub mod diagnostics;
pub mod drifters;
pub mod forcing_presets;
pub mod fv_riemann;
pub mod grid;
pub mod ic;
pub mod live_perturb;
pub mod momentum;
pub mod obc;
pub mod rhs_diagnostics;
pub mod stepper;
pub mod tracer;
pub mod two_layer;
pub mod wetdry;

use config::{ProbeSample, ScalarTelemetry, ScenarioConfig};
use diagnostics::{compute_all_diagnostics, DiagnosticsBuffers};
use grid::Grid;
use ic::{
    build_bathymetry, build_elevation, build_tracer, build_velocities,
    make_geostrophic_level_from_u,
};
use rhs_diagnostics::{compute_rhs_balance, RhsDiagnosticsBuffers};
use stepper::{step_once, SolverWorkspace};
use wasm_bindgen::prelude::*;

#[wasm_bindgen]
pub struct ShelEngine {
    cfg: ScenarioConfig,
    grid: Grid,
    step_count: u64,
    sim_time: f64,
    tracer_steps: u64,
    eta: Vec<f64>,
    u: Vec<f64>,
    v: Vec<f64>,
    h: Vec<f64>,
    d: Vec<f64>,
    tracer: Vec<f64>,
    ws: SolverWorkspace,
    diag: DiagnosticsBuffers,
    rhs: RhsDiagnosticsBuffers,
    f32_scratch: Vec<f32>,
}

impl ShelEngine {
    /// Construct and initialize the engine natively from a `ScenarioConfig`.
    pub fn from_config(cfg: ScenarioConfig) -> Self {
        let mut grid = Grid::new(&cfg.grid, &cfg.physics.coriolis);
        let d = build_bathymetry(&cfg, &grid);
        grid.rebuild_masks_from_depth(
            &d,
            cfg.boundary_conditions.noslip_walls,
            cfg.wetting_drying.enabled,
        );

        let mut eta = build_elevation(&cfg, &grid);
        let (mut u, mut v) = build_velocities(&cfg, &grid, &eta);

        // Optional MATLAB `makeGeostLevelFromU` reconstruction (depends on `u` and masks)
        if cfg
            .initial_elevation
            .preset
            .eq_ignore_ascii_case("geostrophic_from_u")
        {
            eta = make_geostrophic_level_from_u(&eta, &u, &grid, cfg.physics.gravity);
        }

        // In wetting & drying mode, ensure dry cells start on bed (`H >= h_min`) with zero velocity
        let mut h: Vec<f64> = eta.iter().zip(d.iter()).map(|(&e, &b)| e + b).collect();
        if cfg.wetting_drying.enabled {
            let h_min = cfg.wetting_drying.h_min;
            for k in 0..grid.nt() {
                if grid.mask_t[k] != 0 && h[k] < h_min {
                    eta[k] = -d[k] + h_min;
                    h[k] = h_min;
                }
            }
        }

        let tracer = build_tracer(&cfg, &grid);
        let mut ws = SolverWorkspace::new(&grid, &eta, &h, &u, &v, cfg.time.dt);

        if cfg.wetting_drying.enabled {
            wetdry::compute_wet_masks(
                &mut ws.wet_t,
                &mut ws.wet_u,
                &mut ws.wet_v,
                &eta,
                &h,
                &d,
                &grid,
                &cfg.wetting_drying,
            );
            wetdry::enforce_dry_face_velocities(
                &mut u,
                &mut v,
                &h,
                &ws.wet_u,
                &ws.wet_v,
                &grid,
                cfg.wetting_drying.h_dry,
            );
            ws.sync_from_state(&eta, &h, &u, &v, cfg.time.dt);
        }

        let diag = DiagnosticsBuffers::new(&grid);
        let mut rhs = RhsDiagnosticsBuffers::new_disabled();
        if cfg
            .rhs_diagnostics
            .as_ref()
            .map(|r| r.enabled)
            .unwrap_or(false)
        {
            rhs.set_enabled(true, &grid);
        }
        let nt = grid.nt();
        let mut engine = Self {
            cfg,
            grid,
            step_count: 0,
            sim_time: 0.0,
            tracer_steps: 0,
            eta,
            u,
            v,
            h,
            d,
            tracer,
            ws,
            diag,
            rhs,
            f32_scratch: vec![0.0; nt],
        };
        engine.compute_diagnostics();
        engine
    }

    /// Native helper for exact golden-fixture initialization (sets initial arrays & syncs history).
    pub fn set_initial_fields(
        &mut self,
        eta: &[f64],
        u: &[f64],
        v: &[f64],
        tracer: Option<&[f64]>,
    ) {
        assert_eq!(eta.len(), self.grid.nt());
        assert_eq!(u.len(), self.grid.nu());
        assert_eq!(v.len(), self.grid.nv());
        self.eta.copy_from_slice(eta);
        self.u.copy_from_slice(u);
        self.v.copy_from_slice(v);
        for k in 0..self.grid.nt() {
            self.h[k] = self.eta[k] + self.d[k];
        }
        if let Some(tr) = tracer {
            assert_eq!(tr.len(), self.grid.nt());
            self.tracer.copy_from_slice(tr);
        }
        self.step_count = 0;
        self.sim_time = 0.0;
        self.tracer_steps = 0;
        self.ws
            .sync_from_state(&self.eta, &self.h, &self.u, &self.v, self.cfg.time.dt);
        self.compute_diagnostics();
    }

    /// Native read-only accessors for Rust tests & verification.
    pub fn eta_slice(&self) -> &[f64] {
        &self.eta
    }
    pub fn u_slice(&self) -> &[f64] {
        &self.u
    }
    pub fn v_slice(&self) -> &[f64] {
        &self.v
    }
    pub fn h_slice(&self) -> &[f64] {
        &self.h
    }
    pub fn d_slice(&self) -> &[f64] {
        &self.d
    }
    pub fn tracer_slice(&self) -> &[f64] {
        &self.tracer
    }
    pub fn curl_w_slice(&self) -> &[f64] {
        &self.diag.curl_w
    }
    pub fn pv_t_slice(&self) -> &[f64] {
        &self.diag.pv_t
    }
    pub fn wet_mask_slice(&self) -> &[u8] {
        &self.diag.wet_mask
    }
    pub fn mask_t_slice(&self) -> &[u8] {
        &self.grid.mask_t
    }
    pub fn mask_u_slice(&self) -> &[u8] {
        &self.grid.mask_u
    }
    pub fn mask_v_slice(&self) -> &[u8] {
        &self.grid.mask_v
    }
    pub fn telemetry(&self) -> &ScalarTelemetry {
        &self.diag.telemetry
    }
}

#[wasm_bindgen]
impl ShelEngine {
    #[wasm_bindgen(constructor)]
    pub fn new(config_json: &str) -> Result<ShelEngine, JsValue> {
        let cfg: ScenarioConfig = serde_json::from_str(config_json)
            .map_err(|e| JsValue::from_str(&format!("Invalid ScenarioConfig JSON: {e}")))?;
        Ok(Self::from_config(cfg))
    }

    pub fn reset(&mut self, config_json: &str) -> Result<(), JsValue> {
        let cfg: ScenarioConfig = serde_json::from_str(config_json)
            .map_err(|e| JsValue::from_str(&format!("Invalid ScenarioConfig JSON: {e}")))?;
        *self = Self::from_config(cfg);
        Ok(())
    }

    pub fn step_n(&mut self, n_steps: u32) -> bool {
        for _ in 0..n_steps {
            let ok = step_once(
                &mut self.eta,
                &mut self.h,
                &mut self.u,
                &mut self.v,
                &self.d,
                &mut self.tracer,
                &mut self.ws,
                &self.grid,
                &self.cfg,
                &mut self.step_count,
                &mut self.sim_time,
                &mut self.tracer_steps,
            );
            if !ok {
                return false;
            }
        }
        true
    }

    pub fn compute_diagnostics(&mut self) {
        compute_all_diagnostics(
            &mut self.diag,
            &self.eta,
            &self.h,
            &self.u,
            &self.v,
            &self.tracer,
            &self.grid,
            &self.cfg,
            self.step_count,
            self.sim_time,
        );
        if self.rhs.enabled {
            let (face_mask_u, face_mask_v) = if self.cfg.wetting_drying.enabled {
                (&self.ws.wet_u[..], &self.ws.wet_v[..])
            } else {
                (&self.grid.mask_u[..], &self.grid.mask_v[..])
            };
            compute_rhs_balance(
                &mut self.rhs,
                &self.eta,
                &self.h,
                &self.u,
                &self.v,
                &self.ws.h_old,
                &self.ws.u_old,
                &self.ws.v_old,
                face_mask_u,
                face_mask_v,
                &self.grid,
                &self.cfg.physics,
            );
        }
    }

    /// CONTRACTS_V2 (A4): Toggle live per-term momentum RHS force-balance capture.
    /// Zero allocation and zero runtime overhead when `enabled == false`.
    pub fn set_rhs_diagnostics_enabled(&mut self, enabled: bool) {
        self.rhs.set_enabled(enabled, &self.grid);
    }

    pub fn telemetry_json(&self) -> String {
        serde_json::to_string(&self.diag.telemetry).unwrap_or_else(|_| "{}".to_string())
    }

    pub fn nx(&self) -> usize {
        self.grid.nx
    }

    pub fn ny(&self) -> usize {
        self.grid.ny
    }

    pub fn step_count(&self) -> u64 {
        self.step_count
    }

    pub fn sim_time(&self) -> f64 {
        self.sim_time
    }

    pub fn tracer_steps(&self) -> u64 {
        self.tracer_steps
    }

    /// Pack visualization field into internal `f32` scratch buffer for zero-copy Worker view.
    ///
    /// FieldId:
    ///   0=eta, 1=H, 2=d, 3=u_t, 4=v_t, 5=speed, 6=curl_t, 7=divergence_t,
    ///   8=strechrate_t, 9=shearrate_t, 10=okubo_weiss, 11=pv_t, 12=tracer, 13=wet_mask
    pub fn pack_field_f32(&mut self, field_id: u32) -> *const f32 {
        let nt = self.grid.nt();
        if self.f32_scratch.len() != nt {
            self.f32_scratch.resize(nt, 0.0);
        }
        match field_id {
            0 => pack_f64_to_f32(&mut self.f32_scratch, &self.eta),
            1 => pack_f64_to_f32(&mut self.f32_scratch, &self.h),
            2 => pack_f64_to_f32(&mut self.f32_scratch, &self.d),
            3 => pack_f64_to_f32(&mut self.f32_scratch, &self.diag.u_t),
            4 => pack_f64_to_f32(&mut self.f32_scratch, &self.diag.v_t),
            5 => pack_f64_to_f32(&mut self.f32_scratch, &self.diag.speed_t),
            6 => pack_f64_to_f32(&mut self.f32_scratch, &self.diag.curl_t),
            7 => pack_f64_to_f32(&mut self.f32_scratch, &self.diag.divergence_t),
            8 => pack_f64_to_f32(&mut self.f32_scratch, &self.diag.strechrate_t),
            9 => pack_f64_to_f32(&mut self.f32_scratch, &self.diag.shearrate_t),
            10 => pack_f64_to_f32(&mut self.f32_scratch, &self.diag.okubo_weiss),
            11 => pack_f64_to_f32(&mut self.f32_scratch, &self.diag.pv_t),
            12 => pack_f64_to_f32(&mut self.f32_scratch, &self.tracer),
            13 => {
                for (dst, &src) in self.f32_scratch.iter_mut().zip(self.diag.wet_mask.iter()) {
                    *dst = src as f32;
                }
            }
            20..=33 => {
                if !self.rhs.copy_field_f32(field_id, &mut self.f32_scratch) {
                    self.f32_scratch.fill(0.0);
                }
            }
            _ => {
                self.f32_scratch.fill(0.0);
            }
        }
        self.f32_scratch.as_ptr()
    }

    pub fn field_f32_len(&self) -> usize {
        self.f32_scratch.len()
    }

    pub fn eta_ptr(&self) -> *const f64 {
        self.eta.as_ptr()
    }

    pub fn u_ptr(&self) -> *const f64 {
        self.u.as_ptr()
    }

    pub fn v_ptr(&self) -> *const f64 {
        self.v.as_ptr()
    }

    pub fn h_ptr(&self) -> *const f64 {
        self.h.as_ptr()
    }

    pub fn d_ptr(&self) -> *const f64 {
        self.d.as_ptr()
    }

    pub fn tracer_ptr(&self) -> *const f64 {
        self.tracer.as_ptr()
    }

    pub fn mask_t_ptr(&self) -> *const u8 {
        self.grid.mask_t.as_ptr()
    }

    pub fn sample_probe_json(&self, iy: usize, ix: usize) -> String {
        let j = iy.min(self.grid.ny.saturating_sub(1));
        let i = ix.min(self.grid.nx.saturating_sub(1));
        let idx = self.grid.idx_t(j, i);
        let ut = 0.5 * (self.u[self.grid.idx_u(j, i)] + self.u[self.grid.idx_u(j, i + 1)]);
        let vt = 0.5 * (self.v[self.grid.idx_v(j, i)] + self.v[self.grid.idx_v(j + 1, i)]);
        let wet = self.diag.wet_mask.get(idx).copied().unwrap_or(0) != 0;
        let sample = ProbeSample {
            time: self.sim_time,
            eta: self.eta.get(idx).copied().unwrap_or(0.0),
            h: self.h.get(idx).copied().unwrap_or(0.0),
            u: if wet { ut } else { 0.0 },
            v: if wet { vt } else { 0.0 },
            speed: if wet { (ut * ut + vt * vt).sqrt() } else { 0.0 },
            pv: self.diag.pv_t.get(idx).copied().unwrap_or(0.0),
            tracer: self.tracer.get(idx).copied().unwrap_or(0.0),
            wet,
        };
        serde_json::to_string(&sample).unwrap_or_else(|_| "{}".to_string())
    }
}

#[inline]
fn pack_f64_to_f32(dst: &mut [f32], src: &[f64]) {
    for (d, &s) in dst.iter_mut().zip(src.iter()) {
        *d = s as f32;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scaffold_parses_minimal_scenario_v1() {
        let json = r#"{
          "schemaVersion": "shel-scenario/v1",
          "id": "smoke",
          "name": "Smoke Test",
          "grid": { "nx": 8, "ny": 6, "dx": 1000.0, "dy": 1000.0 },
          "time": { "dt": 10.0, "numSteps": 10 },
          "physics": {
            "coriolis": { "enabled": false, "mode": "f_plane", "f0": 0.0 },
            "viscosity": { "enabled": false, "nu": 0.0 },
            "advection": { "enabled": true },
            "bottomFriction": { "scheme": "none" },
            "wind": { "enabled": false }
          },
          "boundaryConditions": {
            "sides": {
              "north": { "kind": "radiative" },
              "south": { "kind": "radiative" },
              "east": { "kind": "radiative" },
              "west": { "kind": "radiative" }
            }
          },
          "wettingDrying": { "enabled": false },
          "bathymetry": { "preset": "flat", "params": { "depth0": 50.0 } },
          "initialElevation": { "preset": "flat" },
          "initialVelocity": { "preset": "zero" },
          "tracer": { "enabled": false }
        }"#;
        let cfg: ScenarioConfig = serde_json::from_str(json).expect("valid config");
        let mut eng = ShelEngine::from_config(cfg);
        assert_eq!(eng.nx(), 8);
        assert_eq!(eng.ny(), 6);
        assert!(eng.step_n(5));
        assert_eq!(eng.step_count(), 5);
        eng.compute_diagnostics();
        let tel = eng.telemetry();
        assert_eq!(tel.step, 5);
        assert!((tel.time - 50.0).abs() < 1e-12);
    }
}
