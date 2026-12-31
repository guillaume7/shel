//! SHEL Rust/WASM Shallow-Water Equations Engine.
//!
//! Full calibrated Arakawa C-grid SWE solver with:
//! - Canonical SHEL Leapfrog + Robert-Asselin + MATLAB OBC parity (`L2_rel <= 1e-12`)
//! - Opt-in mass-conserving ROMS/Uchiyama wetting & drying
//! - Upwind adaptive-`dttr` tracer advection-diffusion with running `(u_avg, v_avg)`
//! - Method-builder extensions (RK2/Heun, 1st-order upwind momentum, biharmonic viscosity)
//! - Frozen `#[wasm_bindgen]` ABI (`docs/wasm-lab/CONTRACTS.md`)

pub mod adi;
pub mod advection_2d;
pub mod assimilation;
pub mod atmosphere;
pub mod config;
pub mod continuity;
pub mod csr3d;
pub mod diagnostics;
pub mod discharges;
pub mod drifters;
pub mod flux_boxes;
pub mod forcing_presets;
pub mod fv_riemann;
pub mod grid;
pub mod high_order_2d;
pub mod hydro3d;
pub mod hydro3d_bench_kernel;
pub mod ic;
pub mod live_perturb;
pub mod momentum;
pub mod multi_tracer;
pub mod obc;
pub mod planetary;
pub mod rhs_diagnostics;
pub mod rpe_ape;
pub mod sediments;
pub mod stepper;
pub mod tidal_forcing;
pub mod tracer;
pub mod two_layer;
pub mod water_quality;
pub mod wetdry;

use config::{ProbeSample, ScalarTelemetry, ScenarioConfig};
use diagnostics::{compute_all_diagnostics, DiagnosticsBuffers};
use drifters::DrifterEnsemble;
use forcing_presets::{build_coastal_kelvin_ic, build_equatorial_kelvin_ic};
use grid::Grid;
use ic::{
    build_bathymetry, build_elevation, build_tracer, build_velocities,
    make_geostrophic_level_from_u,
};
use live_perturb::{
    apply_dye_emitters, inject_eta_pulse, inject_tracer_plume, LivePerturbationCmd, MovingCyclone,
};
use rhs_diagnostics::{compute_rhs_balance, RhsDiagnosticsBuffers};
use serde::{Deserialize, Serialize};
use stepper::{step_once_with_cyclone, SolverWorkspace};
use two_layer::TwoLayerState;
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
    cyclone: MovingCyclone,
    drifters: DrifterEnsemble,
    two_layer: Option<TwoLayerState>,
    flux_boxes: Option<flux_boxes::FluxBoxesState>,
    water_quality: Option<water_quality::WaterQualityState>,
    sediments: Option<sediments::SedimentState>,
    hydro3d: Option<hydro3d::Hydro3DState>,
    planetary: Option<planetary::PlanetaryState>,
    planetary3d: Option<planetary::baroclinic3d::Planetary3DState>,
    planetary3d_layer_k: usize,
    f32_scratch: Vec<f32>,
    f32_volume_scratch: Vec<f32>,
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

        let (mut eta, mut u, mut v) = if cfg
            .initial_elevation
            .preset
            .eq_ignore_ascii_case("coastal_kelvin_pulse")
        {
            build_coastal_kelvin_ic(&grid, &cfg, &d)
        } else if cfg
            .initial_elevation
            .preset
            .eq_ignore_ascii_case("equatorial_kelvin")
        {
            build_equatorial_kelvin_ic(&grid, &cfg, &d)
        } else {
            let e = build_elevation(&cfg, &grid);
            let (u0, v0) = build_velocities(&cfg, &grid, &e);
            (e, u0, v0)
        };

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

        let mut tracer = build_tracer(&cfg, &grid);
        let mut ws = SolverWorkspace::new_for_config(&grid, &eta, &h, &u, &v, &cfg);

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

        // B4: Opt-in 2-layer reduced-gravity baroclinic solver (zero allocation when disabled)
        let two_layer = TwoLayerState::new(&cfg, &grid, &d, &eta, &u, &v);
        if let Some(ref tl) = two_layer {
            tl.sync_to_barotropic(&mut eta, &mut h, &mut u, &mut v, &d);
            ws.sync_from_state(&eta, &h, &u, &v, cfg.time.dt);
        }

        // B3: Initial continuous dye emitters & Lagrangian drifter ensemble
        let wet_slice: &[u8] = if cfg.wetting_drying.enabled {
            &ws.wet_t
        } else {
            &grid.mask_t
        };
        if cfg.tracer.enabled && !cfg.dye_emitters.is_empty() {
            apply_dye_emitters(&mut tracer, wet_slice, &grid, &cfg.dye_emitters);
        }
        let mut drifters = if let Some(ref dcfg) = cfg.drifters {
            DrifterEnsemble::init_from_config(dcfg, &grid, wet_slice)
        } else {
            DrifterEnsemble::default()
        };
        if let Some(ref lag) = cfg.lagrangian {
            if lag.enabled {
                drifters.configure_lagrangian(lag);
            }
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
        let flux_boxes = flux_boxes::FluxBoxesState::new(&cfg.flux_boxes, &grid);
        let water_quality = cfg
            .water_quality
            .as_ref()
            .and_then(|wq| water_quality::WaterQualityState::new(wq, &grid));
        let sediments = cfg
            .sediments
            .as_ref()
            .and_then(|sed| sediments::SedimentState::new(sed, &grid));
        let hydro3d = hydro3d::Hydro3DState::new(&cfg, &grid, &d, &eta, &u, &v);
        let planetary = cfg
            .planetary
            .as_ref()
            .and_then(|p| planetary::PlanetaryState::new(p, cfg.time.dt));
        let planetary3d = cfg
            .planetary
            .as_ref()
            .and_then(|p| planetary::baroclinic3d::Planetary3DState::new(p, cfg.time.dt));
        let planetary3d_layer_k = planetary3d
            .as_ref()
            .map(|p3| {
                if p3.mode == planetary::baroclinic3d::Baroclinic3DMode::OceanBoussinesq {
                    0
                } else {
                    1.min(p3.nz.saturating_sub(1))
                }
            })
            .unwrap_or(0);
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
            cyclone: MovingCyclone::default(),
            drifters,
            two_layer,
            flux_boxes,
            water_quality,
            sediments,
            hydro3d,
            planetary,
            planetary3d,
            planetary3d_layer_k,
            f32_scratch: vec![0.0; nt],
            f32_volume_scratch: Vec::new(),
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

    /// Native helper for Data Assimilation (EnKF) posterior updates without resetting `step_count`/`sim_time`.
    pub fn apply_assimilation_state(
        &mut self,
        eta: &[f64],
        u: &[f64],
        v: &[f64],
        tracer: &[f64],
    ) {
        self.eta.copy_from_slice(eta);
        self.u.copy_from_slice(u);
        self.v.copy_from_slice(v);
        self.tracer.copy_from_slice(tracer);
        for k in 0..self.grid.nt() {
            self.h[k] = (self.eta[k] + self.d[k]).max(0.05);
        }
        self.ws
            .sync_from_state(&self.eta, &self.h, &self.u, &self.v, self.cfg.time.dt);
    }

    pub fn grid_ref(&self) -> &Grid {
        &self.grid
    }

    pub fn cfg_ref(&self) -> &ScenarioConfig {
        &self.cfg
    }

    /// Mutable access to scenario config for time-varying forcing in native Rust benchmarks.
    pub fn cfg_mut(&mut self) -> &mut ScenarioConfig {
        &mut self.cfg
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

    /// Native read-only flux-box transport snapshot (`None` when `cfg.flux_boxes` is empty).
    pub fn flux_boxes_telemetry(&self) -> Option<flux_boxes::FluxBoxesTelemetry> {
        let fb = self.flux_boxes.as_ref()?;
        let (fmu, fmv): (&[u8], &[u8]) = if self.cfg.wetting_drying.enabled {
            (&self.ws.wet_u[..], &self.ws.wet_v[..])
        } else {
            (&self.grid.mask_u[..], &self.grid.mask_v[..])
        };
        Some(fb.compute_telemetry(
            self.sim_time,
            &self.eta,
            &self.h,
            &self.u,
            &self.v,
            &self.tracer,
            &self.diag.wet_mask,
            fmu,
            fmv,
            &self.grid,
        ))
    }

    pub fn flux_boxes_state(&self) -> Option<&flux_boxes::FluxBoxesState> {
        self.flux_boxes.as_ref()
    }

    pub fn water_quality_state(&self) -> Option<&water_quality::WaterQualityState> {
        self.water_quality.as_ref()
    }

    pub fn sediment_state(&self) -> Option<&sediments::SedimentState> {
        self.sediments.as_ref()
    }

    pub fn sediment_telemetry(&self) -> Option<sediments::SedimentTelemetry> {
        let sed = self.sediments.as_ref()?;
        let mt_mask: &[u8] = if self.cfg.wetting_drying.enabled {
            &self.ws.wet_t
        } else {
            &self.grid.mask_t
        };
        Some(sed.compute_telemetry(self.sim_time, &self.h, mt_mask, &self.grid))
    }

    pub fn lagrangian_telemetry(&self) -> drifters::LagrangianTelemetry {
        self.drifters.compute_telemetry()
    }

    pub fn hydro3d_state(&self) -> Option<&hydro3d::Hydro3DState> {
        self.hydro3d.as_ref()
    }

    pub fn two_layer_state(&self) -> Option<&two_layer::TwoLayerState> {
        self.two_layer.as_ref()
    }

    pub fn hydro3d_state_mut(&mut self) -> Option<&mut hydro3d::Hydro3DState> {
        self.hydro3d.as_mut()
    }

    pub fn hydro3d_telemetry(&self) -> Option<hydro3d::Hydro3DTelemetry> {
        self.hydro3d
            .as_ref()
            .map(|h3| h3.compute_telemetry(&self.eta, &self.h, &self.grid, &self.cfg, self.sim_time))
    }

    pub fn hydro3d_column_profile(&mut self, iy: usize, ix: usize) -> Option<hydro3d::Hydro3DColumnProfile> {
        let h3 = self.hydro3d.as_mut()?;
        Some(h3.column_profile(iy, ix, &self.eta, &self.h, &self.grid))
    }

    pub fn water_quality_telemetry(&self) -> Option<water_quality::WaterQualityTelemetry> {
        let wq = self.water_quality.as_ref()?;
        let wq_cfg = self.cfg.water_quality.as_ref()?;
        let mt_mask: &[u8] = if self.cfg.wetting_drying.enabled {
            &self.ws.wet_t
        } else {
            &self.grid.mask_t
        };
        Some(wq.compute_telemetry(self.sim_time, &self.h, mt_mask, &self.grid, wq_cfg))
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
        if let Some(ref mut pl3) = self.planetary3d {
            pl3.step_n(n_steps as usize, self.cfg.time.dt);
            self.step_count = pl3.step_count;
            self.sim_time = pl3.sim_time;
            return pl3.telemetry.max_speed.is_finite()
                && pl3.telemetry.max_temp.is_finite()
                && pl3.telemetry.total_mass.is_finite();
        }
        if let Some(ref mut pl) = self.planetary {
            pl.step_n(n_steps as usize, self.cfg.time.dt);
            self.step_count = pl.step_count;
            self.sim_time = pl.sim_time;
            return pl.telemetry.max_speed.is_finite()
                && pl.telemetry.max_h.is_finite()
                && pl.telemetry.total_energy.is_finite();
        }
        for _ in 0..n_steps {
            if let Some(ref mut tl) = self.two_layer {
                tl.step_rk2(&self.cfg, &self.grid, &self.d, self.cfg.time.dt);
                if !tl.is_finite() {
                    return false;
                }
                tl.sync_to_barotropic(
                    &mut self.eta,
                    &mut self.h,
                    &mut self.u,
                    &mut self.v,
                    &self.d,
                );
                self.sim_time += self.cfg.time.dt;
                self.step_count += 1;
            } else {
                let ok = step_once_with_cyclone(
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
                    Some(&mut self.cyclone),
                );
                if !ok {
                    return false;
                }
            }

            if self.drifters.count() > 0 {
                let wet_slice: &[u8] = if self.cfg.wetting_drying.enabled {
                    &self.ws.wet_t
                } else {
                    &self.grid.mask_t
                };
                if let Some(ref lag) = self.cfg.lagrangian {
                    if lag.enabled {
                        let t_mid = (self.sim_time - 0.5 * self.cfg.time.dt).max(0.0);
                        let wind_uv = if let Some(ref atm) = self.cfg.atmosphere_series {
                            if atmosphere::has_wind_series(atm) {
                                atmosphere::sample_wind_ms(atm, t_mid)
                            } else if self.cfg.physics.wind.enabled {
                                (self.cfg.physics.wind.u_wind, self.cfg.physics.wind.v_wind)
                            } else {
                                (lag.wind_u_ms, lag.wind_v_ms)
                            }
                        } else if self.cfg.physics.wind.enabled {
                            (self.cfg.physics.wind.u_wind, self.cfg.physics.wind.v_wind)
                        } else {
                            (lag.wind_u_ms, lag.wind_v_ms)
                        };
                        let water_temp_c = self
                            .water_quality
                            .as_ref()
                            .and_then(|wq| wq.mt.fields[water_quality::WQ_TEMP].first().copied())
                            .unwrap_or(f64::NAN);
                        self.drifters.advance_lagrangian(
                            self.cfg.time.dt,
                            &self.u,
                            &self.v,
                            &self.h,
                            &self.diag.okubo_weiss,
                            wet_slice,
                            wind_uv,
                            water_temp_c,
                            lag,
                            &self.grid,
                        );
                    } else {
                        self.drifters.advance_rk4(
                            self.cfg.time.dt,
                            &self.u,
                            &self.v,
                            &self.diag.okubo_weiss,
                            wet_slice,
                            &self.grid,
                        );
                    }
                } else {
                    self.drifters.advance_rk4(
                        self.cfg.time.dt,
                        &self.u,
                        &self.v,
                        &self.diag.okubo_weiss,
                        wet_slice,
                        &self.grid,
                    );
                }
            }

            if self.water_quality.is_some() || self.sediments.is_some() {
                let (mt_mask, mu_mask, mv_mask): (&[u8], &[u8], &[u8]) =
                    if self.cfg.wetting_drying.enabled {
                        (&self.ws.wet_t[..], &self.ws.wet_u[..], &self.ws.wet_v[..])
                    } else {
                        (
                            &self.grid.mask_t[..],
                            &self.grid.mask_u[..],
                            &self.grid.mask_v[..],
                        )
                    };
                let couple_spm = self
                    .cfg
                    .sediments
                    .as_ref()
                    .map(|s| s.enabled && s.benthic_coupling)
                    .unwrap_or(false);
                if let Some(ref mut wq) = self.water_quality {
                    let spm_opt = if couple_spm {
                        self.sediments.as_ref().map(|s| &s.spm[..])
                    } else {
                        None
                    };
                    wq.step(
                        &self.h,
                        &self.u,
                        &self.v,
                        mt_mask,
                        mu_mask,
                        mv_mask,
                        spm_opt,
                        &self.grid,
                        &self.cfg,
                        self.sim_time,
                        self.cfg.time.dt,
                    );
                }
                if let Some(ref mut sed) = self.sediments {
                    sed.step(
                        &self.h,
                        &self.u,
                        &self.v,
                        mt_mask,
                        mu_mask,
                        mv_mask,
                        &self.grid,
                        &self.cfg,
                        self.water_quality.as_mut(),
                        self.sim_time,
                        self.cfg.time.dt,
                    );
                }
            }

            if let Some(ref mut h3) = self.hydro3d {
                h3.step(
                    &self.eta,
                    &self.h,
                    &self.u,
                    &self.v,
                    &self.grid,
                    &self.cfg,
                    self.sim_time,
                    self.cfg.time.dt,
                );
            }
        }
        true
    }

    pub fn compute_diagnostics(&mut self) {
        if let Some(ref pl3) = self.planetary3d {
            self.diag.telemetry = pl3.to_scalar_telemetry();
            return;
        }
        if let Some(ref pl) = self.planetary {
            self.diag.telemetry = pl.to_scalar_telemetry();
            return;
        }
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

    /// CONTRACTS_V2 (B3): Inject a live mid-run perturbation (`eta_pulse`, `tracer_plume`,
    /// `moving_cyclone`/`cyclone`, or `clear_cyclone`) without resetting the simulation.
    pub fn inject_perturbation_json(&mut self, json: &str) -> Result<(), JsValue> {
        let cmd: LivePerturbationCmd = serde_json::from_str(json)
            .map_err(|e| JsValue::from_str(&format!("Invalid LivePerturbation JSON: {e}")))?;
        let wet_slice: &[u8] = if self.cfg.wetting_drying.enabled {
            &self.ws.wet_t
        } else {
            &self.grid.mask_t
        };
        match cmd {
            LivePerturbationCmd::EtaPulse {
                x_meters,
                y_meters,
                amplitude_m,
                sigma_m,
            } => {
                inject_eta_pulse(
                    &mut self.eta,
                    &mut self.ws.eta_old,
                    &mut self.h,
                    &mut self.ws.h_old,
                    &self.d,
                    wet_slice,
                    &self.grid,
                    x_meters,
                    y_meters,
                    amplitude_m,
                    sigma_m,
                );
            }
            LivePerturbationCmd::TracerPlume {
                x_meters,
                y_meters,
                concentration,
                sigma_m,
            } => {
                self.cfg.tracer.enabled = true;
                inject_tracer_plume(
                    &mut self.tracer,
                    wet_slice,
                    &self.grid,
                    x_meters,
                    y_meters,
                    concentration,
                    sigma_m,
                );
            }
            LivePerturbationCmd::Cyclone {
                active,
                x_meters,
                y_meters,
                vx_ms,
                vy_ms,
                max_wind_ms,
                radius_max_wind_m,
                pressure_drop_hpa,
                holland_b,
            } => {
                if !active {
                    self.cyclone.clear();
                } else {
                    let sign = if self.cfg.physics.coriolis.f0 < 0.0 {
                        -1.0
                    } else {
                        1.0
                    };
                    let mut cyc = MovingCyclone::launch(
                        x_meters,
                        y_meters,
                        vx_ms,
                        vy_ms,
                        max_wind_ms,
                        radius_max_wind_m,
                        pressure_drop_hpa,
                        sign,
                    );
                    cyc.holland_b = holland_b;
                    self.cyclone = cyc;
                }
            }
            LivePerturbationCmd::ClearCyclone => {
                self.cyclone.clear();
            }
        }
        self.compute_diagnostics();
        Ok(())
    }

    /// CONTRACTS_V2 (B3): Spawn Lagrangian RK4 drifters from explicit `points` or a named `pattern`.
    pub fn spawn_drifters_json(&mut self, json: &str) -> Result<u32, JsValue> {
        #[derive(Deserialize)]
        #[serde(rename_all = "camelCase")]
        struct SpawnReq {
            #[serde(default)]
            points: Option<Vec<[f64; 2]>>,
            #[serde(default)]
            pattern: Option<String>,
        }
        let req: SpawnReq = serde_json::from_str(json)
            .map_err(|e| JsValue::from_str(&format!("Invalid spawn_drifters JSON: {e}")))?;
        let wet_slice: &[u8] = if self.cfg.wetting_drying.enabled {
            &self.ws.wet_t
        } else {
            &self.grid.mask_t
        };
        let mut added = 0usize;
        if let Some(ref pat) = req.pattern {
            added += self.drifters.spawn_pattern(pat, &self.grid, wet_slice);
        }
        if let Some(ref pts) = req.points {
            let pairs: Vec<(f64, f64)> = pts.iter().map(|p| (p[0], p[1])).collect();
            added += self.drifters.spawn_points(&pairs, &self.grid, wet_slice);
        }
        Ok(added as u32)
    }

    /// CONTRACTS_V2 (B3): Clear all active Lagrangian drifters.
    pub fn clear_drifters(&mut self) {
        self.drifters.clear();
    }

    /// CONTRACTS_V2 (B3): Return total tracked drifter count.
    pub fn drifter_count(&self) -> u32 {
        self.drifters.count() as u32
    }

    /// CONTRACTS_V2 (B3): Return compact JSON snapshot of drifter positions, Okubo-Weiss, and alive flags.
    pub fn drifter_snapshot_json(&self) -> String {
        #[derive(Serialize)]
        #[serde(rename_all = "camelCase")]
        struct DrifterSnapshotPayload {
            count: usize,
            alive_count: usize,
            x_meters: Vec<f32>,
            y_meters: Vec<f32>,
            okubo_weiss: Vec<f32>,
            alive: Vec<u8>,
        }
        let (x_meters, y_meters, okubo_weiss, alive) = self.drifters.snapshot_buffers();
        let payload = DrifterSnapshotPayload {
            count: self.drifters.count(),
            alive_count: self.drifters.alive_count(),
            x_meters,
            y_meters,
            okubo_weiss,
            alive,
        };
        serde_json::to_string(&payload).unwrap_or_else(|_| "{}".to_string())
    }

    /// CONTRACTS_V2 (B3): Return live moving cyclone state for 2D map visualization.
    pub fn cyclone_state_json(&self) -> String {
        #[derive(Serialize)]
        #[serde(rename_all = "camelCase")]
        struct CycloneStatePayload {
            active: bool,
            x_meters: f64,
            y_meters: f64,
            vx_ms: f64,
            vy_ms: f64,
            max_wind_ms: f64,
            radius_max_wind_m: f64,
            pressure_drop_hpa: f64,
        }
        let payload = CycloneStatePayload {
            active: self.cyclone.active,
            x_meters: self.cyclone.x_m,
            y_meters: self.cyclone.y_m,
            vx_ms: self.cyclone.vx_ms,
            vy_ms: self.cyclone.vy_ms,
            max_wind_ms: self.cyclone.max_wind_ms,
            radius_max_wind_m: self.cyclone.rmw_m,
            pressure_drop_hpa: self.cyclone.pressure_drop_hpa,
        };
        serde_json::to_string(&payload).unwrap_or_else(|_| "{}".to_string())
    }

    /// CONTRACTS_V2 (B4): Return 2-layer baroclinic energy & Rossby radius telemetry JSON, or `"null"` when disabled.
    pub fn baroclinic_telemetry_json(&self) -> String {
        match self.two_layer {
            Some(ref tl) => tl.baroclinic_telemetry_json(&self.cfg, &self.grid, &self.d),
            None => "null".to_string(),
        }
    }

    pub fn telemetry_json(&self) -> String {
        serde_json::to_string(&self.diag.telemetry).unwrap_or_else(|_| "{}".to_string())
    }

    /// Track 5: Generalized Weiss-Bourguignon-Brezis (WBB) 4-rate C-grid OBC diagnostic JSON.
    /// Automatically evaluates on the 3D surface layer when Stage-2 3D hydrostatic mode is active,
    /// otherwise on the 2D shallow-water velocity field.
    pub fn wbb_obc_telemetry_json(&self) -> String {
        let tel = match &self.hydro3d {
            Some(hydro3d::Hydro3DState::StrictF64(c)) => {
                let mut u_surf = vec![0.0; self.grid.nu()];
                let mut v_surf = vec![0.0; self.grid.nv()];
                for (iu, slot) in u_surf.iter_mut().enumerate() {
                    let nz = c.csr.u_col_nz[iu] as usize;
                    if nz > 0 {
                        *slot = c.u[c.csr.u_col_offset[iu] as usize + nz - 1];
                    }
                }
                for (iv, slot) in v_surf.iter_mut().enumerate() {
                    let nz = c.csr.v_col_nz[iv] as usize;
                    if nz > 0 {
                        *slot = c.v[c.csr.v_col_offset[iv] as usize + nz - 1];
                    }
                }
                diagnostics::compute_wbb_obc_telemetry_extended(
                    &u_surf,
                    &v_surf,
                    &self.h,
                    &self.d,
                    &self.diag.wet_mask,
                    &self.grid,
                    Some(&self.cfg),
                    true,
                    "3d_baroclinic",
                )
            }
            Some(hydro3d::Hydro3DState::MixedF32(c)) => {
                let mut u_surf = vec![0.0; self.grid.nu()];
                let mut v_surf = vec![0.0; self.grid.nv()];
                for (iu, slot) in u_surf.iter_mut().enumerate() {
                    let nz = c.csr.u_col_nz[iu] as usize;
                    if nz > 0 {
                        *slot = c.u[c.csr.u_col_offset[iu] as usize + nz - 1] as f64;
                    }
                }
                for (iv, slot) in v_surf.iter_mut().enumerate() {
                    let nz = c.csr.v_col_nz[iv] as usize;
                    if nz > 0 {
                        *slot = c.v[c.csr.v_col_offset[iv] as usize + nz - 1] as f64;
                    }
                }
                diagnostics::compute_wbb_obc_telemetry_extended(
                    &u_surf,
                    &v_surf,
                    &self.h,
                    &self.d,
                    &self.diag.wet_mask,
                    &self.grid,
                    Some(&self.cfg),
                    true,
                    "3d_baroclinic",
                )
            }
            None => {
                let mode_tag = if self.two_layer.is_some() {
                    "2.5d_two_layer"
                } else {
                    "2d_barotropic"
                };
                diagnostics::compute_wbb_obc_telemetry_extended(
                    &self.u,
                    &self.v,
                    &self.h,
                    &self.d,
                    &self.diag.wet_mask,
                    &self.grid,
                    Some(&self.cfg),
                    false,
                    mode_tag,
                )
            }
        };
        serde_json::to_string(&tel).unwrap_or_else(|_| "{}".to_string())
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

    /// CONTRACTS_V3 (Epic E5.0): Approximate heap bytes allocated by this `ShelEngine` instance.
    pub fn memory_bytes_estimate(&self) -> usize {
        use std::mem::size_of;
        let core_f64 = (self.eta.capacity()
            + self.u.capacity()
            + self.v.capacity()
            + self.h.capacity()
            + self.d.capacity()
            + self.tracer.capacity())
            * size_of::<f64>()
            + self.f32_scratch.capacity() * size_of::<f32>();
        core_f64
            + self.grid.heap_bytes()
            + self.ws.heap_bytes()
            + self.diag.heap_bytes()
            + self.rhs.heap_bytes()
            + self.drifters.heap_bytes()
            + self.two_layer.as_ref().map(|tl| tl.heap_bytes()).unwrap_or(0)
            + self.flux_boxes.as_ref().map(|fb| fb.heap_bytes()).unwrap_or(0)
            + self.water_quality.as_ref().map(|wq| wq.heap_bytes()).unwrap_or(0)
            + self.sediments.as_ref().map(|s| s.heap_bytes()).unwrap_or(0)
            + self.hydro3d.as_ref().map(|h3| h3.heap_bytes()).unwrap_or(0)
            + self.planetary.as_ref().map(|p| p.heap_bytes()).unwrap_or(0)
            + self.planetary3d.as_ref().map(|p3| p3.heap_bytes()).unwrap_or(0)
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
        if let Some(ref pl3) = self.planetary3d {
            pl3.project_equirectangular_f32(
                field_id,
                self.planetary3d_layer_k,
                self.grid.nx,
                self.grid.ny,
                &mut self.f32_scratch,
            );
            return self.f32_scratch.as_ptr();
        }
        if let Some(ref pl) = self.planetary {
            pl.project_equirectangular_f32(
                field_id,
                self.grid.nx,
                self.grid.ny,
                &mut self.f32_scratch,
            );
            return self.f32_scratch.as_ptr();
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
            40..=47 => {
                let ok = self
                    .two_layer
                    .as_ref()
                    .map(|tl| tl.copy_baroclinic_field_f32(field_id, &mut self.f32_scratch))
                    .unwrap_or(false);
                if !ok {
                    self.f32_scratch.fill(0.0);
                }
            }
            60..=73 => {
                let ok = self
                    .water_quality
                    .as_ref()
                    .map(|wq| wq.copy_field_f32(field_id, &mut self.f32_scratch))
                    .unwrap_or(false);
                if !ok {
                    self.f32_scratch.fill(0.0);
                }
            }
            80..=84 => {
                let ok = self
                    .sediments
                    .as_ref()
                    .map(|s| s.copy_field_f32(field_id, &mut self.f32_scratch))
                    .unwrap_or(false);
                if !ok {
                    self.f32_scratch.fill(0.0);
                }
            }
            90..=97 => {
                let ok = self
                    .hydro3d
                    .as_ref()
                    .map(|h3| h3.pack_field_f32(field_id, &self.grid, &mut self.f32_scratch))
                    .unwrap_or(false);
                if !ok {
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

    /// Wave 5B (`CONTRACTS_V3`): Online C-grid polygon flux-box volumes and inter-box transports JSON.
    pub fn flux_boxes_telemetry_json(&self) -> String {
        match self.flux_boxes_telemetry() {
            Some(tel) => serde_json::to_string(&tel).unwrap_or_else(|_| "{}".to_string()),
            None => format!("{{\"time\":{},\"boxes\":[],\"interfaces\":[]}}", self.sim_time),
        }
    }

    /// Wave 5B (`CONTRACTS_V3`): Batch sample all configured mooring probes as JSON array.
    pub fn mooring_probes_json(&self) -> String {
        if self.cfg.mooring_probes.is_empty() {
            return "[]".to_string();
        }
        #[derive(Serialize)]
        #[serde(rename_all = "camelCase")]
        struct MooringSample<'a> {
            name: &'a str,
            ix: usize,
            iy: usize,
            time: f64,
            eta: f64,
            h: f64,
            u: f64,
            v: f64,
            speed: f64,
            pv: f64,
            tracer: f64,
            wet: bool,
        }
        let samples: Vec<MooringSample<'_>> = self
            .cfg
            .mooring_probes
            .iter()
            .map(|p| {
                let j = p.iy.min(self.grid.ny.saturating_sub(1));
                let i = p.ix.min(self.grid.nx.saturating_sub(1));
                let idx = self.grid.idx_t(j, i);
                let ut = 0.5 * (self.u[self.grid.idx_u(j, i)] + self.u[self.grid.idx_u(j, i + 1)]);
                let vt = 0.5 * (self.v[self.grid.idx_v(j, i)] + self.v[self.grid.idx_v(j + 1, i)]);
                let wet = self.diag.wet_mask.get(idx).copied().unwrap_or(0) != 0;
                MooringSample {
                    name: &p.name,
                    ix: i,
                    iy: j,
                    time: self.sim_time,
                    eta: self.eta.get(idx).copied().unwrap_or(0.0),
                    h: self.h.get(idx).copied().unwrap_or(0.0),
                    u: if wet { ut } else { 0.0 },
                    v: if wet { vt } else { 0.0 },
                    speed: if wet { (ut * ut + vt * vt).sqrt() } else { 0.0 },
                    pv: self.diag.pv_t.get(idx).copied().unwrap_or(0.0),
                    tracer: self.tracer.get(idx).copied().unwrap_or(0.0),
                    wet,
                }
            })
            .collect();
        serde_json::to_string(&samples).unwrap_or_else(|_| "[]".to_string())
    }

    /// Wave 6 (`CONTRACTS_V3`): Pelagic Water-Quality N/P conservation & mean biogeochemical state JSON.
    pub fn water_quality_telemetry_json(&self) -> String {
        match self.water_quality_telemetry() {
            Some(tel) => serde_json::to_string(&tel).unwrap_or_else(|_| "{}".to_string()),
            None => "null".to_string(),
        }
    }

    /// Wave 7 (`CONTRACTS_V3`): Cohesive sediment conservation, bed mass, shear & SOD telemetry JSON.
    pub fn sediment_telemetry_json(&self) -> String {
        match self.sediment_telemetry() {
            Some(tel) => serde_json::to_string(&tel).unwrap_or_else(|_| "{}".to_string()),
            None => "null".to_string(),
        }
    }

    /// Wave 7 (`CONTRACTS_V3`): Lagrangian particle ensemble & oil-weathering telemetry JSON.
    pub fn lagrangian_telemetry_json(&self) -> String {
        serde_json::to_string(&self.lagrangian_telemetry()).unwrap_or_else(|_| "{}".to_string())
    }

    /// Wave 8 (`CONTRACTS_V3` Stage 2): 3D hydrostatic CSR & mixed-precision telemetry JSON (`"null"` when disabled).
    pub fn hydro3d_telemetry_json(&self) -> String {
        match self.hydro3d_telemetry() {
            Some(tel) => serde_json::to_string(&tel).unwrap_or_else(|_| "{}".to_string()),
            None => "null".to_string(),
        }
    }

    /// Wave 8 (`CONTRACTS_V3` Stage 2): Vertical 3D column profile JSON at `(iy, ix)` (`"null"` when disabled).
    pub fn hydro3d_column_profile_json(&mut self, iy: usize, ix: usize) -> String {
        match self.hydro3d_column_profile(iy, ix) {
            Some(prof) => serde_json::to_string(&prof).unwrap_or_else(|_| "{}".to_string()),
            None => "null".to_string(),
        }
    }

    /// Wave 8 (`v3.1.0`): Number of vertical layers `nz_max` (`0` when 3D hydrostatic is disabled).
    pub fn hydro3d_nz(&self) -> usize {
        self.hydro3d.as_ref().map(|h3| h3.nz_max()).unwrap_or(0)
    }

    /// Wave 8 (`v3.1.0`): Pack full 3D volume `[nz][ny][nx]` as `f32` (`prop_id = 0..=8`) into scratch memory.
    pub fn pack_hydro3d_volume_f32(&mut self, prop_id: u32) -> *const f32 {
        let ok = self
            .hydro3d
            .as_ref()
            .map(|h3| h3.pack_volume_f32(prop_id, &self.grid, &self.h, &self.eta, &mut self.f32_volume_scratch))
            .unwrap_or(false);
        if !ok {
            self.f32_volume_scratch.clear();
        }
        self.f32_volume_scratch.as_ptr()
    }

    /// Wave 8 (`v3.1.0`): Length of last packed 3D volume (`nz * ny * nx`, or `0` if disabled/oversized).
    pub fn hydro3d_volume_f32_len(&self) -> usize {
        self.f32_volume_scratch.len()
    }

    /// v5.0 (`CONTRACTS_V4`): Returns `true` when Planetary Cubed-Sphere mode (2D or 3D) is active.
    pub fn planetary_enabled(&self) -> bool {
        self.planetary.is_some() || self.planetary3d.is_some()
    }

    /// v5.0 (`CONTRACTS_V4`): Cubed-sphere cells per face edge `nc` (`0` when disabled).
    pub fn planetary_nc(&self) -> usize {
        if let Some(ref p3) = self.planetary3d {
            p3.grid.nc
        } else {
            self.planetary.as_ref().map(|p| p.grid.nc).unwrap_or(0)
        }
    }

    /// v5.1 (Phase 2): Number of vertical levels `nz` (`0` for 2D planetary or disabled).
    pub fn planetary_nz(&self) -> usize {
        self.planetary3d.as_ref().map(|p3| p3.nz).unwrap_or(0)
    }

    /// v5.1 (Phase 2): Select active vertical level `k in 0..nz` for 3D planetary Globe & 2D map packing.
    pub fn set_planetary_layer_k(&mut self, k: usize) {
        if let Some(ref p3) = self.planetary3d {
            self.planetary3d_layer_k = k.min(p3.nz.saturating_sub(1));
        }
    }

    /// v5.2 (Phase 3): Live solar constant multiplier `S / S_earth` for interactive Snowball Earth bifurcation.
    pub fn set_planetary_solar_multiplier(&mut self, s: f64) {
        if let Some(ref mut p3) = self.planetary3d {
            p3.set_solar_multiplier(s);
        }
    }

    /// v5.0 (`CONTRACTS_V4`): Pack `[6 * nc * nc]` cubed-sphere field (`field_id = 0..=9`) as `f32`.
    pub fn pack_planetary_field_f32(&mut self, field_id: u32) -> *const f32 {
        if let Some(ref pl3) = self.planetary3d {
            pl3.pack_layer_field_f32(field_id, self.planetary3d_layer_k, &mut self.f32_volume_scratch);
        } else if let Some(ref pl) = self.planetary {
            pl.pack_cubed_field_f32(field_id, &mut self.f32_volume_scratch);
        } else {
            self.f32_volume_scratch.clear();
        }
        self.f32_volume_scratch.as_ptr()
    }

    /// v5.0 (`CONTRACTS_V4`): Length of last packed planetary cubed-sphere field (`6 * nc * nc`).
    pub fn planetary_field_f32_len(&self) -> usize {
        self.f32_volume_scratch.len()
    }

    /// v5.0 (`CONTRACTS_V4`): Aggregate planetary conservation & zonal-mean telemetry JSON (`"null"` when disabled).
    pub fn planetary_telemetry_json(&self) -> String {
        match self.planetary {
            Some(ref pl) => {
                serde_json::to_string(&pl.telemetry).unwrap_or_else(|_| "{}".to_string())
            }
            None => "null".to_string(),
        }
    }

    /// v5.1 (Phase 2): 3D Baroclinic Planetary GCM telemetry & `[nz x 36]` meridional cross-sections JSON.
    pub fn planetary3d_telemetry_json(&self) -> String {
        match self.planetary3d {
            Some(ref pl3) => {
                serde_json::to_string(&pl3.telemetry).unwrap_or_else(|_| "{}".to_string())
            }
            None => "null".to_string(),
        }
    }
}

#[inline]
fn pack_f64_to_f32(dst: &mut [f32], src: &[f64]) {
    for (d, &s) in dst.iter_mut().zip(src.iter()) {
        *d = s as f32;
    }
}

/// Same-kernel compiled Rust/WASM `f32` linear SWE stepper matching `SWE_MOMENTUM_WGSL`
/// and `SWE_CONTINUITY_WGSL` 1:1 (for apples-to-apples WebGPU `f32` vs compiled WASM `f32`
/// head-to-head benchmarking without full nonlinear `ShelEngine` overhead).
#[wasm_bindgen]
pub struct LinearSweF32Kernel {
    nx: usize,
    ny: usize,
    inv_dx: f32,
    inv_dy: f32,
    inv_dx2: f32,
    inv_dy2: f32,
    dt: f32,
    g: f32,
    f0: f32,
    damp: f32,
    nu: f32,
    depth0: f32,
    eta: Vec<f32>,
    eta_next: Vec<f32>,
    u: Vec<f32>,
    u_next: Vec<f32>,
    v: Vec<f32>,
    v_next: Vec<f32>,
}

#[wasm_bindgen]
impl LinearSweF32Kernel {
    #[wasm_bindgen(constructor)]
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        nx: usize,
        ny: usize,
        dx: f32,
        dy: f32,
        dt: f32,
        g: f32,
        f0: f32,
        drag: f32,
        nu: f32,
        depth0: f32,
    ) -> Self {
        let n = nx * ny;
        let mut eta = vec![0.0f32; n];
        let cx = 0.5 * (nx as f32);
        let cy = 0.5 * (ny as f32);
        let sig = (nx.min(ny) as f32) * 0.08;
        let inv_2sig2 = 1.0 / (2.0 * sig * sig);
        for j in 1..ny.saturating_sub(1) {
            let dy_c = (j as f32) - cy;
            let row = j * nx;
            for i in 1..nx.saturating_sub(1) {
                let dx_c = (i as f32) - cx;
                let d2 = dx_c * dx_c + dy_c * dy_c;
                eta[row + i] = 0.8 * (-d2 * inv_2sig2).exp();
            }
        }
        let inv_dx = 1.0 / dx;
        let inv_dy = 1.0 / dy;
        Self {
            nx,
            ny,
            inv_dx,
            inv_dy,
            inv_dx2: inv_dx * inv_dx,
            inv_dy2: inv_dy * inv_dy,
            dt,
            g,
            f0,
            damp: (1.0 - dt * drag).max(0.0),
            nu,
            depth0,
            eta,
            eta_next: vec![0.0f32; n],
            u: vec![0.0f32; n],
            u_next: vec![0.0f32; n],
            v: vec![0.0f32; n],
            v_next: vec![0.0f32; n],
        }
    }

    pub fn step_n(&mut self, steps: usize) {
        let nx = self.nx;
        let ny = self.ny;
        let inv_dx = self.inv_dx;
        let inv_dy = self.inv_dy;
        let inv_dx2 = self.inv_dx2;
        let inv_dy2 = self.inv_dy2;
        let dt = self.dt;
        let g = self.g;
        let f0 = self.f0;
        let damp = self.damp;
        let nu = self.nu;
        let depth0 = self.depth0;

        for _ in 0..steps {
            for j in 1..ny - 1 {
                let row = j * nx;
                for i in 1..nx - 1 {
                    let idx = row + i;
                    let d_eta_dx = (self.eta[idx + 1] - self.eta[idx]) * inv_dx;
                    let d_eta_dy = (self.eta[idx + nx] - self.eta[idx]) * inv_dy;
                    let v_bar = 0.25
                        * (self.v[idx] + self.v[idx + 1] + self.v[idx - nx] + self.v[idx - nx + 1]);
                    let u_bar = 0.25
                        * (self.u[idx] + self.u[idx - 1] + self.u[idx + nx] + self.u[idx + nx - 1]);
                    let lap_u = (self.u[idx - 1] + self.u[idx + 1] - 2.0 * self.u[idx]) * inv_dx2
                        + (self.u[idx - nx] + self.u[idx + nx] - 2.0 * self.u[idx]) * inv_dy2;
                    let lap_v = (self.v[idx - 1] + self.v[idx + 1] - 2.0 * self.v[idx]) * inv_dx2
                        + (self.v[idx - nx] + self.v[idx + nx] - 2.0 * self.v[idx]) * inv_dy2;
                    self.u_next[idx] = damp * self.u[idx] + dt * (-g * d_eta_dx + f0 * v_bar + nu * lap_u);
                    self.v_next[idx] = damp * self.v[idx] + dt * (-g * d_eta_dy - f0 * u_bar + nu * lap_v);
                }
            }
            for j in 1..ny - 1 {
                let row = j * nx;
                for i in 1..nx - 1 {
                    let idx = row + i;
                    let h_tot = (depth0 + self.eta[idx]).max(0.5);
                    let div = (self.u_next[idx] - self.u_next[idx - 1]) * inv_dx
                        + (self.v_next[idx] - self.v_next[idx - nx]) * inv_dy;
                    self.eta_next[idx] = self.eta[idx] - dt * h_tot * div;
                }
            }
            std::mem::swap(&mut self.u, &mut self.u_next);
            std::mem::swap(&mut self.v, &mut self.v_next);
            std::mem::swap(&mut self.eta, &mut self.eta_next);
        }
    }

    pub fn eta_copy(&self) -> Vec<f32> {
        self.eta.clone()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn flat_scenario() -> ScenarioConfig {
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
        serde_json::from_str(json).expect("valid config")
    }

    #[test]
    fn scaffold_parses_minimal_scenario_v1() {
        let mut eng = ShelEngine::from_config(flat_scenario());
        assert_eq!(eng.nx(), 8);
        assert_eq!(eng.ny(), 6);
        assert!(eng.step_n(5));
        assert_eq!(eng.step_count(), 5);
        eng.compute_diagnostics();
        let tel = eng.telemetry();
        assert_eq!(tel.step, 5);
        assert!((tel.time - 50.0).abs() < 1e-12);
    }

    #[test]
    fn leapfrog_starts_with_one_pressure_impulse_and_preserves_initial_history() {
        let cfg = flat_scenario();
        let acceleration = -cfg.physics.gravity * 0.01 / cfg.grid.dx;
        let dt = cfg.time.dt;
        let mut eng = ShelEngine::from_config(cfg);
        let eta: Vec<_> = (0..eng.grid.nt()).map(|i| 0.01 * (i % eng.grid.nx) as f64).collect();
        eng.set_initial_fields(&eta, &vec![0.0; eng.grid.nu()], &vec![0.0; eng.grid.nv()], None);
        let face = eng.grid.idx_u(3, 4);
        assert!(eng.step_n(1));
        assert!((eng.u[face] - dt * acceleration).abs() < 1e-14);
        assert_eq!(eng.ws.u_old[face], 0.0);
        assert_eq!(eng.ws.eta_old, eta);
    }

    #[test]
    fn tangential_radiation_advects_at_gravity_wave_speed_on_all_four_sides() {
        let mut cfg = flat_scenario();
        cfg.grid.dy = 2.0 * cfg.grid.dx;
        let sides = &mut cfg.boundary_conditions.sides;
        for side in [&mut sides.north, &mut sides.south, &mut sides.east, &mut sides.west] {
            side.tangential_radiation = true;
        }
        let eng = ShelEngine::from_config(cfg);
        let grid = &eng.grid;
        let mut u = vec![0.0; grid.nu()];
        let mut v = vec![0.0; grid.nv()];
        let mut u_old = u.clone();
        let mut v_old = v.clone();
        for row in [1, grid.ny - 2] {
            u_old[grid.idx_u(row, 3)] = 1.0;
        }
        for col in [1, grid.nx - 2] {
            v_old[grid.idx_v(3, col)] = 1.0;
        }
        let dt = eng.cfg.time.dt;
        let g = eng.cfg.physics.gravity;
        let c = (g * eng.h[0]).sqrt();
        let new_h = vec![eng.h[0] * 1.25; grid.nt()];
        obc::apply_momentum_bc_per_side(&mut u, &mut v, &u_old, &v_old, &eng.eta,
            &eng.h, &new_h, grid, &eng.cfg.boundary_conditions, g, dt, dt);
        for row in [0, grid.ny - 1] {
            assert!((u[grid.idx_u(row, 3)] - c * dt / (grid.dy * 1.25)).abs() < 1e-14);
        }
        for col in [0, grid.nx - 1] {
            assert!((v[grid.idx_v(3, col)] - c * dt / (grid.dx * 1.25)).abs() < 1e-14);
        }
    }
}
