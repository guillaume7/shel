//! Wave 7 (Epic E7.0): Cohesive Sediment Transport & Benthic–Pelagic Coupling
//! (`ModuleInterfaceSedimentWater` & `ModuleSedimentQuality` parity).
//!
//! Implements:
//! - Conservative 2D advection–diffusion of Suspended Particulate Matter (`spm` [kg/m^3 = g/L])
//!   with zero-flux closed walls and zero-gradient Neumann open boundaries
//! - Bottom bed shear stress `tau_b = rho0 * Cd * |u|^2` [Pa] (log-law or constant Cd)
//! - Exact analytical exponential Krone (1962) deposition (`tau_b < tau_cd`): unconditionally
//!   positive even in thin wet/dry cells and exact match to `C(t) = C0 * exp(-ws * t / H)`
//! - Supply-limited Partheniades (1965) erosion (`tau_b > tau_ce`, `M_b >= 0`)
//! - Exact water + bed mass conservation (`<= 1e-13`)
//! - Benthic–pelagic coupling with `WaterQualityState`: cell-local SPM turbidity feedback into
//!   Beer–Lambert light extinction plus temperature/O2-regulated benthic SOD, NH4, and oxic/anoxic PO4 fluxes.
//! - Packed WebGL visualization fields `80..=84` and JSON telemetry.

use serde::{Deserialize, Serialize};

use crate::config::{RiverDischargeConfig, ScenarioConfig, SedimentConfig};
use crate::discharges::eval_discharge_flow_m3s;
use crate::forcing_presets::is_periodic_ew;
use crate::grid::Grid;
use crate::tracer::compute_tracer_step_dt_bc_periodic;
use crate::water_quality::{WaterQualityState, WQ_DO, WQ_NH4, WQ_PO4, WQ_TEMP};

/// Aggregate cohesive sediment conservation & bed-exchange telemetry.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct SedimentTelemetry {
    pub time: f64,
    pub water_mass_kg: f64,
    pub bed_mass_kg: f64,
    pub total_mass_kg: f64,
    pub mean_spm_kg_m3: f64,
    pub max_spm_kg_m3: f64,
    pub mean_bed_mass_kg_m2: f64,
    pub mean_tau_bed_pa: f64,
    pub max_tau_bed_pa: f64,
    pub net_erosion_kg_s: f64,
    pub mean_benthic_sod_g_m2_day: f64,
}

/// Cohesive settling velocity `w_s(C)` [m/s] with optional flocculation & hindered settling.
#[inline]
pub fn cohesive_settling_velocity(spm_kg_m3: f64, cfg: &SedimentConfig) -> f64 {
    let c = spm_kg_m3.max(0.0);
    let ws0 = cfg.settling_velocity_ms.max(0.0);
    if cfg.flocculation_kf == 0.0 && cfg.hindered_kh == 0.0 {
        ws0
    } else {
        let num = 1.0 + cfg.flocculation_kf.max(0.0) * c;
        let den = 1.0 + cfg.hindered_kh.max(0.0) * c * c;
        (ws0 * num / den).max(0.0)
    }
}

/// Bottom drag coefficient `C_d` from SHEL log-law roughness or explicit override.
#[inline]
pub fn bed_drag_cd(depth_h: f64, cfg: &SedimentConfig, lb: f64, karman: f64) -> f64 {
    if let Some(cd) = cfg.drag_cd_override {
        return cd.max(0.0);
    }
    let h = depth_h.max(1.0e-6);
    let z0 = lb.max(1.0e-9);
    let ratio = ((0.5 * h + z0) / z0).max(1.0 + 1.0e-12);
    let cd_lin = karman / ratio.ln();
    (cd_lin * cd_lin).max(0.0025)
}

/// 2D cohesive sediment state + reusable O(1) transport scratch buffers.
#[derive(Debug, Clone)]
pub struct SedimentState {
    pub spm: Vec<f64>,          // field_id 80: [kg/m^3]
    pub bed_mass: Vec<f64>,     // field_id 81: [kg/m^2]
    pub tau_bed: Vec<f64>,      // field_id 82: [Pa]
    pub erosion_flux: Vec<f64>, // field_id 83: E - D [kg/(m^2*s)]
    pub benthic_sod: Vec<f64>,  // field_id 84: [g O2/(m^2*day)]
    tr_stage: Vec<f64>,
    tr_rhs: Vec<f64>,
    flux_u: Vec<f64>,
    flux_v: Vec<f64>,
}

impl SedimentState {
    /// Allocate cohesive sediment buffers if `cfg.enabled == true`.
    pub fn new(cfg: &SedimentConfig, grid: &Grid) -> Option<Self> {
        if !cfg.enabled {
            return None;
        }
        let nt = grid.nt();
        let nu = grid.nu();
        let nv = grid.nv();
        let mut spm = vec![0.0; nt];
        let mut bed_mass = vec![0.0; nt];

        for k in 0..nt {
            if grid.mask_t[k] != 0 {
                spm[k] = cfg.initial_spm_kg_m3.max(0.0);
                bed_mass[k] = cfg.initial_bed_mass_kg_m2.max(0.0);
            }
        }
        if let Some(ref custom) = cfg.custom_spm {
            if custom.len() == nt {
                for k in 0..nt {
                    if grid.mask_t[k] != 0 && custom[k].is_finite() {
                        spm[k] = custom[k].max(0.0);
                    }
                }
            }
        }
        if let Some(ref custom) = cfg.custom_bed_mass {
            if custom.len() == nt {
                for k in 0..nt {
                    if grid.mask_t[k] != 0 && custom[k].is_finite() {
                        bed_mass[k] = custom[k].max(0.0);
                    }
                }
            }
        }

        Some(Self {
            spm,
            bed_mass,
            tau_bed: vec![0.0; nt],
            erosion_flux: vec![0.0; nt],
            benthic_sod: vec![0.0; nt],
            tr_stage: vec![0.0; nt],
            tr_rhs: vec![0.0; nt],
            flux_u: vec![0.0; nu],
            flux_v: vec![0.0; nv],
        })
    }

    pub fn heap_bytes(&self) -> usize {
        use std::mem::size_of;
        (self.spm.capacity()
            + self.bed_mass.capacity()
            + self.tau_bed.capacity()
            + self.erosion_flux.capacity()
            + self.benthic_sod.capacity()
            + self.tr_stage.capacity()
            + self.tr_rhs.capacity()
            + self.flux_u.capacity()
            + self.flux_v.capacity())
            * size_of::<f64>()
    }

    /// Mix optional river SPM loads (`wq_loads["spm"]`, kg/m^3) conservatively into cell SPM.
    fn apply_river_spm_mixing(
        &mut self,
        h: &[f64],
        grid: &Grid,
        discharges: &[RiverDischargeConfig],
        t_mid: f64,
        dt: f64,
    ) {
        if discharges.is_empty() || dt <= 0.0 {
            return;
        }
        let inv_area = 1.0 / (grid.dx * grid.dy);
        for d in discharges {
            let Some(ref loads) = d.wq_loads else {
                continue;
            };
            let Some(&spm_load) = loads
                .iter()
                .find(|(k, _)| k.eq_ignore_ascii_case("spm"))
                .map(|(_, v)| v)
            else {
                continue;
            };
            if !spm_load.is_finite() || d.ix >= grid.nx || d.iy >= grid.ny {
                continue;
            }
            let cell_idx = grid.idx_t(d.iy, d.ix);
            if grid.mask_t[cell_idx] == 0 {
                continue;
            }
            let q = eval_discharge_flow_m3s(d, t_mid);
            if q <= 0.0 {
                continue;
            }
            let dh_in = q * dt * inv_area;
            let h_cell = h[cell_idx].max(1.0e-12);
            let alpha = (dh_in / h_cell).clamp(0.0, 1.0);
            let curr = self.spm[cell_idx];
            self.spm[cell_idx] = (curr + alpha * (spm_load.max(0.0) - curr)).max(0.0);
        }
    }

    /// Advance cohesive sediment transport, bed shear stress, Krone deposition,
    /// Partheniades erosion, and optional benthic–pelagic fluxes into `WaterQualityState`.
    #[allow(clippy::too_many_arguments)]
    pub fn step(
        &mut self,
        h: &[f64],
        u: &[f64],
        v: &[f64],
        mt_mask: &[u8],
        mu_mask: &[u8],
        mv_mask: &[u8],
        grid: &Grid,
        cfg: &ScenarioConfig,
        mut water_quality: Option<&mut WaterQualityState>,
        sim_time: f64,
        dt: f64,
    ) {
        let Some(ref sed_cfg) = cfg.sediments else {
            return;
        };
        if !sed_cfg.enabled || dt <= 0.0 {
            return;
        }

        // 1. Optional horizontal advection-diffusion + river SPM mixing
        if sed_cfg.transport_enabled {
            if !cfg.river_discharges.is_empty() {
                self.apply_river_spm_mixing(
                    h,
                    grid,
                    &cfg.river_discharges,
                    (sim_time - 0.5 * dt).max(0.0),
                    dt,
                );
            }
            let is_side_open = |s: &crate::config::SideBoundaryConfig| -> bool {
                s.is_open() || s.kind.eq_ignore_ascii_case("inflow_geostrophic")
            };
            let periodic_ew = is_periodic_ew(cfg);
            let open_sides = [
                is_side_open(&cfg.boundary_conditions.sides.west),
                is_side_open(&cfg.boundary_conditions.sides.east),
                is_side_open(&cfg.boundary_conditions.sides.south),
                is_side_open(&cfg.boundary_conditions.sides.north),
            ];
            compute_tracer_step_dt_bc_periodic(
                &mut self.spm,
                &mut self.tr_stage,
                &mut self.tr_rhs,
                &mut self.flux_u,
                &mut self.flux_v,
                h,
                u,
                v,
                mt_mask,
                mu_mask,
                mv_mask,
                sed_cfg.diffusivity_k,
                &sed_cfg.advection_scheme,
                open_sides,
                periodic_ew,
                true,
                dt,
                grid,
            );
        }

        // 2. Bed shear stress, Krone deposition & Partheniades erosion (exact mass closure)
        let rho0 = cfg.physics.rho0.max(1.0);
        let lb = cfg.physics.bottom_friction.roughness_lb;
        let karman = cfg.physics.bottom_friction.karman;
        let tau_cd = sed_cfg.critical_deposition_pa.max(0.0);
        let tau_ce = sed_cfg.critical_erosion_pa.max(0.0);
        let m_e = sed_cfg.erosion_rate_kg_m2_s.max(0.0);
        let ny = grid.ny;
        let nx = grid.nx;
        let dt_day = dt / 86_400.0;

        for j in 0..ny {
            for i in 0..nx {
                let k = grid.idx_t(j, i);
                if mt_mask[k] == 0 {
                    self.tau_bed[k] = 0.0;
                    self.erosion_flux[k] = 0.0;
                    self.benthic_sod[k] = 0.0;
                    continue;
                }
                let hk = h[k];
                if hk <= 1.0e-9 {
                    self.tau_bed[k] = 0.0;
                    self.erosion_flux[k] = 0.0;
                    self.benthic_sod[k] = 0.0;
                    continue;
                }

                let ut = 0.5 * (u[grid.idx_u(j, i)] + u[grid.idx_u(j, i + 1)]);
                let vt = 0.5 * (v[grid.idx_v(j, i)] + v[grid.idx_v(j + 1, i)]);
                let speed2 = ut * ut + vt * vt;
                let cd = bed_drag_cd(hk, sed_cfg, lb, karman);
                let tb = rho0 * cd * speed2;
                self.tau_bed[k] = tb;

                let mut c = self.spm[k].max(0.0);
                let mut mb = self.bed_mass[k].max(0.0);
                let mut dm_dep = 0.0;
                let mut dm_ero = 0.0;

                // Krone deposition: exact analytical exponential decay over dt
                if tau_cd > 0.0 && tb < tau_cd && c > 0.0 {
                    let pd = (1.0 - tb / tau_cd).clamp(0.0, 1.0);
                    let ws = cohesive_settling_velocity(c, sed_cfg);
                    let rate_dt = (ws * pd * dt / hk).max(0.0);
                    let frac = 1.0 - (-rate_dt).exp();
                    dm_dep = hk * c * frac;
                    c = (c - dm_dep / hk).max(0.0);
                    mb += dm_dep;
                }

                // Partheniades erosion: supply-limited by available bed_mass
                if tau_ce > 0.0 && tb > tau_ce && mb > 0.0 && m_e > 0.0 {
                    let e_rate = m_e * (tb / tau_ce - 1.0);
                    dm_ero = (e_rate * dt).min(mb).max(0.0);
                    mb = (mb - dm_ero).max(0.0);
                    c += dm_ero / hk;
                }

                self.spm[k] = c;
                self.bed_mass[k] = mb;
                self.erosion_flux[k] = (dm_ero - dm_dep) / dt;

                // 3. Optional benthic SOD & NH4/PO4 nutrient regeneration into WaterQualityState
                if sed_cfg.benthic_coupling {
                    if let Some(wq) = water_quality.as_deref_mut() {
                        let temp = wq.mt.fields[WQ_TEMP][k];
                        let do_val = wq.mt.fields[WQ_DO][k].max(0.0);
                        let ks_o2 = sed_cfg.benthic_sod_o2_ks.max(1.0e-9);
                        let t_fac = sed_cfg.benthic_sod_theta.powf(temp - 20.0);
                        let f_oxic = do_val / (do_val + ks_o2);
                        let f_anox = 1.0 - f_oxic;

                        let sod_max = sed_cfg.benthic_sod_20_g_m2_day.max(0.0) * t_fac;
                        let sod_actual = sod_max * f_oxic;
                        self.benthic_sod[k] = sod_actual;

                        // Unconditionally positive exponential DO depletion from benthic SOD
                        if sod_max > 0.0 && do_val > 0.0 {
                            let k_do_day = sod_max / (hk * (do_val + ks_o2));
                            wq.mt.fields[WQ_DO][k] = do_val * (-k_do_day * dt_day).exp();
                        }

                        // Benthic NH4 & oxic/anoxic PO4 fluxes [g/(m^2*day)] -> [mg/L = g/m^3]
                        let nh4_flux = sed_cfg.benthic_nh4_flux_g_m2_day.max(0.0) * t_fac;
                        if nh4_flux > 0.0 {
                            wq.mt.fields[WQ_NH4][k] += nh4_flux * dt_day / hk;
                        }
                        let po4_mult = 1.0 + (sed_cfg.benthic_anoxic_po4_mult.max(1.0) - 1.0) * f_anox;
                        let po4_flux = sed_cfg.benthic_po4_flux_g_m2_day.max(0.0) * t_fac * po4_mult;
                        if po4_flux > 0.0 {
                            wq.mt.fields[WQ_PO4][k] += po4_flux * dt_day / hk;
                        }
                    } else {
                        self.benthic_sod[k] = 0.0;
                    }
                } else {
                    self.benthic_sod[k] = 0.0;
                }
            }
        }
    }

    /// Compute global cohesive sediment conservation & shear telemetry.
    pub fn compute_telemetry(
        &self,
        time: f64,
        h: &[f64],
        mask_t: &[u8],
        grid: &Grid,
    ) -> SedimentTelemetry {
        let cell_area = grid.dx * grid.dy;
        let mut wet_vol = 0.0;
        let mut wet_area = 0.0;
        let mut water_mass_kg = 0.0;
        let mut bed_mass_kg = 0.0;
        let mut max_spm = 0.0_f64;
        let mut sum_tau = 0.0;
        let mut max_tau = 0.0_f64;
        let mut net_erosion_kg_s = 0.0;
        let mut sum_sod = 0.0;

        for k in 0..grid.nt() {
            if mask_t[k] == 0 {
                continue;
            }
            let hk = h[k].max(0.0);
            let dv = hk * cell_area;
            wet_vol += dv;
            wet_area += cell_area;

            let c = self.spm[k];
            let mb = self.bed_mass[k];
            water_mass_kg += c * dv;
            bed_mass_kg += mb * cell_area;
            if c > max_spm {
                max_spm = c;
            }
            let tb = self.tau_bed[k];
            sum_tau += tb * cell_area;
            if tb > max_tau {
                max_tau = tb;
            }
            net_erosion_kg_s += self.erosion_flux[k] * cell_area;
            sum_sod += self.benthic_sod[k] * cell_area;
        }

        let inv_vol = if wet_vol > 1.0e-12 { 1.0 / wet_vol } else { 0.0 };
        let inv_area = if wet_area > 1.0e-12 { 1.0 / wet_area } else { 0.0 };

        SedimentTelemetry {
            time,
            water_mass_kg,
            bed_mass_kg,
            total_mass_kg: water_mass_kg + bed_mass_kg,
            mean_spm_kg_m3: water_mass_kg * inv_vol,
            max_spm_kg_m3: max_spm,
            mean_bed_mass_kg_m2: bed_mass_kg * inv_area,
            mean_tau_bed_pa: sum_tau * inv_area,
            max_tau_bed_pa: max_tau,
            net_erosion_kg_s,
            mean_benthic_sod_g_m2_day: sum_sod * inv_area,
        }
    }

    /// Pack `field_id in 80..=84` into `dst` (`f32` WebGL visualization scratch).
    pub fn copy_field_f32(&self, field_id: u32, dst: &mut [f32]) -> bool {
        let src: &[f64] = match field_id {
            80 => &self.spm,
            81 => &self.bed_mass,
            82 => &self.tau_bed,
            83 => &self.erosion_flux,
            84 => &self.benthic_sod,
            _ => return false,
        };
        if dst.len() < src.len() {
            return false;
        }
        for (d, &s) in dst.iter_mut().zip(src.iter()) {
            *d = s as f32;
        }
        true
    }
}
