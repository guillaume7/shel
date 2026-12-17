//! Wave 4 Stream B4: Opt-in two-layer reduced-gravity baroclinic shallow-water solver.
//!
//! Solves the coupled Boussinesq hydrostatic two-layer shallow-water equations on SHEL's
//! Arakawa C-grid (`ny × nx` T-cells, `ny × (nx+1)` U-faces, `(ny+1) × nx` V-faces):
//!
//! - Layer thicknesses:
//!   `h1 = h1_0 + eta1 - eta2`,  `h2 = h2_0 + eta2`  with  `h2_0 = max(d - h1_0, h_min)`
//! - Coupled flux-conservative continuity:
//!   `dh1/dt + div(h1 * u1) = 0`,  `dh2/dt + div(h2 * u2) = 0`
//! - Coupled momentum equations:
//!   `du1/dt + (u1·∇)u1 + f k×u1 = -g ∇eta1 + ν ∇²u1 + τ_w/(ρ1 h1) - r_i (u1 - u2)`
//!   `du2/dt + (u2·∇)u2 + f k×u2 = -g ∇eta1 - g' ∇eta2 + ν ∇²u2 + r_i (u1 - u2) - τ_b/(ρ2 h2)`
//!
//! Zero heap allocations when disabled (`TwoLayerState::new` returns `None`) and zero per-step
//! allocations when enabled.

mod advection;
mod obc;
mod rhs;

use obc::{apply_two_layer_sponges, apply_velocity_bcs, compute_layer_pv_t};
use rhs::{compute_c1, compute_two_layer_rhs};

use std::f64::consts::PI;

use serde::Serialize;

use crate::config::ScenarioConfig;
use crate::grid::Grid;

/// Live baroclinic energy, internal wave speed, and Rossby deformation radius telemetry.
///
/// Includes both `keLayer1`/`keLayer2`/`baroclinicRdM` and `ke1`/`ke2`/`rdInternal` aliases
/// so JSON deserializes directly into `BaroclinicEnergyTelemetry` in `worker.ts`.
#[derive(Debug, Clone, Default, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct BaroclinicTelemetry {
    pub ke_layer1: f64,
    pub ke_layer2: f64,
    pub ke1: f64,
    pub ke2: f64,
    pub ape_internal: f64,
    pub baroclinic_rd_m: f64,
    pub rd_internal: f64,
    pub max_abs_eta2: f64,
    pub g_prime: f64,
    pub c1_ms: f64,
}

/// Coupled C-grid two-layer reduced-gravity baroclinic state and zero-allocation workspace.
#[derive(Debug, Clone)]
pub struct TwoLayerState {
    // Prognostic 6-field C-grid state
    pub h1: Vec<f64>,
    pub u1: Vec<f64>,
    pub v1: Vec<f64>,
    pub h2: Vec<f64>,
    pub u2: Vec<f64>,
    pub v2: Vec<f64>,

    // Rest geometry & stratification parameters
    pub h1_0: f64,
    pub h2_0: Vec<f64>,
    pub rho1: f64,
    pub rho2: f64,
    pub g_prime: f64,
    pub interfacial_drag: f64,
    pub h_min: f64,

    // Derived diagnostic buffers (T-grid, len ny * nx)
    pub eta1: Vec<f64>,
    pub eta2: Vec<f64>,
    pub u2_t: Vec<f64>,
    pub v2_t: Vec<f64>,
    pub baroclinic_shear: Vec<f64>,
    pub pv_layer1: Vec<f64>,
    pub pv_layer2: Vec<f64>,

    // Pre-allocated Runge-Kutta scratch buffers (zero per-step allocations)
    h1_s: Vec<f64>,
    u1_s: Vec<f64>,
    v1_s: Vec<f64>,
    h2_s: Vec<f64>,
    u2_s: Vec<f64>,
    v2_s: Vec<f64>,

    dh1: Vec<f64>,
    du1: Vec<f64>,
    dv1: Vec<f64>,
    dh2: Vec<f64>,
    du2: Vec<f64>,
    dv2: Vec<f64>,

    eta1_scratch: Vec<f64>,
    eta2_scratch: Vec<f64>,
    curl_w_scratch: Vec<f64>,
    q_w_scratch: Vec<f64>,
}

impl TwoLayerState {
    /// Approximate heap bytes owned by this two-layer baroclinic state.
    pub fn heap_bytes(&self) -> usize {
        let cap = self.h1.capacity()
            + self.u1.capacity()
            + self.v1.capacity()
            + self.h2.capacity()
            + self.u2.capacity()
            + self.v2.capacity()
            + self.h2_0.capacity()
            + self.eta1.capacity()
            + self.eta2.capacity()
            + self.u2_t.capacity()
            + self.v2_t.capacity()
            + self.baroclinic_shear.capacity()
            + self.pv_layer1.capacity()
            + self.pv_layer2.capacity()
            + self.h1_s.capacity()
            + self.u1_s.capacity()
            + self.v1_s.capacity()
            + self.h2_s.capacity()
            + self.u2_s.capacity()
            + self.v2_s.capacity()
            + self.dh1.capacity()
            + self.du1.capacity()
            + self.dv1.capacity()
            + self.dh2.capacity()
            + self.du2.capacity()
            + self.dv2.capacity()
            + self.eta1_scratch.capacity()
            + self.eta2_scratch.capacity()
            + self.curl_w_scratch.capacity()
            + self.q_w_scratch.capacity();
        cap * std::mem::size_of::<f64>()
    }

    /// Construct and initialize the opt-in two-layer baroclinic state.
    ///
    /// Returns `None` with zero allocations whenever `cfg.two_layer` is absent or disabled.
    pub fn new(
        cfg: &ScenarioConfig,
        grid: &Grid,
        d: &[f64],
        init_eta1: &[f64],
        init_u1: &[f64],
        init_v1: &[f64],
    ) -> Option<Self> {
        let tl = cfg.two_layer.as_ref()?;
        if !tl.enabled {
            return None;
        }

        let ny = grid.ny;
        let nx = grid.nx;
        let nt = grid.nt();
        let nu = grid.nu();
        let nv = grid.nv();
        let nw = grid.nw();

        let h_min = cfg.wetting_drying.h_min.max(1.0e-3);
        let rho1 = tl.rho1.max(1.0);
        let rho2 = tl.rho2.max(rho1);
        let g = cfg.physics.gravity;
        let g_prime = if rho2 > 0.0 {
            g * (rho2 - rho1).max(0.0) / rho2
        } else {
            0.0
        };
        let h1_0 = tl.upper_layer_rest_depth.max(h_min);
        let interfacial_drag = tl.interfacial_drag.max(0.0);

        let mut h2_0 = vec![0.0; nt];
        let mut wet_count = 0usize;
        let mut h2_sum = 0.0;
        let mut h2_min = f64::INFINITY;
        for k in 0..nt {
            if grid.mask_t[k] != 0 {
                let h2_rest = (d[k] - h1_0).max(h_min);
                h2_0[k] = h2_rest;
                h2_sum += h2_rest;
                if h2_rest < h2_min {
                    h2_min = h2_rest;
                }
                wet_count += 1;
            }
        }
        let h2_mean = if wet_count > 0 {
            h2_sum / (wet_count as f64)
        } else {
            h1_0
        };
        if !h2_min.is_finite() {
            h2_min = h1_0;
        }

        let mut eta1 = vec![0.0; nt];
        let mut eta2 = vec![0.0; nt];
        for k in 0..nt {
            if grid.mask_t[k] != 0 {
                eta1[k] = init_eta1.get(k).copied().unwrap_or(0.0);
            }
        }

        let mut u1 = vec![0.0; nu];
        let mut v1 = vec![0.0; nv];
        let mut u2 = vec![0.0; nu];
        let mut v2 = vec![0.0; nv];
        if init_u1.len() == nu {
            u1.copy_from_slice(init_u1);
            u2.copy_from_slice(init_u1);
        }
        if init_v1.len() == nv {
            v1.copy_from_slice(init_v1);
            v2.copy_from_slice(init_v1);
        }

        let lx = (nx as f64) * grid.dx;
        let ly = (ny as f64) * grid.dy;
        let x_center = grid.x_origin + 0.5 * lx;
        let y_center = grid.y_origin + 0.5 * ly;

        let preset = tl.initial_interface_preset.to_ascii_lowercase();
        match preset.as_str() {
            "gaussian_dome" | "gaussian_pycnocline" | "gaussian" => {
                let amp = tl.interface_amp;
                let sigma = if tl.interface_sigma > 0.0 {
                    tl.interface_sigma
                } else {
                    0.12 * lx.min(ly).max(grid.dx)
                };
                let inv_2sig2 = 0.5 / (sigma * sigma).max(1.0e-12);
                for k in 0..nt {
                    if grid.mask_t[k] != 0 {
                        let dx_c = grid.x_t[k] - x_center;
                        let dy_c = grid.y_t[k] - y_center;
                        eta2[k] = amp * (-(dx_c * dx_c + dy_c * dy_c) * inv_2sig2).exp();
                    }
                }
            }
            "coastal_kelvin" | "internal_kelvin" => {
                let amp = if tl.interface_amp != 0.0 {
                    tl.interface_amp
                } else {
                    12.0
                };
                let sigma_x = if tl.interface_sigma > 0.0 {
                    tl.interface_sigma
                } else {
                    0.12 * lx.max(grid.dx)
                };
                let c1 = compute_c1(g_prime, h1_0, h2_mean);
                let abs_f = if cfg.physics.coriolis.enabled {
                    cfg.physics.coriolis.f0.abs()
                } else {
                    0.0
                };
                let rd1 = if abs_f > 1.0e-12 && c1 > 0.0 {
                    (c1 / abs_f).max(grid.dy)
                } else {
                    0.25 * ly.max(grid.dy)
                };
                let f_sign = if cfg.physics.coriolis.enabled && cfg.physics.coriolis.f0 < 0.0 {
                    -1.0
                } else {
                    1.0
                };
                let x_pulse = grid.x_origin + 0.25 * lx;
                let y_wall = grid.y_origin;
                let inv_2sig2 = 0.5 / (sigma_x * sigma_x).max(1.0e-12);
                let surface_ratio = if g > 0.0 && (h1_0 + h2_mean) > 0.0 {
                    -(g_prime / g) * (h2_mean / (h1_0 + h2_mean))
                } else {
                    0.0
                };

                for k in 0..nt {
                    if grid.mask_t[k] != 0 {
                        let dx_p = grid.x_t[k] - x_pulse;
                        let dy_w = (grid.y_t[k] - y_wall).max(0.0);
                        let e2 = amp * (-(dx_p * dx_p) * inv_2sig2).exp() * (-dy_w / rd1).exp();
                        eta2[k] = e2;
                        // Consistent tiny barotropic compensation eliminates fast surface startup shock
                        eta1[k] += surface_ratio * e2;
                    }
                }

                // Balanced baroclinic Kelvin velocities: u2 = +sign * (c1 / H2) * eta2, u1 = -sign * (c1 / H1) * eta2
                u1.fill(0.0);
                u2.fill(0.0);
                v1.fill(0.0);
                v2.fill(0.0);
                for j in 0..ny {
                    for i in 1..nx {
                        let iu = grid.idx_u(j, i);
                        if grid.mask_u_flux[iu] != 0 {
                            let e2_u = 0.5 * (eta2[grid.idx_t(j, i - 1)] + eta2[grid.idx_t(j, i)]);
                            let h2_u = 0.5 * (h2_0[grid.idx_t(j, i - 1)] + h2_0[grid.idx_t(j, i)]);
                            u1[iu] = -f_sign * (c1 / h1_0.max(h_min)) * e2_u;
                            u2[iu] = f_sign * (c1 / h2_u.max(h_min)) * e2_u;
                        }
                    }
                }
            }
            "baroclinic_shear" | "shear_jet" => {
                let sigma_y = if tl.interface_sigma > 0.0 {
                    tl.interface_sigma
                } else {
                    0.12 * ly.max(grid.dy)
                };
                let mut u_jet = 0.30;
                let f0 = if cfg.physics.coriolis.enabled {
                    cfg.physics.coriolis.f0
                } else {
                    0.0
                };
                // Keep thermal-wind interface tilt safely within layer bounds
                if f0.abs() > 1.0e-12 && g_prime > 1.0e-12 {
                    let max_tilt = 0.38 * h1_0.min(h2_min);
                    let raw_tilt = 2.0 * f0.abs() * u_jet * sigma_y / g_prime;
                    if raw_tilt > max_tilt && raw_tilt > 0.0 {
                        u_jet *= max_tilt / raw_tilt;
                    }
                }

                let pert_amp = if tl.interface_amp != 0.0 {
                    tl.interface_amp.abs().min(0.15 * h1_0.min(h2_min))
                } else {
                    0.5_f64.min(0.05 * h1_0.min(h2_min))
                };

                u1.fill(0.0);
                u2.fill(0.0);
                v1.fill(0.0);
                v2.fill(0.0);

                for j in 0..ny {
                    let y = grid.y_origin + ((j as f64) + 0.5) * grid.dy;
                    let sech = 1.0 / ((y - y_center) / sigma_y).cosh();
                    let jet_profile = sech * sech;
                    for i in 1..nx {
                        let iu = grid.idx_u(j, i);
                        if grid.mask_u_flux[iu] != 0 {
                            u1[iu] = u_jet * jet_profile;
                            u2[iu] = -u_jet * jet_profile;
                        }
                    }
                }

                // Exact thermal-wind balanced interface + surface slope + small wave perturbation
                for j in 0..ny {
                    let y = grid.y_origin + ((j as f64) + 0.5) * grid.dy;
                    let arg = (y - y_center) / sigma_y;
                    let tanh_y = arg.tanh();
                    let sech = 1.0 / arg.cosh();
                    let env = sech * sech;

                    let e2_geo = if g_prime > 1.0e-12 {
                        (2.0 * f0 * u_jet * sigma_y / g_prime) * tanh_y
                    } else {
                        0.0
                    };
                    let e1_geo = if g > 1.0e-12 {
                        -(f0 * u_jet * sigma_y / g) * tanh_y
                    } else {
                        0.0
                    };

                    for i in 0..nx {
                        let k = grid.idx_t(j, i);
                        if grid.mask_t[k] != 0 {
                            let x_rel = grid.x_t[k] - grid.x_origin;
                            let pert = pert_amp * (4.0 * PI * x_rel / lx.max(grid.dx)).sin() * env;
                            eta2[k] = e2_geo + pert;
                            eta1[k] += e1_geo;
                        }
                    }
                }
            }
            _ => {
                // "flat" or unrecognized: eta2 remains 0.0, velocities inherited from init_u1/init_v1
            }
        }

        // Convert (eta1, eta2) -> (h1, h2) safely on wet cells
        let mut h1 = vec![0.0; nt];
        let mut h2 = vec![0.0; nt];
        for k in 0..nt {
            if grid.mask_t[k] != 0 {
                let mut h2_val = h2_0[k] + eta2[k];
                let mut h1_val = h1_0 + eta1[k] - eta2[k];
                if h2_val < h_min {
                    h2_val = h_min;
                }
                if h1_val < h_min {
                    h1_val = h_min;
                }
                h1[k] = h1_val;
                h2[k] = h2_val;
            }
        }

        let mut state = Self {
            h1,
            u1,
            v1,
            h2,
            u2,
            v2,
            h1_0,
            h2_0,
            rho1,
            rho2,
            g_prime,
            interfacial_drag,
            h_min,
            eta1: vec![0.0; nt],
            eta2: vec![0.0; nt],
            u2_t: vec![0.0; nt],
            v2_t: vec![0.0; nt],
            baroclinic_shear: vec![0.0; nt],
            pv_layer1: vec![0.0; nt],
            pv_layer2: vec![0.0; nt],
            h1_s: vec![0.0; nt],
            u1_s: vec![0.0; nu],
            v1_s: vec![0.0; nv],
            h2_s: vec![0.0; nt],
            u2_s: vec![0.0; nu],
            v2_s: vec![0.0; nv],
            dh1: vec![0.0; nt],
            du1: vec![0.0; nu],
            dv1: vec![0.0; nv],
            dh2: vec![0.0; nt],
            du2: vec![0.0; nu],
            dv2: vec![0.0; nv],
            eta1_scratch: vec![0.0; nt],
            eta2_scratch: vec![0.0; nt],
            curl_w_scratch: vec![0.0; nw],
            q_w_scratch: vec![0.0; nw],
        };

        // Enforce initial boundary velocities and populate all derived diagnostics
        apply_velocity_bcs(
            &mut state.u1,
            &mut state.v1,
            &mut state.u2,
            &mut state.v2,
            &state.h1,
            &state.h2,
            &state.h2_0,
            d,
            grid,
            &cfg.boundary_conditions,
            g,
            state.g_prime,
            state.h_min,
        );
        state.update_diagnostics(grid, d);
        Some(state)
    }

    /// Advance the coupled 6-field two-layer system by `dt` using flux-conservative
    /// TVD/SSP Runge-Kutta integration (strictly imaginary-axis stable for inviscid
    /// waves up to CFL_2D <= 0.86, and exact machine-precision conservation of both
    /// layer volumes on closed basins).
    pub fn step_rk2(&mut self, cfg: &ScenarioConfig, grid: &Grid, d: &[f64], dt: f64) {
        let nt = grid.nt();
        let nu = grid.nu();
        let nv = grid.nv();
        let g = cfg.physics.gravity;
        let bc = &cfg.boundary_conditions;

        // ---- Stage 1: U^(1) = U^n + dt * L(U^n) ----
        compute_two_layer_rhs(
            &mut self.dh1,
            &mut self.du1,
            &mut self.dv1,
            &mut self.dh2,
            &mut self.du2,
            &mut self.dv2,
            &mut self.eta1_scratch,
            &mut self.eta2_scratch,
            &self.h1,
            &self.u1,
            &self.v1,
            &self.h2,
            &self.u2,
            &self.v2,
            &self.h2_0,
            d,
            grid,
            cfg,
            self.rho1,
            self.rho2,
            self.g_prime,
            self.interfacial_drag,
            self.h_min,
        );

        for k in 0..nt {
            if grid.mask_t[k] != 0 {
                let h1_val = self.h1[k] + dt * self.dh1[k];
                let h2_val = self.h2[k] + dt * self.dh2[k];
                self.h1_s[k] = if h1_val < self.h_min { self.h_min } else { h1_val };
                self.h2_s[k] = if h2_val < self.h_min { self.h_min } else { h2_val };
            } else {
                self.h1_s[k] = 0.0;
                self.h2_s[k] = 0.0;
            }
        }
        for k in 0..nu {
            self.u1_s[k] = self.u1[k] + dt * self.du1[k];
            self.u2_s[k] = self.u2[k] + dt * self.du2[k];
        }
        for k in 0..nv {
            self.v1_s[k] = self.v1[k] + dt * self.dv1[k];
            self.v2_s[k] = self.v2[k] + dt * self.dv2[k];
        }
        apply_velocity_bcs(
            &mut self.u1_s,
            &mut self.v1_s,
            &mut self.u2_s,
            &mut self.v2_s,
            &self.h1_s,
            &self.h2_s,
            &self.h2_0,
            d,
            grid,
            bc,
            g,
            self.g_prime,
            self.h_min,
        );

        // ---- Stage 2: U^(2) = 0.75 * U^n + 0.25 * (U^(1) + dt * L(U^(1))) ----
        compute_two_layer_rhs(
            &mut self.dh1,
            &mut self.du1,
            &mut self.dv1,
            &mut self.dh2,
            &mut self.du2,
            &mut self.dv2,
            &mut self.eta1_scratch,
            &mut self.eta2_scratch,
            &self.h1_s,
            &self.u1_s,
            &self.v1_s,
            &self.h2_s,
            &self.u2_s,
            &self.v2_s,
            &self.h2_0,
            d,
            grid,
            cfg,
            self.rho1,
            self.rho2,
            self.g_prime,
            self.interfacial_drag,
            self.h_min,
        );

        for k in 0..nt {
            if grid.mask_t[k] != 0 {
                let h1_val = 0.75 * self.h1[k] + 0.25 * (self.h1_s[k] + dt * self.dh1[k]);
                let h2_val = 0.75 * self.h2[k] + 0.25 * (self.h2_s[k] + dt * self.dh2[k]);
                self.h1_s[k] = if h1_val < self.h_min { self.h_min } else { h1_val };
                self.h2_s[k] = if h2_val < self.h_min { self.h_min } else { h2_val };
            } else {
                self.h1_s[k] = 0.0;
                self.h2_s[k] = 0.0;
            }
        }
        for k in 0..nu {
            self.u1_s[k] = 0.75 * self.u1[k] + 0.25 * (self.u1_s[k] + dt * self.du1[k]);
            self.u2_s[k] = 0.75 * self.u2[k] + 0.25 * (self.u2_s[k] + dt * self.du2[k]);
        }
        for k in 0..nv {
            self.v1_s[k] = 0.75 * self.v1[k] + 0.25 * (self.v1_s[k] + dt * self.dv1[k]);
            self.v2_s[k] = 0.75 * self.v2[k] + 0.25 * (self.v2_s[k] + dt * self.dv2[k]);
        }
        apply_velocity_bcs(
            &mut self.u1_s,
            &mut self.v1_s,
            &mut self.u2_s,
            &mut self.v2_s,
            &self.h1_s,
            &self.h2_s,
            &self.h2_0,
            d,
            grid,
            bc,
            g,
            self.g_prime,
            self.h_min,
        );

        // ---- Stage 3: U^{n+1} = (1/3) * U^n + (2/3) * (U^(2) + dt * L(U^(2))) ----
        compute_two_layer_rhs(
            &mut self.dh1,
            &mut self.du1,
            &mut self.dv1,
            &mut self.dh2,
            &mut self.du2,
            &mut self.dv2,
            &mut self.eta1_scratch,
            &mut self.eta2_scratch,
            &self.h1_s,
            &self.u1_s,
            &self.v1_s,
            &self.h2_s,
            &self.u2_s,
            &self.v2_s,
            &self.h2_0,
            d,
            grid,
            cfg,
            self.rho1,
            self.rho2,
            self.g_prime,
            self.interfacial_drag,
            self.h_min,
        );

        const ONE_THIRD: f64 = 1.0 / 3.0;
        const TWO_THIRDS: f64 = 2.0 / 3.0;
        for k in 0..nt {
            if grid.mask_t[k] != 0 {
                let h1_val = ONE_THIRD * self.h1[k] + TWO_THIRDS * (self.h1_s[k] + dt * self.dh1[k]);
                let h2_val = ONE_THIRD * self.h2[k] + TWO_THIRDS * (self.h2_s[k] + dt * self.dh2[k]);
                self.h1[k] = if h1_val < self.h_min { self.h_min } else { h1_val };
                self.h2[k] = if h2_val < self.h_min { self.h_min } else { h2_val };
            } else {
                self.h1[k] = 0.0;
                self.h2[k] = 0.0;
            }
        }
        for k in 0..nu {
            self.u1[k] = ONE_THIRD * self.u1[k] + TWO_THIRDS * (self.u1_s[k] + dt * self.du1[k]);
            self.u2[k] = ONE_THIRD * self.u2[k] + TWO_THIRDS * (self.u2_s[k] + dt * self.du2[k]);
        }
        for k in 0..nv {
            self.v1[k] = ONE_THIRD * self.v1[k] + TWO_THIRDS * (self.v1_s[k] + dt * self.dv1[k]);
            self.v2[k] = ONE_THIRD * self.v2[k] + TWO_THIRDS * (self.v2_s[k] + dt * self.dv2[k]);
        }

        apply_velocity_bcs(
            &mut self.u1,
            &mut self.v1,
            &mut self.u2,
            &mut self.v2,
            &self.h1,
            &self.h2,
            &self.h2_0,
            d,
            grid,
            bc,
            g,
            self.g_prime,
            self.h_min,
        );

        apply_two_layer_sponges(
            &mut self.h1,
            &mut self.h2,
            &mut self.u1,
            &mut self.v1,
            &mut self.u2,
            &mut self.v2,
            self.h1_0,
            &self.h2_0,
            grid,
            bc,
        );

        self.update_diagnostics(grid, d);
    }

    /// Returns `true` if all prognostic state values are finite.
    pub fn is_finite(&self) -> bool {
        self.h1.iter().all(|x| x.is_finite())
            && self.h2.iter().all(|x| x.is_finite())
            && self.u1.iter().all(|x| x.is_finite())
            && self.v1.iter().all(|x| x.is_finite())
            && self.u2.iter().all(|x| x.is_finite())
            && self.v2.iter().all(|x| x.is_finite())
    }

    /// Refresh derived T-grid diagnostics (`eta1`, `eta2`, `u2_t`, `v2_t`, `baroclinic_shear`, `pv_layer1`, `pv_layer2`).
    pub fn update_diagnostics(&mut self, grid: &Grid, d: &[f64]) {
        let ny = grid.ny;
        let nx = grid.nx;
        let nt = grid.nt();

        for j in 0..ny {
            for i in 0..nx {
                let k = grid.idx_t(j, i);
                if grid.mask_t[k] != 0 {
                    let h1_k = self.h1[k];
                    let h2_k = self.h2[k];
                    self.eta1[k] = (h1_k + h2_k) - d[k];
                    self.eta2[k] = h2_k - self.h2_0[k];

                    let u1_c = 0.5 * (self.u1[grid.idx_u(j, i)] + self.u1[grid.idx_u(j, i + 1)]);
                    let v1_c = 0.5 * (self.v1[grid.idx_v(j, i)] + self.v1[grid.idx_v(j + 1, i)]);
                    let u2_c = 0.5 * (self.u2[grid.idx_u(j, i)] + self.u2[grid.idx_u(j, i + 1)]);
                    let v2_c = 0.5 * (self.v2[grid.idx_v(j, i)] + self.v2[grid.idx_v(j + 1, i)]);

                    self.u2_t[k] = u2_c;
                    self.v2_t[k] = v2_c;
                    self.baroclinic_shear[k] = (u1_c - u2_c).hypot(v1_c - v2_c);
                } else {
                    self.eta1[k] = 0.0;
                    self.eta2[k] = 0.0;
                    self.u2_t[k] = 0.0;
                    self.v2_t[k] = 0.0;
                    self.baroclinic_shear[k] = 0.0;
                }
            }
        }

        // Compute layer-wise Ertel Potential Vorticity q_m = (zeta_m + f) / h_m on T-cells
        compute_layer_pv_t(
            &mut self.pv_layer1,
            &mut self.curl_w_scratch,
            &mut self.q_w_scratch,
            &self.h1,
            &self.u1,
            &self.v1,
            grid,
            self.h_min,
        );
        compute_layer_pv_t(
            &mut self.pv_layer2,
            &mut self.curl_w_scratch,
            &mut self.q_w_scratch,
            &self.h2,
            &self.u2,
            &self.v2,
            grid,
            self.h_min,
        );
        debug_assert_eq!(self.pv_layer1.len(), nt);
    }

    /// Sync free-surface elevation `eta1`, total depth `h1 + h2`, and upper-layer velocity `(u1, v1)`
    /// back into the main single-layer `ShelEngine` arrays so existing 2D/3D views and probes work seamlessly.
    pub fn sync_to_barotropic(
        &self,
        eta: &mut [f64],
        h: &mut [f64],
        u: &mut [f64],
        v: &mut [f64],
        _d: &[f64],
    ) {
        let nt = eta.len().min(self.eta1.len());
        for k in 0..nt {
            eta[k] = self.eta1[k];
            h[k] = self.h1[k] + self.h2[k];
        }
        if u.len() == self.u1.len() {
            u.copy_from_slice(&self.u1);
        }
        if v.len() == self.v1.len() {
            v.copy_from_slice(&self.v1);
        }
    }

    /// Pack baroclinic field IDs `40..=47` into caller-provided `f32` buffer.
    ///
    /// Mapping (frozen in `worker.ts` `FIELD_ID_MAP`):
    /// - `40`: `eta2`
    /// - `41`: `h1`
    /// - `42`: `h2`
    /// - `43`: `u2_t`
    /// - `44`: `v2_t`
    /// - `45`: `baroclinic_shear`
    /// - `46`: `pv_layer1`
    /// - `47`: `pv_layer2`
    pub fn copy_baroclinic_field_f32(&self, field_id: u32, out: &mut [f32]) -> bool {
        let src: &[f64] = match field_id {
            40 => &self.eta2,
            41 => &self.h1,
            42 => &self.h2,
            43 => &self.u2_t,
            44 => &self.v2_t,
            45 => &self.baroclinic_shear,
            46 => &self.pv_layer1,
            47 => &self.pv_layer2,
            _ => return false,
        };
        if out.len() != src.len() {
            return false;
        }
        for (dst, &val) in out.iter_mut().zip(src.iter()) {
            *dst = val as f32;
        }
        true
    }

    /// Compute integrated baroclinic energetics, internal wave speed `c1`, and first
    /// baroclinic Rossby deformation radius `R_{d,1}`.
    pub fn baroclinic_telemetry(
        &self,
        cfg: &ScenarioConfig,
        grid: &Grid,
        _d: &[f64],
    ) -> BaroclinicTelemetry {
        let ny = grid.ny;
        let nx = grid.nx;
        let da = grid.dx * grid.dy;

        let mut ke1 = 0.0;
        let mut ke2 = 0.0;
        let mut ape_internal = 0.0;
        let mut max_abs_eta2 = 0.0_f64;
        let mut h2_sum = 0.0;
        let mut wet_count = 0usize;

        for j in 0..ny {
            for i in 0..nx {
                let k = grid.idx_t(j, i);
                if grid.mask_t[k] == 0 {
                    continue;
                }
                let u1_c = 0.5 * (self.u1[grid.idx_u(j, i)] + self.u1[grid.idx_u(j, i + 1)]);
                let v1_c = 0.5 * (self.v1[grid.idx_v(j, i)] + self.v1[grid.idx_v(j + 1, i)]);
                let u2_c = self.u2_t[k];
                let v2_c = self.v2_t[k];

                ke1 += 0.5 * self.rho1 * self.h1[k] * (u1_c * u1_c + v1_c * v1_c) * da;
                ke2 += 0.5 * self.rho2 * self.h2[k] * (u2_c * u2_c + v2_c * v2_c) * da;

                let e2 = self.eta2[k];
                ape_internal += 0.5 * self.rho2 * self.g_prime * e2 * e2 * da;
                let abs_e2 = e2.abs();
                if abs_e2 > max_abs_eta2 {
                    max_abs_eta2 = abs_e2;
                }

                h2_sum += self.h2_0[k];
                wet_count += 1;
            }
        }

        let h2_mean = if wet_count > 0 {
            h2_sum / (wet_count as f64)
        } else {
            self.h1_0
        };
        let c1_ms = compute_c1(self.g_prime, self.h1_0, h2_mean);
        let abs_f = if cfg.physics.coriolis.enabled {
            cfg.physics.coriolis.f0.abs()
        } else {
            0.0
        };
        let baroclinic_rd_m = if abs_f > 1.0e-12 { c1_ms / abs_f } else { 0.0 };

        BaroclinicTelemetry {
            ke_layer1: ke1,
            ke_layer2: ke2,
            ke1,
            ke2,
            ape_internal,
            baroclinic_rd_m,
            rd_internal: baroclinic_rd_m,
            max_abs_eta2,
            g_prime: self.g_prime,
            c1_ms,
        }
    }

    /// Serialize `BaroclinicTelemetry` to camelCase JSON for WASM / Worker consumption.
    pub fn baroclinic_telemetry_json(
        &self,
        cfg: &ScenarioConfig,
        grid: &Grid,
        d: &[f64],
    ) -> String {
        let tel = self.baroclinic_telemetry(cfg, grid, d);
        serde_json::to_string(&tel).unwrap_or_else(|_| "{}".to_string())
    }
}

