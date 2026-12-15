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

use std::f64::consts::PI;

use serde::Serialize;

use crate::config::{BoundaryConditionsConfig, PhysicsConfig, ScenarioConfig};
use crate::grid::Grid;
use crate::hydro3d::{beckers_face_reconstruct, CORIOLIS_W4};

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

#[inline]
fn compute_c1(g_prime: f64, h1: f64, h2: f64) -> f64 {
    let denom = h1 + h2;
    if g_prime <= 0.0 || h1 <= 0.0 || h2 <= 0.0 || denom <= 0.0 {
        0.0
    } else {
        (g_prime * (h1 * h2) / denom).sqrt()
    }
}

/// Evaluate coupled continuity and momentum RHS for both layers into caller-owned scratch slices.
#[allow(clippy::too_many_arguments)]
fn compute_two_layer_rhs(
    dh1: &mut [f64],
    du1: &mut [f64],
    dv1: &mut [f64],
    dh2: &mut [f64],
    du2: &mut [f64],
    dv2: &mut [f64],
    eta1: &mut [f64],
    eta2: &mut [f64],
    h1: &[f64],
    u1: &[f64],
    v1: &[f64],
    h2: &[f64],
    u2: &[f64],
    v2: &[f64],
    h2_0: &[f64],
    d: &[f64],
    grid: &Grid,
    cfg: &ScenarioConfig,
    rho1: f64,
    rho2: f64,
    g_prime: f64,
    r_interfacial: f64,
    h_min: f64,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    let nt = grid.nt();
    let dx = grid.dx;
    let dy = grid.dy;
    let inv_dx = 1.0 / dx;
    let inv_dy = 1.0 / dy;

    let bc = &cfg.boundary_conditions;
    let physics = &cfg.physics;
    let g = physics.gravity;

    // 1. Compute instantaneous free-surface & pycnocline displacements
    for k in 0..nt {
        if grid.mask_t[k] != 0 {
            eta1[k] = (h1[k] + h2[k]) - d[k];
            eta2[k] = h2[k] - h2_0[k];
        } else {
            eta1[k] = 0.0;
            eta2[k] = 0.0;
        }
    }

    let adv_on = physics.advection.enabled;
    let beckers_u5 = physics.advection.scheme.eq_ignore_ascii_case("beckers_u5")
        || physics.advection.scheme.eq_ignore_ascii_case("u5_mp5");

    // 2. Exact flux-conservative continuity for both layers
    compute_layer_continuity_rhs(dh1, h1, u1, v1, grid, bc, beckers_u5);
    compute_layer_continuity_rhs(dh2, h2, u2, v2, grid, bc, beckers_u5);

    // 3. Coupled momentum tendencies
    du1.fill(0.0);
    dv1.fill(0.0);
    du2.fill(0.0);
    dv2.fill(0.0);

    let coriolis_on = physics.coriolis.enabled;
    let upwind = physics.advection.scheme.eq_ignore_ascii_case("upwind_first");
    let visc_on = physics.viscosity.enabled && physics.viscosity.nu > 0.0;
    let nu_visc = physics.viscosity.nu;
    let inv_dx2 = inv_dx * inv_dx;
    let inv_dy2 = inv_dy * inv_dy;

    let noslip_south = !bc.sides.south.is_open() && !bc.sides.south.is_freeslip() && bc.noslip_walls;
    let noslip_north = !bc.sides.north.is_open() && !bc.sides.north.is_freeslip() && bc.noslip_walls;
    let noslip_west = !bc.sides.west.is_open() && !bc.sides.west.is_freeslip() && bc.noslip_walls;
    let noslip_east = !bc.sides.east.is_open() && !bc.sides.east.is_freeslip() && bc.noslip_walls;

    let wind_on = physics.wind.enabled;
    let (tau_w_x_uniform, tau_w_y_uniform) = if wind_on {
        compute_wind_stress_pa(physics)
    } else {
        (0.0, 0.0)
    };
    let fric_scheme = physics.bottom_friction.scheme.to_ascii_lowercase();
    let linear_fric = fric_scheme == "linear" && physics.bottom_friction.linear_drag_r != 0.0;
    let loglaw_fric = fric_scheme == "loglaw_matlab" || fric_scheme == "loglaw";
    let r_bot = physics.bottom_friction.linear_drag_r;
    let lb = physics.bottom_friction.roughness_lb.max(1.0e-9);
    let karman = physics.bottom_friction.karman;
    let ly = (ny as f64) * dy;

    // ---- U-faces: j in 0..ny, i in 1..nx ----
    for j in 0..ny {
        let y_row = grid.y_origin + ((j as f64) + 0.5) * dy;
        let (tau_w_x, _) = if wind_on {
            eval_wind_stress_at_y(cfg, tau_w_x_uniform, tau_w_y_uniform, y_row, grid.y_origin, ly)
        } else {
            (0.0, 0.0)
        };

        for i in 1..nx {
            let iu = grid.idx_u(j, i);
            if grid.mask_u_flux[iu] == 0 {
                continue;
            }
            let it_r = grid.idx_t(j, i);
            let it_l = grid.idx_t(j, i - 1);

            // Pressure gradient
            let d_eta1_dx = (eta1[it_r] - eta1[it_l]) * inv_dx;
            let d_eta2_dx = (eta2[it_r] - eta2[it_l]) * inv_dx;
            let mut acc1 = -g * d_eta1_dx;
            let mut acc2 = -g * d_eta1_dx - g_prime * d_eta2_dx;

            let u1_c = u1[iu];
            let u2_c = u2[iu];
            let v1_u = 0.25
                * (v1[grid.idx_v(j, i - 1)]
                    + v1[grid.idx_v(j + 1, i - 1)]
                    + v1[grid.idx_v(j, i)]
                    + v1[grid.idx_v(j + 1, i)]);
            let v2_u = 0.25
                * (v2[grid.idx_v(j, i - 1)]
                    + v2[grid.idx_v(j + 1, i - 1)]
                    + v2[grid.idx_v(j, i)]
                    + v2[grid.idx_v(j + 1, i)]);

            // Coriolis (+f * v): 4th-order skew-symmetric Kronecker I_x^(4) (x) I_y^(4) in Beckers U5 mode
            if coriolis_on {
                let f_u = grid.f_u[iu];
                if beckers_u5 {
                    let v1_cor = interp_v_to_u_cor4(v1, grid, j, i, v1_u);
                    let v2_cor = interp_v_to_u_cor4(v2, grid, j, i, v2_u);
                    acc1 += f_u * v1_cor;
                    acc2 += f_u * v2_cor;
                } else {
                    acc1 += f_u * v1_u;
                    acc2 += f_u * v2_u;
                }
            }

            // Neighbor velocities for advection & viscosity
            if adv_on || visc_on {
                let u1_w = u1[grid.idx_u(j, i - 1)];
                let u1_e = u1[grid.idx_u(j, i + 1)];
                let u1_s = if j == 0 {
                    if noslip_south { -u1_c } else { u1_c }
                } else {
                    let iu_s = grid.idx_u(j - 1, i);
                    if grid.mask_u_flux[iu_s] != 0 {
                        u1[iu_s]
                    } else if bc.noslip_walls {
                        -u1_c
                    } else {
                        u1_c
                    }
                };
                let u1_n = if j + 1 == ny {
                    if noslip_north { -u1_c } else { u1_c }
                } else {
                    let iu_n = grid.idx_u(j + 1, i);
                    if grid.mask_u_flux[iu_n] != 0 {
                        u1[iu_n]
                    } else if bc.noslip_walls {
                        -u1_c
                    } else {
                        u1_c
                    }
                };

                let u2_w = u2[grid.idx_u(j, i - 1)];
                let u2_e = u2[grid.idx_u(j, i + 1)];
                let u2_s = if j == 0 {
                    if noslip_south { -u2_c } else { u2_c }
                } else {
                    let iu_s = grid.idx_u(j - 1, i);
                    if grid.mask_u_flux[iu_s] != 0 {
                        u2[iu_s]
                    } else if bc.noslip_walls {
                        -u2_c
                    } else {
                        u2_c
                    }
                };
                let u2_n = if j + 1 == ny {
                    if noslip_north { -u2_c } else { u2_c }
                } else {
                    let iu_n = grid.idx_u(j + 1, i);
                    if grid.mask_u_flux[iu_n] != 0 {
                        u2[iu_n]
                    } else if bc.noslip_walls {
                        -u2_c
                    } else {
                        u2_c
                    }
                };

                if adv_on {
                    if beckers_u5 {
                        acc1 -= beckers_u5_advect_u(
                            u1,
                            v1,
                            grid,
                            j,
                            i,
                            bc.noslip_walls,
                            noslip_south,
                            noslip_north,
                            inv_dx,
                            inv_dy,
                        );
                        acc2 -= beckers_u5_advect_u(
                            u2,
                            v2,
                            grid,
                            j,
                            i,
                            bc.noslip_walls,
                            noslip_south,
                            noslip_north,
                            inv_dx,
                            inv_dy,
                        );
                    } else if upwind {
                        let du1_dx = if u1_c >= 0.0 {
                            (u1_c - u1_w) * inv_dx
                        } else {
                            (u1_e - u1_c) * inv_dx
                        };
                        let du1_dy = if v1_u >= 0.0 {
                            (u1_c - u1_s) * inv_dy
                        } else {
                            (u1_n - u1_c) * inv_dy
                        };
                        acc1 -= u1_c * du1_dx + v1_u * du1_dy;

                        let du2_dx = if u2_c >= 0.0 {
                            (u2_c - u2_w) * inv_dx
                        } else {
                            (u2_e - u2_c) * inv_dx
                        };
                        let du2_dy = if v2_u >= 0.0 {
                            (u2_c - u2_s) * inv_dy
                        } else {
                            (u2_n - u2_c) * inv_dy
                        };
                        acc2 -= u2_c * du2_dx + v2_u * du2_dy;
                    } else {
                        acc1 -= u1_c * 0.5 * (u1_e - u1_w) * inv_dx
                            + v1_u * 0.5 * (u1_n - u1_s) * inv_dy;
                        acc2 -= u2_c * 0.5 * (u2_e - u2_w) * inv_dx
                            + v2_u * 0.5 * (u2_n - u2_s) * inv_dy;
                    }
                }

                if visc_on {
                    acc1 += nu_visc
                        * ((u1_e - 2.0 * u1_c + u1_w) * inv_dx2
                            + (u1_n - 2.0 * u1_c + u1_s) * inv_dy2);
                    acc2 += nu_visc
                        * ((u2_e - 2.0 * u2_c + u2_w) * inv_dx2
                            + (u2_n - 2.0 * u2_c + u2_s) * inv_dy2);
                }
            }

            // Interfacial drag ± r_i (u1 - u2)
            if r_interfacial > 0.0 {
                let drag = r_interfacial * (u1_c - u2_c);
                acc1 -= drag;
                acc2 += drag;
            }

            // Surface wind stress on layer 1
            if wind_on && tau_w_x != 0.0 {
                let h1_u = (0.5 * (h1[it_r] + h1[it_l])).max(h_min);
                acc1 += tau_w_x / (rho1 * h1_u);
            }

            // Bottom friction on layer 2
            if linear_fric {
                let h2_u = (0.5 * (h2[it_r] + h2[it_l])).max(h_min);
                acc2 -= (r_bot * u2_c) / h2_u;
            } else if loglaw_fric {
                let h2_u = (0.5 * (h2[it_r] + h2[it_l])).max(h_min);
                acc2 -= loglaw_drag_accel(u2_c, v2_u, h2_u, lb, karman);
            }

            du1[iu] = acc1;
            du2[iu] = acc2;
        }
    }

    // ---- V-faces: j in 1..ny, i in 0..nx ----
    for j in 1..ny {
        let y_face = grid.y_origin + (j as f64) * dy;
        let (_, tau_w_y) = if wind_on {
            eval_wind_stress_at_y(cfg, tau_w_x_uniform, tau_w_y_uniform, y_face, grid.y_origin, ly)
        } else {
            (0.0, 0.0)
        };

        for i in 0..nx {
            let iv = grid.idx_v(j, i);
            if grid.mask_v_flux[iv] == 0 {
                continue;
            }
            let it_n = grid.idx_t(j, i);
            let it_s = grid.idx_t(j - 1, i);

            // Pressure gradient
            let d_eta1_dy = (eta1[it_n] - eta1[it_s]) * inv_dy;
            let d_eta2_dy = (eta2[it_n] - eta2[it_s]) * inv_dy;
            let mut acc1 = -g * d_eta1_dy;
            let mut acc2 = -g * d_eta1_dy - g_prime * d_eta2_dy;

            let v1_c = v1[iv];
            let v2_c = v2[iv];
            let u1_v = 0.25
                * (u1[grid.idx_u(j - 1, i)]
                    + u1[grid.idx_u(j - 1, i + 1)]
                    + u1[grid.idx_u(j, i)]
                    + u1[grid.idx_u(j, i + 1)]);
            let u2_v = 0.25
                * (u2[grid.idx_u(j - 1, i)]
                    + u2[grid.idx_u(j - 1, i + 1)]
                    + u2[grid.idx_u(j, i)]
                    + u2[grid.idx_u(j, i + 1)]);

            // Coriolis (-f * u): 4th-order skew-symmetric Kronecker I_x^(4) (x) I_y^(4) in Beckers U5 mode
            if coriolis_on {
                let f_v = grid.f_v[iv];
                if beckers_u5 {
                    let u1_cor = interp_u_to_v_cor4(u1, grid, j, i, u1_v);
                    let u2_cor = interp_u_to_v_cor4(u2, grid, j, i, u2_v);
                    acc1 -= f_v * u1_cor;
                    acc2 -= f_v * u2_cor;
                } else {
                    acc1 -= f_v * u1_v;
                    acc2 -= f_v * u2_v;
                }
            }

            // Neighbor velocities for advection & viscosity
            if adv_on || visc_on {
                let v1_s = v1[grid.idx_v(j - 1, i)];
                let v1_n = v1[grid.idx_v(j + 1, i)];
                let v1_w = if i == 0 {
                    if noslip_west { -v1_c } else { v1_c }
                } else {
                    let iv_w = grid.idx_v(j, i - 1);
                    if grid.mask_v_flux[iv_w] != 0 {
                        v1[iv_w]
                    } else if bc.noslip_walls {
                        -v1_c
                    } else {
                        v1_c
                    }
                };
                let v1_e = if i + 1 == nx {
                    if noslip_east { -v1_c } else { v1_c }
                } else {
                    let iv_e = grid.idx_v(j, i + 1);
                    if grid.mask_v_flux[iv_e] != 0 {
                        v1[iv_e]
                    } else if bc.noslip_walls {
                        -v1_c
                    } else {
                        v1_c
                    }
                };

                let v2_s = v2[grid.idx_v(j - 1, i)];
                let v2_n = v2[grid.idx_v(j + 1, i)];
                let v2_w = if i == 0 {
                    if noslip_west { -v2_c } else { v2_c }
                } else {
                    let iv_w = grid.idx_v(j, i - 1);
                    if grid.mask_v_flux[iv_w] != 0 {
                        v2[iv_w]
                    } else if bc.noslip_walls {
                        -v2_c
                    } else {
                        v2_c
                    }
                };
                let v2_e = if i + 1 == nx {
                    if noslip_east { -v2_c } else { v2_c }
                } else {
                    let iv_e = grid.idx_v(j, i + 1);
                    if grid.mask_v_flux[iv_e] != 0 {
                        v2[iv_e]
                    } else if bc.noslip_walls {
                        -v2_c
                    } else {
                        v2_c
                    }
                };

                if adv_on {
                    if beckers_u5 {
                        acc1 -= beckers_u5_advect_v(
                            u1,
                            v1,
                            grid,
                            j,
                            i,
                            bc.noslip_walls,
                            noslip_west,
                            noslip_east,
                            inv_dx,
                            inv_dy,
                        );
                        acc2 -= beckers_u5_advect_v(
                            u2,
                            v2,
                            grid,
                            j,
                            i,
                            bc.noslip_walls,
                            noslip_west,
                            noslip_east,
                            inv_dx,
                            inv_dy,
                        );
                    } else if upwind {
                        let dv1_dx = if u1_v >= 0.0 {
                            (v1_c - v1_w) * inv_dx
                        } else {
                            (v1_e - v1_c) * inv_dx
                        };
                        let dv1_dy = if v1_c >= 0.0 {
                            (v1_c - v1_s) * inv_dy
                        } else {
                            (v1_n - v1_c) * inv_dy
                        };
                        acc1 -= u1_v * dv1_dx + v1_c * dv1_dy;

                        let dv2_dx = if u2_v >= 0.0 {
                            (v2_c - v2_w) * inv_dx
                        } else {
                            (v2_e - v2_c) * inv_dx
                        };
                        let dv2_dy = if v2_c >= 0.0 {
                            (v2_c - v2_s) * inv_dy
                        } else {
                            (v2_n - v2_c) * inv_dy
                        };
                        acc2 -= u2_v * dv2_dx + v2_c * dv2_dy;
                    } else {
                        acc1 -= u1_v * 0.5 * (v1_e - v1_w) * inv_dx
                            + v1_c * 0.5 * (v1_n - v1_s) * inv_dy;
                        acc2 -= u2_v * 0.5 * (v2_e - v2_w) * inv_dx
                            + v2_c * 0.5 * (v2_n - v2_s) * inv_dy;
                    }
                }

                if visc_on {
                    acc1 += nu_visc
                        * ((v1_e - 2.0 * v1_c + v1_w) * inv_dx2
                            + (v1_n - 2.0 * v1_c + v1_s) * inv_dy2);
                    acc2 += nu_visc
                        * ((v2_e - 2.0 * v2_c + v2_w) * inv_dx2
                            + (v2_n - 2.0 * v2_c + v2_s) * inv_dy2);
                }
            }

            // Interfacial drag ± r_i (v1 - v2)
            if r_interfacial > 0.0 {
                let drag = r_interfacial * (v1_c - v2_c);
                acc1 -= drag;
                acc2 += drag;
            }

            // Surface wind stress on layer 1
            if wind_on && tau_w_y != 0.0 {
                let h1_v = (0.5 * (h1[it_n] + h1[it_s])).max(h_min);
                acc1 += tau_w_y / (rho1 * h1_v);
            }

            // Bottom friction on layer 2
            if linear_fric {
                let h2_v = (0.5 * (h2[it_n] + h2[it_s])).max(h_min);
                acc2 -= (r_bot * v2_c) / h2_v;
            } else if loglaw_fric {
                let h2_v = (0.5 * (h2[it_n] + h2[it_s])).max(h_min);
                acc2 -= loglaw_drag_accel(v2_c, u2_v, h2_v, lb, karman);
            }

            dv1[iv] = acc1;
            dv2[iv] = acc2;
        }
    }
    let _ = rho2; // bottom friction kinematic form matches SHEL single-layer convention
}

/// 4th-order skew-symmetric Kronecker C-grid Coriolis interpolation `I_x^(4) (x) I_y^(4)`
/// of `v` onto a U-face `(j, i)`, with graceful fallback to 2nd-order bilinear near walls/land.
#[inline]
fn interp_v_to_u_cor4(v: &[f64], grid: &Grid, j: usize, i: usize, fallback_v_u: f64) -> f64 {
    let nx = grid.nx;
    let ny = grid.ny;
    if i < 2 || i + 1 >= nx || j < 1 || j + 2 > ny {
        return fallback_v_u;
    }
    // Require all 4 surrounding wet T-columns in the 2x2 core to be wet so coastal walls stay crisp
    if grid.mask_t[grid.idx_t(j, i - 2)] == 0 || grid.mask_t[grid.idx_t(j, i + 1)] == 0 {
        return fallback_v_u;
    }
    let mut sum = 0.0;
    for (ky, &wy) in CORIOLIS_W4.iter().enumerate() {
        let jv = j - 1 + ky;
        let mut row_sum = 0.0;
        for (kx, &wx) in CORIOLIS_W4.iter().enumerate() {
            let iv_col = i - 2 + kx;
            row_sum += wx * v[grid.idx_v(jv, iv_col)];
        }
        sum += wy * row_sum;
    }
    sum
}

/// 4th-order skew-symmetric Kronecker C-grid Coriolis interpolation `I_x^(4) (x) I_y^(4)`
/// of `u` onto a V-face `(j, i)` (exact transpose of `interp_v_to_u_cor4`).
#[inline]
fn interp_u_to_v_cor4(u: &[f64], grid: &Grid, j: usize, i: usize, fallback_u_v: f64) -> f64 {
    let nx = grid.nx;
    let ny = grid.ny;
    if i < 1 || i + 2 > nx || j < 2 || j + 1 >= ny {
        return fallback_u_v;
    }
    if grid.mask_t[grid.idx_t(j - 2, i)] == 0 || grid.mask_t[grid.idx_t(j + 1, i)] == 0 {
        return fallback_u_v;
    }
    let mut sum = 0.0;
    for (ky, &wy) in CORIOLIS_W4.iter().enumerate() {
        let ju = j - 2 + ky;
        let mut row_sum = 0.0;
        for (kx, &wx) in CORIOLIS_W4.iter().enumerate() {
            let iu_col = i - 1 + kx;
            row_sum += wx * u[grid.idx_u(ju, iu_col)];
        }
        sum += wy * row_sum;
    }
    sum
}

/// Sample a U-velocity neighbor at `(j, i)` with wall/land clamping for Beckers U5 stencils.
#[inline]
fn sample_u_x(u: &[f64], grid: &Grid, j: usize, i_ref: usize, offset: isize) -> f64 {
    let target = (i_ref as isize) + offset;
    if target < 0 {
        u[grid.idx_u(j, 0)]
    } else if (target as usize) > grid.nx {
        u[grid.idx_u(j, grid.nx)]
    } else {
        u[grid.idx_u(j, target as usize)]
    }
}

#[inline]
fn sample_u_y(
    u: &[f64],
    grid: &Grid,
    j_ref: usize,
    i: usize,
    offset: isize,
    noslip_walls: bool,
    noslip_south: bool,
    noslip_north: bool,
) -> f64 {
    let u_ref = u[grid.idx_u(j_ref, i)];
    let target = (j_ref as isize) + offset;
    if target < 0 {
        if noslip_south { -u_ref } else { u_ref }
    } else if (target as usize) >= grid.ny {
        if noslip_north { -u_ref } else { u_ref }
    } else {
        let iu = grid.idx_u(target as usize, i);
        if grid.mask_u_flux[iu] != 0 {
            u[iu]
        } else if noslip_walls {
            -u_ref
        } else {
            u_ref
        }
    }
}

/// Sample a V-velocity neighbor at `(j, i)` with wall/land clamping for Beckers U5 stencils.
#[inline]
fn sample_v_y(v: &[f64], grid: &Grid, j_ref: usize, i: usize, offset: isize) -> f64 {
    let target = (j_ref as isize) + offset;
    if target < 0 {
        v[grid.idx_v(0, i)]
    } else if (target as usize) > grid.ny {
        v[grid.idx_v(grid.ny, i)]
    } else {
        v[grid.idx_v(target as usize, i)]
    }
}

#[inline]
fn sample_v_x(
    v: &[f64],
    grid: &Grid,
    j: usize,
    i_ref: usize,
    offset: isize,
    noslip_walls: bool,
    noslip_west: bool,
    noslip_east: bool,
) -> f64 {
    let v_ref = v[grid.idx_v(j, i_ref)];
    let target = (i_ref as isize) + offset;
    if target < 0 {
        if noslip_west { -v_ref } else { v_ref }
    } else if (target as usize) >= grid.nx {
        if noslip_east { -v_ref } else { v_ref }
    } else {
        let iv = grid.idx_v(j, target as usize);
        if grid.mask_v_flux[iv] != 0 {
            v[iv]
        } else if noslip_walls {
            -v_ref
        } else {
            v_ref
        }
    }
}

/// Unlimited 5th-order Beckers Vandermonde U5 advective tendency `(u·∇)u` on a U-face `(j, i)`.
///
/// Uses divergence-consistent face velocities on the U-control volume with the exact advective
/// form `div(u_adv * u_hat) - u_c * div(u_adv)` so uniform flow is preserved identically even
/// under non-zero horizontal layer divergence `dh/dt != 0`.
#[inline]
#[allow(clippy::too_many_arguments)]
fn beckers_u5_advect_u(
    u: &[f64],
    v: &[f64],
    grid: &Grid,
    j: usize,
    i: usize,
    noslip_walls: bool,
    noslip_south: bool,
    noslip_north: bool,
    inv_dx: f64,
    inv_dy: f64,
) -> f64 {
    let u_c = u[grid.idx_u(j, i)];
    let u_m3 = sample_u_x(u, grid, j, i, -3);
    let u_m2 = sample_u_x(u, grid, j, i, -2);
    let u_m1 = sample_u_x(u, grid, j, i, -1);
    let u_p1 = sample_u_x(u, grid, j, i, 1);
    let u_p2 = sample_u_x(u, grid, j, i, 2);
    let u_p3 = sample_u_x(u, grid, j, i, 3);

    let u_w_adv = 0.5 * (u_m1 + u_c);
    let u_e_adv = 0.5 * (u_c + u_p1);
    let u_hat_w = beckers_face_reconstruct(u_m3, u_m2, u_m1, u_c, u_p1, u_p2, u_w_adv, 5, false);
    let u_hat_e = beckers_face_reconstruct(u_m2, u_m1, u_c, u_p1, u_p2, u_p3, u_e_adv, 5, false);

    let uy_m3 = sample_u_y(u, grid, j, i, -3, noslip_walls, noslip_south, noslip_north);
    let uy_m2 = sample_u_y(u, grid, j, i, -2, noslip_walls, noslip_south, noslip_north);
    let uy_m1 = sample_u_y(u, grid, j, i, -1, noslip_walls, noslip_south, noslip_north);
    let uy_p1 = sample_u_y(u, grid, j, i, 1, noslip_walls, noslip_south, noslip_north);
    let uy_p2 = sample_u_y(u, grid, j, i, 2, noslip_walls, noslip_south, noslip_north);
    let uy_p3 = sample_u_y(u, grid, j, i, 3, noslip_walls, noslip_south, noslip_north);

    let v_s_adv = 0.5 * (v[grid.idx_v(j, i - 1)] + v[grid.idx_v(j, i)]);
    let v_n_adv = 0.5 * (v[grid.idx_v(j + 1, i - 1)] + v[grid.idx_v(j + 1, i)]);
    let u_hat_s =
        beckers_face_reconstruct(uy_m3, uy_m2, uy_m1, u_c, uy_p1, uy_p2, v_s_adv, 5, false);
    let u_hat_n =
        beckers_face_reconstruct(uy_m2, uy_m1, u_c, uy_p1, uy_p2, uy_p3, v_n_adv, 5, false);

    let flux_div =
        (u_e_adv * u_hat_e - u_w_adv * u_hat_w) * inv_dx + (v_n_adv * u_hat_n - v_s_adv * u_hat_s) * inv_dy;
    let vel_div = (u_e_adv - u_w_adv) * inv_dx + (v_n_adv - v_s_adv) * inv_dy;
    flux_div - u_c * vel_div
}

/// Unlimited 5th-order Beckers Vandermonde U5 advective tendency `(u·∇)v` on a V-face `(j, i)`.
#[inline]
#[allow(clippy::too_many_arguments)]
fn beckers_u5_advect_v(
    u: &[f64],
    v: &[f64],
    grid: &Grid,
    j: usize,
    i: usize,
    noslip_walls: bool,
    noslip_west: bool,
    noslip_east: bool,
    inv_dx: f64,
    inv_dy: f64,
) -> f64 {
    let v_c = v[grid.idx_v(j, i)];
    let vx_m3 = sample_v_x(v, grid, j, i, -3, noslip_walls, noslip_west, noslip_east);
    let vx_m2 = sample_v_x(v, grid, j, i, -2, noslip_walls, noslip_west, noslip_east);
    let vx_m1 = sample_v_x(v, grid, j, i, -1, noslip_walls, noslip_west, noslip_east);
    let vx_p1 = sample_v_x(v, grid, j, i, 1, noslip_walls, noslip_west, noslip_east);
    let vx_p2 = sample_v_x(v, grid, j, i, 2, noslip_walls, noslip_west, noslip_east);
    let vx_p3 = sample_v_x(v, grid, j, i, 3, noslip_walls, noslip_west, noslip_east);

    let u_w_adv = 0.5 * (u[grid.idx_u(j - 1, i)] + u[grid.idx_u(j, i)]);
    let u_e_adv = 0.5 * (u[grid.idx_u(j - 1, i + 1)] + u[grid.idx_u(j, i + 1)]);
    let v_hat_w =
        beckers_face_reconstruct(vx_m3, vx_m2, vx_m1, v_c, vx_p1, vx_p2, u_w_adv, 5, false);
    let v_hat_e =
        beckers_face_reconstruct(vx_m2, vx_m1, v_c, vx_p1, vx_p2, vx_p3, u_e_adv, 5, false);

    let v_m3 = sample_v_y(v, grid, j, i, -3);
    let v_m2 = sample_v_y(v, grid, j, i, -2);
    let v_m1 = sample_v_y(v, grid, j, i, -1);
    let v_p1 = sample_v_y(v, grid, j, i, 1);
    let v_p2 = sample_v_y(v, grid, j, i, 2);
    let v_p3 = sample_v_y(v, grid, j, i, 3);

    let v_s_adv = 0.5 * (v_m1 + v_c);
    let v_n_adv = 0.5 * (v_c + v_p1);
    let v_hat_s = beckers_face_reconstruct(v_m3, v_m2, v_m1, v_c, v_p1, v_p2, v_s_adv, 5, false);
    let v_hat_n = beckers_face_reconstruct(v_m2, v_m1, v_c, v_p1, v_p2, v_p3, v_n_adv, 5, false);

    let flux_div =
        (u_e_adv * v_hat_e - u_w_adv * v_hat_w) * inv_dx + (v_n_adv * v_hat_n - v_s_adv * v_hat_s) * inv_dy;
    let vel_div = (u_e_adv - u_w_adv) * inv_dx + (v_n_adv - v_s_adv) * inv_dy;
    flux_div - v_c * vel_div
}

/// Evaluate exact face flux `h_face * u_face` at interior U-face `(j, i_u)` (`1 <= i_u < nx`)
/// between wet cells `(j, i_u - 1)` and `(j, i_u)` using either 5th-order MP5 or 2nd-order centered.
/// Being a pure function of `(j, i_u)` guarantees exact telescopic volume conservation.
#[inline]
fn layer_face_flux_x(h: &[f64], u: &[f64], grid: &Grid, j: usize, i_u: usize, use_mp5: bool) -> f64 {
    let kl = grid.idx_t(j, i_u - 1);
    let kr = grid.idx_t(j, i_u);
    if grid.mask_t[kl] == 0 || grid.mask_t[kr] == 0 {
        return 0.0;
    }
    let u_face = u[grid.idx_u(j, i_u)];
    if !use_mp5 {
        return 0.5 * (h[kl] + h[kr]) * u_face;
    }
    let c0 = h[kl];
    let c1 = h[kr];
    let (cm1, cm2) = if i_u >= 2 && grid.mask_t[grid.idx_t(j, i_u - 2)] != 0 {
        let v1 = h[grid.idx_t(j, i_u - 2)];
        let v2 = if i_u >= 3 && grid.mask_t[grid.idx_t(j, i_u - 3)] != 0 {
            h[grid.idx_t(j, i_u - 3)]
        } else {
            v1
        };
        (v1, v2)
    } else {
        (c0, c0)
    };
    let (c2, c3) = if i_u + 1 < grid.nx && grid.mask_t[grid.idx_t(j, i_u + 1)] != 0 {
        let v2 = h[grid.idx_t(j, i_u + 1)];
        let v3 = if i_u + 2 < grid.nx && grid.mask_t[grid.idx_t(j, i_u + 2)] != 0 {
            h[grid.idx_t(j, i_u + 2)]
        } else {
            v2
        };
        (v2, v3)
    } else {
        (c1, c1)
    };
    beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, u_face, 5, true) * u_face
}

/// Evaluate exact face flux `h_face * v_face` at interior V-face `(j_v, i)` (`1 <= j_v < ny`)
/// between wet cells `(j_v - 1, i)` and `(j_v, i)` using either 5th-order MP5 or 2nd-order centered.
#[inline]
fn layer_face_flux_y(h: &[f64], v: &[f64], grid: &Grid, j_v: usize, i: usize, use_mp5: bool) -> f64 {
    let ks = grid.idx_t(j_v - 1, i);
    let kn = grid.idx_t(j_v, i);
    if grid.mask_t[ks] == 0 || grid.mask_t[kn] == 0 {
        return 0.0;
    }
    let v_face = v[grid.idx_v(j_v, i)];
    if !use_mp5 {
        return 0.5 * (h[ks] + h[kn]) * v_face;
    }
    let c0 = h[ks];
    let c1 = h[kn];
    let (cm1, cm2) = if j_v >= 2 && grid.mask_t[grid.idx_t(j_v - 2, i)] != 0 {
        let v1 = h[grid.idx_t(j_v - 2, i)];
        let v2 = if j_v >= 3 && grid.mask_t[grid.idx_t(j_v - 3, i)] != 0 {
            h[grid.idx_t(j_v - 3, i)]
        } else {
            v1
        };
        (v1, v2)
    } else {
        (c0, c0)
    };
    let (c2, c3) = if j_v + 1 < grid.ny && grid.mask_t[grid.idx_t(j_v + 1, i)] != 0 {
        let v2 = h[grid.idx_t(j_v + 1, i)];
        let v3 = if j_v + 2 < grid.ny && grid.mask_t[grid.idx_t(j_v + 2, i)] != 0 {
            h[grid.idx_t(j_v + 2, i)]
        } else {
            v2
        };
        (v2, v3)
    } else {
        (c1, c1)
    };
    beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, v_face, 5, true) * v_face
}

/// Exact flux-conservative layer continuity RHS `-div(h * u, h * v)`.
///
/// On closed walls (and interior land walls), normal face fluxes are strictly zero,
/// guaranteeing exact telescopic conservation `sum(dh) == 0` to machine precision.
fn compute_layer_continuity_rhs(
    dh: &mut [f64],
    h: &[f64],
    u: &[f64],
    v: &[f64],
    grid: &Grid,
    bc: &BoundaryConditionsConfig,
    use_mp5: bool,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    let inv_dx = 1.0 / grid.dx;
    let inv_dy = 1.0 / grid.dy;
    let open_w = bc.sides.west.is_open();
    let open_e = bc.sides.east.is_open();
    let open_s = bc.sides.south.is_open();
    let open_n = bc.sides.north.is_open();

    for j in 0..ny {
        for i in 0..nx {
            let k = grid.idx_t(j, i);
            if grid.mask_t[k] == 0 {
                dh[k] = 0.0;
                continue;
            }
            let hc = h[k];

            // West face flux
            let fw = if i == 0 {
                if open_w {
                    hc * u[grid.idx_u(j, 0)]
                } else {
                    0.0
                }
            } else {
                layer_face_flux_x(h, u, grid, j, i, use_mp5)
            };

            // East face flux
            let fe = if i + 1 == nx {
                if open_e {
                    hc * u[grid.idx_u(j, nx)]
                } else {
                    0.0
                }
            } else {
                layer_face_flux_x(h, u, grid, j, i + 1, use_mp5)
            };

            // South face flux
            let fs = if j == 0 {
                if open_s {
                    hc * v[grid.idx_v(0, i)]
                } else {
                    0.0
                }
            } else {
                layer_face_flux_y(h, v, grid, j, i, use_mp5)
            };

            // North face flux
            let fn_ = if j + 1 == ny {
                if open_n {
                    hc * v[grid.idx_v(ny, i)]
                } else {
                    0.0
                }
            } else {
                layer_face_flux_y(h, v, grid, j + 1, i, use_mp5)
            };

            dh[k] = -((fe - fw) * inv_dx + (fn_ - fs) * inv_dy);
        }
    }
}

/// Apply closed no-normal-flow walls and coupled barotropic+baroclinic Flather/radiative
/// open boundary conditions on outer boundary faces.
#[allow(clippy::too_many_arguments)]
fn apply_velocity_bcs(
    u1: &mut [f64],
    v1: &mut [f64],
    u2: &mut [f64],
    v2: &mut [f64],
    h1: &[f64],
    h2: &[f64],
    h2_0: &[f64],
    d: &[f64],
    grid: &Grid,
    bc: &BoundaryConditionsConfig,
    g: f64,
    g_prime: f64,
    h_min: f64,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    if ny == 0 || nx == 0 {
        return;
    }

    // West boundary (i = 0, outward normal sign = -1)
    let west = &bc.sides.west;
    if !west.is_open() {
        for j in 0..ny {
            let iu = grid.idx_u(j, 0);
            u1[iu] = 0.0;
            u2[iu] = 0.0;
        }
    } else if west.kind.to_ascii_lowercase().contains("neumann") && nx >= 2 {
        for j in 0..ny {
            let iu = grid.idx_u(j, 0);
            let m = grid.mask_t[grid.idx_t(j, 0)] as f64;
            u1[iu] = m * u1[grid.idx_u(j, 1)];
            u2[iu] = m * u2[grid.idx_u(j, 1)];
        }
    } else {
        for j in 0..ny {
            let it = grid.idx_t(j, 0);
            let iu = grid.idx_u(j, 0);
            let (ub1, ub2) = modal_flather_velocity(
                -1.0,
                grid.mask_t[it],
                h1[it],
                h2[it],
                h2_0[it],
                d[it],
                g,
                g_prime,
                h_min,
            );
            u1[iu] = ub1;
            u2[iu] = ub2;
        }
    }

    // East boundary (i = nx, outward normal sign = +1)
    let east = &bc.sides.east;
    if !east.is_open() {
        for j in 0..ny {
            let iu = grid.idx_u(j, nx);
            u1[iu] = 0.0;
            u2[iu] = 0.0;
        }
    } else if east.kind.to_ascii_lowercase().contains("neumann") && nx >= 2 {
        for j in 0..ny {
            let iu = grid.idx_u(j, nx);
            let m = grid.mask_t[grid.idx_t(j, nx - 1)] as f64;
            u1[iu] = m * u1[grid.idx_u(j, nx - 1)];
            u2[iu] = m * u2[grid.idx_u(j, nx - 1)];
        }
    } else {
        for j in 0..ny {
            let it = grid.idx_t(j, nx - 1);
            let iu = grid.idx_u(j, nx);
            let (ub1, ub2) = modal_flather_velocity(
                1.0,
                grid.mask_t[it],
                h1[it],
                h2[it],
                h2_0[it],
                d[it],
                g,
                g_prime,
                h_min,
            );
            u1[iu] = ub1;
            u2[iu] = ub2;
        }
    }

    // South boundary (j = 0, outward normal sign = -1)
    let south = &bc.sides.south;
    if !south.is_open() {
        for i in 0..nx {
            let iv = grid.idx_v(0, i);
            v1[iv] = 0.0;
            v2[iv] = 0.0;
        }
    } else if south.kind.to_ascii_lowercase().contains("neumann") && ny >= 2 {
        for i in 0..nx {
            let iv = grid.idx_v(0, i);
            let m = grid.mask_t[grid.idx_t(0, i)] as f64;
            v1[iv] = m * v1[grid.idx_v(1, i)];
            v2[iv] = m * v2[grid.idx_v(1, i)];
        }
    } else {
        for i in 0..nx {
            let it = grid.idx_t(0, i);
            let iv = grid.idx_v(0, i);
            let (vb1, vb2) = modal_flather_velocity(
                -1.0,
                grid.mask_t[it],
                h1[it],
                h2[it],
                h2_0[it],
                d[it],
                g,
                g_prime,
                h_min,
            );
            v1[iv] = vb1;
            v2[iv] = vb2;
        }
    }

    // North boundary (j = ny, outward normal sign = +1)
    let north = &bc.sides.north;
    if !north.is_open() {
        for i in 0..nx {
            let iv = grid.idx_v(ny, i);
            v1[iv] = 0.0;
            v2[iv] = 0.0;
        }
    } else if north.kind.to_ascii_lowercase().contains("neumann") && ny >= 2 {
        for i in 0..nx {
            let iv = grid.idx_v(ny, i);
            let m = grid.mask_t[grid.idx_t(ny - 1, i)] as f64;
            v1[iv] = m * v1[grid.idx_v(ny - 1, i)];
            v2[iv] = m * v2[grid.idx_v(ny - 1, i)];
        }
    } else {
        for i in 0..nx {
            let it = grid.idx_t(ny - 1, i);
            let iv = grid.idx_v(ny, i);
            let (vb1, vb2) = modal_flather_velocity(
                1.0,
                grid.mask_t[it],
                h1[it],
                h2[it],
                h2_0[it],
                d[it],
                g,
                g_prime,
                h_min,
            );
            v1[iv] = vb1;
            v2[iv] = vb2;
        }
    }
}

/// Coupled barotropic + first-baroclinic Flather radiation velocity on an open boundary face.
#[inline]
#[allow(clippy::too_many_arguments)]
fn modal_flather_velocity(
    outward_sign: f64,
    mask_t: u8,
    h1: f64,
    h2: f64,
    h2_0: f64,
    d: f64,
    g: f64,
    g_prime: f64,
    h_min: f64,
) -> (f64, f64) {
    if mask_t == 0 {
        return (0.0, 0.0);
    }
    let h1_safe = h1.max(h_min);
    let h2_safe = h2.max(h_min);
    let h_tot = h1_safe + h2_safe;
    let eta1 = (h1 + h2) - d;
    let eta2 = h2 - h2_0;

    let u_bt = outward_sign * (g / h_tot).sqrt() * eta1;
    let c1 = compute_c1(g_prime, h1_safe, h2_safe);
    let u1_bc = -outward_sign * (c1 / h1_safe) * eta2;
    let u2_bc = outward_sign * (c1 / h2_safe) * eta2;
    (u_bt + u1_bc, u_bt + u2_bc)
}

/// Optional cosine-tapered sponge relaxation layers on sides where `sponge.enabled == true`.
#[allow(clippy::too_many_arguments)]
fn apply_two_layer_sponges(
    h1: &mut [f64],
    h2: &mut [f64],
    u1: &mut [f64],
    v1: &mut [f64],
    u2: &mut [f64],
    v2: &mut [f64],
    h1_0: f64,
    h2_0: &[f64],
    grid: &Grid,
    bc: &BoundaryConditionsConfig,
) {
    let ny = grid.ny;
    let nx = grid.nx;

    for side_name in ["south", "north", "west", "east"] {
        let scfg = bc.side(side_name);
        if !scfg.sponge.enabled || scfg.sponge.width_cells == 0 || scfg.sponge.gamma <= 0.0 {
            continue;
        }
        let width = scfg.sponge.width_cells;
        let gamma = scfg.sponge.gamma.clamp(0.0, 1.0);

        match side_name {
            "west" => {
                let kw = width.min(nx);
                for k in 0..kw {
                    let s = (k as f64 / width as f64).clamp(0.0, 1.0);
                    let w = gamma * 0.5 * (1.0 + (PI * s).cos());
                    for j in 0..ny {
                        let it = grid.idx_t(j, k);
                        if grid.mask_t[it] != 0 {
                            h1[it] = (1.0 - w) * h1[it] + w * h1_0;
                            h2[it] = (1.0 - w) * h2[it] + w * h2_0[it];
                        }
                        if k >= 1 {
                            let iu = grid.idx_u(j, k);
                            u1[iu] *= 1.0 - w;
                            u2[iu] *= 1.0 - w;
                        }
                    }
                }
            }
            "east" => {
                let kw = width.min(nx);
                for k in 0..kw {
                    let s = (k as f64 / width as f64).clamp(0.0, 1.0);
                    let w = gamma * 0.5 * (1.0 + (PI * s).cos());
                    let col = nx - 1 - k;
                    for j in 0..ny {
                        let it = grid.idx_t(j, col);
                        if grid.mask_t[it] != 0 {
                            h1[it] = (1.0 - w) * h1[it] + w * h1_0;
                            h2[it] = (1.0 - w) * h2[it] + w * h2_0[it];
                        }
                        if k >= 1 {
                            let iu = grid.idx_u(j, nx - k);
                            u1[iu] *= 1.0 - w;
                            u2[iu] *= 1.0 - w;
                        }
                    }
                }
            }
            "south" => {
                let kw = width.min(ny);
                for k in 0..kw {
                    let s = (k as f64 / width as f64).clamp(0.0, 1.0);
                    let w = gamma * 0.5 * (1.0 + (PI * s).cos());
                    for i in 0..nx {
                        let it = grid.idx_t(k, i);
                        if grid.mask_t[it] != 0 {
                            h1[it] = (1.0 - w) * h1[it] + w * h1_0;
                            h2[it] = (1.0 - w) * h2[it] + w * h2_0[it];
                        }
                        if k >= 1 {
                            let iv = grid.idx_v(k, i);
                            v1[iv] *= 1.0 - w;
                            v2[iv] *= 1.0 - w;
                        }
                    }
                }
            }
            "north" => {
                let kw = width.min(ny);
                for k in 0..kw {
                    let s = (k as f64 / width as f64).clamp(0.0, 1.0);
                    let w = gamma * 0.5 * (1.0 + (PI * s).cos());
                    let row = ny - 1 - k;
                    for i in 0..nx {
                        let it = grid.idx_t(row, i);
                        if grid.mask_t[it] != 0 {
                            h1[it] = (1.0 - w) * h1[it] + w * h1_0;
                            h2[it] = (1.0 - w) * h2[it] + w * h2_0[it];
                        }
                        if k >= 1 {
                            let iv = grid.idx_v(ny - k, i);
                            v1[iv] *= 1.0 - w;
                            v2[iv] *= 1.0 - w;
                        }
                    }
                }
            }
            _ => {}
        }
    }
}

/// Compute surface wind stress vector `(tau_x, tau_y)` in Pascals (N/m²).
fn compute_wind_stress_pa(physics: &PhysicsConfig) -> (f64, f64) {
    let u_w = physics.wind.u_wind;
    let v_w = physics.wind.v_wind;
    let vmod = u_w.hypot(v_w);
    if vmod <= 0.0 {
        return (0.0, 0.0);
    }
    let cd = if physics.wind.scheme.eq_ignore_ascii_case("constant_cd") {
        1.3e-3
    } else if vmod < 11.0 {
        1.2e-3
    } else if vmod <= 25.0 {
        (0.49 + 0.065 * vmod) * 1.0e-3
    } else {
        2.115e-3
    };
    let factor = physics.wind.rho_air * cd * vmod;
    (factor * u_w, factor * v_w)
}

/// Evaluate spatially varying wind stress (Pa) if `cfg.wind_pattern` is set.
fn eval_wind_stress_at_y(
    cfg: &ScenarioConfig,
    tau_x_uniform: f64,
    tau_y_uniform: f64,
    y: f64,
    y_origin: f64,
    ly: f64,
) -> (f64, f64) {
    let Some(wp) = cfg.wind_pattern.as_ref() else {
        return (tau_x_uniform, tau_y_uniform);
    };
    let kind = wp.kind.to_ascii_lowercase();
    if kind == "uniform" || ly <= 0.0 {
        return (tau_x_uniform, tau_y_uniform);
    }
    let y_norm = ((y - y_origin) / ly).clamp(0.0, 1.0);
    let tau0 = if wp.tau0 != 0.0 {
        wp.tau0
    } else {
        tau_x_uniform.hypot(tau_y_uniform)
    };
    match kind.as_str() {
        "double_gyre_sinusoidal" => {
            let lobes = wp.gyre_lobes.unwrap_or(2).max(1) as f64;
            (-tau0 * (lobes * PI * y_norm).cos(), 0.0)
        }
        "single_gyre_cosine" => (-tau0 * (PI * y_norm).cos(), 0.0),
        "zonal_channel_jet" => {
            let arg = (y_norm - 0.5) / 0.18;
            (tau0 * (-0.5 * arg * arg).exp(), 0.0)
        }
        _ => (tau_x_uniform, tau_y_uniform),
    }
}

/// Quadratic log-law bottom drag deceleration magnitude `Cd * |u| * u_comp / h`.
#[inline]
fn loglaw_drag_accel(u_comp: f64, v_perp: f64, h: f64, lb: f64, karman: f64) -> f64 {
    let speed = u_comp.hypot(v_perp);
    if speed <= 0.0 || h <= lb * 1.05 {
        return 0.0;
    }
    let ln_term = (h / lb).ln();
    if ln_term <= 0.1 {
        return 0.0;
    }
    let cd = (karman / ln_term).powi(2).min(0.05);
    cd * speed * u_comp / h
}

/// Compute layer Ertel Potential Vorticity `q = (zeta + f) / h` on T-cells via W-corners,
/// matching SHEL's `diagnostics.rs` C-grid PV discretization.
#[allow(clippy::too_many_arguments)]
fn compute_layer_pv_t(
    pv_t: &mut [f64],
    curl_w: &mut [f64],
    q_w: &mut [f64],
    h: &[f64],
    u: &[f64],
    v: &[f64],
    grid: &Grid,
    h_min: f64,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    let dx = grid.dx;
    let dy = grid.dy;
    let da = dx * dy;
    let inv_da = if da > 0.0 { 1.0 / da } else { 0.0 };
    let mu = &grid.mask_u_flux;
    let mv = &grid.mask_v_flux;

    for j in 0..=ny {
        for i in 0..=nx {
            let iw = grid.idx_w(j, i);
            let v_e = if i < nx { v[grid.idx_v(j, i)] } else { 0.0 };
            let mv_e = if i < nx { mv[grid.idx_v(j, i)] as f64 } else { 0.0 };
            let v_w = if i > 0 { v[grid.idx_v(j, i - 1)] } else { 0.0 };
            let mv_w = if i > 0 { mv[grid.idx_v(j, i - 1)] as f64 } else { 0.0 };

            let u_n = if j < ny { u[grid.idx_u(j, i)] } else { 0.0 };
            let mu_n = if j < ny { mu[grid.idx_u(j, i)] as f64 } else { 0.0 };
            let u_s = if j > 0 { u[grid.idx_u(j - 1, i)] } else { 0.0 };
            let mu_s = if j > 0 { mu[grid.idx_u(j - 1, i)] as f64 } else { 0.0 };

            curl_w[iw] = ((mv_e * v_e - mv_w * v_w) * dy - (mu_n * u_n - mu_s * u_s) * dx) * inv_da;
        }
    }

    for j in 0..=ny {
        for i in 0..=nx {
            let iw = grid.idx_w(j, i);
            let mut h_sum = 0.0;
            let mut cnt = 0.0;
            if j < ny && i < nx && grid.mask_t[grid.idx_t(j, i)] != 0 {
                h_sum += h[grid.idx_t(j, i)];
                cnt += 1.0;
            }
            if j > 0 && i < nx && grid.mask_t[grid.idx_t(j - 1, i)] != 0 {
                h_sum += h[grid.idx_t(j - 1, i)];
                cnt += 1.0;
            }
            if j < ny && i > 0 && grid.mask_t[grid.idx_t(j, i - 1)] != 0 {
                h_sum += h[grid.idx_t(j, i - 1)];
                cnt += 1.0;
            }
            if j > 0 && i > 0 && grid.mask_t[grid.idx_t(j - 1, i - 1)] != 0 {
                h_sum += h[grid.idx_t(j - 1, i - 1)];
                cnt += 1.0;
            }
            if cnt > 0.0 {
                let h_w = (h_sum / cnt).max(h_min);
                q_w[iw] = (curl_w[iw] + grid.f_w[iw]) / h_w;
            } else {
                q_w[iw] = 0.0;
            }
        }
    }

    for j in 0..ny {
        for i in 0..nx {
            let k = grid.idx_t(j, i);
            if grid.mask_t[k] != 0 {
                pv_t[k] = 0.25
                    * (q_w[grid.idx_w(j, i)]
                        + q_w[grid.idx_w(j + 1, i)]
                        + q_w[grid.idx_w(j, i + 1)]
                        + q_w[grid.idx_w(j + 1, i + 1)]);
            } else {
                pv_t[k] = 0.0;
            }
        }
    }
}
