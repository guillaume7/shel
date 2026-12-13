//! Field diagnostics (`FieldDiagnostics`), Potential Vorticity (`pv.py`),
//! and MATLAB domain-integrated scalar telemetry (`IntegratedDiagnostics.matlab_scalars`).
//!
//! Zero per-call heap allocations: writes into pre-allocated `DiagnosticsBuffers`.

use crate::config::{ScalarTelemetry, ScenarioConfig};
use crate::grid::Grid;

#[derive(Debug, Clone)]
pub struct DiagnosticsBuffers {
    pub curl_w: Vec<f64>,       // (ny + 1) * (nx + 1)
    pub shearrate_w: Vec<f64>,  // (ny + 1) * (nx + 1)
    pub q_w: Vec<f64>,          // (ny + 1) * (nx + 1) scratch for PV
    pub curl_t: Vec<f64>,       // ny * nx
    pub shearrate_t: Vec<f64>,  // ny * nx
    pub strechrate_t: Vec<f64>, // ny * nx
    pub divergence_t: Vec<f64>, // ny * nx
    pub okubo_weiss: Vec<f64>,  // ny * nx
    pub pv_t: Vec<f64>,         // ny * nx
    pub u_t: Vec<f64>,          // ny * nx
    pub v_t: Vec<f64>,          // ny * nx
    pub speed_t: Vec<f64>,      // ny * nx
    pub wet_mask: Vec<u8>,      // ny * nx (1 = wet, 0 = dry/land)
    pub telemetry: ScalarTelemetry,
}

impl DiagnosticsBuffers {
    pub fn new(grid: &Grid) -> Self {
        let nt = grid.nt();
        let nw = grid.nw();
        Self {
            curl_w: vec![0.0; nw],
            shearrate_w: vec![0.0; nw],
            q_w: vec![0.0; nw],
            curl_t: vec![0.0; nt],
            shearrate_t: vec![0.0; nt],
            strechrate_t: vec![0.0; nt],
            divergence_t: vec![0.0; nt],
            okubo_weiss: vec![0.0; nt],
            pv_t: vec![0.0; nt],
            u_t: vec![0.0; nt],
            v_t: vec![0.0; nt],
            speed_t: vec![0.0; nt],
            wet_mask: vec![1; nt],
            telemetry: ScalarTelemetry::default(),
        }
    }

    /// Approximate heap bytes owned by diagnostics buffers.
    pub fn heap_bytes(&self) -> usize {
        use std::mem::size_of;
        (self.curl_w.capacity()
            + self.shearrate_w.capacity()
            + self.q_w.capacity()
            + self.curl_t.capacity()
            + self.shearrate_t.capacity()
            + self.strechrate_t.capacity()
            + self.divergence_t.capacity()
            + self.okubo_weiss.capacity()
            + self.pv_t.capacity()
            + self.u_t.capacity()
            + self.v_t.capacity()
            + self.speed_t.capacity())
            * size_of::<f64>()
            + self.wet_mask.capacity() * size_of::<u8>()
    }
}

#[inline]
fn safe_div(num: f64, den: f64) -> f64 {
    let den_safe = if den.abs() < 1.0e-12 { 1.0e-12 } else { den };
    num / den_safe
}

/// Compute all field diagnostics and scalar telemetry in-place.
#[allow(clippy::too_many_arguments)]
pub fn compute_all_diagnostics(
    diag: &mut DiagnosticsBuffers,
    eta: &[f64],
    h: &[f64],
    u: &[f64],
    v: &[f64],
    tracer: &[f64],
    grid: &Grid,
    cfg: &ScenarioConfig,
    step_count: u64,
    sim_time: f64,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    let dx = grid.dx;
    let dy = grid.dy;
    let da = dx * dy;
    let inv_da = if da > 0.0 { 1.0 / da } else { 0.0 };
    let wd_enabled = cfg.wetting_drying.enabled;
    let h_dry = cfg.wetting_drying.h_dry;

    // Active water mask for diagnostics
    let mut wet_count = 0usize;
    for idx in 0..grid.nt() {
        let is_wet = if wd_enabled {
            grid.mask_t[idx] != 0 && h[idx] > h_dry
        } else {
            grid.mask_t[idx] != 0
        };
        diag.wet_mask[idx] = if is_wet { 1 } else { 0 };
        if is_wet {
            wet_count += 1;
        }
    }

    // Pure null-flux staggered masks (matching FieldDiagnostics.intermediates)
    let mu = &grid.mask_u_flux;
    let mv = &grid.mask_v_flux;

    // -----------------------------------------------------------------------
    // 1. W-corner vorticity (curl_w) & shear rate (shearrate_w)
    // Exact match to `fields.py:84-158`
    // -----------------------------------------------------------------------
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

            diag.curl_w[iw] =
                ((mv_e * v_e - mv_w * v_w) * dy - (mu_n * u_n - mu_s * u_s) * dx) * inv_da;
            diag.shearrate_w[iw] = ((v_e - v_w) * dy + (u_n - u_s) * dx) * inv_da;
        }
    }

    // -----------------------------------------------------------------------
    // 2. Potential vorticity on W-corners then 4-corner avg to T (`pv.py`)
    // -----------------------------------------------------------------------
    for iw in 0..grid.nw() {
        diag.q_w[iw] = diag.curl_w[iw] + grid.f_w[iw];
    }
    if ny > 1 && nx > 1 {
        for j in 1..ny {
            for i in 1..nx {
                let iw = grid.idx_w(j, i);
                let h_sum = h[grid.idx_t(j, i)]
                    + h[grid.idx_t(j - 1, i)]
                    + h[grid.idx_t(j - 1, i - 1)]
                    + h[grid.idx_t(j, i - 1)];
                diag.q_w[iw] = safe_div(4.0 * diag.q_w[iw], h_sum);
            }
        }
    }
    if ny > 0 && nx > 0 {
        diag.q_w[grid.idx_w(0, 0)] = safe_div(diag.q_w[grid.idx_w(0, 0)], h[grid.idx_t(0, 0)]);
        diag.q_w[grid.idx_w(0, nx)] = safe_div(diag.q_w[grid.idx_w(0, nx)], h[grid.idx_t(0, nx - 1)]);
        diag.q_w[grid.idx_w(ny, 0)] = safe_div(diag.q_w[grid.idx_w(ny, 0)], h[grid.idx_t(ny - 1, 0)]);
        // Exact MATLAB `computePotentialVorticity_w.m:35` parity: NE corner uses H[0, nx - 1]
        diag.q_w[grid.idx_w(ny, nx)] =
            safe_div(diag.q_w[grid.idx_w(ny, nx)], h[grid.idx_t(0, nx - 1)]);
    }
    if ny > 1 && nx > 0 {
        for j in 1..ny {
            let iw_w = grid.idx_w(j, 0);
            diag.q_w[iw_w] = safe_div(
                2.0 * diag.q_w[iw_w],
                h[grid.idx_t(j, 0)] + h[grid.idx_t(j - 1, 0)],
            );
            let iw_e = grid.idx_w(j, nx);
            diag.q_w[iw_e] = safe_div(
                2.0 * diag.q_w[iw_e],
                h[grid.idx_t(j - 1, nx - 1)] + h[grid.idx_t(j, nx - 1)],
            );
        }
    }
    if nx > 1 && ny > 0 {
        for i in 1..nx {
            let iw_s = grid.idx_w(0, i);
            diag.q_w[iw_s] = safe_div(
                2.0 * diag.q_w[iw_s],
                h[grid.idx_t(0, i)] + h[grid.idx_t(0, i - 1)],
            );
            let iw_n = grid.idx_w(ny, i);
            diag.q_w[iw_n] = safe_div(
                2.0 * diag.q_w[iw_n],
                h[grid.idx_t(ny - 1, i)] + h[grid.idx_t(ny - 1, i - 1)],
            );
        }
    }

    // -----------------------------------------------------------------------
    // 3. T-cell fields & MATLAB scalar integrals (`integrated.py:matlab_scalars`)
    // -----------------------------------------------------------------------
    let mut sum_eta = 0.0;
    let mut sum_h_wet = 0.0;
    let mut sum_ke = 0.0;
    let mut sum_pe = 0.0;
    let mut sum_sqstrain = 0.0;
    let mut sum_oweiss = 0.0;
    let mut sum_mom_u = 0.0;
    let mut sum_mom_v = 0.0;
    let mut sum_tracer_mass = 0.0;

    let mut max_eta = f64::NEG_INFINITY;
    let mut min_eta = f64::INFINITY;
    let mut max_speed = 0.0f64;
    let mut max_h_wet = 0.0f64;

    for j in 0..ny {
        for i in 0..nx {
            let it = grid.idx_t(j, i);
            let mt = diag.wet_mask[it] as f64;
            let static_mt = grid.mask_t[it] as f64;
            let h_val = h[it];
            let eta_val = eta[it];

            // T-centered velocities
            let ut = 0.5 * (u[grid.idx_u(j, i)] + u[grid.idx_u(j, i + 1)]);
            let vt = 0.5 * (v[grid.idx_v(j, i)] + v[grid.idx_v(j + 1, i)]);
            let spd = (ut * ut + vt * vt).sqrt();
            diag.u_t[it] = ut * mt;
            diag.v_t[it] = vt * mt;
            diag.speed_t[it] = spd * mt;

            // Stretch rate & divergence on T-cells
            let du_dy = (u[grid.idx_u(j, i + 1)] - u[grid.idx_u(j, i)]) * dy;
            let dv_dx = (v[grid.idx_v(j + 1, i)] - v[grid.idx_v(j, i)]) * dx;
            let stretch = static_mt * (du_dy - dv_dx) * inv_da;
            let div = static_mt * (du_dy + dv_dx) * inv_da;
            diag.strechrate_t[it] = stretch;
            diag.divergence_t[it] = div;

            // 4-corner averages from W to T
            let iw00 = grid.idx_w(j, i);
            let iw10 = grid.idx_w(j + 1, i);
            let iw01 = grid.idx_w(j, i + 1);
            let iw11 = grid.idx_w(j + 1, i + 1);

            let c00 = diag.curl_w[iw00];
            let c10 = diag.curl_w[iw10];
            let c01 = diag.curl_w[iw01];
            let c11 = diag.curl_w[iw11];
            diag.curl_t[it] = 0.25 * mt * (c00 + c10 + c01 + c11);

            let s00 = diag.shearrate_w[iw00];
            let s10 = diag.shearrate_w[iw10];
            let s01 = diag.shearrate_w[iw01];
            let s11 = diag.shearrate_w[iw11];
            diag.shearrate_t[it] = 0.25 * mt * (s00 + s10 + s01 + s11);

            // PV on T-cell (exact match to pv.py:109-111)
            diag.pv_t[it] = 0.25
                * mt
                * (diag.q_w[iw00] + diag.q_w[iw10] + diag.q_w[iw11] + diag.q_w[iw01]);

            // Quadratic strain & Okubo-Weiss (exact match to integrated.py:159-186)
            let sq_sh_00 = 0.5 * s00 * s00;
            let sq_sh_10 = 0.5 * s10 * s10;
            let sq_sh_01 = 0.5 * s01 * s01;
            let sq_sh_11 = 0.5 * s11 * s11;
            let sq_sh_t = 0.25 * static_mt * (sq_sh_00 + sq_sh_10 + sq_sh_01 + sq_sh_11);

            let enst_00 = 0.5 * c00 * c00;
            let enst_10 = 0.5 * c10 * c10;
            let enst_01 = 0.5 * c01 * c01;
            let enst_11 = 0.5 * c11 * c11;

            let ow_00 = sq_sh_00 - enst_00;
            let ow_10 = sq_sh_10 - enst_10;
            let ow_01 = sq_sh_01 - enst_01;
            let ow_11 = sq_sh_11 - enst_11;

            let sq_stretch = 0.5 * stretch * stretch * static_mt;
            let sq_div = 0.5 * div * div * static_mt;
            let sq_strain = sq_stretch + sq_sh_t;
            let ow_t = 0.25 * static_mt * (ow_00 + ow_10 + ow_01 + ow_11) + sq_stretch - sq_div;
            diag.okubo_weiss[it] = ow_t;

            // Scalar accumulations
            let h_noland = if h_val < -1.0 { 0.0 } else { h_val };
            let h_total_term = if wd_enabled {
                if static_mt > 0.0 { h_val.max(0.0) } else { 0.0 }
            } else if static_mt > 0.0 && h_val >= -1.0 {
                h_val
            } else {
                0.0
            };

            sum_eta += eta_val * static_mt;
            sum_h_wet += h_total_term;
            sum_ke += (ut * ut + vt * vt) * h_noland * static_mt;
            sum_pe += eta_val * eta_val * static_mt;
            sum_sqstrain += sq_strain;
            sum_oweiss += ow_t;
            sum_mom_u += ut * h_noland;
            sum_mom_v += vt * h_noland;
            sum_tracer_mass += tracer[it] * h_noland * static_mt;

            if mt > 0.0 {
                if eta_val > max_eta {
                    max_eta = eta_val;
                }
                if eta_val < min_eta {
                    min_eta = eta_val;
                }
                if spd > max_speed {
                    max_speed = spd;
                }
                if h_val > max_h_wet {
                    max_h_wet = h_val;
                }
            }
        }
    }

    let mut sum_enst = 0.0;
    for &c in &diag.curl_w {
        sum_enst += 0.5 * c * c;
    }

    if !max_eta.is_finite() {
        max_eta = 0.0;
    }
    if !min_eta.is_finite() {
        min_eta = 0.0;
    }

    let rho0 = cfg.physics.rho0;
    let g = cfg.physics.gravity;
    let ke = 0.5 * rho0 * da * sum_ke;
    let pe = 0.5 * rho0 * g * da * sum_pe;
    let c_max = (g * max_h_wet.max(0.0)).sqrt();
    let grid_inv = (1.0 / (dx * dx) + 1.0 / (dy * dy)).sqrt();
    let cfl = cfg.time.dt * (c_max + max_speed) * grid_inv;
    let nt = grid.nt();

    diag.telemetry = ScalarTelemetry {
        step: step_count,
        time: sim_time,
        volume: da * sum_eta,
        total_volume: da * sum_h_wet,
        kinetic_energy: ke,
        potential_energy: pe,
        total_energy: ke + pe,
        enstrophy: da * sum_enst,
        sq_strain: da * sum_sqstrain,
        okubo_weiss: da * sum_oweiss,
        momentum_u: da * sum_mom_u,
        momentum_v: da * sum_mom_v,
        max_eta,
        min_eta,
        max_speed,
        cfl,
        wet_cell_fraction: if nt == 0 {
            0.0
        } else {
            wet_count as f64 / nt as f64
        },
        tracer_mass: da * sum_tracer_mass,
    };
}
