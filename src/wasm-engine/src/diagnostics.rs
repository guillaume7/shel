//! Field diagnostics (`FieldDiagnostics`), Potential Vorticity (`pv.py`),
//! and MATLAB domain-integrated scalar telemetry (`IntegratedDiagnostics.matlab_scalars`).
//!
//! Zero per-call heap allocations: writes into pre-allocated `DiagnosticsBuffers`.

use serde::{Deserialize, Serialize};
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

/// Track 5 + Extended Non-Flat / Dry-Wet / Land-Cell WBB 4-Rate C-Grid OBC Telemetry
/// and Prognostic Sponge-Gamma Tuner.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct WbbObcTelemetry {
    pub half_stretch2: f64,
    pub half_growth2: f64,
    pub half_shear2: f64,
    pub half_spin2: f64,
    pub b_outer: f64,
    pub b_east: f64,
    pub b_north: f64,
    pub b_west: f64,
    pub b_south: f64,
    pub b_k2: f64,
    pub b_k4: f64,
    pub b_k6: f64,
    pub wbb_rel_closure: f64,
    pub collar_jump_26: f64,
    pub collar_r_26: f64,
    pub one_minus_t_26: f64,
    pub collar_mismatch_4: f64,
    pub collar_mismatch_east_4: f64,
    pub collar_mismatch_west_4: f64,
    pub collar_mismatch_north_4: f64,
    pub collar_mismatch_south_4: f64,
    pub collar_spin_frac_4: f64,
    pub is_3d_surface: bool,
    // ---- Extended Non-Flat, Dry/Wet & Land-Cell WBB Scalars ----
    /// Coastal / dry-shoreline curvature residual: B_coast = LHS_wet - B_OBC.
    pub b_coast: f64,
    /// Fraction of wet T-cells along the outer boundary collar (0..1).
    pub open_wet_fraction: f64,
    /// Total count of dry/land T-cells in the domain.
    pub dry_cell_count: usize,
    /// Mean, min, max total depth H [m] along wet outer-boundary cells.
    pub h_obc_mean: f64,
    pub h_obc_min: f64,
    pub h_obc_max: f64,
    /// Dimensionless topographic steepness alpha_topo = |grad(d)|_OBC * w_collar / H_obc_mean.
    pub alpha_topo: f64,
    /// Green-law shoaling correction factor S_{2,6} = (H_k2 / H_k6)^(3/2).
    pub shoaling_factor_26: f64,
    /// Bathymetry-normalized collar jump |S_{2,6} * B_k2 - B_k6|.
    pub collar_jump_26_topo: f64,
    /// Bathymetry-normalized relative collar reflection ratio R_{2,6}^{topo}.
    pub collar_r_26_topo: f64,
    /// Transport-weighted (U = H*u, V = H*v) outer boundary 1-form B_H and closure error.
    pub transport_b_outer: f64,
    pub transport_rel_closure: f64,
    // ---- Prognostic Regime Gate & Optimal Sponge Gamma* ----
    /// Effective gravity/baroclinic wave speed c_eff [m/s] along open boundaries.
    pub c_eff_ms: f64,
    /// Open-boundary Courant number CFL_OBC = c_eff * dt / ds.
    pub cfl_obc: f64,
    /// Rotation-to-domain number Lambda_f = |f0| * L / c_eff.
    pub lambda_f: f64,
    /// Current sponge optical depth tau_sponge = gamma * W / CFL_OBC.
    pub sponge_optical_depth: f64,
    /// Recommended optimal impedance-matched sponge damping gamma*.
    pub recommended_sponge_gamma: f64,
    /// Recommended sponge width in cells.
    pub recommended_sponge_width: usize,
    /// Recommended OBC kind ("flather" | "radiative" | "closed_freeslip").
    pub recommended_obc_kind: String,
    /// Whether tangential radiation is recommended alongside Flather.
    pub recommended_tangential_rad: bool,
    /// Prognostic regime classification ("gravity_wave" | "mesoscale_rotating" | "geostrophic_baroclinic" | "closed_basin").
    pub regime_label: String,
    /// True if current sponge acts as a virtual wall (tau_sponge > 2.0) or R_{2,6}^{topo} > 0.35.
    pub virtual_wall_warning: bool,
    /// Active model mode ("2d_barotropic" | "2.5d_two_layer" | "3d_baroclinic").
    pub mode_tag: String,
}

#[derive(Debug, Clone, Default)]
struct WbbBox {
    half_stretch2: f64,
    half_growth2: f64,
    half_shear2: f64,
    half_spin2: f64,
    b_east: f64,
    b_north: f64,
    b_west: f64,
    b_south: f64,
    rhs: f64,
    rel_closure: f64,
}

fn eval_wbb_box(
    u: &[f64],
    v: &[f64],
    nx: usize,
    dx: f64,
    dy: f64,
    i0: usize,
    i1: usize,
    j0: usize,
    j1: usize,
) -> WbbBox {
    if i1 <= i0 + 1 || j1 <= j0 + 1 {
        return WbbBox::default();
    }
    let da = dx * dy;
    let inv_dx = 1.0 / dx;
    let inv_dy = 1.0 / dy;
    let nu_stride = nx + 1;
    let iu = |j: usize, i: usize| j * nu_stride + i;
    let iv = |j: usize, i: usize| j * nx + i;

    let mut s_st = 0.0;
    let mut s_gr = 0.0;
    for j in j0..j1 {
        for i in i0..i1 {
            let du_dx = (u[iu(j, i + 1)] - u[iu(j, i)]) * inv_dx;
            let dv_dy = (v[iv(j + 1, i)] - v[iv(j, i)]) * inv_dy;
            let st = du_dx - dv_dy;
            let gr = du_dx + dv_dy;
            s_st += st * st;
            s_gr += gr * gr;
        }
    }
    let mut s_sh = 0.0;
    let mut s_sp = 0.0;
    for j in (j0 + 1)..j1 {
        for i in (i0 + 1)..i1 {
            let dv_dx = (v[iv(j, i)] - v[iv(j, i - 1)]) * inv_dx;
            let du_dy = (u[iu(j, i)] - u[iu(j - 1, i)]) * inv_dy;
            let sh = dv_dx + du_dy;
            let sp = dv_dx - du_dy;
            s_sh += sh * sh;
            s_sp += sp * sp;
        }
    }

    let mut b_east = 0.0;
    for j in (j0 + 1)..j1 {
        b_east += v[iv(j, i1 - 1)] * (u[iu(j, i1)] - u[iu(j - 1, i1)]);
    }
    for j in j0..j1 {
        b_east -= u[iu(j, i1)] * (v[iv(j + 1, i1 - 1)] - v[iv(j, i1 - 1)]);
    }

    let mut b_west = 0.0;
    for j in (j0 + 1)..j1 {
        b_west -= v[iv(j, i0)] * (u[iu(j, i0)] - u[iu(j - 1, i0)]);
    }
    for j in j0..j1 {
        b_west += u[iu(j, i0)] * (v[iv(j + 1, i0)] - v[iv(j, i0)]);
    }

    let mut b_north = 0.0;
    for i in (i0 + 1)..i1 {
        b_north += u[iu(j1 - 1, i)] * (v[iv(j1, i)] - v[iv(j1, i - 1)]);
    }
    for i in i0..i1 {
        b_north -= v[iv(j1, i)] * (u[iu(j1 - 1, i + 1)] - u[iu(j1 - 1, i)]);
    }

    let mut b_south = 0.0;
    for i in (i0 + 1)..i1 {
        b_south -= u[iu(j0, i)] * (v[iv(j0, i)] - v[iv(j0, i - 1)]);
    }
    for i in i0..i1 {
        b_south += v[iv(j0, i)] * (u[iu(j0, i + 1)] - u[iu(j0, i)]);
    }

    let half_stretch2 = 0.5 * s_st * da;
    let half_growth2 = 0.5 * s_gr * da;
    let half_shear2 = 0.5 * s_sh * da;
    let half_spin2 = 0.5 * s_sp * da;
    let lhs = (half_stretch2 - half_growth2) + (half_shear2 - half_spin2);
    let rhs = b_east + b_north + b_west + b_south;
    let scale = half_stretch2 + half_growth2 + half_shear2 + half_spin2 + 1.0e-30;

    WbbBox {
        half_stretch2,
        half_growth2,
        half_shear2,
        half_spin2,
        b_east,
        b_north,
        b_west,
        b_south,
        rhs,
        rel_closure: (lhs - rhs).abs() / scale,
    }
}

/// Compute exact discrete C-grid 4-rate WBB OBC telemetry for any `(u, v)` slice pair
/// (flat-bottom legacy wrapper).
pub fn compute_wbb_obc_telemetry(
    u: &[f64],
    v: &[f64],
    grid: &Grid,
    is_3d_surface: bool,
) -> WbbObcTelemetry {
    let nt = grid.nt();
    let h_flat = vec![50.0; nt];
    let d_flat = vec![50.0; nt];
    compute_wbb_obc_telemetry_extended(
        u,
        v,
        &h_flat,
        &d_flat,
        &grid.mask_t,
        grid,
        None,
        is_3d_surface,
        if is_3d_surface { "3d_baroclinic" } else { "2d_barotropic" },
    )
}

/// Compute extended Track 5 WBB OBC diagnostic & prognostic telemetry for arbitrary
/// **non-flat bathymetry**, **dry/wet dynamic cells**, and **land masks** across
/// 2D barotropic, 2.5D two-layer, and 3D baroclinic non-planetary modes.
#[allow(clippy::too_many_arguments)]
pub fn compute_wbb_obc_telemetry_extended(
    u: &[f64],
    v: &[f64],
    h: &[f64],
    d: &[f64],
    wet_mask: &[u8],
    grid: &Grid,
    cfg: Option<&ScenarioConfig>,
    is_3d_surface: bool,
    mode_tag: &str,
) -> WbbObcTelemetry {
    let nx = grid.nx;
    let ny = grid.ny;
    let dx = grid.dx;
    let dy = grid.dy;
    let da = dx * dy;
    let inv_dx = 1.0 / dx;
    let inv_dy = 1.0 / dy;

    // 1. Mask-gated velocity arrays (strictly 0 on dry/land faces so dry-land theorem holds)
    let mut u_wet = vec![0.0; grid.nu()];
    for j in 0..ny {
        for i in 0..=nx {
            let iu = grid.idx_u(j, i);
            let wet_face = if i == 0 {
                wet_mask[grid.idx_t(j, 0)] != 0
            } else if i == nx {
                wet_mask[grid.idx_t(j, nx - 1)] != 0
            } else {
                wet_mask[grid.idx_t(j, i - 1)] != 0 && wet_mask[grid.idx_t(j, i)] != 0
            };
            if wet_face && grid.mask_u_flux[iu] != 0 {
                u_wet[iu] = u[iu];
            }
        }
    }
    let mut v_wet = vec![0.0; grid.nv()];
    for j in 0..=ny {
        for i in 0..nx {
            let iv = grid.idx_v(j, i);
            let wet_face = if j == 0 {
                wet_mask[grid.idx_t(0, i)] != 0
            } else if j == ny {
                wet_mask[grid.idx_t(ny - 1, i)] != 0
            } else {
                wet_mask[grid.idx_t(j - 1, i)] != 0 && wet_mask[grid.idx_t(j, i)] != 0
            };
            if wet_face && grid.mask_v_flux[iv] != 0 {
                v_wet[iv] = v[iv];
            }
        }
    }

    // 2. Exact nested WBB boxes on mask-gated velocity
    let w0 = eval_wbb_box(&u_wet, &v_wet, nx, dx, dy, 0, nx, 0, ny);
    let w2 = if nx > 6 && ny > 6 {
        eval_wbb_box(&u_wet, &v_wet, nx, dx, dy, 2, nx - 2, 2, ny - 2)
    } else {
        WbbBox::default()
    };
    let w4 = if nx > 10 && ny > 10 {
        eval_wbb_box(&u_wet, &v_wet, nx, dx, dy, 4, nx - 4, 4, ny - 4)
    } else {
        WbbBox::default()
    };
    let w6 = if nx > 14 && ny > 14 {
        eval_wbb_box(&u_wet, &v_wet, nx, dx, dy, 6, nx - 6, 6, ny - 6)
    } else {
        WbbBox::default()
    };

    // 3. Dry/land coastal curvature residual: B_coast = LHS_wet_interior - B_outer
    // Compute LHS strictly over wet T-cells and all-wet interior W-corners
    let mut lhs_wet = 0.0;
    let mut dry_cell_count = 0usize;
    for j in 0..ny {
        for i in 0..nx {
            let it = grid.idx_t(j, i);
            if wet_mask[it] == 0 {
                dry_cell_count += 1;
                continue;
            }
            let du_dx = (u_wet[grid.idx_u(j, i + 1)] - u_wet[grid.idx_u(j, i)]) * inv_dx;
            let dv_dy = (v_wet[grid.idx_v(j + 1, i)] - v_wet[grid.idx_v(j, i)]) * inv_dy;
            let st = du_dx - dv_dy;
            let gr = du_dx + dv_dy;
            lhs_wet += 0.5 * (st * st - gr * gr) * da;
        }
    }
    for j in 1..ny {
        for i in 1..nx {
            let all_wet = wet_mask[grid.idx_t(j, i)] != 0
                && wet_mask[grid.idx_t(j - 1, i)] != 0
                && wet_mask[grid.idx_t(j, i - 1)] != 0
                && wet_mask[grid.idx_t(j - 1, i - 1)] != 0;
            if !all_wet {
                continue;
            }
            let dv_dx = (v_wet[grid.idx_v(j, i)] - v_wet[grid.idx_v(j, i - 1)]) * inv_dx;
            let du_dy = (u_wet[grid.idx_u(j, i)] - u_wet[grid.idx_u(j - 1, i)]) * inv_dy;
            let sh = dv_dx + du_dy;
            let sp = dv_dx - du_dy;
            lhs_wet += 0.5 * (sh * sh - sp * sp) * da;
        }
    }
    let b_coast = lhs_wet - w0.rhs;

    // 4. Transport-weighted WBB (U = H * u, V = H * v) for non-flat bathymetry
    let mut hu_wet = vec![0.0; grid.nu()];
    for j in 0..ny {
        for i in 0..=nx {
            let iu = grid.idx_u(j, i);
            let h_f = if i == 0 {
                h[grid.idx_t(j, 0)]
            } else if i == nx {
                h[grid.idx_t(j, nx - 1)]
            } else {
                0.5 * (h[grid.idx_t(j, i - 1)] + h[grid.idx_t(j, i)])
            };
            hu_wet[iu] = h_f.max(0.0) * u_wet[iu];
        }
    }
    let mut hv_wet = vec![0.0; grid.nv()];
    for j in 0..=ny {
        for i in 0..nx {
            let iv = grid.idx_v(j, i);
            let h_f = if j == 0 {
                h[grid.idx_t(0, i)]
            } else if j == ny {
                h[grid.idx_t(ny - 1, i)]
            } else {
                0.5 * (h[grid.idx_t(j - 1, i)] + h[grid.idx_t(j, i)])
            };
            hv_wet[iv] = h_f.max(0.0) * v_wet[iv];
        }
    }
    let w0_tr = eval_wbb_box(&hu_wet, &hv_wet, nx, dx, dy, 0, nx, 0, ny);

    // 5. Open-boundary depth, wet fraction, topographic steepness, and Green-law shoaling S_{2,6}
    let ring_mean_depth = |k: usize| -> (f64, f64, f64, usize, usize) {
        let mut sum_h = 0.0;
        let mut min_h = f64::INFINITY;
        let mut max_h = 0.0f64;
        let mut wet_n = 0usize;
        let mut tot_n = 0usize;
        if nx <= 2 * k || ny <= 2 * k {
            return (0.0, 0.0, 0.0, 0, 0);
        }
        let i_min = k;
        let i_max = nx - 1 - k;
        let j_min = k;
        let j_max = ny - 1 - k;
        let mut visit = |j: usize, i: usize| {
            tot_n += 1;
            let it = grid.idx_t(j, i);
            if wet_mask[it] != 0 && h[it] > 0.0 {
                let hv = h[it];
                sum_h += hv;
                if hv < min_h { min_h = hv; }
                if hv > max_h { max_h = hv; }
                wet_n += 1;
            }
        };
        for i in i_min..=i_max {
            visit(j_min, i);
            if j_max > j_min { visit(j_max, i); }
        }
        if j_max > j_min + 1 {
            for j in (j_min + 1)..j_max {
                visit(j, i_min);
                if i_max > i_min { visit(j, i_max); }
            }
        }
        if wet_n > 0 {
            (sum_h / wet_n as f64, min_h, max_h, wet_n, tot_n)
        } else {
            (0.0, 0.0, 0.0, 0, tot_n)
        }
    };

    let (h_obc_mean, h_obc_min, h_obc_max, obc_wet, obc_tot) = ring_mean_depth(0);
    let open_wet_fraction = if obc_tot > 0 { obc_wet as f64 / obc_tot as f64 } else { 1.0 };
    let (h_k2, _, _, _, _) = ring_mean_depth(2);
    let (h_k6, _, _, _, _) = ring_mean_depth(6);
    let shoaling_factor_26 = if h_k2 > 1e-6 && h_k6 > 1e-6 {
        (h_k2 / h_k6).powf(1.5)
    } else {
        1.0
    };

    // Mean topographic gradient along outer collar (depth d)
    let mut grad_d_sum = 0.0;
    let mut grad_d_cnt = 0usize;
    for j in 1..(ny.saturating_sub(1)) {
        for i in 1..(nx.saturating_sub(1)) {
            let near_edge = i <= 6 || i + 6 >= nx || j <= 6 || j + 6 >= ny;
            if !near_edge || wet_mask[grid.idx_t(j, i)] == 0 {
                continue;
            }
            let ddx = (d[grid.idx_t(j, i + 1)] - d[grid.idx_t(j, i - 1)]) * (0.5 * inv_dx);
            let ddy = (d[grid.idx_t(j + 1, i)] - d[grid.idx_t(j - 1, i)]) * (0.5 * inv_dy);
            grad_d_sum += (ddx * ddx + ddy * ddy).sqrt();
            grad_d_cnt += 1;
        }
    }
    let ds = 0.5 * (dx + dy);
    let alpha_topo = if grad_d_cnt > 0 && h_obc_mean > 1e-6 {
        (grad_d_sum / grad_d_cnt as f64) * (6.0 * ds) / h_obc_mean
    } else {
        0.0
    };

    // 6. Collar jumps (raw + bathymetry-normalized via Green's law)
    let collar_jump_26 = (w2.rhs - w6.rhs).abs();
    let r26_floor = (w0.rhs.abs() * 1.0e-3).max(1.0e-10);
    let collar_r_26 = if w6.rhs.abs() > r26_floor {
        (collar_jump_26 / w6.rhs.abs()).min(10.0)
    } else {
        0.0
    };
    let one_minus_t_26 = if w6.rhs.abs() > r26_floor {
        1.0 - (w2.rhs / w6.rhs)
    } else {
        0.0
    };
    let collar_jump_26_topo = (shoaling_factor_26 * w2.rhs - w6.rhs).abs();
    let collar_r_26_topo = if w6.rhs.abs() > r26_floor {
        (collar_jump_26_topo / w6.rhs.abs()).min(10.0)
    } else {
        0.0
    };

    let col_st = (w0.half_stretch2 - w4.half_stretch2).max(0.0);
    let col_sh = (w0.half_shear2 - w4.half_shear2).max(0.0);
    let col_sp = (w0.half_spin2 - w4.half_spin2).max(0.0);
    let col_gr = (w0.half_growth2 - w4.half_growth2).max(0.0);
    let col_tot = col_st + col_sh + col_sp + col_gr + 1.0e-30;

    // 7. Prognostic Regime Gate & Impedance-Matched Sponge Gamma*
    let g = cfg.map(|c| c.physics.gravity).unwrap_or(9.81);
    let dt = cfg.map(|c| c.time.dt).unwrap_or(4.0);
    let f0_abs = cfg
        .map(|c| if c.physics.coriolis.enabled { c.physics.coriolis.f0.abs() } else { 0.0 })
        .unwrap_or(0.0);
    let h_eff = h_obc_mean.max(1.0);
    let c0 = (g * h_eff).sqrt();
    let c_eff_ms = if mode_tag == "2.5d_two_layer" {
        if let Some(tl) = cfg.and_then(|c| c.two_layer.as_ref()) {
            let g_prime = g * (tl.rho2 - tl.rho1).max(0.1) / tl.rho2.max(1000.0);
            let h1 = tl.upper_layer_rest_depth.min(0.8 * h_eff).max(1.0);
            let h2 = (h_eff - h1).max(1.0);
            let c1 = (g_prime * h1 * h2 / (h1 + h2)).sqrt();
            // Harmonic/geometric blend of barotropic and internal wave speeds
            (c0 * c1).sqrt().max(c1)
        } else {
            c0
        }
    } else if mode_tag == "3d_baroclinic" {
        // Baroclinic first-mode blend with barotropic c0
        let c1_est = (0.01 * h_eff / std::f64::consts::PI).max(0.5);
        (c0 * c1_est).sqrt().max(c1_est)
    } else {
        c0
    };

    let cfl_obc = (c_eff_ms * dt / ds).max(1.0e-6);
    let l_dom = ((nx as f64) * dx).min((ny as f64) * dy);
    let lambda_f = f0_abs * l_dom / c_eff_ms.max(1e-6);

    // Check current sponge parameters across open sides
    let (any_open, cur_gamma, cur_width) = if let Some(c) = cfg {
        let sides = [
            &c.boundary_conditions.sides.north,
            &c.boundary_conditions.sides.south,
            &c.boundary_conditions.sides.east,
            &c.boundary_conditions.sides.west,
        ];
        let mut open = false;
        let mut g_max = 0.0f64;
        let mut w_max = 0usize;
        for s in sides {
            if s.is_open() {
                open = true;
                if s.sponge.enabled {
                    g_max = g_max.max(s.sponge.gamma);
                    w_max = w_max.max(s.sponge.width_cells);
                }
            }
        }
        (open, g_max, w_max)
    } else {
        (true, 0.0, 0)
    };

    let sponge_optical_depth = if cur_width > 0 && cur_gamma > 0.0 {
        cur_gamma * (cur_width as f64) / cfl_obc
    } else {
        0.0
    };

    let (regime_label, recommended_obc_kind, recommended_tangential_rad, recommended_sponge_width) =
        if !any_open {
            ("closed_basin", "closed_freeslip", false, 0usize)
        } else if lambda_f >= 1.5 || mode_tag != "2d_barotropic" {
            ("geostrophic_baroclinic", "flather", true, (nx.min(ny) / 8).clamp(6, 10))
        } else if lambda_f >= 0.25 {
            ("mesoscale_rotating", "flather", true, (nx.min(ny) / 8).clamp(6, 8))
        } else {
            ("gravity_wave", "flather", false, (nx.min(ny) / 10).clamp(4, 6))
        };

    // Impedance-matched optimal sponge gamma*: tau* = 0.45 / (1 + 0.5 * alpha_topo)
    let recommended_sponge_gamma = if recommended_sponge_width > 0 {
        let tau_star = 0.45 / (1.0 + 0.5 * alpha_topo);
        ((tau_star * cfl_obc) / (recommended_sponge_width as f64)).clamp(0.001, 0.05)
    } else {
        0.0
    };

    let virtual_wall_warning = sponge_optical_depth > 2.0 || collar_r_26_topo > 0.35;

    WbbObcTelemetry {
        half_stretch2: w0.half_stretch2,
        half_growth2: w0.half_growth2,
        half_shear2: w0.half_shear2,
        half_spin2: w0.half_spin2,
        b_outer: w0.rhs,
        b_east: w0.b_east,
        b_north: w0.b_north,
        b_west: w0.b_west,
        b_south: w0.b_south,
        b_k2: w2.rhs,
        b_k4: w4.rhs,
        b_k6: w6.rhs,
        wbb_rel_closure: w0.rel_closure,
        collar_jump_26,
        collar_r_26,
        one_minus_t_26,
        collar_mismatch_4: (w0.rhs - w4.rhs).abs(),
        collar_mismatch_east_4: (w0.b_east - w4.b_east).abs(),
        collar_mismatch_west_4: (w0.b_west - w4.b_west).abs(),
        collar_mismatch_north_4: (w0.b_north - w4.b_north).abs(),
        collar_mismatch_south_4: (w0.b_south - w4.b_south).abs(),
        collar_spin_frac_4: col_sp / col_tot,
        is_3d_surface,
        b_coast,
        open_wet_fraction,
        dry_cell_count,
        h_obc_mean,
        h_obc_min,
        h_obc_max,
        alpha_topo,
        shoaling_factor_26,
        collar_jump_26_topo,
        collar_r_26_topo,
        transport_b_outer: w0_tr.rhs,
        transport_rel_closure: w0_tr.rel_closure,
        c_eff_ms,
        cfl_obc,
        lambda_f,
        sponge_optical_depth,
        recommended_sponge_gamma,
        recommended_sponge_width,
        recommended_obc_kind: recommended_obc_kind.to_string(),
        recommended_tangential_rad,
        regime_label: regime_label.to_string(),
        virtual_wall_warning,
        mode_tag: mode_tag.to_string(),
    }
}

#[cfg(test)]
mod wbb_extended_tests {
    use super::*;
    use crate::config::{CoriolisConfig, GridConfig};

    fn make_wbb_grid(nx: usize, ny: usize, dx: f64) -> Grid {
        let gcfg = GridConfig { nx, ny, dx, dy: dx, x_origin: 0.0, y_origin: 0.0 };
        let cor = CoriolisConfig {
            enabled: true,
            mode: "f_plane".to_string(),
            f0: 1.0e-3,
            beta: 0.0,
            latitude_deg: None,
        };
        Grid::new(&gcfg, &cor)
    }

    #[test]
    fn test_wbb_extended_nonflat_and_dryland_closure() {
        let grid = make_wbb_grid(32, 32, 1000.0);
        let nt = grid.nt();
        let mut h = vec![50.0; nt];
        let mut d = vec![50.0; nt];
        let mut wet_mask = vec![1u8; nt];
        // Non-flat sloping shelf + jagged dry island + drying shoal
        for j in 0..32 {
            for i in 0..32 {
                let it = grid.idx_t(j, i);
                let depth = 20.0 + 2.0 * (i as f64) + 0.5 * (j as f64);
                d[it] = depth;
                h[it] = depth;
                if (i >= 12 && i <= 16 && j >= 12 && j <= 16) || (i == 4 && j == 15) {
                    wet_mask[it] = 0;
                    h[it] = 0.0;
                }
            }
        }
        // Smooth swirling velocity field
        let mut u = vec![0.0; grid.nu()];
        let mut v = vec![0.0; grid.nv()];
        for j in 0..32 {
            for i in 0..=32 {
                let x = (i as f64) / 32.0;
                let y = (j as f64 + 0.5) / 32.0;
                u[grid.idx_u(j, i)] = 0.5 * (std::f64::consts::TAU * x).sin() * (std::f64::consts::TAU * y).cos();
            }
        }
        for j in 0..=32 {
            for i in 0..32 {
                let x = (i as f64 + 0.5) / 32.0;
                let y = (j as f64) / 32.0;
                v[grid.idx_v(j, i)] = -0.5 * (std::f64::consts::TAU * x).cos() * (std::f64::consts::TAU * y).sin();
            }
        }

        let tel = compute_wbb_obc_telemetry_extended(
            &u, &v, &h, &d, &wet_mask, &grid, None, false, "2d_barotropic",
        );
        // 1. Exact masked WBB closure
        assert!(tel.wbb_rel_closure < 1e-13, "wbb_rel_closure = {}", tel.wbb_rel_closure);
        // 2. Exact transport-weighted WBB closure on non-flat bathymetry
        assert!(
            tel.transport_rel_closure < 1e-13,
            "transport_rel_closure = {}",
            tel.transport_rel_closure
        );
        // 3. Dry island detected and topographic steepness > 0
        assert_eq!(tel.dry_cell_count, 26);
        assert!(tel.alpha_topo > 0.05, "alpha_topo = {}", tel.alpha_topo);
        assert!(tel.recommended_sponge_gamma > 0.001 && tel.recommended_sponge_gamma < 0.05);
    }
}
