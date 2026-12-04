//! A4: Live Step-by-Step Momentum RHS Force-Balance & Wake/Channel Diagnostics.
//!
//! Decomposes the conservative Arakawa C-grid momentum tendencies (`momentum::compute_momentum_rhs`)
//! into their 6 exact discrete physical terms:
//!   1. Barotropic Pressure Gradient (`pg`)
//!   2. Coriolis (`cor`)
//!   3. Nonlinear Advection (`adv`)
//!   4. Horizontal Viscosity (`visc`)
//!   5. Surface Wind Stress (`wind`)
//!   6. Bottom Drag (`bot`)
//!
//! Zero heap allocation and zero runtime cost when `enabled == false`.

use crate::config::PhysicsConfig;
use crate::grid::Grid;
use crate::momentum::{apply_nonreversing_limiter, bottomstress_loglaw_point, compute_wind_stress};

/// Pre-allocated buffers for live momentum RHS force-balance diagnostics.
///
/// When `enabled == false`, all vectors remain empty (`len() == 0`), incurring
/// zero heap allocation and zero per-step computation cost.
#[derive(Debug, Clone)]
pub struct RhsDiagnosticsBuffers {
    pub enabled: bool,

    // 14 T-cell acceleration & dimensionless balance fields (CONTRACTS_V2 IDs 20..=33)
    pub pg_x: Vec<f64>,
    pub pg_y: Vec<f64>,
    pub cor_x: Vec<f64>,
    pub cor_y: Vec<f64>,
    pub adv_x: Vec<f64>,
    pub adv_y: Vec<f64>,
    pub visc_x: Vec<f64>,
    pub visc_y: Vec<f64>,
    pub wind_x: Vec<f64>,
    pub wind_y: Vec<f64>,
    pub bot_x: Vec<f64>,
    pub bot_y: Vec<f64>,
    pub geostrophic_residual: Vec<f64>,
    pub rossby_local: Vec<f64>,

    // U-face transport tendency decomposition (`ny * (nx + 1)`)
    pub ru_pg: Vec<f64>,
    pub ru_cor: Vec<f64>,
    pub ru_adv: Vec<f64>,
    pub ru_visc: Vec<f64>,
    pub ru_wind: Vec<f64>,
    pub ru_bot: Vec<f64>,

    // V-face transport tendency decomposition (`(ny + 1) * nx`)
    pub rv_pg: Vec<f64>,
    pub rv_cor: Vec<f64>,
    pub rv_adv: Vec<f64>,
    pub rv_visc: Vec<f64>,
    pub rv_wind: Vec<f64>,
    pub rv_bot: Vec<f64>,

    // Scratch buffers for biharmonic viscosity operator (empty when disabled)
    lap_u_scratch: Vec<f64>,
    lap_v_scratch: Vec<f64>,
}

impl Default for RhsDiagnosticsBuffers {
    fn default() -> Self {
        Self::new_disabled()
    }
}

impl RhsDiagnosticsBuffers {
    /// Construct a disabled diagnostics buffer set with zero heap allocations.
    pub fn new_disabled() -> Self {
        Self {
            enabled: false,
            pg_x: Vec::new(),
            pg_y: Vec::new(),
            cor_x: Vec::new(),
            cor_y: Vec::new(),
            adv_x: Vec::new(),
            adv_y: Vec::new(),
            visc_x: Vec::new(),
            visc_y: Vec::new(),
            wind_x: Vec::new(),
            wind_y: Vec::new(),
            bot_x: Vec::new(),
            bot_y: Vec::new(),
            geostrophic_residual: Vec::new(),
            rossby_local: Vec::new(),
            ru_pg: Vec::new(),
            ru_cor: Vec::new(),
            ru_adv: Vec::new(),
            ru_visc: Vec::new(),
            ru_wind: Vec::new(),
            ru_bot: Vec::new(),
            rv_pg: Vec::new(),
            rv_cor: Vec::new(),
            rv_adv: Vec::new(),
            rv_visc: Vec::new(),
            rv_wind: Vec::new(),
            rv_bot: Vec::new(),
            lap_u_scratch: Vec::new(),
            lap_v_scratch: Vec::new(),
        }
    }

    /// Enable or disable RHS force-balance diagnostics.
    ///
    /// - When `enabled == true`, allocates/resizes all T-cell and U/V-face buffers for `grid`.
    /// - When `enabled == false`, releases all buffer memory so `len() == 0`.
    pub fn set_enabled(&mut self, enabled: bool, grid: &Grid) {
        self.enabled = enabled;
        if !enabled {
            *self = Self::new_disabled();
            return;
        }
        let nt = grid.nt();
        let nu = grid.nu();
        let nv = grid.nv();

        resize_zero(&mut self.pg_x, nt);
        resize_zero(&mut self.pg_y, nt);
        resize_zero(&mut self.cor_x, nt);
        resize_zero(&mut self.cor_y, nt);
        resize_zero(&mut self.adv_x, nt);
        resize_zero(&mut self.adv_y, nt);
        resize_zero(&mut self.visc_x, nt);
        resize_zero(&mut self.visc_y, nt);
        resize_zero(&mut self.wind_x, nt);
        resize_zero(&mut self.wind_y, nt);
        resize_zero(&mut self.bot_x, nt);
        resize_zero(&mut self.bot_y, nt);
        resize_zero(&mut self.geostrophic_residual, nt);
        resize_zero(&mut self.rossby_local, nt);

        resize_zero(&mut self.ru_pg, nu);
        resize_zero(&mut self.ru_cor, nu);
        resize_zero(&mut self.ru_adv, nu);
        resize_zero(&mut self.ru_visc, nu);
        resize_zero(&mut self.ru_wind, nu);
        resize_zero(&mut self.ru_bot, nu);

        resize_zero(&mut self.rv_pg, nv);
        resize_zero(&mut self.rv_cor, nv);
        resize_zero(&mut self.rv_adv, nv);
        resize_zero(&mut self.rv_visc, nv);
        resize_zero(&mut self.rv_wind, nv);
        resize_zero(&mut self.rv_bot, nv);

        resize_zero(&mut self.lap_u_scratch, nu);
        resize_zero(&mut self.lap_v_scratch, nv);
    }

    /// Copy one of the 14 RHS diagnostic T-cell fields (`field_id` in `20..=33`) into `out` as `f32`.
    ///
    /// Returns `true` if `enabled == true`, `field_id` is in `20..=33`, and `out` has sufficient length.
    pub fn copy_field_f32(&self, field_id: u32, out: &mut [f32]) -> bool {
        if !self.enabled {
            return false;
        }
        let src: &[f64] = match field_id {
            20 => &self.pg_x,
            21 => &self.pg_y,
            22 => &self.cor_x,
            23 => &self.cor_y,
            24 => &self.adv_x,
            25 => &self.adv_y,
            26 => &self.visc_x,
            27 => &self.visc_y,
            28 => &self.wind_x,
            29 => &self.wind_y,
            30 => &self.bot_x,
            31 => &self.bot_y,
            32 => &self.geostrophic_residual,
            33 => &self.rossby_local,
            _ => return false,
        };
        if src.is_empty() || out.len() < src.len() {
            return false;
        }
        for (dst, &val) in out.iter_mut().zip(src.iter()) {
            *dst = val as f32;
        }
        true
    }
}

#[inline]
fn resize_zero(buf: &mut Vec<f64>, len: usize) {
    if buf.len() != len {
        buf.resize(len, 0.0);
    }
    buf.fill(0.0);
}

/// Decompose the C-grid momentum RHS into its 6 exact discrete transport terms on U/V faces,
/// convert to accelerations `[m/s^2]` by dividing by local face depth `H_u, H_v`,
/// interpolate to T-cells, and compute `geostrophic_residual` and `rossby_local`.
///
/// Does zero work and returns immediately if `!buf.enabled`.
#[allow(clippy::too_many_arguments)]
pub fn compute_rhs_balance(
    buf: &mut RhsDiagnosticsBuffers,
    eta: &[f64],
    h: &[f64],
    u: &[f64],
    v: &[f64],
    h_old: &[f64],
    u_old: &[f64],
    v_old: &[f64],
    face_mask_u: &[u8],
    face_mask_v: &[u8],
    grid: &Grid,
    physics: &PhysicsConfig,
) {
    if !buf.enabled {
        return;
    }

    let ny = grid.ny;
    let nx = grid.nx;
    let nt = grid.nt();
    let nu_len = grid.nu();
    let nv_len = grid.nv();

    // Ensure buffer sizes match the grid if grid changed while enabled
    if buf.pg_x.len() != nt || buf.ru_pg.len() != nu_len || buf.rv_pg.len() != nv_len {
        buf.set_enabled(true, grid);
    }

    // Zero all U/V-face term buffers
    buf.ru_pg.fill(0.0);
    buf.ru_cor.fill(0.0);
    buf.ru_adv.fill(0.0);
    buf.ru_visc.fill(0.0);
    buf.ru_wind.fill(0.0);
    buf.ru_bot.fill(0.0);

    buf.rv_pg.fill(0.0);
    buf.rv_cor.fill(0.0);
    buf.rv_adv.fill(0.0);
    buf.rv_visc.fill(0.0);
    buf.rv_wind.fill(0.0);
    buf.rv_bot.fill(0.0);

    let dx = grid.dx;
    let dy = grid.dy;
    let inv_dx = 1.0 / dx;
    let inv_dy = 1.0 / dy;
    let g = physics.gravity;

    // -----------------------------------------------------------------------
    // 1. Pressure gradient: -g * H_face * grad(eta)
    // -----------------------------------------------------------------------
    for j in 0..ny {
        for i in 1..nx {
            let iu = grid.idx_u(j, i);
            let m = face_mask_u[iu] as f64;
            if m != 0.0 {
                let it_r = grid.idx_t(j, i);
                let it_l = grid.idx_t(j, i - 1);
                let h_u = 0.5 * (h[it_r] + h[it_l]);
                let d_eta_dx = (eta[it_r] - eta[it_l]) * inv_dx;
                buf.ru_pg[iu] = m * (-g * h_u * d_eta_dx);
            }
        }
    }
    for j in 1..ny {
        for i in 0..nx {
            let iv = grid.idx_v(j, i);
            let m = face_mask_v[iv] as f64;
            if m != 0.0 {
                let it_n = grid.idx_t(j, i);
                let it_s = grid.idx_t(j - 1, i);
                let h_v = 0.5 * (h[it_n] + h[it_s]);
                let d_eta_dy = (eta[it_n] - eta[it_s]) * inv_dy;
                buf.rv_pg[iv] = m * (-g * h_v * d_eta_dy);
            }
        }
    }

    // -----------------------------------------------------------------------
    // 2. Advection (exact match to momentum.rs centered MATLAB or 1st-order upwind)
    // -----------------------------------------------------------------------
    if physics.advection.enabled {
        if physics.advection.scheme.eq_ignore_ascii_case("upwind_first") {
            compute_advection_upwind_first(
                &mut buf.ru_adv,
                &mut buf.rv_adv,
                h,
                u,
                v,
                face_mask_u,
                face_mask_v,
                grid,
            );
        } else {
            compute_advection_centered_matlab(
                &mut buf.ru_adv,
                &mut buf.rv_adv,
                h,
                u,
                v,
                face_mask_u,
                face_mask_v,
                grid,
            );
        }
    }

    // -----------------------------------------------------------------------
    // 3. Viscosity (evaluated at old time level: u_old, v_old, h_old)
    // -----------------------------------------------------------------------
    if physics.viscosity.enabled && physics.viscosity.nu != 0.0 {
        let nu = physics.viscosity.nu;
        if physics.viscosity.scheme.eq_ignore_ascii_case("biharmonic") {
            compute_viscosity_biharmonic(
                &mut buf.ru_visc,
                &mut buf.rv_visc,
                &mut buf.lap_u_scratch,
                &mut buf.lap_v_scratch,
                h_old,
                u_old,
                v_old,
                face_mask_u,
                face_mask_v,
                nu,
                grid,
            );
        } else {
            compute_viscosity_laplacian_matlab(
                &mut buf.ru_visc,
                &mut buf.rv_visc,
                h_old,
                u_old,
                v_old,
                face_mask_u,
                face_mask_v,
                nu,
                grid,
            );
        }
    }

    // -----------------------------------------------------------------------
    // 4. Coriolis: +f_u * v_at_u * H_u, -f_v * u_at_v * H_v
    // -----------------------------------------------------------------------
    if physics.coriolis.enabled {
        for j in 0..ny {
            for i in 1..nx {
                let iu = grid.idx_u(j, i);
                let m = face_mask_u[iu] as f64;
                if m != 0.0 {
                    let h_u = 0.5 * (h[grid.idx_t(j, i)] + h[grid.idx_t(j, i - 1)]);
                    let v_at_u = 0.25
                        * (v[grid.idx_v(j, i - 1)]
                            + v[grid.idx_v(j + 1, i - 1)]
                            + v[grid.idx_v(j, i)]
                            + v[grid.idx_v(j + 1, i)]);
                    buf.ru_cor[iu] = m * grid.f_u[iu] * v_at_u * h_u;
                }
            }
        }
        for j in 1..ny {
            for i in 0..nx {
                let iv = grid.idx_v(j, i);
                let m = face_mask_v[iv] as f64;
                if m != 0.0 {
                    let h_v = 0.5 * (h[grid.idx_t(j, i)] + h[grid.idx_t(j - 1, i)]);
                    let u_at_v = 0.25
                        * (u[grid.idx_u(j - 1, i)]
                            + u[grid.idx_u(j - 1, i + 1)]
                            + u[grid.idx_u(j, i)]
                            + u[grid.idx_u(j, i + 1)]);
                    buf.rv_cor[iv] = m * (-grid.f_v[iv] * u_at_v * h_v);
                }
            }
        }
    }

    // -----------------------------------------------------------------------
    // 5. Log-law bottom friction (evaluated at old time level + non-reversing limiter)
    //    Recorded as exact delta `(rhs_after - rhs_before)` so sum identity holds to <= 1e-15.
    // -----------------------------------------------------------------------
    let fric_scheme = physics.bottom_friction.scheme.to_ascii_lowercase();
    if fric_scheme == "loglaw_matlab" || fric_scheme == "loglaw" {
        let lb = physics.bottom_friction.roughness_lb.max(1e-9);
        let karman = physics.bottom_friction.karman;
        for j in 0..ny {
            for i in 0..=nx {
                let iu = grid.idx_u(j, i);
                let m = face_mask_u[iu] as f64;
                let h_old_u = if i == 0 {
                    h_old[grid.idx_t(j, 0)]
                } else if i == nx {
                    h_old[grid.idx_t(j, nx - 1)]
                } else {
                    0.5 * (h_old[grid.idx_t(j, i)] + h_old[grid.idx_t(j, i - 1)])
                };
                let v_old_u = if i > 0 && i < nx {
                    0.25 * (v_old[grid.idx_v(j, i - 1)]
                        + v_old[grid.idx_v(j + 1, i - 1)]
                        + v_old[grid.idx_v(j, i)]
                        + v_old[grid.idx_v(j + 1, i)])
                } else {
                    0.0
                };
                let stress = bottomstress_loglaw_point(u_old[iu], v_old_u, h_old_u, lb, karman);
                let rhs_before =
                    buf.ru_pg[iu] + buf.ru_adv[iu] + buf.ru_visc[iu] + buf.ru_cor[iu];
                let rhs_after = apply_nonreversing_limiter(rhs_before, stress, m);
                buf.ru_bot[iu] = rhs_after - rhs_before;
            }
        }
        for j in 0..=ny {
            for i in 0..nx {
                let iv = grid.idx_v(j, i);
                let m = face_mask_v[iv] as f64;
                let h_old_v = if j == 0 {
                    h_old[grid.idx_t(0, i)]
                } else if j == ny {
                    h_old[grid.idx_t(ny - 1, i)]
                } else {
                    0.5 * (h_old[grid.idx_t(j, i)] + h_old[grid.idx_t(j - 1, i)])
                };
                let u_old_v = if j > 0 && j < ny {
                    0.25 * (u_old[grid.idx_u(j - 1, i)]
                        + u_old[grid.idx_u(j - 1, i + 1)]
                        + u_old[grid.idx_u(j, i)]
                        + u_old[grid.idx_u(j, i + 1)])
                } else {
                    0.0
                };
                let stress = bottomstress_loglaw_point(v_old[iv], u_old_v, h_old_v, lb, karman);
                let rhs_before =
                    buf.rv_pg[iv] + buf.rv_adv[iv] + buf.rv_visc[iv] + buf.rv_cor[iv];
                let rhs_after = apply_nonreversing_limiter(rhs_before, stress, m);
                buf.rv_bot[iv] = rhs_after - rhs_before;
            }
        }
    }

    // -----------------------------------------------------------------------
    // 6. Surface wind stress (`matlab_piecewise` or `constant_cd`)
    // -----------------------------------------------------------------------
    if physics.wind.enabled {
        let (tau_u, tau_v) = compute_wind_stress(
            physics.wind.u_wind,
            physics.wind.v_wind,
            physics.rho0,
            physics.wind.rho_air,
            &physics.wind.scheme,
        );
        if tau_u != 0.0 {
            for iu in 0..nu_len {
                buf.ru_wind[iu] = (face_mask_u[iu] as f64) * tau_u;
            }
        }
        if tau_v != 0.0 {
            for iv in 0..nv_len {
                buf.rv_wind[iv] = (face_mask_v[iv] as f64) * tau_v;
            }
        }
    }

    // -----------------------------------------------------------------------
    // 7. Convert U/V-face transport tendencies to accelerations [m/s^2],
    //    interpolate to T-cells, and compute geostrophic residual & local Rossby number.
    // -----------------------------------------------------------------------
    let da = dx * dy;
    let inv_da = if da > 0.0 { 1.0 / da } else { 0.0 };
    let mu_flux = &grid.mask_u_flux;
    let mv_flux = &grid.mask_v_flux;
    const DRY_DEPTH_EPS: f64 = 1.0e-6;

    for j in 0..ny {
        for i in 0..nx {
            let it = grid.idx_t(j, i);
            if grid.mask_t[it] == 0 || h[it] <= DRY_DEPTH_EPS {
                buf.pg_x[it] = 0.0;
                buf.pg_y[it] = 0.0;
                buf.cor_x[it] = 0.0;
                buf.cor_y[it] = 0.0;
                buf.adv_x[it] = 0.0;
                buf.adv_y[it] = 0.0;
                buf.visc_x[it] = 0.0;
                buf.visc_y[it] = 0.0;
                buf.wind_x[it] = 0.0;
                buf.wind_y[it] = 0.0;
                buf.bot_x[it] = 0.0;
                buf.bot_y[it] = 0.0;
                buf.geostrophic_residual[it] = 0.0;
                buf.rossby_local[it] = 0.0;
                continue;
            }

            // West & East U-faces adjacent to T-cell (j, i)
            let iu_w = grid.idx_u(j, i);
            let iu_e = grid.idx_u(j, i + 1);
            let w_active = i > 0 && face_mask_u[iu_w] != 0;
            let e_active = (i + 1) < nx && face_mask_u[iu_e] != 0;

            let inv_hu_w = if w_active {
                let hu = 0.5 * (h[it] + h[grid.idx_t(j, i - 1)]);
                if hu > DRY_DEPTH_EPS { 1.0 / hu } else { 0.0 }
            } else {
                0.0
            };
            let inv_hu_e = if e_active {
                let hu = 0.5 * (h[grid.idx_t(j, i + 1)] + h[it]);
                if hu > DRY_DEPTH_EPS { 1.0 / hu } else { 0.0 }
            } else {
                0.0
            };

            let u_weight = match (inv_hu_w > 0.0, inv_hu_e > 0.0) {
                (true, true) => 0.5,
                (true, false) | (false, true) => 1.0,
                (false, false) => 0.0,
            };

            let pg_x = u_weight * (buf.ru_pg[iu_w] * inv_hu_w + buf.ru_pg[iu_e] * inv_hu_e);
            let cor_x = u_weight * (buf.ru_cor[iu_w] * inv_hu_w + buf.ru_cor[iu_e] * inv_hu_e);
            let adv_x = u_weight * (buf.ru_adv[iu_w] * inv_hu_w + buf.ru_adv[iu_e] * inv_hu_e);
            let visc_x = u_weight * (buf.ru_visc[iu_w] * inv_hu_w + buf.ru_visc[iu_e] * inv_hu_e);
            let wind_x = u_weight * (buf.ru_wind[iu_w] * inv_hu_w + buf.ru_wind[iu_e] * inv_hu_e);
            let bot_x = u_weight * (buf.ru_bot[iu_w] * inv_hu_w + buf.ru_bot[iu_e] * inv_hu_e);

            // South & North V-faces adjacent to T-cell (j, i)
            let iv_s = grid.idx_v(j, i);
            let iv_n = grid.idx_v(j + 1, i);
            let s_active = j > 0 && face_mask_v[iv_s] != 0;
            let n_active = (j + 1) < ny && face_mask_v[iv_n] != 0;

            let inv_hv_s = if s_active {
                let hv = 0.5 * (h[it] + h[grid.idx_t(j - 1, i)]);
                if hv > DRY_DEPTH_EPS { 1.0 / hv } else { 0.0 }
            } else {
                0.0
            };
            let inv_hv_n = if n_active {
                let hv = 0.5 * (h[grid.idx_t(j + 1, i)] + h[it]);
                if hv > DRY_DEPTH_EPS { 1.0 / hv } else { 0.0 }
            } else {
                0.0
            };

            let v_weight = match (inv_hv_s > 0.0, inv_hv_n > 0.0) {
                (true, true) => 0.5,
                (true, false) | (false, true) => 1.0,
                (false, false) => 0.0,
            };

            let pg_y = v_weight * (buf.rv_pg[iv_s] * inv_hv_s + buf.rv_pg[iv_n] * inv_hv_n);
            let cor_y = v_weight * (buf.rv_cor[iv_s] * inv_hv_s + buf.rv_cor[iv_n] * inv_hv_n);
            let adv_y = v_weight * (buf.rv_adv[iv_s] * inv_hv_s + buf.rv_adv[iv_n] * inv_hv_n);
            let visc_y = v_weight * (buf.rv_visc[iv_s] * inv_hv_s + buf.rv_visc[iv_n] * inv_hv_n);
            let wind_y = v_weight * (buf.rv_wind[iv_s] * inv_hv_s + buf.rv_wind[iv_n] * inv_hv_n);
            let bot_y = v_weight * (buf.rv_bot[iv_s] * inv_hv_s + buf.rv_bot[iv_n] * inv_hv_n);

            buf.pg_x[it] = pg_x;
            buf.pg_y[it] = pg_y;
            buf.cor_x[it] = cor_x;
            buf.cor_y[it] = cor_y;
            buf.adv_x[it] = adv_x;
            buf.adv_y[it] = adv_y;
            buf.visc_x[it] = visc_x;
            buf.visc_y[it] = visc_y;
            buf.wind_x[it] = wind_x;
            buf.wind_y[it] = wind_y;
            buf.bot_x[it] = bot_x;
            buf.bot_y[it] = bot_y;

            // Geostrophic residual: |PG + Cor| / (|PG| + |Cor| + 1e-12)
            let sum_x = pg_x + cor_x;
            let sum_y = pg_y + cor_y;
            let mag_sum = (sum_x * sum_x + sum_y * sum_y).sqrt();
            let mag_pg = (pg_x * pg_x + pg_y * pg_y).sqrt();
            let mag_cor = (cor_x * cor_x + cor_y * cor_y).sqrt();
            buf.geostrophic_residual[it] = mag_sum / (mag_pg + mag_cor + 1.0e-12);

            // Local Rossby number: |zeta_t| / max(|f_t|, 1e-12)
            let c00 = corner_curl(j, i, u, v, mu_flux, mv_flux, grid, inv_da);
            let c10 = corner_curl(j + 1, i, u, v, mu_flux, mv_flux, grid, inv_da);
            let c01 = corner_curl(j, i + 1, u, v, mu_flux, mv_flux, grid, inv_da);
            let c11 = corner_curl(j + 1, i + 1, u, v, mu_flux, mv_flux, grid, inv_da);
            let zeta_t = 0.25 * (c00 + c10 + c01 + c11);
            buf.rossby_local[it] = zeta_t.abs() / grid.f_t[it].abs().max(1.0e-12);
        }
    }
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn corner_curl(
    jc: usize,
    ic: usize,
    u: &[f64],
    v: &[f64],
    mu: &[u8],
    mv: &[u8],
    grid: &Grid,
    inv_da: f64,
) -> f64 {
    let ny = grid.ny;
    let nx = grid.nx;
    let v_e = if ic < nx { v[grid.idx_v(jc, ic)] } else { 0.0 };
    let mv_e = if ic < nx { mv[grid.idx_v(jc, ic)] as f64 } else { 0.0 };
    let v_w = if ic > 0 { v[grid.idx_v(jc, ic - 1)] } else { 0.0 };
    let mv_w = if ic > 0 { mv[grid.idx_v(jc, ic - 1)] as f64 } else { 0.0 };

    let u_n = if jc < ny { u[grid.idx_u(jc, ic)] } else { 0.0 };
    let mu_n = if jc < ny { mu[grid.idx_u(jc, ic)] as f64 } else { 0.0 };
    let u_s = if jc > 0 { u[grid.idx_u(jc - 1, ic)] } else { 0.0 };
    let mu_s = if jc > 0 { mu[grid.idx_u(jc - 1, ic)] as f64 } else { 0.0 };

    ((mv_e * v_e - mv_w * v_w) * grid.dy - (mu_n * u_n - mu_s * u_s) * grid.dx) * inv_da
}

/// Exact mirror of `momentum::add_advection_centered_matlab`.
#[allow(clippy::too_many_arguments)]
fn compute_advection_centered_matlab(
    ru_adv: &mut [f64],
    rv_adv: &mut [f64],
    h: &[f64],
    u: &[f64],
    v: &[f64],
    mu: &[u8],
    mv: &[u8],
    grid: &Grid,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    let c_x = -0.25 / grid.dx;
    let c_y = -0.0625 / grid.dy;

    for j in 0..ny {
        for i in 1..nx {
            let iu = grid.idx_u(j, i);
            let m = mu[iu] as f64;
            if m == 0.0 {
                continue;
            }
            let u_c = u[iu];
            let u_e = u[grid.idx_u(j, i + 1)];
            let u_w = u[grid.idx_u(j, i - 1)];
            let east = (mu[grid.idx_u(j, i + 1)] as f64)
                * (u_e + u_c)
                * (u_e + u_c)
                * h[grid.idx_t(j, i)];
            let west = (mu[grid.idx_u(j, i - 1)] as f64)
                * (u_c + u_w)
                * (u_c + u_w)
                * h[grid.idx_t(j, i - 1)];
            let mut adv = c_x * (east - west);

            if j > 0 && j + 1 < ny {
                let h_n = h[grid.idx_t(j + 1, i)]
                    + h[grid.idx_t(j, i)]
                    + h[grid.idx_t(j + 1, i - 1)]
                    + h[grid.idx_t(j, i - 1)];
                let v_n = v[grid.idx_v(j + 1, i)] + v[grid.idx_v(j + 1, i - 1)];
                let u_n = u[grid.idx_u(j + 1, i)] + u_c;

                let h_s = h[grid.idx_t(j, i)]
                    + h[grid.idx_t(j - 1, i)]
                    + h[grid.idx_t(j, i - 1)]
                    + h[grid.idx_t(j - 1, i - 1)];
                let v_s = v[grid.idx_v(j, i)] + v[grid.idx_v(j, i - 1)];
                let u_s = u_c + u[grid.idx_u(j - 1, i)];

                adv += c_y
                    * ((mu[grid.idx_u(j + 1, i)] as f64) * h_n * v_n * u_n
                        - (mu[grid.idx_u(j - 1, i)] as f64) * h_s * v_s * u_s);
            }
            ru_adv[iu] = m * adv;
        }
    }

    let c_vy = -0.25 / grid.dy;
    let c_vx = -0.0625 / grid.dx;
    for j in 1..ny {
        for i in 0..nx {
            let iv = grid.idx_v(j, i);
            let m = mv[iv] as f64;
            if m == 0.0 {
                continue;
            }
            let v_c = v[iv];
            let v_n = v[grid.idx_v(j + 1, i)];
            let v_s = v[grid.idx_v(j - 1, i)];
            let north = (mv[grid.idx_v(j + 1, i)] as f64)
                * (v_n + v_c)
                * (v_n + v_c)
                * h[grid.idx_t(j, i)];
            let south = (mv[grid.idx_v(j - 1, i)] as f64)
                * (v_c + v_s)
                * (v_c + v_s)
                * h[grid.idx_t(j - 1, i)];
            let mut adv = c_vy * (north - south);

            if i > 0 && i + 1 < nx {
                let h_e = h[grid.idx_t(j, i + 1)]
                    + h[grid.idx_t(j, i)]
                    + h[grid.idx_t(j - 1, i + 1)]
                    + h[grid.idx_t(j - 1, i)];
                let u_e = u[grid.idx_u(j, i + 1)] + u[grid.idx_u(j - 1, i + 1)];
                let v_e = v[grid.idx_v(j, i + 1)] + v_c;

                let h_w = h[grid.idx_t(j, i)]
                    + h[grid.idx_t(j, i - 1)]
                    + h[grid.idx_t(j - 1, i)]
                    + h[grid.idx_t(j - 1, i - 1)];
                let u_w = u[grid.idx_u(j, i)] + u[grid.idx_u(j - 1, i)];
                let v_w = v_c + v[grid.idx_v(j, i - 1)];

                adv += c_vx
                    * ((mv[grid.idx_v(j, i + 1)] as f64) * h_e * u_e * v_e
                        - (mv[grid.idx_v(j, i - 1)] as f64) * h_w * u_w * v_w);
            }
            rv_adv[iv] = m * adv;
        }
    }
}

/// Exact mirror of `momentum::add_advection_upwind_first`.
#[allow(clippy::too_many_arguments)]
fn compute_advection_upwind_first(
    ru_adv: &mut [f64],
    rv_adv: &mut [f64],
    h: &[f64],
    u: &[f64],
    v: &[f64],
    mu: &[u8],
    mv: &[u8],
    grid: &Grid,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    let inv_dx = 1.0 / grid.dx;
    let inv_dy = 1.0 / grid.dy;

    for j in 0..ny {
        for i in 1..nx {
            let iu = grid.idx_u(j, i);
            let m = mu[iu] as f64;
            if m == 0.0 {
                continue;
            }
            let u_c = u[iu];
            let u_e = u[grid.idx_u(j, i + 1)];
            let u_w = u[grid.idx_u(j, i - 1)];
            let u_bar_e = 0.5 * (u_c + u_e);
            let u_bar_w = 0.5 * (u_w + u_c);
            let fe = (mu[grid.idx_u(j, i + 1)] as f64)
                * h[grid.idx_t(j, i)]
                * u_bar_e
                * if u_bar_e >= 0.0 { u_c } else { u_e };
            let fw = (mu[grid.idx_u(j, i - 1)] as f64)
                * h[grid.idx_t(j, i - 1)]
                * u_bar_w
                * if u_bar_w >= 0.0 { u_w } else { u_c };
            let mut adv = -(fe - fw) * inv_dx;

            if j > 0 && j + 1 < ny {
                let h_n = 0.25
                    * (h[grid.idx_t(j + 1, i)]
                        + h[grid.idx_t(j, i)]
                        + h[grid.idx_t(j + 1, i - 1)]
                        + h[grid.idx_t(j, i - 1)]);
                let v_n = 0.5 * (v[grid.idx_v(j + 1, i)] + v[grid.idx_v(j + 1, i - 1)]);
                let u_n = u[grid.idx_u(j + 1, i)];
                let fn_flux = (mu[grid.idx_u(j + 1, i)] as f64)
                    * h_n
                    * v_n
                    * if v_n >= 0.0 { u_c } else { u_n };

                let h_s = 0.25
                    * (h[grid.idx_t(j, i)]
                        + h[grid.idx_t(j - 1, i)]
                        + h[grid.idx_t(j, i - 1)]
                        + h[grid.idx_t(j - 1, i - 1)]);
                let v_s = 0.5 * (v[grid.idx_v(j, i)] + v[grid.idx_v(j, i - 1)]);
                let u_s = u[grid.idx_u(j - 1, i)];
                let fs_flux = (mu[grid.idx_u(j - 1, i)] as f64)
                    * h_s
                    * v_s
                    * if v_s >= 0.0 { u_s } else { u_c };

                adv -= (fn_flux - fs_flux) * inv_dy;
            }
            ru_adv[iu] = m * adv;
        }
    }

    for j in 1..ny {
        for i in 0..nx {
            let iv = grid.idx_v(j, i);
            let m = mv[iv] as f64;
            if m == 0.0 {
                continue;
            }
            let v_c = v[iv];
            let v_n = v[grid.idx_v(j + 1, i)];
            let v_s = v[grid.idx_v(j - 1, i)];
            let v_bar_n = 0.5 * (v_c + v_n);
            let v_bar_s = 0.5 * (v_s + v_c);
            let fn_flux = (mv[grid.idx_v(j + 1, i)] as f64)
                * h[grid.idx_t(j, i)]
                * v_bar_n
                * if v_bar_n >= 0.0 { v_c } else { v_n };
            let fs_flux = (mv[grid.idx_v(j - 1, i)] as f64)
                * h[grid.idx_t(j - 1, i)]
                * v_bar_s
                * if v_bar_s >= 0.0 { v_s } else { v_c };
            let mut adv = -(fn_flux - fs_flux) * inv_dy;

            if i > 0 && i + 1 < nx {
                let h_e = 0.25
                    * (h[grid.idx_t(j, i + 1)]
                        + h[grid.idx_t(j, i)]
                        + h[grid.idx_t(j - 1, i + 1)]
                        + h[grid.idx_t(j - 1, i)]);
                let u_e = 0.5 * (u[grid.idx_u(j, i + 1)] + u[grid.idx_u(j - 1, i + 1)]);
                let v_e = v[grid.idx_v(j, i + 1)];
                let fe = (mv[grid.idx_v(j, i + 1)] as f64)
                    * h_e
                    * u_e
                    * if u_e >= 0.0 { v_c } else { v_e };

                let h_w = 0.25
                    * (h[grid.idx_t(j, i)]
                        + h[grid.idx_t(j, i - 1)]
                        + h[grid.idx_t(j - 1, i)]
                        + h[grid.idx_t(j - 1, i - 1)]);
                let u_w = 0.5 * (u[grid.idx_u(j, i)] + u[grid.idx_u(j - 1, i)]);
                let v_w = v[grid.idx_v(j, i - 1)];
                let fw = (mv[grid.idx_v(j, i - 1)] as f64)
                    * h_w
                    * u_w
                    * if u_w >= 0.0 { v_w } else { v_c };

                adv -= (fe - fw) * inv_dx;
            }
            rv_adv[iv] = m * adv;
        }
    }
}

/// Exact mirror of `momentum::add_viscosity_laplacian_matlab`.
#[allow(clippy::too_many_arguments)]
fn compute_viscosity_laplacian_matlab(
    ru_visc: &mut [f64],
    rv_visc: &mut [f64],
    h_old: &[f64],
    u_old: &[f64],
    v_old: &[f64],
    mu: &[u8],
    mv: &[u8],
    nu: f64,
    grid: &Grid,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    let dx = grid.dx;
    let dy = grid.dy;

    for j in 0..ny {
        for i in 1..nx {
            let iu = grid.idx_u(j, i);
            let m = mu[iu] as f64;
            if m == 0.0 {
                continue;
            }
            let diff_x = (nu
                * (mu[grid.idx_u(j, i + 1)] as f64)
                * h_old[grid.idx_t(j, i)]
                * (u_old[grid.idx_u(j, i + 1)] - u_old[iu])
                / dx
                - nu * (mu[grid.idx_u(j, i - 1)] as f64)
                    * h_old[grid.idx_t(j, i - 1)]
                    * (u_old[iu] - u_old[grid.idx_u(j, i - 1)])
                    / dx)
                / dx;

            let diff_y = if j > 0 && j + 1 < ny {
                ((nu / dy)
                    * (mu[grid.idx_u(j + 1, i)] as f64)
                    * h_old[grid.idx_t(j, i)]
                    * (u_old[grid.idx_u(j + 1, i)] - u_old[iu])
                    - (nu / dy)
                        * (mu[grid.idx_u(j - 1, i)] as f64)
                        * h_old[grid.idx_t(j - 1, i)]
                        * (u_old[iu] - u_old[grid.idx_u(j - 1, i)]))
                    / dy
            } else {
                0.0
            };

            ru_visc[iu] = m * (diff_x + diff_y);
        }
    }

    for j in 1..ny {
        for i in 0..nx {
            let iv = grid.idx_v(j, i);
            let m = mv[iv] as f64;
            if m == 0.0 {
                continue;
            }
            let diff_y = (nu
                * (mv[grid.idx_v(j + 1, i)] as f64)
                * h_old[grid.idx_t(j, i)]
                * (v_old[grid.idx_v(j + 1, i)] - v_old[iv])
                / dy
                - nu * (mv[grid.idx_v(j - 1, i)] as f64)
                    * h_old[grid.idx_t(j - 1, i)]
                    * (v_old[iv] - v_old[grid.idx_v(j - 1, i)])
                    / dy)
                / dy;

            let diff_x = if i > 0 && i + 1 < nx {
                ((nu / dx)
                    * (mv[grid.idx_v(j, i + 1)] as f64)
                    * h_old[grid.idx_t(j, i)]
                    * (v_old[grid.idx_v(j, i + 1)] - v_old[iv])
                    - (nu / dx)
                        * (mv[grid.idx_v(j, i - 1)] as f64)
                        * h_old[grid.idx_t(j, i - 1)]
                        * (v_old[iv] - v_old[grid.idx_v(j, i - 1)]))
                    / dx
            } else {
                0.0
            };

            rv_visc[iv] = m * (diff_y + diff_x);
        }
    }
}

/// Exact mirror of `momentum::add_viscosity_biharmonic`.
#[allow(clippy::too_many_arguments)]
fn compute_viscosity_biharmonic(
    ru_visc: &mut [f64],
    rv_visc: &mut [f64],
    lap_u: &mut [f64],
    lap_v: &mut [f64],
    h_old: &[f64],
    u_old: &[f64],
    v_old: &[f64],
    mu: &[u8],
    mv: &[u8],
    nu: f64,
    grid: &Grid,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    let inv_dx2 = 1.0 / (grid.dx * grid.dx);
    let inv_dy2 = 1.0 / (grid.dy * grid.dy);
    let nu4 = 0.25 * nu * grid.dx * grid.dy;

    lap_u.fill(0.0);
    for j in 1..(ny.saturating_sub(1)) {
        for i in 1..nx {
            let iu = grid.idx_u(j, i);
            if mu[iu] == 0 {
                continue;
            }
            let uc = u_old[iu];
            let lx = ((mu[grid.idx_u(j, i + 1)] as f64) * (u_old[grid.idx_u(j, i + 1)] - uc)
                - (mu[grid.idx_u(j, i - 1)] as f64) * (uc - u_old[grid.idx_u(j, i - 1)]))
                * inv_dx2;
            let ly = ((mu[grid.idx_u(j + 1, i)] as f64) * (u_old[grid.idx_u(j + 1, i)] - uc)
                - (mu[grid.idx_u(j - 1, i)] as f64) * (uc - u_old[grid.idx_u(j - 1, i)]))
                * inv_dy2;
            lap_u[iu] = lx + ly;
        }
    }
    for j in 1..(ny.saturating_sub(1)) {
        for i in 1..nx {
            let iu = grid.idx_u(j, i);
            let m = mu[iu] as f64;
            if m == 0.0 {
                continue;
            }
            let lc = lap_u[iu];
            let l2x =
                (lap_u[grid.idx_u(j, i + 1)] - 2.0 * lc + lap_u[grid.idx_u(j, i - 1)]) * inv_dx2;
            let l2y =
                (lap_u[grid.idx_u(j + 1, i)] - 2.0 * lc + lap_u[grid.idx_u(j - 1, i)]) * inv_dy2;
            let h_u = 0.5 * (h_old[grid.idx_t(j, i)] + h_old[grid.idx_t(j, i - 1)]);
            ru_visc[iu] = m * (-nu4 * h_u.max(0.0) * (l2x + l2y));
        }
    }

    lap_v.fill(0.0);
    for j in 1..ny {
        for i in 1..(nx.saturating_sub(1)) {
            let iv = grid.idx_v(j, i);
            if mv[iv] == 0 {
                continue;
            }
            let vc = v_old[iv];
            let ly = ((mv[grid.idx_v(j + 1, i)] as f64) * (v_old[grid.idx_v(j + 1, i)] - vc)
                - (mv[grid.idx_v(j - 1, i)] as f64) * (vc - v_old[grid.idx_v(j - 1, i)]))
                * inv_dy2;
            let lx = ((mv[grid.idx_v(j, i + 1)] as f64) * (v_old[grid.idx_v(j, i + 1)] - vc)
                - (mv[grid.idx_v(j, i - 1)] as f64) * (vc - v_old[grid.idx_v(j, i - 1)]))
                * inv_dx2;
            lap_v[iv] = lx + ly;
        }
    }
    for j in 1..ny {
        for i in 1..(nx.saturating_sub(1)) {
            let iv = grid.idx_v(j, i);
            let m = mv[iv] as f64;
            if m == 0.0 {
                continue;
            }
            let lc = lap_v[iv];
            let l2y =
                (lap_v[grid.idx_v(j + 1, i)] - 2.0 * lc + lap_v[grid.idx_v(j - 1, i)]) * inv_dy2;
            let l2x =
                (lap_v[grid.idx_v(j, i + 1)] - 2.0 * lc + lap_v[grid.idx_v(j, i - 1)]) * inv_dx2;
            let h_v = 0.5 * (h_old[grid.idx_t(j, i)] + h_old[grid.idx_t(j - 1, i)]);
            rv_visc[iv] = m * (-nu4 * h_v.max(0.0) * (l2x + l2y));
        }
    }
}
