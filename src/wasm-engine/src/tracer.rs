//! Conservative upwind tracer advection-diffusion with adaptive `dttr` sub-stepping.
//!
//! Exact zero-allocation parity with:
//! - MATLAB `ComputeFaceFluxT_UP`, `ComputeSpaceT_UP_U`, `ComputeTracer_FT`
//! - Python `src/python/shel/model/solvers/tracer/core.py` & `model_runner.py`

use crate::grid::Grid;
use crate::hydro3d::beckers_face_reconstruct;

/// Maintain MATLAB `ComputeDiagnostics.m:86-87` running time-averaged velocity `(u_avg, v_avg)`.
pub fn update_running_velocity_average(
    u_avg: &mut [f64],
    v_avg: &mut [f64],
    u: &[f64],
    v: &[f64],
    step: u64,
) {
    let s = step as f64;
    let sm1 = (step.saturating_sub(1)) as f64;
    for k in 0..u.len() {
        u_avg[k] = (sm1 * u_avg[k] + u[k]) / s;
    }
    for k in 0..v.len() {
        v_avg[k] = (sm1 * v_avg[k] + v[k]) / s;
    }
}

/// Advance tracer in-place with adaptive `dttr` (exact match to `core.py:compute_tracer_ft`).
///
/// Returns the chosen `dttr` (a multiple `1..=1000` of hydro `dt`).
#[allow(clippy::too_many_arguments)]
pub fn compute_tracer_ft(
    tracer: &mut [f64],
    tr_rhs: &mut [f64],
    flux_u: &mut [f64],
    flux_v: &mut [f64],
    h: &[f64],
    u: &[f64],
    v: &[f64],
    mask_t: &[u8],
    mask_u: &[u8],
    mask_v: &[u8],
    diffusivity: f64,
    dt: f64,
    grid: &Grid,
) -> f64 {
    let ny = grid.ny;
    let nx = grid.nx;
    let dx = grid.dx;
    let dy = grid.dy;
    let inv_dx = 1.0 / dx;
    let inv_dy = 1.0 / dy;
    let k_dx = diffusivity * inv_dx;
    let k_dy = diffusivity * inv_dy;

    // 1. Face fluxes along U (nullgrad = false, exact MATLAB ComputeSpaceT_UP_U)
    for j in 0..ny {
        // West boundary face i = 0
        {
            let iu = grid.idx_u(j, 0);
            let it = grid.idx_t(j, 0);
            let u_val = u[iu];
            let tr0 = tracer[it];
            let tr_up = 0.0;
            let tr_um = 0.5 * (u_val.abs() - u_val) * tr0;
            let tr_dif = -tr0;
            let h_m = h[it];
            flux_u[iu] = (mask_u[iu] as f64) * h_m * (tr_up - tr_um + k_dx * tr_dif) * inv_dx;
        }
        // Interior U faces i = 1..nx
        for i in 1..nx {
            let iu = grid.idx_u(j, i);
            let it_l = grid.idx_t(j, i - 1);
            let it_r = grid.idx_t(j, i);
            let u_val = u[iu];
            let tr_l = tracer[it_l];
            let tr_r = tracer[it_r];
            let tr_up = 0.5 * (u_val.abs() + u_val) * tr_l;
            let tr_um = 0.5 * (u_val.abs() - u_val) * tr_r;
            let tr_dif = tr_l - tr_r;
            let h_m = 0.5 * (h[it_l] + h[it_r]);
            flux_u[iu] = (mask_u[iu] as f64) * h_m * (tr_up - tr_um + k_dx * tr_dif) * inv_dx;
        }
        // East boundary face i = nx
        {
            let iu = grid.idx_u(j, nx);
            let it = grid.idx_t(j, nx - 1);
            let u_val = u[iu];
            let tr_e = tracer[it];
            let tr_up = 0.5 * (u_val.abs() + u_val) * tr_e;
            let tr_um = 0.0;
            let tr_dif = tr_e;
            let h_m = h[it];
            flux_u[iu] = (mask_u[iu] as f64) * h_m * (tr_up - tr_um + k_dx * tr_dif) * inv_dx;
        }
    }

    // 2. Face fluxes along V (exact transpose mirror of U)
    for i in 0..nx {
        // South boundary face j = 0
        {
            let iv = grid.idx_v(0, i);
            let it = grid.idx_t(0, i);
            let v_val = v[iv];
            let tr0 = tracer[it];
            let tr_up = 0.0;
            let tr_um = 0.5 * (v_val.abs() - v_val) * tr0;
            let tr_dif = -tr0;
            let h_m = h[it];
            flux_v[iv] = (mask_v[iv] as f64) * h_m * (tr_up - tr_um + k_dy * tr_dif) * inv_dy;
        }
        // Interior V faces j = 1..ny
        for j in 1..ny {
            let iv = grid.idx_v(j, i);
            let it_s = grid.idx_t(j - 1, i);
            let it_n = grid.idx_t(j, i);
            let v_val = v[iv];
            let tr_s = tracer[it_s];
            let tr_n = tracer[it_n];
            let tr_up = 0.5 * (v_val.abs() + v_val) * tr_s;
            let tr_um = 0.5 * (v_val.abs() - v_val) * tr_n;
            let tr_dif = tr_s - tr_n;
            let h_m = 0.5 * (h[it_s] + h[it_n]);
            flux_v[iv] = (mask_v[iv] as f64) * h_m * (tr_up - tr_um + k_dy * tr_dif) * inv_dy;
        }
        // North boundary face j = ny
        {
            let iv = grid.idx_v(ny, i);
            let it = grid.idx_t(ny - 1, i);
            let v_val = v[iv];
            let tr_n = tracer[it];
            let tr_up = 0.5 * (v_val.abs() + v_val) * tr_n;
            let tr_um = 0.0;
            let tr_dif = tr_n;
            let h_m = h[it];
            flux_v[iv] = (mask_v[iv] as f64) * h_m * (tr_up - tr_um + k_dy * tr_dif) * inv_dy;
        }
    }

    // 3. Combine U + V tendencies & locate global minimum (row-major first-min parity with np.argmin)
    let mut min_rhs = f64::INFINITY;
    let mut min_idx = 0usize;
    for j in 0..ny {
        for i in 0..nx {
            let it = grid.idx_t(j, i);
            let rhs_u = flux_u[grid.idx_u(j, i)] - flux_u[grid.idx_u(j, i + 1)];
            let rhs_v = flux_v[grid.idx_v(j, i)] - flux_v[grid.idx_v(j + 1, i)];
            let val = (mask_t[it] as f64) * (rhs_u + rhs_v);
            tr_rhs[it] = val;
            if val < min_rhs {
                min_rhs = val;
                min_idx = it;
            }
        }
    }

    // 4. Adaptive dttr factor (1..=1000)
    let dttr_factor: i64 = if min_rhs < 0.0 {
        let numerator = (-h[min_idx] * tracer[min_idx] / min_rhs).abs();
        let ratio = if dt > 0.0 { numerator / dt } else { 1.0 };
        (ratio.floor() as i64).clamp(1, 1000)
    } else {
        1000
    };
    let dttr = (dttr_factor as f64) * dt;

    // 5. Forward-in-time update (h_new == h matching model_runner.py:280-281)
    for it in 0..grid.nt() {
        let safe_h = if h[it].abs() < 1.0e-12 { 1.0e-12 } else { h[it] };
        tracer[it] = (mask_t[it] as f64) * (h[it] * tracer[it] + dttr * tr_rhs[it]) / safe_h;
    }

    dttr
}

/// Division-free Monotonized Central (MC) TVD slope limiter:
/// `phi_MC(r) * d_down = sgn(d_down) * min(2*|d_up|, 2*|d_down|, 0.5*(|d_up|+|d_down|))`
/// when `d_up` and `d_down` share sign, else `0.0`.
#[inline(always)]
fn tvd_mc_limited_delta(d_up: f64, d_down: f64) -> f64 {
    if d_up * d_down <= 0.0 {
        0.0
    } else {
        let a = d_up.abs();
        let b = d_down.abs();
        d_down.signum() * (2.0 * a).min(2.0 * b).min(0.5 * (a + b))
    }
}

#[inline]
fn parse_tracer_order(advection_scheme: &str) -> u8 {
    if advection_scheme.eq_ignore_ascii_case("upwind_first") {
        1
    } else if advection_scheme.eq_ignore_ascii_case("koren_u3")
        || advection_scheme.eq_ignore_ascii_case("u3")
        || advection_scheme.eq_ignore_ascii_case("dst3fl")
    {
        3
    } else if advection_scheme.eq_ignore_ascii_case("mp5")
        || advection_scheme.eq_ignore_ascii_case("beckers_mp5")
        || advection_scheme.eq_ignore_ascii_case("u5")
    {
        5
    } else {
        2
    }
}

/// Sample a 6-cell 1D stencil `(c_m2, c_m1, c_0, c_1, c_2, c_3)` around the x-face between
/// cell `(j, i_l)` and cell `(j, i_r)` with wet-cell clamping at walls and optional E-W periodicity.
#[inline]
fn sample_tracer_stencil_x(
    src: &[f64],
    mask_t: &[u8],
    grid: &Grid,
    j: usize,
    i_l: usize,
    i_r: usize,
    periodic_ew: bool,
) -> (f64, f64, f64, f64, f64, f64) {
    let nx = grid.nx;
    let c0 = src[grid.idx_t(j, i_l)];
    let c1 = src[grid.idx_t(j, i_r)];

    let step_left = |idx: usize| -> Option<usize> {
        if idx > 0 {
            let prev = idx - 1;
            if mask_t[grid.idx_t(j, prev)] != 0 {
                return Some(prev);
            }
        } else if periodic_ew && nx >= 2 {
            let prev = nx - 1;
            if mask_t[grid.idx_t(j, prev)] != 0 {
                return Some(prev);
            }
        }
        None
    };

    let step_right = |idx: usize| -> Option<usize> {
        if idx + 1 < nx {
            let next = idx + 1;
            if mask_t[grid.idx_t(j, next)] != 0 {
                return Some(next);
            }
        } else if periodic_ew && nx >= 2 {
            if mask_t[grid.idx_t(j, 0)] != 0 {
                return Some(0);
            }
        }
        None
    };

    let (cm1, cm2) = match step_left(i_l) {
        Some(im1) => {
            let v1 = src[grid.idx_t(j, im1)];
            let v2 = match step_left(im1) {
                Some(im2) => src[grid.idx_t(j, im2)],
                None => v1,
            };
            (v1, v2)
        }
        None => (c0, c0),
    };

    let (c2, c3) = match step_right(i_r) {
        Some(ip2) => {
            let v2 = src[grid.idx_t(j, ip2)];
            let v3 = match step_right(ip2) {
                Some(ip3) => src[grid.idx_t(j, ip3)],
                None => v2,
            };
            (v2, v3)
        }
        None => (c1, c1),
    };

    (cm2, cm1, c0, c1, c2, c3)
}

/// Sample a 6-cell 1D stencil `(c_m2, c_m1, c_0, c_1, c_2, c_3)` around the y-face between
/// cell `(j_s, i)` and cell `(j_n, i)` with wet-cell clamping at walls.
#[inline]
fn sample_tracer_stencil_y(
    src: &[f64],
    mask_t: &[u8],
    grid: &Grid,
    j_s: usize,
    j_n: usize,
    i: usize,
) -> (f64, f64, f64, f64, f64, f64) {
    let ny = grid.ny;
    let c0 = src[grid.idx_t(j_s, i)];
    let c1 = src[grid.idx_t(j_n, i)];

    let (cm1, cm2) = if j_s > 0 && mask_t[grid.idx_t(j_s - 1, i)] != 0 {
        let v1 = src[grid.idx_t(j_s - 1, i)];
        let v2 = if j_s >= 2 && mask_t[grid.idx_t(j_s - 2, i)] != 0 {
            src[grid.idx_t(j_s - 2, i)]
        } else {
            v1
        };
        (v1, v2)
    } else {
        (c0, c0)
    };

    let (c2, c3) = if j_n + 1 < ny && mask_t[grid.idx_t(j_n + 1, i)] != 0 {
        let v2 = src[grid.idx_t(j_n + 1, i)];
        let v3 = if j_n + 2 < ny && mask_t[grid.idx_t(j_n + 2, i)] != 0 {
            src[grid.idx_t(j_n + 2, i)]
        } else {
            v2
        };
        (v2, v3)
    } else {
        (c1, c1)
    };

    (cm2, cm1, c0, c1, c2, c3)
}

/// Evaluate conservative tracer tendency `tr_rhs = -div(H * u * C - K * H * grad(C))`
/// into `tr_rhs` using:
/// - `order == 1`: 1st-order upwind
/// - `order == 2`: 2nd-order MUSCL-TVD (MC limiter)
/// - `order == 3`: 3rd-order Beckers Vandermonde Koren / DST3FL
/// - `order == 5`: 5th-order Beckers Vandermonde Suresh–Huynh MP5
///
/// `open_sides = [west, east, south, north]`: closed outer sides (`false`) strictly zero
/// outer-wall advective and diffusive flux (exact closed-basin mass conservation).
/// When `neumann_open = true`, open sides use zero-gradient diffusion (`dC/dn = 0`) + upwind outflow.
#[allow(clippy::too_many_arguments)]
fn eval_tracer_rhs(
    src: &[f64],
    tr_rhs: &mut [f64],
    flux_u: &mut [f64],
    flux_v: &mut [f64],
    h: &[f64],
    u: &[f64],
    v: &[f64],
    mask_t: &[u8],
    mask_u: &[u8],
    mask_v: &[u8],
    diffusivity: f64,
    order: u8,
    open_sides: [bool; 4],
    periodic_ew: bool,
    neumann_open: bool,
    grid: &Grid,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    let inv_dx = 1.0 / grid.dx;
    let inv_dy = 1.0 / grid.dy;
    let k_dx = diffusivity * inv_dx;
    let k_dy = diffusivity * inv_dy;
    let [open_w, open_e, open_s, open_n] = open_sides;

    for j in 0..ny {
        let mut periodic_flux = 0.0;
        let has_periodic_wrap = periodic_ew
            && nx >= 2
            && mask_t[grid.idx_t(j, nx - 1)] != 0
            && mask_t[grid.idx_t(j, 0)] != 0;
        if has_periodic_wrap {
            let iu_w = grid.idx_u(j, 0);
            let iu_e = grid.idx_u(j, nx);
            let it_l = grid.idx_t(j, nx - 1);
            let it_r = grid.idx_t(j, 0);
            let u_val = 0.5 * (u[iu_w] + u[iu_e]);
            let tr_l = src[it_l];
            let tr_r = src[it_r];
            let adv_flux = if order >= 3 && nx >= 4 {
                let (cm2, cm1, c0, c1, c2, c3) =
                    sample_tracer_stencil_x(src, mask_t, grid, j, nx - 1, 0, true);
                u_val * beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, u_val, order, true)
            } else {
                let tr_up = 0.5 * (u_val.abs() + u_val) * tr_l;
                let tr_um = 0.5 * (u_val.abs() - u_val) * tr_r;
                tr_up - tr_um
            };
            let tr_dif = tr_l - tr_r;
            let h_m = 0.5 * (h[it_l] + h[it_r]);
            periodic_flux = h_m * (adv_flux + k_dx * tr_dif) * inv_dx;
        }
        {
            let iu = grid.idx_u(j, 0);
            if has_periodic_wrap {
                flux_u[iu] = periodic_flux;
            } else if open_w && mask_u[iu] != 0 {
                let it = grid.idx_t(j, 0);
                let u_val = u[iu];
                let tr0 = src[it];
                let tr_um = 0.5 * (u_val.abs() - u_val) * tr0;
                let tr_dif = if neumann_open { 0.0 } else { -tr0 };
                flux_u[iu] = h[it] * (-tr_um + k_dx * tr_dif) * inv_dx;
            } else {
                flux_u[iu] = 0.0;
            }
        }
        for i in 1..nx {
            let iu = grid.idx_u(j, i);
            let m = mask_u[iu] as f64;
            if m == 0.0 {
                flux_u[iu] = 0.0;
                continue;
            }
            let it_l = grid.idx_t(j, i - 1);
            let it_r = grid.idx_t(j, i);
            let u_val = u[iu];
            let tr_l = src[it_l];
            let tr_r = src[it_r];
            let adv_flux = if order >= 3 {
                let (cm2, cm1, c0, c1, c2, c3) =
                    sample_tracer_stencil_x(src, mask_t, grid, j, i - 1, i, periodic_ew);
                u_val * beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, u_val, order, true)
            } else if order == 2 {
                if u_val >= 0.0 {
                    let c_face = if i >= 2
                        && mask_t[grid.idx_t(j, i - 2)] != 0
                        && mask_t[it_l] != 0
                        && mask_t[it_r] != 0
                    {
                        let tr_ll = src[grid.idx_t(j, i - 2)];
                        tr_l + 0.5 * tvd_mc_limited_delta(tr_l - tr_ll, tr_r - tr_l)
                    } else {
                        tr_l
                    };
                    u_val * c_face
                } else {
                    let c_face = if i + 1 < nx
                        && mask_t[grid.idx_t(j, i + 1)] != 0
                        && mask_t[it_r] != 0
                        && mask_t[it_l] != 0
                    {
                        let tr_rr = src[grid.idx_t(j, i + 1)];
                        tr_r + 0.5 * tvd_mc_limited_delta(tr_r - tr_rr, tr_l - tr_r)
                    } else {
                        tr_r
                    };
                    u_val * c_face
                }
            } else {
                let tr_up = 0.5 * (u_val.abs() + u_val) * tr_l;
                let tr_um = 0.5 * (u_val.abs() - u_val) * tr_r;
                tr_up - tr_um
            };
            let tr_dif = tr_l - tr_r;
            let h_m = 0.5 * (h[it_l] + h[it_r]);
            flux_u[iu] = m * h_m * (adv_flux + k_dx * tr_dif) * inv_dx;
        }
        {
            let iu = grid.idx_u(j, nx);
            if has_periodic_wrap {
                flux_u[iu] = periodic_flux;
            } else if open_e && mask_u[iu] != 0 {
                let it = grid.idx_t(j, nx - 1);
                let u_val = u[iu];
                let tr_e = src[it];
                let tr_up = 0.5 * (u_val.abs() + u_val) * tr_e;
                let tr_dif = if neumann_open { 0.0 } else { tr_e };
                flux_u[iu] = h[it] * (tr_up + k_dx * tr_dif) * inv_dx;
            } else {
                flux_u[iu] = 0.0;
            }
        }
    }

    for i in 0..nx {
        {
            let iv = grid.idx_v(0, i);
            if open_s && mask_v[iv] != 0 {
                let it = grid.idx_t(0, i);
                let v_val = v[iv];
                let tr0 = src[it];
                let tr_um = 0.5 * (v_val.abs() - v_val) * tr0;
                let tr_dif = if neumann_open { 0.0 } else { -tr0 };
                flux_v[iv] = h[it] * (-tr_um + k_dy * tr_dif) * inv_dy;
            } else {
                flux_v[iv] = 0.0;
            }
        }
        for j in 1..ny {
            let iv = grid.idx_v(j, i);
            let m = mask_v[iv] as f64;
            if m == 0.0 {
                flux_v[iv] = 0.0;
                continue;
            }
            let it_s = grid.idx_t(j - 1, i);
            let it_n = grid.idx_t(j, i);
            let v_val = v[iv];
            let tr_s = src[it_s];
            let tr_n = src[it_n];
            let adv_flux = if order >= 3 {
                let (cm2, cm1, c0, c1, c2, c3) =
                    sample_tracer_stencil_y(src, mask_t, grid, j - 1, j, i);
                v_val * beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, v_val, order, true)
            } else if order == 2 {
                if v_val >= 0.0 {
                    let c_face = if j >= 2
                        && mask_t[grid.idx_t(j - 2, i)] != 0
                        && mask_t[it_s] != 0
                        && mask_t[it_n] != 0
                    {
                        let tr_ss = src[grid.idx_t(j - 2, i)];
                        tr_s + 0.5 * tvd_mc_limited_delta(tr_s - tr_ss, tr_n - tr_s)
                    } else {
                        tr_s
                    };
                    v_val * c_face
                } else {
                    let c_face = if j + 1 < ny
                        && mask_t[grid.idx_t(j + 1, i)] != 0
                        && mask_t[it_n] != 0
                        && mask_t[it_s] != 0
                    {
                        let tr_nn = src[grid.idx_t(j + 1, i)];
                        tr_n + 0.5 * tvd_mc_limited_delta(tr_n - tr_nn, tr_s - tr_n)
                    } else {
                        tr_n
                    };
                    v_val * c_face
                }
            } else {
                let tr_up = 0.5 * (v_val.abs() + v_val) * tr_s;
                let tr_um = 0.5 * (v_val.abs() - v_val) * tr_n;
                tr_up - tr_um
            };
            let tr_dif = tr_s - tr_n;
            let h_m = 0.5 * (h[it_s] + h[it_n]);
            flux_v[iv] = m * h_m * (adv_flux + k_dy * tr_dif) * inv_dy;
        }
        {
            let iv = grid.idx_v(ny, i);
            if open_n && mask_v[iv] != 0 {
                let it = grid.idx_t(ny - 1, i);
                let v_val = v[iv];
                let tr_n = src[it];
                let tr_up = 0.5 * (v_val.abs() + v_val) * tr_n;
                let tr_dif = if neumann_open { 0.0 } else { tr_n };
                flux_v[iv] = h[it] * (tr_up + k_dy * tr_dif) * inv_dy;
            } else {
                flux_v[iv] = 0.0;
            }
        }
    }

    for j in 0..ny {
        for i in 0..nx {
            let it = grid.idx_t(j, i);
            let rhs_u = flux_u[grid.idx_u(j, i)] - flux_u[grid.idx_u(j, i + 1)];
            let rhs_v = flux_v[grid.idx_v(j, i)] - flux_v[grid.idx_v(j + 1, i)];
            tr_rhs[it] = (mask_t[it] as f64) * (rhs_u + rhs_v);
        }
    }
}

/// Smooth per-`dt` conservative advection-diffusion step using instantaneous `(u, v)`.
#[allow(clippy::too_many_arguments)]
pub fn compute_tracer_step_dt(
    tracer: &mut [f64],
    tr_stage: &mut [f64],
    tr_rhs: &mut [f64],
    flux_u: &mut [f64],
    flux_v: &mut [f64],
    h: &[f64],
    u: &[f64],
    v: &[f64],
    mask_t: &[u8],
    mask_u: &[u8],
    mask_v: &[u8],
    diffusivity: f64,
    advection_scheme: &str,
    dt: f64,
    grid: &Grid,
) {
    compute_tracer_step_dt_bc(
        tracer,
        tr_stage,
        tr_rhs,
        flux_u,
        flux_v,
        h,
        u,
        v,
        mask_t,
        mask_u,
        mask_v,
        diffusivity,
        advection_scheme,
        [true, true, true, true],
        false,
        dt,
        grid,
    );
}

/// Boundary-aware conservative advection-diffusion step (`open_sides = [west, east, south, north]`).
/// Closed outer walls strictly enforce zero-flux (`no-flux`), guaranteeing machine-precision mass conservation.
#[allow(clippy::too_many_arguments)]
pub fn compute_tracer_step_dt_bc(
    tracer: &mut [f64],
    tr_stage: &mut [f64],
    tr_rhs: &mut [f64],
    flux_u: &mut [f64],
    flux_v: &mut [f64],
    h: &[f64],
    u: &[f64],
    v: &[f64],
    mask_t: &[u8],
    mask_u: &[u8],
    mask_v: &[u8],
    diffusivity: f64,
    advection_scheme: &str,
    open_sides: [bool; 4],
    neumann_open: bool,
    dt: f64,
    grid: &Grid,
) {
    compute_tracer_step_dt_bc_periodic(
        tracer,
        tr_stage,
        tr_rhs,
        flux_u,
        flux_v,
        h,
        u,
        v,
        mask_t,
        mask_u,
        mask_v,
        diffusivity,
        advection_scheme,
        open_sides,
        false,
        neumann_open,
        dt,
        grid,
    );
}

/// Boundary-aware conservative advection-diffusion step with optional periodic E-W wrap.
#[allow(clippy::too_many_arguments)]
pub fn compute_tracer_step_dt_bc_periodic(
    tracer: &mut [f64],
    tr_stage: &mut [f64],
    tr_rhs: &mut [f64],
    flux_u: &mut [f64],
    flux_v: &mut [f64],
    h: &[f64],
    u: &[f64],
    v: &[f64],
    mask_t: &[u8],
    mask_u: &[u8],
    mask_v: &[u8],
    diffusivity: f64,
    advection_scheme: &str,
    open_sides: [bool; 4],
    periodic_ew: bool,
    neumann_open: bool,
    dt: f64,
    grid: &Grid,
) {
    if dt <= 0.0 {
        return;
    }
    if let Some(recipe) = crate::advection_2d::AdvectionRecipe::from_scheme_str(advection_scheme, true) {
        if recipe.is_2d() {
            crate::advection_2d::step_tracer_recipe(
                tracer,
                tr_stage,
                tr_rhs,
                flux_u,
                flux_v,
                h,
                u,
                v,
                mask_t,
                mask_u,
                mask_v,
                diffusivity,
                recipe,
                open_sides,
                periodic_ew,
                false,
                neumann_open,
                dt,
                grid,
            );
            return;
        }
    }
    let inv_dx = 1.0 / grid.dx;
    let inv_dy = 1.0 / grid.dy;
    let order = parse_tracer_order(advection_scheme);

    let mut u_max = 0.0f64;
    for &val in u {
        let a = val.abs();
        if a > u_max {
            u_max = a;
        }
    }
    let mut v_max = 0.0f64;
    for &val in v {
        let a = val.abs();
        if a > v_max {
            v_max = a;
        }
    }
    let adv_rate = u_max * inv_dx + v_max * inv_dy;
    let diff_rate = 2.0 * diffusivity.max(0.0) * (inv_dx * inv_dx + inv_dy * inv_dy);
    let max_rate = (adv_rate + diff_rate) * dt;
    let cfl_cap = match order {
        1 => 0.4,
        2 => 0.35,
        _ => 0.4,
    };
    let substeps = ((max_rate / cfl_cap).ceil() as usize).clamp(1, 32);
    let sub_dt = dt / (substeps as f64);
    let nt = grid.nt();

    for _ in 0..substeps {
        if order >= 3 {
            // 3-stage Shu-Osher SSP-RK3 for 3rd-order Koren/U3 and 5th-order MP5
            // Stage 1: C^(1) = C^n + dt * L(C^n)
            eval_tracer_rhs(
                tracer,
                tr_rhs,
                flux_u,
                flux_v,
                h,
                u,
                v,
                mask_t,
                mask_u,
                mask_v,
                diffusivity,
                order,
                open_sides,
                periodic_ew,
                neumann_open,
                grid,
            );
            for it in 0..nt {
                let safe_h = if h[it].abs() < 1.0e-12 { 1.0e-12 } else { h[it] };
                let s1 = (mask_t[it] as f64) * (h[it] * tracer[it] + sub_dt * tr_rhs[it]) / safe_h;
                tr_stage[it] = if s1.is_finite() { s1 } else { tracer[it] };
            }
            // Stage 2: C^(2) = 3/4 * C^n + 1/4 * (C^(1) + dt * L(C^(1)))
            eval_tracer_rhs(
                tr_stage,
                tr_rhs,
                flux_u,
                flux_v,
                h,
                u,
                v,
                mask_t,
                mask_u,
                mask_v,
                diffusivity,
                order,
                open_sides,
                periodic_ew,
                neumann_open,
                grid,
            );
            for it in 0..nt {
                let safe_h = if h[it].abs() < 1.0e-12 { 1.0e-12 } else { h[it] };
                let e1 = (h[it] * tr_stage[it] + sub_dt * tr_rhs[it]) / safe_h;
                let s2 = (mask_t[it] as f64) * (0.75 * tracer[it] + 0.25 * e1);
                tr_stage[it] = if s2.is_finite() { s2 } else { tracer[it] };
            }
            // Stage 3: C^{n+1} = 1/3 * C^n + 2/3 * (C^(2) + dt * L(C^(2)))
            eval_tracer_rhs(
                tr_stage,
                tr_rhs,
                flux_u,
                flux_v,
                h,
                u,
                v,
                mask_t,
                mask_u,
                mask_v,
                diffusivity,
                order,
                open_sides,
                periodic_ew,
                neumann_open,
                grid,
            );
            const ONE_THIRD: f64 = 1.0 / 3.0;
            const TWO_THIRDS: f64 = 2.0 / 3.0;
            for it in 0..nt {
                let safe_h = if h[it].abs() < 1.0e-12 { 1.0e-12 } else { h[it] };
                let e2 = (h[it] * tr_stage[it] + sub_dt * tr_rhs[it]) / safe_h;
                let next = (mask_t[it] as f64) * (ONE_THIRD * tracer[it] + TWO_THIRDS * e2);
                tracer[it] = if next.is_finite() { next } else { tracer[it] };
            }
        } else if order == 2 {
            // SSP-RK2 (Heun): strictly TVD & mass-conserving
            eval_tracer_rhs(
                tracer,
                tr_rhs,
                flux_u,
                flux_v,
                h,
                u,
                v,
                mask_t,
                mask_u,
                mask_v,
                diffusivity,
                2,
                open_sides,
                periodic_ew,
                neumann_open,
                grid,
            );
            for it in 0..nt {
                let safe_h = if h[it].abs() < 1.0e-12 { 1.0e-12 } else { h[it] };
                let pred = (mask_t[it] as f64) * (h[it] * tracer[it] + sub_dt * tr_rhs[it]) / safe_h;
                tr_stage[it] = if pred.is_finite() { pred } else { tracer[it] };
            }
            eval_tracer_rhs(
                tr_stage,
                tr_rhs,
                flux_u,
                flux_v,
                h,
                u,
                v,
                mask_t,
                mask_u,
                mask_v,
                diffusivity,
                2,
                open_sides,
                periodic_ew,
                neumann_open,
                grid,
            );
            for it in 0..nt {
                let safe_h = if h[it].abs() < 1.0e-12 { 1.0e-12 } else { h[it] };
                let corr = (h[it] * tr_stage[it] + sub_dt * tr_rhs[it]) / safe_h;
                let next = (mask_t[it] as f64) * 0.5 * (tracer[it] + corr);
                tracer[it] = if next.is_finite() { next } else { tracer[it] };
            }
        } else {
            eval_tracer_rhs(
                tracer,
                tr_rhs,
                flux_u,
                flux_v,
                h,
                u,
                v,
                mask_t,
                mask_u,
                mask_v,
                diffusivity,
                1,
                open_sides,
                periodic_ew,
                neumann_open,
                grid,
            );
            for it in 0..nt {
                let safe_h = if h[it].abs() < 1.0e-12 { 1.0e-12 } else { h[it] };
                let next = (mask_t[it] as f64) * (h[it] * tracer[it] + sub_dt * tr_rhs[it]) / safe_h;
                tracer[it] = if next.is_finite() { next } else { tracer[it] };
            }
        }
    }
}
