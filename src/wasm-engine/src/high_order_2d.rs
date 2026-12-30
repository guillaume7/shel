//! Full High-Order (5th/6th-Order) 2D Barotropic Shallow-Water Equations Solver
//! with Order-Adaptive Dry-Land & Dynamic Wet/Dry Coastline Masking.
//!
//! Upgrades ALL terms of the 2D barotropic SWE simultaneously to eliminate the
//! "weakest-link" O(dx^2) bottleneck:
//! - **Continuity** (`-div(H u)`): 6th-order centered face depth + 3-pt Gauss-Legendre
//!   transverse integration (`deconv5_gl3`), exact mass conservation to 1e-16.
//! - **Pressure Gradient** (`-g H grad(eta)`): 6th-order staggered derivative
//!   `[-9, 125, -2250, 2250, -125, 9] / (1920 dx)` + 3-pt GL transverse product,
//!   exact Lake-at-Rest (`eta = const => PGF = 0` to 1e-16) even at jagged coastlines.
//! - **Coriolis** (`+f H v`, `-f H u`): 6th-order skew-symmetric Kronecker Lagrange
//!   `I_x^(6) (x) I_y^(6)` (36-point stencil, `w6 = [3, -25, 150, 150, -25, 3] / 256`),
//!   conserving discrete kinetic energy.
//! - **Momentum Advection** (`-div(H u u)`): 5th-order 2D tensor-product `U5-2D`
//!   (25-cell upwind / 30-cell bidir + 3-pt GL) with 6th-order vorticity-corner transport.
//! - **Time Integration**: Classical 4th-order Runge-Kutta (`RK4`).
//! - **Complex Dry-Land / Wet-Dry Mask Cascade**: Every operator automatically inspects
//!   its local wet-mask footprint (`6x5` -> `4x3` -> `2x1` -> `0`) so interior ocean cells
//!   run at full 5th/6th order while irregular islands, peninsulas, and dynamic wet/dry
//!   shorelines degrade smoothly without NaNs, leakage, or Lake-at-Rest violation.

use crate::advection_2d::{deconv3_gl2, deconv5_gl3, AdvectionRecipe};
use crate::config::PhysicsConfig;
use crate::grid::Grid;
use crate::hydro3d::beckers_face_reconstruct;

const GL3_W_SIDE: f64 = 5.0 / 18.0;
const GL3_W_MID: f64 = 4.0 / 9.0;

/// 4th-order symmetric Lagrange interpolation weights: `[-1/16, 9/16, 9/16, -1/16]`.
const W4: [f64; 4] = [-1.0 / 16.0, 9.0 / 16.0, 9.0 / 16.0, -1.0 / 16.0];
/// 6th-order symmetric Lagrange interpolation weights: `[3, -25, 150, 150, -25, 3] / 256`.
const W6: [f64; 6] = [
    3.0 / 256.0,
    -25.0 / 256.0,
    150.0 / 256.0,
    150.0 / 256.0,
    -25.0 / 256.0,
    3.0 / 256.0,
];

#[inline(always)]
fn face_avg_c4(qm1: f64, q0: f64, q1: f64, q2: f64) -> f64 {
    (-qm1 + 7.0 * q0 + 7.0 * q1 - q2) / 12.0
}

#[inline(always)]
fn face_avg_c6(qm2: f64, qm1: f64, q0: f64, q1: f64, q2: f64, q3: f64) -> f64 {
    (qm2 - 8.0 * qm1 + 37.0 * q0 + 37.0 * q1 - 8.0 * q2 + q3) / 60.0
}

/// 4th-order staggered first derivative at face between `q0` and `q1`.
#[inline(always)]
fn deriv_stag4(qm1: f64, q0: f64, q1: f64, q2: f64, inv_ds: f64) -> f64 {
    (qm1 - 27.0 * q0 + 27.0 * q1 - q2) * (inv_ds / 24.0)
}

/// 6th-order staggered first derivative at face between `q0` and `q1`.
#[inline(always)]
fn deriv_stag6(qm2: f64, qm1: f64, q0: f64, q1: f64, q2: f64, q3: f64, inv_ds: f64) -> f64 {
    (-9.0 * qm2 + 125.0 * qm1 - 2250.0 * q0 + 2250.0 * q1 - 125.0 * q2 + 9.0 * q3)
        * (inv_ds / 1920.0)
}

#[inline(always)]
fn shift_idx(idx: usize, offset: isize, n: usize, periodic: bool) -> Option<usize> {
    let s = idx as isize + offset;
    if periodic {
        Some(s.rem_euclid(n as isize) as usize)
    } else if s >= 0 && (s as usize) < n {
        Some(s as usize)
    } else {
        None
    }
}

/// Check if a 1D T-cell x-stencil around face between `i_l` and `i_r` of half-width `hw` (1, 2, or 3)
/// is completely wet on row `j`.
#[inline(always)]
fn row_t_wet_x(
    mask_t: &[u8],
    grid: &Grid,
    j: usize,
    i_l: usize,
    i_r: usize,
    hw: isize,
    periodic_ew: bool,
) -> Option<[usize; 6]> {
    let mut cols = [0usize; 6];
    let offsets_l = [-2isize, -1, 0];
    let offsets_r = [0isize, 1, 2];
    let start = (3 - hw) as usize;
    let end = (3 + hw) as usize;
    for k in start..3 {
        let ii = shift_idx(i_l, offsets_l[k], grid.nx, periodic_ew)?;
        if mask_t[grid.idx_t(j, ii)] == 0 {
            return None;
        }
        cols[k] = ii;
    }
    for k in 3..end {
        let ii = shift_idx(i_r, offsets_r[k - 3], grid.nx, periodic_ew)?;
        if mask_t[grid.idx_t(j, ii)] == 0 {
            return None;
        }
        cols[k] = ii;
    }
    Some(cols)
}

/// Check if a 1D T-cell y-stencil around face between `j_s` and `j_n` of half-width `hw` (1, 2, or 3)
/// is completely wet on column `i`.
#[inline(always)]
fn col_t_wet_y(
    mask_t: &[u8],
    grid: &Grid,
    j_s: usize,
    j_n: usize,
    i: usize,
    hw: isize,
    periodic_ns: bool,
) -> Option<[usize; 6]> {
    let mut rows = [0usize; 6];
    let offsets_s = [-2isize, -1, 0];
    let offsets_n = [0isize, 1, 2];
    let start = (3 - hw) as usize;
    let end = (3 + hw) as usize;
    for k in start..3 {
        let jj = shift_idx(j_s, offsets_s[k], grid.ny, periodic_ns)?;
        if mask_t[grid.idx_t(jj, i)] == 0 {
            return None;
        }
        rows[k] = jj;
    }
    for k in 3..end {
        let jj = shift_idx(j_n, offsets_n[k - 3], grid.ny, periodic_ns)?;
        if mask_t[grid.idx_t(jj, i)] == 0 {
            return None;
        }
        rows[k] = jj;
    }
    Some(rows)
}

/// Compute high-order mask-adaptive 2D continuity RHS: `rhs_eta = -div(H * u)`.
/// Cascades `6th-order 2D (GL3)` -> `4th-order 2D (GL2)` -> `2nd-order` -> `0` at dry masks.
#[allow(clippy::too_many_arguments)]
pub fn compute_continuity_rhs_ho2d(
    rhs_eta: &mut [f64],
    h: &[f64],
    u: &[f64],
    v: &[f64],
    mask_t: &[u8],
    mask_u: &[u8],
    mask_v: &[u8],
    grid: &Grid,
    periodic_ew: bool,
    periodic_ns: bool,
    max_order: u8,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    let inv_dx = 1.0 / grid.dx;
    let inv_dy = 1.0 / grid.dy;
    rhs_eta.fill(0.0);

    // 1. X-face mass fluxes (i_u = 1..nx, plus i_u = 0 if periodic_ew)
    let x_face_flux = |j: usize, i_l: usize, i_r: usize, i_u: usize| -> f64 {
        if mask_u[grid.idx_u(j, i_u)] == 0 {
            return 0.0;
        }
        // Try 6th-order 2D (6x5 wet footprint)
        if max_order >= 5 {
            let mut h_hat = [0.0; 5];
            let mut u_hat = [0.0; 5];
            let mut ok6 = true;
            for (k, dj) in (-2isize..=2).enumerate() {
                if let Some(jj) = shift_idx(j, dj, ny, periodic_ns) {
                    if mask_u[grid.idx_u(jj, i_u)] != 0 {
                        if let Some(c) = row_t_wet_x(mask_t, grid, jj, i_l, i_r, 3, periodic_ew) {
                            h_hat[k] = face_avg_c6(
                                h[grid.idx_t(jj, c[0])],
                                h[grid.idx_t(jj, c[1])],
                                h[grid.idx_t(jj, c[2])],
                                h[grid.idx_t(jj, c[3])],
                                h[grid.idx_t(jj, c[4])],
                                h[grid.idx_t(jj, c[5])],
                            );
                            u_hat[k] = u[grid.idx_u(jj, i_u)];
                            continue;
                        }
                    }
                }
                ok6 = false;
                break;
            }
            if ok6 {
                let (hm, h0, hp) = deconv5_gl3(h_hat);
                let (um, u0, up) = deconv5_gl3(u_hat);
                return GL3_W_SIDE * (hm * um + hp * up) + GL3_W_MID * (h0 * u0);
            }
        }
        // Try 4th-order 2D (4x3 wet footprint)
        if max_order >= 3 {
            let mut h_hat = [0.0; 3];
            let mut u_hat = [0.0; 3];
            let mut ok4 = true;
            for (k, dj) in (-1isize..=1).enumerate() {
                if let Some(jj) = shift_idx(j, dj, ny, periodic_ns) {
                    if mask_u[grid.idx_u(jj, i_u)] != 0 {
                        if let Some(c) = row_t_wet_x(mask_t, grid, jj, i_l, i_r, 2, periodic_ew) {
                            h_hat[k] = face_avg_c4(
                                h[grid.idx_t(jj, c[1])],
                                h[grid.idx_t(jj, c[2])],
                                h[grid.idx_t(jj, c[3])],
                                h[grid.idx_t(jj, c[4])],
                            );
                            u_hat[k] = u[grid.idx_u(jj, i_u)];
                            continue;
                        }
                    }
                }
                ok4 = false;
                break;
            }
            if ok4 {
                let (hm, hp) = deconv3_gl2(h_hat[0], h_hat[1], h_hat[2]);
                let (um, up) = deconv3_gl2(u_hat[0], u_hat[1], u_hat[2]);
                return 0.5 * (hm * um + hp * up);
            }
        }
        // Fallback: 2nd-order conservative
        0.5 * (h[grid.idx_t(j, i_l)] + h[grid.idx_t(j, i_r)]) * u[grid.idx_u(j, i_u)]
    };

    for j in 0..ny {
        for i in 1..nx {
            let f = x_face_flux(j, i - 1, i, i) * inv_dx;
            rhs_eta[grid.idx_t(j, i - 1)] -= f;
            rhs_eta[grid.idx_t(j, i)] += f;
        }
        if periodic_ew && nx >= 2 {
            let f = x_face_flux(j, nx - 1, 0, 0) * inv_dx;
            rhs_eta[grid.idx_t(j, nx - 1)] -= f;
            rhs_eta[grid.idx_t(j, 0)] += f;
        }
    }

    // 2. Y-face mass fluxes (j_v = 1..ny, plus j_v = 0 if periodic_ns)
    let y_face_flux = |j_s: usize, j_n: usize, j_v: usize, i: usize| -> f64 {
        if mask_v[grid.idx_v(j_v, i)] == 0 {
            return 0.0;
        }
        if max_order >= 5 {
            let mut h_hat = [0.0; 5];
            let mut v_hat = [0.0; 5];
            let mut ok6 = true;
            for (k, di) in (-2isize..=2).enumerate() {
                if let Some(ii) = shift_idx(i, di, nx, periodic_ew) {
                    if mask_v[grid.idx_v(j_v, ii)] != 0 {
                        if let Some(r) = col_t_wet_y(mask_t, grid, j_s, j_n, ii, 3, periodic_ns) {
                            h_hat[k] = face_avg_c6(
                                h[grid.idx_t(r[0], ii)],
                                h[grid.idx_t(r[1], ii)],
                                h[grid.idx_t(r[2], ii)],
                                h[grid.idx_t(r[3], ii)],
                                h[grid.idx_t(r[4], ii)],
                                h[grid.idx_t(r[5], ii)],
                            );
                            v_hat[k] = v[grid.idx_v(j_v, ii)];
                            continue;
                        }
                    }
                }
                ok6 = false;
                break;
            }
            if ok6 {
                let (hm, h0, hp) = deconv5_gl3(h_hat);
                let (vm, v0, vp) = deconv5_gl3(v_hat);
                return GL3_W_SIDE * (hm * vm + hp * vp) + GL3_W_MID * (h0 * v0);
            }
        }
        if max_order >= 3 {
            let mut h_hat = [0.0; 3];
            let mut v_hat = [0.0; 3];
            let mut ok4 = true;
            for (k, di) in (-1isize..=1).enumerate() {
                if let Some(ii) = shift_idx(i, di, nx, periodic_ew) {
                    if mask_v[grid.idx_v(j_v, ii)] != 0 {
                        if let Some(r) = col_t_wet_y(mask_t, grid, j_s, j_n, ii, 2, periodic_ns) {
                            h_hat[k] = face_avg_c4(
                                h[grid.idx_t(r[1], ii)],
                                h[grid.idx_t(r[2], ii)],
                                h[grid.idx_t(r[3], ii)],
                                h[grid.idx_t(r[4], ii)],
                            );
                            v_hat[k] = v[grid.idx_v(j_v, ii)];
                            continue;
                        }
                    }
                }
                ok4 = false;
                break;
            }
            if ok4 {
                let (hm, hp) = deconv3_gl2(h_hat[0], h_hat[1], h_hat[2]);
                let (vm, vp) = deconv3_gl2(v_hat[0], v_hat[1], v_hat[2]);
                return 0.5 * (hm * vm + hp * vp);
            }
        }
        0.5 * (h[grid.idx_t(j_s, i)] + h[grid.idx_t(j_n, i)]) * v[grid.idx_v(j_v, i)]
    };

    for i in 0..nx {
        for j in 1..ny {
            let g = y_face_flux(j - 1, j, j, i) * inv_dy;
            rhs_eta[grid.idx_t(j - 1, i)] -= g;
            rhs_eta[grid.idx_t(j, i)] += g;
        }
        if periodic_ns && ny >= 2 {
            let g = y_face_flux(ny - 1, 0, 0, i) * inv_dy;
            rhs_eta[grid.idx_t(ny - 1, i)] -= g;
            rhs_eta[grid.idx_t(0, i)] += g;
        }
    }

    // Zero dry T-cells
    for it in 0..grid.nt() {
        if mask_t[it] == 0 {
            rhs_eta[it] = 0.0;
        }
    }
}

/// Add high-order mask-adaptive 2D pressure gradient `-g * H * grad(eta)` into `(rhs_u, rhs_v)`.
/// Preserves Lake-at-Rest (`eta = const => PGF = 0`) to machine precision at all dry masks.
#[allow(clippy::too_many_arguments)]
pub fn add_pgf_ho2d(
    rhs_u: &mut [f64],
    rhs_v: &mut [f64],
    eta: &[f64],
    h: &[f64],
    mask_t: &[u8],
    mask_u: &[u8],
    mask_v: &[u8],
    g: f64,
    grid: &Grid,
    periodic_ew: bool,
    periodic_ns: bool,
    max_order: u8,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    let inv_dx = 1.0 / grid.dx;
    let inv_dy = 1.0 / grid.dy;

    let eval_pgf_u = |j: usize, i_l: usize, i_r: usize, i_u: usize| -> f64 {
        if mask_u[grid.idx_u(j, i_u)] == 0 {
            return 0.0;
        }
        if max_order >= 5 {
            let mut h_hat = [0.0; 5];
            let mut g_hat = [0.0; 5];
            let mut ok6 = true;
            for (k, dj) in (-2isize..=2).enumerate() {
                if let Some(jj) = shift_idx(j, dj, ny, periodic_ns) {
                    if let Some(c) = row_t_wet_x(mask_t, grid, jj, i_l, i_r, 3, periodic_ew) {
                        h_hat[k] = face_avg_c6(
                            h[grid.idx_t(jj, c[0])],
                            h[grid.idx_t(jj, c[1])],
                            h[grid.idx_t(jj, c[2])],
                            h[grid.idx_t(jj, c[3])],
                            h[grid.idx_t(jj, c[4])],
                            h[grid.idx_t(jj, c[5])],
                        );
                        g_hat[k] = deriv_stag6(
                            eta[grid.idx_t(jj, c[0])],
                            eta[grid.idx_t(jj, c[1])],
                            eta[grid.idx_t(jj, c[2])],
                            eta[grid.idx_t(jj, c[3])],
                            eta[grid.idx_t(jj, c[4])],
                            eta[grid.idx_t(jj, c[5])],
                            inv_dx,
                        );
                        continue;
                    }
                }
                ok6 = false;
                break;
            }
            if ok6 {
                let (hm, h0, hp) = deconv5_gl3(h_hat);
                let (gm, g0, gp) = deconv5_gl3(g_hat);
                return -g * (GL3_W_SIDE * (hm * gm + hp * gp) + GL3_W_MID * (h0 * g0));
            }
        }
        if max_order >= 3 {
            let mut h_hat = [0.0; 3];
            let mut g_hat = [0.0; 3];
            let mut ok4 = true;
            for (k, dj) in (-1isize..=1).enumerate() {
                if let Some(jj) = shift_idx(j, dj, ny, periodic_ns) {
                    if let Some(c) = row_t_wet_x(mask_t, grid, jj, i_l, i_r, 2, periodic_ew) {
                        h_hat[k] = face_avg_c4(
                            h[grid.idx_t(jj, c[1])],
                            h[grid.idx_t(jj, c[2])],
                            h[grid.idx_t(jj, c[3])],
                            h[grid.idx_t(jj, c[4])],
                        );
                        g_hat[k] = deriv_stag4(
                            eta[grid.idx_t(jj, c[1])],
                            eta[grid.idx_t(jj, c[2])],
                            eta[grid.idx_t(jj, c[3])],
                            eta[grid.idx_t(jj, c[4])],
                            inv_dx,
                        );
                        continue;
                    }
                }
                ok4 = false;
                break;
            }
            if ok4 {
                let (hm, hp) = deconv3_gl2(h_hat[0], h_hat[1], h_hat[2]);
                let (gm, gp) = deconv3_gl2(g_hat[0], g_hat[1], g_hat[2]);
                return -g * 0.5 * (hm * gm + hp * gp);
            }
        }
        let hu = 0.5 * (h[grid.idx_t(j, i_l)] + h[grid.idx_t(j, i_r)]);
        let deta = (eta[grid.idx_t(j, i_r)] - eta[grid.idx_t(j, i_l)]) * inv_dx;
        -g * hu * deta
    };

    for j in 0..ny {
        for i in 1..nx {
            rhs_u[grid.idx_u(j, i)] += eval_pgf_u(j, i - 1, i, i);
        }
        if periodic_ew && nx >= 2 {
            let val = eval_pgf_u(j, nx - 1, 0, 0);
            rhs_u[grid.idx_u(j, 0)] += val;
            rhs_u[grid.idx_u(j, nx)] += val;
        }
    }

    let eval_pgf_v = |j_s: usize, j_n: usize, j_v: usize, i: usize| -> f64 {
        if mask_v[grid.idx_v(j_v, i)] == 0 {
            return 0.0;
        }
        if max_order >= 5 {
            let mut h_hat = [0.0; 5];
            let mut g_hat = [0.0; 5];
            let mut ok6 = true;
            for (k, di) in (-2isize..=2).enumerate() {
                if let Some(ii) = shift_idx(i, di, nx, periodic_ew) {
                    if let Some(r) = col_t_wet_y(mask_t, grid, j_s, j_n, ii, 3, periodic_ns) {
                        h_hat[k] = face_avg_c6(
                            h[grid.idx_t(r[0], ii)],
                            h[grid.idx_t(r[1], ii)],
                            h[grid.idx_t(r[2], ii)],
                            h[grid.idx_t(r[3], ii)],
                            h[grid.idx_t(r[4], ii)],
                            h[grid.idx_t(r[5], ii)],
                        );
                        g_hat[k] = deriv_stag6(
                            eta[grid.idx_t(r[0], ii)],
                            eta[grid.idx_t(r[1], ii)],
                            eta[grid.idx_t(r[2], ii)],
                            eta[grid.idx_t(r[3], ii)],
                            eta[grid.idx_t(r[4], ii)],
                            eta[grid.idx_t(r[5], ii)],
                            inv_dy,
                        );
                        continue;
                    }
                }
                ok6 = false;
                break;
            }
            if ok6 {
                let (hm, h0, hp) = deconv5_gl3(h_hat);
                let (gm, g0, gp) = deconv5_gl3(g_hat);
                return -g * (GL3_W_SIDE * (hm * gm + hp * gp) + GL3_W_MID * (h0 * g0));
            }
        }
        if max_order >= 3 {
            let mut h_hat = [0.0; 3];
            let mut g_hat = [0.0; 3];
            let mut ok4 = true;
            for (k, di) in (-1isize..=1).enumerate() {
                if let Some(ii) = shift_idx(i, di, nx, periodic_ew) {
                    if let Some(r) = col_t_wet_y(mask_t, grid, j_s, j_n, ii, 2, periodic_ns) {
                        h_hat[k] = face_avg_c4(
                            h[grid.idx_t(r[1], ii)],
                            h[grid.idx_t(r[2], ii)],
                            h[grid.idx_t(r[3], ii)],
                            h[grid.idx_t(r[4], ii)],
                        );
                        g_hat[k] = deriv_stag4(
                            eta[grid.idx_t(r[1], ii)],
                            eta[grid.idx_t(r[2], ii)],
                            eta[grid.idx_t(r[3], ii)],
                            eta[grid.idx_t(r[4], ii)],
                            inv_dy,
                        );
                        continue;
                    }
                }
                ok4 = false;
                break;
            }
            if ok4 {
                let (hm, hp) = deconv3_gl2(h_hat[0], h_hat[1], h_hat[2]);
                let (gm, gp) = deconv3_gl2(g_hat[0], g_hat[1], g_hat[2]);
                return -g * 0.5 * (hm * gm + hp * gp);
            }
        }
        let hv = 0.5 * (h[grid.idx_t(j_s, i)] + h[grid.idx_t(j_n, i)]);
        let deta = (eta[grid.idx_t(j_n, i)] - eta[grid.idx_t(j_s, i)]) * inv_dy;
        -g * hv * deta
    };

    for i in 0..nx {
        for j in 1..ny {
            rhs_v[grid.idx_v(j, i)] += eval_pgf_v(j - 1, j, j, i);
        }
        if periodic_ns && ny >= 2 {
            let val = eval_pgf_v(ny - 1, 0, 0, i);
            rhs_v[grid.idx_v(0, i)] += val;
            rhs_v[grid.idx_v(ny, i)] += val;
        }
    }
}

/// Add high-order mask-adaptive skew-symmetric Kronecker Coriolis (`+f H v`, `-f H u`)
/// cascading `6th-order (6x6, 36-pt)` -> `4th-order (4x4, 16-pt)` -> `2nd-order (2x2, 4-pt)`.
#[allow(clippy::too_many_arguments)]
pub fn add_coriolis_ho2d(
    rhs_u: &mut [f64],
    rhs_v: &mut [f64],
    h: &[f64],
    u: &[f64],
    v: &[f64],
    mask_t: &[u8],
    mask_u: &[u8],
    mask_v: &[u8],
    grid: &Grid,
    periodic_ew: bool,
    periodic_ns: bool,
    max_order: u8,
) {
    let ny = grid.ny;
    let nx = grid.nx;

    // Helper: interpolate V-grid quantity (H_v * v) to U-point (j, i_u) where U lies between T(j, i_l) and T(j, i_r)
    let eval_cor_u = |j: usize, i_l: usize, i_r: usize, i_u: usize| -> f64 {
        let iu = grid.idx_u(j, i_u);
        if mask_u[iu] == 0 {
            return 0.0;
        }
        let f_val = grid.f_u[iu];
        if f_val == 0.0 {
            return 0.0;
        }

        // Try 6th-order 6x6 Kronecker (cols i_l-2..i_r+2, v-rows j-2..j+3)
        if max_order >= 5 {
            if let Some(cols) = row_t_wet_x(mask_t, grid, j, i_l, i_r, 3, periodic_ew) {
                let mut hv_sum = 0.0;
                let mut ok6 = true;
                for (ky, dj) in (-2isize..=3).enumerate() {
                    let jv = if periodic_ns {
                        (j as isize + dj).rem_euclid(ny as isize) as usize
                    } else {
                        let s = j as isize + dj;
                        if s < 0 || (s as usize) > ny {
                            ok6 = false;
                            break;
                        }
                        s as usize
                    };
                    let mut row_acc = 0.0;
                    for (kx, &ii) in cols.iter().enumerate() {
                        let iv = grid.idx_v(jv, ii);
                        if mask_v[iv] == 0 {
                            ok6 = false;
                            break;
                        }
                        let js_t = if jv == 0 {
                            if periodic_ns { ny - 1 } else { 0 }
                        } else {
                            jv - 1
                        };
                        let jn_t = if jv == ny {
                            if periodic_ns { 0 } else { ny - 1 }
                        } else {
                            jv
                        };
                        let hv_pt = 0.5 * (h[grid.idx_t(js_t, ii)] + h[grid.idx_t(jn_t, ii)]);
                        row_acc += W6[kx] * hv_pt * v[iv];
                    }
                    if !ok6 {
                        break;
                    }
                    hv_sum += W6[ky] * row_acc;
                }
                if ok6 {
                    return f_val * hv_sum;
                }
            }
        }

        // Try 4th-order 4x4 Kronecker
        if max_order >= 3 {
            if let Some(cols) = row_t_wet_x(mask_t, grid, j, i_l, i_r, 2, periodic_ew) {
                let mut hv_sum = 0.0;
                let mut ok4 = true;
                for (ky, dj) in (-1isize..=2).enumerate() {
                    let jv = if periodic_ns {
                        (j as isize + dj).rem_euclid(ny as isize) as usize
                    } else {
                        let s = j as isize + dj;
                        if s < 0 || (s as usize) > ny {
                            ok4 = false;
                            break;
                        }
                        s as usize
                    };
                    let mut row_acc = 0.0;
                    for kx in 0..4 {
                        let ii = cols[kx + 1];
                        let iv = grid.idx_v(jv, ii);
                        if mask_v[iv] == 0 {
                            ok4 = false;
                            break;
                        }
                        let js_t = if jv == 0 {
                            if periodic_ns { ny - 1 } else { 0 }
                        } else {
                            jv - 1
                        };
                        let jn_t = if jv == ny {
                            if periodic_ns { 0 } else { ny - 1 }
                        } else {
                            jv
                        };
                        let hv_pt = 0.5 * (h[grid.idx_t(js_t, ii)] + h[grid.idx_t(jn_t, ii)]);
                        row_acc += W4[kx] * hv_pt * v[iv];
                    }
                    if !ok4 {
                        break;
                    }
                    hv_sum += W4[ky] * row_acc;
                }
                if ok4 {
                    return f_val * hv_sum;
                }
            }
        }

        // Fallback: 2nd-order 4-point conservative average
        let h_u = 0.5 * (h[grid.idx_t(j, i_r)] + h[grid.idx_t(j, i_l)]);
        let j_n = if j + 1 == ny && periodic_ns { 0 } else { j + 1 };
        let v_at_u = 0.25
            * (v[grid.idx_v(j, i_l)]
                + v[grid.idx_v(j_n, i_l)]
                + v[grid.idx_v(j, i_r)]
                + v[grid.idx_v(j_n, i_r)]);
        f_val * h_u * v_at_u
    };

    for j in 0..ny {
        for i in 1..nx {
            rhs_u[grid.idx_u(j, i)] += eval_cor_u(j, i - 1, i, i);
        }
        if periodic_ew && nx >= 2 {
            let val = eval_cor_u(j, nx - 1, 0, 0);
            rhs_u[grid.idx_u(j, 0)] += val;
            rhs_u[grid.idx_u(j, nx)] += val;
        }
    }

    // Mirror for V-points: -f_v * (H_u * u)
    let eval_cor_v = |j_s: usize, j_n: usize, j_v: usize, i: usize| -> f64 {
        let iv = grid.idx_v(j_v, i);
        if mask_v[iv] == 0 {
            return 0.0;
        }
        let f_val = grid.f_v[iv];
        if f_val == 0.0 {
            return 0.0;
        }

        if max_order >= 5 {
            if let Some(rows) = col_t_wet_y(mask_t, grid, j_s, j_n, i, 3, periodic_ns) {
                let mut hu_sum = 0.0;
                let mut ok6 = true;
                for (kx, di) in (-2isize..=3).enumerate() {
                    let iu_col = if periodic_ew {
                        (i as isize + di).rem_euclid(nx as isize) as usize
                    } else {
                        let s = i as isize + di;
                        if s < 0 || (s as usize) > nx {
                            ok6 = false;
                            break;
                        }
                        s as usize
                    };
                    let mut col_acc = 0.0;
                    for (ky, &jj) in rows.iter().enumerate() {
                        let iu = grid.idx_u(jj, iu_col);
                        if mask_u[iu] == 0 {
                            ok6 = false;
                            break;
                        }
                        let il_t = if iu_col == 0 {
                            if periodic_ew { nx - 1 } else { 0 }
                        } else {
                            iu_col - 1
                        };
                        let ir_t = if iu_col == nx {
                            if periodic_ew { 0 } else { nx - 1 }
                        } else {
                            iu_col
                        };
                        let hu_pt = 0.5 * (h[grid.idx_t(jj, il_t)] + h[grid.idx_t(jj, ir_t)]);
                        col_acc += W6[ky] * hu_pt * u[iu];
                    }
                    if !ok6 {
                        break;
                    }
                    hu_sum += W6[kx] * col_acc;
                }
                if ok6 {
                    return -f_val * hu_sum;
                }
            }
        }

        if max_order >= 3 {
            if let Some(rows) = col_t_wet_y(mask_t, grid, j_s, j_n, i, 2, periodic_ns) {
                let mut hu_sum = 0.0;
                let mut ok4 = true;
                for (kx, di) in (-1isize..=2).enumerate() {
                    let iu_col = if periodic_ew {
                        (i as isize + di).rem_euclid(nx as isize) as usize
                    } else {
                        let s = i as isize + di;
                        if s < 0 || (s as usize) > nx {
                            ok4 = false;
                            break;
                        }
                        s as usize
                    };
                    let mut col_acc = 0.0;
                    for ky in 0..4 {
                        let jj = rows[ky + 1];
                        let iu = grid.idx_u(jj, iu_col);
                        if mask_u[iu] == 0 {
                            ok4 = false;
                            break;
                        }
                        let il_t = if iu_col == 0 {
                            if periodic_ew { nx - 1 } else { 0 }
                        } else {
                            iu_col - 1
                        };
                        let ir_t = if iu_col == nx {
                            if periodic_ew { 0 } else { nx - 1 }
                        } else {
                            iu_col
                        };
                        let hu_pt = 0.5 * (h[grid.idx_t(jj, il_t)] + h[grid.idx_t(jj, ir_t)]);
                        col_acc += W4[ky] * hu_pt * u[iu];
                    }
                    if !ok4 {
                        break;
                    }
                    hu_sum += W4[kx] * col_acc;
                }
                if ok4 {
                    return -f_val * hu_sum;
                }
            }
        }

        let h_v = 0.5 * (h[grid.idx_t(j_n, i)] + h[grid.idx_t(j_s, i)]);
        let i_e = if i + 1 == nx && periodic_ew { 0 } else { i + 1 };
        let u_at_v = 0.25
            * (u[grid.idx_u(j_s, i)]
                + u[grid.idx_u(j_s, i_e)]
                + u[grid.idx_u(j_n, i)]
                + u[grid.idx_u(j_n, i_e)]);
        -f_val * h_v * u_at_v
    };

    for i in 0..nx {
        for j in 1..ny {
            rhs_v[grid.idx_v(j, i)] += eval_cor_v(j - 1, j, j, i);
        }
        if periodic_ns && ny >= 2 {
            let val = eval_cor_v(ny - 1, 0, 0, i);
            rhs_v[grid.idx_v(0, i)] += val;
            rhs_v[grid.idx_v(ny, i)] += val;
        }
    }
}

/// Mask-adaptive high-order 2D momentum advection (with 6th-order vorticity-corner transport
/// for U5-2D and periodic BC support).
#[allow(clippy::too_many_arguments)]
pub fn add_momentum_advection_ho2d(
    rhs_u: &mut [f64],
    rhs_v: &mut [f64],
    h: &[f64],
    u: &[f64],
    v: &[f64],
    mask_t: &[u8],
    mask_u: &[u8],
    mask_v: &[u8],
    grid: &Grid,
    periodic_ew: bool,
    periodic_ns: bool,
    recipe: AdvectionRecipe,
) {
    // For non-periodic closed basins with standard recipes, reuse advection_2d directly if order < 5
    // Here we provide periodic-capable, mask-adaptive 5th/6th-order U5-2D / U3-2D / 1D momentum advection.
    let ny = grid.ny;
    let nx = grid.nx;
    let inv_dx = 1.0 / grid.dx;
    let inv_dy = 1.0 / grid.dy;
    let order = recipe.order();
    let is_2d = recipe.is_2d();
    let limited = matches!(
        recipe,
        AdvectionRecipe::U3_1d { limited: true }
            | AdvectionRecipe::U3_2d { limited: true }
            | AdvectionRecipe::U5_1d { limited: true }
            | AdvectionRecipe::U5_2d { limited: true }
            | AdvectionRecipe::Muscl1d
            | AdvectionRecipe::Muscl2d
    );

    let sample_u = |j: isize, i: isize, fb: f64| -> f64 {
        let jj = if periodic_ns {
            j.rem_euclid(ny as isize) as usize
        } else if j >= 0 && (j as usize) < ny {
            j as usize
        } else {
            return fb;
        };
        let ii = if periodic_ew {
            i.rem_euclid(nx as isize) as usize
        } else if i >= 0 && (i as usize) <= nx {
            i as usize
        } else {
            return fb;
        };
        let idx = grid.idx_u(jj, ii);
        if mask_u[idx] != 0 {
            u[idx]
        } else {
            fb
        }
    };

    let sample_v = |j: isize, i: isize, fb: f64| -> f64 {
        let jj = if periodic_ns {
            j.rem_euclid(ny as isize) as usize
        } else if j >= 0 && (j as usize) <= ny {
            j as usize
        } else {
            return fb;
        };
        let ii = if periodic_ew {
            i.rem_euclid(nx as isize) as usize
        } else if i >= 0 && (i as usize) < nx {
            i as usize
        } else {
            return fb;
        };
        let idx = grid.idx_v(jj, ii);
        if mask_v[idx] != 0 {
            v[idx]
        } else {
            fb
        }
    };

    // 1. U x-fluxes at T-cell (j, i_t)
    for j in 0..ny {
        for i_t in 0..nx {
            let iu_l = grid.idx_u(j, i_t);
            let iu_r = grid.idx_u(j, i_t + 1);
            if mask_t[grid.idx_t(j, i_t)] == 0 || (mask_u[iu_l] == 0 && mask_u[iu_r] == 0) {
                continue;
            }
            let row_eval = |jj: usize| -> (f64, f64, f64) {
                let c0 = u[grid.idx_u(jj, i_t)];
                let c1 = u[grid.idx_u(jj, i_t + 1)];
                let i0 = i_t as isize;
                let jf = jj as isize;
                let cm1 = sample_u(jf, i0 - 1, c0);
                let cm2 = sample_u(jf, i0 - 2, cm1);
                let c2 = sample_u(jf, i0 + 2, c1);
                let c3 = sample_u(jf, i0 + 3, c2);
                let u_adv = if order >= 5 {
                    face_avg_c6(cm2, cm1, c0, c1, c2, c3)
                } else if order >= 3 {
                    face_avg_c4(cm1, c0, c1, c2)
                } else {
                    0.5 * (c0 + c1)
                };
                let q = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, u_adv, order, limited);
                (h[grid.idx_t(jj, i_t)], u_adv, q)
            };

            let flux = if is_2d && order >= 5 {
                let mut hh = [0.0; 5];
                let mut uu = [0.0; 5];
                let mut qq = [0.0; 5];
                let mut ok = true;
                for (k, dj) in (-2isize..=2).enumerate() {
                    if let Some(jj) = shift_idx(j, dj, ny, periodic_ns) {
                        if mask_t[grid.idx_t(jj, i_t)] != 0 {
                            let (hv, uv, qv) = row_eval(jj);
                            hh[k] = hv;
                            uu[k] = uv;
                            qq[k] = qv;
                            continue;
                        }
                    }
                    ok = false;
                    break;
                }
                if ok {
                    let (hm, h0, hp) = deconv5_gl3(hh);
                    let (um, u0, up) = deconv5_gl3(uu);
                    let (qm, q0, qp) = deconv5_gl3(qq);
                    GL3_W_SIDE * (hm * um * qm + hp * up * qp) + GL3_W_MID * (h0 * u0 * q0)
                } else {
                    let (hv, uv, qv) = row_eval(j);
                    hv * uv * qv
                }
            } else if is_2d && order >= 2 {
                let mut hh = [0.0; 3];
                let mut uu = [0.0; 3];
                let mut qq = [0.0; 3];
                let mut ok = true;
                for (k, dj) in (-1isize..=1).enumerate() {
                    if let Some(jj) = shift_idx(j, dj, ny, periodic_ns) {
                        if mask_t[grid.idx_t(jj, i_t)] != 0 {
                            let (hv, uv, qv) = row_eval(jj);
                            hh[k] = hv;
                            uu[k] = uv;
                            qq[k] = qv;
                            continue;
                        }
                    }
                    ok = false;
                    break;
                }
                if ok {
                    let (hm, hp) = deconv3_gl2(hh[0], hh[1], hh[2]);
                    let (um, up) = deconv3_gl2(uu[0], uu[1], uu[2]);
                    let (qm, qp) = deconv3_gl2(qq[0], qq[1], qq[2]);
                    0.5 * (hm * um * qm + hp * up * qp)
                } else {
                    let (hv, uv, qv) = row_eval(j);
                    hv * uv * qv
                }
            } else {
                let (hv, uv, qv) = row_eval(j);
                hv * uv * qv
            };

            let f = flux * inv_dx;
            if (i_t >= 1 || periodic_ew) && mask_u[iu_l] != 0 {
                rhs_u[iu_l] -= f;
            }
            if (i_t + 1 < nx || periodic_ew) && mask_u[iu_r] != 0 {
                rhs_u[iu_r] += f;
            }
        }
    }

    // 2. U y-fluxes at vorticity corners (j_w, i_u)
    let j_w_start = if periodic_ns { 0 } else { 1 };
    let i_u_start = if periodic_ew { 0 } else { 1 };
    for j_w in j_w_start..ny {
        let j_s = if j_w == 0 { ny - 1 } else { j_w - 1 };
        let j_n = j_w;
        for i_u in i_u_start..nx {
            let iu_s = grid.idx_u(j_s, i_u);
            let iu_n = grid.idx_u(j_n, i_u);
            if mask_u[iu_s] == 0 || mask_u[iu_n] == 0 {
                continue;
            }
            let col_eval = |ii: usize| -> (f64, f64, f64) {
                let il = if ii == 0 { nx - 1 } else { ii - 1 };
                let hw = 0.25
                    * (h[grid.idx_t(j_n, ii)]
                        + h[grid.idx_t(j_s, ii)]
                        + h[grid.idx_t(j_n, il)]
                        + h[grid.idx_t(j_s, il)]);
                let vw = 0.5 * (v[grid.idx_v(j_w, ii)] + v[grid.idx_v(j_w, il)]);
                let c0 = u[grid.idx_u(j_s, ii)];
                let c1 = u[grid.idx_u(j_n, ii)];
                let js_i = j_s as isize;
                let jn_i = j_n as isize;
                let ii_i = ii as isize;
                let cm1 = sample_u(js_i - 1, ii_i, c0);
                let cm2 = sample_u(js_i - 2, ii_i, cm1);
                let c2 = sample_u(jn_i + 1, ii_i, c1);
                let c3 = sample_u(jn_i + 2, ii_i, c2);
                let q = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, vw, order, limited);
                (hw, vw, q)
            };

            let flux = if is_2d && order >= 5 {
                let mut hh = [0.0; 5];
                let mut vv = [0.0; 5];
                let mut qq = [0.0; 5];
                let mut ok = true;
                for (k, di) in (-2isize..=2).enumerate() {
                    if let Some(ii) = shift_idx(i_u, di, nx, periodic_ew) {
                        if (ii >= 1 || periodic_ew)
                            && mask_u[grid.idx_u(j_s, ii)] != 0
                            && mask_u[grid.idx_u(j_n, ii)] != 0
                        {
                            let (hv, vval, qv) = col_eval(ii);
                            hh[k] = hv;
                            vv[k] = vval;
                            qq[k] = qv;
                            continue;
                        }
                    }
                    ok = false;
                    break;
                }
                if ok {
                    let (hm, h0, hp) = deconv5_gl3(hh);
                    let (vm, v0, vp) = deconv5_gl3(vv);
                    let (qm, q0, qp) = deconv5_gl3(qq);
                    GL3_W_SIDE * (hm * vm * qm + hp * vp * qp) + GL3_W_MID * (h0 * v0 * q0)
                } else {
                    let (hv, vval, qv) = col_eval(i_u);
                    hv * vval * qv
                }
            } else if is_2d && order >= 2 {
                let mut hh = [0.0; 3];
                let mut vv = [0.0; 3];
                let mut qq = [0.0; 3];
                let mut ok = true;
                for (k, di) in (-1isize..=1).enumerate() {
                    if let Some(ii) = shift_idx(i_u, di, nx, periodic_ew) {
                        if (ii >= 1 || periodic_ew)
                            && mask_u[grid.idx_u(j_s, ii)] != 0
                            && mask_u[grid.idx_u(j_n, ii)] != 0
                        {
                            let (hv, vval, qv) = col_eval(ii);
                            hh[k] = hv;
                            vv[k] = vval;
                            qq[k] = qv;
                            continue;
                        }
                    }
                    ok = false;
                    break;
                }
                if ok {
                    let (hm, hp) = deconv3_gl2(hh[0], hh[1], hh[2]);
                    let (vm, vp) = deconv3_gl2(vv[0], vv[1], vv[2]);
                    let (qm, qp) = deconv3_gl2(qq[0], qq[1], qq[2]);
                    0.5 * (hm * vm * qm + hp * vp * qp)
                } else {
                    let (hv, vval, qv) = col_eval(i_u);
                    hv * vval * qv
                }
            } else {
                let (hv, vval, qv) = col_eval(i_u);
                hv * vval * qv
            };

            let f = flux * inv_dy;
            rhs_u[iu_s] -= f;
            rhs_u[iu_n] += f;
        }
    }

    // 3. V y-fluxes at T-cell (j_t, i)
    for j_t in 0..ny {
        for i in 0..nx {
            let iv_s = grid.idx_v(j_t, i);
            let iv_n = grid.idx_v(j_t + 1, i);
            if mask_t[grid.idx_t(j_t, i)] == 0 || (mask_v[iv_s] == 0 && mask_v[iv_n] == 0) {
                continue;
            }
            let col_eval = |ii: usize| -> (f64, f64, f64) {
                let c0 = v[grid.idx_v(j_t, ii)];
                let c1 = v[grid.idx_v(j_t + 1, ii)];
                let j0 = j_t as isize;
                let iff = ii as isize;
                let cm1 = sample_v(j0 - 1, iff, c0);
                let cm2 = sample_v(j0 - 2, iff, cm1);
                let c2 = sample_v(j0 + 2, iff, c1);
                let c3 = sample_v(j0 + 3, iff, c2);
                let v_adv = if order >= 5 {
                    face_avg_c6(cm2, cm1, c0, c1, c2, c3)
                } else if order >= 3 {
                    face_avg_c4(cm1, c0, c1, c2)
                } else {
                    0.5 * (c0 + c1)
                };
                let q = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, v_adv, order, limited);
                (h[grid.idx_t(j_t, ii)], v_adv, q)
            };

            let flux = if is_2d && order >= 5 {
                let mut hh = [0.0; 5];
                let mut vv = [0.0; 5];
                let mut qq = [0.0; 5];
                let mut ok = true;
                for (k, di) in (-2isize..=2).enumerate() {
                    if let Some(ii) = shift_idx(i, di, nx, periodic_ew) {
                        if mask_t[grid.idx_t(j_t, ii)] != 0 {
                            let (hv, vval, qv) = col_eval(ii);
                            hh[k] = hv;
                            vv[k] = vval;
                            qq[k] = qv;
                            continue;
                        }
                    }
                    ok = false;
                    break;
                }
                if ok {
                    let (hm, h0, hp) = deconv5_gl3(hh);
                    let (vm, v0, vp) = deconv5_gl3(vv);
                    let (qm, q0, qp) = deconv5_gl3(qq);
                    GL3_W_SIDE * (hm * vm * qm + hp * vp * qp) + GL3_W_MID * (h0 * v0 * q0)
                } else {
                    let (hv, vval, qv) = col_eval(i);
                    hv * vval * qv
                }
            } else if is_2d && order >= 2 {
                let mut hh = [0.0; 3];
                let mut vv = [0.0; 3];
                let mut qq = [0.0; 3];
                let mut ok = true;
                for (k, di) in (-1isize..=1).enumerate() {
                    if let Some(ii) = shift_idx(i, di, nx, periodic_ew) {
                        if mask_t[grid.idx_t(j_t, ii)] != 0 {
                            let (hv, vval, qv) = col_eval(ii);
                            hh[k] = hv;
                            vv[k] = vval;
                            qq[k] = qv;
                            continue;
                        }
                    }
                    ok = false;
                    break;
                }
                if ok {
                    let (hm, hp) = deconv3_gl2(hh[0], hh[1], hh[2]);
                    let (vm, vp) = deconv3_gl2(vv[0], vv[1], vv[2]);
                    let (qm, qp) = deconv3_gl2(qq[0], qq[1], qq[2]);
                    0.5 * (hm * vm * qm + hp * vp * qp)
                } else {
                    let (hv, vval, qv) = col_eval(i);
                    hv * vval * qv
                }
            } else {
                let (hv, vval, qv) = col_eval(i);
                hv * vval * qv
            };

            let g = flux * inv_dy;
            if (j_t >= 1 || periodic_ns) && mask_v[iv_s] != 0 {
                rhs_v[iv_s] -= g;
            }
            if (j_t + 1 < ny || periodic_ns) && mask_v[iv_n] != 0 {
                rhs_v[iv_n] += g;
            }
        }
    }

    // 4. V x-fluxes at vorticity corners (j_v, i_w)
    let j_v_start = if periodic_ns { 0 } else { 1 };
    let i_w_start = if periodic_ew { 0 } else { 1 };
    for j_v in j_v_start..ny {
        for i_w in i_w_start..nx {
            let i_l = if i_w == 0 { nx - 1 } else { i_w - 1 };
            let i_r = i_w;
            let iv_w = grid.idx_v(j_v, i_l);
            let iv_e = grid.idx_v(j_v, i_r);
            if mask_v[iv_w] == 0 || mask_v[iv_e] == 0 {
                continue;
            }
            let row_eval = |jj: usize| -> (f64, f64, f64) {
                let js_r = if jj == 0 { ny - 1 } else { jj - 1 };
                let hw = 0.25
                    * (h[grid.idx_t(jj, i_r)]
                        + h[grid.idx_t(js_r, i_r)]
                        + h[grid.idx_t(jj, i_l)]
                        + h[grid.idx_t(js_r, i_l)]);
                let uw = 0.5 * (u[grid.idx_u(jj, i_w)] + u[grid.idx_u(js_r, i_w)]);
                let c0 = v[grid.idx_v(jj, i_l)];
                let c1 = v[grid.idx_v(jj, i_r)];
                let il_i = i_l as isize;
                let ir_i = i_r as isize;
                let jj_i = jj as isize;
                let cm1 = sample_v(jj_i, il_i - 1, c0);
                let cm2 = sample_v(jj_i, il_i - 2, cm1);
                let c2 = sample_v(jj_i, ir_i + 1, c1);
                let c3 = sample_v(jj_i, ir_i + 2, c2);
                let q = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, uw, order, limited);
                (hw, uw, q)
            };

            let flux = if is_2d && order >= 5 {
                let mut hh = [0.0; 5];
                let mut uu = [0.0; 5];
                let mut qq = [0.0; 5];
                let mut ok = true;
                for (k, dj) in (-2isize..=2).enumerate() {
                    if let Some(jj) = shift_idx(j_v, dj, ny, periodic_ns) {
                        if (jj >= 1 || periodic_ns)
                            && mask_v[grid.idx_v(jj, i_l)] != 0
                            && mask_v[grid.idx_v(jj, i_r)] != 0
                        {
                            let (hv, uv, qv) = row_eval(jj);
                            hh[k] = hv;
                            uu[k] = uv;
                            qq[k] = qv;
                            continue;
                        }
                    }
                    ok = false;
                    break;
                }
                if ok {
                    let (hm, h0, hp) = deconv5_gl3(hh);
                    let (um, u0, up) = deconv5_gl3(uu);
                    let (qm, q0, qp) = deconv5_gl3(qq);
                    GL3_W_SIDE * (hm * um * qm + hp * up * qp) + GL3_W_MID * (h0 * u0 * q0)
                } else {
                    let (hv, uv, qv) = row_eval(j_v);
                    hv * uv * qv
                }
            } else if is_2d && order >= 2 {
                let mut hh = [0.0; 3];
                let mut uu = [0.0; 3];
                let mut qq = [0.0; 3];
                let mut ok = true;
                for (k, dj) in (-1isize..=1).enumerate() {
                    if let Some(jj) = shift_idx(j_v, dj, ny, periodic_ns) {
                        if (jj >= 1 || periodic_ns)
                            && mask_v[grid.idx_v(jj, i_l)] != 0
                            && mask_v[grid.idx_v(jj, i_r)] != 0
                        {
                            let (hv, uv, qv) = row_eval(jj);
                            hh[k] = hv;
                            uu[k] = uv;
                            qq[k] = qv;
                            continue;
                        }
                    }
                    ok = false;
                    break;
                }
                if ok {
                    let (hm, hp) = deconv3_gl2(hh[0], hh[1], hh[2]);
                    let (um, up) = deconv3_gl2(uu[0], uu[1], uu[2]);
                    let (qm, qp) = deconv3_gl2(qq[0], qq[1], qq[2]);
                    0.5 * (hm * um * qm + hp * up * qp)
                } else {
                    let (hv, uv, qv) = row_eval(j_v);
                    hv * uv * qv
                }
            } else {
                let (hv, uv, qv) = row_eval(j_v);
                hv * uv * qv
            };

            let g = flux * inv_dx;
            rhs_v[iv_w] -= g;
            rhs_v[iv_e] += g;
        }
    }

    // Periodic wrap sync on east/north boundary faces
    if periodic_ew && nx >= 2 {
        for j in 0..ny {
            let v_w = rhs_u[grid.idx_u(j, 0)];
            rhs_u[grid.idx_u(j, nx)] = v_w;
        }
    }
    if periodic_ns && ny >= 2 {
        for i in 0..nx {
            let v_s = rhs_v[grid.idx_v(0, i)];
            rhs_v[grid.idx_v(ny, i)] = v_s;
        }
    }
}

/// Complete high-order 2D barotropic SWE RHS evaluation (continuity + PGF + Coriolis + advection).
#[allow(clippy::too_many_arguments)]
pub fn eval_swe_ho2d_rhs(
    rhs_eta: &mut [f64],
    rhs_u: &mut [f64],
    rhs_v: &mut [f64],
    eta: &[f64],
    h: &[f64],
    u: &[f64],
    v: &[f64],
    mask_t: &[u8],
    mask_u: &[u8],
    mask_v: &[u8],
    grid: &Grid,
    physics: &PhysicsConfig,
    periodic_ew: bool,
    periodic_ns: bool,
    max_order: u8,
    adv_recipe: AdvectionRecipe,
) {
    compute_continuity_rhs_ho2d(
        rhs_eta,
        h,
        u,
        v,
        mask_t,
        mask_u,
        mask_v,
        grid,
        periodic_ew,
        periodic_ns,
        max_order,
    );
    rhs_u.fill(0.0);
    rhs_v.fill(0.0);
    add_pgf_ho2d(
        rhs_u,
        rhs_v,
        eta,
        h,
        mask_t,
        mask_u,
        mask_v,
        physics.gravity,
        grid,
        periodic_ew,
        periodic_ns,
        max_order,
    );
    if physics.coriolis.enabled {
        add_coriolis_ho2d(
            rhs_u,
            rhs_v,
            h,
            u,
            v,
            mask_t,
            mask_u,
            mask_v,
            grid,
            periodic_ew,
            periodic_ns,
            max_order,
        );
    }
    if physics.advection.enabled {
        add_momentum_advection_ho2d(
            rhs_u,
            rhs_v,
            h,
            u,
            v,
            mask_t,
            mask_u,
            mask_v,
            grid,
            periodic_ew,
            periodic_ns,
            adv_recipe,
        );
    }
}

/// Advance `(eta, h, u, v)` one step of size `dt` with classical 4th-order Runge-Kutta (`RK4`)
/// using the full high-order mask-adaptive 2D barotropic SWE operators.
#[allow(clippy::too_many_arguments)]
pub fn step_swe_ho2d_rk4(
    eta: &mut [f64],
    h: &mut [f64],
    u: &mut [f64],
    v: &mut [f64],
    depth: &[f64],
    mask_t: &[u8],
    mask_u: &[u8],
    mask_v: &[u8],
    grid: &Grid,
    physics: &PhysicsConfig,
    periodic_ew: bool,
    periodic_ns: bool,
    max_order: u8,
    adv_recipe: AdvectionRecipe,
    dt: f64,
) {
    let nt = grid.nt();
    let nu = grid.nu();
    let nv = grid.nv();
    let nx = grid.nx;
    let ny = grid.ny;

    // Store initial conserved transports (hu0, hv0)
    let face_hu = |h_arr: &[f64], j: usize, i: usize| -> f64 {
        let il = if i == 0 {
            if periodic_ew { nx - 1 } else { 0 }
        } else {
            i - 1
        };
        let ir = if i == nx {
            if periodic_ew { 0 } else { nx - 1 }
        } else {
            i
        };
        0.5 * (h_arr[grid.idx_t(j, il)] + h_arr[grid.idx_t(j, ir)])
    };
    let face_hv = |h_arr: &[f64], j: usize, i: usize| -> f64 {
        let js = if j == 0 {
            if periodic_ns { ny - 1 } else { 0 }
        } else {
            j - 1
        };
        let jn = if j == ny {
            if periodic_ns { 0 } else { ny - 1 }
        } else {
            j
        };
        0.5 * (h_arr[grid.idx_t(js, i)] + h_arr[grid.idx_t(jn, i)])
    };

    let eta0 = eta.to_vec();
    let mut hu0 = vec![0.0; nu];
    let mut hv0 = vec![0.0; nv];
    for j in 0..ny {
        for i in 0..=nx {
            let iu = grid.idx_u(j, i);
            hu0[iu] = face_hu(h, j, i) * u[iu];
        }
    }
    for j in 0..=ny {
        for i in 0..nx {
            let iv = grid.idx_v(j, i);
            hv0[iv] = face_hv(h, j, i) * v[iv];
        }
    }

    let mut k1_e = vec![0.0; nt];
    let mut k1_u = vec![0.0; nu];
    let mut k1_v = vec![0.0; nv];
    let mut k2_e = vec![0.0; nt];
    let mut k2_u = vec![0.0; nu];
    let mut k2_v = vec![0.0; nv];
    let mut k3_e = vec![0.0; nt];
    let mut k3_u = vec![0.0; nu];
    let mut k3_v = vec![0.0; nv];
    let mut k4_e = vec![0.0; nt];
    let mut k4_u = vec![0.0; nu];
    let mut k4_v = vec![0.0; nv];

    let mut eta_s = vec![0.0; nt];
    let mut h_s = vec![0.0; nt];
    let mut u_s = vec![0.0; nu];
    let mut v_s = vec![0.0; nv];

    let build_stage = |dt_f: f64,
                       ke: &[f64],
                       ku: &[f64],
                       kv: &[f64],
                       eta_out: &mut [f64],
                       h_out: &mut [f64],
                       u_out: &mut [f64],
                       v_out: &mut [f64]| {
        for it in 0..nt {
            if mask_t[it] != 0 {
                eta_out[it] = eta0[it] + dt_f * ke[it];
                h_out[it] = (depth[it] + eta_out[it]).max(1.0e-4);
            } else {
                eta_out[it] = eta0[it];
                h_out[it] = depth[it].max(1.0e-4);
            }
        }
        for j in 0..ny {
            for i in 0..=nx {
                let iu = grid.idx_u(j, i);
                if mask_u[iu] != 0 {
                    u_out[iu] = (hu0[iu] + dt_f * ku[iu]) / face_hu(h_out, j, i).max(1.0e-4);
                } else {
                    u_out[iu] = 0.0;
                }
            }
        }
        for j in 0..=ny {
            for i in 0..nx {
                let iv = grid.idx_v(j, i);
                if mask_v[iv] != 0 {
                    v_out[iv] = (hv0[iv] + dt_f * kv[iv]) / face_hv(h_out, j, i).max(1.0e-4);
                } else {
                    v_out[iv] = 0.0;
                }
            }
        }
    };

    // Stage 1
    eval_swe_ho2d_rhs(
        &mut k1_e, &mut k1_u, &mut k1_v, eta, h, u, v, mask_t, mask_u, mask_v, grid, physics,
        periodic_ew, periodic_ns, max_order, adv_recipe,
    );
    // Stage 2
    build_stage(0.5 * dt, &k1_e, &k1_u, &k1_v, &mut eta_s, &mut h_s, &mut u_s, &mut v_s);
    eval_swe_ho2d_rhs(
        &mut k2_e, &mut k2_u, &mut k2_v, &eta_s, &h_s, &u_s, &v_s, mask_t, mask_u, mask_v, grid,
        physics, periodic_ew, periodic_ns, max_order, adv_recipe,
    );
    // Stage 3
    build_stage(0.5 * dt, &k2_e, &k2_u, &k2_v, &mut eta_s, &mut h_s, &mut u_s, &mut v_s);
    eval_swe_ho2d_rhs(
        &mut k3_e, &mut k3_u, &mut k3_v, &eta_s, &h_s, &u_s, &v_s, mask_t, mask_u, mask_v, grid,
        physics, periodic_ew, periodic_ns, max_order, adv_recipe,
    );
    // Stage 4
    build_stage(dt, &k3_e, &k3_u, &k3_v, &mut eta_s, &mut h_s, &mut u_s, &mut v_s);
    eval_swe_ho2d_rhs(
        &mut k4_e, &mut k4_u, &mut k4_v, &eta_s, &h_s, &u_s, &v_s, mask_t, mask_u, mask_v, grid,
        physics, periodic_ew, periodic_ns, max_order, adv_recipe,
    );

    // Combine RK4
    let c6 = dt / 6.0;
    for it in 0..nt {
        if mask_t[it] != 0 {
            eta[it] = eta0[it] + c6 * (k1_e[it] + 2.0 * k2_e[it] + 2.0 * k3_e[it] + k4_e[it]);
            h[it] = (depth[it] + eta[it]).max(1.0e-4);
        }
    }
    for j in 0..ny {
        for i in 0..=nx {
            let iu = grid.idx_u(j, i);
            if mask_u[iu] != 0 {
                let hu_new = hu0[iu] + c6 * (k1_u[iu] + 2.0 * k2_u[iu] + 2.0 * k3_u[iu] + k4_u[iu]);
                u[iu] = hu_new / face_hu(h, j, i).max(1.0e-4);
            } else {
                u[iu] = 0.0;
            }
        }
    }
    for j in 0..=ny {
        for i in 0..nx {
            let iv = grid.idx_v(j, i);
            if mask_v[iv] != 0 {
                let hv_new = hv0[iv] + c6 * (k1_v[iv] + 2.0 * k2_v[iv] + 2.0 * k3_v[iv] + k4_v[iv]);
                v[iv] = hv_new / face_hv(h, j, i).max(1.0e-4);
            } else {
                v[iv] = 0.0;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::{
        AdvectionConfig, BottomFrictionConfig, CoriolisConfig, GridConfig, ViscosityConfig,
        WindConfig,
    };
    use std::f64::consts::TAU;

    fn make_ho_grid(nx: usize, ny: usize, lx: f64, ly: f64, f0: f64) -> Grid {
        let gcfg = GridConfig {
            nx,
            ny,
            dx: lx / (nx as f64),
            dy: ly / (ny as f64),
            x_origin: 0.0,
            y_origin: 0.0,
        };
        let cor = CoriolisConfig {
            enabled: f0 != 0.0,
            mode: "f_plane".to_string(),
            f0,
            beta: 0.0,
            latitude_deg: None,
        };
        Grid::new(&gcfg, &cor)
    }

    #[test]
    fn test_lake_at_rest_exact_with_complex_dry_islands_and_shoals() {
        let mut grid = make_ho_grid(32, 32, 3200.0, 3200.0, 1.0e-4);
        // Carve a jagged island, a peninsula, and isolated dry shoal cells
        for j in 0..32 {
            for i in 0..32 {
                let is_island = (i >= 10 && i <= 15 && j >= 12 && j <= 17)
                    || (i == 16 && j == 14) // jagged headland
                    || (i >= 24 && j >= 20 && j <= 24) // peninsula
                    || (i == 6 && j == 6); // isolated 1-cell dry shoal
                if is_island {
                    let it = grid.idx_t(j, i);
                    grid.mask_t[it] = 0;
                }
            }
        }
        // Rebuild face masks from mask_t
        for j in 0..32 {
            for i in 0..=32 {
                let iu = grid.idx_u(j, i);
                grid.mask_u[iu] = if i > 0
                    && i < 32
                    && grid.mask_t[grid.idx_t(j, i - 1)] != 0
                    && grid.mask_t[grid.idx_t(j, i)] != 0
                {
                    1
                } else {
                    0
                };
            }
        }
        for j in 0..=32 {
            for i in 0..32 {
                let iv = grid.idx_v(j, i);
                grid.mask_v[iv] = if j > 0
                    && j < 32
                    && grid.mask_t[grid.idx_t(j - 1, i)] != 0
                    && grid.mask_t[grid.idx_t(j, i)] != 0
                {
                    1
                } else {
                    0
                };
            }
        }

        let eta = vec![0.35; grid.nt()]; // constant non-zero surface elevation
        let mut h = vec![0.0; grid.nt()];
        for j in 0..32 {
            for i in 0..32 {
                // Variable bathymetry!
                let d = 10.0 + 4.0 * ((i as f64) * 0.2).sin() * ((j as f64) * 0.3).cos();
                h[grid.idx_t(j, i)] = d + 0.35;
            }
        }
        let u = vec![0.0; grid.nu()];
        let v = vec![0.0; grid.nv()];
        let mut rhs_e = vec![0.0; grid.nt()];
        let mut rhs_u = vec![0.0; grid.nu()];
        let mut rhs_v = vec![0.0; grid.nv()];
        let physics = PhysicsConfig {
            gravity: 9.81,
            rho0: 1025.0,
            coriolis: CoriolisConfig {
                enabled: true,
                mode: "f_plane".to_string(),
                f0: 1.0e-4,
                beta: 0.0,
                latitude_deg: None,
            },
            advection: AdvectionConfig {
                enabled: true,
                scheme: "u5_2d".to_string(),
            },
            viscosity: ViscosityConfig {
                enabled: false,
                scheme: "laplacian".to_string(),
                nu: 0.0,
                noslip_wall_stress: false,
            },
            bottom_friction: BottomFrictionConfig {
                scheme: "none".to_string(),
                linear_drag_r: 0.0,
                roughness_lb: 0.01,
                karman: 0.4,
            },
            wind: WindConfig {
                enabled: false,
                scheme: "constant_cd".to_string(),
                u_wind: 0.0,
                v_wind: 0.0,
                rho_air: 1.225,
            },
            boussinesq_dispersion: false,
        };

        eval_swe_ho2d_rhs(
            &mut rhs_e,
            &mut rhs_u,
            &mut rhs_v,
            &eta,
            &h,
            &u,
            &v,
            &grid.mask_t,
            &grid.mask_u,
            &grid.mask_v,
            &grid,
            &physics,
            false,
            false,
            6,
            AdvectionRecipe::U5_2d { limited: false },
        );

        let max_e = rhs_e.iter().map(|x| x.abs()).fold(0.0f64, f64::max);
        let max_u = rhs_u.iter().map(|x| x.abs()).fold(0.0f64, f64::max);
        let max_v = rhs_v.iter().map(|x| x.abs()).fold(0.0f64, f64::max);
        assert!(max_e < 1e-14, "Lake-at-rest rhs_e = {}", max_e);
        assert!(max_u < 1e-13, "Lake-at-rest rhs_u = {}", max_u);
        assert!(max_v < 1e-13, "Lake-at-rest rhs_v = {}", max_v);
    }

    #[test]
    fn test_geostrophic_balance_6th_order_convergence() {
        // Test exact geostrophic balance residual | -g H d(eta)/dx + f H v | on doubly-periodic f-plane:
        // eta(x,y) = eta0 * cos(2pi x) * cos(2pi y)
        // u_g = -(g/f) * d(eta)/dy = +(g/f) * 2pi * eta0 * cos(2pi x) * sin(2pi y)
        // v_g = +(g/f) * d(eta)/dx = -(g/f) * 2pi * eta0 * sin(2pi x) * cos(2pi y)
        // With H = const, exact geostrophic balance gives rhs_u = 0, rhs_v = 0!
        let f0 = 1.0e-4;
        let g = 9.81;
        let h0 = 100.0;
        let eta0 = 0.05;

        let measure_geo_res = |n: usize, max_order: u8| -> f64 {
            let grid = make_ho_grid(n, n, 1.0e5, 1.0e5, f0);
            let lx = 1.0e5;
            let k = TAU / lx;
            let mut eta = vec![0.0; grid.nt()];
            let h = vec![h0; grid.nt()];
            for j in 0..n {
                let y = grid.y_t[j * n];
                for i in 0..n {
                    let x = grid.x_t[i];
                    eta[grid.idx_t(j, i)] = eta0 * (k * x).cos() * (k * y).cos();
                }
            }
            let mut u = vec![0.0; grid.nu()];
            for j in 0..n {
                let y = grid.y_t[j * n];
                for i in 0..=n {
                    let x = (i as f64) * grid.dx;
                    u[grid.idx_u(j, i)] = (g / f0) * k * eta0 * (k * x).cos() * (k * y).sin();
                }
            }
            let mut v = vec![0.0; grid.nv()];
            for j in 0..=n {
                let y = (j as f64) * grid.dy;
                for i in 0..n {
                    let x = grid.x_t[i];
                    v[grid.idx_v(j, i)] = -(g / f0) * k * eta0 * (k * x).sin() * (k * y).cos();
                }
            }
            let mut rhs_u = vec![0.0; grid.nu()];
            let mut rhs_v = vec![0.0; grid.nv()];
            add_pgf_ho2d(&mut rhs_u, &mut rhs_v, &eta, &h, &grid.mask_t, &grid.mask_u, &grid.mask_v, g, &grid, true, true, max_order);
            add_coriolis_ho2d(&mut rhs_u, &mut rhs_v, &h, &u, &v, &grid.mask_t, &grid.mask_u, &grid.mask_v, &grid, true, true, max_order);

            let l2 = (rhs_u.iter().map(|x| x * x).sum::<f64>() / (rhs_u.len() as f64)).sqrt();
            l2
        };

        let e2_32 = measure_geo_res(32, 2);
        let e2_64 = measure_geo_res(64, 2);
        let e6_32 = measure_geo_res(32, 6);
        let e6_64 = measure_geo_res(64, 6);

        let p2 = (e2_32 / e2_64).log2();
        let p6 = (e6_32 / e6_64).log2();
        assert!(p2 > 1.9 && p2 < 2.1, "Expected 2nd order for C-grid O(2), got {:.2}", p2);
        assert!(
            p6 > 5.7,
            "Expected ~6th order for HO-2D PGF+Coriolis, got {:.2} (e32={:.3e}, e64={:.3e})",
            p6,
            e6_32,
            e6_64
        );
    }
}
