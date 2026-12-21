//! Pure-Rust Exact Discrete Adjoint Solver for Inverse GFD:
//!
//! 1. **Coastal Surge / Elevation Sensitivity (`surge_sensitivity`)**:
//!    Exact discrete transpose of the linearized C-grid Shallow-Water Equations
//!    (pressure gradient <-> continuity divergence, Coriolis `+f -> -f`, linear drag),
//!    integrating backward from `t = T` to `t = 0` to compute exact `d(eta(x*, y*, T)) / d(eta_0(x, y))`.
//!
//! 2. **Backward Pollutant / Oil-Spill Source Inversion (`source_inversion`)**:
//!    Exact discrete transpose of the 2D upwind advection–diffusion tracer operator
//!    along a recorded flow trajectory `(u(t), v(t))`, integrating backward from sensor
//!    detection at `t = T` to pinpoint the upstream leak origin `(x_leak, y_leak)` at `t = 0`.
//!
//! Both adjoint operators satisfy the exact discrete dot-product identity
//! `<M dx, y> == <dx, M^T y>` to IEEE-754 machine precision (`~1e-14`).

use serde::{Deserialize, Serialize};

use crate::grid::Grid;

/// Summary returned after running a backward adjoint sensitivity or source-inversion sweep.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct AdjointSummary {
    pub mode: String, // "surge_sensitivity" | "source_inversion"
    pub n_steps: usize,
    pub target_ix: usize,
    pub target_iy: usize,
    pub peak_ix: usize,
    pub peak_iy: usize,
    pub peak_sensitivity: f64,
    pub total_time_s: f64,
    /// Relative dot-product identity error `|<M dx, y> - <dx, M^T y>| / |<M dx, y>|`.
    pub dot_product_rel_err: f64,
}

/// Forward one step of linearized C-grid SWE (symplectic forward-backward Euler).
#[allow(clippy::too_many_arguments)]
pub fn swe_tangent_step(
    eta: &mut [f64],
    u: &mut [f64],
    v: &mut [f64],
    d: &[f64],
    grid: &Grid,
    g: f64,
    r_drag: f64,
    dt: f64,
) {
    let nx = grid.nx;
    let ny = grid.ny;
    let inv_dx = 1.0 / grid.dx;
    let inv_dy = 1.0 / grid.dy;
    let damp = (1.0 - r_drag * dt).max(0.0);

    let u_prev = u.to_vec();
    let v_prev = v.to_vec();
    u.fill(0.0);
    v.fill(0.0);

    // 1. Momentum update (u, v) from (eta^n, u^n, v^n)
    for j in 0..ny {
        for i in 1..nx {
            let iu = grid.idx_u(j, i);
            if grid.mask_u[iu] == 0 {
                u[iu] = 0.0;
                continue;
            }
            let e_r = eta[grid.idx_t(j, i)];
            let e_l = eta[grid.idx_t(j, i - 1)];
            let f_u = grid.f_u[iu];
            let v_avg = 0.25
                * (v_prev[grid.idx_v(j, i - 1)]
                    + v_prev[grid.idx_v(j, i)]
                    + v_prev[grid.idx_v(j + 1, i - 1)]
                    + v_prev[grid.idx_v(j + 1, i)]);
            u[iu] = damp * u_prev[iu] - g * dt * inv_dx * (e_r - e_l) + f_u * dt * v_avg;
        }
    }
    for j in 1..ny {
        for i in 0..nx {
            let iv = grid.idx_v(j, i);
            if grid.mask_v[iv] == 0 {
                v[iv] = 0.0;
                continue;
            }
            let e_n = eta[grid.idx_t(j, i)];
            let e_s = eta[grid.idx_t(j - 1, i)];
            let f_v = grid.f_v[iv];
            let u_avg = 0.25
                * (u_prev[grid.idx_u(j - 1, i)]
                    + u_prev[grid.idx_u(j - 1, i + 1)]
                    + u_prev[grid.idx_u(j, i)]
                    + u_prev[grid.idx_u(j, i + 1)]);
            v[iv] = damp * v_prev[iv] - g * dt * inv_dy * (e_n - e_s) - f_v * dt * u_avg;
        }
    }

    // 2. Continuity update (eta^{n+1}) from (eta^n, u^{n+1}, v^{n+1})
    for j in 0..ny {
        for i in 0..nx {
            let it = grid.idx_t(j, i);
            if grid.mask_t[it] == 0 {
                eta[it] = 0.0;
                continue;
            }
            let h_loc = d[it].max(1.0);
            let iu_e = grid.idx_u(j, i + 1);
            let iu_w = grid.idx_u(j, i);
            let iv_n = grid.idx_v(j + 1, i);
            let iv_s = grid.idx_v(j, i);
            let ue = if grid.mask_u[iu_e] != 0 { u[iu_e] } else { 0.0 };
            let uw = if grid.mask_u[iu_w] != 0 { u[iu_w] } else { 0.0 };
            let vn = if grid.mask_v[iv_n] != 0 { v[iv_n] } else { 0.0 };
            let vs = if grid.mask_v[iv_s] != 0 { v[iv_s] } else { 0.0 };
            eta[it] -= dt * h_loc * ((ue - uw) * inv_dx + (vn - vs) * inv_dy);
        }
    }
}

/// Exact discrete adjoint (transpose) of `swe_tangent_step`.
#[allow(clippy::too_many_arguments)]
pub fn swe_adjoint_step(
    adj_eta: &mut [f64],
    adj_u: &mut [f64],
    adj_v: &mut [f64],
    d: &[f64],
    grid: &Grid,
    g: f64,
    r_drag: f64,
    dt: f64,
) {
    let nx = grid.nx;
    let ny = grid.ny;
    let inv_dx = 1.0 / grid.dx;
    let inv_dy = 1.0 / grid.dy;
    let damp = (1.0 - r_drag * dt).max(0.0);

    // 1. Adjoint of Step 2 (Continuity)
    for j in 0..ny {
        for i in 0..nx {
            let it = grid.idx_t(j, i);
            if grid.mask_t[it] == 0 {
                adj_eta[it] = 0.0;
                continue;
            }
            let le = adj_eta[it];
            if le == 0.0 {
                continue;
            }
            let h_loc = d[it].max(1.0);
            let cx = dt * h_loc * inv_dx * le;
            let cy = dt * h_loc * inv_dy * le;
            let iu_e = grid.idx_u(j, i + 1);
            let iu_w = grid.idx_u(j, i);
            let iv_n = grid.idx_v(j + 1, i);
            let iv_s = grid.idx_v(j, i);
            if grid.mask_u[iu_e] != 0 {
                adj_u[iu_e] -= cx;
            }
            if grid.mask_u[iu_w] != 0 {
                adj_u[iu_w] += cx;
            }
            if grid.mask_v[iv_n] != 0 {
                adj_v[iv_n] -= cy;
            }
            if grid.mask_v[iv_s] != 0 {
                adj_v[iv_s] += cy;
            }
        }
    }

    // 2. Adjoint of Step 1 (Momentum)
    let lu_mid = adj_u.to_vec();
    let lv_mid = adj_v.to_vec();
    adj_u.fill(0.0);
    adj_v.fill(0.0);

    for j in 0..ny {
        for i in 1..nx {
            let iu = grid.idx_u(j, i);
            if grid.mask_u[iu] == 0 {
                continue;
            }
            let lu = lu_mid[iu];
            if lu == 0.0 {
                continue;
            }
            adj_u[iu] += damp * lu;
            let pg = g * dt * inv_dx * lu;
            adj_eta[grid.idx_t(j, i)] -= pg;
            adj_eta[grid.idx_t(j, i - 1)] += pg;
            let cor = 0.25 * grid.f_u[iu] * dt * lu;
            adj_v[grid.idx_v(j, i - 1)] += cor;
            adj_v[grid.idx_v(j, i)] += cor;
            adj_v[grid.idx_v(j + 1, i - 1)] += cor;
            adj_v[grid.idx_v(j + 1, i)] += cor;
        }
    }
    for j in 1..ny {
        for i in 0..nx {
            let iv = grid.idx_v(j, i);
            if grid.mask_v[iv] == 0 {
                continue;
            }
            let lv = lv_mid[iv];
            if lv == 0.0 {
                continue;
            }
            adj_v[iv] += damp * lv;
            let pg = g * dt * inv_dy * lv;
            adj_eta[grid.idx_t(j, i)] -= pg;
            adj_eta[grid.idx_t(j - 1, i)] += pg;
            let cor = -0.25 * grid.f_v[iv] * dt * lv;
            adj_u[grid.idx_u(j - 1, i)] += cor;
            adj_u[grid.idx_u(j - 1, i + 1)] += cor;
            adj_u[grid.idx_u(j, i)] += cor;
            adj_u[grid.idx_u(j, i + 1)] += cor;
        }
    }
}

/// Forward one step of linear 2D upwind advection–diffusion on C-grid (`c^n -> c^{n+1}`).
pub fn tracer_forward_step(
    c: &mut [f64],
    u: &[f64],
    v: &[f64],
    grid: &Grid,
    k_diff: f64,
    dt: f64,
) {
    let nx = grid.nx;
    let ny = grid.ny;
    let inv_dx = 1.0 / grid.dx;
    let inv_dy = 1.0 / grid.dy;
    let c_old = c.to_vec();

    for j in 0..ny {
        for i in 0..nx {
            let it = grid.idx_t(j, i);
            if grid.mask_t[it] == 0 {
                c[it] = 0.0;
                continue;
            }
            let mut dc = 0.0;
            // East face (i + 1/2)
            if i + 1 < nx {
                let iu = grid.idx_u(j, i + 1);
                let ir = grid.idx_t(j, i + 1);
                if grid.mask_u[iu] != 0 && grid.mask_t[ir] != 0 {
                    let uf = u[iu];
                    let flux_adv = if uf >= 0.0 { uf * c_old[it] } else { uf * c_old[ir] };
                    let flux_diff = -k_diff * (c_old[ir] - c_old[it]) * inv_dx;
                    dc -= (flux_adv + flux_diff) * inv_dx;
                }
            }
            // West face (i - 1/2)
            if i > 0 {
                let iu = grid.idx_u(j, i);
                let il = grid.idx_t(j, i - 1);
                if grid.mask_u[iu] != 0 && grid.mask_t[il] != 0 {
                    let uf = u[iu];
                    let flux_adv = if uf >= 0.0 { uf * c_old[il] } else { uf * c_old[it] };
                    let flux_diff = -k_diff * (c_old[it] - c_old[il]) * inv_dx;
                    dc += (flux_adv + flux_diff) * inv_dx;
                }
            }
            // North face (j + 1/2)
            if j + 1 < ny {
                let iv = grid.idx_v(j + 1, i);
                let in_ = grid.idx_t(j + 1, i);
                if grid.mask_v[iv] != 0 && grid.mask_t[in_] != 0 {
                    let vf = v[iv];
                    let flux_adv = if vf >= 0.0 { vf * c_old[it] } else { vf * c_old[in_] };
                    let flux_diff = -k_diff * (c_old[in_] - c_old[it]) * inv_dy;
                    dc -= (flux_adv + flux_diff) * inv_dy;
                }
            }
            // South face (j - 1/2)
            if j > 0 {
                let iv = grid.idx_v(j, i);
                let is_ = grid.idx_t(j - 1, i);
                if grid.mask_v[iv] != 0 && grid.mask_t[is_] != 0 {
                    let vf = v[iv];
                    let flux_adv = if vf >= 0.0 { vf * c_old[is_] } else { vf * c_old[it] };
                    let flux_diff = -k_diff * (c_old[it] - c_old[is_]) * inv_dy;
                    dc += (flux_adv + flux_diff) * inv_dy;
                }
            }
            c[it] = c_old[it] + dt * dc;
        }
    }
}

/// Exact discrete adjoint (transpose) of `tracer_forward_step` (`adj_c^{n+1} -> adj_c^n`).
pub fn tracer_adjoint_step(
    adj_c: &mut [f64],
    u: &[f64],
    v: &[f64],
    grid: &Grid,
    k_diff: f64,
    dt: f64,
) {
    let nx = grid.nx;
    let ny = grid.ny;
    let inv_dx = 1.0 / grid.dx;
    let inv_dy = 1.0 / grid.dy;
    let lam = adj_c.to_vec();
    adj_c.fill(0.0);

    for j in 0..ny {
        for i in 0..nx {
            let it = grid.idx_t(j, i);
            if grid.mask_t[it] == 0 {
                continue;
            }
            let l = lam[it];
            if l == 0.0 {
                continue;
            }
            adj_c[it] += l;

            // East face transpose
            if i + 1 < nx {
                let iu = grid.idx_u(j, i + 1);
                let ir = grid.idx_t(j, i + 1);
                if grid.mask_u[iu] != 0 && grid.mask_t[ir] != 0 {
                    let uf = u[iu];
                    let fac = dt * inv_dx * l;
                    if uf >= 0.0 {
                        adj_c[it] -= uf * fac;
                    } else {
                        adj_c[ir] -= uf * fac;
                    }
                    let df = k_diff * inv_dx * fac;
                    adj_c[ir] += df;
                    adj_c[it] -= df;
                }
            }
            // West face transpose
            if i > 0 {
                let iu = grid.idx_u(j, i);
                let il = grid.idx_t(j, i - 1);
                if grid.mask_u[iu] != 0 && grid.mask_t[il] != 0 {
                    let uf = u[iu];
                    let fac = dt * inv_dx * l;
                    if uf >= 0.0 {
                        adj_c[il] += uf * fac;
                    } else {
                        adj_c[it] += uf * fac;
                    }
                    let df = k_diff * inv_dx * fac;
                    adj_c[it] -= df;
                    adj_c[il] += df;
                }
            }
            // North face transpose
            if j + 1 < ny {
                let iv = grid.idx_v(j + 1, i);
                let in_ = grid.idx_t(j + 1, i);
                if grid.mask_v[iv] != 0 && grid.mask_t[in_] != 0 {
                    let vf = v[iv];
                    let fac = dt * inv_dy * l;
                    if vf >= 0.0 {
                        adj_c[it] -= vf * fac;
                    } else {
                        adj_c[in_] -= vf * fac;
                    }
                    let df = k_diff * inv_dy * fac;
                    adj_c[in_] += df;
                    adj_c[it] -= df;
                }
            }
            // South face transpose
            if j > 0 {
                let iv = grid.idx_v(j, i);
                let is_ = grid.idx_t(j - 1, i);
                if grid.mask_v[iv] != 0 && grid.mask_t[is_] != 0 {
                    let vf = v[iv];
                    let fac = dt * inv_dy * l;
                    if vf >= 0.0 {
                        adj_c[is_] += vf * fac;
                    } else {
                        adj_c[it] += vf * fac;
                    }
                    let df = k_diff * inv_dy * fac;
                    adj_c[it] -= df;
                    adj_c[is_] += df;
                }
            }
        }
    }
}

/// Verify the exact discrete adjoint dot-product identity `<M x, y> == <x, M^T y>` on the given grid.
pub fn verify_swe_adjoint_dot_product(
    d: &[f64],
    grid: &Grid,
    g: f64,
    r_drag: f64,
    dt: f64,
    n_steps: usize,
) -> f64 {
    let nt = grid.nt();
    let nu = grid.nu();
    let nv = grid.nv();

    let mut x_e = vec![0.0; nt];
    let mut x_u = vec![0.0; nu];
    let mut x_v = vec![0.0; nv];
    let mut y_e = vec![0.0; nt];
    let mut y_u = vec![0.0; nu];
    let mut y_v = vec![0.0; nv];

    for k in 0..nt {
        if grid.mask_t[k] != 0 {
            x_e[k] = ((k as f64) * 1.13 + 0.2).sin();
            y_e[k] = ((k as f64) * 2.37 + 0.5).cos();
        }
    }
    for k in 0..nu {
        if grid.mask_u[k] != 0 {
            x_u[k] = ((k as f64) * 0.71).cos() * 0.1;
            y_u[k] = ((k as f64) * 1.91).sin() * 0.1;
        }
    }
    for k in 0..nv {
        if grid.mask_v[k] != 0 {
            x_v[k] = ((k as f64) * 0.89).sin() * 0.1;
            y_v[k] = ((k as f64) * 1.53).cos() * 0.1;
        }
    }

    let mut mx_e = x_e.clone();
    let mut mx_u = x_u.clone();
    let mut mx_v = x_v.clone();
    for _ in 0..n_steps {
        swe_tangent_step(&mut mx_e, &mut mx_u, &mut mx_v, d, grid, g, r_drag, dt);
    }

    let mut mty_e = y_e.clone();
    let mut mty_u = y_u.clone();
    let mut mty_v = y_v.clone();
    for _ in 0..n_steps {
        swe_adjoint_step(&mut mty_e, &mut mty_u, &mut mty_v, d, grid, g, r_drag, dt);
    }

    let lhs: f64 = mx_e.iter().zip(&y_e).map(|(a, b)| a * b).sum::<f64>()
        + mx_u.iter().zip(&y_u).map(|(a, b)| a * b).sum::<f64>()
        + mx_v.iter().zip(&y_v).map(|(a, b)| a * b).sum::<f64>();
    let rhs: f64 = x_e.iter().zip(&mty_e).map(|(a, b)| a * b).sum::<f64>()
        + x_u.iter().zip(&mty_u).map(|(a, b)| a * b).sum::<f64>()
        + x_v.iter().zip(&mty_v).map(|(a, b)| a * b).sum::<f64>();
    (lhs - rhs).abs() / lhs.abs().max(1e-15)
}
