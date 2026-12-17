//! Two-layer open boundary conditions (modal Flather/Orlanski/sponge), wind stress, bottom drag & PV.

use std::f64::consts::PI;

use crate::config::{BoundaryConditionsConfig, PhysicsConfig, ScenarioConfig};
use crate::grid::Grid;
use super::rhs::compute_c1;

/// Apply closed no-normal-flow walls and coupled barotropic+baroclinic Flather/radiative
/// open boundary conditions on outer boundary faces.
#[allow(clippy::too_many_arguments)]
pub(super) fn apply_velocity_bcs(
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
pub(super) fn apply_two_layer_sponges(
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
pub(super) fn compute_wind_stress_pa(physics: &PhysicsConfig) -> (f64, f64) {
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
pub(super) fn eval_wind_stress_at_y(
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
pub(super) fn loglaw_drag_accel(u_comp: f64, v_perp: f64, h: f64, lb: f64, karman: f64) -> f64 {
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
pub(super) fn compute_layer_pv_t(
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
