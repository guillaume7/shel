//! Conservative momentum tendencies & velocity time step (`ComputeSpaceU_CS`, `ComputeTimeU_FT`).
//!
//! Matches calibrated Python/MATLAB SHEL:
//! - Pressure gradient: `-g * H_u * d(eta)/dx`, `-g * H_v * d(eta)/dy`
//! - Advection: exact MATLAB flux-form centered stencil (+ optional 1st-order upwind)
//! - Viscosity: exact MATLAB un-averaged cross-stream `H_old` Laplacian (+ optional biharmonic)
//! - Coriolis: 4-point conservative average `f_u * v_at_u * H_u`, `-f_v * u_at_v * H_v`
//! - Bottom friction: `none`, `linear`, `loglaw_matlab` with non-reversing limiter
//! - Wind stress: `matlab_piecewise` Cd(|U|) or `constant_cd`
//!
//! Zero heap allocations per step.

use crate::config::PhysicsConfig;
use crate::grid::Grid;

/// Compute conservative momentum RHS (`rhs_u`, `rhs_v`) into caller-owned buffers.
///
/// `face_mask_u` / `face_mask_v` are `u8` (`0` or `1`) — either static `grid.mask_u/v`
/// (canonical SHEL mode) or dynamic wet-dry gated masks (wetting & drying mode).
#[allow(clippy::too_many_arguments)]
pub fn compute_momentum_rhs(
    rhs_u: &mut [f64],
    rhs_v: &mut [f64],
    lap_u_scratch: &mut [f64],
    lap_v_scratch: &mut [f64],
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
    let ny = grid.ny;
    let nx = grid.nx;
    let dx = grid.dx;
    let dy = grid.dy;
    let inv_dx = 1.0 / dx;
    let inv_dy = 1.0 / dy;
    let g = physics.gravity;

    rhs_u.fill(0.0);
    rhs_v.fill(0.0);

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
                rhs_u[iu] = m * (-g * h_u * d_eta_dx);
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
                rhs_v[iv] = m * (-g * h_v * d_eta_dy);
            }
        }
    }

    // -----------------------------------------------------------------------
    // 2. Advection (centered MATLAB, 1D U1/MUSCL/U3/U5, or full 2D stencils)
    // -----------------------------------------------------------------------
    if physics.advection.enabled {
        add_advection_dispatch(
            rhs_u,
            rhs_v,
            h,
            u,
            v,
            face_mask_u,
            face_mask_v,
            grid,
            &physics.advection.scheme,
        );
    }

    // -----------------------------------------------------------------------
    // 3. Viscosity (evaluated at old time level: u_old, v_old, h_old)
    // -----------------------------------------------------------------------
    if physics.viscosity.enabled && physics.viscosity.nu != 0.0 {
        let nu = physics.viscosity.nu;
        let noslip_wall_stress = physics.viscosity.noslip_wall_stress;
        if physics.viscosity.scheme.eq_ignore_ascii_case("biharmonic") {
            add_viscosity_biharmonic(
                rhs_u,
                rhs_v,
                lap_u_scratch,
                lap_v_scratch,
                h_old,
                u_old,
                v_old,
                face_mask_u,
                face_mask_v,
                nu,
                noslip_wall_stress,
                grid,
            );
        } else {
            add_viscosity_laplacian_matlab(
                rhs_u,
                rhs_v,
                h_old,
                u_old,
                v_old,
                face_mask_u,
                face_mask_v,
                nu,
                noslip_wall_stress,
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
                    rhs_u[iu] += m * grid.f_u[iu] * v_at_u * h_u;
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
                    rhs_v[iv] += m * (-grid.f_v[iv] * u_at_v * h_v);
                }
            }
        }
    }

    // -----------------------------------------------------------------------
    // 5. Log-law bottom friction (evaluated at old time level + non-reversing limiter)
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
                rhs_u[iu] = apply_nonreversing_limiter(rhs_u[iu], stress, m);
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
                rhs_v[iv] = apply_nonreversing_limiter(rhs_v[iv], stress, m);
            }
        }
    }

    // -----------------------------------------------------------------------
    // 6. Surface wind stress (`windstress_matlab` or `constant_cd`)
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
            for iu in 0..rhs_u.len() {
                rhs_u[iu] += (face_mask_u[iu] as f64) * tau_u;
            }
        }
        if tau_v != 0.0 {
            for iv in 0..rhs_v.len() {
                rhs_v[iv] += (face_mask_v[iv] as f64) * tau_v;
            }
        }
    }
}

/// Dispatch 2D barotropic momentum advection to legacy MATLAB centered / 1st-order upwind
/// or any 1D/2D `AdvectionRecipe` (`muscl`, `u3`, `u5`, `u1_2d`, `muscl_2d`, `u3_2d`, `u5_2d`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn add_advection_dispatch(
    rhs_u: &mut [f64],
    rhs_v: &mut [f64],
    h: &[f64],
    u: &[f64],
    v: &[f64],
    mu: &[u8],
    mv: &[u8],
    grid: &Grid,
    scheme: &str,
) {
    if scheme.eq_ignore_ascii_case("upwind_first") {
        add_advection_upwind_first(rhs_u, rhs_v, h, u, v, mu, mv, grid);
    } else if scheme.eq_ignore_ascii_case("centered")
        || scheme.eq_ignore_ascii_case("centered_matlab")
        || scheme.eq_ignore_ascii_case("cd2")
        || scheme.is_empty()
    {
        add_advection_centered_matlab(rhs_u, rhs_v, h, u, v, mu, mv, grid);
    } else if let Some(recipe) = crate::advection_2d::AdvectionRecipe::from_scheme_str(scheme, false) {
        crate::advection_2d::add_momentum_advection_recipe(
            rhs_u, rhs_v, h, u, v, mu, mv, grid, recipe,
        );
    } else {
        add_advection_centered_matlab(rhs_u, rhs_v, h, u, v, mu, mv, grid);
    }
}

/// Exact MATLAB `ComputeSpaceU_CS` centered flux-form advection for U and V.
#[allow(clippy::too_many_arguments)]
pub(crate) fn add_advection_centered_matlab(
    rhs_u: &mut [f64],
    rhs_v: &mut [f64],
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

    // U-component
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
            let east = (mu[grid.idx_u(j, i + 1)] as f64) * (u_e + u_c) * (u_e + u_c) * h[grid.idx_t(j, i)];
            let west = (mu[grid.idx_u(j, i - 1)] as f64) * (u_c + u_w) * (u_c + u_w) * h[grid.idx_t(j, i - 1)];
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
            rhs_u[iu] += m * adv;
        }
    }

    // V-component (exact transpose mirror of U)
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
            let north = (mv[grid.idx_v(j + 1, i)] as f64) * (v_n + v_c) * (v_n + v_c) * h[grid.idx_t(j, i)];
            let south = (mv[grid.idx_v(j - 1, i)] as f64) * (v_c + v_s) * (v_c + v_s) * h[grid.idx_t(j - 1, i)];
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
            rhs_v[iv] += m * adv;
        }
    }
}

/// First-order conservative upwind momentum advection (Method Builder alternative).
#[allow(clippy::too_many_arguments)]
pub(crate) fn add_advection_upwind_first(
    rhs_u: &mut [f64],
    rhs_v: &mut [f64],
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

    // U-component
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
            rhs_u[iu] += m * adv;
        }
    }

    // V-component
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
            rhs_v[iv] += m * adv;
        }
    }
}

/// Exact MATLAB `ComputeSpaceU_CS.m:76-84` conservative Laplacian viscosity,
/// with opt-in physical no-slip tangential wall shear stress (`noslip_wall_stress == true`).
///
/// When `noslip_wall_stress == false`, multiplying the cross-stream diffusive flux by the
/// neighbor face mask `mu[j±1,i]` (or `mv[j,i±1]`) zeroes wall shear stress (matching 2010
/// MATLAB parity). When `noslip_wall_stress == true`, solid walls (`mu[nb] == 0`) apply
/// Dirichlet `u_wall = 0` tangential drag using the local wet face depth `H_wet > 0`,
/// generating realistic no-slip boundary-layer vorticity sheets around islands and headlands.
#[allow(clippy::too_many_arguments)]
pub(crate) fn add_viscosity_laplacian_matlab(
    rhs_u: &mut [f64],
    rhs_v: &mut [f64],
    h_old: &[f64],
    u_old: &[f64],
    v_old: &[f64],
    mu: &[u8],
    mv: &[u8],
    nu: f64,
    noslip_wall_stress: bool,
    grid: &Grid,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    let dx = grid.dx;
    let dy = grid.dy;

    // U-component (exact match to diffusion.py:78-95 when noslip_wall_stress == false)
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
                let mu_n = mu[grid.idx_u(j + 1, i)];
                let mu_s = mu[grid.idx_u(j - 1, i)];
                let h_u_wet = (0.5 * (h_old[grid.idx_t(j, i)] + h_old[grid.idx_t(j, i - 1)])).max(0.0);
                let flux_n = if mu_n != 0 {
                    (nu / dy) * h_old[grid.idx_t(j, i)] * (u_old[grid.idx_u(j + 1, i)] - u_old[iu])
                } else if noslip_wall_stress {
                    // Dirichlet u_wall = 0 at solid face (j + 1, i) using positive wet depth
                    (nu / dy) * h_u_wet * (0.0 - u_old[iu])
                } else {
                    0.0
                };
                let flux_s = if mu_s != 0 {
                    (nu / dy) * h_old[grid.idx_t(j - 1, i)] * (u_old[iu] - u_old[grid.idx_u(j - 1, i)])
                } else if noslip_wall_stress {
                    // Dirichlet u_wall = 0 at solid face (j - 1, i) using positive wet depth
                    (nu / dy) * h_u_wet * (u_old[iu] - 0.0)
                } else {
                    0.0
                };
                (flux_n - flux_s) / dy
            } else {
                0.0
            };

            rhs_u[iu] += m * (diff_x + diff_y);
        }
    }

    // V-component (exact transpose mirror of U)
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
                let mv_e = mv[grid.idx_v(j, i + 1)];
                let mv_w = mv[grid.idx_v(j, i - 1)];
                let h_v_wet = (0.5 * (h_old[grid.idx_t(j, i)] + h_old[grid.idx_t(j - 1, i)])).max(0.0);
                let flux_e = if mv_e != 0 {
                    (nu / dx) * h_old[grid.idx_t(j, i)] * (v_old[grid.idx_v(j, i + 1)] - v_old[iv])
                } else if noslip_wall_stress {
                    (nu / dx) * h_v_wet * (0.0 - v_old[iv])
                } else {
                    0.0
                };
                let flux_w = if mv_w != 0 {
                    (nu / dx) * h_old[grid.idx_t(j, i - 1)] * (v_old[iv] - v_old[grid.idx_v(j, i - 1)])
                } else if noslip_wall_stress {
                    (nu / dx) * h_v_wet * (v_old[iv] - 0.0)
                } else {
                    0.0
                };
                (flux_e - flux_w) / dx
            } else {
                0.0
            };

            rhs_v[iv] += m * (diff_y + diff_x);
        }
    }
}

/// Conservative biharmonic hyperviscosity (`-nu4 * H_old_face * nabla^4 u_old`).
/// Scales `nu4 = 0.25 * nu * dx * dy` so grid-scale damping matches Laplacian `nu`
/// while preserving resolved eddies (`k^4` scale selectivity).
///
/// When `noslip_wall_stress == true`, wall-adjacent faces also experience physical
/// Dirichlet `u_wall = 0` tangential shear drag (`-nu * H_wet * u_old / dy^2`) so
/// solid islands generate crisp no-slip boundary-layer vorticity without damping interior eddies.
#[allow(clippy::too_many_arguments)]
pub(crate) fn add_viscosity_biharmonic(
    rhs_u: &mut [f64],
    rhs_v: &mut [f64],
    lap_u: &mut [f64],
    lap_v: &mut [f64],
    h_old: &[f64],
    u_old: &[f64],
    v_old: &[f64],
    mu: &[u8],
    mv: &[u8],
    nu: f64,
    noslip_wall_stress: bool,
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
            let mu_n = mu[grid.idx_u(j + 1, i)];
            let mu_s = mu[grid.idx_u(j - 1, i)];
            let gn = if mu_n != 0 {
                u_old[grid.idx_u(j + 1, i)] - uc
            } else if noslip_wall_stress {
                -uc
            } else {
                0.0
            };
            let gs = if mu_s != 0 {
                uc - u_old[grid.idx_u(j - 1, i)]
            } else if noslip_wall_stress {
                uc
            } else {
                0.0
            };
            let ly = (gn - gs) * inv_dy2;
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
            let l2x = (lap_u[grid.idx_u(j, i + 1)] - 2.0 * lc + lap_u[grid.idx_u(j, i - 1)]) * inv_dx2;
            let l2y = (lap_u[grid.idx_u(j + 1, i)] - 2.0 * lc + lap_u[grid.idx_u(j - 1, i)]) * inv_dy2;
            let h_u = (0.5 * (h_old[grid.idx_t(j, i)] + h_old[grid.idx_t(j, i - 1)])).max(0.0);
            let mut visc = -nu4 * h_u * (l2x + l2y);
            if noslip_wall_stress {
                let wall_sides = (if mu[grid.idx_u(j + 1, i)] == 0 { 1.0 } else { 0.0 })
                    + (if mu[grid.idx_u(j - 1, i)] == 0 { 1.0 } else { 0.0 });
                if wall_sides > 0.0 {
                    visc -= wall_sides * nu * h_u * u_old[iu] * inv_dy2;
                }
            }
            rhs_u[iu] += m * visc;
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
            let mv_e = mv[grid.idx_v(j, i + 1)];
            let mv_w = mv[grid.idx_v(j, i - 1)];
            let ge = if mv_e != 0 {
                v_old[grid.idx_v(j, i + 1)] - vc
            } else if noslip_wall_stress {
                -vc
            } else {
                0.0
            };
            let gw = if mv_w != 0 {
                vc - v_old[grid.idx_v(j, i - 1)]
            } else if noslip_wall_stress {
                vc
            } else {
                0.0
            };
            let lx = (ge - gw) * inv_dx2;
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
            let l2y = (lap_v[grid.idx_v(j + 1, i)] - 2.0 * lc + lap_v[grid.idx_v(j - 1, i)]) * inv_dy2;
            let l2x = (lap_v[grid.idx_v(j, i + 1)] - 2.0 * lc + lap_v[grid.idx_v(j, i - 1)]) * inv_dx2;
            let h_v = (0.5 * (h_old[grid.idx_t(j, i)] + h_old[grid.idx_t(j - 1, i)])).max(0.0);
            let mut visc = -nu4 * h_v * (l2x + l2y);
            if noslip_wall_stress {
                let wall_sides = (if mv[grid.idx_v(j, i + 1)] == 0 { 1.0 } else { 0.0 })
                    + (if mv[grid.idx_v(j, i - 1)] == 0 { 1.0 } else { 0.0 });
                if wall_sides > 0.0 {
                    visc -= wall_sides * nu * h_v * v_old[iv] * inv_dx2;
                }
            }
            rhs_v[iv] += m * visc;
        }
    }
}

#[inline]
pub fn bottomstress_loglaw_point(u: f64, v_perp: f64, h: f64, lb: f64, karman: f64) -> f64 {
    let depth = h.max(1.0e-12);
    let ratio = ((0.5 * depth + lb) / lb).max(1.0 + 1.0e-12);
    let cd_lin = karman / ratio.ln();
    let cd = (cd_lin * cd_lin).max(0.0025);
    cd * (u * u + v_perp * v_perp).sqrt() * u
}

#[inline]
pub fn apply_nonreversing_limiter(rhs: f64, stress: f64, mask: f64) -> f64 {
    if rhs.abs() > 0.0 {
        let corrected = rhs - mask * stress;
        if (corrected / rhs) > 0.0 {
            corrected
        } else {
            0.0
        }
    } else {
        rhs
    }
}

#[inline]
pub fn compute_wind_stress(
    u_wind: f64,
    v_wind: f64,
    rho0: f64,
    rho_air: f64,
    scheme: &str,
) -> (f64, f64) {
    let vmod = (u_wind * u_wind + v_wind * v_wind).sqrt();
    let cd = if scheme.eq_ignore_ascii_case("constant_cd") {
        1.3e-3
    } else {
        // Exact MATLAB windstress.m piecewise drag law
        let raw = if vmod < 6.0 {
            -0.26097 * vmod + 2.4316
        } else {
            0.064986 * vmod + 0.44053
        };
        1.0e-3 * raw
    };
    let factor = cd * (rho_air / rho0) * vmod;
    (factor * u_wind, factor * v_wind)
}

/// Conservative velocity update (`ComputeTimeU_FT` / `ministep.py:144-193`)
/// plus optional linear bottom drag damping.
#[allow(clippy::too_many_arguments)]
pub fn step_velocities_conservative(
    u_new: &mut [f64],
    v_new: &mut [f64],
    u_old: &[f64],
    v_old: &[f64],
    u_curr: &[f64],
    v_curr: &[f64],
    rhs_u: &[f64],
    rhs_v: &[f64],
    h_old: &[f64],
    h_new: &[f64],
    face_mask_u: &[u8],
    face_mask_v: &[u8],
    dt_step: f64,
    grid: &Grid,
    physics: &PhysicsConfig,
    wet_dry: bool,
    drag_ramp_depth: f64,
    h_min: f64,
) {
    let ny = grid.ny;
    let nx = grid.nx;

    // Copy boundary rings from current velocity (matches ComputeTimeU_FT)
    u_new.copy_from_slice(u_curr);
    v_new.copy_from_slice(v_curr);

    // Interior U-faces: j in 1..ny-1, i in 1..nx
    // (In wet-dry mode on a closed channel, also update j=0 and j=ny-1 if not masked)
    let j_u_start = if wet_dry { 0 } else { 1 };
    let j_u_end = if wet_dry { ny } else { ny.saturating_sub(1) };
    if j_u_end > j_u_start && nx > 1 {
        for j in j_u_start..j_u_end {
            for i in 1..nx {
                let iu = grid.idx_u(j, i);
                let m = face_mask_u[iu] as f64;
                if m == 0.0 {
                    u_new[iu] = 0.0;
                    continue;
                }
                let h_old_u = 0.5 * (h_old[grid.idx_t(j, i)] + h_old[grid.idx_t(j, i - 1)]);
                let h_new_u = 0.5 * (h_new[grid.idx_t(j, i)] + h_new[grid.idx_t(j, i - 1)]);
                let safe_h = if h_new_u.abs() < 1.0e-12 { 1.0e-12 } else { h_new_u };
                let mut val = m * (u_old[iu] * h_old_u + dt_step * rhs_u[iu]) / safe_h;
                if wet_dry && drag_ramp_depth > 0.0 && safe_h < drag_ramp_depth {
                    let frac = (drag_ramp_depth - safe_h) / drag_ramp_depth;
                    let r_thin = 0.05 * frac * frac / safe_h.max(h_min);
                    val /= 1.0 + dt_step * r_thin;
                }
                u_new[iu] = val;
            }
        }
    }

    // Interior V-faces: j in 1..ny, i in 1..nx-1
    let i_v_start = if wet_dry { 0 } else { 1 };
    let i_v_end = if wet_dry { nx } else { nx.saturating_sub(1) };
    if ny > 1 && i_v_end > i_v_start {
        for j in 1..ny {
            for i in i_v_start..i_v_end {
                let iv = grid.idx_v(j, i);
                let m = face_mask_v[iv] as f64;
                if m == 0.0 {
                    v_new[iv] = 0.0;
                    continue;
                }
                let h_old_v = 0.5 * (h_old[grid.idx_t(j, i)] + h_old[grid.idx_t(j - 1, i)]);
                let h_new_v = 0.5 * (h_new[grid.idx_t(j, i)] + h_new[grid.idx_t(j - 1, i)]);
                let safe_h = if h_new_v.abs() < 1.0e-12 { 1.0e-12 } else { h_new_v };
                let mut val = m * (v_old[iv] * h_old_v + dt_step * rhs_v[iv]) / safe_h;
                if wet_dry && drag_ramp_depth > 0.0 && safe_h < drag_ramp_depth {
                    let frac = (drag_ramp_depth - safe_h) / drag_ramp_depth;
                    let r_thin = 0.05 * frac * frac / safe_h.max(h_min);
                    val /= 1.0 + dt_step * r_thin;
                }
                v_new[iv] = val;
            }
        }
    }

    // Legacy linear bottom drag damping (exact match to ministep.py:402-408)
    let fric_scheme = physics.bottom_friction.scheme.to_ascii_lowercase();
    let r = physics.bottom_friction.linear_drag_r;
    if fric_scheme == "linear" && r != 0.0 {
        for j in 0..ny {
            for i in 0..=nx {
                let iu = grid.idx_u(j, i);
                if wet_dry && face_mask_u[iu] == 0 {
                    u_new[iu] = 0.0;
                    continue;
                }
                let h_new_u = if i == 0 {
                    h_new[grid.idx_t(j, 0)]
                } else if i == nx {
                    h_new[grid.idx_t(j, nx - 1)]
                } else {
                    0.5 * (h_new[grid.idx_t(j, i)] + h_new[grid.idx_t(j, i - 1)])
                };
                let safe_h = if h_new_u.abs() < 1.0e-12 { 1.0e-12 } else { h_new_u };
                u_new[iu] += dt_step * (-r * u_curr[iu]) / safe_h;
            }
        }
        for j in 0..=ny {
            for i in 0..nx {
                let iv = grid.idx_v(j, i);
                if wet_dry && face_mask_v[iv] == 0 {
                    v_new[iv] = 0.0;
                    continue;
                }
                let h_new_v = if j == 0 {
                    h_new[grid.idx_t(0, i)]
                } else if j == ny {
                    h_new[grid.idx_t(ny - 1, i)]
                } else {
                    0.5 * (h_new[grid.idx_t(j, i)] + h_new[grid.idx_t(j - 1, i)])
                };
                let safe_h = if h_new_v.abs() < 1.0e-12 { 1.0e-12 } else { h_new_v };
                v_new[iv] += dt_step * (-r * v_curr[iv]) / safe_h;
            }
        }
    }
}
