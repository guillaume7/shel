//! High-order 2.5D advection & Coriolis operators: Beckers U5 momentum, MP5 thickness fluxes, 4th-order Coriolis.

use crate::config::BoundaryConditionsConfig;
use crate::grid::Grid;
use crate::hydro3d::{beckers_face_reconstruct, CORIOLIS_W4};

/// 4th-order skew-symmetric Kronecker C-grid Coriolis interpolation `I_x^(4) (x) I_y^(4)`
/// of `v` onto a U-face `(j, i)`, with graceful fallback to 2nd-order bilinear near walls/land.
#[inline]
pub(super) fn interp_v_to_u_cor4(v: &[f64], grid: &Grid, j: usize, i: usize, fallback_v_u: f64) -> f64 {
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
pub(super) fn interp_u_to_v_cor4(u: &[f64], grid: &Grid, j: usize, i: usize, fallback_u_v: f64) -> f64 {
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
pub(super) fn beckers_u5_advect_u(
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
pub(super) fn beckers_u5_advect_v(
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
pub(super) fn compute_layer_continuity_rhs(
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

