//! Mass-conserving ROMS/Uchiyama thin-film face-gating wetting and drying.
//!
//! Active only when `cfg.wetting_drying.enabled == true`.
//! - Blocks outflow from dry cells (`H <= hDry`) while permitting flooding when
//!   a wet neighbor's free surface exceeds the dry bed elevation (`eta_wet > -d_dry + hDry`).
//! - Uses a donor-cell conservative drainage flux limiter so `H >= hMin` everywhere
//!   with zero post-step clamping and machine-precision global volume conservation.

use crate::config::{BoundaryConditionsConfig, WettingDryingConfig};
use crate::grid::Grid;

/// Compute dynamic wet cell mask (`wet_t`) and gated face masks (`wet_u`, `wet_v`).
#[allow(clippy::too_many_arguments)]
pub fn compute_wet_masks(
    wet_t: &mut [u8],
    wet_u: &mut [u8],
    wet_v: &mut [u8],
    eta: &[f64],
    h: &[f64],
    d: &[f64],
    grid: &Grid,
    wd: &WettingDryingConfig,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    let h_dry = wd.h_dry;

    for idx in 0..grid.nt() {
        wet_t[idx] = if grid.mask_t[idx] != 0 && h[idx] > h_dry {
            1
        } else {
            0
        };
    }

    // U-faces
    for j in 0..ny {
        // West boundary face
        wet_u[grid.idx_u(j, 0)] = grid.mask_u[grid.idx_u(j, 0)] & wet_t[grid.idx_t(j, 0)];
        // East boundary face
        wet_u[grid.idx_u(j, nx)] = grid.mask_u[grid.idx_u(j, nx)] & wet_t[grid.idx_t(j, nx - 1)];

        for i in 1..nx {
            let iu = grid.idx_u(j, i);
            if grid.mask_u[iu] == 0 {
                wet_u[iu] = 0;
                continue;
            }
            let il = grid.idx_t(j, i - 1);
            let ir = grid.idx_t(j, i);
            let hl = h[il];
            let hr = h[ir];
            wet_u[iu] = if hl > h_dry && hr > h_dry {
                1
            } else if hl <= h_dry && hr <= h_dry {
                0
            } else if hl <= h_dry {
                // Left dry, right wet: allow flooding if right water level exceeds left bed + h_dry
                if eta[ir] > -d[il] + h_dry { 1 } else { 0 }
            } else {
                // Left wet, right dry: allow flooding if left water level exceeds right bed + h_dry
                if eta[il] > -d[ir] + h_dry { 1 } else { 0 }
            };
        }
    }

    // V-faces
    for i in 0..nx {
        wet_v[grid.idx_v(0, i)] = grid.mask_v[grid.idx_v(0, i)] & wet_t[grid.idx_t(0, i)];
        wet_v[grid.idx_v(ny, i)] = grid.mask_v[grid.idx_v(ny, i)] & wet_t[grid.idx_t(ny - 1, i)];
    }
    for j in 1..ny {
        for i in 0..nx {
            let iv = grid.idx_v(j, i);
            if grid.mask_v[iv] == 0 {
                wet_v[iv] = 0;
                continue;
            }
            let is_ = grid.idx_t(j - 1, i);
            let in_ = grid.idx_t(j, i);
            let hs = h[is_];
            let hn = h[in_];
            wet_v[iv] = if hs > h_dry && hn > h_dry {
                1
            } else if hs <= h_dry && hn <= h_dry {
                0
            } else if hs <= h_dry {
                if eta[in_] > -d[is_] + h_dry { 1 } else { 0 }
            } else if eta[is_] > -d[in_] + h_dry {
                1
            } else {
                0
            };
        }
    }
}

/// Zero velocity on dry faces and block outflow from dry cells.
pub fn enforce_dry_face_velocities(
    u: &mut [f64],
    v: &mut [f64],
    h: &[f64],
    wet_u: &[u8],
    wet_v: &[u8],
    grid: &Grid,
    h_dry: f64,
) {
    let ny = grid.ny;
    let nx = grid.nx;

    for j in 0..ny {
        if wet_u[grid.idx_u(j, 0)] == 0 {
            u[grid.idx_u(j, 0)] = 0.0;
        }
        if wet_u[grid.idx_u(j, nx)] == 0 {
            u[grid.idx_u(j, nx)] = 0.0;
        }
        for i in 1..nx {
            let iu = grid.idx_u(j, i);
            if wet_u[iu] == 0 {
                u[iu] = 0.0;
                continue;
            }
            let hl = h[grid.idx_t(j, i - 1)];
            let hr = h[grid.idx_t(j, i)];
            if (hl <= h_dry && u[iu] > 0.0) || (hr <= h_dry && u[iu] < 0.0) {
                u[iu] = 0.0;
            }
        }
    }

    for i in 0..nx {
        if wet_v[grid.idx_v(0, i)] == 0 {
            v[grid.idx_v(0, i)] = 0.0;
        }
        if wet_v[grid.idx_v(ny, i)] == 0 {
            v[grid.idx_v(ny, i)] = 0.0;
        }
    }
    for j in 1..ny {
        for i in 0..nx {
            let iv = grid.idx_v(j, i);
            if wet_v[iv] == 0 {
                v[iv] = 0.0;
                continue;
            }
            let hs = h[grid.idx_t(j - 1, i)];
            let hn = h[grid.idx_t(j, i)];
            if (hs <= h_dry && v[iv] > 0.0) || (hn <= h_dry && v[iv] < 0.0) {
                v[iv] = 0.0;
            }
        }
    }
}

/// Compute strictly mass-conserving continuity RHS with donor-cell drainage flux limiting.
///
/// Guarantees `h_base[k] + dt_step * rhs_eta[k] >= wd.h_min` for every cell while
/// preserving exact telescoping flux divergence (`sum(rhs_eta) == 0` in closed basins).
#[allow(clippy::too_many_arguments)]
pub fn compute_continuity_rhs_wetdry(
    rhs_eta: &mut [f64],
    flux_u: &mut [f64],
    flux_v: &mut [f64],
    drain_scale: &mut [f64],
    h_base: &[f64],
    h_curr: &[f64],
    u: &[f64],
    v: &[f64],
    wet_u: &[u8],
    wet_v: &[u8],
    grid: &Grid,
    bc: &BoundaryConditionsConfig,
    wd: &WettingDryingConfig,
    dt_step: f64,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    let inv_dx = 1.0 / grid.dx;
    let inv_dy = 1.0 / grid.dy;
    let h_dry = wd.h_dry;
    let h_min = wd.h_min;

    let open_w = bc.sides.west.is_open();
    let open_e = bc.sides.east.is_open();
    let open_s = bc.sides.south.is_open();
    let open_n = bc.sides.north.is_open();

    // 1. Candidate face fluxes with dry-cell outflow blocking
    for j in 0..ny {
        let iu0 = grid.idx_u(j, 0);
        flux_u[iu0] = if open_w && wet_u[iu0] != 0 {
            h_curr[grid.idx_t(j, 0)].max(0.0) * u[iu0]
        } else {
            0.0
        };
        let iue = grid.idx_u(j, nx);
        flux_u[iue] = if open_e && wet_u[iue] != 0 {
            h_curr[grid.idx_t(j, nx - 1)].max(0.0) * u[iue]
        } else {
            0.0
        };

        for i in 1..nx {
            let iu = grid.idx_u(j, i);
            if wet_u[iu] == 0 {
                flux_u[iu] = 0.0;
                continue;
            }
            let hl = h_curr[grid.idx_t(j, i - 1)];
            let hr = h_curr[grid.idx_t(j, i)];
            let u_val = u[iu];
            if (hl <= h_dry && u_val > 0.0) || (hr <= h_dry && u_val < 0.0) {
                flux_u[iu] = 0.0;
                continue;
            }
            let h_face = if hl > h_dry && hr > h_dry {
                0.5 * (hl + hr)
            } else if u_val >= 0.0 {
                hl.max(0.0)
            } else {
                hr.max(0.0)
            };
            flux_u[iu] = h_face * u_val;
        }
    }

    for i in 0..nx {
        let iv0 = grid.idx_v(0, i);
        flux_v[iv0] = if open_s && wet_v[iv0] != 0 {
            h_curr[grid.idx_t(0, i)].max(0.0) * v[iv0]
        } else {
            0.0
        };
        let ivn = grid.idx_v(ny, i);
        flux_v[ivn] = if open_n && wet_v[ivn] != 0 {
            h_curr[grid.idx_t(ny - 1, i)].max(0.0) * v[ivn]
        } else {
            0.0
        };
    }
    for j in 1..ny {
        for i in 0..nx {
            let iv = grid.idx_v(j, i);
            if wet_v[iv] == 0 {
                flux_v[iv] = 0.0;
                continue;
            }
            let hs = h_curr[grid.idx_t(j - 1, i)];
            let hn = h_curr[grid.idx_t(j, i)];
            let v_val = v[iv];
            if (hs <= h_dry && v_val > 0.0) || (hn <= h_dry && v_val < 0.0) {
                flux_v[iv] = 0.0;
                continue;
            }
            let h_face = if hs > h_dry && hn > h_dry {
                0.5 * (hs + hn)
            } else if v_val >= 0.0 {
                hs.max(0.0)
            } else {
                hn.max(0.0)
            };
            flux_v[iv] = h_face * v_val;
        }
    }

    // 2. Donor-cell drainage limiter so no cell drains below h_min
    for j in 0..ny {
        for i in 0..nx {
            let idx = grid.idx_t(j, i);
            if grid.mask_t[idx] == 0 {
                drain_scale[idx] = 0.0;
                continue;
            }
            let out_rate = flux_u[grid.idx_u(j, i + 1)].max(0.0) * inv_dx
                + (-flux_u[grid.idx_u(j, i)]).max(0.0) * inv_dx
                + flux_v[grid.idx_v(j + 1, i)].max(0.0) * inv_dy
                + (-flux_v[grid.idx_v(j, i)]).max(0.0) * inv_dy;
            let out_vol = dt_step * out_rate;
            let avail = (h_base[idx] - h_min).max(0.0);
            drain_scale[idx] = if out_vol > avail && out_vol > 0.0 {
                (avail / out_vol).clamp(0.0, 1.0)
            } else {
                1.0
            };
        }
    }

    // Apply donor scaling to every face flux (preserving telescoping conservation!)
    for j in 0..ny {
        let iu0 = grid.idx_u(j, 0);
        if flux_u[iu0] < 0.0 {
            flux_u[iu0] *= drain_scale[grid.idx_t(j, 0)];
        }
        let iue = grid.idx_u(j, nx);
        if flux_u[iue] > 0.0 {
            flux_u[iue] *= drain_scale[grid.idx_t(j, nx - 1)];
        }
        for i in 1..nx {
            let iu = grid.idx_u(j, i);
            let f = flux_u[iu];
            if f > 0.0 {
                flux_u[iu] = f * drain_scale[grid.idx_t(j, i - 1)];
            } else if f < 0.0 {
                flux_u[iu] = f * drain_scale[grid.idx_t(j, i)];
            }
        }
    }
    for i in 0..nx {
        let iv0 = grid.idx_v(0, i);
        if flux_v[iv0] < 0.0 {
            flux_v[iv0] *= drain_scale[grid.idx_t(0, i)];
        }
        let ivn = grid.idx_v(ny, i);
        if flux_v[ivn] > 0.0 {
            flux_v[ivn] *= drain_scale[grid.idx_t(ny - 1, i)];
        }
    }
    for j in 1..ny {
        for i in 0..nx {
            let iv = grid.idx_v(j, i);
            let f = flux_v[iv];
            if f > 0.0 {
                flux_v[iv] = f * drain_scale[grid.idx_t(j - 1, i)];
            } else if f < 0.0 {
                flux_v[iv] = f * drain_scale[grid.idx_t(j, i)];
            }
        }
    }

    // 3. Conservative flux divergence
    for j in 0..ny {
        for i in 0..nx {
            let idx = grid.idx_t(j, i);
            let m = grid.mask_t[idx] as f64;
            if m == 0.0 {
                rhs_eta[idx] = 0.0;
                continue;
            }
            let div_x = (flux_u[grid.idx_u(j, i + 1)] - flux_u[grid.idx_u(j, i)]) * inv_dx;
            let div_y = (flux_v[grid.idx_v(j + 1, i)] - flux_v[grid.idx_v(j, i)]) * inv_dy;
            rhs_eta[idx] = -m * (div_x + div_y);
        }
    }

    if bc.is_matlab_mode() {
        if open_w && nx > 0 {
            for j in 0..ny {
                rhs_eta[grid.idx_t(j, 0)] = 0.0;
            }
        }
        if open_e && nx > 0 {
            for j in 0..ny {
                rhs_eta[grid.idx_t(j, nx - 1)] = 0.0;
            }
        }
        if open_s && ny > 0 {
            for i in 0..nx {
                rhs_eta[grid.idx_t(0, i)] = 0.0;
            }
        }
        if open_n && ny > 0 {
            for i in 0..nx {
                rhs_eta[grid.idx_t(ny - 1, i)] = 0.0;
            }
        }
    }
}
