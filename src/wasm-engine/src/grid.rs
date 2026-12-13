//! Arakawa C-grid geometry, indexing, Coriolis field, and static masks.
//!
//! Conventions (row-major, j = 0 South -> ny-1 North, i = 0 West -> nx-1 East):
//! - T-cells (eta, H, d, tracer): `(ny, nx)`
//! - U-faces (zonal velocity u):  `(ny, nx + 1)`
//! - V-faces (meridional v):      `(ny + 1, nx)`
//! - W-corners (vorticity/PV):    `(ny + 1, nx + 1)`

use crate::config::{CoriolisConfig, GridConfig};

#[derive(Debug, Clone)]
pub struct Grid {
    pub nx: usize,
    pub ny: usize,
    pub dx: f64,
    pub dy: f64,
    pub x_origin: f64,
    pub y_origin: f64,
    pub x_t: Vec<f64>,
    pub y_t: Vec<f64>,
    pub f_t: Vec<f64>,
    pub f_u: Vec<f64>,
    pub f_v: Vec<f64>,
    pub f_w: Vec<f64>,
    /// Static land/water mask on T cells (1 = water / active, 0 = static land).
    pub mask_t: Vec<u8>,
    /// Pure null-flux staggered U mask (without noslip corner zeroing), used by diagnostics.
    pub mask_u_flux: Vec<u8>,
    /// Pure null-flux staggered V mask (without noslip corner zeroing), used by diagnostics.
    pub mask_v_flux: Vec<u8>,
    /// Active momentum/OBC/tracer U mask (includes noslip when enabled).
    pub mask_u: Vec<u8>,
    /// Active momentum/OBC/tracer V mask (includes noslip when enabled).
    pub mask_v: Vec<u8>,
}

impl Grid {
    pub fn new(gcfg: &GridConfig, coriolis: &CoriolisConfig) -> Self {
        let nx = gcfg.nx;
        let ny = gcfg.ny;
        let dx = gcfg.dx;
        let dy = gcfg.dy;
        let x_origin = gcfg.x_origin;
        let y_origin = gcfg.y_origin;
        let nt = nx * ny;
        let nu = ny * (nx + 1);
        let nv = (ny + 1) * nx;

        let mut x_t = vec![0.0; nt];
        let mut y_t = vec![0.0; nt];
        for j in 0..ny {
            let y = y_origin + (j as f64) * dy + 0.5 * dy;
            for i in 0..nx {
                let x = x_origin + (i as f64) * dx + 0.5 * dx;
                let idx = j * nx + i;
                x_t[idx] = x;
                y_t[idx] = y;
            }
        }

        let mut f_t = vec![0.0; nt];
        if coriolis.enabled {
            let is_beta = coriolis.mode.eq_ignore_ascii_case("beta_plane") && coriolis.beta != 0.0;
            let y_ref = y_origin + 0.5 * (ny as f64) * dy;
            for j in 0..ny {
                let y = y_origin + (j as f64) * dy + 0.5 * dy;
                let f_val = if is_beta {
                    coriolis.f0 + coriolis.beta * (y - y_ref)
                } else {
                    coriolis.f0
                };
                for i in 0..nx {
                    f_t[j * nx + i] = f_val;
                }
            }
        }

        let f_u = avg_x_t_to_u_vec(&f_t, ny, nx);
        let f_v = avg_y_t_to_v_vec(&f_t, ny, nx);
        let f_w = interp_t_to_w_vec(&f_t, ny, nx);

        Self {
            nx,
            ny,
            dx,
            dy,
            x_origin,
            y_origin,
            x_t,
            y_t,
            f_t,
            f_u,
            f_v,
            f_w,
            mask_t: vec![1; nt],
            mask_u_flux: vec![1; nu],
            mask_v_flux: vec![1; nv],
            mask_u: vec![1; nu],
            mask_v: vec![1; nv],
        }
    }

    #[inline(always)]
    pub fn nt(&self) -> usize {
        self.ny * self.nx
    }

    #[inline(always)]
    pub fn nu(&self) -> usize {
        self.ny * (self.nx + 1)
    }

    #[inline(always)]
    pub fn nv(&self) -> usize {
        (self.ny + 1) * self.nx
    }

    #[inline(always)]
    pub fn nw(&self) -> usize {
        (self.ny + 1) * (self.nx + 1)
    }

    /// Approximate heap bytes owned by this `Grid` instance.
    pub fn heap_bytes(&self) -> usize {
        use std::mem::size_of;
        (self.x_t.capacity()
            + self.y_t.capacity()
            + self.f_t.capacity()
            + self.f_u.capacity()
            + self.f_v.capacity()
            + self.f_w.capacity())
            * size_of::<f64>()
            + (self.mask_t.capacity()
                + self.mask_u_flux.capacity()
                + self.mask_v_flux.capacity()
                + self.mask_u.capacity()
                + self.mask_v.capacity())
                * size_of::<u8>()
    }

    #[inline(always)]
    pub fn idx_t(&self, j: usize, i: usize) -> usize {
        j * self.nx + i
    }

    #[inline(always)]
    pub fn idx_u(&self, j: usize, i: usize) -> usize {
        j * (self.nx + 1) + i
    }

    #[inline(always)]
    pub fn idx_v(&self, j: usize, i: usize) -> usize {
        j * self.nx + i
    }

    #[inline(always)]
    pub fn idx_w(&self, j: usize, i: usize) -> usize {
        j * (self.nx + 1) + i
    }

    /// Build static T/U/V masks from bathymetry `d`.
    ///
    /// Matches `src/python/shel/model/grid/masks.py`:
    /// - When `wetting_drying` is false: `mask_t = (d > 0.0)`
    /// - When `wetting_drying` is true: `mask_t = (d > -90.0)` so realistic dry terrain
    ///   (`d <= 0`, e.g. sloping beach or emerged island) remains wettable while hard
    ///   `-99` sentinel walls stay statically masked.
    pub fn rebuild_masks_from_depth(
        &mut self,
        d: &[f64],
        noslip_walls: bool,
        wetting_drying: bool,
    ) {
        let nt = self.nt();
        debug_assert_eq!(d.len(), nt);
        for idx in 0..nt {
            self.mask_t[idx] = if wetting_drying {
                if d[idx] > -90.0 { 1 } else { 0 }
            } else if d[idx] > 0.0 {
                1
            } else {
                0
            };
        }
        self.rebuild_staggered_masks(noslip_walls && !wetting_drying);
    }

    /// Rebuild `mask_u_flux`, `mask_v_flux`, `mask_u`, and `mask_v` from current `mask_t`.
    pub fn rebuild_staggered_masks(&mut self, noslip: bool) {
        let ny = self.ny;
        let nx = self.nx;
        self.mask_u_flux.fill(1);
        self.mask_v_flux.fill(1);

        // Null-flux staggered masks (exact match to masks.py:build_staggered_masks)
        for j in 0..ny {
            for i in 0..nx {
                if self.mask_t[j * nx + i] == 0 {
                    self.mask_u_flux[j * (nx + 1) + i] = 0;
                    self.mask_u_flux[j * (nx + 1) + i + 1] = 0;
                    self.mask_v_flux[j * nx + i] = 0;
                    self.mask_v_flux[(j + 1) * nx + i] = 0;
                }
            }
        }

        self.mask_u.copy_from_slice(&self.mask_u_flux);
        self.mask_v.copy_from_slice(&self.mask_v_flux);

        // Face-symmetric noslip flux masks (exact match to masks.py:apply_noslip_flux_masks)
        if noslip {
            if ny > 2 && nx > 1 {
                for r in 1..(ny - 1) {
                    for c in 1..nx {
                        let prod = self.mask_t[(r + 1) * nx + c]
                            & self.mask_t[(r - 1) * nx + c]
                            & self.mask_t[(r + 1) * nx + (c - 1)]
                            & self.mask_t[(r - 1) * nx + (c - 1)];
                        self.mask_u[r * (nx + 1) + c] &= prod;
                    }
                }
            }
            if ny > 1 && nx > 2 {
                for r in 1..ny {
                    for c in 1..(nx - 1) {
                        let prod = self.mask_t[r * nx + (c + 1)]
                            & self.mask_t[(r - 1) * nx + (c + 1)]
                            & self.mask_t[r * nx + (c - 1)]
                            & self.mask_t[(r - 1) * nx + (c - 1)];
                        self.mask_v[r * nx + c] &= prod;
                    }
                }
            }
        }
    }
}

/// Average T-field `(ny, nx)` to U-faces `(ny, nx + 1)` with nearest-cell boundary copy.
pub fn avg_x_t_to_u_vec(t: &[f64], ny: usize, nx: usize) -> Vec<f64> {
    let mut out = vec![0.0; ny * (nx + 1)];
    if nx == 0 || ny == 0 {
        return out;
    }
    for j in 0..ny {
        let row_t = j * nx;
        let row_u = j * (nx + 1);
        out[row_u] = t[row_t];
        for i in 1..nx {
            out[row_u + i] = 0.5 * (t[row_t + i] + t[row_t + i - 1]);
        }
        out[row_u + nx] = t[row_t + nx - 1];
    }
    out
}

/// Average T-field `(ny, nx)` to V-faces `(ny + 1, nx)` with nearest-cell boundary copy.
pub fn avg_y_t_to_v_vec(t: &[f64], ny: usize, nx: usize) -> Vec<f64> {
    let mut out = vec![0.0; (ny + 1) * nx];
    if nx == 0 || ny == 0 {
        return out;
    }
    for i in 0..nx {
        out[i] = t[i];
    }
    for j in 1..ny {
        let row_v = j * nx;
        let row_tm = (j - 1) * nx;
        let row_tp = j * nx;
        for i in 0..nx {
            out[row_v + i] = 0.5 * (t[row_tp + i] + t[row_tm + i]);
        }
    }
    let last_v = ny * nx;
    let last_t = (ny - 1) * nx;
    for i in 0..nx {
        out[last_v + i] = t[last_t + i];
    }
    out
}

/// Map T-grid field `(ny, nx)` to W-corners `(ny + 1, nx + 1)` matching `pv.py:_coriolis_to_w_grid`.
pub fn interp_t_to_w_vec(t: &[f64], ny: usize, nx: usize) -> Vec<f64> {
    let mut out = vec![0.0; (ny + 1) * (nx + 1)];
    if nx == 0 || ny == 0 {
        return out;
    }
    let idx_t = |j: usize, i: usize| j * nx + i;
    let idx_w = |j: usize, i: usize| j * (nx + 1) + i;

    for j in 1..ny {
        for i in 1..nx {
            out[idx_w(j, i)] = 0.25
                * (t[idx_t(j - 1, i - 1)]
                    + t[idx_t(j, i - 1)]
                    + t[idx_t(j - 1, i)]
                    + t[idx_t(j, i)]);
        }
    }
    out[idx_w(0, 0)] = t[idx_t(0, 0)];
    out[idx_w(0, nx)] = t[idx_t(0, nx - 1)];
    out[idx_w(ny, 0)] = t[idx_t(ny - 1, 0)];
    out[idx_w(ny, nx)] = t[idx_t(ny - 1, nx - 1)];
    for j in 1..ny {
        out[idx_w(j, 0)] = 0.5 * (t[idx_t(j - 1, 0)] + t[idx_t(j, 0)]);
        out[idx_w(j, nx)] = 0.5 * (t[idx_t(j - 1, nx - 1)] + t[idx_t(j, nx - 1)]);
    }
    for i in 1..nx {
        out[idx_w(0, i)] = 0.5 * (t[idx_t(0, i - 1)] + t[idx_t(0, i)]);
        out[idx_w(ny, i)] = 0.5 * (t[idx_t(ny - 1, i - 1)] + t[idx_t(ny - 1, i)]);
    }
    out
}
