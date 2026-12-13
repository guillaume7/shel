//! Wave 4 Stream B3: Lagrangian RK4 drifter ensemble and C-grid velocity interpolation.
//!
//! Advects up to `HARD_MAX_DRIFTERS` (500) massless surface drifters using 4th-order
//! Runge-Kutta (RK4) with exact staggered Arakawa C-grid bilinear interpolation,
//! land/dry-cell tangential sliding & guarding, and local Okubo-Weiss sampling.

use std::f64::consts::TAU;

use serde::Serialize;

use crate::config::DriftersConfig;
use crate::grid::Grid;

/// Hard upper bound on simultaneous drifters to guarantee interactive 60 FPS performance.
pub const HARD_MAX_DRIFTERS: usize = 500;

/// Single Lagrangian drifter state in SI meters.
#[derive(Debug, Clone, Serialize)]
pub struct DrifterPoint {
    pub id: u32,
    pub x: f64,
    pub y: f64,
    pub ow: f64,
    pub alive: bool,
}

/// Collection of Lagrangian virtual surface drifters with bounded capacity.
#[derive(Debug, Clone)]
pub struct DrifterEnsemble {
    pub drifters: Vec<DrifterPoint>,
    pub max_count: usize,
    next_id: u32,
}

impl Default for DrifterEnsemble {
    fn default() -> Self {
        Self::new(256)
    }
}

/// Map physical coordinates `(x_m, y_m)` to T-cell indices `(iy, ix)` if inside the domain.
#[inline]
fn cell_of_point(x_m: f64, y_m: f64, grid: &Grid) -> Option<(usize, usize)> {
    if grid.nx == 0 || grid.ny == 0 || !x_m.is_finite() || !y_m.is_finite() {
        return None;
    }
    let x_min = grid.x_origin;
    let x_max = grid.x_origin + (grid.nx as f64) * grid.dx;
    let y_min = grid.y_origin;
    let y_max = grid.y_origin + (grid.ny as f64) * grid.dy;
    if x_m < x_min || x_m > x_max || y_m < y_min || y_m > y_max {
        return None;
    }
    let gx = (x_m - x_min) / grid.dx;
    let gy = (y_m - y_min) / grid.dy;
    let ix = (gx.floor() as isize).clamp(0, (grid.nx as isize) - 1) as usize;
    let iy = (gy.floor() as isize).clamp(0, (grid.ny as isize) - 1) as usize;
    Some((iy, ix))
}

/// Returns `true` if `(x_m, y_m)` lies inside the domain on an active wet T-cell.
#[inline]
fn is_wet_point(x_m: f64, y_m: f64, grid: &Grid, wet_t: &[u8]) -> bool {
    let Some((iy, ix)) = cell_of_point(x_m, y_m, grid) else {
        return false;
    };
    let k = grid.idx_t(iy, ix);
    if grid.mask_t[k] == 0 {
        return false;
    }
    if wet_t.len() == grid.nt() && wet_t[k] == 0 {
        return false;
    }
    true
}

/// Exact staggered Arakawa C-grid bilinear velocity interpolation at continuous `(x_m, y_m)`.
///
/// Grid node locations:
/// - `u[j, i]` at `(x_origin + i * dx, y_origin + (j + 0.5) * dy)` for `0 <= j < ny`, `0 <= i <= nx`
/// - `v[j, i]` at `(x_origin + (i + 0.5) * dx, y_origin + j * dy)` for `0 <= j <= ny`, `0 <= i < nx`
///
/// Exact to machine precision for any affine velocity field (including solid-body rotation).
pub fn sample_uv_cgrid(x_m: f64, y_m: f64, u: &[f64], v: &[f64], grid: &Grid) -> (f64, f64) {
    if grid.nx == 0
        || grid.ny == 0
        || grid.dx <= 0.0
        || grid.dy <= 0.0
        || !x_m.is_finite()
        || !y_m.is_finite()
        || u.len() != grid.nu()
        || v.len() != grid.nv()
    {
        return (0.0, 0.0);
    }

    let gx = (x_m - grid.x_origin) / grid.dx;
    let gy = (y_m - grid.y_origin) / grid.dy;

    // Interpolate u at staggered U-faces: x_u = i*dx, y_u = (j + 0.5)*dy
    let ux = gx.clamp(0.0, grid.nx as f64);
    let uy = (gy - 0.5).clamp(0.0, (grid.ny.saturating_sub(1)) as f64);

    let ui0 = (ux.floor() as usize).min(grid.nx.saturating_sub(1));
    let ui1 = (ui0 + 1).min(grid.nx);
    let utx = (ux - ui0 as f64).clamp(0.0, 1.0);

    let uj0 = (uy.floor() as usize).min(grid.ny.saturating_sub(1));
    let uj1 = (uj0 + 1).min(grid.ny.saturating_sub(1));
    let uty = if uj1 > uj0 {
        (uy - uj0 as f64).clamp(0.0, 1.0)
    } else {
        0.0
    };

    let u00 = u[grid.idx_u(uj0, ui0)];
    let u10 = u[grid.idx_u(uj0, ui1)];
    let u01 = u[grid.idx_u(uj1, ui0)];
    let u11 = u[grid.idx_u(uj1, ui1)];
    let u_val =
        (1.0 - uty) * ((1.0 - utx) * u00 + utx * u10) + uty * ((1.0 - utx) * u01 + utx * u11);

    // Interpolate v at staggered V-faces: x_v = (i + 0.5)*dx, y_v = j*dy
    let vx = (gx - 0.5).clamp(0.0, (grid.nx.saturating_sub(1)) as f64);
    let vy = gy.clamp(0.0, grid.ny as f64);

    let vi0 = (vx.floor() as usize).min(grid.nx.saturating_sub(1));
    let vi1 = (vi0 + 1).min(grid.nx.saturating_sub(1));
    let vtx = if vi1 > vi0 {
        (vx - vi0 as f64).clamp(0.0, 1.0)
    } else {
        0.0
    };

    let vj0 = (vy.floor() as usize).min(grid.ny.saturating_sub(1));
    let vj1 = (vj0 + 1).min(grid.ny);
    let vty = (vy - vj0 as f64).clamp(0.0, 1.0);

    let v00 = v[grid.idx_v(vj0, vi0)];
    let v10 = v[grid.idx_v(vj0, vi1)];
    let v01 = v[grid.idx_v(vj1, vi0)];
    let v11 = v[grid.idx_v(vj1, vi1)];
    let v_val =
        (1.0 - vty) * ((1.0 - vtx) * v00 + vtx * v10) + vty * ((1.0 - vtx) * v01 + vtx * v11);

    (
        if u_val.is_finite() { u_val } else { 0.0 },
        if v_val.is_finite() { v_val } else { 0.0 },
    )
}

/// Bilinearly sample a T-cell scalar field (e.g. `okubo_weiss`) at `(x_m, y_m)`.
pub fn sample_t_field_bilinear(x_m: f64, y_m: f64, field: &[f64], grid: &Grid) -> f64 {
    if grid.nx == 0
        || grid.ny == 0
        || grid.dx <= 0.0
        || grid.dy <= 0.0
        || !x_m.is_finite()
        || !y_m.is_finite()
        || field.len() != grid.nt()
    {
        return 0.0;
    }

    let tx_coord = ((x_m - grid.x_origin) / grid.dx - 0.5)
        .clamp(0.0, (grid.nx.saturating_sub(1)) as f64);
    let ty_coord = ((y_m - grid.y_origin) / grid.dy - 0.5)
        .clamp(0.0, (grid.ny.saturating_sub(1)) as f64);

    let i0 = (tx_coord.floor() as usize).min(grid.nx.saturating_sub(1));
    let i1 = (i0 + 1).min(grid.nx.saturating_sub(1));
    let fx = if i1 > i0 {
        (tx_coord - i0 as f64).clamp(0.0, 1.0)
    } else {
        0.0
    };

    let j0 = (ty_coord.floor() as usize).min(grid.ny.saturating_sub(1));
    let j1 = (j0 + 1).min(grid.ny.saturating_sub(1));
    let fy = if j1 > j0 {
        (ty_coord - j0 as f64).clamp(0.0, 1.0)
    } else {
        0.0
    };

    let f00 = field[grid.idx_t(j0, i0)];
    let f10 = field[grid.idx_t(j0, i1)];
    let f01 = field[grid.idx_t(j1, i0)];
    let f11 = field[grid.idx_t(j1, i1)];
    let val = (1.0 - fy) * ((1.0 - fx) * f00 + fx * f10) + fy * ((1.0 - fx) * f01 + fx * f11);
    if val.is_finite() { val } else { 0.0 }
}

impl DrifterEnsemble {
    /// Create an empty drifter ensemble capped at `HARD_MAX_DRIFTERS` (500).
    pub fn new(max_count: usize) -> Self {
        let cap = max_count.min(HARD_MAX_DRIFTERS);
        Self {
            drifters: Vec::with_capacity(cap),
            max_count: cap,
            next_id: 0,
        }
    }

    /// Initialize an ensemble from a `DriftersConfig`, spawning any configured initial pattern.
    pub fn init_from_config(cfg: &DriftersConfig, grid: &Grid, wet_t: &[u8]) -> Self {
        let mut ensemble = Self::new(cfg.max_count);
        if cfg.enabled && !cfg.init_pattern.eq_ignore_ascii_case("none") {
            ensemble.spawn_pattern(&cfg.init_pattern, grid, wet_t);
        }
        ensemble
    }

    /// Spawn drifters at the specified `(x_m, y_m)` coordinates (skipping land/dry/out-of-domain
    /// points and respecting `self.max_count`). Returns the number of newly spawned drifters.
    pub fn spawn_points(&mut self, points: &[(f64, f64)], grid: &Grid, wet_t: &[u8]) -> usize {
        let mut spawned = 0usize;
        for &(x, y) in points {
            if self.drifters.len() >= self.max_count {
                break;
            }
            if !is_wet_point(x, y, grid, wet_t) {
                continue;
            }
            let id = self.next_id;
            self.next_id = self.next_id.wrapping_add(1);
            self.drifters.push(DrifterPoint {
                id,
                x,
                y,
                ow: 0.0,
                alive: true,
            });
            spawned += 1;
        }
        spawned
    }

    /// Spawn a named preset pattern (`"grid_5x5"`, `"cross_transect"`, `"eddy_ring"`).
    /// Returns the number of newly spawned drifters.
    pub fn spawn_pattern(&mut self, pattern: &str, grid: &Grid, wet_t: &[u8]) -> usize {
        if grid.nx == 0 || grid.ny == 0 {
            return 0;
        }
        let lx = (grid.nx as f64) * grid.dx;
        let ly = (grid.ny as f64) * grid.dy;
        let x0 = grid.x_origin;
        let y0 = grid.y_origin;
        let mut pts = Vec::new();

        match pattern.to_ascii_lowercase().as_str() {
            "grid_5x5" => {
                for iy in 0..5 {
                    let fy = 0.2 + 0.6 * (iy as f64) / 4.0;
                    for ix in 0..5 {
                        let fx = 0.2 + 0.6 * (ix as f64) / 4.0;
                        pts.push((x0 + fx * lx, y0 + fy * ly));
                    }
                }
            }
            "cross_transect" => {
                let n_arm = 13usize;
                let y_mid = y0 + 0.5 * ly;
                let x_mid = x0 + 0.5 * lx;
                for k in 0..n_arm {
                    let f = 0.15 + 0.70 * (k as f64) / ((n_arm - 1) as f64);
                    pts.push((x0 + f * lx, y_mid));
                }
                for k in 0..n_arm {
                    if k == n_arm / 2 {
                        continue; // avoid duplicate center point
                    }
                    let f = 0.15 + 0.70 * (k as f64) / ((n_arm - 1) as f64);
                    pts.push((x_mid, y0 + f * ly));
                }
            }
            "eddy_ring" => {
                let cx = x0 + 0.5 * lx;
                let cy = y0 + 0.5 * ly;
                let radius = 0.22 * lx.min(ly);
                let n_ring = 24usize;
                for k in 0..n_ring {
                    let theta = TAU * (k as f64) / (n_ring as f64);
                    pts.push((cx + radius * theta.cos(), cy + radius * theta.sin()));
                }
            }
            _ => return 0,
        }

        self.spawn_points(&pts, grid, wet_t)
    }

    /// Remove all drifters from the ensemble.
    pub fn clear(&mut self) {
        self.drifters.clear();
        self.next_id = 0;
    }

    /// Total number of tracked drifters (alive + exited).
    pub fn count(&self) -> usize {
        self.drifters.len()
    }

    /// Approximate heap bytes owned by the drifter ensemble.
    pub fn heap_bytes(&self) -> usize {
        self.drifters.capacity() * std::mem::size_of::<DrifterPoint>()
    }

    /// Number of currently active (alive) drifters inside wet cells.
    pub fn alive_count(&self) -> usize {
        self.drifters.iter().filter(|d| d.alive).count()
    }

    /// Read-only slice of all drifters.
    pub fn points(&self) -> &[DrifterPoint] {
        &self.drifters
    }

    /// Advance all alive drifters by `dt` seconds using 4th-order Runge-Kutta (RK4).
    ///
    /// - Uses exact staggered C-grid bilinear interpolation for `(u, v)`.
    /// - Marks drifters `alive = false` if they exit the outer domain boundary.
    /// - Prevents entering land or dry cells (`mask_t == 0 || wet_t == 0`) via tangential
    ///   wall sliding and fallback halting — never enters land and never produces `NaN`.
    /// - Samples local Okubo-Weiss `ow` at each drifter's updated position.
    pub fn advance_rk4(
        &mut self,
        dt: f64,
        u: &[f64],
        v: &[f64],
        ow: &[f64],
        wet_t: &[u8],
        grid: &Grid,
    ) {
        if grid.nx == 0 || grid.ny == 0 || !dt.is_finite() || dt == 0.0 {
            return;
        }
        let x_min = grid.x_origin;
        let x_max = grid.x_origin + (grid.nx as f64) * grid.dx;
        let y_min = grid.y_origin;
        let y_max = grid.y_origin + (grid.ny as f64) * grid.dy;

        for drifter in &mut self.drifters {
            if !drifter.alive {
                continue;
            }
            let x0 = drifter.x;
            let y0 = drifter.y;
            if !x0.is_finite() || !y0.is_finite() {
                drifter.x = x_min;
                drifter.y = y_min;
                drifter.ow = 0.0;
                drifter.alive = false;
                continue;
            }

            // Classic RK4 stages
            let (u1, v1) = sample_uv_cgrid(x0, y0, u, v, grid);
            let (u2, v2) = sample_uv_cgrid(x0 + 0.5 * dt * u1, y0 + 0.5 * dt * v1, u, v, grid);
            let (u3, v3) = sample_uv_cgrid(x0 + 0.5 * dt * u2, y0 + 0.5 * dt * v2, u, v, grid);
            let (u4, v4) = sample_uv_cgrid(x0 + dt * u3, y0 + dt * v3, u, v, grid);

            let x_new = x0 + (dt / 6.0) * (u1 + 2.0 * u2 + 2.0 * u3 + u4);
            let y_new = y0 + (dt / 6.0) * (v1 + 2.0 * v2 + 2.0 * v3 + v4);

            if !x_new.is_finite() || !y_new.is_finite() {
                drifter.ow = sample_t_field_bilinear(x0, y0, ow, grid);
                continue;
            }

            // Domain boundary exit check
            if x_new < x_min || x_new > x_max || y_new < y_min || y_new > y_max {
                drifter.x = x_new.clamp(x_min, x_max);
                drifter.y = y_new.clamp(y_min, y_max);
                drifter.ow = sample_t_field_bilinear(drifter.x, drifter.y, ow, grid);
                drifter.alive = false;
                continue;
            }

            // Land / dry cell collision guard (also checks midpoint against thin-wall tunneling)
            let x_mid = 0.5 * (x0 + x_new);
            let y_mid = 0.5 * (y0 + y_new);
            if is_wet_point(x_new, y_new, grid, wet_t) && is_wet_point(x_mid, y_mid, grid, wet_t) {
                drifter.x = x_new;
                drifter.y = y_new;
            } else if is_wet_point(x_new, y0, grid, wet_t)
                && is_wet_point(0.5 * (x0 + x_new), y0, grid, wet_t)
            {
                // Slide tangentially along x
                drifter.x = x_new;
                drifter.y = y0;
            } else if is_wet_point(x0, y_new, grid, wet_t)
                && is_wet_point(x0, 0.5 * (y0 + y_new), grid, wet_t)
            {
                // Slide tangentially along y
                drifter.x = x0;
                drifter.y = y_new;
            } else {
                // Halt cleanly at previous wet position
                drifter.x = x0;
                drifter.y = y0;
            }

            drifter.ow = sample_t_field_bilinear(drifter.x, drifter.y, ow, grid);
        }
    }

    /// Pack separate `(x_meters, y_meters, okubo_weiss, alive)` snapshot buffers.
    pub fn snapshot_buffers(&self) -> (Vec<f32>, Vec<f32>, Vec<f32>, Vec<u8>) {
        let n = self.drifters.len();
        let mut xs = Vec::with_capacity(n);
        let mut ys = Vec::with_capacity(n);
        let mut ows = Vec::with_capacity(n);
        let mut alive = Vec::with_capacity(n);
        for d in &self.drifters {
            xs.push(d.x as f32);
            ys.push(d.y as f32);
            ows.push(d.ow as f32);
            alive.push(if d.alive { 1 } else { 0 });
        }
        (xs, ys, ows, alive)
    }

    /// Pack interleaved `positions = [x0, y0, x1, y1, ...]`, `okubo_weiss`, and `alive`
    /// matching `DrifterSnapshot` in `src/web-lab/src/contracts/worker.ts`.
    pub fn snapshot_interleaved(&self) -> (Vec<f32>, Vec<f32>, Vec<u8>) {
        let n = self.drifters.len();
        let mut positions = Vec::with_capacity(2 * n);
        let mut ows = Vec::with_capacity(n);
        let mut alive = Vec::with_capacity(n);
        for d in &self.drifters {
            positions.push(d.x as f32);
            positions.push(d.y as f32);
            ows.push(d.ow as f32);
            alive.push(if d.alive { 1 } else { 0 });
        }
        (positions, ows, alive)
    }

    /// Zero-allocation helper to pack interleaved `[x0, y0, ...]` into a reusable scratch buffer.
    pub fn pack_positions_f32(&self, out: &mut Vec<f32>) {
        out.clear();
        out.reserve(2 * self.drifters.len());
        for d in &self.drifters {
            out.push(d.x as f32);
            out.push(d.y as f32);
        }
    }

    /// Zero-allocation helper to pack Okubo-Weiss values into a reusable scratch buffer.
    pub fn pack_ow_f32(&self, out: &mut Vec<f32>) {
        out.clear();
        out.reserve(self.drifters.len());
        for d in &self.drifters {
            out.push(d.ow as f32);
        }
    }

    /// Zero-allocation helper to pack alive flags (`1` or `0`) into a reusable scratch buffer.
    pub fn pack_alive_u8(&self, out: &mut Vec<u8>) {
        out.clear();
        out.reserve(self.drifters.len());
        for d in &self.drifters {
            out.push(if d.alive { 1 } else { 0 });
        }
    }
}
