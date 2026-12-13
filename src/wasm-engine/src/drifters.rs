//! Wave 4 Stream B3: Lagrangian RK4 drifter ensemble and C-grid velocity interpolation.
//!
//! Advects up to `HARD_MAX_DRIFTERS` (500) massless surface drifters using 4th-order
//! Runge-Kutta (RK4) with exact staggered Arakawa C-grid bilinear interpolation,
//! land/dry-cell tangential sliding & guarding, and local Okubo-Weiss sampling.

use std::f64::consts::TAU;

use serde::{Deserialize, Serialize};

use crate::config::{DriftersConfig, LagrangianConfig};
use crate::grid::Grid;

/// Hard upper bound on simultaneous drifters to guarantee interactive 60 FPS performance.
pub const HARD_MAX_DRIFTERS: usize = 500;

/// Single Lagrangian drifter/particle state in SI meters (extended in Wave 7 for MOHID parity).
#[derive(Debug, Clone, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct DrifterPoint {
    pub id: u32,
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub ow: f64,
    pub alive: bool,
    pub beached: bool,
    pub mass: f64,
    pub evap_frac: f64,
    pub water_content: f64,
    pub age_sec: f64,
}

/// Wave 7 (`CONTRACTS_V3`): Aggregate Lagrangian particle & oil-weathering telemetry.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct LagrangianTelemetry {
    pub total_count: usize,
    pub alive_count: usize,
    pub beached_count: usize,
    pub exited_count: usize,
    pub total_mass_kg: f64,
    pub mean_evap_frac: f64,
    pub mean_water_content: f64,
    pub mean_x: f64,
    pub mean_y: f64,
    pub var_x: f64,
    pub var_y: f64,
    pub mean_z: f64,
}

/// Collection of Lagrangian virtual particles with bounded capacity and deterministic PRNG.
#[derive(Debug, Clone)]
pub struct DrifterEnsemble {
    pub drifters: Vec<DrifterPoint>,
    pub max_count: usize,
    next_id: u32,
    rng_state: u64,
    initial_mass_kg: f64,
    initial_z_m: f64,
}

impl Default for DrifterEnsemble {
    fn default() -> Self {
        Self::new(256)
    }
}

/// Deterministic SplitMix64 PRNG step (zero external crate dependencies, portable across native/WASM).
#[inline]
fn splitmix64_next(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Uniform open-interval float in `(0, 1)`.
#[inline]
fn rand_uniform01(state: &mut u64) -> f64 {
    // 53-bit precision uniform strictly > 0 and < 1 for safe Box-Muller log
    let bits = splitmix64_next(state) >> 11;
    ((bits as f64) + 0.5) * (1.0 / ((1u64 << 53) as f64))
}

/// Box–Muller pair of independent standard normal variates `N(0, 1)`.
#[inline]
fn rand_normal_pair(state: &mut u64) -> (f64, f64) {
    let u1 = rand_uniform01(state);
    let u2 = rand_uniform01(state);
    let r = (-2.0 * u1.ln()).sqrt();
    let theta = TAU * u2;
    (r * theta.cos(), r * theta.sin())
}

/// Reflect vertical coordinate `z` cleanly inside `[-depth_h, 0.0]` (surface = 0, seabed = -H).
#[inline]
fn reflect_vertical_z(mut z: f64, depth_h: f64) -> f64 {
    let h = depth_h.max(1.0e-6);
    if !z.is_finite() {
        return 0.0;
    }
    // Fold into [-h, 0] via at most a few reflections
    for _ in 0..8 {
        if z > 0.0 {
            z = -z;
        } else if z < -h {
            z = -2.0 * h - z;
        } else {
            break;
        }
    }
    z.clamp(-h, 0.0)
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
            rng_state: 0x5EED_CAFE_2026_0007,
            initial_mass_kg: 1.0,
            initial_z_m: 0.0,
        }
    }

    /// Create an ensemble with explicit custom cap (used by headless statistical convergence tests).
    pub fn new_with_cap(cap: usize, seed: u64, initial_mass_kg: f64, initial_z_m: f64) -> Self {
        Self {
            drifters: Vec::with_capacity(cap),
            max_count: cap,
            next_id: 0,
            rng_state: if seed == 0 { 0x5EED_CAFE_2026_0007 } else { seed },
            initial_mass_kg: initial_mass_kg.max(0.0),
            initial_z_m: initial_z_m.min(0.0),
        }
    }

    /// Configure deterministic RNG seed and initial particle mass/depth from `LagrangianConfig`.
    pub fn configure_lagrangian(&mut self, lag: &LagrangianConfig) {
        self.rng_state = if lag.random_seed == 0 {
            0x5EED_CAFE_2026_0007
        } else {
            lag.random_seed
        };
        self.initial_mass_kg = lag.initial_mass_kg.max(0.0);
        self.initial_z_m = lag.initial_z_m.min(0.0);
        for d in &mut self.drifters {
            d.mass = self.initial_mass_kg;
            d.z = self.initial_z_m;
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
                z: self.initial_z_m,
                ow: 0.0,
                alive: true,
                beached: false,
                mass: self.initial_mass_kg,
                evap_frac: 0.0,
                water_content: 0.0,
                age_sec: 0.0,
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
            drifter.age_sec += dt.abs();
        }
    }

    /// Wave 7 (`MOHID-Lagrangian` + `ModuleOil_0D` parity): Advance all alive particles with
    /// RK4 flow+windage advection, 3D Box–Muller turbulent random walk (`<dx^2> = 2 Kh t`,
    /// `<dz^2> = 2 Kv t`), buoyancy/settling, coastline beaching & resuspension, 1st-order mass
    /// decay, and Mackay/Fingas oil evaporation, emulsification & natural dispersion.
    #[allow(clippy::too_many_arguments)]
    pub fn advance_lagrangian(
        &mut self,
        dt: f64,
        u: &[f64],
        v: &[f64],
        h: &[f64],
        ow: &[f64],
        wet_t: &[u8],
        wind_uv: (f64, f64),
        water_temp_c: f64,
        lag: &LagrangianConfig,
        grid: &Grid,
    ) {
        if grid.nx == 0 || grid.ny == 0 || !dt.is_finite() || dt <= 0.0 {
            return;
        }
        let x_min = grid.x_origin;
        let x_max = grid.x_origin + (grid.nx as f64) * grid.dx;
        let y_min = grid.y_origin;
        let y_max = grid.y_origin + (grid.ny as f64) * grid.dy;

        let sigma_h = (2.0 * lag.kh_m2_s.max(0.0) * dt).sqrt();
        let sigma_v = (2.0 * lag.kv_m2_s.max(0.0) * dt).sqrt();
        let (wu, wv) = wind_uv;
        let wind_speed = wu.hypot(wv);
        let wind_dx = lag.windage * wu;
        let wind_dy = lag.windage * wv;
        let dt_day = dt / 86_400.0;
        let decay_factor = if lag.decay_rate_day > 0.0 {
            (-lag.decay_rate_day * dt_day).exp()
        } else {
            1.0
        };
        let beach_prob = lag.beaching_prob.clamp(0.0, 1.0);
        let resusp_prob = lag.resuspension_prob.clamp(0.0, 1.0);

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

            // 1. Check resuspension of already-beached particles
            if drifter.beached {
                if resusp_prob > 0.0
                    && is_wet_point(x0, y0, grid, wet_t)
                    && rand_uniform01(&mut self.rng_state) < resusp_prob
                {
                    drifter.beached = false;
                }
            }

            // 2. Advection + 3D Turbulent Random Walk (only when not stranded on shoreline)
            if !drifter.beached {
                let (u1, v1) = sample_uv_cgrid(x0, y0, u, v, grid);
                let (u1, v1) = (u1 + wind_dx, v1 + wind_dy);
                let (u2, v2) = sample_uv_cgrid(x0 + 0.5 * dt * u1, y0 + 0.5 * dt * v1, u, v, grid);
                let (u2, v2) = (u2 + wind_dx, v2 + wind_dy);
                let (u3, v3) = sample_uv_cgrid(x0 + 0.5 * dt * u2, y0 + 0.5 * dt * v2, u, v, grid);
                let (u3, v3) = (u3 + wind_dx, v3 + wind_dy);
                let (u4, v4) = sample_uv_cgrid(x0 + dt * u3, y0 + dt * v3, u, v, grid);
                let (u4, v4) = (u4 + wind_dx, v4 + wind_dy);

                let (gx, gy) = if sigma_h > 0.0 {
                    rand_normal_pair(&mut self.rng_state)
                } else {
                    (0.0, 0.0)
                };
                let x_new = x0 + (dt / 6.0) * (u1 + 2.0 * u2 + 2.0 * u3 + u4) + sigma_h * gx;
                let y_new = y0 + (dt / 6.0) * (v1 + 2.0 * v2 + 2.0 * v3 + v4) + sigma_h * gy;

                if x_new.is_finite() && y_new.is_finite() {
                    if x_new < x_min || x_new > x_max || y_new < y_min || y_new > y_max {
                        drifter.x = x_new.clamp(x_min, x_max);
                        drifter.y = y_new.clamp(y_min, y_max);
                        drifter.ow = sample_t_field_bilinear(drifter.x, drifter.y, ow, grid);
                        drifter.alive = false;
                        continue;
                    }

                    let x_mid = 0.5 * (x0 + x_new);
                    let y_mid = 0.5 * (y0 + y_new);
                    if is_wet_point(x_new, y_new, grid, wet_t)
                        && is_wet_point(x_mid, y_mid, grid, wet_t)
                    {
                        drifter.x = x_new;
                        drifter.y = y_new;
                    } else if lag.beaching_enabled
                        && rand_uniform01(&mut self.rng_state) <= beach_prob
                    {
                        drifter.x = x0;
                        drifter.y = y0;
                        drifter.beached = true;
                    } else if is_wet_point(x_new, y0, grid, wet_t)
                        && is_wet_point(0.5 * (x0 + x_new), y0, grid, wet_t)
                    {
                        drifter.x = x_new;
                        drifter.y = y0;
                    } else if is_wet_point(x0, y_new, grid, wet_t)
                        && is_wet_point(x0, 0.5 * (y0 + y_new), grid, wet_t)
                    {
                        drifter.x = x0;
                        drifter.y = y_new;
                    } else {
                        drifter.x = x0;
                        drifter.y = y0;
                    }
                }

                // 3. Vertical 3D column random walk + buoyancy/settling bounded in [-H, 0]
                if sigma_v > 0.0 || lag.buoyancy_ws_ms != 0.0 {
                    let h_local = cell_of_point(drifter.x, drifter.y, grid)
                        .map(|(iy, ix)| h[grid.idx_t(iy, ix)].max(1.0e-4))
                        .unwrap_or(1.0);
                    let gz = if sigma_v > 0.0 {
                        rand_normal_pair(&mut self.rng_state).0
                    } else {
                        0.0
                    };
                    let z_cand = drifter.z + lag.buoyancy_ws_ms * dt + sigma_v * gz;
                    drifter.z = reflect_vertical_z(z_cand, h_local);
                }
            }

            // 4. First-order tracer/bacterial mass decay (T90)
            if decay_factor < 1.0 {
                drifter.mass = (drifter.mass * decay_factor).max(0.0);
            }

            // 5. MOHID `ModuleOil_0D` weathering (evaporation, Mackay emulsification, dispersion)
            if let Some(ref oil) = lag.oil {
                if oil.enabled {
                    let temp = if water_temp_c.is_finite() {
                        water_temp_c
                    } else {
                        oil.temperature_c
                    };
                    let f_max = oil.evap_max_frac.clamp(0.0, 0.99);
                    let k_evap = oil.evap_rate_day.max(0.0)
                        * 1.05_f64.powf(temp - 20.0)
                        * ((wind_speed + 1.0) / 6.0).powf(0.78);
                    if k_evap > 0.0 && f_max > drifter.evap_frac {
                        let old_evap = drifter.evap_frac;
                        let new_evap = f_max - (f_max - old_evap) * (-k_evap * dt_day).exp();
                        let old_rem = (1.0 - old_evap).max(1.0e-12);
                        let new_rem = (1.0 - new_evap).max(0.0);
                        drifter.mass = (drifter.mass * (new_rem / old_rem)).max(0.0);
                        drifter.evap_frac = new_evap.clamp(0.0, f_max);
                    }

                    // Natural wind-wave dispersion (only on afloat oil)
                    if !drifter.beached && oil.dispersion_rate_day > 0.0 && wind_speed > 0.0 {
                        let k_disp = oil.dispersion_rate_day * (wind_speed / 10.0).powi(2);
                        drifter.mass = (drifter.mass * (-k_disp * dt_day).exp()).max(0.0);
                    }

                    // Mackay (1980) water-in-oil emulsification: dYw/dt = Kem*(W+1)^2*(1 - Yw/Ymax)
                    if !drifter.beached && oil.emulsification_enabled {
                        let y_max = oil.max_water_content.clamp(0.0, 0.9);
                        let k_em = oil.emulsification_k.max(0.0);
                        if y_max > 1.0e-9 && k_em > 0.0 {
                            let rate = k_em * (wind_speed + 1.0).powi(2) / y_max;
                            drifter.water_content = (y_max
                                - (y_max - drifter.water_content) * (-rate * dt).exp())
                            .clamp(0.0, y_max);
                        }
                    }
                }
            }

            drifter.ow = sample_t_field_bilinear(drifter.x, drifter.y, ow, grid);
            drifter.age_sec += dt;
        }
    }

    /// Compute aggregate Lagrangian ensemble & oil-weathering telemetry.
    pub fn compute_telemetry(&self) -> LagrangianTelemetry {
        let total_count = self.drifters.len();
        let mut alive_count = 0usize;
        let mut beached_count = 0usize;
        let mut exited_count = 0usize;
        let mut total_mass_kg = 0.0;
        let mut sum_evap = 0.0;
        let mut sum_yw = 0.0;
        let mut sum_x = 0.0;
        let mut sum_y = 0.0;
        let mut sum_z = 0.0;
        let mut active_n = 0usize;

        for d in &self.drifters {
            if !d.alive {
                exited_count += 1;
                continue;
            }
            alive_count += 1;
            if d.beached {
                beached_count += 1;
            }
            total_mass_kg += d.mass;
            sum_evap += d.evap_frac;
            sum_yw += d.water_content;
            sum_x += d.x;
            sum_y += d.y;
            sum_z += d.z;
            active_n += 1;
        }

        let inv_n = if active_n > 0 { 1.0 / (active_n as f64) } else { 0.0 };
        let mean_x = sum_x * inv_n;
        let mean_y = sum_y * inv_n;
        let mut var_x = 0.0;
        let mut var_y = 0.0;
        if active_n > 1 {
            for d in &self.drifters {
                if d.alive {
                    var_x += (d.x - mean_x).powi(2);
                    var_y += (d.y - mean_y).powi(2);
                }
            }
            var_x *= inv_n;
            var_y *= inv_n;
        }

        LagrangianTelemetry {
            total_count,
            alive_count,
            beached_count,
            exited_count,
            total_mass_kg,
            mean_evap_frac: sum_evap * inv_n,
            mean_water_content: sum_yw * inv_n,
            mean_x,
            mean_y,
            var_x,
            var_y,
            mean_z: sum_z * inv_n,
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
