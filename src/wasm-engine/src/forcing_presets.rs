//! Wave 4 Stream B1: Spatial wind-stress patterns, Coastal/Equatorial Kelvin wave
//! initializers, Periodic E-W channel wrapping, and Active Geostrophic Inflow OBCs.
//!
//! All formulas follow SHEL's Arakawa C-grid conventions (`grid.rs`, `momentum.rs`, `obc.rs`):
//! - T-cells `(ny, nx)`: `x_t = x_origin + (i + 0.5) * dx`, `y_t = y_origin + (j + 0.5) * dy`
//! - U-faces `(ny, nx + 1)`: `x_u = x_origin + i * dx`, `y_u = y_origin + (j + 0.5) * dy`
//! - V-faces `(ny + 1, nx)`: `x_v = x_origin + (i + 0.5) * dx`, `y_v = y_origin + j * dy`
//! - Kinematic wind stress returned in `m^2 / s^2` (`tau / rho0`), matching `momentum.rs`.

use std::collections::HashMap;
use std::f64::consts::PI;

use crate::config::ScenarioConfig;
use crate::continuity::compute_continuity_rhs;
use crate::grid::Grid;
use crate::momentum::{
    compute_momentum_rhs, compute_wind_stress, step_velocities_conservative,
};
use crate::obc::{apply_eta_bc_per_side, apply_momentum_bc_per_side, apply_sponge_layers};
use crate::stepper::SolverWorkspace;

fn param(map: &HashMap<String, f64>, keys: &[&str], default: f64) -> f64 {
    for &k in keys {
        if let Some(&v) = map.get(k) {
            if v.is_finite() {
                return v;
            }
        }
    }
    default
}

fn param_opt(map: &HashMap<String, f64>, keys: &[&str]) -> Option<f64> {
    for &k in keys {
        if let Some(&v) = map.get(k) {
            if v.is_finite() {
                return Some(v);
            }
        }
    }
    None
}

/// Mean positive rest depth `H` over active water cells (fallback to `depth0` or `100.0`).
fn mean_wet_depth(d: &[f64], grid: &Grid, cfg: &ScenarioConfig) -> f64 {
    let mut sum = 0.0;
    let mut count = 0usize;
    for (idx, &depth) in d.iter().enumerate() {
        if idx < grid.mask_t.len() && grid.mask_t[idx] != 0 && depth > 0.0 && depth.is_finite() {
            sum += depth;
            count += 1;
        }
    }
    if count > 0 {
        sum / (count as f64)
    } else {
        param(&cfg.bathymetry.params, &["depth0", "depth"], 100.0).max(1.0e-3)
    }
}

// ============================================================================
// 1. Spatial Wind-Stress Evaluator (Stommel / Munk / Channel Jet / Uniform v1)
// ============================================================================

/// Evaluate kinematic zonal surface wind stress `tau_x / rho0` (`m^2/s^2`) at U-face `(j, i)`.
///
/// Supported `cfg.wind_pattern.kind` values:
/// - `"uniform"` (or `None`): exact bit-for-bit parity with `momentum::compute_wind_stress`.
/// - `"single_gyre_cosine"`: `tau_x(y) = -tau0 * cos(pi * (y - y_origin) / Ly)` (Stommel subtropical gyre).
/// - `"double_gyre_sinusoidal"`: `tau_x(y) = -tau0 * cos(lobes * pi * (y - y_origin) / Ly)` (default `lobes = 2`, Munk double gyre).
/// - `"zonal_channel_jet"`: `tau_x(y) = tau0 * sin^2(pi * (y - y_origin) / Ly)` (smooth eastward channel jet vanishing at walls).
pub fn wind_stress_u_at(j: usize, i: usize, grid: &Grid, cfg: &ScenarioConfig) -> f64 {
    if !cfg.physics.wind.enabled || j >= grid.ny || i > grid.nx || grid.ny == 0 {
        return 0.0;
    }

    let rho0 = if cfg.physics.rho0 > 0.0 && cfg.physics.rho0.is_finite() {
        cfg.physics.rho0
    } else {
        1033.0
    };

    let Some(ref wp) = cfg.wind_pattern else {
        let (tau_u, _) = compute_wind_stress(
            cfg.physics.wind.u_wind,
            cfg.physics.wind.v_wind,
            rho0,
            cfg.physics.wind.rho_air,
            &cfg.physics.wind.scheme,
        );
        return tau_u;
    };

    let kind = wp.kind.to_ascii_lowercase();
    if kind.is_empty() || kind == "uniform" {
        if cfg.physics.wind.u_wind != 0.0 || cfg.physics.wind.v_wind != 0.0 || wp.tau0 == 0.0 {
            let (tau_u, _) = compute_wind_stress(
                cfg.physics.wind.u_wind,
                cfg.physics.wind.v_wind,
                rho0,
                cfg.physics.wind.rho_air,
                &cfg.physics.wind.scheme,
            );
            return tau_u;
        }
        return wp.tau0 / rho0;
    }

    let tau0_kin = if wp.tau0 != 0.0 {
        wp.tau0 / rho0
    } else {
        let (tu, tv) = compute_wind_stress(
            cfg.physics.wind.u_wind,
            cfg.physics.wind.v_wind,
            rho0,
            cfg.physics.wind.rho_air,
            &cfg.physics.wind.scheme,
        );
        tu.hypot(tv)
    };

    let ly = ((grid.ny as f64) * grid.dy).max(1.0e-12);
    let y_rel = (((j as f64) + 0.5) * grid.dy / ly).clamp(0.0, 1.0);

    match kind.as_str() {
        "single_gyre_cosine" => -tau0_kin * (PI * y_rel).cos(),
        "double_gyre_sinusoidal" => {
            let lobes = wp.gyre_lobes.unwrap_or(2).max(1) as f64;
            -tau0_kin * (lobes * PI * y_rel).cos()
        }
        "zonal_channel_jet" => {
            let s = (PI * y_rel).sin();
            tau0_kin * s * s
        }
        _ => {
            let (tau_u, _) = compute_wind_stress(
                cfg.physics.wind.u_wind,
                cfg.physics.wind.v_wind,
                rho0,
                cfg.physics.wind.rho_air,
                &cfg.physics.wind.scheme,
            );
            tau_u
        }
    }
}

/// Evaluate kinematic meridional surface wind stress `tau_y / rho0` (`m^2/s^2`) at V-face `(j, i)`.
///
/// Returns exact `momentum::compute_wind_stress` `tau_v` for `"uniform"` (or `None`),
/// and `0.0` for purely zonal analytical gyre/jet wind patterns.
pub fn wind_stress_v_at(j: usize, i: usize, grid: &Grid, cfg: &ScenarioConfig) -> f64 {
    if !cfg.physics.wind.enabled || j > grid.ny || i >= grid.nx || grid.ny == 0 {
        return 0.0;
    }

    let rho0 = if cfg.physics.rho0 > 0.0 && cfg.physics.rho0.is_finite() {
        cfg.physics.rho0
    } else {
        1033.0
    };

    let is_uniform = match cfg.wind_pattern.as_ref() {
        None => true,
        Some(wp) => {
            let k = wp.kind.to_ascii_lowercase();
            k.is_empty()
                || k == "uniform"
                || !matches!(
                    k.as_str(),
                    "single_gyre_cosine" | "double_gyre_sinusoidal" | "zonal_channel_jet"
                )
        }
    };

    if is_uniform {
        let (_, tau_v) = compute_wind_stress(
            cfg.physics.wind.u_wind,
            cfg.physics.wind.v_wind,
            rho0,
            cfg.physics.wind.rho_air,
            &cfg.physics.wind.scheme,
        );
        tau_v
    } else {
        0.0
    }
}

// ============================================================================
// 2. Coastal & Equatorial Kelvin Wave Initializers
// ============================================================================

/// Build a coast-trapped Kelvin wave along the Southern wall (`j = 0`):
///
/// - `eta(x, y) = A * exp(-(x - x0)^2 / (2 * sigma_x^2)) * exp(-(y - y_origin) / Rd)`
/// - `u(x, y)   = sign(f) * sqrt(g / H) * eta(x, y)` (evaluated at staggered U-faces)
/// - `v(x, y)   = 0`
///
/// Propagates Eastward in the Northern Hemisphere (`f > 0`, coast on right) and
/// Westward in the Southern Hemisphere (`f < 0`, coast on left) at exact speed `c = sqrt(g * H)`.
pub fn build_coastal_kelvin_ic(
    grid: &Grid,
    cfg: &ScenarioConfig,
    d: &[f64],
) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let ny = grid.ny;
    let nx = grid.nx;
    let mut eta = vec![0.0; grid.nt()];
    let mut u = vec![0.0; grid.nu()];
    let v = vec![0.0; grid.nv()];
    if ny == 0 || nx == 0 {
        return (eta, u, v);
    }

    let p = &cfg.initial_elevation.params;
    let lx = (nx as f64) * grid.dx;
    let g = if cfg.physics.gravity > 0.0 {
        cfg.physics.gravity
    } else {
        9.81
    };
    let h_mean = mean_wet_depth(d, grid, cfg);
    let c = (g * h_mean).sqrt();

    // Determine effective Coriolis parameter near the Southern wall
    let f_south = if cfg.physics.coriolis.enabled {
        let f_wall = grid.f_t[grid.idx_t(0, nx / 2)];
        if f_wall.abs() > 1.0e-12 {
            f_wall
        } else if cfg.physics.coriolis.f0.abs() > 1.0e-12 {
            cfg.physics.coriolis.f0
        } else {
            1.0e-4
        }
    } else if cfg.physics.coriolis.f0.abs() > 1.0e-12 {
        cfg.physics.coriolis.f0
    } else {
        1.0e-4
    };

    let sign_f = if f_south >= 0.0 { 1.0 } else { -1.0 };
    let rd = param_opt(p, &["rd", "rossby_radius", "rossbyRadius"])
        .unwrap_or_else(|| c / f_south.abs())
        .max(grid.dy);

    let amp = param(p, &["amp", "amplitude"], 0.25);
    let default_x0 = if sign_f >= 0.0 {
        grid.x_origin + 0.25 * lx
    } else {
        grid.x_origin + 0.75 * lx
    };
    let x0 = param(p, &["x0", "x_center", "xCenter"], default_x0);
    let sigma_x = param(p, &["sigma_x", "sigmaX", "sigma"], 0.10 * lx).max(grid.dx);
    let inv_2s2 = 1.0 / (2.0 * sigma_x * sigma_x);

    // T-cells: eta
    for j in 0..ny {
        for i in 0..nx {
            let idx = grid.idx_t(j, i);
            if grid.mask_t[idx] == 0 {
                continue;
            }
            let dx_c = grid.x_t[idx] - x0;
            let y_off = (grid.y_t[idx] - grid.y_origin).max(0.0);
            eta[idx] = amp * (-(dx_c * dx_c) * inv_2s2).exp() * (-y_off / rd).exp();
        }
    }

    // Staggered U-faces: u = sign(f) * sqrt(g / H_u) * eta(x_u, y_u)
    for j in 0..ny {
        let y_u = grid.y_origin + ((j as f64) + 0.5) * grid.dy;
        let y_off = (y_u - grid.y_origin).max(0.0);
        let decay_y = (-y_off / rd).exp();
        for i in 0..=nx {
            let iu = grid.idx_u(j, i);
            if grid.mask_u[iu] == 0 {
                continue;
            }
            let x_u = grid.x_origin + (i as f64) * grid.dx;
            let dx_c = x_u - x0;
            let eta_u = amp * (-(dx_c * dx_c) * inv_2s2).exp() * decay_y;
            let h_u = if i == 0 {
                d[grid.idx_t(j, 0)]
            } else if i == nx {
                d[grid.idx_t(j, nx - 1)]
            } else {
                0.5 * (d[grid.idx_t(j, i - 1)] + d[grid.idx_t(j, i)])
            };
            let safe_h = if h_u > 1.0e-6 { h_u } else { h_mean };
            u[iu] = sign_f * (g / safe_h).sqrt() * eta_u;
        }
    }

    (eta, u, v)
}

/// Build an Equatorial Kelvin wave trapped symmetrically around the equator (`y_c = y_origin + 0.5 * Ly`):
///
/// - `eta(x, y) = A * exp(-(x - x0)^2 / (2 * sigma_x^2)) * exp(-beta * (y - y_c)^2 / (2 * c))`
/// - `u(x, y)   = +sqrt(g / H) * eta(x, y)` (strictly Eastward!)
/// - `v(x, y)   = 0`
pub fn build_equatorial_kelvin_ic(
    grid: &Grid,
    cfg: &ScenarioConfig,
    d: &[f64],
) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let ny = grid.ny;
    let nx = grid.nx;
    let mut eta = vec![0.0; grid.nt()];
    let mut u = vec![0.0; grid.nu()];
    let v = vec![0.0; grid.nv()];
    if ny == 0 || nx == 0 {
        return (eta, u, v);
    }

    let p = &cfg.initial_elevation.params;
    let lx = (nx as f64) * grid.dx;
    let ly = (ny as f64) * grid.dy;
    let y_c = param(p, &["y0", "y_center", "yCenter"], grid.y_origin + 0.5 * ly);
    let g = if cfg.physics.gravity > 0.0 {
        cfg.physics.gravity
    } else {
        9.81
    };
    let h_mean = mean_wet_depth(d, grid, cfg);
    let c = (g * h_mean).sqrt().max(1.0e-6);

    let beta = if cfg.physics.coriolis.beta.abs() > 1.0e-18 {
        cfg.physics.coriolis.beta.abs()
    } else {
        2.28e-11
    };

    let amp = param(p, &["amp", "amplitude"], 0.25);
    let x0 = param(p, &["x0", "x_center", "xCenter"], grid.x_origin + 0.25 * lx);
    let sigma_x = param(p, &["sigma_x", "sigmaX", "sigma"], 0.10 * lx).max(grid.dx);
    let inv_2sx2 = 1.0 / (2.0 * sigma_x * sigma_x);
    let beta_over_2c = beta / (2.0 * c);

    // T-cells: eta
    for j in 0..ny {
        for i in 0..nx {
            let idx = grid.idx_t(j, i);
            if grid.mask_t[idx] == 0 {
                continue;
            }
            let dx_c = grid.x_t[idx] - x0;
            let dy_c = grid.y_t[idx] - y_c;
            eta[idx] =
                amp * (-(dx_c * dx_c) * inv_2sx2).exp() * (-beta_over_2c * dy_c * dy_c).exp();
        }
    }

    // Staggered U-faces: u = +sqrt(g / H_u) * eta(x_u, y_u)
    for j in 0..ny {
        let y_u = grid.y_origin + ((j as f64) + 0.5) * grid.dy;
        let dy_c = y_u - y_c;
        let decay_y = (-beta_over_2c * dy_c * dy_c).exp();
        for i in 0..=nx {
            let iu = grid.idx_u(j, i);
            if grid.mask_u[iu] == 0 {
                continue;
            }
            let x_u = grid.x_origin + (i as f64) * grid.dx;
            let dx_c = x_u - x0;
            let eta_u = amp * (-(dx_c * dx_c) * inv_2sx2).exp() * decay_y;
            let h_u = if i == 0 {
                d[grid.idx_t(j, 0)]
            } else if i == nx {
                d[grid.idx_t(j, nx - 1)]
            } else {
                0.5 * (d[grid.idx_t(j, i - 1)] + d[grid.idx_t(j, i)])
            };
            let safe_h = if h_u > 1.0e-6 { h_u } else { h_mean };
            u[iu] = (g / safe_h).sqrt() * eta_u;
        }
    }

    (eta, u, v)
}

// ============================================================================
// 3. Periodic East-West Channel Wrapping & Active Geostrophic Inflow OBC
// ============================================================================

/// Returns `true` when both East and West boundaries are configured as `"periodic"`.
pub fn is_periodic_ew(cfg: &ScenarioConfig) -> bool {
    cfg.boundary_conditions
        .sides
        .west
        .kind
        .eq_ignore_ascii_case("periodic")
        && cfg
            .boundary_conditions
            .sides
            .east
            .kind
            .eq_ignore_ascii_case("periodic")
}

/// Returns `true` when both North and South boundaries are configured as `"periodic"`.
pub fn is_periodic_ns(cfg: &ScenarioConfig) -> bool {
    cfg.boundary_conditions
        .sides
        .south
        .kind
        .eq_ignore_ascii_case("periodic")
        && cfg
            .boundary_conditions
            .sides
            .north
            .kind
            .eq_ignore_ascii_case("periodic")
}

/// Returns `true` when at least one side uses `"inflow_geostrophic"`.
pub fn has_inflow_geostrophic(cfg: &ScenarioConfig) -> bool {
    ["north", "south", "east", "west"].iter().any(|&side| {
        cfg.boundary_conditions
            .side(side)
            .kind
            .eq_ignore_ascii_case("inflow_geostrophic")
    })
}

/// Wrap T-grid elevation `eta` periodically across East and West boundaries using 1-cell
/// halo overlap (`col 0 <- col nx-2`, `col nx-1 <- col 1`), matching SHEL's interior
/// momentum update range (`u[:, 1..nx]`, `v[:, 1..nx-1]`) for exact flux conservation.
pub fn apply_periodic_ew_eta(eta: &mut [f64], grid: &Grid) {
    let ny = grid.ny;
    let nx = grid.nx;
    if ny == 0 || nx < 3 {
        return;
    }
    for j in 0..ny {
        let it_w_halo = grid.idx_t(j, 0);
        let it_w_int = grid.idx_t(j, 1);
        let it_e_int = grid.idx_t(j, nx - 2);
        let it_e_halo = grid.idx_t(j, nx - 1);
        let e_from_east = eta[it_e_int];
        let e_from_west = eta[it_w_int];
        eta[it_w_halo] = e_from_east * (grid.mask_t[it_w_halo] as f64);
        eta[it_e_halo] = e_from_west * (grid.mask_t[it_e_halo] as f64);
    }
}

/// Wrap staggered velocities `(u, v)` periodically across East and West boundaries using
/// 1-cell halo overlap:
/// - `u[:, 1]` and `u[:, nx - 1]` share the same periodic seam face (averaged to prevent drift).
/// - `u[:, 0] <- u[:, nx - 2]` and `u[:, nx] <- u[:, 2]`.
/// - `v[:, 0] <- v[:, nx - 2]` and `v[:, nx - 1] <- v[:, 1]`.
pub fn apply_periodic_ew_uv(u: &mut [f64], v: &mut [f64], grid: &Grid) {
    let ny = grid.ny;
    let nx = grid.nx;
    if ny == 0 || nx < 3 {
        return;
    }

    for j in 0..ny {
        let iu_1 = grid.idx_u(j, 1);
        let iu_nm1 = grid.idx_u(j, nx - 1);
        let u_seam = 0.5 * (u[iu_1] + u[iu_nm1]);
        u[iu_1] = u_seam * (grid.mask_u[iu_1] as f64);
        u[iu_nm1] = u_seam * (grid.mask_u[iu_nm1] as f64);

        let iu_0 = grid.idx_u(j, 0);
        let iu_n = grid.idx_u(j, nx);
        let u_from_east = u[grid.idx_u(j, nx - 2)];
        let u_from_west = if nx >= 4 {
            u[grid.idx_u(j, 2)]
        } else {
            u[iu_1]
        };
        u[iu_0] = u_from_east * (grid.mask_u[iu_0] as f64);
        u[iu_n] = u_from_west * (grid.mask_u[iu_n] as f64);
    }

    for j in 0..=ny {
        let iv_0 = grid.idx_v(j, 0);
        let iv_1 = grid.idx_v(j, 1);
        let iv_nm2 = grid.idx_v(j, nx - 2);
        let iv_nm1 = grid.idx_v(j, nx - 1);
        let v_from_east = v[iv_nm2];
        let v_from_west = v[iv_1];
        v[iv_0] = v_from_east * (grid.mask_v[iv_0] as f64);
        v[iv_nm1] = v_from_west * (grid.mask_v[iv_nm1] as f64);
    }
}

/// Wrap T-grid scalar `eta` (or passive tracer) periodically across North and South boundaries
/// using 1-cell halo overlap (`row 0 <- row ny-2`, `row ny-1 <- row 1`).
pub fn apply_periodic_ns_eta(eta: &mut [f64], grid: &Grid) {
    let ny = grid.ny;
    let nx = grid.nx;
    if nx == 0 || ny < 3 {
        return;
    }
    for i in 0..nx {
        let it_s_halo = grid.idx_t(0, i);
        let it_s_int = grid.idx_t(1, i);
        let it_n_int = grid.idx_t(ny - 2, i);
        let it_n_halo = grid.idx_t(ny - 1, i);
        let e_from_north = eta[it_n_int];
        let e_from_south = eta[it_s_int];
        eta[it_s_halo] = e_from_north * (grid.mask_t[it_s_halo] as f64);
        eta[it_n_halo] = e_from_south * (grid.mask_t[it_n_halo] as f64);
    }
}

/// Wrap staggered velocities `(u, v)` periodically across North and South boundaries using
/// 1-cell halo overlap (exact transpose mirror of `apply_periodic_ew_uv`).
pub fn apply_periodic_ns_uv(u: &mut [f64], v: &mut [f64], grid: &Grid) {
    let ny = grid.ny;
    let nx = grid.nx;
    if nx == 0 || ny < 3 {
        return;
    }

    for i in 0..nx {
        let iv_1 = grid.idx_v(1, i);
        let iv_nm1 = grid.idx_v(ny - 1, i);
        let v_seam = 0.5 * (v[iv_1] + v[iv_nm1]);
        v[iv_1] = v_seam * (grid.mask_v[iv_1] as f64);
        v[iv_nm1] = v_seam * (grid.mask_v[iv_nm1] as f64);

        let iv_0 = grid.idx_v(0, i);
        let iv_n = grid.idx_v(ny, i);
        let v_from_north = v[grid.idx_v(ny - 2, i)];
        let v_from_south = if ny >= 4 {
            v[grid.idx_v(2, i)]
        } else {
            v[iv_1]
        };
        v[iv_0] = v_from_north * (grid.mask_v[iv_0] as f64);
        v[iv_n] = v_from_south * (grid.mask_v[iv_n] as f64);
    }

    for i in 0..=nx {
        let iu_0 = grid.idx_u(0, i);
        let iu_1 = grid.idx_u(1, i);
        let iu_nm2 = grid.idx_u(ny - 2, i);
        let iu_nm1 = grid.idx_u(ny - 1, i);
        let u_from_north = u[iu_nm2];
        let u_from_south = u[iu_1];
        u[iu_0] = u_from_north * (grid.mask_u[iu_0] as f64);
        u[iu_nm1] = u_from_south * (grid.mask_u[iu_nm1] as f64);
    }
}

/// Compute cross-channel geostrophic free-surface elevation profile `eta_geo(y)` at T-row `j`:
///
/// - `f`-plane: `eta_geo(y) = -(f0 * U0 / g) * (y - y_c)`
/// - `beta`-plane: `eta_geo(y) = -(U0 / g) * (f0 * (y - y_c) + 0.5 * beta * (y - y_c)^2)`
///
/// Returns `0.0` when `background_inflow` is absent/disabled, `geostrophic_eta` is `false`,
/// or Coriolis is disabled.
pub fn compute_geostrophic_eta_profile(j: usize, grid: &Grid, cfg: &ScenarioConfig) -> f64 {
    if j >= grid.ny || !cfg.physics.coriolis.enabled {
        return 0.0;
    }
    let Some(ref bg) = cfg.background_inflow else {
        return 0.0;
    };
    if !bg.enabled || !bg.geostrophic_eta || bg.u0 == 0.0 {
        return 0.0;
    }

    let g = if cfg.physics.gravity.abs() > 1.0e-12 {
        cfg.physics.gravity
    } else {
        9.81
    };
    let ly = (grid.ny as f64) * grid.dy;
    let y_c = grid.y_origin + 0.5 * ly;
    let y = grid.y_origin + ((j as f64) + 0.5) * grid.dy;
    let dy_c = y - y_c;

    let is_beta = cfg
        .physics
        .coriolis
        .mode
        .eq_ignore_ascii_case("beta_plane")
        && cfg.physics.coriolis.beta != 0.0;
    let f0 = cfg.physics.coriolis.f0;
    if is_beta {
        let beta = cfg.physics.coriolis.beta;
        -(bg.u0 / g) * (f0 * dy_c + 0.5 * beta * dy_c * dy_c)
    } else {
        -(f0 * bg.u0 / g) * dy_c
    }
}

/// Apply active Flather radiation + optional cosine-tapered sponge relaxation toward the
/// steady background channel state `(U0, V0, eta_geo(y))` on every side whose
/// `kind == "inflow_geostrophic"`.
///
/// Unlike passive Flather (which relaxes toward `0`, collapsing sustained wakes), this
/// preserves `U0` and cross-channel geostrophic tilt `eta_geo(y)` indefinitely while
/// radiating outgoing gravity-wave perturbations cleanly.
pub fn apply_geostrophic_inflow_obc(
    eta: &mut [f64],
    u: &mut [f64],
    v: &mut [f64],
    d: &[f64],
    grid: &Grid,
    cfg: &ScenarioConfig,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    if ny < 2 || nx < 2 {
        return;
    }

    let g = if cfg.physics.gravity > 0.0 {
        cfg.physics.gravity
    } else {
        9.81
    };

    let (u_ext, v_ext) = match cfg.background_inflow.as_ref() {
        Some(bg) if bg.enabled => (bg.u0, bg.v0.unwrap_or(0.0)),
        _ => (0.0, 0.0),
    };

    for side_name in ["south", "north", "west", "east"] {
        let scfg = cfg.boundary_conditions.side(side_name);
        if !scfg.kind.eq_ignore_ascii_case("inflow_geostrophic") {
            continue;
        }

        match side_name {
            "west" => {
                for j in 0..ny {
                    let eta_geo = compute_geostrophic_eta_profile(j, grid, cfg);
                    let it0 = grid.idx_t(j, 0);
                    let it1 = grid.idx_t(j, 1);
                    let mt0 = grid.mask_t[it0] as f64;
                    let eta_int = eta[it1];
                    eta[it0] = mt0 * eta_geo;

                    let h_w = (eta[it0] + d[it0]).max(1.0e-6);
                    let iu0 = grid.idx_u(j, 0);
                    let mu0 = grid.mask_u[iu0] as f64;
                    // Outward normal is -x: u_west = u_ext - sqrt(g/H) * (eta_int - eta_ext)
                    u[iu0] = mu0 * (u_ext - (g / h_w).sqrt() * (eta_int - eta_geo));
                }
                for j in 1..ny {
                    let iv0 = grid.idx_v(j, 0);
                    let mv0 = grid.mask_v[iv0] as f64;
                    v[iv0] = mv0 * v_ext;
                }
                if scfg.sponge.enabled && scfg.sponge.width_cells > 0 && scfg.sponge.gamma > 0.0 {
                    let width = scfg.sponge.width_cells;
                    let gamma = scfg.sponge.gamma.clamp(0.0, 1.0);
                    let kw_t = width.min(nx);
                    for k in 0..kw_t {
                        let s = (k as f64 / width as f64).clamp(0.0, 1.0);
                        let w = gamma * 0.5 * (1.0 + (PI * s).cos());
                        for j in 0..ny {
                            let it = grid.idx_t(j, k);
                            if grid.mask_t[it] != 0 {
                                let eta_geo = compute_geostrophic_eta_profile(j, grid, cfg);
                                eta[it] = (1.0 - w) * eta[it] + w * eta_geo;
                            }
                        }
                    }
                    let kw_u = width.min(nx + 1);
                    for k in 1..kw_u {
                        let s = (k as f64 / width as f64).clamp(0.0, 1.0);
                        let w = gamma * 0.5 * (1.0 + (PI * s).cos());
                        for j in 0..ny {
                            let iu = grid.idx_u(j, k);
                            if grid.mask_u[iu] != 0 {
                                u[iu] = (1.0 - w) * u[iu] + w * u_ext;
                            }
                        }
                    }
                    let kw_v = width.min(nx);
                    for k in 1..kw_v {
                        let s = (k as f64 / width as f64).clamp(0.0, 1.0);
                        let w = gamma * 0.5 * (1.0 + (PI * s).cos());
                        for j in 1..ny {
                            let iv = grid.idx_v(j, k);
                            if grid.mask_v[iv] != 0 {
                                v[iv] = (1.0 - w) * v[iv] + w * v_ext;
                            }
                        }
                    }
                }
            }
            "east" => {
                for j in 0..ny {
                    let eta_geo = compute_geostrophic_eta_profile(j, grid, cfg);
                    let it_e = grid.idx_t(j, nx - 1);
                    let it_i = grid.idx_t(j, nx - 2);
                    let mt_e = grid.mask_t[it_e] as f64;
                    let eta_int = eta[it_i];
                    eta[it_e] = mt_e * eta_geo;

                    let h_e = (eta[it_e] + d[it_e]).max(1.0e-6);
                    let iu_e = grid.idx_u(j, nx);
                    let mu_e = grid.mask_u[iu_e] as f64;
                    // Outward normal is +x: u_east = u_ext + sqrt(g/H) * (eta_int - eta_ext)
                    u[iu_e] = mu_e * (u_ext + (g / h_e).sqrt() * (eta_int - eta_geo));
                }
                for j in 1..ny {
                    let iv_e = grid.idx_v(j, nx - 1);
                    let iv_i = grid.idx_v(j, nx - 2);
                    let mv_e = grid.mask_v[iv_e] as f64;
                    v[iv_e] = mv_e * v[iv_i];
                }
                if scfg.sponge.enabled && scfg.sponge.width_cells > 0 && scfg.sponge.gamma > 0.0 {
                    let width = scfg.sponge.width_cells;
                    let gamma = scfg.sponge.gamma.clamp(0.0, 1.0);
                    let kw_t = width.min(nx);
                    for k in 0..kw_t {
                        let s = (k as f64 / width as f64).clamp(0.0, 1.0);
                        let w = gamma * 0.5 * (1.0 + (PI * s).cos());
                        let col = nx - 1 - k;
                        for j in 0..ny {
                            let it = grid.idx_t(j, col);
                            if grid.mask_t[it] != 0 {
                                let eta_geo = compute_geostrophic_eta_profile(j, grid, cfg);
                                eta[it] = (1.0 - w) * eta[it] + w * eta_geo;
                            }
                        }
                    }
                    let kw_u = width.min(nx + 1);
                    for k in 1..kw_u {
                        let s = (k as f64 / width as f64).clamp(0.0, 1.0);
                        let w = gamma * 0.5 * (1.0 + (PI * s).cos());
                        let col = nx - k;
                        for j in 0..ny {
                            let iu = grid.idx_u(j, col);
                            if grid.mask_u[iu] != 0 {
                                u[iu] = (1.0 - w) * u[iu] + w * u_ext;
                            }
                        }
                    }
                    let kw_v = width.min(nx);
                    for k in 1..kw_v {
                        let s = (k as f64 / width as f64).clamp(0.0, 1.0);
                        let w = gamma * 0.5 * (1.0 + (PI * s).cos());
                        let col = nx - 1 - k;
                        for j in 1..ny {
                            let iv = grid.idx_v(j, col);
                            if grid.mask_v[iv] != 0 {
                                v[iv] = (1.0 - w) * v[iv] + w * v_ext;
                            }
                        }
                    }
                }
            }
            "south" => {
                let eta_geo = compute_geostrophic_eta_profile(0, grid, cfg);
                for i in 0..nx {
                    let it0 = grid.idx_t(0, i);
                    let it1 = grid.idx_t(1, i);
                    let mt0 = grid.mask_t[it0] as f64;
                    let eta_int = eta[it1];
                    eta[it0] = mt0 * eta_geo;

                    let h_s = (eta[it0] + d[it0]).max(1.0e-6);
                    let iv0 = grid.idx_v(0, i);
                    let mv0 = grid.mask_v[iv0] as f64;
                    v[iv0] = mv0 * (v_ext - (g / h_s).sqrt() * (eta_int - eta_geo));
                }
                for i in 1..nx {
                    let iu0 = grid.idx_u(0, i);
                    let mu0 = grid.mask_u[iu0] as f64;
                    u[iu0] = mu0 * u_ext;
                }
                if scfg.sponge.enabled && scfg.sponge.width_cells > 0 && scfg.sponge.gamma > 0.0 {
                    let width = scfg.sponge.width_cells;
                    let gamma = scfg.sponge.gamma.clamp(0.0, 1.0);
                    let kw_t = width.min(ny);
                    for k in 0..kw_t {
                        let s = (k as f64 / width as f64).clamp(0.0, 1.0);
                        let w = gamma * 0.5 * (1.0 + (PI * s).cos());
                        let target_eta = compute_geostrophic_eta_profile(k, grid, cfg);
                        for i in 0..nx {
                            let it = grid.idx_t(k, i);
                            if grid.mask_t[it] != 0 {
                                eta[it] = (1.0 - w) * eta[it] + w * target_eta;
                            }
                        }
                    }
                    let kw_v = width.min(ny + 1);
                    for k in 1..kw_v {
                        let s = (k as f64 / width as f64).clamp(0.0, 1.0);
                        let w = gamma * 0.5 * (1.0 + (PI * s).cos());
                        for i in 0..nx {
                            let iv = grid.idx_v(k, i);
                            if grid.mask_v[iv] != 0 {
                                v[iv] = (1.0 - w) * v[iv] + w * v_ext;
                            }
                        }
                    }
                }
            }
            "north" => {
                let eta_geo = compute_geostrophic_eta_profile(ny - 1, grid, cfg);
                for i in 0..nx {
                    let it_n = grid.idx_t(ny - 1, i);
                    let it_i = grid.idx_t(ny - 2, i);
                    let mt_n = grid.mask_t[it_n] as f64;
                    let eta_int = eta[it_i];
                    eta[it_n] = mt_n * eta_geo;

                    let h_n = (eta[it_n] + d[it_n]).max(1.0e-6);
                    let iv_n = grid.idx_v(ny, i);
                    let mv_n = grid.mask_v[iv_n] as f64;
                    v[iv_n] = mv_n * (v_ext + (g / h_n).sqrt() * (eta_int - eta_geo));
                }
                for i in 1..nx {
                    let iu_n = grid.idx_u(ny - 1, i);
                    let mu_n = grid.mask_u[iu_n] as f64;
                    u[iu_n] = mu_n * u_ext;
                }
                if scfg.sponge.enabled && scfg.sponge.width_cells > 0 && scfg.sponge.gamma > 0.0 {
                    let width = scfg.sponge.width_cells;
                    let gamma = scfg.sponge.gamma.clamp(0.0, 1.0);
                    let kw_t = width.min(ny);
                    for k in 0..kw_t {
                        let s = (k as f64 / width as f64).clamp(0.0, 1.0);
                        let w = gamma * 0.5 * (1.0 + (PI * s).cos());
                        let row = ny - 1 - k;
                        let target_eta = compute_geostrophic_eta_profile(row, grid, cfg);
                        for i in 0..nx {
                            let it = grid.idx_t(row, i);
                            if grid.mask_t[it] != 0 {
                                eta[it] = (1.0 - w) * eta[it] + w * target_eta;
                            }
                        }
                    }
                    let kw_v = width.min(ny + 1);
                    for k in 1..kw_v {
                        let s = (k as f64 / width as f64).clamp(0.0, 1.0);
                        let w = gamma * 0.5 * (1.0 + (PI * s).cos());
                        let row = ny - k;
                        for i in 0..nx {
                            let iv = grid.idx_v(row, i);
                            if grid.mask_v[iv] != 0 {
                                v[iv] = (1.0 - w) * v[iv] + w * v_ext;
                            }
                        }
                    }
                }
            }
            _ => {}
        }
    }
}

// ============================================================================
// 4. Standalone Leapfrog Stepper Helper with B1 Spatial Wind & OBC Hooks
// ============================================================================

/// Advance a single Leapfrog + Robert-Asselin step with B1 spatial wind stress,
/// periodic E-W channel wrapping, and active geostrophic inflow OBCs enabled.
///
/// Useful for standalone verification tests and as a reference template for Wave 4
/// integration wiring into `momentum.rs` and `obc.rs`.
#[allow(clippy::too_many_arguments)]
pub fn run_gfd_step_with_forcing(
    eta: &mut [f64],
    h: &mut [f64],
    u: &mut [f64],
    v: &mut [f64],
    d: &[f64],
    ws: &mut SolverWorkspace,
    grid: &Grid,
    cfg: &ScenarioConfig,
    t_next: f64,
) -> bool {
    let (step_span, alpha) = cfg.time.leapfrog_parameters(t_next == cfg.time.dt);
    let nt = grid.nt();
    let nu_len = grid.nu();
    let nv_len = grid.nv();

    // 1. Continuity RHS & free-surface Leapfrog update
    compute_continuity_rhs(&mut ws.rhs_eta, h, u, v, grid, &cfg.boundary_conditions);
    for k in 0..nt {
        let e_new = ws.eta_old[k] + step_span * ws.rhs_eta[k];
        ws.eta_new[k] = e_new;
        ws.h_new[k] = e_new + d[k];
    }

    // 2. Momentum RHS (disable legacy uniform wind inside momentum::compute_momentum_rhs
    //    and apply B1 spatial wind_stress_u_at / wind_stress_v_at instead)
    let mut phys_no_wind = cfg.physics.clone();
    phys_no_wind.wind.enabled = false;

    let (lap_u, lap_v): (&mut [f64], &mut [f64]) =
        if phys_no_wind.viscosity.enabled
            && phys_no_wind.viscosity.nu != 0.0
            && phys_no_wind.viscosity.scheme.eq_ignore_ascii_case("biharmonic")
        {
            let bw = ws
                .biharm_ws
                .get_or_insert_with(|| crate::stepper::BiharmonicWorkspace::new(grid));
            (&mut bw.lap_u, &mut bw.lap_v)
        } else {
            (&mut [], &mut [])
        };

    compute_momentum_rhs(
        &mut ws.rhs_u,
        &mut ws.rhs_v,
        lap_u,
        lap_v,
        eta,
        h,
        u,
        v,
        &ws.h_old,
        &ws.u_old,
        &ws.v_old,
        &grid.mask_u,
        &grid.mask_v,
        grid,
        &phys_no_wind,
    );

    if cfg.physics.wind.enabled {
        for j in 0..grid.ny {
            for i in 0..=grid.nx {
                let iu = grid.idx_u(j, i);
                let m = grid.mask_u[iu] as f64;
                if m != 0.0 {
                    ws.rhs_u[iu] += m * wind_stress_u_at(j, i, grid, cfg);
                }
            }
        }
        for j in 0..=grid.ny {
            for i in 0..grid.nx {
                let iv = grid.idx_v(j, i);
                let m = grid.mask_v[iv] as f64;
                if m != 0.0 {
                    ws.rhs_v[iv] += m * wind_stress_v_at(j, i, grid, cfg);
                }
            }
        }
    }

    step_velocities_conservative(
        &mut ws.u_new,
        &mut ws.v_new,
        &ws.u_old,
        &ws.v_old,
        u,
        v,
        &ws.rhs_u,
        &ws.rhs_v,
        &ws.h_old,
        &ws.h_new,
        &grid.mask_u,
        &grid.mask_v,
        step_span,
        grid,
        &cfg.physics,
        false,
        cfg.wetting_drying.drag_ramp_depth,
        cfg.wetting_drying.h_min,
    );

    // 3. Per-side BCs + B1 periodic E-W & active geostrophic inflow OBCs
    apply_eta_bc_per_side(
        &mut ws.eta_new,
        &ws.eta_old,
        &ws.h_old,
        grid,
        &cfg.boundary_conditions,
        cfg.physics.gravity,
        step_span,
        t_next,
    );
    for k in 0..nt {
        ws.h_new[k] = ws.eta_new[k] + d[k];
    }
    apply_momentum_bc_per_side(
        &mut ws.u_new,
        &mut ws.v_new,
        &ws.u_old,
        &ws.v_old,
        &ws.eta_new,
        &ws.h_old,
        &ws.h_new,
        grid,
        &cfg.boundary_conditions,
        cfg.physics.gravity,
        step_span,
        t_next,
    );

    // Suppress zero-target legacy sponge on `inflow_geostrophic` sides (handled by B1 sponge)
    let mut legacy_bc = cfg.boundary_conditions.clone();
    for side in [
        &mut legacy_bc.sides.north,
        &mut legacy_bc.sides.south,
        &mut legacy_bc.sides.east,
        &mut legacy_bc.sides.west,
    ] {
        if side.kind.eq_ignore_ascii_case("inflow_geostrophic") {
            side.sponge.enabled = false;
        }
    }
    apply_sponge_layers(
        &mut ws.eta_new,
        &mut ws.u_new,
        &mut ws.v_new,
        grid,
        &legacy_bc,
        t_next,
    );

    if is_periodic_ew(cfg) {
        apply_periodic_ew_eta(&mut ws.eta_new, grid);
        apply_periodic_ew_uv(&mut ws.u_new, &mut ws.v_new, grid);
    }
    if is_periodic_ns(cfg) {
        apply_periodic_ns_eta(&mut ws.eta_new, grid);
        apply_periodic_ns_uv(&mut ws.u_new, &mut ws.v_new, grid);
    }

    if has_inflow_geostrophic(cfg) {
        apply_geostrophic_inflow_obc(
            &mut ws.eta_new,
            &mut ws.u_new,
            &mut ws.v_new,
            d,
            grid,
            cfg,
        );
    }

    for k in 0..nt {
        ws.h_new[k] = ws.eta_new[k] + d[k];
    }

    // 4. Robert-Asselin filter on (eta, u, v)
    for k in 0..nt {
        ws.eta_old[k] = eta[k] + alpha * (ws.eta_old[k] - 2.0 * eta[k] + ws.eta_new[k]);
    }
    for k in 0..nu_len {
        ws.u_old[k] = u[k] + alpha * (ws.u_old[k] - 2.0 * u[k] + ws.u_new[k]);
    }
    for k in 0..nv_len {
        ws.v_old[k] = v[k] + alpha * (ws.v_old[k] - 2.0 * v[k] + ws.v_new[k]);
    }

    // 5. Cycle time levels
    ws.h_old.copy_from_slice(h);
    eta.copy_from_slice(&ws.eta_new);
    u.copy_from_slice(&ws.u_new);
    v.copy_from_slice(&ws.v_new);
    for k in 0..nt {
        h[k] = eta[k] + d[k];
    }

    eta.iter().all(|x| x.is_finite())
        && u.iter().all(|x| x.is_finite())
        && v.iter().all(|x| x.is_finite())
}
