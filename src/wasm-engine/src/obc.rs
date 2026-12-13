//! Canonical SHEL Open & Closed Boundary Conditions (`ComputeOB_U.m` / `stepper.py`).
//!
//! **CRITICAL Execution Order** (must be enforced by caller):
//!   1. `apply_eta_bc_per_side` (order: south -> north -> west -> east; corners overwritten from `eta_old, H_old`)
//!   2. Refresh `H_np1 = eta_np1 + d` (unmasked!)
//!   3. `apply_momentum_bc_per_side` (order: south -> north -> west -> east; consumes fresh `eta_np1, H_np1`)
//!   4. `apply_sponge_layers` -> refresh `H_np1 = eta_np1 + d`

use std::f64::consts::PI;

use crate::config::{BoundaryConditionsConfig, ExternalEtaConfig, ScenarioConfig, SideBoundaryConfig};
use crate::grid::Grid;

#[inline]
fn eval_external_eta(ext: &ExternalEtaConfig, t_new: f64) -> f64 {
    if !ext.enabled || ext.period_sec <= 0.0 {
        return 0.0;
    }
    ext.amplitude * (2.0 * PI * t_new / ext.period_sec + ext.phase_rad).sin()
}

/// Step 1 of OBC pipeline (legacy v1/v2 wrapper): update boundary `eta_np1` per side.
#[allow(clippy::too_many_arguments)]
pub fn apply_eta_bc_per_side(
    eta_np1: &mut [f64],
    eta_old: &[f64],
    h_old: &[f64],
    grid: &Grid,
    bc: &BoundaryConditionsConfig,
    g: f64,
    dt_step: f64,
    t_new: f64,
) {
    apply_eta_bc_per_side_inner(eta_np1, eta_old, h_old, grid, bc, None, g, dt_step, t_new);
}

/// Step 1 of OBC pipeline with `CONTRACTS_V3` tidal harmonics/series & inverted barometer support.
#[allow(clippy::too_many_arguments)]
pub fn apply_eta_bc_per_side_for_cfg(
    eta_np1: &mut [f64],
    eta_old: &[f64],
    h_old: &[f64],
    grid: &Grid,
    cfg: &ScenarioConfig,
    g: f64,
    dt_step: f64,
    t_new: f64,
) {
    apply_eta_bc_per_side_inner(
        eta_np1,
        eta_old,
        h_old,
        grid,
        &cfg.boundary_conditions,
        Some(cfg),
        g,
        dt_step,
        t_new,
    );
}

#[allow(clippy::too_many_arguments)]
fn apply_eta_bc_per_side_inner(
    eta_np1: &mut [f64],
    eta_old: &[f64],
    h_old: &[f64],
    grid: &Grid,
    bc: &BoundaryConditionsConfig,
    cfg_opt: Option<&ScenarioConfig>,
    g: f64,
    dt_step: f64,
    t_new: f64,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    if ny < 2 || nx < 2 {
        return;
    }
    let matlab_mode = bc.is_matlab_mode();

    for side_name in ["south", "north", "west", "east"] {
        let scfg = bc.side(side_name);
        if !scfg.is_open() {
            continue;
        }

        // Active tidal/external elevation or inverted barometer forcing when enabled
        let (active_ext, eta_ext) = match cfg_opt {
            Some(cfg) => crate::tidal_forcing::resolve_side_external_eta(cfg, side_name, t_new),
            None => (
                scfg.external_eta.enabled,
                eval_external_eta(&scfg.external_eta, t_new),
            ),
        };
        if active_ext {
            match side_name {
                "west" => {
                    for j in 0..ny {
                        let m = grid.mask_u[grid.idx_u(j, 0)] as f64;
                        eta_np1[grid.idx_t(j, 0)] = m * eta_ext;
                    }
                }
                "east" => {
                    for j in 0..ny {
                        let m = grid.mask_u[grid.idx_u(j, nx)] as f64;
                        eta_np1[grid.idx_t(j, nx - 1)] = m * eta_ext;
                    }
                }
                "south" => {
                    for i in 0..nx {
                        let m = grid.mask_v[grid.idx_v(0, i)] as f64;
                        eta_np1[grid.idx_t(0, i)] = m * eta_ext;
                    }
                }
                "north" => {
                    for i in 0..nx {
                        let m = grid.mask_v[grid.idx_v(ny, i)] as f64;
                        eta_np1[grid.idx_t(ny - 1, i)] = m * eta_ext;
                    }
                }
                _ => {}
            }
            continue;
        }

        // Passive GWE / Sommerfeld water-level radiation (`radiatelevel`)
        if matlab_mode {
            match side_name {
                "west" => {
                    for j in 0..ny {
                        let it0 = grid.idx_t(j, 0);
                        let it1 = grid.idx_t(j, 1);
                        let c = (g * h_old[it0].max(0.0)).sqrt();
                        let r = c * dt_step / grid.dx;
                        let m = grid.mask_u[grid.idx_u(j, 0)] as f64;
                        eta_np1[it0] = m * (eta_old[it0] - r * (eta_old[it0] - eta_old[it1]));
                    }
                }
                "east" => {
                    for j in 0..ny {
                        let it_e = grid.idx_t(j, nx - 1);
                        let it_i = grid.idx_t(j, nx - 2);
                        let c = (g * h_old[it_e].max(0.0)).sqrt();
                        let r = c * dt_step / grid.dx;
                        let m = grid.mask_u[grid.idx_u(j, nx)] as f64;
                        eta_np1[it_e] = m * (eta_old[it_e] - r * (eta_old[it_e] - eta_old[it_i]));
                    }
                }
                "south" => {
                    for i in 0..nx {
                        let it0 = grid.idx_t(0, i);
                        let it1 = grid.idx_t(1, i);
                        let c = (g * h_old[it0].max(0.0)).sqrt();
                        let r = c * dt_step / grid.dy;
                        let m = grid.mask_v[grid.idx_v(0, i)] as f64;
                        eta_np1[it0] = m * (eta_old[it0] - r * (eta_old[it0] - eta_old[it1]));
                    }
                }
                "north" => {
                    for i in 0..nx {
                        let it_n = grid.idx_t(ny - 1, i);
                        let it_i = grid.idx_t(ny - 2, i);
                        let c = (g * h_old[it_n].max(0.0)).sqrt();
                        let r = c * dt_step / grid.dy;
                        let m = grid.mask_v[grid.idx_v(ny, i)] as f64;
                        eta_np1[it_n] = m * (eta_old[it_n] - r * (eta_old[it_n] - eta_old[it_i]));
                    }
                }
                _ => {}
            }
        } else {
            // Legacy mean-c Sommerfeld
            let c_mean = mean_c_along_side(h_old, grid, g, side_name);
            match side_name {
                "west" => {
                    let r = c_mean * dt_step / grid.dx;
                    for j in 0..ny {
                        let it0 = grid.idx_t(j, 0);
                        let it1 = grid.idx_t(j, 1);
                        eta_np1[it0] = eta_old[it0] - r * (eta_old[it0] - eta_old[it1]);
                    }
                }
                "east" => {
                    let r = c_mean * dt_step / grid.dx;
                    for j in 0..ny {
                        let it_e = grid.idx_t(j, nx - 1);
                        let it_i = grid.idx_t(j, nx - 2);
                        eta_np1[it_e] = eta_old[it_e] - r * (eta_old[it_e] - eta_old[it_i]);
                    }
                }
                "south" => {
                    let r = c_mean * dt_step / grid.dy;
                    for i in 0..nx {
                        let it0 = grid.idx_t(0, i);
                        let it1 = grid.idx_t(1, i);
                        eta_np1[it0] = eta_old[it0] - r * (eta_old[it0] - eta_old[it1]);
                    }
                }
                "north" => {
                    let r = c_mean * dt_step / grid.dy;
                    for i in 0..nx {
                        let it_n = grid.idx_t(ny - 1, i);
                        let it_i = grid.idx_t(ny - 2, i);
                        eta_np1[it_n] = eta_old[it_n] - r * (eta_old[it_n] - eta_old[it_i]);
                    }
                }
                _ => {}
            }
        }
    }
}

/// Step 3 of OBC pipeline (legacy v1/v2 wrapper): update boundary momentum (`u_np1`, `v_np1`) per side.
#[allow(clippy::too_many_arguments)]
pub fn apply_momentum_bc_per_side(
    u_np1: &mut [f64],
    v_np1: &mut [f64],
    u_old: &[f64],
    v_old: &[f64],
    eta_np1: &[f64],
    h_old: &[f64],
    h_np1: &[f64],
    grid: &Grid,
    bc: &BoundaryConditionsConfig,
    g: f64,
    dt_step: f64,
    t_new: f64,
) {
    apply_momentum_bc_per_side_inner(
        u_np1, v_np1, u_old, v_old, eta_np1, h_old, h_np1, grid, bc, None, g, dt_step, t_new,
    );
}

/// Step 3 of OBC pipeline with `CONTRACTS_V3` tidal harmonics/series & inverted barometer support.
#[allow(clippy::too_many_arguments)]
pub fn apply_momentum_bc_per_side_for_cfg(
    u_np1: &mut [f64],
    v_np1: &mut [f64],
    u_old: &[f64],
    v_old: &[f64],
    eta_np1: &[f64],
    h_old: &[f64],
    h_np1: &[f64],
    grid: &Grid,
    cfg: &ScenarioConfig,
    g: f64,
    dt_step: f64,
    t_new: f64,
) {
    apply_momentum_bc_per_side_inner(
        u_np1,
        v_np1,
        u_old,
        v_old,
        eta_np1,
        h_old,
        h_np1,
        grid,
        &cfg.boundary_conditions,
        Some(cfg),
        g,
        dt_step,
        t_new,
    );
}

#[allow(clippy::too_many_arguments)]
fn apply_momentum_bc_per_side_inner(
    u_np1: &mut [f64],
    v_np1: &mut [f64],
    u_old: &[f64],
    v_old: &[f64],
    eta_np1: &[f64],
    h_old: &[f64],
    h_np1: &[f64],
    grid: &Grid,
    bc: &BoundaryConditionsConfig,
    cfg_opt: Option<&ScenarioConfig>,
    g: f64,
    dt_step: f64,
    t_new: f64,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    if ny < 2 || nx < 2 {
        return;
    }
    let matlab_mode = bc.is_matlab_mode();

    for side_name in ["south", "north", "west", "east"] {
        let scfg = bc.side(side_name);
        let kind = scfg.kind.to_ascii_lowercase();
        match kind.as_str() {
            "closed_noslip" | "closed" => {
                apply_closed_normal(u_np1, v_np1, grid, side_name);
            }
            "closed_freeslip" | "freeslip" => {
                apply_closed_normal(u_np1, v_np1, grid, side_name);
                apply_freeslip_tangential(u_np1, v_np1, grid, side_name);
            }
            "radiative" | "radiation" => {
                if matlab_mode {
                    if scfg.tangential_radiation {
                        apply_tangential_radiation_matlab(
                            u_np1, v_np1, u_old, v_old, h_old, h_np1, grid, side_name, g, dt_step,
                        );
                    }
                } else {
                    apply_legacy_radiative_momentum(
                        u_np1, v_np1, u_old, v_old, h_old, grid, side_name, g, dt_step,
                    );
                }
            }
            "flather" | "gwe_flather" | "radiative_flather" => {
                apply_flather_matlab(
                    u_np1, v_np1, eta_np1, h_np1, grid, side_name, scfg, cfg_opt, g, t_new,
                );
                if scfg.tangential_radiation {
                    apply_tangential_radiation_matlab(
                        u_np1, v_np1, u_old, v_old, h_old, h_np1, grid, side_name, g, dt_step,
                    );
                }
            }
            "neumann" | "gwe_neumann" | "radiative_neumann" => {
                apply_neumann_normal(u_np1, v_np1, grid, side_name);
                if matlab_mode && scfg.tangential_radiation {
                    apply_tangential_radiation_matlab(
                        u_np1, v_np1, u_old, v_old, h_old, h_np1, grid, side_name, g, dt_step,
                    );
                }
            }
            "periodic" | "inflow_geostrophic" => {
                // Handled by `forcing_presets::apply_periodic_ew_*` and `apply_geostrophic_inflow_obc`.
            }
            _ => {
                apply_closed_normal(u_np1, v_np1, grid, side_name);
            }
        }
    }
}

/// Step 4 of OBC pipeline (legacy v1/v2 wrapper): optional per-side cosine-tapered sponge relaxation layers.
pub fn apply_sponge_layers(
    eta_np1: &mut [f64],
    u_np1: &mut [f64],
    v_np1: &mut [f64],
    grid: &Grid,
    bc: &BoundaryConditionsConfig,
    t_new: f64,
) {
    apply_sponge_layers_inner(eta_np1, u_np1, v_np1, grid, bc, None, t_new);
}

/// Step 4 of OBC pipeline with `CONTRACTS_V3` tidal harmonics/series & inverted barometer support.
pub fn apply_sponge_layers_for_cfg(
    eta_np1: &mut [f64],
    u_np1: &mut [f64],
    v_np1: &mut [f64],
    grid: &Grid,
    cfg: &ScenarioConfig,
    t_new: f64,
) {
    apply_sponge_layers_inner(
        eta_np1,
        u_np1,
        v_np1,
        grid,
        &cfg.boundary_conditions,
        Some(cfg),
        t_new,
    );
}

fn apply_sponge_layers_inner(
    eta_np1: &mut [f64],
    u_np1: &mut [f64],
    v_np1: &mut [f64],
    grid: &Grid,
    bc: &BoundaryConditionsConfig,
    cfg_opt: Option<&ScenarioConfig>,
    t_new: f64,
) {
    let ny = grid.ny;
    let nx = grid.nx;

    for side_name in ["south", "north", "west", "east"] {
        let scfg = bc.side(side_name);
        if scfg.kind.eq_ignore_ascii_case("periodic")
            || scfg.kind.eq_ignore_ascii_case("inflow_geostrophic")
        {
            continue;
        }
        if !scfg.sponge.enabled || scfg.sponge.width_cells == 0 || scfg.sponge.gamma <= 0.0 {
            continue;
        }
        let width = scfg.sponge.width_cells;
        let gamma = scfg.sponge.gamma.clamp(0.0, 1.0);
        let eta_target = match cfg_opt {
            Some(cfg) => {
                let (active, ext) =
                    crate::tidal_forcing::resolve_side_external_eta(cfg, side_name, t_new);
                if active { ext } else { 0.0 }
            }
            None => {
                if scfg.external_eta.enabled {
                    eval_external_eta(&scfg.external_eta, t_new)
                } else {
                    0.0
                }
            }
        };
        let is_open = scfg.is_open();

        match side_name {
            "west" => {
                let kw_t = width.min(nx);
                for k in 0..kw_t {
                    let s = (k as f64 / width as f64).clamp(0.0, 1.0);
                    let w = gamma * 0.5 * (1.0 + (PI * s).cos());
                    for j in 0..ny {
                        let it = grid.idx_t(j, k);
                        if grid.mask_t[it] != 0 {
                            eta_np1[it] = (1.0 - w) * eta_np1[it] + w * eta_target;
                        }
                    }
                }
                let kw_u = width.min(nx + 1);
                for k in 1..kw_u {
                    let s = (k as f64 / width as f64).clamp(0.0, 1.0);
                    let w = gamma * 0.5 * (1.0 + (PI * s).cos());
                    for j in 0..ny {
                        let iu = grid.idx_u(j, k);
                        let target_u = if is_open { u_np1[grid.idx_u(j, 0)] } else { 0.0 };
                        u_np1[iu] = (1.0 - w) * u_np1[iu] + w * target_u;
                    }
                }
            }
            "east" => {
                let kw_t = width.min(nx);
                for k in 0..kw_t {
                    let s = (k as f64 / width as f64).clamp(0.0, 1.0);
                    let w = gamma * 0.5 * (1.0 + (PI * s).cos());
                    let col = nx - 1 - k;
                    for j in 0..ny {
                        let it = grid.idx_t(j, col);
                        if grid.mask_t[it] != 0 {
                            eta_np1[it] = (1.0 - w) * eta_np1[it] + w * eta_target;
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
                        let target_u = if is_open { u_np1[grid.idx_u(j, nx)] } else { 0.0 };
                        u_np1[iu] = (1.0 - w) * u_np1[iu] + w * target_u;
                    }
                }
            }
            "south" => {
                let kw_t = width.min(ny);
                for k in 0..kw_t {
                    let s = (k as f64 / width as f64).clamp(0.0, 1.0);
                    let w = gamma * 0.5 * (1.0 + (PI * s).cos());
                    for i in 0..nx {
                        let it = grid.idx_t(k, i);
                        if grid.mask_t[it] != 0 {
                            eta_np1[it] = (1.0 - w) * eta_np1[it] + w * eta_target;
                        }
                    }
                }
                let kw_v = width.min(ny + 1);
                for k in 1..kw_v {
                    let s = (k as f64 / width as f64).clamp(0.0, 1.0);
                    let w = gamma * 0.5 * (1.0 + (PI * s).cos());
                    for i in 0..nx {
                        let iv = grid.idx_v(k, i);
                        let target_v = if is_open { v_np1[grid.idx_v(0, i)] } else { 0.0 };
                        v_np1[iv] = (1.0 - w) * v_np1[iv] + w * target_v;
                    }
                }
            }
            "north" => {
                let kw_t = width.min(ny);
                for k in 0..kw_t {
                    let s = (k as f64 / width as f64).clamp(0.0, 1.0);
                    let w = gamma * 0.5 * (1.0 + (PI * s).cos());
                    let row = ny - 1 - k;
                    for i in 0..nx {
                        let it = grid.idx_t(row, i);
                        if grid.mask_t[it] != 0 {
                            eta_np1[it] = (1.0 - w) * eta_np1[it] + w * eta_target;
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
                        let target_v = if is_open { v_np1[grid.idx_v(ny, i)] } else { 0.0 };
                        v_np1[iv] = (1.0 - w) * v_np1[iv] + w * target_v;
                    }
                }
            }
            _ => {}
        }
    }
}

fn apply_closed_normal(u: &mut [f64], v: &mut [f64], grid: &Grid, side: &str) {
    let ny = grid.ny;
    let nx = grid.nx;
    match side {
        "west" => {
            for j in 0..ny {
                u[grid.idx_u(j, 0)] = 0.0;
            }
        }
        "east" => {
            for j in 0..ny {
                u[grid.idx_u(j, nx)] = 0.0;
            }
        }
        "south" => {
            for i in 0..nx {
                v[grid.idx_v(0, i)] = 0.0;
            }
        }
        "north" => {
            for i in 0..nx {
                v[grid.idx_v(ny, i)] = 0.0;
            }
        }
        _ => {}
    }
}

fn apply_freeslip_tangential(u: &mut [f64], v: &mut [f64], grid: &Grid, side: &str) {
    let ny = grid.ny;
    let nx = grid.nx;
    match side {
        "west" if ny > 1 && nx > 1 => {
            for j in 1..ny {
                v[grid.idx_v(j, 0)] = v[grid.idx_v(j, 1)];
            }
        }
        "east" if ny > 1 && nx > 1 => {
            for j in 1..ny {
                v[grid.idx_v(j, nx - 1)] = v[grid.idx_v(j, nx - 2)];
            }
        }
        "south" if ny > 1 && nx > 1 => {
            for i in 1..nx {
                u[grid.idx_u(0, i)] = u[grid.idx_u(1, i)];
            }
        }
        "north" if ny > 1 && nx > 1 => {
            for i in 1..nx {
                u[grid.idx_u(ny - 1, i)] = u[grid.idx_u(ny - 2, i)];
            }
        }
        _ => {}
    }
}

fn apply_neumann_normal(u: &mut [f64], v: &mut [f64], grid: &Grid, side: &str) {
    let ny = grid.ny;
    let nx = grid.nx;
    match side {
        "west" if nx >= 1 => {
            for j in 0..ny {
                let m = grid.mask_u[grid.idx_u(j, 0)] as f64;
                u[grid.idx_u(j, 0)] = m * u[grid.idx_u(j, 1)];
            }
        }
        "east" if nx >= 1 => {
            for j in 0..ny {
                let m = grid.mask_u[grid.idx_u(j, nx)] as f64;
                u[grid.idx_u(j, nx)] = m * u[grid.idx_u(j, nx - 1)];
            }
        }
        "south" if ny >= 1 => {
            for i in 0..nx {
                let m = grid.mask_v[grid.idx_v(0, i)] as f64;
                v[grid.idx_v(0, i)] = m * v[grid.idx_v(1, i)];
            }
        }
        "north" if ny >= 1 => {
            for i in 0..nx {
                let m = grid.mask_v[grid.idx_v(ny, i)] as f64;
                v[grid.idx_v(ny, i)] = m * v[grid.idx_v(ny - 1, i)];
            }
        }
        _ => {}
    }
}

/// Exact MATLAB Flather normal velocity condition (`ComputeOB_U.m:36-39`):
/// - Outward normal sign: `-1` on West & South, `+1` on East & North (correcting 2010 thesis erratum).
/// - Passive when `external_eta.enabled == false`: `u_n = sign * mask * sqrt(g / H_np1) * eta_np1`.
/// - Active tidal Flather when `external_eta.enabled == true`: `u_n = sign * mask * sqrt(g / H_np1) * (eta_int - eta_ext)`.
#[allow(clippy::too_many_arguments)]
fn apply_flather_matlab(
    u: &mut [f64],
    v: &mut [f64],
    eta_np1: &[f64],
    h_np1: &[f64],
    grid: &Grid,
    side: &str,
    scfg: &SideBoundaryConfig,
    cfg_opt: Option<&ScenarioConfig>,
    g: f64,
    t_new: f64,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    let sign = if side == "west" || side == "south" {
        -1.0
    } else {
        1.0
    };
    let (active, eta_ext) = match cfg_opt {
        Some(cfg) => crate::tidal_forcing::resolve_side_external_eta(cfg, side, t_new),
        None => {
            let act = scfg.external_eta.enabled;
            let ext = if act {
                eval_external_eta(&scfg.external_eta, t_new)
            } else {
                0.0
            };
            (act, ext)
        }
    };

    match side {
        "west" => {
            for j in 0..ny {
                let it0 = grid.idx_t(j, 0);
                let h = h_np1[it0].max(1.0e-12);
                let m = grid.mask_u[grid.idx_u(j, 0)] as f64;
                let eta_diff = if active {
                    eta_np1[grid.idx_t(j, 1)] - eta_ext
                } else {
                    eta_np1[it0]
                };
                u[grid.idx_u(j, 0)] = sign * m * (g / h).sqrt() * eta_diff;
            }
        }
        "east" => {
            for j in 0..ny {
                let it_e = grid.idx_t(j, nx - 1);
                let h = h_np1[it_e].max(1.0e-12);
                let m = grid.mask_u[grid.idx_u(j, nx)] as f64;
                let eta_diff = if active {
                    eta_np1[grid.idx_t(j, nx - 2)] - eta_ext
                } else {
                    eta_np1[it_e]
                };
                u[grid.idx_u(j, nx)] = sign * m * (g / h).sqrt() * eta_diff;
            }
        }
        "south" => {
            for i in 0..nx {
                let it0 = grid.idx_t(0, i);
                let h = h_np1[it0].max(1.0e-12);
                let m = grid.mask_v[grid.idx_v(0, i)] as f64;
                let eta_diff = if active {
                    eta_np1[grid.idx_t(1, i)] - eta_ext
                } else {
                    eta_np1[it0]
                };
                v[grid.idx_v(0, i)] = sign * m * (g / h).sqrt() * eta_diff;
            }
        }
        "north" => {
            for i in 0..nx {
                let it_n = grid.idx_t(ny - 1, i);
                let h = h_np1[it_n].max(1.0e-12);
                let m = grid.mask_v[grid.idx_v(ny, i)] as f64;
                let eta_diff = if active {
                    eta_np1[grid.idx_t(ny - 2, i)] - eta_ext
                } else {
                    eta_np1[it_n]
                };
                v[grid.idx_v(ny, i)] = sign * m * (g / h).sqrt() * eta_diff;
            }
        }
        _ => {}
    }
}

/// Radiate tangential velocity, then convert the old face transport to the new depth.
#[allow(clippy::too_many_arguments)]
fn apply_tangential_radiation_matlab(
    u: &mut [f64],
    v: &mut [f64],
    u_old: &[f64],
    v_old: &[f64],
    h_old: &[f64],
    h_np1: &[f64],
    grid: &Grid,
    side: &str,
    g: f64,
    dt_step: f64,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    match side {
        "west" if nx >= 2 && ny >= 2 => {
            for j in 1..ny {
                let d_old = h_old[grid.idx_t(j, 0)] + h_old[grid.idx_t(j - 1, 0)];
                let d_new = h_np1[grid.idx_t(j, 0)] + h_np1[grid.idx_t(j - 1, 0)];
                let c = (g * 0.5 * d_old.max(0.0)).sqrt();
                let iv0 = grid.idx_v(j, 0);
                let iv1 = grid.idx_v(j, 1);
                let num = d_old * (v_old[iv0] - (dt_step / grid.dx) * c * (v_old[iv0] - v_old[iv1]));
                let den = if d_new.abs() < 1.0e-12 { 1.0e-12 } else { d_new };
                let m = grid.mask_v[iv0] as f64;
                v[iv0] = m * num / den;
            }
        }
        "east" if nx >= 2 && ny >= 2 => {
            for j in 1..ny {
                let d_old = h_old[grid.idx_t(j, nx - 1)] + h_old[grid.idx_t(j - 1, nx - 1)];
                let d_new = h_np1[grid.idx_t(j, nx - 1)] + h_np1[grid.idx_t(j - 1, nx - 1)];
                let c = (g * 0.5 * d_old.max(0.0)).sqrt();
                let iv_e = grid.idx_v(j, nx - 1);
                let iv_i = grid.idx_v(j, nx - 2);
                let num = d_old * (v_old[iv_e] - (dt_step / grid.dx) * c * (v_old[iv_e] - v_old[iv_i]));
                let den = if d_new.abs() < 1.0e-12 { 1.0e-12 } else { d_new };
                let m = grid.mask_v[iv_e] as f64;
                v[iv_e] = m * num / den;
            }
        }
        "south" if ny >= 2 && nx >= 2 => {
            for i in 1..nx {
                let d_old = h_old[grid.idx_t(0, i)] + h_old[grid.idx_t(0, i - 1)];
                let d_new = h_np1[grid.idx_t(0, i)] + h_np1[grid.idx_t(0, i - 1)];
                let c = (g * 0.5 * d_old.max(0.0)).sqrt();
                let iu0 = grid.idx_u(0, i);
                let iu1 = grid.idx_u(1, i);
                let num = d_old * (u_old[iu0] - (dt_step / grid.dy) * c * (u_old[iu0] - u_old[iu1]));
                let den = if d_new.abs() < 1.0e-12 { 1.0e-12 } else { d_new };
                let m = grid.mask_u[iu0] as f64;
                u[iu0] = m * num / den;
            }
        }
        "north" if ny >= 2 && nx >= 2 => {
            for i in 1..nx {
                let d_old = h_old[grid.idx_t(ny - 1, i)] + h_old[grid.idx_t(ny - 1, i - 1)];
                let d_new = h_np1[grid.idx_t(ny - 1, i)] + h_np1[grid.idx_t(ny - 1, i - 1)];
                let c = (g * 0.5 * d_old.max(0.0)).sqrt();
                let iu_n = grid.idx_u(ny - 1, i);
                let iu_i = grid.idx_u(ny - 2, i);
                let num =
                    d_old * (u_old[iu_n] - (dt_step / grid.dy) * c * (u_old[iu_n] - u_old[iu_i]));
                let den = if d_new.abs() < 1.0e-12 { 1.0e-12 } else { d_new };
                let m = grid.mask_u[iu_n] as f64;
                u[iu_n] = m * num / den;
            }
        }
        _ => {}
    }
}

#[allow(clippy::too_many_arguments)]
fn apply_legacy_radiative_momentum(
    u: &mut [f64],
    v: &mut [f64],
    u_old: &[f64],
    v_old: &[f64],
    h_old: &[f64],
    grid: &Grid,
    side: &str,
    g: f64,
    dt_step: f64,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    let c = mean_c_along_side(h_old, grid, g, side);
    match side {
        "west" => {
            let r = c * dt_step / grid.dx;
            for j in 0..ny {
                let i0 = grid.idx_u(j, 0);
                let i1 = grid.idx_u(j, 1);
                u[i0] = u_old[i0] - r * (u_old[i0] - u_old[i1]);
            }
        }
        "east" => {
            let r = c * dt_step / grid.dx;
            for j in 0..ny {
                let ie = grid.idx_u(j, nx);
                let ii = grid.idx_u(j, nx - 1);
                u[ie] = u_old[ie] - r * (u_old[ie] - u_old[ii]);
            }
        }
        "south" => {
            let r = c * dt_step / grid.dy;
            for i in 0..nx {
                let i0 = grid.idx_v(0, i);
                let i1 = grid.idx_v(1, i);
                v[i0] = v_old[i0] - r * (v_old[i0] - v_old[i1]);
            }
        }
        "north" => {
            let r = c * dt_step / grid.dy;
            for i in 0..nx {
                let in_ = grid.idx_v(ny, i);
                let ii = grid.idx_v(ny - 1, i);
                v[in_] = v_old[in_] - r * (v_old[in_] - v_old[ii]);
            }
        }
        _ => {}
    }
}

fn mean_c_along_side(h: &[f64], grid: &Grid, g: f64, side: &str) -> f64 {
    let ny = grid.ny;
    let nx = grid.nx;
    let (sum, count) = match side {
        "west" => ((0..ny).map(|j| h[grid.idx_t(j, 0)].max(0.0)).sum::<f64>(), ny),
        "east" => (
            (0..ny).map(|j| h[grid.idx_t(j, nx - 1)].max(0.0)).sum::<f64>(),
            ny,
        ),
        "south" => ((0..nx).map(|i| h[grid.idx_t(0, i)].max(0.0)).sum::<f64>(), nx),
        "north" => (
            (0..nx).map(|i| h[grid.idx_t(ny - 1, i)].max(0.0)).sum::<f64>(),
            nx,
        ),
        _ => (0.0, 1),
    };
    let h_mean = if count > 0 { sum / (count as f64) } else { 0.0 };
    (g * h_mean.max(0.0)).sqrt()
}
