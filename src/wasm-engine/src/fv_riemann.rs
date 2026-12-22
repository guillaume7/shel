//! A3: Shock-Capturing Finite-Volume Godunov SWE Solver (HLL / Rusanov + Audusse Hydrostatic Reconstruction).
//!
//! Solves the conservative 2D Shallow-Water Equations on cell-centered T-cells:
//!   dU/dt + dF(U)/dx + dG(U)/dy = S_bed + S_cor + S_wind + S_bot + S_visc
//! where U = (H, q_x, q_y) = (H, H u_T, H v_T), bed elevation z_b = -d, and eta = H + z_b.
//!
//! Key numerical properties:
//! - Audusse et al. (2004) hydrostatic reconstruction (1st-order piecewise constant or
//!   2nd-order MUSCL with minmod slope limiting) for exact machine-precision Lake-at-Rest
//!   preservation over steep submerged seamounts and emergent dry islands.
//! - Both Rusanov (Local Lax-Friedrichs) and HLL (Harten-Lax-van Leer) Riemann fluxes.
//! - 2-stage SSP-RK2 (Heun) time integration with Kurganov-Petrova desingularized velocity
//!   recovery for strict H >= 0 positivity preservation across dry-bed fronts.
//! - Zero per-step heap allocations via pre-allocated `FvWorkspace`.

use crate::config::{FiniteVolumeConfig, ScenarioConfig, SideBoundaryConfig};
use crate::grid::Grid;
use crate::momentum::compute_wind_stress;

/// Riemann flux scheme for the finite-volume Godunov solver.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FvFluxScheme {
    /// Local Lax-Friedrichs (Rusanov) flux — maximally dissipative, monotone.
    Rusanov,
    /// Harten-Lax-van Leer (HLL) two-wave flux — sharper shocks and rarefactions.
    Hll,
}

/// Pre-allocated workspace for zero-allocation finite-volume Godunov time stepping.
#[derive(Debug, Clone)]
pub struct FvWorkspace {
    pub nx: usize,
    pub ny: usize,
    /// Whether persistent cell-centered conserved momentum `(qx0, qy0)` has been synced.
    pub initialized: bool,

    // Conserved state at start of step (and updated at end of step)
    pub h0: Vec<f64>,
    pub qx0: Vec<f64>,
    pub qy0: Vec<f64>,

    // Intermediate SSP-RK2 stage 1 conserved state
    pub h1: Vec<f64>,
    pub qx1: Vec<f64>,
    pub qy1: Vec<f64>,

    // Intermediate SSP-RK2 stage 2 conserved state
    pub h2: Vec<f64>,
    pub qx2: Vec<f64>,
    pub qy2: Vec<f64>,

    // Cell-centered RHS accumulators
    pub rhs_h: Vec<f64>,
    pub rhs_qx: Vec<f64>,
    pub rhs_qy: Vec<f64>,

    // Stage primitive variables on T-cells
    pub eta_c: Vec<f64>,
    pub zb_c: Vec<f64>,
    pub u_c: Vec<f64>,
    pub v_c: Vec<f64>,

    // MUSCL limited slopes in x and y (for H, eta, u, v)
    pub sx_h: Vec<f64>,
    pub sx_eta: Vec<f64>,
    pub sx_u: Vec<f64>,
    pub sx_v: Vec<f64>,
    pub sy_h: Vec<f64>,
    pub sy_eta: Vec<f64>,
    pub sy_u: Vec<f64>,
    pub sy_v: Vec<f64>,
}

impl FvWorkspace {
    /// Pre-allocate all finite-volume buffers for `grid`.
    pub fn new(grid: &Grid) -> Self {
        let nt = grid.nt();
        Self {
            nx: grid.nx,
            ny: grid.ny,
            initialized: false,
            h0: vec![0.0; nt],
            qx0: vec![0.0; nt],
            qy0: vec![0.0; nt],
            h1: vec![0.0; nt],
            qx1: vec![0.0; nt],
            qy1: vec![0.0; nt],
            h2: vec![0.0; nt],
            qx2: vec![0.0; nt],
            qy2: vec![0.0; nt],
            rhs_h: vec![0.0; nt],
            rhs_qx: vec![0.0; nt],
            rhs_qy: vec![0.0; nt],
            eta_c: vec![0.0; nt],
            zb_c: vec![0.0; nt],
            u_c: vec![0.0; nt],
            v_c: vec![0.0; nt],
            sx_h: vec![0.0; nt],
            sx_eta: vec![0.0; nt],
            sx_u: vec![0.0; nt],
            sx_v: vec![0.0; nt],
            sy_h: vec![0.0; nt],
            sy_eta: vec![0.0; nt],
            sy_u: vec![0.0; nt],
            sy_v: vec![0.0; nt],
        }
    }

    /// Mark workspace uninitialized so the next step re-reads `(u, v)` from C-grid faces.
    pub fn reset(&mut self) {
        self.initialized = false;
    }

    /// Approximate heap bytes owned by this finite-volume workspace.
    pub fn heap_bytes(&self) -> usize {
        let cap = self.h0.capacity()
            + self.qx0.capacity()
            + self.qy0.capacity()
            + self.h1.capacity()
            + self.qx1.capacity()
            + self.qy1.capacity()
            + self.h2.capacity()
            + self.qx2.capacity()
            + self.qy2.capacity()
            + self.rhs_h.capacity()
            + self.rhs_qx.capacity()
            + self.rhs_qy.capacity()
            + self.eta_c.capacity()
            + self.zb_c.capacity()
            + self.u_c.capacity()
            + self.v_c.capacity()
            + self.sx_h.capacity()
            + self.sx_eta.capacity()
            + self.sx_u.capacity()
            + self.sx_v.capacity()
            + self.sy_h.capacity()
            + self.sy_eta.capacity()
            + self.sy_u.capacity()
            + self.sy_v.capacity();
        cap * std::mem::size_of::<f64>()
    }

    fn ensure_size(&mut self, grid: &Grid) {
        if self.nx == grid.nx && self.ny == grid.ny {
            return;
        }
        *self = Self::new(grid);
    }
}

/// Minmod slope limiter: returns 0 if slopes have opposite signs, else the smaller in magnitude.
#[inline(always)]
fn minmod(a: f64, b: f64) -> f64 {
    if a * b > 0.0 {
        if a.abs() < b.abs() {
            a
        } else {
            b
        }
    } else {
        0.0
    }
}

/// Kurganov-Petrova (2007) desingularized velocity recovery from conserved `(H, qx, qy)`.
/// Guarantees smooth `u, v -> 0` as `H -> 0` and exact `u = qx / H` when `H >= eps`.
#[inline(always)]
fn recover_velocity(h: f64, qx: f64, qy: f64, eps: f64) -> (f64, f64) {
    if h <= 0.0 {
        return (0.0, 0.0);
    }
    let h_eff = h.max(eps);
    let h4 = h * h * h * h;
    let he4 = h_eff * h_eff * h_eff * h_eff;
    let denom = (h4 + he4).sqrt();
    if denom <= 0.0 {
        return (0.0, 0.0);
    }
    let factor = std::f64::consts::SQRT_2 * h / denom;
    (factor * qx, factor * qy)
}

/// 1D Riemann flux in normal direction `(u_n, u_t)` given reconstructed depths `(h_l, h_r)`.
/// Returns `(F_h, F_qn, F_qt)`.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn riemann_flux(
    h_l: f64,
    un_l: f64,
    ut_l: f64,
    h_r: f64,
    un_r: f64,
    ut_r: f64,
    g: f64,
    scheme: FvFluxScheme,
) -> (f64, f64, f64) {
    if h_l <= 0.0 && h_r <= 0.0 {
        return (0.0, 0.0, 0.0);
    }

    let c_l = (g * h_l).sqrt();
    let c_r = (g * h_r).sqrt();

    let qn_l = h_l * un_l;
    let qt_l = h_l * ut_l;
    let qn_r = h_r * un_r;
    let qt_r = h_r * ut_r;

    let f_h_l = qn_l;
    let f_qn_l = qn_l * un_l + 0.5 * g * h_l * h_l;
    let f_qt_l = qn_l * ut_l;

    let f_h_r = qn_r;
    let f_qn_r = qn_r * un_r + 0.5 * g * h_r * h_r;
    let f_qt_r = qn_r * ut_r;

    match scheme {
        FvFluxScheme::Rusanov => {
            let s_l = if h_l > 0.0 { un_l.abs() + c_l } else { 0.0 };
            let s_r = if h_r > 0.0 { un_r.abs() + c_r } else { 0.0 };
            let s_max = s_l.max(s_r);
            let fh = 0.5 * (f_h_l + f_h_r) - 0.5 * s_max * (h_r - h_l);
            let fqn = 0.5 * (f_qn_l + f_qn_r) - 0.5 * s_max * (qn_r - qn_l);
            let fqt = 0.5 * (f_qt_l + f_qt_r) - 0.5 * s_max * (qt_r - qt_l);
            (fh, fqn, fqt)
        }
        FvFluxScheme::Hll => {
            let (s_l, s_r) = if h_l <= 0.0 {
                // Left dry, right wet (Toro dry-bed wave speed)
                (un_r - 2.0 * c_r, un_r + c_r)
            } else if h_r <= 0.0 {
                // Left wet, right dry
                (un_l - c_l, un_l + 2.0 * c_l)
            } else {
                ((un_l - c_l).min(un_r - c_r), (un_l + c_l).max(un_r + c_r))
            };

            if s_l >= 0.0 {
                (f_h_l, f_qn_l, f_qt_l)
            } else if s_r <= 0.0 {
                (f_h_r, f_qn_r, f_qt_r)
            } else {
                let inv_ds = 1.0 / (s_r - s_l);
                let sl_sr = s_l * s_r;
                let fh = (s_r * f_h_l - s_l * f_h_r + sl_sr * (h_r - h_l)) * inv_ds;
                let fqn = (s_r * f_qn_l - s_l * f_qn_r + sl_sr * (qn_r - qn_l)) * inv_ds;
                let fqt = (s_r * f_qt_l - s_l * f_qt_r + sl_sr * (qt_r - qt_l)) * inv_ds;
                (fh, fqn, fqt)
            }
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum BoundaryMode {
    ClosedNoslip,
    ClosedFreeslip,
    Neumann,
    Flather,
    Periodic,
}

fn classify_side(side: &SideBoundaryConfig) -> BoundaryMode {
    match side.kind.to_ascii_lowercase().as_str() {
        "closed_freeslip" | "freeslip" => BoundaryMode::ClosedFreeslip,
        "closed_noslip" | "noslip" | "closed" => BoundaryMode::ClosedNoslip,
        "periodic" => BoundaryMode::Periodic,
        "neumann" | "gwe_neumann" | "radiative_neumann" => BoundaryMode::Neumann,
        "flather"
        | "gwe_flather"
        | "radiative_flather"
        | "radiative"
        | "radiation"
        | "inflow_geostrophic" => BoundaryMode::Flather,
        _ => BoundaryMode::ClosedNoslip,
    }
}

/// Compute ghost state `(h_g, eta_g, zb_g, un_g, ut_g)` for an outer domain boundary.
/// `outward_sign` is `-1.0` for West/South and `+1.0` for East/North.
#[allow(clippy::too_many_arguments)]
#[inline]
fn boundary_ghost_state(
    mode: BoundaryMode,
    h_in: f64,
    eta_in: f64,
    zb_in: f64,
    un_in: f64,
    ut_in: f64,
    outward_sign: f64,
    u_ext: f64,
    eta_ext: f64,
    g: f64,
    dry_tol: f64,
) -> (f64, f64, f64, f64, f64) {
    match mode {
        BoundaryMode::ClosedFreeslip => (h_in, eta_in, zb_in, -un_in, ut_in),
        BoundaryMode::ClosedNoslip => (h_in, eta_in, zb_in, -un_in, -ut_in),
        BoundaryMode::Neumann => (h_in, eta_in, zb_in, un_in, ut_in),
        BoundaryMode::Flather => {
            let d_in = -zb_in;
            let h_g = (d_in + eta_ext).max(0.0);
            let eta_g = h_g + zb_in;
            let un_g = if h_in > dry_tol {
                u_ext + outward_sign * (g / h_in).sqrt() * (eta_in - eta_ext)
            } else {
                0.0
            };
            (h_g, eta_g, zb_in, un_g, ut_in)
        }
        // Periodic is handled directly by wrapping to the opposite cell
        BoundaryMode::Periodic => (h_in, eta_in, zb_in, un_in, ut_in),
    }
}

/// Compute the full finite-volume RHS `(rhs_h, rhs_qx, rhs_qy)` for a given conserved state `(h_in, qx_in, qy_in)`.
#[allow(clippy::too_many_arguments)]
fn compute_fv_rhs(
    h_in: &[f64],
    qx_in: &[f64],
    qy_in: &[f64],
    d: &[f64],
    grid: &Grid,
    cfg: &ScenarioConfig,
    fv_cfg: &FiniteVolumeConfig,
    flux_scheme: FvFluxScheme,
    sim_time: f64,
    eta_c: &mut [f64],
    zb_c: &mut [f64],
    u_c: &mut [f64],
    v_c: &mut [f64],
    sx_h: &mut [f64],
    sx_eta: &mut [f64],
    sx_u: &mut [f64],
    sx_v: &mut [f64],
    sy_h: &mut [f64],
    sy_eta: &mut [f64],
    sy_u: &mut [f64],
    sy_v: &mut [f64],
    rhs_h: &mut [f64],
    rhs_qx: &mut [f64],
    rhs_qy: &mut [f64],
) {
    let ny = grid.ny;
    let nx = grid.nx;
    let nt = grid.nt();
    let inv_dx = 1.0 / grid.dx;
    let inv_dy = 1.0 / grid.dy;
    let g = cfg.physics.gravity;
    let dry_tol = fv_cfg.dry_tolerance.max(1.0e-12);
    let well_balanced = fv_cfg.well_balanced;
    let use_muscl = fv_cfg.reconstruction.eq_ignore_ascii_case("muscl_minmod");

    rhs_h.fill(0.0);
    rhs_qx.fill(0.0);
    rhs_qy.fill(0.0);

    // 1. Primitive cell-centered state (eta, zb, u, v)
    for k in 0..nt {
        let zb = -d[k];
        zb_c[k] = zb;
        if grid.mask_t[k] == 0 {
            eta_c[k] = zb;
            u_c[k] = 0.0;
            v_c[k] = 0.0;
        } else {
            let hk = h_in[k].max(0.0);
            eta_c[k] = hk + zb;
            let (uk, vk) = recover_velocity(hk, qx_in[k], qy_in[k], dry_tol);
            u_c[k] = uk;
            v_c[k] = vk;
        }
    }

    // 2. Optional MUSCL minmod slopes (dropped to 0 near dry cells, land cells, and non-periodic edges)
    let bc_w = classify_side(&cfg.boundary_conditions.sides.west);
    let bc_e = classify_side(&cfg.boundary_conditions.sides.east);
    let bc_s = classify_side(&cfg.boundary_conditions.sides.south);
    let bc_n = classify_side(&cfg.boundary_conditions.sides.north);
    let periodic_x = bc_w == BoundaryMode::Periodic && bc_e == BoundaryMode::Periodic;
    let periodic_y = bc_s == BoundaryMode::Periodic && bc_n == BoundaryMode::Periodic;

    if use_muscl {
        sx_h.fill(0.0);
        sx_eta.fill(0.0);
        sx_u.fill(0.0);
        sx_v.fill(0.0);
        sy_h.fill(0.0);
        sy_eta.fill(0.0);
        sy_u.fill(0.0);
        sy_v.fill(0.0);

        for j in 0..ny {
            for i in 0..nx {
                let k = grid.idx_t(j, i);
                if grid.mask_t[k] == 0 || h_in[k] <= dry_tol {
                    continue;
                }
                // X-slopes
                let has_x_neighbors = periodic_x || (i > 0 && i + 1 < nx);
                if has_x_neighbors && nx >= 3 {
                    let im = if i == 0 { nx - 1 } else { i - 1 };
                    let ip = if i + 1 == nx { 0 } else { i + 1 };
                    let km = grid.idx_t(j, im);
                    let kp = grid.idx_t(j, ip);
                    if grid.mask_t[km] != 0
                        && grid.mask_t[kp] != 0
                        && h_in[km] > dry_tol
                        && h_in[kp] > dry_tol
                    {
                        sx_h[k] = minmod(h_in[k] - h_in[km], h_in[kp] - h_in[k]);
                        sx_eta[k] = minmod(eta_c[k] - eta_c[km], eta_c[kp] - eta_c[k]);
                        sx_u[k] = minmod(u_c[k] - u_c[km], u_c[kp] - u_c[k]);
                        sx_v[k] = minmod(v_c[k] - v_c[km], v_c[kp] - v_c[k]);
                    }
                }
                // Y-slopes
                let has_y_neighbors = periodic_y || (j > 0 && j + 1 < ny);
                if has_y_neighbors && ny >= 3 {
                    let jm = if j == 0 { ny - 1 } else { j - 1 };
                    let jp = if j + 1 == ny { 0 } else { j + 1 };
                    let km = grid.idx_t(jm, i);
                    let kp = grid.idx_t(jp, i);
                    if grid.mask_t[km] != 0
                        && grid.mask_t[kp] != 0
                        && h_in[km] > dry_tol
                        && h_in[kp] > dry_tol
                    {
                        sy_h[k] = minmod(h_in[k] - h_in[km], h_in[kp] - h_in[k]);
                        sy_eta[k] = minmod(eta_c[k] - eta_c[km], eta_c[kp] - eta_c[k]);
                        sy_u[k] = minmod(u_c[k] - u_c[km], u_c[kp] - u_c[k]);
                        sy_v[k] = minmod(v_c[k] - v_c[km], v_c[kp] - v_c[k]);
                    }
                }
            }
        }
    }

    let u_ext = cfg
        .background_inflow
        .as_ref()
        .filter(|b| b.enabled)
        .map(|b| b.u0)
        .unwrap_or(0.0);
    let v_ext = cfg
        .background_inflow
        .as_ref()
        .filter(|b| b.enabled)
        .and_then(|b| b.v0)
        .unwrap_or(0.0);
    let wall_ut_sign = if cfg.boundary_conditions.noslip_walls {
        -1.0
    } else {
        1.0
    };

    // Helper closure for reconstructed face state from cell k in x or y direction (+0.5 or -0.5)
    let recon_x = |k: usize, half_sign: f64| -> (f64, f64, f64, f64, f64) {
        if use_muscl {
            let h_f = (h_in[k] + half_sign * sx_h[k]).max(0.0);
            let eta_f = eta_c[k] + half_sign * sx_eta[k];
            let zb_f = eta_f - h_f;
            let u_f = u_c[k] + half_sign * sx_u[k];
            let v_f = v_c[k] + half_sign * sx_v[k];
            (h_f, eta_f, zb_f, u_f, v_f)
        } else {
            (h_in[k].max(0.0), eta_c[k], zb_c[k], u_c[k], v_c[k])
        }
    };

    let recon_y = |k: usize, half_sign: f64| -> (f64, f64, f64, f64, f64) {
        if use_muscl {
            let h_f = (h_in[k] + half_sign * sy_h[k]).max(0.0);
            let eta_f = eta_c[k] + half_sign * sy_eta[k];
            let zb_f = eta_f - h_f;
            let u_f = u_c[k] + half_sign * sy_u[k];
            let v_f = v_c[k] + half_sign * sy_v[k];
            (h_f, eta_f, zb_f, u_f, v_f)
        } else {
            (h_in[k].max(0.0), eta_c[k], zb_c[k], u_c[k], v_c[k])
        }
    };

    // 3. X-direction faces (i = 0..=nx)
    for j in 0..ny {
        for i in 0..=nx {
            let left_idx = if i > 0 {
                Some(grid.idx_t(j, i - 1))
            } else if periodic_x {
                Some(grid.idx_t(j, nx - 1))
            } else {
                None
            };
            let right_idx = if i < nx {
                Some(grid.idx_t(j, i))
            } else if periodic_x {
                Some(grid.idx_t(j, 0))
            } else {
                None
            };

            let left_active = left_idx.map(|k| grid.mask_t[k] != 0).unwrap_or(false);
            let right_active = right_idx.map(|k| grid.mask_t[k] != 0).unwrap_or(false);
            if !left_active && !right_active {
                continue;
            }

            // Build left & right pre-hydrostatic face states
            let (h_l, eta_l, zb_l, u_l, v_l, h_r, eta_r, zb_r, u_r, v_r) =
                match (left_idx, right_idx, left_active, right_active) {
                    (Some(kl), Some(kr), true, true) => {
                        let (hl, el, zl, ul, vl) = recon_x(kl, 0.5);
                        let (hr, er, zr, ur, vr) = recon_x(kr, -0.5);
                        (hl, el, zl, ul, vl, hr, er, zr, ur, vr)
                    }
                    (Some(kl), Some(_), true, false) => {
                        // Interior static land wall to the right
                        let (hl, el, zl, ul, vl) = recon_x(kl, 0.5);
                        (hl, el, zl, ul, vl, hl, el, zl, -ul, wall_ut_sign * vl)
                    }
                    (Some(_), Some(kr), false, true) => {
                        // Interior static land wall to the left
                        let (hr, er, zr, ur, vr) = recon_x(kr, -0.5);
                        (hr, er, zr, -ur, wall_ut_sign * vr, hr, er, zr, ur, vr)
                    }
                    (None, Some(kr), false, true) => {
                        // West domain boundary (i == 0, non-periodic)
                        let (hr, er, zr, ur, vr) = recon_x(kr, -0.5);
                        let (has_ext, eta_ext) = crate::tidal_forcing::resolve_side_external_eta(cfg, "west", sim_time);
                        let (hl, el, zl, ul, vl) = boundary_ghost_state(
                            bc_w, hr, er, zr, ur, vr, -1.0, u_ext, if has_ext { eta_ext } else { 0.0 }, g, dry_tol,
                        );
                        (hl, el, zl, ul, vl, hr, er, zr, ur, vr)
                    }
                    (Some(kl), None, true, false) => {
                        // East domain boundary (i == nx, non-periodic)
                        let (hl, el, zl, ul, vl) = recon_x(kl, 0.5);
                        let (has_ext, eta_ext) = crate::tidal_forcing::resolve_side_external_eta(cfg, "east", sim_time);
                        let (hr, er, zr, ur, vr) = boundary_ghost_state(
                            bc_e, hl, el, zl, ul, vl, 1.0, u_ext, if has_ext { eta_ext } else { 0.0 }, g, dry_tol,
                        );
                        (hl, el, zl, ul, vl, hr, er, zr, ur, vr)
                    }
                    _ => continue,
                };

            // Audusse et al. (2004) hydrostatic reconstruction at face
            let (hs_l, hs_r) = if well_balanced {
                let z_face = zb_l.max(zb_r);
                ((eta_l - z_face).max(0.0), (eta_r - z_face).max(0.0))
            } else {
                (h_l, h_r)
            };

            let (fh, fqx, fqy) = riemann_flux(hs_l, u_l, v_l, hs_r, u_r, v_r, g, flux_scheme);

            // Accumulate into left cell (i > 0 and active)
            if i > 0 && left_active {
                let kl = grid.idx_t(j, i - 1);
                rhs_h[kl] -= fh * inv_dx;
                if well_balanced {
                    // (-fqx + 0.5*g*hs_l^2) cancels identically at Lake-at-Rest
                    let s_face = 0.5 * g * hs_l * hs_l - 0.5 * g * h_l * h_l;
                    rhs_qx[kl] += (-fqx + s_face) * inv_dx;
                } else {
                    rhs_qx[kl] -= fqx * inv_dx;
                }
                rhs_qy[kl] -= fqy * inv_dx;
            }

            // Accumulate into right cell (i < nx and active)
            if i < nx && right_active {
                let kr = grid.idx_t(j, i);
                rhs_h[kr] += fh * inv_dx;
                if well_balanced {
                    let s_face = 0.5 * g * h_r * h_r - 0.5 * g * hs_r * hs_r;
                    rhs_qx[kr] += (fqx + s_face) * inv_dx;
                } else {
                    rhs_qx[kr] += fqx * inv_dx;
                }
                rhs_qy[kr] += fqy * inv_dx;
            }
        }
    }

    // 4. Y-direction faces (j = 0..=ny)
    for j in 0..=ny {
        for i in 0..nx {
            let south_idx = if j > 0 {
                Some(grid.idx_t(j - 1, i))
            } else if periodic_y {
                Some(grid.idx_t(ny - 1, i))
            } else {
                None
            };
            let north_idx = if j < ny {
                Some(grid.idx_t(j, i))
            } else if periodic_y {
                Some(grid.idx_t(0, i))
            } else {
                None
            };

            let south_active = south_idx.map(|k| grid.mask_t[k] != 0).unwrap_or(false);
            let north_active = north_idx.map(|k| grid.mask_t[k] != 0).unwrap_or(false);
            if !south_active && !north_active {
                continue;
            }

            let (h_s, eta_s, zb_s, u_s, v_s, h_n, eta_n, zb_n, u_n, v_n) =
                match (south_idx, north_idx, south_active, north_active) {
                    (Some(ks), Some(kn), true, true) => {
                        let (hs, es, zs, us, vs) = recon_y(ks, 0.5);
                        let (hn, en, zn, un, vn) = recon_y(kn, -0.5);
                        (hs, es, zs, us, vs, hn, en, zn, un, vn)
                    }
                    (Some(ks), Some(_), true, false) => {
                        let (hs, es, zs, us, vs) = recon_y(ks, 0.5);
                        (hs, es, zs, us, vs, hs, es, zs, wall_ut_sign * us, -vs)
                    }
                    (Some(_), Some(kn), false, true) => {
                        let (hn, en, zn, un, vn) = recon_y(kn, -0.5);
                        (hn, en, zn, wall_ut_sign * un, -vn, hn, en, zn, un, vn)
                    }
                    (None, Some(kn), false, true) => {
                        // South domain boundary (j == 0, non-periodic): normal is v, tangential is u
                        let (hn, en, zn, un, vn) = recon_y(kn, -0.5);
                        let (has_ext, eta_ext) = crate::tidal_forcing::resolve_side_external_eta(cfg, "south", sim_time);
                        let (hs, es, zs, vs, us) = boundary_ghost_state(
                            bc_s, hn, en, zn, vn, un, -1.0, v_ext, if has_ext { eta_ext } else { 0.0 }, g, dry_tol,
                        );
                        (hs, es, zs, us, vs, hn, en, zn, un, vn)
                    }
                    (Some(ks), None, true, false) => {
                        // North domain boundary (j == ny, non-periodic)
                        let (hs, es, zs, us, vs) = recon_y(ks, 0.5);
                        let (has_ext, eta_ext) = crate::tidal_forcing::resolve_side_external_eta(cfg, "north", sim_time);
                        let (hn, en, zn, vn, un) = boundary_ghost_state(
                            bc_n, hs, es, zs, vs, us, 1.0, v_ext, if has_ext { eta_ext } else { 0.0 }, g, dry_tol,
                        );
                        (hs, es, zs, us, vs, hn, en, zn, un, vn)
                    }
                    _ => continue,
                };

            let (hs_s, hs_n) = if well_balanced {
                let z_face = zb_s.max(zb_n);
                ((eta_s - z_face).max(0.0), (eta_n - z_face).max(0.0))
            } else {
                (h_s, h_n)
            };

            // In Y direction: normal velocity is v, tangential velocity is u
            let (gh, gqy, gqx) = riemann_flux(hs_s, v_s, u_s, hs_n, v_n, u_n, g, flux_scheme);

            if j > 0 && south_active {
                let ks = grid.idx_t(j - 1, i);
                rhs_h[ks] -= gh * inv_dy;
                rhs_qx[ks] -= gqx * inv_dy;
                if well_balanced {
                    let s_face = 0.5 * g * hs_s * hs_s - 0.5 * g * h_s * h_s;
                    rhs_qy[ks] += (-gqy + s_face) * inv_dy;
                } else {
                    rhs_qy[ks] -= gqy * inv_dy;
                }
            }

            if j < ny && north_active {
                let kn = grid.idx_t(j, i);
                rhs_h[kn] += gh * inv_dy;
                rhs_qx[kn] += gqx * inv_dy;
                if well_balanced {
                    let s_face = 0.5 * g * h_n * h_n - 0.5 * g * hs_n * hs_n;
                    rhs_qy[kn] += (gqy + s_face) * inv_dy;
                } else {
                    rhs_qy[kn] += gqy * inv_dy;
                }
            }
        }
    }

    // 5. Cell-interior bed-slope source term:
    //    - When well_balanced && use_muscl: Audusse (2004) eq. (3.11) centered interior term
    //      -g * 0.5*(H_- + H_+) * (zb_+ - zb_-) / dx
    //    - When !well_balanced: standard centered -g * H * grad(zb)
    if well_balanced && use_muscl {
        for k in 0..nt {
            if grid.mask_t[k] == 0 || h_in[k] <= dry_tol {
                continue;
            }
            if sx_h[k] != 0.0 || sx_eta[k] != 0.0 {
                let (h_m, _, zb_m, _, _) = recon_x(k, -0.5);
                let (h_p, _, zb_p, _, _) = recon_x(k, 0.5);
                rhs_qx[k] -= g * 0.5 * (h_m + h_p) * (zb_p - zb_m) * inv_dx;
            }
            if sy_h[k] != 0.0 || sy_eta[k] != 0.0 {
                let (h_m, _, zb_m, _, _) = recon_y(k, -0.5);
                let (h_p, _, zb_p, _, _) = recon_y(k, 0.5);
                rhs_qy[k] -= g * 0.5 * (h_m + h_p) * (zb_p - zb_m) * inv_dy;
            }
        }
    } else if !well_balanced {
        for j in 0..ny {
            for i in 0..nx {
                let k = grid.idx_t(j, i);
                if grid.mask_t[k] == 0 || h_in[k] <= 0.0 {
                    continue;
                }
                let im = i.saturating_sub(1);
                let ip = (i + 1).min(nx - 1);
                let jm = j.saturating_sub(1);
                let jp = (j + 1).min(ny - 1);
                let dz_dx = if ip > im {
                    (zb_c[grid.idx_t(j, ip)] - zb_c[grid.idx_t(j, im)])
                        / ((ip - im) as f64 * grid.dx)
                } else {
                    0.0
                };
                let dz_dy = if jp > jm {
                    (zb_c[grid.idx_t(jp, i)] - zb_c[grid.idx_t(jm, i)])
                        / ((jp - jm) as f64 * grid.dy)
                } else {
                    0.0
                };
                rhs_qx[k] -= g * h_in[k] * dz_dx;
                rhs_qy[k] -= g * h_in[k] * dz_dy;
            }
        }
    }

    // 6. Coriolis source term: (+f * qy, -f * qx)
    if cfg.physics.coriolis.enabled {
        for k in 0..nt {
            if grid.mask_t[k] != 0 && h_in[k] > 0.0 {
                let f = grid.f_t[k];
                rhs_qx[k] += f * qy_in[k];
                rhs_qy[k] -= f * qx_in[k];
            }
        }
    }

    // 7. Surface wind stress source term: tau_w / rho0 (smoothly ramped to 0 on thin/drying coastal cells)
    if cfg.physics.wind.enabled {
        let (tx, ty) = compute_wind_stress(
            cfg.physics.wind.u_wind,
            cfg.physics.wind.v_wind,
            cfg.physics.rho0,
            cfg.physics.wind.rho_air,
            &cfg.physics.wind.scheme,
        );
        if tx != 0.0 || ty != 0.0 {
            let wd_on = cfg.wetting_drying.enabled;
            let h_dry = if wd_on { cfg.wetting_drying.h_dry.max(dry_tol) } else { dry_tol };
            let ramp_d = if wd_on { cfg.wetting_drying.drag_ramp_depth.max(0.5) } else { 0.0 };
            for k in 0..nt {
                if grid.mask_t[k] != 0 && h_in[k] > h_dry {
                    let w_ramp = if wd_on {
                        ((h_in[k] - h_dry) / ramp_d).clamp(0.0, 1.0)
                    } else {
                        1.0
                    };
                    rhs_qx[k] += w_ramp * tx;
                    rhs_qy[k] += w_ramp * ty;
                }
            }
        }
    }

    // 8. Horizontal Laplacian viscosity source term: nu * H * (d2u/dx2 + d2u/dy2)
    //    Uses no-slip reflection (-u0, -v0) at land walls when `noslip_wall_stress` is enabled
    //    to damp spurious staircase-coastline shear jets.
    if cfg.physics.viscosity.enabled && cfg.physics.viscosity.nu > 0.0 {
        let nu = cfg.physics.viscosity.nu;
        let inv_dx2 = inv_dx * inv_dx;
        let inv_dy2 = inv_dy * inv_dy;
        let wall_sign = if cfg.physics.viscosity.noslip_wall_stress { -1.0 } else { 1.0 };
        for j in 0..ny {
            for i in 0..nx {
                let k = grid.idx_t(j, i);
                if grid.mask_t[k] == 0 || h_in[k] <= dry_tol {
                    continue;
                }
                let u0 = u_c[k];
                let v0 = v_c[k];

                let (u_w, v_w) = if i > 0 {
                    let km = grid.idx_t(j, i - 1);
                    if grid.mask_t[km] != 0 && h_in[km] > dry_tol {
                        (u_c[km], v_c[km])
                    } else {
                        (wall_sign * u0, wall_sign * v0)
                    }
                } else {
                    (u0, v0)
                };
                let (u_e, v_e) = if i + 1 < nx {
                    let kp = grid.idx_t(j, i + 1);
                    if grid.mask_t[kp] != 0 && h_in[kp] > dry_tol {
                        (u_c[kp], v_c[kp])
                    } else {
                        (wall_sign * u0, wall_sign * v0)
                    }
                } else {
                    (u0, v0)
                };
                let (u_s, v_s) = if j > 0 {
                    let km = grid.idx_t(j - 1, i);
                    if grid.mask_t[km] != 0 && h_in[km] > dry_tol {
                        (u_c[km], v_c[km])
                    } else {
                        (wall_sign * u0, wall_sign * v0)
                    }
                } else {
                    (u0, v0)
                };
                let (u_n, v_n) = if j + 1 < ny {
                    let kp = grid.idx_t(j + 1, i);
                    if grid.mask_t[kp] != 0 && h_in[kp] > dry_tol {
                        (u_c[kp], v_c[kp])
                    } else {
                        (wall_sign * u0, wall_sign * v0)
                    }
                } else {
                    (u0, v0)
                };

                let lap_u = (u_e - 2.0 * u0 + u_w) * inv_dx2 + (u_n - 2.0 * u0 + u_s) * inv_dy2;
                let lap_v = (v_e - 2.0 * v0 + v_w) * inv_dx2 + (v_n - 2.0 * v0 + v_s) * inv_dy2;
                rhs_qx[k] += nu * h_in[k] * lap_u;
                rhs_qy[k] += nu * h_in[k] * lap_v;
            }
        }
    }
}

/// Apply semi-implicit bottom drag damping to `(qx, qy)` after an explicit stage update.
/// Semi-implicit treatment guarantees stability and non-reversal even in thin water.
#[inline]
fn apply_bottom_drag_semi_implicit(
    h: &[f64],
    qx: &mut [f64],
    qy: &mut [f64],
    mask_t: &[u8],
    dt: f64,
    dry_tol: f64,
    cfg: &ScenarioConfig,
) {
    let scheme = cfg.physics.bottom_friction.scheme.to_ascii_lowercase();
    if scheme == "none" || scheme.is_empty() {
        return;
    }
    let nt = h.len();
    if scheme == "linear" {
        let r = cfg.physics.bottom_friction.linear_drag_r;
        if r <= 0.0 {
            return;
        }
        for k in 0..nt {
            if mask_t[k] == 0 || h[k] <= 0.0 {
                qx[k] = 0.0;
                qy[k] = 0.0;
                continue;
            }
            let denom = 1.0 + dt * r / h[k].max(dry_tol);
            qx[k] /= denom;
            qy[k] /= denom;
        }
    } else if scheme == "loglaw_matlab" || scheme == "quadratic" {
        let kappa = cfg.physics.bottom_friction.karman.max(1.0e-6);
        let z0 = cfg.physics.bottom_friction.roughness_lb.max(1.0e-6);
        let e_min = std::f64::consts::E;
        for k in 0..nt {
            if mask_t[k] == 0 || h[k] <= 0.0 {
                qx[k] = 0.0;
                qy[k] = 0.0;
                continue;
            }
            let hk = h[k].max(dry_tol);
            let (uk, vk) = recover_velocity(h[k], qx[k], qy[k], dry_tol);
            let speed = (uk * uk + vk * vk).sqrt();
            if speed == 0.0 {
                continue;
            }
            let ln_ratio = (hk / z0).max(e_min).ln();
            let cd = (kappa / ln_ratio).powi(2);
            let denom = 1.0 + dt * cd * speed / hk;
            qx[k] /= denom;
            qy[k] /= denom;
        }
    }
}

/// Advance the shallow-water state by one time step `cfg.time.dt` using the
/// well-balanced Finite-Volume Godunov solver (Rusanov or HLL + SSP-RK2).
///
/// Updates cell-centered `h` and `eta = h - d`, and projects cell-centered velocities
/// back onto staggered Arakawa C-grid faces `u[ny*(nx+1)]` and `v[(ny+1)*nx]`.
///
/// Returns `true` if all updated fields are finite (no `NaN`/`Inf`), `false` otherwise.
#[allow(clippy::too_many_arguments)]
pub fn step_fv_riemann(
    eta: &mut [f64],
    h: &mut [f64],
    u: &mut [f64],
    v: &mut [f64],
    d: &[f64],
    grid: &Grid,
    cfg: &ScenarioConfig,
    ws: &mut FvWorkspace,
    flux_scheme: FvFluxScheme,
    sim_time: f64,
) -> bool {
    ws.ensure_size(grid);

    let ny = grid.ny;
    let nx = grid.nx;
    let nt = grid.nt();
    let dt = cfg.time.dt;
    let fv_cfg = cfg.finite_volume.clone().unwrap_or_default();
    let dry_tol = fv_cfg.dry_tolerance.max(1.0e-12);

    // 1. Sync conserved state (H0, qx0, qy0)
    //    H is always read from `h` (cell-centered, zero averaging loss).
    //    (qx0, qy0) are initialized from staggered C-grid `(u, v)` on first step (or after reset),
    //    then persisted across steps to avoid per-step C-grid re-averaging diffusion.
    for j in 0..ny {
        for i in 0..nx {
            let k = grid.idx_t(j, i);
            if grid.mask_t[k] == 0 {
                ws.h0[k] = 0.0;
                ws.qx0[k] = 0.0;
                ws.qy0[k] = 0.0;
            } else {
                let hk = h[k].max(0.0);
                ws.h0[k] = hk;
                if !ws.initialized {
                    let ut = 0.5 * (u[grid.idx_u(j, i)] + u[grid.idx_u(j, i + 1)]);
                    let vt = 0.5 * (v[grid.idx_v(j, i)] + v[grid.idx_v(j + 1, i)]);
                    ws.qx0[k] = hk * ut;
                    ws.qy0[k] = hk * vt;
                } else if hk <= 0.0 {
                    ws.qx0[k] = 0.0;
                    ws.qy0[k] = 0.0;
                }
            }
        }
    }

    // 2. SSP-RK2 Stage 1: U^(1) = U^n + dt * RHS(U^n)
    compute_fv_rhs(
        &ws.h0,
        &ws.qx0,
        &ws.qy0,
        d,
        grid,
        cfg,
        &fv_cfg,
        flux_scheme,
        sim_time,
        &mut ws.eta_c,
        &mut ws.zb_c,
        &mut ws.u_c,
        &mut ws.v_c,
        &mut ws.sx_h,
        &mut ws.sx_eta,
        &mut ws.sx_u,
        &mut ws.sx_v,
        &mut ws.sy_h,
        &mut ws.sy_eta,
        &mut ws.sy_u,
        &mut ws.sy_v,
        &mut ws.rhs_h,
        &mut ws.rhs_qx,
        &mut ws.rhs_qy,
    );

    for k in 0..nt {
        if grid.mask_t[k] == 0 {
            ws.h1[k] = 0.0;
            ws.qx1[k] = 0.0;
            ws.qy1[k] = 0.0;
        } else {
            let h_new = (ws.h0[k] + dt * ws.rhs_h[k]).max(0.0);
            ws.h1[k] = h_new;
            if h_new <= 0.0 {
                ws.qx1[k] = 0.0;
                ws.qy1[k] = 0.0;
            } else {
                ws.qx1[k] = ws.qx0[k] + dt * ws.rhs_qx[k];
                ws.qy1[k] = ws.qy0[k] + dt * ws.rhs_qy[k];
            }
        }
    }
    apply_bottom_drag_semi_implicit(
        &ws.h1,
        &mut ws.qx1,
        &mut ws.qy1,
        &grid.mask_t,
        dt,
        dry_tol,
        cfg,
    );

    // 3. SSP-RK2 Stage 2: U^(2) = U^(1) + dt * RHS(U^(1))
    compute_fv_rhs(
        &ws.h1,
        &ws.qx1,
        &ws.qy1,
        d,
        grid,
        cfg,
        &fv_cfg,
        flux_scheme,
        sim_time + dt,
        &mut ws.eta_c,
        &mut ws.zb_c,
        &mut ws.u_c,
        &mut ws.v_c,
        &mut ws.sx_h,
        &mut ws.sx_eta,
        &mut ws.sx_u,
        &mut ws.sx_v,
        &mut ws.sy_h,
        &mut ws.sy_eta,
        &mut ws.sy_u,
        &mut ws.sy_v,
        &mut ws.rhs_h,
        &mut ws.rhs_qx,
        &mut ws.rhs_qy,
    );

    for k in 0..nt {
        if grid.mask_t[k] == 0 {
            ws.h2[k] = 0.0;
            ws.qx2[k] = 0.0;
            ws.qy2[k] = 0.0;
        } else {
            let h_new = (ws.h1[k] + dt * ws.rhs_h[k]).max(0.0);
            ws.h2[k] = h_new;
            if h_new <= 0.0 {
                ws.qx2[k] = 0.0;
                ws.qy2[k] = 0.0;
            } else {
                ws.qx2[k] = ws.qx1[k] + dt * ws.rhs_qx[k];
                ws.qy2[k] = ws.qy1[k] + dt * ws.rhs_qy[k];
            }
        }
    }
    apply_bottom_drag_semi_implicit(
        &ws.h2,
        &mut ws.qx2,
        &mut ws.qy2,
        &grid.mask_t,
        dt,
        dry_tol,
        cfg,
    );

    // 4. SSP-RK2 convex combination: U^{n+1} = 0.5 * (U^n + U^(2))
    for k in 0..nt {
        if grid.mask_t[k] == 0 {
            ws.h0[k] = 0.0;
            ws.qx0[k] = 0.0;
            ws.qy0[k] = 0.0;
            ws.u_c[k] = 0.0;
            ws.v_c[k] = 0.0;
            h[k] = 0.0;
        } else {
            let h_next = (0.5 * (ws.h0[k] + ws.h2[k])).max(0.0);
            let (qx_next, qy_next) = if h_next <= 0.0 {
                (0.0, 0.0)
            } else {
                (0.5 * (ws.qx0[k] + ws.qx2[k]), 0.5 * (ws.qy0[k] + ws.qy2[k]))
            };
            ws.h0[k] = h_next;
            ws.qx0[k] = qx_next;
            ws.qy0[k] = qy_next;
            let (uk, vk) = recover_velocity(h_next, qx_next, qy_next, dry_tol);
            ws.u_c[k] = uk;
            ws.v_c[k] = vk;
            h[k] = h_next;
            eta[k] = h_next - d[k];
        }
    }
    ws.initialized = true;

    // 5. Project cell-centered velocities (u_c, v_c) back onto staggered C-grid (u, v) faces
    let bc_w = classify_side(&cfg.boundary_conditions.sides.west);
    let bc_e = classify_side(&cfg.boundary_conditions.sides.east);
    let bc_s = classify_side(&cfg.boundary_conditions.sides.south);
    let bc_n = classify_side(&cfg.boundary_conditions.sides.north);
    let closed_w = matches!(bc_w, BoundaryMode::ClosedNoslip | BoundaryMode::ClosedFreeslip);
    let closed_e = matches!(bc_e, BoundaryMode::ClosedNoslip | BoundaryMode::ClosedFreeslip);
    let closed_s = matches!(bc_s, BoundaryMode::ClosedNoslip | BoundaryMode::ClosedFreeslip);
    let closed_n = matches!(bc_n, BoundaryMode::ClosedNoslip | BoundaryMode::ClosedFreeslip);

    // U-faces: (ny, nx + 1)
    for j in 0..ny {
        // West boundary face i = 0
        let k0 = grid.idx_t(j, 0);
        u[grid.idx_u(j, 0)] = if closed_w || grid.mask_t[k0] == 0 || h[k0] <= dry_tol {
            0.0
        } else {
            ws.u_c[k0]
        };

        // Interior U-faces i = 1..nx
        for i in 1..nx {
            let kl = grid.idx_t(j, i - 1);
            let kr = grid.idx_t(j, i);
            let iu = grid.idx_u(j, i);
            if grid.mask_t[kl] == 0 || grid.mask_t[kr] == 0 {
                u[iu] = 0.0;
            } else if h[kl] <= dry_tol && h[kr] <= dry_tol {
                u[iu] = 0.0;
            } else {
                u[iu] = 0.5 * (ws.u_c[kl] + ws.u_c[kr]);
            }
        }

        // East boundary face i = nx
        let kn = grid.idx_t(j, nx - 1);
        u[grid.idx_u(j, nx)] = if closed_e || grid.mask_t[kn] == 0 || h[kn] <= dry_tol {
            0.0
        } else {
            ws.u_c[kn]
        };
    }

    // V-faces: (ny + 1, nx)
    for i in 0..nx {
        // South boundary face j = 0
        let k0 = grid.idx_t(0, i);
        v[grid.idx_v(0, i)] = if closed_s || grid.mask_t[k0] == 0 || h[k0] <= dry_tol {
            0.0
        } else {
            ws.v_c[k0]
        };

        // Interior V-faces j = 1..ny
        for j in 1..ny {
            let ks = grid.idx_t(j - 1, i);
            let kn = grid.idx_t(j, i);
            let iv = grid.idx_v(j, i);
            if grid.mask_t[ks] == 0 || grid.mask_t[kn] == 0 {
                v[iv] = 0.0;
            } else if h[ks] <= dry_tol && h[kn] <= dry_tol {
                v[iv] = 0.0;
            } else {
                v[iv] = 0.5 * (ws.v_c[ks] + ws.v_c[kn]);
            }
        }

        // North boundary face j = ny
        let kn = grid.idx_t(ny - 1, i);
        v[grid.idx_v(ny, i)] = if closed_n || grid.mask_t[kn] == 0 || h[kn] <= dry_tol {
            0.0
        } else {
            ws.v_c[kn]
        };
    }

    // 6. Optional open-boundary sponge layers (smoothly absorb oblique reflections & resync FV state)
    let any_sponge = cfg.boundary_conditions.sides.west.sponge.enabled
        || cfg.boundary_conditions.sides.east.sponge.enabled
        || cfg.boundary_conditions.sides.south.sponge.enabled
        || cfg.boundary_conditions.sides.north.sponge.enabled;
    if any_sponge {
        crate::obc::apply_sponge_layers_for_cfg(eta, u, v, grid, cfg, sim_time + dt);
        for j in 0..ny {
            for i in 0..nx {
                let k = grid.idx_t(j, i);
                if grid.mask_t[k] == 0 {
                    continue;
                }
                let hk = (eta[k] + d[k]).max(0.0);
                h[k] = hk;
                ws.h0[k] = hk;
                let ut = 0.5 * (u[grid.idx_u(j, i)] + u[grid.idx_u(j, i + 1)]);
                let vt = 0.5 * (v[grid.idx_v(j, i)] + v[grid.idx_v(j + 1, i)]);
                ws.u_c[k] = ut;
                ws.v_c[k] = vt;
                ws.qx0[k] = hk * ut;
                ws.qy0[k] = hk * vt;
            }
        }
    }

    h.iter().all(|x| x.is_finite())
        && eta.iter().all(|x| x.is_finite())
        && u.iter().all(|x| x.is_finite())
        && v.iter().all(|x| x.is_finite())
}
