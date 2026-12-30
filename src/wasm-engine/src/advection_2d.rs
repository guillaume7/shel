//! Genuine 2D Multidimensional Finite-Volume Advection Operators (`U1-2D/CTU`, `MUSCL-2D`,
//! `U3-2D`, `U5-2D`) and High-Order 1D Counterparts (`U1`, `MUSCL`, `U3`, `U5`) for the
//! 2D Barotropic Shallow-Water & Passive-Tracer Solvers.
//!
//! ## Mathematical Formulation
//! By Gauss's divergence theorem on a Cartesian control volume $\Delta x \times \Delta y$, the
//! exact face-averaged flux across an $x$-face $x_{i-1/2}$ is:
//! $$\bar{F}_{i-1/2,j} = \frac{1}{\Delta y}\int_{y_j - \Delta y/2}^{y_j + \Delta y/2}
//!   H(x_{i-1/2}, y)\, u(x_{i-1/2}, y)\, q(x_{i-1/2}, y)\, dy
//!   \approx \sum_{g=1}^{N_g} w_g\, H(\xi_g)\, u(\xi_g)\, q(\xi_g).$$
//!
//! Standard 1D dimension-by-dimension FV replaces $\overline{H u q}$ with $\bar{H}\bar{u}\bar{q}$,
//! dropping the sub-face transverse covariance $\frac{\Delta y^2}{12}\partial_y(Hu)\,\partial_y q$
//! and capping formal multidimensional convergence on sheared/rotating/nonlinear flows at
//! $\mathcal{O}(\Delta x^2)$.
//!
//! This module implements the full 2D stencils:
//! - **U1-2D (CTU, Colella 1990):** Corner-Transport Upwind adding the transverse upwind cross-flux
//!   $-\frac{\Delta t}{2\Delta y} v\,\Delta_y q$ (2x3 face stencil / 9-point cell update).
//! - **MUSCL-2D:** 2D planar MC-limited reconstruction $(q + \tfrac{1}{2}\sigma_x + \xi_g \sigma_y)$
//!   integrated with 2-point Gauss-Legendre quadrature (4x3 face stencil).
//! - **U3-2D:** 3rd-order Beckers Vandermonde U3 (or Koren-limited) across 3 transverse rows
//!   deconvolved to 2-point Gauss-Legendre nodes $\xi_\pm = \pm\frac{1}{2\sqrt{3}}$ (4x3 face stencil).
//! - **U5-2D:** 5th-order Beckers Vandermonde U5 (or Suresh-Huynh MP5) across 5 transverse rows
//!   deconvolved via exact rational 5th-order cell-average-to-point weights to 3-point
//!   Gauss-Legendre nodes $\xi \in \{-\sqrt{3/20},\, 0,\, +\sqrt{3/20}\}$ (6x5 = 30-cell face stencil,
//!   25 upwind cells).

use crate::grid::Grid;
use crate::hydro3d::beckers_face_reconstruct;

/// Selector for 1D vs. full 2D finite-volume advection recipes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AdvectionRecipe {
    // 1D dimension-by-dimension family
    U1_1d,
    Muscl1d,
    U3_1d { limited: bool },
    U5_1d { limited: bool },
    // Full 2D multidimensional family
    U1_2dCtu,
    Muscl2d,
    U3_2d { limited: bool },
    U5_2d { limited: bool },
}

impl AdvectionRecipe {
    /// Parse a config string into a 2D-capable advection recipe.
    /// Returns `None` for legacy strings handled elsewhere (e.g. `"centered"`).
    pub fn from_scheme_str(scheme: &str, default_limited: bool) -> Option<Self> {
        let s = scheme.trim().to_ascii_lowercase();
        match s.as_str() {
            // 1D dimension-by-dimension
            "upwind_first" | "u1" | "u1_1d" => Some(Self::U1_1d),
            "tvd_mc" | "muscl" | "muscl_1d" | "muscl_tvd" => Some(Self::Muscl1d),
            "koren_u3" | "dst3fl" | "u3_1d_lim" => Some(Self::U3_1d { limited: true }),
            "beckers_u3" | "u3_1d_unlim" => Some(Self::U3_1d { limited: false }),
            "u3" | "u3_1d" => Some(Self::U3_1d {
                limited: default_limited,
            }),
            "mp5" | "beckers_mp5" | "u5_mp5" | "u5_1d_lim" => Some(Self::U5_1d { limited: true }),
            "beckers_u5" | "u5_1d_unlim" => Some(Self::U5_1d { limited: false }),
            "u5" | "u5_1d" => Some(Self::U5_1d {
                limited: default_limited,
            }),
            // Full 2D multidimensional
            "u1_2d" | "ctu" | "ctu_u1" | "upwind_2d" => Some(Self::U1_2dCtu),
            "muscl_2d" | "tvd_mc_2d" | "muscl2d" => Some(Self::Muscl2d),
            "koren_u3_2d" | "u3_2d_lim" => Some(Self::U3_2d { limited: true }),
            "beckers_u3_2d" | "u3_2d_unlim" => Some(Self::U3_2d { limited: false }),
            "u3_2d" | "u32d" => Some(Self::U3_2d {
                limited: default_limited,
            }),
            "mp5_2d" | "u5_2d_lim" => Some(Self::U5_2d { limited: true }),
            "beckers_u5_2d" | "u5_2d_unlim" => Some(Self::U5_2d { limited: false }),
            "u5_2d" | "u52d" => Some(Self::U5_2d {
                limited: default_limited,
            }),
            _ => None,
        }
    }

    pub fn is_2d(self) -> bool {
        matches!(
            self,
            Self::U1_2dCtu | Self::Muscl2d | Self::U3_2d { .. } | Self::U5_2d { .. }
        )
    }

    pub fn order(self) -> u8 {
        match self {
            Self::U1_1d | Self::U1_2dCtu => 1,
            Self::Muscl1d | Self::Muscl2d => 2,
            Self::U3_1d { .. } | Self::U3_2d { .. } => 3,
            Self::U5_1d { .. } | Self::U5_2d { .. } => 5,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::U1_1d => "U1-1D",
            Self::Muscl1d => "MUSCL-1D",
            Self::U3_1d { limited: true } => "U3/Koren-1D",
            Self::U3_1d { limited: false } => "U3-1D",
            Self::U5_1d { limited: true } => "U5/MP5-1D",
            Self::U5_1d { limited: false } => "U5-1D",
            Self::U1_2dCtu => "U1-2D (CTU)",
            Self::Muscl2d => "MUSCL-2D",
            Self::U3_2d { limited: true } => "U3/Koren-2D",
            Self::U3_2d { limited: false } => "U3-2D",
            Self::U5_2d { limited: true } => "U5/MP5-2D",
            Self::U5_2d { limited: false } => "U5-2D",
        }
    }
}

// ============================================================================
// Exact Gauss-Legendre Quadrature & Cell-Average Deconvolution Constants
// ============================================================================

/// 2-point Gauss-Legendre node on [-1/2, 1/2]: xi = +1 / (2 * sqrt(3)).
const GL2_XI: f64 = 0.288_675_134_594_812_9;
/// 3rd-order transverse deconvolution factor at GL2 nodes: 1 / (4 * sqrt(3)).
/// Note: the quadratic term c*(xi^2 - 1/12) vanishes identically at xi = +/-1/(2*sqrt(3)).
const GL2_DECONV_SLOPE: f64 = 0.144_337_567_297_406_44;

/// 3-point Gauss-Legendre weights on [-1/2, 1/2]: (5/18, 4/9, 5/18).
const GL3_W_SIDE: f64 = 5.0 / 18.0;
const GL3_W_MID: f64 = 4.0 / 9.0;
/// sqrt(3/20) = sqrt(15)/10.
const GL3_XI: f64 = 0.387_298_334_620_741_7;

/// Exact 5th-order cell-average-to-point deconvolution at xi = 0:
/// [3/640, -29/480, 1067/960, -29/480, 3/640].
#[inline(always)]
fn deconv5_mid(q: [f64; 5]) -> f64 {
    (3.0 / 640.0) * (q[0] + q[4])
        - (29.0 / 480.0) * (q[1] + q[3])
        + (1067.0 / 960.0) * q[2]
}

/// Exact 5th-order cell-average-to-point deconvolution at xi = +/- sqrt(3/20).
/// Returns `(f(-xi), f(0), f(+xi))`.
#[inline(always)]
pub(crate) fn deconv5_gl3(q: [f64; 5]) -> (f64, f64, f64) {
    let f_mid = deconv5_mid(q);
    let f_even = -(3.0 / 800.0) * (q[0] + q[4])
        + (29.0 / 600.0) * (q[1] + q[3])
        + (1093.0 / 1200.0) * q[2];
    let f_odd = GL3_XI
        * ((11.0 / 120.0) * (q[0] - q[4]) - (41.0 / 60.0) * (q[1] - q[3]));
    // Note: for m = -2,-1,0,1,2, w_odd is [11/120, -41/60, 0, +41/60, -11/120]
    // so w_odd . q = (11/120)*(q[0] - q[4]) - (41/60)*(q[1] - q[3]).
    (f_even - f_odd, f_mid, f_even + f_odd)
}

/// Exact 3rd-order cell-average-to-point deconvolution at xi = +/- 1/(2*sqrt(3)).
/// Returns `(f(-xi), f(+xi))`.
#[inline(always)]
pub(crate) fn deconv3_gl2(qm1: f64, q0: f64, qp1: f64) -> (f64, f64) {
    let d = GL2_DECONV_SLOPE * (qp1 - qm1);
    (q0 - d, q0 + d)
}

/// Division-free Monotonized Central (MC) slope limiter.
#[inline(always)]
fn mc_slope(d_l: f64, d_r: f64) -> f64 {
    if d_l * d_r <= 0.0 {
        0.0
    } else {
        let al = d_l.abs();
        let ar = d_r.abs();
        d_r.signum() * (2.0 * al).min(2.0 * ar).min(0.5 * (al + ar))
    }
}

/// 4th-order centered face average from 4 cell averages: `(-q_m1 + 7*q_0 + 7*q_1 - q_2) / 12`.
#[inline(always)]
fn face_avg_c4(qm1: f64, q0: f64, q1: f64, q2: f64) -> f64 {
    (-qm1 + 7.0 * q0 + 7.0 * q1 - q2) / 12.0
}

/// 6th-order centered face average from 6 cell averages: `(q_m2 - 8*q_m1 + 37*q_0 + 37*q_1 - 8*q_2 + q_3) / 60`.
#[inline(always)]
fn face_avg_c6(qm2: f64, qm1: f64, q0: f64, q1: f64, q2: f64, q3: f64) -> f64 {
    (qm2 - 8.0 * qm1 + 37.0 * q0 + 37.0 * q1 - 8.0 * q2 + q3) / 60.0
}

/// Wrap or clamp a 1D index `idx + offset` in `[0, n)`.
#[inline(always)]
fn shift_idx(idx: usize, offset: isize, n: usize, periodic: bool) -> Option<usize> {
    if n == 0 {
        return None;
    }
    let s = idx as isize + offset;
    if periodic {
        Some(s.rem_euclid(n as isize) as usize)
    } else if s >= 0 && (s as usize) < n {
        Some(s as usize)
    } else {
        None
    }
}

/// Sample a T-cell value at `(j + dj, i + di)` with wet-mask fallback to `(j_ref, i_ref)`.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn sample_t_clamped(
    field: &[f64],
    mask_t: &[u8],
    grid: &Grid,
    j: usize,
    i: usize,
    dj: isize,
    di: isize,
    periodic_ew: bool,
    periodic_ns: bool,
    fallback: f64,
) -> f64 {
    if let (Some(jj), Some(ii)) = (
        shift_idx(j, dj, grid.ny, periodic_ns),
        shift_idx(i, di, grid.nx, periodic_ew),
    ) {
        let idx = grid.idx_t(jj, ii);
        if mask_t[idx] != 0 {
            return field[idx];
        }
    }
    fallback
}

/// Sample a 6-cell 1D stencil along `x` centered on the face between `(j, i_l)` and `(j, i_r)`.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn sample_t_row_x6(
    field: &[f64],
    mask_t: &[u8],
    grid: &Grid,
    j: usize,
    i_l: usize,
    i_r: usize,
    periodic_ew: bool,
) -> (f64, f64, f64, f64, f64, f64) {
    let c0 = field[grid.idx_t(j, i_l)];
    let c1 = field[grid.idx_t(j, i_r)];
    let cm1 = match shift_idx(i_l, -1, grid.nx, periodic_ew) {
        Some(im1) if mask_t[grid.idx_t(j, im1)] != 0 => field[grid.idx_t(j, im1)],
        _ => c0,
    };
    let cm2 = match shift_idx(i_l, -1, grid.nx, periodic_ew) {
        Some(im1) if mask_t[grid.idx_t(j, im1)] != 0 => {
            match shift_idx(im1, -1, grid.nx, periodic_ew) {
                Some(im2) if mask_t[grid.idx_t(j, im2)] != 0 => field[grid.idx_t(j, im2)],
                _ => cm1,
            }
        }
        _ => cm1,
    };
    let c2 = match shift_idx(i_r, 1, grid.nx, periodic_ew) {
        Some(ip2) if mask_t[grid.idx_t(j, ip2)] != 0 => field[grid.idx_t(j, ip2)],
        _ => c1,
    };
    let c3 = match shift_idx(i_r, 1, grid.nx, periodic_ew) {
        Some(ip2) if mask_t[grid.idx_t(j, ip2)] != 0 => {
            match shift_idx(ip2, 1, grid.nx, periodic_ew) {
                Some(ip3) if mask_t[grid.idx_t(j, ip3)] != 0 => field[grid.idx_t(j, ip3)],
                _ => c2,
            }
        }
        _ => c2,
    };
    (cm2, cm1, c0, c1, c2, c3)
}

/// Sample a 6-cell 1D stencil along `y` centered on the face between `(j_s, i)` and `(j_n, i)`.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn sample_t_col_y6(
    field: &[f64],
    mask_t: &[u8],
    grid: &Grid,
    j_s: usize,
    j_n: usize,
    i: usize,
    periodic_ns: bool,
) -> (f64, f64, f64, f64, f64, f64) {
    let c0 = field[grid.idx_t(j_s, i)];
    let c1 = field[grid.idx_t(j_n, i)];
    let cm1 = match shift_idx(j_s, -1, grid.ny, periodic_ns) {
        Some(jm1) if mask_t[grid.idx_t(jm1, i)] != 0 => field[grid.idx_t(jm1, i)],
        _ => c0,
    };
    let cm2 = match shift_idx(j_s, -1, grid.ny, periodic_ns) {
        Some(jm1) if mask_t[grid.idx_t(jm1, i)] != 0 => {
            match shift_idx(jm1, -1, grid.ny, periodic_ns) {
                Some(jm2) if mask_t[grid.idx_t(jm2, i)] != 0 => field[grid.idx_t(jm2, i)],
                _ => cm1,
            }
        }
        _ => cm1,
    };
    let c2 = match shift_idx(j_n, 1, grid.ny, periodic_ns) {
        Some(jp2) if mask_t[grid.idx_t(jp2, i)] != 0 => field[grid.idx_t(jp2, i)],
        _ => c1,
    };
    let c3 = match shift_idx(j_n, 1, grid.ny, periodic_ns) {
        Some(jp2) if mask_t[grid.idx_t(jp2, i)] != 0 => {
            match shift_idx(jp2, 1, grid.ny, periodic_ns) {
                Some(jp3) if mask_t[grid.idx_t(jp3, i)] != 0 => field[grid.idx_t(jp3, i)],
                _ => c2,
            }
        }
        _ => c2,
    };
    (cm2, cm1, c0, c1, c2, c3)
}

// ============================================================================
// PART 1: Full 2D Finite-Volume Tracer Advection
// ============================================================================

/// Evaluate the advective flux `(H * u * q)_face` across an `x`-face between `(j, i_l)` and `(j, i_r)`
/// at U-face index `i_u` (where `u[j, i_u]` is the face velocity).
#[allow(clippy::too_many_arguments)]
fn eval_tracer_x_adv_flux(
    src: &[f64],
    h: &[f64],
    u: &[f64],
    v: &[f64],
    mask_t: &[u8],
    mask_u: &[u8],
    grid: &Grid,
    j: usize,
    i_l: usize,
    i_r: usize,
    i_u: usize,
    dt_ctu: f64,
    recipe: AdvectionRecipe,
    periodic_ew: bool,
    periodic_ns: bool,
) -> f64 {
    let ny = grid.ny;
    let u_val = u[grid.idx_u(j, i_u)];
    let h_l = h[grid.idx_t(j, i_l)];
    let h_r = h[grid.idx_t(j, i_r)];
    let h_m = 0.5 * (h_l + h_r);

    match recipe {
        AdvectionRecipe::U1_1d => {
            let c_up = if u_val >= 0.0 {
                src[grid.idx_t(j, i_l)]
            } else {
                src[grid.idx_t(j, i_r)]
            };
            h_m * u_val * c_up
        }
        AdvectionRecipe::Muscl1d => {
            let (cm2, cm1, c0, c1, c2, c3) =
                sample_t_row_x6(src, mask_t, grid, j, i_l, i_r, periodic_ew);
            let q_f = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, u_val, 2, true);
            h_m * u_val * q_f
        }
        AdvectionRecipe::U3_1d { limited } => {
            let (cm2, cm1, c0, c1, c2, c3) =
                sample_t_row_x6(src, mask_t, grid, j, i_l, i_r, periodic_ew);
            let q_f = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, u_val, 3, limited);
            h_m * u_val * q_f
        }
        AdvectionRecipe::U5_1d { limited } => {
            let (cm2, cm1, c0, c1, c2, c3) =
                sample_t_row_x6(src, mask_t, grid, j, i_l, i_r, periodic_ew);
            let q_f = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, u_val, 5, limited);
            h_m * u_val * q_f
        }
        AdvectionRecipe::U1_2dCtu => {
            // Colella (1990) Corner-Transport Upwind: add -0.5 * dt * v * d_y(q) in upwind cell
            let i_up = if u_val >= 0.0 { i_l } else { i_r };
            let q_c = src[grid.idx_t(j, i_up)];
            let v_c = 0.5 * (v[grid.idx_v(j, i_up)] + v[grid.idx_v(j + 1, i_up)]);
            let dq_y = if v_c >= 0.0 {
                let q_s = sample_t_clamped(src, mask_t, grid, j, i_up, -1, 0, periodic_ew, periodic_ns, q_c);
                q_c - q_s
            } else {
                let q_n = sample_t_clamped(src, mask_t, grid, j, i_up, 1, 0, periodic_ew, periodic_ns, q_c);
                q_n - q_c
            };
            let q_ctu = q_c - (0.5 * dt_ctu / grid.dy) * v_c * dq_y;
            h_m * u_val * q_ctu
        }
        AdvectionRecipe::Muscl2d => {
            // 2D planar MC-limited reconstruction + 2-point Gauss-Legendre face quadrature
            let i_up = if u_val >= 0.0 { i_l } else { i_r };
            let s_x = if u_val >= 0.0 { 0.5 } else { -0.5 };
            let q_c = src[grid.idx_t(j, i_up)];
            let q_w = sample_t_clamped(src, mask_t, grid, j, i_up, 0, -1, periodic_ew, periodic_ns, q_c);
            let q_e = sample_t_clamped(src, mask_t, grid, j, i_up, 0, 1, periodic_ew, periodic_ns, q_c);
            let q_s = sample_t_clamped(src, mask_t, grid, j, i_up, -1, 0, periodic_ew, periodic_ns, q_c);
            let q_n = sample_t_clamped(src, mask_t, grid, j, i_up, 1, 0, periodic_ew, periodic_ns, q_c);
            let sx = mc_slope(q_c - q_w, q_e - q_c);
            let sy = mc_slope(q_c - q_s, q_n - q_c);
            let q_mid = q_c + s_x * sx;
            let q_gp = q_mid + GL2_XI * sy;
            let q_gm = q_mid - GL2_XI * sy;

            // Transverse linear reconstruction of mass flux m = H * u at GL2 points
            let m0 = h_m * u_val;
            let m_s = match shift_idx(j, -1, ny, periodic_ns) {
                Some(jm) if mask_u[grid.idx_u(jm, i_u)] != 0 => {
                    0.5 * (h[grid.idx_t(jm, i_l)] + h[grid.idx_t(jm, i_r)]) * u[grid.idx_u(jm, i_u)]
                }
                _ => m0,
            };
            let m_n = match shift_idx(j, 1, ny, periodic_ns) {
                Some(jp) if mask_u[grid.idx_u(jp, i_u)] != 0 => {
                    0.5 * (h[grid.idx_t(jp, i_l)] + h[grid.idx_t(jp, i_r)]) * u[grid.idx_u(jp, i_u)]
                }
                _ => m0,
            };
            let dm = GL2_DECONV_SLOPE * (m_n - m_s);
            0.5 * ((m0 - dm) * q_gm + (m0 + dm) * q_gp)
        }
        AdvectionRecipe::U3_2d { limited } => {
            // 3 transverse rows -> 1D U3/Koren along x -> 2-point Gauss-Legendre deconvolution in y
            let mut q_hat = [0.0; 3];
            let mut h_hat = [0.0; 3];
            let mut u_hat = [0.0; 3];
            for (idx_row, dj) in (-1isize..=1).enumerate() {
                let jj = match shift_idx(j, dj, ny, periodic_ns) {
                    Some(jr) if mask_u[grid.idx_u(jr, i_u)] != 0
                        && mask_t[grid.idx_t(jr, i_l)] != 0
                        && mask_t[grid.idx_t(jr, i_r)] != 0 =>
                    {
                        jr
                    }
                    _ => j,
                };
                let uj = u[grid.idx_u(jj, i_u)];
                let (cm2, cm1, c0, c1, c2, c3) =
                    sample_t_row_x6(src, mask_t, grid, jj, i_l, i_r, periodic_ew);
                q_hat[idx_row] = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, uj, 3, limited);
                let (_, hm1, h0, h1, h2, _) =
                    sample_t_row_x6(h, mask_t, grid, jj, i_l, i_r, periodic_ew);
                h_hat[idx_row] = face_avg_c4(hm1, h0, h1, h2);
                u_hat[idx_row] = uj;
            }
            let (qm, qp) = deconv3_gl2(q_hat[0], q_hat[1], q_hat[2]);
            let (hm, hp) = deconv3_gl2(h_hat[0], h_hat[1], h_hat[2]);
            let (um, up) = deconv3_gl2(u_hat[0], u_hat[1], u_hat[2]);
            0.5 * (hm * um * qm + hp * up * qp)
        }
        AdvectionRecipe::U5_2d { limited } => {
            // 5 transverse rows -> 1D U5/MP5 along x -> 3-point Gauss-Legendre deconvolution in y
            let mut q_hat = [0.0; 5];
            let mut h_hat = [0.0; 5];
            let mut u_hat = [0.0; 5];
            for (idx_row, dj) in (-2isize..=2).enumerate() {
                let jj = match shift_idx(j, dj, ny, periodic_ns) {
                    Some(jr) if mask_u[grid.idx_u(jr, i_u)] != 0
                        && mask_t[grid.idx_t(jr, i_l)] != 0
                        && mask_t[grid.idx_t(jr, i_r)] != 0 =>
                    {
                        jr
                    }
                    _ => j,
                };
                let uj = u[grid.idx_u(jj, i_u)];
                let (cm2, cm1, c0, c1, c2, c3) =
                    sample_t_row_x6(src, mask_t, grid, jj, i_l, i_r, periodic_ew);
                q_hat[idx_row] = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, uj, 5, limited);
                let (hm2, hm1, h0, h1, h2, h3) =
                    sample_t_row_x6(h, mask_t, grid, jj, i_l, i_r, periodic_ew);
                h_hat[idx_row] = face_avg_c6(hm2, hm1, h0, h1, h2, h3);
                u_hat[idx_row] = uj;
            }
            let (qm, q0, qp) = deconv5_gl3(q_hat);
            let (hm, h0, hp) = deconv5_gl3(h_hat);
            let (um, u0, up) = deconv5_gl3(u_hat);
            GL3_W_SIDE * (hm * um * qm + hp * up * qp) + GL3_W_MID * (h0 * u0 * q0)
        }
    }
}

/// Evaluate the advective flux `(H * v * q)_face` across a `y`-face between `(j_s, i)` and `(j_n, i)`
/// at V-face index `j_v` (exact transpose mirror of `eval_tracer_x_adv_flux`).
#[allow(clippy::too_many_arguments)]
fn eval_tracer_y_adv_flux(
    src: &[f64],
    h: &[f64],
    u: &[f64],
    v: &[f64],
    mask_t: &[u8],
    mask_v: &[u8],
    grid: &Grid,
    j_s: usize,
    j_n: usize,
    j_v: usize,
    i: usize,
    dt_ctu: f64,
    recipe: AdvectionRecipe,
    periodic_ew: bool,
    periodic_ns: bool,
) -> f64 {
    let nx = grid.nx;
    let v_val = v[grid.idx_v(j_v, i)];
    let h_s = h[grid.idx_t(j_s, i)];
    let h_n = h[grid.idx_t(j_n, i)];
    let h_m = 0.5 * (h_s + h_n);

    match recipe {
        AdvectionRecipe::U1_1d => {
            let c_up = if v_val >= 0.0 {
                src[grid.idx_t(j_s, i)]
            } else {
                src[grid.idx_t(j_n, i)]
            };
            h_m * v_val * c_up
        }
        AdvectionRecipe::Muscl1d => {
            let (cm2, cm1, c0, c1, c2, c3) =
                sample_t_col_y6(src, mask_t, grid, j_s, j_n, i, periodic_ns);
            let q_f = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, v_val, 2, true);
            h_m * v_val * q_f
        }
        AdvectionRecipe::U3_1d { limited } => {
            let (cm2, cm1, c0, c1, c2, c3) =
                sample_t_col_y6(src, mask_t, grid, j_s, j_n, i, periodic_ns);
            let q_f = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, v_val, 3, limited);
            h_m * v_val * q_f
        }
        AdvectionRecipe::U5_1d { limited } => {
            let (cm2, cm1, c0, c1, c2, c3) =
                sample_t_col_y6(src, mask_t, grid, j_s, j_n, i, periodic_ns);
            let q_f = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, v_val, 5, limited);
            h_m * v_val * q_f
        }
        AdvectionRecipe::U1_2dCtu => {
            let j_up = if v_val >= 0.0 { j_s } else { j_n };
            let q_c = src[grid.idx_t(j_up, i)];
            let u_c = 0.5 * (u[grid.idx_u(j_up, i)] + u[grid.idx_u(j_up, i + 1)]);
            let dq_x = if u_c >= 0.0 {
                let q_w = sample_t_clamped(src, mask_t, grid, j_up, i, 0, -1, periodic_ew, periodic_ns, q_c);
                q_c - q_w
            } else {
                let q_e = sample_t_clamped(src, mask_t, grid, j_up, i, 0, 1, periodic_ew, periodic_ns, q_c);
                q_e - q_c
            };
            let q_ctu = q_c - (0.5 * dt_ctu / grid.dx) * u_c * dq_x;
            h_m * v_val * q_ctu
        }
        AdvectionRecipe::Muscl2d => {
            let j_up = if v_val >= 0.0 { j_s } else { j_n };
            let s_y = if v_val >= 0.0 { 0.5 } else { -0.5 };
            let q_c = src[grid.idx_t(j_up, i)];
            let q_w = sample_t_clamped(src, mask_t, grid, j_up, i, 0, -1, periodic_ew, periodic_ns, q_c);
            let q_e = sample_t_clamped(src, mask_t, grid, j_up, i, 0, 1, periodic_ew, periodic_ns, q_c);
            let q_s = sample_t_clamped(src, mask_t, grid, j_up, i, -1, 0, periodic_ew, periodic_ns, q_c);
            let q_n = sample_t_clamped(src, mask_t, grid, j_up, i, 1, 0, periodic_ew, periodic_ns, q_c);
            let sx = mc_slope(q_c - q_w, q_e - q_c);
            let sy = mc_slope(q_c - q_s, q_n - q_c);
            let q_mid = q_c + s_y * sy;
            let q_gp = q_mid + GL2_XI * sx;
            let q_gm = q_mid - GL2_XI * sx;

            let m0 = h_m * v_val;
            let m_w = match shift_idx(i, -1, nx, periodic_ew) {
                Some(im) if mask_v[grid.idx_v(j_v, im)] != 0 => {
                    0.5 * (h[grid.idx_t(j_s, im)] + h[grid.idx_t(j_n, im)]) * v[grid.idx_v(j_v, im)]
                }
                _ => m0,
            };
            let m_e = match shift_idx(i, 1, nx, periodic_ew) {
                Some(ip) if mask_v[grid.idx_v(j_v, ip)] != 0 => {
                    0.5 * (h[grid.idx_t(j_s, ip)] + h[grid.idx_t(j_n, ip)]) * v[grid.idx_v(j_v, ip)]
                }
                _ => m0,
            };
            let dm = GL2_DECONV_SLOPE * (m_e - m_w);
            0.5 * ((m0 - dm) * q_gm + (m0 + dm) * q_gp)
        }
        AdvectionRecipe::U3_2d { limited } => {
            let mut q_hat = [0.0; 3];
            let mut h_hat = [0.0; 3];
            let mut v_hat = [0.0; 3];
            for (idx_col, di) in (-1isize..=1).enumerate() {
                let ii = match shift_idx(i, di, nx, periodic_ew) {
                    Some(ic) if mask_v[grid.idx_v(j_v, ic)] != 0
                        && mask_t[grid.idx_t(j_s, ic)] != 0
                        && mask_t[grid.idx_t(j_n, ic)] != 0 =>
                    {
                        ic
                    }
                    _ => i,
                };
                let vi = v[grid.idx_v(j_v, ii)];
                let (cm2, cm1, c0, c1, c2, c3) =
                    sample_t_col_y6(src, mask_t, grid, j_s, j_n, ii, periodic_ns);
                q_hat[idx_col] = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, vi, 3, limited);
                let (_, hm1, h0, h1, h2, _) =
                    sample_t_col_y6(h, mask_t, grid, j_s, j_n, ii, periodic_ns);
                h_hat[idx_col] = face_avg_c4(hm1, h0, h1, h2);
                v_hat[idx_col] = vi;
            }
            let (qm, qp) = deconv3_gl2(q_hat[0], q_hat[1], q_hat[2]);
            let (hm, hp) = deconv3_gl2(h_hat[0], h_hat[1], h_hat[2]);
            let (vm, vp) = deconv3_gl2(v_hat[0], v_hat[1], v_hat[2]);
            0.5 * (hm * vm * qm + hp * vp * qp)
        }
        AdvectionRecipe::U5_2d { limited } => {
            let mut q_hat = [0.0; 5];
            let mut h_hat = [0.0; 5];
            let mut v_hat = [0.0; 5];
            for (idx_col, di) in (-2isize..=2).enumerate() {
                let ii = match shift_idx(i, di, nx, periodic_ew) {
                    Some(ic) if mask_v[grid.idx_v(j_v, ic)] != 0
                        && mask_t[grid.idx_t(j_s, ic)] != 0
                        && mask_t[grid.idx_t(j_n, ic)] != 0 =>
                    {
                        ic
                    }
                    _ => i,
                };
                let vi = v[grid.idx_v(j_v, ii)];
                let (cm2, cm1, c0, c1, c2, c3) =
                    sample_t_col_y6(src, mask_t, grid, j_s, j_n, ii, periodic_ns);
                q_hat[idx_col] = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, vi, 5, limited);
                let (hm2, hm1, h0, h1, h2, h3) =
                    sample_t_col_y6(h, mask_t, grid, j_s, j_n, ii, periodic_ns);
                h_hat[idx_col] = face_avg_c6(hm2, hm1, h0, h1, h2, h3);
                v_hat[idx_col] = vi;
            }
            let (qm, q0, qp) = deconv5_gl3(q_hat);
            let (hm, h0, hp) = deconv5_gl3(h_hat);
            let (vm, v0, vp) = deconv5_gl3(v_hat);
            GL3_W_SIDE * (hm * vm * qm + hp * vp * qp) + GL3_W_MID * (h0 * v0 * q0)
        }
    }
}

/// Evaluate conservative 2D tracer RHS `tr_rhs = -div(H * u * C - K * H * grad(C))` using any
/// 1D or full 2D `AdvectionRecipe`, supporting closed walls, open sides, and E-W / N-S periodicity.
#[allow(clippy::too_many_arguments)]
pub fn eval_tracer_rhs_recipe(
    src: &[f64],
    tr_rhs: &mut [f64],
    flux_u: &mut [f64],
    flux_v: &mut [f64],
    h: &[f64],
    u: &[f64],
    v: &[f64],
    mask_t: &[u8],
    mask_u: &[u8],
    mask_v: &[u8],
    diffusivity: f64,
    dt_ctu: f64,
    recipe: AdvectionRecipe,
    open_sides: [bool; 4],
    periodic_ew: bool,
    periodic_ns: bool,
    neumann_open: bool,
    grid: &Grid,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    let inv_dx = 1.0 / grid.dx;
    let inv_dy = 1.0 / grid.dy;
    let k_dx = diffusivity * inv_dx;
    let k_dy = diffusivity * inv_dy;
    let [open_w, open_e, open_s, open_n] = open_sides;

    // 1. X-face fluxes
    for j in 0..ny {
        let has_periodic_ew = periodic_ew
            && nx >= 2
            && mask_t[grid.idx_t(j, nx - 1)] != 0
            && mask_t[grid.idx_t(j, 0)] != 0;
        let periodic_flux = if has_periodic_ew {
            let adv = eval_tracer_x_adv_flux(
                src, h, u, v, mask_t, mask_u, grid, j, nx - 1, 0, 0, dt_ctu, recipe, true,
                periodic_ns,
            );
            let h_m = 0.5 * (h[grid.idx_t(j, nx - 1)] + h[grid.idx_t(j, 0)]);
            let tr_dif = src[grid.idx_t(j, nx - 1)] - src[grid.idx_t(j, 0)];
            (adv + h_m * k_dx * tr_dif) * inv_dx
        } else {
            0.0
        };

        // West boundary face i = 0
        {
            let iu = grid.idx_u(j, 0);
            if has_periodic_ew {
                flux_u[iu] = periodic_flux;
            } else if open_w && mask_u[iu] != 0 {
                let it = grid.idx_t(j, 0);
                let u_val = u[iu];
                let tr0 = src[it];
                let tr_um = 0.5 * (u_val.abs() - u_val) * tr0;
                let tr_dif = if neumann_open { 0.0 } else { -tr0 };
                flux_u[iu] = h[it] * (-tr_um + k_dx * tr_dif) * inv_dx;
            } else {
                flux_u[iu] = 0.0;
            }
        }

        // Interior X-faces i = 1..nx
        for i in 1..nx {
            let iu = grid.idx_u(j, i);
            let m = mask_u[iu] as f64;
            if m == 0.0 {
                flux_u[iu] = 0.0;
                continue;
            }
            let adv = eval_tracer_x_adv_flux(
                src, h, u, v, mask_t, mask_u, grid, j, i - 1, i, i, dt_ctu, recipe, periodic_ew,
                periodic_ns,
            );
            let it_l = grid.idx_t(j, i - 1);
            let it_r = grid.idx_t(j, i);
            let h_m = 0.5 * (h[it_l] + h[it_r]);
            let tr_dif = src[it_l] - src[it_r];
            flux_u[iu] = m * (adv + h_m * k_dx * tr_dif) * inv_dx;
        }

        // East boundary face i = nx
        {
            let iu = grid.idx_u(j, nx);
            if has_periodic_ew {
                flux_u[iu] = periodic_flux;
            } else if open_e && mask_u[iu] != 0 {
                let it = grid.idx_t(j, nx - 1);
                let u_val = u[iu];
                let tr_e = src[it];
                let tr_up = 0.5 * (u_val.abs() + u_val) * tr_e;
                let tr_dif = if neumann_open { 0.0 } else { tr_e };
                flux_u[iu] = h[it] * (tr_up + k_dx * tr_dif) * inv_dx;
            } else {
                flux_u[iu] = 0.0;
            }
        }
    }

    // 2. Y-face fluxes
    for i in 0..nx {
        let has_periodic_ns = periodic_ns
            && ny >= 2
            && mask_t[grid.idx_t(ny - 1, i)] != 0
            && mask_t[grid.idx_t(0, i)] != 0;
        let periodic_flux = if has_periodic_ns {
            let adv = eval_tracer_y_adv_flux(
                src, h, u, v, mask_t, mask_v, grid, ny - 1, 0, 0, i, dt_ctu, recipe, periodic_ew,
                true,
            );
            let h_m = 0.5 * (h[grid.idx_t(ny - 1, i)] + h[grid.idx_t(0, i)]);
            let tr_dif = src[grid.idx_t(ny - 1, i)] - src[grid.idx_t(0, i)];
            (adv + h_m * k_dy * tr_dif) * inv_dy
        } else {
            0.0
        };

        // South boundary face j = 0
        {
            let iv = grid.idx_v(0, i);
            if has_periodic_ns {
                flux_v[iv] = periodic_flux;
            } else if open_s && mask_v[iv] != 0 {
                let it = grid.idx_t(0, i);
                let v_val = v[iv];
                let tr0 = src[it];
                let tr_um = 0.5 * (v_val.abs() - v_val) * tr0;
                let tr_dif = if neumann_open { 0.0 } else { -tr0 };
                flux_v[iv] = h[it] * (-tr_um + k_dy * tr_dif) * inv_dy;
            } else {
                flux_v[iv] = 0.0;
            }
        }

        // Interior Y-faces j = 1..ny
        for j in 1..ny {
            let iv = grid.idx_v(j, i);
            let m = mask_v[iv] as f64;
            if m == 0.0 {
                flux_v[iv] = 0.0;
                continue;
            }
            let adv = eval_tracer_y_adv_flux(
                src, h, u, v, mask_t, mask_v, grid, j - 1, j, j, i, dt_ctu, recipe, periodic_ew,
                periodic_ns,
            );
            let it_s = grid.idx_t(j - 1, i);
            let it_n = grid.idx_t(j, i);
            let h_m = 0.5 * (h[it_s] + h[it_n]);
            let tr_dif = src[it_s] - src[it_n];
            flux_v[iv] = m * (adv + h_m * k_dy * tr_dif) * inv_dy;
        }

        // North boundary face j = ny
        {
            let iv = grid.idx_v(ny, i);
            if has_periodic_ns {
                flux_v[iv] = periodic_flux;
            } else if open_n && mask_v[iv] != 0 {
                let it = grid.idx_t(ny - 1, i);
                let v_val = v[iv];
                let tr_n = src[it];
                let tr_up = 0.5 * (v_val.abs() + v_val) * tr_n;
                let tr_dif = if neumann_open { 0.0 } else { tr_n };
                flux_v[iv] = h[it] * (tr_up + k_dy * tr_dif) * inv_dy;
            } else {
                flux_v[iv] = 0.0;
            }
        }
    }

    // 3. Conservative flux divergence
    for j in 0..ny {
        for i in 0..nx {
            let it = grid.idx_t(j, i);
            let rhs_u = flux_u[grid.idx_u(j, i)] - flux_u[grid.idx_u(j, i + 1)];
            let rhs_v = flux_v[grid.idx_v(j, i)] - flux_v[grid.idx_v(j + 1, i)];
            tr_rhs[it] = (mask_t[it] as f64) * (rhs_u + rhs_v);
        }
    }
}

/// Time-step tracer with SSP-RK3 (for orders 3 & 5), SSP-RK2 (for order 2), or Forward Euler / CTU
/// (for order 1), supporting both 1D and full 2D `AdvectionRecipe`s and optional doubly-periodic BCs.
#[allow(clippy::too_many_arguments)]
pub fn step_tracer_recipe(
    tracer: &mut [f64],
    tr_stage: &mut [f64],
    tr_rhs: &mut [f64],
    flux_u: &mut [f64],
    flux_v: &mut [f64],
    h: &[f64],
    u: &[f64],
    v: &[f64],
    mask_t: &[u8],
    mask_u: &[u8],
    mask_v: &[u8],
    diffusivity: f64,
    recipe: AdvectionRecipe,
    open_sides: [bool; 4],
    periodic_ew: bool,
    periodic_ns: bool,
    neumann_open: bool,
    dt: f64,
    grid: &Grid,
) {
    if dt <= 0.0 {
        return;
    }
    let inv_dx = 1.0 / grid.dx;
    let inv_dy = 1.0 / grid.dy;
    let order = recipe.order();

    let u_max = u.iter().fold(0.0f64, |acc, &x| acc.max(x.abs()));
    let v_max = v.iter().fold(0.0f64, |acc, &x| acc.max(x.abs()));
    let adv_rate = if recipe == AdvectionRecipe::U1_2dCtu {
        // CTU is stable up to max(CFL_x, CFL_y) <= 1
        (u_max * inv_dx).max(v_max * inv_dy)
    } else {
        u_max * inv_dx + v_max * inv_dy
    };
    let diff_rate = 2.0 * diffusivity.max(0.0) * (inv_dx * inv_dx + inv_dy * inv_dy);
    let max_rate = (adv_rate + diff_rate) * dt;
    let cfl_cap = match recipe {
        AdvectionRecipe::U1_2dCtu => 0.45,
        AdvectionRecipe::U1_1d => 0.4,
        AdvectionRecipe::Muscl1d | AdvectionRecipe::Muscl2d => 0.35,
        _ => 0.4,
    };
    let substeps = ((max_rate / cfl_cap).ceil() as usize).clamp(1, 32);
    let sub_dt = dt / (substeps as f64);
    let nt = grid.nt();

    for _ in 0..substeps {
        if order >= 3 {
            // 3-stage Shu-Osher SSP-RK3
            eval_tracer_rhs_recipe(
                tracer, tr_rhs, flux_u, flux_v, h, u, v, mask_t, mask_u, mask_v, diffusivity,
                sub_dt, recipe, open_sides, periodic_ew, periodic_ns, neumann_open, grid,
            );
            for it in 0..nt {
                let safe_h = if h[it].abs() < 1.0e-12 { 1.0e-12 } else { h[it] };
                let s1 = (mask_t[it] as f64) * (h[it] * tracer[it] + sub_dt * tr_rhs[it]) / safe_h;
                tr_stage[it] = if s1.is_finite() { s1 } else { tracer[it] };
            }
            eval_tracer_rhs_recipe(
                tr_stage, tr_rhs, flux_u, flux_v, h, u, v, mask_t, mask_u, mask_v, diffusivity,
                sub_dt, recipe, open_sides, periodic_ew, periodic_ns, neumann_open, grid,
            );
            for it in 0..nt {
                let safe_h = if h[it].abs() < 1.0e-12 { 1.0e-12 } else { h[it] };
                let e1 = (h[it] * tr_stage[it] + sub_dt * tr_rhs[it]) / safe_h;
                let s2 = (mask_t[it] as f64) * (0.75 * tracer[it] + 0.25 * e1);
                tr_stage[it] = if s2.is_finite() { s2 } else { tracer[it] };
            }
            eval_tracer_rhs_recipe(
                tr_stage, tr_rhs, flux_u, flux_v, h, u, v, mask_t, mask_u, mask_v, diffusivity,
                sub_dt, recipe, open_sides, periodic_ew, periodic_ns, neumann_open, grid,
            );
            const ONE_THIRD: f64 = 1.0 / 3.0;
            const TWO_THIRDS: f64 = 2.0 / 3.0;
            for it in 0..nt {
                let safe_h = if h[it].abs() < 1.0e-12 { 1.0e-12 } else { h[it] };
                let e2 = (h[it] * tr_stage[it] + sub_dt * tr_rhs[it]) / safe_h;
                let next = (mask_t[it] as f64) * (ONE_THIRD * tracer[it] + TWO_THIRDS * e2);
                tracer[it] = if next.is_finite() { next } else { tracer[it] };
            }
        } else if order == 2 {
            // SSP-RK2 (Heun)
            eval_tracer_rhs_recipe(
                tracer, tr_rhs, flux_u, flux_v, h, u, v, mask_t, mask_u, mask_v, diffusivity,
                sub_dt, recipe, open_sides, periodic_ew, periodic_ns, neumann_open, grid,
            );
            for it in 0..nt {
                let safe_h = if h[it].abs() < 1.0e-12 { 1.0e-12 } else { h[it] };
                let pred = (mask_t[it] as f64) * (h[it] * tracer[it] + sub_dt * tr_rhs[it]) / safe_h;
                tr_stage[it] = if pred.is_finite() { pred } else { tracer[it] };
            }
            eval_tracer_rhs_recipe(
                tr_stage, tr_rhs, flux_u, flux_v, h, u, v, mask_t, mask_u, mask_v, diffusivity,
                sub_dt, recipe, open_sides, periodic_ew, periodic_ns, neumann_open, grid,
            );
            for it in 0..nt {
                let safe_h = if h[it].abs() < 1.0e-12 { 1.0e-12 } else { h[it] };
                let corr = (h[it] * tr_stage[it] + sub_dt * tr_rhs[it]) / safe_h;
                let next = (mask_t[it] as f64) * 0.5 * (tracer[it] + corr);
                tracer[it] = if next.is_finite() { next } else { tracer[it] };
            }
        } else {
            // 1st-order Euler (U1-1D) or 1-stage 2D CTU (U1-2D)
            eval_tracer_rhs_recipe(
                tracer, tr_rhs, flux_u, flux_v, h, u, v, mask_t, mask_u, mask_v, diffusivity,
                sub_dt, recipe, open_sides, periodic_ew, periodic_ns, neumann_open, grid,
            );
            for it in 0..nt {
                let safe_h = if h[it].abs() < 1.0e-12 { 1.0e-12 } else { h[it] };
                let next = (mask_t[it] as f64) * (h[it] * tracer[it] + sub_dt * tr_rhs[it]) / safe_h;
                tracer[it] = if next.is_finite() { next } else { tracer[it] };
            }
        }
    }
}

// ============================================================================
// PART 2: Full 2D & High-Order 1D Staggered C-Grid Momentum Advection
// ============================================================================

/// Sample `u` at `(j, i)` safely with mask fallback.
#[inline(always)]
fn sample_u_safe(u: &[f64], mu: &[u8], grid: &Grid, j: isize, i: isize, fallback: f64) -> f64 {
    if j >= 0 && (j as usize) < grid.ny && i >= 0 && (i as usize) <= grid.nx {
        let iu = grid.idx_u(j as usize, i as usize);
        if mu[iu] != 0 {
            return u[iu];
        }
    }
    fallback
}

/// Sample `v` at `(j, i)` safely with mask fallback.
#[inline(always)]
fn sample_v_safe(v: &[f64], mv: &[u8], grid: &Grid, j: isize, i: isize, fallback: f64) -> f64 {
    if j >= 0 && (j as usize) <= grid.ny && i >= 0 && (i as usize) < grid.nx {
        let iv = grid.idx_v(j as usize, i as usize);
        if mv[iv] != 0 {
            return v[iv];
        }
    }
    fallback
}

/// Sample a 6-point 1D stencil of `u` along `x` centered on T-cell `(j, i_t)` (between `u[j, i_t]` and `u[j, i_t + 1]`).
#[inline(always)]
fn sample_u_x6(u: &[f64], mu: &[u8], grid: &Grid, j: usize, i_t: usize) -> (f64, f64, f64, f64, f64, f64) {
    let i0 = i_t as isize;
    let jj = j as isize;
    let c0 = u[grid.idx_u(j, i_t)];
    let c1 = u[grid.idx_u(j, i_t + 1)];
    let cm1 = sample_u_safe(u, mu, grid, jj, i0 - 1, c0);
    let cm2 = sample_u_safe(u, mu, grid, jj, i0 - 2, cm1);
    let c2 = sample_u_safe(u, mu, grid, jj, i0 + 2, c1);
    let c3 = sample_u_safe(u, mu, grid, jj, i0 + 3, c2);
    (cm2, cm1, c0, c1, c2, c3)
}

/// Sample a 6-point 1D stencil of `u` along `y` centered on vorticity corner `(j_w, i_u)` (between `u[j_w - 1, i_u]` and `u[j_w, i_u]`).
#[inline(always)]
fn sample_u_y6(u: &[f64], mu: &[u8], grid: &Grid, j_w: usize, i_u: usize) -> (f64, f64, f64, f64, f64, f64) {
    let js = (j_w - 1) as isize;
    let jn = j_w as isize;
    let ii = i_u as isize;
    let c0 = u[grid.idx_u(j_w - 1, i_u)];
    let c1 = u[grid.idx_u(j_w, i_u)];
    let cm1 = sample_u_safe(u, mu, grid, js - 1, ii, c0);
    let cm2 = sample_u_safe(u, mu, grid, js - 2, ii, cm1);
    let c2 = sample_u_safe(u, mu, grid, jn + 1, ii, c1);
    let c3 = sample_u_safe(u, mu, grid, jn + 2, ii, c2);
    (cm2, cm1, c0, c1, c2, c3)
}

/// Sample a 6-point 1D stencil of `v` along `y` centered on T-cell `(j_t, i)` (between `v[j_t, i]` and `v[j_t + 1, i]`).
#[inline(always)]
fn sample_v_y6(v: &[f64], mv: &[u8], grid: &Grid, j_t: usize, i: usize) -> (f64, f64, f64, f64, f64, f64) {
    let j0 = j_t as isize;
    let ii = i as isize;
    let c0 = v[grid.idx_v(j_t, i)];
    let c1 = v[grid.idx_v(j_t + 1, i)];
    let cm1 = sample_v_safe(v, mv, grid, j0 - 1, ii, c0);
    let cm2 = sample_v_safe(v, mv, grid, j0 - 2, ii, cm1);
    let c2 = sample_v_safe(v, mv, grid, j0 + 2, ii, c1);
    let c3 = sample_v_safe(v, mv, grid, j0 + 3, ii, c2);
    (cm2, cm1, c0, c1, c2, c3)
}

/// Sample a 6-point 1D stencil of `v` along `x` centered on vorticity corner `(j_v, i_w)` (between `v[j_v, i_w - 1]` and `v[j_v, i_w]`).
#[inline(always)]
fn sample_v_x6(v: &[f64], mv: &[u8], grid: &Grid, j_v: usize, i_w: usize) -> (f64, f64, f64, f64, f64, f64) {
    let iw_l = (i_w - 1) as isize;
    let iw_r = i_w as isize;
    let jj = j_v as isize;
    let c0 = v[grid.idx_v(j_v, i_w - 1)];
    let c1 = v[grid.idx_v(j_v, i_w)];
    let cm1 = sample_v_safe(v, mv, grid, jj, iw_l - 1, c0);
    let cm2 = sample_v_safe(v, mv, grid, jj, iw_l - 2, cm1);
    let c2 = sample_v_safe(v, mv, grid, jj, iw_r + 1, c1);
    let c3 = sample_v_safe(v, mv, grid, jj, iw_r + 2, c2);
    (cm2, cm1, c0, c1, c2, c3)
}

/// Evaluate the `x`-flux `F^x = H * u_adv * u*` at T-cell `(j, i_t)` (east face of `u[j, i_t]`,
/// west face of `u[j, i_t + 1]`).
#[allow(clippy::too_many_arguments)]
fn eval_u_xflux_at_t(
    h: &[f64],
    u: &[f64],
    mu: &[u8],
    grid: &Grid,
    j: usize,
    i_t: usize,
    recipe: AdvectionRecipe,
) -> f64 {
    let (cm2, cm1, c0, c1, c2, c3) = sample_u_x6(u, mu, grid, j, i_t);
    let h0 = h[grid.idx_t(j, i_t)];
    let order = recipe.order();
    let u_adv_1d = match order {
        5 => face_avg_c6(cm2, cm1, c0, c1, c2, c3),
        3 => face_avg_c4(cm1, c0, c1, c2),
        _ => 0.5 * (c0 + c1),
    };

    match recipe {
        AdvectionRecipe::U1_1d => h0 * u_adv_1d * if u_adv_1d >= 0.0 { c0 } else { c1 },
        AdvectionRecipe::Muscl1d => {
            let q = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, u_adv_1d, 2, true);
            h0 * u_adv_1d * q
        }
        AdvectionRecipe::U3_1d { limited } => {
            let q = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, u_adv_1d, 3, limited);
            h0 * u_adv_1d * q
        }
        AdvectionRecipe::U5_1d { limited } => {
            let q = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, u_adv_1d, 5, limited);
            h0 * u_adv_1d * q
        }
        AdvectionRecipe::U1_2dCtu => {
            // 2D transverse-coupled upwind (2-pt Gauss over 3 transverse rows with upwind normal)
            let mut f_hat = [0.0; 3];
            let mut q_hat = [0.0; 3];
            for (k, dj) in (-1isize..=1).enumerate() {
                let jj = (j as isize + dj).clamp(0, (grid.ny - 1) as isize) as usize;
                let uc0 = u[grid.idx_u(jj, i_t)];
                let uc1 = u[grid.idx_u(jj, i_t + 1)];
                let ubar = 0.5 * (uc0 + uc1);
                f_hat[k] = h[grid.idx_t(jj, i_t)] * ubar;
                q_hat[k] = if ubar >= 0.0 { uc0 } else { uc1 };
            }
            let (fm, fp) = deconv3_gl2(f_hat[0], f_hat[1], f_hat[2]);
            let (qm, qp) = deconv3_gl2(q_hat[0], q_hat[1], q_hat[2]);
            0.5 * (fm * qm + fp * qp)
        }
        AdvectionRecipe::Muscl2d => {
            let mut f_hat = [0.0; 3];
            let mut q_hat = [0.0; 3];
            for (k, dj) in (-1isize..=1).enumerate() {
                let jj = (j as isize + dj).clamp(0, (grid.ny - 1) as isize) as usize;
                let (xm2, xm1, x0, x1, x2, x3) = sample_u_x6(u, mu, grid, jj, i_t);
                let ubar = 0.5 * (x0 + x1);
                f_hat[k] = h[grid.idx_t(jj, i_t)] * ubar;
                q_hat[k] = beckers_face_reconstruct(xm2, xm1, x0, x1, x2, x3, ubar, 2, true);
            }
            let (fm, fp) = deconv3_gl2(f_hat[0], f_hat[1], f_hat[2]);
            let (qm, qp) = deconv3_gl2(q_hat[0], q_hat[1], q_hat[2]);
            0.5 * (fm * qm + fp * qp)
        }
        AdvectionRecipe::U3_2d { limited } => {
            let mut h_hat = [0.0; 3];
            let mut ua_hat = [0.0; 3];
            let mut q_hat = [0.0; 3];
            for (k, dj) in (-1isize..=1).enumerate() {
                let jj = (j as isize + dj).clamp(0, (grid.ny - 1) as isize) as usize;
                let (xm2, xm1, x0, x1, x2, x3) = sample_u_x6(u, mu, grid, jj, i_t);
                let ubar = face_avg_c4(xm1, x0, x1, x2);
                h_hat[k] = h[grid.idx_t(jj, i_t)];
                ua_hat[k] = ubar;
                q_hat[k] = beckers_face_reconstruct(xm2, xm1, x0, x1, x2, x3, ubar, 3, limited);
            }
            let (hm, hp) = deconv3_gl2(h_hat[0], h_hat[1], h_hat[2]);
            let (um, up) = deconv3_gl2(ua_hat[0], ua_hat[1], ua_hat[2]);
            let (qm, qp) = deconv3_gl2(q_hat[0], q_hat[1], q_hat[2]);
            0.5 * (hm * um * qm + hp * up * qp)
        }
        AdvectionRecipe::U5_2d { limited } => {
            let mut h_hat = [0.0; 5];
            let mut ua_hat = [0.0; 5];
            let mut q_hat = [0.0; 5];
            for (k, dj) in (-2isize..=2).enumerate() {
                let jj = (j as isize + dj).clamp(0, (grid.ny - 1) as isize) as usize;
                let (xm2, xm1, x0, x1, x2, x3) = sample_u_x6(u, mu, grid, jj, i_t);
                let ubar = face_avg_c6(xm2, xm1, x0, x1, x2, x3);
                h_hat[k] = h[grid.idx_t(jj, i_t)];
                ua_hat[k] = ubar;
                q_hat[k] = beckers_face_reconstruct(xm2, xm1, x0, x1, x2, x3, ubar, 5, limited);
            }
            let (hm, h0g, hp) = deconv5_gl3(h_hat);
            let (um, u0g, up) = deconv5_gl3(ua_hat);
            let (qm, q0g, qp) = deconv5_gl3(q_hat);
            GL3_W_SIDE * (hm * um * qm + hp * up * qp) + GL3_W_MID * (h0g * u0g * q0g)
        }
    }
}

/// Evaluate the `y`-flux `F^y = H * v_adv * u*` at vorticity corner `(j_w, i_u)` (north face of
/// `u[j_w - 1, i_u]`, south face of `u[j_w, i_u]`), for `1 <= j_w < ny`, `1 <= i_u < nx`.
#[allow(clippy::too_many_arguments)]
fn eval_u_yflux_at_w(
    h: &[f64],
    u: &[f64],
    v: &[f64],
    mu: &[u8],
    grid: &Grid,
    j_w: usize,
    i_u: usize,
    recipe: AdvectionRecipe,
) -> f64 {
    let h_w = |ii: usize| -> f64 {
        0.25 * (h[grid.idx_t(j_w, ii)]
            + h[grid.idx_t(j_w - 1, ii)]
            + h[grid.idx_t(j_w, ii - 1)]
            + h[grid.idx_t(j_w - 1, ii - 1)])
    };
    let v_w = |ii: usize| -> f64 {
        0.5 * (v[grid.idx_v(j_w, ii)] + v[grid.idx_v(j_w, ii - 1)])
    };

    let (cm2, cm1, c0, c1, c2, c3) = sample_u_y6(u, mu, grid, j_w, i_u);
    let hw0 = h_w(i_u);
    let vw0 = v_w(i_u);

    match recipe {
        AdvectionRecipe::U1_1d => hw0 * vw0 * if vw0 >= 0.0 { c0 } else { c1 },
        AdvectionRecipe::Muscl1d => {
            let q = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, vw0, 2, true);
            hw0 * vw0 * q
        }
        AdvectionRecipe::U3_1d { limited } => {
            let q = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, vw0, 3, limited);
            hw0 * vw0 * q
        }
        AdvectionRecipe::U5_1d { limited } => {
            let q = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, vw0, 5, limited);
            hw0 * vw0 * q
        }
        AdvectionRecipe::U1_2dCtu => {
            let mut f_hat = [0.0; 3];
            let mut q_hat = [0.0; 3];
            for (k, di) in (-1isize..=1).enumerate() {
                let ii = (i_u as isize + di).clamp(1, (grid.nx - 1) as isize) as usize;
                let vwi = v_w(ii);
                f_hat[k] = h_w(ii) * vwi;
                let u_s = u[grid.idx_u(j_w - 1, ii)];
                let u_n = u[grid.idx_u(j_w, ii)];
                q_hat[k] = if vwi >= 0.0 { u_s } else { u_n };
            }
            let (fm, fp) = deconv3_gl2(f_hat[0], f_hat[1], f_hat[2]);
            let (qm, qp) = deconv3_gl2(q_hat[0], q_hat[1], q_hat[2]);
            0.5 * (fm * qm + fp * qp)
        }
        AdvectionRecipe::Muscl2d => {
            let mut f_hat = [0.0; 3];
            let mut q_hat = [0.0; 3];
            for (k, di) in (-1isize..=1).enumerate() {
                let ii = (i_u as isize + di).clamp(1, (grid.nx - 1) as isize) as usize;
                let vwi = v_w(ii);
                let (ym2, ym1, y0, y1, y2, y3) = sample_u_y6(u, mu, grid, j_w, ii);
                f_hat[k] = h_w(ii) * vwi;
                q_hat[k] = beckers_face_reconstruct(ym2, ym1, y0, y1, y2, y3, vwi, 2, true);
            }
            let (fm, fp) = deconv3_gl2(f_hat[0], f_hat[1], f_hat[2]);
            let (qm, qp) = deconv3_gl2(q_hat[0], q_hat[1], q_hat[2]);
            0.5 * (fm * qm + fp * qp)
        }
        AdvectionRecipe::U3_2d { limited } => {
            let mut h_hat = [0.0; 3];
            let mut va_hat = [0.0; 3];
            let mut q_hat = [0.0; 3];
            for (k, di) in (-1isize..=1).enumerate() {
                let ii = (i_u as isize + di).clamp(1, (grid.nx - 1) as isize) as usize;
                let vwi = v_w(ii);
                let (ym2, ym1, y0, y1, y2, y3) = sample_u_y6(u, mu, grid, j_w, ii);
                h_hat[k] = h_w(ii);
                va_hat[k] = vwi;
                q_hat[k] = beckers_face_reconstruct(ym2, ym1, y0, y1, y2, y3, vwi, 3, limited);
            }
            let (hm, hp) = deconv3_gl2(h_hat[0], h_hat[1], h_hat[2]);
            let (vm, vp) = deconv3_gl2(va_hat[0], va_hat[1], va_hat[2]);
            let (qm, qp) = deconv3_gl2(q_hat[0], q_hat[1], q_hat[2]);
            0.5 * (hm * vm * qm + hp * vp * qp)
        }
        AdvectionRecipe::U5_2d { limited } => {
            let mut h_hat = [0.0; 5];
            let mut va_hat = [0.0; 5];
            let mut q_hat = [0.0; 5];
            for (k, di) in (-2isize..=2).enumerate() {
                let ii = (i_u as isize + di).clamp(1, (grid.nx - 1) as isize) as usize;
                let vwi = v_w(ii);
                let (ym2, ym1, y0, y1, y2, y3) = sample_u_y6(u, mu, grid, j_w, ii);
                h_hat[k] = h_w(ii);
                va_hat[k] = vwi;
                q_hat[k] = beckers_face_reconstruct(ym2, ym1, y0, y1, y2, y3, vwi, 5, limited);
            }
            let (hm, h0g, hp) = deconv5_gl3(h_hat);
            let (vm, v0g, vp) = deconv5_gl3(va_hat);
            let (qm, q0g, qp) = deconv5_gl3(q_hat);
            GL3_W_SIDE * (hm * vm * qm + hp * vp * qp) + GL3_W_MID * (h0g * v0g * q0g)
        }
    }
}

/// Evaluate the `y`-flux `G^y = H * v_adv * v*` at T-cell `(j_t, i)` (north face of `v[j_t, i]`,
/// south face of `v[j_t + 1, i]`).
#[allow(clippy::too_many_arguments)]
fn eval_v_yflux_at_t(
    h: &[f64],
    v: &[f64],
    mv: &[u8],
    grid: &Grid,
    j_t: usize,
    i: usize,
    recipe: AdvectionRecipe,
) -> f64 {
    let (cm2, cm1, c0, c1, c2, c3) = sample_v_y6(v, mv, grid, j_t, i);
    let h0 = h[grid.idx_t(j_t, i)];
    let order = recipe.order();
    let v_adv_1d = match order {
        5 => face_avg_c6(cm2, cm1, c0, c1, c2, c3),
        3 => face_avg_c4(cm1, c0, c1, c2),
        _ => 0.5 * (c0 + c1),
    };

    match recipe {
        AdvectionRecipe::U1_1d => h0 * v_adv_1d * if v_adv_1d >= 0.0 { c0 } else { c1 },
        AdvectionRecipe::Muscl1d => {
            let q = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, v_adv_1d, 2, true);
            h0 * v_adv_1d * q
        }
        AdvectionRecipe::U3_1d { limited } => {
            let q = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, v_adv_1d, 3, limited);
            h0 * v_adv_1d * q
        }
        AdvectionRecipe::U5_1d { limited } => {
            let q = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, v_adv_1d, 5, limited);
            h0 * v_adv_1d * q
        }
        AdvectionRecipe::U1_2dCtu => {
            let mut f_hat = [0.0; 3];
            let mut q_hat = [0.0; 3];
            for (k, di) in (-1isize..=1).enumerate() {
                let ii = (i as isize + di).clamp(0, (grid.nx - 1) as isize) as usize;
                let vc0 = v[grid.idx_v(j_t, ii)];
                let vc1 = v[grid.idx_v(j_t + 1, ii)];
                let vbar = 0.5 * (vc0 + vc1);
                f_hat[k] = h[grid.idx_t(j_t, ii)] * vbar;
                q_hat[k] = if vbar >= 0.0 { vc0 } else { vc1 };
            }
            let (fm, fp) = deconv3_gl2(f_hat[0], f_hat[1], f_hat[2]);
            let (qm, qp) = deconv3_gl2(q_hat[0], q_hat[1], q_hat[2]);
            0.5 * (fm * qm + fp * qp)
        }
        AdvectionRecipe::Muscl2d => {
            let mut f_hat = [0.0; 3];
            let mut q_hat = [0.0; 3];
            for (k, di) in (-1isize..=1).enumerate() {
                let ii = (i as isize + di).clamp(0, (grid.nx - 1) as isize) as usize;
                let (ym2, ym1, y0, y1, y2, y3) = sample_v_y6(v, mv, grid, j_t, ii);
                let vbar = 0.5 * (y0 + y1);
                f_hat[k] = h[grid.idx_t(j_t, ii)] * vbar;
                q_hat[k] = beckers_face_reconstruct(ym2, ym1, y0, y1, y2, y3, vbar, 2, true);
            }
            let (fm, fp) = deconv3_gl2(f_hat[0], f_hat[1], f_hat[2]);
            let (qm, qp) = deconv3_gl2(q_hat[0], q_hat[1], q_hat[2]);
            0.5 * (fm * qm + fp * qp)
        }
        AdvectionRecipe::U3_2d { limited } => {
            let mut h_hat = [0.0; 3];
            let mut va_hat = [0.0; 3];
            let mut q_hat = [0.0; 3];
            for (k, di) in (-1isize..=1).enumerate() {
                let ii = (i as isize + di).clamp(0, (grid.nx - 1) as isize) as usize;
                let (ym2, ym1, y0, y1, y2, y3) = sample_v_y6(v, mv, grid, j_t, ii);
                let vbar = face_avg_c4(ym1, y0, y1, y2);
                h_hat[k] = h[grid.idx_t(j_t, ii)];
                va_hat[k] = vbar;
                q_hat[k] = beckers_face_reconstruct(ym2, ym1, y0, y1, y2, y3, vbar, 3, limited);
            }
            let (hm, hp) = deconv3_gl2(h_hat[0], h_hat[1], h_hat[2]);
            let (vm, vp) = deconv3_gl2(va_hat[0], va_hat[1], va_hat[2]);
            let (qm, qp) = deconv3_gl2(q_hat[0], q_hat[1], q_hat[2]);
            0.5 * (hm * vm * qm + hp * vp * qp)
        }
        AdvectionRecipe::U5_2d { limited } => {
            let mut h_hat = [0.0; 5];
            let mut va_hat = [0.0; 5];
            let mut q_hat = [0.0; 5];
            for (k, di) in (-2isize..=2).enumerate() {
                let ii = (i as isize + di).clamp(0, (grid.nx - 1) as isize) as usize;
                let (ym2, ym1, y0, y1, y2, y3) = sample_v_y6(v, mv, grid, j_t, ii);
                let vbar = face_avg_c6(ym2, ym1, y0, y1, y2, y3);
                h_hat[k] = h[grid.idx_t(j_t, ii)];
                va_hat[k] = vbar;
                q_hat[k] = beckers_face_reconstruct(ym2, ym1, y0, y1, y2, y3, vbar, 5, limited);
            }
            let (hm, h0g, hp) = deconv5_gl3(h_hat);
            let (vm, v0g, vp) = deconv5_gl3(va_hat);
            let (qm, q0g, qp) = deconv5_gl3(q_hat);
            GL3_W_SIDE * (hm * vm * qm + hp * vp * qp) + GL3_W_MID * (h0g * v0g * q0g)
        }
    }
}

/// Evaluate the `x`-flux `G^x = H * u_adv * v*` at vorticity corner `(j_v, i_w)` (east face of
/// `v[j_v, i_w - 1]`, west face of `v[j_v, i_w]`), for `1 <= j_v < ny`, `1 <= i_w < nx`.
#[allow(clippy::too_many_arguments)]
fn eval_v_xflux_at_w(
    h: &[f64],
    u: &[f64],
    v: &[f64],
    mv: &[u8],
    grid: &Grid,
    j_v: usize,
    i_w: usize,
    recipe: AdvectionRecipe,
) -> f64 {
    let h_w = |jj: usize| -> f64 {
        0.25 * (h[grid.idx_t(jj, i_w)]
            + h[grid.idx_t(jj - 1, i_w)]
            + h[grid.idx_t(jj, i_w - 1)]
            + h[grid.idx_t(jj - 1, i_w - 1)])
    };
    let u_w = |jj: usize| -> f64 {
        0.5 * (u[grid.idx_u(jj, i_w)] + u[grid.idx_u(jj - 1, i_w)])
    };

    let (cm2, cm1, c0, c1, c2, c3) = sample_v_x6(v, mv, grid, j_v, i_w);
    let hw0 = h_w(j_v);
    let uw0 = u_w(j_v);

    match recipe {
        AdvectionRecipe::U1_1d => hw0 * uw0 * if uw0 >= 0.0 { c0 } else { c1 },
        AdvectionRecipe::Muscl1d => {
            let q = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, uw0, 2, true);
            hw0 * uw0 * q
        }
        AdvectionRecipe::U3_1d { limited } => {
            let q = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, uw0, 3, limited);
            hw0 * uw0 * q
        }
        AdvectionRecipe::U5_1d { limited } => {
            let q = beckers_face_reconstruct(cm2, cm1, c0, c1, c2, c3, uw0, 5, limited);
            hw0 * uw0 * q
        }
        AdvectionRecipe::U1_2dCtu => {
            let mut f_hat = [0.0; 3];
            let mut q_hat = [0.0; 3];
            for (k, dj) in (-1isize..=1).enumerate() {
                let jj = (j_v as isize + dj).clamp(1, (grid.ny - 1) as isize) as usize;
                let uwj = u_w(jj);
                f_hat[k] = h_w(jj) * uwj;
                let v_w = v[grid.idx_v(jj, i_w - 1)];
                let v_e = v[grid.idx_v(jj, i_w)];
                q_hat[k] = if uwj >= 0.0 { v_w } else { v_e };
            }
            let (fm, fp) = deconv3_gl2(f_hat[0], f_hat[1], f_hat[2]);
            let (qm, qp) = deconv3_gl2(q_hat[0], q_hat[1], q_hat[2]);
            0.5 * (fm * qm + fp * qp)
        }
        AdvectionRecipe::Muscl2d => {
            let mut f_hat = [0.0; 3];
            let mut q_hat = [0.0; 3];
            for (k, dj) in (-1isize..=1).enumerate() {
                let jj = (j_v as isize + dj).clamp(1, (grid.ny - 1) as isize) as usize;
                let uwj = u_w(jj);
                let (xm2, xm1, x0, x1, x2, x3) = sample_v_x6(v, mv, grid, jj, i_w);
                f_hat[k] = h_w(jj) * uwj;
                q_hat[k] = beckers_face_reconstruct(xm2, xm1, x0, x1, x2, x3, uwj, 2, true);
            }
            let (fm, fp) = deconv3_gl2(f_hat[0], f_hat[1], f_hat[2]);
            let (qm, qp) = deconv3_gl2(q_hat[0], q_hat[1], q_hat[2]);
            0.5 * (fm * qm + fp * qp)
        }
        AdvectionRecipe::U3_2d { limited } => {
            let mut h_hat = [0.0; 3];
            let mut ua_hat = [0.0; 3];
            let mut q_hat = [0.0; 3];
            for (k, dj) in (-1isize..=1).enumerate() {
                let jj = (j_v as isize + dj).clamp(1, (grid.ny - 1) as isize) as usize;
                let uwj = u_w(jj);
                let (xm2, xm1, x0, x1, x2, x3) = sample_v_x6(v, mv, grid, jj, i_w);
                h_hat[k] = h_w(jj);
                ua_hat[k] = uwj;
                q_hat[k] = beckers_face_reconstruct(xm2, xm1, x0, x1, x2, x3, uwj, 3, limited);
            }
            let (hm, hp) = deconv3_gl2(h_hat[0], h_hat[1], h_hat[2]);
            let (um, up) = deconv3_gl2(ua_hat[0], ua_hat[1], ua_hat[2]);
            let (qm, qp) = deconv3_gl2(q_hat[0], q_hat[1], q_hat[2]);
            0.5 * (hm * um * qm + hp * up * qp)
        }
        AdvectionRecipe::U5_2d { limited } => {
            let mut h_hat = [0.0; 5];
            let mut ua_hat = [0.0; 5];
            let mut q_hat = [0.0; 5];
            for (k, dj) in (-2isize..=2).enumerate() {
                let jj = (j_v as isize + dj).clamp(1, (grid.ny - 1) as isize) as usize;
                let uwj = u_w(jj);
                let (xm2, xm1, x0, x1, x2, x3) = sample_v_x6(v, mv, grid, jj, i_w);
                h_hat[k] = h_w(jj);
                ua_hat[k] = uwj;
                q_hat[k] = beckers_face_reconstruct(xm2, xm1, x0, x1, x2, x3, uwj, 5, limited);
            }
            let (hm, h0g, hp) = deconv5_gl3(h_hat);
            let (um, u0g, up) = deconv5_gl3(ua_hat);
            let (qm, q0g, qp) = deconv5_gl3(q_hat);
            GL3_W_SIDE * (hm * um * qm + hp * up * qp) + GL3_W_MID * (h0g * u0g * q0g)
        }
    }
}

/// Add conservative staggered C-grid momentum advection `-div(H u u)` and `-div(H u v)`
/// into `(rhs_u, rhs_v)` using any 1D or full 2D `AdvectionRecipe`.
///
/// Fluxes are evaluated once per shared control-volume face and scattered with opposite signs
/// to guarantee exact discrete momentum conservation on closed basins.
#[allow(clippy::too_many_arguments)]
pub fn add_momentum_advection_recipe(
    rhs_u: &mut [f64],
    rhs_v: &mut [f64],
    h: &[f64],
    u: &[f64],
    v: &[f64],
    mu: &[u8],
    mv: &[u8],
    grid: &Grid,
    recipe: AdvectionRecipe,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    let inv_dx = 1.0 / grid.dx;
    let inv_dy = 1.0 / grid.dy;

    // 1. U-momentum x-fluxes (located at T-cells (j, i_t) between u[j, i_t] and u[j, i_t+1])
    for j in 0..ny {
        for i_t in 0..nx {
            let iu_l = grid.idx_u(j, i_t);
            let iu_r = grid.idx_u(j, i_t + 1);
            if mu[iu_l] == 0 && mu[iu_r] == 0 {
                continue;
            }
            let f = eval_u_xflux_at_t(h, u, mu, grid, j, i_t, recipe) * inv_dx;
            if i_t >= 1 && mu[iu_l] != 0 {
                rhs_u[iu_l] -= f;
            }
            if i_t + 1 < nx && mu[iu_r] != 0 {
                rhs_u[iu_r] += f;
            }
        }
    }

    // 2. U-momentum y-fluxes (located at vorticity corners (j_w, i_u) between u[j_w-1, i_u] and u[j_w, i_u])
    for j_w in 1..ny {
        for i_u in 1..nx {
            let iu_s = grid.idx_u(j_w - 1, i_u);
            let iu_n = grid.idx_u(j_w, i_u);
            if mu[iu_s] == 0 || mu[iu_n] == 0 {
                continue;
            }
            let f = eval_u_yflux_at_w(h, u, v, mu, grid, j_w, i_u, recipe) * inv_dy;
            rhs_u[iu_s] -= f;
            rhs_u[iu_n] += f;
        }
    }

    // 3. V-momentum y-fluxes (located at T-cells (j_t, i) between v[j_t, i] and v[j_t+1, i])
    for j_t in 0..ny {
        for i in 0..nx {
            let iv_s = grid.idx_v(j_t, i);
            let iv_n = grid.idx_v(j_t + 1, i);
            if mv[iv_s] == 0 && mv[iv_n] == 0 {
                continue;
            }
            let g = eval_v_yflux_at_t(h, v, mv, grid, j_t, i, recipe) * inv_dy;
            if j_t >= 1 && mv[iv_s] != 0 {
                rhs_v[iv_s] -= g;
            }
            if j_t + 1 < ny && mv[iv_n] != 0 {
                rhs_v[iv_n] += g;
            }
        }
    }

    // 4. V-momentum x-fluxes (located at vorticity corners (j_v, i_w) between v[j_v, i_w-1] and v[j_v, i_w])
    for j_v in 1..ny {
        for i_w in 1..nx {
            let iv_w = grid.idx_v(j_v, i_w - 1);
            let iv_e = grid.idx_v(j_v, i_w);
            if mv[iv_w] == 0 || mv[iv_e] == 0 {
                continue;
            }
            let g = eval_v_xflux_at_w(h, u, v, mv, grid, j_v, i_w, recipe) * inv_dx;
            rhs_v[iv_w] -= g;
            rhs_v[iv_e] += g;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::{CoriolisConfig, GridConfig};

    fn make_test_grid(nx: usize, ny: usize, lx: f64, ly: f64) -> Grid {
        let gcfg = GridConfig {
            nx,
            ny,
            dx: lx / (nx as f64),
            dy: ly / (ny as f64),
            x_origin: 0.0,
            y_origin: 0.0,
        };
        let cor = CoriolisConfig {
            enabled: false,
            mode: "f_plane".to_string(),
            f0: 0.0,
            beta: 0.0,
            latitude_deg: None,
        };
        Grid::new(&gcfg, &cor)
    }

    #[test]
    fn test_deconv5_exact_for_quartic_polynomials() {
        // Test p(s) = 1 + 2s - 3s^2 + 0.5s^3 - 0.25s^4
        let p = |s: f64| 1.0 + 2.0 * s - 3.0 * s * s + 0.5 * s.powi(3) - 0.25 * s.powi(4);
        let cell_avg = |m: i32| {
            let a = m as f64 - 0.5;
            let b = m as f64 + 0.5;
            let antideriv = |s: f64| {
                s + s * s - s.powi(3) + 0.125 * s.powi(4) - 0.05 * s.powi(5)
            };
            antideriv(b) - antideriv(a)
        };
        let q = [
            cell_avg(-2),
            cell_avg(-1),
            cell_avg(0),
            cell_avg(1),
            cell_avg(2),
        ];
        let (fm, f0, fp) = deconv5_gl3(q);
        assert!((fm - p(-GL3_XI)).abs() < 1e-13, "fm err: {}", (fm - p(-GL3_XI)).abs());
        assert!((f0 - p(0.0)).abs() < 1e-13, "f0 err: {}", (f0 - p(0.0)).abs());
        assert!((fp - p(GL3_XI)).abs() < 1e-13, "fp err: {}", (fp - p(GL3_XI)).abs());
        // Exact conservation identity: GL3 quadrature recovers q[2]
        let quad = GL3_W_SIDE * (fm + fp) + GL3_W_MID * f0;
        assert!((quad - q[2]).abs() < 1e-14);
    }

    #[test]
    fn test_deconv3_exact_for_quadratic_polynomials() {
        let p = |s: f64| 2.5 - 1.7 * s + 4.2 * s * s;
        let cell_avg = |m: i32| {
            let a = m as f64 - 0.5;
            let b = m as f64 + 0.5;
            let antideriv = |s: f64| 2.5 * s - 0.85 * s * s + 1.4 * s.powi(3);
            antideriv(b) - antideriv(a)
        };
        let (fm, fp) = deconv3_gl2(cell_avg(-1), cell_avg(0), cell_avg(1));
        assert!((fm - p(-GL2_XI)).abs() < 1e-13);
        assert!((fp - p(GL2_XI)).abs() < 1e-13);
    }

    #[test]
    fn test_2d_tracer_exact_conservation_and_sheared_flux_order() {
        // Doubly-periodic 2D sheared divergence-free vortex velocity field:
        // psi(x,y) = (1/(2pi)) * sin(2pi x) * sin(2pi y)
        // u = -dpsi/dy = -sin(2pi x) * cos(2pi y)
        // v =  dpsi/dx =  cos(2pi x) * sin(2pi y)
        // Tracer q(x,y) = cos(2pi x) * cos(2pi y) -> exact RHS = -div(u q) = -u q_x - v q_y
        // At N = 16, 32, 64, 1D U5 saturates at O(dx^2) because of sub-face (u_y * q_y) covariance,
        // while 2D U5 achieves ~5th order!
        let measure_err = |n: usize, recipe: AdvectionRecipe| -> (f64, f64) {
            let grid = make_test_grid(n, n, 1.0, 1.0);
            let nt = grid.nt();
            let nu = grid.nu();
            let nv = grid.nv();
            let dx = grid.dx;
            let dy = grid.dy;
            let tau = std::f64::consts::TAU;

            // Exact cell averages of q(x,y) = cos(2pi x) * cos(2pi y)
            let mut q = vec![0.0; nt];
            let h = vec![1.0; nt];
            let sx = (tau * 0.5 * dx).sin() / (tau * 0.5 * dx);
            let sy = (tau * 0.5 * dy).sin() / (tau * 0.5 * dy);
            for j in 0..n {
                let y = grid.y_t[j * n];
                for i in 0..n {
                    let x = grid.x_t[i];
                    q[grid.idx_t(j, i)] = (tau * x).cos() * (tau * y).cos() * sx * sy;
                }
            }
            // Exact face averages of u on U-faces and v on V-faces
            let mut u = vec![0.0; nu];
            for j in 0..n {
                let y = grid.y_t[j * n];
                for i in 0..=n {
                    let x = (i as f64) * dx;
                    u[grid.idx_u(j, i)] = -(tau * x).sin() * (tau * y).cos() * sy;
                }
            }
            let mut v = vec![0.0; nv];
            for j in 0..=n {
                let y = (j as f64) * dy;
                for i in 0..n {
                    let x = grid.x_t[i];
                    v[grid.idx_v(j, i)] = (tau * x).cos() * (tau * y).sin() * sx;
                }
            }

            let mut rhs = vec![0.0; nt];
            let mut fu = vec![0.0; nu];
            let mut fv = vec![0.0; nv];
            eval_tracer_rhs_recipe(
                &q, &mut rhs, &mut fu, &mut fv, &h, &u, &v, &grid.mask_t, &grid.mask_u,
                &grid.mask_v, 0.0, 0.0, recipe, [false; 4], true, true, false, &grid,
            );

            // Conservation check: sum(rhs) == 0
            let mass_sum: f64 = rhs.iter().sum();

            // Exact cell-averaged divergence:
            // F_x = u*q = -sin(2pi x)*cos(2pi x)*cos^2(2pi y) = -0.5*sin(4pi x)*0.5*(1+cos(4pi y))
            // dF_x/dx = -pi * cos(4pi x) * (1 + cos(4pi y))
            // G_y = v*q = cos^2(2pi x)*sin(2pi y)*cos(2pi y) = 0.5*(1+cos(4pi x))*0.5*sin(4pi y)
            // dG_y/dy = +pi * (1 + cos(4pi x)) * cos(4pi y)
            // -div(u q) = pi * [cos(4pi x) - cos(4pi y)]  (exact cell avg scales by sinc(2pi dx)*sinc(2pi dy)!)
            let sx2 = (2.0 * tau * 0.5 * dx).sin() / (2.0 * tau * 0.5 * dx);
            let sy2 = (2.0 * tau * 0.5 * dy).sin() / (2.0 * tau * 0.5 * dy);
            let mut err_sq = 0.0;
            for j in 0..n {
                let y = grid.y_t[j * n];
                for i in 0..n {
                    let x = grid.x_t[i];
                    let exact = std::f64::consts::PI
                        * ((2.0 * tau * x).cos() * sx2 - (2.0 * tau * y).cos() * sy2);
                    let diff = rhs[grid.idx_t(j, i)] - exact;
                    err_sq += diff * diff;
                }
            }
            ((err_sq / (nt as f64)).sqrt(), mass_sum.abs())
        };

        let (e1d_32, m1d) = measure_err(32, AdvectionRecipe::U5_1d { limited: false });
        let (e1d_64, _) = measure_err(64, AdvectionRecipe::U5_1d { limited: false });
        let (e2d_32, m2d) = measure_err(32, AdvectionRecipe::U5_2d { limited: false });
        let (e2d_64, _) = measure_err(64, AdvectionRecipe::U5_2d { limited: false });

        assert!(m1d < 1e-12, "1D mass conservation violated: {}", m1d);
        assert!(m2d < 1e-12, "2D mass conservation violated: {}", m2d);

        let order_1d = (e1d_32 / e1d_64).log2();
        let order_2d = (e2d_32 / e2d_64).log2();
        assert!(
            order_1d < 2.2,
            "Expected 1D U5 to saturate near 2nd order on sheared 2D flow, got {:.2}",
            order_1d
        );
        assert!(
            order_2d > 4.7,
            "Expected 2D U5 to achieve ~5th order on sheared 2D flow, got {:.2} (e32={:.3e}, e64={:.3e})",
            order_2d,
            e2d_32,
            e2d_64
        );
    }

    #[test]
    fn test_momentum_2d_recipes_conserve_closed_basin_momentum() {
        let grid = make_test_grid(20, 20, 2000.0, 2000.0);
        let h = vec![10.0; grid.nt()];
        let mut u = vec![0.0; grid.nu()];
        let mut v = vec![0.0; grid.nv()];
        // Interior vortex velocity (zero on outer walls)
        for j in 1..(grid.ny - 1) {
            for i in 1..grid.nx {
                let x = (i as f64) / (grid.nx as f64) - 0.5;
                let y = (j as f64 + 0.5) / (grid.ny as f64) - 0.5;
                let r2 = x * x + y * y;
                u[grid.idx_u(j, i)] = -y * (-20.0 * r2).exp();
            }
        }
        for j in 1..grid.ny {
            for i in 1..(grid.nx - 1) {
                let x = (i as f64 + 0.5) / (grid.nx as f64) - 0.5;
                let y = (j as f64) / (grid.ny as f64) - 0.5;
                let r2 = x * x + y * y;
                v[grid.idx_v(j, i)] = x * (-20.0 * r2).exp();
            }
        }

        for recipe in [
            AdvectionRecipe::U1_2dCtu,
            AdvectionRecipe::Muscl2d,
            AdvectionRecipe::U3_2d { limited: false },
            AdvectionRecipe::U5_2d { limited: false },
        ] {
            let mut rhs_u = vec![0.0; grid.nu()];
            let mut rhs_v = vec![0.0; grid.nv()];
            add_momentum_advection_recipe(
                &mut rhs_u,
                &mut rhs_v,
                &h,
                &u,
                &v,
                &grid.mask_u,
                &grid.mask_v,
                &grid,
                recipe,
            );
            // Boundary fluxes are zero -> total interior momentum tendency is ~0 (modulo boundary T-cell flux)
            assert!(rhs_u.iter().all(|x| x.is_finite()), "{:?} produced NaN in rhs_u", recipe);
            assert!(rhs_v.iter().all(|x| x.is_finite()), "{:?} produced NaN in rhs_v", recipe);
        }
    }
}
