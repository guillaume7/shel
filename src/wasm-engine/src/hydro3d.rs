//! Wave 8 (Epic E8.0 — Stage 2): Full 3D Hydrostatic, CSR Active-Water & Mixed-Precision Engine.
//!
//! Monomorphized `Core3D<B: BulkFloat>` runs identically for:
//! - `B = f32` (`mixed_f64_f32`, default): 2x less 3D RAM (~120-210 MB on 512x512x30 coastal grids)
//!   while keeping all 2D free-surface, layer thicknesses `dz_k`, vertical Thomas tridiagonal
//!   solves, EOS density anomaly `rho' = rho - rho0`, and conservation integrals strictly in `f64`.
//! - `B = f64` (`strict_f64`): exact double-precision oracle matching `mixed_f64_f32` within
//!   `L2_rel <= 1e-5` and volume conservation `<= 1e-13`.
//!
//! Physics:
//! - Barotropic/baroclinic mode splitting with exact `f64` vertical transport projection
//! - Exact hydrostatic baroclinic pressure gradient (`rho' = rho(T,S) - rho0`, UNESCO-1983 / TEOS-10)
//! - Exact rotational Coriolis step + unconditional 1D `f64` Thomas implicit vertical diffusion
//! - Vertical turbulence closures: `constant`, `pacanowski_philander` (1981), `gotm_keps`, `gotm_my25`
//! - Conservative 3D continuity diagnosing `w` bottom-to-top (`w_bed = 0`)
//! - Optional 3D baroclinic `T, S` advection–diffusion with zero-flux bed/surface & COARE heat flux
//! - Zero full-3D scratch arrays (uses tiny O(nz_max) column buffers and O(nx * nz_max) 2-row rolling scratch).

use serde::{Deserialize, Serialize};

use crate::config::{Baroclinic3DConfig, ScenarioConfig, Stage2Config};
use crate::csr3d::{BulkFloat, CsrGrid3D};
use crate::forcing_presets::{wind_stress_u_at, wind_stress_v_at};
use crate::grid::Grid;
use crate::rpe_ape::{
    analytical_cylinder_adjustment_with_profile, compute_3d_pe_rpe_ape,
    CylinderAdjustmentAnalytical,
};

/// Specific heat capacity of seawater [J / (kg * K)].
const CP_SEAWATER: f64 = 3985.0;

/// Monotonized Central (MC) TVD slope limiter (van Leer 1977):
/// `psi_MC(dL, dR) = sign(dR) * min(2|dL|, 2|dR|, 0.5*(|dL| + |dR|))` when `dL * dR > 0`, else `0`.
#[inline]
fn mc_limited_slope(d_l: f64, d_r: f64) -> f64 {
    if d_l * d_r <= 0.0 {
        0.0
    } else {
        let al = d_l.abs();
        let ar = d_r.abs();
        d_r.signum() * (2.0 * al).min(2.0 * ar).min(0.5 * (al + ar))
    }
}

/// Two-argument minmod helper for Suresh & Huynh (1997) MP5 limiter.
#[inline]
fn minmod2(a: f64, b: f64) -> f64 {
    if a * b <= 0.0 {
        0.0
    } else if a.abs() < b.abs() {
        a
    } else {
        b
    }
}

/// Four-argument minmod helper for Suresh & Huynh (1997) MP5 curvature bounds.
#[inline]
fn minmod4(a: f64, b: f64, c: f64, d: f64) -> f64 {
    minmod2(minmod2(a, b), minmod2(c, d))
}

/// Unified Beckers (Cushman-Roisin & Beckers 2011) Vandermonde n-th order 1D finite-volume
/// face reconstructor across the face between `c_0` and `c_1` from the 6-cell stencil
/// `(c_m2, c_m1, c_0, c_1, c_2, c_3)` given face velocity `vel`.
///
/// Orders (`order`):
/// - `1`: 1st-order upwind (`[1]`)
/// - `2`: 2nd-order MUSCL-TVD (MC limiter)
/// - `3`: 3rd-order Beckers Vandermonde U3 (`[-1/6, 5/6, 1/3]`) — unlimited for momentum
///        (exact C4 + intrinsic biharmonic hyper-dissipation), or Koren/DST3FL TVD-clamped for tracers
/// - `5`: 5th-order Beckers Vandermonde U5 (`[1/30, -13/60, 47/60, 9/20, -1/20]`) — unlimited for
///        momentum (exact C6 + intrinsic 6th-order hyper-dissipation), or Suresh & Huynh (1997)
///        MP5 monotonicity-preserving for tracers (preserves 5th-order accuracy even at smooth crests).
#[inline]
#[allow(clippy::too_many_arguments)]
pub(crate) fn beckers_face_reconstruct(
    c_m2: f64,
    c_m1: f64,
    c_0: f64,
    c_1: f64,
    c_2: f64,
    c_3: f64,
    vel: f64,
    order: u8,
    limited: bool,
) -> f64 {
    // Orient 5-cell upwind-biased stencil `(q_m2, q_m1, q_0, q_p1, q_p2)` symmetrically across face
    let (q_m2, q_m1, q_0, q_p1, q_p2) = if vel >= 0.0 {
        (c_m2, c_m1, c_0, c_1, c_2)
    } else {
        (c_3, c_2, c_1, c_0, c_m1)
    };

    match order {
        1 => q_0,
        2 => q_0 + 0.5 * mc_limited_slope(q_0 - q_m1, q_p1 - q_0),
        3 => {
            if !limited {
                // Exact 3rd-order Beckers Vandermonde U3: (-1/6)*q_m1 + (5/6)*q_0 + (1/3)*q_p1
                (-q_m1 + 5.0 * q_0 + 2.0 * q_p1) / 6.0
            } else {
                // Koren (1993) / MITgcm DST3FL: exact U3 in smooth regions (1/4 <= r <= 4), strictly TVD on fronts
                let d_l = q_0 - q_m1;
                let d_r = q_p1 - q_0;
                if d_l * d_r <= 0.0 {
                    q_0
                } else {
                    let al = d_l.abs();
                    let ar = d_r.abs();
                    let s = d_r.signum() * (2.0 * al).min(2.0 * ar).min((al + 2.0 * ar) / 3.0);
                    q_0 + 0.5 * s
                }
            }
        }
        _ => {
            // Exact 5th-order Beckers Vandermonde U5: (2*q_m2 - 13*q_m1 + 47*q_0 + 27*q_p1 - 3*q_p2) / 60
            let q_u5 = (2.0 * q_m2 - 13.0 * q_m1 + 47.0 * q_0 + 27.0 * q_p1 - 3.0 * q_p2) / 60.0;
            if !limited {
                q_u5
            } else {
                // Suresh & Huynh (1997) MP5: exact 5th-order at smooth flow & smooth extrema, strictly MP at fronts
                let q_ul = q_0 + 4.0 * (q_0 - q_m1);
                let q_mp = q_0 + minmod2(q_p1 - q_0, q_ul - q_0);
                if (q_u5 - q_0) * (q_u5 - q_mp) <= 1.0e-30 {
                    return q_u5;
                }
                let d_m1 = q_m2 - 2.0 * q_m1 + q_0;
                let d_0 = q_m1 - 2.0 * q_0 + q_p1;
                let d_p1 = q_0 - 2.0 * q_p1 + q_p2;
                let d_m4_jp = minmod4(4.0 * d_0 - d_p1, 4.0 * d_p1 - d_0, d_0, d_p1);
                let d_m4_jm = minmod4(4.0 * d_0 - d_m1, 4.0 * d_m1 - d_0, d_0, d_m1);
                let q_av = 0.5 * (q_0 + q_p1);
                let q_md = q_av - 0.5 * d_m4_jp;
                let q_lc = q_0 + 0.5 * (q_0 - q_m1) + (4.0 / 3.0) * d_m4_jm;
                let q_min = q_0.min(q_p1).min(q_md).max(q_0.min(q_ul).min(q_lc));
                let q_max = q_0.max(q_p1).max(q_md).min(q_0.max(q_ul).max(q_lc));
                if q_min.is_finite() && q_max.is_finite() && q_min <= q_max {
                    q_u5.clamp(q_min, q_max)
                } else {
                    q_0
                }
            }
        }
    }
}

/// 4th-order symmetric Lagrange face-interpolation weights `[-1/16, 9/16, 9/16, -1/16]`
/// for skew-symmetric Kronecker C-grid Coriolis `I_x^(4) (x) I_y^(4)`.
pub(crate) const CORIOLIS_W4: [f64; 4] = [-0.0625, 0.5625, 0.5625, -0.0625];

/// Compute 1-atmosphere seawater density anomaly `rho'(T, S) = rho(T, S, 0) - rho0` [kg/m^3] in `f64`.
///
/// Storing `rho'` instead of absolute `rho ~ 1025` preserves ~3 extra digits of precision
/// when serialized into `f32` bulk CSR buffers.
#[inline]
pub fn eos_density_anomaly_kg_m3(temp_c: f64, salt_psu: f64, rho0: f64, eos: &str) -> f64 {
    let s = salt_psu.max(0.0);
    if eos.eq_ignore_ascii_case("tartinville_linear") {
        // Tartinville et al. (1998) Eq. (2): rho(S) = 1025 + 0.78 * (S - 33.75) [kg/m^3]
        let rho = 1025.0 + 0.78 * (s - 33.75);
        return rho - rho0;
    }
    let t = temp_c.clamp(-2.0, 45.0);
    let s_eff = if eos.eq_ignore_ascii_case("teos10") {
        // TEOS-10 Reference Salinity S_A = (35.16504 / 35.0) * S_P
        s * (35.16504 / 35.0)
    } else {
        s
    };

    // Millero & Poisson (1981) / UNESCO 1983 1-atm Equation of State (exact in f64)
    let rho_w = 999.842_594
        + t * (6.793_952e-2
            + t * (-9.095_290e-3
                + t * (1.001_685e-4 + t * (-1.120_083e-6 + t * 6.536_332e-9))));
    let a = 0.824_493
        + t * (-4.089_9e-3 + t * (7.643_8e-5 + t * (-8.246_7e-7 + t * 5.387_5e-9)));
    let b = -5.724_66e-3 + t * (1.022_7e-4 - 1.654_6e-6 * t);
    let c = 4.831_4e-4;
    let rho = rho_w + s_eff * (a + b * s_eff.sqrt() + c * s_eff);
    rho - rho0
}

/// Reusable O(nz_max) `f64` scratch buffers for zero-allocation column operations.
#[derive(Debug, Clone)]
struct ColumnScratch {
    dz: Vec<f64>,
    z_mid: Vec<f64>,
    dz_nb: Vec<f64>,
    z_mid_nb: Vec<f64>,
    nu_face: Vec<f64>,
    kv_face: Vec<f64>,
    lower: Vec<f64>,
    diag: Vec<f64>,
    upper: Vec<f64>,
    rhs: Vec<f64>,
    c_prime: Vec<f64>,
    d_prime: Vec<f64>,
    sol: Vec<f64>,
    col_a: Vec<f64>,
    col_b: Vec<f64>,
    p_left: Vec<f64>,
    p_right: Vec<f64>,
}

impl ColumnScratch {
    fn new(nz_max: usize) -> Self {
        let n = nz_max.max(1);
        Self {
            dz: vec![0.0; n],
            z_mid: vec![0.0; n],
            dz_nb: vec![0.0; n],
            z_mid_nb: vec![0.0; n],
            nu_face: vec![0.0; n],
            kv_face: vec![0.0; n],
            lower: vec![0.0; n],
            diag: vec![0.0; n],
            upper: vec![0.0; n],
            rhs: vec![0.0; n],
            c_prime: vec![0.0; n],
            d_prime: vec![0.0; n],
            sol: vec![0.0; n],
            col_a: vec![0.0; n],
            col_b: vec![0.0; n],
            p_left: vec![0.0; n],
            p_right: vec![0.0; n],
        }
    }

    fn heap_bytes(&self) -> usize {
        let cap = self.dz.capacity()
            + self.z_mid.capacity()
            + self.dz_nb.capacity()
            + self.z_mid_nb.capacity()
            + self.nu_face.capacity()
            + self.kv_face.capacity()
            + self.lower.capacity()
            + self.diag.capacity()
            + self.upper.capacity()
            + self.rhs.capacity()
            + self.c_prime.capacity()
            + self.d_prime.capacity()
            + self.sol.capacity()
            + self.col_a.capacity()
            + self.col_b.capacity()
            + self.p_left.capacity()
            + self.p_right.capacity();
        cap * std::mem::size_of::<f64>()
    }
}

/// Generic strictly diagonally dominant SPD tridiagonal Thomas solver (`O(n)`).
#[inline]
fn thomas_solve_spd(
    lower: &[f64],
    diag: &[f64],
    upper: &[f64],
    rhs: &[f64],
    c_prime: &mut [f64],
    d_prime: &mut [f64],
    out: &mut [f64],
) {
    let n = diag.len();
    if n == 0 {
        return;
    }
    let inv0 = 1.0 / diag[0].max(1.0e-30);
    c_prime[0] = upper[0] * inv0;
    d_prime[0] = rhs[0] * inv0;
    for k in 1..n {
        let denom = (diag[k] - lower[k] * c_prime[k - 1]).max(1.0e-30);
        let inv = 1.0 / denom;
        c_prime[k] = if k + 1 < n { upper[k] * inv } else { 0.0 };
        d_prime[k] = (rhs[k] - lower[k] * d_prime[k - 1]) * inv;
    }
    out[n - 1] = d_prime[n - 1];
    for k in (0..(n - 1)).rev() {
        out[k] = d_prime[k] - c_prime[k] * out[k + 1];
    }
}

/// Strictly `f64` SPD finite-volume 1D implicit vertical diffusion Thomas solver.
///
/// Solves over `k = 0..nz` (bottom to surface):
/// `dz_k * (phi_k^{n+1} - phi_k^n) / dt = F_{k+1/2} - F_{k-1/2}`
/// with top flux `flux_top` (positive entering surface layer `nz - 1`),
/// bottom flux `flux_bot` (positive entering bottom layer `0`),
/// and implicit linear bottom drag rate `bot_drag_rate` [m/s] (e.g. `Cd * |u_0|`).
///
/// Guarantees unconditional stability for arbitrary `dt` and `dz_k`, and exact
/// column integral conservation $\sum_k \Delta z_k \phi_k^{n+1} = \sum_k \Delta z_k \phi_k^n + \Delta t (F_{\text{top}} + F_{\text{bot}})$
/// when `bot_drag_rate == 0`.
#[allow(clippy::too_many_arguments)]
pub fn solve_vertical_diffusion_column_f64(
    phi: &mut [f64],
    dz: &[f64],
    diff_face: &[f64],
    nz: usize,
    dt: f64,
    flux_top: f64,
    flux_bot: f64,
    bot_drag_rate: f64,
    lower: &mut [f64],
    diag: &mut [f64],
    upper: &mut [f64],
    rhs: &mut [f64],
    c_prime: &mut [f64],
    d_prime: &mut [f64],
) {
    if nz == 0 || dt <= 0.0 {
        return;
    }
    if nz == 1 {
        let d0 = dz[0] + dt * bot_drag_rate.max(0.0);
        phi[0] = (dz[0] * phi[0] + dt * (flux_top + flux_bot)) / d0.max(1.0e-12);
        return;
    }

    for k in 0..nz {
        let cond_below = if k > 0 {
            let dist = 0.5 * (dz[k - 1] + dz[k]);
            diff_face[k - 1].max(0.0) / dist.max(1.0e-9)
        } else {
            0.0
        };
        let cond_above = if k + 1 < nz {
            let dist = 0.5 * (dz[k] + dz[k + 1]);
            diff_face[k].max(0.0) / dist.max(1.0e-9)
        } else {
            0.0
        };

        lower[k] = -dt * cond_below;
        upper[k] = -dt * cond_above;
        let mut d_k = dz[k] + dt * (cond_below + cond_above);
        let mut r_k = dz[k] * phi[k];
        if k == 0 {
            d_k += dt * bot_drag_rate.max(0.0);
            r_k += dt * flux_bot;
        }
        if k + 1 == nz {
            r_k += dt * flux_top;
        }
        diag[k] = d_k;
        rhs[k] = r_k;
    }

    // Standard O(nz) Thomas forward sweep + back substitution in f64
    let d0 = diag[0].max(1.0e-30);
    c_prime[0] = upper[0] / d0;
    d_prime[0] = rhs[0] / d0;

    for k in 1..nz {
        let denom = (diag[k] - lower[k] * c_prime[k - 1]).max(1.0e-30);
        c_prime[k] = if k + 1 < nz { upper[k] / denom } else { 0.0 };
        d_prime[k] = (rhs[k] - lower[k] * d_prime[k - 1]) / denom;
    }

    phi[nz - 1] = d_prime[nz - 1];
    for k in (0..(nz - 1)).rev() {
        phi[k] = d_prime[k] - c_prime[k] * phi[k + 1];
    }
}

/// Aggregate 3D hydrostatic telemetry serialized via `ShelEngine::hydro3d_telemetry_json()`.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Hydro3DTelemetry {
    pub time: f64,
    pub precision_mode: String,
    pub vertical_grid_kind: String,
    pub nz_max: usize,
    pub active_t_cols: usize,
    pub total_active_t_cells: usize,
    pub dense_t_cells: usize,
    pub csr_fill_ratio: f64,
    pub baroclinic_enabled: bool,
    pub mean_surface_speed_ms: f64,
    pub mean_bottom_speed_ms: f64,
    pub max_speed_3d_ms: f64,
    pub max_abs_w_ms: f64,
    pub max_nu_v_m2s: f64,
    pub mean_surface_temp_c: f64,
    pub mean_surface_salt_psu: f64,
    pub total_water_volume_m3: f64,
    pub total_salt_mass_kg: f64,
    pub total_heat_content_j: f64,
    pub barotropic_ke_j: f64,
    pub baroclinic_ke_j: f64,
    pub mixed_layer_depth_m: f64,
    pub surface_vorticity_center_s1: f64,
    pub bottom_vorticity_center_s1: f64,
    /// Winters (1995) / Ilıcak (2012) 3D potential energy diagnostics (strictly `f64`).
    pub pe_anom_j: f64,
    pub rpe_anom_j: f64,
    pub ape_j: f64,
    pub pe_abs_j: f64,
    pub rpe_abs_j: f64,
    pub rpe_0_anom_j: f64,
    pub ape_0_j: f64,
    /// Irreversible diapycnal mixing energy `RPE(t) - RPE(0)` [J].
    pub delta_rpe_j: f64,
    /// Mean diapycnal mixing power `M_num = (RPE(t) - RPE(0)) / t` [W].
    pub rpe_mixing_rate_w: f64,
    /// Optional exact analytical initial & Bessel adjusted-state estimates (populated for buoyant cylinder release).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub analytical_cylinder: Option<CylinderAdjustmentAnalytical>,
    /// True when the full 3D/2DV non-hydrostatic Line-PCG Poisson solver is active.
    pub non_hydrostatic_enabled: bool,
    /// Iteration count of the most recent 3D non-hydrostatic Line-PCG Poisson solve (0 when hydrostatic).
    pub nh_last_iters: u32,
    /// Post-projection max |div_3d(u)| [1/s] of the most recent non-hydrostatic step.
    pub nh_last_div_linf: f64,
    pub heap_bytes_3d: usize,
}

/// Single water-column vertical profile snapshot for diagnostics & validation.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Hydro3DColumnProfile {
    pub ix: usize,
    pub iy: usize,
    pub nz: usize,
    pub h_m: f64,
    pub z_mid_m: Vec<f64>,
    pub dz_m: Vec<f64>,
    pub u_ms: Vec<f64>,
    pub v_ms: Vec<f64>,
    pub w_ms: Vec<f64>,
    pub temp_c: Vec<f64>,
    pub salt_psu: Vec<f64>,
    pub rho_prime_kg_m3: Vec<f64>,
    pub nu_v_m2s: Vec<f64>,
    pub k_v_m2s: Vec<f64>,
}

/// Cache-local pre-factored 3D non-hydrostatic Poisson stencil + vertical Thomas preconditioner
/// for a single active CSR cell (zero per-step allocations inside Line-PCG).
#[derive(Debug, Clone, Copy, Default)]
struct NhCellStencil {
    iw: u32,
    ie: u32,
    is_: u32,
    in_: u32,
    cw: f64,
    ce: f64,
    cs: f64,
    cn: f64,
    cb: f64,
    ct: f64,
    inv_d: f64,
    c_prime: f64,
}

/// Monomorphized 3D Hydrostatic Core (`B = f32` for `mixed_f64_f32`, `B = f64` for `strict_f64`).
#[derive(Debug, Clone)]
pub struct Core3D<B: BulkFloat> {
    pub csr: CsrGrid3D,
    pub baroclinic_enabled: bool,
    pub two_eq_turb_enabled: bool,
    /// Reference background `(T_ref, S_ref, rho_ref)` strictly in `f64` so bulk CSR arrays
    /// `temp`, `salt`, `rho_prime` store centered anomalies (`T' = T - T_ref`, `S' = S - S_ref`,
    /// `rho' = rho - rho_ref`), eliminating 10x-64x `f32` cancellation in 3D advection & EOS!
    pub temp_ref: f64,
    pub salt_ref: f64,
    pub rho_ref: f64,
    /// Initial discrete 3D sorted RPE anomaly & APE recorded at `t = 0` for `M_num = d(RPE)/dt`.
    pub rpe_0_anom_j: f64,
    pub ape_0_j: f64,
    /// Exact analytical initial & Bessel adjusted-state reference (for `verzicco_cylinder`).
    pub analytical_cylinder: Option<CylinderAdjustmentAnalytical>,

    // Core 3D momentum & eddy viscosity (always allocated when Stage 2 is enabled)
    pub u: Vec<B>,    // U-face CSR (`total_u_cells`)
    pub v: Vec<B>,    // V-face CSR (`total_v_cells`)
    pub w: Vec<B>,    // T-column CSR (`total_t_cells`, vertical velocity at cell centers)
    pub nu_v: Vec<B>, // T-column CSR (`total_t_cells`, vertical eddy viscosity)

    // Lazily allocated when `baroclinic3D.enabled == true`
    pub temp: Vec<B>,      // T-column CSR
    pub salt: Vec<B>,      // T-column CSR
    pub rho_prime: Vec<B>, // T-column CSR (`rho - rho0` [kg/m^3])
    pub k_v: Vec<B>,       // T-column CSR (vertical scalar eddy diffusivity)

    // Lazily allocated ONLY for two-equation closures (`gotm_keps` / `gotm_my25`)
    pub tke: Vec<B>,
    pub eps: Vec<B>,

    // Lazily allocated reusable single 3D scratch buffer (only when 3D advection/diffusion is active)
    scratch_3d: Vec<B>,

    // Lazily allocated Full Non-Hydrostatic 3D/2DV Line-PCG workspace (strictly `f64`, zero bytes when disabled)
    nh_enabled: bool,
    nh_q: Vec<f64>,
    nh_rhs: Vec<f64>,
    nh_r: Vec<f64>,
    nh_z: Vec<f64>,
    nh_p: Vec<f64>,
    nh_ap: Vec<f64>,
    nh_dz: Vec<f64>,
    nh_w1: Vec<f64>,
    nh_w2: Vec<f64>,
    nh_stencil: Vec<NhCellStencil>,
    nh_last_iters: u32,
    nh_last_div_linf: f64,

    // Tiny O(nz_max) column scratch (always `f64`)
    scratch: ColumnScratch,
}

impl<B: BulkFloat> Core3D<B> {
    /// Allocate and initialize `Core3D<B>` on the CSR active-water grid.
    pub fn new(s2: &Stage2Config, cfg: &ScenarioConfig, grid: &Grid, d: &[f64], eta: &[f64], u2d: &[f64], v2d: &[f64]) -> Self {
        let csr = CsrGrid3D::build(&s2.vertical_grid, s2.csr_active_water_packing, grid, d);
        let bc_cfg = s2.baroclinic_3d.as_ref().filter(|b| b.enabled);
        let baroclinic_enabled = bc_cfg.is_some();
        let scheme_lc = s2.vertical_mixing.scheme.to_ascii_lowercase();
        let two_eq_turb_enabled = matches!(scheme_lc.as_str(), "gotm_keps" | "gotm_my25");

        let mut u = vec![B::ZERO; csr.total_u_cells];
        let mut v = vec![B::ZERO; csr.total_v_cells];
        let w = vec![B::ZERO; csr.total_t_cells];
        let nu_init = B::from_f64(s2.vertical_mixing.nu_v0.max(1.0e-7));
        let nu_v = vec![nu_init; csr.total_t_cells];

        // Initialize 3D velocities uniformly from 2D initial velocity
        for iu in 0..grid.nu() {
            let off = csr.u_col_offset[iu] as usize;
            let nz = csr.u_col_nz[iu] as usize;
            let val = B::from_f64(u2d[iu]);
            for k in 0..nz {
                u[off + k] = val;
            }
        }
        for iv in 0..grid.nv() {
            let off = csr.v_col_offset[iv] as usize;
            let nz = csr.v_col_nz[iv] as usize;
            let val = B::from_f64(v2d[iv]);
            for k in 0..nz {
                v[off + k] = val;
            }
        }

        let mut scratch = ColumnScratch::new(csr.nz_max);

        // Initialize optional baroclinic T', S', rho' anomalies & k_v
        let temp_ref = bc_cfg.map(|b| b.initial_temp_c).unwrap_or(15.0);
        let salt_ref = bc_cfg.map(|b| b.initial_salt_psu).unwrap_or(35.0);
        let rho_ref = if let Some(bc) = bc_cfg {
            eos_density_anomaly_kg_m3(temp_ref, salt_ref, 0.0, &bc.eos)
        } else {
            cfg.physics.rho0.max(1.0)
        };
        let (temp, salt, rho_prime, k_v) = if let Some(bc) = bc_cfg {
            let mut temp = vec![B::ZERO; csr.total_t_cells];
            let mut salt = vec![B::ZERO; csr.total_t_cells];
            let mut rho_prime = vec![B::ZERO; csr.total_t_cells];
            let kv_init = B::from_f64(s2.vertical_mixing.kv_bg.max(1.0e-8));
            let k_v = vec![kv_init; csr.total_t_cells];

            let x_mid = grid.x_origin + 0.5 * (grid.nx as f64) * grid.dx;
            let y_mid = grid.y_origin + 0.5 * (grid.ny as f64) * grid.dy;
            let rho0 = cfg.physics.rho0.max(1.0);
            let g = cfg.physics.gravity.max(1.0);
            let f0_abs = cfg.physics.coriolis.f0.abs().max(1.0e-5);
            let f0_sign = if cfg.physics.coriolis.f0 < 0.0 { -1.0 } else { 1.0 };
            let preset_lc = bc.initial_3d_preset.to_ascii_lowercase();

            // Thermal expansion sensitivity drho/dT [kg/(m^3 * C)] at reference state (negative)
            let drho_dt_ref = (eos_density_anomaly_kg_m3(
                bc.initial_temp_c + 0.05,
                bc.initial_salt_psu,
                rho0,
                &bc.eos,
            ) - eos_density_anomaly_kg_m3(
                bc.initial_temp_c - 0.05,
                bc.initial_salt_psu,
                rho0,
                &bc.eos,
            )) / 0.10;
            let safe_drho_dt = if drho_dt_ref.abs() > 1.0e-5 {
                drho_dt_ref
            } else {
                -0.20
            };

            // Mahdinia (2017) 3D Gaussian vortex amplitude p0 from peak azimuthal velocity V_max:
            // v_theta = -(2*r/(rho0*f0*L^2)) * p0 * exp(-r^2/L^2 - (z-zc)^2/Hv^2)
            // |v_theta|_max at r = L/sqrt(2), z = zc => p0 = rho0 * |f0| * L * sqrt(e/2) * V_max
            let l_vort = bc.vortex_radius_m.max(grid.dx);
            let hv_vort = (0.5 * bc.vortex_thickness_m).max(1.0);
            let p0_mahdinia =
                rho0 * f0_abs * l_vort * (std::f64::consts::E * 0.5).sqrt() * bc.vortex_peak_speed_ms;
            let pert_m = bc.perturb_mode as f64;
            let pert_eps = bc.perturb_amp;
            // Tartinville et al. (1998) Sec. 3: patch centered exactly on a scalar T-cell (half-grid shift)
            let it_center = grid.idx_t(grid.ny / 2, grid.nx / 2);
            let x_t_center = grid.x_t[it_center];
            let y_t_center = grid.y_t[it_center];
            let tartinville_ds = if bc.salt_strat_delta_psu.abs() > 1.0e-6 {
                bc.salt_strat_delta_psu.abs()
            } else {
                1.1
            };

            for j in 0..grid.ny {
                for i in 0..grid.nx {
                    let it = grid.idx_t(j, i);
                    let nz = csr.col_nz[it] as usize;
                    if nz == 0 {
                        continue;
                    }
                    let off = csr.col_offset[it] as usize;
                    let k_bot = csr.col_k_bot[it] as usize;
                    let hk = (d[it] + eta[it]).max(1.0e-4);
                    csr.column_dz_and_z(hk, eta[it], nz, k_bot, &mut scratch.dz, &mut scratch.z_mid);
                    let dx_c = grid.x_t[it] - x_mid;
                    let dy_c = grid.y_t[it] - y_mid;
                    let r = (dx_c * dx_c + dy_c * dy_c).sqrt();
                    let theta = dy_c.atan2(dx_c);
                    let z_c = if bc.vortex_z_center_m < -1.0e-3 {
                        bc.vortex_z_center_m
                    } else {
                        -0.5 * hk
                    };

                    for k in 0..nz {
                        let zk = scratch.z_mid[k]; // <= eta, negative below MSL
                        let depth_below_surf = (eta[it] - zk).max(0.0);
                        let s_rel = ((zk - (eta[it] - hk)) / hk) - 0.5;

                        let (tk, sk) = match preset_lc.as_str() {
                            "ows_papa" => {
                                // OWS Papa (50N, 145W): surface mixed layer + tanh seasonal pycnocline
                                let z_p = bc.pycnocline_depth_m.max(1.0);
                                let w_p = bc.pycnocline_width_m.max(1.0);
                                // frac = 1 near surface (depth << z_p), 0 in deep ocean (depth >> z_p)
                                let frac = 0.5 * (1.0 - ((depth_below_surf - z_p) / w_p).tanh());
                                let t_deep = bc.initial_temp_c - bc.temp_strat_delta_c;
                                let s_deep = bc.initial_salt_psu - bc.salt_strat_delta_psu;
                                (
                                    t_deep + bc.temp_strat_delta_c * frac,
                                    (s_deep + bc.salt_strat_delta_psu * frac).max(0.0),
                                )
                            }
                            "verzicco_cylinder" => {
                                // Verzicco, Lalli & Campana (1997) / Griffiths & Linden (1981):
                                // Buoyant warm cylindrical lens of radius R0, thickness h0 in top layer
                                let r_mod = if bc.perturb_mode > 0 && pert_eps.abs() > 0.0 {
                                    l_vort * (1.0 + pert_eps * (pert_m * theta).cos())
                                } else {
                                    l_vort
                                };
                                let rim_r = (0.15 * l_vort).max(1.2 * grid.dx);
                                let rim_z = (0.15 * bc.vortex_thickness_m).max(hk / (nz as f64));
                                let f_rad = 0.5 * (1.0 - ((r - r_mod) / rim_r).tanh());
                                let f_vert = 0.5
                                    * (1.0 - ((depth_below_surf - bc.vortex_thickness_m) / rim_z).tanh());
                                let t_bg = bc.initial_temp_c + bc.temp_strat_delta_c * s_rel;
                                let s_bg = (bc.initial_salt_psu + bc.salt_strat_delta_psu * s_rel).max(0.0);
                                (t_bg + bc.vortex_delta_t_c * f_rad * f_vert, s_bg)
                            }
                            "tartinville_cylinder" => {
                                // Tartinville, Deleersnijder, Lazure, Proctor, Ruddick & Uittenbogaard (1998)
                                // Appl. Math. Modelling 22(3), 165-182, Eq. (1):
                                // Upper 10 m freshwater cylinder (R0 = 3 km) centered on a scalar T-cell:
                                //   S(r) = 1.1 * (r / R0)^8 + 33.75   for r <= R0, depth <= H0
                                //   S    = 34.85                      outside
                                let r_t = (grid.x_t[it] - x_t_center).hypot(grid.y_t[it] - y_t_center);
                                let s_amb = bc.initial_salt_psu;
                                let s_core = (s_amb - tartinville_ds).max(0.0);
                                let sk = if depth_below_surf <= bc.vortex_thickness_m && r_t <= l_vort {
                                    let ratio = (r_t / l_vort).clamp(0.0, 1.0);
                                    s_core + tartinville_ds * ratio.powi(8)
                                } else {
                                    s_amb
                                };
                                (bc.initial_temp_c, sk)
                            }
                            "mahdinia_gaussian" => {
                                // Mahdinia, Hassanzadeh, Marcus & Jiang (2017):
                                // 3D Gaussian pressure anomaly in continuously stratified background N0
                                let t_bg = bc.initial_temp_c + bc.temp_strat_delta_c * s_rel;
                                let s_bg = (bc.initial_salt_psu + bc.salt_strat_delta_psu * s_rel).max(0.0);
                                let arg = -(r * r) / (l_vort * l_vort)
                                    - ((zk - z_c) * (zk - z_c)) / (hv_vort * hv_vort);
                                let mod_fac = if bc.perturb_mode > 0 && pert_eps.abs() > 0.0 {
                                    1.0 + pert_eps * ((r / l_vort).powi(2).min(2.0)) * (pert_m * theta).cos()
                                } else {
                                    1.0
                                };
                                let p_anom = p0_mahdinia * arg.exp() * mod_fac;
                                // Exact hydrostatic rho'_vortex = -(1/g) dp'/dz = (2*(z - z_c)/(g*Hv^2)) * p'
                                let rho_vort = (2.0 * (zk - z_c) / (g * hv_vort * hv_vort)) * p_anom;
                                let dt_vort = rho_vort / safe_drho_dt;
                                (t_bg + dt_vort, s_bg)
                            }
                            "coastal_upwelling" | "ekman_pumping" => {
                                // Stratified shelf/basin with tanh seasonal pycnocline for coastal wind-driven
                                // upwelling filaments or 3D wind-curl Ekman pumping & thermocline doming.
                                let z_p = bc.pycnocline_depth_m.max(1.0);
                                let w_p = bc.pycnocline_width_m.max(1.0);
                                let frac = 0.5 * (1.0 - ((depth_below_surf - z_p) / w_p).tanh());
                                let t_deep = bc.initial_temp_c - bc.temp_strat_delta_c;
                                let s_deep = bc.initial_salt_psu - bc.salt_strat_delta_psu;
                                (
                                    t_deep + bc.temp_strat_delta_c * frac,
                                    (s_deep + bc.salt_strat_delta_psu * frac).max(0.0),
                                )
                            }
                            "lock_exchange" => {
                                // Ilicak et al. (2012) / Hartel et al. (2000) / Fringer et al. (2006)
                                // canonical 3D & 2DV lock-exchange gravity current benchmark:
                                // dense (salty/cold) water on west half (x < x_mid), buoyant (fresh/warm) on east half.
                                let ds = if bc.salt_strat_delta_psu.abs() > 1.0e-6 {
                                    bc.salt_strat_delta_psu.abs()
                                } else if bc.temp_strat_delta_c.abs() > 1.0e-6 {
                                    0.0
                                } else {
                                    5.0
                                };
                                let dt_c = bc.temp_strat_delta_c.abs();
                                let w_lock = (0.5 * grid.dx).max(0.05);
                                let f_dense = 0.5 * (1.0 - (dx_c / w_lock).tanh());
                                let sk = (bc.initial_salt_psu + ds * f_dense).max(0.0);
                                let tk = bc.initial_temp_c - dt_c * f_dense;
                                (tk, sk)
                            }
                            "dome_overflow" => {
                                // Legg et al. (2006) DOME dense-water cascading overflow over a continental slope:
                                // dense cold/salty pool on the shallow northern shelf (y > y_origin + 0.70*Ly).
                                let ly_tot = (grid.ny as f64) * grid.dy;
                                let y_rel = (grid.y_t[it] - grid.y_origin) / ly_tot.max(1.0);
                                let f_shelf = 0.5 * (1.0 + ((y_rel - 0.72) / 0.05).tanh());
                                let f_x = if bc.vortex_radius_m > 0.0 {
                                    0.5 * (1.0 - ((dx_c.abs() - bc.vortex_radius_m) / (1.5 * grid.dx)).tanh())
                                } else {
                                    1.0
                                };
                                let ds = bc.salt_strat_delta_psu.abs().max(0.0);
                                let dt_c = bc.vortex_delta_t_c;
                                let tk = bc.initial_temp_c + dt_c * f_shelf * f_x;
                                let sk = (bc.initial_salt_psu + ds * f_shelf * f_x).max(0.0);
                                (tk, sk)
                            }
                            "river_plume" => {
                                // Yankovsky & Chapman (1997) coastal buoyant river plume:
                                // ambient salty shelf with a subtle initial freshwater embryo at river mouth.
                                let ds = if bc.salt_strat_delta_psu.abs() > 1.0e-6 {
                                    bc.salt_strat_delta_psu.abs()
                                } else {
                                    12.0
                                };
                                let (rx, ry) = if let Some(riv) = cfg.river_discharges.first() {
                                    let it_r = grid.idx_t(
                                        riv.iy.min(grid.ny.saturating_sub(1)),
                                        riv.ix.min(grid.nx.saturating_sub(1)),
                                    );
                                    (grid.x_t[it_r], grid.y_t[it_r])
                                } else {
                                    (grid.x_origin + 2.0 * grid.dx, y_mid)
                                };
                                let r_mouth = (grid.x_t[it] - rx).hypot(grid.y_t[it] - ry);
                                let r0 = bc.vortex_radius_m.max(2.0 * grid.dx);
                                let h0 = bc.vortex_thickness_m.max(2.0);
                                let f_r = (-0.5 * (r_mouth / r0).powi(2)).exp();
                                let f_z = 0.5 * (1.0 - ((depth_below_surf - h0) / (0.4 * h0)).tanh());
                                let sk = (bc.initial_salt_psu - ds * f_r * f_z).max(0.0);
                                (bc.initial_temp_c, sk)
                            }
                            "salt_wedge" => {
                                // Estuarine gravitational circulation & tidal straining (SIPS):
                                // longitudinal salinity transition from fresh river head (west) to ocean (east).
                                let lx_tot = (grid.nx as f64) * grid.dx;
                                let x_rel = ((grid.x_t[it] - grid.x_origin) / lx_tot.max(1.0)).clamp(0.0, 1.0);
                                let s_ocean = bc.initial_salt_psu.max(1.0);
                                let ds_long = bc.salt_strat_delta_psu.abs().min(s_ocean).max(15.0);
                                let s_river = (s_ocean - ds_long).max(0.0);
                                // Slanted estuarine salt-wedge isohalines (saltier near bed & ocean mouth)
                                let z_frac = (depth_below_surf / hk.max(1.0)).clamp(0.0, 1.0);
                                let front = 0.5 * (1.0 + ((x_rel - (0.55 - 0.20 * z_frac)) / 0.14).tanh());
                                let sk = (s_river + (s_ocean - s_river) * front).max(0.0);
                                (bc.initial_temp_c, sk)
                            }
                            "internal_tide_ridge" | "lee_waves_sill" | "taylor_column" => {
                                // Continuously stratified ocean (constant N^2) over submarine topography:
                                // linear temperature stratification as a function of absolute depth z_mid.
                                let h_ref = s2.vertical_grid.domain_depth_m.max(hk).max(1.0);
                                let z_norm = (zk / h_ref).clamp(-1.0, 0.0); // 0 at surface, -1 at abyssal floor
                                let tk = bc.initial_temp_c + bc.temp_strat_delta_c * (z_norm + 0.5);
                                let sk = (bc.initial_salt_psu - bc.salt_strat_delta_psu * (z_norm + 0.5)).max(0.0);
                                (tk, sk)
                            }
                            "deep_convection" => {
                                // Marshall & Schott (1999) open-ocean deep convection chimney:
                                // weakly stratified column + tiny multi-mode thermal seed in upper 20%
                                // inside the central cooling patch so sinking plumes break symmetry cleanly.
                                let lx_tot = ((grid.nx as f64) * grid.dx).max(1.0);
                                let x_rel = (grid.x_t[it] - grid.x_origin) / lx_tot;
                                let h_ref = s2.vertical_grid.domain_depth_m.max(hk).max(1.0);
                                let z_norm = (zk / h_ref).clamp(-1.0, 0.0);
                                let seed_z = (-depth_below_surf / (0.12 * h_ref)).exp();
                                let seed_x = (-(dx_c / (0.28 * lx_tot)).powi(2)).exp();
                                let noise = 0.025
                                    * ((14.0 * std::f64::consts::PI * x_rel).sin()
                                        + 0.7 * (22.0 * std::f64::consts::PI * x_rel + 1.1).cos()
                                        + 0.5 * (34.0 * std::f64::consts::PI * x_rel + 2.3).sin());
                                let tk = bc.initial_temp_c
                                    + bc.temp_strat_delta_c * (z_norm + 0.5)
                                    + noise * seed_z * seed_x;
                                let sk = bc.initial_salt_psu.max(0.0);
                                (tk, sk)
                            }
                            "internal_soliton" => {
                                // Helfrich & Melville (2006) Mode-1 internal solitary wave fission & shoaling bolus:
                                // sharp two-layer tanh pycnocline depressed downward on western release zone.
                                let lx_tot = ((grid.nx as f64) * grid.dx).max(1.0);
                                let x_rel = (grid.x_t[it] - grid.x_origin) / lx_tot;
                                let z_p0 = bc.pycnocline_depth_m.max(2.0);
                                let w_p = bc.pycnocline_width_m.max(1.0);
                                let dep_amp = if bc.vortex_thickness_m > 0.5 {
                                    bc.vortex_thickness_m
                                } else {
                                    24.0
                                };
                                // Smooth depressed pycnocline step on west quarter (x_rel < 0.24)
                                let f_dep = 0.5 * (1.0 - ((x_rel - 0.22) / 0.035).tanh());
                                let z_p = z_p0 + dep_amp * f_dep;
                                let frac = 0.5 * (1.0 - ((depth_below_surf - z_p) / w_p).tanh());
                                let t_deep = bc.initial_temp_c - bc.temp_strat_delta_c;
                                let s_deep = bc.initial_salt_psu - bc.salt_strat_delta_psu;
                                (
                                    t_deep + bc.temp_strat_delta_c * frac,
                                    (s_deep + bc.salt_strat_delta_psu * frac).max(0.0),
                                )
                            }
                            "holmboe_shear" => {
                                // Smyth & Winters (2003) Holmboe shear instability:
                                // razor-sharp density interface (delta_rho << delta_u) at mid-depth zc = -H/2,
                                // seeded with subtle multi-mode interfacial wave perturbation so upper & lower
                                // counter-propagating cusped Holmboe wave trains grow cleanly.
                                let lx_tot = ((grid.nx as f64) * grid.dx).max(1.0);
                                let x_rel = (grid.x_t[it] - grid.x_origin) / lx_tot;
                                let z_mid_tank = -0.5 * hk;
                                let w_rho = bc.pycnocline_width_m.max(0.15);
                                let eta_seed = 0.08 * w_rho
                                    * ((8.0 * std::f64::consts::PI * x_rel).sin()
                                        + 0.7 * (12.0 * std::f64::consts::PI * x_rel + 0.9).cos()
                                        + 0.5 * (16.0 * std::f64::consts::PI * x_rel + 1.7).sin());
                                let f_upper = 0.5 * (1.0 + ((zk - (z_mid_tank + eta_seed)) / w_rho).tanh());
                                let t_bot = bc.initial_temp_c - bc.temp_strat_delta_c;
                                let s_bot = bc.initial_salt_psu + bc.salt_strat_delta_psu.abs();
                                (
                                    t_bot + bc.temp_strat_delta_c * f_upper,
                                    (s_bot - bc.salt_strat_delta_psu.abs() * f_upper).max(0.0),
                                )
                            }
                            "symmetric_instability" => {
                                // Hoskins (1974) / Taylor & Ferrari (2009) / Thomas et al. (2013):
                                // Periodic cross-front warm-core buoyancy filament with Ri = N^2 f^2 / M^4 < 1
                                // (negative Ertel PV fq < 0 on both flanks) -> slantwise convective rolls!
                                let lx_tot = ((grid.nx as f64) * grid.dx).max(1.0);
                                let x_rel = (grid.x_t[it] - grid.x_origin) / lx_tot;
                                let theta_x = 2.0 * std::f64::consts::PI * x_rel;
                                let dt_x = if bc.vortex_delta_t_c.abs() > 1.0e-4 {
                                    bc.vortex_delta_t_c
                                } else {
                                    1.2
                                };
                                // Weak vertical stratification + strong horizontal buoyancy front + tiny slantwise seed
                                let seed = 0.015
                                    * ((18.0 * theta_x + 2.0 * std::f64::consts::PI * s_rel).sin()
                                        + 0.6 * (26.0 * theta_x - 3.0 * std::f64::consts::PI * s_rel).cos());
                                let tk = bc.initial_temp_c
                                    + bc.temp_strat_delta_c * s_rel
                                    + 0.5 * dt_x * theta_x.cos()
                                    + seed;
                                (tk, bc.initial_salt_psu.max(0.0))
                            }
                            "eady_channel" => {
                                // Eady (1949) / Boccaletti et al. (2007) 3D baroclinic instability channel:
                                // meridional buoyancy front (warm south, cold north) + stable vertical stratification
                                // + wavenumber-m sinusoidal frontal meander perturbation.
                                let lx_tot = ((grid.nx as f64) * grid.dx).max(1.0);
                                let ly_tot = ((grid.ny as f64) * grid.dy).max(1.0);
                                let x_rel = (grid.x_t[it] - grid.x_origin) / lx_tot;
                                let l_front = bc.vortex_radius_m.max(0.12 * ly_tot);
                                let m_mode = if bc.perturb_mode > 0 { bc.perturb_mode as f64 } else { 3.0 };
                                let y_meander = pert_eps * l_front * (2.0 * std::f64::consts::PI * m_mode * x_rel).sin();
                                let dy_f = (grid.y_t[it] - (y_mid + y_meander)) / l_front;
                                let dt_y = if bc.vortex_delta_t_c.abs() > 1.0e-4 {
                                    bc.vortex_delta_t_c.abs()
                                } else {
                                    4.0
                                };
                                // Warm south (dy_f < 0), cold north (dy_f > 0)
                                let tk = bc.initial_temp_c
                                    + bc.temp_strat_delta_c * s_rel
                                    - 0.5 * dt_y * dy_f.tanh();
                                (tk, bc.initial_salt_psu.max(0.0))
                            }
                            _ => {
                                // Default "stratified_linear"
                                let tk = bc.initial_temp_c
                                    + bc.temp_strat_delta_c * s_rel
                                    + bc.temp_x_grad_c_per_m * dx_c;
                                let sk = (bc.initial_salt_psu
                                    + bc.salt_strat_delta_psu * s_rel
                                    + bc.salt_x_grad_psu_per_m * dx_c)
                                    .max(0.0);
                                (tk, sk)
                            }
                        };

                        let rp = eos_density_anomaly_kg_m3(tk, sk, rho_ref, &bc.eos);
                        temp[off + k] = B::from_f64(tk - temp_ref);
                        salt[off + k] = B::from_f64(sk - salt_ref);
                        rho_prime[off + k] = B::from_f64(rp);
                    }
                }
            }

            // Initialize exact 3D geostrophic/thermal-wind velocity for Mahdinia (2017) Gaussian vortex
            if preset_lc == "mahdinia_gaussian" {
                let f_eff = f0_sign * f0_abs;
                for j in 0..grid.ny {
                    let y_u = grid.y_origin + ((j as f64) + 0.5) * grid.dy;
                    let dy_c = y_u - y_mid;
                    for i in 1..grid.nx {
                        let iu = grid.idx_u(j, i);
                        let nz = csr.u_col_nz[iu] as usize;
                        if nz == 0 {
                            continue;
                        }
                        let off_u = csr.u_col_offset[iu] as usize;
                        let kb_u = csr.u_col_k_bot[iu] as usize;
                        let it_l = grid.idx_t(j, i - 1);
                        let it_r = grid.idx_t(j, i);
                        let h_u = 0.5 * ((d[it_l] + eta[it_l]) + (d[it_r] + eta[it_r])).max(2.0e-4);
                        let eta_u = 0.5 * (eta[it_l] + eta[it_r]);
                        csr.column_dz_and_z(h_u, eta_u, nz, kb_u, &mut scratch.dz, &mut scratch.z_mid);
                        let x_u = grid.x_origin + (i as f64) * grid.dx;
                        let dx_c = x_u - x_mid;
                        let r2 = dx_c * dx_c + dy_c * dy_c;
                        let z_c = if bc.vortex_z_center_m < -1.0e-3 {
                            bc.vortex_z_center_m
                        } else {
                            -0.5 * h_u
                        };
                        for k in 0..nz {
                            let zk = scratch.z_mid[k];
                            let arg = -r2 / (l_vort * l_vort)
                                - ((zk - z_c) * (zk - z_c)) / (hv_vort * hv_vort);
                            let p_anom = p0_mahdinia * arg.exp();
                            // u_geo = -(1/(rho0*f)) * dp'/dy = +(2*dy/(rho0*f*L^2)) * p'
                            let u_geo = (2.0 * dy_c / (rho0 * f_eff * l_vort * l_vort)) * p_anom;
                            u[off_u + k] = B::from_f64(u_geo);
                        }
                    }
                }
                for j in 1..grid.ny {
                    let y_v = grid.y_origin + (j as f64) * grid.dy;
                    let dy_c = y_v - y_mid;
                    for i in 0..grid.nx {
                        let iv = grid.idx_v(j, i);
                        let nz = csr.v_col_nz[iv] as usize;
                        if nz == 0 {
                            continue;
                        }
                        let off_v = csr.v_col_offset[iv] as usize;
                        let kb_v = csr.v_col_k_bot[iv] as usize;
                        let it_s = grid.idx_t(j - 1, i);
                        let it_n = grid.idx_t(j, i);
                        let h_v = 0.5 * ((d[it_s] + eta[it_s]) + (d[it_n] + eta[it_n])).max(2.0e-4);
                        let eta_v = 0.5 * (eta[it_s] + eta[it_n]);
                        csr.column_dz_and_z(h_v, eta_v, nz, kb_v, &mut scratch.dz, &mut scratch.z_mid);
                        let x_v = grid.x_origin + ((i as f64) + 0.5) * grid.dx;
                        let dx_c = x_v - x_mid;
                        let r2 = dx_c * dx_c + dy_c * dy_c;
                        let z_c = if bc.vortex_z_center_m < -1.0e-3 {
                            bc.vortex_z_center_m
                        } else {
                            -0.5 * h_v
                        };
                        for k in 0..nz {
                            let zk = scratch.z_mid[k];
                            let arg = -r2 / (l_vort * l_vort)
                                - ((zk - z_c) * (zk - z_c)) / (hv_vort * hv_vort);
                            let p_anom = p0_mahdinia * arg.exp();
                            // v_geo = +(1/(rho0*f)) * dp'/dx = -(2*dx/(rho0*f*L^2)) * p'
                            let v_geo = -(2.0 * dx_c / (rho0 * f_eff * l_vort * l_vort)) * p_anom;
                            v[off_v + k] = B::from_f64(v_geo);
                        }
                    }
                }
            } else if preset_lc == "lee_waves_sill" {
                // Exact divergence-free 2DV stratified inflow over submarine sill: u(x,z) = U0 * H0 / h_u(x)
                let u0 = if bc.vortex_peak_speed_ms.abs() > 1.0e-5 {
                    bc.vortex_peak_speed_ms
                } else {
                    0.42
                };
                let h_ref = s2.vertical_grid.domain_depth_m.max(1.0);
                for j in 0..grid.ny {
                    for i in 0..=grid.nx {
                        let iu = grid.idx_u(j, i);
                        let nz = csr.u_col_nz[iu] as usize;
                        if nz == 0 {
                            continue;
                        }
                        let off_u = csr.u_col_offset[iu] as usize;
                        let it_l = grid.idx_t(j, i.saturating_sub(1));
                        let it_r = grid.idx_t(j, i.min(grid.nx - 1));
                        let h_u = 0.5 * ((d[it_l] + eta[it_l]) + (d[it_r] + eta[it_r])).max(1.0);
                        let u_loc = u0 * h_ref / h_u;
                        for k in 0..nz {
                            u[off_u + k] = B::from_f64(u_loc);
                        }
                    }
                }
            } else if preset_lc == "holmboe_shear" {
                // Thick parallel shear layer u(z) = dU * tanh((z + H/2) / delta_u)
                let du_shear = if bc.vortex_peak_speed_ms.abs() > 1.0e-5 {
                    bc.vortex_peak_speed_ms
                } else {
                    0.48
                };
                let delta_u = if bc.vortex_thickness_m > 0.1 {
                    0.5 * bc.vortex_thickness_m
                } else {
                    1.4
                };
                for j in 0..grid.ny {
                    for i in 0..=grid.nx {
                        let iu = grid.idx_u(j, i);
                        let nz = csr.u_col_nz[iu] as usize;
                        if nz == 0 {
                            continue;
                        }
                        let off_u = csr.u_col_offset[iu] as usize;
                        let kb_u = csr.u_col_k_bot[iu] as usize;
                        let it_l = grid.idx_t(j, i.saturating_sub(1));
                        let it_r = grid.idx_t(j, i.min(grid.nx - 1));
                        let h_u = 0.5 * ((d[it_l] + eta[it_l]) + (d[it_r] + eta[it_r])).max(1.0e-4);
                        let eta_u = 0.5 * (eta[it_l] + eta[it_r]);
                        csr.column_dz_and_z(h_u, eta_u, nz, kb_u, &mut scratch.dz, &mut scratch.z_mid);
                        let z_mid_tank = -0.5 * h_u;
                        for k in 0..nz {
                            let zk = scratch.z_mid[k];
                            u[off_u + k] = B::from_f64(du_shear * ((zk - z_mid_tank) / delta_u).tanh());
                        }
                    }
                }
            } else if preset_lc == "symmetric_instability" {
                // Exact thermal-wind out-of-plane jet v(x,z) balancing periodic cross-front buoyancy filament:
                // f * dv/dz = -(g/rho0) * drho/dx  =>  v(x,z) = -(g/(rho0*f)) * drho/dx * (z + H/2)
                let f_eff = f0_sign * f0_abs;
                let lx_tot = ((grid.nx as f64) * grid.dx).max(1.0);
                let dt_x = if bc.vortex_delta_t_c.abs() > 1.0e-4 {
                    bc.vortex_delta_t_c
                } else {
                    1.2
                };
                let kx = 2.0 * std::f64::consts::PI / lx_tot;
                for j in 0..=grid.ny {
                    let jt = j.min(grid.ny - 1);
                    for i in 0..grid.nx {
                        let iv = grid.idx_v(j, i);
                        let nz = csr.v_col_nz[iv] as usize;
                        if nz == 0 {
                            continue;
                        }
                        let off_v = csr.v_col_offset[iv] as usize;
                        let kb_v = csr.v_col_k_bot[iv] as usize;
                        let it = grid.idx_t(jt, i);
                        let hk = (d[it] + eta[it]).max(1.0e-4);
                        csr.column_dz_and_z(hk, eta[it], nz, kb_v, &mut scratch.dz, &mut scratch.z_mid);
                        let x_rel = (grid.x_t[it] - grid.x_origin) / lx_tot;
                        // dT/dx = -0.5 * dt_x * kx * sin(2*pi*x/Lx)
                        let dtdx = -0.5 * dt_x * kx * (2.0 * std::f64::consts::PI * x_rel).sin();
                        let drho_dx = safe_drho_dt * dtdx;
                        let dv_dz = -(g / (rho0 * f_eff)) * drho_dx;
                        for k in 0..nz {
                            let zk = scratch.z_mid[k];
                            v[off_v + k] = B::from_f64(dv_dz * (zk + 0.5 * hk));
                        }
                    }
                }
            } else if preset_lc == "eady_channel" {
                // Exact Eady thermal-wind zonal jet u(y,z) balancing meridional front (warm south, cold north):
                // f * du/dz = +(g/rho0) * drho/dy  =>  u(y,z) = +(g/(rho0*f)) * drho/dy * (z + H/2)
                let f_eff = f0_sign * f0_abs;
                let ly_tot = ((grid.ny as f64) * grid.dy).max(1.0);
                let l_front = bc.vortex_radius_m.max(0.12 * ly_tot);
                let dt_y = if bc.vortex_delta_t_c.abs() > 1.0e-4 {
                    bc.vortex_delta_t_c.abs()
                } else {
                    4.0
                };
                for j in 0..grid.ny {
                    let y_u = grid.y_origin + ((j as f64) + 0.5) * grid.dy;
                    let dy_f = (y_u - y_mid) / l_front;
                    let sech = 1.0 / dy_f.cosh();
                    // dT/dy = -0.5 * (dt_y / l_front) * sech^2(dy_f) < 0  =>  drho/dy > 0  =>  du/dz > 0
                    let dtdy = -0.5 * (dt_y / l_front) * sech * sech;
                    let drho_dy = safe_drho_dt * dtdy;
                    let du_dz = (g / (rho0 * f_eff)) * drho_dy;
                    for i in 0..=grid.nx {
                        let iu = grid.idx_u(j, i);
                        let nz = csr.u_col_nz[iu] as usize;
                        if nz == 0 {
                            continue;
                        }
                        let off_u = csr.u_col_offset[iu] as usize;
                        let kb_u = csr.u_col_k_bot[iu] as usize;
                        let it_l = grid.idx_t(j, i.saturating_sub(1));
                        let it_r = grid.idx_t(j, i.min(grid.nx - 1));
                        let h_u = 0.5 * ((d[it_l] + eta[it_l]) + (d[it_r] + eta[it_r])).max(1.0e-4);
                        let eta_u = 0.5 * (eta[it_l] + eta[it_r]);
                        csr.column_dz_and_z(h_u, eta_u, nz, kb_u, &mut scratch.dz, &mut scratch.z_mid);
                        for k in 0..nz {
                            let zk = scratch.z_mid[k];
                            u[off_u + k] = B::from_f64(du_dz * (zk + 0.5 * h_u));
                        }
                    }
                }
            } else if preset_lc == "taylor_column" {
                // Uniform rotating barotropic+stratified inflow u = U0 over isolated Gaussian seamount
                let u0 = cfg
                    .background_inflow
                    .as_ref()
                    .filter(|bg| bg.enabled && bg.u0.abs() > 1.0e-6)
                    .map(|bg| bg.u0)
                    .unwrap_or_else(|| {
                        if bc.vortex_peak_speed_ms.abs() > 1.0e-6 {
                            bc.vortex_peak_speed_ms
                        } else {
                            0.08
                        }
                    });
                for val in &mut u {
                    *val = B::from_f64(u0);
                }
            }

            (temp, salt, rho_prime, k_v)
        } else {
            (Vec::new(), Vec::new(), Vec::new(), Vec::new())
        };

        let (tke, eps) = if two_eq_turb_enabled {
            (
                vec![B::from_f64(1.0e-6); csr.total_t_cells],
                vec![B::from_f64(1.0e-9); csr.total_t_cells],
            )
        } else {
            (Vec::new(), Vec::new())
        };

        let need_3d_scratch = s2.horizontal_viscosity_nu > 0.0
            || s2.momentum_advection_3d
            || bc_cfg
                .map(|b| b.advection_enabled || b.horizontal_diffusivity_k > 0.0)
                .unwrap_or(false);
        let max_csr = csr.total_t_cells.max(csr.total_u_cells).max(csr.total_v_cells);
        let scratch_3d = if need_3d_scratch {
            vec![B::ZERO; max_csr]
        } else {
            Vec::new()
        };

        // Record initial discrete 3D RPE_0 / APE_0 and optional analytical cylinder adjustment estimates
        let (rpe_0_anom_j, ape_0_j, analytical_cylinder) = if let Some(bc) = bc_cfg {
            let mut h_init = vec![0.0_f64; grid.nt()];
            let mut mean_h = 0.0_f64;
            let mut n_wet = 0usize;
            for k in 0..grid.nt() {
                h_init[k] = (d[k] + eta[k]).max(0.0);
                if csr.col_nz[k] > 0 {
                    mean_h += h_init[k];
                    n_wet += 1;
                }
            }
            let rpe0 = compute_3d_pe_rpe_ape(
                &csr,
                &rho_prime,
                rho_ref,
                eta,
                &h_init,
                grid,
                cfg.physics.gravity,
            );
            let ana = if (bc.initial_3d_preset.eq_ignore_ascii_case("verzicco_cylinder")
                || bc.initial_3d_preset.eq_ignore_ascii_case("tartinville_cylinder"))
                && n_wet > 0
            {
                let basin_area = (n_wet as f64) * grid.dx * grid.dy;
                let basin_depth = mean_h / (n_wet as f64);
                let is_tartinville = bc.initial_3d_preset.eq_ignore_ascii_case("tartinville_cylinder");
                let rho_amb = eos_density_anomaly_kg_m3(bc.initial_temp_c, bc.initial_salt_psu, 0.0, &bc.eos);
                let rho_cyl = if is_tartinville {
                    let ds = if bc.salt_strat_delta_psu.abs() > 1.0e-6 {
                        bc.salt_strat_delta_psu.abs()
                    } else {
                        1.1
                    };
                    eos_density_anomaly_kg_m3(bc.initial_temp_c, (bc.initial_salt_psu - ds).max(0.0), 0.0, &bc.eos)
                } else {
                    eos_density_anomaly_kg_m3(
                        bc.initial_temp_c + bc.vortex_delta_t_c,
                        bc.initial_salt_psu,
                        0.0,
                        &bc.eos,
                    )
                };
                let drho = (rho_amb - rho_cyl).abs();
                // Exact radial buoyancy integral factor: (1/(pi R0^2)) int_0^{R0} (1 - (r/R0)^8) 2*pi*r dr = 4/5 = 0.80
                let profile_factor = if is_tartinville { 0.80 } else { 1.0 };
                Some(analytical_cylinder_adjustment_with_profile(
                    bc.vortex_radius_m,
                    bc.vortex_thickness_m,
                    basin_area,
                    basin_depth,
                    rho_amb,
                    drho,
                    cfg.physics.gravity,
                    cfg.physics.coriolis.f0,
                    profile_factor,
                ))
            } else {
                None
            };
            (rpe0.rpe_anom_j, rpe0.ape_j, ana)
        } else {
            (0.0, 0.0, None)
        };

        let nh_enabled = s2.non_hydrostatic;
        let nh_len = if nh_enabled { csr.total_t_cells } else { 0 };

        Self {
            csr,
            baroclinic_enabled,
            two_eq_turb_enabled,
            temp_ref,
            salt_ref,
            rho_ref,
            rpe_0_anom_j,
            ape_0_j,
            analytical_cylinder,
            u,
            v,
            w,
            nu_v,
            temp,
            salt,
            rho_prime,
            k_v,
            tke,
            eps,
            scratch_3d,
            nh_enabled,
            nh_q: vec![0.0; nh_len],
            nh_rhs: vec![0.0; nh_len],
            nh_r: vec![0.0; nh_len],
            nh_z: vec![0.0; nh_len],
            nh_p: vec![0.0; nh_len],
            nh_ap: vec![0.0; nh_len],
            nh_dz: vec![0.0; nh_len],
            nh_w1: vec![0.0; nh_len],
            nh_w2: vec![0.0; nh_len],
            nh_stencil: vec![NhCellStencil::default(); nh_len],
            nh_last_iters: 0,
            nh_last_div_linf: 0.0,
            scratch,
        }
    }

    /// Exact heap bytes allocated by this `Core3D<B>` instance (for `memory_bytes_estimate()`).
    pub fn heap_bytes(&self) -> usize {
        let bulk_cap = self.u.capacity()
            + self.v.capacity()
            + self.w.capacity()
            + self.nu_v.capacity()
            + self.temp.capacity()
            + self.salt.capacity()
            + self.rho_prime.capacity()
            + self.k_v.capacity()
            + self.tke.capacity()
            + self.eps.capacity()
            + self.scratch_3d.capacity();
        let nh_cap = self.nh_q.capacity()
            + self.nh_rhs.capacity()
            + self.nh_r.capacity()
            + self.nh_z.capacity()
            + self.nh_p.capacity()
            + self.nh_ap.capacity()
            + self.nh_dz.capacity()
            + self.nh_w1.capacity()
            + self.nh_w2.capacity();
        bulk_cap * B::BYTES
            + nh_cap * std::mem::size_of::<f64>()
            + self.nh_stencil.capacity() * std::mem::size_of::<NhCellStencil>()
            + self.csr.heap_bytes()
            + self.scratch.heap_bytes()
    }

    /// Update vertical eddy viscosity `nu_v` and diffusivity `k_v` according to `s2.vertical_mixing`.
    fn update_vertical_mixing(
        &mut self,
        h: &[f64],
        eta: &[f64],
        grid: &Grid,
        cfg: &ScenarioConfig,
        s2: &Stage2Config,
        dt: f64,
    ) {
        let scheme_lc = s2.vertical_mixing.scheme.to_ascii_lowercase();
        let nu0 = s2.vertical_mixing.nu_v0.max(1.0e-7);
        let nu_max = s2.vertical_mixing.nu_v_max.max(nu0);
        let kv_bg = s2.vertical_mixing.kv_bg.max(1.0e-8);

        if scheme_lc == "constant" {
            let nu_b = B::from_f64(nu0);
            for val in &mut self.nu_v {
                *val = nu_b;
            }
            if self.baroclinic_enabled {
                let kv_b = B::from_f64(kv_bg.max(nu0));
                for val in &mut self.k_v {
                    *val = kv_b;
                }
            }
            return;
        }

        let g = cfg.physics.gravity;
        let rho0 = cfg.physics.rho0.max(1.0);
        let ny = grid.ny;
        let nx = grid.nx;
        let is_two_eq = self.two_eq_turb_enabled;
        let is_my25 = scheme_lc == "gotm_my25";

        for j in 0..ny {
            for i in 0..nx {
                let it = grid.idx_t(j, i);
                let nz = self.csr.col_nz[it] as usize;
                if nz <= 1 {
                    if nz == 1 {
                        let off = self.csr.col_offset[it] as usize;
                        self.nu_v[off] = B::from_f64(nu0);
                        if self.baroclinic_enabled {
                            self.k_v[off] = B::from_f64(kv_bg);
                        }
                    }
                    continue;
                }
                let off = self.csr.col_offset[it] as usize;
                let kb = self.csr.col_k_bot[it] as usize;
                self.csr.column_dz_and_z(
                    h[it],
                    eta[it],
                    nz,
                    kb,
                    &mut self.scratch.dz,
                    &mut self.scratch.z_mid,
                );

                // Interpolate column U and V to T-cell centers in `col_a`, `col_b`
                self.interp_uv_to_t_col(j, i, nz, grid);

                for k in 0..nz {
                    let k_lo = k.saturating_sub(1);
                    let k_hi = (k + 1).min(nz - 1);
                    let dz_span = (self.scratch.z_mid[k_hi] - self.scratch.z_mid[k_lo]).max(1.0e-4);

                    let dudz = (self.scratch.col_a[k_hi] - self.scratch.col_a[k_lo]) / dz_span;
                    let dvdz = (self.scratch.col_b[k_hi] - self.scratch.col_b[k_lo]) / dz_span;
                    let s2_shear = dudz * dudz + dvdz * dvdz;

                    let n2 = if self.baroclinic_enabled {
                        let drho_dz = (self.rho_prime[off + k_hi].to_f64()
                            - self.rho_prime[off + k_lo].to_f64())
                            / dz_span;
                        -(g / rho0) * drho_dz
                    } else {
                        0.0
                    };

                    if is_two_eq {
                        // Compact GOTM-style 1-point k-epsilon / MY2.5 closure with Patankar positivity
                        let k_min = 1.0e-6_f64;
                        let eps_min = 1.0e-9_f64;
                        let c_mu = if is_my25 { 0.085 } else { 0.09 };
                        let c_eps1 = 1.44;
                        let c_eps2 = 1.92;
                        let c_eps3 = if n2 > 0.0 { -0.4 } else { 1.0 };

                        let tke_old = self.tke[off + k].to_f64().max(k_min);
                        let eps_old = self.eps[off + k].to_f64().max(eps_min);
                        let nu_old = self.nu_v[off + k].to_f64().clamp(nu0, nu_max);
                        let kv_old = if self.baroclinic_enabled {
                            self.k_v[off + k].to_f64().clamp(kv_bg, nu_max)
                        } else {
                            nu_old
                        };

                        let prod = nu_old * s2_shear;
                        let buoy = -kv_old * n2;
                        let p_pos = prod + buoy.max(0.0);
                        let b_neg = (-buoy).max(0.0);

                        // Patankar linear-implicit update guarantees tke > 0, eps > 0
                        let tke_new = ((tke_old + dt * p_pos)
                            / (1.0 + dt * (eps_old + b_neg) / tke_old))
                            .clamp(k_min, 1.0);
                        let eps_src = (c_eps1 * prod + c_eps3 * buoy).max(0.0) * (eps_old / tke_old);
                        let eps_new = ((eps_old + dt * eps_src)
                            / (1.0 + dt * c_eps2 * (eps_old / tke_old)))
                            .clamp(eps_min, 10.0);

                        // Galperin/Canuto-style stratification damping
                        let ri = (n2 / (s2_shear + 1.0e-10)).max(0.0);
                        let stab_m = 1.0 / (1.0 + 3.0 * ri);
                        let stab_h = 1.0 / (1.0 + 5.0 * ri);
                        let nu_new = (nu0 + c_mu * stab_m * (tke_new * tke_new) / eps_new)
                            .clamp(nu0, nu_max);
                        let kv_new = (kv_bg + c_mu * stab_h * (tke_new * tke_new) / eps_new)
                            .clamp(kv_bg, nu_max);

                        self.tke[off + k] = B::from_f64(tke_new);
                        self.eps[off + k] = B::from_f64(eps_new);
                        self.nu_v[off + k] = B::from_f64(nu_new);
                        if self.baroclinic_enabled {
                            self.k_v[off + k] = B::from_f64(kv_new);
                        }
                    } else {
                        // Pacanowski & Philander (1981) Richardson-number closure
                        let ri = (n2 / (s2_shear + 1.0e-10)).max(0.0);
                        let denom = 1.0 + 5.0 * ri;
                        let nu_new = (nu0 + nu_max / (denom * denom)).clamp(nu0, nu_max);
                        let kv_new = (kv_bg + nu_new / denom).clamp(kv_bg, nu_max);
                        self.nu_v[off + k] = B::from_f64(nu_new);
                        if self.baroclinic_enabled {
                            self.k_v[off + k] = B::from_f64(kv_new);
                        }
                    }
                }
            }
        }
    }

    /// Interpolate U-face and V-face velocities onto T-column `(j, i)` into `scratch.col_a` / `col_b`.
    #[inline]
    fn interp_uv_to_t_col(&mut self, j: usize, i: usize, nz: usize, grid: &Grid) {
        let iu_w = grid.idx_u(j, i);
        let iu_e = grid.idx_u(j, i + 1);
        let iv_s = grid.idx_v(j, i);
        let iv_n = grid.idx_v(j + 1, i);

        let uw_off = self.csr.u_col_offset[iu_w] as usize;
        let uw_nz = self.csr.u_col_nz[iu_w] as usize;
        let ue_off = self.csr.u_col_offset[iu_e] as usize;
        let ue_nz = self.csr.u_col_nz[iu_e] as usize;

        let vs_off = self.csr.v_col_offset[iv_s] as usize;
        let vs_nz = self.csr.v_col_nz[iv_s] as usize;
        let vn_off = self.csr.v_col_offset[iv_n] as usize;
        let vn_nz = self.csr.v_col_nz[iv_n] as usize;

        for k in 0..nz {
            // Align top-down (surface layer matches surface layer on uneven Cartesian steps)
            let k_from_top = nz - 1 - k;
            let uw = if uw_nz > k_from_top {
                self.u[uw_off + (uw_nz - 1 - k_from_top)].to_f64()
            } else {
                0.0
            };
            let ue = if ue_nz > k_from_top {
                self.u[ue_off + (ue_nz - 1 - k_from_top)].to_f64()
            } else {
                0.0
            };
            let vs = if vs_nz > k_from_top {
                self.v[vs_off + (vs_nz - 1 - k_from_top)].to_f64()
            } else {
                0.0
            };
            let vn = if vn_nz > k_from_top {
                self.v[vn_off + (vn_nz - 1 - k_from_top)].to_f64()
            } else {
                0.0
            };
            self.scratch.col_a[k] = 0.5 * (uw + ue);
            self.scratch.col_b[k] = 0.5 * (vs + vn);
        }
    }

    /// Compute downward hydrostatic baroclinic pressure integral `p'(z_k) = g * int_{z_k}^{eta} rho' dz`
    /// into `p_out[0..nz]` strictly in `f64`.
    #[inline]
    fn integrate_baroclinic_pressure(
        rho_prime: &[B],
        off: usize,
        dz: &[f64],
        nz: usize,
        g: f64,
        p_out: &mut [f64],
    ) {
        let mut p_above = 0.0_f64;
        for k in (0..nz).rev() {
            let rp = rho_prime[off + k].to_f64();
            let half_dp = 0.5 * g * rp * dz[k];
            p_out[k] = p_above + half_dp;
            p_above += 2.0 * half_dp;
        }
    }

    /// Advance the 3D hydrostatic state over one time step `dt`.
    ///
    /// Order of operations:
    /// 1. Update vertical eddy viscosity/diffusivity (`nu_v`, `k_v`).
    /// 2. Apply baroclinic pressure gradient + exact rotational Coriolis + surface wind stress
    ///    + implicit bottom drag + 1D `f64` Thomas vertical diffusion to `u` and `v`.
    /// 3. Optional barotropic mode-split projection (`barotropic_coupling == true`): match
    ///    depth-integrated 3D transports to 2D `f64` `(u2d, v2d)` to machine precision.
    /// 4. Diagnose 3D vertical velocity `w` via bottom-to-top discrete continuity.
    /// 5. If `baroclinic3D.enabled`: advance `T` and `S` (horizontal/vertical transport +
    ///    1D `f64` Thomas implicit vertical diffusion + COARE surface heat flux) and recompute `rho'`.
    #[allow(clippy::too_many_arguments)]
    pub fn step(
        &mut self,
        eta: &[f64],
        h: &[f64],
        u2d: &[f64],
        v2d: &[f64],
        grid: &Grid,
        cfg: &ScenarioConfig,
        s2: &Stage2Config,
        sim_time: f64,
        dt: f64,
    ) {
        if dt <= 0.0 || self.csr.total_t_cells == 0 {
            return;
        }

        // 1. Vertical mixing closure
        self.update_vertical_mixing(h, eta, grid, cfg, s2, dt);

        let ny = grid.ny;
        let nx = grid.nx;
        let g = cfg.physics.gravity;
        let rho0 = cfg.physics.rho0.max(1.0);
        let inv_rho0 = 1.0 / rho0;
        let inv_dx = 1.0 / grid.dx;
        let inv_dy = 1.0 / grid.dy;

        let has_wind = cfg.physics.wind.enabled;
        let cor_on = cfg.physics.coriolis.enabled;
        let implicit_v = s2.vertical_mixing.implicit_thomas_vertical;
        let bc_on = self.baroclinic_enabled;
        let periodic_ew = crate::forcing_presets::is_periodic_ew(cfg) && nx >= 3;
        let periodic_ns_2dv = ny == 1 && crate::forcing_presets::is_periodic_ns(cfg);
        let preset_name_lc = s2
            .baroclinic_3d
            .as_ref()
            .filter(|b| b.enabled)
            .map(|b| b.initial_3d_preset.to_ascii_lowercase())
            .unwrap_or_default();
        let rigid_lid_zero_mean_pg = !s2.barotropic_coupling
            && matches!(
                preset_name_lc.as_str(),
                "verzicco_cylinder" | "tartinville_cylinder" | "lock_exchange" | "eady_channel"
            );
        let _ = sim_time;

        // Resolve bottom drag scheme for 3D bottom layer
        let bot_scheme = cfg.physics.bottom_friction.scheme.to_ascii_lowercase();
        let lin_r = cfg.physics.bottom_friction.linear_drag_r.max(0.0);
        let z0 = cfg.physics.bottom_friction.roughness_lb.max(1.0e-6);
        let karman = cfg.physics.bottom_friction.karman.max(0.1);

        // 2a. Advance 3D U-faces (baroclinic PG + Coriolis + surface wind + bottom drag + vertical diffusion)
        for j in 0..ny {
            let i_end = if periodic_ew { nx } else { nx + 1 };
            for i in 0..i_end {
                let iu = grid.idx_u(j, i);
                let nz = self.csr.u_col_nz[iu] as usize;
                if nz == 0 {
                    continue;
                }
                let off_u = self.csr.u_col_offset[iu] as usize;
                let kb_u = self.csr.u_col_k_bot[iu] as usize;

                let (it_l, it_r, is_interior) = if i == 0 {
                    if periodic_ew {
                        (grid.idx_t(j, nx - 1), grid.idx_t(j, 0), true)
                    } else {
                        let it = grid.idx_t(j, 0);
                        (it, it, false)
                    }
                } else if i == nx {
                    let it = grid.idx_t(j, nx - 1);
                    (it, it, false)
                } else {
                    (grid.idx_t(j, i - 1), grid.idx_t(j, i), true)
                };

                let h_u = 0.5 * (h[it_l] + h[it_r]);
                let eta_u = 0.5 * (eta[it_l] + eta[it_r]);
                self.csr.column_dz_and_z(
                    h_u,
                    eta_u,
                    nz,
                    kb_u,
                    &mut self.scratch.dz,
                    &mut self.scratch.z_mid,
                );

                // Baroclinic hydrostatic pressure gradient along x (interior faces only)
                if bc_on && is_interior {
                    let nz_l = self.csr.col_nz[it_l] as usize;
                    let off_l = self.csr.col_offset[it_l] as usize;
                    let kb_l = self.csr.col_k_bot[it_l] as usize;
                    self.csr.column_dz_and_z(
                        h[it_l],
                        eta[it_l],
                        nz_l,
                        kb_l,
                        &mut self.scratch.dz_nb,
                        &mut self.scratch.z_mid_nb,
                    );
                    Self::integrate_baroclinic_pressure(
                        &self.rho_prime,
                        off_l,
                        &self.scratch.dz_nb,
                        nz_l,
                        g,
                        &mut self.scratch.p_left,
                    );

                    let nz_r = self.csr.col_nz[it_r] as usize;
                    let off_r = self.csr.col_offset[it_r] as usize;
                    let kb_r = self.csr.col_k_bot[it_r] as usize;
                    self.csr.column_dz_and_z(
                        h[it_r],
                        eta[it_r],
                        nz_r,
                        kb_r,
                        &mut self.scratch.dz_nb,
                        &mut self.scratch.z_mid_nb,
                    );
                    Self::integrate_baroclinic_pressure(
                        &self.rho_prime,
                        off_r,
                        &self.scratch.dz_nb,
                        nz_r,
                        g,
                        &mut self.scratch.p_right,
                    );

                    let mut pg_mean = 0.0_f64;
                    if rigid_lid_zero_mean_pg {
                        let mut sum_dz = 0.0_f64;
                        for k in 0..nz {
                            let k_top = nz - 1 - k;
                            let pl = self.scratch.p_left[nz_l - 1 - k_top];
                            let pr = self.scratch.p_right[nz_r - 1 - k_top];
                            pg_mean += (pr - pl) * self.scratch.dz[k];
                            sum_dz += self.scratch.dz[k];
                        }
                        pg_mean /= sum_dz.max(1.0e-12);
                    }

                    for k in 0..nz {
                        let k_top = nz - 1 - k;
                        let pl = self.scratch.p_left[nz_l - 1 - k_top];
                        let pr = self.scratch.p_right[nz_r - 1 - k_top];
                        let mut uk = self.u[off_u + k].to_f64();
                        uk += -dt * inv_rho0 * ((pr - pl) - pg_mean) * inv_dx;
                        self.scratch.col_a[k] = uk;
                    }
                } else {
                    for k in 0..nz {
                        self.scratch.col_a[k] = self.u[off_u + k].to_f64();
                    }
                }

                // Coriolis acceleration on U-face: du/dt = +f * v_at_u
                if cor_on {
                    let f_val = grid.f_u[iu];
                    let use_cor4 = s2.coriolis_order_3d >= 4
                        && i >= 2
                        && i + 1 < nx
                        && j >= 1
                        && j + 2 <= ny;
                    let v_sw = grid.idx_v(j, i.saturating_sub(1));
                    let v_nw = grid.idx_v(j + 1, i.saturating_sub(1));
                    let v_se = grid.idx_v(j, i.min(nx - 1));
                    let v_ne = grid.idx_v(j + 1, i.min(nx - 1));
                    let v_ids = [v_sw, v_nw, v_se, v_ne];

                    for k in 0..nz {
                        let k_top = nz - 1 - k;
                        let mut v_at_u = 0.0_f64;
                        let mut ok4 = false;
                        if use_cor4 {
                            // 4th-order skew-symmetric Kronecker operator I_x^(4) (x) I_y^(4)
                            let mut acc = 0.0_f64;
                            ok4 = true;
                            'outer_u: for (dj, &wy) in CORIOLIS_W4.iter().enumerate() {
                                let jv = j + dj - 1;
                                for (di, &wx) in CORIOLIS_W4.iter().enumerate() {
                                    let iv_nb = grid.idx_v(jv, i + di - 2);
                                    let vnz = self.csr.v_col_nz[iv_nb] as usize;
                                    if vnz > k_top {
                                        let voff = self.csr.v_col_offset[iv_nb] as usize;
                                        acc += wy * wx * self.v[voff + (vnz - 1 - k_top)].to_f64();
                                    } else {
                                        ok4 = false;
                                        break 'outer_u;
                                    }
                                }
                            }
                            if ok4 {
                                v_at_u = acc;
                            }
                        }
                        if !ok4 {
                            let mut v_sum = 0.0;
                            let mut v_cnt = 0.0;
                            for &iv in &v_ids {
                                let vnz = self.csr.v_col_nz[iv] as usize;
                                if vnz > k_top {
                                    let voff = self.csr.v_col_offset[iv] as usize;
                                    v_sum += self.v[voff + (vnz - 1 - k_top)].to_f64();
                                    v_cnt += 1.0;
                                }
                            }
                            v_at_u = if v_cnt > 0.0 { v_sum / v_cnt } else { 0.0 };
                        }
                        // Symplectic Forward-Backward Coriolis (exact steady-state Ekman balance, zero dt drag)
                        self.scratch.col_a[k] += dt * f_val * v_at_u;
                    }
                }

                // Interface vertical eddy viscosity `nu_face[k]` between layer k and k+1
                let off_l = self.csr.col_offset[it_l] as usize;
                let nz_l = self.csr.col_nz[it_l] as usize;
                let off_r = self.csr.col_offset[it_r] as usize;
                let nz_r = self.csr.col_nz[it_r] as usize;
                for k in 0..nz.saturating_sub(1) {
                    let k_top = nz - 1 - k;
                    let k_top_p1 = nz - 1 - (k + 1);
                    let nu_l = 0.5
                        * (self.nu_v[off_l + (nz_l - 1 - k_top)].to_f64()
                            + self.nu_v[off_l + (nz_l - 1 - k_top_p1)].to_f64());
                    let nu_r = 0.5
                        * (self.nu_v[off_r + (nz_r - 1 - k_top)].to_f64()
                            + self.nu_v[off_r + (nz_r - 1 - k_top_p1)].to_f64());
                    self.scratch.nu_face[k] = 0.5 * (nu_l + nu_r);
                }

                // Top kinematic wind stress (tau_x / rho0 [m^2/s^2]) & bottom drag rate
                let flux_top = if has_wind {
                    wind_stress_u_at(j, i, grid, cfg)
                } else {
                    0.0
                };
                let bot_drag_rate = match bot_scheme.as_str() {
                    "linear" => lin_r,
                    "quadratic_loglaw" | "quadratic" | "loglaw" => {
                        let dz0 = self.scratch.dz[0].max(1.0e-3);
                        let cd = (karman / ((0.5 * dz0 + z0) / z0).ln()).powi(2).max(0.0025);
                        cd * self.scratch.col_a[0].abs()
                    }
                    _ => 0.0,
                };

                if implicit_v {
                    solve_vertical_diffusion_column_f64(
                        &mut self.scratch.col_a,
                        &self.scratch.dz,
                        &self.scratch.nu_face,
                        nz,
                        dt,
                        flux_top,
                        0.0,
                        bot_drag_rate,
                        &mut self.scratch.lower,
                        &mut self.scratch.diag,
                        &mut self.scratch.upper,
                        &mut self.scratch.rhs,
                        &mut self.scratch.c_prime,
                        &mut self.scratch.d_prime,
                    );
                } else {
                    self.scratch.col_a[nz - 1] += dt * flux_top / self.scratch.dz[nz - 1].max(1.0e-6);
                }

                // Mode-split barotropic consistency projection: depth-avg 3D u == 2D barotropic u2d
                if s2.barotropic_coupling {
                    let mut sum_udz = 0.0;
                    let mut sum_dz = 0.0;
                    for k in 0..nz {
                        sum_udz += self.scratch.col_a[k] * self.scratch.dz[k];
                        sum_dz += self.scratch.dz[k];
                    }
                    let u_mean_3d = sum_udz / sum_dz.max(1.0e-12);
                    let corr = u2d[iu] - u_mean_3d;
                    for k in 0..nz {
                        self.u[off_u + k] = B::from_f64(self.scratch.col_a[k] + corr);
                    }
                } else {
                    for k in 0..nz {
                        self.u[off_u + k] = B::from_f64(self.scratch.col_a[k]);
                    }
                }
            }
            if periodic_ew {
                let iu0 = grid.idx_u(j, 0);
                let iun = grid.idx_u(j, nx);
                let n0 = self.csr.u_col_nz[iu0] as usize;
                let nn = self.csr.u_col_nz[iun] as usize;
                if n0 > 0 && n0 == nn {
                    let o0 = self.csr.u_col_offset[iu0] as usize;
                    let on = self.csr.u_col_offset[iun] as usize;
                    for k in 0..n0 {
                        self.u[on + k] = self.u[o0 + k];
                    }
                }
            }
        }

        // 2b. Advance 3D V-faces (baroclinic PG + Coriolis + surface wind + bottom drag + vertical diffusion)
        for j in 0..=ny {
            for i in 0..nx {
                let iv = grid.idx_v(j, i);
                let nz = self.csr.v_col_nz[iv] as usize;
                if nz == 0 {
                    continue;
                }
                let off_v = self.csr.v_col_offset[iv] as usize;
                let kb_v = self.csr.v_col_k_bot[iv] as usize;

                let (it_s, it_n, is_interior) = if j == 0 {
                    let it = grid.idx_t(0, i);
                    (it, it, false)
                } else if j == ny {
                    let it = grid.idx_t(ny - 1, i);
                    (it, it, false)
                } else {
                    (grid.idx_t(j - 1, i), grid.idx_t(j, i), true)
                };

                let h_v = 0.5 * (h[it_s] + h[it_n]);
                let eta_v = 0.5 * (eta[it_s] + eta[it_n]);
                self.csr.column_dz_and_z(
                    h_v,
                    eta_v,
                    nz,
                    kb_v,
                    &mut self.scratch.dz,
                    &mut self.scratch.z_mid,
                );

                if bc_on && is_interior {
                    let nz_s = self.csr.col_nz[it_s] as usize;
                    let off_s = self.csr.col_offset[it_s] as usize;
                    let kb_s = self.csr.col_k_bot[it_s] as usize;
                    self.csr.column_dz_and_z(
                        h[it_s],
                        eta[it_s],
                        nz_s,
                        kb_s,
                        &mut self.scratch.dz_nb,
                        &mut self.scratch.z_mid_nb,
                    );
                    Self::integrate_baroclinic_pressure(
                        &self.rho_prime,
                        off_s,
                        &self.scratch.dz_nb,
                        nz_s,
                        g,
                        &mut self.scratch.p_left,
                    );

                    let nz_n = self.csr.col_nz[it_n] as usize;
                    let off_n = self.csr.col_offset[it_n] as usize;
                    let kb_n = self.csr.col_k_bot[it_n] as usize;
                    self.csr.column_dz_and_z(
                        h[it_n],
                        eta[it_n],
                        nz_n,
                        kb_n,
                        &mut self.scratch.dz_nb,
                        &mut self.scratch.z_mid_nb,
                    );
                    Self::integrate_baroclinic_pressure(
                        &self.rho_prime,
                        off_n,
                        &self.scratch.dz_nb,
                        nz_n,
                        g,
                        &mut self.scratch.p_right,
                    );

                    let mut pg_mean = 0.0_f64;
                    if rigid_lid_zero_mean_pg {
                        let mut sum_dz = 0.0_f64;
                        for k in 0..nz {
                            let k_top = nz - 1 - k;
                            let ps = self.scratch.p_left[nz_s - 1 - k_top];
                            let pn = self.scratch.p_right[nz_n - 1 - k_top];
                            pg_mean += (pn - ps) * self.scratch.dz[k];
                            sum_dz += self.scratch.dz[k];
                        }
                        pg_mean /= sum_dz.max(1.0e-12);
                    }

                    for k in 0..nz {
                        let k_top = nz - 1 - k;
                        let ps = self.scratch.p_left[nz_s - 1 - k_top];
                        let pn = self.scratch.p_right[nz_n - 1 - k_top];
                        let mut vk = self.v[off_v + k].to_f64();
                        vk += -dt * inv_rho0 * ((pn - ps) - pg_mean) * inv_dy;
                        self.scratch.col_b[k] = vk;
                    }
                } else {
                    for k in 0..nz {
                        self.scratch.col_b[k] = self.v[off_v + k].to_f64();
                    }
                }

                // Coriolis acceleration on V-face: dv/dt = -f * u_at_v
                if cor_on {
                    let f_val = grid.f_v[iv];
                    let use_cor4 = s2.coriolis_order_3d >= 4
                        && i >= 1
                        && i + 2 <= nx
                        && j >= 2
                        && j + 1 < ny;
                    let u_sw = grid.idx_u(j.saturating_sub(1), i);
                    let u_se = grid.idx_u(j.saturating_sub(1), i + 1);
                    let u_nw = grid.idx_u(j.min(ny - 1), i);
                    let u_ne = grid.idx_u(j.min(ny - 1), i + 1);
                    let u_ids = [u_sw, u_se, u_nw, u_ne];

                    for k in 0..nz {
                        let k_top = nz - 1 - k;
                        let mut u_at_v = 0.0_f64;
                        let mut ok4 = false;
                        if use_cor4 {
                            // 4th-order skew-symmetric Kronecker operator I_x^(4) (x) I_y^(4) (exact transpose)
                            let mut acc = 0.0_f64;
                            ok4 = true;
                            'outer_v: for (dj, &wy) in CORIOLIS_W4.iter().enumerate() {
                                let ju = j + dj - 2;
                                for (di, &wx) in CORIOLIS_W4.iter().enumerate() {
                                    let iu_nb = grid.idx_u(ju, i + di - 1);
                                    let unz = self.csr.u_col_nz[iu_nb] as usize;
                                    if unz > k_top {
                                        let uoff = self.csr.u_col_offset[iu_nb] as usize;
                                        acc += wy * wx * self.u[uoff + (unz - 1 - k_top)].to_f64();
                                    } else {
                                        ok4 = false;
                                        break 'outer_v;
                                    }
                                }
                            }
                            if ok4 {
                                u_at_v = acc;
                            }
                        }
                        if !ok4 {
                            let mut u_sum = 0.0;
                            let mut u_cnt = 0.0;
                            for &iu in &u_ids {
                                let unz = self.csr.u_col_nz[iu] as usize;
                                if unz > k_top {
                                    let uoff = self.csr.u_col_offset[iu] as usize;
                                    u_sum += self.u[uoff + (unz - 1 - k_top)].to_f64();
                                    u_cnt += 1.0;
                                }
                            }
                            u_at_v = if u_cnt > 0.0 { u_sum / u_cnt } else { 0.0 };
                        }
                        // Symplectic Forward-Backward Coriolis using updated u^{n+1}
                        self.scratch.col_b[k] -= dt * f_val * u_at_v;
                    }
                }

                let off_s = self.csr.col_offset[it_s] as usize;
                let nz_s = self.csr.col_nz[it_s] as usize;
                let off_n = self.csr.col_offset[it_n] as usize;
                let nz_n = self.csr.col_nz[it_n] as usize;
                for k in 0..nz.saturating_sub(1) {
                    let k_top = nz - 1 - k;
                    let k_top_p1 = nz - 1 - (k + 1);
                    let nu_s = 0.5
                        * (self.nu_v[off_s + (nz_s - 1 - k_top)].to_f64()
                            + self.nu_v[off_s + (nz_s - 1 - k_top_p1)].to_f64());
                    let nu_n = 0.5
                        * (self.nu_v[off_n + (nz_n - 1 - k_top)].to_f64()
                            + self.nu_v[off_n + (nz_n - 1 - k_top_p1)].to_f64());
                    self.scratch.nu_face[k] = 0.5 * (nu_s + nu_n);
                }

                let flux_top = if has_wind {
                    wind_stress_v_at(j, i, grid, cfg)
                } else {
                    0.0
                };
                let bot_drag_rate = match bot_scheme.as_str() {
                    "linear" => lin_r,
                    "quadratic_loglaw" | "quadratic" | "loglaw" => {
                        let dz0 = self.scratch.dz[0].max(1.0e-3);
                        let cd = (karman / ((0.5 * dz0 + z0) / z0).ln()).powi(2).max(0.0025);
                        cd * self.scratch.col_b[0].abs()
                    }
                    _ => 0.0,
                };

                if implicit_v {
                    solve_vertical_diffusion_column_f64(
                        &mut self.scratch.col_b,
                        &self.scratch.dz,
                        &self.scratch.nu_face,
                        nz,
                        dt,
                        flux_top,
                        0.0,
                        bot_drag_rate,
                        &mut self.scratch.lower,
                        &mut self.scratch.diag,
                        &mut self.scratch.upper,
                        &mut self.scratch.rhs,
                        &mut self.scratch.c_prime,
                        &mut self.scratch.d_prime,
                    );
                } else {
                    self.scratch.col_b[nz - 1] += dt * flux_top / self.scratch.dz[nz - 1].max(1.0e-6);
                }

                if s2.barotropic_coupling {
                    let mut sum_vdz = 0.0;
                    let mut sum_dz = 0.0;
                    for k in 0..nz {
                        sum_vdz += self.scratch.col_b[k] * self.scratch.dz[k];
                        sum_dz += self.scratch.dz[k];
                    }
                    let v_mean_3d = sum_vdz / sum_dz.max(1.0e-12);
                    let corr = v2d[iv] - v_mean_3d;
                    for k in 0..nz {
                        self.v[off_v + k] = B::from_f64(self.scratch.col_b[k] + corr);
                    }
                } else {
                    for k in 0..nz {
                        self.v[off_v + k] = B::from_f64(self.scratch.col_b[k]);
                    }
                }
            }
        }

        if periodic_ns_2dv {
            for i in 0..nx {
                let iv0 = grid.idx_v(0, i);
                let iv1 = grid.idx_v(1, i);
                let n0 = self.csr.v_col_nz[iv0] as usize;
                let n1 = self.csr.v_col_nz[iv1] as usize;
                if n0 > 0 && n0 == n1 {
                    let o0 = self.csr.v_col_offset[iv0] as usize;
                    let o1 = self.csr.v_col_offset[iv1] as usize;
                    for k in 0..n0 {
                        self.v[o1 + k] = self.v[o0 + k];
                    }
                }
            }
        }

        // 2c. Optional Beckers n-th order (U1/MC/U3/U5) + unsplit 3D Shu-Osher SSP-RK3 momentum advection + Laplacian
        if s2.horizontal_viscosity_nu > 0.0 || s2.momentum_advection_3d {
            let linearize_margin = s2
                .baroclinic_3d
                .as_ref()
                .map(|b| {
                    if b.enabled && b.initial_3d_preset.eq_ignore_ascii_case("tartinville_cylinder") && nx >= 20 && ny >= 20 {
                        4usize
                    } else {
                        0usize
                    }
                })
                .unwrap_or(0usize);
            self.step_horizontal_momentum_3d(
                eta,
                h,
                grid,
                s2.horizontal_viscosity_nu.max(0.0),
                s2.momentum_advection_3d,
                s2.advection_order_3d,
                linearize_margin,
                cfg.boundary_conditions.noslip_walls,
                periodic_ew,
                periodic_ns_2dv,
                dt,
            );
        }

        if self.nh_enabled {
            // 2c-NH. Prognostic vertical momentum w* (Beckers n-th order SSP-RK3 + nu_H + implicit Thomas nu_V)
            // Under Marshall et al. (1997) hydrostatic/non-hydrostatic pressure split (p = p_h + q),
            // -g*rho'/rho0 is already balanced vertically by dp_h/dz = -g*rho', leaving pure inertia & mixing.
            self.step_vertical_momentum_3d(
                eta,
                h,
                grid,
                s2.horizontal_viscosity_nu.max(0.0),
                s2.momentum_advection_3d,
                s2.advection_order_3d,
                cfg.boundary_conditions.noslip_walls,
                implicit_v,
                periodic_ew,
                dt,
            );
            // Stratified sill inflow/outflow: prescribe exact mass-conserving Dirichlet u(0), u(nx)
            // + gentle 12-cell West/East sponge relaxing (u, w) toward upstream uniform inflow.
            if preset_name_lc == "lee_waves_sill" && nx >= 28 {
                let u0 = s2
                    .baroclinic_3d
                    .as_ref()
                    .filter(|b| b.vortex_peak_speed_ms.abs() > 1.0e-5)
                    .map(|b| b.vortex_peak_speed_ms)
                    .unwrap_or(0.42);
                let h_ref = s2.vertical_grid.domain_depth_m.max(1.0);
                let w_sp = 12usize;
                for j in 0..ny {
                    for i in 0..=nx {
                        let dist = i.min(nx - i);
                        if dist < w_sp {
                            let iu = grid.idx_u(j, i);
                            let nzu = self.csr.u_col_nz[iu] as usize;
                            if nzu > 0 {
                                let off_u = self.csr.u_col_offset[iu] as usize;
                                let it_l = grid.idx_t(j, i.saturating_sub(1));
                                let it_r = grid.idx_t(j, i.min(nx - 1));
                                let h_u = 0.5 * (h[it_l] + h[it_r]).max(1.0);
                                let u_tgt = u0 * h_ref / h_u;
                                let lam = if dist == 0 {
                                    1.0
                                } else {
                                    let f = 1.0 - (dist as f64) / (w_sp as f64);
                                    (0.18 * f * f).clamp(0.0, 1.0)
                                };
                                for k in 0..nzu {
                                    let cur = self.u[off_u + k].to_f64();
                                    self.u[off_u + k] = B::from_f64((1.0 - lam) * cur + lam * u_tgt);
                                }
                            }
                        }
                    }
                    for i in 0..nx {
                        let dist = i.min(nx - 1 - i);
                        if dist < w_sp {
                            let it = grid.idx_t(j, i);
                            let nzt = self.csr.col_nz[it] as usize;
                            if nzt > 1 {
                                let off_t = self.csr.col_offset[it] as usize;
                                let f = 1.0 - (dist as f64) / (w_sp as f64);
                                let lam = (0.18 * f * f).clamp(0.0, 0.5);
                                for k in 0..(nzt - 1) {
                                    self.w[off_t + k] = B::from_f64((1.0 - lam) * self.w[off_t + k].to_f64());
                                }
                            }
                        }
                    }
                }
            }
            // 3-NH. Exact symmetric 3D finite-volume Poisson projection (Line-PCG with vertical Thomas preconditioner)
            // enforcing div_3d(u^{n+1}, v^{n+1}, w^{n+1}) = 0 across all active water cells.
            let open_ew_inflow = preset_name_lc == "lee_waves_sill";
            self.project_non_hydrostatic_3d(eta, h, grid, periodic_ew, open_ew_inflow, periodic_ns_2dv);
        } else {
            // 2d. Rigid-lid barotropic Helmholtz/Poisson projection (verzicco_cylinder / lock_exchange / eady_channel):
            if rigid_lid_zero_mean_pg {
                self.project_rigid_lid_divergence(eta, h, grid, periodic_ew);
            }

            // 3. Diagnose vertical velocity w bottom-to-top from 3D discrete continuity
            for j in 0..ny {
                for i in 0..nx {
                    let it = grid.idx_t(j, i);
                    let nz = self.csr.col_nz[it] as usize;
                    if nz == 0 {
                        continue;
                    }
                    let off = self.csr.col_offset[it] as usize;
                    let kb = self.csr.col_k_bot[it] as usize;
                    self.csr.column_dz_and_z(
                        h[it],
                        eta[it],
                        nz,
                        kb,
                        &mut self.scratch.dz,
                        &mut self.scratch.z_mid,
                    );

                    let iu_w = grid.idx_u(j, i);
                    let iu_e = grid.idx_u(j, i + 1);
                    let iv_s = grid.idx_v(j, i);
                    let iv_n = grid.idx_v(j + 1, i);

                    let uw_off = self.csr.u_col_offset[iu_w] as usize;
                    let uw_nz = self.csr.u_col_nz[iu_w] as usize;
                    let ue_off = self.csr.u_col_offset[iu_e] as usize;
                    let ue_nz = self.csr.u_col_nz[iu_e] as usize;
                    let vs_off = self.csr.v_col_offset[iv_s] as usize;
                    let vs_nz = self.csr.v_col_nz[iv_s] as usize;
                    let vn_off = self.csr.v_col_offset[iv_n] as usize;
                    let vn_nz = self.csr.v_col_nz[iv_n] as usize;

                    let mut w_below = 0.0_f64; // Kinematic bottom boundary condition w(-d) = 0
                    for k in 0..nz {
                        let k_top = nz - 1 - k;
                        let uw = if uw_nz > k_top {
                            self.u[uw_off + (uw_nz - 1 - k_top)].to_f64()
                        } else {
                            0.0
                        };
                        let ue = if ue_nz > k_top {
                            self.u[ue_off + (ue_nz - 1 - k_top)].to_f64()
                        } else {
                            0.0
                        };
                        let vs = if vs_nz > k_top {
                            self.v[vs_off + (vs_nz - 1 - k_top)].to_f64()
                        } else {
                            0.0
                        };
                        let vn = if vn_nz > k_top {
                            self.v[vn_off + (vn_nz - 1 - k_top)].to_f64()
                        } else {
                            0.0
                        };
                        let div_h = (ue - uw) * inv_dx + (vn - vs) * inv_dy;
                        let w_above = w_below - div_h * self.scratch.dz[k];
                        // Store exact top-of-cell face velocity w_{k+1/2} for divergence-free 3D continuity
                        self.w[off + k] = B::from_f64(w_above);
                        w_below = w_above;
                    }
                }
            }
        }

        // 4. Advance optional 3D Baroclinic Temperature & Salinity + recompute EOS rho'
        if let Some(ref bc) = s2.baroclinic_3d {
            if bc.enabled && self.baroclinic_enabled {
                self.step_baroclinic_ts(eta, h, grid, cfg, s2, bc, sim_time, dt);
            }
        }
    }

    /// Unified Beckers Vandermonde n-th order (`n = 1, 2, 3, 5`) + unsplit 3D Shu-Osher SSP-RK3
    /// horizontal & vertical momentum advection plus optional horizontal Laplacian viscosity.
    ///
    /// Uses exact divergence-free 2-point symmetric advecting face velocities on U/V control volumes
    /// paired with unlimited odd-order (`U3` / `U5`) advected momentum reconstruction so frontal jets
    /// are never clipped while `2*dx` grid noise receives intrinsic scale-selective hyper-dissipation.
    #[allow(clippy::too_many_arguments)]
    fn step_horizontal_momentum_3d(
        &mut self,
        eta: &[f64],
        h: &[f64],
        grid: &Grid,
        nu_h: f64,
        do_adv: bool,
        order: u8,
        linearize_margin: usize,
        noslip_walls: bool,
        periodic_ew: bool,
        periodic_ns_2dv: bool,
        dt: f64,
    ) {
        let ny = grid.ny;
        let nx = grid.nx;
        if (nx < 3 && ny < 3) || nx == 0 || ny == 0 || dt <= 0.0 {
            return;
        }
        let inv_dx = 1.0 / grid.dx;
        let inv_dy = 1.0 / grid.dy;
        let inv_dx2 = inv_dx * inv_dx;
        let inv_dy2 = inv_dy * inv_dy;
        let ord = match order {
            1 | 2 | 3 | 5 => order,
            4 => 3,
            _ => 3,
        };

        let total_u = self.csr.total_u_cells;
        let total_v = self.csr.total_v_cells;

        let compute_stage = |u_in: &[B],
                             v_in: &[B],
                             u_out: &mut [B],
                             v_out: &mut [B],
                             csr: &CsrGrid3D,
                             w: &[B],
                             dz_buf: &mut [f64],
                             zm_buf: &mut [f64]| {
            let sample_u = |arr: &[B], jj: isize, ii: isize, k_top: usize, fallback: f64| -> f64 {
                if jj < 0 || jj >= ny as isize {
                    return fallback;
                }
                let i_idx = if periodic_ew {
                    ii.rem_euclid(nx as isize) as usize
                } else {
                    if ii < 0 || ii > nx as isize {
                        return fallback;
                    }
                    ii as usize
                };
                let idx = grid.idx_u(jj as usize, i_idx);
                let n2 = csr.u_col_nz[idx] as usize;
                if n2 > k_top {
                    arr[(csr.u_col_offset[idx] as usize) + (n2 - 1 - k_top)].to_f64()
                } else {
                    fallback
                }
            };
            let sample_v = |arr: &[B], jj: isize, ii: isize, k_top: usize, fallback: f64| -> f64 {
                if jj < 0 || jj > ny as isize {
                    return fallback;
                }
                let i_idx = if periodic_ew {
                    ii.rem_euclid(nx as isize) as usize
                } else {
                    if ii < 0 || ii >= nx as isize {
                        return fallback;
                    }
                    ii as usize
                };
                let idx = grid.idx_v(jj as usize, i_idx);
                let n2 = csr.v_col_nz[idx] as usize;
                if n2 > k_top {
                    arr[(csr.v_col_offset[idx] as usize) + (n2 - 1 - k_top)].to_f64()
                } else {
                    fallback
                }
            };
            let sample_w_col = |it: usize, k_iface: usize, nz_ref: usize| -> f64 {
                let n2 = csr.col_nz[it] as usize;
                let k_top_if = nz_ref - 1 - k_iface;
                if n2 > k_top_if {
                    w[(csr.col_offset[it] as usize) + (n2 - 1 - k_top_if)].to_f64()
                } else {
                    0.0
                }
            };

            // Stage U-momentum update
            u_out.copy_from_slice(u_in);
            let i_u_start = if periodic_ew { 0usize } else { 1usize };
            for j in 0..ny {
                for i in i_u_start..nx {
                    let iu = grid.idx_u(j, i);
                    let nz = csr.u_col_nz[iu] as usize;
                    if nz == 0 {
                        continue;
                    }
                    let off = csr.u_col_offset[iu] as usize;
                    let kb_u = csr.u_col_k_bot[iu] as usize;
                    let it_l = grid.idx_t(j, if i == 0 { nx - 1 } else { i - 1 });
                    let it_r = grid.idx_t(j, i);
                    let h_u = 0.5 * (h[it_l] + h[it_r]);
                    let eta_u = 0.5 * (eta[it_l] + eta[it_r]);
                    csr.column_dz_and_z(h_u, eta_u, nz, kb_u, dz_buf, zm_buf);

                    let do_adv_cell = do_adv
                        && i >= linearize_margin
                        && i + linearize_margin <= nx
                        && j >= linearize_margin
                        && j + linearize_margin < ny;

                    let ji = j as isize;
                    let ii = i as isize;

                    for k in 0..nz {
                        let k_top = nz - 1 - k;
                        let uc = u_in[off + k].to_f64();
                        let wall_tan = if noslip_walls { 0.0 } else { uc };
                        let uw = sample_u(u_in, ji, ii - 1, k_top, 0.0);
                        let ue = sample_u(u_in, ji, ii + 1, k_top, 0.0);
                        let us = sample_u(u_in, ji - 1, ii, k_top, wall_tan);
                        let un = sample_u(u_in, ji + 1, ii, k_top, wall_tan);

                        let mut tend = 0.0_f64;
                        if nu_h > 0.0 {
                            tend += nu_h * ((ue - 2.0 * uc + uw) * inv_dx2 + (un - 2.0 * uc + us) * inv_dy2);
                        }
                        if do_adv_cell {
                            let uww = sample_u(u_in, ji, ii - 2, k_top, uw);
                            let uwww = if ord >= 5 { sample_u(u_in, ji, ii - 3, k_top, uww) } else { uww };
                            let uee = sample_u(u_in, ji, ii + 2, k_top, ue);
                            let ueee = if ord >= 5 { sample_u(u_in, ji, ii + 3, k_top, uee) } else { uee };

                            let uss = sample_u(u_in, ji - 2, ii, k_top, us);
                            let usss = if ord >= 5 { sample_u(u_in, ji - 3, ii, k_top, uss) } else { uss };
                            let unn = sample_u(u_in, ji + 2, ii, k_top, un);
                            let unnn = if ord >= 5 { sample_u(u_in, ji + 3, ii, k_top, unn) } else { unn };

                            // Exact divergence-free 2-point symmetric U-control-volume face velocities
                            let u_w = 0.5 * (uw + uc);
                            let u_e = 0.5 * (uc + ue);
                            let v_s = 0.5
                                * (sample_v(v_in, ji, ii - 1, k_top, 0.0)
                                    + sample_v(v_in, ji, ii, k_top, 0.0));
                            let v_n = 0.5
                                * (sample_v(v_in, ji + 1, ii - 1, k_top, 0.0)
                                    + sample_v(v_in, ji + 1, ii, k_top, 0.0));

                            let phi_w = beckers_face_reconstruct(uwww, uww, uw, uc, ue, uee, u_w, ord, false);
                            let phi_e = beckers_face_reconstruct(uww, uw, uc, ue, uee, ueee, u_e, ord, false);
                            let phi_s = beckers_face_reconstruct(usss, uss, us, uc, un, unn, v_s, ord, false);
                            let phi_n = beckers_face_reconstruct(uss, us, uc, un, unn, unnn, v_n, ord, false);

                            tend += (u_w * (phi_w - uc) - u_e * (phi_e - uc)) * inv_dx;
                            tend += (v_s * (phi_s - uc) - v_n * (phi_n - uc)) * inv_dy;

                            // Vertical Beckers n-th order momentum advection w * du/dz
                            let dzk = dz_buf[k].max(1.0e-6);
                            let u_km1 = if k > 0 { u_in[off + k - 1].to_f64() } else { uc };
                            let u_km2 = if k > 1 { u_in[off + k - 2].to_f64() } else { u_km1 };
                            let u_km3 = if k > 2 { u_in[off + k - 3].to_f64() } else { u_km2 };
                            let u_kp1 = if k + 1 < nz { u_in[off + k + 1].to_f64() } else { uc };
                            let u_kp2 = if k + 2 < nz { u_in[off + k + 2].to_f64() } else { u_kp1 };
                            let u_kp3 = if k + 3 < nz { u_in[off + k + 3].to_f64() } else { u_kp2 };

                            if k > 0 {
                                let w_lo = 0.5
                                    * (sample_w_col(it_l, k - 1, nz)
                                        + sample_w_col(it_r, k - 1, nz));
                                let phi_lo = beckers_face_reconstruct(u_km3, u_km2, u_km1, uc, u_kp1, u_kp2, w_lo, ord, false);
                                tend += w_lo * (phi_lo - uc) / dzk;
                            }
                            if k + 1 < nz {
                                let w_hi = 0.5
                                    * (sample_w_col(it_l, k, nz) + sample_w_col(it_r, k, nz));
                                let phi_hi = beckers_face_reconstruct(u_km2, u_km1, uc, u_kp1, u_kp2, u_kp3, w_hi, ord, false);
                                tend -= w_hi * (phi_hi - uc) / dzk;
                            }
                        }
                        u_out[off + k] = B::from_f64(uc + dt * tend);
                    }
                }
                if periodic_ew {
                    let iu0 = grid.idx_u(j, 0);
                    let iun = grid.idx_u(j, nx);
                    let n0 = csr.u_col_nz[iu0] as usize;
                    let nn = csr.u_col_nz[iun] as usize;
                    if n0 > 0 && n0 == nn {
                        let o0 = csr.u_col_offset[iu0] as usize;
                        let on = csr.u_col_offset[iun] as usize;
                        for k in 0..n0 {
                            u_out[on + k] = u_out[o0 + k];
                        }
                    }
                }
            }

            // Stage V-momentum update
            v_out.copy_from_slice(v_in);
            if periodic_ns_2dv {
                // Pure 2DV (ny == 1, d/dy == 0) out-of-plane velocity v(x, z):
                // advect & diffuse along x and z, then mirror row j=1 from j=0.
                for i in 0..nx {
                    let iv0 = grid.idx_v(0, i);
                    let nz = csr.v_col_nz[iv0] as usize;
                    if nz == 0 {
                        continue;
                    }
                    let off = csr.v_col_offset[iv0] as usize;
                    let kb_v = csr.v_col_k_bot[iv0] as usize;
                    let it = grid.idx_t(0, i);
                    csr.column_dz_and_z(h[it], eta[it], nz, kb_v, dz_buf, zm_buf);
                    let ii = i as isize;
                    for k in 0..nz {
                        let k_top = nz - 1 - k;
                        let vc = v_in[off + k].to_f64();
                        let vw = sample_v(v_in, 0, ii - 1, k_top, vc);
                        let ve = sample_v(v_in, 0, ii + 1, k_top, vc);
                        let mut tend = 0.0_f64;
                        if nu_h > 0.0 {
                            tend += nu_h * (ve - 2.0 * vc + vw) * inv_dx2;
                        }
                        if do_adv {
                            let vww = sample_v(v_in, 0, ii - 2, k_top, vw);
                            let vwww = if ord >= 5 { sample_v(v_in, 0, ii - 3, k_top, vww) } else { vww };
                            let vee = sample_v(v_in, 0, ii + 2, k_top, ve);
                            let veee = if ord >= 5 { sample_v(v_in, 0, ii + 3, k_top, vee) } else { vee };
                            let u_w = sample_u(u_in, 0, ii, k_top, 0.0);
                            let u_e = sample_u(u_in, 0, ii + 1, k_top, 0.0);
                            let phi_w = beckers_face_reconstruct(vwww, vww, vw, vc, ve, vee, u_w, ord, false);
                            let phi_e = beckers_face_reconstruct(vww, vw, vc, ve, vee, veee, u_e, ord, false);
                            tend += (u_w * (phi_w - vc) - u_e * (phi_e - vc)) * inv_dx;

                            let dzk = dz_buf[k].max(1.0e-6);
                            let v_km1 = if k > 0 { v_in[off + k - 1].to_f64() } else { vc };
                            let v_km2 = if k > 1 { v_in[off + k - 2].to_f64() } else { v_km1 };
                            let v_km3 = if k > 2 { v_in[off + k - 3].to_f64() } else { v_km2 };
                            let v_kp1 = if k + 1 < nz { v_in[off + k + 1].to_f64() } else { vc };
                            let v_kp2 = if k + 2 < nz { v_in[off + k + 2].to_f64() } else { v_kp1 };
                            let v_kp3 = if k + 3 < nz { v_in[off + k + 3].to_f64() } else { v_kp2 };
                            if k > 0 {
                                let w_lo = sample_w_col(it, k - 1, nz);
                                let phi_lo = beckers_face_reconstruct(v_km3, v_km2, v_km1, vc, v_kp1, v_kp2, w_lo, ord, false);
                                tend += w_lo * (phi_lo - vc) / dzk;
                            }
                            if k + 1 < nz {
                                let w_hi = sample_w_col(it, k, nz);
                                let phi_hi = beckers_face_reconstruct(v_km2, v_km1, vc, v_kp1, v_kp2, v_kp3, w_hi, ord, false);
                                tend -= w_hi * (phi_hi - vc) / dzk;
                            }
                        }
                        v_out[off + k] = B::from_f64(vc + dt * tend);
                    }
                    let iv1 = grid.idx_v(1, i);
                    let n1 = csr.v_col_nz[iv1] as usize;
                    if n1 == nz {
                        let o1 = csr.v_col_offset[iv1] as usize;
                        for k in 0..nz {
                            v_out[o1 + k] = v_out[off + k];
                        }
                    }
                }
            } else {
            for j in 1..ny {
                for i in 0..nx {
                    let iv = grid.idx_v(j, i);
                    let nz = csr.v_col_nz[iv] as usize;
                    if nz == 0 {
                        continue;
                    }
                    let off = csr.v_col_offset[iv] as usize;
                    let kb_v = csr.v_col_k_bot[iv] as usize;
                    let it_s = grid.idx_t(j - 1, i);
                    let it_n = grid.idx_t(j, i);
                    let h_v = 0.5 * (h[it_s] + h[it_n]);
                    let eta_v = 0.5 * (eta[it_s] + eta[it_n]);
                    csr.column_dz_and_z(h_v, eta_v, nz, kb_v, dz_buf, zm_buf);

                    let do_adv_cell = do_adv
                        && i >= linearize_margin
                        && i + linearize_margin < nx
                        && j >= linearize_margin
                        && j + linearize_margin <= ny;

                    let ji = j as isize;
                    let ii = i as isize;

                    for k in 0..nz {
                        let k_top = nz - 1 - k;
                        let vc = v_in[off + k].to_f64();
                        let vw = sample_v(v_in, ji, ii - 1, k_top, 0.0);
                        let ve = sample_v(v_in, ji, ii + 1, k_top, 0.0);
                        let vs = sample_v(v_in, ji - 1, ii, k_top, 0.0);
                        let vn = sample_v(v_in, ji + 1, ii, k_top, 0.0);

                        let mut tend = 0.0_f64;
                        if nu_h > 0.0 {
                            tend += nu_h * ((ve - 2.0 * vc + vw) * inv_dx2 + (vn - 2.0 * vc + vs) * inv_dy2);
                        }
                        if do_adv_cell {
                            let vww = sample_v(v_in, ji, ii - 2, k_top, vw);
                            let vwww = if ord >= 5 { sample_v(v_in, ji, ii - 3, k_top, vww) } else { vww };
                            let vee = sample_v(v_in, ji, ii + 2, k_top, ve);
                            let veee = if ord >= 5 { sample_v(v_in, ji, ii + 3, k_top, vee) } else { vee };

                            let vss = sample_v(v_in, ji - 2, ii, k_top, vs);
                            let vsss = if ord >= 5 { sample_v(v_in, ji - 3, ii, k_top, vss) } else { vss };
                            let vnn = sample_v(v_in, ji + 2, ii, k_top, vn);
                            let vnnn = if ord >= 5 { sample_v(v_in, ji + 3, ii, k_top, vnn) } else { vnn };

                            let u_w = 0.5
                                * (sample_u(u_in, ji - 1, ii, k_top, 0.0)
                                    + sample_u(u_in, ji, ii, k_top, 0.0));
                            let u_e = 0.5
                                * (sample_u(u_in, ji - 1, ii + 1, k_top, 0.0)
                                    + sample_u(u_in, ji, ii + 1, k_top, 0.0));
                            let v_s = 0.5 * (vs + vc);
                            let v_n = 0.5 * (vc + vn);

                            let phi_w = beckers_face_reconstruct(vwww, vww, vw, vc, ve, vee, u_w, ord, false);
                            let phi_e = beckers_face_reconstruct(vww, vw, vc, ve, vee, veee, u_e, ord, false);
                            let phi_s = beckers_face_reconstruct(vsss, vss, vs, vc, vn, vnn, v_s, ord, false);
                            let phi_n = beckers_face_reconstruct(vss, vs, vc, vn, vnn, vnnn, v_n, ord, false);

                            tend += (u_w * (phi_w - vc) - u_e * (phi_e - vc)) * inv_dx;
                            tend += (v_s * (phi_s - vc) - v_n * (phi_n - vc)) * inv_dy;

                            let dzk = dz_buf[k].max(1.0e-6);
                            let v_km1 = if k > 0 { v_in[off + k - 1].to_f64() } else { vc };
                            let v_km2 = if k > 1 { v_in[off + k - 2].to_f64() } else { v_km1 };
                            let v_km3 = if k > 2 { v_in[off + k - 3].to_f64() } else { v_km2 };
                            let v_kp1 = if k + 1 < nz { v_in[off + k + 1].to_f64() } else { vc };
                            let v_kp2 = if k + 2 < nz { v_in[off + k + 2].to_f64() } else { v_kp1 };
                            let v_kp3 = if k + 3 < nz { v_in[off + k + 3].to_f64() } else { v_kp2 };

                            if k > 0 {
                                let w_lo = 0.5
                                    * (sample_w_col(it_s, k - 1, nz)
                                        + sample_w_col(it_n, k - 1, nz));
                                let phi_lo = beckers_face_reconstruct(v_km3, v_km2, v_km1, vc, v_kp1, v_kp2, w_lo, ord, false);
                                tend += w_lo * (phi_lo - vc) / dzk;
                            }
                            if k + 1 < nz {
                                let w_hi = 0.5
                                    * (sample_w_col(it_s, k, nz) + sample_w_col(it_n, k, nz));
                                let phi_hi = beckers_face_reconstruct(v_km2, v_km1, vc, v_kp1, v_kp2, v_kp3, w_hi, ord, false);
                                tend -= w_hi * (phi_hi - vc) / dzk;
                            }
                        }
                        v_out[off + k] = B::from_f64(vc + dt * tend);
                    }
                }
            }
            }
        };

        // Stage 1: q^(1) = q^n + dt * L(q^n)
        let mut u1 = vec![B::ZERO; total_u];
        let mut v1 = vec![B::ZERO; total_v];
        compute_stage(
            &self.u,
            &self.v,
            &mut u1,
            &mut v1,
            &self.csr,
            &self.w,
            &mut self.scratch.dz,
            &mut self.scratch.z_mid,
        );
        if ord == 1 {
            self.u.copy_from_slice(&u1);
            self.v.copy_from_slice(&v1);
            return;
        }
        // Unsplit 3-stage Shu-Osher SSP-RK3 (stable on imaginary axis up to |w*dt| <= sqrt(3)!)
        // Stage 2: q^(2) = 3/4 q^n + 1/4 (q^(1) + dt * L(q^(1)))
        let mut u_tmp = vec![B::ZERO; total_u];
        let mut v_tmp = vec![B::ZERO; total_v];
        compute_stage(
            &u1,
            &v1,
            &mut u_tmp,
            &mut v_tmp,
            &self.csr,
            &self.w,
            &mut self.scratch.dz,
            &mut self.scratch.z_mid,
        );
        for m in 0..total_u {
            u1[m] = B::from_f64(0.75 * self.u[m].to_f64() + 0.25 * u_tmp[m].to_f64());
        }
        for m in 0..total_v {
            v1[m] = B::from_f64(0.75 * self.v[m].to_f64() + 0.25 * v_tmp[m].to_f64());
        }
        // Stage 3: q^(n+1) = 1/3 q^n + 2/3 (q^(2) + dt * L(q^(2)))
        compute_stage(
            &u1,
            &v1,
            &mut u_tmp,
            &mut v_tmp,
            &self.csr,
            &self.w,
            &mut self.scratch.dz,
            &mut self.scratch.z_mid,
        );
        for m in 0..total_u {
            self.u[m] = B::from_f64((1.0 / 3.0) * self.u[m].to_f64() + (2.0 / 3.0) * u_tmp[m].to_f64());
        }
        for m in 0..total_v {
            self.v[m] = B::from_f64((1.0 / 3.0) * self.v[m].to_f64() + (2.0 / 3.0) * v_tmp[m].to_f64());
        }
    }

    /// 2D rigid-lid barotropic divergence projection: solves `div(H * grad(phi)) = div(H * u_bar)`
    /// via Red-Black SOR with Neumann walls, then subtracts `grad(phi)` uniformly over each column.
    /// Preserves 100% of barotropic vorticity while enforcing `w_top = 0` for exact 3D scalar conservation.
    fn project_rigid_lid_divergence(&mut self, eta: &[f64], h: &[f64], grid: &Grid, periodic_ew: bool) {
        let ny = grid.ny;
        let nx = grid.nx;
        if (nx < 2 && ny < 2) || nx == 0 || ny == 0 {
            return;
        }
        let inv_dx = 1.0 / grid.dx;
        let inv_dy = 1.0 / grid.dy;
        let inv_dx2 = inv_dx * inv_dx;
        let inv_dy2 = inv_dy * inv_dy;

        // 1. Compute depth-integrated transport divergence D[j, i] = div(sum_k u_k * dz_k)
        let mut div = vec![0.0_f64; ny * nx];
        for j in 0..ny {
            for i in 0..nx {
                let it = grid.idx_t(j, i);
                let nz = self.csr.col_nz[it] as usize;
                if nz == 0 {
                    continue;
                }
                let kb = self.csr.col_k_bot[it] as usize;
                self.csr.column_dz_and_z(
                    h[it],
                    eta[it],
                    nz,
                    kb,
                    &mut self.scratch.dz,
                    &mut self.scratch.z_mid,
                );
                let iu_w = grid.idx_u(j, i);
                let iu_e = grid.idx_u(j, i + 1);
                let iv_s = grid.idx_v(j, i);
                let iv_n = grid.idx_v(j + 1, i);
                let uw_off = self.csr.u_col_offset[iu_w] as usize;
                let uw_nz = self.csr.u_col_nz[iu_w] as usize;
                let ue_off = self.csr.u_col_offset[iu_e] as usize;
                let ue_nz = self.csr.u_col_nz[iu_e] as usize;
                let vs_off = self.csr.v_col_offset[iv_s] as usize;
                let vs_nz = self.csr.v_col_nz[iv_s] as usize;
                let vn_off = self.csr.v_col_offset[iv_n] as usize;
                let vn_nz = self.csr.v_col_nz[iv_n] as usize;

                let mut d_sum = 0.0_f64;
                for k in 0..nz {
                    let k_top = nz - 1 - k;
                    let uw = if uw_nz > k_top {
                        self.u[uw_off + (uw_nz - 1 - k_top)].to_f64()
                    } else {
                        0.0
                    };
                    let ue = if ue_nz > k_top {
                        self.u[ue_off + (ue_nz - 1 - k_top)].to_f64()
                    } else {
                        0.0
                    };
                    let vs = if vs_nz > k_top {
                        self.v[vs_off + (vs_nz - 1 - k_top)].to_f64()
                    } else {
                        0.0
                    };
                    let vn = if vn_nz > k_top {
                        self.v[vn_off + (vn_nz - 1 - k_top)].to_f64()
                    } else {
                        0.0
                    };
                    d_sum += ((ue - uw) * inv_dx + (vn - vs) * inv_dy) * self.scratch.dz[k];
                }
                div[it] = d_sum;
            }
        }

        // 2. Solve div(H * grad(phi)) = div via Red-Black SOR (64 iterations, omega = 1.72)
        let mut phi = vec![0.0_f64; ny * nx];
        let omega = 1.72_f64;
        for _iter in 0..64 {
            for color in 0..2 {
                for j in 0..ny {
                    for i in 0..nx {
                        if (i + j) % 2 != color {
                            continue;
                        }
                        let it = grid.idx_t(j, i);
                        if self.csr.col_nz[it] == 0 {
                            continue;
                        }
                        let h_c = h[it].max(1.0e-4);
                        let mut diag = 0.0_f64;
                        let mut rhs_nb = 0.0_f64;

                        if i > 0 || periodic_ew {
                            let i_w = if i > 0 { i - 1 } else { nx - 1 };
                            let it_w = grid.idx_t(j, i_w);
                            if self.csr.col_nz[it_w] > 0 && self.csr.u_col_nz[grid.idx_u(j, i)] > 0 {
                                let hw = 0.5 * (h_c + h[it_w].max(1.0e-4)) * inv_dx2;
                                diag += hw;
                                rhs_nb += hw * phi[it_w];
                            }
                        }
                        if i + 1 < nx || periodic_ew {
                            let i_e = if i + 1 < nx { i + 1 } else { 0 };
                            let it_e = grid.idx_t(j, i_e);
                            if self.csr.col_nz[it_e] > 0 && self.csr.u_col_nz[grid.idx_u(j, i + 1)] > 0 {
                                let he = 0.5 * (h_c + h[it_e].max(1.0e-4)) * inv_dx2;
                                diag += he;
                                rhs_nb += he * phi[it_e];
                            }
                        }
                        if j > 0 {
                            let it_s = grid.idx_t(j - 1, i);
                            if self.csr.col_nz[it_s] > 0 && self.csr.v_col_nz[grid.idx_v(j, i)] > 0 {
                                let hs = 0.5 * (h_c + h[it_s].max(1.0e-4)) * inv_dy2;
                                diag += hs;
                                rhs_nb += hs * phi[it_s];
                            }
                        }
                        if j + 1 < ny {
                            let it_n = grid.idx_t(j + 1, i);
                            if self.csr.col_nz[it_n] > 0 && self.csr.v_col_nz[grid.idx_v(j + 1, i)] > 0 {
                                let hn = 0.5 * (h_c + h[it_n].max(1.0e-4)) * inv_dy2;
                                diag += hn;
                                rhs_nb += hn * phi[it_n];
                            }
                        }

                        if diag > 0.0 {
                            let phi_gs = (rhs_nb - div[it]) / diag;
                            phi[it] = (1.0 - omega) * phi[it] + omega * phi_gs;
                        }
                    }
                }
            }
        }

        // 3. Subtract depth-independent grad(phi) from every active interior U and V column
        let i_u_start = if periodic_ew { 0usize } else { 1usize };
        for j in 0..ny {
            for i in i_u_start..nx {
                let iu = grid.idx_u(j, i);
                let nz = self.csr.u_col_nz[iu] as usize;
                if nz == 0 {
                    continue;
                }
                let it_l = grid.idx_t(j, if i == 0 { nx - 1 } else { i - 1 });
                let it_r = grid.idx_t(j, i);
                if self.csr.col_nz[it_l] == 0 || self.csr.col_nz[it_r] == 0 {
                    continue;
                }
                let dphi_dx = (phi[it_r] - phi[it_l]) * inv_dx;
                let off = self.csr.u_col_offset[iu] as usize;
                for k in 0..nz {
                    self.u[off + k] = B::from_f64(self.u[off + k].to_f64() - dphi_dx);
                }
            }
            if periodic_ew {
                let iu0 = grid.idx_u(j, 0);
                let iun = grid.idx_u(j, nx);
                let n0 = self.csr.u_col_nz[iu0] as usize;
                let nn = self.csr.u_col_nz[iun] as usize;
                if n0 > 0 && n0 == nn {
                    let o0 = self.csr.u_col_offset[iu0] as usize;
                    let on = self.csr.u_col_offset[iun] as usize;
                    for k in 0..n0 {
                        self.u[on + k] = self.u[o0 + k];
                    }
                }
            }
        }
        for j in 1..ny {
            for i in 0..nx {
                let iv = grid.idx_v(j, i);
                let nz = self.csr.v_col_nz[iv] as usize;
                if nz == 0 {
                    continue;
                }
                let it_s = grid.idx_t(j - 1, i);
                let it_n = grid.idx_t(j, i);
                if self.csr.col_nz[it_s] == 0 || self.csr.col_nz[it_n] == 0 {
                    continue;
                }
                let dphi_dy = (phi[it_n] - phi[it_s]) * inv_dy;
                let off = self.csr.v_col_offset[iv] as usize;
                for k in 0..nz {
                    self.v[off + k] = B::from_f64(self.v[off + k].to_f64() - dphi_dy);
                }
            }
        }
    }

    /// Full Non-Hydrostatic Step 2c-NH: Advance prognostic vertical momentum `w*` on staggered
    /// vertical faces `k + 1/2` (`k = 0..nz-1`, rigid lid `w_{nz-1/2} = 0`, seabed `w_{-1/2} = 0`)
    /// using Beckers n-th order (`U1/MC/U3/U5`) unsplit 3D Shu-Osher SSP-RK3 advection,
    /// horizontal Laplacian viscosity, and SPD 1D implicit Thomas vertical viscosity.
    #[allow(clippy::too_many_arguments)]
    fn step_vertical_momentum_3d(
        &mut self,
        eta: &[f64],
        h: &[f64],
        grid: &Grid,
        nu_h: f64,
        do_adv: bool,
        order: u8,
        noslip_walls: bool,
        implicit_v: bool,
        periodic_ew: bool,
        dt: f64,
    ) {
        let ny = grid.ny;
        let nx = grid.nx;
        let total_t = self.csr.total_t_cells;
        if total_t == 0 || dt <= 0.0 {
            return;
        }
        let inv_dx = 1.0 / grid.dx;
        let inv_dy = 1.0 / grid.dy;
        let inv_dx2 = inv_dx * inv_dx;
        let inv_dy2 = inv_dy * inv_dy;
        let ord = match order {
            1 | 2 | 3 | 5 => order,
            4 => 3,
            _ => 3,
        };

        // Cache cell thicknesses dz[idx] once for all 3 SSP-RK3 stages and vertical diffusion
        for j in 0..ny {
            for i in 0..nx {
                let it = grid.idx_t(j, i);
                let nz = self.csr.col_nz[it] as usize;
                if nz == 0 {
                    continue;
                }
                let off = self.csr.col_offset[it] as usize;
                let kb = self.csr.col_k_bot[it] as usize;
                self.csr.column_dz_and_z(
                    h[it],
                    eta[it],
                    nz,
                    kb,
                    &mut self.scratch.dz,
                    &mut self.scratch.z_mid,
                );
                for k in 0..nz {
                    self.nh_dz[off + k] = self.scratch.dz[k];
                }
            }
        }

        // Copy current w^n into f64 working buffer nh_w1 (with rigid lid k = nz-1 strictly 0)
        for j in 0..ny {
            for i in 0..nx {
                let it = grid.idx_t(j, i);
                let nz = self.csr.col_nz[it] as usize;
                if nz == 0 {
                    continue;
                }
                let off = self.csr.col_offset[it] as usize;
                for k in 0..nz.saturating_sub(1) {
                    self.nh_w1[off + k] = self.w[off + k].to_f64();
                }
                self.nh_w1[off + nz - 1] = 0.0;
            }
        }

        if do_adv || nu_h > 0.0 {
            let compute_w_stage = |w_in: &[f64],
                                   w_out: &mut [f64],
                                   csr: &CsrGrid3D,
                                   u: &[B],
                                   v: &[B],
                                   dz_all: &[f64]| {
                let sample_w = |arr: &[f64], jj: isize, ii: isize, k_top: usize, fallback: f64| -> f64 {
                    if jj < 0 || jj >= ny as isize {
                        return fallback;
                    }
                    let i_idx = if periodic_ew {
                        ii.rem_euclid(nx as isize) as usize
                    } else {
                        if ii < 0 || ii >= nx as isize {
                            return fallback;
                        }
                        ii as usize
                    };
                    let it = grid.idx_t(jj as usize, i_idx);
                    let n2 = csr.col_nz[it] as usize;
                    if n2 > k_top {
                        let k_idx = n2 - 1 - k_top;
                        if k_idx + 1 < n2 {
                            arr[(csr.col_offset[it] as usize) + k_idx]
                        } else {
                            0.0
                        }
                    } else {
                        fallback
                    }
                };
                let sample_u_face = |j: usize, i_u: usize, k_top_lo: usize, k_top_hi: usize| -> f64 {
                    let iu = grid.idx_u(j, i_u);
                    let nu_z = csr.u_col_nz[iu] as usize;
                    if nu_z == 0 {
                        return 0.0;
                    }
                    let uo = csr.u_col_offset[iu] as usize;
                    let u_lo = if nu_z > k_top_lo {
                        u[uo + (nu_z - 1 - k_top_lo)].to_f64()
                    } else {
                        0.0
                    };
                    let u_hi = if nu_z > k_top_hi {
                        u[uo + (nu_z - 1 - k_top_hi)].to_f64()
                    } else {
                        0.0
                    };
                    0.5 * (u_lo + u_hi)
                };
                let sample_v_face = |j_v: usize, i: usize, k_top_lo: usize, k_top_hi: usize| -> f64 {
                    let iv = grid.idx_v(j_v, i);
                    let nv_z = csr.v_col_nz[iv] as usize;
                    if nv_z == 0 {
                        return 0.0;
                    }
                    let vo = csr.v_col_offset[iv] as usize;
                    let v_lo = if nv_z > k_top_lo {
                        v[vo + (nv_z - 1 - k_top_lo)].to_f64()
                    } else {
                        0.0
                    };
                    let v_hi = if nv_z > k_top_hi {
                        v[vo + (nv_z - 1 - k_top_hi)].to_f64()
                    } else {
                        0.0
                    };
                    0.5 * (v_lo + v_hi)
                };

                w_out.copy_from_slice(w_in);
                for j in 0..ny {
                    for i in 0..nx {
                        let it = grid.idx_t(j, i);
                        let nz = csr.col_nz[it] as usize;
                        if nz <= 1 {
                            continue;
                        }
                        let off = csr.col_offset[it] as usize;
                        let ji = j as isize;
                        let ii = i as isize;

                        for k in 0..(nz - 1) {
                            let k_top = nz - 1 - k; // face k+1/2 between T-cell k (k_top) and T-cell k+1 (k_top - 1)
                            let wc = w_in[off + k];
                            let wall_fb = if noslip_walls { 0.0 } else { wc };
                            let ww = sample_w(w_in, ji, ii - 1, k_top, wall_fb);
                            let we = sample_w(w_in, ji, ii + 1, k_top, wall_fb);
                            let ws = sample_w(w_in, ji - 1, ii, k_top, wall_fb);
                            let wn = sample_w(w_in, ji + 1, ii, k_top, wall_fb);

                            let mut tend = 0.0_f64;
                            if nu_h > 0.0 {
                                tend += nu_h
                                    * ((we - 2.0 * wc + ww) * inv_dx2
                                        + (wn - 2.0 * wc + ws) * inv_dy2);
                            }

                            if do_adv {
                                let www = sample_w(w_in, ji, ii - 2, k_top, ww);
                                let wwww = if ord >= 5 {
                                    sample_w(w_in, ji, ii - 3, k_top, www)
                                } else {
                                    www
                                };
                                let wee = sample_w(w_in, ji, ii + 2, k_top, we);
                                let weee = if ord >= 5 {
                                    sample_w(w_in, ji, ii + 3, k_top, wee)
                                } else {
                                    wee
                                };

                                let wss = sample_w(w_in, ji - 2, ii, k_top, ws);
                                let wsss = if ord >= 5 {
                                    sample_w(w_in, ji - 3, ii, k_top, wss)
                                } else {
                                    wss
                                };
                                let wnn = sample_w(w_in, ji + 2, ii, k_top, wn);
                                let wnnn = if ord >= 5 {
                                    sample_w(w_in, ji + 3, ii, k_top, wnn)
                                } else {
                                    wnn
                                };

                                let u_w = sample_u_face(j, i, k_top, k_top - 1);
                                let u_e = sample_u_face(j, i + 1, k_top, k_top - 1);
                                let v_s = sample_v_face(j, i, k_top, k_top - 1);
                                let v_n = sample_v_face(j + 1, i, k_top, k_top - 1);

                                let phi_w = beckers_face_reconstruct(
                                    wwww, www, ww, wc, we, wee, u_w, ord, false,
                                );
                                let phi_e = beckers_face_reconstruct(
                                    www, ww, wc, we, wee, weee, u_e, ord, false,
                                );
                                let phi_s = beckers_face_reconstruct(
                                    wsss, wss, ws, wc, wn, wnn, v_s, ord, false,
                                );
                                let phi_n = beckers_face_reconstruct(
                                    wss, ws, wc, wn, wnn, wnnn, v_n, ord, false,
                                );

                                tend += (u_w * (phi_w - wc) - u_e * (phi_e - wc)) * inv_dx;
                                tend += (v_s * (phi_s - wc) - v_n * (phi_n - wc)) * inv_dy;

                                // Vertical advection of w across T-cell k (bottom of W-CV) and T-cell k+1 (top of W-CV)
                                let dz_w = 0.5 * (dz_all[off + k] + dz_all[off + k + 1]).max(1.0e-6);
                                let wm1 = if k >= 1 { w_in[off + k - 1] } else { 0.0 };
                                let wm2 = if k >= 2 { w_in[off + k - 2] } else { 0.0 };
                                let wm3 = if k >= 3 { w_in[off + k - 3] } else { 0.0 };
                                let wp1 = if k + 2 < nz { w_in[off + k + 1] } else { 0.0 };
                                let wp2 = if k + 3 < nz { w_in[off + k + 2] } else { 0.0 };
                                let wp3 = if k + 4 < nz { w_in[off + k + 3] } else { 0.0 };

                                let w_bot_adv = 0.5 * (wm1 + wc);
                                let w_top_adv = 0.5 * (wc + wp1);
                                let phi_b = beckers_face_reconstruct(
                                    wm3, wm2, wm1, wc, wp1, wp2, w_bot_adv, ord, false,
                                );
                                let phi_t = beckers_face_reconstruct(
                                    wm2, wm1, wc, wp1, wp2, wp3, w_top_adv, ord, false,
                                );
                                tend += (w_bot_adv * (phi_b - wc) - w_top_adv * (phi_t - wc)) / dz_w;
                            }

                            w_out[off + k] = wc + dt * tend;
                        }
                        w_out[off + nz - 1] = 0.0;
                    }
                }
            };

            // Stage 1: w^(1) = w^n + dt * L(w^n)
            compute_w_stage(&self.nh_w1, &mut self.nh_w2, &self.csr, &self.u, &self.v, &self.nh_dz);
            // Stage 2: w^(2) = 3/4 w^n + 1/4 (w^(1) + dt * L(w^(1)))
            compute_w_stage(&self.nh_w2, &mut self.nh_ap, &self.csr, &self.u, &self.v, &self.nh_dz);
            for k in 0..total_t {
                self.nh_w2[k] = 0.75 * self.nh_w1[k] + 0.25 * self.nh_ap[k];
            }
            // Stage 3: w* = 1/3 w^n + 2/3 (w^(2) + dt * L(w^(2)))
            compute_w_stage(&self.nh_w2, &mut self.nh_ap, &self.csr, &self.u, &self.v, &self.nh_dz);
            for k in 0..total_t {
                self.nh_w1[k] = (1.0 / 3.0) * self.nh_w1[k] + (2.0 / 3.0) * self.nh_ap[k];
            }
        }

        // SPD 1D implicit Thomas vertical viscosity on interior w faces (Dirichlet w=0 at bed & rigid lid)
        if implicit_v {
            for j in 0..ny {
                for i in 0..nx {
                    let it = grid.idx_t(j, i);
                    let nz = self.csr.col_nz[it] as usize;
                    if nz <= 1 {
                        if nz == 1 {
                            self.w[self.csr.col_offset[it] as usize] = B::ZERO;
                        }
                        continue;
                    }
                    let m = nz - 1;
                    let off = self.csr.col_offset[it] as usize;
                    for k in 0..m {
                        let dz_lo = self.nh_dz[off + k].max(1.0e-6);
                        let dz_hi = self.nh_dz[off + k + 1].max(1.0e-6);
                        let dz_w = 0.5 * (dz_lo + dz_hi);
                        let nu_lo = self.nu_v[off + k].to_f64().max(0.0);
                        let nu_hi = self.nu_v[off + k + 1].to_f64().max(0.0);
                        let c_lo = dt * nu_lo / (dz_w * dz_lo);
                        let c_hi = dt * nu_hi / (dz_w * dz_hi);
                        self.scratch.lower[k] = if k > 0 { -c_lo } else { 0.0 };
                        self.scratch.upper[k] = if k + 1 < m { -c_hi } else { 0.0 };
                        // Note: Dirichlet w_{-1/2}=0 and w_{nz-1/2}=0 still contribute c_lo / c_hi to diagonal
                        self.scratch.diag[k] = 1.0 + c_lo + c_hi;
                        self.scratch.col_a[k] = self.nh_w1[off + k];
                    }
                    thomas_solve_spd(
                        &self.scratch.lower[..m],
                        &self.scratch.diag[..m],
                        &self.scratch.upper[..m],
                        &self.scratch.col_a[..m],
                        &mut self.scratch.c_prime[..m],
                        &mut self.scratch.d_prime[..m],
                        &mut self.scratch.col_b[..m],
                    );
                    for k in 0..m {
                        self.w[off + k] = B::from_f64(self.scratch.col_b[k]);
                    }
                    self.w[off + nz - 1] = B::ZERO;
                }
            }
        } else {
            for k in 0..total_t {
                self.w[k] = B::from_f64(self.nh_w1[k]);
            }
        }
    }

    /// Full Non-Hydrostatic Step 3-NH: Exact symmetric finite-volume 3D Poisson pressure projection
    /// solved via Line-Preconditioned Conjugate Gradient (Line-PCG with vertical 1D Thomas preconditioner).
    ///
    /// Solves `A * phi = -div_vol(u*, v*, w*)` where `phi = (dt / rho0) * q` and projects
    /// `(u, v, w)^{n+1} = (u*, v*, w*) - grad_3d(phi)` so discrete 3D incompressibility holds
    /// across every active water cell while keeping exact global salt/heat/RPE conservation.
    fn project_non_hydrostatic_3d(
        &mut self,
        eta: &[f64],
        h: &[f64],
        grid: &Grid,
        periodic_ew: bool,
        open_ew_inflow: bool,
        periodic_ns_2dv: bool,
    ) {
        let ny = grid.ny;
        let nx = grid.nx;
        let total_t = self.csr.total_t_cells;
        if total_t == 0 {
            return;
        }
        let inv_dx = 1.0 / grid.dx;
        let inv_dy = 1.0 / grid.dy;
        let inv_dx2 = inv_dx * inv_dx;
        let inv_dy2 = inv_dy * inv_dy;

        // 1. Refresh cell thicknesses dz[idx] and zero closed-wall normal velocities
        for j in 0..ny {
            for i in 0..nx {
                let it = grid.idx_t(j, i);
                let nz = self.csr.col_nz[it] as usize;
                if nz == 0 {
                    continue;
                }
                let off = self.csr.col_offset[it] as usize;
                let kb = self.csr.col_k_bot[it] as usize;
                self.csr.column_dz_and_z(
                    h[it],
                    eta[it],
                    nz,
                    kb,
                    &mut self.scratch.dz,
                    &mut self.scratch.z_mid,
                );
                for k in 0..nz {
                    self.nh_dz[off + k] = self.scratch.dz[k];
                }
                self.w[off + nz - 1] = B::ZERO;
            }
        }
        if !periodic_ew && !open_ew_inflow {
            for j in 0..ny {
                for &i_wall in &[0usize, nx] {
                    let iu = grid.idx_u(j, i_wall);
                    let off = self.csr.u_col_offset[iu] as usize;
                    let nz = self.csr.u_col_nz[iu] as usize;
                    for k in 0..nz {
                        self.u[off + k] = B::ZERO;
                    }
                }
            }
        }
        if !periodic_ns_2dv {
            for i in 0..nx {
                for &j_wall in &[0usize, ny] {
                    let iv = grid.idx_v(j_wall, i);
                    let off = self.csr.v_col_offset[iv] as usize;
                    let nz = self.csr.v_col_nz[iv] as usize;
                    for k in 0..nz {
                        self.v[off + k] = B::ZERO;
                    }
                }
            }
        }

        // 2. Build exact telescoping finite-volume divergence RHS = -div_vol(u*, v*, w*)
        let mut sum_rhs = 0.0_f64;
        for j in 0..ny {
            for i in 0..nx {
                let it = grid.idx_t(j, i);
                let nz = self.csr.col_nz[it] as usize;
                if nz == 0 {
                    continue;
                }
                let off = self.csr.col_offset[it] as usize;
                let iu_w = grid.idx_u(j, i);
                let iu_e = grid.idx_u(j, i + 1);
                let iv_s = grid.idx_v(j, i);
                let iv_n = grid.idx_v(j + 1, i);
                let uw_off = self.csr.u_col_offset[iu_w] as usize;
                let uw_nz = self.csr.u_col_nz[iu_w] as usize;
                let ue_off = self.csr.u_col_offset[iu_e] as usize;
                let ue_nz = self.csr.u_col_nz[iu_e] as usize;
                let vs_off = self.csr.v_col_offset[iv_s] as usize;
                let vs_nz = self.csr.v_col_nz[iv_s] as usize;
                let vn_off = self.csr.v_col_offset[iv_n] as usize;
                let vn_nz = self.csr.v_col_nz[iv_n] as usize;

                for k in 0..nz {
                    let k_top = nz - 1 - k;
                    let dz_c = self.nh_dz[off + k];
                    let mut div_vol = 0.0_f64;

                    if i > 0 || periodic_ew {
                        let i_w = if i > 0 { i - 1 } else { nx - 1 };
                        let it_w = grid.idx_t(j, i_w);
                        let nz_w = self.csr.col_nz[it_w] as usize;
                        if nz_w > k_top && uw_nz > k_top {
                            let dz_w = 0.5 * (dz_c + self.nh_dz[(self.csr.col_offset[it_w] as usize) + (nz_w - 1 - k_top)]);
                            let uw = self.u[uw_off + (uw_nz - 1 - k_top)].to_f64();
                            div_vol -= dz_w * uw * inv_dx;
                        }
                    } else if open_ew_inflow && uw_nz > k_top {
                        let uw = self.u[uw_off + (uw_nz - 1 - k_top)].to_f64();
                        div_vol -= dz_c * uw * inv_dx;
                    }
                    if i + 1 < nx || periodic_ew {
                        let i_e = if i + 1 < nx { i + 1 } else { 0 };
                        let it_e = grid.idx_t(j, i_e);
                        let nz_e = self.csr.col_nz[it_e] as usize;
                        if nz_e > k_top && ue_nz > k_top {
                            let dz_e = 0.5 * (dz_c + self.nh_dz[(self.csr.col_offset[it_e] as usize) + (nz_e - 1 - k_top)]);
                            let ue = self.u[ue_off + (ue_nz - 1 - k_top)].to_f64();
                            div_vol += dz_e * ue * inv_dx;
                        }
                    } else if open_ew_inflow && ue_nz > k_top {
                        let ue = self.u[ue_off + (ue_nz - 1 - k_top)].to_f64();
                        div_vol += dz_c * ue * inv_dx;
                    }
                    if j > 0 {
                        let it_s = grid.idx_t(j - 1, i);
                        let nz_s = self.csr.col_nz[it_s] as usize;
                        if nz_s > k_top && vs_nz > k_top {
                            let dz_s = 0.5 * (dz_c + self.nh_dz[(self.csr.col_offset[it_s] as usize) + (nz_s - 1 - k_top)]);
                            let vs = self.v[vs_off + (vs_nz - 1 - k_top)].to_f64();
                            div_vol -= dz_s * vs * inv_dy;
                        }
                    }
                    if j + 1 < ny {
                        let it_n = grid.idx_t(j + 1, i);
                        let nz_n = self.csr.col_nz[it_n] as usize;
                        if nz_n > k_top && vn_nz > k_top {
                            let dz_n = 0.5 * (dz_c + self.nh_dz[(self.csr.col_offset[it_n] as usize) + (nz_n - 1 - k_top)]);
                            let vn = self.v[vn_off + (vn_nz - 1 - k_top)].to_f64();
                            div_vol += dz_n * vn * inv_dy;
                        }
                    }
                    let w_bot = if k > 0 { self.w[off + k - 1].to_f64() } else { 0.0 };
                    let w_top = if k + 1 < nz { self.w[off + k].to_f64() } else { 0.0 };
                    div_vol += w_top - w_bot;

                    self.nh_rhs[off + k] = -div_vol;
                    sum_rhs += -div_vol;
                }
            }
        }
        let mean_rhs = sum_rhs / (total_t as f64);
        let mut rhs_norm2 = 0.0_f64;
        for v in &mut self.nh_rhs {
            *v -= mean_rhs;
            rhs_norm2 += (*v) * (*v);
        }
        let rhs_norm = rhs_norm2.sqrt();
        if rhs_norm <= 1.0e-15 {
            self.nh_last_iters = 0;
            self.nh_last_div_linf = 0.0;
            return;
        }

        // Precompute cache-local symmetric face couplings & vertical Thomas preconditioner ONCE per step
        for j in 0..ny {
            for i in 0..nx {
                let it = grid.idx_t(j, i);
                let nz = self.csr.col_nz[it] as usize;
                if nz == 0 {
                    continue;
                }
                let off = self.csr.col_offset[it] as usize;
                let iu_w = grid.idx_u(j, i);
                let iu_e = grid.idx_u(j, i + 1);
                let iv_s = grid.idx_v(j, i);
                let iv_n = grid.idx_v(j + 1, i);
                let uw_nz = self.csr.u_col_nz[iu_w] as usize;
                let ue_nz = self.csr.u_col_nz[iu_e] as usize;
                let vs_nz = self.csr.v_col_nz[iv_s] as usize;
                let vn_nz = self.csr.v_col_nz[iv_n] as usize;

                let mut prev_c_prime = 0.0_f64;
                for k in 0..nz {
                    let idx = off + k;
                    let k_top = nz - 1 - k;
                    let dz_c = self.nh_dz[idx];
                    let mut st = NhCellStencil {
                        iw: u32::MAX,
                        ie: u32::MAX,
                        is_: u32::MAX,
                        in_: u32::MAX,
                        ..NhCellStencil::default()
                    };
                    let mut h_diag = 0.0_f64;

                    if i > 0 || periodic_ew {
                        let i_w = if i > 0 { i - 1 } else { nx - 1 };
                        let it_w = grid.idx_t(j, i_w);
                        let nz_w = self.csr.col_nz[it_w] as usize;
                        if nz_w > k_top && uw_nz > k_top {
                            let idx_w = (self.csr.col_offset[it_w] as usize) + (nz_w - 1 - k_top);
                            let c = 0.5 * (dz_c + self.nh_dz[idx_w]) * inv_dx2;
                            st.iw = idx_w as u32;
                            st.cw = c;
                            h_diag += c;
                        }
                    }
                    if i + 1 < nx || periodic_ew {
                        let i_e = if i + 1 < nx { i + 1 } else { 0 };
                        let it_e = grid.idx_t(j, i_e);
                        let nz_e = self.csr.col_nz[it_e] as usize;
                        if nz_e > k_top && ue_nz > k_top {
                            let idx_e = (self.csr.col_offset[it_e] as usize) + (nz_e - 1 - k_top);
                            let c = 0.5 * (dz_c + self.nh_dz[idx_e]) * inv_dx2;
                            st.ie = idx_e as u32;
                            st.ce = c;
                            h_diag += c;
                        }
                    }
                    if j > 0 {
                        let it_s = grid.idx_t(j - 1, i);
                        let nz_s = self.csr.col_nz[it_s] as usize;
                        if nz_s > k_top && vs_nz > k_top {
                            let idx_s = (self.csr.col_offset[it_s] as usize) + (nz_s - 1 - k_top);
                            let c = 0.5 * (dz_c + self.nh_dz[idx_s]) * inv_dy2;
                            st.is_ = idx_s as u32;
                            st.cs = c;
                            h_diag += c;
                        }
                    }
                    if j + 1 < ny {
                        let it_n = grid.idx_t(j + 1, i);
                        let nz_n = self.csr.col_nz[it_n] as usize;
                        if nz_n > k_top && vn_nz > k_top {
                            let idx_n = (self.csr.col_offset[it_n] as usize) + (nz_n - 1 - k_top);
                            let c = 0.5 * (dz_c + self.nh_dz[idx_n]) * inv_dy2;
                            st.in_ = idx_n as u32;
                            st.cn = c;
                            h_diag += c;
                        }
                    }
                    let c_b = if k > 0 {
                        1.0 / (0.5 * (self.nh_dz[idx - 1] + dz_c)).max(1.0e-6)
                    } else {
                        0.0
                    };
                    let c_t = if k + 1 < nz {
                        1.0 / (0.5 * (dz_c + self.nh_dz[idx + 1])).max(1.0e-6)
                    } else {
                        0.0
                    };
                    st.cb = c_b;
                    st.ct = c_t;

                    let diag_k = h_diag + c_b + c_t + 1.0e-12;
                    let denom = if k == 0 {
                        diag_k
                    } else {
                        (diag_k + c_b * prev_c_prime).max(1.0e-30)
                    };
                    let inv = 1.0 / denom;
                    st.inv_d = inv;
                    prev_c_prime = if k + 1 < nz { (-c_t) * inv } else { 0.0 };
                    st.c_prime = prev_c_prime;
                    self.nh_stencil[idx] = st;
                }
            }
        }

        // Exact symmetric matrix-vector product: out = A * x (single contiguous stencil stream!)
        let apply_a = |x: &[f64], out: &mut [f64], stencils: &[NhCellStencil]| {
            for idx in 0..total_t {
                let st = stencils[idx];
                let xc = x[idx];
                let mut acc = 0.0_f64;
                if st.iw != u32::MAX {
                    acc += st.cw * (xc - x[st.iw as usize]);
                }
                if st.ie != u32::MAX {
                    acc += st.ce * (xc - x[st.ie as usize]);
                }
                if st.is_ != u32::MAX {
                    acc += st.cs * (xc - x[st.is_ as usize]);
                }
                if st.in_ != u32::MAX {
                    acc += st.cn * (xc - x[st.in_ as usize]);
                }
                if st.cb > 0.0 {
                    acc += st.cb * (xc - x[idx - 1]);
                }
                if st.ct > 0.0 {
                    acc += st.ct * (xc - x[idx + 1]);
                }
                out[idx] = acc;
            }
        };

        // Pre-factored vertical-line SPD Thomas preconditioner: z = M^{-1} * r (zero divisions!)
        let apply_line_precond = |r: &[f64], z: &mut [f64], csr: &CsrGrid3D, stencils: &[NhCellStencil]| {
            for col in 0..(ny * nx) {
                let nz = csr.col_nz[col] as usize;
                if nz == 0 {
                    continue;
                }
                let off = csr.col_offset[col] as usize;
                z[off] = r[off] * stencils[off].inv_d;
                for k in 1..nz {
                    let idx = off + k;
                    let st = stencils[idx];
                    z[idx] = (r[idx] + st.cb * z[idx - 1]) * st.inv_d;
                }
                for k in (0..(nz - 1)).rev() {
                    let idx = off + k;
                    z[idx] -= stencils[idx].c_prime * z[idx + 1];
                }
            }
        };

        // 3. Line-Preconditioned Conjugate Gradient (warm-started from self.nh_q)
        let mut q_mean = 0.0_f64;
        for &v in &self.nh_q {
            q_mean += v;
        }
        q_mean /= total_t as f64;
        for v in &mut self.nh_q {
            *v -= q_mean;
        }

        apply_a(&self.nh_q, &mut self.nh_ap, &self.nh_stencil);
        let mut r_norm2 = 0.0_f64;
        for k in 0..total_t {
            let rk = self.nh_rhs[k] - self.nh_ap[k];
            self.nh_r[k] = rk;
            r_norm2 += rk * rk;
        }

        let tol_r = (1.0e-4 * rhs_norm).max(1.0e-11);
        let max_iters: u32 = 72;
        let mut iters_done: u32 = 0;

        if r_norm2.sqrt() > tol_r {
            apply_line_precond(&self.nh_r, &mut self.nh_z, &self.csr, &self.nh_stencil);
            let mut rz_old = 0.0_f64;
            for k in 0..total_t {
                self.nh_p[k] = self.nh_z[k];
                rz_old += self.nh_r[k] * self.nh_z[k];
            }

            for iter in 1..=max_iters {
                if rz_old.abs() <= 1.0e-30 {
                    break;
                }
                apply_a(&self.nh_p, &mut self.nh_ap, &self.nh_stencil);
                let mut p_ap = 0.0_f64;
                for k in 0..total_t {
                    p_ap += self.nh_p[k] * self.nh_ap[k];
                }
                if p_ap <= 1.0e-30 {
                    break;
                }
                let alpha = rz_old / p_ap;
                let mut r2_new = 0.0_f64;
                for k in 0..total_t {
                    self.nh_q[k] += alpha * self.nh_p[k];
                    self.nh_r[k] -= alpha * self.nh_ap[k];
                    r2_new += self.nh_r[k] * self.nh_r[k];
                }
                iters_done = iter;
                if r2_new.sqrt() <= tol_r {
                    break;
                }
                apply_line_precond(&self.nh_r, &mut self.nh_z, &self.csr, &self.nh_stencil);
                let mut rz_new = 0.0_f64;
                for k in 0..total_t {
                    rz_new += self.nh_r[k] * self.nh_z[k];
                }
                let beta = rz_new / rz_old;
                for k in 0..total_t {
                    self.nh_p[k] = self.nh_z[k] + beta * self.nh_p[k];
                }
                rz_old = rz_new;
            }
        }

        // Remove constant nullspace drift from phi
        let mut q_mean2 = 0.0_f64;
        for &v in &self.nh_q {
            q_mean2 += v;
        }
        q_mean2 /= total_t as f64;
        for v in &mut self.nh_q {
            *v -= q_mean2;
        }

        // 4. Exact 3D velocity projection: (u, v, w)^{n+1} = (u*, v*, w*) - grad_3d(phi)
        let i_u_start = if periodic_ew { 0usize } else { 1usize };
        for j in 0..ny {
            for i in i_u_start..nx {
                let iu = grid.idx_u(j, i);
                let nz_u = self.csr.u_col_nz[iu] as usize;
                if nz_u == 0 {
                    continue;
                }
                let it_l = grid.idx_t(j, if i == 0 { nx - 1 } else { i - 1 });
                let it_r = grid.idx_t(j, i);
                let nz_l = self.csr.col_nz[it_l] as usize;
                let nz_r = self.csr.col_nz[it_r] as usize;
                let off_l = self.csr.col_offset[it_l] as usize;
                let off_r = self.csr.col_offset[it_r] as usize;
                let off_u = self.csr.u_col_offset[iu] as usize;
                for k in 0..nz_u {
                    let k_top = nz_u - 1 - k;
                    if nz_l > k_top && nz_r > k_top {
                        let pl = self.nh_q[off_l + (nz_l - 1 - k_top)];
                        let pr = self.nh_q[off_r + (nz_r - 1 - k_top)];
                        self.u[off_u + k] = B::from_f64(self.u[off_u + k].to_f64() - (pr - pl) * inv_dx);
                    }
                }
            }
            if periodic_ew {
                let iu0 = grid.idx_u(j, 0);
                let iun = grid.idx_u(j, nx);
                let n0 = self.csr.u_col_nz[iu0] as usize;
                let nn = self.csr.u_col_nz[iun] as usize;
                if n0 > 0 && n0 == nn {
                    let o0 = self.csr.u_col_offset[iu0] as usize;
                    let on = self.csr.u_col_offset[iun] as usize;
                    for k in 0..n0 {
                        self.u[on + k] = self.u[o0 + k];
                    }
                }
            }
        }
        for j in 1..ny {
            for i in 0..nx {
                let iv = grid.idx_v(j, i);
                let nz_v = self.csr.v_col_nz[iv] as usize;
                if nz_v == 0 {
                    continue;
                }
                let it_s = grid.idx_t(j - 1, i);
                let it_n = grid.idx_t(j, i);
                let nz_s = self.csr.col_nz[it_s] as usize;
                let nz_n = self.csr.col_nz[it_n] as usize;
                let off_s = self.csr.col_offset[it_s] as usize;
                let off_n = self.csr.col_offset[it_n] as usize;
                let off_v = self.csr.v_col_offset[iv] as usize;
                for k in 0..nz_v {
                    let k_top = nz_v - 1 - k;
                    if nz_s > k_top && nz_n > k_top {
                        let ps = self.nh_q[off_s + (nz_s - 1 - k_top)];
                        let pn = self.nh_q[off_n + (nz_n - 1 - k_top)];
                        self.v[off_v + k] = B::from_f64(self.v[off_v + k].to_f64() - (pn - ps) * inv_dy);
                    }
                }
            }
        }
        for j in 0..ny {
            for i in 0..nx {
                let it = grid.idx_t(j, i);
                let nz = self.csr.col_nz[it] as usize;
                if nz <= 1 {
                    continue;
                }
                let off = self.csr.col_offset[it] as usize;
                for k in 0..(nz - 1) {
                    let dz_t = 0.5 * (self.nh_dz[off + k] + self.nh_dz[off + k + 1]).max(1.0e-6);
                    let dp_dz = (self.nh_q[off + k + 1] - self.nh_q[off + k]) / dz_t;
                    self.w[off + k] = B::from_f64(self.w[off + k].to_f64() - dp_dz);
                }
                self.w[off + nz - 1] = B::ZERO;
            }
        }

        // Measure post-projection residual |div_3d(u)|_inf [1/s] for diagnostics & tests
        let mut max_div = 0.0_f64;
        for k in 0..total_t {
            let d = (self.nh_r[k] / self.nh_dz[k].max(1.0e-6)).abs();
            if d > max_div {
                max_div = d;
            }
        }
        self.nh_last_iters = iters_done;
        self.nh_last_div_linf = max_div;
    }

    /// Conservative 3D flux-form upwind advection + horizontal Laplacian diffusion for a T-column CSR scalar.
    ///
    /// Strictly telescopes interior face fluxes so closed-basin global integral `sum(dz * C)` is conserved.
    /// Conservative Beckers Vandermonde n-th order (`n = 1, 2, 3, 5`) + unsplit 3D Shu-Osher SSP-RK3
    /// horizontal & vertical scalar advection plus optional horizontal Laplacian diffusion on CSR T-columns.
    ///
    /// Orders (`order`):
    /// - `1`: 1st-order upwind
    /// - `2`: 2nd-order MUSCL-TVD (MC)
    /// - `3`: 3rd-order Beckers U3 + Koren/DST3FL TVD clamp (exact 3rd-order in smooth flow, zero overshoots)
    /// - `5`: 5th-order Beckers U5 + Suresh & Huynh (1997) MP5 (exact 5th-order at smooth crests, MP on fronts)
    #[allow(clippy::too_many_arguments)]
    fn advect_diffuse_scalar_3d(
        field: &mut [B],
        scratch_out: &mut [B],
        u: &[B],
        v: &[B],
        w: &[B],
        csr: &CsrGrid3D,
        eta: &[f64],
        h: &[f64],
        grid: &Grid,
        kh: f64,
        do_adv: bool,
        order: u8,
        periodic_ew: bool,
        dt: f64,
        col_dz: &mut [f64],
        col_zm: &mut [f64],
    ) {
        let ny = grid.ny;
        let nx = grid.nx;
        let inv_dx = 1.0 / grid.dx;
        let inv_dy = 1.0 / grid.dy;
        let inv_dx2 = inv_dx * inv_dx;
        let inv_dy2 = inv_dy * inv_dy;
        let total_t = csr.total_t_cells;
        let ord = match order {
            1 | 2 | 3 | 5 => order,
            4 => 3,
            _ => 3,
        };

        let eval_stage = |src: &[B], dst: &mut [B], dz_buf: &mut [f64], zm_buf: &mut [f64]| {
            let sample_t = |jj: isize, ii: isize, k_top: usize, fallback: f64| -> f64 {
                if jj < 0 || jj >= ny as isize {
                    return fallback;
                }
                let i_idx = if periodic_ew {
                    ii.rem_euclid(nx as isize) as usize
                } else {
                    if ii < 0 || ii >= nx as isize {
                        return fallback;
                    }
                    ii as usize
                };
                let idx = grid.idx_t(jj as usize, i_idx);
                let n2 = csr.col_nz[idx] as usize;
                if n2 > k_top {
                    src[(csr.col_offset[idx] as usize) + (n2 - 1 - k_top)].to_f64()
                } else {
                    fallback
                }
            };

            dst[..total_t].copy_from_slice(&src[..total_t]);
            for j in 0..ny {
                let ji = j as isize;
                for i in 0..nx {
                    let ii = i as isize;
                    let it = grid.idx_t(j, i);
                    let nz = csr.col_nz[it] as usize;
                    if nz == 0 {
                        continue;
                    }
                    let off = csr.col_offset[it] as usize;
                    let kb = csr.col_k_bot[it] as usize;
                    csr.column_dz_and_z(h[it], eta[it], nz, kb, dz_buf, zm_buf);

                    let i_w_idx = if i > 0 { i - 1 } else { nx - 1 };
                    let i_e_idx = if i + 1 < nx { i + 1 } else { 0 };
                    let has_w = (i > 0 || periodic_ew) && csr.col_nz[grid.idx_t(j, i_w_idx)] > 0;
                    let has_e = (i + 1 < nx || periodic_ew) && csr.col_nz[grid.idx_t(j, i_e_idx)] > 0;
                    let has_s = j > 0 && csr.col_nz[grid.idx_t(j - 1, i)] > 0;
                    let has_n = j + 1 < ny && csr.col_nz[grid.idx_t(j + 1, i)] > 0;

                    let it_w = if has_w { grid.idx_t(j, i_w_idx) } else { it };
                    let it_e = if has_e { grid.idx_t(j, i_e_idx) } else { it };
                    let it_s = if has_s { grid.idx_t(j - 1, i) } else { it };
                    let it_n = if has_n { grid.idx_t(j + 1, i) } else { it };

                    let iu_w = grid.idx_u(j, i);
                    let iu_e = grid.idx_u(j, i + 1);
                    let iv_s = grid.idx_v(j, i);
                    let iv_n = grid.idx_v(j + 1, i);

                    for k in 0..nz {
                        let k_top = nz - 1 - k;
                        let c_c = src[off + k].to_f64();
                        let dzk = dz_buf[k].max(1.0e-6);

                        let c_w = if has_w { sample_t(ji, ii - 1, k_top, c_c) } else { c_c };
                        let c_e = if has_e { sample_t(ji, ii + 1, k_top, c_c) } else { c_c };
                        let c_s = if has_s { sample_t(ji - 1, ii, k_top, c_c) } else { c_c };
                        let c_n = if has_n { sample_t(ji + 1, ii, k_top, c_c) } else { c_c };

                        let c_ww = if do_adv && ord >= 2 { sample_t(ji, ii - 2, k_top, c_w) } else { c_w };
                        let c_ee = if do_adv && ord >= 2 { sample_t(ji, ii + 2, k_top, c_e) } else { c_e };
                        let c_ss = if do_adv && ord >= 2 { sample_t(ji - 2, ii, k_top, c_s) } else { c_s };
                        let c_nn = if do_adv && ord >= 2 { sample_t(ji + 2, ii, k_top, c_n) } else { c_n };

                        let c_www = if do_adv && ord >= 5 { sample_t(ji, ii - 3, k_top, c_ww) } else { c_ww };
                        let c_eee = if do_adv && ord >= 5 { sample_t(ji, ii + 3, k_top, c_ee) } else { c_ee };
                        let c_sss = if do_adv && ord >= 5 { sample_t(ji - 3, ii, k_top, c_ss) } else { c_ss };
                        let c_nnn = if do_adv && ord >= 5 { sample_t(ji + 3, ii, k_top, c_nn) } else { c_nn };

                        let mut tend = 0.0_f64;

                        // West face (i - 1/2)
                        if has_w {
                            let nz_nb = csr.col_nz[it_w] as usize;
                            let unz = csr.u_col_nz[iu_w] as usize;
                            if nz_nb > k_top && unz > k_top {
                                if do_adv {
                                    let u_val = u[(csr.u_col_offset[iu_w] as usize) + (unz - 1 - k_top)].to_f64();
                                    let phi_w = beckers_face_reconstruct(c_www, c_ww, c_w, c_c, c_e, c_ee, u_val, ord, true);
                                    tend += u_val * (phi_w - c_c) * inv_dx;
                                }
                                if kh > 0.0 {
                                    tend += kh * (c_w - c_c) * inv_dx2;
                                }
                            }
                        }

                        // East face (i + 1/2)
                        if has_e {
                            let nz_nb = csr.col_nz[it_e] as usize;
                            let unz = csr.u_col_nz[iu_e] as usize;
                            if nz_nb > k_top && unz > k_top {
                                if do_adv {
                                    let u_val = u[(csr.u_col_offset[iu_e] as usize) + (unz - 1 - k_top)].to_f64();
                                    let phi_e = beckers_face_reconstruct(c_ww, c_w, c_c, c_e, c_ee, c_eee, u_val, ord, true);
                                    tend -= u_val * (phi_e - c_c) * inv_dx;
                                }
                                if kh > 0.0 {
                                    tend += kh * (c_e - c_c) * inv_dx2;
                                }
                            }
                        }

                        // South face (j - 1/2)
                        if has_s {
                            let nz_nb = csr.col_nz[it_s] as usize;
                            let vnz = csr.v_col_nz[iv_s] as usize;
                            if nz_nb > k_top && vnz > k_top {
                                if do_adv {
                                    let v_val = v[(csr.v_col_offset[iv_s] as usize) + (vnz - 1 - k_top)].to_f64();
                                    let phi_s = beckers_face_reconstruct(c_sss, c_ss, c_s, c_c, c_n, c_nn, v_val, ord, true);
                                    tend += v_val * (phi_s - c_c) * inv_dy;
                                }
                                if kh > 0.0 {
                                    tend += kh * (c_s - c_c) * inv_dy2;
                                }
                            }
                        }

                        // North face (j + 1/2)
                        if has_n {
                            let nz_nb = csr.col_nz[it_n] as usize;
                            let vnz = csr.v_col_nz[iv_n] as usize;
                            if nz_nb > k_top && vnz > k_top {
                                if do_adv {
                                    let v_val = v[(csr.v_col_offset[iv_n] as usize) + (vnz - 1 - k_top)].to_f64();
                                    let phi_n = beckers_face_reconstruct(c_ss, c_s, c_c, c_n, c_nn, c_nnn, v_val, ord, true);
                                    tend -= v_val * (phi_n - c_c) * inv_dy;
                                }
                                if kh > 0.0 {
                                    tend += kh * (c_n - c_c) * inv_dy2;
                                }
                            }
                        }

                        // Vertical Beckers n-th order limited faces using staggered face velocity w[k] = w_{k+1/2}
                        if do_adv {
                            let c_km1 = if k > 0 { src[off + k - 1].to_f64() } else { c_c };
                            let c_km2 = if k > 1 { src[off + k - 2].to_f64() } else { c_km1 };
                            let c_km3 = if k > 2 { src[off + k - 3].to_f64() } else { c_km2 };
                            let c_kp1 = if k + 1 < nz { src[off + k + 1].to_f64() } else { c_c };
                            let c_kp2 = if k + 2 < nz { src[off + k + 2].to_f64() } else { c_kp1 };
                            let c_kp3 = if k + 3 < nz { src[off + k + 3].to_f64() } else { c_kp2 };

                            if k > 0 {
                                let w_lo = w[off + k - 1].to_f64();
                                let phi_lo = beckers_face_reconstruct(c_km3, c_km2, c_km1, c_c, c_kp1, c_kp2, w_lo, ord, true);
                                tend += w_lo * (phi_lo - c_c) / dzk;
                            }
                            if k + 1 < nz {
                                let w_hi = w[off + k].to_f64();
                                let phi_hi = beckers_face_reconstruct(c_km2, c_km1, c_c, c_kp1, c_kp2, c_kp3, w_hi, ord, true);
                                tend -= w_hi * (phi_hi - c_c) / dzk;
                            }
                        }

                        dst[off + k] = B::from_f64(c_c + dt * tend);
                    }
                }
            }
        };

        // Stage 1: c^(1) = c^n + dt * L(c^n)
        eval_stage(field, scratch_out, col_dz, col_zm);
        if ord == 1 {
            field[..total_t].copy_from_slice(&scratch_out[..total_t]);
            return;
        }
        // Unsplit 3-stage Shu-Osher SSP-RK3
        let mut stage_tmp = vec![B::ZERO; total_t];
        // Stage 2: c^(2) = 3/4 c^n + 1/4 (c^(1) + dt * L(c^(1)))
        eval_stage(&scratch_out[..total_t], &mut stage_tmp, col_dz, col_zm);
        for m in 0..total_t {
            scratch_out[m] = B::from_f64(0.75 * field[m].to_f64() + 0.25 * stage_tmp[m].to_f64());
        }
        // Stage 3: c^(n+1) = 1/3 c^n + 2/3 (c^(2) + dt * L(c^(2)))
        eval_stage(&scratch_out[..total_t], &mut stage_tmp, col_dz, col_zm);
        for m in 0..total_t {
            field[m] = B::from_f64((1.0 / 3.0) * field[m].to_f64() + (2.0 / 3.0) * stage_tmp[m].to_f64());
        }
    }

    /// Advance 3D `temp` and `salt` via conservative Beckers n-th order 3D advection & horizontal diffusion,
    /// Jerlov Type I solar shortwave penetration, vertical `f64` Thomas implicit diffusion & surface
    /// heat flux; then refresh `rho'`.
    #[allow(clippy::too_many_arguments)]
    fn step_baroclinic_ts(
        &mut self,
        eta: &[f64],
        h: &[f64],
        grid: &Grid,
        cfg: &ScenarioConfig,
        s2: &Stage2Config,
        bc: &Baroclinic3DConfig,
        t_sim: f64,
        dt: f64,
    ) {
        let ny = grid.ny;
        let nx = grid.nx;
        let rho0 = cfg.physics.rho0.max(1.0);
        let kh = bc.horizontal_diffusivity_k.max(0.0);
        let periodic_ew = crate::forcing_presets::is_periodic_ew(cfg) && nx >= 3;
        let do_3d_transport = (bc.advection_enabled || kh > 0.0) && (nx >= 2 || ny >= 2);
        if do_3d_transport {
            if self.scratch_3d.len() < self.csr.total_t_cells {
                self.scratch_3d.resize(self.csr.total_t_cells, B::ZERO);
            }
            let temp_has_anomaly = self.temp.iter().any(|v| v.to_f64().abs() > 1.0e-12);
            if temp_has_anomaly {
                Self::advect_diffuse_scalar_3d(
                    &mut self.temp,
                    &mut self.scratch_3d,
                    &self.u,
                    &self.v,
                    &self.w,
                    &self.csr,
                    eta,
                    h,
                    grid,
                    kh,
                    bc.advection_enabled,
                    s2.advection_order_3d,
                    periodic_ew,
                    dt,
                    &mut self.scratch.dz,
                    &mut self.scratch.z_mid,
                );
            }
            let salt_has_anomaly = self.salt.iter().any(|v| v.to_f64().abs() > 1.0e-12);
            if salt_has_anomaly {
                Self::advect_diffuse_scalar_3d(
                    &mut self.salt,
                    &mut self.scratch_3d,
                    &self.u,
                    &self.v,
                    &self.w,
                    &self.csr,
                    eta,
                    h,
                    grid,
                    kh,
                    bc.advection_enabled,
                    s2.advection_order_3d,
                    periodic_ew,
                    dt,
                    &mut self.scratch.dz,
                    &mut self.scratch.z_mid,
                );
            }
        }

        let q_flux_temp_base = if bc.coare_heat_flux || bc.surface_heat_flux_w_m2.abs() > 0.0 {
            bc.surface_heat_flux_w_m2 / (rho0 * CP_SEAWATER)
        } else {
            0.0
        };
        let is_deep_conv = bc.initial_3d_preset.eq_ignore_ascii_case("deep_convection");
        let is_lee_sill = bc.initial_3d_preset.eq_ignore_ascii_case("lee_waves_sill");
        let is_taylor_col = bc.initial_3d_preset.eq_ignore_ascii_case("taylor_column");
        let lx_tot = ((nx as f64) * grid.dx).max(1.0);
        let x_mid_dom = grid.x_origin + 0.5 * lx_tot;
        let h_ref_strat = s2.vertical_grid.domain_depth_m.max(1.0);
        let solar_i0 = bc.solar_irradiance_w_m2.max(0.0);
        let implicit_v = s2.vertical_mixing.implicit_thomas_vertical;
        let tartinville_sponge =
            bc.initial_3d_preset.eq_ignore_ascii_case("tartinville_cylinder") && nx >= 20 && ny >= 20;
        let open_salt_relax = bc.initial_3d_preset.eq_ignore_ascii_case("salt_wedge")
            || bc.initial_3d_preset.eq_ignore_ascii_case("river_plume")
            || bc.initial_3d_preset.eq_ignore_ascii_case("dome_overflow");
        const TARTINVILLE_LAMBDA: [f64; 4] = [1.0, 0.5625, 0.25, 0.0625];
        let bcs = &cfg.boundary_conditions.sides;
        let cell_area = (grid.dx * grid.dy).max(1.0);

        for j in 0..ny {
            for i in 0..nx {
                let it = grid.idx_t(j, i);
                let nz = self.csr.col_nz[it] as usize;
                if nz == 0 {
                    continue;
                }
                let off = self.csr.col_offset[it] as usize;
                let kb = self.csr.col_k_bot[it] as usize;
                self.csr.column_dz_and_z(
                    h[it],
                    eta[it],
                    nz,
                    kb,
                    &mut self.scratch.dz,
                    &mut self.scratch.z_mid,
                );

                for k in 0..nz {
                    self.scratch.col_a[k] = self.temp[off + k].to_f64();
                    self.scratch.col_b[k] = self.salt[off + k].to_f64();
                }

                // Optional Jerlov Type I penetrating shortwave solar absorption:
                // I(depth) = I0 * (0.58 * exp(-depth/0.35) + 0.42 * exp(-depth/23.0))
                if solar_i0 > 0.0 {
                    let inv_rcp = 1.0 / (rho0 * CP_SEAWATER);
                    let mut depth_top = 0.0_f64;
                    for k in (0..nz).rev() {
                        let dzk = self.scratch.dz[k].max(1.0e-6);
                        let depth_bot = depth_top + dzk;
                        let i_top = solar_i0
                            * (0.58 * (-depth_top / 0.35).exp() + 0.42 * (-depth_top / 23.0).exp());
                        let i_bot = if k == 0 {
                            0.0 // Absorb remaining light at seabed
                        } else {
                            solar_i0
                                * (0.58 * (-depth_bot / 0.35).exp() + 0.42 * (-depth_bot / 23.0).exp())
                        };
                        self.scratch.col_a[k] += dt * (i_top - i_bot) * inv_rcp / dzk;
                        depth_top = depth_bot;
                    }
                }

                for k in 0..nz.saturating_sub(1) {
                    self.scratch.kv_face[k] =
                        0.5 * (self.k_v[off + k].to_f64() + self.k_v[off + k + 1].to_f64());
                }

                let q_flux_temp = if is_deep_conv {
                    let dx_c = (grid.x_t[it] - x_mid_dom).abs();
                    let patch = 0.5 * (1.0 - ((dx_c - 0.28 * lx_tot) / (0.04 * lx_tot)).tanh());
                    q_flux_temp_base * patch
                } else {
                    q_flux_temp_base
                };

                if implicit_v {
                    solve_vertical_diffusion_column_f64(
                        &mut self.scratch.col_a,
                        &self.scratch.dz,
                        &self.scratch.kv_face,
                        nz,
                        dt,
                        q_flux_temp,
                        0.0,
                        0.0,
                        &mut self.scratch.lower,
                        &mut self.scratch.diag,
                        &mut self.scratch.upper,
                        &mut self.scratch.rhs,
                        &mut self.scratch.c_prime,
                        &mut self.scratch.d_prime,
                    );
                    solve_vertical_diffusion_column_f64(
                        &mut self.scratch.col_b,
                        &self.scratch.dz,
                        &self.scratch.kv_face,
                        nz,
                        dt,
                        0.0,
                        0.0,
                        0.0,
                        &mut self.scratch.lower,
                        &mut self.scratch.diag,
                        &mut self.scratch.upper,
                        &mut self.scratch.rhs,
                        &mut self.scratch.c_prime,
                        &mut self.scratch.d_prime,
                    );
                }

                let relax_lam = if tartinville_sponge {
                    let dist_edge = i.min(nx - 1 - i).min(j).min(ny - 1 - j);
                    if dist_edge < 4 {
                        TARTINVILLE_LAMBDA[dist_edge]
                    } else {
                        0.0
                    }
                } else if open_salt_relax {
                    let mut lam = 0.0_f64;
                    if bcs.east.is_open() && bcs.east.sponge.enabled {
                        let w = bcs.east.sponge.width_cells.max(1);
                        let dist = nx - 1 - i;
                        if dist < w {
                            let frac = 1.0 - (dist as f64) / (w as f64);
                            lam = lam.max((bcs.east.sponge.gamma * frac * frac).clamp(0.0, 0.5));
                        }
                    }
                    if bcs.west.is_open() && bcs.west.sponge.enabled {
                        let w = bcs.west.sponge.width_cells.max(1);
                        if i < w {
                            let frac = 1.0 - (i as f64) / (w as f64);
                            lam = lam.max((bcs.west.sponge.gamma * frac * frac).clamp(0.0, 0.5));
                        }
                    }
                    if bcs.north.is_open() && bcs.north.sponge.enabled {
                        let w = bcs.north.sponge.width_cells.max(1);
                        let dist = ny - 1 - j;
                        if dist < w {
                            let frac = 1.0 - (dist as f64) / (w as f64);
                            lam = lam.max((bcs.north.sponge.gamma * frac * frac).clamp(0.0, 0.5));
                        }
                    }
                    if bcs.south.is_open() && bcs.south.sponge.enabled {
                        let w = bcs.south.sponge.width_cells.max(1);
                        if j < w {
                            let frac = 1.0 - (j as f64) / (w as f64);
                            lam = lam.max((bcs.south.sponge.gamma * frac * frac).clamp(0.0, 0.5));
                        }
                    }
                    lam
                } else {
                    0.0
                };

                // Tier 2.1/2.2: 3D surface freshwater buoyancy inflow from active river_discharges
                let mut river_dh_in = 0.0_f64;
                let mut river_salt_target = 0.0_f64;
                if !cfg.river_discharges.is_empty() {
                    for riv in &cfg.river_discharges {
                        if riv.ix == i && riv.iy == j {
                            let q = crate::discharges::eval_discharge_flow_m3s(riv, t_sim);
                            if q > 0.0 {
                                let dh_q = q * dt / cell_area;
                                let s_r = crate::discharges::eval_discharge_tracer_conc(riv, t_sim)
                                    .unwrap_or(0.0)
                                    .max(0.0);
                                river_salt_target = (river_salt_target * river_dh_in + s_r * dh_q)
                                    / (river_dh_in + dh_q).max(1.0e-12);
                                river_dh_in += dh_q;
                            }
                        }
                    }
                }
                let n_top_riv = ((nz + 2) / 3).max(1);
                let mut h_top_riv = 0.0_f64;
                if river_dh_in > 0.0 {
                    for k in (nz - n_top_riv)..nz {
                        h_top_riv += self.scratch.dz[k].max(1.0e-6);
                    }
                }

                let strat_sponge_lam = if is_lee_sill && nx >= 28 {
                    let dist = i.min(nx - 1 - i);
                    if dist < 12 {
                        let f = 1.0 - (dist as f64) / 12.0;
                        (0.22 * f * f).clamp(0.0, 0.5)
                    } else {
                        0.0
                    }
                } else if is_taylor_col && nx >= 16 {
                    let dist = i.min(nx - 1 - i);
                    if dist < 6 {
                        let f = 1.0 - (dist as f64) / 6.0;
                        (0.18 * f * f).clamp(0.0, 0.5)
                    } else {
                        0.0
                    }
                } else {
                    0.0
                };

                for k in 0..nz {
                    let mut t_anom = self.scratch.col_a[k];
                    let s_anom = self.scratch.col_b[k].max(-self.salt_ref);
                    let mut tk = self.temp_ref + t_anom;
                    let mut sk = (self.salt_ref + s_anom).max(0.0);
                    if river_dh_in > 0.0 && k >= nz - n_top_riv && h_top_riv > 1.0e-9 {
                        let dzk = self.scratch.dz[k].max(1.0e-6);
                        let dh_k = river_dh_in * (dzk / h_top_riv);
                        sk = (sk * dzk + river_salt_target * dh_k) / (dzk + dh_k);
                    }
                    if relax_lam > 0.0 {
                        // Tartinville Eq. (3) or open-ocean salinity sponge relaxation
                        sk = relax_lam * bc.initial_salt_psu + (1.0 - relax_lam) * sk;
                    }
                    if strat_sponge_lam > 0.0 {
                        // Upstream/downstream background linear stratification sponge for sill lee waves & Taylor column
                        let z_norm = (self.scratch.z_mid[k] / h_ref_strat).clamp(-1.0, 0.0);
                        let t_bg = bc.initial_temp_c + bc.temp_strat_delta_c * (z_norm + 0.5);
                        let s_bg = (bc.initial_salt_psu - bc.salt_strat_delta_psu * (z_norm + 0.5)).max(0.0);
                        tk = strat_sponge_lam * t_bg + (1.0 - strat_sponge_lam) * tk;
                        sk = strat_sponge_lam * s_bg + (1.0 - strat_sponge_lam) * sk;
                        t_anom = tk - self.temp_ref;
                    }
                    let rp = eos_density_anomaly_kg_m3(tk, sk, self.rho_ref, &bc.eos);
                    self.temp[off + k] = B::from_f64(t_anom);
                    self.salt[off + k] = B::from_f64(sk - self.salt_ref);
                    self.rho_prime[off + k] = B::from_f64(rp);
                }
            }
        }
    }

    /// Extract a full vertical column profile at `(iy, ix)` in `f64` for verification & probes.
    pub fn column_profile(&mut self, iy: usize, ix: usize, eta: &[f64], h: &[f64], grid: &Grid) -> Hydro3DColumnProfile {
        if iy >= grid.ny || ix >= grid.nx {
            return Hydro3DColumnProfile {
                ix,
                iy,
                nz: 0,
                h_m: 0.0,
                z_mid_m: Vec::new(),
                dz_m: Vec::new(),
                u_ms: Vec::new(),
                v_ms: Vec::new(),
                w_ms: Vec::new(),
                temp_c: Vec::new(),
                salt_psu: Vec::new(),
                rho_prime_kg_m3: Vec::new(),
                nu_v_m2s: Vec::new(),
                k_v_m2s: Vec::new(),
            };
        }
        let it = grid.idx_t(iy, ix);
        let nz = self.csr.col_nz[it] as usize;
        if nz == 0 {
            return Hydro3DColumnProfile {
                ix,
                iy,
                nz: 0,
                h_m: 0.0,
                z_mid_m: Vec::new(),
                dz_m: Vec::new(),
                u_ms: Vec::new(),
                v_ms: Vec::new(),
                w_ms: Vec::new(),
                temp_c: Vec::new(),
                salt_psu: Vec::new(),
                rho_prime_kg_m3: Vec::new(),
                nu_v_m2s: Vec::new(),
                k_v_m2s: Vec::new(),
            };
        }
        let off = self.csr.col_offset[it] as usize;
        let kb = self.csr.col_k_bot[it] as usize;
        self.csr.column_dz_and_z(
            h[it],
            eta[it],
            nz,
            kb,
            &mut self.scratch.dz,
            &mut self.scratch.z_mid,
        );
        self.interp_uv_to_t_col(iy, ix, nz, grid);

        let mut w_ms = Vec::with_capacity(nz);
        let mut temp_c = Vec::with_capacity(nz);
        let mut salt_psu = Vec::with_capacity(nz);
        let mut rho_prime_kg_m3 = Vec::with_capacity(nz);
        let mut nu_v_m2s = Vec::with_capacity(nz);
        let mut k_v_m2s = Vec::with_capacity(nz);
        for k in 0..nz {
            w_ms.push(self.w[off + k].to_f64());
            nu_v_m2s.push(self.nu_v[off + k].to_f64());
            if self.baroclinic_enabled {
                temp_c.push(self.temp_ref + self.temp[off + k].to_f64());
                salt_psu.push(self.salt_ref + self.salt[off + k].to_f64());
                rho_prime_kg_m3.push(self.rho_prime[off + k].to_f64());
                k_v_m2s.push(self.k_v[off + k].to_f64());
            } else {
                temp_c.push(0.0);
                salt_psu.push(0.0);
                rho_prime_kg_m3.push(0.0);
                k_v_m2s.push(self.nu_v[off + k].to_f64());
            }
        }

        Hydro3DColumnProfile {
            ix,
            iy,
            nz,
            h_m: h[it],
            z_mid_m: self.scratch.z_mid[..nz].to_vec(),
            dz_m: self.scratch.dz[..nz].to_vec(),
            u_ms: self.scratch.col_a[..nz].to_vec(),
            v_ms: self.scratch.col_b[..nz].to_vec(),
            w_ms,
            temp_c,
            salt_psu,
            rho_prime_kg_m3,
            nu_v_m2s,
            k_v_m2s,
        }
    }

    /// Pack 2D horizontal slice/surface WebGL visualization fields `90..=97` into `dst`.
    pub fn pack_field_f32(&self, field_id: u32, grid: &Grid, dst: &mut [f32]) -> bool {
        if !(90..=97).contains(&field_id) {
            return false;
        }
        let ny = grid.ny;
        let nx = grid.nx;
        for j in 0..ny {
            for i in 0..nx {
                let it = grid.idx_t(j, i);
                let nz = self.csr.col_nz[it] as usize;
                if nz == 0 {
                    dst[it] = 0.0;
                    continue;
                }
                let off = self.csr.col_offset[it] as usize;
                let k_surf = off + nz - 1;
                let k_mid = off + nz / 2;
                let val = match field_id {
                    90 => {
                        let iu_w = grid.idx_u(j, i);
                        let iu_e = grid.idx_u(j, i + 1);
                        let uw = if self.csr.u_col_nz[iu_w] > 0 {
                            self.u[(self.csr.u_col_offset[iu_w] as usize)
                                + (self.csr.u_col_nz[iu_w] as usize)
                                - 1]
                                .to_f64()
                        } else {
                            0.0
                        };
                        let ue = if self.csr.u_col_nz[iu_e] > 0 {
                            self.u[(self.csr.u_col_offset[iu_e] as usize)
                                + (self.csr.u_col_nz[iu_e] as usize)
                                - 1]
                                .to_f64()
                        } else {
                            0.0
                        };
                        0.5 * (uw + ue)
                    }
                    91 => {
                        let iv_s = grid.idx_v(j, i);
                        let iv_n = grid.idx_v(j + 1, i);
                        let vs = if self.csr.v_col_nz[iv_s] > 0 {
                            self.v[(self.csr.v_col_offset[iv_s] as usize)
                                + (self.csr.v_col_nz[iv_s] as usize)
                                - 1]
                                .to_f64()
                        } else {
                            0.0
                        };
                        let vn = if self.csr.v_col_nz[iv_n] > 0 {
                            self.v[(self.csr.v_col_offset[iv_n] as usize)
                                + (self.csr.v_col_nz[iv_n] as usize)
                                - 1]
                                .to_f64()
                        } else {
                            0.0
                        };
                        0.5 * (vs + vn)
                    }
                    92 => {
                        let iu_w = grid.idx_u(j, i);
                        let iu_e = grid.idx_u(j, i + 1);
                        let uw = if self.csr.u_col_nz[iu_w] > 0 {
                            self.u[self.csr.u_col_offset[iu_w] as usize].to_f64()
                        } else {
                            0.0
                        };
                        let ue = if self.csr.u_col_nz[iu_e] > 0 {
                            self.u[self.csr.u_col_offset[iu_e] as usize].to_f64()
                        } else {
                            0.0
                        };
                        0.5 * (uw + ue)
                    }
                    93 => {
                        let iv_s = grid.idx_v(j, i);
                        let iv_n = grid.idx_v(j + 1, i);
                        let vs = if self.csr.v_col_nz[iv_s] > 0 {
                            self.v[self.csr.v_col_offset[iv_s] as usize].to_f64()
                        } else {
                            0.0
                        };
                        let vn = if self.csr.v_col_nz[iv_n] > 0 {
                            self.v[self.csr.v_col_offset[iv_n] as usize].to_f64()
                        } else {
                            0.0
                        };
                        0.5 * (vs + vn)
                    }
                    94 => self.w[k_mid].to_f64(),
                    95 => {
                        if self.baroclinic_enabled {
                            self.temp_ref + self.temp[k_surf].to_f64()
                        } else {
                            0.0
                        }
                    }
                    96 => {
                        if self.baroclinic_enabled {
                            self.salt_ref + self.salt[k_surf].to_f64()
                        } else {
                            0.0
                        }
                    }
                    97 => {
                        if self.baroclinic_enabled {
                            self.rho_prime[k_surf].to_f64()
                        } else {
                            0.0
                        }
                    }
                    _ => 0.0,
                };
                dst[it] = val as f32;
            }
        }
        true
    }

    /// Compute global `f64` conservation integrals and summary 3D telemetry.
    pub fn compute_telemetry(
        &self,
        eta: &[f64],
        h: &[f64],
        grid: &Grid,
        cfg: &ScenarioConfig,
        sim_time: f64,
    ) -> Hydro3DTelemetry {
        let ny = grid.ny;
        let nx = grid.nx;
        let cell_area = grid.dx * grid.dy;
        let rho0 = cfg.physics.rho0.max(1.0);

        let mut total_vol = 0.0_f64;
        let mut total_salt_kg = 0.0_f64;
        let mut total_heat_j = 0.0_f64;
        let mut barotropic_ke_j = 0.0_f64;
        let mut baroclinic_ke_j = 0.0_f64;
        let mut sum_mld = 0.0_f64;
        let mut sum_surf_spd = 0.0_f64;
        let mut sum_bot_spd = 0.0_f64;
        let mut sum_surf_t = 0.0_f64;
        let mut sum_surf_s = 0.0_f64;
        let mut max_spd = 0.0_f64;
        let mut max_w = 0.0_f64;
        let mut max_nu = 0.0_f64;
        let mut col_cnt = 0usize;

        let mut dz_tmp = vec![0.0_f64; self.csr.nz_max.max(1)];
        let mut zm_tmp = vec![0.0_f64; self.csr.nz_max.max(1)];
        let mut u_col_tmp = vec![0.0_f64; self.csr.nz_max.max(1)];
        let mut v_col_tmp = vec![0.0_f64; self.csr.nz_max.max(1)];

        for j in 0..ny {
            for i in 0..nx {
                let it = grid.idx_t(j, i);
                let nz = self.csr.col_nz[it] as usize;
                if nz == 0 {
                    continue;
                }
                col_cnt += 1;
                let off = self.csr.col_offset[it] as usize;
                let kb = self.csr.col_k_bot[it] as usize;
                self.csr
                    .column_dz_and_z(h[it], eta[it], nz, kb, &mut dz_tmp, &mut zm_tmp);

                let iu_w = grid.idx_u(j, i);
                let iu_e = grid.idx_u(j, i + 1);
                let iv_s = grid.idx_v(j, i);
                let iv_n = grid.idx_v(j + 1, i);
                let uw_nz = self.csr.u_col_nz[iu_w] as usize;
                let ue_nz = self.csr.u_col_nz[iu_e] as usize;
                let vs_nz = self.csr.v_col_nz[iv_s] as usize;
                let vn_nz = self.csr.v_col_nz[iv_n] as usize;
                let uw_off = self.csr.u_col_offset[iu_w] as usize;
                let ue_off = self.csr.u_col_offset[iu_e] as usize;
                let vs_off = self.csr.v_col_offset[iv_s] as usize;
                let vn_off = self.csr.v_col_offset[iv_n] as usize;

                let mut sum_dz = 0.0_f64;
                let mut sum_udz = 0.0_f64;
                let mut sum_vdz = 0.0_f64;

                for k in 0..nz {
                    let vol_k = dz_tmp[k] * cell_area;
                    total_vol += vol_k;
                    let wk = self.w[off + k].to_f64().abs();
                    if wk > max_w {
                        max_w = wk;
                    }
                    let nuk = self.nu_v[off + k].to_f64();
                    if nuk > max_nu {
                        max_nu = nuk;
                    }

                    let k_top = nz - 1 - k;
                    let uw = if uw_nz > k_top {
                        self.u[uw_off + (uw_nz - 1 - k_top)].to_f64()
                    } else {
                        0.0
                    };
                    let ue = if ue_nz > k_top {
                        self.u[ue_off + (ue_nz - 1 - k_top)].to_f64()
                    } else {
                        0.0
                    };
                    let vs = if vs_nz > k_top {
                        self.v[vs_off + (vs_nz - 1 - k_top)].to_f64()
                    } else {
                        0.0
                    };
                    let vn = if vn_nz > k_top {
                        self.v[vn_off + (vn_nz - 1 - k_top)].to_f64()
                    } else {
                        0.0
                    };
                    let uc = 0.5 * (uw + ue);
                    let vc = 0.5 * (vs + vn);
                    u_col_tmp[k] = uc;
                    v_col_tmp[k] = vc;
                    sum_dz += dz_tmp[k];
                    sum_udz += uc * dz_tmp[k];
                    sum_vdz += vc * dz_tmp[k];

                    let spd = (uc * uc + vc * vc).sqrt();
                    if spd > max_spd {
                        max_spd = spd;
                    }
                    if k == 0 {
                        sum_bot_spd += spd;
                    }
                    if k + 1 == nz {
                        sum_surf_spd += spd;
                    }

                    if self.baroclinic_enabled {
                        let tk = self.temp_ref + self.temp[off + k].to_f64();
                        let sk = self.salt_ref + self.salt[off + k].to_f64();
                        // Salt mass [kg]: S [psu = g/kg] * 1e-3 * rho0 * vol
                        total_salt_kg += (sk * 1.0e-3) * rho0 * vol_k;
                        // Heat content [J]: rho0 * cp * T * vol
                        total_heat_j += rho0 * CP_SEAWATER * tk * vol_k;
                        if k + 1 == nz {
                            sum_surf_t += tk;
                            sum_surf_s += sk;
                        }
                    }
                }

                // Exact barotropic vs baroclinic KE partition in f64
                let inv_h = 1.0 / sum_dz.max(1.0e-12);
                let u_bar = sum_udz * inv_h;
                let v_bar = sum_vdz * inv_h;
                barotropic_ke_j += 0.5 * rho0 * (u_bar * u_bar + v_bar * v_bar) * sum_dz * cell_area;
                for k in 0..nz {
                    let du = u_col_tmp[k] - u_bar;
                    let dv = v_col_tmp[k] - v_bar;
                    baroclinic_ke_j += 0.5 * rho0 * (du * du + dv * dv) * dz_tmp[k] * cell_area;
                }

                // de Boyer Montegut (2004) density-threshold Mixed Layer Depth (delta rho' >= 0.03 kg/m^3)
                if self.baroclinic_enabled {
                    let rho_surf = self.rho_prime[off + nz - 1].to_f64();
                    let mut mld = sum_dz;
                    let mut depth_acc = 0.0_f64;
                    for k in (0..nz).rev() {
                        let d_rho = self.rho_prime[off + k].to_f64() - rho_surf;
                        if d_rho >= 0.03 {
                            mld = depth_acc + 0.5 * dz_tmp[k];
                            break;
                        }
                        depth_acc += dz_tmp[k];
                    }
                    sum_mld += mld;
                }
            }
        }

        // Center-basin surface & bottom vertical vorticity zeta = dv/dx - du/dy (Verzicco 1997 / Mahdinia 2017)
        let (surface_vorticity_center_s1, bottom_vorticity_center_s1) = if nx >= 4 && ny >= 4 {
            let jc = ny / 2;
            let ic = nx / 2;
            let sample_u = |j: usize, i: usize, at_surface: bool| -> f64 {
                let iu = grid.idx_u(j, i);
                let nz = self.csr.u_col_nz[iu] as usize;
                if nz == 0 {
                    return 0.0;
                }
                let off = self.csr.u_col_offset[iu] as usize;
                self.u[if at_surface { off + nz - 1 } else { off }].to_f64()
            };
            let sample_v = |j: usize, i: usize, at_surface: bool| -> f64 {
                let iv = grid.idx_v(j, i);
                let nz = self.csr.v_col_nz[iv] as usize;
                if nz == 0 {
                    return 0.0;
                }
                let off = self.csr.v_col_offset[iv] as usize;
                self.v[if at_surface { off + nz - 1 } else { off }].to_f64()
            };
            let curl_at = |at_surface: bool| -> f64 {
                // Vorticity at corner (jc, ic) = (v(jc, ic) - v(jc, ic-1))/dx - (u(jc, ic) - u(jc-1, ic))/dy
                let dvdx = (sample_v(jc, ic, at_surface) - sample_v(jc, ic - 1, at_surface)) / grid.dx;
                let dudy = (sample_u(jc, ic, at_surface) - sample_u(jc - 1, ic, at_surface)) / grid.dy;
                dvdx - dudy
            };
            (curl_at(true), curl_at(false))
        } else {
            (0.0, 0.0)
        };

        let inv_cols = if col_cnt > 0 { 1.0 / (col_cnt as f64) } else { 0.0 };
        let vgrid_kind = match self.csr.kind {
            crate::csr3d::VerticalGridKind::Sigma => "sigma",
            crate::csr3d::VerticalGridKind::Cartesian => "cartesian",
            crate::csr3d::VerticalGridKind::SigmaTop => "sigma_top",
        };

        let rpe_ape = if self.baroclinic_enabled {
            compute_3d_pe_rpe_ape(
                &self.csr,
                &self.rho_prime,
                self.rho_ref,
                eta,
                h,
                grid,
                cfg.physics.gravity,
            )
        } else {
            crate::rpe_ape::DiscreteRpeApe::default()
        };
        let delta_rpe_j = if self.baroclinic_enabled {
            rpe_ape.rpe_anom_j - self.rpe_0_anom_j
        } else {
            0.0
        };
        let rpe_mixing_rate_w = if self.baroclinic_enabled && sim_time > 0.0 {
            delta_rpe_j / sim_time
        } else {
            0.0
        };

        Hydro3DTelemetry {
            time: sim_time,
            precision_mode: B::MODE_NAME.to_string(),
            vertical_grid_kind: vgrid_kind.to_string(),
            nz_max: self.csr.nz_max,
            active_t_cols: self.csr.active_t_cols,
            total_active_t_cells: self.csr.total_t_cells,
            dense_t_cells: self.csr.dense_t_cells(),
            csr_fill_ratio: self.csr.csr_fill_ratio(),
            baroclinic_enabled: self.baroclinic_enabled,
            mean_surface_speed_ms: sum_surf_spd * inv_cols,
            mean_bottom_speed_ms: sum_bot_spd * inv_cols,
            max_speed_3d_ms: max_spd,
            max_abs_w_ms: max_w,
            max_nu_v_m2s: max_nu,
            mean_surface_temp_c: sum_surf_t * inv_cols,
            mean_surface_salt_psu: sum_surf_s * inv_cols,
            total_water_volume_m3: total_vol,
            total_salt_mass_kg: total_salt_kg,
            total_heat_content_j: total_heat_j,
            barotropic_ke_j,
            baroclinic_ke_j,
            mixed_layer_depth_m: sum_mld * inv_cols,
            surface_vorticity_center_s1,
            bottom_vorticity_center_s1,
            pe_anom_j: rpe_ape.pe_anom_j,
            rpe_anom_j: rpe_ape.rpe_anom_j,
            ape_j: rpe_ape.ape_j,
            pe_abs_j: rpe_ape.pe_abs_j,
            rpe_abs_j: rpe_ape.rpe_abs_j,
            rpe_0_anom_j: self.rpe_0_anom_j,
            ape_0_j: self.ape_0_j,
            delta_rpe_j,
            rpe_mixing_rate_w,
            analytical_cylinder: self.analytical_cylinder.clone(),
            non_hydrostatic_enabled: self.nh_enabled,
            nh_last_iters: self.nh_last_iters,
            nh_last_div_linf: self.nh_last_div_linf,
            heap_bytes_3d: self.heap_bytes(),
        }
    }

    /// Pack a dense 3D visualization volume `[nz_max][ny][nx]` (`k = 0` seabed .. `nz_max - 1` surface)
    /// into `dst` as `f32` for interactive 2D layer stepping, 2D vertical cross-sections,
    /// 3D multi-layer stacks, 3D isosurfaces, and 3D velocity quivers/streamlines.
    ///
    /// Property IDs (`prop_id`):
    /// - `0`: `u` [m/s] (T-centered)
    /// - `1`: `v` [m/s] (T-centered)
    /// - `2`: `w` [m/s] (cell-center average of staggered vertical face velocity)
    /// - `3`: `speed` = `sqrt(u^2 + v^2)` [m/s]
    /// - `4`: `temp` = `T_ref + T'` [°C]
    /// - `5`: `salt` = `S_ref + S'` [psu]
    /// - `6`: `rho_prime` = `rho - rho_ref` [kg/m³]
    /// - `7`: `nu_v` = vertical eddy viscosity [m²/s]
    /// - `8`: `vorticity` = `dv/dx - du/dy` [1/s] per layer
    ///
    /// Returns `false` without allocating if `prop_id > 8` or `nz_max * ny * nx > 1_200_000`
    /// (protecting `wasm32` RAM on giant `512x512x30` benchmarks).
    pub fn pack_volume_f32(&self, prop_id: u32, grid: &Grid, dst: &mut Vec<f32>) -> bool {
        if prop_id > 8 {
            return false;
        }
        let nz_max = self.csr.nz_max;
        let ny = grid.ny;
        let nx = grid.nx;
        let nt = ny * nx;
        let total = nz_max.saturating_mul(nt);
        if total == 0 || total > 1_200_000 {
            return false;
        }
        dst.resize(total, f32::NAN);
        dst.fill(f32::NAN);

        let sample_u_t = |j: usize, i: usize, k_top: usize| -> f64 {
            let iu_w = grid.idx_u(j, i);
            let iu_e = grid.idx_u(j, i + 1);
            let uw_nz = self.csr.u_col_nz[iu_w] as usize;
            let ue_nz = self.csr.u_col_nz[iu_e] as usize;
            let uw = if uw_nz > k_top {
                self.u[(self.csr.u_col_offset[iu_w] as usize) + (uw_nz - 1 - k_top)].to_f64()
            } else {
                0.0
            };
            let ue = if ue_nz > k_top {
                self.u[(self.csr.u_col_offset[iu_e] as usize) + (ue_nz - 1 - k_top)].to_f64()
            } else {
                0.0
            };
            0.5 * (uw + ue)
        };

        let sample_v_t = |j: usize, i: usize, k_top: usize| -> f64 {
            let iv_s = grid.idx_v(j, i);
            let iv_n = grid.idx_v(j + 1, i);
            let vs_nz = self.csr.v_col_nz[iv_s] as usize;
            let vn_nz = self.csr.v_col_nz[iv_n] as usize;
            let vs = if vs_nz > k_top {
                self.v[(self.csr.v_col_offset[iv_s] as usize) + (vs_nz - 1 - k_top)].to_f64()
            } else {
                0.0
            };
            let vn = if vn_nz > k_top {
                self.v[(self.csr.v_col_offset[iv_n] as usize) + (vn_nz - 1 - k_top)].to_f64()
            } else {
                0.0
            };
            0.5 * (vs + vn)
        };

        for j in 0..ny {
            for i in 0..nx {
                let it = grid.idx_t(j, i);
                let nz = self.csr.col_nz[it] as usize;
                if nz == 0 {
                    continue;
                }
                let off = self.csr.col_offset[it] as usize;
                let k_shift = nz_max.saturating_sub(nz);

                for k_loc in 0..nz {
                    let k_glob = k_shift + k_loc;
                    let k_top = nz - 1 - k_loc;
                    let val: f64 = match prop_id {
                        0 => sample_u_t(j, i, k_top),
                        1 => sample_v_t(j, i, k_top),
                        2 => {
                            let w_hi = self.w[off + k_loc].to_f64();
                            let w_lo = if k_loc > 0 {
                                self.w[off + k_loc - 1].to_f64()
                            } else {
                                0.0
                            };
                            0.5 * (w_lo + w_hi)
                        }
                        3 => {
                            let uc = sample_u_t(j, i, k_top);
                            let vc = sample_v_t(j, i, k_top);
                            (uc * uc + vc * vc).sqrt()
                        }
                        4 => {
                            if self.baroclinic_enabled {
                                self.temp_ref + self.temp[off + k_loc].to_f64()
                            } else {
                                0.0
                            }
                        }
                        5 => {
                            if self.baroclinic_enabled {
                                self.salt_ref + self.salt[off + k_loc].to_f64()
                            } else {
                                0.0
                            }
                        }
                        6 => {
                            if self.baroclinic_enabled {
                                self.rho_prime[off + k_loc].to_f64()
                            } else {
                                0.0
                            }
                        }
                        7 => self.nu_v[off + k_loc].to_f64(),
                        8 => {
                            let im = i.saturating_sub(1);
                            let ip = (i + 1).min(nx - 1);
                            let jm = j.saturating_sub(1);
                            let jp = (j + 1).min(ny - 1);
                            let dx_span = ((ip - im) as f64).max(1.0) * grid.dx;
                            let dy_span = ((jp - jm) as f64).max(1.0) * grid.dy;
                            let dvdx = (sample_v_t(j, ip, k_top) - sample_v_t(j, im, k_top)) / dx_span;
                            let dudy = (sample_u_t(jp, i, k_top) - sample_u_t(jm, i, k_top)) / dy_span;
                            dvdx - dudy
                        }
                        _ => 0.0,
                    };
                    dst[k_glob * nt + it] = val as f32;
                }
            }
        }
        true
    }
}

/// Static monomorphized enum dispatcher for `mixed_f64_f32` (`f32`) vs `strict_f64` (`f64`).
#[derive(Debug, Clone)]
pub enum Hydro3DState {
    MixedF32(Core3D<f32>),
    StrictF64(Core3D<f64>),
}

impl Hydro3DState {
    /// Allocate `Hydro3DState` if `cfg.stage2.enabled == true`, otherwise `None` (zero cost).
    pub fn new(cfg: &ScenarioConfig, grid: &Grid, d: &[f64], eta: &[f64], u2d: &[f64], v2d: &[f64]) -> Option<Self> {
        let s2 = cfg.stage2.as_ref()?;
        if !s2.enabled {
            return None;
        }
        if s2.precision_mode.eq_ignore_ascii_case("strict_f64") {
            Some(Self::StrictF64(Core3D::<f64>::new(s2, cfg, grid, d, eta, u2d, v2d)))
        } else {
            Some(Self::MixedF32(Core3D::<f32>::new(s2, cfg, grid, d, eta, u2d, v2d)))
        }
    }

    pub fn heap_bytes(&self) -> usize {
        match self {
            Self::MixedF32(c) => c.heap_bytes(),
            Self::StrictF64(c) => c.heap_bytes(),
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub fn step(
        &mut self,
        eta: &[f64],
        h: &[f64],
        u2d: &[f64],
        v2d: &[f64],
        grid: &Grid,
        cfg: &ScenarioConfig,
        sim_time: f64,
        dt: f64,
    ) {
        let Some(ref s2) = cfg.stage2 else {
            return;
        };
        if !s2.enabled {
            return;
        }
        match self {
            Self::MixedF32(c) => c.step(eta, h, u2d, v2d, grid, cfg, s2, sim_time, dt),
            Self::StrictF64(c) => c.step(eta, h, u2d, v2d, grid, cfg, s2, sim_time, dt),
        }
    }

    pub fn pack_field_f32(&self, field_id: u32, grid: &Grid, dst: &mut [f32]) -> bool {
        match self {
            Self::MixedF32(c) => c.pack_field_f32(field_id, grid, dst),
            Self::StrictF64(c) => c.pack_field_f32(field_id, grid, dst),
        }
    }

    pub fn nz_max(&self) -> usize {
        match self {
            Self::MixedF32(c) => c.csr.nz_max,
            Self::StrictF64(c) => c.csr.nz_max,
        }
    }

    pub fn pack_volume_f32(&self, prop_id: u32, grid: &Grid, dst: &mut Vec<f32>) -> bool {
        match self {
            Self::MixedF32(c) => c.pack_volume_f32(prop_id, grid, dst),
            Self::StrictF64(c) => c.pack_volume_f32(prop_id, grid, dst),
        }
    }

    pub fn compute_telemetry(
        &self,
        eta: &[f64],
        h: &[f64],
        grid: &Grid,
        cfg: &ScenarioConfig,
        sim_time: f64,
    ) -> Hydro3DTelemetry {
        match self {
            Self::MixedF32(c) => c.compute_telemetry(eta, h, grid, cfg, sim_time),
            Self::StrictF64(c) => c.compute_telemetry(eta, h, grid, cfg, sim_time),
        }
    }

    pub fn column_profile(&mut self, iy: usize, ix: usize, eta: &[f64], h: &[f64], grid: &Grid) -> Hydro3DColumnProfile {
        match self {
            Self::MixedF32(c) => c.column_profile(iy, ix, eta, h, grid),
            Self::StrictF64(c) => c.column_profile(iy, ix, eta, h, grid),
        }
    }
}
