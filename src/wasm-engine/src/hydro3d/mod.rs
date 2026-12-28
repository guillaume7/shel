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


mod baroclinic;
mod diagnostics;
mod init;
mod momentum;
mod non_hydrostatic;
mod numerics;
mod step;

use serde::{Deserialize, Serialize};

use crate::config::ScenarioConfig;
use crate::csr3d::{BulkFloat, CsrGrid3D, VerticalBgProfile};
use crate::grid::Grid;
use crate::rpe_ape::CylinderAdjustmentAnalytical;

pub(crate) use numerics::{beckers_face_reconstruct, CORIOLIS_W4};
pub use numerics::{eos_density_anomaly_kg_m3, solve_vertical_diffusion_column_f64};

/// Reusable O(nz_max) `f64` scratch buffers for zero-allocation column operations.
#[derive(Debug, Clone)]
pub(super) struct ColumnScratch {
    pub(super) dz: Vec<f64>,
    pub(super) z_mid: Vec<f64>,
    pub(super) dz_nb: Vec<f64>,
    pub(super) z_mid_nb: Vec<f64>,
    pub(super) nu_face: Vec<f64>,
    pub(super) kv_face: Vec<f64>,
    pub(super) lower: Vec<f64>,
    pub(super) diag: Vec<f64>,
    pub(super) upper: Vec<f64>,
    pub(super) rhs: Vec<f64>,
    pub(super) c_prime: Vec<f64>,
    pub(super) d_prime: Vec<f64>,
    pub(super) sol: Vec<f64>,
    pub(super) col_a: Vec<f64>,
    pub(super) col_b: Vec<f64>,
    pub(super) p_left: Vec<f64>,
    pub(super) p_right: Vec<f64>,
    pub(super) z_mid_l: Vec<f64>,
    pub(super) z_mid_r: Vec<f64>,
    pub(super) rho_slope_l: Vec<f64>,
    pub(super) rho_slope_r: Vec<f64>,
}

impl ColumnScratch {
    pub(super) fn new(nz_max: usize) -> Self {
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
            z_mid_l: vec![0.0; n],
            z_mid_r: vec![0.0; n],
            rho_slope_l: vec![0.0; n],
            rho_slope_r: vec![0.0; n],
        }
    }

    pub(super) fn heap_bytes(&self) -> usize {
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
            + self.p_right.capacity()
            + self.z_mid_l.capacity()
            + self.z_mid_r.capacity();
        cap * std::mem::size_of::<f64>()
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
pub(super) struct NhCellStencil {
    pub(super) iw: u32,
    pub(super) ie: u32,
    pub(super) is_: u32,
    pub(super) in_: u32,
    pub(super) cw: f64,
    pub(super) ce: f64,
    pub(super) cs: f64,
    pub(super) cn: f64,
    pub(super) cb: f64,
    pub(super) ct: f64,
    pub(super) inv_d: f64,
    pub(super) c_prime: f64,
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
    /// Track 3 precision-cure 1D vertical background profile `(T_0(z), S_0(z), rho'_0(z))` in `f64`
    /// (`enabled == false` for `M0`/`sr_only`, reducing identically to constant `(temp_ref, salt_ref, 0.0)`).
    pub bg_profile: VerticalBgProfile,
    /// Track 3 unbiased deterministic PCG32 stochastic rounding flag (`true` for `sr_only`/`bg_split_sr`).
    pub sr_enabled: bool,
    /// Monotonic baroclinic step counter for deterministic reproducible stochastic-rounding seeds.
    pub sr_step_counter: u64,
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
    pub(super) scratch_3d: Vec<B>,

    // Lazily allocated Full Non-Hydrostatic 3D/2DV Line-PCG workspace (strictly `f64`, zero bytes when disabled)
    pub(super) nh_enabled: bool,
    pub(super) nh_q: Vec<f64>,
    pub(super) nh_rhs: Vec<f64>,
    pub(super) nh_r: Vec<f64>,
    pub(super) nh_z: Vec<f64>,
    pub(super) nh_p: Vec<f64>,
    pub(super) nh_ap: Vec<f64>,
    pub(super) nh_dz: Vec<f64>,
    pub(super) nh_w1: Vec<f64>,
    pub(super) nh_w2: Vec<f64>,
    pub(super) nh_stencil: Vec<NhCellStencil>,
    pub(super) nh_last_iters: u32,
    pub(super) nh_last_div_linf: f64,

    // Tiny O(nz_max) column scratch (always `f64`)
    pub(super) scratch: ColumnScratch,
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

    /// Initialize every active water column with an identical 1D `(T(k), S(k))` profile
    /// and recompute density anomaly `rho'(T, S)` using SHEL's exact EOS.
    pub fn set_uniform_ts_profile(&mut self, temp_k: &[f64], salt_k: &[f64], rho0: f64, eos: &str) {
        fn apply<B: BulkFloat>(c: &mut Core3D<B>, temp_k: &[f64], salt_k: &[f64], rho0: f64, eos: &str) {
            if !c.baroclinic_enabled {
                return;
            }
            c.bg_profile.enabled = false;
            let nt = c.csr.col_nz.len();
            for it in 0..nt {
                let nz = c.csr.col_nz[it] as usize;
                let off = c.csr.col_offset[it] as usize;
                for k in 0..nz {
                    let tk = temp_k[k.min(temp_k.len() - 1)];
                    let sk = salt_k[k.min(salt_k.len() - 1)];
                    c.temp[off + k] = B::from_f64(tk - c.temp_ref);
                    c.salt[off + k] = B::from_f64(sk - c.salt_ref);
                    c.rho_prime[off + k] = B::from_f64(eos_density_anomaly_kg_m3(tk, sk, rho0, eos));
                }
            }
        }
        match self {
            Self::MixedF32(c) => apply(c, temp_k, salt_k, rho0, eos),
            Self::StrictF64(c) => apply(c, temp_k, salt_k, rho0, eos),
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

    pub fn pack_volume_f32(&self, prop_id: u32, grid: &Grid, h: &[f64], eta: &[f64], dst: &mut Vec<f32>) -> bool {
        match self {
            Self::MixedF32(c) => c.pack_volume_f32(prop_id, grid, h, eta, dst),
            Self::StrictF64(c) => c.pack_volume_f32(prop_id, grid, h, eta, dst),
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
