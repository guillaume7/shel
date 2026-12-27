//! Wave 8 (Epic E8.0 — Stage 2): CSR Active-Water 3D Column Packing & Precision Boundary Trait.
//!
//! Layout & Precision Invariants (`CONTRACTS_V3`):
//! - Column-first in `z` (`k = 0` seabed .. `k = nz - 1` free surface) so 1D implicit
//!   vertical Thomas sweeps stream sequentially through L1 cache.
//! - Compressed Sparse Row (CSR) active-water packing skips both masked land columns
//!   and below-seabed rock layers (`remove_land_bottom_layers = true` on Cartesian grids).
//! - All layer thicknesses `dz_k`, vertical Thomas pivots, and global conservation integrals
//!   are strictly `f64` regardless of whether bulk 3D fields are monomorphized over `f32`
//!   (`mixed_f64_f32`) or `f64` (`strict_f64`).

use std::fmt::Debug;

use crate::config::VerticalGridConfig;
use crate::grid::Grid;

/// Deterministic 64->32-bit PCG-style mixer returning a uniform `u in [0, 1)`.
/// Translates 1:1 to WGSL `u32` bitwise operations for WebGPU stochastic rounding.
#[inline(always)]
pub fn pcg_uniform_f64(seed: u64) -> f64 {
    let mut s = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    s ^= s >> 30;
    s = s.wrapping_mul(0xbf58476d1ce4e5b9);
    s ^= s >> 27;
    s = s.wrapping_mul(0x94d049bb133111eb);
    s ^= s >> 31;
    // Top 53 bits mapped into [0, 1)
    ((s >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
}

/// Exact unbiased IEEE-754 `f64 -> f32` stochastic rounding (Klöwer et al. 2020):
/// E[stochastic_round_f32(v)] == v for all finite normal/subnormal values.
#[inline(always)]
pub fn stochastic_round_f32(v: f64, seed: u64) -> f32 {
    if !v.is_finite() || v == 0.0 {
        return v as f32;
    }
    let f0 = v as f32;
    let f0_64 = f0 as f64;
    if f0_64 == v || !f0.is_finite() {
        return f0;
    }
    // Find exact adjacent representable f32 bracket [lo, hi] containing v
    let (lo, hi) = if f0_64 < v {
        let next = next_up_f32(f0);
        (f0, next)
    } else {
        let prev = next_down_f32(f0);
        (prev, f0)
    };
    let lo64 = lo as f64;
    let hi64 = hi as f64;
    let span = hi64 - lo64;
    if span <= 0.0 || !span.is_finite() {
        return f0;
    }
    let p = ((v - lo64) / span).clamp(0.0, 1.0);
    if pcg_uniform_f64(seed) < p {
        hi
    } else {
        lo
    }
}

#[inline(always)]
fn next_up_f32(x: f32) -> f32 {
    if x.is_nan() || x == f32::INFINITY {
        return x;
    }
    if x == 0.0 {
        return f32::from_bits(1);
    }
    let bits = x.to_bits();
    if x > 0.0 {
        f32::from_bits(bits + 1)
    } else {
        f32::from_bits(bits - 1)
    }
}

#[inline(always)]
fn next_down_f32(x: f32) -> f32 {
    if x.is_nan() || x == f32::NEG_INFINITY {
        return x;
    }
    if x == 0.0 {
        return f32::from_bits(0x8000_0001);
    }
    let bits = x.to_bits();
    if x > 0.0 {
        f32::from_bits(bits - 1)
    } else {
        f32::from_bits(bits + 1)
    }
}

/// 1D depth-dependent vertical background profile `(T_0(z), S_0(z), rho'_0(z))` strictly in `f64`
/// (~1.5 KB total, zero extra 3D RAM). When `enabled == false`, reduces identically to constant
/// scalar `(temp_ref, salt_ref, 0.0)` for bit-identical `v5.4.1` behavior.
#[derive(Debug, Clone)]
pub struct VerticalBgProfile {
    pub enabled: bool,
    pub h_max: f64,
    pub temp_ref: f64,
    pub salt_ref: f64,
    pub t_bins: Vec<f64>,
    pub s_bins: Vec<f64>,
    pub rho_bins: Vec<f64>,
}

impl VerticalBgProfile {
    pub const N_BINS: usize = 64;

    pub fn constant(temp_ref: f64, salt_ref: f64) -> Self {
        Self {
            enabled: false,
            h_max: 1.0,
            temp_ref,
            salt_ref,
            t_bins: Vec::new(),
            s_bins: Vec::new(),
            rho_bins: Vec::new(),
        }
    }

    /// Build a 64-bin piecewise-linear vertical background profile from initial `(z_mid, T, S, rho')` samples.
    pub fn from_samples(
        samples: &[(f64, f64, f64, f64)],
        h_max: f64,
        temp_ref: f64,
        salt_ref: f64,
    ) -> Self {
        let nb = Self::N_BINS;
        let hm = h_max.max(1.0);
        let mut t_sum = vec![0.0_f64; nb];
        let mut s_sum = vec![0.0_f64; nb];
        let mut r_sum = vec![0.0_f64; nb];
        let mut cnt = vec![0usize; nb];
        for &(z, tk, sk, rp) in samples {
            let frac = ((-z) / hm).clamp(0.0, 1.0);
            let b = ((frac * ((nb - 1) as f64)).round() as usize).min(nb - 1);
            t_sum[b] += tk;
            s_sum[b] += sk;
            r_sum[b] += rp;
            cnt[b] += 1;
        }
        let mut t_bins = vec![temp_ref; nb];
        let mut s_bins = vec![salt_ref; nb];
        let mut rho_bins = vec![0.0_f64; nb];
        for b in 0..nb {
            if cnt[b] > 0 {
                let inv = 1.0 / (cnt[b] as f64);
                t_bins[b] = t_sum[b] * inv;
                s_bins[b] = s_sum[b] * inv;
                rho_bins[b] = r_sum[b] * inv;
            }
        }
        // Fill any empty bins by linear interpolation between nearest populated bins
        let populated: Vec<usize> = (0..nb).filter(|&b| cnt[b] > 0).collect();
        if !populated.is_empty() {
            for b in 0..nb {
                if cnt[b] == 0 {
                    let pos = populated.partition_point(|&p| p < b);
                    if pos == 0 {
                        let p = populated[0];
                        t_bins[b] = t_bins[p];
                        s_bins[b] = s_bins[p];
                        rho_bins[b] = rho_bins[p];
                    } else if pos >= populated.len() {
                        let p = populated[populated.len() - 1];
                        t_bins[b] = t_bins[p];
                        s_bins[b] = s_bins[p];
                        rho_bins[b] = rho_bins[p];
                    } else {
                        let p0 = populated[pos - 1];
                        let p1 = populated[pos];
                        let w = ((b - p0) as f64) / ((p1 - p0) as f64);
                        t_bins[b] = t_bins[p0] * (1.0 - w) + t_bins[p1] * w;
                        s_bins[b] = s_bins[p0] * (1.0 - w) + s_bins[p1] * w;
                        rho_bins[b] = rho_bins[p0] * (1.0 - w) + rho_bins[p1] * w;
                    }
                }
            }
        }
        Self {
            enabled: true,
            h_max: hm,
            temp_ref,
            salt_ref,
            t_bins,
            s_bins,
            rho_bins,
        }
    }

    #[inline(always)]
    fn interp(bins: &[f64], z: f64, h_max: f64) -> f64 {
        let nb = bins.len();
        let pos = ((-z) / h_max).clamp(0.0, 1.0) * ((nb - 1) as f64);
        let b0 = (pos.floor() as usize).min(nb - 1);
        let b1 = (b0 + 1).min(nb - 1);
        let w = pos - (b0 as f64);
        bins[b0] * (1.0 - w) + bins[b1] * w
    }

    #[inline(always)]
    pub fn eval_t(&self, z: f64) -> f64 {
        if self.enabled {
            Self::interp(&self.t_bins, z, self.h_max)
        } else {
            self.temp_ref
        }
    }

    #[inline(always)]
    pub fn eval_s(&self, z: f64) -> f64 {
        if self.enabled {
            Self::interp(&self.s_bins, z, self.h_max)
        } else {
            self.salt_ref
        }
    }

    #[inline(always)]
    pub fn eval_rho(&self, z: f64) -> f64 {
        if self.enabled {
            Self::interp(&self.rho_bins, z, self.h_max)
        } else {
            0.0
        }
    }
}

/// Monomorphized storage precision for bulk 3D CSR arrays (`u, v, w, T, S, rho', nu_v, k_v`).
///
/// Always `f32` in `mixed_f64_f32` mode (2x less 3D RAM, 4x SIMD lanes) and `f64` in
/// `strict_f64` mode (exact Fortran oracle calibration).
pub trait BulkFloat: Copy + Clone + Default + Debug + PartialOrd + 'static {
    const BYTES: usize;
    const ZERO: Self;
    const ONE: Self;
    const MODE_NAME: &'static str;

    fn to_f64(self) -> f64;
    fn from_f64(v: f64) -> Self;
    fn from_f64_sr(v: f64, seed: u64) -> Self;
}

impl BulkFloat for f32 {
    const BYTES: usize = 4;
    const ZERO: Self = 0.0;
    const ONE: Self = 1.0;
    const MODE_NAME: &'static str = "mixed_f64_f32";

    #[inline(always)]
    fn to_f64(self) -> f64 {
        self as f64
    }

    #[inline(always)]
    fn from_f64(v: f64) -> Self {
        v as f32
    }

    #[inline(always)]
    fn from_f64_sr(v: f64, seed: u64) -> Self {
        stochastic_round_f32(v, seed)
    }
}

impl BulkFloat for f64 {
    const BYTES: usize = 8;
    const ZERO: Self = 0.0;
    const ONE: Self = 1.0;
    const MODE_NAME: &'static str = "strict_f64";

    #[inline(always)]
    fn to_f64(self) -> f64 {
        self
    }

    #[inline(always)]
    fn from_f64(v: f64) -> Self {
        v
    }

    #[inline(always)]
    fn from_f64_sr(v: f64, _seed: u64) -> Self {
        v
    }
}

/// Supported 3D vertical discretization modes matching `Stage2ConfigV3`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VerticalGridKind {
    Sigma,
    Cartesian,
    SigmaTop,
}

impl VerticalGridKind {
    pub fn from_str_cfg(s: &str) -> Self {
        match s.to_ascii_lowercase().as_str() {
            "cartesian" | "z" | "z_level" => Self::Cartesian,
            "sigma_top" | "hybrid" => Self::SigmaTop,
            _ => Self::Sigma,
        }
    }
}

/// Column-first CSR active-water 3D mesh topology for T-cells, U-faces, and V-faces.
///
/// Stores ZERO 3D `dz` arrays: exact `f64` layer thicknesses `dz_k` are reconstructed
/// on-the-fly from `dsigma` (Sigma) or `z_faces` (Cartesian/SigmaTop) + `H(i, j)` so
/// $\sum_{k=0}^{n_z-1} \Delta z_k = H$ holds to machine precision on every column.
#[derive(Debug, Clone)]
pub struct CsrGrid3D {
    pub kind: VerticalGridKind,
    pub nx: usize,
    pub ny: usize,
    pub nz_max: usize,
    pub domain_depth_m: f64,
    pub csr_packed: bool,
    /// Normalized sigma layer fractions bottom-to-top (`sum == 1.0`, length `nz_max`).
    pub dsigma: Vec<f64>,
    /// Nominal z-level interface elevations [m] bottom-to-top (`z_faces[0] = -domain_depth_m`, `z_faces[nz_max] = 0.0`).
    pub z_faces: Vec<f64>,

    // T-column CSR (`ny * nx` columns)
    pub col_offset: Vec<u32>,
    pub col_nz: Vec<u16>,
    pub col_k_bot: Vec<u16>,
    pub total_t_cells: usize,
    pub active_t_cols: usize,

    // U-face CSR (`ny * (nx + 1)` columns)
    pub u_col_offset: Vec<u32>,
    pub u_col_nz: Vec<u16>,
    pub u_col_k_bot: Vec<u16>,
    pub total_u_cells: usize,

    // V-face CSR (`(ny + 1) * nx` columns)
    pub v_col_offset: Vec<u32>,
    pub v_col_nz: Vec<u16>,
    pub v_col_k_bot: Vec<u16>,
    pub total_v_cells: usize,
}

impl CsrGrid3D {
    /// Build CSR active-water 3D column tables from the 2D staggered C-grid and bathymetry `d`.
    pub fn build(vcfg: &VerticalGridConfig, csr_packed: bool, grid: &Grid, d: &[f64]) -> Self {
        let kind = VerticalGridKind::from_str_cfg(&vcfg.kind);
        let nx = grid.nx;
        let ny = grid.ny;
        let nt = grid.nt();
        let nu = grid.nu();
        let nv = grid.nv();

        // 1. Resolve vertical layers (bottom-to-top, k = 0..nz_max)
        let (nz_max, dsigma, z_faces, domain_depth_m) = build_vertical_levels(vcfg, grid, d, kind);

        // 2. Build T-column active layer counts & starting global k-index
        let mut col_nz = vec![0u16; nt];
        let mut col_k_bot = vec![0u16; nt];
        let mut col_offset = Vec::with_capacity(nt + 1);
        let mut total_t_cells = 0usize;
        let mut active_t_cols = 0usize;
        col_offset.push(0u32);

        for k_col in 0..nt {
            let is_water = grid.mask_t[k_col] != 0 && d[k_col] > 0.0;
            let (nz_c, k_bot) = if !is_water {
                if csr_packed {
                    (0u16, nz_max as u16)
                } else {
                    (nz_max as u16, 0u16)
                }
            } else {
                active_t_cols += 1;
                match kind {
                    VerticalGridKind::Sigma => (nz_max as u16, 0u16),
                    VerticalGridKind::Cartesian => {
                        if csr_packed && vcfg.remove_land_bottom_layers {
                            let depth = d[k_col].max(1.0e-3);
                            let z_bed = -depth;
                            // MITgcm hFacMin = 0.25 lopped-cell rule: avoid arbitrarily thin bottom
                            // partial cells that would violate explicit vertical CFL on steep slopes.
                            let mut kb = 0usize;
                            while kb + 1 < nz_max {
                                let dz_nom = (z_faces[kb + 1] - z_faces[kb]).max(1.0e-6);
                                if z_faces[kb + 1] <= z_bed + 0.25 * dz_nom {
                                    kb += 1;
                                } else {
                                    break;
                                }
                            }
                            let nz_active = (nz_max - kb).max(1);
                            (nz_active as u16, kb as u16)
                        } else {
                            (nz_max as u16, 0u16)
                        }
                    }
                    VerticalGridKind::SigmaTop => {
                        // MOHID-style hybrid coordinate (Martins et al. 2001):
                        // Top `n_sigma` layers follow the free surface & shallow shelf in sigma-space;
                        // deeper layers below `z_faces[k_split]` are horizontal geopotential z-levels
                        // with MITgcm hFacMin = 0.25 lopped bottom cells.
                        let n_sigma = ((nz_max + 1) / 3).clamp(2, nz_max);
                        let k_split = nz_max - n_sigma;
                        let z_bed = -d[k_col].max(1.0e-3);
                        let z_split = z_faces[k_split];
                        if !csr_packed || !vcfg.remove_land_bottom_layers {
                            (nz_max as u16, 0u16)
                        } else if z_bed >= z_split {
                            // Shallow estuary/shelf: keep all `n_sigma` smooth terrain-following layers
                            (n_sigma as u16, k_split as u16)
                        } else {
                            let mut kb = 0usize;
                            while kb < k_split {
                                let dz_nom = (z_faces[kb + 1] - z_faces[kb]).max(1.0e-6);
                                if z_faces[kb + 1] <= z_bed + 0.25 * dz_nom {
                                    kb += 1;
                                } else {
                                    break;
                                }
                            }
                            let nz_active = (nz_max - kb).max(n_sigma);
                            (nz_active as u16, kb as u16)
                        }
                    }
                }
            };
            col_nz[k_col] = nz_c;
            col_k_bot[k_col] = k_bot;
            total_t_cells += nz_c as usize;
            col_offset.push(total_t_cells as u32);
        }

        // 3. Build U-face CSR (`ny * (nx + 1)`)
        let mut u_col_nz = vec![0u16; nu];
        let mut u_col_k_bot = vec![0u16; nu];
        let mut u_col_offset = Vec::with_capacity(nu + 1);
        let mut total_u_cells = 0usize;
        u_col_offset.push(0u32);

        for j in 0..ny {
            for i in 0..=nx {
                let iu = grid.idx_u(j, i);
                let (nz_u, kb_u) = if grid.mask_u[iu] == 0 {
                    if csr_packed {
                        (0u16, nz_max as u16)
                    } else {
                        (nz_max as u16, 0u16)
                    }
                } else if i == 0 {
                    let it = grid.idx_t(j, 0);
                    (col_nz[it], col_k_bot[it])
                } else if i == nx {
                    let it = grid.idx_t(j, nx - 1);
                    (col_nz[it], col_k_bot[it])
                } else {
                    let it_l = grid.idx_t(j, i - 1);
                    let it_r = grid.idx_t(j, i);
                    let kb = col_k_bot[it_l].max(col_k_bot[it_r]);
                    let nz_min = col_nz[it_l].min(col_nz[it_r]);
                    if nz_min == 0 {
                        (0u16, nz_max as u16)
                    } else {
                        ((nz_max as u16).saturating_sub(kb).min(nz_min).max(1), kb)
                    }
                };
                u_col_nz[iu] = nz_u;
                u_col_k_bot[iu] = kb_u;
                total_u_cells += nz_u as usize;
                u_col_offset.push(total_u_cells as u32);
            }
        }

        // 4. Build V-face CSR (`(ny + 1) * nx`)
        let mut v_col_nz = vec![0u16; nv];
        let mut v_col_k_bot = vec![0u16; nv];
        let mut v_col_offset = Vec::with_capacity(nv + 1);
        let mut total_v_cells = 0usize;
        v_col_offset.push(0u32);

        for j in 0..=ny {
            for i in 0..nx {
                let iv = grid.idx_v(j, i);
                let (nz_v, kb_v) = if grid.mask_v[iv] == 0 {
                    if csr_packed {
                        (0u16, nz_max as u16)
                    } else {
                        (nz_max as u16, 0u16)
                    }
                } else if j == 0 {
                    let it = grid.idx_t(0, i);
                    (col_nz[it], col_k_bot[it])
                } else if j == ny {
                    let it = grid.idx_t(ny - 1, i);
                    (col_nz[it], col_k_bot[it])
                } else {
                    let it_s = grid.idx_t(j - 1, i);
                    let it_n = grid.idx_t(j, i);
                    let kb = col_k_bot[it_s].max(col_k_bot[it_n]);
                    let nz_min = col_nz[it_s].min(col_nz[it_n]);
                    if nz_min == 0 {
                        (0u16, nz_max as u16)
                    } else {
                        ((nz_max as u16).saturating_sub(kb).min(nz_min).max(1), kb)
                    }
                };
                v_col_nz[iv] = nz_v;
                v_col_k_bot[iv] = kb_v;
                total_v_cells += nz_v as usize;
                v_col_offset.push(total_v_cells as u32);
            }
        }

        Self {
            kind,
            nx,
            ny,
            nz_max,
            domain_depth_m,
            csr_packed,
            dsigma,
            z_faces,
            col_offset,
            col_nz,
            col_k_bot,
            total_t_cells,
            active_t_cols,
            u_col_offset,
            u_col_nz,
            u_col_k_bot,
            total_u_cells,
            v_col_offset,
            v_col_nz,
            v_col_k_bot,
            total_v_cells,
        }
    }

    /// Dense T-cell count `nx * ny * nz_max` without CSR packing.
    #[inline]
    pub fn dense_t_cells(&self) -> usize {
        self.nx * self.ny * self.nz_max
    }

    /// Ratio `total_t_cells / dense_t_cells` (`< 1.0` when land or rock layers are skipped).
    #[inline]
    pub fn csr_fill_ratio(&self) -> f64 {
        let dense = self.dense_t_cells();
        if dense == 0 {
            0.0
        } else {
            (self.total_t_cells as f64) / (dense as f64)
        }
    }

    /// Compute exact `f64` layer thicknesses `dz_out[0..nz]` and cell-center elevations `z_mid_out[0..nz]`
    /// (positive upward, `z = eta` at surface, `z = -d` at bed) for a column with total depth `h`,
    /// surface elevation `eta`, active layer count `nz`, and global starting layer `k_bot`.
    ///
    /// Guarantees $\sum_{k=0}^{n_z-1} \Delta z_k = \max(h, 10^{-4})$ to machine precision.
    #[inline]
    pub fn column_dz_and_z(
        &self,
        h: f64,
        eta: f64,
        nz: usize,
        k_bot: usize,
        dz_out: &mut [f64],
        z_mid_out: &mut [f64],
    ) {
        let safe_h = h.max(1.0e-4);
        let z_bed = eta - safe_h;
        if nz == 0 {
            return;
        }
        if nz == 1 {
            dz_out[0] = safe_h;
            z_mid_out[0] = z_bed + 0.5 * safe_h;
            return;
        }

        match self.kind {
            VerticalGridKind::Sigma => {
                let mut z_acc = z_bed;
                let mut sum_dz = 0.0;
                for k in 0..nz {
                    let dz = if k + 1 == nz {
                        (safe_h - sum_dz).max(1.0e-6)
                    } else {
                        safe_h * self.dsigma[k]
                    };
                    dz_out[k] = dz;
                    z_mid_out[k] = z_acc + 0.5 * dz;
                    z_acc += dz;
                    sum_dz += dz;
                }
            }
            VerticalGridKind::Cartesian => {
                // Reconstruct clipped Z-level thicknesses from `z_faces[k_bot..=nz_max]`
                // with MITgcm hFacMin = 0.25 floor on the bottom partial cell so steep terrain
                // never creates a sliver cell that breaks vertical CFL.
                // Preserve exact interior z-level alignment whenever raw_sum matches safe_h.
                let mut raw_sum = 0.0;
                for k in 0..nz {
                    let gk = (k_bot + k).min(self.nz_max - 1);
                    let dz_nom = (self.z_faces[gk + 1] - self.z_faces[gk]).max(1.0e-4);
                    let z_lo = if k == 0 {
                        z_bed
                    } else {
                        self.z_faces[gk].max(z_bed)
                    };
                    let z_hi = if k + 1 == nz {
                        eta
                    } else {
                        self.z_faces[gk + 1].min(eta)
                    };
                    let dz_floor = if k == 0 { 0.25 * dz_nom } else { 1.0e-4 };
                    let dz = (z_hi - z_lo).max(dz_floor);
                    dz_out[k] = dz;
                    raw_sum += dz;
                }
                let scale = if (raw_sum - safe_h).abs() > 1.0e-12 {
                    safe_h / raw_sum.max(1.0e-12)
                } else {
                    1.0
                };
                let mut z_acc = z_bed;
                for k in 0..nz {
                    let dz = dz_out[k] * scale;
                    dz_out[k] = dz;
                    z_mid_out[k] = z_acc + 0.5 * dz;
                    z_acc += dz;
                }
            }
            VerticalGridKind::SigmaTop => {
                // True MOHID-style hybrid coordinate:
                // - Shallow columns (k_bot >= k_split): pure sigma stretching across the top `n_sigma` layers.
                // - Deep columns (k_bot < k_split): horizontal z-levels in [z_bed, z_split] + sigma in [z_split, eta].
                let n_sigma = ((self.nz_max + 1) / 3).clamp(2, self.nz_max);
                let k_split = self.nz_max - n_sigma;
                let z_split = self.z_faces[k_split];
                let top_nom_sum = (-z_split).max(1.0e-4);

                if k_bot >= k_split || z_bed >= z_split {
                    let mut raw_sum = 0.0;
                    for k in 0..nz {
                        let gk = (k_bot + k).min(self.nz_max - 1);
                        let w = (self.z_faces[gk + 1] - self.z_faces[gk]).max(1.0e-4);
                        dz_out[k] = w;
                        raw_sum += w;
                    }
                    let scale = safe_h / raw_sum.max(1.0e-12);
                    let mut z_acc = z_bed;
                    for k in 0..nz {
                        let dz = dz_out[k] * scale;
                        dz_out[k] = dz;
                        z_mid_out[k] = z_acc + 0.5 * dz;
                        z_acc += dz;
                    }
                } else {
                    let n_deep = (k_split - k_bot).min(nz);
                    let h_top = (eta - z_split).max(1.0e-3);
                    let h_deep = (safe_h - h_top).max(1.0e-4);

                    // Lower geopotential z-levels in [z_bed, z_split]
                    let mut deep_sum = 0.0;
                    for k in 0..n_deep {
                        let gk = (k_bot + k).min(self.nz_max - 1);
                        let dz_nom = (self.z_faces[gk + 1] - self.z_faces[gk]).max(1.0e-4);
                        let z_lo = if k == 0 {
                            z_bed
                        } else {
                            self.z_faces[gk].max(z_bed)
                        };
                        let z_hi = self.z_faces[gk + 1].min(z_split);
                        let dz_floor = if k == 0 { 0.25 * dz_nom } else { 1.0e-4 };
                        let dz = (z_hi - z_lo).max(dz_floor);
                        dz_out[k] = dz;
                        deep_sum += dz;
                    }
                    let deep_scale = h_deep / deep_sum.max(1.0e-12);
                    let mut z_acc = z_bed;
                    for k in 0..n_deep {
                        let dz = dz_out[k] * deep_scale;
                        dz_out[k] = dz;
                        z_mid_out[k] = z_acc + 0.5 * dz;
                        z_acc += dz;
                    }
                    // Upper sigma layers in [z_split, eta]
                    let mut top_sum = 0.0;
                    for k in n_deep..nz {
                        let gk = (k_bot + k).min(self.nz_max - 1);
                        let w = (self.z_faces[gk + 1] - self.z_faces[gk]).max(1.0e-4) / top_nom_sum;
                        let dz = h_top * w;
                        dz_out[k] = dz;
                        top_sum += dz;
                    }
                    let top_scale = if top_sum > 1.0e-12 { h_top / top_sum } else { 1.0 };
                    for k in n_deep..nz {
                        let dz = dz_out[k] * top_scale;
                        dz_out[k] = dz;
                        z_mid_out[k] = z_acc + 0.5 * dz;
                        z_acc += dz;
                    }
                }
            }
        }
    }

    /// True when active water columns have varying vertical layer counts (Cartesian stair-step topography).
    pub fn has_variable_nz(&self) -> bool {
        let mut first: Option<u16> = None;
        for &nz in &self.col_nz {
            if nz == 0 {
                continue;
            }
            match first {
                None => first = Some(nz),
                Some(f) if f != nz => return true,
                _ => {}
            }
        }
        false
    }

    /// Approximate heap bytes owned by CSR topology index vectors.
    pub fn heap_bytes(&self) -> usize {
        use std::mem::size_of;
        (self.dsigma.capacity() + self.z_faces.capacity()) * size_of::<f64>()
            + (self.col_offset.capacity()
                + self.u_col_offset.capacity()
                + self.v_col_offset.capacity())
                * size_of::<u32>()
            + (self.col_nz.capacity()
                + self.col_k_bot.capacity()
                + self.u_col_nz.capacity()
                + self.u_col_k_bot.capacity()
                + self.v_col_nz.capacity()
                + self.v_col_k_bot.capacity())
                * size_of::<u16>()
    }
}

fn build_vertical_levels(
    vcfg: &VerticalGridConfig,
    grid: &Grid,
    d: &[f64],
    kind: VerticalGridKind,
) -> (usize, Vec<f64>, Vec<f64>, f64) {
    let mut max_d = 0.0_f64;
    for k in 0..grid.nt() {
        if grid.mask_t[k] != 0 && d[k].is_finite() && d[k] > max_d {
            max_d = d[k];
        }
    }
    let fallback_depth = if vcfg.domain_depth_m > 0.0 && vcfg.domain_depth_m.is_finite() {
        vcfg.domain_depth_m
    } else if max_d > 0.0 {
        max_d
    } else {
        100.0
    };

    let raw_layers: Vec<f64> = vcfg
        .layers
        .iter()
        .copied()
        .filter(|&v| v.is_finite() && v > 0.0)
        .collect();

    if !raw_layers.is_empty() {
        let nz = raw_layers.len().clamp(1, 256);
        let layers = &raw_layers[..nz];
        let sum_l: f64 = layers.iter().sum();
        let dsigma: Vec<f64> = layers.iter().map(|&l| l / sum_l).collect();
        let domain_depth = match kind {
            VerticalGridKind::Sigma => fallback_depth,
            VerticalGridKind::Cartesian | VerticalGridKind::SigmaTop => {
                // If user supplied fractions summing near 1.0, scale by fallback_depth; else treat as meters
                if (sum_l - 1.0).abs() < 1.0e-3 {
                    fallback_depth
                } else {
                    sum_l.max(max_d.max(1.0))
                }
            }
        };
        let mut z_faces = Vec::with_capacity(nz + 1);
        let mut z = -domain_depth;
        z_faces.push(z);
        for &ds in &dsigma {
            z += ds * domain_depth;
            z_faces.push(z);
        }
        z_faces[nz] = 0.0;
        (nz, dsigma, z_faces, domain_depth)
    } else {
        let nz = vcfg.nz.clamp(1, 256);
        let domain_depth = fallback_depth.max(max_d.max(1.0));
        let dsigma = vec![1.0 / (nz as f64); nz];
        let mut z_faces = Vec::with_capacity(nz + 1);
        for k in 0..=nz {
            let frac = (k as f64) / (nz as f64);
            z_faces.push(-domain_depth * (1.0 - frac));
        }
        z_faces[nz] = 0.0;
        (nz, dsigma, z_faces, domain_depth)
    }
}
