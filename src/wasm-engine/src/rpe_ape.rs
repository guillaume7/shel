//! 3D Reference Potential Energy (RPE), Available Potential Energy (APE),
//! Numerical Diapycnal Mixing (`M_num = d(RPE)/dt`), and Analytical Initial/Final
//! Buoyant-Cylinder Geostrophic Adjustment Energetics.
//!
//! References:
//! - Winters, K. B., Lombard, P. N., Riley, J. J., & D'Asaro, E. A. (1995), J. Fluid Mech. 289, 115–128.
//! - Ilıcak, M., Adcroft, A. J., Griffies, S. M., & Hallberg, R. W. (2012), Ocean Modelling 45–46, 37–58.
//! - Gill, A. E. (1982), Atmosphere-Ocean Dynamics; McWilliams (1988), JPO 18, 1178–1192.
//! - Griffiths, R. W., & Linden, P. F. (1981), JFM 105, 283–316; Verzicco, Lalli & Campana (1997), Phys. Fluids 9, 419–432.

use serde::{Deserialize, Serialize};

use crate::csr3d::{BulkFloat, CsrGrid3D, VerticalBgProfile};
use crate::grid::Grid;

/// Exact modified Bessel function of the first kind `I_0(x)` for `x >= 0` in `f64` (`rel_err < 1e-13`).
pub fn bessel_i0(x: f64) -> f64 {
    let ax = x.abs();
    if ax <= 15.0 {
        let half_x2 = 0.25 * ax * ax;
        let mut sum = 1.0_f64;
        let mut term = 1.0_f64;
        for k in 1..=60 {
            let kf = k as f64;
            term *= half_x2 / (kf * kf);
            sum += term;
            if term <= sum * 1.0e-16 {
                break;
            }
        }
        sum
    } else {
        // Asymptotic expansion: I_0(x) ~ exp(x) / sqrt(2*pi*x) * sum_k a_k / (8x)^k
        let inv8x = 1.0 / (8.0 * ax);
        let mut sum = 1.0_f64;
        let mut term = 1.0_f64;
        for k in 1..=14 {
            let kf = k as f64;
            let num = (2.0 * kf - 1.0) * (2.0 * kf - 1.0);
            let next = term * num * inv8x / kf;
            if next.abs() > term.abs() && k > 4 {
                break;
            }
            term = next;
            sum += term;
            if term.abs() <= sum * 1.0e-16 {
                break;
            }
        }
        ax.exp() * sum / (2.0 * std::f64::consts::PI * ax).sqrt()
    }
}

/// Exact modified Bessel function of the first kind `I_1(x)` for `x >= 0` in `f64` (`rel_err < 1e-13`).
pub fn bessel_i1(x: f64) -> f64 {
    let ax = x.abs();
    let sign = if x < 0.0 { -1.0 } else { 1.0 };
    let val = if ax <= 15.0 {
        let half_x = 0.5 * ax;
        let half_x2 = half_x * half_x;
        let mut sum = half_x;
        let mut term = half_x;
        for k in 1..=60 {
            let kf = k as f64;
            term *= half_x2 / (kf * (kf + 1.0));
            sum += term;
            if term <= sum * 1.0e-16 {
                break;
            }
        }
        sum
    } else {
        // Asymptotic expansion: I_1(x) ~ exp(x) / sqrt(2*pi*x) * sum_k b_k / (8x)^k
        let inv8x = 1.0 / (8.0 * ax);
        let mut sum = 1.0_f64;
        let mut term = 1.0_f64;
        for k in 1..=14 {
            let kf = k as f64;
            let num = (2.0 * kf - 1.0) * (2.0 * kf - 1.0) - 4.0;
            let next = term * num * inv8x / kf;
            if next.abs() > term.abs() && k > 4 {
                break;
            }
            term = next;
            sum += term;
            if term.abs() <= sum * 1.0e-16 {
                break;
            }
        }
        ax.exp() * sum / (2.0 * std::f64::consts::PI * ax).sqrt()
    };
    sign * val
}

/// Analytical initial (`APE_0`, `RPE_0`, `PE_0`) and PV-conserving 1.5-layer Bessel adjusted-state
/// (`R_f`, `h(0)`, `APE_inf`, `KE_inf`, `Delta E_wave`) estimates for a buoyant cylinder release
/// (Griffiths & Linden 1981; Gill 1982; McWilliams 1988; Verzicco, Lalli & Campana 1997).
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct CylinderAdjustmentAnalytical {
    pub r0_m: f64,
    pub h0_m: f64,
    pub basin_area_m2: f64,
    pub basin_depth_m: f64,
    pub delta_rho_kg_m3: f64,
    pub g_prime_ms2: f64,
    pub rd_m: f64,
    pub burger_number: f64,
    /// Exact initial rigid-lid PE [J] (`z = 0` at bed, `z = H` at surface).
    pub pe0_abs_j: f64,
    /// Exact initial rigid-lid sorted RPE [J].
    pub rpe0_abs_j: f64,
    /// Exact initial finite-basin APE [J]: `0.5 * pi * R0^2 * H0^2 * g * drho * (1 - pi*R0^2 / A)`.
    pub ape0_exact_j: f64,
    /// Wide-basin limit initial APE [J]: `0.5 * pi * R0^2 * H0^2 * g * drho`.
    pub ape0_wide_j: f64,
    /// Final geostrophically adjusted lens radius `R_f` [m] (exact Bessel volume root).
    pub rf_m: f64,
    /// Dimensionless expansion ratio `R_f / R_0`.
    pub rf_over_r0: f64,
    /// Final adjusted center lens thickness `h(0) = H_0 * (1 - 1 / I_0(R_f / R_d))` [m].
    pub h_center_m: f64,
    /// Final adjusted lens APE [J] (wide-basin 1.5-layer Bessel integral).
    pub ape_inf_j: f64,
    /// Final adjusted anticyclonic swirl KE [J] (wide-basin 1.5-layer Bessel integral).
    pub ke_inf_j: f64,
    /// Energy radiated away as Poincaré inertia-gravity waves `APE_0_wide - (APE_inf + KE_inf)` [J].
    pub wave_loss_j: f64,
    /// Fraction of `APE_0_wide` retained as `APE_inf`.
    pub ape_retention_frac: f64,
    /// Fraction of `APE_0_wide` converted to balanced swirl `KE_inf`.
    pub ke_conversion_frac: f64,
    /// Fraction of `APE_0_wide` radiated as Poincaré gravity waves.
    pub wave_loss_frac: f64,
}

/// Solve exact analytical initial (`PE_0, RPE_0, APE_0`) and PV-conserving Bessel adjusted-state
/// (`R_f, h(0), APE_inf, KE_inf, Delta E_wave`) energetics for a top-hat buoyant cylinder release.
#[allow(clippy::too_many_arguments)]
pub fn analytical_cylinder_adjustment(
    r0_m: f64,
    h0_m: f64,
    basin_area_m2: f64,
    basin_depth_m: f64,
    rho_ambient: f64,
    delta_rho_kg_m3: f64,
    g: f64,
    f0: f64,
) -> CylinderAdjustmentAnalytical {
    analytical_cylinder_adjustment_with_profile(
        r0_m,
        h0_m,
        basin_area_m2,
        basin_depth_m,
        rho_ambient,
        delta_rho_kg_m3,
        g,
        f0,
        1.0,
    )
}

/// Generalized analytical cylinder adjustment energetics supporting smooth radial buoyancy profiles
/// via `profile_buoyancy_factor` = `(1 / (pi R0^2)) * int_0^{R0} (drho(r) / drho_max) 2*pi*r dr`
/// (`1.0` for top-hat Verzicco cylinder; `4/5 = 0.80` for Tartinville 1998 `(r/R0)^8` profile).
#[allow(clippy::too_many_arguments)]
pub fn analytical_cylinder_adjustment_with_profile(
    r0_m: f64,
    h0_m: f64,
    basin_area_m2: f64,
    basin_depth_m: f64,
    rho_ambient: f64,
    delta_rho_kg_m3: f64,
    g: f64,
    f0: f64,
    profile_buoyancy_factor: f64,
) -> CylinderAdjustmentAnalytical {
    let r0 = r0_m.max(1.0e-6);
    let h0 = h0_m.max(1.0e-6);
    let pf = profile_buoyancy_factor.clamp(1.0e-3, 1.0);
    let cyl_area = std::f64::consts::PI * r0 * r0;
    let area = basin_area_m2.max(cyl_area);
    let h_tot = basin_depth_m.max(h0);
    let rho2 = rho_ambient.max(1.0);
    let drho = delta_rho_kg_m3.abs().max(1.0e-12);
    let g_prime = g * drho / rho2;
    let abs_f = f0.abs().max(1.0e-9);
    let rd = (g_prime * h0).sqrt() / abs_f;
    let bu = (rd / r0) * (rd / r0);

    // Exact initial rigid-lid PE_0, RPE_0, APE_0 scaled by radial buoyancy profile integral `pf`
    let v_cyl = pf * cyl_area * h0;
    let h_star = v_cyl / area;
    let pe_bg = 0.5 * g * rho2 * area * h_tot * h_tot;
    let pe0_abs_j = pe_bg - g * drho * v_cyl * (h_tot - 0.5 * h0);
    let rpe0_abs_j = pe_bg - g * drho * v_cyl * (h_tot - 0.5 * h_star);
    let ape0_wide_j = 0.5 * g * drho * pf * cyl_area * h0 * h0;
    let ape0_exact_j = ape0_wide_j * (1.0 - pf * cyl_area / area).max(0.0);

    // Solve implicit volume conservation for xi_f = R_f / R_d:
    // G(xi) = xi^2 * (1 - 2 * I_1(xi) / (xi * I_0(xi))) = xi_0^2
    let xi0 = r0 / rd;
    let target = xi0 * xi0;
    let g_fn = |xi: f64| -> f64 {
        if xi < 1.0e-6 {
            // Taylor expansion: xi^2 * (1 - (1 - xi^2/8)) = xi^4 / 8
            0.125 * xi.powi(4)
        } else {
            let i0 = bessel_i0(xi);
            let i1 = bessel_i1(xi);
            xi * xi - 2.0 * xi * (i1 / i0)
        }
    };

    // Bracket root cleanly (G(xi) is strictly increasing from 0 to +inf)
    let mut lo = xi0;
    let mut hi = (xi0 + 2.0).max(2.0 * xi0.sqrt() + 2.0);
    while g_fn(hi) < target && hi < 1.0e4 {
        hi *= 2.0;
    }
    // 80 bisection iterations achieve full f64 machine precision (~1e-15) robustly
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if g_fn(mid) < target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let xi_f = 0.5 * (lo + hi);
    let rf_m = xi_f * rd;
    let rf_over_r0 = rf_m / r0;

    let i0_f = bessel_i0(xi_f);
    let i1_f = bessel_i1(xi_f);
    let h_center_m = h0 * (1.0 - 1.0 / i0_f);

    // Exact closed-form final APE_inf / APE_0_wide:
    // (Rf/R0)^2 * [1 - (4/xi_f)*(I1/I0) + (I0^2 - I1^2)/I0^2]
    let ratio_i1_i0 = i1_f / i0_f;
    let ape_retention_frac = (rf_over_r0 * rf_over_r0)
        * (1.0 - (4.0 / xi_f) * ratio_i1_i0 + (1.0 - ratio_i1_i0 * ratio_i1_i0));
    let ape_inf_j = (ape0_wide_j * ape_retention_frac).max(0.0);

    // High-accuracy composite Simpson quadrature for KE_inf:
    // KE_inf = 0.5 * rho2 * int_0^{Rf} h(r) * v_theta(r)^2 * 2*pi*r dr
    //        = pi * rho2 * H0 * (g'*H0) * R_d^2 * int_0^{xi_f} [1 - I0(x)/I0(xi_f)] * [I1(x)/I0(xi_f)]^2 * x dx
    // Note: APE_0_wide = 0.5 * pi * rho2 * g' * H0^2 * R0^2 =>
    // KE_inf / APE_0_wide = (2 / xi_0^2) * int_0^{xi_f} [1 - I0(x)/I0(xi_f)] * [I1(x)/I0(xi_f)]^2 * x dx
    let n_simpson = 256usize; // even
    let dx = xi_f / (n_simpson as f64);
    let mut sum_ke = 0.0_f64;
    for k in 0..=n_simpson {
        let x = (k as f64) * dx;
        let w = if k == 0 || k == n_simpson {
            1.0
        } else if k % 2 == 1 {
            4.0
        } else {
            2.0
        };
        let i0_x = bessel_i0(x);
        let i1_x = bessel_i1(x);
        let h_fac = (1.0 - i0_x / i0_f).max(0.0);
        let v_fac = i1_x / i0_f;
        sum_ke += w * h_fac * v_fac * v_fac * x;
    }
    let integral_ke = sum_ke * (dx / 3.0);
    let ke_conversion_frac = ((2.0 / target) * integral_ke).max(0.0);
    let ke_inf_j = ape0_wide_j * ke_conversion_frac;
    let wave_loss_j = (ape0_wide_j - (ape_inf_j + ke_inf_j)).max(0.0);
    let wave_loss_frac = (wave_loss_j / ape0_wide_j.max(1.0e-30)).clamp(0.0, 1.0);

    CylinderAdjustmentAnalytical {
        r0_m: r0,
        h0_m: h0,
        basin_area_m2: area,
        basin_depth_m: h_tot,
        delta_rho_kg_m3: drho,
        g_prime_ms2: g_prime,
        rd_m: rd,
        burger_number: bu,
        pe0_abs_j,
        rpe0_abs_j,
        ape0_exact_j,
        ape0_wide_j,
        rf_m,
        rf_over_r0,
        h_center_m,
        ape_inf_j,
        ke_inf_j,
        wave_loss_j,
        ape_retention_frac,
        ke_conversion_frac,
        wave_loss_frac,
    }
}

/// Output of discrete 3D PE / RPE / APE sorting (Winters et al. 1995; Ilıcak et al. 2012).
#[derive(Debug, Clone, Copy, Default)]
pub struct DiscreteRpeApe {
    /// Anomaly-centered potential energy `sum(g * rho'_i * z_up_i * dV_i)` [J] (exact cancellation-free).
    pub pe_anom_j: f64,
    /// Anomaly-centered sorted Reference Potential Energy `sum(g * rho'_{(k)} * z*_up_k * dV_{(k)})` [J].
    pub rpe_anom_j: f64,
    /// Exact Available Potential Energy `PE - RPE >= 0` [J].
    pub ape_j: f64,
    /// Full absolute potential energy `PE_abs = PE_anom + g * rho_ref * sum(z_up * dV)` [J].
    pub pe_abs_j: f64,
    /// Full absolute sorted Reference Potential Energy `RPE_abs` [J].
    pub rpe_abs_j: f64,
}

/// Compute exact 3D `PE`, `RPE`, and `APE = PE - RPE` in `f64` from CSR active-water cells.
///
/// Uses:
/// - Exact `O(N log N)` density sort + exact hypsometric basin stacking for `N <= 200_000` cells
///   (covers all 3D baroclinic vortex and coastal process grids up to ~128x128x12 with exact Winters 1995 accuracy).
/// - Memory-bounded `2048`-bin density histogram sort (`< 32 KB` RAM) for giant `N > 200_000` grids
///   (e.g. `512x512x30`) so `wasm32` stays well inside the `< 250 MB` heap budget.
#[allow(clippy::too_many_arguments)]
pub fn compute_3d_pe_rpe_ape<B: BulkFloat>(
    csr: &CsrGrid3D,
    rho_prime: &[B],
    rho_ref: f64,
    eta: &[f64],
    h: &[f64],
    grid: &Grid,
    g: f64,
) -> DiscreteRpeApe {
    compute_3d_pe_rpe_ape_with_bg(csr, rho_prime, rho_ref, None, eta, h, grid, g)
}

#[allow(clippy::too_many_arguments)]
pub fn compute_3d_pe_rpe_ape_with_bg<B: BulkFloat>(
    csr: &CsrGrid3D,
    rho_prime: &[B],
    rho_ref: f64,
    bg_profile: Option<&VerticalBgProfile>,
    eta: &[f64],
    h: &[f64],
    grid: &Grid,
    g: f64,
) -> DiscreteRpeApe {
    let n_cells = csr.total_t_cells;
    if n_cells == 0 || rho_prime.len() != n_cells {
        return DiscreteRpeApe::default();
    }

    let ny = grid.ny;
    let nx = grid.nx;
    let cell_area = grid.dx * grid.dy;

    // 1. Find global deepest seabed elevation z_min_bed so upward height z_up = z - z_min_bed >= 0
    let mut z_min_bed = f64::INFINITY;
    let mut col_beds: Vec<f64> = Vec::with_capacity(csr.active_t_cols);
    for j in 0..ny {
        for i in 0..nx {
            let it = grid.idx_t(j, i);
            if csr.col_nz[it] == 0 {
                continue;
            }
            let z_bed = eta[it] - h[it].max(1.0e-4);
            if z_bed < z_min_bed {
                z_min_bed = z_bed;
            }
            col_beds.push(z_bed);
        }
    }
    if !z_min_bed.is_finite() || col_beds.is_empty() {
        return DiscreteRpeApe::default();
    }

    // Build exact piecewise-constant hypsometric volume-height table from sorted column seabed heights
    // Relative seabed elevations >= 0 ascending:
    for zb in &mut col_beds {
        *zb = (*zb - z_min_bed).max(0.0);
    }
    col_beds.sort_unstable_by(|a, b| a.total_cmp(b));

    // Compress unique seabed levels into hypsometric segments `(z_lo, z_hi, area, v_lo, v_hi)`
    struct HypSeg {
        z_lo: f64,
        area: f64,
        v_lo: f64,
        v_hi: f64,
    }
    let mut hyp: Vec<HypSeg> = Vec::with_capacity(32);
    let mut v_acc = 0.0_f64;
    let mut idx = 0usize;
    let n_cols = col_beds.len();
    while idx < n_cols {
        let z_curr = col_beds[idx];
        while idx < n_cols && (col_beds[idx] - z_curr).abs() <= 1.0e-9 {
            idx += 1;
        }
        let wet_cols = idx;
        let area = (wet_cols as f64) * cell_area;
        if idx < n_cols {
            let z_next = col_beds[idx];
            let dv_seg = area * (z_next - z_curr);
            hyp.push(HypSeg {
                z_lo: z_curr,
                area,
                v_lo: v_acc,
                v_hi: v_acc + dv_seg,
            });
            v_acc += dv_seg;
        } else {
            // Top open segment extending upward indefinitely at full active basin area
            hyp.push(HypSeg {
                z_lo: z_curr,
                area,
                v_lo: v_acc,
                v_hi: f64::INFINITY,
            });
        }
    }

    let z_star_of_vol = |v_cum: f64, seg_cursor: &mut usize| -> f64 {
        while *seg_cursor + 1 < hyp.len() && v_cum > hyp[*seg_cursor].v_hi {
            *seg_cursor += 1;
        }
        let seg = &hyp[*seg_cursor];
        seg.z_lo + (v_cum - seg.v_lo) / seg.area.max(1.0e-12)
    };

    // 2. Accumulate PE and collect/bin parcels
    let mut dz_tmp = vec![0.0_f64; csr.nz_max.max(1)];
    let mut zm_tmp = vec![0.0_f64; csr.nz_max.max(1)];
    let mut pe_anom_j = 0.0_f64;
    let mut pe_bg_moment = 0.0_f64; // sum(z_up * dV)

    if n_cells <= 200_000 {
        // Exact Winters (1995) / Ilicak (2012) O(N log N) sorting
        let mut parcels: Vec<(f64, f64)> = Vec::with_capacity(n_cells);
        for j in 0..ny {
            for i in 0..nx {
                let it = grid.idx_t(j, i);
                let nz = csr.col_nz[it] as usize;
                if nz == 0 {
                    continue;
                }
                let off = csr.col_offset[it] as usize;
                let kb = csr.col_k_bot[it] as usize;
                let mut zm0_tmp = vec![0.0_f64; nz];
                if bg_profile.is_some_and(|bg| bg.enabled) {
                    let mut dz0_tmp = vec![0.0_f64; nz];
                    csr.column_dz_and_z((h[it] - eta[it]).max(1.0e-4), 0.0, nz, kb, &mut dz0_tmp, &mut zm0_tmp);
                }
                csr.column_dz_and_z(h[it], eta[it], nz, kb, &mut dz_tmp, &mut zm_tmp);
                for k in 0..nz {
                    let dv = dz_tmp[k] * cell_area;
                    let z_up = zm_tmp[k] - z_min_bed;
                    let rp = rho_prime[off + k].to_f64()
                        + bg_profile.map_or(0.0, |bg| bg.eval_rho(zm0_tmp[k]));
                    pe_anom_j += g * rp * z_up * dv;
                    pe_bg_moment += z_up * dv;
                    parcels.push((rp, dv));
                }
            }
        }

        // Sort descending by density anomaly: densest parcels stacked at bottom (z_up = 0)
        parcels.sort_unstable_by(|a, b| b.0.total_cmp(&a.0));

        let mut rpe_anom_j = 0.0_f64;
        let mut rpe_bg_moment = 0.0_f64;
        let mut v_cum = 0.0_f64;
        let mut cursor = 0usize;
        for &(rp, dv) in &parcels {
            let z_lo = z_star_of_vol(v_cum, &mut cursor);
            v_cum += dv;
            let z_hi = z_star_of_vol(v_cum, &mut cursor);
            let z_mid_star = 0.5 * (z_lo + z_hi);
            rpe_anom_j += g * rp * z_mid_star * dv;
            rpe_bg_moment += z_mid_star * dv;
        }

        let pe_abs_j = pe_anom_j + g * rho_ref * pe_bg_moment;
        let rpe_abs_j = rpe_anom_j + g * rho_ref * rpe_bg_moment;
        // Use exact difference including tiny free-surface geometric term when eta != 0
        let ape_j = ((pe_anom_j - rpe_anom_j) + g * rho_ref * (pe_bg_moment - rpe_bg_moment)).max(0.0);

        DiscreteRpeApe {
            pe_anom_j,
            rpe_anom_j,
            ape_j,
            pe_abs_j,
            rpe_abs_j,
        }
    } else {
        // Memory-bounded 2048-bin histogram sort (< 32 KB) for giant 512x512x30 grids
        let mut rp_min = f64::INFINITY;
        let mut rp_max = f64::NEG_INFINITY;
        for &val in rho_prime {
            let v = val.to_f64();
            if v < rp_min {
                rp_min = v;
            }
            if v > rp_max {
                rp_max = v;
            }
        }
        const NBINS: usize = 2048;
        let mut bin_vol = vec![0.0_f64; NBINS];
        let mut bin_mass_anom = vec![0.0_f64; NBINS];
        let span = (rp_max - rp_min).max(1.0e-12);
        let inv_span = ((NBINS - 1) as f64) / span;

        for j in 0..ny {
            for i in 0..nx {
                let it = grid.idx_t(j, i);
                let nz = csr.col_nz[it] as usize;
                if nz == 0 {
                    continue;
                }
                let off = csr.col_offset[it] as usize;
                let kb = csr.col_k_bot[it] as usize;
                let mut zm0_tmp = vec![0.0_f64; nz];
                if bg_profile.is_some_and(|bg| bg.enabled) {
                    let mut dz0_tmp = vec![0.0_f64; nz];
                    csr.column_dz_and_z((h[it] - eta[it]).max(1.0e-4), 0.0, nz, kb, &mut dz0_tmp, &mut zm0_tmp);
                }
                csr.column_dz_and_z(h[it], eta[it], nz, kb, &mut dz_tmp, &mut zm_tmp);
                for k in 0..nz {
                    let dv = dz_tmp[k] * cell_area;
                    let z_up = zm_tmp[k] - z_min_bed;
                    let rp = rho_prime[off + k].to_f64()
                        + bg_profile.map_or(0.0, |bg| bg.eval_rho(zm0_tmp[k]));
                    pe_anom_j += g * rp * z_up * dv;
                    pe_bg_moment += z_up * dv;
                    let b = (((rp - rp_min) * inv_span).round() as isize).clamp(0, (NBINS - 1) as isize) as usize;
                    bin_vol[b] += dv;
                    bin_mass_anom[b] += rp * dv;
                }
            }
        }

        // Stack densest bins (NBINS-1 down to 0) from bottom upward
        let mut rpe_anom_j = 0.0_f64;
        let mut rpe_bg_moment = 0.0_f64;
        let mut v_cum = 0.0_f64;
        let mut cursor = 0usize;
        for b in (0..NBINS).rev() {
            let dv = bin_vol[b];
            if dv <= 0.0 {
                continue;
            }
            let z_lo = z_star_of_vol(v_cum, &mut cursor);
            v_cum += dv;
            let z_hi = z_star_of_vol(v_cum, &mut cursor);
            let z_mid_star = 0.5 * (z_lo + z_hi);
            rpe_anom_j += g * bin_mass_anom[b] * z_mid_star;
            rpe_bg_moment += z_mid_star * dv;
        }

        let pe_abs_j = pe_anom_j + g * rho_ref * pe_bg_moment;
        let rpe_abs_j = rpe_anom_j + g * rho_ref * rpe_bg_moment;
        let ape_j = ((pe_anom_j - rpe_anom_j) + g * rho_ref * (pe_bg_moment - rpe_bg_moment)).max(0.0);

        DiscreteRpeApe {
            pe_anom_j,
            rpe_anom_j,
            ape_j,
            pe_abs_j,
            rpe_abs_j,
        }
    }
}
