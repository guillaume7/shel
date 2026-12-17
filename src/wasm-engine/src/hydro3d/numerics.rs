//! 3D Hydrostatic/Baroclinic numerical kernels: Beckers n-th order TVD face reconstruction,
//! 4th-order Kronecker Coriolis weights, UNESCO-1983/TEOS-10 EOS, and 1D f64 Thomas SPD solver.

/// Specific heat capacity of seawater [J / (kg * K)].
pub(super) const CP_SEAWATER: f64 = 3985.0;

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


/// Generic strictly diagonally dominant SPD tridiagonal Thomas solver (`O(n)`).
#[inline]
pub(super) fn thomas_solve_spd(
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

