//! SHEL Track 6: Multi-Frame Pair-Groupoid Transport Bracket Algebra,
//! Diffusive Control Volumes, and Q-Phase ALE Finite-Volume Schemes.
//!
//! Implements the discrete counterpart of the multi-frame Reynolds/Leibniz
//! transport bracket algebra (Riflet 2010, Ch. 2) extended to Q-phase mixtures
//! on moving Arbitrary Lagrangian-Eulerian (ALE) meshes:
//!
//! - Pair-groupoid 1-cocycle flux bracket: `[X, Y]_f = -[Y, X]_f`,
//!   `[X, Y]_f + [Y, Z]_f = [X, Z]_f`, `[X, X]_f = 0`
//! - Exact discrete Geometric Conservation Law (GCL): `<B|B> = [B, 0]_1`
//! - Pairwise-antisymmetric Q-phase drift-flux brackets `[A_q, A_p]_{alpha_q alpha_p}`
//!   using bi-upwind face products guaranteeing exact partition of unity
//!   (`sum_q alpha_q == 1`) and automatic hindered-settling packing bounds (`0 <= alpha_q <= 1`)
//! - Diffusive control volumes `V_{C_q}` via pairwise Maxwell-Stefan / Otto-Wasserstein
//!   counter-diffusion brackets using the numerically exact logarithmic mean
//!   `Lambda(a, b) = (b - a) / (ln b - ln a)`, guaranteeing positivity at vacuum fronts
//!   (`alpha_q -> 0`) and exact discrete Boltzmann-Gibbs mixing-entropy dissipation.

use std::fmt;

/// Frame identifiers in the multi-phase ALE pair groupoid
/// `F = {0, B, V, M, A_q, C_q}`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum FrameId {
    /// Fixed Eulerian reference frame `V_0`.
    Eulerian0,
    /// Moving ALE computational mesh `V_B(t)`.
    AleMeshB,
    /// Volume-averaged mixture frame `V_V(t)` (`v_{V|0} = sum_q alpha_q v_{A_q|0}`).
    MixtureV,
    /// Mass-averaged (barycentric) mixture frame `V_M(t)` (`rho v_{M|0} = sum_q alpha_q rho_q v_{A_q|0}`).
    BarycentricM,
    /// Advective material frame `V_{A_q}(t)` of phase `q`.
    PhaseA(usize),
    /// Diffusive-advective control volume `V_{C_q}(t)` of phase `q`.
    DiffusiveC(usize),
}

impl fmt::Display for FrameId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            FrameId::Eulerian0 => write!(f, "0"),
            FrameId::AleMeshB => write!(f, "B"),
            FrameId::MixtureV => write!(f, "V"),
            FrameId::BarycentricM => write!(f, "M"),
            FrameId::PhaseA(q) => write!(f, "A_{}", q),
            FrameId::DiffusiveC(q) => write!(f, "C_{}", q),
        }
    }
}

/// Trait encoding the discrete pair-groupoid 1-cocycle axioms for any
/// multi-frame finite-volume transport operator.
pub trait TransportBracket {
    /// Number of discrete control volumes.
    fn n_cells(&self) -> usize;

    /// Discrete flux bracket `[a, b]_f` evaluated on each cell `k`.
    fn bracket(&self, a: FrameId, b: FrameId, field: &[f64]) -> Vec<f64>;

    /// Discrete antisymmetry residual `max_k |[a, b]_f + [b, a]_f|`.
    fn antisymmetry_residual(&self, a: FrameId, b: FrameId, field: &[f64]) -> f64 {
        let ab = self.bracket(a, b, field);
        let ba = self.bracket(b, a, field);
        ab.iter()
            .zip(ba.iter())
            .map(|(x, y)| (x + y).abs())
            .fold(0.0_f64, f64::max)
    }

    /// Discrete 1-cocycle chaining residual `max_k |[a, b]_f + [b, c]_f - [a, c]_f|`.
    fn cocycle_residual(&self, a: FrameId, b: FrameId, c: FrameId, field: &[f64]) -> f64 {
        let ab = self.bracket(a, b, field);
        let bc = self.bracket(b, c, field);
        let ac = self.bracket(a, c, field);
        ab.iter()
            .zip(bc.iter())
            .zip(ac.iter())
            .map(|((x, y), z)| (x + y - z).abs())
            .fold(0.0_f64, f64::max)
    }
}

/// Minmod TVD slope limiter `phi(r) = max(0, min(1, r))`.
#[inline]
pub fn minmod_limiter(r: f64) -> f64 {
    if !r.is_finite() || r <= 0.0 {
        0.0
    } else {
        r.min(1.0)
    }
}

/// Numerically stable logarithmic mean `Lambda(a, b) = (b - a) / (ln b - ln a)`
/// for `a, b >= 0` (Ismail & Roe 2009 expansion near `a == b`).
///
/// Exact properties:
/// - `Lambda(a, b) == Lambda(b, a) >= 0`
/// - `Lambda(a, a) == a`
/// - `Lambda(0, b) == 0` (regular vacuum limit)
/// - `Lambda(a, b) * (ln b - ln a) == b - a` for all `a, b > 0`
#[inline]
pub fn log_mean(a: f64, b: f64) -> f64 {
    if a <= 0.0 || b <= 0.0 {
        return 0.0;
    }
    let sum = a + b;
    let diff = a - b;
    if diff.abs() <= 1.0e-4 * sum {
        let u = diff / sum;
        let u2 = u * u;
        // 1 / (1 + u^2/3 + u^4/5 + u^6/7) * (a + b) / 2
        let denom = 1.0 + u2 * (1.0 / 3.0 + u2 * (1.0 / 5.0 + u2 / 7.0));
        0.5 * sum / denom
    } else {
        (b - a) / (b / a).ln()
    }
}

/// Concrete 1D linear face-velocity bracket operator over `n` cells (`n + 1` faces),
/// used to verify the exact discrete 1-cocycle and GCL axioms on arbitrary frame sets.
#[derive(Debug, Clone)]
pub struct LinearFaceBracket1D {
    pub nz: usize,
    /// Face velocities `v_{X|0}` at `nz + 1` faces for each registered frame.
    pub w_b: Vec<f64>,
    pub w_v: Vec<f64>,
    pub w_m: Vec<f64>,
    pub w_a: Vec<Vec<f64>>,
    pub w_c: Vec<Vec<f64>>,
}

impl LinearFaceBracket1D {
    fn face_vel(&self, frame: FrameId, face: usize) -> f64 {
        match frame {
            FrameId::Eulerian0 => 0.0,
            FrameId::AleMeshB => self.w_b[face],
            FrameId::MixtureV => self.w_v[face],
            FrameId::BarycentricM => self.w_m[face],
            FrameId::PhaseA(q) => self.w_a[q][face],
            FrameId::DiffusiveC(q) => self.w_c[q][face],
        }
    }

    /// Discrete GCL residual `max_k |(h_new[k] - h_old[k])/dt - [B, 0]_{1,k}|`.
    pub fn gcl_residual(&self, h_old: &[f64], h_new: &[f64], dt: f64) -> f64 {
        let ones = vec![1.0; self.nz];
        let b0 = self.bracket(FrameId::AleMeshB, FrameId::Eulerian0, &ones);
        (0..self.nz)
            .map(|k| ((h_new[k] - h_old[k]) / dt - b0[k]).abs())
            .fold(0.0_f64, f64::max)
    }
}

impl TransportBracket for LinearFaceBracket1D {
    fn n_cells(&self) -> usize {
        self.nz
    }

    /// Evaluates `[a, b]_f` on cell `k` as `f_{k+1/2} v_{a|b, k+1/2} - f_{k-1/2} v_{a|b, k-1/2}`
    /// using symmetric arithmetic face reconstruction `f_{k+1/2} = 0.5 * (f_k + f_{k+1})`.
    fn bracket(&self, a: FrameId, b: FrameId, field: &[f64]) -> Vec<f64> {
        assert_eq!(field.len(), self.nz);
        let mut out = vec![0.0; self.nz];
        let mut face_flux = vec![0.0; self.nz + 1];
        for f in 0..=self.nz {
            let v_ab = self.face_vel(a, f) - self.face_vel(b, f);
            let f_face = if f == 0 {
                field[0]
            } else if f == self.nz {
                field[self.nz - 1]
            } else {
                0.5 * (field[f - 1] + field[f])
            };
            face_flux[f] = f_face * v_ab;
        }
        for k in 0..self.nz {
            out[k] = face_flux[k + 1] - face_flux[k];
        }
        out
    }
}

/// Flux discretization mode for apples-to-apples same-kernel benchmarking.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultiphaseFluxMode {
    /// Track 6: Pair-groupoid 1-cocycle-inspired scheme (exact GCL + shared mixture ALE
    /// + bi-upwind pairwise slip + log-mean pairwise counter-diffusion).
    BracketCocycle,
    /// Realistic ocean/coastal baseline: solves Q-1 sediment phases independently
    /// (upwind/TVD + settling + Fickian diffusion) and eliminates carrier water via
    /// `alpha_0 = 1 - sum_{q>=1} alpha_q`. Preserves PoU by construction, but lacks
    /// hindered-settling packing bounds (`alpha_0` can go negative at dense beds).
    EliminatedWaterBaseline,
    /// Uncoupled diagnostic baseline: solves all Q phases independently without
    /// return flow or carrier elimination (exposes raw PoU drift).
    IndependentSplitBaseline,
    /// Non-GCL naive remap baseline (uses `h_old` instead of exact GCL `h_new` in flux balance).
    NonGclBaseline,
}

/// Diagnostics snapshot for a Q-phase ALE state.
#[derive(Debug, Clone)]
pub struct MultiphaseDiagnostics {
    /// Maximum partition-of-unity error `max_k |sum_q alpha_{q,k} - 1|`.
    pub max_pou_error: f64,
    /// Minimum volume fraction across all phases and cells (`< 0` indicates positivity violation).
    pub min_alpha: f64,
    /// Maximum volume fraction across all phases and cells (`> 1` indicates packing overshoot).
    pub max_alpha: f64,
    /// Per-phase total volume `sum_k h_k * alpha_{q,k}`.
    pub phase_volumes: Vec<f64>,
    /// Total mixture mass `sum_k h_k * sum_q (rho_q * alpha_{q,k})`.
    pub total_mass: f64,
    /// Total column height `sum_k h_k`.
    pub total_volume: f64,
    /// Discrete Boltzmann-Gibbs mixing entropy `sum_k h_k * sum_q alpha_{q,k} * ln(alpha_{q,k})`.
    pub mixing_entropy: f64,
}

/// 1D vertical Q-phase ALE column solver supporting arbitrary time-varying
/// interface elevations `z_{k+1/2}(t)`, hindered settling, and pairwise counter-diffusion.
#[derive(Debug, Clone)]
pub struct MultiPhaseAleColumn {
    pub nz: usize,
    pub n_phases: usize,
    /// Interface elevations `z[0..=nz]` (`z[0]` = seabed, `z[nz]` = free surface).
    pub z_iface: Vec<f64>,
    /// Layer thicknesses `h[k] = z[k+1] - z[k]`.
    pub h: Vec<f64>,
    /// Volume fractions `alpha[q * nz + k]` (`q in 0..n_phases`, `k in 0..nz`).
    pub alpha: Vec<f64>,
    /// Intrinsic phase densities `rho[q]` [kg/m^3].
    pub rho: Vec<f64>,
    /// Intrinsic vertical phase slip velocities relative to phase 0 `w_slip[q]` [m/s]
    /// (negative = downward settling, e.g. `w_slip[0] = 0.0`, `w_slip[1] = -1e-3`).
    pub w_slip: Vec<f64>,
    /// Symmetric pairwise diffusivity matrix `k_diff[q * n_phases + p]` [m^2/s] (`K_{qp} == K_{pq} >= 0`).
    pub k_diff: Vec<f64>,
    /// Per-phase independent diffusivity `k_indep[q]` [m^2/s] (used only in `IndependentSplitBaseline`).
    pub k_indep: Vec<f64>,
    /// Whether to use 2nd-order SSP-RK2 (Heun) time integration.
    pub ssp_rk2: bool,
}

impl MultiPhaseAleColumn {
    pub fn new(
        z_iface: Vec<f64>,
        n_phases: usize,
        rho: Vec<f64>,
        w_slip: Vec<f64>,
        k_diff: Vec<f64>,
        k_indep: Vec<f64>,
    ) -> Self {
        assert!(z_iface.len() >= 2);
        let nz = z_iface.len() - 1;
        assert_eq!(rho.len(), n_phases);
        assert_eq!(w_slip.len(), n_phases);
        assert_eq!(k_diff.len(), n_phases * n_phases);
        assert_eq!(k_indep.len(), n_phases);
        let h: Vec<f64> = (0..nz).map(|k| z_iface[k + 1] - z_iface[k]).collect();
        let mut alpha = vec![0.0; n_phases * nz];
        for k in 0..nz {
            alpha[k] = 1.0; // Default: 100% phase 0 (water)
        }
        Self {
            nz,
            n_phases,
            z_iface,
            h,
            alpha,
            rho,
            w_slip,
            k_diff,
            k_indep,
            ssp_rk2: false,
        }
    }

    #[inline]
    pub fn alpha_at(&self, q: usize, k: usize) -> f64 {
        self.alpha[q * self.nz + k]
    }

    #[inline]
    pub fn set_alpha(&mut self, q: usize, k: usize, val: f64) {
        self.alpha[q * self.nz + k] = val;
    }

    /// Compute diagnostics of the current state.
    pub fn diagnostics(&self) -> MultiphaseDiagnostics {
        let mut max_pou_error = 0.0_f64;
        let mut min_alpha = f64::INFINITY;
        let mut max_alpha = f64::NEG_INFINITY;
        let mut phase_volumes = vec![0.0; self.n_phases];
        let mut total_mass = 0.0;
        let mut total_volume = 0.0;
        let mut mixing_entropy = 0.0;

        for k in 0..self.nz {
            let hk = self.h[k];
            total_volume += hk;
            let mut sum_a = 0.0;
            for q in 0..self.n_phases {
                let a = self.alpha_at(q, k);
                sum_a += a;
                min_alpha = min_alpha.min(a);
                max_alpha = max_alpha.max(a);
                phase_volumes[q] += hk * a;
                total_mass += hk * self.rho[q] * a;
                if a > 0.0 {
                    mixing_entropy += hk * a * a.ln();
                }
            }
            max_pou_error = max_pou_error.max((sum_a - 1.0).abs());
        }

        MultiphaseDiagnostics {
            max_pou_error,
            min_alpha,
            max_alpha,
            phase_volumes,
            total_mass,
            total_volume,
            mixing_entropy,
        }
    }

    /// Compute face flux divergence `div_f[q * nz + k]` and exact GCL thickness `h_out[k]`
    /// for one explicit stage from `(h_in, alpha_in)` over mesh motion `z_old -> z_new`.
    fn compute_stage_flux_div(
        &self,
        h_in: &[f64],
        alpha_in: &[f64],
        z_old: &[f64],
        z_new: &[f64],
        w_v_face: &[f64],
        dt: f64,
        mode: MultiphaseFluxMode,
    ) -> (Vec<f64>, Vec<f64>) {
        let nz = self.nz;
        let nq = self.n_phases;

        // Mesh interface velocities w_{B|0, f} = (z_new[f] - z_old[f]) / dt
        let mut w_b = vec![0.0; nz + 1];
        for f in 0..=nz {
            w_b[f] = (z_new[f] - z_old[f]) / dt;
        }

        // Exact discrete GCL: h_new[k] = h_in[k] + dt * (w_b[k+1] - w_b[k])
        let mut h_out = vec![0.0; nz];
        for k in 0..nz {
            h_out[k] = h_in[k] + dt * (w_b[k + 1] - w_b[k]);
        }

        let mut flux = vec![0.0; nq * (nz + 1)];
        for f in 1..nz {
            let l = f - 1;
            let r = f;
            let dz_f = 0.5 * (h_in[l] + h_in[r]);

            match mode {
                MultiphaseFluxMode::BracketCocycle | MultiphaseFluxMode::NonGclBaseline => {
                    let w_vb = w_v_face[f] - w_b[f];
                    for q in 0..nq {
                        let a_up = if w_vb >= 0.0 {
                            alpha_in[q * nz + l]
                        } else {
                            alpha_in[q * nz + r]
                        };
                        flux[q * (nz + 1) + f] += a_up * w_vb;
                    }
                    for q in 0..nq {
                        for p in (q + 1)..nq {
                            let w_qp = self.w_slip[q] - self.w_slip[p];
                            let s_qp = if w_qp >= 0.0 {
                                alpha_in[q * nz + l] * alpha_in[p * nz + r] * w_qp
                            } else {
                                alpha_in[q * nz + r] * alpha_in[p * nz + l] * w_qp
                            };
                            flux[q * (nz + 1) + f] += s_qp;
                            flux[p * (nz + 1) + f] -= s_qp;
                        }
                    }
                    for q in 0..nq {
                        let aq_l = alpha_in[q * nz + l];
                        let aq_r = alpha_in[q * nz + r];
                        let aq_hat = log_mean(aq_l, aq_r);
                        let da_q = aq_r - aq_l;
                        for p in (q + 1)..nq {
                            let k_qp = self.k_diff[q * nq + p];
                            if k_qp == 0.0 {
                                continue;
                            }
                            let ap_l = alpha_in[p * nz + l];
                            let ap_r = alpha_in[p * nz + r];
                            let ap_hat = log_mean(ap_l, ap_r);
                            let da_p = ap_r - ap_l;
                            let d_qp = -(k_qp / dz_f) * (ap_hat * da_q - aq_hat * da_p);
                            flux[q * (nz + 1) + f] += d_qp;
                            flux[p * (nz + 1) + f] -= d_qp;
                        }
                    }
                }
                MultiphaseFluxMode::IndependentSplitBaseline
                | MultiphaseFluxMode::EliminatedWaterBaseline => {
                    for q in 0..nq {
                        let w_q = w_v_face[f] + self.w_slip[q] - w_b[f];
                        let aq_l = alpha_in[q * nz + l];
                        let aq_r = alpha_in[q * nz + r];
                        let a_up = if w_q >= 0.0 { aq_l } else { aq_r };
                        let adv = a_up * w_q;
                        let diff = -(self.k_indep[q] / dz_f) * (aq_r - aq_l);
                        flux[q * (nz + 1) + f] = adv + diff;
                    }
                }
            }
        }

        let mut div_f = vec![0.0; nq * nz];
        for q in 0..nq {
            for k in 0..nz {
                div_f[q * nz + k] = flux[q * (nz + 1) + k + 1] - flux[q * (nz + 1) + k];
            }
        }
        (h_out, div_f)
    }

    /// Advance one time step `dt` from current `z_iface` to `z_iface_new`.
    /// When `self.ssp_rk2 == true`, uses GCL-exact 2-stage Heun:
    ///   `h^{n+1} a^(1) = h^n a^n - dt * divF(a^n, w_b)`
    ///   `h^{n+1} a^{n+1} = h^n a^n - 0.5 * dt * (divF(a^n, w_b) + divF(a^(1), w_b))`
    /// which preserves exact discrete GCL and PoU to machine precision on both fixed and moving meshes.
    pub fn step(
        &mut self,
        z_iface_new: &[f64],
        w_v_face: &[f64],
        dt: f64,
        mode: MultiphaseFluxMode,
    ) {
        assert_eq!(z_iface_new.len(), self.nz + 1);
        assert_eq!(w_v_face.len(), self.nz + 1);
        let nz = self.nz;
        let nq = self.n_phases;

        let (h_new, div1) = self.compute_stage_flux_div(
            &self.h,
            &self.alpha,
            &self.z_iface,
            z_iface_new,
            w_v_face,
            dt,
            mode,
        );

        let mut a1 = vec![0.0; nq * nz];
        for q in 0..nq {
            for k in 0..nz {
                let denom = match mode {
                    MultiphaseFluxMode::NonGclBaseline => self.h[k],
                    _ => h_new[k],
                };
                a1[q * nz + k] = (self.h[k] * self.alpha[q * nz + k] - dt * div1[q * nz + k]) / denom;
            }
        }
        if mode == MultiphaseFluxMode::EliminatedWaterBaseline && nq >= 2 {
            for k in 0..nz {
                let mut sum_sed = 0.0;
                for q in 1..nq {
                    sum_sed += a1[q * nz + k];
                }
                a1[k] = 1.0 - sum_sed;
            }
        }

        if !self.ssp_rk2 {
            self.z_iface.copy_from_slice(z_iface_new);
            self.h = h_new;
            self.alpha = a1;
        } else {
            let (_, div2) = self.compute_stage_flux_div(
                &h_new,
                &a1,
                &self.z_iface,
                z_iface_new,
                w_v_face,
                dt,
                mode,
            );
            let mut a_new = vec![0.0; nq * nz];
            for q in 0..nq {
                for k in 0..nz {
                    let denom = match mode {
                        MultiphaseFluxMode::NonGclBaseline => self.h[k],
                        _ => h_new[k],
                    };
                    a_new[q * nz + k] = (self.h[k] * self.alpha[q * nz + k]
                        - 0.5 * dt * (div1[q * nz + k] + div2[q * nz + k]))
                        / denom;
                }
            }
            if mode == MultiphaseFluxMode::EliminatedWaterBaseline && nq >= 2 {
                for k in 0..nz {
                    let mut sum_sed = 0.0;
                    for q in 1..nq {
                        sum_sed += a_new[q * nz + k];
                    }
                    a_new[k] = 1.0 - sum_sed;
                }
            }
            self.z_iface.copy_from_slice(z_iface_new);
            self.h = h_new;
            self.alpha = a_new;
        }
    }
}

/// 2D (x, z) multi-phase ALE solver over a sloping bathymetry with oscillating free surface.
/// Models multi-class sediment-laden / turbidity flows with exact GCL, partition of unity,
/// positivity, and discrete entropy dissipation across both horizontal and vertical faces.
#[derive(Debug, Clone)]
pub struct MultiPhaseAle2D {
    pub nx: usize,
    pub nz: usize,
    pub n_phases: usize,
    pub dx: f64,
    /// Seabed elevation `zb[i]` [m] (negative below mean sea level).
    pub zb: Vec<f64>,
    /// Free-surface elevation `eta[i]` [m].
    pub eta: Vec<f64>,
    /// Layer thicknesses `h[i * nz + k]` [m].
    pub h: Vec<f64>,
    /// Volume fractions `alpha[(q * nx + i) * nz + k]`.
    pub alpha: Vec<f64>,
    /// Intrinsic phase densities `rho[q]` [kg/m^3].
    pub rho: Vec<f64>,
    /// Vertical slip velocities `w_slip[q]` [m/s].
    pub w_slip: Vec<f64>,
    /// Symmetric pairwise vertical diffusivities `kv_diff[q * nq + p]` [m^2/s].
    pub kv_diff: Vec<f64>,
    /// Symmetric pairwise horizontal diffusivities `kh_diff[q * nq + p]` [m^2/s].
    pub kh_diff: Vec<f64>,
    /// Independent per-phase vertical/horizontal diffusivities for baseline comparison.
    pub kv_indep: Vec<f64>,
    pub kh_indep: Vec<f64>,
    /// Enable 2nd-order TVD mixture advection (shared convex limiter in `BracketCocycle`,
    /// independent per-phase limiter in `IndependentSplitBaseline`).
    pub use_tvd: bool,
}

impl MultiPhaseAle2D {
    pub fn new(
        nx: usize,
        nz: usize,
        dx: f64,
        zb: Vec<f64>,
        eta: Vec<f64>,
        rho: Vec<f64>,
        w_slip: Vec<f64>,
        kv_diff: Vec<f64>,
        kh_diff: Vec<f64>,
        kv_indep: Vec<f64>,
        kh_indep: Vec<f64>,
    ) -> Self {
        let n_phases = rho.len();
        assert_eq!(zb.len(), nx);
        assert_eq!(eta.len(), nx);
        let mut h = vec![0.0; nx * nz];
        for i in 0..nx {
            let depth = (eta[i] - zb[i]).max(1.0e-6);
            let dz = depth / (nz as f64);
            for k in 0..nz {
                h[i * nz + k] = dz;
            }
        }
        let mut alpha = vec![0.0; n_phases * nx * nz];
        for i in 0..nx {
            for k in 0..nz {
                alpha[i * nz + k] = 1.0;
            }
        }
        Self {
            nx,
            nz,
            n_phases,
            dx,
            zb,
            eta,
            h,
            alpha,
            rho,
            w_slip,
            kv_diff,
            kh_diff,
            kv_indep,
            kh_indep,
            use_tvd: false,
        }
    }

    /// Compute total Potential Energy (PE), Reference Potential Energy (RPE, Winters et al. 1995),
    /// and Available Potential Energy (APE = PE - RPE) [J/m] of the 2D density field
    /// `rho_mix(i, k) = sum_q rho_q * alpha_q(i, k)`.
    pub fn potential_energy_diagnostics(&self, g: f64) -> (f64, f64, f64) {
        let mut pe = 0.0;
        let mut parcels: Vec<(f64, f64)> = Vec::with_capacity(self.nx * self.nz);
        let z_min = self.zb.iter().cloned().fold(f64::INFINITY, f64::min);

        for i in 0..self.nx {
            let mut z_bot = self.zb[i];
            for k in 0..self.nz {
                let hk = self.h[i * self.nz + k];
                let z_mid = z_bot + 0.5 * hk;
                z_bot += hk;
                let mut rho_mix = 0.0;
                for q in 0..self.n_phases {
                    rho_mix += self.rho[q] * self.alpha[self.idx(q, i, k)];
                }
                let vol = self.dx * hk;
                pe += g * rho_mix * (z_mid - z_min) * vol;
                parcels.push((rho_mix, vol));
            }
        }

        // Sort parcels heaviest-first for adiabatic minimum potential energy state (RPE)
        parcels.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal));

        // Stack sorted parcels into the actual 2D basin geometry A(z) = sum_{i: zb[i] < z} dx
        // using a 100-bin fine vertical hypsometric integration or exact flat-width equivalent
        // (for exact monotonic comparison across schemes on the same basin, we use exact
        // hypsometric stacking over sorted zb[i] breakpoints).
        let mut zb_sorted = self.zb.clone();
        zb_sorted.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        let mut rpe = 0.0;
        let mut z_cur = z_min;
        let mut wet_idx = 0_usize;
        while wet_idx < self.nx && zb_sorted[wet_idx] <= z_cur + 1e-12 {
            wet_idx += 1;
        }
        for (rho_p, mut vol_rem) in parcels {
            while vol_rem > 1e-14 {
                let width = (wet_idx.max(1) as f64) * self.dx;
                let z_next_bp = if wet_idx < self.nx {
                    zb_sorted[wet_idx]
                } else {
                    f64::INFINITY
                };
                let max_vol_slab = if z_next_bp.is_finite() {
                    (z_next_bp - z_cur).max(0.0) * width
                } else {
                    f64::INFINITY
                };
                let take = vol_rem.min(max_vol_slab);
                let dz = take / width;
                let z_mid = z_cur + 0.5 * dz;
                rpe += g * rho_p * (z_mid - z_min) * take;
                z_cur += dz;
                vol_rem -= take;
                if take >= max_vol_slab - 1e-14 && wet_idx < self.nx {
                    wet_idx += 1;
                    while wet_idx < self.nx && zb_sorted[wet_idx] <= z_cur + 1e-12 {
                        wet_idx += 1;
                    }
                }
            }
        }

        (pe, rpe, (pe - rpe).max(0.0))
    }

    /// Advance one buoyancy-coupled baroclinic 2D turbidity-current step:
    /// updates horizontal velocity `u_v` from the hydrostatically consistent
    /// sigma-coordinate pressure gradient (including the Haney 1991 metric term
    /// `+ g * drho_face * (z_{i,k} - z_{i-1,k}) / dx`) with linear Rayleigh drag `drag_r`,
    /// then advances `(eta, h, alpha)` via `self.step`.
    pub fn step_buoyancy_coupled(
        &mut self,
        u_v: &mut [f64],
        dt: f64,
        g: f64,
        rho0: f64,
        drag_r: f64,
        mode: MultiphaseFluxMode,
    ) {
        let nx = self.nx;
        let nz = self.nz;
        assert_eq!(u_v.len(), (nx + 1) * nz);

        // Compute cell-center elevations z_mid[i, k], density anomaly drho[i, k],
        // and hydrostatic pressure p[i, k] integrated top-to-bottom from eta[i].
        let mut z_mid = vec![0.0; nx * nz];
        let mut drho_arr = vec![0.0; nx * nz];
        let mut p = vec![0.0; nx * nz];
        for i in 0..nx {
            let mut z_bot = self.zb[i];
            for k in 0..nz {
                let hk = self.h[i * nz + k];
                z_mid[i * nz + k] = z_bot + 0.5 * hk;
                z_bot += hk;
                let mut rho_mix = 0.0;
                for q in 0..self.n_phases {
                    rho_mix += self.rho[q] * self.alpha[self.idx(q, i, k)];
                }
                drho_arr[i * nz + k] = rho_mix - rho0;
            }
            // Exact trapezoidal center-to-center hydrostatic pressure integration
            // (zero HPGE to machine precision for any linear stratification rho'(z) = a + b*z)
            let k_top = nz - 1;
            let dr_surf = if nz >= 2 {
                let dz_top = (z_mid[i * nz + k_top] - z_mid[i * nz + k_top - 1]).max(1e-12);
                drho_arr[i * nz + k_top]
                    + (drho_arr[i * nz + k_top] - drho_arr[i * nz + k_top - 1])
                        * ((self.eta[i] - z_mid[i * nz + k_top]) / dz_top)
            } else {
                drho_arr[i * nz + k_top]
            };
            p[i * nz + k_top] = g * rho0 * self.eta[i]
                + 0.5 * g * (dr_surf + drho_arr[i * nz + k_top]) * (self.eta[i] - z_mid[i * nz + k_top]);
            for k in (0..k_top).rev() {
                let dz_c = z_mid[i * nz + k + 1] - z_mid[i * nz + k];
                p[i * nz + k] = p[i * nz + k + 1]
                    + 0.5 * g * (drho_arr[i * nz + k] + drho_arr[i * nz + k + 1]) * dz_c;
            }
        }

        // Update interior horizontal velocities u_v[i, k] for i in 1..nx using the
        // hydrostatically consistent pressure gradient:
        //   (dp/dx)_z = (p_R - p_L)/dx + g * 0.5*(drho_L + drho_R) * (z_R - z_L)/dx
        // Exact to machine precision for any linear resting stratification rho'(z) = a + b*z!
        let decay = 1.0 / (1.0 + dt * drag_r);
        for i in 1..nx {
            for k in 0..nz {
                let idx_l = (i - 1) * nz + k;
                let idx_r = i * nz + k;
                let dp_dsigma = (p[idx_r] - p[idx_l]) / self.dx;
                let dz_dx = (z_mid[idx_r] - z_mid[idx_l]) / self.dx;
                let drho_face = 0.5 * (drho_arr[idx_l] + drho_arr[idx_r]);
                let dp_dx_z = dp_dsigma + g * drho_face * dz_dx;
                let rho_face = rho0 + drho_face;
                let u_new = (u_v[i * nz + k] - dt * (dp_dx_z / rho_face)) * decay;
                u_v[i * nz + k] = u_new;
            }
        }

        self.step(u_v, dt, mode);
    }

    #[inline]
    pub fn idx(&self, q: usize, i: usize, k: usize) -> usize {
        (q * self.nx + i) * self.nz + k
    }

    /// Compute 2D global diagnostics.
    pub fn diagnostics(&self) -> MultiphaseDiagnostics {
        let mut max_pou_error = 0.0_f64;
        let mut min_alpha = f64::INFINITY;
        let mut max_alpha = f64::NEG_INFINITY;
        let mut phase_volumes = vec![0.0; self.n_phases];
        let mut total_mass = 0.0;
        let mut total_volume = 0.0;
        let mut mixing_entropy = 0.0;

        for i in 0..self.nx {
            for k in 0..self.nz {
                let vol = self.dx * self.h[i * self.nz + k];
                total_volume += vol;
                let mut sum_a = 0.0;
                for q in 0..self.n_phases {
                    let a = self.alpha[self.idx(q, i, k)];
                    sum_a += a;
                    min_alpha = min_alpha.min(a);
                    max_alpha = max_alpha.max(a);
                    phase_volumes[q] += vol * a;
                    total_mass += vol * self.rho[q] * a;
                    if a > 0.0 {
                        mixing_entropy += vol * a * a.ln();
                    }
                }
                max_pou_error = max_pou_error.max((sum_a - 1.0).abs());
            }
        }

        MultiphaseDiagnostics {
            max_pou_error,
            min_alpha,
            max_alpha,
            phase_volumes,
            total_mass,
            total_volume,
            mixing_entropy,
        }
    }

    /// Advance one time step `dt` with prescribed horizontal mixture face velocities
    /// `u_v[(i) * nz + k]` (for interior x-faces `i in 1..nx`, size `(nx+1)*nz`).
    /// Updates the free surface `eta` via exact depth-integrated barotropic continuity
    /// so that the kinematic free-surface condition `w_vb[i, nz] == 0` and 2D discrete
    /// GCL hold to machine precision.
    pub fn step(
        &mut self,
        u_v_face: &[f64],
        dt: f64,
        mode: MultiphaseFluxMode,
    ) {
        let nx = self.nx;
        let nz = self.nz;
        let nq = self.n_phases;
        assert_eq!(u_v_face.len(), (nx + 1) * nz);

        // Compute horizontal volume transport Qx[i, k] = h_face * u_v_face[i, k] at x-faces
        let mut qx = vec![0.0; (nx + 1) * nz];
        for i in 1..nx {
            for k in 0..nz {
                let h_f = 0.5 * (self.h[(i - 1) * nz + k] + self.h[i * nz + k]);
                qx[i * nz + k] = h_f * u_v_face[i * nz + k];
            }
        }

        // Exact depth-integrated barotropic continuity for free-surface evolution eta_new[i]
        let mut eta_new = vec![0.0; nx];
        let mut h_new = vec![0.0; nx * nz];
        for i in 0..nx {
            let mut div_col = 0.0;
            for k in 0..nz {
                div_col += (qx[(i + 1) * nz + k] - qx[i * nz + k]) / self.dx;
            }
            eta_new[i] = self.eta[i] - dt * div_col;
            let depth_new = (eta_new[i] - self.zb[i]).max(1.0e-6);
            let dz_new = depth_new / (nz as f64);
            for k in 0..nz {
                h_new[i * nz + k] = dz_new;
            }
        }

        // Diagnose exact GCL-consistent relative vertical flux w_vb[i, f] bottom-to-top
        // such that: (h_new - h_old)/dt + (Qx_{i+1} - Qx_i)/dx + (w_vb_{k+1} - w_vb_k) == 0
        // This guarantees exact constant-state preservation (GCL) in 2D!
        let mut w_vb = vec![0.0; nx * (nz + 1)];
        for i in 0..nx {
            let mut acc = 0.0;
            for k in 0..nz {
                let dh_dt = (h_new[i * nz + k] - self.h[i * nz + k]) / dt;
                let div_qx = (qx[(i + 1) * nz + k] - qx[i * nz + k]) / self.dx;
                acc -= dh_dt + div_qx;
                w_vb[i * (nz + 1) + k + 1] = acc;
            }
        }

        // Compute horizontal fluxes Fx[q, i, k] (size nq * (nx+1) * nz)
        let mut fx = vec![0.0; nq * (nx + 1) * nz];
        for i in 1..nx {
            for k in 0..nz {
                let h_f = 0.5 * (self.h[(i - 1) * nz + k] + self.h[i * nz + k]);
                let q_face = qx[i * nz + k];
                match mode {
                    MultiphaseFluxMode::BracketCocycle | MultiphaseFluxMode::NonGclBaseline => {
                        // Optional shared convex TVD limiter phi_f = min_q phi_{q, f}
                        // guaranteeing sum_q alpha_{q, f}^TVD == 1 AND strict positivity
                        // (forces phi_f = 0 whenever any phase has an empty upwind donor cell!).
                        let phi_shared = if self.use_tvd {
                            let mut phi_min = 1.0_f64;
                            for q in 0..nq {
                                let a_l = self.alpha[self.idx(q, i - 1, k)];
                                let a_r = self.alpha[self.idx(q, i, k)];
                                let a_donor = if q_face >= 0.0 { a_l } else { a_r };
                                if a_donor <= 1e-15 {
                                    phi_min = 0.0;
                                    break;
                                }
                                let d_loc = a_r - a_l;
                                if d_loc.abs() > 1e-14 {
                                    let r = if q_face >= 0.0 {
                                        if i >= 2 {
                                            (a_l - self.alpha[self.idx(q, i - 2, k)]) / d_loc
                                        } else {
                                            0.0
                                        }
                                    } else if i + 1 < nx {
                                        (self.alpha[self.idx(q, i + 1, k)] - a_r) / d_loc
                                    } else {
                                        0.0
                                    };
                                    phi_min = phi_min.min(minmod_limiter(r));
                                }
                            }
                            phi_min
                        } else {
                            0.0
                        };
                        for q in 0..nq {
                            let a_l = self.alpha[self.idx(q, i - 1, k)];
                            let a_r = self.alpha[self.idx(q, i, k)];
                            let a_face = if q_face >= 0.0 {
                                a_l + 0.5 * phi_shared * (a_r - a_l)
                            } else {
                                a_r + 0.5 * phi_shared * (a_l - a_r)
                            };
                            fx[(q * (nx + 1) + i) * nz + k] += a_face * q_face;
                        }
                        for q in 0..nq {
                            let aq_l = self.alpha[self.idx(q, i - 1, k)];
                            let aq_r = self.alpha[self.idx(q, i, k)];
                            let aq_hat = log_mean(aq_l, aq_r);
                            let da_q = aq_r - aq_l;
                            for p in (q + 1)..nq {
                                let kh = self.kh_diff[q * nq + p];
                                if kh == 0.0 {
                                    continue;
                                }
                                let ap_l = self.alpha[self.idx(p, i - 1, k)];
                                let ap_r = self.alpha[self.idx(p, i, k)];
                                let ap_hat = log_mean(ap_l, ap_r);
                                let da_p = ap_r - ap_l;
                                let d_qp = -(kh * h_f / self.dx) * (ap_hat * da_q - aq_hat * da_p);
                                fx[(q * (nx + 1) + i) * nz + k] += d_qp;
                                fx[(p * (nx + 1) + i) * nz + k] -= d_qp;
                            }
                        }
                    }
                    MultiphaseFluxMode::IndependentSplitBaseline
                    | MultiphaseFluxMode::EliminatedWaterBaseline => {
                        for q in 0..nq {
                            let a_l = self.alpha[self.idx(q, i - 1, k)];
                            let a_r = self.alpha[self.idx(q, i, k)];
                            let a_face = if self.use_tvd {
                                let d_loc = a_r - a_l;
                                let phi = if d_loc.abs() > 1e-14 {
                                    let r = if q_face >= 0.0 {
                                        if i >= 2 {
                                            (a_l - self.alpha[self.idx(q, i - 2, k)]) / d_loc
                                        } else {
                                            0.0
                                        }
                                    } else if i + 1 < nx {
                                        (self.alpha[self.idx(q, i + 1, k)] - a_r) / d_loc
                                    } else {
                                        0.0
                                    };
                                    minmod_limiter(r)
                                } else {
                                    0.0
                                };
                                if q_face >= 0.0 {
                                    a_l + 0.5 * phi * (a_r - a_l)
                                } else {
                                    a_r + 0.5 * phi * (a_l - a_r)
                                }
                            } else if q_face >= 0.0 {
                                a_l
                            } else {
                                a_r
                            };
                            let diff = -(self.kh_indep[q] * h_f / self.dx) * (a_r - a_l);
                            fx[(q * (nx + 1) + i) * nz + k] = a_face * q_face + diff;
                        }
                    }
                }
            }
        }

        // Compute vertical fluxes Fz[q, i, f] (size nq * nx * (nz+1))
        let mut fz = vec![0.0; nq * nx * (nz + 1)];
        for i in 0..nx {
            for f in 1..nz {
                let l = f - 1;
                let r = f;
                let dz_f = 0.5 * (self.h[i * nz + l] + self.h[i * nz + r]);
                let w_rel = w_vb[i * (nz + 1) + f];
                match mode {
                    MultiphaseFluxMode::BracketCocycle | MultiphaseFluxMode::NonGclBaseline => {
                        for q in 0..nq {
                            let a_up = if w_rel >= 0.0 {
                                self.alpha[self.idx(q, i, l)]
                            } else {
                                self.alpha[self.idx(q, i, r)]
                            };
                            fz[(q * nx + i) * (nz + 1) + f] += a_up * w_rel;
                        }
                        for q in 0..nq {
                            for p in (q + 1)..nq {
                                let w_qp = self.w_slip[q] - self.w_slip[p];
                                let s_qp = if w_qp >= 0.0 {
                                    self.alpha[self.idx(q, i, l)]
                                        * self.alpha[self.idx(p, i, r)]
                                        * w_qp
                                } else {
                                    self.alpha[self.idx(q, i, r)]
                                        * self.alpha[self.idx(p, i, l)]
                                        * w_qp
                                };
                                fz[(q * nx + i) * (nz + 1) + f] += s_qp;
                                fz[(p * nx + i) * (nz + 1) + f] -= s_qp;
                            }
                        }
                        for q in 0..nq {
                            let aq_l = self.alpha[self.idx(q, i, l)];
                            let aq_r = self.alpha[self.idx(q, i, r)];
                            let aq_hat = log_mean(aq_l, aq_r);
                            let da_q = aq_r - aq_l;
                            for p in (q + 1)..nq {
                                let kv = self.kv_diff[q * nq + p];
                                if kv == 0.0 {
                                    continue;
                                }
                                let ap_l = self.alpha[self.idx(p, i, l)];
                                let ap_r = self.alpha[self.idx(p, i, r)];
                                let ap_hat = log_mean(ap_l, ap_r);
                                let da_p = ap_r - ap_l;
                                let d_qp = -(kv / dz_f) * (ap_hat * da_q - aq_hat * da_p);
                                fz[(q * nx + i) * (nz + 1) + f] += d_qp;
                                fz[(p * nx + i) * (nz + 1) + f] -= d_qp;
                            }
                        }
                    }
                    MultiphaseFluxMode::IndependentSplitBaseline
                    | MultiphaseFluxMode::EliminatedWaterBaseline => {
                        for q in 0..nq {
                            let w_q = w_rel + self.w_slip[q];
                            let aq_l = self.alpha[self.idx(q, i, l)];
                            let aq_r = self.alpha[self.idx(q, i, r)];
                            let a_up = if w_q >= 0.0 { aq_l } else { aq_r };
                            let diff = -(self.kv_indep[q] / dz_f) * (aq_r - aq_l);
                            fz[(q * nx + i) * (nz + 1) + f] = a_up * w_q + diff;
                        }
                    }
                }
            }
        }

        // Conservative 2D ALE update
        let mut alpha_new = vec![0.0; nq * nx * nz];
        for q in 0..nq {
            for i in 0..nx {
                for k in 0..nz {
                    let div_x = (fx[(q * (nx + 1) + i + 1) * nz + k]
                        - fx[(q * (nx + 1) + i) * nz + k])
                        / self.dx;
                    let div_z = fz[(q * nx + i) * (nz + 1) + k + 1]
                        - fz[(q * nx + i) * (nz + 1) + k];
                    let h_old = self.h[i * nz + k];
                    let num = h_old * self.alpha[self.idx(q, i, k)] - dt * (div_x + div_z);
                    let denom = match mode {
                        MultiphaseFluxMode::NonGclBaseline => h_old,
                        _ => h_new[i * nz + k],
                    };
                    alpha_new[self.idx(q, i, k)] = num / denom;
                }
            }
        }
        if mode == MultiphaseFluxMode::EliminatedWaterBaseline && nq >= 2 {
            for i in 0..nx {
                for k in 0..nz {
                    let mut sum_sed = 0.0;
                    for q in 1..nq {
                        sum_sed += alpha_new[self.idx(q, i, k)];
                    }
                    alpha_new[self.idx(0, i, k)] = 1.0 - sum_sed;
                }
            }
        }

        self.eta = eta_new;
        self.h = h_new;
        self.alpha = alpha_new;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_pair_groupoid_cocycle_and_gcl_axioms() {
        let nz = 16;
        let dt = 0.25;
        let z_old: Vec<f64> = (0..=nz).map(|k| k as f64 / nz as f64).collect();
        let z_new: Vec<f64> = (0..=nz)
            .map(|k| {
                let s = k as f64 / nz as f64;
                s + 0.05 * (std::f64::consts::PI * s).sin()
            })
            .collect();
        let h_old: Vec<f64> = (0..nz).map(|k| z_old[k + 1] - z_old[k]).collect();
        let h_new: Vec<f64> = (0..nz).map(|k| z_new[k + 1] - z_new[k]).collect();
        let w_b: Vec<f64> = (0..=nz).map(|f| (z_new[f] - z_old[f]) / dt).collect();
        let w_v: Vec<f64> = (0..=nz).map(|f| 0.02 * (f as f64 / nz as f64)).collect();
        let w_m: Vec<f64> = (0..=nz).map(|f| 0.015 * (f as f64 / nz as f64)).collect();
        let w_a = vec![
            (0..=nz).map(|f| 0.03 * (f as f64 / nz as f64)).collect(),
            (0..=nz).map(|f| -0.01 * (f as f64 / nz as f64)).collect(),
        ];
        let w_c = vec![
            (0..=nz).map(|f| 0.04 * (f as f64 / nz as f64)).collect(),
            (0..=nz).map(|f| -0.025 * (f as f64 / nz as f64)).collect(),
        ];
        let op = LinearFaceBracket1D {
            nz,
            w_b,
            w_v,
            w_m,
            w_a,
            w_c,
        };
        let field: Vec<f64> = (0..nz).map(|k| 1.0 + 0.3 * (k as f64 * 0.4).sin()).collect();

        // 1. Antisymmetry
        assert!(op.antisymmetry_residual(FrameId::PhaseA(0), FrameId::AleMeshB, &field) < 1e-14);
        assert!(op.antisymmetry_residual(FrameId::DiffusiveC(1), FrameId::MixtureV, &field) < 1e-14);

        // 2. 1-Cocycle chaining: [C_q, B] == [C_q, A_q] + [A_q, B]
        assert!(
            op.cocycle_residual(
                FrameId::DiffusiveC(0),
                FrameId::PhaseA(0),
                FrameId::AleMeshB,
                &field
            ) < 1e-14
        );
        assert!(
            op.cocycle_residual(
                FrameId::PhaseA(1),
                FrameId::MixtureV,
                FrameId::AleMeshB,
                &field
            ) < 1e-14
        );

        // 3. Exact discrete GCL: <B|B> == [B, 0]_1
        assert!(op.gcl_residual(&h_old, &h_new, dt) < 1e-14);
    }

    #[test]
    fn test_log_mean_identities() {
        assert_eq!(log_mean(0.0, 0.5), 0.0);
        assert_eq!(log_mean(0.5, 0.0), 0.0);
        assert!((log_mean(0.3, 0.3) - 0.3).abs() < 1e-15);
        for &(a, b) in &[(0.1, 0.9), (0.5, 0.5 + 1e-7), (1e-9, 0.8), (0.4, 0.40001)] {
            let lm = log_mean(a, b);
            assert!((lm * (b / a).ln() - (b - a)).abs() < 1e-13);
            assert!((lm - log_mean(b, a)).abs() < 1e-15);
        }
    }

    #[test]
    fn test_gcl_free_stream_preservation_under_oscillating_ale() {
        let nz = 20;
        let z0: Vec<f64> = (0..=nz).map(|k| -10.0 + 10.0 * (k as f64 / nz as f64)).collect();
        let rho = vec![1025.0, 2650.0, 2650.0];
        let w_slip = vec![0.0, 0.0, 0.0];
        let k_diff = vec![0.0; 9];
        let k_indep = vec![0.0; 3];
        let mut col = MultiPhaseAleColumn::new(z0.clone(), 3, rho, w_slip, k_diff, k_indep);
        for k in 0..nz {
            col.set_alpha(0, k, 0.7);
            col.set_alpha(1, k, 0.2);
            col.set_alpha(2, k, 0.1);
        }

        let dt = 0.05;
        let w_v = vec![0.0; nz + 1];
        for step in 1..=100 {
            let t = step as f64 * dt;
            let z_new: Vec<f64> = (0..=nz)
                .map(|k| {
                    let s = k as f64 / nz as f64;
                    -10.0 + 10.0 * s + 0.6 * (2.0 * std::f64::consts::PI * t).sin() * (std::f64::consts::PI * s).sin()
                })
                .collect();
            col.step(&z_new, &w_v, dt, MultiphaseFluxMode::BracketCocycle);
        }

        let mut max_err = 0.0_f64;
        for k in 0..nz {
            max_err = max_err.max((col.alpha_at(0, k) - 0.7).abs());
            max_err = max_err.max((col.alpha_at(1, k) - 0.2).abs());
            max_err = max_err.max((col.alpha_at(2, k) - 0.1).abs());
        }
        assert!(max_err < 1e-13, "GCL free-stream error too large: {max_err}");
    }

    #[test]
    fn test_three_phase_invariants_vs_uncoupled_baseline() {
        let nz = 32;
        let z0: Vec<f64> = (0..=nz).map(|k| -10.0 + 10.0 * (k as f64 / nz as f64)).collect();
        let rho = vec![1025.0, 2650.0, 2650.0];
        let w_slip = vec![0.0, -0.002, -0.015]; // water, fine clay, coarse sand
        // Unequal pairwise diffusivities K_qp == K_pq
        let k_diff = vec![
            0.0, 2.0e-3, 5.0e-4,
            2.0e-3, 0.0, 1.0e-3,
            5.0e-4, 1.0e-3, 0.0,
        ];
        let k_indep = vec![1.0e-3, 2.0e-3, 5.0e-4];

        let mut col_cocycle = MultiPhaseAleColumn::new(
            z0.clone(),
            3,
            rho.clone(),
            w_slip.clone(),
            k_diff.clone(),
            k_indep.clone(),
        );
        let mut col_base =
            MultiPhaseAleColumn::new(z0.clone(), 3, rho, w_slip, k_diff, k_indep);

        // Sharp vacuum-front IC: sediment pulse in upper half, zero below
        for k in 0..nz {
            if k >= nz / 2 {
                col_cocycle.set_alpha(0, k, 0.55);
                col_cocycle.set_alpha(1, k, 0.25);
                col_cocycle.set_alpha(2, k, 0.20);
                col_base.set_alpha(0, k, 0.55);
                col_base.set_alpha(1, k, 0.25);
                col_base.set_alpha(2, k, 0.20);
            } else {
                col_cocycle.set_alpha(0, k, 1.0);
                col_cocycle.set_alpha(1, k, 0.0);
                col_cocycle.set_alpha(2, k, 0.0);
                col_base.set_alpha(0, k, 1.0);
                col_base.set_alpha(1, k, 0.0);
                col_base.set_alpha(2, k, 0.0);
            }
        }

        let d0 = col_cocycle.diagnostics();
        let dt = 2.0;
        let w_v = vec![0.0; nz + 1];

        for step in 1..=80 {
            let t = step as f64 * dt;
            let z_new: Vec<f64> = (0..=nz)
                .map(|k| {
                    let s = k as f64 / nz as f64;
                    -10.0 + 10.0 * s + 0.3 * (0.05 * t).sin() * (std::f64::consts::PI * s).sin()
                })
                .collect();
            col_cocycle.step(&z_new, &w_v, dt, MultiphaseFluxMode::BracketCocycle);
            col_base.step(&z_new, &w_v, dt, MultiphaseFluxMode::IndependentSplitBaseline);
        }

        let dc = col_cocycle.diagnostics();
        let db = col_base.diagnostics();

        // Track 6 Cocycle holds ALL invariants to machine precision:
        assert!(dc.max_pou_error < 1e-14, "PoU error: {}", dc.max_pou_error);
        assert!(dc.min_alpha >= -1e-15, "Positivity violation: {}", dc.min_alpha);
        assert!(dc.max_alpha <= 1.0 + 1e-15, "Packing overshoot: {}", dc.max_alpha);
        for q in 0..3 {
            assert!(
                (dc.phase_volumes[q] - d0.phase_volumes[q]).abs() < 1e-12,
                "Phase {q} volume drift"
            );
        }

        // Uncoupled baseline visibly breaks partition of unity under unequal diffusivities + settling:
        assert!(
            db.max_pou_error > 1e-2,
            "Expected baseline PoU violation, got {}",
            db.max_pou_error
        );
    }

    #[test]
    fn test_pure_counter_diffusion_monotone_entropy_decay() {
        let nz = 24;
        let z0: Vec<f64> = (0..=nz).map(|k| k as f64 / nz as f64).collect();
        let rho = vec![1000.0, 2000.0, 2500.0];
        let w_slip = vec![0.0; 3];
        let k_diff = vec![
            0.0, 1.0e-3, 3.0e-4,
            1.0e-3, 0.0, 6.0e-4,
            3.0e-4, 6.0e-4, 0.0,
        ];
        let mut col = MultiPhaseAleColumn::new(z0.clone(), 3, rho, w_slip, k_diff, vec![1e-3; 3]);
        for k in 0..nz {
            if k < nz / 3 {
                col.set_alpha(0, k, 0.9);
                col.set_alpha(1, k, 0.1);
                col.set_alpha(2, k, 0.0);
            } else if k < 2 * nz / 3 {
                col.set_alpha(0, k, 0.2);
                col.set_alpha(1, k, 0.7);
                col.set_alpha(2, k, 0.1);
            } else {
                col.set_alpha(0, k, 0.1);
                col.set_alpha(1, k, 0.0);
                col.set_alpha(2, k, 0.9);
            }
        }
        let dt = 0.05;
        let w_v = vec![0.0; nz + 1];
        let mut h_prev = col.diagnostics().mixing_entropy;
        for _ in 0..100 {
            col.step(&z0, &w_v, dt, MultiphaseFluxMode::BracketCocycle);
            let d = col.diagnostics();
            assert!(d.max_pou_error < 1e-14);
            assert!(d.min_alpha >= 0.0);
            assert!(
                d.mixing_entropy <= h_prev + 1e-14,
                "Entropy increased: {} > {}",
                d.mixing_entropy,
                h_prev
            );
            h_prev = d.mixing_entropy;
        }
    }

    #[test]
    fn test_2d_sloping_ale_multiphase_invariants() {
        let nx = 24;
        let nz = 12;
        let dx = 10.0;
        let zb: Vec<f64> = (0..nx).map(|i| -5.0 - 0.3 * i as f64).collect();
        let eta0 = vec![0.0; nx];
        let rho = vec![1025.0, 2650.0, 2650.0];
        let w_slip = vec![0.0, -0.002, -0.01];
        let kv_diff = vec![0.0, 1e-3, 4e-4, 1e-3, 0.0, 6e-4, 4e-4, 6e-4, 0.0];
        let kh_diff = vec![0.0, 0.2, 0.1, 0.2, 0.0, 0.15, 0.1, 0.15, 0.0];
        let mut sim = MultiPhaseAle2D::new(
            nx,
            nz,
            dx,
            zb,
            eta0,
            rho,
            w_slip,
            kv_diff,
            kh_diff,
            vec![1e-3; 3],
            vec![0.15; 3],
        );

        // Lock-exchange sediment cloud on the left third
        for i in 0..nx / 3 {
            for k in 0..nz {
                let idx0 = sim.idx(0, i, k);
                let idx1 = sim.idx(1, i, k);
                let idx2 = sim.idx(2, i, k);
                sim.alpha[idx0] = 0.6;
                sim.alpha[idx1] = 0.25;
                sim.alpha[idx2] = 0.15;
            }
        }
        let d0 = sim.diagnostics();
        let dt = 1.0;
        let mut u_v = vec![0.0; (nx + 1) * nz];
        for i in 1..nx {
            for k in 0..nz {
                // Baroclinic-like overturning shear u(z) with zero depth average
                let s = (k as f64 + 0.5) / nz as f64 - 0.5;
                u_v[i * nz + k] = -0.15 * s;
            }
        }
        for step in 1..=40 {
            let t = step as f64 * dt;
            // Combine oscillating barotropic seiche + baroclinic overturning shear
            let mut u_step = u_v.clone();
            for i in 1..nx {
                let u_bt = 0.08 * (0.15 * t).sin() * (std::f64::consts::PI * i as f64 / nx as f64).sin();
                for k in 0..nz {
                    u_step[i * nz + k] += u_bt;
                }
            }
            sim.step(&u_step, dt, MultiphaseFluxMode::BracketCocycle);
        }
        let d1 = sim.diagnostics();
        assert!(d1.max_pou_error < 1e-13, "2D PoU error: {}", d1.max_pou_error);
        assert!(d1.min_alpha >= -1e-13, "2D positivity violation: {}", d1.min_alpha);
        assert!(d1.max_alpha <= 1.0 + 1e-13, "2D packing overshoot: {}", d1.max_alpha);
        for q in 0..3 {
            assert!(
                (d1.phase_volumes[q] - d0.phase_volumes[q]).abs() < 1e-10,
                "2D phase {q} volume drift: {} vs {}",
                d1.phase_volumes[q],
                d0.phase_volumes[q]
            );
        }
    }

    #[test]
    fn test_2d_buoyancy_coupled_shared_tvd_turbidity_current() {
        let nx = 32;
        let nz = 12;
        let dx = 10.0;
        let zb: Vec<f64> = (0..nx).map(|i| -6.0 - 0.15 * i as f64).collect();
        let eta0 = vec![0.0; nx];
        let rho = vec![1025.0, 2650.0, 2650.0];
        let w_slip = vec![0.0, -0.002, -0.010];
        let kv_diff = vec![0.0, 1e-3, 4e-4, 1e-3, 0.0, 6e-4, 4e-4, 6e-4, 0.0];
        let kh_diff = vec![0.0, 0.15, 0.08, 0.15, 0.0, 0.10, 0.08, 0.10, 0.0];

        let mut sim = MultiPhaseAle2D::new(
            nx,
            nz,
            dx,
            zb,
            eta0,
            rho,
            w_slip,
            kv_diff,
            kh_diff,
            vec![1e-3, 2e-3, 4e-4],
            vec![0.12, 0.15, 0.08],
        );
        sim.use_tvd = true;

        // Dense sediment lock on shallow left shelf
        for i in 0..nx / 4 {
            for k in 0..nz {
                let i0 = sim.idx(0, i, k);
                let i1 = sim.idx(1, i, k);
                let i2 = sim.idx(2, i, k);
                sim.alpha[i0] = 0.85;
                sim.alpha[i1] = 0.10;
                sim.alpha[i2] = 0.05;
            }
        }
        let d0 = sim.diagnostics();
        let (_pe0, rpe0, ape0) = sim.potential_energy_diagnostics(9.81);
        assert!(ape0 > 0.0, "Initial lock-exchange must have positive APE");

        let mut u_v = vec![0.0; (nx + 1) * nz];
        let dt = 0.5;
        for _ in 0..40 {
            sim.step_buoyancy_coupled(
                &mut u_v,
                dt,
                9.81,
                1025.0,
                0.05,
                MultiphaseFluxMode::BracketCocycle,
            );
        }

        let d1 = sim.diagnostics();
        let (_pe1, rpe1, _ape1) = sim.potential_energy_diagnostics(9.81);
        assert!(d1.max_pou_error < 1e-13, "Shared-TVD PoU error: {}", d1.max_pou_error);
        assert!(d1.min_alpha >= -1e-13, "Shared-TVD positivity: {}", d1.min_alpha);
        assert!(d1.max_alpha <= 1.0 + 1e-13, "Shared-TVD packing: {}", d1.max_alpha);
        assert!(rpe1.is_finite() && rpe0.is_finite());
        for q in 0..3 {
            assert!(
                (d1.phase_volumes[q] - d0.phase_volumes[q]).abs() < 1e-10,
                "Buoyancy-coupled phase {q} volume drift"
            );
        }
    }

    #[test]
    fn test_2d_resting_stratified_fluid_hpge_consistency() {
        // Verify Haney (1991) hydrostatic consistency over sloping bottom zb = -6 - 0.02*x:
        // For linear stratification alpha_1(z) = a + b*z (rho'(z) linear in z),
        // the metric-corrected sigma pressure gradient must yield |u| < 1e-13!
        let nx = 24;
        let nz = 12;
        let dx = 10.0;
        let zb: Vec<f64> = (0..nx).map(|i| -6.0 - 0.20 * i as f64).collect();
        let eta0 = vec![0.0; nx];
        let rho = vec![1025.0, 2650.0];
        let mut sim = MultiPhaseAle2D::new(
            nx,
            nz,
            dx,
            zb.clone(),
            eta0,
            rho,
            vec![0.0, 0.0],
            vec![0.0; 4],
            vec![0.0; 4],
            vec![0.0; 2],
            vec![0.0; 2],
        );
        for i in 0..nx {
            let mut z_bot = zb[i];
            for k in 0..nz {
                let hk = sim.h[i * nz + k];
                let z_mid = z_bot + 0.5 * hk;
                z_bot += hk;
                let a1 = 0.02 + 0.005 * (-z_mid); // linear in z, independent of x
                let i0 = sim.idx(0, i, k);
                let i1 = sim.idx(1, i, k);
                sim.alpha[i0] = 1.0 - a1;
                sim.alpha[i1] = a1;
            }
        }
        let mut u_v = vec![0.0; (nx + 1) * nz];
        for _ in 0..10 {
            sim.step_buoyancy_coupled(
                &mut u_v,
                0.5,
                9.81,
                1025.0,
                0.0,
                MultiphaseFluxMode::BracketCocycle,
            );
        }
        let max_u = u_v.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        assert!(
            max_u < 1e-13,
            "Resting linear stratification over sloping bottom generated spurious HPGE u = {max_u}"
        );
    }

    #[test]
    fn test_eliminated_water_baseline_negative_water_vs_cocycle() {
        // High-concentration hindered settling into a dense benthic lutocline:
        // EliminatedWaterBaseline preserves PoU == 1 but drives carrier water alpha_0 < 0!
        // BracketCocycle preserves BOTH PoU == 1 AND 0 <= alpha_q <= 1.
        let nz = 20;
        let z0: Vec<f64> = (0..=nz).map(|k| -10.0 + 10.0 * (k as f64 / nz as f64)).collect();
        let rho = vec![1025.0, 2650.0, 2650.0];
        let w_slip = vec![0.0, -0.005, -0.020];
        let k_diff = vec![0.0, 5e-4, 5e-4, 5e-4, 0.0, 5e-4, 5e-4, 5e-4, 0.0];
        let k_indep = vec![5e-4, 5e-4, 5e-4];
        let mut col_c = MultiPhaseAleColumn::new(
            z0.clone(),
            3,
            rho.clone(),
            w_slip.clone(),
            k_diff.clone(),
            k_indep.clone(),
        );
        let mut col_e = MultiPhaseAleColumn::new(z0.clone(), 3, rho, w_slip, k_diff, k_indep);
        for k in 0..nz {
            col_c.set_alpha(0, k, 0.50);
            col_c.set_alpha(1, k, 0.25);
            col_c.set_alpha(2, k, 0.25);
            col_e.set_alpha(0, k, 0.50);
            col_e.set_alpha(1, k, 0.25);
            col_e.set_alpha(2, k, 0.25);
        }
        let w_v = vec![0.0; nz + 1];
        for _ in 0..100 {
            col_c.step(&z0, &w_v, 2.0, MultiphaseFluxMode::BracketCocycle);
            col_e.step(&z0, &w_v, 2.0, MultiphaseFluxMode::EliminatedWaterBaseline);
        }
        let dc = col_c.diagnostics();
        let de = col_e.diagnostics();
        assert!(dc.max_pou_error < 1e-14);
        assert!(dc.min_alpha >= 0.0 && dc.max_alpha <= 1.0 + 1e-15);
        assert!(de.max_pou_error < 1e-14); // PoU holds by algebra
        assert!(
            de.min_alpha < -0.1,
            "Expected EliminatedWaterBaseline negative carrier water, got {}",
            de.min_alpha
        );
    }

    #[test]
    fn test_ssp_rk2_moving_mesh_gcl_and_pou() {
        let nz = 16;
        let z0: Vec<f64> = (0..=nz).map(|k| -10.0 + 10.0 * (k as f64 / nz as f64)).collect();
        let mut col = MultiPhaseAleColumn::new(
            z0.clone(),
            3,
            vec![1025.0, 2650.0, 2650.0],
            vec![0.0, 0.0, 0.0],
            vec![0.0; 9],
            vec![0.0; 3],
        );
        col.ssp_rk2 = true;
        for k in 0..nz {
            col.set_alpha(0, k, 0.6);
            col.set_alpha(1, k, 0.25);
            col.set_alpha(2, k, 0.15);
        }
        let dt = 0.05;
        let w_v = vec![0.0; nz + 1];
        for step in 1..=50 {
            let t = step as f64 * dt;
            let z_new: Vec<f64> = (0..=nz)
                .map(|k| {
                    let s = k as f64 / nz as f64;
                    -10.0 + 10.0 * s + 0.5 * (2.0 * std::f64::consts::PI * t).sin() * (std::f64::consts::PI * s).sin()
                })
                .collect();
            col.step(&z_new, &w_v, dt, MultiphaseFluxMode::BracketCocycle);
        }
        let d = col.diagnostics();
        assert!(d.max_pou_error < 1e-14, "SSP-RK2 moving-mesh PoU error: {}", d.max_pou_error);
        for k in 0..nz {
            assert!((col.alpha_at(0, k) - 0.6).abs() < 1e-14);
            assert!((col.alpha_at(1, k) - 0.25).abs() < 1e-14);
            assert!((col.alpha_at(2, k) - 0.15).abs() < 1e-14);
        }
    }
}
