//! Full non-hydrostatic 3D/2DV prognostic vertical momentum (w*) & Line-PCG 3D Poisson pressure projection.

use crate::csr3d::{BulkFloat, CsrGrid3D};
use crate::grid::Grid;
use super::{Core3D, NhCellStencil};
use super::numerics::{beckers_face_reconstruct, thomas_solve_spd};

impl<B: BulkFloat> Core3D<B> {
    /// Full Non-Hydrostatic Step 2c-NH: Advance prognostic vertical momentum `w*` on staggered
    /// vertical faces `k + 1/2` (`k = 0..nz-1`, rigid lid `w_{nz-1/2} = 0`, seabed `w_{-1/2} = 0`)
    /// using Beckers n-th order (`U1/MC/U3/U5`) unsplit 3D Shu-Osher SSP-RK3 advection,
    /// horizontal Laplacian viscosity, and SPD 1D implicit Thomas vertical viscosity.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn step_vertical_momentum_3d(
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
            let use_tvd_w = self.csr.has_variable_nz();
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
                                    wwww, www, ww, wc, we, wee, u_w, ord, use_tvd_w,
                                );
                                let phi_e = beckers_face_reconstruct(
                                    www, ww, wc, we, wee, weee, u_e, ord, use_tvd_w,
                                );
                                let phi_s = beckers_face_reconstruct(
                                    wsss, wss, ws, wc, wn, wnn, v_s, ord, use_tvd_w,
                                );
                                let phi_n = beckers_face_reconstruct(
                                    wss, ws, wc, wn, wnn, wnnn, v_n, ord, use_tvd_w,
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
                                    wm3, wm2, wm1, wc, wp1, wp2, w_bot_adv, ord, use_tvd_w,
                                );
                                let phi_t = beckers_face_reconstruct(
                                    wm2, wm1, wc, wp1, wp2, wp3, w_top_adv, ord, use_tvd_w,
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
    pub(super) fn project_non_hydrostatic_3d(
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
}
