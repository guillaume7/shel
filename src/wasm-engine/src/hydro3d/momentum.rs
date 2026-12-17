//! 3D Beckers n-th order SSP-RK3 horizontal momentum advection/diffusion & rigid-lid divergence projection.

use crate::csr3d::{BulkFloat, CsrGrid3D};
use crate::grid::Grid;
use super::Core3D;
use super::numerics::beckers_face_reconstruct;

impl<B: BulkFloat> Core3D<B> {
    /// Unified Beckers Vandermonde n-th order (`n = 1, 2, 3, 5`) + unsplit 3D Shu-Osher SSP-RK3
    /// horizontal & vertical momentum advection plus optional horizontal Laplacian viscosity.
    ///
    /// Uses exact divergence-free 2-point symmetric advecting face velocities on U/V control volumes
    /// paired with unlimited odd-order (`U3` / `U5`) advected momentum reconstruction so frontal jets
    /// are never clipped while `2*dx` grid noise receives intrinsic scale-selective hyper-dissipation.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn step_horizontal_momentum_3d(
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
        let use_tvd_mom = self.nh_enabled && self.csr.has_variable_nz();

        let compute_stage = |u_in: &[B],
                             v_in: &[B],
                             u_out: &mut [B],
                             v_out: &mut [B],
                             csr: &CsrGrid3D,
                             w: &[B],
                             dz_buf: &mut [f64],
                             zm_buf: &mut [f64]| {
            let has_u = |jj: isize, ii: isize, k_top: usize| -> bool {
                if jj < 0 || jj >= ny as isize {
                    return false;
                }
                let i_idx = if periodic_ew {
                    ii.rem_euclid(nx as isize) as usize
                } else {
                    if ii < 0 || ii > nx as isize {
                        return false;
                    }
                    ii as usize
                };
                (csr.u_col_nz[grid.idx_u(jj as usize, i_idx)] as usize) > k_top
            };
            let has_v = |jj: isize, ii: isize, k_top: usize| -> bool {
                if jj < 0 || jj > ny as isize {
                    return false;
                }
                let i_idx = if periodic_ew {
                    ii.rem_euclid(nx as isize) as usize
                } else {
                    if ii < 0 || ii >= nx as isize {
                        return false;
                    }
                    ii as usize
                };
                (csr.v_col_nz[grid.idx_v(jj as usize, i_idx)] as usize) > k_top
            };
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
                            // with strict zero-flux across Cartesian stair-step bedrock faces.
                            let u_w = if has_u(ji, ii - 1, k_top) { 0.5 * (uw + uc) } else { 0.0 };
                            let u_e = if has_u(ji, ii + 1, k_top) { 0.5 * (uc + ue) } else { 0.0 };
                            let v_s = 0.5
                                * (sample_v(v_in, ji, ii - 1, k_top, 0.0)
                                    + sample_v(v_in, ji, ii, k_top, 0.0));
                            let v_n = 0.5
                                * (sample_v(v_in, ji + 1, ii - 1, k_top, 0.0)
                                    + sample_v(v_in, ji + 1, ii, k_top, 0.0));

                            let phi_w = beckers_face_reconstruct(uwww, uww, uw, uc, ue, uee, u_w, ord, use_tvd_mom);
                            let phi_e = beckers_face_reconstruct(uww, uw, uc, ue, uee, ueee, u_e, ord, use_tvd_mom);
                            let phi_s = beckers_face_reconstruct(usss, uss, us, uc, un, unn, v_s, ord, use_tvd_mom);
                            let phi_n = beckers_face_reconstruct(uss, us, uc, un, unn, unnn, v_n, ord, use_tvd_mom);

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
                                let phi_lo = beckers_face_reconstruct(u_km3, u_km2, u_km1, uc, u_kp1, u_kp2, w_lo, ord, use_tvd_mom);
                                tend += w_lo * (phi_lo - uc) / dzk;
                            }
                            if k + 1 < nz {
                                let w_hi = 0.5
                                    * (sample_w_col(it_l, k, nz) + sample_w_col(it_r, k, nz));
                                let phi_hi = beckers_face_reconstruct(u_km2, u_km1, uc, u_kp1, u_kp2, u_kp3, w_hi, ord, use_tvd_mom);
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
                            let v_s = if has_v(ji - 1, ii, k_top) { 0.5 * (vs + vc) } else { 0.0 };
                            let v_n = if has_v(ji + 1, ii, k_top) { 0.5 * (vc + vn) } else { 0.0 };

                            let phi_w = beckers_face_reconstruct(vwww, vww, vw, vc, ve, vee, u_w, ord, use_tvd_mom);
                            let phi_e = beckers_face_reconstruct(vww, vw, vc, ve, vee, veee, u_e, ord, use_tvd_mom);
                            let phi_s = beckers_face_reconstruct(vsss, vss, vs, vc, vn, vnn, v_s, ord, use_tvd_mom);
                            let phi_n = beckers_face_reconstruct(vss, vs, vc, vn, vnn, vnnn, v_n, ord, use_tvd_mom);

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
                                let phi_lo = beckers_face_reconstruct(v_km3, v_km2, v_km1, vc, v_kp1, v_kp2, w_lo, ord, use_tvd_mom);
                                tend += w_lo * (phi_lo - vc) / dzk;
                            }
                            if k + 1 < nz {
                                let w_hi = 0.5
                                    * (sample_w_col(it_s, k, nz) + sample_w_col(it_n, k, nz));
                                let phi_hi = beckers_face_reconstruct(v_km2, v_km1, vc, v_kp1, v_kp2, v_kp3, w_hi, ord, use_tvd_mom);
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
    pub(super) fn project_rigid_lid_divergence(&mut self, eta: &[f64], h: &[f64], grid: &Grid, periodic_ew: bool) {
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
}
