//! 3D conservative Beckers SSP-RK3 scalar advection–diffusion & baroclinic (T, S, rho') update.

use crate::config::{Baroclinic3DConfig, ScenarioConfig, Stage2Config};
use crate::csr3d::{BulkFloat, CsrGrid3D};
use crate::grid::Grid;
use super::Core3D;
use super::numerics::{beckers_face_reconstruct, eos_density_anomaly_kg_m3, solve_vertical_diffusion_column_f64, CP_SEAWATER};

impl<B: BulkFloat> Core3D<B> {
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
        bg_off: &[f64],
        sr_enabled: bool,
        sr_seed_base: u64,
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

        let store_val = |v: f64, idx: usize, stage_tag: u64| -> B {
            if sr_enabled {
                let seed = sr_seed_base
                    ^ (idx as u64).wrapping_mul(0x517cc1b727220a95)
                    ^ stage_tag;
                B::from_f64_sr(v, seed)
            } else {
                B::from_f64(v)
            }
        };

        let eval_stage = |src: &[B], dst: &mut [B], dz_buf: &mut [f64], zm_buf: &mut [f64], stage_tag: u64| {
            let read_c = |idx_m: usize| -> f64 {
                src[idx_m].to_f64() + if bg_off.is_empty() { 0.0 } else { bg_off[idx_m] }
            };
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
                    read_c((csr.col_offset[idx] as usize) + (n2 - 1 - k_top))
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
                        let c_c = read_c(off + k);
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
                            let c_km1 = if k > 0 { read_c(off + k - 1) } else { c_c };
                            let c_km2 = if k > 1 { read_c(off + k - 2) } else { c_km1 };
                            let c_km3 = if k > 2 { read_c(off + k - 3) } else { c_km2 };
                            let c_kp1 = if k + 1 < nz { read_c(off + k + 1) } else { c_c };
                            let c_kp2 = if k + 2 < nz { read_c(off + k + 2) } else { c_kp1 };
                            let c_kp3 = if k + 3 < nz { read_c(off + k + 3) } else { c_kp2 };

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

                        let bg_k = if bg_off.is_empty() { 0.0 } else { bg_off[off + k] };
                        dst[off + k] = store_val(c_c + dt * tend - bg_k, off + k, stage_tag);
                    }
                }
            }
        };

        // Stage 1: c^(1) = c^n + dt * L(c^n)
        eval_stage(field, scratch_out, col_dz, col_zm, 0x101);
        if ord == 1 {
            field[..total_t].copy_from_slice(&scratch_out[..total_t]);
            return;
        }
        // Unsplit 3-stage Shu-Osher SSP-RK3
        let mut stage_tmp = vec![B::ZERO; total_t];
        // Stage 2: c^(2) = 3/4 c^n + 1/4 (c^(1) + dt * L(c^(1)))
        eval_stage(&scratch_out[..total_t], &mut stage_tmp, col_dz, col_zm, 0x202);
        for m in 0..total_t {
            scratch_out[m] = store_val(0.75 * field[m].to_f64() + 0.25 * stage_tmp[m].to_f64(), m, 0x203);
        }
        // Stage 3: c^(n+1) = 1/3 c^n + 2/3 (c^(2) + dt * L(c^(2)))
        eval_stage(&scratch_out[..total_t], &mut stage_tmp, col_dz, col_zm, 0x303);
        for m in 0..total_t {
            field[m] = store_val((1.0 / 3.0) * field[m].to_f64() + (2.0 / 3.0) * stage_tmp[m].to_f64(), m, 0x304);
        }
    }

    /// Advance 3D `temp` and `salt` via conservative Beckers n-th order 3D advection & horizontal diffusion,
    /// Jerlov Type I solar shortwave penetration, vertical `f64` Thomas implicit diffusion & surface
    /// heat flux; then refresh `rho'`.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn step_baroclinic_ts(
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
        self.sr_step_counter = self.sr_step_counter.wrapping_add(1);
        let sr_step_seed = self.sr_step_counter.wrapping_mul(0x9e3779b97f4a7c15);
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
            let (bg_t_off, bg_s_off) = if self.bg_profile.enabled {
                let mut bt = vec![0.0_f64; self.csr.total_t_cells];
                let mut bs = vec![0.0_f64; self.csr.total_t_cells];
                for j in 0..ny {
                    for i in 0..nx {
                        let it = grid.idx_t(j, i);
                        let nz = self.csr.col_nz[it] as usize;
                        if nz == 0 {
                            continue;
                        }
                        let off = self.csr.col_offset[it] as usize;
                        let kb = self.csr.col_k_bot[it] as usize;
                        let h0 = (h[it] - eta[it]).max(1.0e-4);
                        self.csr.column_dz_and_z(
                            h0,
                            0.0,
                            nz,
                            kb,
                            &mut self.scratch.dz,
                            &mut self.scratch.z_mid,
                        );
                        for k in 0..nz {
                            let zk0 = self.scratch.z_mid[k];
                            bt[off + k] = self.bg_profile.eval_t(zk0);
                            bs[off + k] = self.bg_profile.eval_s(zk0);
                        }
                    }
                }
                (bt, bs)
            } else {
                (Vec::new(), Vec::new())
            };
            let temp_has_anomaly =
                self.bg_profile.enabled || self.temp.iter().any(|v| v.to_f64().abs() > 1.0e-12);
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
                    &bg_t_off,
                    self.sr_enabled,
                    sr_step_seed ^ 0x1111_2222_3333_4444,
                );
            }
            let salt_has_anomaly =
                self.bg_profile.enabled || self.salt.iter().any(|v| v.to_f64().abs() > 1.0e-12);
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
                    &bg_s_off,
                    self.sr_enabled,
                    sr_step_seed ^ 0x5555_6666_7777_8888,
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
                if self.bg_profile.enabled {
                    let h0 = (h[it] - eta[it]).max(1.0e-4);
                    self.csr.column_dz_and_z(
                        h0,
                        0.0,
                        nz,
                        kb,
                        &mut self.scratch.dz_nb,
                        &mut self.scratch.z_mid_l,
                    );
                }
                self.csr.column_dz_and_z(
                    h[it],
                    eta[it],
                    nz,
                    kb,
                    &mut self.scratch.dz,
                    &mut self.scratch.z_mid,
                );

                for k in 0..nz {
                    let zk0 = if self.bg_profile.enabled { self.scratch.z_mid_l[k] } else { 0.0 };
                    self.scratch.col_a[k] = self.bg_profile.eval_t(zk0) + self.temp[off + k].to_f64();
                    self.scratch.col_b[k] = self.bg_profile.eval_s(zk0) + self.salt[off + k].to_f64();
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
                    let zk = self.scratch.z_mid[k];
                    let mut tk = self.scratch.col_a[k];
                    let mut sk = self.scratch.col_b[k].max(0.0);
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
                        let z_norm = (zk / h_ref_strat).clamp(-1.0, 0.0);
                        let t_bg = bc.initial_temp_c + bc.temp_strat_delta_c * (z_norm + 0.5);
                        let s_bg = (bc.initial_salt_psu - bc.salt_strat_delta_psu * (z_norm + 0.5)).max(0.0);
                        tk = strat_sponge_lam * t_bg + (1.0 - strat_sponge_lam) * tk;
                        sk = strat_sponge_lam * s_bg + (1.0 - strat_sponge_lam) * sk;
                    }
                    let rp = eos_density_anomaly_kg_m3(tk, sk, self.rho_ref, &bc.eos);
                    let zk0 = if self.bg_profile.enabled { self.scratch.z_mid_l[k] } else { 0.0 };
                    let t_store = tk - self.bg_profile.eval_t(zk0);
                    let s_store = sk - self.bg_profile.eval_s(zk0);
                    let r_store = rp - self.bg_profile.eval_rho(zk0);
                    if self.sr_enabled {
                        let cell_seed = sr_step_seed ^ ((off + k) as u64).wrapping_mul(0x517cc1b727220a95);
                        self.temp[off + k] = B::from_f64_sr(t_store, cell_seed ^ 0xa0a0);
                        self.salt[off + k] = B::from_f64_sr(s_store, cell_seed ^ 0xb1b1);
                        self.rho_prime[off + k] = B::from_f64_sr(r_store, cell_seed ^ 0xc2c2);
                    } else {
                        self.temp[off + k] = B::from_f64(t_store);
                        self.salt[off + k] = B::from_f64(s_store);
                        self.rho_prime[off + k] = B::from_f64(r_store);
                    }
                }
            }
        }
    }
}
