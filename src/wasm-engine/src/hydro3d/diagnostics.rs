//! 3D column profiling, zero-copy f32 slice/volume packing, and global conservation/RPE/APE telemetry.

use crate::config::ScenarioConfig;
use crate::csr3d::BulkFloat;
use crate::grid::Grid;
use crate::rpe_ape::compute_3d_pe_rpe_ape_with_bg;
use super::{Core3D, Hydro3DColumnProfile, Hydro3DTelemetry};
use super::numerics::CP_SEAWATER;

impl<B: BulkFloat> Core3D<B> {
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
            compute_3d_pe_rpe_ape_with_bg(
                &self.csr,
                &self.rho_prime,
                self.rho_ref,
                Some(&self.bg_profile),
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
    pub fn pack_volume_f32(&self, prop_id: u32, grid: &Grid, h: &[f64], eta: &[f64], dst: &mut Vec<f32>) -> bool {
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
                                let zk = if self.bg_profile.enabled {
                                    let kb = self.csr.col_k_bot[it] as usize;
                                    let mut dz_t = vec![0.0_f64; nz];
                                    let mut zm_t = vec![0.0_f64; nz];
                                    self.csr.column_dz_and_z((h[it] - eta[it]).max(1.0e-4), 0.0, nz, kb, &mut dz_t, &mut zm_t);
                                    zm_t[k_loc]
                                } else {
                                    0.0
                                };
                                self.bg_profile.eval_t(zk) + self.temp[off + k_loc].to_f64()
                            } else {
                                0.0
                            }
                        }
                        5 => {
                            if self.baroclinic_enabled {
                                let zk = if self.bg_profile.enabled {
                                    let kb = self.csr.col_k_bot[it] as usize;
                                    let mut dz_t = vec![0.0_f64; nz];
                                    let mut zm_t = vec![0.0_f64; nz];
                                    self.csr.column_dz_and_z((h[it] - eta[it]).max(1.0e-4), 0.0, nz, kb, &mut dz_t, &mut zm_t);
                                    zm_t[k_loc]
                                } else {
                                    0.0
                                };
                                self.bg_profile.eval_s(zk) + self.salt[off + k_loc].to_f64()
                            } else {
                                0.0
                            }
                        }
                        6 => {
                            if self.baroclinic_enabled {
                                let zk = if self.bg_profile.enabled {
                                    let kb = self.csr.col_k_bot[it] as usize;
                                    let mut dz_t = vec![0.0_f64; nz];
                                    let mut zm_t = vec![0.0_f64; nz];
                                    self.csr.column_dz_and_z((h[it] - eta[it]).max(1.0e-4), 0.0, nz, kb, &mut dz_t, &mut zm_t);
                                    zm_t[k_loc]
                                } else {
                                    0.0
                                };
                                self.bg_profile.eval_rho(zk) + self.rho_prime[off + k_loc].to_f64()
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
