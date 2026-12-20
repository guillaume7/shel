//! Vector-invariant covariant Spherical Shallow-Water Equations solver on the
//! Equiangular Gnomonic Cubed-Sphere with exact 12-edge mass flux conservation
//! and 3-stage SSP-RK3 time integration.

use crate::planetary::grid::{CubedSphereGrid, NG, NUM_PANELS};

/// Parameters controlling planetary forcing and dissipation inside the RHS.
#[derive(Debug, Clone)]
pub struct PlanetaryForcing {
    pub gravity: f64,
    pub mean_depth_m: f64,
    pub rayleigh_drag_s1: f64,
    pub quadratic_drag_cd: f64,
    pub hyperdiff_coeff: f64,
    pub rad_relax_tau_s: f64,
    pub enable_m2_tides: bool,
    pub tidal_ramp_s: f64,
}

/// Reusable scratch buffers for zero-allocation SSP-RK3 steps.
#[derive(Debug, Clone)]
pub struct PlanetaryWorkspace {
    pub h0: Vec<f64>,
    pub u1_0: Vec<f64>,
    pub u2_0: Vec<f64>,
    pub q0: Vec<f64>,

    pub h1: Vec<f64>,
    pub u1_1: Vec<f64>,
    pub u2_1: Vec<f64>,
    pub q1: Vec<f64>,

    pub dh: Vec<f64>,
    pub du1: Vec<f64>,
    pub du2: Vec<f64>,
    pub dq: Vec<f64>,

    pub u_con1: Vec<f64>,
    pub u_con2: Vec<f64>,
    pub bernoulli: Vec<f64>,
    pub vort: Vec<f64>,

    pub vx: Vec<f64>,
    pub vy: Vec<f64>,
    pub vz: Vec<f64>,

    /// Mass fluxes across `xi`-faces (`6 * (nc+1) * nc`) and `eta`-faces (`6 * nc * (nc+1)`).
    pub fx_h: Vec<f64>,
    pub fy_h: Vec<f64>,
    /// Tracer fluxes across `xi`-faces and `eta`-faces.
    pub fx_q: Vec<f64>,
    pub fy_q: Vec<f64>,
}

impl PlanetaryWorkspace {
    pub fn new(grid: &CubedSphereGrid) -> Self {
        let n = grid.total_padded;
        let nx = NUM_PANELS * (grid.nc + 1) * grid.nc;
        let ny = NUM_PANELS * grid.nc * (grid.nc + 1);
        Self {
            h0: vec![0.0; n],
            u1_0: vec![0.0; n],
            u2_0: vec![0.0; n],
            q0: vec![0.0; n],
            h1: vec![0.0; n],
            u1_1: vec![0.0; n],
            u2_1: vec![0.0; n],
            q1: vec![0.0; n],
            dh: vec![0.0; n],
            du1: vec![0.0; n],
            du2: vec![0.0; n],
            dq: vec![0.0; n],
            u_con1: vec![0.0; n],
            u_con2: vec![0.0; n],
            bernoulli: vec![0.0; n],
            vort: vec![0.0; n],
            vx: vec![0.0; n],
            vy: vec![0.0; n],
            vz: vec![0.0; n],
            fx_h: vec![0.0; nx],
            fy_h: vec![0.0; ny],
            fx_q: vec![0.0; nx],
            fy_q: vec![0.0; ny],
        }
    }

    pub fn heap_bytes(&self) -> usize {
        let f64_caps = self.h0.capacity()
            + self.u1_0.capacity()
            + self.u2_0.capacity()
            + self.q0.capacity()
            + self.h1.capacity()
            + self.u1_1.capacity()
            + self.u2_1.capacity()
            + self.q1.capacity()
            + self.dh.capacity()
            + self.du1.capacity()
            + self.du2.capacity()
            + self.dq.capacity()
            + self.u_con1.capacity()
            + self.u_con2.capacity()
            + self.bernoulli.capacity()
            + self.vort.capacity()
            + self.vx.capacity()
            + self.vy.capacity()
            + self.vz.capacity()
            + self.fx_h.capacity()
            + self.fy_h.capacity()
            + self.fx_q.capacity()
            + self.fy_q.capacity();
        f64_caps * std::mem::size_of::<f64>()
    }
}

/// Exact astronomical $M_2$ lunar equilibrium tidal geopotential [m^2/s^2]:
/// $\Phi_{M_2}(\lambda, \phi, t) = -g (1 + k_2 - h_2) A_{M_2} \cos^2\phi \cos(2\lambda - \omega_{M_2} t)$.
#[inline]
pub fn m2_tidal_potential(lon: f64, lat: f64, time: f64, gravity: f64, ramp_s: f64) -> f64 {
    const OMEGA_M2: f64 = 1.405_189e-4; // rad/s (12.4206 h)
    const AMP_M2_EFF: f64 = 0.242_334 * 0.69; // Love-number effective equilibrium tide ~0.1672 m
    let ramp = if ramp_s > 0.0 {
        (time / ramp_s).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let clat = lat.cos();
    -gravity * AMP_M2_EFF * ramp * clat * clat * (2.0 * lon - OMEGA_M2 * time).cos()
}

/// Evaluate exact right-hand side `(dh, du1, du2, dq)` at time `t`.
#[allow(clippy::too_many_arguments)]
pub fn evaluate_rhs(
    grid: &CubedSphereGrid,
    forcing: &PlanetaryForcing,
    mask: &[u8],
    hs: &[f64],
    h_eq: &[f64],
    h: &mut [f64],
    u1: &mut [f64],
    u2: &mut [f64],
    q: &mut [f64],
    sim_time: f64,
    ws: &mut PlanetaryWorkspace,
) {
    let nc = grid.nc;
    let ns = grid.ns;
    let inv_dxi = 1.0 / grid.dxi;
    let inv_12dxi = 1.0 / (12.0 * grid.dxi);
    let inv_2dxi = 0.5 / grid.dxi;
    let g = forcing.gravity;

    // 1. Zero out any land interior cells before halo exchange
    for p in 0..NUM_PANELS {
        let base = p * ns * ns;
        for j in 0..nc {
            let row = base + (j + NG) * ns + NG;
            for i in 0..nc {
                let idx = row + i;
                if mask[idx] == 0 {
                    u1[idx] = 0.0;
                    u2[idx] = 0.0;
                }
            }
        }
    }

    // 2. Exchange 6-face ghost halos for h, (u1, u2), and passive tracer q
    grid.exchange_scalar_halo(h);
    grid.exchange_scalar_halo(q);
    grid.exchange_vector_halo(u1, u2, &mut ws.vx, &mut ws.vy, &mut ws.vz);

    // Zero velocity on ghost land cells too
    for idx in 0..grid.total_padded {
        if mask[idx] == 0 {
            u1[idx] = 0.0;
            u2[idx] = 0.0;
        }
    }

    // 3. Compute contravariant velocities (u^1, u^2) and Bernoulli head E on all padded cells
    let use_tides = forcing.enable_m2_tides;
    for idx in 0..grid.total_padded {
        let c1 = u1[idx];
        let c2 = u2[idx];
        let (uc1, uc2) = grid.cov_to_con(idx, c1, c2);
        ws.u_con1[idx] = uc1;
        ws.u_con2[idx] = uc2;
        if mask[idx] != 0 {
            let ke = 0.5 * (c1 * uc1 + c2 * uc2);
            let phi_tide = if use_tides {
                m2_tidal_potential(
                    grid.lon[idx],
                    grid.lat[idx],
                    sim_time,
                    g,
                    forcing.tidal_ramp_s,
                )
            } else {
                0.0
            };
            ws.bernoulli[idx] = g * (h[idx] + hs[idx]) + phi_tide + ke;
        } else {
            ws.bernoulli[idx] = 0.0;
        }
    }

    // 4. Compute conservative mass fluxes & upwind/TVD tracer fluxes across xi-faces and eta-faces
    //    Well-balanced 4th-order central flux + 4th-order hyperdiffusive wave dissipation in open ocean;
    //    2nd-order + Rusanov near coastlines; exact zero flux across ocean-land faces.
    let wave_diss_4 = 0.10; // Gentle 4th-order wave-speed dissipation killing 2*dxi checkerboard modes
    let coast_diss_2 = 0.35;

    for p in 0..NUM_PANELS {
        let base = p * ns * ns;
        // xi-faces (i_face = 0..=nc, separating cell L = ii-1 and cell R = ii where ii = i_face + NG)
        for j in 0..nc {
            let row = base + (j + NG) * ns;
            for i_face in 0..=nc {
                let ii = i_face + NG;
                let idx_r = row + ii;
                let idx_l = idx_r - 1;
                let fidx = grid.xface_idx(p, i_face, j);

                if mask[idx_l] == 0 || mask[idx_r] == 0 {
                    ws.fx_h[fidx] = 0.0;
                    ws.fx_q[fidx] = 0.0;
                    continue;
                }

                let idx_ll = idx_l - 1;
                let idx_rr = idx_r + 1;
                let fl = grid.sqrt_g[idx_l] * h[idx_l] * ws.u_con1[idx_l];
                let fr = grid.sqrt_g[idx_r] * h[idx_r] * ws.u_con1[idx_r];

                let h_face = 0.5 * (h[idx_l] + h[idx_r]).max(1.0);
                let u_face = 0.5 * (ws.u_con1[idx_l] + ws.u_con1[idx_r]);
                let c_face = (g * h_face * grid.g_inv11_xface[fidx]).sqrt();
                let lam = u_face.abs() + c_face;
                let sg_f = grid.sqrt_g_xface[fidx];

                let f_mass = if mask[idx_ll] != 0 && mask[idx_rr] != 0 {
                    let fll = grid.sqrt_g[idx_ll] * h[idx_ll] * ws.u_con1[idx_ll];
                    let frr = grid.sqrt_g[idx_rr] * h[idx_rr] * ws.u_con1[idx_rr];
                    let f_cent = (7.0 * (fl + fr) - (fll + frr)) / 12.0;
                    let hh_ll = h[idx_ll] + hs[idx_ll];
                    let hh_l = h[idx_l] + hs[idx_l];
                    let hh_r = h[idx_r] + hs[idx_r];
                    let hh_rr = h[idx_rr] + hs[idx_rr];
                    let d3_hh = hh_rr - 3.0 * hh_r + 3.0 * hh_l - hh_ll;
                    f_cent + (wave_diss_4 / 12.0) * lam * sg_f * d3_hh
                } else {
                    let f_cent = 0.5 * (fl + fr);
                    let d1_hh = (h[idx_r] + hs[idx_r]) - (h[idx_l] + hs[idx_l]);
                    f_cent - 0.5 * coast_diss_2 * lam * sg_f * d1_hh
                };

                ws.fx_h[fidx] = f_mass;
                let q_up = if f_mass >= 0.0 { q[idx_l] } else { q[idx_r] };
                ws.fx_q[fidx] = f_mass * q_up;
            }
        }

        // eta-faces (j_face = 0..=nc, separating cell S = jj-1 and cell N = jj where jj = j_face + NG)
        for j_face in 0..=nc {
            let jj = j_face + NG;
            let row_n = base + jj * ns;
            let row_s = base + (jj - 1) * ns;
            let row_ss = base + (jj - 2) * ns;
            let row_nn = base + (jj + 1) * ns;
            for i in 0..nc {
                let ii = i + NG;
                let idx_s = row_s + ii;
                let idx_n = row_n + ii;
                let fidx = grid.yface_idx(p, i, j_face);

                if mask[idx_s] == 0 || mask[idx_n] == 0 {
                    ws.fy_h[fidx] = 0.0;
                    ws.fy_q[fidx] = 0.0;
                    continue;
                }

                let idx_ss = row_ss + ii;
                let idx_nn = row_nn + ii;
                let fs = grid.sqrt_g[idx_s] * h[idx_s] * ws.u_con2[idx_s];
                let fn_ = grid.sqrt_g[idx_n] * h[idx_n] * ws.u_con2[idx_n];

                let h_face = 0.5 * (h[idx_s] + h[idx_n]).max(1.0);
                let v_face = 0.5 * (ws.u_con2[idx_s] + ws.u_con2[idx_n]);
                let c_face = (g * h_face * grid.g_inv22_yface[fidx]).sqrt();
                let lam = v_face.abs() + c_face;
                let sg_f = grid.sqrt_g_yface[fidx];

                let f_mass = if mask[idx_ss] != 0 && mask[idx_nn] != 0 {
                    let fss = grid.sqrt_g[idx_ss] * h[idx_ss] * ws.u_con2[idx_ss];
                    let fnn = grid.sqrt_g[idx_nn] * h[idx_nn] * ws.u_con2[idx_nn];
                    let f_cent = (7.0 * (fs + fn_) - (fss + fnn)) / 12.0;
                    let hh_ss = h[idx_ss] + hs[idx_ss];
                    let hh_s = h[idx_s] + hs[idx_s];
                    let hh_n = h[idx_n] + hs[idx_n];
                    let hh_nn = h[idx_nn] + hs[idx_nn];
                    let d3_hh = hh_nn - 3.0 * hh_n + 3.0 * hh_s - hh_ss;
                    f_cent + (wave_diss_4 / 12.0) * lam * sg_f * d3_hh
                } else {
                    let f_cent = 0.5 * (fs + fn_);
                    let d1_hh = (h[idx_n] + hs[idx_n]) - (h[idx_s] + hs[idx_s]);
                    f_cent - 0.5 * coast_diss_2 * lam * sg_f * d1_hh
                };

                ws.fy_h[fidx] = f_mass;
                let q_up = if f_mass >= 0.0 { q[idx_s] } else { q[idx_n] };
                ws.fy_q[fidx] = f_mass * q_up;
            }
        }
    }

    // 5. Enforce exact telescopic mass & tracer flux matching across all 12 shared cube edges
    for pair in &grid.edge_pairs {
        let fa = get_edge_flux(grid, &ws.fx_h, &ws.fy_h, pair.panel_a, pair.edge_a, pair.idx_a);
        let fb = get_edge_flux(grid, &ws.fx_h, &ws.fy_h, pair.panel_b, pair.edge_b, pair.idx_b);
        let avg_a = 0.5 * (fa + pair.sign_b_to_a * fb);
        let avg_b = pair.sign_b_to_a * avg_a;
        set_edge_flux(grid, &mut ws.fx_h, &mut ws.fy_h, pair.panel_a, pair.edge_a, pair.idx_a, avg_a);
        set_edge_flux(grid, &mut ws.fx_h, &mut ws.fy_h, pair.panel_b, pair.edge_b, pair.idx_b, avg_b);

        let qa = get_edge_flux(grid, &ws.fx_q, &ws.fy_q, pair.panel_a, pair.edge_a, pair.idx_a);
        let qb = get_edge_flux(grid, &ws.fx_q, &ws.fy_q, pair.panel_b, pair.edge_b, pair.idx_b);
        let qavg_a = 0.5 * (qa + pair.sign_b_to_a * qb);
        let qavg_b = pair.sign_b_to_a * qavg_a;
        set_edge_flux(grid, &mut ws.fx_q, &mut ws.fy_q, pair.panel_a, pair.edge_a, pair.idx_a, qavg_a);
        set_edge_flux(grid, &mut ws.fx_q, &mut ws.fy_q, pair.panel_b, pair.edge_b, pair.idx_b, qavg_b);
    }

    // 6. Compute RHS for continuity, covariant momentum, and passive tracer on interior ocean cells
    let inv_tau_rad = if forcing.rad_relax_tau_s > 0.0 {
        1.0 / forcing.rad_relax_tau_s
    } else {
        0.0
    };
    let c_char = (g * forcing.mean_depth_m.max(1.0)).sqrt();
    let hd_rate = forcing.hyperdiff_coeff * (c_char / (grid.radius * grid.dxi)) / 16.0;
    let coast_visc = 0.08 * (c_char / (grid.radius * grid.dxi));

    for p in 0..NUM_PANELS {
        let base = p * ns * ns;
        for j in 0..nc {
            let jj = j + NG;
            let row = base + jj * ns;
            let row_m1 = base + (jj - 1) * ns;
            let row_m2 = base + (jj - 2) * ns;
            let row_p1 = base + (jj + 1) * ns;
            let row_p2 = base + (jj + 2) * ns;

            for i in 0..nc {
                let ii = i + NG;
                let idx = row + ii;
                if mask[idx] == 0 {
                    ws.dh[idx] = 0.0;
                    ws.du1[idx] = 0.0;
                    ws.du2[idx] = 0.0;
                    ws.dq[idx] = 0.0;
                    ws.vort[idx] = 0.0;
                    continue;
                }

                // Continuity: d(h)/dt = -(1/sqrt_g) * [(Fx_E - Fx_W)/dxi + (Fy_N - Fy_S)/dxi] + rad_relax
                let fx_w = ws.fx_h[grid.xface_idx(p, i, j)];
                let fx_e = ws.fx_h[grid.xface_idx(p, i + 1, j)];
                let fy_s = ws.fy_h[grid.yface_idx(p, i, j)];
                let fy_n = ws.fy_h[grid.yface_idx(p, i, j + 1)];
                let div_h = ((fx_e - fx_w) + (fy_n - fy_s)) * inv_dxi * grid.inv_sqrt_g[idx];
                let rad_h = if inv_tau_rad > 0.0 {
                    -(h[idx] - h_eq[idx]) * inv_tau_rad
                } else {
                    0.0
                };
                let dh_val = -div_h + rad_h;
                ws.dh[idx] = dh_val;

                // Passive tracer: d(hq)/dt = -div(F_q) => dq/dt = (-div(F_q) - q * dh_adv) / h
                let qx_w = ws.fx_q[grid.xface_idx(p, i, j)];
                let qx_e = ws.fx_q[grid.xface_idx(p, i + 1, j)];
                let qy_s = ws.fy_q[grid.yface_idx(p, i, j)];
                let qy_n = ws.fy_q[grid.yface_idx(p, i, j + 1)];
                let div_q = ((qx_e - qx_w) + (qy_n - qy_s)) * inv_dxi * grid.inv_sqrt_g[idx];
                let h_safe = h[idx].max(1.0);
                ws.dq[idx] = (-div_q + q[idx] * div_h) / h_safe;

                // Stencil neighbors
                let iw1 = idx - 1;
                let iw2 = idx - 2;
                let ie1 = idx + 1;
                let ie2 = idx + 2;
                let is1 = row_m1 + ii;
                let is2 = row_m2 + ii;
                let in1 = row_p1 + ii;
                let in2 = row_p2 + ii;

                let mw1 = mask[iw1] != 0;
                let mw2 = mask[iw2] != 0;
                let me1 = mask[ie1] != 0;
                let me2 = mask[ie2] != 0;
                let ms1 = mask[is1] != 0;
                let ms2 = mask[is2] != 0;
                let mn1 = mask[in1] != 0;
                let mn2 = mask[in2] != 0;

                // Relative vorticity zeta = (1/sqrt_g) * (du2/dxi - du1/deta)
                let du2_dxi = masked_deriv(
                    u2, idx, iw2, iw1, ie1, ie2, mw2, mw1, me1, me2, inv_12dxi, inv_2dxi, inv_dxi,
                );
                let du1_deta = masked_deriv(
                    u1, idx, is2, is1, in1, in2, ms2, ms1, mn1, mn2, inv_12dxi, inv_2dxi, inv_dxi,
                );
                let zeta = (du2_dxi - du1_deta) * grid.inv_sqrt_g[idx];
                ws.vort[idx] = zeta;

                // Bernoulli gradient dE/dxi, dE/deta (strictly ocean-only stencil)
                let de_dxi = masked_deriv(
                    &ws.bernoulli,
                    idx,
                    iw2,
                    iw1,
                    ie1,
                    ie2,
                    mw2,
                    mw1,
                    me1,
                    me2,
                    inv_12dxi,
                    inv_2dxi,
                    inv_dxi,
                );
                let de_deta = masked_deriv(
                    &ws.bernoulli,
                    idx,
                    is2,
                    is1,
                    in1,
                    in2,
                    ms2,
                    ms1,
                    mn1,
                    mn2,
                    inv_12dxi,
                    inv_2dxi,
                    inv_dxi,
                );

                // Drag (linear Rayleigh + optional quadratic ocean bottom drag Cd * |v| / h)
                let mut drag_rate = forcing.rayleigh_drag_s1;
                if forcing.quadratic_drag_cd > 0.0 {
                    let speed_sq = (u1[idx] * ws.u_con1[idx] + u2[idx] * ws.u_con2[idx]).max(0.0);
                    drag_rate += forcing.quadratic_drag_cd * speed_sq.sqrt() / h_safe;
                }

                // 4th-order biharmonic hyperdiffusion in open ocean; gentle 2nd-order coastal damping near land
                let hd1 = if hd_rate > 0.0 {
                    let d4x = if mw2 && mw1 && me1 && me2 {
                        u1[ie2] - 4.0 * u1[ie1] + 6.0 * u1[idx] - 4.0 * u1[iw1] + u1[iw2]
                    } else {
                        0.0
                    };
                    let d4y = if ms2 && ms1 && mn1 && mn2 {
                        u1[in2] - 4.0 * u1[in1] + 6.0 * u1[idx] - 4.0 * u1[is1] + u1[is2]
                    } else {
                        0.0
                    };
                    -hd_rate * (d4x + d4y)
                } else {
                    0.0
                };
                let hd2 = if hd_rate > 0.0 {
                    let d4x = if mw2 && mw1 && me1 && me2 {
                        u2[ie2] - 4.0 * u2[ie1] + 6.0 * u2[idx] - 4.0 * u2[iw1] + u2[iw2]
                    } else {
                        0.0
                    };
                    let d4y = if ms2 && ms1 && mn1 && mn2 {
                        u2[in2] - 4.0 * u2[in1] + 6.0 * u2[idx] - 4.0 * u2[is1] + u2[is2]
                    } else {
                        0.0
                    };
                    -hd_rate * (d4x + d4y)
                } else {
                    0.0
                };

                // Mild coastal friction if any immediate neighbor is land (prevents coastal trapping instability)
                let coastal_damp = if !(mw1 && me1 && ms1 && mn1) {
                    coast_visc
                } else {
                    0.0
                };

                let abs_vort = grid.coriolis[idx] + zeta;
                let sg = grid.sqrt_g[idx];
                ws.du1[idx] = -de_dxi + sg * ws.u_con2[idx] * abs_vort
                    - (drag_rate + coastal_damp) * u1[idx]
                    + hd1;
                ws.du2[idx] = -de_deta - sg * ws.u_con1[idx] * abs_vort
                    - (drag_rate + coastal_damp) * u2[idx]
                    + hd2;
            }
        }
    }
}

/// Ocean-only 4th-order central derivative falling back cleanly to 2nd-order / 1st-order at coastlines.
#[inline]
#[allow(clippy::too_many_arguments)]
fn masked_deriv(
    f: &[f64],
    idx: usize,
    im2: usize,
    im1: usize,
    ip1: usize,
    ip2: usize,
    mm2: bool,
    mm1: bool,
    mp1: bool,
    mp2: bool,
    inv_12dxi: f64,
    inv_2dxi: f64,
    inv_dxi: f64,
) -> f64 {
    if mm2 && mm1 && mp1 && mp2 {
        (-f[ip2] + 8.0 * f[ip1] - 8.0 * f[im1] + f[im2]) * inv_12dxi
    } else if mm1 && mp1 {
        (f[ip1] - f[im1]) * inv_2dxi
    } else if mp1 {
        (f[ip1] - f[idx]) * inv_dxi
    } else if mm1 {
        (f[idx] - f[im1]) * inv_dxi
    } else {
        0.0
    }
}

#[inline]
fn get_edge_flux(
    grid: &CubedSphereGrid,
    fx: &[f64],
    fy: &[f64],
    panel: usize,
    edge: u8,
    idx: usize,
) -> f64 {
    match edge {
        0 => fx[grid.xface_idx(panel, 0, idx)],
        1 => fx[grid.xface_idx(panel, grid.nc, idx)],
        2 => fy[grid.yface_idx(panel, idx, 0)],
        3 => fy[grid.yface_idx(panel, idx, grid.nc)],
        _ => unreachable!(),
    }
}

#[inline]
fn set_edge_flux(
    grid: &CubedSphereGrid,
    fx: &mut [f64],
    fy: &mut [f64],
    panel: usize,
    edge: u8,
    idx: usize,
    val: f64,
) {
    match edge {
        0 => fx[grid.xface_idx(panel, 0, idx)] = val,
        1 => fx[grid.xface_idx(panel, grid.nc, idx)] = val,
        2 => fy[grid.yface_idx(panel, idx, 0)] = val,
        3 => fy[grid.yface_idx(panel, idx, grid.nc)] = val,
        _ => unreachable!(),
    }
}

/// Advance `(h, u1, u2, q)` by one step `dt` using 3-stage SSP-RK3 (Shu–Osher).
#[allow(clippy::too_many_arguments)]
pub fn step_ssprk3(
    grid: &CubedSphereGrid,
    forcing: &PlanetaryForcing,
    mask: &[u8],
    hs: &[f64],
    h_eq: &[f64],
    h: &mut [f64],
    u1: &mut [f64],
    u2: &mut [f64],
    q: &mut [f64],
    sim_time: f64,
    dt: f64,
    ws: &mut PlanetaryWorkspace,
) {
    let nc = grid.nc;
    let ns = grid.ns;

    // Save U^n
    ws.h0.copy_from_slice(h);
    ws.u1_0.copy_from_slice(u1);
    ws.u2_0.copy_from_slice(u2);
    ws.q0.copy_from_slice(q);

    // Stage 1: U^(1) = U^n + dt * L(U^n, t)
    evaluate_rhs(grid, forcing, mask, hs, h_eq, h, u1, u2, q, sim_time, ws);
    for p in 0..NUM_PANELS {
        let base = p * ns * ns;
        for j in 0..nc {
            let row = base + (j + NG) * ns + NG;
            for i in 0..nc {
                let idx = row + i;
                if mask[idx] != 0 {
                    h[idx] = (ws.h0[idx] + dt * ws.dh[idx]).max(1.0);
                    u1[idx] = ws.u1_0[idx] + dt * ws.du1[idx];
                    u2[idx] = ws.u2_0[idx] + dt * ws.du2[idx];
                    q[idx] = ws.q0[idx] + dt * ws.dq[idx];
                }
            }
        }
    }

    // Stage 2: U^(2) = 3/4 U^n + 1/4 (U^(1) + dt * L(U^(1), t + dt))
    evaluate_rhs(grid, forcing, mask, hs, h_eq, h, u1, u2, q, sim_time + dt, ws);
    for p in 0..NUM_PANELS {
        let base = p * ns * ns;
        for j in 0..nc {
            let row = base + (j + NG) * ns + NG;
            for i in 0..nc {
                let idx = row + i;
                if mask[idx] != 0 {
                    h[idx] = (0.75 * ws.h0[idx] + 0.25 * (h[idx] + dt * ws.dh[idx])).max(1.0);
                    u1[idx] = 0.75 * ws.u1_0[idx] + 0.25 * (u1[idx] + dt * ws.du1[idx]);
                    u2[idx] = 0.75 * ws.u2_0[idx] + 0.25 * (u2[idx] + dt * ws.du2[idx]);
                    q[idx] = 0.75 * ws.q0[idx] + 0.25 * (q[idx] + dt * ws.dq[idx]);
                }
            }
        }
    }

    // Stage 3: U^{n+1} = 1/3 U^n + 2/3 (U^(2) + dt * L(U^(2), t + 0.5*dt))
    evaluate_rhs(
        grid,
        forcing,
        mask,
        hs,
        h_eq,
        h,
        u1,
        u2,
        q,
        sim_time + 0.5 * dt,
        ws,
    );
    let c0 = 1.0 / 3.0;
    let c1 = 2.0 / 3.0;
    for p in 0..NUM_PANELS {
        let base = p * ns * ns;
        for j in 0..nc {
            let row = base + (j + NG) * ns + NG;
            for i in 0..nc {
                let idx = row + i;
                if mask[idx] != 0 {
                    h[idx] = (c0 * ws.h0[idx] + c1 * (h[idx] + dt * ws.dh[idx])).max(1.0);
                    u1[idx] = c0 * ws.u1_0[idx] + c1 * (u1[idx] + dt * ws.du1[idx]);
                    u2[idx] = c0 * ws.u2_0[idx] + c1 * (u2[idx] + dt * ws.du2[idx]);
                    q[idx] = c0 * ws.q0[idx] + c1 * (q[idx] + dt * ws.dq[idx]);
                }
            }
        }
    }
}
