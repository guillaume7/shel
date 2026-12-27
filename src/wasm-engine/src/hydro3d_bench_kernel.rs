//! Track 3 Phase 2 — Same-Kernel Compiled Rust/WASM 3D Baroclinic Benchmark Baselines
//! (`Hydro3dBenchKernelF32` & `Hydro3dBenchKernelF64`), matching `hydro3dWgsl.ts` 1:1
//! for apples-to-apples single-host WebGPU 3D `WGSL f32` vs compiled `Rust/WASM f32/f64`
//! throughput & exact `f64` Delta-RPE parity benchmarking.

use wasm_bindgen::prelude::*;

#[inline(always)]
fn eos_rho_prime_f64(t: f64, s: f64, rho_ref: f64) -> f64 {
    let t2 = t * t;
    let t3 = t2 * t;
    let rho_w = 999.842594 + 6.793952e-2 * t - 9.095290e-3 * t2 + 1.001685e-4 * t3;
    let a = 0.824493 - 4.0899e-3 * t + 7.6438e-5 * t2;
    let b = -5.72466e-3 + 1.0227e-4 * t;
    let sc = s.max(0.0);
    (rho_w + a * sc + b * sc * sc.sqrt() + 4.8314e-4 * sc * sc) - rho_ref
}

#[inline(always)]
fn pcg_u01_u32(seed: u32) -> f32 {
    let state = seed.wrapping_mul(747796405).wrapping_add(2891336453);
    let word = ((state >> ((state >> 28).wrapping_add(4))) ^ state).wrapping_mul(277803737);
    let h = (word >> 22) ^ word;
    ((h >> 8) as f32) * (1.0 / 16777216.0)
}

/// Knuth TwoSum error-free `f32` stochastic rounding matching `add_sr_f32` in `hydro3dWgsl.ts` 1:1.
#[inline(always)]
fn add_sr_f32(base: f32, delta: f32, seed: u32, sr_on: bool) -> f32 {
    let s = base + delta;
    if !sr_on || delta == 0.0 {
        return s;
    }
    let bp = s - base;
    let err = (base - (s - bp)) + (delta - bp);
    if err == 0.0 {
        return s;
    }
    let bits = s.to_bits();
    let next_s = if err > 0.0 {
        if s == 0.0 {
            f32::from_bits(1)
        } else if s > 0.0 {
            f32::from_bits(bits + 1)
        } else {
            f32::from_bits(bits - 1)
        }
    } else if s == 0.0 {
        f32::from_bits(0x8000_0001)
    } else if s > 0.0 {
        f32::from_bits(bits - 1)
    } else {
        f32::from_bits(bits + 1)
    };
    let ulp = (next_s - s).abs();
    if ulp <= 0.0 {
        return s;
    }
    let p = (err.abs() / ulp).clamp(0.0, 1.0);
    if pcg_u01_u32(seed) < p {
        next_s
    } else {
        s
    }
}

/// Exact `f64` Winters (1995) flat-bottom uniform-layer RPE [J] from total `rho'` field.
fn compute_flat_rpe_f64(rho_tot: &[f64], nx: usize, ny: usize, nz: usize, dx: f64, dy: f64, dz: f64, g: f64) -> f64 {
    let mut vals: Vec<f64> = Vec::with_capacity((nx - 2) * (ny - 2) * nz);
    for j in 1..(ny - 1) {
        for i in 1..(nx - 1) {
            let base = (j * nx + i) * nz;
            for k in 0..nz {
                vals.push(rho_tot[base + k]);
            }
        }
    }
    vals.sort_unstable_by(|a, b| b.total_cmp(a)); // descending: heaviest at bottom
    let area = ((nx - 2) * (ny - 2)) as f64 * dx * dy;
    let dv = dx * dy * dz;
    let mut rpe = 0.0_f64;
    for (idx, &rp) in vals.iter().enumerate() {
        let z_star = ((idx as f64) + 0.5) * dv / area;
        rpe += g * rp * z_star * dv;
    }
    rpe
}

/// Same-kernel compiled Rust/WASM `f32` 3D baroclinic ocean solver matching `hydro3dWgsl.ts` 1:1.
#[wasm_bindgen]
pub struct Hydro3dBenchKernelF32 {
    nx: usize,
    ny: usize,
    nz: usize,
    dx: f32,
    dy: f32,
    dz: f32,
    dt: f32,
    g: f32,
    f0: f32,
    rho0: f32,
    nu_h: f32,
    nu_v: f32,
    k_h: f32,
    k_v: f32,
    r_drag: f32,
    tau_x: f32,
    bg_on: bool,
    sr_on: bool,
    step_idx: u32,
    t_bg: Vec<f32>,
    s_bg: Vec<f32>,
    r_bg: Vec<f32>,
    eta: Vec<f32>,
    eta_next: Vec<f32>,
    u: Vec<f32>,
    u_next: Vec<f32>,
    v: Vec<f32>,
    v_next: Vec<f32>,
    w: Vec<f32>,
    temp: Vec<f32>,
    temp_next: Vec<f32>,
    salt: Vec<f32>,
    salt_next: Vec<f32>,
    rho: Vec<f32>,
    p_baro: Vec<f32>,
    rpe0_j: f64,
}

#[wasm_bindgen]
impl Hydro3dBenchKernelF32 {
    #[wasm_bindgen(constructor)]
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        nx: usize,
        ny: usize,
        nz: usize,
        dx: f32,
        dy: f32,
        depth0: f32,
        dt: f32,
        temp_delta_c: f32,
        pycno_depth_m: f32,
        pycno_width_m: f32,
        tau_x: f32,
        bg_on: bool,
        sr_on: bool,
    ) -> Self {
        let dz = depth0 / (nz as f32);
        let rho0 = 1025.0_f32;
        let t_ref = 16.0_f32;
        let s_ref = 35.0_f32;
        let mut t_bg = vec![t_ref; nz];
        let mut s_bg = vec![s_ref; nz];
        let mut r_bg = vec![0.0_f32; nz];
        for k in 0..nz {
            let depth_m = depth0 - ((k as f32) + 0.5) * dz;
            let tk = t_ref - 0.5 * temp_delta_c * ((depth_m - pycno_depth_m) / pycno_width_m.max(1.0)).tanh();
            t_bg[k] = tk;
            s_bg[k] = s_ref;
            r_bg[k] = eos_rho_prime_f64(tk as f64, s_ref as f64, rho0 as f64) as f32;
        }
        let n2 = nx * ny;
        let n3 = n2 * nz;
        let mut temp = vec![0.0_f32; n3];
        let salt = vec![0.0_f32; n3];
        let mut rho = vec![0.0_f32; n3];
        for j in 0..ny {
            for i in 0..nx {
                let base = (j * nx + i) * nz;
                for k in 0..nz {
                    let tk = t_bg[k];
                    let tb = if bg_on { t_bg[k] } else { t_bg[0] };
                    temp[base + k] = tk - tb;
                    let rp = eos_rho_prime_f64(tk as f64, s_ref as f64, rho0 as f64) as f32;
                    rho[base + k] = rp - if bg_on { r_bg[k] } else { 0.0 };
                }
            }
        }
        let mut eng = Self {
            nx,
            ny,
            nz,
            dx,
            dy,
            dz,
            dt,
            g: 9.81,
            f0: 1.0e-4,
            rho0,
            nu_h: 5.0,
            nu_v: 2.0e-4,
            k_h: 2.0,
            k_v: 2.0e-5,
            r_drag: 2.0e-3,
            tau_x,
            bg_on,
            sr_on,
            step_idx: 0,
            t_bg,
            s_bg,
            r_bg,
            eta: vec![0.0; n2],
            eta_next: vec![0.0; n2],
            u: vec![0.0; n3],
            u_next: vec![0.0; n3],
            v: vec![0.0; n3],
            v_next: vec![0.0; n3],
            w: vec![0.0; n3],
            temp_next: temp.clone(),
            temp,
            salt_next: salt.clone(),
            salt,
            rho,
            p_baro: vec![0.0; n3],
            rpe0_j: 0.0,
        };
        eng.rpe0_j = eng.rpe_j();
        eng
    }

    pub fn step_n(&mut self, steps: usize) {
        let nx = self.nx;
        let ny = self.ny;
        let nz = self.nz;
        let inv_dx = 1.0 / self.dx;
        let inv_dy = 1.0 / self.dy;
        let inv_dx2 = inv_dx * inv_dx;
        let inv_dy2 = inv_dy * inv_dy;
        let inv_rho0 = 1.0 / self.rho0;
        let dz = self.dz;
        let dt = self.dt;

        let mut rhs_u = vec![0.0_f32; nz];
        let mut rhs_v = vec![0.0_f32; nz];
        let mut rhs_t = vec![0.0_f32; nz];
        let mut rhs_s = vec![0.0_f32; nz];
        let mut c_prime = vec![0.0_f32; nz];

        for _ in 0..steps {
            self.step_idx = self.step_idx.wrapping_add(1);
            // Pass 1: EOS & downward baroclinic PG
            for j in 0..ny {
                for i in 0..nx {
                    let base = (j * nx + i) * nz;
                    let mut p_acc = 0.0_f32;
                    let mut rho_above = 0.0_f32;
                    for kk in 0..nz {
                        let k = nz - 1 - kk;
                        let tk = (if self.bg_on { self.t_bg[k] } else { self.t_bg[0] }) + self.temp[base + k];
                        let sk = ((if self.bg_on { self.s_bg[k] } else { self.s_bg[0] }) + self.salt[base + k]).max(0.0);
                        let rp_tot = eos_rho_prime_f64(tk as f64, sk as f64, self.rho0 as f64) as f32;
                        let rp_store = rp_tot - if self.bg_on { self.r_bg[k] } else { 0.0 };
                        self.rho[base + k] = rp_store;
                        if kk == 0 {
                            p_acc = 0.5 * self.g * rp_store * dz;
                        } else {
                            p_acc += 0.5 * self.g * (rho_above + rp_store) * dz;
                        }
                        self.p_baro[base + k] = p_acc;
                        rho_above = rp_store;
                    }
                }
            }
            // Pass 2: Momentum + implicit Thomas vertical viscosity
            for j in 1..(ny - 1) {
                for i in 1..(nx - 1) {
                    let ij = j * nx + i;
                    let d_eta_dx = (self.eta[ij + 1] - self.eta[ij]) * inv_dx;
                    let d_eta_dy = (self.eta[ij + nx] - self.eta[ij]) * inv_dy;
                    let base = ij * nz;
                    let bw = (ij - 1) * nz;
                    let be = (ij + 1) * nz;
                    let bs = (ij - nx) * nz;
                    let bn = (ij + nx) * nz;
                    let bse = (ij - nx + 1) * nz;
                    let bnw = (ij + nx - 1) * nz;
                    for k in 0..nz {
                        let dp_dx = (self.p_baro[be + k] - self.p_baro[base + k]) * inv_dx * inv_rho0;
                        let dp_dy = (self.p_baro[bn + k] - self.p_baro[base + k]) * inv_dy * inv_rho0;
                        let uc = self.u[base + k];
                        let vc = self.v[base + k];
                        let v_bar = 0.25 * (vc + self.v[be + k] + self.v[bs + k] + self.v[bse + k]);
                        let u_bar = 0.25 * (uc + self.u[bw + k] + self.u[bn + k] + self.u[bnw + k]);
                        let lap_u = (self.u[bw + k] + self.u[be + k] - 2.0 * uc) * inv_dx2
                            + (self.u[bs + k] + self.u[bn + k] - 2.0 * uc) * inv_dy2;
                        let lap_v = (self.v[bw + k] + self.v[be + k] - 2.0 * vc) * inv_dx2
                            + (self.v[bs + k] + self.v[bn + k] - 2.0 * vc) * inv_dy2;
                        let wind_u = if k == nz - 1 { self.tau_x * inv_rho0 / dz } else { 0.0 };
                        let drag_fac = if k == 0 { (1.0 - dt * self.r_drag / dz).max(0.0) } else { 1.0 };
                        rhs_u[k] = drag_fac * uc + dt * (-self.g * d_eta_dx - dp_dx + self.f0 * v_bar + self.nu_h * lap_u + wind_u);
                        rhs_v[k] = drag_fac * vc + dt * (-self.g * d_eta_dy - dp_dy - self.f0 * u_bar + self.nu_h * lap_v);
                    }
                    let coeff = -dt * self.nu_v / (dz * dz);
                    for k in 0..nz {
                        let a_lo = if k > 0 { coeff } else { 0.0 };
                        let c_hi = if k + 1 < nz { coeff } else { 0.0 };
                        let diag = 1.0 - a_lo - c_hi;
                        if k == 0 {
                            let inv_d = 1.0 / diag;
                            c_prime[0] = c_hi * inv_d;
                            rhs_u[0] *= inv_d;
                            rhs_v[0] *= inv_d;
                        } else {
                            let inv_d = 1.0 / (diag - a_lo * c_prime[k - 1]);
                            c_prime[k] = c_hi * inv_d;
                            rhs_u[k] = (rhs_u[k] - a_lo * rhs_u[k - 1]) * inv_d;
                            rhs_v[k] = (rhs_v[k] - a_lo * rhs_v[k - 1]) * inv_d;
                        }
                    }
                    for k in (0..(nz - 1)).rev() {
                        rhs_u[k] -= c_prime[k] * rhs_u[k + 1];
                        rhs_v[k] -= c_prime[k] * rhs_v[k + 1];
                    }
                    self.u_next[base..(base + nz)].copy_from_slice(&rhs_u);
                    self.v_next[base..(base + nz)].copy_from_slice(&rhs_v);
                }
            }
            std::mem::swap(&mut self.u, &mut self.u_next);
            std::mem::swap(&mut self.v, &mut self.v_next);

            // Pass 3: Upward 3D continuity
            for j in 1..(ny - 1) {
                for i in 1..(nx - 1) {
                    let ij = j * nx + i;
                    let base = ij * nz;
                    let bw = (ij - 1) * nz;
                    let bs = (ij - nx) * nz;
                    let mut w_acc = 0.0_f32;
                    for k in 0..nz {
                        let div_h = (self.u[base + k] - self.u[bw + k]) * inv_dx
                            + (self.v[base + k] - self.v[bs + k]) * inv_dy;
                        w_acc -= dz * div_h;
                        self.w[base + k] = w_acc;
                    }
                    self.eta_next[ij] = self.eta[ij] + dt * w_acc;
                }
            }
            std::mem::swap(&mut self.eta, &mut self.eta_next);

            // Pass 4: 3D Tracer advection + implicit Thomas vertical diffusion + BG-split + PCG32 SR
            for j in 1..(ny - 1) {
                for i in 1..(nx - 1) {
                    let ij = j * nx + i;
                    let base = ij * nz;
                    let bw = (ij - 1) * nz;
                    let be = (ij + 1) * nz;
                    let bs = (ij - nx) * nz;
                    let bn = (ij + nx) * nz;
                    for k in 0..nz {
                        let u_w = self.u[bw + k];
                        let u_e = self.u[base + k];
                        let v_s = self.v[bs + k];
                        let v_n = self.v[base + k];
                        if self.bg_on {
                            let tc = self.temp[base + k];
                            let tw = self.temp[bw + k];
                            let te = self.temp[be + k];
                            let ts = self.temp[bs + k];
                            let tn = self.temp[bn + k];
                            let sc = self.salt[base + k];
                            let sw = self.salt[bw + k];
                            let se = self.salt[be + k];
                            let ss = self.salt[bs + k];
                            let sn = self.salt[bn + k];
                            let mut tend_t = (u_w * ((if u_w >= 0.0 { tw } else { tc }) - tc)
                                - u_e * ((if u_e >= 0.0 { tc } else { te }) - tc)) * inv_dx
                                + (v_s * ((if v_s >= 0.0 { ts } else { tc }) - tc)
                                - v_n * ((if v_n >= 0.0 { tc } else { tn }) - tc)) * inv_dy
                                + self.k_h * ((tw + te - 2.0 * tc) * inv_dx2 + (ts + tn - 2.0 * tc) * inv_dy2);
                            let mut tend_s = (u_w * ((if u_w >= 0.0 { sw } else { sc }) - sc)
                                - u_e * ((if u_e >= 0.0 { sc } else { se }) - sc)) * inv_dx
                                + (v_s * ((if v_s >= 0.0 { ss } else { sc }) - sc)
                                - v_n * ((if v_n >= 0.0 { sc } else { sn }) - sc)) * inv_dy
                                + self.k_h * ((sw + se - 2.0 * sc) * inv_dx2 + (ss + sn - 2.0 * sc) * inv_dy2);
                            if k > 0 {
                                let w_lo = self.w[base + k - 1];
                                let dt_lo = (self.temp[base + k - 1] - tc) + (self.t_bg[k - 1] - self.t_bg[k]);
                                let ds_lo = (self.salt[base + k - 1] - sc) + (self.s_bg[k - 1] - self.s_bg[k]);
                                if w_lo >= 0.0 {
                                    tend_t += w_lo * dt_lo / dz;
                                    tend_s += w_lo * ds_lo / dz;
                                }
                                tend_t += self.k_v * dt_lo / (dz * dz);
                                tend_s += self.k_v * ds_lo / (dz * dz);
                            }
                            if k + 1 < nz {
                                let w_hi = self.w[base + k];
                                let dt_hi = (self.temp[base + k + 1] - tc) + (self.t_bg[k + 1] - self.t_bg[k]);
                                let ds_hi = (self.salt[base + k + 1] - sc) + (self.s_bg[k + 1] - self.s_bg[k]);
                                if w_hi < 0.0 {
                                    tend_t -= w_hi * dt_hi / dz;
                                    tend_s -= w_hi * ds_hi / dz;
                                }
                                tend_t += self.k_v * dt_hi / (dz * dz);
                                tend_s += self.k_v * ds_hi / (dz * dz);
                            }
                            rhs_t[k] = dt * tend_t;
                            rhs_s[k] = dt * tend_s;
                        } else {
                            let tb = self.t_bg[0];
                            let sb = self.s_bg[0];
                            let tc = tb + self.temp[base + k];
                            let tw = tb + self.temp[bw + k];
                            let te = tb + self.temp[be + k];
                            let ts = tb + self.temp[bs + k];
                            let tn = tb + self.temp[bn + k];
                            let sc = sb + self.salt[base + k];
                            let sw = sb + self.salt[bw + k];
                            let se = sb + self.salt[be + k];
                            let ss = sb + self.salt[bs + k];
                            let sn = sb + self.salt[bn + k];
                            let mut tend_t = (u_w * ((if u_w >= 0.0 { tw } else { tc }) - tc)
                                - u_e * ((if u_e >= 0.0 { tc } else { te }) - tc)) * inv_dx
                                + (v_s * ((if v_s >= 0.0 { ts } else { tc }) - tc)
                                - v_n * ((if v_n >= 0.0 { tc } else { tn }) - tc)) * inv_dy
                                + self.k_h * ((tw + te - 2.0 * tc) * inv_dx2 + (ts + tn - 2.0 * tc) * inv_dy2);
                            let mut tend_s = (u_w * ((if u_w >= 0.0 { sw } else { sc }) - sc)
                                - u_e * ((if u_e >= 0.0 { sc } else { se }) - sc)) * inv_dx
                                + (v_s * ((if v_s >= 0.0 { ss } else { sc }) - sc)
                                - v_n * ((if v_n >= 0.0 { sc } else { sn }) - sc)) * inv_dy
                                + self.k_h * ((sw + se - 2.0 * sc) * inv_dx2 + (ss + sn - 2.0 * sc) * inv_dy2);
                            if k > 0 {
                                let w_lo = self.w[base + k - 1];
                                let t_lo = tb + self.temp[base + k - 1];
                                let s_lo = sb + self.salt[base + k - 1];
                                tend_t += w_lo * ((if w_lo >= 0.0 { t_lo } else { tc }) - tc) / dz;
                                tend_s += w_lo * ((if w_lo >= 0.0 { s_lo } else { sc }) - sc) / dz;
                            }
                            if k + 1 < nz {
                                let w_hi = self.w[base + k];
                                let t_hi = tb + self.temp[base + k + 1];
                                let s_hi = sb + self.salt[base + k + 1];
                                tend_t -= w_hi * ((if w_hi >= 0.0 { tc } else { t_hi }) - tc) / dz;
                                tend_s -= w_hi * ((if w_hi >= 0.0 { sc } else { s_hi }) - sc) / dz;
                            }
                            rhs_t[k] = tc + dt * tend_t;
                            rhs_s[k] = sc + dt * tend_s;
                        }
                    }
                    let coeff = -dt * self.k_v / (dz * dz);
                    for k in 0..nz {
                        let a_lo = if k > 0 { coeff } else { 0.0 };
                        let c_hi = if k + 1 < nz { coeff } else { 0.0 };
                        let diag = 1.0 - a_lo - c_hi;
                        if k == 0 {
                            let inv_d = 1.0 / diag;
                            c_prime[0] = c_hi * inv_d;
                            rhs_t[0] *= inv_d;
                            rhs_s[0] *= inv_d;
                        } else {
                            let inv_d = 1.0 / (diag - a_lo * c_prime[k - 1]);
                            c_prime[k] = c_hi * inv_d;
                            rhs_t[k] = (rhs_t[k] - a_lo * rhs_t[k - 1]) * inv_d;
                            rhs_s[k] = (rhs_s[k] - a_lo * rhs_s[k - 1]) * inv_d;
                        }
                    }
                    for k in (0..(nz - 1)).rev() {
                        rhs_t[k] -= c_prime[k] * rhs_t[k + 1];
                        rhs_s[k] -= c_prime[k] * rhs_s[k + 1];
                    }
                    for k in 0..nz {
                        let idx = base + k;
                        let seed = self.step_idx.wrapping_mul(1664525) ^ ((idx as u32).wrapping_mul(2246822519));
                        if self.bg_on {
                            self.temp_next[idx] = add_sr_f32(self.temp[idx], rhs_t[k], seed ^ 0xA0A0_A0A0, self.sr_on);
                            self.salt_next[idx] = add_sr_f32(self.salt[idx], rhs_s[k], seed ^ 0xB1B1_B1B1, self.sr_on);
                        } else {
                            let dt_anom = (rhs_t[k] - self.t_bg[0]) - self.temp[idx];
                            let ds_anom = (rhs_s[k].max(0.0) - self.s_bg[0]) - self.salt[idx];
                            self.temp_next[idx] = add_sr_f32(self.temp[idx], dt_anom, seed ^ 0xA0A0_A0A0, self.sr_on);
                            self.salt_next[idx] = add_sr_f32(self.salt[idx], ds_anom, seed ^ 0xB1B1_B1B1, self.sr_on);
                        }
                    }
                }
            }
            std::mem::swap(&mut self.temp, &mut self.temp_next);
            std::mem::swap(&mut self.salt, &mut self.salt_next);
        }
    }

    pub fn rpe_j(&self) -> f64 {
        let mut rho_tot = vec![0.0_f64; self.nx * self.ny * self.nz];
        for j in 0..self.ny {
            for i in 0..self.nx {
                let base = (j * self.nx + i) * self.nz;
                for k in 0..self.nz {
                    let tk = ((if self.bg_on { self.t_bg[k] } else { self.t_bg[0] }) as f64) + (self.temp[base + k] as f64);
                    let sk = (((if self.bg_on { self.s_bg[k] } else { self.s_bg[0] }) as f64) + (self.salt[base + k] as f64)).max(0.0);
                    rho_tot[base + k] = eos_rho_prime_f64(tk, sk, self.rho0 as f64);
                }
            }
        }
        compute_flat_rpe_f64(&rho_tot, self.nx, self.ny, self.nz, self.dx as f64, self.dy as f64, self.dz as f64, self.g as f64)
    }

    pub fn delta_rpe_j(&self) -> f64 {
        self.rpe_j() - self.rpe0_j
    }

    pub fn temp_total_copy(&self) -> Vec<f32> {
        let mut out = vec![0.0_f32; self.temp.len()];
        for j in 0..self.ny {
            for i in 0..self.nx {
                let base = (j * self.nx + i) * self.nz;
                for k in 0..self.nz {
                    let tb = if self.bg_on { self.t_bg[k] } else { self.t_bg[0] };
                    out[base + k] = tb + self.temp[base + k];
                }
            }
        }
        out
    }
}

/// Exact same-kernel compiled Rust/WASM `f64` oracle matching `Hydro3dBenchKernelF32` & `hydro3dWgsl.ts` 1:1.
#[wasm_bindgen]
pub struct Hydro3dBenchKernelF64 {
    nx: usize,
    ny: usize,
    nz: usize,
    dx: f64,
    dy: f64,
    dz: f64,
    dt: f64,
    g: f64,
    f0: f64,
    rho0: f64,
    nu_h: f64,
    nu_v: f64,
    k_h: f64,
    k_v: f64,
    r_drag: f64,
    tau_x: f64,
    eta: Vec<f64>,
    eta_next: Vec<f64>,
    u: Vec<f64>,
    u_next: Vec<f64>,
    v: Vec<f64>,
    v_next: Vec<f64>,
    w: Vec<f64>,
    temp: Vec<f64>,
    temp_next: Vec<f64>,
    salt: Vec<f64>,
    salt_next: Vec<f64>,
    rho: Vec<f64>,
    p_baro: Vec<f64>,
    rpe0_j: f64,
}

#[wasm_bindgen]
impl Hydro3dBenchKernelF64 {
    #[wasm_bindgen(constructor)]
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        nx: usize,
        ny: usize,
        nz: usize,
        dx: f64,
        dy: f64,
        depth0: f64,
        dt: f64,
        temp_delta_c: f64,
        pycno_depth_m: f64,
        pycno_width_m: f64,
        tau_x: f64,
    ) -> Self {
        let dz = depth0 / (nz as f64);
        let rho0 = 1025.0_f64;
        let t_ref = 16.0_f64;
        let s_ref = 35.0_f64;
        let n2 = nx * ny;
        let n3 = n2 * nz;
        let mut temp = vec![t_ref; n3];
        let salt = vec![s_ref; n3];
        let mut rho = vec![0.0_f64; n3];
        for j in 0..ny {
            for i in 0..nx {
                let base = (j * nx + i) * nz;
                for k in 0..nz {
                    let depth_m = depth0 - ((k as f64) + 0.5) * dz;
                    let tk = t_ref - 0.5 * temp_delta_c * ((depth_m - pycno_depth_m) / pycno_width_m.max(1.0)).tanh();
                    temp[base + k] = tk;
                    rho[base + k] = eos_rho_prime_f64(tk, s_ref, rho0);
                }
            }
        }
        let mut eng = Self {
            nx, ny, nz, dx, dy, dz, dt,
            g: 9.81, f0: 1.0e-4, rho0, nu_h: 5.0, nu_v: 2.0e-4, k_h: 2.0, k_v: 2.0e-5, r_drag: 2.0e-3, tau_x,
            eta: vec![0.0; n2], eta_next: vec![0.0; n2],
            u: vec![0.0; n3], u_next: vec![0.0; n3],
            v: vec![0.0; n3], v_next: vec![0.0; n3],
            w: vec![0.0; n3],
            temp_next: temp.clone(), temp,
            salt_next: salt.clone(), salt,
            rho, p_baro: vec![0.0; n3],
            rpe0_j: 0.0,
        };
        eng.rpe0_j = eng.rpe_j();
        eng
    }

    pub fn step_n(&mut self, steps: usize) {
        let (nx, ny, nz) = (self.nx, self.ny, self.nz);
        let (inv_dx, inv_dy) = (1.0 / self.dx, 1.0 / self.dy);
        let (inv_dx2, inv_dy2) = (inv_dx * inv_dx, inv_dy * inv_dy);
        let inv_rho0 = 1.0 / self.rho0;
        let (dz, dt) = (self.dz, self.dt);
        let mut rhs_u = vec![0.0_f64; nz];
        let mut rhs_v = vec![0.0_f64; nz];
        let mut rhs_t = vec![0.0_f64; nz];
        let mut rhs_s = vec![0.0_f64; nz];
        let mut c_prime = vec![0.0_f64; nz];

        for _ in 0..steps {
            for j in 0..ny {
                for i in 0..nx {
                    let base = (j * nx + i) * nz;
                    let mut p_acc = 0.0_f64;
                    let mut rho_above = 0.0_f64;
                    for kk in 0..nz {
                        let k = nz - 1 - kk;
                        let rp = eos_rho_prime_f64(self.temp[base + k], self.salt[base + k].max(0.0), self.rho0);
                        self.rho[base + k] = rp;
                        p_acc = if kk == 0 { 0.5 * self.g * rp * dz } else { p_acc + 0.5 * self.g * (rho_above + rp) * dz };
                        self.p_baro[base + k] = p_acc;
                        rho_above = rp;
                    }
                }
            }
            for j in 1..(ny - 1) {
                for i in 1..(nx - 1) {
                    let ij = j * nx + i;
                    let d_eta_dx = (self.eta[ij + 1] - self.eta[ij]) * inv_dx;
                    let d_eta_dy = (self.eta[ij + nx] - self.eta[ij]) * inv_dy;
                    let (base, bw, be, bs, bn, bse, bnw) = (ij * nz, (ij - 1) * nz, (ij + 1) * nz, (ij - nx) * nz, (ij + nx) * nz, (ij - nx + 1) * nz, (ij + nx - 1) * nz);
                    for k in 0..nz {
                        let dp_dx = (self.p_baro[be + k] - self.p_baro[base + k]) * inv_dx * inv_rho0;
                        let dp_dy = (self.p_baro[bn + k] - self.p_baro[base + k]) * inv_dy * inv_rho0;
                        let (uc, vc) = (self.u[base + k], self.v[base + k]);
                        let v_bar = 0.25 * (vc + self.v[be + k] + self.v[bs + k] + self.v[bse + k]);
                        let u_bar = 0.25 * (uc + self.u[bw + k] + self.u[bn + k] + self.u[bnw + k]);
                        let lap_u = (self.u[bw + k] + self.u[be + k] - 2.0 * uc) * inv_dx2 + (self.u[bs + k] + self.u[bn + k] - 2.0 * uc) * inv_dy2;
                        let lap_v = (self.v[bw + k] + self.v[be + k] - 2.0 * vc) * inv_dx2 + (self.v[bs + k] + self.v[bn + k] - 2.0 * vc) * inv_dy2;
                        let wind_u = if k == nz - 1 { self.tau_x * inv_rho0 / dz } else { 0.0 };
                        let drag_fac = if k == 0 { (1.0 - dt * self.r_drag / dz).max(0.0) } else { 1.0 };
                        rhs_u[k] = drag_fac * uc + dt * (-self.g * d_eta_dx - dp_dx + self.f0 * v_bar + self.nu_h * lap_u + wind_u);
                        rhs_v[k] = drag_fac * vc + dt * (-self.g * d_eta_dy - dp_dy - self.f0 * u_bar + self.nu_h * lap_v);
                    }
                    let coeff = -dt * self.nu_v / (dz * dz);
                    for k in 0..nz {
                        let a_lo = if k > 0 { coeff } else { 0.0 };
                        let c_hi = if k + 1 < nz { coeff } else { 0.0 };
                        let diag = 1.0 - a_lo - c_hi;
                        let inv_d = 1.0 / (if k == 0 { diag } else { diag - a_lo * c_prime[k - 1] });
                        c_prime[k] = c_hi * inv_d;
                        rhs_u[k] = (rhs_u[k] - if k > 0 { a_lo * rhs_u[k - 1] } else { 0.0 }) * inv_d;
                        rhs_v[k] = (rhs_v[k] - if k > 0 { a_lo * rhs_v[k - 1] } else { 0.0 }) * inv_d;
                    }
                    for k in (0..(nz - 1)).rev() {
                        rhs_u[k] -= c_prime[k] * rhs_u[k + 1];
                        rhs_v[k] -= c_prime[k] * rhs_v[k + 1];
                    }
                    self.u_next[base..(base + nz)].copy_from_slice(&rhs_u);
                    self.v_next[base..(base + nz)].copy_from_slice(&rhs_v);
                }
            }
            std::mem::swap(&mut self.u, &mut self.u_next);
            std::mem::swap(&mut self.v, &mut self.v_next);
            for j in 1..(ny - 1) {
                for i in 1..(nx - 1) {
                    let ij = j * nx + i;
                    let (base, bw, bs) = (ij * nz, (ij - 1) * nz, (ij - nx) * nz);
                    let mut w_acc = 0.0_f64;
                    for k in 0..nz {
                        w_acc -= dz * ((self.u[base + k] - self.u[bw + k]) * inv_dx + (self.v[base + k] - self.v[bs + k]) * inv_dy);
                        self.w[base + k] = w_acc;
                    }
                    self.eta_next[ij] = self.eta[ij] + dt * w_acc;
                }
            }
            std::mem::swap(&mut self.eta, &mut self.eta_next);
            for j in 1..(ny - 1) {
                for i in 1..(nx - 1) {
                    let ij = j * nx + i;
                    let (base, bw, be, bs, bn) = (ij * nz, (ij - 1) * nz, (ij + 1) * nz, (ij - nx) * nz, (ij + nx) * nz);
                    for k in 0..nz {
                        let (tc, tw, te, ts, tn) = (self.temp[base + k], self.temp[bw + k], self.temp[be + k], self.temp[bs + k], self.temp[bn + k]);
                        let (sc, sw, se, ss, sn) = (self.salt[base + k], self.salt[bw + k], self.salt[be + k], self.salt[bs + k], self.salt[bn + k]);
                        let (u_w, u_e, v_s, v_n) = (self.u[bw + k], self.u[base + k], self.v[bs + k], self.v[base + k]);
                        let mut tend_t = (u_w * ((if u_w >= 0.0 { tw } else { tc }) - tc) - u_e * ((if u_e >= 0.0 { tc } else { te }) - tc)) * inv_dx
                            + (v_s * ((if v_s >= 0.0 { ts } else { tc }) - tc) - v_n * ((if v_n >= 0.0 { tc } else { tn }) - tc)) * inv_dy
                            + self.k_h * ((tw + te - 2.0 * tc) * inv_dx2 + (ts + tn - 2.0 * tc) * inv_dy2);
                        let mut tend_s = (u_w * ((if u_w >= 0.0 { sw } else { sc }) - sc) - u_e * ((if u_e >= 0.0 { sc } else { se }) - sc)) * inv_dx
                            + (v_s * ((if v_s >= 0.0 { ss } else { sc }) - sc) - v_n * ((if v_n >= 0.0 { sc } else { sn }) - sc)) * inv_dy
                            + self.k_h * ((sw + se - 2.0 * sc) * inv_dx2 + (ss + sn - 2.0 * sc) * inv_dy2);
                        if k > 0 {
                            let w_lo = self.w[base + k - 1];
                            tend_t += w_lo * ((if w_lo >= 0.0 { self.temp[base + k - 1] } else { tc }) - tc) / dz;
                            tend_s += w_lo * ((if w_lo >= 0.0 { self.salt[base + k - 1] } else { sc }) - sc) / dz;
                        }
                        if k + 1 < nz {
                            let w_hi = self.w[base + k];
                            tend_t -= w_hi * ((if w_hi >= 0.0 { tc } else { self.temp[base + k + 1] }) - tc) / dz;
                            tend_s -= w_hi * ((if w_hi >= 0.0 { sc } else { self.salt[base + k + 1] }) - sc) / dz;
                        }
                        rhs_t[k] = tc + dt * tend_t;
                        rhs_s[k] = sc + dt * tend_s;
                    }
                    let coeff = -dt * self.k_v / (dz * dz);
                    for k in 0..nz {
                        let a_lo = if k > 0 { coeff } else { 0.0 };
                        let c_hi = if k + 1 < nz { coeff } else { 0.0 };
                        let diag = 1.0 - a_lo - c_hi;
                        let inv_d = 1.0 / (if k == 0 { diag } else { diag - a_lo * c_prime[k - 1] });
                        c_prime[k] = c_hi * inv_d;
                        rhs_t[k] = (rhs_t[k] - if k > 0 { a_lo * rhs_t[k - 1] } else { 0.0 }) * inv_d;
                        rhs_s[k] = (rhs_s[k] - if k > 0 { a_lo * rhs_s[k - 1] } else { 0.0 }) * inv_d;
                    }
                    for k in (0..(nz - 1)).rev() {
                        rhs_t[k] -= c_prime[k] * rhs_t[k + 1];
                        rhs_s[k] -= c_prime[k] * rhs_s[k + 1];
                    }
                    self.temp_next[base..(base + nz)].copy_from_slice(&rhs_t);
                    for k in 0..nz {
                        self.salt_next[base + k] = rhs_s[k].max(0.0);
                    }
                }
            }
            std::mem::swap(&mut self.temp, &mut self.temp_next);
            std::mem::swap(&mut self.salt, &mut self.salt_next);
        }
    }

    pub fn rpe_j(&self) -> f64 {
        let mut rho_tot = vec![0.0_f64; self.nx * self.ny * self.nz];
        for idx in 0..rho_tot.len() {
            rho_tot[idx] = eos_rho_prime_f64(self.temp[idx], self.salt[idx].max(0.0), self.rho0);
        }
        compute_flat_rpe_f64(&rho_tot, self.nx, self.ny, self.nz, self.dx, self.dy, self.dz, self.g)
    }

    pub fn delta_rpe_j(&self) -> f64 {
        self.rpe_j() - self.rpe0_j
    }

    pub fn temp_total_copy(&self) -> Vec<f64> {
        self.temp.clone()
    }
}
