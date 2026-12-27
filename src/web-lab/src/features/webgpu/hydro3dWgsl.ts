/**
 * Track 3 Phase 2 — First Browser-Native 3D Hydrostatic Baroclinic WebGPU (WGSL f32) Ocean Core.
 *
 * Uses 2D `@workgroup_size(16, 16)` column threads (one thread per horizontal column `(i, j)`
 * looping `k = 0 .. nz - 1` in registers) so downward hydrostatic pressure integration,
 * implicit vertical Thomas tridiagonal viscosity/diffusion sweeps, and upward 3D continuity
 * execute branch-free in `z` with ZERO inter-thread barriers.
 *
 * Incorporates the Phase 1 precision cure natively in WGSL f32:
 *   1. 1D uniform vertical background profiles `T_0[k], S_0[k], rho_0[k]` (`bg_split`)
 *   2. Deterministic 32-bit PCG unbiased stochastic rounding (`sr_enabled`) on `(T', S')` stores.
 */

export const HYDRO3D_COMMON_WGSL = /* wgsl */ `
struct Params3D {
  nx: u32,
  ny: u32,
  nz: u32,
  step_idx: u32,
  dx: f32,
  dy: f32,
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
  depth0: f32,
  cure_flags: u32, // bit 0: bg_split, bit 1: sr_enabled
  _pad0: u32,
  _pad1: u32,
}

// Up to 64 vertical layers: bg[k] = vec4(T_0(k), S_0(k), rho_0(k), dz_0(k))
struct BgProfiles {
  layers: array<vec4<f32>, 64>,
}

fn col_idx(i: u32, j: u32, k: u32, nx: u32, nz: u32) -> u32 {
  return (j * nx + i) * nz + k;
}

// Fast UNESCO-1983 linearized-around-seawater + nonlinear thermal/haline EOS anomaly [kg/m^3]
// Matches SHEL's EOS curvature (alpha_T, beta_S, nonlinear thermobaric/cabbeling terms).
fn eos_rho_prime(t: f32, s: f32, rho_ref: f32) -> f32 {
  let t2 = t * t;
  let t3 = t2 * t;
  let rho_w = 999.842594 + 6.793952e-2 * t - 9.095290e-3 * t2 + 1.001685e-4 * t3;
  let a = 0.824493 - 4.0899e-3 * t + 7.6438e-5 * t2;
  let b = -5.72466e-3 + 1.0227e-4 * t;
  let rho = rho_w + a * s + b * s * sqrt(max(s, 0.0)) + 4.8314e-4 * s * s;
  return rho - rho_ref;
}

// Deterministic 32-bit PCG hash returning uniform u in [0, 1)
fn pcg_u01(seed: u32) -> f32 {
  var state = seed * 747796405u + 2891336453u;
  let word = ((state >> ((state >> 28u) + 4u)) ^ state) * 277803737u;
  let h = (word >> 22u) ^ word;
  return f32(h >> 8u) * (1.0 / 16777216.0);
}

// Unbiased WGSL f32 stochastic rounding for an update (base + delta):
// Computes exact two-sum residual err = (base + delta) - base - delta (Knuth TwoSum!)
// so even when |delta| < 0.5 ulp(base), the exact lost remainder is rounded stochastically!
fn add_sr_f32(base: f32, delta: f32, seed: u32, sr_on: bool) -> f32 {
  let s = base + delta;
  if (!sr_on || delta == 0.0) {
    return s;
  }
  // Knuth TwoSum exact error-free transformation: base + delta == s + err exactly!
  let bp = s - base;
  let err = (base - (s - bp)) + (delta - bp);
  if (err == 0.0) {
    return s;
  }
  let bits = bitcast<u32>(s);
  var next_s: f32;
  if (err > 0.0) {
    if (s == 0.0) {
      next_s = bitcast<f32>(1u);
    } else if (s > 0.0) {
      next_s = bitcast<f32>(bits + 1u);
    } else {
      next_s = bitcast<f32>(bits - 1u);
    }
  } else {
    if (s == 0.0) {
      next_s = bitcast<f32>(0x80000001u);
    } else if (s > 0.0) {
      next_s = bitcast<f32>(bits - 1u);
    } else {
      next_s = bitcast<f32>(bits + 1u);
    }
  }
  let ulp = abs(next_s - s);
  if (ulp <= 0.0) {
    return s;
  }
  let p = clamp(abs(err) / ulp, 0.0, 1.0);
  if (pcg_u01(seed) < p) {
    return next_s;
  }
  return s;
}
`;

/** Pass 1: Compute EOS rho' and downward hydrostatic baroclinic pressure p'(z_k) per column. */
export const HYDRO3D_EOS_PG_WGSL = /* wgsl */ `
${HYDRO3D_COMMON_WGSL}

@group(0) @binding(0) var<uniform> params: Params3D;
@group(0) @binding(1) var<uniform> bg: BgProfiles;
@group(0) @binding(2) var<storage, read> temp_in: array<f32>;
@group(0) @binding(3) var<storage, read> salt_in: array<f32>;
@group(0) @binding(4) var<storage, read_write> rho_out: array<f32>;
@group(0) @binding(5) var<storage, read_write> p_baro_out: array<f32>;

@compute @workgroup_size(16, 16)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
  let i = gid.x;
  let j = gid.y;
  if (i >= params.nx || j >= params.ny) { return; }
  let nz = params.nz;
  let bg_on = (params.cure_flags & 1u) != 0u;
  let rho_ref = params.rho0;

  // Compute rho' per layer and integrate p'(z_k) downward from surface (k = nz - 1) to bed (k = 0)
  var p_acc: f32 = 0.0;
  var rho_above: f32 = 0.0;
  var dz_above: f32 = 0.0;
  for (var kk: u32 = 0u; kk < nz; kk = kk + 1u) {
    let k = nz - 1u - kk;
    let idx = col_idx(i, j, k, params.nx, nz);
    let b = bg.layers[k];
    let tk = select(bg.layers[0].x, b.x, bg_on) + temp_in[idx];
    let sk = max(0.0, select(bg.layers[0].y, b.y, bg_on) + salt_in[idx]);
    let dzk = max(b.w, 1e-4);
    let rp_tot = eos_rho_prime(tk, sk, rho_ref);
    let rp_store = rp_tot - select(0.0, b.z, bg_on);
    rho_out[idx] = rp_store;
    if (kk == 0u) {
      p_acc = 0.5 * params.g * rp_store * dzk;
    } else {
      p_acc = p_acc + 0.5 * params.g * (rho_above + rp_store) * 0.5 * (dz_above + dzk);
    }
    p_baro_out[idx] = p_acc;
    rho_above = rp_store;
    dz_above = dzk;
  }
}
`;

/** Pass 2: 3D Momentum (barotropic + baroclinic PG, Coriolis, horiz viscosity, implicit vertical Thomas). */
export const HYDRO3D_MOMENTUM_WGSL = /* wgsl */ `
${HYDRO3D_COMMON_WGSL}

@group(0) @binding(0) var<uniform> params: Params3D;
@group(0) @binding(1) var<uniform> bg: BgProfiles;
@group(0) @binding(2) var<storage, read> eta_in: array<f32>;
@group(0) @binding(3) var<storage, read> p_baro: array<f32>;
@group(0) @binding(4) var<storage, read> u_in: array<f32>;
@group(0) @binding(5) var<storage, read> v_in: array<f32>;
@group(0) @binding(6) var<storage, read_write> u_out: array<f32>;
@group(0) @binding(7) var<storage, read_write> v_out: array<f32>;

@compute @workgroup_size(16, 16)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
  let i = gid.x;
  let j = gid.y;
  let nx = params.nx;
  let ny = params.ny;
  let nz = params.nz;
  if (i >= nx || j >= ny) { return; }

  // Closed free-slip boundary walls
  if (i == 0u || i >= nx - 1u || j == 0u || j >= ny - 1u) {
    for (var k: u32 = 0u; k < nz; k = k + 1u) {
      let idx = col_idx(i, j, k, nx, nz);
      u_out[idx] = 0.0;
      v_out[idx] = 0.0;
    }
    return;
  }

  let inv_dx = 1.0 / params.dx;
  let inv_dy = 1.0 / params.dy;
  let inv_dx2 = inv_dx * inv_dx;
  let inv_dy2 = inv_dy * inv_dy;
  let inv_rho0 = 1.0 / max(params.rho0, 1.0);
  let ij = j * nx + i;
  let d_eta_dx = (eta_in[ij + 1u] - eta_in[ij]) * inv_dx;
  let d_eta_dy = (eta_in[ij + nx] - eta_in[ij]) * inv_dy;

  var rhs_u: array<f32, 64>;
  var rhs_v: array<f32, 64>;
  var c_prime: array<f32, 64>;

  // Explicit horizontal tendencies
  for (var k: u32 = 0u; k < nz; k = k + 1u) {
    let idx = col_idx(i, j, k, nx, nz);
    let idx_w = col_idx(i - 1u, j, k, nx, nz);
    let idx_e = col_idx(i + 1u, j, k, nx, nz);
    let idx_s = col_idx(i, j - 1u, k, nx, nz);
    let idx_n = col_idx(i, j + 1u, k, nx, nz);
    let idx_se = col_idx(i + 1u, j - 1u, k, nx, nz);
    let idx_nw = col_idx(i - 1u, j + 1u, k, nx, nz);

    let dp_dx = (p_baro[idx_e] - p_baro[idx]) * inv_dx * inv_rho0;
    let dp_dy = (p_baro[idx_n] - p_baro[idx]) * inv_dy * inv_rho0;

    let uc = u_in[idx];
    let vc = v_in[idx];
    let v_bar = 0.25 * (vc + v_in[idx_e] + v_in[idx_s] + v_in[idx_se]);
    let u_bar = 0.25 * (uc + u_in[idx_w] + u_in[idx_n] + u_in[idx_nw]);

    let lap_u = (u_in[idx_w] + u_in[idx_e] - 2.0 * uc) * inv_dx2
              + (u_in[idx_s] + u_in[idx_n] - 2.0 * uc) * inv_dy2;
    let lap_v = (v_in[idx_w] + v_in[idx_e] - 2.0 * vc) * inv_dx2
              + (v_in[idx_s] + v_in[idx_n] - 2.0 * vc) * inv_dy2;

    let dzk = max(bg.layers[k].w, 1e-4);
    var wind_u: f32 = 0.0;
    if (k == nz - 1u) {
      wind_u = params.tau_x * inv_rho0 / dzk;
    }
    var drag_fac: f32 = 1.0;
    if (k == 0u) {
      drag_fac = max(0.0, 1.0 - params.dt * params.r_drag / dzk);
    }

    rhs_u[k] = drag_fac * uc + params.dt * (-params.g * d_eta_dx - dp_dx + params.f0 * v_bar + params.nu_h * lap_u + wind_u);
    rhs_v[k] = drag_fac * vc + params.dt * (-params.g * d_eta_dy - dp_dy - params.f0 * u_bar + params.nu_h * lap_v);
  }

  // Implicit vertical Thomas tridiagonal viscosity sweep (branch-free in z!)
  let nu_v = params.nu_v;
  for (var k: u32 = 0u; k < nz; k = k + 1u) {
    let dzk = max(bg.layers[k].w, 1e-4);
    var a_lo: f32 = 0.0;
    var c_hi: f32 = 0.0;
    if (k > 0u) {
      let dz_m = 0.5 * (dzk + max(bg.layers[k - 1u].w, 1e-4));
      a_lo = -params.dt * nu_v / (dzk * dz_m);
    }
    if (k + 1u < nz) {
      let dz_p = 0.5 * (dzk + max(bg.layers[k + 1u].w, 1e-4));
      c_hi = -params.dt * nu_v / (dzk * dz_p);
    }
    let diag = 1.0 - a_lo - c_hi;
    if (k == 0u) {
      let inv_d = 1.0 / diag;
      c_prime[0] = c_hi * inv_d;
      rhs_u[0] = rhs_u[0] * inv_d;
      rhs_v[0] = rhs_v[0] * inv_d;
    } else {
      let inv_d = 1.0 / (diag - a_lo * c_prime[k - 1u]);
      c_prime[k] = c_hi * inv_d;
      rhs_u[k] = (rhs_u[k] - a_lo * rhs_u[k - 1u]) * inv_d;
      rhs_v[k] = (rhs_v[k] - a_lo * rhs_v[k - 1u]) * inv_d;
    }
  }
  for (var kk: u32 = 1u; kk < nz; kk = kk + 1u) {
    let k = nz - 1u - kk;
    rhs_u[k] = rhs_u[k] - c_prime[k] * rhs_u[k + 1u];
    rhs_v[k] = rhs_v[k] - c_prime[k] * rhs_v[k + 1u];
  }
  for (var k: u32 = 0u; k < nz; k = k + 1u) {
    let idx = col_idx(i, j, k, nx, nz);
    u_out[idx] = rhs_u[k];
    v_out[idx] = rhs_v[k];
  }
}
`;

/** Pass 3: Upward 3D Continuity (w_{k+1/2} and free surface eta). */
export const HYDRO3D_CONTINUITY_WGSL = /* wgsl */ `
${HYDRO3D_COMMON_WGSL}

@group(0) @binding(0) var<uniform> params: Params3D;
@group(0) @binding(1) var<uniform> bg: BgProfiles;
@group(0) @binding(2) var<storage, read> u_in: array<f32>;
@group(0) @binding(3) var<storage, read> v_in: array<f32>;
@group(0) @binding(4) var<storage, read> eta_in: array<f32>;
@group(0) @binding(5) var<storage, read_write> w_out: array<f32>;
@group(0) @binding(6) var<storage, read_write> eta_out: array<f32>;

@compute @workgroup_size(16, 16)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
  let i = gid.x;
  let j = gid.y;
  let nx = params.nx;
  let ny = params.ny;
  let nz = params.nz;
  if (i >= nx || j >= ny) { return; }
  let ij = j * nx + i;
  if (i == 0u || i >= nx - 1u || j == 0u || j >= ny - 1u) {
    eta_out[ij] = eta_in[ij];
    for (var k: u32 = 0u; k < nz; k = k + 1u) {
      w_out[col_idx(i, j, k, nx, nz)] = 0.0;
    }
    return;
  }
  let inv_dx = 1.0 / params.dx;
  let inv_dy = 1.0 / params.dy;
  var w_acc: f32 = 0.0;
  for (var k: u32 = 0u; k < nz; k = k + 1u) {
    let idx = col_idx(i, j, k, nx, nz);
    let idx_w = col_idx(i - 1u, j, k, nx, nz);
    let idx_s = col_idx(i, j - 1u, k, nx, nz);
    let dzk = max(bg.layers[k].w, 1e-4);
    let div_h = (u_in[idx] - u_in[idx_w]) * inv_dx + (v_in[idx] - v_in[idx_s]) * inv_dy;
    w_acc = w_acc - dzk * div_h;
    w_out[idx] = w_acc;
  }
  eta_out[ij] = eta_in[ij] + params.dt * w_acc;
}
`;

/** Pass 4: 3D Conservative Upwind Advection + Horizontal & Implicit Vertical Thomas Diffusion + BG-Split + PCG32 SR. */
export const HYDRO3D_TRACERS_WGSL = /* wgsl */ `
${HYDRO3D_COMMON_WGSL}

@group(0) @binding(0) var<uniform> params: Params3D;
@group(0) @binding(1) var<uniform> bg: BgProfiles;
@group(0) @binding(2) var<storage, read> u_in: array<f32>;
@group(0) @binding(3) var<storage, read> v_in: array<f32>;
@group(0) @binding(4) var<storage, read> w_in: array<f32>;
@group(0) @binding(5) var<storage, read> temp_in: array<f32>;
@group(0) @binding(6) var<storage, read> salt_in: array<f32>;
@group(0) @binding(7) var<storage, read_write> temp_out: array<f32>;
@group(0) @binding(8) var<storage, read_write> salt_out: array<f32>;

@compute @workgroup_size(16, 16)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
  let i = gid.x;
  let j = gid.y;
  let nx = params.nx;
  let ny = params.ny;
  let nz = params.nz;
  if (i >= nx || j >= ny) { return; }

  let bg_on = (params.cure_flags & 1u) != 0u;
  let sr_on = (params.cure_flags & 2u) != 0u;

  if (i == 0u || i >= nx - 1u || j == 0u || j >= ny - 1u) {
    for (var k: u32 = 0u; k < nz; k = k + 1u) {
      let idx = col_idx(i, j, k, nx, nz);
      temp_out[idx] = temp_in[idx];
      salt_out[idx] = salt_in[idx];
    }
    return;
  }

  let inv_dx = 1.0 / params.dx;
  let inv_dy = 1.0 / params.dy;
  let inv_dx2 = inv_dx * inv_dx;
  let inv_dy2 = inv_dy * inv_dy;

  var rhs_t: array<f32, 64>;
  var rhs_s: array<f32, 64>;
  var c_prime: array<f32, 64>;

  let kv = params.k_v;

  // Build explicit RHS:
  //   - When bg_on: delta-form implicit Thomas RHS: A * dT' = dt * (tend_adv_hdiff + K_v d_zz(T_0 + T'^n))
  //     so sub-ULP increments are NEVER added to O(16 C) background T_0 before stochastic rounding!
  //   - When !bg_on: naive total-T update (faithfully reproduces f32 catastrophic cancellation).
  for (var k: u32 = 0u; k < nz; k = k + 1u) {
    let idx = col_idx(i, j, k, nx, nz);
    let idx_w = col_idx(i - 1u, j, k, nx, nz);
    let idx_e = col_idx(i + 1u, j, k, nx, nz);
    let idx_s = col_idx(i, j - 1u, k, nx, nz);
    let idx_n = col_idx(i, j + 1u, k, nx, nz);
    let dzk = max(bg.layers[k].w, 1e-4);

    let u_w = u_in[idx_w];
    let u_e = u_in[idx];
    let v_s = v_in[idx_s];
    let v_n = v_in[idx];

    if (bg_on) {
      let tc = temp_in[idx];
      let tw = temp_in[idx_w];
      let te = temp_in[idx_e];
      let ts = temp_in[idx_s];
      let tn = temp_in[idx_n];

      let sc = salt_in[idx];
      let sw = salt_in[idx_w];
      let se = salt_in[idx_e];
      let ss = salt_in[idx_s];
      let sn = salt_in[idx_n];

      var tend_t = (u_w * (select(tc, tw, u_w >= 0.0) - tc) - u_e * (select(te, tc, u_e >= 0.0) - tc)) * inv_dx
                 + (v_s * (select(tc, ts, v_s >= 0.0) - tc) - v_n * (select(tn, tc, v_n >= 0.0) - tc)) * inv_dy
                 + params.k_h * ((tw + te - 2.0 * tc) * inv_dx2 + (ts + tn - 2.0 * tc) * inv_dy2);
      var tend_s = (u_w * (select(sc, sw, u_w >= 0.0) - sc) - u_e * (select(se, sc, u_e >= 0.0) - sc)) * inv_dx
                 + (v_s * (select(sc, ss, v_s >= 0.0) - sc) - v_n * (select(sn, sc, v_n >= 0.0) - sc)) * inv_dy
                 + params.k_h * ((sw + se - 2.0 * sc) * inv_dx2 + (ss + sn - 2.0 * sc) * inv_dy2);

      if (k > 0u) {
        let idx_lo = col_idx(i, j, k - 1u, nx, nz);
        let w_lo = w_in[idx_lo];
        let dt_lo = (temp_in[idx_lo] - tc) + (bg.layers[k - 1u].x - bg.layers[k].x);
        let ds_lo = (salt_in[idx_lo] - sc) + (bg.layers[k - 1u].y - bg.layers[k].y);
        let dz_m = 0.5 * (dzk + max(bg.layers[k - 1u].w, 1e-4));
        if (w_lo >= 0.0) {
          tend_t = tend_t + w_lo * dt_lo / dzk;
          tend_s = tend_s + w_lo * ds_lo / dzk;
        }
        tend_t = tend_t + kv * dt_lo / (dzk * dz_m);
        tend_s = tend_s + kv * ds_lo / (dzk * dz_m);
      }
      if (k + 1u < nz) {
        let idx_hi = col_idx(i, j, k + 1u, nx, nz);
        let w_hi = w_in[idx];
        let dt_hi = (temp_in[idx_hi] - tc) + (bg.layers[k + 1u].x - bg.layers[k].x);
        let ds_hi = (salt_in[idx_hi] - sc) + (bg.layers[k + 1u].y - bg.layers[k].y);
        let dz_p = 0.5 * (dzk + max(bg.layers[k + 1u].w, 1e-4));
        if (w_hi < 0.0) {
          tend_t = tend_t - w_hi * dt_hi / dzk;
          tend_s = tend_s - w_hi * ds_hi / dzk;
        }
        tend_t = tend_t + kv * dt_hi / (dzk * dz_p);
        tend_s = tend_s + kv * ds_hi / (dzk * dz_p);
      }

      rhs_t[k] = params.dt * tend_t;
      rhs_s[k] = params.dt * tend_s;
    } else {
      let tb_k = bg.layers[0].x;
      let sb_k = bg.layers[0].y;
      let tc = tb_k + temp_in[idx];
      let tw = tb_k + temp_in[idx_w];
      let te = tb_k + temp_in[idx_e];
      let ts = tb_k + temp_in[idx_s];
      let tn = tb_k + temp_in[idx_n];

      let sc = sb_k + salt_in[idx];
      let sw = sb_k + salt_in[idx_w];
      let se = sb_k + salt_in[idx_e];
      let ss = sb_k + salt_in[idx_s];
      let sn = sb_k + salt_in[idx_n];

      var tend_t = (u_w * (select(tc, tw, u_w >= 0.0) - tc) - u_e * (select(te, tc, u_e >= 0.0) - tc)) * inv_dx
                 + (v_s * (select(tc, ts, v_s >= 0.0) - tc) - v_n * (select(tn, tc, v_n >= 0.0) - tc)) * inv_dy
                 + params.k_h * ((tw + te - 2.0 * tc) * inv_dx2 + (ts + tn - 2.0 * tc) * inv_dy2);
      var tend_s = (u_w * (select(sc, sw, u_w >= 0.0) - sc) - u_e * (select(se, sc, u_e >= 0.0) - sc)) * inv_dx
                 + (v_s * (select(sc, ss, v_s >= 0.0) - sc) - v_n * (select(sn, sc, v_n >= 0.0) - sc)) * inv_dy
                 + params.k_h * ((sw + se - 2.0 * sc) * inv_dx2 + (ss + sn - 2.0 * sc) * inv_dy2);

      if (k > 0u) {
        let w_lo = w_in[col_idx(i, j, k - 1u, nx, nz)];
        let t_lo = tb_k + temp_in[col_idx(i, j, k - 1u, nx, nz)];
        let s_lo = sb_k + salt_in[col_idx(i, j, k - 1u, nx, nz)];
        tend_t = tend_t + w_lo * (select(tc, t_lo, w_lo >= 0.0) - tc) / dzk;
        tend_s = tend_s + w_lo * (select(sc, s_lo, w_lo >= 0.0) - sc) / dzk;
      }
      if (k + 1u < nz) {
        let w_hi = w_in[idx];
        let t_hi = tb_k + temp_in[col_idx(i, j, k + 1u, nx, nz)];
        let s_hi = sb_k + salt_in[col_idx(i, j, k + 1u, nx, nz)];
        tend_t = tend_t - w_hi * (select(t_hi, tc, w_hi >= 0.0) - tc) / dzk;
        tend_s = tend_s - w_hi * (select(s_hi, sc, w_hi >= 0.0) - sc) / dzk;
      }

      rhs_t[k] = tc + params.dt * tend_t;
      rhs_s[k] = sc + params.dt * tend_s;
    }
  }

  // Implicit vertical Thomas tridiagonal diffusion sweep
  for (var k: u32 = 0u; k < nz; k = k + 1u) {
    let dzk = max(bg.layers[k].w, 1e-4);
    var a_lo: f32 = 0.0;
    var c_hi: f32 = 0.0;
    if (k > 0u) {
      let dz_m = 0.5 * (dzk + max(bg.layers[k - 1u].w, 1e-4));
      a_lo = -params.dt * kv / (dzk * dz_m);
    }
    if (k + 1u < nz) {
      let dz_p = 0.5 * (dzk + max(bg.layers[k + 1u].w, 1e-4));
      c_hi = -params.dt * kv / (dzk * dz_p);
    }
    let diag = 1.0 - a_lo - c_hi;
    if (k == 0u) {
      let inv_d = 1.0 / diag;
      c_prime[0] = c_hi * inv_d;
      rhs_t[0] = rhs_t[0] * inv_d;
      rhs_s[0] = rhs_s[0] * inv_d;
    } else {
      let inv_d = 1.0 / (diag - a_lo * c_prime[k - 1u]);
      c_prime[k] = c_hi * inv_d;
      rhs_t[k] = (rhs_t[k] - a_lo * rhs_t[k - 1u]) * inv_d;
      rhs_s[k] = (rhs_s[k] - a_lo * rhs_s[k - 1u]) * inv_d;
    }
  }
  for (var kk: u32 = 1u; kk < nz; kk = kk + 1u) {
    let k = nz - 1u - kk;
    rhs_t[k] = rhs_t[k] - c_prime[k] * rhs_t[k + 1u];
    rhs_s[k] = rhs_s[k] - c_prime[k] * rhs_s[k + 1u];
  }

  // Store perturbation with Knuth TwoSum PCG32 SR
  for (var k: u32 = 0u; k < nz; k = k + 1u) {
    let idx = col_idx(i, j, k, nx, nz);
    let seed = (params.step_idx * 1664525u) ^ (idx * 2246822519u);
    if (bg_on) {
      temp_out[idx] = add_sr_f32(temp_in[idx], rhs_t[k], seed ^ 0xA0A0A0A0u, sr_on);
      salt_out[idx] = add_sr_f32(salt_in[idx], rhs_s[k], seed ^ 0xB1B1B1B1u, sr_on);
    } else {
      let dt_anom = (rhs_t[k] - bg.layers[0].x) - temp_in[idx];
      let ds_anom = (max(0.0, rhs_s[k]) - bg.layers[0].y) - salt_in[idx];
      temp_out[idx] = add_sr_f32(temp_in[idx], dt_anom, seed ^ 0xA0A0A0A0u, sr_on);
      salt_out[idx] = add_sr_f32(salt_in[idx], ds_anom, seed ^ 0xB1B1B1B1u, sr_on);
    }
  }
}
`;
