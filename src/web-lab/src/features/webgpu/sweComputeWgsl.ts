/**
 * Production WGSL (WebGPU Shading Language) Compute Shaders for 2D Shallow-Water Equations
 * on a staggered Arakawa C-grid using Forward-Backward time stepping (`@workgroup_size(16, 16)`).
 *
 * Compiles natively via the browser to:
 * - SPIR-V / Vulkan (Linux, Android: NVIDIA, AMD, Intel)
 * - DXIL / Direct3D 12 (Windows)
 * - MSL / Metal (macOS, iOS: Apple Silicon)
 */

export const SWE_PARAMS_STRUCT_WGSL = `
struct SweParams {
  nx: u32,
  ny: u32,
  dx: f32,
  dy: f32,
  dt: f32,
  g: f32,
  f0: f32,
  drag: f32,
  nu: f32,
  depth0: f32,
  spongeWidth: f32,
  _pad: f32,
};
`;

export const SWE_MOMENTUM_WGSL = `
${SWE_PARAMS_STRUCT_WGSL}

@group(0) @binding(0) var<uniform> p: SweParams;
@group(0) @binding(1) var<storage, read> eta: array<f32>;
@group(0) @binding(2) var<storage, read> uIn: array<f32>;
@group(0) @binding(3) var<storage, read> vIn: array<f32>;
@group(0) @binding(4) var<storage, read_write> uOut: array<f32>;
@group(0) @binding(5) var<storage, read_write> vOut: array<f32>;

@compute @workgroup_size(16, 16)
fn step_momentum(@builtin(global_invocation_id) gid: vec3<u32>) {
  let i = gid.x;
  let j = gid.y;
  if (i >= p.nx || j >= p.ny) { return; }
  let idx = j * p.nx + i;

  // Closed reflective boundary faces
  if (i == 0u || i >= p.nx - 1u || j == 0u || j >= p.ny - 1u) {
    uOut[idx] = 0.0;
    vOut[idx] = 0.0;
    return;
  }

  let idxL = idx - 1u;
  let idxR = idx + 1u;
  let idxS = idx - p.nx;
  let idxN = idx + p.nx;

  // Pressure gradient (-g * grad eta)
  let dEtaDx = (eta[idxR] - eta[idx]) / p.dx;
  let dEtaDy = (eta[idxN] - eta[idx]) / p.dy;

  // Coriolis (+f * v_bar, -f * u_bar)
  let vBar = 0.25 * (vIn[idx] + vIn[idxR] + vIn[idxS] + vIn[idxS + 1u]);
  let uBar = 0.25 * (uIn[idx] + uIn[idxL] + uIn[idxN] + uIn[idxN - 1u]);

  // Laplacian viscosity
  let lapU = (uIn[idxL] + uIn[idxR] - 2.0 * uIn[idx]) / (p.dx * p.dx)
           + (uIn[idxS] + uIn[idxN] - 2.0 * uIn[idx]) / (p.dy * p.dy);
  let lapV = (vIn[idxL] + vIn[idxR] - 2.0 * vIn[idx]) / (p.dx * p.dx)
           + (vIn[idxS] + vIn[idxN] - 2.0 * vIn[idx]) / (p.dy * p.dy);

  let damp = max(0.0, 1.0 - p.dt * p.drag);
  uOut[idx] = damp * uIn[idx] + p.dt * (-p.g * dEtaDx + p.f0 * vBar + p.nu * lapU);
  vOut[idx] = damp * vIn[idx] + p.dt * (-p.g * dEtaDy - p.f0 * uBar + p.nu * lapV);
}
`;

export const SWE_CONTINUITY_WGSL = `
${SWE_PARAMS_STRUCT_WGSL}

@group(0) @binding(0) var<uniform> p: SweParams;
@group(0) @binding(1) var<storage, read> etaIn: array<f32>;
@group(0) @binding(2) var<storage, read> uCur: array<f32>;
@group(0) @binding(3) var<storage, read> vCur: array<f32>;
@group(0) @binding(4) var<storage, read_write> etaOut: array<f32>;

@compute @workgroup_size(16, 16)
fn step_continuity(@builtin(global_invocation_id) gid: vec3<u32>) {
  let i = gid.x;
  let j = gid.y;
  if (i >= p.nx || j >= p.ny) { return; }
  let idx = j * p.nx + i;

  if (i == 0u || i >= p.nx - 1u || j == 0u || j >= p.ny - 1u) {
    etaOut[idx] = etaIn[idx] * 0.995;
    return;
  }

  let uE = uCur[idx];
  let uW = uCur[idx - 1u];
  let vN = vCur[idx];
  let vS = vCur[idx - p.nx];

  let hTot = max(0.5, p.depth0 + etaIn[idx]);
  let div = (uE - uW) / p.dx + (vN - vS) / p.dy;
  etaOut[idx] = etaIn[idx] - p.dt * hTot * div;
}
`;
