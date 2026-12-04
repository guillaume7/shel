/**
 * Pure TypeScript analytical spectral dispersion & von Neumann stability engine
 * for the SHEL 2D Shallow-Water Equations laboratory.
 *
 * Implements:
 * - Continuous linear inertia-gravity dispersion ω_exact(kx, ky) and Rossby radius R_d
 * - Arakawa A, B, C, D spatial dispersion relations (Arakawa & Lamb 1977)
 * - Phase speed & 4th-order group velocity along axial and diagonal cuts
 * - Exact von Neumann amplification factors |G_phys| and |G_comp| for:
 *   - Leapfrog + Robert-Asselin (γ) with lagged horizontal diffusion
 *   - RK2 / Heun
 *   - Forward Euler
 * - SHEL dimensionless stability diagnostics (CFL, diffusion number, numerical Péclet Pe_num)
 */

import type { ScenarioConfig } from '../../contracts';

export type ArakawaGrid = 'A' | 'B' | 'C' | 'D';
export type TimeScheme = 'leapfrog_asselin' | 'rk2_heun' | 'forward_euler';
export type CutDirection = 'axial' | 'diagonal';
export type StabilityVerdict = 'STABLE' | 'MARGINAL' | 'UNSTABLE';
export type HeatmapFieldKind = 'g_phys' | 'g_comp' | 'phase_error';

export interface DispersionParams {
  /** Time step Δt [s] */
  dt: number;
  /** Grid spacing Δx [m] */
  dx: number;
  /** Mean fluid depth H [m] */
  H: number;
  /** Gravitational acceleration g [m/s^2] */
  g: number;
  /** Coriolis parameter f [s^-1] */
  f: number;
  /** Horizontal eddy viscosity ν [m^2/s] */
  nu: number;
  /** Robert-Asselin filter parameter γ (dimensionless, typically 0..0.25) */
  asselinNu: number;
  /** Characteristic advection speed U [m/s] for Péclet number */
  U: number;
  /** Time integration scheme */
  scheme: TimeScheme;
}

export interface DispersionPoint {
  /** Dimensionless wavenumber θ = k_x Δx ∈ [0, π] */
  theta: number;
  /** θ / π ∈ [0, 1] */
  thetaOverPi: number;
  /** Exact continuous angular frequency ω_exact [rad/s] */
  omegaExact: number;
  /** Numerical angular frequency ω_num [rad/s] */
  omega: number;
  /** ω_num / ω_exact (equals c_p / c_p,exact) */
  cpRatio: number;
  /** c_p / c where c = sqrt(gH) */
  cpOverC: number;
  /** Exact group velocity c_g,exact = ∂ω_exact/∂k [m/s] */
  cgExact: number;
  /** Numerical group velocity c_g = ∂ω_num/∂k [m/s] */
  cg: number;
  /** c_g / c_g,exact */
  cgRatio: number;
  /** c_g / c where c = sqrt(gH) */
  cgOverC: number;
}

export interface ComplexNumber {
  re: number;
  im: number;
}

export interface AmplificationResult {
  /** Physical mode amplification magnitude |G_phys| */
  gPhysAbs: number;
  /** Computational mode amplification magnitude |G_comp| (0 for 1-step schemes) */
  gCompAbs: number;
  /** Maximum amplification factor max(|G_phys|, |G_comp|) */
  maxAbs: number;
  /** Complex physical root G_phys */
  gPhys: ComplexNumber;
  /** Complex computational root G_comp */
  gComp: ComplexNumber;
}

export interface StabilitySummary {
  /** Gravity wave phase speed c = sqrt(gH) [m/s] */
  c: number;
  /** Barotropic Rossby deformation radius R_d = sqrt(gH) / |f| [m] (Infinity if f = 0) */
  rd: number;
  /** Grid resolution relative to Rossby radius R_d / Δx */
  rdOverDx: number;
  /** 1D gravity-wave Courant number c Δt / Δx */
  cfl: number;
  /** 2D diagonal Courant number sqrt(2) c Δt / Δx */
  cfl2d: number;
  /** Viscous diffusion number ν Δt / Δx^2 */
  diffusionNumber: number;
  /** SHEL numerical Péclet number Pe_num = U Δx / (2 ν) */
  pecletNumber: number;
  /** Peak |G_phys| over (θ_x, θ_y) ∈ [0, π]^2 */
  gPhysMax: number;
  /** Peak |G_comp| over (θ_x, θ_y) ∈ [0, π]^2 */
  gCompMax: number;
  /** Peak max(|G_phys|, |G_comp|) over (θ_x, θ_y) ∈ [0, π]^2 */
  gMax: number;
  /** Characteristic energy half-life in time steps (if damped, else null) */
  energyHalfLifeSteps: number | null;
  /** Overall von Neumann stability verdict */
  verdict: StabilityVerdict;
}

export interface HeatmapGrid {
  resolution: number;
  field: HeatmapFieldKind;
  /** Row-major (iy * resolution + ix) values for θ_x, θ_y ∈ [0, π] */
  values: Float64Array;
  minVal: number;
  maxVal: number;
  /** Fraction of (θ_x, θ_y) cells with |G| > 1.0005 (only meaningful for g_phys / g_comp) */
  unstableFraction: number;
}

export const DEFAULT_DISPERSION_PARAMS: DispersionParams = {
  dt: 12,
  dx: 1000,
  H: 50,
  g: 9.81,
  f: 1e-4,
  nu: 10,
  asselinNu: 0.05,
  U: 0.5,
  scheme: 'leapfrog_asselin',
};

/**
 * Extract analytical dispersion parameters from an active SHEL ScenarioConfig.
 */
export function paramsFromScenario(scenario: ScenarioConfig): DispersionParams {
  let meanH = 50;
  if (scenario.bathymetry.customDepth && scenario.bathymetry.customDepth.length > 0) {
    let sum = 0;
    let count = 0;
    for (const d of scenario.bathymetry.customDepth) {
      if (Number.isFinite(d) && d > 0) {
        sum += d;
        count += 1;
      }
    }
    if (count > 0) meanH = sum / count;
  } else {
    const p = scenario.bathymetry.params;
    const candidate = p.depth ?? p.h0 ?? p.maxDepth ?? p.meanDepth ?? p.depthMax;
    if (typeof candidate === 'number' && Number.isFinite(candidate) && candidate > 0) {
      meanH = candidate;
    }
  }

  const uCandidate =
    scenario.backgroundInflow?.enabled
      ? Math.abs(scenario.backgroundInflow.u0)
      : Math.abs(
          scenario.initialVelocity.params.u0 ??
            scenario.initialVelocity.params.speed ??
            scenario.initialVelocity.params.amplitude ??
            0.5,
        );

  const scheme: TimeScheme =
    scenario.time.integrator === 'rk2_heun' ? 'rk2_heun' : 'leapfrog_asselin';

  return {
    dt: Math.max(0.05, scenario.time.dt),
    dx: Math.max(1, scenario.grid.dx),
    H: Math.max(0.5, meanH),
    g: scenario.physics.gravity > 0 ? scenario.physics.gravity : 9.81,
    f: scenario.physics.coriolis.enabled ? scenario.physics.coriolis.f0 : 0,
    nu: scenario.physics.viscosity.enabled ? Math.max(0, scenario.physics.viscosity.nu) : 0,
    asselinNu: Math.max(0, Math.min(0.45, scenario.time.asselinNu)),
    U: uCandidate > 0 ? uCandidate : 0.5,
    scheme,
  };
}

// ---------------------------------------------------------------------------
// Complex Arithmetic Helpers
// ---------------------------------------------------------------------------

function cAdd(a: ComplexNumber, b: ComplexNumber): ComplexNumber {
  return { re: a.re + b.re, im: a.im + b.im };
}

function cSub(a: ComplexNumber, b: ComplexNumber): ComplexNumber {
  return { re: a.re - b.re, im: a.im - b.im };
}

function cMul(a: ComplexNumber, b: ComplexNumber): ComplexNumber {
  return {
    re: a.re * b.re - a.im * b.im,
    im: a.re * b.im + a.im * b.re,
  };
}

function cScale(a: ComplexNumber, s: number): ComplexNumber {
  return { re: a.re * s, im: a.im * s };
}

function cAbs(a: ComplexNumber): number {
  return Math.hypot(a.re, a.im);
}

/** Principal complex square root with Re(sqrt(z)) >= 0. */
function cSqrt(z: ComplexNumber): ComplexNumber {
  const r = Math.hypot(z.re, z.im);
  if (r === 0) return { re: 0, im: 0 };
  const re = Math.sqrt(Math.max(0, 0.5 * (r + z.re)));
  const imMag = Math.sqrt(Math.max(0, 0.5 * (r - z.re)));
  const im = z.im < 0 ? -imMag : imMag;
  return { re, im };
}

function cExp(z: ComplexNumber): ComplexNumber {
  const er = Math.exp(z.re);
  return { re: er * Math.cos(z.im), im: er * Math.sin(z.im) };
}

// ---------------------------------------------------------------------------
// Exact & Arakawa A/B/C/D Spatial Dispersion Relations
// ---------------------------------------------------------------------------

/** External gravity-wave speed c = sqrt(g H) [m/s]. */
export function gravityWaveSpeed(g: number, H: number): number {
  return Math.sqrt(Math.max(0, g * H));
}

/** Barotropic Rossby deformation radius R_d = sqrt(g H) / |f| [m]. */
export function rossbyRadius(f: number, g: number, H: number): number {
  const fAbs = Math.abs(f);
  if (fAbs < 1e-12) return Infinity;
  return gravityWaveSpeed(g, H) / fAbs;
}

/**
 * Exact continuous linear inertia-gravity dispersion relation:
 *   ω_exact(k_x, k_y) = sqrt(f^2 + g H (k_x^2 + k_y^2))
 */
export function omegaExact(kx: number, ky: number, f: number, g: number, H: number): number {
  const k2 = kx * kx + ky * ky;
  return Math.sqrt(Math.max(0, f * f + g * H * k2));
}

/**
 * Arakawa A, B, C, D spatial dispersion relations (Arakawa & Lamb 1977;
 * Cushman-Roisin & Beckers Ch. 9) parameterized by dimensionless wavenumbers
 * θ_x = k_x Δx, θ_y = k_y Δy, Coriolis f, and Rossby resolution ratio R_d / Δx.
 */
export function omegaArakawa(
  grid: ArakawaGrid,
  thetaX: number,
  thetaY: number,
  f: number,
  rdOverDx: number,
): number {
  const fAbs = Math.abs(f);
  const r2 = rdOverDx * rdOverDx;
  const sx = Math.sin(0.5 * thetaX);
  const cx = Math.cos(0.5 * thetaX);
  const sy = Math.sin(0.5 * thetaY);
  const cy = Math.cos(0.5 * thetaY);

  let ratio2 = 0;
  switch (grid) {
    case 'A': {
      const sTx = Math.sin(thetaX);
      const sTy = Math.sin(thetaY);
      ratio2 = 1 + r2 * (sTx * sTx + sTy * sTy);
      break;
    }
    case 'B': {
      ratio2 = 1 + 4 * r2 * (sx * sx * cy * cy + cx * cx * sy * sy);
      break;
    }
    case 'C': {
      ratio2 = cx * cx * cy * cy + 4 * r2 * (sx * sx + sy * sy);
      break;
    }
    case 'D': {
      const sTx = Math.sin(thetaX);
      const sTy = Math.sin(thetaY);
      ratio2 = cx * cx * cy * cy + r2 * (sTx * sTx * cy * cy + sTy * sTy * cx * cx);
      break;
    }
  }

  return fAbs * Math.sqrt(Math.max(0, ratio2));
}

/**
 * Physical-unit form of Arakawa A/B/C/D dispersion that remains well-defined
 * even when f = 0 (pure non-rotating gravity waves where R_d = ∞).
 */
export function omegaArakawaPhysical(
  grid: ArakawaGrid,
  thetaX: number,
  thetaY: number,
  f: number,
  c: number,
  dx: number,
): number {
  const f2 = f * f;
  const cOverDx2 = (c / dx) * (c / dx);
  const sx = Math.sin(0.5 * thetaX);
  const cx = Math.cos(0.5 * thetaX);
  const sy = Math.sin(0.5 * thetaY);
  const cy = Math.cos(0.5 * thetaY);

  let omega2 = 0;
  switch (grid) {
    case 'A': {
      const sTx = Math.sin(thetaX);
      const sTy = Math.sin(thetaY);
      omega2 = f2 + cOverDx2 * (sTx * sTx + sTy * sTy);
      break;
    }
    case 'B': {
      omega2 = f2 + 4 * cOverDx2 * (sx * sx * cy * cy + cx * cx * sy * sy);
      break;
    }
    case 'C': {
      omega2 = f2 * cx * cx * cy * cy + 4 * cOverDx2 * (sx * sx + sy * sy);
      break;
    }
    case 'D': {
      const sTx = Math.sin(thetaX);
      const sTy = Math.sin(thetaY);
      omega2 = f2 * cx * cx * cy * cy + cOverDx2 * (sTx * sTx * cy * cy + sTy * sTy * cx * cx);
      break;
    }
  }

  return Math.sqrt(Math.max(0, omega2));
}

/**
 * Exact continuous group velocity magnitude c_g,exact = ∂ω_exact / ∂k = (g H k) / ω_exact.
 */
export function groupVelocityExact(k: number, f: number, g: number, H: number): number {
  const kAbs = Math.abs(k);
  if (kAbs < 1e-15) {
    return Math.abs(f) < 1e-12 ? gravityWaveSpeed(g, H) : 0;
  }
  const w = omegaExact(kAbs, 0, f, g, H);
  return w > 0 ? (g * H * kAbs) / w : 0;
}

/**
 * Numerical group velocity c_g = ∂ω / ∂k along an axial (θ_y = 0) or diagonal (θ_x = θ_y) cut,
 * computed via 4th-order central finite difference in θ.
 */
export function groupVelocityArakawa(
  grid: ArakawaGrid,
  theta: number,
  direction: CutDirection,
  f: number,
  c: number,
  dx: number,
): number {
  const h = 1e-4;
  const evalW = (t: number) =>
    direction === 'axial'
      ? omegaArakawaPhysical(grid, t, 0, f, c, dx)
      : omegaArakawaPhysical(grid, t, t, f, c, dx);

  // Near θ = 0 with f = 0, ω(t) has a |t| cusp at 0; use right-sided 4th-order stencil.
  if (theta < 2 * h && Math.abs(f) < 1e-12) {
    const w0 = evalW(theta);
    const w1 = evalW(theta + h);
    const w2 = evalW(theta + 2 * h);
    const w3 = evalW(theta + 3 * h);
    const w4 = evalW(theta + 4 * h);
    const dOmegaDTheta = (-25 * w0 + 48 * w1 - 36 * w2 + 16 * w3 - 3 * w4) / (12 * h);
    const scale = direction === 'diagonal' ? Math.SQRT2 : 1;
    return (dOmegaDTheta * dx) / scale;
  }

  const wm2 = evalW(theta - 2 * h);
  const wm1 = evalW(theta - h);
  const wp1 = evalW(theta + h);
  const wp2 = evalW(theta + 2 * h);
  const dOmegaDTheta = (-wp2 + 8 * wp1 - 8 * wm1 + wm2) / (12 * h);
  const scale = direction === 'diagonal' ? Math.SQRT2 : 1;
  return (dOmegaDTheta * dx) / scale;
}

/**
 * Sample 1D dispersion curves (ω, c_p, c_g) over θ ∈ [0, π] along an axial or diagonal cut.
 */
export function computeDispersionCut(
  grid: ArakawaGrid,
  direction: CutDirection,
  params: Pick<DispersionParams, 'dx' | 'H' | 'g' | 'f'>,
  numPoints = 128,
): DispersionPoint[] {
  const c = gravityWaveSpeed(params.g, params.H);
  const scale = direction === 'diagonal' ? Math.SQRT2 : 1;
  const points: DispersionPoint[] = [];

  for (let i = 0; i <= numPoints; i += 1) {
    const theta = (i / numPoints) * Math.PI;
    const tx = theta;
    const ty = direction === 'diagonal' ? theta : 0;
    const kx = tx / params.dx;
    const ky = ty / params.dx;
    const k = (scale * theta) / params.dx;

    const wEx = omegaExact(kx, ky, params.f, params.g, params.H);
    const wNum = omegaArakawaPhysical(grid, tx, ty, params.f, c, params.dx);

    const cpRatio = wEx > 1e-15 ? wNum / wEx : 1;
    const cpOverC =
      k > 1e-12 && c > 1e-12 ? wNum / (k * c) : Math.abs(params.f) < 1e-12 ? 1 : 0;

    const cgEx = groupVelocityExact(k, params.f, params.g, params.H);
    const cgNum = groupVelocityArakawa(grid, theta, direction, params.f, c, params.dx);

    const cgRatio =
      Math.abs(cgEx) > 1e-12
        ? cgNum / cgEx
        : Math.abs(cgNum) < 1e-12
          ? 1
          : 0;
    const cgOverC = c > 1e-12 ? cgNum / c : 0;

    points.push({
      theta,
      thetaOverPi: theta / Math.PI,
      omegaExact: wEx,
      omega: wNum,
      cpRatio,
      cpOverC,
      cgExact: cgEx,
      cg: cgNum,
      cgRatio,
      cgOverC,
    });
  }

  return points;
}

// ---------------------------------------------------------------------------
// Exact von Neumann Amplification Factors |G_phys| and |G_comp|
// ---------------------------------------------------------------------------

/**
 * Discrete 5-point 2D Laplacian eigenvalue k_eff^2 = (4/Δx^2) (sin^2(θ_x/2) + sin^2(θ_y/2)).
 */
export function discreteLaplacianK2(thetaX: number, thetaY: number, dx: number): number {
  const sx = Math.sin(0.5 * thetaX);
  const sy = Math.sin(0.5 * thetaY);
  return (4 / (dx * dx)) * (sx * sx + sy * sy);
}

/**
 * Exact von Neumann amplification factors for Leapfrog + Robert-Asselin filter (γ):
 *
 *   P^{n+1} = a * P~^{n-1} + 2 μ_osc P^n,    where a = 1 - 2 σ Δt (lagged diffusion), μ_osc = -i ω Δt
 *   P~^n    = P^n + γ (P~^{n-1} - 2 P^n + P^{n+1})
 *
 * Companion matrix characteristic polynomial:
 *   G^2 - B G + C = 0
 *   B = 2 μ_osc + γ (1 + a)
 *   C = 2 γ μ_osc - a (1 - 2 γ)
 *
 * For σ = 0 (a = 1), this reduces identically to:
 *   G^2 - 2 (μ + γ) G + (2 γ - 1 + 2 γ μ) = 0
 * with discriminant Δ = 4 ((1 - γ)^2 - (ω Δt)^2).
 */
export function leapfrogAsselinAmplification(
  omega: number,
  sigma: number,
  dt: number,
  gamma: number,
): AmplificationResult {
  const alpha = omega * dt;
  const a = 1 - 2 * sigma * dt;
  const mu: ComplexNumber = { re: 0, im: -alpha };

  const B: ComplexNumber = {
    re: gamma * (1 + a),
    im: -2 * alpha,
  };
  const C: ComplexNumber = {
    re: -a * (1 - 2 * gamma),
    im: -2 * gamma * alpha,
  };

  // Discriminant D = B^2 - 4 C
  const D = cSub(cMul(B, B), cScale(C, 4));
  const sqrtD = cSqrt(D);

  const r1 = cScale(cAdd(B, sqrtD), 0.5);
  const r2 = cScale(cSub(B, sqrtD), 0.5);

  // Identify the physical branch by proximity to exact exp((-iω - σ)Δt)
  const gExact = cExp({ re: -sigma * dt, im: -alpha });
  const d1 = cAbs(cSub(r1, gExact));
  const d2 = cAbs(cSub(r2, gExact));

  // Ensure smooth branch tracking: r1 uses +sqrtD (Re >= 0) which is physical in the stable region
  const gPhys = d1 <= d2 ? r1 : r2;
  const gComp = d1 <= d2 ? r2 : r1;

  // For pure oscillatory stable regime with Re(D) >= 0, r1 is guaranteed physical;
  // notice d1 <= d2 holds whenever |α| <= 1 - γ and σΔt < 0.5.
  void mu;

  const gPhysAbs = cAbs(gPhys);
  const gCompAbs = cAbs(gComp);

  return {
    gPhysAbs,
    gCompAbs,
    maxAbs: Math.max(gPhysAbs, gCompAbs),
    gPhys,
    gComp,
  };
}

/**
 * RK2 / Heun amplification factor:
 *   G(z) = 1 + z + 0.5 z^2,   z = (-i ω - σ) Δt
 */
export function rk2HeunAmplification(omega: number, sigma: number, dt: number): AmplificationResult {
  const z: ComplexNumber = { re: -sigma * dt, im: -omega * dt };
  const z2 = cMul(z, z);
  const gPhys: ComplexNumber = {
    re: 1 + z.re + 0.5 * z2.re,
    im: z.im + 0.5 * z2.im,
  };
  const gPhysAbs = cAbs(gPhys);
  return {
    gPhysAbs,
    gCompAbs: 0,
    maxAbs: gPhysAbs,
    gPhys,
    gComp: { re: 0, im: 0 },
  };
}

/**
 * Forward Euler amplification factor:
 *   G(z) = 1 + z,   z = (-i ω - σ) Δt
 */
export function forwardEulerAmplification(
  omega: number,
  sigma: number,
  dt: number,
): AmplificationResult {
  const gPhys: ComplexNumber = {
    re: 1 - sigma * dt,
    im: -omega * dt,
  };
  const gPhysAbs = cAbs(gPhys);
  return {
    gPhysAbs,
    gCompAbs: 0,
    maxAbs: gPhysAbs,
    gPhys,
    gComp: { re: 0, im: 0 },
  };
}

/**
 * Dispatch von Neumann amplification calculation for the selected time scheme.
 */
export function amplificationFactor(
  scheme: TimeScheme,
  omega: number,
  sigma: number,
  dt: number,
  gamma = 0,
): AmplificationResult {
  switch (scheme) {
    case 'leapfrog_asselin':
      return leapfrogAsselinAmplification(omega, sigma, dt, gamma);
    case 'rk2_heun':
      return rk2HeunAmplification(omega, sigma, dt);
    case 'forward_euler':
      return forwardEulerAmplification(omega, sigma, dt);
  }
}

// ---------------------------------------------------------------------------
// SHEL Dimensionless Numbers, 2D Heatmap & Stability Verdict
// ---------------------------------------------------------------------------

/** SHEL numerical Péclet number Pe_num = |U| Δx / (2 ν). */
export function computePecletNumber(U: number, dx: number, nu: number): number {
  if (nu <= 0) return Infinity;
  return (Math.abs(U) * dx) / (2 * nu);
}

/** 1D gravity-wave Courant number CFL = c Δt / Δx. */
export function computeCfl(c: number, dt: number, dx: number): number {
  return dx > 0 ? (c * dt) / dx : Infinity;
}

/** Explicit horizontal viscous diffusion number D_ν = ν Δt / Δx^2. */
export function computeDiffusionNumber(nu: number, dt: number, dx: number): number {
  return dx > 0 ? (nu * dt) / (dx * dx) : Infinity;
}

/**
 * Energy half-life in time steps for a damped mode with amplification factor |G| < 1:
 *   |G|^{2 N_{1/2}} = 1/2  =>  N_{1/2} = ln(0.5) / (2 ln(|G|))
 */
export function computeEnergyHalfLifeSteps(gAmp: number): number | null {
  if (!Number.isFinite(gAmp) || gAmp <= 0 || gAmp >= 0.9999999) return null;
  return Math.log(0.5) / (2 * Math.log(gAmp));
}

/**
 * Evaluate a 2D spectral grid over (θ_x, θ_y) ∈ [0, π]^2 for the VonNeumannHeatmap.
 */
export function computeHeatmapGrid(
  params: DispersionParams,
  grid: ArakawaGrid,
  field: HeatmapFieldKind,
  resolution = 64,
): HeatmapGrid {
  const c = gravityWaveSpeed(params.g, params.H);
  const values = new Float64Array(resolution * resolution);
  let minVal = Infinity;
  let maxVal = -Infinity;
  let unstableCount = 0;

  for (let iy = 0; iy < resolution; iy += 1) {
    const thetaY = (iy / (resolution - 1)) * Math.PI;
    for (let ix = 0; ix < resolution; ix += 1) {
      const thetaX = (ix / (resolution - 1)) * Math.PI;
      const wNum = omegaArakawaPhysical(grid, thetaX, thetaY, params.f, c, params.dx);
      const sigma = params.nu * discreteLaplacianK2(thetaX, thetaY, params.dx);

      let val = 0;
      if (field === 'phase_error') {
        const wEx = omegaExact(
          thetaX / params.dx,
          thetaY / params.dx,
          params.f,
          params.g,
          params.H,
        );
        val = wEx > 1e-15 ? Math.abs(wNum / wEx - 1) : 0;
      } else {
        const amp = amplificationFactor(params.scheme, wNum, sigma, params.dt, params.asselinNu);
        val = field === 'g_phys' ? amp.gPhysAbs : amp.gCompAbs;
        if (val > 1.0005) unstableCount += 1;
      }

      values[iy * resolution + ix] = val;
      if (val < minVal) minVal = val;
      if (val > maxVal) maxVal = val;
    }
  }

  return {
    resolution,
    field,
    values,
    minVal: Number.isFinite(minVal) ? minVal : 0,
    maxVal: Number.isFinite(maxVal) ? maxVal : 0,
    unstableFraction: unstableCount / (resolution * resolution),
  };
}

/**
 * Compute full stability summary and verdict for the current parameters on the chosen grid.
 */
export function computeStabilitySummary(
  params: DispersionParams,
  grid: ArakawaGrid = 'C',
  resolution = 48,
): StabilitySummary {
  const c = gravityWaveSpeed(params.g, params.H);
  const rd = rossbyRadius(params.f, params.g, params.H);
  const rdOverDx = Number.isFinite(rd) && params.dx > 0 ? rd / params.dx : Infinity;
  const cfl = computeCfl(c, params.dt, params.dx);
  const cfl2d = cfl * Math.SQRT2;
  const diffusionNumber = computeDiffusionNumber(params.nu, params.dt, params.dx);
  const pecletNumber = computePecletNumber(params.U, params.dx, params.nu);

  let gPhysMax = 0;
  let gCompMax = 0;
  let gMax = 0;

  for (let iy = 0; iy < resolution; iy += 1) {
    const thetaY = (iy / (resolution - 1)) * Math.PI;
    for (let ix = 0; ix < resolution; ix += 1) {
      const thetaX = (ix / (resolution - 1)) * Math.PI;
      const wNum = omegaArakawaPhysical(grid, thetaX, thetaY, params.f, c, params.dx);
      const sigma = params.nu * discreteLaplacianK2(thetaX, thetaY, params.dx);
      const amp = amplificationFactor(params.scheme, wNum, sigma, params.dt, params.asselinNu);
      if (amp.gPhysAbs > gPhysMax) gPhysMax = amp.gPhysAbs;
      if (amp.gCompAbs > gCompMax) gCompMax = amp.gCompAbs;
      if (amp.maxAbs > gMax) gMax = amp.maxAbs;
    }
  }

  // Representative mid-spectrum physical mode (θ_x = π/2, θ_y = 0) for energy half-life
  const wMid = omegaArakawaPhysical(grid, Math.PI * 0.5, 0, params.f, c, params.dx);
  const sigmaMid = params.nu * discreteLaplacianK2(Math.PI * 0.5, 0, params.dx);
  const ampMid = amplificationFactor(params.scheme, wMid, sigmaMid, params.dt, params.asselinNu);
  const energyHalfLifeSteps = computeEnergyHalfLifeSteps(ampMid.gPhysAbs);

  let verdict: StabilityVerdict = 'STABLE';
  if (!Number.isFinite(gMax) || gMax > 1.0005) {
    verdict = 'UNSTABLE';
  } else if (
    gMax > 0.9995 &&
    (cfl2d >= 0.6 ||
      diffusionNumber >= 0.1 ||
      (params.scheme === 'leapfrog_asselin' && params.asselinNu < 1e-4))
  ) {
    verdict = 'MARGINAL';
  }

  return {
    c,
    rd,
    rdOverDx,
    cfl,
    cfl2d,
    diffusionNumber,
    pecletNumber,
    gPhysMax,
    gCompMax,
    gMax,
    energyHalfLifeSteps,
    verdict,
  };
}
