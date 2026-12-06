/**
 * Pure analytical helpers for Two-Layer Reduced-Gravity Baroclinic GFD (Wave 4 Stream B4).
 *
 * Zero DOM/WebGL dependencies so all formulas can be verified directly in unit tests.
 */

import type { ScenarioConfig } from '../../contracts';

export interface UpperDepthValidation {
  valid: boolean;
  h2Min: number;
  maxAllowedH1: number;
  reason?: string;
}

export interface BaroclinicAnalytics {
  /** Reduced gravity g' = g * (rho2 - rho1) / rho2 (m/s^2) */
  gPrime: number;
  /** Barotropic (external) surface gravity wave speed c0 = sqrt(g * (h1 + h2)) (m/s) */
  c0Ms: number;
  /** First-mode baroclinic (internal) gravity wave speed c1 = sqrt(g' * h1 * h2 / (h1 + h2)) (m/s) */
  c1Ms: number;
  /** First baroclinic Rossby deformation radius R_{d,1} = c1 / |f0| (m), or null when non-rotating */
  rd1M: number | null;
  /** Barotropic-to-baroclinic phase speed ratio c0 / c1 (null if c1 == 0) */
  speedRatio: number | null;
  /** Rest lower-layer depth h2_0 = max(0, totalDepth - h1Rest) (m) */
  h2Rest: number;
  /** Validation of upper-layer rest thickness against basin minimum depth */
  depthCheck: UpperDepthValidation;
}

export interface BarotropicCflMetrics {
  c0Ms: number;
  cfl1d: number;
  cfl2d: number;
  maxDepth: number;
}

/**
 * Compute reduced gravity g' = g * (rho2 - rho1) / rho2 (m/s^2).
 */
export function computeReducedGravity(g: number, rho1: number, rho2: number): number {
  if (!Number.isFinite(g) || !Number.isFinite(rho1) || !Number.isFinite(rho2)) return 0;
  if (g <= 0 || rho2 <= 0 || rho2 <= rho1) return 0;
  return (g * (rho2 - rho1)) / rho2;
}

/**
 * Compute external (barotropic) gravity wave speed c0 = sqrt(g * (h1 + h2)) (m/s).
 */
export function computeBarotropicSpeed(g: number, h1: number, h2: number): number {
  const hTotal = h1 + h2;
  if (!Number.isFinite(g) || !Number.isFinite(hTotal) || g <= 0 || hTotal <= 0) return 0;
  return Math.sqrt(g * hTotal);
}

/**
 * Compute first-mode internal (baroclinic) gravity wave speed:
 *   c1 = sqrt(g' * h1 * h2 / (h1 + h2))  (m/s).
 */
export function computeInternalWaveSpeed(gPrime: number, h1: number, h2: number): number {
  const hTotal = h1 + h2;
  if (
    !Number.isFinite(gPrime) ||
    !Number.isFinite(h1) ||
    !Number.isFinite(h2) ||
    gPrime <= 0 ||
    h1 <= 0 ||
    h2 <= 0 ||
    hTotal <= 0
  ) {
    return 0;
  }
  return Math.sqrt((gPrime * h1 * h2) / hTotal);
}

/**
 * Compute first baroclinic Rossby deformation radius R_{d,1} = c1 / |f0| (m).
 * Returns `null` when non-rotating (|f0| <= 1e-12) or c1 <= 0.
 */
export function computeBaroclinicRossbyRadius(c1Ms: number, f0: number): number | null {
  if (!Number.isFinite(c1Ms) || !Number.isFinite(f0) || c1Ms <= 0 || Math.abs(f0) <= 1e-12) {
    return null;
  }
  return c1Ms / Math.abs(f0);
}

/**
 * Validate that upper-layer rest thickness h1_0 strictly lies inside (hMin, minDepth - hMin)
 * so both layers have strictly positive rest thickness across wet cells.
 */
export function validateUpperLayerDepth(
  h1Rest: number,
  minDepth: number,
  hMin = 1e-3,
): UpperDepthValidation {
  const safeHMin = Math.max(1e-6, hMin);
  const maxAllowedH1 = Math.max(0, minDepth - safeHMin);
  const h2Min = minDepth - h1Rest;

  if (!Number.isFinite(h1Rest) || !Number.isFinite(minDepth)) {
    return {
      valid: false,
      h2Min: 0,
      maxAllowedH1,
      reason: 'Layer thickness and basin depth must be finite numbers.',
    };
  }
  if (minDepth <= 2 * safeHMin) {
    return {
      valid: false,
      h2Min,
      maxAllowedH1,
      reason: `Minimum wet depth (${minDepth.toFixed(2)} m) is too shallow for two-layer stratification.`,
    };
  }
  if (h1Rest <= safeHMin) {
    return {
      valid: false,
      h2Min,
      maxAllowedH1,
      reason: `Upper rest depth h₁₀ (${h1Rest.toFixed(2)} m) must exceed h_min (${safeHMin} m).`,
    };
  }
  if (h1Rest >= minDepth - safeHMin) {
    return {
      valid: false,
      h2Min,
      maxAllowedH1,
      reason: `Upper rest depth h₁₀ (${h1Rest.toFixed(1)} m) must be strictly less than minimum basin depth (${minDepth.toFixed(1)} m).`,
    };
  }
  return { valid: true, h2Min, maxAllowedH1 };
}

/**
 * Compute full two-layer baroclinic analytical summary from physical parameters.
 */
export function computeBaroclinicMetrics(params: {
  gravity: number;
  rho1: number;
  rho2: number;
  h1Rest: number;
  totalDepth: number;
  f0: number;
  coriolisEnabled?: boolean;
  hMin?: number;
}): BaroclinicAnalytics {
  const {
    gravity,
    rho1,
    rho2,
    h1Rest,
    totalDepth,
    f0,
    coriolisEnabled = true,
    hMin = 1e-3,
  } = params;

  const depthCheck = validateUpperLayerDepth(h1Rest, totalDepth, hMin);
  const h2Rest = Math.max(0, totalDepth - h1Rest);
  const gPrime = computeReducedGravity(gravity, rho1, rho2);
  const c0Ms = computeBarotropicSpeed(gravity, h1Rest, h2Rest);
  const c1Ms = computeInternalWaveSpeed(gPrime, h1Rest, h2Rest);
  const rd1M = coriolisEnabled ? computeBaroclinicRossbyRadius(c1Ms, f0) : null;
  const speedRatio = c1Ms > 1e-12 ? c0Ms / c1Ms : null;

  return {
    gPrime,
    c0Ms,
    c1Ms,
    rd1M,
    speedRatio,
    h2Rest,
    depthCheck,
  };
}

/**
 * Estimate characteristic minimum and maximum wet depth from a ScenarioConfig bathymetry.
 */
export function estimateScenarioDepthBounds(scenario: ScenarioConfig): {
  minDepth: number;
  maxDepth: number;
} {
  if (scenario.bathymetry.customDepth && scenario.bathymetry.customDepth.length > 0) {
    let minD = Infinity;
    let maxD = -Infinity;
    for (const d of scenario.bathymetry.customDepth) {
      if (Number.isFinite(d) && d > 0) {
        if (d < minD) minD = d;
        if (d > maxD) maxD = d;
      }
    }
    if (Number.isFinite(minD) && Number.isFinite(maxD)) {
      return { minDepth: minD, maxDepth: maxD };
    }
  }
  const p = scenario.bathymetry.params;
  const depth0 = p.depth0 ?? p.depthDeep ?? 100;
  const amp = p.amp ?? 0;
  const minDepth = Math.max(0.1, depth0 - Math.max(0, amp));
  const maxDepth = Math.max(minDepth, depth0 + Math.abs(amp));
  return { minDepth, maxDepth };
}

/**
 * Compute barotropic gravity-wave CFL numbers for a two-layer ScenarioConfig
 * (barotropic mode c0 = sqrt(g * H_max) sets the explicit time-step stability limit).
 */
export function computeBarotropicCfl(scenario: ScenarioConfig): BarotropicCflMetrics {
  const { maxDepth } = estimateScenarioDepthBounds(scenario);
  const etaAmp = Math.max(0, scenario.initialElevation.params.amp ?? 0);
  const hMax = maxDepth + etaAmp;
  const c0Ms = Math.sqrt(Math.max(0, scenario.physics.gravity * hMax));
  const dx = Math.max(1e-6, scenario.grid.dx);
  const dy = Math.max(1e-6, scenario.grid.dy);
  const dt = scenario.time.dt;
  const cfl1d = (c0Ms * dt) / Math.min(dx, dy);
  const cfl2d = c0Ms * dt * Math.sqrt(1 / (dx * dx) + 1 / (dy * dy));
  return { c0Ms, cfl1d, cfl2d, maxDepth: hMax };
}
