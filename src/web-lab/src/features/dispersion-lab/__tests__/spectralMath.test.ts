import { describe, expect, it } from 'vitest';
import { createDefaultScenario } from '../../../contracts';
import {
  amplificationFactor,
  computeCfl,
  computeDiffusionNumber,
  computeDispersionCut,
  computeHeatmapGrid,
  computePecletNumber,
  computeStabilitySummary,
  DEFAULT_DISPERSION_PARAMS,
  forwardEulerAmplification,
  gravityWaveSpeed,
  groupVelocityArakawa,
  leapfrogAsselinAmplification,
  omegaArakawa,
  omegaArakawaPhysical,
  omegaExact,
  paramsFromScenario,
  rk2HeunAmplification,
  rossbyRadius,
  type ArakawaGrid,
} from '../spectralMath';

describe('spectralMath — Arakawa A/B/C/D dispersion & von Neumann stability', () => {
  it('converges to exact continuous ω_exact within < 1e-4 at long waves (θ → 0) for A, B, C, D grids', () => {
    const g = 9.81;
    const H = 50;
    const f = 1e-4;
    const dx = 1000;
    const rd = rossbyRadius(f, g, H);
    const rdOverDx = rd / dx;

    const thetaX = 1e-3;
    const thetaY = 0.5e-3;
    const wExact = omegaExact(thetaX / dx, thetaY / dx, f, g, H);

    const grids: ArakawaGrid[] = ['A', 'B', 'C', 'D'];
    for (const grid of grids) {
      const wGrid = omegaArakawa(grid, thetaX, thetaY, f, rdOverDx);
      const relError = Math.abs(wGrid - wExact) / wExact;
      expect(relError).toBeLessThan(1e-4);

      const wPhys = omegaArakawaPhysical(grid, thetaX, thetaY, f, gravityWaveSpeed(g, H), dx);
      expect(Math.abs(wPhys - wGrid) / wExact).toBeLessThan(1e-12);
    }
  });

  it('exhibits A-grid 2Δx checkerboard trap (c_g = 0 at θ_x = π) while C-grid retains ω_C > f for R_d/Δx > 0.5', () => {
    const g = 9.81;
    const H = 50;
    const f = 1e-4;
    const dx = 1000;
    const c = gravityWaveSpeed(g, H);
    const rdOverDx = rossbyRadius(f, g, H) / dx;
    expect(rdOverDx).toBeGreaterThan(0.5);

    // A-grid at θ_x = π, θ_y = 0: ω_A = f and c_g = 0
    const wA = omegaArakawa('A', Math.PI, 0, f, rdOverDx);
    expect(wA).toBeCloseTo(f, 12);

    const cgA = groupVelocityArakawa('A', Math.PI, 'axial', f, c, dx);
    expect(Math.abs(cgA)).toBeLessThan(1e-10);

    // C-grid at θ_x = π, θ_y = 0: ω_C = 2 * f * (R_d/Δx) > f for R_d/Δx > 0.5
    const wC = omegaArakawa('C', Math.PI, 0, f, rdOverDx);
    expect(wC).toBeGreaterThan(f);
    expect(wC).toBeCloseTo(2 * f * rdOverDx, 12);

    // Even just above the threshold R_d/Δx = 0.6, ω_C > f strictly
    expect(omegaArakawa('C', Math.PI, 0, f, 0.6)).toBeGreaterThan(f);
  });

  it('gives |G_phys| = |G_comp| = 1 for unfiltered Leapfrog (γ = 0) when CFL < 1, and |G| > 1 when CFL > 1', () => {
    // Modal Courant number α = ω Δt
    const stableAlphas = [0.1, 0.5, 0.85, 0.99];
    for (const alpha of stableAlphas) {
      const res = leapfrogAsselinAmplification(alpha, 0, 1.0, 0);
      expect(res.gPhysAbs).toBeCloseTo(1.0, 10);
      expect(res.gCompAbs).toBeCloseTo(1.0, 10);
      expect(res.maxAbs).toBeCloseTo(1.0, 10);
    }

    const unstableAlphas = [1.05, 1.5, 2.0];
    for (const alpha of unstableAlphas) {
      const res = leapfrogAsselinAmplification(alpha, 0, 1.0, 0);
      expect(res.maxAbs).toBeGreaterThan(1.0);
    }
  });

  it('strictly damps |G_comp| < 1 with Robert-Asselin γ = 0.1 while keeping |G_phys| <= 1 inside the stability limit', () => {
    const gamma = 0.1;
    // Stability limit for pure oscillatory Leapfrog + Asselin is |ω Δt| <= 1 - γ = 0.9
    const testAlphas = [0.0, 0.1, 0.4, 0.7, 0.88];
    for (const alpha of testAlphas) {
      const res = leapfrogAsselinAmplification(alpha, 0, 1.0, gamma);
      expect(res.gCompAbs).toBeLessThan(1.0);
      expect(res.gPhysAbs).toBeLessThanOrEqual(1.0 + 1e-12);
    }

    // At α = 0, exact analytical roots are G_phys = 1 and G_comp = 2γ - 1 = -0.8
    const zeroMode = leapfrogAsselinAmplification(0, 0, 1.0, gamma);
    expect(zeroMode.gPhysAbs).toBeCloseTo(1.0, 12);
    expect(zeroMode.gCompAbs).toBeCloseTo(0.8, 12);
  });

  it('computes RK2 / Heun and Forward Euler amplification factors accurately', () => {
    // Forward Euler on pure oscillation (σ = 0): |G| = sqrt(1 + (ω Δt)^2) > 1 unconditionally
    const fe = forwardEulerAmplification(0.5, 0, 1.0);
    expect(fe.gPhysAbs).toBeCloseTo(Math.hypot(1, -0.5), 12);
    expect(fe.gPhysAbs).toBeGreaterThan(1.0);
    expect(fe.gCompAbs).toBe(0);

    // RK2 / Heun on damped wave: G(z) = 1 + z + 0.5 z^2 with z = -0.5 - 0.5i
    // z^2 = 0.5i, so G = 0.5 - 0.25i => |G| = sqrt(0.25 + 0.0625) < 1
    const rk2 = rk2HeunAmplification(0.5, 0.5, 1.0);
    expect(rk2.gPhysAbs).toBeCloseTo(Math.hypot(0.5, -0.25), 12);
    expect(rk2.gPhysAbs).toBeLessThan(1.0);
    expect(rk2.gCompAbs).toBe(0);

    // Dispatch wrapper matches direct call
    const viaDispatch = amplificationFactor('rk2_heun', 0.5, 0.5, 1.0);
    expect(viaDispatch.gPhysAbs).toBeCloseTo(rk2.gPhysAbs, 12);
  });

  it('computes SHEL Péclet, CFL, diffusion number, stability verdict, and scenario sync', () => {
    expect(computePecletNumber(0.5, 1000, 10)).toBeCloseTo(25, 12);
    expect(computePecletNumber(0.5, 1000, 0)).toBe(Infinity);
    expect(computeCfl(20, 10, 1000)).toBeCloseTo(0.2, 12);
    expect(computeDiffusionNumber(10, 10, 1000)).toBeCloseTo(1e-4, 12);

    const stableSummary = computeStabilitySummary(DEFAULT_DISPERSION_PARAMS, 'C', 32);
    expect(stableSummary.verdict).toBe('STABLE');
    expect(stableSummary.gMax).toBeLessThanOrEqual(1.0005);

    const unstableSummary = computeStabilitySummary(
      { ...DEFAULT_DISPERSION_PARAMS, dt: 40 },
      'C',
      32,
    );
    expect(unstableSummary.verdict).toBe('UNSTABLE');
    expect(unstableSummary.gMax).toBeGreaterThan(1.0);

    const scenario = createDefaultScenario();
    const synced = paramsFromScenario(scenario);
    expect(synced.dt).toBe(scenario.time.dt);
    expect(synced.dx).toBe(scenario.grid.dx);

    const cut = computeDispersionCut('C', 'diagonal', synced, 32);
    expect(cut).toHaveLength(33);
    expect(cut[0].theta).toBe(0);
    expect(cut[32].theta).toBeCloseTo(Math.PI, 12);

    const heatmap = computeHeatmapGrid(DEFAULT_DISPERSION_PARAMS, 'C', 'g_phys', 16);
    expect(heatmap.values).toHaveLength(256);
    expect(heatmap.unstableFraction).toBe(0);
  });
});
