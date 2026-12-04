import { describe, expect, it } from 'vitest';
import { createLabExtensionRegistry } from '../../../app/labExtensionRegistry';
import {
  classifyForceRegime,
  type CellForceBalanceSample,
} from '../ForceBalanceDrawer';
import { registerRhsInspector } from '../registerRhsInspector';
import {
  computeIslandForceCoefficients,
  computeSectionFluxBalance,
  computeStrouhalSpectrum,
  computeWakeBoxStats,
  HovmollerRingBuffer,
} from '../wakeDiagnostics';

function zeroSample(overrides: Partial<CellForceBalanceSample> = {}): CellForceBalanceSample {
  return {
    pgX: 0,
    pgY: 0,
    corX: 0,
    corY: 0,
    advX: 0,
    advY: 0,
    viscX: 0,
    viscY: 0,
    windX: 0,
    windY: 0,
    botX: 0,
    botY: 0,
    geostrophicResidual: 0,
    rossbyLocal: 0,
    ...overrides,
  };
}

describe('classifyForceRegime', () => {
  it('identifies Geostrophic Balance when PG and Coriolis nearly cancel at low Rossby', () => {
    const res = classifyForceRegime(
      zeroSample({
        pgX: 1.2e-4,
        corX: -1.18e-4,
        advX: 2e-6,
        geostrophicResidual: 0.008,
        rossbyLocal: 0.06,
      }),
    );
    expect(res.regime).toBe('geostrophic');
    expect(res.label).toBe('Geostrophic Balance');
  });

  it('identifies Ekman / Wind–Friction Balance when wind and bottom drag dominate', () => {
    const res = classifyForceRegime(
      zeroSample({
        windX: 2.5e-4,
        botX: -2.1e-4,
        corY: -0.6e-4,
        pgX: 0.2e-4,
        geostrophicResidual: 0.72,
        rossbyLocal: 0.05,
      }),
    );
    expect(res.regime).toBe('ekman_wind_friction');
    expect(res.label).toBe('Ekman / Wind–Friction Balance');
  });

  it('identifies Inertia–Gravity Wave Transient when ageostrophic PG dominates', () => {
    const res = classifyForceRegime(
      zeroSample({
        pgX: 4.5e-4,
        corY: -0.3e-4,
        advX: 0.1e-4,
        geostrophicResidual: 0.94,
        rossbyLocal: 0.04,
      }),
    );
    expect(res.regime).toBe('inertia_gravity_transient');
    expect(res.label).toBe('Inertia–Gravity Wave Transient');
  });

  it('identifies Nonlinear Advective Regime when Ro_loc > 0.3 or advection dominates', () => {
    const res = classifyForceRegime(
      zeroSample({
        pgX: 1.5e-4,
        corX: -1.3e-4,
        advX: 2.8e-4,
        geostrophicResidual: 0.08,
        rossbyLocal: 0.62,
      }),
    );
    expect(res.regime).toBe('nonlinear_advective');
    expect(res.label).toBe('Nonlinear Advective Regime');
  });
});

describe('computeWakeBoxStats', () => {
  it('excludes boundary/corner artifacts outside wakeBox and computes exact interior metrics', () => {
    const nx = 10;
    const ny = 10;
    const dx = 1000;
    const dy = 1000;
    const curlT = new Float64Array(nx * ny);
    const ow = new Float64Array(nx * ny);

    // Inject extreme sponge-corner artifacts OUTSIDE wakeBox [3..6] x [3..6]
    curlT[0] = 50.0;
    curlT[nx - 1] = -80.0;
    curlT[(ny - 1) * nx] = -120.0;
    curlT[ny * nx - 1] = 90.0;
    ow[0] = -1e6;
    ow[ny * nx - 1] = 1e6;

    // Populate clean interior wakeBox [3..6] x [3..6] (4x4 = 16 cells)
    // Top half (j=5,6): cyclone +2e-4; bottom half (j=3,4): anticyclone -1.5e-4 (f0=1e-4 -> zeta+f0 < 0!)
    for (let j = 3; j <= 6; j++) {
      for (let i = 3; i <= 6; i++) {
        const idx = j * nx + i;
        if (j >= 5) {
          curlT[idx] = 2.0e-4;
          ow[idx] = -4.0e-8; // strongly elliptic
        } else {
          curlT[idx] = -1.5e-4;
          ow[idx] = 2.0e-8; // hyperbolic strain
        }
      }
    }

    const stats = computeWakeBoxStats({
      nx,
      ny,
      dx,
      dy,
      curlT,
      okuboWeiss: ow,
      f0: 1.0e-4,
      wakeBox: { ixMin: 3, ixMax: 6, iyMin: 3, iyMax: 6 },
    });

    expect(stats.cellCount).toBe(16);
    expect(stats.maxAbsVorticity).toBeCloseTo(2.0e-4, 10);

    // Exact interior enstrophy: dx*dy * (8 * 0.5*(2e-4)^2 + 8 * 0.5*(1.5e-4)^2)
    const expectedEnstrophy =
      dx * dy * (8 * 0.5 * (2.0e-4) ** 2 + 8 * 0.5 * (1.5e-4) ** 2);
    expect(stats.enstrophyWake).toBeCloseTo(expectedEnstrophy, 10);

    // Ratio |zeta+| / |zeta-| = (8 * 2e-4) / (8 * 1.5e-4) = 4/3
    expect(stats.cycloneAnticycloneRatio).toBeCloseTo(4 / 3, 6);

    // 8 cells have zeta = -1.5e-4 with f0 = 1e-4 => zeta + f0 = -0.5e-4 < 0
    expect(stats.inertialInstabilityCount).toBe(8);

    // 8 of 16 cells have W = -4e-8 < -0.2 * sigma_W => ellipticFraction = 0.5
    expect(stats.ellipticFraction).toBeCloseTo(0.5, 6);
  });
});

describe('computeStrouhalSpectrum', () => {
  it('recovers exact synthetic sinusoid frequency and Strouhal number (radix-2 FFT)', () => {
    const n = 256;
    const dtSec = 10.0;
    const targetFreqHz = 12 / (n * dtSec); // bin 12 exact
    const diameterM = 8000;
    const u0 = 0.25;
    const expectedSt = (targetFreqHz * diameterM) / u0;

    const samples = new Float64Array(n);
    for (let i = 0; i < n; i++) {
      samples[i] = 0.35 + 0.8 * Math.sin(2 * Math.PI * targetFreqHz * i * dtSec + 0.4);
    }

    const spec = computeStrouhalSpectrum(samples, dtSec, diameterM, u0);
    expect(spec.sampleCount).toBe(n);
    expect(spec.dominantFreqHz).toBeCloseTo(targetFreqHz, 6);
    expect(spec.strouhalNumber).toBeCloseTo(expectedSt, 4);
    expect(spec.dominantPeriodSec).toBeCloseTo(1 / targetFreqHz, 2);
  });

  it('recovers synthetic sinusoid frequency for non-power-of-two lengths (DFT fallback)', () => {
    const n = 150;
    const dtSec = 5.0;
    const targetFreqHz = 10 / (n * dtSec);
    const diameterM = 5000;
    const u0 = 0.2;

    const samples = Array.from({ length: n }, (_, i) =>
      Math.cos(2 * Math.PI * targetFreqHz * i * dtSec),
    );
    const spec = computeStrouhalSpectrum(samples, dtSec, diameterM, u0);
    expect(spec.dominantFreqHz).toBeCloseTo(targetFreqHz, 5);
    expect(spec.strouhalNumber).toBeCloseTo((targetFreqHz * diameterM) / u0, 3);
  });
});

describe('channel flux, island forces, Hovmöller buffer, and registry', () => {
  it('computes section flux balance and island drag/lift coefficients', () => {
    const nx = 12;
    const ny = 10;
    const dx = 1000;
    const dy = 1000;
    const h = new Float64Array(nx * ny).fill(50);
    const u = new Float64Array(nx * ny).fill(0.2);
    const v = new Float64Array(nx * ny).fill(0);
    const mask = new Uint8Array(nx * ny).fill(1);

    // 2x2 interior island
    for (let j = 4; j <= 5; j++) {
      for (let i = 5; i <= 6; i++) {
        mask[j * nx + i] = 0;
      }
    }
    // Upstream setup on west side of island -> positive drag force (+x)
    h[4 * nx + 4] = 50.2;
    h[5 * nx + 4] = 50.2;

    const flux = computeSectionFluxBalance(nx, ny, dy, h, u, [2, 9], mask);
    expect(flux.sections).toHaveLength(2);
    expect(flux.sections[0].fluxM3s).toBeCloseTo(10 * 50 * 0.2 * dy, 6);
    expect(flux.relativeImbalance).toBeCloseTo(0, 8);

    const forces = computeIslandForceCoefficients({
      nx,
      ny,
      dx,
      dy,
      rho0: 1033,
      gravity: 9.81,
      nu: 0,
      hField: h,
      uField: u,
      vField: v,
      staticMask: mask,
      inflowSpeedMs: 0.2,
      refDepthM: 50,
    });
    expect(forces.islandCellCount).toBe(4);
    expect(forces.estimatedDiameterM).toBe(2 * dy);
    expect(forces.cd).toBeGreaterThan(0);
    expect(Math.abs(forces.cl)).toBeLessThan(1e-9);
  });

  it('maintains bounded Hovmöller ring buffer snapshots', () => {
    const buf = new HovmollerRingBuffer(4);
    for (let t = 0; t < 6; t++) {
      buf.push(t * 10, new Float32Array([t, t + 1, t + 2, t + 3]), 4, 1, 0);
    }
    const snap = buf.snapshot();
    expect(snap.rows).toHaveLength(4);
    expect(snap.times).toEqual([20, 30, 40, 50]);
    expect(snap.minVal).toBe(2);
    expect(snap.maxVal).toBe(8);
  });

  it('registers force-balance drawer cleanly into labExtensionRegistry', () => {
    const registry = createLabExtensionRegistry();
    const unregister = registerRhsInspector(registry);
    const drawers = registry.listLiveLabDrawers();
    expect(drawers).toHaveLength(1);
    expect(drawers[0].id).toBe('force-balance');
    unregister();
    expect(registry.listLiveLabDrawers()).toHaveLength(0);
  });
});
