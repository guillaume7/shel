import { describe, expect, it } from 'vitest';
import {
  detectWebGpuCapabilities,
  HybridSweComputeEngine,
  SWE_CONTINUITY_WGSL,
  SWE_MOMENTUM_WGSL,
} from '../index';

describe('SHEL v5.3 WebGPU Compute Accelerator & CPU Fallback', () => {
  it('defines valid WGSL compute entry points for C-grid momentum and continuity', () => {
    expect(SWE_MOMENTUM_WGSL).toContain('@compute @workgroup_size(16, 16)');
    expect(SWE_MOMENTUM_WGSL).toContain('fn step_momentum');
    expect(SWE_CONTINUITY_WGSL).toContain('@compute @workgroup_size(16, 16)');
    expect(SWE_CONTINUITY_WGSL).toContain('fn step_continuity');
  });

  it('gracefully falls back to CPU when navigator.gpu is absent or disabled', async () => {
    const caps = await detectWebGpuCapabilities();
    expect(caps.available).toBe(false);
    expect(caps.hardwareAccelerated).toBe(false);

    const eng = await HybridSweComputeEngine.create(
      {
        nx: 32,
        ny: 32,
        dx: 2000,
        dy: 2000,
        dt: 4.0,
        g: 9.81,
        f0: 1e-4,
        drag: 1e-5,
        nu: 10.0,
        depth0: 100.0,
      },
      true,
    );
    expect(eng.backend).toBe('cpu_fallback');
    const stats = await eng.stepN(10);
    expect(stats.stepsRun).toBe(10);
    expect(stats.mcellsPerSec).toBeGreaterThan(0);
    expect(Number.isFinite(eng.eta[16 * 32 + 16])).toBe(true);
    eng.dispose();
  });
});
