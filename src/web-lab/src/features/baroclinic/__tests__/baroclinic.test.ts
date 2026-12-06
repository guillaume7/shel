import { describe, expect, it } from 'vitest';
import { createLabExtensionRegistry } from '../../../app/labExtensionRegistry';
import {
  computeBaroclinicMetrics,
  computeBaroclinicRossbyRadius,
  computeBarotropicCfl,
  computeBarotropicSpeed,
  computeInternalWaveSpeed,
  computeReducedGravity,
  estimateScenarioDepthBounds,
  validateUpperLayerDepth,
} from '../baroclinicMath';
import {
  BAROCLINIC_PRESETS,
  BAROCLINIC_PRESET_PACK_ID,
  createBaroclinicShearPreset,
  createInternalGaussPreset,
  createInternalKelvinPreset,
} from '../baroclinicPresets';
import { BAROCLINIC_DRAWER_ID, registerBaroclinic } from '../registerBaroclinic';

describe('baroclinicMath analytical formulas', () => {
  it('computes reduced gravity g\', barotropic c0, internal c1, and baroclinic Rossby radius R_{d,1}', () => {
    const g = 9.81;
    const rho1 = 1025.0;
    const rho2 = 1028.0;
    const h1 = 50.0;
    const h2 = 150.0;
    const f0 = 1.0e-4;

    const gPrime = computeReducedGravity(g, rho1, rho2);
    expect(gPrime).toBeCloseTo((9.81 * 3.0) / 1028.0, 10);

    const c0 = computeBarotropicSpeed(g, h1, h2);
    expect(c0).toBeCloseTo(Math.sqrt(9.81 * 200.0), 10);

    const c1 = computeInternalWaveSpeed(gPrime, h1, h2);
    const expectedC1 = Math.sqrt((gPrime * 50.0 * 150.0) / 200.0);
    expect(c1).toBeCloseTo(expectedC1, 10);
    expect(c0 / c1).toBeGreaterThan(30);

    const rd1 = computeBaroclinicRossbyRadius(c1, f0);
    expect(rd1).not.toBeNull();
    expect(rd1!).toBeCloseTo(expectedC1 / 1.0e-4, 6);
  });

  it('handles non-rotating (f0 = 0) and non-stratified (rho2 <= rho1) edge cases cleanly', () => {
    expect(computeReducedGravity(9.81, 1025, 1025)).toBe(0);
    expect(computeReducedGravity(9.81, 1028, 1025)).toBe(0);
    expect(computeInternalWaveSpeed(0, 50, 150)).toBe(0);
    expect(computeBaroclinicRossbyRadius(1.0, 0)).toBeNull();
  });

  it('validates upper layer rest depth h1_0 < minDepth strictly', () => {
    const ok = validateUpperLayerDepth(40, 200);
    expect(ok.valid).toBe(true);
    expect(ok.h2Min).toBeCloseTo(160, 8);

    const tooDeep = validateUpperLayerDepth(200, 200);
    expect(tooDeep.valid).toBe(false);
    expect(tooDeep.reason).toBeDefined();

    const exceedsBed = validateUpperLayerDepth(250, 200);
    expect(exceedsBed.valid).toBe(false);

    const tooShallow = validateUpperLayerDepth(0, 200);
    expect(tooShallow.valid).toBe(false);
  });

  it('aggregates full metrics in computeBaroclinicMetrics', () => {
    const m = computeBaroclinicMetrics({
      gravity: 9.81,
      rho1: 1025,
      rho2: 1028,
      h1Rest: 40,
      totalDepth: 180,
      f0: 1.0e-4,
      coriolisEnabled: true,
    });
    expect(m.depthCheck.valid).toBe(true);
    expect(m.h2Rest).toBeCloseTo(140, 8);
    expect(m.gPrime).toBeCloseTo((9.81 * 3) / 1028, 10);
    expect(m.c1Ms).toBeCloseTo(Math.sqrt((m.gPrime * 40 * 140) / 180), 10);
    expect(m.rd1M).toBeCloseTo(m.c1Ms / 1e-4, 6);
    expect(m.speedRatio).toBeGreaterThan(40);
  });
});

describe('B4 baroclinicPresets validation & CFL safety', () => {
  it('exports all 3 calibrated B4 presets with expected IDs', () => {
    const ids = BAROCLINIC_PRESETS.map((p) => p.id);
    expect(ids).toEqual(['b4-internal-gauss', 'b4-internal-kelvin', 'b4-baroclinic-shear']);
    expect(createInternalGaussPreset().twoLayer?.initialInterfacePreset).toBe('gaussian_pycnocline');
    expect(createInternalKelvinPreset().twoLayer?.initialInterfacePreset).toBe('internal_kelvin');
    expect(createBaroclinicShearPreset().twoLayer?.initialInterfacePreset).toBe('shear_jet');
  });

  it.each(BAROCLINIC_PRESETS)(
    'preset $id has valid twoLayer config, h1_0 < minDepth, and safe barotropic CFL (< 0.85)',
    (preset) => {
      expect(preset.twoLayer).toBeDefined();
      const tl = preset.twoLayer!;
      expect(tl.enabled).toBe(true);
      expect(tl.rho2).toBeGreaterThan(tl.rho1);
      expect(tl.upperLayerRestDepth).toBeGreaterThan(0);

      const { minDepth } = estimateScenarioDepthBounds(preset);
      const depthCheck = validateUpperLayerDepth(
        tl.upperLayerRestDepth,
        minDepth,
        preset.wettingDrying.hMin,
      );
      expect(depthCheck.valid).toBe(true);

      const cfl = computeBarotropicCfl(preset);
      expect(cfl.cfl1d).toBeGreaterThan(0);
      expect(cfl.cfl1d).toBeLessThan(0.85);
      expect(cfl.cfl2d).toBeLessThan(0.85);
    },
  );
});

describe('registerBaroclinic extension wiring', () => {
  it('registers B4 preset pack and baroclinic drawer and cleans up on dispose', () => {
    const registry = createLabExtensionRegistry();
    const dispose = registerBaroclinic(registry);

    const packs = registry.listPresetPacks();
    expect(packs.some((p) => p.id === BAROCLINIC_PRESET_PACK_ID && p.presets.length === 3)).toBe(
      true,
    );

    const drawers = registry.listLiveLabDrawers();
    expect(drawers.some((d) => d.id === BAROCLINIC_DRAWER_ID)).toBe(true);

    dispose();
    expect(registry.listPresetPacks().some((p) => p.id === BAROCLINIC_PRESET_PACK_ID)).toBe(false);
    expect(registry.listLiveLabDrawers().some((d) => d.id === BAROCLINIC_DRAWER_ID)).toBe(false);
  });
});
