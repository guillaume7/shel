import { describe, expect, it } from 'vitest';
import { createDefaultScenario } from '../../../contracts';
import { analyzeScenarioWbbPrognostic, buildWbbObcPatch } from '../wbbPrognostic';

describe('Track 5 Extended WBB OBC Prognostic & Diagnostic Tuner', () => {
  it('reproduces Track 5 Suite C optimal sponge gamma* (~0.005) and flags virtual-wall steep sponge (gamma=0.08)', () => {
    const base = createDefaultScenario();
    const suiteC = {
      ...base,
      grid: { nx: 64, ny: 64, dx: 1000, dy: 1000, xOrigin: 0, yOrigin: 0 },
      time: { ...base.time, dt: 4.0, numSteps: 1000 },
      physics: {
        ...base.physics,
        gravity: 9.81,
        coriolis: { enabled: true, mode: 'f_plane' as const, f0: 1e-3, beta: 0, latitudeDeg: 0 },
      },
      bathymetry: { preset: 'flat' as const, params: { depth0: 50 } },
      boundaryConditions: {
        ...base.boundaryConditions,
        sides: {
          north: { ...base.boundaryConditions.sides.north, kind: 'flather' as const, sponge: { enabled: true, widthCells: 6, gamma: 0.08 } },
          south: { ...base.boundaryConditions.sides.south, kind: 'flather' as const, sponge: { enabled: true, widthCells: 6, gamma: 0.08 } },
          east: { ...base.boundaryConditions.sides.east, kind: 'flather' as const, sponge: { enabled: true, widthCells: 6, gamma: 0.08 } },
          west: { ...base.boundaryConditions.sides.west, kind: 'flather' as const, sponge: { enabled: true, widthCells: 6, gamma: 0.08 } },
        },
      },
    };

    const report = analyzeScenarioWbbPrognostic(suiteC);
    expect(report.supported).toBe(true);
    expect(report.mode).toBe('2d_barotropic');
    expect(report.regime).toBe('geostrophic_baroclinic');
    expect(report.virtualWallWarning).toBe(true);
    expect(report.currentOpticalDepth).toBeGreaterThan(2.0);
    // Track 5 Suite C empirical optimum: gamma* ~ 0.005 (for W=8)
    expect(report.recommendedSpongeWidth).toBe(8);
    expect(report.recommendedSpongeGamma).toBeGreaterThan(0.004);
    expect(report.recommendedSpongeGamma).toBeLessThan(0.006);

    const patchedBc = buildWbbObcPatch(suiteC, report);
    const after = analyzeScenarioWbbPrognostic({ ...suiteC, boundaryConditions: patchedBc });
    expect(after.virtualWallWarning).toBe(false);
    expect(after.currentOpticalDepth).toBeGreaterThan(0.25);
    expect(after.currentOpticalDepth).toBeLessThan(0.85);
  });

  it('softens sponge gamma* on non-flat sloping shelves and separates dry/land cells', () => {
    const base = createDefaultScenario();
    const nx = 32;
    const ny = 32;
    const customDepth = new Array<number>(nx * ny);
    for (let j = 0; j < ny; j++) {
      for (let i = 0; i < nx; i++) {
        // Steep shelf slope with dry island & beach
        const isDry = i < 2 || (i >= 14 && i <= 17 && j >= 14 && j <= 17);
        customDepth[j * nx + i] = isDry ? 0.0 : 10 + 2.5 * i;
      }
    }
    const sloped = {
      ...base,
      grid: { nx, ny, dx: 1000, dy: 1000, xOrigin: 0, yOrigin: 0 },
      wettingDrying: { ...base.wettingDrying, enabled: true, hDry: 0.05 },
      bathymetry: { preset: 'custom' as const, params: {}, customDepth },
      boundaryConditions: {
        ...base.boundaryConditions,
        sides: {
          north: { ...base.boundaryConditions.sides.north, kind: 'flather' as const },
          south: { ...base.boundaryConditions.sides.south, kind: 'flather' as const },
          east: { ...base.boundaryConditions.sides.east, kind: 'flather' as const },
          west: { ...base.boundaryConditions.sides.west, kind: 'closed_freeslip' as const },
        },
      },
    };
    const repSloped = analyzeScenarioWbbPrognostic(sloped);
    expect(repSloped.alphaTopo).toBeGreaterThan(0.1);
    expect(repSloped.dryCellCount).toBeGreaterThan(50);
    expect(repSloped.openWetFraction).toBeLessThan(1.0);
    expect(repSloped.recommendedOpticalDepth).toBeLessThan(0.45);
  });

  it('supports 2.5D two-layer and 3D baroclinic modes while marking planetary unsupported', () => {
    const base = createDefaultScenario();
    const twoLayer = {
      ...base,
      twoLayer: {
        enabled: true,
        rho1: 1025,
        rho2: 1028,
        upperLayerRestDepth: 30,
        interfacialDrag: 1e-6,
        initialInterfacePreset: 'gaussian_pycnocline' as const,
        interfaceAmp: 10,
        interfaceSigma: 10000,
      },
    };
    const rep25 = analyzeScenarioWbbPrognostic(twoLayer);
    expect(rep25.supported).toBe(true);
    expect(rep25.mode).toBe('2.5d_two_layer');
    expect(rep25.c1Ms).not.toBeNull();
    expect(rep25.cEffMs).toBeLessThan(rep25.c0Ms);

    const hydro3d = { ...base, stage2: { enabled: true } };
    const rep3d = analyzeScenarioWbbPrognostic(hydro3d);
    expect(rep3d.supported).toBe(true);
    expect(rep3d.mode).toBe('3d_baroclinic');

    const planetary = {
      ...base,
      planetary: {
        enabled: true,
        nc: 16,
        preset: 'williamson_2' as const,
        radiusM: 6.371e6,
        omegaRadS: 7.292e-5,
        gravityMs2: 9.81,
        meanDepthM: 4000,
      },
    };
    const repPlan = analyzeScenarioWbbPrognostic(planetary);
    expect(repPlan.supported).toBe(false);
    expect(repPlan.regime).toBe('planetary_unsupported');
  });
});
