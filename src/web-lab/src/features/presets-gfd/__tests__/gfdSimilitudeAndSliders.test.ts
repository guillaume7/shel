import { describe, expect, it } from 'vitest';
import { createDefaultSide, type ScenarioConfig } from '../../../contracts';
import { SCENARIO_PRESETS } from '../../builder/presets';
import { resolveCriticalSliders } from '../../builder/criticalParamSliders';
import { BAROCLINIC_PRESETS } from '../../baroclinic/baroclinicPresets';
import { resolveLexiconEntry } from '../../lexicon/lexiconData';
import {
  computeNiceScaleBar,
  resolveActiveWindForcing,
} from '../../telemetry/mapScaleWindHelpers';
import {
  GFD_PRESETS,
  GFD_STRATIFIED_3D_PRESETS,
  GFD_WAVES_VORTICES_PRESETS,
  HYDRO3D_PRESETS,
  computeGfdAnalyticalScales,
  createStommelGyrePreset,
  createTartinville1998FreshwaterCylinderPreset,
  createVonKarmanSustainedPreset,
} from '../index';

function collectAllCuratedPresets(): ScenarioConfig[] {
  return [
    ...SCENARIO_PRESETS.map((m) => m.create()),
    ...BAROCLINIC_PRESETS,
    ...GFD_PRESETS,
    ...HYDRO3D_PRESETS,
    ...GFD_WAVES_VORTICES_PRESETS,
    ...GFD_STRATIFIED_3D_PRESETS,
  ];
}

describe('Universal GFD Dimensionless Numbers, Dynamic Sliders, Scale Bar & Wind Overlay', () => {
  it('computes finite Vaschy–Buckingham dimensionless numbers for EVERY curated preset and custom models', () => {
    const allPresets = collectAllCuratedPresets();
    expect(allPresets.length).toBeGreaterThanOrEqual(40);

    for (const scenario of allPresets) {
      const s = computeGfdAnalyticalScales(scenario);
      expect(Number.isFinite(s.depthMeanM) && s.depthMeanM > 0, scenario.id).toBe(true);
      expect(Number.isFinite(s.lengthScaleM) && s.lengthScaleM > 0, scenario.id).toBe(true);
      expect(Number.isFinite(s.velocityScaleMs) && s.velocityScaleMs > 0, scenario.id).toBe(true);
      expect(Number.isFinite(s.froudeNumber) && s.froudeNumber > 0, scenario.id).toBe(true);
      expect(Number.isFinite(s.machNumber) && s.machNumber > 0 && s.machNumber < 0.05, scenario.id).toBe(true);
      expect(Number.isFinite(s.aspectRatio) && s.aspectRatio > 0, scenario.id).toBe(true);

      // Every preset must also resolve 2–4 valid dynamic critical sliders
      const sliders = resolveCriticalSliders(scenario, s);
      expect(sliders.length, `sliders for ${scenario.id}`).toBeGreaterThanOrEqual(2);
      expect(sliders.length, `sliders for ${scenario.id}`).toBeLessThanOrEqual(4);
      for (const sl of sliders) {
        expect(sl.max, `${scenario.id}:${sl.id}`).toBeGreaterThan(sl.min);
        expect(Number.isFinite(sl.value), `${scenario.id}:${sl.id}`).toBe(true);
      }
    }

    // Also verify a freshly constructed custom flat scenario
    const customFlat: ScenarioConfig = {
      schemaVersion: 'shel-scenario/v1',
      id: 'custom-new-basin',
      name: 'Custom New Basin',
      description: 'Fresh user model',
      grid: { nx: 40, ny: 40, dx: 500, dy: 500, xOrigin: 0, yOrigin: 0 },
      time: { dt: 5, numSteps: 200, asselinNu: 0.1, integrator: 'leapfrog_asselin' },
      physics: {
        gravity: 9.81,
        rho0: 1025,
        coriolis: { enabled: true, mode: 'f_plane', f0: 1e-4, beta: 0, latitudeDeg: 43.3 },
        viscosity: { enabled: true, nu: 5, scheme: 'laplacian_matlab' },
        advection: { enabled: true, scheme: 'centered_flux_matlab' },
        bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
        wind: { enabled: false, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
      },
      boundaryConditions: {
        openBoundaryNumerics: 'matlab',
        noslipWalls: false,
        sides: {
          north: createDefaultSide('closed_freeslip'),
          south: createDefaultSide('closed_freeslip'),
          east: createDefaultSide('closed_freeslip'),
          west: createDefaultSide('closed_freeslip'),
        },
      },
      wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
      bathymetry: { preset: 'flat', params: { depth0: 50 } },
      initialElevation: { preset: 'flat', params: { eta0: 0 } },
      initialVelocity: { preset: 'zero', params: {} },
      tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    };
    const customScales = computeGfdAnalyticalScales(customFlat);
    expect(customScales.reynoldsNumber).toBeGreaterThan(0);
    expect(customScales.rossbyNumber).toBeGreaterThan(0);
    expect(customScales.burgerNumber).toBeGreaterThan(0);
    expect(customScales.ekmanNumber).toBeGreaterThan(0);
    expect(resolveCriticalSliders(customFlat, customScales).length).toBeGreaterThanOrEqual(2);
  });

  it('matches canonical benchmark dimensionless numbers (Tartinville Bu ≈ 0.69, Sill Fr_t ≈ 0.65, Von Karman Re ≈ 300)', () => {
    const tart = createTartinville1998FreshwaterCylinderPreset();
    const tScales = computeGfdAnalyticalScales(tart);
    expect(tScales.internalRossbyRadiusM).not.toBeNull();
    expect(tScales.internalRossbyRadiusM! / 1000).toBeCloseTo(2.49, 1);
    expect(tScales.burgerNumber).not.toBeNull();
    expect(tScales.burgerNumber!).toBeCloseTo(0.69, 1);

    const sill = GFD_STRATIFIED_3D_PRESETS.find((p) => p.id === 'w10-sill-lee-waves-jump')!;
    const sillScales = computeGfdAnalyticalScales(sill);
    expect(sillScales.internalFroudeNumber).not.toBeNull();
    expect(sillScales.internalFroudeNumber!).toBeGreaterThan(0.5);
    expect(sillScales.internalFroudeNumber!).toBeLessThan(0.8);
    expect(sillScales.aspectRatio).toBeGreaterThan(0.4); // Non-hydrostatic regime

    const vk = createVonKarmanSustainedPreset();
    const vkSliders = resolveCriticalSliders(vk);
    const reSlider = vkSliders.find((s) => s.id === 'crit-reynolds')!;
    expect(reSlider).toBeDefined();
    // Sweeping Re slider to 100 updates viscosity so computed Re == 100
    const vkRe100 = reSlider.apply(vk, 100);
    const vkRe100Scales = computeGfdAnalyticalScales(vkRe100);
    expect(vkRe100Scales.reynoldsNumber!).toBeCloseTo(100, 1);
  });

  it('computes clean spatial scale bars and active wind forcing indicators', () => {
    const barKm = computeNiceScaleBar(3200_000, 640, 100);
    expect(barKm).not.toBeNull();
    expect(barKm!.label).toBe('500 km');
    expect(barKm!.pxWidth).toBeCloseTo(100, 4);

    const barM = computeNiceScaleBar(72, 600, 100);
    expect(barM).not.toBeNull();
    expect(barM!.label).toBe('10 m');

    // Active gyre wind
    const stommel = createStommelGyrePreset();
    const gyreWind = resolveActiveWindForcing(stommel);
    expect(gyreWind).not.toBeNull();
    expect(gyreWind!.patternKind).toBe('single_gyre_cosine');
    expect(gyreWind!.tauPa).toBeCloseTo(0.12, 4);

    // Inactive wind returns null
    const tart = createTartinville1998FreshwaterCylinderPreset();
    expect(resolveActiveWindForcing(tart)).toBeNull();
  });

  it('resolves Vaschy–Buckingham, Similitude, and all dimensionless numbers in Lexicon', () => {
    expect(resolveLexiconEntry('theory-vaschy-buckingham')?.id).toBe('theory-vaschy-buckingham');
    expect(resolveLexiconEntry('similitude')?.id).toBe('theory-vaschy-buckingham');
    expect(resolveLexiconEntry('reynolds')?.id).toBe('dim-reynolds');
    expect(resolveLexiconEntry('burger')?.id).toBe('dim-burger');
    expect(resolveLexiconEntry('mach')?.id).toBe('dim-mach-froude');
    expect(resolveLexiconEntry('rossby-number')?.id).toBe('dim-rossby');
    expect(resolveLexiconEntry('ekman-number')?.id).toBe('dim-ekman');
    expect(resolveLexiconEntry('richardson')?.id).toBe('dim-richardson');
    expect(resolveLexiconEntry('peclet')?.id).toBe('dim-peclet-aspect');
  });
});
