import { createElement } from 'react';
import { renderToStaticMarkup } from 'react-dom/server';
import { describe, expect, it } from 'vitest';
import { createLabExtensionRegistry } from '../../../app/labExtensionRegistry';
import { computeStabilityMetrics } from '../../builder';
import {
  GFD_PRESET_PACK_ID,
  GFD_PRESETS,
  GFD_THEORY_DRAWER_ID,
  GfdTheoryBadge,
  HYDRO3D_PRESETS,
  HYDRO3D_PRESET_PACK_ID,
  computeGfdAnalyticalScales,
  createCoastalKelvinPreset,
  createEquatorialKelvinPreset,
  createMahdinia2017GaussianVortexPreset,
  createMunkDoubleGyrePreset,
  createOwsPapa1DPreset,
  createStommelGyrePreset,
  createTartinville1998FreshwaterCylinderPreset,
  createVerzicco1997VortexPreset,
  createVonKarmanSustainedPreset,
  registerGfdPresets,
} from '../index';

const VALID_BOUNDARY_KINDS = new Set([
  'closed_noslip',
  'closed_freeslip',
  'radiative',
  'flather',
  'neumann',
  'periodic',
  'inflow_geostrophic',
]);

describe('B1 GFD Preset Pack & Analytical Scales', () => {
  it('exports all 5 expected calibrated presets with valid ScenarioConfig schema', () => {
    expect(GFD_PRESETS).toHaveLength(5);
    const ids = GFD_PRESETS.map((p) => p.id);
    expect(ids).toEqual([
      'b1-stommel-gyre',
      'b1-munk-double-gyre',
      'b1-coastal-kelvin',
      'b1-equatorial-kelvin',
      'b1-von-karman-sustained',
    ]);

    for (const preset of GFD_PRESETS) {
      expect(preset.schemaVersion).toBe('shel-scenario/v1');
      expect(preset.name.length).toBeGreaterThan(5);
      expect(preset.description.length).toBeGreaterThan(20);
      expect(preset.grid.nx).toBeGreaterThanOrEqual(32);
      expect(preset.grid.ny).toBeGreaterThanOrEqual(32);
      expect(preset.grid.dx).toBeGreaterThan(0);
      expect(preset.grid.dy).toBeGreaterThan(0);
      expect(preset.time.dt).toBeGreaterThan(0);
      expect(preset.time.numSteps).toBeGreaterThan(0);
      expect(preset.physics.gravity).toBeGreaterThan(0);
      expect(preset.physics.rho0).toBeGreaterThan(0);

      for (const side of Object.values(preset.boundaryConditions.sides)) {
        expect(VALID_BOUNDARY_KINDS.has(side.kind)).toBe(true);
      }
    }
  });

  it('keeps every preset strictly CFL-safe (< 0.85) and Leapfrog+Asselin stable', () => {
    for (const preset of GFD_PRESETS) {
      const scales = computeGfdAnalyticalScales(preset);
      expect(scales.cfl1d).toBeGreaterThan(0);
      expect(scales.cfl1d).toBeLessThan(0.85);
      expect(scales.cfl2d).toBeLessThan(0.85);
      // 2D C-grid Leapfrog + Robert-Asselin (alpha=0.1) requires 2*cfl2d < sqrt(1 - 2*alpha) ~ 0.894
      expect(scales.leapfrogStabilityRatio).toBeLessThan(0.89);

      const stability = computeStabilityMetrics(preset);
      expect(stability.cfl).toBeLessThan(0.85);
      expect(stability.cfl2d).toBeLessThan(0.85);
      expect(stability.status).toBe('safe');
    }
  });

  it('computes accurate Stommel and Munk western boundary scales', () => {
    const stommel = createStommelGyrePreset();
    const sScales = computeGfdAnalyticalScales(stommel);
    const expectedC = Math.sqrt(9.81 * 500);
    expect(sScales.gravityWaveSpeedMs).toBeCloseTo(expectedC, 6);
    expect(sScales.rossbyRadiusM).toBeCloseTo(expectedC / 7.0e-5, 2);
    // delta_S = r / (beta * H) = 2e-3 / (2e-11 * 500) = 200 km = 4 * dx
    expect(sScales.stommelWidthM).toBeCloseTo(200_000, 3);
    expect(sScales.cellsPerStommelWidth).toBeCloseTo(4.0, 6);
    expect(stommel.windPattern?.kind).toBe('single_gyre_cosine');
    expect(sScales.stommelWidthM!).toBeGreaterThan(sScales.munkWidthM!);

    const munk = createMunkDoubleGyrePreset();
    const mScales = computeGfdAnalyticalScales(munk);
    const expectedDeltaM = Math.cbrt(50_000 / 2.0e-11);
    expect(mScales.munkWidthM).toBeCloseTo(expectedDeltaM, 3);
    expect(mScales.cellsPerMunkWidth!).toBeGreaterThan(2.0);
    expect(mScales.munkWidthM!).toBeGreaterThan(mScales.stommelWidthM!);
    expect(munk.windPattern?.kind).toBe('double_gyre_sinusoidal');
    expect(munk.boundaryConditions.noslipWalls).toBe(true);
  });

  it('computes accurate Coastal and Equatorial Kelvin analytical scales', () => {
    const coastal = createCoastalKelvinPreset();
    const cScales = computeGfdAnalyticalScales(coastal);
    const cExact = Math.sqrt(9.81 * 10);
    expect(cScales.gravityWaveSpeedMs).toBeCloseTo(cExact, 6);
    expect(cScales.rossbyRadiusM).toBeCloseTo(cExact / 1.0e-4, 2);
    expect(cScales.equatorialRadiusM).toBeNull();
    expect(coastal.initialElevation.preset).toBe('coastal_kelvin_pulse');
    expect(coastal.boundaryConditions.sides.south.kind).toBe('closed_freeslip');
    expect(coastal.boundaryConditions.sides.east.kind).toBe('flather');
    expect(coastal.boundaryConditions.sides.west.kind).toBe('flather');

    const eq = createEquatorialKelvinPreset();
    const eScales = computeGfdAnalyticalScales(eq);
    expect(eScales.rossbyRadiusM).toBeNull();
    const expectedLeq = Math.sqrt(cExact / 2.28e-11);
    expect(eScales.equatorialRadiusM).toBeCloseTo(expectedLeq, 2);
    expect(eScales.cellsPerEquatorialRadius!).toBeGreaterThan(5.0);
    expect(eq.initialElevation.preset).toBe('equatorial_kelvin');
  });

  it('calibrates B1-VonKarman-Sustained with Re ≈ 300, D/Δx ≥ 24, U0 = 0.5 m/s, biharmonic no-slip shear, TVD-MC dye & inflow_geostrophic', () => {
    const vk = createVonKarmanSustainedPreset();
    const scales = computeGfdAnalyticalScales(vk);

    const diameter = 2 * (vk.bathymetry.params.radius ?? 0);
    expect(diameter / vk.grid.dx).toBeGreaterThanOrEqual(24);
    expect(vk.backgroundInflow?.enabled).toBe(true);
    expect(vk.backgroundInflow?.u0).toBeCloseTo(0.5, 6);
    expect(scales.reynoldsNumber).not.toBeNull();
    expect(scales.reynoldsNumber!).toBeCloseTo(300, 1);
    expect(vk.physics.viscosity.scheme).toBe('biharmonic');
    expect(vk.physics.viscosity.noslipWallStress).toBe(true);
    expect(vk.tracer.advectionScheme).toBe('tvd_mc');
    expect(vk.boundaryConditions.sides.west.kind).toBe('inflow_geostrophic');
    expect(vk.boundaryConditions.sides.east.kind).toBe('inflow_geostrophic');
    expect(vk.dyeEmitters?.length).toBeGreaterThanOrEqual(1);
    expect(vk.dyeEmitters?.[0].enabled).toBe(true);
    expect(vk.dyeEmitters?.[0].xMeters).toBeLessThan(vk.bathymetry.params.x0 ?? 0);
  });

  it('registers and unregisters both B1 GFD and Stage 2 3D hydrostatic preset packs cleanly', () => {
    const registry = createLabExtensionRegistry();
    const unregister = registerGfdPresets(registry);

    const packs = registry.listPresetPacks();
    expect(packs).toHaveLength(2);
    expect(packs[0].id).toBe(GFD_PRESET_PACK_ID);
    expect(packs[0].presets).toHaveLength(5);
    expect(packs[1].id).toBe(HYDRO3D_PRESET_PACK_ID);
    expect(packs[1].presets).toHaveLength(4);

    const drawers = registry.listLiveLabDrawers();
    expect(drawers).toHaveLength(1);
    expect(drawers[0].id).toBe(GFD_THEORY_DRAWER_ID);

    unregister();
    expect(registry.listPresetPacks()).toHaveLength(0);
    expect(registry.listLiveLabDrawers()).toHaveLength(0);
  });

  it('exports all 4 peer-reviewed Stage 2 1D/3D hydrostatic presets (OWS Papa, Verzicco 1997, Mahdinia 2017, Tartinville 1998)', () => {
    expect(HYDRO3D_PRESETS).toHaveLength(4);
    expect(HYDRO3D_PRESETS.map((p) => p.id)).toEqual([
      'papa-1d-vertical-mixing',
      'verzicco-1997-baroclinic-vortex',
      'mahdinia-2017-gaussian-vortex',
      'tartinville-1998-freshwater-cylinder',
    ]);

    const papa = createOwsPapa1DPreset();
    expect(papa.stage2?.enabled).toBe(true);
    expect(papa.stage2?.verticalMixing?.scheme).toBe('gotm_keps');
    expect(papa.stage2?.baroclinic3D?.initial3dPreset).toBe('ows_papa');
    expect(papa.stage2?.verticalGrid?.nz).toBe(50);

    const verzicco = createVerzicco1997VortexPreset();
    expect(verzicco.stage2?.enabled).toBe(true);
    expect(verzicco.stage2?.baroclinic3D?.initial3dPreset).toBe('verzicco_cylinder');
    expect(verzicco.stage2?.momentumAdvection3d).toBe(true);

    const mahdinia = createMahdinia2017GaussianVortexPreset();
    expect(mahdinia.stage2?.enabled).toBe(true);
    expect(mahdinia.stage2?.baroclinic3D?.initial3dPreset).toBe('mahdinia_gaussian');
    expect(mahdinia.stage2?.baroclinic3D?.vortexPeakSpeedMs).toBeGreaterThan(0);

    const tartinville = createTartinville1998FreshwaterCylinderPreset();
    expect(tartinville.stage2?.enabled).toBe(true);
    expect(tartinville.grid.nx).toBe(38);
    expect(tartinville.stage2?.verticalGrid?.nz).toBe(20);
    expect(tartinville.stage2?.baroclinic3D?.eos).toBe('tartinville_linear');
    expect(tartinville.stage2?.baroclinic3D?.initial3dPreset).toBe('tartinville_cylinder');
    expect(tartinville.physics.coriolis.f0).toBeCloseTo(1.15e-4, 8);
  });

  it('renders GfdTheoryBadge cleanly in both full and compact modes', () => {
    const stommel = createStommelGyrePreset();
    const fullHtml = renderToStaticMarkup(createElement(GfdTheoryBadge, { scenario: stommel }));
    expect(fullHtml).toContain('GFD Analytical Scales');
    expect(fullHtml).toContain('200 km');
    expect(fullHtml).toContain('70.04 m/s');

    const eq = createEquatorialKelvinPreset();
    const compactHtml = renderToStaticMarkup(
      createElement(GfdTheoryBadge, { scenario: eq, compact: true }),
    );
    expect(compactHtml).toContain('Equatorial');
    expect(compactHtml).toContain('659 km');
  });
});
