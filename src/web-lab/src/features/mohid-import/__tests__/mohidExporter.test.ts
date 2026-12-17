import { describe, expect, it } from 'vitest';
import { SCENARIO_PRESETS } from '../../builder/presets';
import { createRiverPlumeYankovskyPreset, createSillLeeWavesJumpPreset } from '../../presets-gfd/gfdAtlasPresets';
import { exportScenarioToMohidZip } from '../mohidExporter';
import { importMohidVirtualFs } from '../mohidImporter';
import { readZipArchive } from '../zipReader';

describe('Symmetric MOHID Project ZIP Exporter & Round-Trip Blackbox', () => {
  it('exports a 2D coastal scenario into a valid PKZIP archive and round-trips through importMohidVirtualFs', async () => {
    const src = SCENARIO_PRESETS.find((p) => p.id === 'ic-g-geostrophic-seamount')!.create();
    src.mooringProbes = [{ name: 'Center-Buoy', ix: 12, iy: 10 }];
    src.fluxBoxes = [
      {
        id: 1,
        name: 'InnerBox',
        verticesXY: [
          [2000, 2000],
          [8000, 2000],
          [8000, 8000],
          [2000, 8000],
        ],
      },
    ];
    src.tidalForcing = {
      mode: 'harmonics',
      refLevelM: 0.15,
      constituents: [
        { name: 'M2', amplitudeM: 0.85, phaseDeg: 45, omegaRadS: 1.405189e-4 },
        { name: 'S2', amplitudeM: 0.28, phaseDeg: 80, omegaRadS: 1.454441e-4 },
      ],
      edges: ['west', 'east'],
    };

    const exported = exportScenarioToMohidZip(src);
    expect(exported.filename).toMatch(/-mohid-project\.zip$/);
    expect(exported.bytes.byteLength).toBeGreaterThan(500);
    expect(exported.summary.hasTide).toBe(true);
    expect(exported.summary.files.some((f) => f.endsWith('Level_1/exe/Nomfich.dat'))).toBe(true);
    expect(exported.summary.files.some((f) => f.endsWith('GeneralData/Bathymetry/Bathymetry.dat'))).toBe(true);
    expect(exported.summary.files.some((f) => f.endsWith('Level_1/data/shel_scenario.json'))).toBe(true);

    // Round-trip directly back into SHEL via our own ZIP reader & MOHID importer!
    const archive = await readZipArchive(exported.bytes);
    const reimported = importMohidVirtualFs(archive, { bundleName: exported.filename });

    expect(reimported.scenario.grid.nx).toBe(src.grid.nx);
    expect(reimported.scenario.grid.ny).toBe(src.grid.ny);
    expect(reimported.scenario.grid.dx).toBeCloseTo(src.grid.dx, 1);
    expect(reimported.scenario.physics.coriolis.enabled).toBe(src.physics.coriolis.enabled);
    expect(reimported.scenario.mooringProbes).toHaveLength(1);
    expect(reimported.scenario.mooringProbes?.[0].name).toBe('Center-Buoy');
    expect(reimported.scenario.fluxBoxes).toHaveLength(1);
    expect(reimported.scenario.tidalForcing?.mode).toBe('harmonics');
    expect(reimported.scenario.tidalForcing?.constituents?.map((c) => c.name)).toEqual(['M2', 'S2']);
    expect(reimported.report.warnings).toHaveLength(0);
  });

  it('exports 3D baroclinic scenarios with river discharges, Geometry layers, WaterProperties, and Turbulence files', async () => {
    const plume = createRiverPlumeYankovskyPreset();
    const exported = exportScenarioToMohidZip(plume);

    expect(exported.summary.verticalLayers).toBe(plume.stage2?.verticalGrid?.nz);
    expect(exported.summary.hasDischarges).toBe(true);
    expect(exported.summary.hasWaterProperties).toBe(true);
    expect(exported.summary.files.some((f) => f.endsWith('Level_1/data/Discharges_1.dat'))).toBe(true);
    expect(exported.summary.files.some((f) => f.endsWith('Level_1/data/WaterProperties_1.dat'))).toBe(true);
    expect(exported.summary.files.some((f) => f.endsWith('Level_1/data/Turbulence_1.dat'))).toBe(true);

    const archive = await readZipArchive(exported.bytes);
    const reimported = importMohidVirtualFs(archive, { bundleName: exported.filename });
    expect(reimported.scenario.riverDischarges?.length).toBeGreaterThanOrEqual(1);
    expect(reimported.report.stageMode).toBe('3d_stage2_deferred');
  });

  it('exports 2DV non-hydrostatic Cartesian z-level sill and estuary scenarios cleanly', async () => {
    const sill = createSillLeeWavesJumpPreset();
    const sillZip = exportScenarioToMohidZip(sill);
    const geomPath = Object.keys(sillZip.files).find((k) => k.endsWith('Geometry_1.dat'))!;
    expect(sillZip.files[geomPath]).toContain('TYPE                      : CARTESIAN');
    expect(sillZip.files[geomPath]).toContain('LAYERS                    : 88');

    const est = SCENARIO_PRESETS.find((p) => p.id === 'tidal-estuary-flooding')!.create();
    const estZip = exportScenarioToMohidZip(est);
    const archive = await readZipArchive(estZip.bytes);
    const reimported = importMohidVirtualFs(archive, { bundleName: estZip.filename });
    expect(reimported.scenario.grid.nx).toBe(est.grid.nx);
    expect(reimported.scenario.grid.ny).toBe(est.grid.ny);
  });
});
