import { describe, expect, it } from 'vitest';
import {
  createStoredZip,
  decodeMohidText,
  importMohidZip,
  parseEnterData,
  parseMohidTimeSerie,
  readZipArchive,
} from '../index';

function buildSyntheticMohidBundle(opts: {
  layers?: number;
  ny?: number;
  nx?: number;
  dt?: number;
  withBoxesAndProbes?: boolean;
}) {
  const nx = opts.nx ?? 12;
  const ny = opts.ny ?? 6;
  const dt = opts.dt ?? 60;
  const layers = opts.layers ?? 1;

  const gridVals: number[] = [];
  for (let j = 0; j < ny; j++) {
    for (let i = 0; i < nx; i++) {
      // Open West edge (i=0) deep 25m, sloping gently eastwards toward shallow coast / intertidal strip
      gridVals.push(i >= nx - 2 ? -0.5 : 25.0 - i * 1.5);
    }
  }

  const batimDat = [
    'FILL_VALUE : -99',
    `ILB_IUB : 1 ${ny}`,
    `JLB_JUB : 1 ${nx}`,
    'ORIGIN : -9.0 41.0',
    'COORD_TIP : 4',
    'LATITUDE : 41.0',
    'LONGITUDE : -9.0',
    'CONSTANT_SPACING_X : 1',
    'DX : 0.005',
    'CONSTANT_SPACING_Y : 1',
    'DY : 0.005',
    '<BeginGridData2D>',
    ...gridVals.map(String),
    '<EndGridData2D>',
  ].join('\n');

  const nomfich = [
    'IN_BATIM : ../../GeneralData/Batim/Estuary.dat',
    'IN_MODEL : ../data/Model_1.dat',
    'DOMAIN : ../data/Geometry_1.dat',
    'IN_DAD3D : ../data/Hydrodynamic_1.dat',
    'SURF_DAT : ../data/Atmosphere_1.dat',
    'DISCHARG : ../data/Discharges_1.dat',
  ].join('\n');

  const modelDat = [
    'START : 2026 06 01 00 00 00',
    'END   : 2026 06 01 06 00 00',
    `DT    : ${dt}`,
  ].join('\n');

  const geomDat = [
    '<begindomain>',
    'ID : 1',
    layers > 1 ? 'TYPE : CARTESIAN' : 'TYPE : SIGMA',
    `LAYERS : ${layers}`,
    '<enddomain>',
  ].join('\n');

  const hydroLines = [
    'CORIOLIS : 1',
    'VISCOSITY_H : 15',
    'BOTTOM_FRICTION : 0.002',
    'IMPOSE_INVERTED_BAROMETER : 1',
    'TIDE : 1',
    'TIDE_FILE : ../data/TideGauge.dat',
  ];
  if (opts.withBoxesAndProbes) {
    hydroLines.push('TIME_SERIE : 1');
    hydroLines.push('TIME_SERIE_LOCATION : ../../GeneralData/Probes.dat');
    hydroLines.push('BOXFLUXES : 1');
    hydroLines.push('BOXES_FILE : ../../GeneralData/Boxes.dat');
  }

  const tideGaugeDat = [
    '<begingauge>',
    'NAME : OpenWest',
    'REF_LEVEL : 0.15',
    'AMPLITUDE_M2 : 0.90',
    'PHASE_M2 : 25.0',
    'AMPLITUDE_S2 : 0.30',
    'PHASE_S2 : 60.0',
    '<endgauge>',
  ].join('\n');

  const windSeries = [
    'TIME_UNITS : HOURS',
    'SERIE_INITIAL_DATA : 2026 06 01 00 00 00',
    '<BeginTimeSerie>',
    '0.0  4.0  -1.0  101325.0',
    '6.0  10.0  2.0  100125.0',
    '<EndTimeSerie>',
  ].join('\n');

  const atmoDat = [
    '<beginproperty>',
    'NAME : wind velocity X',
    'UNITS : m/s',
    'FILE_IN_TIME : TIMESERIE',
    'FILENAME : ../../GeneralData/AtmoSeries.dat',
    'DATA_COLUMN : 2',
    '<endproperty>',
    '<beginproperty>',
    'NAME : wind velocity Y',
    'UNITS : m/s',
    'FILE_IN_TIME : TIMESERIE',
    'FILENAME : ../../GeneralData/AtmoSeries.dat',
    'DATA_COLUMN : 3',
    '<endproperty>',
    '<beginproperty>',
    'NAME : atmospheric pressure',
    'UNITS : Pa',
    'FILE_IN_TIME : TIMESERIE',
    'FILENAME : ../../GeneralData/AtmoSeries.dat',
    'DATA_COLUMN : 4',
    '<endproperty>',
  ].join('\n');

  const riverFlowSeries = [
    'TIME_UNITS : SECONDS',
    'SERIE_INITIAL_DATA : 2026 06 01 00 00 00',
    '<BeginTimeSerie>',
    '0     120.0',
    '21600 180.0',
    '<EndTimeSerie>',
  ].join('\n');

  const dischDat = [
    'SLOW_START : 600',
    '<begindischarge>',
    'NAME : Rio Teste',
    'I_CELL : 2',
    'J_CELL : 6',
    'DATA_BASE_FILE : ../../GeneralData/RiverFlow.dat',
    'FLOW_COLUMN : 2',
    '<<beginproperty>>',
    'NAME : salinity',
    'DEFAULTVALUE : 0.2',
    '<<endproperty>>',
    '<enddischarge>',
  ].join('\n');

  const files: Record<string, string | Uint8Array> = {
    'Level_1/exe/Nomfich.dat': nomfich,
    'Level_1/data/Model_1.dat': modelDat,
    'Level_1/data/Geometry_1.dat': geomDat,
    'Level_1/data/Hydrodynamic_1.dat': hydroLines.join('\n'),
    'Level_1/data/TideGauge.dat': tideGaugeDat,
    'Level_1/data/Atmosphere_1.dat': atmoDat,
    'Level_1/data/Discharges_1.dat': dischDat,
    'GeneralData/Batim/Estuary.dat': batimDat,
    'GeneralData/AtmoSeries.dat': windSeries,
    'GeneralData/RiverFlow.dat': riverFlowSeries,
  };

  if (opts.withBoxesAndProbes) {
    files['GeneralData/Probes.dat'] = [
      '<BeginTimeSerie>',
      'NAME : MouthBuoy',
      'LOCALIZATION_I : 2',
      'LOCALIZATION_J : 3',
      '<EndTimeSerie>',
    ].join('\n');
    files['GeneralData/Boxes.dat'] = [
      '<beginpolygon>',
      'ID : 1',
      'NAME : OuterBox',
      '-9.000 41.000',
      '-8.975 41.000',
      '-8.975 41.030',
      '-9.000 41.030',
      '<endpolygon>',
      '<beginpolygon>',
      'ID : 2',
      'NAME : InnerBox',
      '-8.975 41.000',
      '-8.940 41.000',
      '-8.940 41.030',
      '-8.975 41.030',
      '<endpolygon>',
    ].join('\n');
  }

  return createStoredZip(files);
}

describe('MOHID Native ZIP Bundle Importer', () => {
  it('round-trips STORED ZIP entries and decodes Windows-1252 degree symbols cleanly', async () => {
    const cp1252Bytes = new Uint8Array([
      ...new TextEncoder().encode('UNITS : '),
      0xba, // CP1252 masculine ordinal / degree glyph (0xBA = º in Discharges_1.dat)
      0x43, // 'C'
    ]);
    const zipBytes = createStoredZip({ 'folder\\file.dat': cp1252Bytes });
    const arch = await readZipArchive(zipBytes);
    const extracted = arch.files.get('folder/file.dat');
    expect(extracted).toBeDefined();
    expect(decodeMohidText(extracted!)).toBe('UNITS : ºC');
  });

  it('parses EnterData nested discharge blocks and converts TimeSerie units relative to model epoch', () => {
    const doc = parseEnterData(`
      ! header comment
      SLOW_START : 1800
      <begindischarge>
        NAME : Rio Norte
        <<beginproperty>>
          NAME : temperature
          DEFAULTVALUE : 14.5
        <<endproperty>>
      <enddischarge>
    `);
    expect(doc.keys.get('SLOW_START')?.[0]).toBe('1800');
    expect(doc.blocks).toHaveLength(1);
    expect(doc.blocks[0].children[0].keys.get('DEFAULTVALUE')?.[0]).toBe('14.5');

    const modelEpoch = Date.UTC(2026, 5, 1, 1, 0, 0);
    const ts = parseMohidTimeSerie(
      `TIME_UNITS : HOURS
      SERIE_INITIAL_DATA : 2026 06 01 00 00 00
      <BeginTimeSerie>
      0 10.0
      2 20.0
      <EndTimeSerie>`,
      modelEpoch,
    );
    expect(ts).not.toBeNull();
    expect(ts!.timesSec).toEqual([-3600, 3600]);
  });

  it('imports a full Stage 1 MOHID bundle (tides, IB, atmosphere, river, fluxBoxes, probes) with CFL guard', async () => {
    const zip = buildSyntheticMohidBundle({
      nx: 12,
      ny: 6,
      dt: 1200, // deliberately huge explicit DT to verify CFL guard clamping
      layers: 1,
      withBoxesAndProbes: true,
    });

    // 1. ADI mode permits high CFL (up to 10 -> clamps 1200s safely)
    const adiRes = await importMohidZip(zip, {
      bundleName: 'estuary.zip',
      integrator: 'semi_implicit_adi',
    });
    expect(adiRes.report.stageMode).toBe('2d_barotropic');
    expect(adiRes.scenario.grid.nx).toBe(12);
    expect(adiRes.scenario.grid.ny).toBe(6);
    expect(adiRes.scenario.wettingDrying.enabled).toBe(true); // due to -0.5 intertidal cols
    expect(adiRes.scenario.tidalForcing?.mode).toBe('harmonics');
    expect(adiRes.scenario.tidalForcing?.constituents?.map((c) => c.name)).toEqual(['M2', 'S2']);
    expect(adiRes.scenario.atmosphereSeries?.invertedBarometer).toBe(true);
    expect(adiRes.scenario.riverDischarges).toHaveLength(1);
    expect(adiRes.scenario.riverDischarges?.[0].slowStartSec).toBe(600);
    expect(adiRes.scenario.fluxBoxes).toHaveLength(2);
    expect(adiRes.scenario.mooringProbes?.[0].name).toBe('MouthBuoy');
    expect(adiRes.scenario.time.dt).toBeLessThan(1200);
    expect(adiRes.report.approximated.some((s) => s.includes('Clamped'))).toBe(true);

    // 2. Explicit Leapfrog clamps much tighter
    const lfRes = await importMohidZip(zip, {
      bundleName: 'estuary.zip',
      integrator: 'leapfrog_asselin',
    });
    expect(lfRes.scenario.time.dt).toBeLessThan(adiRes.scenario.time.dt);
  });

  it('pads quasi-1D strips to ny >= 4 and marks multi-layer domains as 3d_stage2_deferred', async () => {
    const zip = buildSyntheticMohidBundle({ nx: 10, ny: 3, dt: 20, layers: 63 });
    const res = await importMohidZip(zip, { bundleName: 'shelf3d.zip' });
    expect(res.scenario.grid.ny).toBe(4);
    expect(res.report.stageMode).toBe('3d_stage2_deferred');
    expect(res.report.approximated.some((s) => s.includes('10x3 to 10x4'))).toBe(true);
    expect(res.report.deferredStage2.some((s) => s.includes('63 CARTESIAN'))).toBe(true);
  });
});
